#pragma once

#include "reference.hpp"
#include "sam_util.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>

namespace prism {

using u128 = unsigned __int128;

struct AlignResult {
    bool valid = false;
    int32_t score = 0;       // 10x scaled alignment score (match = +20)
    int32_t std_score = 0;   // quality-independent score for secondary comparison
    uint32_t gpos = 0;       // 0-based global reference start of aligned core
    uint32_t ref_span = 0;
    uint32_t left_clip = 0;
    uint32_t right_clip = 0;
    uint32_t mismatches = 0;
    uint32_t gap_opens = 0;
    uint32_t gap_bases = 0;
    uint32_t contig_id = 0;
    bool is_rev = false;
    std::string cigar;
};

struct QualityScoringTable {
    int16_t mm_pen[64]; // indexed by clamped Phred 0..63

    QualityScoringTable() {
        for (int q = 0; q < 64; ++q) {
            double p_err = std::pow(10.0, -0.1 * std::min(q, 42));
            double p_mm = p_err + 0.006; // Sequencing error + donor SNP baseline
            double phred_eff = -10.0 * std::log10(std::min(0.75, p_mm));
            int pen = static_cast<int>(std::lround(1.82 * phred_eff));
            mm_pen[q] = static_cast<int16_t>(std::clamp(pen, 8, 40));
        }
    }
};

inline const QualityScoringTable& qual_table() {
    static const QualityScoringTable tab;
    return tab;
}

// Precomputed Myers 1999 bit-parallel query pattern (supports fast register paths for <=128 and <=256 bp,
// plus arbitrary-length multi-word fallback).
struct MyersPattern {
    uint32_t qlen = 0;
    u128 peq_lo[5] = {0, 0, 0, 0, 0};
    u128 peq_hi[5] = {0, 0, 0, 0, 0};
    std::vector<uint64_t> peq_long[5];

    void init(const uint8_t* qseq, uint32_t len) {
        qlen = len;
        if (len == 0) return;
        if (len <= 256u) {
            for (int a = 0; a < 5; ++a) {
                peq_lo[a] = 0;
                peq_hi[a] = 0;
            }
            uint32_t n_lo = std::min<uint32_t>(len, 128u);
            for (uint32_t i = 0; i < n_lo; ++i) {
                uint8_t b = std::min<uint8_t>(qseq[i], 4u);
                peq_lo[b] |= (static_cast<u128>(1) << i);
            }
            for (uint32_t i = 128u; i < len; ++i) {
                uint8_t b = std::min<uint8_t>(qseq[i], 4u);
                peq_hi[b] |= (static_cast<u128>(1) << (i - 128u));
            }
        } else {
            uint32_t nw = (len + 63u) >> 6;
            for (int a = 0; a < 5; ++a) peq_long[a].assign(nw, 0ULL);
            for (uint32_t i = 0; i < len; ++i) {
                uint8_t b = std::min<uint8_t>(qseq[i], 4u);
                peq_long[b][i >> 6] |= (1ULL << (i & 63u));
            }
        }
    }
};

// Reusable scratch buffers per worker thread to avoid heap allocations per read
struct AlignScratch {
    std::vector<int32_t> H_prev, H_curr, F_prev, F_curr;
    std::vector<uint8_t> bt;
    std::vector<CigarOp> ops;
    std::vector<uint64_t> pv, mv;

    inline void ensure_dp(size_t qlen, int W) {
        size_t need_bt = (qlen + 1) * static_cast<size_t>(W);
        if (bt.size() < need_bt) bt.resize(need_bt);
        if (H_prev.size() < static_cast<size_t>(W)) {
            H_prev.resize(W);
            H_curr.resize(W);
            F_prev.resize(W);
            F_curr.resize(W);
        }
    }
};

// Exact Myers 1999 semi-global edit-distance scan across `[win_start, win_end)`.
// Returns minimum edit distance, `best_est_gpos_out` (approx query start `best_end + 1 - qlen`),
// and `second_best_ed_out` (best edit distance separated by >20 bp from `best_rpos`).
inline uint32_t myers_scan_pattern(
    const Reference& ref,
    uint32_t win_start,
    uint32_t win_end,
    const MyersPattern& pat,
    AlignScratch& sc,
    int64_t& best_est_gpos_out,
    uint32_t& second_best_ed_out
) {
    const uint32_t qlen = pat.qlen;
    second_best_ed_out = qlen;
    if (qlen == 0 || win_end <= win_start || win_end > ref.seq.size()) return qlen;

    int32_t cur_ed = static_cast<int32_t>(qlen);
    int32_t best_ed = cur_ed + 1;
    int32_t second_ed = cur_ed + 1;
    uint32_t best_rpos = win_start;
    int32_t best_sep = -1000;

    const uint8_t* rptr = ref.seq.data();

    if (qlen <= 128u) {
        u128 pv = ~static_cast<u128>(0);
        u128 mv = 0;
        const u128 last_bit = static_cast<u128>(1) << (qlen - 1u);

        for (uint32_t r = win_start; r < win_end; ++r) {
            u128 eq = pat.peq_lo[std::min<uint8_t>(rptr[r], 4u)];
            u128 xv = eq | mv;
            u128 xh = (((eq & pv) + pv) ^ pv) | eq;
            u128 ph = mv | ~(xh | pv);
            u128 mh = pv & xh;
            if (ph & last_bit) ++cur_ed;
            else if (mh & last_bit) --cur_ed;
            ph <<= 1;
            mh <<= 1;
            pv = mh | ~(xv | ph);
            mv = ph & xv;

            if (cur_ed < best_ed) {
                if (static_cast<int32_t>(r) - best_sep > 20) {
                    second_ed = std::min(second_ed, best_ed);
                }
                best_ed = cur_ed;
                best_rpos = r;
                best_sep = static_cast<int32_t>(r);
            } else if (cur_ed < second_ed && static_cast<int32_t>(r) - best_sep > 20) {
                second_ed = cur_ed;
            }
        }
    } else if (qlen <= 256u) {
        u128 pv_lo = ~static_cast<u128>(0), pv_hi = ~static_cast<u128>(0);
        u128 mv_lo = 0, mv_hi = 0;
        const u128 last_bit = static_cast<u128>(1) << (qlen - 129u);

        for (uint32_t r = win_start; r < win_end; ++r) {
            uint8_t c = std::min<uint8_t>(rptr[r], 4u);
            u128 eq_lo = pat.peq_lo[c];
            u128 eq_hi = pat.peq_hi[c];

            u128 a_lo = eq_lo & pv_lo;
            u128 sum_lo = a_lo + pv_lo;
            u128 add_carry = (sum_lo < a_lo) ? 1 : 0;
            u128 xh_lo = (sum_lo ^ pv_lo) | eq_lo;

            u128 a_hi = eq_hi & pv_hi;
            u128 sum_hi = a_hi + pv_hi + add_carry;
            u128 xh_hi = (sum_hi ^ pv_hi) | eq_hi;

            u128 ph_lo = mv_lo | ~(xh_lo | pv_lo);
            u128 mh_lo = pv_lo & xh_lo;
            u128 ph_hi = mv_hi | ~(xh_hi | pv_hi);
            u128 mh_hi = pv_hi & xh_hi;

            if (ph_hi & last_bit) ++cur_ed;
            else if (mh_hi & last_bit) --cur_ed;

            ph_hi = (ph_hi << 1) | (ph_lo >> 127);
            ph_lo <<= 1;
            mh_hi = (mh_hi << 1) | (mh_lo >> 127);
            mh_lo <<= 1;

            u128 xv_lo = eq_lo | mv_lo;
            u128 xv_hi = eq_hi | mv_hi;
            pv_lo = mh_lo | ~(xv_lo | ph_lo);
            mv_lo = ph_lo & xv_lo;
            pv_hi = mh_hi | ~(xv_hi | ph_hi);
            mv_hi = ph_hi & xv_hi;

            if (cur_ed < best_ed) {
                if (static_cast<int32_t>(r) - best_sep > 20) {
                    second_ed = std::min(second_ed, best_ed);
                }
                best_ed = cur_ed;
                best_rpos = r;
                best_sep = static_cast<int32_t>(r);
            } else if (cur_ed < second_ed && static_cast<int32_t>(r) - best_sep > 20) {
                second_ed = cur_ed;
            }
        }
    } else {
        const uint32_t nw = (qlen + 63u) >> 6;
        sc.pv.assign(nw, ~0ULL);
        sc.mv.assign(nw, 0ULL);
        const uint32_t rem = qlen & 63u;
        const uint64_t last_bit = (rem == 0u) ? (1ULL << 63) : (1ULL << (rem - 1u));

        for (uint32_t r = win_start; r < win_end; ++r) {
            uint8_t c = std::min<uint8_t>(rptr[r], 4u);
            const uint64_t* eq_arr = pat.peq_long[c].data();

            // 1. Multi-word addition (EQ & PV) + PV
            uint64_t add_carry = 0;
            uint64_t shift_p = 0, shift_m = 0;
            for (uint32_t w = 0; w < nw; ++w) {
                uint64_t pvw = sc.pv[w];
                uint64_t mvw = sc.mv[w];
                uint64_t eqw = eq_arr[w];

                u128 aw = static_cast<u128>(eqw & pvw);
                u128 sum = aw + static_cast<u128>(pvw) + static_cast<u128>(add_carry);
                add_carry = static_cast<uint64_t>(sum >> 64);
                uint64_t xhw = (static_cast<uint64_t>(sum) ^ pvw) | eqw;

                uint64_t phw = mvw | ~(xhw | pvw);
                uint64_t mhw = pvw & xhw;
                if (w + 1 == nw) {
                    if (phw & last_bit) ++cur_ed;
                    else if (mhw & last_bit) --cur_ed;
                }
                uint64_t next_sp = phw >> 63;
                uint64_t next_sm = mhw >> 63;
                phw = (phw << 1) | shift_p;
                mhw = (mhw << 1) | shift_m;
                shift_p = next_sp;
                shift_m = next_sm;

                uint64_t xvw = eqw | mvw;
                sc.pv[w] = mhw | ~(xvw | phw);
                sc.mv[w] = phw & xvw;
            }
            if (cur_ed < best_ed) {
                if (static_cast<int32_t>(r) - best_sep > 20) {
                    second_ed = std::min(second_ed, best_ed);
                }
                best_ed = cur_ed;
                best_rpos = r;
                best_sep = static_cast<int32_t>(r);
            } else if (cur_ed < second_ed && static_cast<int32_t>(r) - best_sep > 20) {
                second_ed = cur_ed;
            }
        }
    }

    best_est_gpos_out = static_cast<int64_t>(best_rpos) + 1 - static_cast<int64_t>(qlen);
    second_best_ed_out = static_cast<uint32_t>(std::max<int32_t>(0, second_ed));
    return static_cast<uint32_t>(std::max<int32_t>(0, best_ed));
}

inline uint32_t myers_window_scan(
    const Reference& ref,
    uint32_t win_start,
    uint32_t win_end,
    const uint8_t* qseq,
    uint32_t qlen,
    AlignScratch& sc,
    int64_t& best_est_gpos_out,
    uint32_t& second_best_ed_out
) {
    MyersPattern pat;
    pat.init(qseq, qlen);
    return myers_scan_pattern(ref, win_start, win_end, pat, sc, best_est_gpos_out, second_best_ed_out);
}

// Fast ungapped evaluation at exact global reference start `gpos`.
// When `proven_ed >= 0` is provided from Myers scan and `mm <= proven_ed`,
// no indel can beat the ungapped alignment; optimal end soft-clips are computed directly!
inline bool try_fast_ungapped(
    const Reference& ref,
    uint32_t gpos,
    const uint8_t* qseq,
    const char* qqual,
    uint32_t qlen,
    bool is_rev,
    int max_mm_accept,
    int proven_ed,
    AlignResult& out,
    std::vector<CigarOp>& ops_scratch
) {
    if (qlen < 16u || gpos < Reference::PAD / 2 || gpos + qlen + Reference::PAD / 2 > ref.seq.size()) {
        return false;
    }
    const uint8_t* rptr = ref.seq.data() + gpos;
    const auto& qtab = qual_table();

    uint32_t mm = 0;
    uint32_t left16_mm = 0;
    uint32_t right16_mm = 0;
    int32_t score = 0;
    int32_t std_score = 0;
    int last_mm_pos = -100;
    bool clustered_mm = false;

    for (uint32_t i = 0; i < qlen; ++i) {
        uint8_t qb = qseq[i];
        uint8_t rb = rptr[i];
        int16_t bs = 0;
        if (qb == rb && qb < 4u) {
            bs = 20;
            std_score += 20;
        } else if (qb >= 4u || rb >= 4u) {
            bs = -10;
            std_score -= 10;
            ++mm;
            if (static_cast<int>(i) - last_mm_pos <= 4) clustered_mm = true;
            last_mm_pos = static_cast<int>(i);
            if (i < 16u) ++left16_mm;
            if (i + 16u >= qlen) ++right16_mm;
        } else {
            ++mm;
            if (static_cast<int>(i) - last_mm_pos <= 4) clustered_mm = true;
            last_mm_pos = static_cast<int>(i);
            if (i < 16u) ++left16_mm;
            if (i + 16u >= qlen) ++right16_mm;
            int phred = qqual ? std::clamp(static_cast<int>(qqual[i]) - 33, 0, 63) : 35;
            bs = static_cast<int16_t>(-qtab.mm_pen[phred]);
            std_score -= 40;
            if (static_cast<int>(mm) > max_mm_accept) return false;
        }
        score += bs;
    }

    // mm <= 1 is strictly globally optimal. For mm >= 2, require Myers-proven edit distance
    // AND isolated interior SNPs (< 2 mismatches in either 16-bp end) so end-shifting indels
    // like 14M5D136M always fall through to affine-gap DP.
    if (mm >= 2u) {
        if (proven_ed < 0 || static_cast<int>(mm) > proven_ed) return false;
        if (mm > 6u || clustered_mm || left16_mm >= 2u || right16_mm >= 2u) return false;
    }

    uint32_t cid = ref.find_contig(gpos + qlen / 2u);
    const Contig& ctg = ref.contigs[cid];
    ops_scratch.clear();
    ops_scratch.push_back(CigarOp{'M', qlen});
    uint32_t rspan = 0;
    if (!finalize_cigar(ctg, gpos, qlen, 0u, 0u, ops_scratch, out.cigar, rspan)) {
        return false;
    }
    out.valid = true;
    out.score = score;
    out.std_score = std::max<int32_t>(0, std_score);
    out.gpos = gpos;
    out.ref_span = rspan;
    out.left_clip = 0u;
    out.right_clip = 0u;
    out.mismatches = mm;
    out.gap_opens = 0;
    out.gap_bases = 0;
    out.contig_id = cid;
    out.is_rev = is_rev;
    return true;
}

// Banded glocal/local affine-gap Smith-Waterman for short reads around `est_gpos`.
inline bool banded_align_short(
    const Reference& ref,
    int64_t est_gpos,
    const uint8_t* qseq,
    const char* qqual,
    uint32_t qlen,
    bool is_rev,
    int band_half,
    AlignScratch& sc,
    AlignResult& out
) {
    if (qlen == 0) return false;
    int64_t win_start64 = est_gpos - band_half;
    int64_t win_end64 = est_gpos + static_cast<int64_t>(qlen) + band_half;
    if (win_start64 < 0) win_start64 = 0;
    if (win_end64 > static_cast<int64_t>(ref.seq.size())) {
        win_end64 = static_cast<int64_t>(ref.seq.size());
    }
    if (win_end64 - win_start64 < 8) return false;

    const uint32_t win_start = static_cast<uint32_t>(win_start64);
    const uint32_t rlen = static_cast<uint32_t>(win_end64 - win_start64);
    const uint8_t* rseq = ref.seq.data() + win_start;
    const int32_t center_offset = static_cast<int32_t>(est_gpos - win_start64);

    const int W = 2 * band_half + 1;
    constexpr int32_t NEG_INF = -100000000;
    constexpr int32_t MATCH_BONUS = 20;
    constexpr int32_t N_PEN = 10;
    constexpr int32_t GAP_OPEN = 60;
    constexpr int32_t GAP_EXT = 10;
    constexpr int32_t CLIP_PEN = 50;

    sc.ensure_dp(qlen, W);
    int32_t* H_prev = sc.H_prev.data();
    int32_t* H_curr = sc.H_curr.data();
    int32_t* F_prev = sc.F_prev.data();
    int32_t* F_curr = sc.F_curr.data();

    const auto& qtab = qual_table();

    for (int b = 0; b < W; ++b) {
        int32_t j = center_offset - band_half + b;
        F_prev[b] = NEG_INF;
        if (j >= 0 && j <= static_cast<int32_t>(rlen)) {
            H_prev[b] = 0;
            sc.bt[b] = 0;
        } else {
            H_prev[b] = NEG_INF;
        }
    }

    int32_t best_total = NEG_INF;
    uint32_t best_i = 0;
    int best_b = 0;

    for (uint32_t i = 1; i <= qlen; ++i) {
        uint8_t qb = qseq[i - 1];
        int phred = qqual ? std::clamp(static_cast<int>(qqual[i - 1]) - 33, 0, 63) : 35;
        int32_t mm_pen = qtab.mm_pen[phred];

        uint8_t* bt_row = sc.bt.data() + static_cast<size_t>(i) * static_cast<size_t>(W);
        const int32_t base_j = static_cast<int32_t>(i) + center_offset - band_half;

        // Valid b where 0 <= base_j + b <= rlen:
        int b_lo = std::max(0, -base_j);
        int b_hi = std::min(W - 1, static_cast<int>(rlen) - base_j);

        for (int b = 0; b < b_lo; ++b) {
            H_curr[b] = NEG_INF;
            F_curr[b] = NEG_INF;
        }
        for (int b = b_hi + 1; b < W; ++b) {
            H_curr[b] = NEG_INF;
            F_curr[b] = NEG_INF;
        }

        int32_t f_run = NEG_INF;
        int b = b_lo;
        // Handle j == 0 separately if present so inner loop guarantees j >= 1
        if (b <= b_hi && base_j + b == 0) {
            uint8_t flags = 0;
            int32_t h_val = -CLIP_PEN;
            uint8_t h_src = 0;
            int32_t e_val = NEG_INF;
            if (b + 1 < W) {
                int32_t open_e = H_prev[b + 1] - (GAP_OPEN + GAP_EXT);
                int32_t ext_e  = F_prev[b + 1] - GAP_EXT;
                if (ext_e >= open_e) { e_val = ext_e; flags |= 8u; }
                else { e_val = open_e; }
                if (e_val > h_val) { h_val = e_val; h_src = 2; }
            }
            F_curr[b] = e_val;
            H_curr[b] = h_val;
            bt_row[b] = flags | h_src;
            int32_t end_score = h_val - ((i < qlen) ? CLIP_PEN : 0);
            if (end_score > best_total) { best_total = end_score; best_i = i; best_b = b; }
            ++b;
        }

        // Branch-clean inner loop: 1 <= j <= rlen guaranteed!
        for (; b <= b_hi; ++b) {
            int32_t j = base_j + b;
            uint8_t flags = 0;
            int32_t h_val = -CLIP_PEN;
            uint8_t h_src = 0;

            uint8_t rb = rseq[j - 1];
            int32_t sub = (qb == rb && qb < 4u) ? MATCH_BONUS
                        : ((qb >= 4u || rb >= 4u) ? -N_PEN : -mm_pen);
            int32_t cand = H_prev[b] + sub;
            if (cand >= h_val) {
                h_val = cand;
                h_src = 1;
            }

            int32_t e_val = NEG_INF;
            if (b + 1 < W) {
                int32_t open_e = H_prev[b + 1] - (GAP_OPEN + GAP_EXT);
                int32_t ext_e  = F_prev[b + 1] - GAP_EXT;
                if (ext_e >= open_e) {
                    e_val = ext_e;
                    flags |= 8u;
                } else {
                    e_val = open_e;
                }
                if (e_val > h_val) {
                    h_val = e_val;
                    h_src = 2;
                }
            }
            F_curr[b] = e_val;

            if (b > 0) {
                int32_t open_f = H_curr[b - 1] - (GAP_OPEN + GAP_EXT);
                int32_t ext_f  = f_run - GAP_EXT;
                if (ext_f >= open_f) {
                    f_run = ext_f;
                    flags |= 16u;
                } else {
                    f_run = open_f;
                }
                if (f_run > h_val) {
                    h_val = f_run;
                    h_src = 3;
                }
            } else {
                f_run = NEG_INF;
            }

            H_curr[b] = h_val;
            bt_row[b] = flags | h_src;

            int32_t end_score = h_val - ((i < qlen) ? CLIP_PEN : 0);
            if (end_score > best_total) {
                best_total = end_score;
                best_i = i;
                best_b = b;
            }
        }

        std::swap(H_prev, H_curr);
        std::swap(F_prev, F_curr);
    }

    if (best_total <= 0 || best_i == 0) {
        return false;
    }

    sc.ops.clear();
    uint32_t ci = best_i;
    int cb = best_b;
    int state = 0;

    uint32_t mm_count = 0;
    uint32_t gap_opens = 0;
    uint32_t gap_bases = 0;
    int32_t std_score = 0;
    if (best_i < qlen) std_score -= CLIP_PEN;

    while (ci > 0) {
        uint8_t code = sc.bt[static_cast<size_t>(ci) * static_cast<size_t>(W) + static_cast<size_t>(cb)];
        if (state == 0) {
            int src = code & 7;
            if (src == 0) {
                std_score -= CLIP_PEN;
                break;
            } else if (src == 1) {
                int32_t cj = static_cast<int32_t>(ci) + center_offset - band_half + cb;
                uint8_t qb = qseq[ci - 1];
                uint8_t rb = rseq[cj - 1];
                if (qb == rb && qb < 4u) {
                    std_score += MATCH_BONUS;
                } else if (qb >= 4u || rb >= 4u) {
                    std_score -= N_PEN;
                    ++mm_count;
                } else {
                    std_score -= 40;
                    ++mm_count;
                }
                if (!sc.ops.empty() && sc.ops.back().op == 'M') {
                    sc.ops.back().len++;
                } else {
                    sc.ops.push_back(CigarOp{'M', 1});
                }
                --ci;
            } else if (src == 2) {
                state = 2;
            } else {
                state = 3;
            }
        } else if (state == 2) {
            if (!sc.ops.empty() && sc.ops.back().op == 'I') {
                sc.ops.back().len++;
            } else {
                sc.ops.push_back(CigarOp{'I', 1});
            }
            ++gap_bases;
            std_score -= GAP_EXT;
            bool ext = (code & 8u) != 0;
            --ci;
            ++cb;
            if (!ext) {
                ++gap_opens;
                std_score -= GAP_OPEN;
                state = 0;
            }
        } else {
            if (!sc.ops.empty() && sc.ops.back().op == 'D') {
                sc.ops.back().len++;
            } else {
                sc.ops.push_back(CigarOp{'D', 1});
            }
            ++gap_bases;
            std_score -= GAP_EXT;
            bool ext = (code & 16u) != 0;
            --cb;
            if (!ext) {
                ++gap_opens;
                std_score -= GAP_OPEN;
                state = 0;
            }
        }
    }

    std::reverse(sc.ops.begin(), sc.ops.end());
    int32_t start_j = static_cast<int32_t>(ci) + center_offset - band_half + cb;
    if (start_j < 0) return false;
    uint32_t gpos = win_start + static_cast<uint32_t>(start_j);
    uint32_t left_clip = ci;
    uint32_t right_clip = qlen - best_i;

    uint32_t cid = ref.find_contig(gpos + (best_i - ci) / 2u);
    const Contig& ctg = ref.contigs[cid];
    uint32_t rspan = 0;
    if (!finalize_cigar(ctg, gpos, qlen, left_clip, right_clip, sc.ops, out.cigar, rspan)) {
        return false;
    }

    out.valid = true;
    out.score = best_total;
    out.std_score = std::max<int32_t>(0, std_score);
    out.gpos = gpos;
    out.ref_span = rspan;
    out.left_clip = left_clip;
    out.right_clip = right_clip;
    out.mismatches = mm_count;
    out.gap_opens = gap_opens;
    out.gap_bases = gap_bases;
    out.contig_id = cid;
    out.is_rev = is_rev;
    return true;
}

// Banded global Needleman-Wunsch between two anchor endpoints `(qseq[0..dq), rseq[0..dr))` for long reads.
inline int32_t banded_global_gap(
    const uint8_t* qseq,
    uint32_t dq,
    const uint8_t* rseq,
    uint32_t dr,
    AlignScratch& sc,
    std::vector<CigarOp>& ops_out
) {
    auto push_op = [&](char op, uint32_t len) {
        if (len == 0) return;
        if (!ops_out.empty() && ops_out.back().op == op) {
            ops_out.back().len += len;
        } else {
            ops_out.push_back(CigarOp{op, len});
        }
    };

    if (dq == 0 && dr == 0) return 0;
    if (dq == 0) {
        push_op('D', dr);
        return -40 - 4 * static_cast<int32_t>(dr);
    }
    if (dr == 0) {
        push_op('I', dq);
        return -40 - 4 * static_cast<int32_t>(dq);
    }

    if (dq == dr && dq <= 48u) {
        uint32_t mm = 0;
        for (uint32_t i = 0; i < dq; ++i) {
            if (qseq[i] != rseq[i] || qseq[i] >= 4u) ++mm;
        }
        if (mm <= 1u || (dq <= 16u && mm <= 2u)) {
            push_op('M', dq);
            return static_cast<int32_t>(dq - mm) * 20 - static_cast<int32_t>(mm) * 30;
        }
    }

    int32_t diff = static_cast<int32_t>(dr) - static_cast<int32_t>(dq);
    int32_t abs_diff = std::abs(diff);

    if (std::max(dq, dr) > 2400u || abs_diff > 300) {
        // Exact O(common) optimal-breakpoint two-piece affine gap alignment for large structural indels!
        uint32_t common = std::min(dq, dr);
        uint32_t half1 = common / 2u;
        int32_t best_split_sc = 0;
        if (common > 0 && common <= 16384u) {
            int32_t suf_sc = 0;
            for (uint32_t i = 0; i < common; ++i) {
                uint8_t qb = qseq[dq - common + i];
                uint8_t rb = rseq[dr - common + i];
                suf_sc += (qb == rb && qb < 4u) ? 20 : -30;
            }
            best_split_sc = suf_sc;
            half1 = 0u;
            int32_t cur_sc = suf_sc;
            for (uint32_t p = 0; p < common; ++p) {
                uint8_t qb_l = qseq[p], rb_l = rseq[p];
                uint8_t qb_r = qseq[dq - common + p], rb_r = rseq[dr - common + p];
                cur_sc += ((qb_l == rb_l && qb_l < 4u) ? 20 : -30)
                        - ((qb_r == rb_r && qb_r < 4u) ? 20 : -30);
                if (cur_sc > best_split_sc) {
                    best_split_sc = cur_sc;
                    half1 = p + 1u;
                }
            }
        } else if (common > 16384u) {
            for (uint32_t i = 0; i < half1; ++i) {
                best_split_sc += (qseq[i] == rseq[i] && qseq[i] < 4u) ? 20 : -30;
            }
            uint32_t h2 = common - half1;
            for (uint32_t i = 0; i < h2; ++i) {
                uint8_t qb = qseq[dq - h2 + i], rb = rseq[dr - h2 + i];
                best_split_sc += (qb == rb && qb < 4u) ? 20 : -30;
            }
        }
        uint32_t half2 = common - half1;
        int32_t s = best_split_sc;
        if (half1 > 0) push_op('M', half1);
        if (dr > dq) {
            push_op('D', dr - dq);
            s -= 40 + 50 * (31 - __builtin_clz((dr - dq) + 1u));
        } else if (dq > dr) {
            push_op('I', dq - dr);
            s -= 40 + 50 * (31 - __builtin_clz((dq - dr) + 1u));
        }
        if (half2 > 0) push_op('M', half2);
        return s;
    }

    const int extra_band = std::clamp<int>(16 + static_cast<int>(std::max(dq, dr)) / 24, 16, 64);
    const int j_min_off = std::min(0, diff) - extra_band;
    const int j_max_off = std::max(0, diff) + extra_band;
    const int W = j_max_off - j_min_off + 1;

    constexpr int32_t NEG_INF = -100000000;
    constexpr int32_t M_BONUS = 20;
    constexpr int32_t MM_PEN = 30;
    constexpr int32_t GO = 40;
    constexpr int32_t GE = 4;

    sc.ensure_dp(dq, W);
    int32_t* H_prev = sc.H_prev.data();
    int32_t* H_curr = sc.H_curr.data();
    int32_t* F_prev = sc.F_prev.data();
    int32_t* F_curr = sc.F_curr.data();

    for (int b = 0; b < W; ++b) {
        int j = j_min_off + b;
        F_prev[b] = NEG_INF;
        if (j == 0) {
            H_prev[b] = 0;
            sc.bt[b] = 0;
        } else if (j > 0 && j <= static_cast<int>(dr)) {
            H_prev[b] = -GO - j * GE;
            sc.bt[b] = 3u | ((j > 1) ? 16u : 0u);
        } else {
            H_prev[b] = NEG_INF;
        }
    }

    for (uint32_t i = 1; i <= dq; ++i) {
        uint8_t qb = qseq[i - 1];
        uint8_t* bt_row = sc.bt.data() + static_cast<size_t>(i) * static_cast<size_t>(W);
        int32_t f_run = NEG_INF;

        for (int b = 0; b < W; ++b) {
            int j = static_cast<int>(i) + j_min_off + b;
            if (j < 0 || j > static_cast<int>(dr)) {
                H_curr[b] = NEG_INF;
                F_curr[b] = NEG_INF;
                f_run = NEG_INF;
                continue;
            }
            uint8_t flags = 0;
            int32_t h_val = NEG_INF;
            uint8_t h_src = 1;

            if (j >= 1) {
                int32_t hp = H_prev[b];
                if (hp > NEG_INF / 2) {
                    uint8_t rb = rseq[j - 1];
                    h_val = hp + ((qb == rb && qb < 4u) ? M_BONUS : -MM_PEN);
                    h_src = 1;
                }
            }

            int32_t e_val = NEG_INF;
            if (b + 1 < W) {
                int32_t open_e = H_prev[b + 1] - (GO + GE);
                int32_t ext_e  = F_prev[b + 1] - GE;
                if (ext_e >= open_e) {
                    e_val = ext_e;
                    flags |= 8u;
                } else {
                    e_val = open_e;
                }
                if (e_val > h_val) {
                    h_val = e_val;
                    h_src = 2;
                }
            }
            F_curr[b] = e_val;

            if (b > 0 && j >= 1) {
                int32_t open_f = H_curr[b - 1] - (GO + GE);
                int32_t ext_f  = f_run - GE;
                if (ext_f >= open_f) {
                    f_run = ext_f;
                    flags |= 16u;
                } else {
                    f_run = open_f;
                }
                if (f_run > h_val) {
                    h_val = f_run;
                    h_src = 3;
                }
            } else {
                f_run = NEG_INF;
            }

            H_curr[b] = h_val;
            bt_row[b] = flags | h_src;
        }
        std::swap(H_prev, H_curr);
        std::swap(F_prev, F_curr);
    }

    int target_b = diff - j_min_off;
    if (target_b < 0 || target_b >= W || H_prev[target_b] <= NEG_INF / 2) {
        uint32_t common = std::min(dq, dr);
        if (common > 0) push_op('M', common);
        if (dr > dq) push_op('D', dr - dq);
        else if (dq > dr) push_op('I', dq - dr);
        return 0;
    }

    int32_t final_score = H_prev[target_b];
    size_t rev_start = ops_out.size();
    uint32_t ci = dq;
    int cb = target_b;
    int state = 0;

    while (ci > 0 || (static_cast<int>(ci) + j_min_off + cb) > 0) {
        uint8_t code = sc.bt[static_cast<size_t>(ci) * static_cast<size_t>(W) + static_cast<size_t>(cb)];
        if (state == 0) {
            int src = code & 7;
            if (src == 1 && ci > 0) {
                ops_out.push_back(CigarOp{'M', 1});
                --ci;
            } else if (src == 2 && ci > 0) {
                state = 2;
            } else if (src == 3) {
                state = 3;
            } else {
                break;
            }
        } else if (state == 2) {
            ops_out.push_back(CigarOp{'I', 1});
            bool ext = (code & 8u) != 0;
            --ci;
            ++cb;
            if (!ext) state = 0;
        } else {
            ops_out.push_back(CigarOp{'D', 1});
            bool ext = (code & 16u) != 0;
            --cb;
            if (!ext) state = 0;
        }
    }

    std::reverse(ops_out.begin() + static_cast<ptrdiff_t>(rev_start), ops_out.end());
    size_t m_start = (rev_start > 0) ? (rev_start - 1) : 0;
    size_t write_idx = m_start;
    for (size_t idx = m_start; idx < ops_out.size(); ++idx) {
        if (write_idx > m_start && ops_out[write_idx - 1].op == ops_out[idx].op) {
            ops_out[write_idx - 1].len += ops_out[idx].len;
        } else {
            ops_out[write_idx++] = ops_out[idx];
        }
    }
    ops_out.resize(write_idx);
    return final_score;
}

// Banded X-drop semi-global extension for long-read ends.
inline int32_t banded_xdrop_end(
    const uint8_t* q_base,
    uint32_t max_q_ext,
    const uint8_t* r_base,
    uint32_t max_r_ext,
    int dir_sign,
    AlignScratch& sc,
    uint32_t& q_used_out,
    uint32_t& r_used_out,
    std::vector<CigarOp>& ext_ops_out
) {
    q_used_out = 0;
    r_used_out = 0;
    ext_ops_out.clear();
    if (max_q_ext == 0 || max_r_ext == 0) return 0;

    uint32_t qlim = std::min<uint32_t>(max_q_ext, 3000u);
    uint32_t rlim = std::min<uint32_t>(max_r_ext, qlim + 200u);
    constexpr int BAND_HALF = 48;
    constexpr int W = 2 * BAND_HALF + 1;
    constexpr int32_t NEG_INF = -100000000;
    constexpr int32_t M_BONUS = 20;
    constexpr int32_t MM_PEN = 30;
    constexpr int32_t GO = 40;
    constexpr int32_t GE = 4;
    constexpr int32_t XDROP = 350;

    sc.ensure_dp(qlim, W);
    int32_t* H_prev = sc.H_prev.data();
    int32_t* H_curr = sc.H_curr.data();
    int32_t* F_prev = sc.F_prev.data();
    int32_t* F_curr = sc.F_curr.data();

    for (int b = 0; b < W; ++b) {
        F_prev[b] = NEG_INF;
        H_prev[b] = NEG_INF;
    }
    H_prev[BAND_HALF] = 0;
    sc.bt[BAND_HALF] = 0;
    for (int b = BAND_HALF + 1; b < W; ++b) {
        int j = b - BAND_HALF;
        if (j <= static_cast<int>(rlim)) {
            H_prev[b] = -GO - j * GE;
            sc.bt[b] = 3u | ((j > 1) ? 16u : 0u);
        }
    }

    int32_t best_score = 0;
    uint32_t best_i = 0;
    int best_b = BAND_HALF;

    for (uint32_t i = 1; i <= qlim; ++i) {
        uint8_t qb = (dir_sign > 0) ? q_base[i - 1] : q_base[-static_cast<ptrdiff_t>(i - 1)];
        uint8_t* bt_row = sc.bt.data() + static_cast<size_t>(i) * static_cast<size_t>(W);
        int32_t f_run = NEG_INF;
        int32_t row_max = NEG_INF;

        for (int b = 0; b < W; ++b) {
            int j = static_cast<int>(i) - BAND_HALF + b;
            if (j < 0 || j > static_cast<int>(rlim)) {
                H_curr[b] = NEG_INF;
                F_curr[b] = NEG_INF;
                f_run = NEG_INF;
                continue;
            }
            uint8_t flags = 0;
            int32_t h_val = NEG_INF;
            uint8_t h_src = 1;

            if (j >= 1) {
                int32_t hp = H_prev[b];
                if (hp > NEG_INF / 2) {
                    uint8_t rb = (dir_sign > 0) ? r_base[j - 1] : r_base[-static_cast<ptrdiff_t>(j - 1)];
                    h_val = hp + ((qb == rb && qb < 4u) ? M_BONUS : -MM_PEN);
                    h_src = 1;
                }
            }

            int32_t e_val = NEG_INF;
            if (b + 1 < W) {
                int32_t open_e = H_prev[b + 1] - (GO + GE);
                int32_t ext_e  = F_prev[b + 1] - GE;
                if (ext_e >= open_e) {
                    e_val = ext_e;
                    flags |= 8u;
                } else {
                    e_val = open_e;
                }
                if (e_val > h_val) {
                    h_val = e_val;
                    h_src = 2;
                }
            }
            F_curr[b] = e_val;

            if (b > 0 && j >= 1) {
                int32_t open_f = H_curr[b - 1] - (GO + GE);
                int32_t ext_f  = f_run - GE;
                if (ext_f >= open_f) {
                    f_run = ext_f;
                    flags |= 16u;
                } else {
                    f_run = open_f;
                }
                if (f_run > h_val) {
                    h_val = f_run;
                    h_src = 3;
                }
            } else {
                f_run = NEG_INF;
            }

            H_curr[b] = h_val;
            bt_row[b] = flags | h_src;
            if (h_val > row_max) row_max = h_val;
            if (h_val > best_score) {
                best_score = h_val;
                best_i = i;
                best_b = b;
            }
        }

        std::swap(H_prev, H_curr);
        std::swap(F_prev, F_curr);
        if (row_max < best_score - XDROP) break;
    }

    if (best_i == 0 || best_score <= 0) return 0;

    uint32_t ci = best_i;
    int cb = best_b;
    int state = 0;
    while (ci > 0 || (static_cast<int>(ci) - BAND_HALF + cb) > 0) {
        uint8_t code = sc.bt[static_cast<size_t>(ci) * static_cast<size_t>(W) + static_cast<size_t>(cb)];
        if (state == 0) {
            int src = code & 7;
            if (src == 1 && ci > 0) {
                ext_ops_out.push_back(CigarOp{'M', 1});
                --ci;
            } else if (src == 2 && ci > 0) {
                state = 2;
            } else if (src == 3) {
                state = 3;
            } else {
                break;
            }
        } else if (state == 2) {
            ext_ops_out.push_back(CigarOp{'I', 1});
            bool ext = (code & 8u) != 0;
            --ci;
            ++cb;
            if (!ext) state = 0;
        } else {
            ext_ops_out.push_back(CigarOp{'D', 1});
            bool ext = (code & 16u) != 0;
            --cb;
            if (!ext) state = 0;
        }
    }

    if (dir_sign > 0) {
        std::reverse(ext_ops_out.begin(), ext_ops_out.end());
    }
    size_t write_idx = 0;
    for (size_t idx = 0; idx < ext_ops_out.size(); ++idx) {
        if (write_idx > 0 && ext_ops_out[write_idx - 1].op == ext_ops_out[idx].op) {
            ext_ops_out[write_idx - 1].len += ext_ops_out[idx].len;
        } else {
            ext_ops_out[write_idx++] = ext_ops_out[idx];
        }
    }
    ext_ops_out.resize(write_idx);

    q_used_out = best_i;
    r_used_out = static_cast<uint32_t>(static_cast<int>(best_i) - BAND_HALF + best_b);
    return best_score;
}

} // namespace prism
