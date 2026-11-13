#pragma once

#include "dp_align.hpp"
#include "index.hpp"
#include "reference.hpp"
#include "sam_util.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

namespace prism {

struct FastqSingle {
    std::string name, seq, qual;
};

struct LongAnchor {
    uint32_t rpos;      // start on reference
    uint32_t qpos;      // start on strand-oriented query
    uint32_t contig_id;
    uint16_t weight;    // scaled anchor bonus (e.g., 16..24 per base -> total ~k*20)
    bool is_rev;
};

struct LongChain {
    int32_t score = 0;
    uint32_t q_beg = 0;
    uint32_t q_end = 0;
    uint32_t r_beg = 0;
    uint32_t r_end = 0;
    uint32_t contig_id = 0;
    bool is_rev = false;
    std::vector<uint32_t> anchor_indices; // ascending order in anchors array
};

struct LongWorkerScratch {
    AlignScratch dp;
    std::vector<uint8_t> q_fwd, q_rc;
    std::string s_rc, qual_rc;
    std::vector<SyncmerSeed> seeds;
    std::vector<LongAnchor> raw_anchors, anchors;
    std::vector<int32_t> ch_dp;
    std::vector<int32_t> ch_prev;
    std::vector<uint8_t> ch_used;
    std::vector<CigarOp> full_ops, ext_ops;
};

class LongMapper {
public:
    const Reference& ref_;
    const SyncmerIndex& idx_;
    bool is_hifi_ = false;

    LongMapper(const Reference& ref, const SyncmerIndex& idx, bool is_hifi)
        : ref_(ref), idx_(idx), is_hifi_(is_hifi) {}

    static inline int ilog2_32(uint32_t v) {
        return v ? (31 - __builtin_clz(v)) : 0;
    }

    // Collect anchors with Winnowmap-inspired gap-aware high-frequency rescue.
    void collect_anchors(
        const std::vector<SyncmerSeed>& seeds,
        uint32_t qlen,
        LongWorkerScratch& ws,
        uint32_t& skipped_high_occ_out
    ) const {
        ws.raw_anchors.clear();
        ws.anchors.clear();
        skipped_high_occ_out = 0;
        if (seeds.empty()) return;

        const uint32_t k = static_cast<uint32_t>(idx_.k);
        const uint32_t base_occ_cap = is_hifi_ ? 300u : 400u;
        const uint32_t rescue_occ_cap = 2400u;

        // Track seed density per 512-bp query window to rescue repeat-masked dropouts
        const uint32_t num_win = (qlen >> 9) + 1u;
        std::vector<uint16_t> win_kept(num_win, 0);

        struct SeedMeta {
            uint32_t beg, end, cnt, qpos;
            uint16_t tag;
            uint8_t dir;
        };
        std::vector<SeedMeta> metas;
        metas.reserve(seeds.size());

        for (const auto& sd : seeds) {
            uint32_t beg, end;
            uint16_t tag;
            uint32_t cnt = idx_.bucket_range(sd.canon_kmer, beg, end, tag);
            if (cnt == 0) continue;
            metas.push_back({beg, end, cnt, sd.qpos, tag, sd.dir});
            if (cnt <= base_occ_cap) {
                win_kept[sd.qpos >> 9]++;
            }
        }

        // For sparse 512-bp windows (< 3 seeds), rescue lowest-occ high-frequency seeds up to rescue_occ_cap
        std::vector<uint8_t> take_seed(metas.size(), 0);
        for (size_t i = 0; i < metas.size(); ++i) {
            if (metas[i].cnt <= base_occ_cap) {
                take_seed[i] = 1;
            }
        }
        // metas is ordered by qpos: scan each 512-bp window in O(total metas)
        size_t m_cursor = 0;
        for (uint32_t w = 0; w < num_win; ++w) {
            while (m_cursor < metas.size() && (metas[m_cursor].qpos >> 9) < w) ++m_cursor;
            size_t w_end = m_cursor;
            while (w_end < metas.size() && (metas[w_end].qpos >> 9) == w) ++w_end;
            if (win_kept[w] >= 3 || m_cursor == w_end) {
                m_cursor = w_end;
                continue;
            }
            int added = 0;
            while (added < 3) {
                int best_idx = -1;
                uint32_t best_c = rescue_occ_cap + 1u;
                for (size_t i = m_cursor; i < w_end; ++i) {
                    if (take_seed[i]) continue;
                    if (metas[i].cnt < best_c) {
                        best_c = metas[i].cnt;
                        best_idx = static_cast<int>(i);
                    }
                }
                if (best_idx < 0) break;
                take_seed[best_idx] = 1;
                ++added;
            }
            m_cursor = w_end;
        }

        for (size_t i = 0; i < metas.size(); ++i) {
            const auto& m = metas[i];
            if (!take_seed[i]) {
                skipped_high_occ_out = std::max(skipped_high_occ_out, m.cnt);
                continue;
            }
            // Inverse-log frequency anchor bonus per base (20 for unique, down to 12 for repetitive)
            uint16_t per_base_w = (m.cnt == 1) ? 20
                                : static_cast<uint16_t>(std::max<int>(11, 20 - ilog2_32(m.cnt)));

            idx_.for_each_hit(m.beg, m.end, m.tag, [&](uint32_t val) {
                uint32_t rpos = val >> 1;
                uint8_t rdir = static_cast<uint8_t>(val & 1u);
                bool is_rev = (m.dir != rdir);
                uint32_t qpos_st = is_rev ? (qlen - k - m.qpos) : m.qpos;
                uint32_t cid = ref_.find_contig(rpos);
                ws.raw_anchors.push_back(LongAnchor{rpos, qpos_st, cid, per_base_w, is_rev});
            });
        }

        if (ws.raw_anchors.empty()) return;

        // Coarse diagonal-bin prefilter when raw_anchors is large (> 1024) to strip isolated noise hits in O(N)
        if (ws.raw_anchors.size() > 1024 && qlen >= 600) {
            constexpr uint32_t HT_BITS = 13; // 8192-slot tiny L1 hash sketch
            constexpr uint32_t HT_MASK = (1u << HT_BITS) - 1u;
            uint16_t bin_cnt[1u << HT_BITS] = {0};

            auto diag_hash = [](bool rev, uint32_t cid, int32_t dbin) -> uint32_t {
                uint64_t x = (static_cast<uint64_t>(rev ? 1 : 0) << 48)
                           ^ (static_cast<uint64_t>(cid) << 32)
                           ^ static_cast<uint32_t>(dbin);
                x ^= x >> 23;
                x *= 0x2127599bf4325c37ULL;
                return static_cast<uint32_t>((x ^ (x >> 32)) & HT_MASK);
            };

            for (const auto& a : ws.raw_anchors) {
                int32_t dbin = (static_cast<int32_t>(a.rpos) - static_cast<int32_t>(a.qpos)) >> 10; // 1024-bp bin
                uint32_t h0 = diag_hash(a.is_rev, a.contig_id, dbin);
                if (bin_cnt[h0] < 60000) bin_cnt[h0]++;
            }

            ws.anchors.reserve(ws.raw_anchors.size() / 2);
            for (const auto& a : ws.raw_anchors) {
                int32_t dbin = (static_cast<int32_t>(a.rpos) - static_cast<int32_t>(a.qpos)) >> 10;
                uint32_t c = bin_cnt[diag_hash(a.is_rev, a.contig_id, dbin)]
                           + bin_cnt[diag_hash(a.is_rev, a.contig_id, dbin - 1)]
                           + bin_cnt[diag_hash(a.is_rev, a.contig_id, dbin + 1)];
                if (c >= 2) {
                    ws.anchors.push_back(a);
                }
            }
            if (ws.anchors.size() < 4) {
                ws.anchors = ws.raw_anchors;
            }
        } else {
            ws.anchors = std::move(ws.raw_anchors);
        }

        // Sort anchors by (is_rev, contig_id, rpos, qpos)
        std::sort(ws.anchors.begin(), ws.anchors.end(), [](const LongAnchor& a, const LongAnchor& b) {
            if (a.is_rev != b.is_rev) return a.is_rev < b.is_rev;
            if (a.contig_id != b.contig_id) return a.contig_id < b.contig_id;
            if (a.rpos != b.rpos) return a.rpos < b.rpos;
            return a.qpos < b.qpos;
        });
    }

    // Collinear DP chaining + extraction of primary & competing chains.
    void build_chains(
        uint32_t qlen,
        LongWorkerScratch& ws,
        std::vector<LongChain>& chains_out
    ) const {
        chains_out.clear();
        const size_t n = ws.anchors.size();
        if (n == 0) return;

        const int32_t k = idx_.k;
        const int32_t max_gap = static_cast<int32_t>(std::clamp<uint32_t>(qlen, 6000u, 30000u));
        const double max_drift_frac = is_hifi_ ? 0.08 : 0.16;
        constexpr int MAX_BACK = 72;

        ws.ch_dp.resize(n);
        ws.ch_prev.assign(n, -1);

        for (size_t i = 0; i < n; ++i) {
            const auto& ai = ws.anchors[i];
            int32_t best_sc = k * static_cast<int32_t>(ai.weight);
            int32_t best_p = -1;
            int back_checked = 0;
            int skip_streak = 0;

            for (ptrdiff_t j = static_cast<ptrdiff_t>(i) - 1; j >= 0; --j) {
                const auto& aj = ws.anchors[j];
                if (aj.is_rev != ai.is_rev || aj.contig_id != ai.contig_id) break;
                int32_t dr = static_cast<int32_t>(ai.rpos) - static_cast<int32_t>(aj.rpos);
                if (dr > max_gap) break;
                if (dr == 0) continue;

                int32_t dq = static_cast<int32_t>(ai.qpos) - static_cast<int32_t>(aj.qpos);
                if (dq <= 0 || dq > max_gap) continue;

                int32_t dd = std::abs(dr - dq);
                int32_t max_dd = 80 + static_cast<int32_t>(max_drift_frac * std::max(dq, dr));
                if (dd > max_dd) continue;

                ++back_checked;
                int32_t match_bases = std::min({k, dq, dr});
                int32_t bonus = match_bases * static_cast<int32_t>(ai.weight);

                int32_t gap_pen = 0;
                if (dd > 0) {
                    gap_pen += static_cast<int32_t>(0.18 * k * dd) + 18 * ilog2_32(static_cast<uint32_t>(dd) + 1u);
                }
                gap_pen += std::min(dq, dr) >> 8; // tiny distance preference for tightest predecessor

                int32_t cand = ws.ch_dp[j] + bonus - gap_pen;
                if (cand > best_sc) {
                    best_sc = cand;
                    best_p = static_cast<int32_t>(j);
                    skip_streak = 0;
                } else {
                    ++skip_streak;
                    if (best_p >= 0 && skip_streak >= 8 && back_checked >= 20) break;
                }
                if (back_checked >= MAX_BACK) break;
            }

            ws.ch_dp[i] = best_sc;
            ws.ch_prev[i] = best_p;
        }

        // Order endpoints by score descending and extract greedy anchor-disjoint chains
        std::vector<uint32_t> order(n);
        for (size_t i = 0; i < n; ++i) order[i] = static_cast<uint32_t>(i);
        std::sort(order.begin(), order.end(), [&](uint32_t a, uint32_t b) {
            return ws.ch_dp[a] > ws.ch_dp[b];
        });

        ws.ch_used.assign(n, 0);
        const int32_t min_chain_score = k * 20 * 2; // at least ~2 syncmers

        for (uint32_t end_idx : order) {
            if (ws.ch_used[end_idx] || ws.ch_dp[end_idx] < min_chain_score) continue;

            // Walk back until hitting a used anchor
            std::vector<uint32_t> idxs;
            int32_t cur = static_cast<int32_t>(end_idx);
            while (cur >= 0 && !ws.ch_used[cur]) {
                idxs.push_back(static_cast<uint32_t>(cur));
                cur = ws.ch_prev[cur];
            }
            if (idxs.size() < 2 && qlen >= 400) continue;

            int32_t sub_base = (cur >= 0) ? ws.ch_dp[cur] : 0;
            int32_t net_score = ws.ch_dp[end_idx] - sub_base;
            if (net_score < min_chain_score) continue;

            for (uint32_t u : idxs) ws.ch_used[u] = 1;
            std::reverse(idxs.begin(), idxs.end());

            const auto& first_a = ws.anchors[idxs.front()];
            const auto& last_a = ws.anchors[idxs.back()];

            LongChain lc;
            lc.score = net_score;
            lc.q_beg = first_a.qpos;
            lc.q_end = last_a.qpos + static_cast<uint32_t>(k);
            lc.r_beg = first_a.rpos;
            lc.r_end = last_a.rpos + static_cast<uint32_t>(k);
            lc.contig_id = first_a.contig_id;
            lc.is_rev = first_a.is_rev;
            lc.anchor_indices = std::move(idxs);
            chains_out.push_back(std::move(lc));

            if (chains_out.size() >= 12) break;
        }

        // Stitch collinear co-located sub-chains split by structural indels / TE insertions (up to 15 kb)
        // so primary record spans the entire donor read locus instead of losing IoU < 0.5 to splitting!
        if (chains_out.size() >= 2) {
            bool merged_any = true;
            while (merged_any) {
                merged_any = false;
                for (size_t i = 0; i < chains_out.size() && !merged_any; ++i) {
                    for (size_t j = 0; j < chains_out.size(); ++j) {
                        if (i == j) continue;
                        const auto& L = chains_out[i];
                        const auto& R = chains_out[j];
                        if (L.contig_id != R.contig_id || L.is_rev != R.is_rev) continue;
                        if (R.q_beg + static_cast<uint32_t>(k) < L.q_end) continue;
                        if (R.r_beg + static_cast<uint32_t>(k) < L.r_end) continue;
                        int32_t dq_g = static_cast<int32_t>(R.q_beg) - static_cast<int32_t>(L.q_end);
                        int32_t dr_g = static_cast<int32_t>(R.r_beg) - static_cast<int32_t>(L.r_end);
                        if (dq_g > 18000 || dr_g > 25000 || std::abs(dr_g - dq_g) > 16000) continue;
                        int32_t pen = 80 + 70 * ilog2_32(static_cast<uint32_t>(std::abs(dr_g - dq_g)) + 1u);
                        if (std::min(L.score, R.score) > pen) {
                            chains_out[i].score = L.score + R.score - pen;
                            chains_out[i].q_end = R.q_end;
                            chains_out[i].r_end = R.r_end;
                            chains_out[i].anchor_indices.insert(
                                chains_out[i].anchor_indices.end(),
                                R.anchor_indices.begin(), R.anchor_indices.end()
                            );
                            chains_out.erase(chains_out.begin() + static_cast<ptrdiff_t>(j));
                            merged_any = true;
                            break;
                        }
                    }
                }
            }
        }

        std::sort(chains_out.begin(), chains_out.end(), [](const LongChain& a, const LongChain& b) {
            return a.score > b.score;
        });
    }

    // Extend a chain across all internal anchor gaps + X-drop ends into a full base-level alignment.
    bool align_chain_full(
        const LongChain& ch,
        const uint8_t* qseq,
        uint32_t qlen,
        LongWorkerScratch& ws,
        AlignResult& out
    ) const {
        if (ch.anchor_indices.empty()) return false;
        const uint32_t k = static_cast<uint32_t>(idx_.k);
        const Contig& ctg = ref_.contigs[ch.contig_id];
        const uint32_t ctg_start = ctg.global_start;
        const uint32_t ctg_end = ctg.global_start + ctg.length;
        const uint8_t* rbase = ref_.seq.data();

        ws.full_ops.clear();
        auto push_op = [&](char op, uint32_t len) {
            if (len == 0) return;
            if (!ws.full_ops.empty() && ws.full_ops.back().op == op) {
                ws.full_ops.back().len += len;
            } else {
                ws.full_ops.push_back(CigarOp{op, len});
            }
        };

        const auto& a0 = ws.anchors[ch.anchor_indices[0]];
        uint32_t gpos_start = a0.rpos;
        uint32_t left_clip = a0.qpos;
        int32_t total_score = 0;

        // 1. Left end X-drop extension if a0.qpos > 0 and space before a0.rpos on contig
        if (a0.qpos > 0 && a0.rpos > ctg_start) {
            uint32_t max_q = a0.qpos;
            uint32_t max_r = a0.rpos - ctg_start;
            uint32_t q_used = 0, r_used = 0;
            int32_t l_sc = banded_xdrop_end(
                qseq + a0.qpos - 1, max_q,
                rbase + a0.rpos - 1, max_r,
                -1, ws.dp, q_used, r_used, ws.ext_ops
            );
            if (l_sc > 0 && q_used > 0) {
                gpos_start = a0.rpos - r_used;
                left_clip = a0.qpos - q_used;
                total_score += l_sc;
                for (const auto& op : ws.ext_ops) push_op(op.op, op.len);
            }
        }

        // 2. Walk anchor-by-anchor and align gaps
        uint32_t cur_q = a0.qpos;
        uint32_t cur_r = a0.rpos;
        push_op('M', k);
        total_score += static_cast<int32_t>(k) * 20;
        cur_q += k;
        cur_r += k;

        for (size_t idx_i = 1; idx_i < ch.anchor_indices.size(); ++idx_i) {
            const auto& an = ws.anchors[ch.anchor_indices[idx_i]];
            // Handle overlapping anchors cleanly
            if (an.qpos < cur_q || an.rpos < cur_r) {
                int32_t dq_ov = static_cast<int32_t>(an.qpos) - static_cast<int32_t>(cur_q - k);
                int32_t dr_ov = static_cast<int32_t>(an.rpos) - static_cast<int32_t>(cur_r - k);
                if (dq_ov == dr_ov && an.qpos + k > cur_q) {
                    uint32_t extra = (an.qpos + k) - cur_q;
                    push_op('M', extra);
                    total_score += static_cast<int32_t>(extra) * 20;
                    cur_q += extra;
                    cur_r += extra;
                    continue;
                }
                // Trim previous 'M' back so we have non-negative gap to (an.qpos, an.rpos)
                uint32_t trim_q = (cur_q > an.qpos) ? (cur_q - an.qpos) : 0u;
                uint32_t trim_r = (cur_r > an.rpos) ? (cur_r - an.rpos) : 0u;
                uint32_t trim = std::max(trim_q, trim_r);
                if (!ws.full_ops.empty() && ws.full_ops.back().op == 'M' && ws.full_ops.back().len > trim) {
                    ws.full_ops.back().len -= trim;
                    cur_q -= trim;
                    cur_r -= trim;
                    total_score -= static_cast<int32_t>(trim) * 20;
                } else {
                    continue;
                }
            }

            uint32_t dq = an.qpos - cur_q;
            uint32_t dr = an.rpos - cur_r;
            total_score += banded_global_gap(qseq + cur_q, dq, rbase + cur_r, dr, ws.dp, ws.full_ops);
            cur_q = an.qpos;
            cur_r = an.rpos;

            push_op('M', k);
            total_score += static_cast<int32_t>(k) * 20;
            cur_q += k;
            cur_r += k;
        }

        // 3. Right end X-drop extension if cur_q < qlen and cur_r < ctg_end
        uint32_t right_clip = qlen - cur_q;
        if (cur_q < qlen && cur_r < ctg_end) {
            uint32_t max_q = qlen - cur_q;
            uint32_t max_r = ctg_end - cur_r;
            uint32_t q_used = 0, r_used = 0;
            int32_t r_sc = banded_xdrop_end(
                qseq + cur_q, max_q,
                rbase + cur_r, max_r,
                +1, ws.dp, q_used, r_used, ws.ext_ops
            );
            if (r_sc > 0 && q_used > 0) {
                right_clip = (qlen - cur_q) - q_used;
                total_score += r_sc;
                for (const auto& op : ws.ext_ops) push_op(op.op, op.len);
            }
        }

        uint32_t rspan = 0;
        if (!finalize_cigar(ctg, gpos_start, qlen, left_clip, right_clip, ws.full_ops, out.cigar, rspan)) {
            return false;
        }

        out.valid = true;
        out.score = total_score;
        out.std_score = total_score;
        out.gpos = gpos_start;
        out.ref_span = rspan;
        out.left_clip = left_clip;
        out.right_clip = right_clip;
        out.contig_id = ch.contig_id;
        out.is_rev = ch.is_rev;
        return true;
    }

    static uint8_t compute_long_mapq(
        const AlignResult& primary,
        const LongChain& c1,
        const std::vector<LongChain>& chains,
        int32_t second_aln_score,
        uint32_t qlen,
        uint32_t skipped_high_occ
    ) {
        if (!primary.valid || c1.score <= 0) return 0;

        // Find best competing chain that overlaps primary chain's query span by >= 20%
        int32_t best_sub_chain = 0;
        int num_close_ties = 0;
        uint32_t q_span1 = std::max<uint32_t>(1u, c1.q_end - c1.q_beg);

        for (size_t i = 1; i < chains.size(); ++i) {
            const auto& ci = chains[i];
            // Skip redundant overlap at same locus
            if (ci.contig_id == c1.contig_id && ci.is_rev == c1.is_rev) {
                uint32_t ov_r = (std::min(c1.r_end, ci.r_end) > std::max(c1.r_beg, ci.r_beg))
                              ? (std::min(c1.r_end, ci.r_end) - std::max(c1.r_beg, ci.r_beg)) : 0u;
                if (ov_r * 2u >= std::min(c1.r_end - c1.r_beg, ci.r_end - ci.r_beg)) continue;
            }
            uint32_t ov_q = (std::min(c1.q_end, ci.q_end) > std::max(c1.q_beg, ci.q_beg))
                          ? (std::min(c1.q_end, ci.q_end) - std::max(c1.q_beg, ci.q_beg)) : 0u;
            if (ov_q * 5u >= q_span1) {
                if (ci.score > best_sub_chain) best_sub_chain = ci.score;
                if (ci.score * 100 >= c1.score * 98) ++num_close_ties;
            }
        }

        // Combine chain ratio and base-level alignment score difference when top-2 were base-aligned
        double f_sub = static_cast<double>(best_sub_chain) / static_cast<double>(c1.score);
        if (second_aln_score > 0 && primary.score > 0) {
            double aln_ratio = static_cast<double>(second_aln_score) / static_cast<double>(primary.score);
            // Weight base-level alignment ratio more heavily because it resolves SNPs between repeat copies!
            f_sub = 0.25 * f_sub + 0.75 * aln_ratio;
        }
        f_sub = std::clamp(f_sub, 0.0, 1.0);

        double aligned_cov = static_cast<double>(qlen - primary.left_clip - primary.right_clip)
                           / static_cast<double>(std::max<uint32_t>(1u, qlen));

        int mapq = 0;
        if (f_sub >= 0.999) {
            // Exact/near-exact tie: differentiate 2-copy (MAPQ 3) vs multi-copy (MAPQ 0..2)
            if (num_close_ties <= 1) mapq = 3;
            else if (num_close_ties == 2) mapq = 2;
            else if (num_close_ties <= 4) mapq = 1;
            else mapq = 0;
        } else {
            double anchor_scale = std::clamp(std::sqrt(static_cast<double>(c1.anchor_indices.size()) / 6.0), 0.5, 2.5);
            double raw_q = 45.0 * (1.0 - f_sub) * anchor_scale * std::min(1.0, aligned_cov + 0.15);
            if (second_aln_score > 0 && primary.score > second_aln_score) {
                // Direct log-likelihood boost from base-level SNP differences across kilobases
                double diff_phred = static_cast<double>(primary.score - second_aln_score) / 4.8;
                raw_q = std::max(raw_q, std::min(60.0, 3.0 + diff_phred));
            }
            mapq = static_cast<int>(std::lround(raw_q));
        }

        // Penalize partial alignments (< 55% of read aligned risks IoU < 0.5!)
        if (aligned_cov < 0.55) {
            mapq = std::min(mapq, static_cast<int>(std::lround(20.0 * aligned_cov)));
        } else if (aligned_cov < 0.75) {
            mapq = std::min(mapq, 35);
        }
        if (skipped_high_occ > 3000 && best_sub_chain == 0 && c1.anchor_indices.size() < 8) {
            mapq = std::min(mapq, 10);
        }

        return static_cast<uint8_t>(std::clamp(mapq, 0, 60));
    }

    void map_read(
        const FastqSingle& rd,
        LongWorkerScratch& ws,
        std::string& sam_out
    ) const {
        const uint32_t qlen = static_cast<uint32_t>(rd.seq.size());
        if (qlen < static_cast<uint32_t>(idx_.k)) {
            emit_long_unmapped(rd, sam_out);
            return;
        }

        IlluminaMapper::encode_read_both(rd.seq, rd.qual, ws.q_fwd, ws.q_rc, ws.s_rc, ws.qual_rc);
        idx_.extract_read_syncmers(ws.q_fwd.data(), qlen, ws.seeds);

        uint32_t skipped_occ = 0;
        collect_anchors(ws.seeds, qlen, ws, skipped_occ);

        std::vector<LongChain> chains;
        build_chains(qlen, ws, chains);

        if (chains.empty()) {
            emit_long_unmapped(rd, sam_out);
            return;
        }

        // Align primary chain
        AlignResult best_aln;
        const uint8_t* q1_seq = chains[0].is_rev ? ws.q_rc.data() : ws.q_fwd.data();
        bool ok1 = align_chain_full(chains[0], q1_seq, qlen, ws, best_aln);

        // If runner-up chain is close (>= 82% of primary chain score) and overlaps primary query span,
        // align it too to break repeat ties using base-level SNPs!
        int32_t second_aln_score = -1;
        size_t chosen_chain_idx = 0;

        if (chains.size() >= 2) {
            uint32_t q_span1 = std::max<uint32_t>(1u, chains[0].q_end - chains[0].q_beg);
            for (size_t cidx = 1; cidx < std::min<size_t>(3, chains.size()); ++cidx) {
                if (chains[cidx].score * 100 < chains[0].score * 82) break;
                uint32_t ov_q = (std::min(chains[0].q_end, chains[cidx].q_end) > std::max(chains[0].q_beg, chains[cidx].q_beg))
                              ? (std::min(chains[0].q_end, chains[cidx].q_end) - std::max(chains[0].q_beg, chains[cidx].q_beg)) : 0u;
                if (ov_q * 4u < q_span1) continue;

                AlignResult alt_aln;
                const uint8_t* qa_seq = chains[cidx].is_rev ? ws.q_rc.data() : ws.q_fwd.data();
                if (align_chain_full(chains[cidx], qa_seq, qlen, ws, alt_aln)) {
                    if (!ok1 || alt_aln.score > best_aln.score) {
                        if (ok1) second_aln_score = std::max(second_aln_score, best_aln.score);
                        best_aln = std::move(alt_aln);
                        chosen_chain_idx = cidx;
                        ok1 = true;
                    } else {
                        second_aln_score = std::max(second_aln_score, alt_aln.score);
                    }
                }
            }
        }

        if (!ok1 || !best_aln.valid) {
            emit_long_unmapped(rd, sam_out);
            return;
        }

        if (chosen_chain_idx != 0) {
            std::swap(chains[0], chains[chosen_chain_idx]);
        }

        uint8_t mapq = compute_long_mapq(best_aln, chains[0], chains, second_aln_score, qlen, skipped_occ);

        // Emit single-end primary SAM record (no 0x40 / 0x80 flags)
        uint16_t flag = best_aln.is_rev ? 0x10u : 0x0u;
        const Contig& ctg = ref_.contigs[best_aln.contig_id];
        uint32_t pos1 = (best_aln.gpos - ctg.global_start) + 1u;

        sam_out.append(rd.name);
        sam_out.push_back('\t');
        append_uint(sam_out, flag);
        sam_out.push_back('\t');
        sam_out.append(ctg.name);
        sam_out.push_back('\t');
        append_uint(sam_out, pos1);
        sam_out.push_back('\t');
        append_uint(sam_out, mapq);
        sam_out.push_back('\t');
        sam_out.append(best_aln.cigar);
        sam_out.append("\t*\t0\t0\t");
        const std::string& s_use = best_aln.is_rev ? ws.s_rc : rd.seq;
        const std::string& q_use = best_aln.is_rev ? ws.qual_rc : (rd.qual.size() == rd.seq.size() ? rd.qual : "*");
        sam_out.append(s_use);
        sam_out.push_back('\t');
        sam_out.append(q_use);
        sam_out.push_back('\n');
    }

    static void emit_long_unmapped(const FastqSingle& rd, std::string& sam_out) {
        sam_out.append(rd.name);
        sam_out.append("\t4\t*\t0\t0\t*\t*\t0\t0\t");
        sam_out.append(rd.seq);
        sam_out.push_back('\t');
        sam_out.append(rd.qual.size() == rd.seq.size() ? rd.qual : "*");
        sam_out.push_back('\n');
    }
};

} // namespace prism
