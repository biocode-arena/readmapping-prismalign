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

struct FastqPair {
    std::string name1, seq1, qual1;
    std::string name2, seq2, qual2;
};

struct InsertStats {
    double mean = 360.0;
    double sd = 100.0;
    int32_t min_ins = 60;
    int32_t max_ins = 1000;
    bool calibrated = false;
};

struct SeedCluster {
    int64_t est_gpos = 0;
    uint32_t coverage = 0;
    uint32_t raw_hits = 0;
    uint32_t pair_bonus = 0;
    bool is_rev = false;
};

struct ScreenedCand {
    int64_t est_gpos = 0;
    uint32_t ed = 0;
    uint32_t coverage = 0;
    uint32_t pair_bonus = 0;
    bool is_rev = false;
};

struct ConcordantSeedPair {
    uint32_t i1;
    uint32_t i2;
    uint32_t joint_cov;
    uint32_t ed_sum;
};

struct IlluminaWorkerScratch {
    AlignScratch dp;
    MyersPattern pat1_fwd, pat1_rc, pat2_fwd, pat2_rc;
    std::vector<uint8_t> q1_fwd, q1_rc, q2_fwd, q2_rc;
    std::string s1_rc, q1_qual_rc, s2_rc, q2_qual_rc;
    std::vector<SyncmerSeed> seeds1, seeds2, rescue_seeds;

    struct SeedLookup {
        uint32_t beg;
        uint32_t end;
        uint32_t cnt;
        uint32_t qpos;
        uint16_t tag;
        uint8_t dir;
    };
    std::vector<SeedLookup> look1, look2;

    struct RawHit {
        int64_t sort_key;
        int64_t est_gpos;
        uint32_t qpos;
        uint16_t weight;
        bool is_rev;
    };
    std::vector<RawHit> hits1, hits2;
    std::vector<SeedCluster> clus1, clus2, sorted_clus, rescue_clus;
    std::vector<ConcordantSeedPair> conc_pairs;
    std::vector<int32_t> cache_ed1, cache_ed2;
    std::vector<int64_t> cache_pos1, cache_pos2;
    std::vector<ScreenedCand> screened;
    std::vector<AlignResult> aln1, aln2, rescue_aln;
};

class IlluminaMapper {
public:
    const Reference& ref_;
    const SyncmerIndex& idx_;
    InsertStats ins_;

    IlluminaMapper(const Reference& ref, const SyncmerIndex& idx)
        : ref_(ref), idx_(idx) {}

    static inline void encode_read_both(
        const std::string& seq,
        const std::string& qual,
        std::vector<uint8_t>& q_fwd,
        std::vector<uint8_t>& q_rc,
        std::string& s_rc,
        std::string& qual_rc
    ) {
        const size_t n = seq.size();
        q_fwd.resize(n);
        q_rc.resize(n);
        for (size_t i = 0; i < n; ++i) {
            uint8_t b = Reference::encode_base(static_cast<uint8_t>(seq[i]));
            q_fwd[i] = b;
            q_rc[n - 1 - i] = (b < 4u) ? static_cast<uint8_t>(3u ^ b) : 4u;
        }
        make_rc_seq_qual(seq, qual, s_rc, qual_rc);
    }

    uint32_t prepare_seed_lookups(
        const std::vector<SyncmerSeed>& seeds,
        std::vector<IlluminaWorkerScratch::SeedLookup>& lookups
    ) const {
        lookups.clear();
        for (const auto& sd : seeds) {
            uint32_t beg, end;
            uint16_t tag;
            uint32_t cnt = idx_.bucket_range(sd.canon_kmer, beg, end, tag);
            if (cnt == 0) continue;
            lookups.push_back({beg, end, cnt, sd.qpos, tag, sd.dir});
        }
        if (lookups.empty()) return 0u;

        for (size_t i = 1; i < lookups.size(); ++i) {
            auto key = lookups[i];
            size_t j = i;
            while (j > 0 && lookups[j - 1].cnt > key.cnt) {
                lookups[j] = lookups[j - 1];
                --j;
            }
            lookups[j] = key;
        }
        return lookups[0].cnt;
    }

    void expand_lookups_to_clusters(
        const std::vector<IlluminaWorkerScratch::SeedLookup>& lookups,
        uint32_t qlen,
        uint32_t hit_budget,
        uint32_t max_seed_occ,
        std::vector<IlluminaWorkerScratch::RawHit>& hits,
        std::vector<SeedCluster>& clusters,
        uint32_t& skipped_occ_max_out
    ) const {
        hits.clear();
        clusters.clear();
        skipped_occ_max_out = 0;
        if (lookups.empty()) return;

        uint32_t used_hits = 0;
        const int32_t k = idx_.k;
        constexpr int64_t BIAS = (1LL << 30);

        for (size_t idx_s = 0; idx_s < lookups.size(); ++idx_s) {
            const auto& lk = lookups[idx_s];
            if (lk.cnt > max_seed_occ && !hits.empty()) {
                skipped_occ_max_out = std::max(skipped_occ_max_out, lk.cnt);
                break;
            }
            if (used_hits >= hit_budget && idx_s >= 8) {
                skipped_occ_max_out = std::max(skipped_occ_max_out, lk.cnt);
                break;
            }

            uint16_t w = (lk.cnt == 1) ? 16 : (lk.cnt <= 4 ? 13 : (lk.cnt <= 32 ? 10 : (lk.cnt <= 256 ? 8 : 6)));
            uint32_t emitted_this_seed = 0;
            uint32_t cap_this_seed = (hits.empty()) ? std::min<uint32_t>(lk.cnt, 1024u) : max_seed_occ;

            idx_.for_each_hit(lk.beg, lk.end, lk.tag, [&](uint32_t val) {
                if (emitted_this_seed >= cap_this_seed) {
                    skipped_occ_max_out = std::max(skipped_occ_max_out, lk.cnt);
                    return;
                }
                ++emitted_this_seed;
                uint32_t rpos = val >> 1;
                uint8_t rdir = static_cast<uint8_t>(val & 1u);
                bool is_rev = (lk.dir != rdir);
                uint32_t qpos_strand = is_rev ? (qlen - static_cast<uint32_t>(k) - lk.qpos) : lk.qpos;
                int64_t est_gpos = static_cast<int64_t>(rpos) - static_cast<int64_t>(qpos_strand);
                int64_t skey = (static_cast<int64_t>(is_rev ? 1 : 0) << 36) | ((est_gpos + BIAS) & ((1LL << 35) - 1LL));
                hits.push_back({skey, est_gpos, qpos_strand, w, is_rev});
            });
            used_hits += emitted_this_seed;
        }

        if (hits.empty()) return;

        std::sort(hits.begin(), hits.end(), [](const auto& a, const auto& b) {
            if (a.sort_key != b.sort_key) return a.sort_key < b.sort_key;
            return a.qpos < b.qpos;
        });

        constexpr int64_t DIAG_TOL = 16;
        size_t i = 0;
        const size_t nh = hits.size();
        while (i < nh) {
            size_t j = i + 1;
            int64_t sum_pos = hits[i].est_gpos * hits[i].weight;
            uint32_t sum_w = hits[i].weight;
            while (j < nh && hits[j].is_rev == hits[i].is_rev &&
                   (hits[j].est_gpos - hits[j - 1].est_gpos) <= DIAG_TOL &&
                   (hits[j].est_gpos - hits[i].est_gpos) <= 28) {
                sum_pos += hits[j].est_gpos * hits[j].weight;
                sum_w += hits[j].weight;
                ++j;
            }

            if (j - i > 1) {
                std::sort(hits.begin() + static_cast<ptrdiff_t>(i),
                          hits.begin() + static_cast<ptrdiff_t>(j),
                          [](const auto& a, const auto& b) { return a.qpos < b.qpos; });
            }
            uint32_t cov = 0;
            int32_t last_end = -100;
            for (size_t u = i; u < j; ++u) {
                int32_t qs = static_cast<int32_t>(hits[u].qpos);
                int32_t qe = qs + k;
                int32_t add = std::max(0, qe - std::max(qs, last_end));
                cov += static_cast<uint32_t>(add) * hits[u].weight;
                if (qe > last_end) last_end = qe;
            }

            int64_t center_gpos = sum_pos / static_cast<int64_t>(sum_w);
            clusters.push_back(SeedCluster{
                center_gpos,
                cov,
                static_cast<uint32_t>(j - i),
                0u,
                hits[i].is_rev
            });
            i = j;
        }
    }

    inline void collect_clusters(
        const std::vector<SyncmerSeed>& seeds,
        uint32_t qlen,
        uint32_t hit_budget,
        uint32_t max_seed_occ,
        std::vector<IlluminaWorkerScratch::SeedLookup>& lookups,
        std::vector<IlluminaWorkerScratch::RawHit>& hits,
        std::vector<SeedCluster>& clusters,
        uint32_t& min_occ_out,
        uint32_t& skipped_occ_max_out
    ) const {
        min_occ_out = prepare_seed_lookups(seeds, lookups);
        expand_lookups_to_clusters(lookups, qlen, hit_budget, max_seed_occ, hits, clusters, skipped_occ_max_out);
    }

    // Two-pointer O(M1 + M2) concordant pair finder + cluster booster.
    void find_concordant_clusters(
        std::vector<SeedCluster>& c1,
        uint32_t qlen1,
        std::vector<SeedCluster>& c2,
        uint32_t qlen2,
        std::vector<ConcordantSeedPair>& out_pairs
    ) const {
        out_pairs.clear();
        if (c1.empty() || c2.empty()) return;
        const int64_t lo_span = std::max<int64_t>(30, ins_.min_ins - 80);
        const int64_t hi_span = ins_.max_ins + 120;

        size_t split1 = 0;
        while (split1 < c1.size() && !c1[split1].is_rev) ++split1;
        size_t split2 = 0;
        while (split2 < c2.size() && !c2[split2].is_rev) ++split2;

        // Mate 1 forward, Mate 2 reverse
        {
            size_t r = split2;
            for (size_t i = 0; i < split1; ++i) {
                int64_t p1 = c1[i].est_gpos;
                while (r < c2.size() && (c2[r].est_gpos + static_cast<int64_t>(qlen2) - p1) < lo_span) {
                    ++r;
                }
                for (size_t u = r; u < c2.size(); ++u) {
                    int64_t span = c2[u].est_gpos + static_cast<int64_t>(qlen2) - p1;
                    if (span > hi_span) break;
                    c1[i].pair_bonus = std::max(c1[i].pair_bonus, c2[u].coverage + 400u);
                    c2[u].pair_bonus = std::max(c2[u].pair_bonus, c1[i].coverage + 400u);
                    out_pairs.push_back(ConcordantSeedPair{
                        static_cast<uint32_t>(i),
                        static_cast<uint32_t>(u),
                        c1[i].coverage + c2[u].coverage,
                        0u
                    });
                }
            }
        }

        // Mate 2 forward, Mate 1 reverse
        {
            size_t r = split1;
            for (size_t i = 0; i < split2; ++i) {
                int64_t p2 = c2[i].est_gpos;
                while (r < c1.size() && (c1[r].est_gpos + static_cast<int64_t>(qlen1) - p2) < lo_span) {
                    ++r;
                }
                for (size_t u = r; u < c1.size(); ++u) {
                    int64_t span = c1[u].est_gpos + static_cast<int64_t>(qlen1) - p2;
                    if (span > hi_span) break;
                    c2[i].pair_bonus = std::max(c2[i].pair_bonus, c1[u].coverage + 400u);
                    c1[u].pair_bonus = std::max(c1[u].pair_bonus, c2[i].coverage + 400u);
                    out_pairs.push_back(ConcordantSeedPair{
                        static_cast<uint32_t>(u),
                        static_cast<uint32_t>(i),
                        c1[u].coverage + c2[i].coverage,
                        0u
                    });
                }
            }
        }
    }

    inline uint32_t eval_cluster_ed(
        const SeedCluster& cl,
        const uint8_t* q_fwd,
        const MyersPattern& pat_fwd,
        const uint8_t* q_rc,
        const MyersPattern& pat_rc,
        uint32_t qlen,
        AlignScratch& dp,
        int64_t& refined_pos_out
    ) const {
        refined_pos_out = cl.est_gpos;
        const uint8_t* qseq = cl.is_rev ? q_rc : q_fwd;
        const size_t rsize = ref_.seq.size();
        if (cl.est_gpos >= static_cast<int64_t>(Reference::PAD / 2) &&
            cl.est_gpos + qlen + Reference::PAD / 2 <= static_cast<int64_t>(rsize)) {
            const uint8_t* rp = ref_.seq.data() + cl.est_gpos;
            uint32_t mm = 0;
            for (uint32_t u = 0; u < qlen; ++u) {
                mm += (qseq[u] != rp[u] || qseq[u] >= 4u);
                if (mm > 1u) break;
            }
            if (mm <= 1u) return mm;
        }
        const MyersPattern& pat = cl.is_rev ? pat_rc : pat_fwd;
        uint32_t w0 = static_cast<uint32_t>(std::max<int64_t>(0, cl.est_gpos - 16));
        uint32_t w1 = static_cast<uint32_t>(std::min<int64_t>(rsize, cl.est_gpos + qlen + 16));
        uint32_t sec_ed = qlen;
        return myers_scan_pattern(ref_, w0, w1, pat, dp, refined_pos_out, sec_ed);
    }

    inline bool materialize_alignment(
        int64_t refined_pos,
        bool is_rev,
        uint32_t ed,
        const uint8_t* q_fwd,
        const char* qual_fwd,
        const uint8_t* q_rc,
        const char* qual_rc,
        uint32_t qlen,
        AlignScratch& dp,
        AlignResult& out
    ) const {
        const uint8_t* qseq = is_rev ? q_rc : q_fwd;
        const char* qqual = is_rev ? qual_rc : qual_fwd;
        bool ok = false;
        if (refined_pos >= 0) {
            ok = try_fast_ungapped(
                ref_, static_cast<uint32_t>(refined_pos),
                qseq, qqual, qlen, is_rev, 18, static_cast<int>(ed), out, dp.ops
            );
        }
        if (!ok) {
            int band = std::clamp<int>(static_cast<int>(ed) + 6, 6, 26);
            ok = banded_align_short(ref_, refined_pos, qseq, qqual, qlen, is_rev, band, dp, out);
        }
        return ok && out.score >= static_cast<int32_t>(qlen) * 5;
    }

    static inline void add_unique_aln(std::vector<AlignResult>& list, AlignResult&& ar) {
        for (auto& prev : list) {
            if (prev.is_rev == ar.is_rev && prev.contig_id == ar.contig_id &&
                std::abs(static_cast<int64_t>(prev.gpos) - static_cast<int64_t>(ar.gpos)) <= 20) {
                if (ar.score > prev.score) prev = std::move(ar);
                return;
            }
        }
        list.push_back(std::move(ar));
    }

    void align_clusters(
        const std::vector<SeedCluster>& clusters,
        const uint8_t* q_fwd,
        const char* qual_fwd,
        const MyersPattern& pat_fwd,
        const uint8_t* q_rc,
        const char* qual_rc,
        const MyersPattern& pat_rc,
        uint32_t qlen,
        size_t max_screen,
        size_t max_dp,
        IlluminaWorkerScratch& ws,
        std::vector<AlignResult>& out_alns,
        uint32_t& best_unaligned_cov_out,
        uint32_t& total_ed_ties_out
    ) const {
        out_alns.clear();
        best_unaligned_cov_out = 0;
        total_ed_ties_out = 0;
        if (clusters.empty() || qlen == 0) return;

        ws.sorted_clus = clusters;
        std::sort(ws.sorted_clus.begin(), ws.sorted_clus.end(), [](const SeedCluster& a, const SeedCluster& b) {
            return (a.coverage + a.pair_bonus) > (b.coverage + b.pair_bonus);
        });

        ws.screened.clear();
        uint32_t min_ed = qlen;
        const uint32_t top_hits = ws.sorted_clus[0].raw_hits;

        for (size_t i = 0; i < ws.sorted_clus.size(); ++i) {
            const auto& cl = ws.sorted_clus[i];
            if (i >= max_screen) {
                best_unaligned_cov_out = std::max(best_unaligned_cov_out, cl.coverage);
                break;
            }
            if (i >= 6 && cl.pair_bonus == 0 && min_ed <= 4 &&
                ((cl.raw_hits == 1 && top_hits >= 4) || cl.coverage * 4u < ws.sorted_clus[0].coverage)) {
                best_unaligned_cov_out = std::max(best_unaligned_cov_out, cl.coverage);
                break;
            }

            int64_t refined_pos = cl.est_gpos;
            uint32_t ed = eval_cluster_ed(cl, q_fwd, pat_fwd, q_rc, pat_rc, qlen, ws.dp, refined_pos);
            if (ed > qlen / 3u + 4u) continue;
            if (ed < min_ed) min_ed = ed;

            bool dup = false;
            for (auto& prev : ws.screened) {
                if (prev.is_rev == cl.is_rev && std::abs(prev.est_gpos - refined_pos) <= 20) {
                    if (ed < prev.ed || (ed == prev.ed && cl.pair_bonus > prev.pair_bonus)) {
                        prev.est_gpos = refined_pos;
                        prev.ed = ed;
                        prev.coverage = std::max(prev.coverage, cl.coverage);
                        prev.pair_bonus = std::max(prev.pair_bonus, cl.pair_bonus);
                    }
                    dup = true;
                    break;
                }
            }
            if (!dup) {
                ws.screened.push_back(ScreenedCand{refined_pos, ed, cl.coverage, cl.pair_bonus, cl.is_rev});
            }
        }

        if (ws.screened.empty()) return;

        std::sort(ws.screened.begin(), ws.screened.end(), [min_ed](const ScreenedCand& a, const ScreenedCand& b) {
            bool ap = (a.pair_bonus > 0 && a.ed <= min_ed + 8u);
            bool bp = (b.pair_bonus > 0 && b.ed <= min_ed + 8u);
            if (ap != bp) return ap > bp;
            if (a.ed != b.ed) return a.ed < b.ed;
            return (a.pair_bonus + a.coverage) > (b.pair_bonus + b.coverage);
        });

        for (const auto& sc_c : ws.screened) {
            if (sc_c.ed == min_ed) ++total_ed_ties_out;
        }

        size_t dp_done = 0;
        for (size_t i = 0; i < ws.screened.size(); ++i) {
            const auto& sc_c = ws.screened[i];
            uint32_t max_allow_ed = (sc_c.pair_bonus > 0) ? (min_ed + 8u) : (min_ed + 5u);
            if (sc_c.ed > max_allow_ed) continue;
            if (dp_done >= max_dp) {
                best_unaligned_cov_out = std::max(best_unaligned_cov_out, sc_c.coverage);
                break;
            }
            ++dp_done;

            AlignResult ar;
            if (materialize_alignment(sc_c.est_gpos, sc_c.is_rev, sc_c.ed,
                                      q_fwd, qual_fwd, q_rc, qual_rc, qlen, ws.dp, ar)) {
                add_unique_aln(out_alns, std::move(ar));
            }
        }

        std::sort(out_alns.begin(), out_alns.end(), [](const AlignResult& a, const AlignResult& b) {
            return a.score > b.score;
        });
    }

    bool try_mate_rescue(
        const AlignResult& anchor,
        const uint8_t* mate_fwd,
        const char* mate_qual_fwd,
        const MyersPattern& mate_pat_fwd,
        const uint8_t* mate_rc,
        const char* mate_qual_rc,
        const MyersPattern& mate_pat_rc,
        uint32_t mate_len,
        IlluminaWorkerScratch& ws,
        AlignResult& rescued_out,
        uint32_t& tandem_ed_gap_out
    ) const {
        tandem_ed_gap_out = 100;
        const Contig& ctg = ref_.contigs[anchor.contig_id];
        const uint32_t ctg_start = ctg.global_start;
        const uint32_t ctg_end = ctg.global_start + ctg.length;

        bool want_rev = !anchor.is_rev;
        int64_t w_beg = 0, w_end = 0;
        if (!anchor.is_rev) {
            w_beg = static_cast<int64_t>(anchor.gpos) + std::max<int32_t>(0, ins_.min_ins - static_cast<int32_t>(mate_len) - 8);
            w_end = static_cast<int64_t>(anchor.gpos) + ins_.max_ins + 8;
        } else {
            int64_t anchor_end = static_cast<int64_t>(anchor.gpos + anchor.ref_span);
            w_beg = anchor_end - ins_.max_ins - 8;
            w_end = anchor_end - ins_.min_ins + static_cast<int64_t>(mate_len) + 8;
        }

        w_beg = std::max<int64_t>(ctg_start, w_beg);
        w_end = std::min<int64_t>(ctg_end, w_end);
        if (w_end - w_beg < static_cast<int64_t>(mate_len) / 2) return false;

        const MyersPattern& pat = want_rev ? mate_pat_rc : mate_pat_fwd;
        int64_t est_gpos = 0;
        uint32_t second_ed = mate_len;
        uint32_t best_ed = myers_scan_pattern(
            ref_, static_cast<uint32_t>(w_beg), static_cast<uint32_t>(w_end),
            pat, ws.dp, est_gpos, second_ed
        );

        if (best_ed > mate_len / 3u + 2u) return false;
        tandem_ed_gap_out = (second_ed > best_ed) ? (second_ed - best_ed) : 0u;

        if (!materialize_alignment(est_gpos, want_rev, best_ed,
                                   mate_fwd, mate_qual_fwd, mate_rc, mate_qual_rc, mate_len, ws.dp, rescued_out)) {
            return false;
        }
        return rescued_out.contig_id == anchor.contig_id;
    }

    bool sample_calib_span(const FastqPair& pr, IlluminaWorkerScratch& ws, int32_t& span_out) const {
        const uint32_t l1 = static_cast<uint32_t>(pr.seq1.size());
        const uint32_t l2 = static_cast<uint32_t>(pr.seq2.size());
        if (l1 < 30 || l2 < 30) return false;

        encode_read_both(pr.seq1, pr.qual1, ws.q1_fwd, ws.q1_rc, ws.s1_rc, ws.q1_qual_rc);
        encode_read_both(pr.seq2, pr.qual2, ws.q2_fwd, ws.q2_rc, ws.s2_rc, ws.q2_qual_rc);
        idx_.extract_read_syncmers(ws.q1_fwd.data(), l1, ws.seeds1);
        idx_.extract_read_syncmers(ws.q2_fwd.data(), l2, ws.seeds2);

        uint32_t min1, sk1, min2, sk2;
        collect_clusters(ws.seeds1, l1, 128, 8, ws.look1, ws.hits1, ws.clus1, min1, sk1);
        if (ws.clus1.size() != 1 || sk1 > 0) return false;
        collect_clusters(ws.seeds2, l2, 128, 8, ws.look2, ws.hits2, ws.clus2, min2, sk2);
        if (ws.clus2.size() != 1 || sk2 > 0) return false;

        const auto& c1 = ws.clus1[0];
        const auto& c2 = ws.clus2[0];
        if (c1.is_rev == c2.is_rev) return false;

        ws.pat1_fwd.init(ws.q1_fwd.data(), l1); ws.pat1_rc.init(ws.q1_rc.data(), l1);
        ws.pat2_fwd.init(ws.q2_fwd.data(), l2); ws.pat2_rc.init(ws.q2_rc.data(), l2);
        uint32_t un1, un2, ties1, ties2;
        align_clusters(ws.clus1, ws.q1_fwd.data(), pr.qual1.c_str(), ws.pat1_fwd, ws.q1_rc.data(), ws.q1_qual_rc.c_str(), ws.pat1_rc, l1, 2, 2, ws, ws.aln1, un1, ties1);
        align_clusters(ws.clus2, ws.q2_fwd.data(), pr.qual2.c_str(), ws.pat2_fwd, ws.q2_rc.data(), ws.q2_qual_rc.c_str(), ws.pat2_rc, l2, 2, 2, ws, ws.aln2, un2, ties2);

        if (ws.aln1.size() == 1 && ws.aln2.size() == 1 && un1 == 0 && un2 == 0) {
            const auto& a1 = ws.aln1[0];
            const auto& a2 = ws.aln2[0];
            if (a1.contig_id == a2.contig_id && a1.is_rev != a2.is_rev &&
                a1.mismatches <= l1 / 12 && a2.mismatches <= l2 / 12) {
                int64_t span = 0;
                if (!a1.is_rev && a2.is_rev && a2.gpos + a2.ref_span >= a1.gpos) {
                    span = static_cast<int64_t>(a2.gpos + a2.ref_span) - static_cast<int64_t>(a1.gpos);
                } else if (a1.is_rev && !a2.is_rev && a1.gpos + a1.ref_span >= a2.gpos) {
                    span = static_cast<int64_t>(a1.gpos + a1.ref_span) - static_cast<int64_t>(a2.gpos);
                }
                if (span >= 40 && span <= 4000) {
                    span_out = static_cast<int32_t>(span);
                    return true;
                }
            }
        }
        return false;
    }

    void finalize_insert_stats(std::vector<int32_t>& spans) {
        if (spans.size() >= 32) {
            std::sort(spans.begin(), spans.end());
            double med = spans[spans.size() / 2];
            std::vector<double> abs_dev(spans.size());
            for (size_t i = 0; i < spans.size(); ++i) {
                abs_dev[i] = std::abs(spans[i] - med);
            }
            std::sort(abs_dev.begin(), abs_dev.end());
            double mad = abs_dev[abs_dev.size() / 2];
            double sd = std::clamp(1.4826 * mad, 25.0, 350.0);
            ins_.mean = med;
            ins_.sd = sd;
            ins_.min_ins = std::max<int32_t>(35, static_cast<int32_t>(std::floor(med - 5.2 * sd)));
            ins_.max_ins = std::min<int32_t>(5000, static_cast<int32_t>(std::ceil(med + 5.5 * sd)));
            ins_.calibrated = true;
        }
    }

    void calibrate_insert_size(const std::vector<FastqPair>& sample_pairs) {
        if (sample_pairs.empty()) return;
        IlluminaWorkerScratch ws;
        std::vector<int32_t> spans;
        spans.reserve(sample_pairs.size());
        size_t n_check = std::min<size_t>(sample_pairs.size(), 4096);
        for (size_t i = 0; i < n_check; ++i) {
            int32_t sp = 0;
            if (sample_calib_span(sample_pairs[i], ws, sp)) {
                spans.push_back(sp);
            }
        }
        finalize_insert_stats(spans);
    }

    static inline bool check_concordant(
        const AlignResult& a1,
        const AlignResult& a2,
        const InsertStats& ins,
        int32_t& tlen1_out,
        int32_t& frag_len_out
    ) {
        tlen1_out = 0;
        frag_len_out = 0;
        if (!a1.valid || !a2.valid || a1.contig_id != a2.contig_id || a1.is_rev == a2.is_rev) {
            return false;
        }
        int64_t s1 = a1.gpos;
        int64_t e1 = a1.gpos + a1.ref_span;
        int64_t s2 = a2.gpos;
        int64_t e2 = a2.gpos + a2.ref_span;

        if (!a1.is_rev && a2.is_rev) {
            int64_t flen = std::max(e1, e2) - std::min(s1, s2);
            if (s1 <= s2 + 25 && flen >= ins.min_ins && flen <= ins.max_ins) {
                frag_len_out = static_cast<int32_t>(flen);
                tlen1_out = static_cast<int32_t>(flen);
                return true;
            }
        } else if (a1.is_rev && !a2.is_rev) {
            int64_t flen = std::max(e1, e2) - std::min(s1, s2);
            if (s2 <= s1 + 25 && flen >= ins.min_ins && flen <= ins.max_ins) {
                frag_len_out = static_cast<int32_t>(flen);
                tlen1_out = -static_cast<int32_t>(flen);
                return true;
            }
        }
        return false;
    }

    inline int32_t insert_size_penalty(int32_t frag_len) const {
        double z = (static_cast<double>(frag_len) - ins_.mean) / ins_.sd;
        int32_t pen = static_cast<int32_t>(std::lround(4.0 * z * z));
        return std::min<int32_t>(pen, 120);
    }

    static uint8_t compute_mate_mapq(
        const AlignResult& chosen,
        uint32_t qlen,
        const std::vector<AlignResult>& single_cands,
        bool is_proper_pair,
        double pair_comp_sum,
        int num_tied_pairs,
        uint32_t min_mate_ties_total,
        uint32_t skipped_occ_max,
        uint32_t best_unaligned_cov,
        uint32_t top_aligned_cov,
        uint32_t rescue_tandem_ed_gap
    ) {
        if (!chosen.valid) return 0;

        constexpr double TAU = 38.0;

        double single_comp_sum = 0.0;
        int single_ties = 1;
        for (const auto& c : single_cands) {
            if (c.contig_id == chosen.contig_id && c.is_rev == chosen.is_rev &&
                std::abs(static_cast<int64_t>(c.gpos) - static_cast<int64_t>(chosen.gpos)) <= 25) {
                continue;
            }
            int32_t diff = chosen.score - c.score;
            if (diff <= 0) ++single_ties;
            single_comp_sum += std::pow(10.0, -static_cast<double>(std::max<int32_t>(-40, diff)) / TAU);
        }

        if (best_unaligned_cov > 0 && top_aligned_cov > 0) {
            double frac = static_cast<double>(best_unaligned_cov) / static_cast<double>(top_aligned_cov);
            if (frac > 0.55) {
                int32_t est_score = static_cast<int32_t>(chosen.score * std::min(1.0, frac));
                single_comp_sum += std::pow(10.0, -static_cast<double>(chosen.score - est_score) / TAU);
            }
        }
        if (skipped_occ_max > 2048 && single_cands.size() <= 1 && !is_proper_pair) {
            single_comp_sum += static_cast<double>(skipped_occ_max) * 0.02;
        }

        double comp_sum = single_comp_sum;

        if (is_proper_pair) {
            double pcomp = pair_comp_sum;
            if (num_tied_pairs >= 2 && min_mate_ties_total > static_cast<uint32_t>(num_tied_pairs)) {
                pcomp = std::max(pcomp, static_cast<double>(min_mate_ties_total - 1u));
            }
            if (rescue_tandem_ed_gap < 100) {
                pcomp += std::pow(10.0, -static_cast<double>(rescue_tandem_ed_gap * 55) / TAU);
            }
            comp_sum = pcomp + 0.0004 * single_comp_sum;

            if (skipped_occ_max > 2048 && num_tied_pairs >= 2) {
                comp_sum += static_cast<double>(skipped_occ_max) * 0.01;
            }
        } else {
            if (single_ties >= 2 && min_mate_ties_total > static_cast<uint32_t>(single_ties)) {
                comp_sum = std::max(comp_sum, static_cast<double>(min_mate_ties_total - 1u));
            }
            if (skipped_occ_max > 0) {
                comp_sum += static_cast<double>(skipped_occ_max) * 0.25;
            }
        }

        double aligned_frac = static_cast<double>(qlen - chosen.left_clip - chosen.right_clip) / std::max<uint32_t>(1u, qlen);
        double max_possible = 20.0 * static_cast<double>(qlen);
        double score_ratio = std::max(0.0, static_cast<double>(chosen.score) / max_possible);

        double bg_err = 1e-6;
        if (score_ratio < 0.55) {
            bg_err += std::pow(10.0, -4.5 * score_ratio);
        }
        if (aligned_frac < 0.75) {
            bg_err += 0.05 * (0.75 - aligned_frac);
        }

        double p_correct = 1.0 / (1.0 + comp_sum + bg_err);
        double p_wrong = std::clamp(1.0 - p_correct, 1e-6, 1.0);

        int mapq = 0;
        if (p_correct > 0.52) {
            mapq = std::max(4, static_cast<int>(std::lround(-10.0 * std::log10(p_wrong))));
        } else if (p_correct >= 0.48) {
            mapq = 3;
        } else if (p_correct >= 0.30) {
            mapq = 2;
        } else if (p_correct >= 0.14) {
            mapq = 1;
        } else {
            mapq = 0;
        }

        int id_cap = static_cast<int>(std::lround(60.0 * std::clamp((score_ratio - 0.15) / 0.65, 0.05, 1.0)));
        mapq = std::clamp(std::min(mapq, id_cap), 0, 60);
        return static_cast<uint8_t>(mapq);
    }

    void map_pair(
        const FastqPair& pr,
        IlluminaWorkerScratch& ws,
        std::string& sam_out
    ) const {
        const uint32_t l1 = static_cast<uint32_t>(pr.seq1.size());
        const uint32_t l2 = static_cast<uint32_t>(pr.seq2.size());

        encode_read_both(pr.seq1, pr.qual1, ws.q1_fwd, ws.q1_rc, ws.s1_rc, ws.q1_qual_rc);
        encode_read_both(pr.seq2, pr.qual2, ws.q2_fwd, ws.q2_rc, ws.s2_rc, ws.q2_qual_rc);

        ws.pat1_fwd.init(ws.q1_fwd.data(), l1);
        ws.pat1_rc.init(ws.q1_rc.data(), l1);
        ws.pat2_fwd.init(ws.q2_fwd.data(), l2);
        ws.pat2_rc.init(ws.q2_rc.data(), l2);

        idx_.extract_read_syncmers(ws.q1_fwd.data(), l1, ws.seeds1);
        idx_.extract_read_syncmers(ws.q2_fwd.data(), l2, ws.seeds2);

        uint32_t pmin1 = prepare_seed_lookups(ws.seeds1, ws.look1);
        uint32_t pmin2 = prepare_seed_lookups(ws.seeds2, ws.look2);

        ws.aln1.clear();
        ws.aln2.clear();
        ws.clus1.clear();
        ws.clus2.clear();
        ws.conc_pairs.clear();
        uint32_t sk1 = 0, sk2 = 0;
        uint32_t uncov1 = 0, uncov2 = 0, ties1 = 0, ties2 = 0;
        uint32_t conc_screened_ties = 0;
        bool conc_fast_resolved = false;
        uint32_t tandem_gap1 = 100, tandem_gap2 = 100;

        // ASYMMETRIC REPEAT-BOUNDARY FAST PATH (Alu / L1 / Maize LTR boundaries):
        // When one mate has <= 4 low-copy seeds and the other sits inside a >= 512-copy repeat,
        // align the anchored mate completely (sk == 0) and rescue the repetitive mate directly in O(1) windows!
        if (pmin1 >= 1u && pmin1 <= 4u && pmin2 >= 512u) {
            expand_lookups_to_clusters(ws.look1, l1, 8192, 2048, ws.hits1, ws.clus1, sk1);
            if (sk1 == 0u && ws.clus1.size() >= 1u && ws.clus1.size() <= 6u) {
                align_clusters(ws.clus1, ws.q1_fwd.data(), pr.qual1.c_str(), ws.pat1_fwd,
                               ws.q1_rc.data(), ws.q1_qual_rc.c_str(), ws.pat1_rc, l1, 8, 6, ws, ws.aln1, uncov1, ties1);
                if (!ws.aln1.empty() && uncov1 == 0u && ws.aln1[0].score >= static_cast<int32_t>(l1) * 14) {
                    bool found_good_resc = false;
                    for (size_t i = 0; i < ws.aln1.size(); ++i) {
                        AlignResult resc2; uint32_t tg = 100;
                        if (try_mate_rescue(ws.aln1[i], ws.q2_fwd.data(), pr.qual2.c_str(), ws.pat2_fwd,
                                            ws.q2_rc.data(), ws.q2_qual_rc.c_str(), ws.pat2_rc, l2, ws, resc2, tg)) {
                            int32_t tl_c = 0, fl_c = 0;
                            if (resc2.score >= static_cast<int32_t>(l2) * 14 &&
                                check_concordant(ws.aln1[i], resc2, ins_, tl_c, fl_c)) {
                                found_good_resc = true;
                            }
                            tandem_gap2 = std::min(tandem_gap2, tg);
                            add_unique_aln(ws.aln2, std::move(resc2));
                        }
                    }
                    if (found_good_resc) {
                        std::sort(ws.aln2.begin(), ws.aln2.end(), [](const auto& a, const auto& b) { return a.score > b.score; });
                        sk2 = pmin2;
                        ties2 = ties1;
                        conc_screened_ties = ties1;
                        conc_fast_resolved = true;
                    } else {
                        ws.aln1.clear();
                        ws.aln2.clear();
                    }
                } else {
                    ws.aln1.clear();
                }
            }
        } else if (pmin2 >= 1u && pmin2 <= 4u && pmin1 >= 512u) {
            expand_lookups_to_clusters(ws.look2, l2, 8192, 2048, ws.hits2, ws.clus2, sk2);
            if (sk2 == 0u && ws.clus2.size() >= 1u && ws.clus2.size() <= 6u) {
                align_clusters(ws.clus2, ws.q2_fwd.data(), pr.qual2.c_str(), ws.pat2_fwd,
                               ws.q2_rc.data(), ws.q2_qual_rc.c_str(), ws.pat2_rc, l2, 8, 6, ws, ws.aln2, uncov2, ties2);
                if (!ws.aln2.empty() && uncov2 == 0u && ws.aln2[0].score >= static_cast<int32_t>(l2) * 14) {
                    bool found_good_resc = false;
                    for (size_t i = 0; i < ws.aln2.size(); ++i) {
                        AlignResult resc1; uint32_t tg = 100;
                        if (try_mate_rescue(ws.aln2[i], ws.q1_fwd.data(), pr.qual1.c_str(), ws.pat1_fwd,
                                            ws.q1_rc.data(), ws.q1_qual_rc.c_str(), ws.pat1_rc, l1, ws, resc1, tg)) {
                            int32_t tl_c = 0, fl_c = 0;
                            if (resc1.score >= static_cast<int32_t>(l1) * 14 &&
                                check_concordant(resc1, ws.aln2[i], ins_, tl_c, fl_c)) {
                                found_good_resc = true;
                            }
                            tandem_gap1 = std::min(tandem_gap1, tg);
                            add_unique_aln(ws.aln1, std::move(resc1));
                        }
                    }
                    if (found_good_resc) {
                        std::sort(ws.aln1.begin(), ws.aln1.end(), [](const auto& a, const auto& b) { return a.score > b.score; });
                        sk1 = pmin1;
                        ties1 = ties2;
                        conc_screened_ties = ties2;
                        conc_fast_resolved = true;
                    } else {
                        ws.aln1.clear();
                        ws.aln2.clear();
                    }
                } else {
                    ws.aln2.clear();
                }
            }
        }

        if (!conc_fast_resolved) {
            if (ws.clus1.empty() && pmin1 > 0u) {
                expand_lookups_to_clusters(ws.look1, l1, 8192, 2048, ws.hits1, ws.clus1, sk1);
            }
            if (ws.clus2.empty() && pmin2 > 0u) {
                expand_lookups_to_clusters(ws.look2, l2, 8192, 2048, ws.hits2, ws.clus2, sk2);
            }
            find_concordant_clusters(ws.clus1, l1, ws.clus2, l2, ws.conc_pairs);
        }

        // FAST CONCORDANT-PAIR-FIRST PATH (handles ~96%+ of pairs, including 500-copy transposon families,
        // without evaluating hundreds of discordant single-end paralog clusters!)
        if (!conc_fast_resolved && !ws.conc_pairs.empty()) {
            if (ws.conc_pairs.size() > 1) {
                std::sort(ws.conc_pairs.begin(), ws.conc_pairs.end(), [](const auto& a, const auto& b) {
                    return a.joint_cov > b.joint_cov;
                });
            }

            ws.cache_ed1.assign(ws.clus1.size(), -1);
            ws.cache_ed2.assign(ws.clus2.size(), -1);
            ws.cache_pos1.resize(ws.clus1.size());
            ws.cache_pos2.resize(ws.clus2.size());

            uint32_t best_jed = l1 + l2;
            uint32_t zero_jed_ties = 0;
            const uint32_t top_jcov = ws.conc_pairs[0].joint_cov;
            const size_t screen_lim = std::min<size_t>(ws.conc_pairs.size(), 384);
            size_t n_eval = 0;

            for (size_t k = 0; k < ws.conc_pairs.size(); ++k) {
                auto& cp = ws.conc_pairs[k];
                if (zero_jed_ties >= 8u) {
                    cp.ed_sum = l1 + l2;
                    break;
                }
                if (k >= screen_lim || (k >= 16 && best_jed <= (l1 + l2) / 18u && cp.joint_cov * 3u < top_jcov)) {
                    uncov1 = std::max(uncov1, ws.clus1[cp.i1].coverage);
                    uncov2 = std::max(uncov2, ws.clus2[cp.i2].coverage);
                    cp.ed_sum = l1 + l2;
                    break;
                }
                ++n_eval;

                if (ws.cache_ed1[cp.i1] < 0) {
                    int64_t rpos = 0;
                    uint32_t e1 = eval_cluster_ed(ws.clus1[cp.i1], ws.q1_fwd.data(), ws.pat1_fwd,
                                                  ws.q1_rc.data(), ws.pat1_rc, l1, ws.dp, rpos);
                    ws.cache_ed1[cp.i1] = static_cast<int32_t>(e1);
                    ws.cache_pos1[cp.i1] = rpos;
                }
                uint32_t ed1 = static_cast<uint32_t>(ws.cache_ed1[cp.i1]);
                // Early prune: if mate 1 alone exceeds best joint edit distance + 7, skip mate 2!
                if (k >= 1 && ed1 > best_jed + 7u) {
                    cp.ed_sum = l1 + l2;
                    continue;
                }

                if (ws.cache_ed2[cp.i2] < 0) {
                    int64_t rpos = 0;
                    uint32_t e2 = eval_cluster_ed(ws.clus2[cp.i2], ws.q2_fwd.data(), ws.pat2_fwd,
                                                  ws.q2_rc.data(), ws.pat2_rc, l2, ws.dp, rpos);
                    ws.cache_ed2[cp.i2] = static_cast<int32_t>(e2);
                    ws.cache_pos2[cp.i2] = rpos;
                }
                uint32_t ed2 = static_cast<uint32_t>(ws.cache_ed2[cp.i2]);
                uint32_t jed = ed1 + ed2;
                cp.ed_sum = jed;
                if (jed < best_jed) best_jed = jed;
                if (jed == 0u) ++zero_jed_ties;
            }

            if (best_jed <= (l1 + l2) / 7u) {
                std::sort(ws.conc_pairs.begin(), ws.conc_pairs.begin() + static_cast<ptrdiff_t>(n_eval),
                          [](const auto& a, const auto& b) {
                              if (a.ed_sum != b.ed_sum) return a.ed_sum < b.ed_sum;
                              return a.joint_cov > b.joint_cov;
                          });

                for (size_t k = 0; k < n_eval; ++k) {
                    if (ws.conc_pairs[k].ed_sum == best_jed) ++conc_screened_ties;
                }

                size_t mat_lim = std::min<size_t>(n_eval, (zero_jed_ties >= 8u) ? 6u : 16u);
                for (size_t k = 0; k < mat_lim; ++k) {
                    const auto& cp = ws.conc_pairs[k];
                    if (cp.ed_sum > best_jed + 8u) break;

                    AlignResult ar1, ar2;
                    bool ok1 = materialize_alignment(
                        ws.cache_pos1[cp.i1], ws.clus1[cp.i1].is_rev, static_cast<uint32_t>(ws.cache_ed1[cp.i1]),
                        ws.q1_fwd.data(), pr.qual1.c_str(), ws.q1_rc.data(), ws.q1_qual_rc.c_str(), l1, ws.dp, ar1
                    );
                    bool ok2 = materialize_alignment(
                        ws.cache_pos2[cp.i2], ws.clus2[cp.i2].is_rev, static_cast<uint32_t>(ws.cache_ed2[cp.i2]),
                        ws.q2_fwd.data(), pr.qual2.c_str(), ws.q2_rc.data(), ws.q2_qual_rc.c_str(), l2, ws.dp, ar2
                    );
                    if (ok1) add_unique_aln(ws.aln1, std::move(ar1));
                    if (ok2) add_unique_aln(ws.aln2, std::move(ar2));
                }

                int32_t top_c1_sc = ws.aln1.empty() ? -2000000 : ws.aln1[0].score;
                int32_t top_c2_sc = ws.aln2.empty() ? -2000000 : ws.aln2[0].score;
                uint32_t top_ed1 = static_cast<uint32_t>(ws.cache_ed1[ws.conc_pairs[0].i1]);
                uint32_t top_ed2 = static_cast<uint32_t>(ws.cache_ed2[ws.conc_pairs[0].i2]);

                // Check top non-concordant single-end cluster ONLY if its seed coverage is substantial;
                // if its edit distance beats or ties the concordant mate, rescue its partner!
                {
                    uint32_t best_nc_cov1 = 0; int best_nc1 = -1;
                    for (size_t i = 0; i < ws.clus1.size(); ++i) {
                        if (ws.clus1[i].pair_bonus == 0 && ws.clus1[i].coverage > best_nc_cov1) {
                            best_nc_cov1 = ws.clus1[i].coverage;
                            best_nc1 = static_cast<int>(i);
                        }
                    }
                    if (best_nc1 >= 0 && (top_ed1 > 0 || best_nc_cov1 * 2u >= ws.clus1[ws.conc_pairs[0].i1].coverage)) {
                        int64_t rpos = 0;
                        uint32_t ed = eval_cluster_ed(ws.clus1[best_nc1], ws.q1_fwd.data(), ws.pat1_fwd,
                                                      ws.q1_rc.data(), ws.pat1_rc, l1, ws.dp, rpos);
                        if (ed <= top_ed1 + 1u) {
                            AlignResult ar1;
                            if (materialize_alignment(rpos, ws.clus1[best_nc1].is_rev, ed,
                                                      ws.q1_fwd.data(), pr.qual1.c_str(), ws.q1_rc.data(), ws.q1_qual_rc.c_str(), l1, ws.dp, ar1)) {
                                if (ar1.score >= top_c1_sc - 40) {
                                    AlignResult resc2; uint32_t tg = 100;
                                    if (try_mate_rescue(ar1, ws.q2_fwd.data(), pr.qual2.c_str(), ws.pat2_fwd,
                                                        ws.q2_rc.data(), ws.q2_qual_rc.c_str(), ws.pat2_rc, l2, ws, resc2, tg)) {
                                        add_unique_aln(ws.aln2, std::move(resc2));
                                    }
                                }
                                add_unique_aln(ws.aln1, std::move(ar1));
                            }
                        }
                    }

                    uint32_t best_nc_cov2 = 0; int best_nc2 = -1;
                    for (size_t i = 0; i < ws.clus2.size(); ++i) {
                        if (ws.clus2[i].pair_bonus == 0 && ws.clus2[i].coverage > best_nc_cov2) {
                            best_nc_cov2 = ws.clus2[i].coverage;
                            best_nc2 = static_cast<int>(i);
                        }
                    }
                    if (best_nc2 >= 0 && (top_ed2 > 0 || best_nc_cov2 * 2u >= ws.clus2[ws.conc_pairs[0].i2].coverage)) {
                        int64_t rpos = 0;
                        uint32_t ed = eval_cluster_ed(ws.clus2[best_nc2], ws.q2_fwd.data(), ws.pat2_fwd,
                                                      ws.q2_rc.data(), ws.pat2_rc, l2, ws.dp, rpos);
                        if (ed <= top_ed2 + 1u) {
                            AlignResult ar2;
                            if (materialize_alignment(rpos, ws.clus2[best_nc2].is_rev, ed,
                                                      ws.q2_fwd.data(), pr.qual2.c_str(), ws.q2_rc.data(), ws.q2_qual_rc.c_str(), l2, ws.dp, ar2)) {
                                if (ar2.score >= top_c2_sc - 40) {
                                    AlignResult resc1; uint32_t tg = 100;
                                    if (try_mate_rescue(ar2, ws.q1_fwd.data(), pr.qual1.c_str(), ws.pat1_fwd,
                                                        ws.q1_rc.data(), ws.q1_qual_rc.c_str(), ws.pat1_rc, l1, ws, resc1, tg)) {
                                        add_unique_aln(ws.aln1, std::move(resc1));
                                    }
                                }
                                add_unique_aln(ws.aln2, std::move(ar2));
                            }
                        }
                    }
                }

                std::sort(ws.aln1.begin(), ws.aln1.end(), [](const auto& a, const auto& b) { return a.score > b.score; });
                std::sort(ws.aln2.begin(), ws.aln2.end(), [](const auto& a, const auto& b) { return a.score > b.score; });

                // Verify top concordant pair wasn't beaten by a much better single-end locus needing mate rescue
                if (!ws.aln1.empty() && !ws.aln2.empty()) {
                    int32_t best_c = -2000000;
                    for (const auto& a1 : ws.aln1) {
                        for (const auto& a2 : ws.aln2) {
                            int32_t tl, fl;
                            if (check_concordant(a1, a2, ins_, tl, fl)) {
                                best_c = std::max(best_c, a1.score + a2.score - insert_size_penalty(fl));
                            }
                        }
                    }
                    if (best_c >= (ws.aln1[0].score + ws.aln2[0].score) - 100 &&
                        ws.aln1[0].score >= static_cast<int32_t>(l1) * 11 &&
                        ws.aln2[0].score >= static_cast<int32_t>(l2) * 11) {
                        conc_fast_resolved = true;
                        ties1 = conc_screened_ties;
                        ties2 = conc_screened_ties;
                    }
                }
            }
        }

        if (!conc_fast_resolved) {
            align_clusters(ws.clus1, ws.q1_fwd.data(), pr.qual1.c_str(), ws.pat1_fwd,
                           ws.q1_rc.data(), ws.q1_qual_rc.c_str(), ws.pat1_rc, l1, 96, 20, ws, ws.aln1, uncov1, ties1);
            align_clusters(ws.clus2, ws.q2_fwd.data(), pr.qual2.c_str(), ws.pat2_fwd,
                           ws.q2_rc.data(), ws.q2_qual_rc.c_str(), ws.pat2_rc, l2, 96, 20, ws, ws.aln2, uncov2, ties2);

            // Exact u128 Myers bit-parallel Mate Rescue!
            size_t n1_try = std::min<size_t>(5, ws.aln1.size());
            for (size_t i = 0; i < n1_try; ++i) {
                AlignResult resc2;
                uint32_t tgap = 100;
                if (try_mate_rescue(ws.aln1[i], ws.q2_fwd.data(), pr.qual2.c_str(), ws.pat2_fwd,
                                    ws.q2_rc.data(), ws.q2_qual_rc.c_str(), ws.pat2_rc, l2, ws, resc2, tgap)) {
                    tandem_gap2 = std::min(tandem_gap2, tgap);
                    add_unique_aln(ws.aln2, std::move(resc2));
                }
            }

            size_t n2_try = std::min<size_t>(5, ws.aln2.size());
            for (size_t i = 0; i < n2_try; ++i) {
                AlignResult resc1;
                uint32_t tgap = 100;
                if (try_mate_rescue(ws.aln2[i], ws.q1_fwd.data(), pr.qual1.c_str(), ws.pat1_fwd,
                                    ws.q1_rc.data(), ws.q1_qual_rc.c_str(), ws.pat1_rc, l1, ws, resc1, tgap)) {
                    tandem_gap1 = std::min(tandem_gap1, tgap);
                    add_unique_aln(ws.aln1, std::move(resc1));
                }
            }

            // 1-SNP seed neighborhood rescue when both mates are still unmapped/weak!
            bool weak1 = ws.aln1.empty() || ws.aln1[0].score < static_cast<int32_t>(l1) * 9;
            bool weak2 = ws.aln2.empty() || ws.aln2[0].score < static_cast<int32_t>(l2) * 9;
            if (weak1 && weak2) {
                uint32_t rmin, rsk, runcov, rties;
                idx_.extract_1snp_rescue_syncmers(ws.q1_fwd.data(), l1, 6, ws.rescue_seeds);
                collect_clusters(ws.rescue_seeds, l1, 2048, 256, ws.look1, ws.hits1, ws.rescue_clus, rmin, rsk);
                align_clusters(ws.rescue_clus, ws.q1_fwd.data(), pr.qual1.c_str(), ws.pat1_fwd,
                               ws.q1_rc.data(), ws.q1_qual_rc.c_str(), ws.pat1_rc, l1, 24, 6, ws, ws.rescue_aln, runcov, rties);
                for (auto& a : ws.rescue_aln) add_unique_aln(ws.aln1, std::move(a));

                idx_.extract_1snp_rescue_syncmers(ws.q2_fwd.data(), l2, 6, ws.rescue_seeds);
                collect_clusters(ws.rescue_seeds, l2, 2048, 256, ws.look2, ws.hits2, ws.rescue_clus, rmin, rsk);
                align_clusters(ws.rescue_clus, ws.q2_fwd.data(), pr.qual2.c_str(), ws.pat2_fwd,
                               ws.q2_rc.data(), ws.q2_qual_rc.c_str(), ws.pat2_rc, l2, 24, 6, ws, ws.rescue_aln, runcov, rties);
                for (auto& a : ws.rescue_aln) add_unique_aln(ws.aln2, std::move(a));

                std::sort(ws.aln1.begin(), ws.aln1.end(), [](const auto& a, const auto& b) { return a.score > b.score; });
                std::sort(ws.aln2.begin(), ws.aln2.end(), [](const auto& a, const auto& b) { return a.score > b.score; });
                if (!ws.aln1.empty() && ws.aln2.empty()) {
                    AlignResult resc2; uint32_t tg = 100;
                    if (try_mate_rescue(ws.aln1[0], ws.q2_fwd.data(), pr.qual2.c_str(), ws.pat2_fwd,
                                        ws.q2_rc.data(), ws.q2_qual_rc.c_str(), ws.pat2_rc, l2, ws, resc2, tg)) {
                        tandem_gap2 = tg;
                        add_unique_aln(ws.aln2, std::move(resc2));
                    }
                } else if (!ws.aln2.empty() && ws.aln1.empty()) {
                    AlignResult resc1; uint32_t tg = 100;
                    if (try_mate_rescue(ws.aln2[0], ws.q1_fwd.data(), pr.qual1.c_str(), ws.pat1_fwd,
                                        ws.q1_rc.data(), ws.q1_qual_rc.c_str(), ws.pat1_rc, l1, ws, resc1, tg)) {
                        tandem_gap1 = tg;
                        add_unique_aln(ws.aln1, std::move(resc1));
                    }
                }
            }

            std::sort(ws.aln1.begin(), ws.aln1.end(), [](const auto& a, const auto& b) { return a.score > b.score; });
            std::sort(ws.aln2.begin(), ws.aln2.end(), [](const auto& a, const auto& b) { return a.score > b.score; });
        }

        // Joint Paired-End Selection & Posterior MAPQ
        constexpr int32_t DISCORDANT_PEN = 320;
        constexpr double TAU = 38.0;

        struct PairCand {
            int i1, i2;
            int32_t score;
            int32_t tlen1;
        };
        std::vector<PairCand> pcands;
        pcands.reserve(16);

        int32_t best_pair_score = -2000000;
        int best_pc_idx = -1;

        for (size_t i = 0; i < ws.aln1.size(); ++i) {
            for (size_t j = 0; j < ws.aln2.size(); ++j) {
                int32_t tlen1 = 0, flen = 0;
                if (!check_concordant(ws.aln1[i], ws.aln2[j], ins_, tlen1, flen)) continue;
                int32_t pscore = ws.aln1[i].score + ws.aln2[j].score - insert_size_penalty(flen);
                if (pscore > best_pair_score) {
                    best_pair_score = pscore;
                    best_pc_idx = static_cast<int>(pcands.size());
                }
                pcands.push_back({static_cast<int>(i), static_cast<int>(j), pscore, tlen1});
            }
        }

        int32_t disc_score = -2000000;
        if (!ws.aln1.empty() && !ws.aln2.empty()) {
            disc_score = ws.aln1[0].score + ws.aln2[0].score - DISCORDANT_PEN;
        }

        bool use_proper_pair = (best_pc_idx >= 0 && best_pair_score >= disc_score);

        double pair_comp_sum1 = 0.0, pair_comp_sum2 = 0.0;
        int num_tied_pairs = 0;
        int32_t best_tlen1 = 0;

        if (use_proper_pair) {
            const auto& win_pc = pcands[best_pc_idx];
            best_tlen1 = win_pc.tlen1;
            const auto& w1 = ws.aln1[win_pc.i1];
            const auto& w2 = ws.aln2[win_pc.i2];

            for (size_t k = 0; k < pcands.size(); ++k) {
                const auto& pc = pcands[k];
                if (static_cast<int>(k) == best_pc_idx) {
                    ++num_tied_pairs;
                    continue;
                }
                if (pc.score == best_pair_score) ++num_tied_pairs;
                double w_rel = std::pow(10.0, -static_cast<double>(std::max<int32_t>(0, best_pair_score - pc.score)) / TAU);

                const auto& c1 = ws.aln1[pc.i1];
                const auto& c2 = ws.aln2[pc.i2];
                bool same1 = (c1.contig_id == w1.contig_id && c1.is_rev == w1.is_rev &&
                              std::abs(static_cast<int64_t>(c1.gpos) - static_cast<int64_t>(w1.gpos)) <= 25);
                bool same2 = (c2.contig_id == w2.contig_id && c2.is_rev == w2.is_rev &&
                              std::abs(static_cast<int64_t>(c2.gpos) - static_cast<int64_t>(w2.gpos)) <= 25);

                if (!same1) pair_comp_sum1 += w_rel;
                if (!same2) pair_comp_sum2 += w_rel;
            }
        }

        AlignResult empty_aln;
        const AlignResult& pick1 = use_proper_pair ? ws.aln1[pcands[best_pc_idx].i1] : (!ws.aln1.empty() ? ws.aln1[0] : empty_aln);
        const AlignResult& pick2 = use_proper_pair ? ws.aln2[pcands[best_pc_idx].i2] : (!ws.aln2.empty() ? ws.aln2[0] : empty_aln);

        uint32_t top_cov1 = 0, top_cov2 = 0;
        for (const auto& c : ws.clus1) if (c.coverage > top_cov1) top_cov1 = c.coverage;
        for (const auto& c : ws.clus2) if (c.coverage > top_cov2) top_cov2 = c.coverage;

        uint32_t min_pair_ties_screened = conc_fast_resolved ? conc_screened_ties : std::min(ties1, ties2);

        uint8_t mq1 = compute_mate_mapq(
            pick1, l1, ws.aln1, use_proper_pair, pair_comp_sum1,
            num_tied_pairs, use_proper_pair ? min_pair_ties_screened : ties1,
            std::max(sk1, sk2), uncov1, top_cov1, tandem_gap1
        );
        uint8_t mq2 = compute_mate_mapq(
            pick2, l2, ws.aln2, use_proper_pair, pair_comp_sum2,
            num_tied_pairs, use_proper_pair ? min_pair_ties_screened : ties2,
            std::max(sk1, sk2), uncov2, top_cov2, tandem_gap2
        );

        emit_paired_sam_line(pr.name1, pr.seq1, pr.qual1, ws.s1_rc, ws.q1_qual_rc,
                             pick1, mq1, pick2, true, use_proper_pair, best_tlen1, sam_out);
        emit_paired_sam_line(pr.name2, pr.seq2, pr.qual2, ws.s2_rc, ws.q2_qual_rc,
                             pick2, mq2, pick1, false, use_proper_pair, -best_tlen1, sam_out);
    }

    void emit_paired_sam_line(
        const std::string& qname,
        const std::string& seq_fwd,
        const std::string& qual_fwd,
        const std::string& seq_rc,
        const std::string& qual_rc,
        const AlignResult& self,
        uint8_t mapq,
        const AlignResult& mate,
        bool is_first,
        bool proper_pair,
        int32_t tlen,
        std::string& out
    ) const {
        uint16_t flag = 0x1u | (is_first ? 0x40u : 0x80u);
        if (!self.valid) {
            flag |= 0x4u;
            if (!mate.valid) flag |= 0x8u;
            else if (mate.is_rev) flag |= 0x20u;
        } else {
            if (proper_pair) flag |= 0x2u;
            if (self.is_rev) flag |= 0x10u;
            if (!mate.valid) flag |= 0x8u;
            else if (mate.is_rev) flag |= 0x20u;
        }

        out.append(qname);
        out.push_back('\t');
        append_uint(out, flag);
        out.push_back('\t');

        if (!self.valid) {
            out.append("*\t0\t0\t*\t");
            if (mate.valid) {
                const Contig& mctg = ref_.contigs[mate.contig_id];
                out.append(mctg.name);
                out.push_back('\t');
                append_uint(out, (mate.gpos - mctg.global_start) + 1u);
            } else {
                out.append("*\t0");
            }
            out.append("\t0\t");
            out.append(seq_fwd);
            out.push_back('\t');
            out.append(qual_fwd.size() == seq_fwd.size() ? qual_fwd : "*");
            out.push_back('\n');
            return;
        }

        const Contig& ctg = ref_.contigs[self.contig_id];
        uint32_t pos1 = (self.gpos - ctg.global_start) + 1u;
        out.append(ctg.name);
        out.push_back('\t');
        append_uint(out, pos1);
        out.push_back('\t');
        append_uint(out, mapq);
        out.push_back('\t');
        out.append(self.cigar);
        out.push_back('\t');

        if (!mate.valid) {
            out.append("*\t0\t0\t");
        } else if (mate.contig_id == self.contig_id) {
            out.append("=\t");
            append_uint(out, (mate.gpos - ctg.global_start) + 1u);
            out.push_back('\t');
            append_int(out, proper_pair ? tlen : 0);
            out.push_back('\t');
        } else {
            const Contig& mctg = ref_.contigs[mate.contig_id];
            out.append(mctg.name);
            out.push_back('\t');
            append_uint(out, (mate.gpos - mctg.global_start) + 1u);
            out.append("\t0\t");
        }

        const std::string& s_use = self.is_rev ? seq_rc : seq_fwd;
        const std::string& q_use = self.is_rev ? qual_rc : (qual_fwd.size() == seq_fwd.size() ? qual_fwd : "*");
        out.append(s_use);
        out.push_back('\t');
        out.append(q_use);
        out.push_back('\n');
    }
};

} // namespace prism
