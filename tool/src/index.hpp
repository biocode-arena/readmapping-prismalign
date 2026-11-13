#pragma once

#include "reference.hpp"

#include <algorithm>
#include <atomic>
#include <cstdint>
#include <cstring>
#include <memory>
#include <thread>
#include <vector>

namespace prism {

struct SyncmerSeed {
    uint64_t canon_kmer; // 2*k bits (< 2^38 for k <= 19)
    uint32_t qpos;       // 0-based start on query
    uint8_t dir;         // 0 if fwd < rev, 1 if rev < fwd
};

class SyncmerIndex {
public:
    int k = 15;
    int s = 11;
    int bucket_bits = 24;
    uint32_t bucket_mask = 0;
    uint32_t total_seeds = 0;

    // Uninitialized heap arrays populated in parallel across worker threads (avoids single-thread zero-fill page faults)
    std::unique_ptr<uint32_t[]> offsets; // size (1 << bucket_bits) + 1
    std::unique_ptr<uint16_t[]> tags;    // size total_seeds
    std::unique_ptr<uint32_t[]> vals;    // size total_seeds

    static constexpr uint64_t MASK38 = (1ULL << 38) - 1ULL;

    static inline uint64_t mix38(uint64_t x) {
        x &= MASK38;
        x = (x ^ (x >> 19)) & MASK38;
        x = (x * 0x27d4eb2f165667c5ULL) & MASK38;
        x = (x ^ (x >> 19)) & MASK38;
        x = (x * 0x9e3779b97f4a7c15ULL) & MASK38;
        x = (x ^ (x >> 19)) & MASK38;
        return x;
    }

    static inline uint64_t hash_smer(uint64_t x) {
        x += 0x9e3779b97f4a7c15ULL;
        x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
        x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
        return x ^ (x >> 31);
    }

    static void extract_syncmers_range(
        const uint8_t* seq,
        uint32_t start_pos,
        uint32_t end_pos,
        uint32_t seq_limit,
        int k,
        int s,
        std::vector<SyncmerSeed>& out
    ) {
        const int m = k - s + 1;
        const int t = (k - s) >> 1;
        const uint64_t k_mask = (1ULL << (2 * k)) - 1ULL;
        const uint64_t s_mask = (1ULL << (2 * s)) - 1ULL;
        const int k_shift = 2 * (k - 1);
        const int s_shift = 2 * (s - 1);

        uint32_t scan_end = std::min<uint32_t>(seq_limit, end_pos + static_cast<uint32_t>(k - 1));
        if (scan_end <= start_pos || scan_end - start_pos < static_cast<uint32_t>(k)) return;

        uint64_t fwd_k = 0, rev_k = 0;
        uint64_t fwd_s = 0, rev_s = 0;
        uint64_t s_ring[16] = {0};
        int valid = 0;

        for (uint32_t i = start_pos; i < scan_end; ++i) {
            uint8_t b = seq[i];
            if (b >= 4u) {
                valid = 0;
                fwd_k = rev_k = fwd_s = rev_s = 0;
                continue;
            }
            ++valid;
            uint64_t cb = 3ULL ^ static_cast<uint64_t>(b);
            fwd_s = ((fwd_s << 2) | b) & s_mask;
            rev_s = (rev_s >> 2) | (cb << s_shift);
            fwd_k = ((fwd_k << 2) | b) & k_mask;
            rev_k = (rev_k >> 2) | (cb << k_shift);

            if (valid >= s) {
                uint64_t canon_s = (fwd_s < rev_s) ? fwd_s : rev_s;
                s_ring[i & 15u] = hash_smer(canon_s);
            }
            if (valid >= k) {
                uint64_t mid_h = s_ring[(i - static_cast<uint32_t>(t)) & 15u];
                bool is_min = true;
                uint32_t first_s = i - static_cast<uint32_t>(m - 1);
                for (int j = 0; j < m; ++j) {
                    if (j == t) continue;
                    if (s_ring[(first_s + static_cast<uint32_t>(j)) & 15u] <= mid_h) {
                        is_min = false;
                        break;
                    }
                }
                if (is_min) {
                    uint32_t pos = i - static_cast<uint32_t>(k - 1);
                    uint64_t canon_k = (fwd_k < rev_k) ? fwd_k : rev_k;
                    uint8_t dir = (rev_k < fwd_k) ? 1u : 0u;
                    out.push_back(SyncmerSeed{canon_k, pos, dir});
                }
            }
        }
    }

    inline void extract_read_syncmers(const uint8_t* qseq, uint32_t qlen, std::vector<SyncmerSeed>& out) const {
        out.clear();
        if (qlen < static_cast<uint32_t>(k)) return;
        extract_syncmers_range(qseq, 0, qlen - static_cast<uint32_t>(k) + 1u, qlen, k, s, out);
    }

    inline void check_and_push_kmer(uint64_t fwd_k, uint32_t qpos, std::vector<SyncmerSeed>& out) const {
        const int m = k - s + 1;
        const int t = (k - s) >> 1;
        const uint64_t s_mask = (1ULL << (2 * s)) - 1ULL;
        uint64_t sh[16];
        for (int j = 0; j < m; ++j) {
            uint64_t sub_f = (fwd_k >> (2 * (m - 1 - j))) & s_mask;
            uint64_t sub_r = 0;
            uint64_t tmp = sub_f;
            for (int r = 0; r < s; ++r) {
                sub_r = (sub_r << 2) | (3ULL ^ (tmp & 3ULL));
                tmp >>= 2;
            }
            sh[j] = hash_smer(sub_f < sub_r ? sub_f : sub_r);
        }
        uint64_t mid = sh[t];
        for (int j = 0; j < m; ++j) {
            if (j != t && sh[j] <= mid) return;
        }
        uint64_t rev_k = 0;
        uint64_t tmp = fwd_k;
        for (int r = 0; r < k; ++r) {
            rev_k = (rev_k << 2) | (3ULL ^ (tmp & 3ULL));
            tmp >>= 2;
        }
        uint64_t canon_k = (fwd_k < rev_k) ? fwd_k : rev_k;
        uint8_t dir = (rev_k < fwd_k) ? 1u : 0u;
        out.push_back(SyncmerSeed{canon_k, qpos, dir});
    }

    void extract_1snp_rescue_syncmers(const uint8_t* qseq, uint32_t qlen, int num_windows, std::vector<SyncmerSeed>& out) const {
        out.clear();
        if (qlen < static_cast<uint32_t>(k) || num_windows <= 0) return;
        uint32_t max_pos = qlen - static_cast<uint32_t>(k);
        for (int w = 0; w < num_windows; ++w) {
            uint32_t pos = (num_windows == 1) ? (max_pos / 2u)
                : static_cast<uint32_t>((static_cast<uint64_t>(w) * max_pos) / static_cast<uint64_t>(num_windows - 1));
            uint64_t fwd_k = 0;
            bool ok = true;
            for (int j = 0; j < k; ++j) {
                uint8_t b = qseq[pos + j];
                if (b >= 4u) { ok = false; break; }
                fwd_k = (fwd_k << 2) | b;
            }
            if (!ok) continue;
            for (int j = 0; j < k; ++j) {
                int shift = 2 * (k - 1 - j);
                for (uint64_t x = 1; x <= 3; ++x) {
                    uint64_t nbr = fwd_k ^ (x << shift);
                    check_and_push_kmer(nbr, pos, out);
                }
            }
        }
    }

    void build(const Reference& ref, int k_in, int s_in, int num_threads) {
        k = k_in;
        s = s_in;
        if (ref.total_bp < 16000000ULL) {
            bucket_bits = 22;
        } else if (ref.total_bp < 80000000ULL) {
            bucket_bits = 24;
        } else {
            bucket_bits = 25;
        }
        const uint32_t num_buckets = 1u << bucket_bits;
        bucket_mask = num_buckets - 1u;
        const int shard_shift = bucket_bits - 8;

        int T = std::max(1, num_threads);
        const uint32_t seq_len = static_cast<uint32_t>(ref.seq.size());
        const uint32_t max_kpos = (seq_len > static_cast<uint32_t>(k)) ? (seq_len - static_cast<uint32_t>(k) + 1u) : 0u;

        constexpr int NUM_SHARDS = 256;
        std::vector<std::vector<std::vector<uint64_t>>> tl_shards(
            T, std::vector<std::vector<uint64_t>>(NUM_SHARDS)
        );

        auto extract_worker = [&](int tid) {
            uint32_t beg = static_cast<uint32_t>((static_cast<uint64_t>(tid) * max_kpos) / T);
            uint32_t end = static_cast<uint32_t>((static_cast<uint64_t>(tid + 1) * max_kpos) / T);
            if (beg >= end) return;

            size_t est_per_shard = ((end - beg) / static_cast<uint32_t>(k - s + 1)) / NUM_SHARDS + 64;
            for (int sh = 0; sh < NUM_SHARDS; ++sh) {
                tl_shards[tid][sh].reserve(est_per_shard);
            }

            std::vector<SyncmerSeed> chunk;
            chunk.reserve(65536);
            constexpr uint32_t STEP = 262144;
            for (uint32_t p = beg; p < end; p += STEP) {
                uint32_t pe = std::min(end, p + STEP);
                chunk.clear();
                extract_syncmers_range(ref.seq.data(), p, pe, seq_len, k, s, chunk);
                for (const auto& sd : chunk) {
                    uint64_t mx = mix38(sd.canon_kmer);
                    uint32_t sh = static_cast<uint32_t>((mx >> shard_shift) & 255ULL);
                    uint64_t local_bkt = mx & ((1ULL << shard_shift) - 1ULL);
                    uint64_t tag16 = (mx >> bucket_bits) & 0xFFFFULL;
                    uint64_t rem30 = local_bkt | (tag16 << shard_shift);
                    uint32_t val = (sd.qpos << 1) | static_cast<uint32_t>(sd.dir);
                    tl_shards[tid][sh].push_back((rem30 << 32) | val);
                }
            }
        };

        {
            std::vector<std::thread> pool;
            for (int t_id = 1; t_id < T; ++t_id) pool.emplace_back(extract_worker, t_id);
            extract_worker(0);
            for (auto& th : pool) th.join();
        }

        std::vector<uint32_t> shard_val_base(NUM_SHARDS + 1, 0);
        for (int sh = 0; sh < NUM_SHARDS; ++sh) {
            uint32_t c = 0;
            for (int tid = 0; tid < T; ++tid) {
                c += static_cast<uint32_t>(tl_shards[tid][sh].size());
            }
            shard_val_base[sh + 1] = shard_val_base[sh] + c;
        }

        total_seeds = shard_val_base[NUM_SHARDS];
        // Allocate uninitialized arrays: first-touch page faults happen in parallel across all T threads!
        offsets.reset(new uint32_t[num_buckets + 1]);
        tags.reset(new uint16_t[std::max<uint32_t>(1u, total_seeds)]);
        vals.reset(new uint32_t[std::max<uint32_t>(1u, total_seeds)]);

        uint32_t* off_ptr = offsets.get();
        uint16_t* tag_ptr = tags.get();
        uint32_t* val_ptr = vals.get();

        const uint32_t buckets_per_shard = 1u << shard_shift;
        const uint32_t local_bkt_mask = buckets_per_shard - 1u;
        std::atomic<int> next_shard{0};

        auto shard_worker = [&]() {
            std::vector<uint32_t> local_cnt(buckets_per_shard + 1, 0);
            std::vector<uint64_t> sort_buf;
            while (true) {
                int sh = next_shard.fetch_add(1, std::memory_order_relaxed);
                if (sh >= NUM_SHARDS) break;

                uint32_t bkt_base = static_cast<uint32_t>(sh) << shard_shift;
                uint32_t val_base = shard_val_base[sh];

                std::fill(local_cnt.begin(), local_cnt.end(), 0u);
                for (int tid = 0; tid < T; ++tid) {
                    for (uint64_t item : tl_shards[tid][sh]) {
                        uint32_t lb = static_cast<uint32_t>(item >> 32) & local_bkt_mask;
                        local_cnt[lb + 1]++;
                    }
                }

                uint32_t acc = val_base;
                for (uint32_t b = 0; b < buckets_per_shard; ++b) {
                    off_ptr[bkt_base + b] = acc;
                    uint32_t c = local_cnt[b + 1];
                    local_cnt[b] = acc;
                    acc += c;
                }

                for (int tid = 0; tid < T; ++tid) {
                    for (uint64_t item : tl_shards[tid][sh]) {
                        uint32_t rem30 = static_cast<uint32_t>(item >> 32);
                        uint32_t lb = rem30 & local_bkt_mask;
                        uint16_t tg = static_cast<uint16_t>(rem30 >> shard_shift);
                        uint32_t pos = local_cnt[lb]++;
                        tag_ptr[pos] = tg;
                        val_ptr[pos] = static_cast<uint32_t>(item);
                    }
                    std::vector<uint64_t>().swap(tl_shards[tid][sh]);
                }

                // Partition any mixed bucket with > 16 entries by (tag, val) so bucket_range
                // narrows [beg, end) to the exact tag sub-range in O(log N) with zero bucket pollution.
                for (uint32_t b = 0; b < buckets_per_shard; ++b) {
                    uint32_t end_b = local_cnt[b];
                    uint32_t beg_b = off_ptr[bkt_base + b];
                    if (end_b - beg_b <= 16u) continue;
                    uint16_t t0 = tag_ptr[beg_b];
                    bool same = true;
                    for (uint32_t u = beg_b + 1; u < end_b; ++u) {
                        if (tag_ptr[u] != t0) { same = false; break; }
                    }
                    if (!same) {
                        size_t len = end_b - beg_b;
                        sort_buf.resize(len);
                        for (size_t k_i = 0; k_i < len; ++k_i) {
                            sort_buf[k_i] = (static_cast<uint64_t>(tag_ptr[beg_b + k_i]) << 32) | val_ptr[beg_b + k_i];
                        }
                        std::sort(sort_buf.begin(), sort_buf.end());
                        for (size_t k_i = 0; k_i < len; ++k_i) {
                            tag_ptr[beg_b + k_i] = static_cast<uint16_t>(sort_buf[k_i] >> 32);
                            val_ptr[beg_b + k_i] = static_cast<uint32_t>(sort_buf[k_i]);
                        }
                    }
                }
            }
        };

        {
            std::vector<std::thread> pool;
            for (int t_id = 1; t_id < T; ++t_id) pool.emplace_back(shard_worker);
            shard_worker();
            for (auto& th : pool) th.join();
        }
        off_ptr[num_buckets] = total_seeds;
    }

    inline uint32_t bucket_range(uint64_t canon_kmer, uint32_t& beg, uint32_t& end, uint16_t& tag_out) const {
        uint64_t mx = mix38(canon_kmer);
        uint32_t bkt = static_cast<uint32_t>(mx) & bucket_mask;
        tag_out = static_cast<uint16_t>((mx >> bucket_bits) & 0xFFFFULL);
        const uint32_t* off_ptr = offsets.get();
        beg = off_ptr[bkt];
        end = off_ptr[bkt + 1];
        const uint16_t* tptr = tags.get();
        if (end - beg <= 16u) {
            uint32_t cnt = 0;
            for (uint32_t i = beg; i < end; ++i) {
                cnt += (tptr[i] == tag_out);
            }
            return cnt;
        }
        if (tptr[beg] == tag_out && tptr[end - 1] == tag_out) {
            return end - beg;
        }
        // Mixed >16 bucket is sorted by tag: narrow [beg, end) to exact matching range!
        const uint16_t* lo = std::lower_bound(tptr + beg, tptr + end, tag_out);
        if (lo == tptr + end || *lo != tag_out) {
            beg = end;
            return 0;
        }
        const uint16_t* hi = std::upper_bound(lo, tptr + end, tag_out);
        beg = static_cast<uint32_t>(lo - tptr);
        end = static_cast<uint32_t>(hi - tptr);
        return end - beg;
    }

    template <typename Callback>
    inline void for_each_hit(uint32_t beg, uint32_t end, uint16_t qtag, Callback&& cb) const {
        const uint16_t* tptr = tags.get();
        const uint32_t* vptr = vals.get();
        for (uint32_t i = beg; i < end; ++i) {
            if (tptr[i] == qtag) {
                cb(vptr[i]);
            }
        }
    }
};

} // namespace prism
