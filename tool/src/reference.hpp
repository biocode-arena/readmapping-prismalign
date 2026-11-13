#pragma once

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace prism {

struct Contig {
    std::string name;
    uint32_t length = 0;
    uint32_t global_start = 0; // offset inside Reference::seq
};

struct Reference {
    static constexpr uint32_t PAD = 512;
    static constexpr uint32_t LUT_SHIFT = 13; // 8192-bp O(1) contig lookup blocks

    std::vector<Contig> contigs;
    std::vector<uint32_t> contig_ends; // global_start + length for upper_bound
    std::vector<uint32_t> contig_lut;  // monotonic block bounds [lut[b], lut[b+1]]
    std::vector<uint8_t> seq;          // 0=A, 1=C, 2=G, 3=T, 4=N
    uint64_t total_bp = 0;

    static inline uint8_t encode_base(uint8_t c) {
        static const uint8_t tab[256] = {
            4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
            4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
            4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,3,4,4,4,4,4,4,4,4,4,4,
            4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,3,4,4,4,4,4,4,4,4,4,4,
            4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
            4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
            4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
            4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4
        };
        return tab[c];
    }

    static inline char decode_base(uint8_t b) {
        static const char tab[8] = {'A', 'C', 'G', 'T', 'N', 'N', 'N', 'N'};
        return tab[b & 7];
    }

    void load_fasta(const std::string& path) {
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) {
            throw std::runtime_error("Cannot open reference FASTA: " + path);
        }
        std::fseek(fp, 0, SEEK_END);
        long fsize = std::ftell(fp);
        std::fseek(fp, 0, SEEK_SET);

        contigs.clear();
        contig_ends.clear();
        seq.clear();
        if (fsize > 0) {
            seq.reserve(static_cast<size_t>(fsize) + 65536);
        }
        seq.insert(seq.end(), PAD, 4u);

        constexpr size_t BUF_SZ = 1u << 20; // 1 MB read chunks
        std::vector<uint8_t> buf(BUF_SZ);
        bool in_header = false;
        bool name_done = false;
        std::string cur_name;
        uint32_t cur_start = 0;
        bool have_contig = false;

        auto finish_contig = [&]() {
            if (!have_contig) return;
            uint32_t len = static_cast<uint32_t>(seq.size()) - cur_start;
            contigs.push_back(Contig{cur_name, len, cur_start});
            contig_ends.push_back(cur_start + len);
            total_bp += len;
            seq.insert(seq.end(), PAD, 4u);
        };

        while (true) {
            size_t n = std::fread(buf.data(), 1, BUF_SZ, fp);
            if (n == 0) break;
            const uint8_t* p = buf.data();
            const uint8_t* end = p + n;
            while (p < end) {
                if (in_header) {
                    while (p < end && *p != '\n') {
                        if (!name_done) {
                            if (*p <= ' ') {
                                if (!cur_name.empty()) name_done = true;
                            } else {
                                cur_name.push_back(static_cast<char>(*p));
                            }
                        }
                        ++p;
                    }
                    if (p < end && *p == '\n') {
                        in_header = false;
                        cur_start = static_cast<uint32_t>(seq.size());
                        have_contig = true;
                        ++p;
                    }
                } else {
                    // Fast scan sequence bytes until '>' or end
                    while (p < end) {
                        uint8_t c = *p++;
                        if (c == '>') {
                            finish_contig();
                            cur_name.clear();
                            name_done = false;
                            in_header = true;
                            break;
                        }
                        if (c > ' ') {
                            seq.push_back(encode_base(c));
                        }
                    }
                }
            }
        }
        finish_contig();
        std::fclose(fp);

        if (contigs.empty()) {
            throw std::runtime_error("No contigs loaded from reference: " + path);
        }
        if (seq.size() >= (1ULL << 31)) {
            throw std::runtime_error("Reference exceeds 2.1 Gb 31-bit coordinate limit");
        }

        const uint32_t max_pos = static_cast<uint32_t>(seq.size());
        const uint32_t n_blocks = (max_pos >> LUT_SHIFT) + 2u;
        contig_lut.resize(n_blocks);
        for (uint32_t b = 0; b < n_blocks; ++b) {
            uint64_t bp = static_cast<uint64_t>(b) << LUT_SHIFT;
            uint32_t q = (bp >= max_pos) ? max_pos : static_cast<uint32_t>(bp);
            contig_lut[b] = find_contig_range(q, 0u, static_cast<uint32_t>(contigs.size()));
        }
    }

    inline uint32_t find_contig_range(uint32_t gpos, uint32_t lo, uint32_t hi_excl) const {
        auto beg_it = contig_ends.begin() + lo;
        auto end_it = contig_ends.begin() + hi_excl;
        auto it = std::upper_bound(beg_it, end_it, gpos);
        uint32_t cid = (it == end_it)
                     ? ((hi_excl > 0) ? (hi_excl - 1u) : 0u)
                     : static_cast<uint32_t>(it - contig_ends.begin());
        if (cid > 0 && gpos < contigs[cid].global_start) {
            uint32_t dist_prev = gpos - contig_ends[cid - 1];
            uint32_t dist_cur = contigs[cid].global_start - gpos;
            if (dist_prev < dist_cur) return cid - 1;
        }
        return cid;
    }

    // O(1) contig lookup using 8-kb block table; falls back to tiny bounded range only on block boundaries.
    inline uint32_t find_contig(uint32_t gpos) const {
        uint32_t b = gpos >> LUT_SHIFT;
        if (b + 1u < contig_lut.size()) {
            uint32_t lo = contig_lut[b];
            uint32_t hi = contig_lut[b + 1u];
            if (lo == hi) return lo;
            return find_contig_range(gpos, lo, std::min<uint32_t>(static_cast<uint32_t>(contigs.size()), hi + 1u));
        }
        return static_cast<uint32_t>(contigs.size() - 1);
    }
};

} // namespace prism
