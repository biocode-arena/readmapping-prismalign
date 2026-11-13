#pragma once

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace prism {

// Fast self-contained RFC 1952 (GZIP, including concatenated/BGZF streams) +
// RFC 1951 (DEFLATE) + plain-text streaming reader with zero external deps.
class GzReader {
public:
    static constexpr uint32_t IN_BUF_SIZE = 1u << 16;   // 64 KB compressed input buffer
    static constexpr uint32_t WIN_SIZE    = 1u << 17;   // 128 KB LZ77 circular buffer
    static constexpr uint32_t WIN_MASK    = WIN_SIZE - 1;
    static constexpr int FAST_BITS        = 10;
    static constexpr int FAST_MASK        = (1 << FAST_BITS) - 1;

    explicit GzReader(const std::string& path)
        : in_buf_(IN_BUF_SIZE), win_(WIN_SIZE) {
        fp_ = std::fopen(path.c_str(), "rb");
        if (!fp_) {
            throw std::runtime_error("Cannot open input file: " + path);
        }
        init_stream();
    }

    ~GzReader() {
        if (fp_) std::fclose(fp_);
    }

    GzReader(const GzReader&) = delete;
    GzReader& operator=(const GzReader&) = delete;

    // Read next line (stripped of trailing \r and \n) into `out`.
    // Returns false at EOF when no bytes remain.
    bool getline(std::string& out) {
        out.clear();
        while (true) {
            if (read_pos_ == write_pos_) {
                if (!produce_more()) {
                    return !out.empty();
                }
            }
            // Contiguous span available before wrap or write_pos_
            uint32_t r = static_cast<uint32_t>(read_pos_ & WIN_MASK);
            uint32_t w = static_cast<uint32_t>(write_pos_ & WIN_MASK);
            uint32_t avail_contig = (r < w) ? (w - r) : (WIN_SIZE - r);
            uint32_t total_avail = static_cast<uint32_t>(write_pos_ - read_pos_);
            if (avail_contig > total_avail) avail_contig = total_avail;

            const uint8_t* start = win_.data() + r;
            const void* nl = std::memchr(start, '\n', avail_contig);
            if (nl) {
                size_t len = static_cast<const uint8_t*>(nl) - start;
                out.append(reinterpret_cast<const char*>(start), len);
                read_pos_ += static_cast<uint32_t>(len + 1);
                if (!out.empty() && out.back() == '\r') {
                    out.pop_back();
                }
                return true;
            } else {
                out.append(reinterpret_cast<const char*>(start), avail_contig);
                read_pos_ += avail_contig;
            }
        }
    }

    bool read_fastq_record(std::string& name, std::string& seq, std::string& qual) {
        while (true) {
            if (!getline(hdr_tmp_)) return false;
            if (!hdr_tmp_.empty()) break;
        }
        if (hdr_tmp_[0] != '@') {
            throw std::runtime_error("Malformed FASTQ header: " + hdr_tmp_.substr(0, 60));
        }
        // Extract QNAME up to first whitespace
        size_t sp = 1;
        const size_t hlen = hdr_tmp_.size();
        while (sp < hlen && hdr_tmp_[sp] > ' ') ++sp;
        name.assign(hdr_tmp_.data() + 1, sp - 1);

        if (!getline(seq) || !getline(plus_tmp_) || !getline(qual)) {
            throw std::runtime_error("Truncated FASTQ record for " + name);
        }
        return true;
    }

private:
    struct HuffTable {
        // Entry packing:
        // bits 0..4: bit length (1..15), or >15 if subtable pointer, or 0 if invalid
        // bits 5..15: symbol (0..288) or subtable base index
        uint32_t fast[1 << FAST_BITS];
        std::vector<uint32_t> sub;
        int max_bits = 0;

        void build(const uint8_t* lengths, int num_syms) {
            int count[16] = {0};
            max_bits = 0;
            for (int i = 0; i < num_syms; ++i) {
                int l = lengths[i];
                if (l > 0) {
                    count[l]++;
                    if (l > max_bits) max_bits = l;
                }
            }
            std::memset(fast, 0, sizeof(fast));
            sub.clear();
            if (max_bits == 0) return;

            int next_code[16] = {0};
            int code = 0;
            for (int bits = 1; bits <= 15; ++bits) {
                code = (code + count[bits - 1]) << 1;
                next_code[bits] = code;
            }

            for (int sym = 0; sym < num_syms; ++sym) {
                int len = lengths[sym];
                if (len == 0) continue;
                int c = next_code[len]++;
                uint32_t rev = reverse_bits(static_cast<uint32_t>(c), len);
                if (len <= FAST_BITS) {
                    uint32_t entry = static_cast<uint32_t>(len) | (static_cast<uint32_t>(sym) << 5);
                    uint32_t step = 1u << len;
                    for (uint32_t idx = rev; idx < (1u << FAST_BITS); idx += step) {
                        fast[idx] = entry;
                    }
                } else {
                    uint32_t prefix = rev & FAST_MASK;
                    uint32_t f = fast[prefix];
                    int sub_bits = max_bits - FAST_BITS;
                    uint32_t sub_base;
                    if (f == 0) {
                        sub_base = static_cast<uint32_t>(sub.size());
                        sub.resize(sub_base + (1u << sub_bits), 0);
                        fast[prefix] = static_cast<uint32_t>(16 + sub_bits) | (sub_base << 5);
                    } else {
                        sub_base = f >> 5;
                    }
                    uint32_t suffix = rev >> FAST_BITS;
                    int rem_len = len - FAST_BITS;
                    uint32_t entry = static_cast<uint32_t>(len) | (static_cast<uint32_t>(sym) << 5);
                    uint32_t step = 1u << rem_len;
                    for (uint32_t idx = suffix; idx < (1u << sub_bits); idx += step) {
                        sub[sub_base + idx] = entry;
                    }
                }
            }
        }

        static uint32_t reverse_bits(uint32_t v, int len) {
            uint32_t r = 0;
            for (int i = 0; i < len; ++i) {
                r = (r << 1) | (v & 1u);
                v >>= 1;
            }
            return r;
        }
    };

    enum class State {
        RAW_PASSTHROUGH,
        GZ_HEADER,
        DEFLATE_BLOCK_HDR,
        DEFLATE_STORED,
        DEFLATE_HUFFMAN,
        GZ_TRAILER,
        EOF_REACHED
    };

    FILE* fp_ = nullptr;
    std::vector<uint8_t> in_buf_;
    size_t in_pos_ = 0;
    size_t in_end_ = 0;
    bool file_eof_ = false;

    uint64_t bit_buf_ = 0;
    int bit_cnt_ = 0;

    std::vector<uint8_t> win_;
    uint64_t read_pos_ = 0;
    uint64_t write_pos_ = 0;

    State state_ = State::EOF_REACHED;
    bool bfinal_ = false;
    uint32_t stored_rem_ = 0;

    // Pending match if paused across output chunk boundary
    uint32_t pending_len_ = 0;
    uint32_t pending_dist_ = 0;

    HuffTable litlen_tab_;
    HuffTable dist_tab_;
    HuffTable fixed_litlen_tab_;
    HuffTable fixed_dist_tab_;
    bool fixed_built_ = false;
    const HuffTable* cur_litlen_ = nullptr;
    const HuffTable* cur_dist_ = nullptr;

    std::string hdr_tmp_;
    std::string plus_tmp_;

    bool fill_in_buf() {
        if (in_pos_ < in_end_) return true;
        if (file_eof_) return false;
        in_pos_ = 0;
        in_end_ = std::fread(in_buf_.data(), 1, IN_BUF_SIZE, fp_);
        if (in_end_ == 0) {
            file_eof_ = true;
            return false;
        }
        return true;
    }

    int read_raw_byte() {
        if (bit_cnt_ >= 8) {
            int b = static_cast<int>(bit_buf_ & 0xFFu);
            bit_buf_ >>= 8;
            bit_cnt_ -= 8;
            return b;
        }
        bit_buf_ = 0;
        bit_cnt_ = 0;
        if (!fill_in_buf()) return -1;
        return in_buf_[in_pos_++];
    }

    inline void ensure_bits(int n) {
        while (bit_cnt_ < n) {
            if (in_pos_ < in_end_) {
                if (in_end_ - in_pos_ >= 8 && bit_cnt_ <= 56) {
                    uint64_t chunk;
                    std::memcpy(&chunk, in_buf_.data() + in_pos_, 8);
                    if (bit_cnt_ == 0) {
                        bit_buf_ = chunk;
                        in_pos_ += 8;
                        bit_cnt_ = 64;
                        continue;
                    }
                    int take = (64 - bit_cnt_) >> 3;
                    if (take > 0) {
                        uint64_t mask = (1ULL << (take << 3)) - 1ULL;
                        bit_buf_ |= (chunk & mask) << bit_cnt_;
                        in_pos_ += static_cast<size_t>(take);
                        bit_cnt_ += take << 3;
                        continue;
                    }
                }
                bit_buf_ |= static_cast<uint64_t>(in_buf_[in_pos_++]) << bit_cnt_;
                bit_cnt_ += 8;
            } else if (!fill_in_buf()) {
                break;
            }
        }
    }

    inline uint32_t get_bits(int n) {
        if (n == 0) return 0;
        ensure_bits(n);
        if (bit_cnt_ < n) {
            throw std::runtime_error("Unexpected EOF in compressed stream");
        }
        uint32_t v = static_cast<uint32_t>(bit_buf_ & ((1ULL << n) - 1ULL));
        bit_buf_ >>= n;
        bit_cnt_ -= n;
        return v;
    }

    inline uint32_t decode_sym(const HuffTable& tab) {
        ensure_bits(15);
        uint32_t entry = tab.fast[bit_buf_ & FAST_MASK];
        if (entry == 0) {
            throw std::runtime_error("Invalid Huffman code in deflate stream");
        }
        int len = static_cast<int>(entry & 31u);
        if (len > 15) {
            int sub_bits = len - 16;
            uint32_t sub_base = entry >> 5;
            uint32_t sub_idx = static_cast<uint32_t>((bit_buf_ >> FAST_BITS) & ((1u << sub_bits) - 1u));
            entry = tab.sub[sub_base + sub_idx];
            if (entry == 0) {
                throw std::runtime_error("Invalid subtable Huffman code in deflate stream");
            }
            len = static_cast<int>(entry & 31u);
        }
        if (bit_cnt_ < len) {
            throw std::runtime_error("Unexpected EOF decoding Huffman code");
        }
        bit_buf_ >>= len;
        bit_cnt_ -= len;
        return entry >> 5;
    }

    void build_fixed_tables() {
        if (fixed_built_) return;
        uint8_t ll[288];
        for (int i = 0; i <= 143; ++i) ll[i] = 8;
        for (int i = 144; i <= 255; ++i) ll[i] = 9;
        for (int i = 256; i <= 279; ++i) ll[i] = 7;
        for (int i = 280; i <= 287; ++i) ll[i] = 8;
        fixed_litlen_tab_.build(ll, 288);

        uint8_t dl[32];
        for (int i = 0; i < 32; ++i) dl[i] = 5;
        fixed_dist_tab_.build(dl, 32);
        fixed_built_ = true;
    }

    void init_stream() {
        if (!fill_in_buf()) {
            state_ = State::EOF_REACHED;
            return;
        }
        if (in_end_ >= 2 && in_buf_[0] == 0x1f && in_buf_[1] == 0x8b) {
            state_ = State::GZ_HEADER;
        } else {
            state_ = State::RAW_PASSTHROUGH;
        }
    }

    bool parse_gz_header() {
        // Align to byte boundary first
        int drop = bit_cnt_ & 7;
        if (drop) {
            bit_buf_ >>= drop;
            bit_cnt_ -= drop;
        }
        int id1 = read_raw_byte();
        if (id1 < 0) {
            state_ = State::EOF_REACHED;
            return false;
        }
        int id2 = read_raw_byte();
        int cm = read_raw_byte();
        int flg = read_raw_byte();
        if (id1 != 0x1f || id2 != 0x8b || cm != 8 || flg < 0) {
            throw std::runtime_error("Invalid GZIP member header");
        }
        for (int i = 0; i < 6; ++i) {
            if (read_raw_byte() < 0) throw std::runtime_error("Truncated GZIP header");
        }
        if (flg & 0x04) { // FEXTRA
            int xlo = read_raw_byte();
            int xhi = read_raw_byte();
            if (xlo < 0 || xhi < 0) throw std::runtime_error("Truncated GZIP FEXTRA");
            int xlen = xlo | (xhi << 8);
            for (int i = 0; i < xlen; ++i) {
                if (read_raw_byte() < 0) throw std::runtime_error("Truncated GZIP FEXTRA data");
            }
        }
        if (flg & 0x08) { // FNAME
            while (true) {
                int c = read_raw_byte();
                if (c < 0) throw std::runtime_error("Truncated GZIP FNAME");
                if (c == 0) break;
            }
        }
        if (flg & 0x10) { // FCOMMENT
            while (true) {
                int c = read_raw_byte();
                if (c < 0) throw std::runtime_error("Truncated GZIP FCOMMENT");
                if (c == 0) break;
            }
        }
        if (flg & 0x02) { // FHCRC
            if (read_raw_byte() < 0 || read_raw_byte() < 0) {
                throw std::runtime_error("Truncated GZIP FHCRC");
            }
        }
        state_ = State::DEFLATE_BLOCK_HDR;
        return true;
    }

    void parse_dynamic_tables() {
        static const uint8_t cl_order[19] = {
            16, 17, 18, 0, 8, 7, 9, 6, 10, 5, 11, 4, 12, 3, 13, 2, 14, 1, 15
        };
        int hlit = static_cast<int>(get_bits(5)) + 257;
        int hdist = static_cast<int>(get_bits(5)) + 1;
        int hclen = static_cast<int>(get_bits(4)) + 4;

        uint8_t cl_len[19] = {0};
        for (int i = 0; i < hclen; ++i) {
            cl_len[cl_order[i]] = static_cast<uint8_t>(get_bits(3));
        }
        HuffTable cl_tab;
        cl_tab.build(cl_len, 19);

        uint8_t lengths[288 + 32] = {0};
        int total = hlit + hdist;
        int idx = 0;
        while (idx < total) {
            uint32_t sym = decode_sym(cl_tab);
            if (sym < 16) {
                lengths[idx++] = static_cast<uint8_t>(sym);
            } else if (sym == 16) {
                if (idx == 0) throw std::runtime_error("Invalid repeat code 16 at start");
                int rep = static_cast<int>(get_bits(2)) + 3;
                uint8_t prev = lengths[idx - 1];
                if (idx + rep > total) throw std::runtime_error("Code length overflow");
                for (int r = 0; r < rep; ++r) lengths[idx++] = prev;
            } else if (sym == 17) {
                int rep = static_cast<int>(get_bits(3)) + 3;
                if (idx + rep > total) throw std::runtime_error("Code length overflow");
                for (int r = 0; r < rep; ++r) lengths[idx++] = 0;
            } else if (sym == 18) {
                int rep = static_cast<int>(get_bits(7)) + 11;
                if (idx + rep > total) throw std::runtime_error("Code length overflow");
                for (int r = 0; r < rep; ++r) lengths[idx++] = 0;
            } else {
                throw std::runtime_error("Invalid code length symbol");
            }
        }
        litlen_tab_.build(lengths, hlit);
        dist_tab_.build(lengths + hlit, hdist);
        cur_litlen_ = &litlen_tab_;
        cur_dist_ = &dist_tab_;
    }

    bool produce_more() {
        static const uint16_t len_base[29] = {
            3, 4, 5, 6, 7, 8, 9, 10, 11, 13, 15, 17, 19, 23, 27, 31,
            35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258
        };
        static const uint8_t len_extra[29] = {
            0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2, 2,
            3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0
        };
        static const uint16_t dist_base[30] = {
            1, 2, 3, 4, 5, 7, 9, 13, 17, 25, 33, 49, 65, 97, 129, 193,
            257, 385, 513, 769, 1025, 1537, 2049, 3073, 4097, 6145,
            8193, 12289, 16385, 24577
        };
        static const uint8_t dist_extra[30] = {
            0, 0, 0, 0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6,
            7, 7, 8, 8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13
        };

        // Keep at most 64 KB unflushed so 32 KB history in 128 KB ring is always preserved.
        const uint32_t max_unflushed = 65536u;

        while (write_pos_ - read_pos_ < max_unflushed) {
            if (state_ == State::EOF_REACHED) {
                return write_pos_ != read_pos_;
            }

            if (state_ == State::RAW_PASSTHROUGH) {
                if (!fill_in_buf()) {
                    state_ = State::EOF_REACHED;
                    break;
                }
                uint32_t space = max_unflushed - static_cast<uint32_t>(write_pos_ - read_pos_);
                uint32_t w = static_cast<uint32_t>(write_pos_ & WIN_MASK);
                uint32_t contig = WIN_SIZE - w;
                size_t avail = in_end_ - in_pos_;
                size_t n = avail;
                if (n > space) n = space;
                if (n > contig) n = contig;
                std::memcpy(win_.data() + w, in_buf_.data() + in_pos_, n);
                in_pos_ += n;
                write_pos_ += static_cast<uint32_t>(n);
                continue;
            }

            if (state_ == State::GZ_HEADER) {
                if (!parse_gz_header()) break;
                continue;
            }

            if (state_ == State::DEFLATE_BLOCK_HDR) {
                bfinal_ = (get_bits(1) != 0);
                uint32_t btype = get_bits(2);
                if (btype == 0) {
                    int drop = bit_cnt_ & 7;
                    bit_buf_ >>= drop;
                    bit_cnt_ -= drop;
                    uint32_t len = get_bits(16);
                    uint32_t nlen = get_bits(16);
                    if ((len ^ 0xFFFFu) != nlen) {
                        throw std::runtime_error("Corrupt stored block length in deflate");
                    }
                    stored_rem_ = len;
                    state_ = State::DEFLATE_STORED;
                } else if (btype == 1) {
                    build_fixed_tables();
                    cur_litlen_ = &fixed_litlen_tab_;
                    cur_dist_ = &fixed_dist_tab_;
                    state_ = State::DEFLATE_HUFFMAN;
                } else if (btype == 2) {
                    parse_dynamic_tables();
                    state_ = State::DEFLATE_HUFFMAN;
                } else {
                    throw std::runtime_error("Invalid deflate block type 3");
                }
                continue;
            }

            if (state_ == State::DEFLATE_STORED) {
                while (stored_rem_ > 0 && (write_pos_ - read_pos_) < max_unflushed) {
                    int b = read_raw_byte();
                    if (b < 0) throw std::runtime_error("Truncated stored block");
                    win_[write_pos_ & WIN_MASK] = static_cast<uint8_t>(b);
                    ++write_pos_;
                    --stored_rem_;
                }
                if (stored_rem_ == 0) {
                    state_ = bfinal_ ? State::GZ_TRAILER : State::DEFLATE_BLOCK_HDR;
                }
                continue;
            }

            if (state_ == State::DEFLATE_HUFFMAN) {
                if (pending_len_ > 0) {
                    while (pending_len_ > 0 && (write_pos_ - read_pos_) < max_unflushed) {
                        win_[write_pos_ & WIN_MASK] = win_[(write_pos_ - pending_dist_) & WIN_MASK];
                        ++write_pos_;
                        --pending_len_;
                    }
                    if (pending_len_ > 0) break;
                }

                uint8_t* const wptr = win_.data();
                while ((write_pos_ - read_pos_) + 260u <= max_unflushed) {
                    uint32_t sym = decode_sym(*cur_litlen_);
                    if (sym < 256u) {
                        wptr[write_pos_ & WIN_MASK] = static_cast<uint8_t>(sym);
                        ++write_pos_;
                    } else if (sym == 256u) {
                        state_ = bfinal_ ? State::GZ_TRAILER : State::DEFLATE_BLOCK_HDR;
                        break;
                    } else {
                        uint32_t lidx = sym - 257u;
                        if (lidx >= 29u) throw std::runtime_error("Invalid length symbol");
                        uint32_t length = len_base[lidx] + get_bits(len_extra[lidx]);
                        uint32_t dsym = decode_sym(*cur_dist_);
                        if (dsym >= 30u) throw std::runtime_error("Invalid distance symbol");
                        uint32_t dist = dist_base[dsym] + get_bits(dist_extra[dsym]);

                        uint32_t dst = write_pos_ & WIN_MASK;
                        uint32_t src = (write_pos_ - dist) & WIN_MASK;
                        if (dist >= 8u && dst + length <= WIN_SIZE && src + length <= WIN_SIZE) {
                            // Fast non-overlapping 8-byte copy
                            uint32_t copied = 0;
                            while (copied + 8u <= length) {
                                std::memcpy(wptr + dst + copied, wptr + src + copied, 8);
                                copied += 8u;
                            }
                            while (copied < length) {
                                wptr[dst + copied] = wptr[src + copied];
                                ++copied;
                            }
                            write_pos_ += length;
                        } else {
                            for (uint32_t i = 0; i < length; ++i) {
                                wptr[write_pos_ & WIN_MASK] = wptr[(write_pos_ - dist) & WIN_MASK];
                                ++write_pos_;
                            }
                        }
                    }
                }

                // If near max_unflushed, decode one step carefully if needed or return buffered bytes
                if (state_ == State::DEFLATE_HUFFMAN && write_pos_ != read_pos_) {
                    break;
                }
                continue;
            }

            if (state_ == State::GZ_TRAILER) {
                int drop = bit_cnt_ & 7;
                bit_buf_ >>= drop;
                bit_cnt_ -= drop;
                for (int i = 0; i < 8; ++i) {
                    if (read_raw_byte() < 0) {
                        throw std::runtime_error("Truncated GZIP 8-byte trailer");
                    }
                }
                // Check if another concatenated GZIP member follows
                state_ = State::GZ_HEADER;
                continue;
            }
        }
        return write_pos_ != read_pos_;
    }
};

} // namespace prism
