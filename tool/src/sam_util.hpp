#pragma once

#include "reference.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

namespace prism {

struct CigarOp {
    char op;      // 'M', 'I', 'D', 'S'
    uint32_t len;
};

// Sanitize, clamp to [ctg_start, ctg_end), merge ops, and validate query/ref lengths.
// Returns false if no valid reference-consuming alignment remains inside the contig.
inline bool finalize_cigar(
    const Contig& ctg,
    uint32_t& gpos_inout,
    uint32_t qlen,
    uint32_t left_clip,
    uint32_t right_clip,
    std::vector<CigarOp>& core_ops, // only 'M', 'I', 'D' covering qlen - left_clip - right_clip
    std::string& cigar_str_out,
    uint32_t& ref_span_out
) {
    if (qlen == 0) return false;
    const uint32_t ctg_start = ctg.global_start;
    const uint32_t ctg_end = ctg.global_start + ctg.length;

    // 1. Trim left overhang if gpos_inout < ctg_start
    size_t head = 0;
    while (gpos_inout < ctg_start && head < core_ops.size()) {
        uint32_t need = ctg_start - gpos_inout;
        CigarOp& cur = core_ops[head];
        if (cur.op == 'I') {
            left_clip += cur.len;
            cur.len = 0;
            ++head;
        } else if (cur.op == 'D') {
            uint32_t take = std::min(need, cur.len);
            gpos_inout += take;
            cur.len -= take;
            if (cur.len == 0) ++head;
        } else { // 'M'
            uint32_t take = std::min(need, cur.len);
            gpos_inout += take;
            left_clip += take;
            cur.len -= take;
            if (cur.len == 0) ++head;
        }
    }
    // Strip any leading I or D adjacent to left soft-clip
    while (head < core_ops.size()) {
        if (core_ops[head].len == 0) {
            ++head;
        } else if (core_ops[head].op == 'I') {
            left_clip += core_ops[head].len;
            core_ops[head].len = 0;
            ++head;
        } else if (core_ops[head].op == 'D') {
            gpos_inout += core_ops[head].len;
            core_ops[head].len = 0;
            ++head;
        } else {
            break;
        }
    }

    if (head >= core_ops.size() || gpos_inout < ctg_start || gpos_inout >= ctg_end) {
        return false;
    }

    // Compute current ref_span of remaining core_ops[head..tail)
    size_t tail = core_ops.size();
    uint32_t ref_span = 0;
    for (size_t i = head; i < tail; ++i) {
        if (core_ops[i].op == 'M' || core_ops[i].op == 'D') {
            ref_span += core_ops[i].len;
        }
    }

    // 2. Trim right overhang if gpos_inout + ref_span > ctg_end
    while (gpos_inout + ref_span > ctg_end && tail > head) {
        uint32_t over = (gpos_inout + ref_span) - ctg_end;
        CigarOp& cur = core_ops[tail - 1];
        if (cur.len == 0) {
            --tail;
        } else if (cur.op == 'I') {
            right_clip += cur.len;
            cur.len = 0;
            --tail;
        } else if (cur.op == 'D') {
            uint32_t take = std::min(over, cur.len);
            ref_span -= take;
            cur.len -= take;
            if (cur.len == 0) --tail;
        } else { // 'M'
            uint32_t take = std::min(over, cur.len);
            ref_span -= take;
            right_clip += take;
            cur.len -= take;
            if (cur.len == 0) --tail;
        }
    }
    // Strip any trailing I or D adjacent to right soft-clip
    while (tail > head) {
        CigarOp& cur = core_ops[tail - 1];
        if (cur.len == 0) {
            --tail;
        } else if (cur.op == 'I') {
            right_clip += cur.len;
            cur.len = 0;
            --tail;
        } else if (cur.op == 'D') {
            ref_span -= cur.len;
            cur.len = 0;
            --tail;
        } else {
            break;
        }
    }

    if (head >= tail || ref_span == 0) {
        return false;
    }

    // 3. Merge adjacent identical ops and verify query/ref sums
    cigar_str_out.clear();
    uint32_t qsum = 0;
    uint32_t rsum = 0;
    char prev_op = 0;
    uint32_t prev_len = 0;

    auto push_merged = [&](char op, uint32_t len) {
        if (len == 0) return;
        if (op == prev_op) {
            prev_len += len;
        } else {
            if (prev_len > 0) {
                char buf[16];
                int n = std::snprintf(buf, sizeof(buf), "%u%c", prev_len, prev_op);
                cigar_str_out.append(buf, static_cast<size_t>(n));
            }
            prev_op = op;
            prev_len = len;
        }
        if (op == 'M' || op == 'I' || op == 'S') qsum += len;
        if (op == 'M' || op == 'D') rsum += len;
    };

    if (left_clip > 0) push_merged('S', left_clip);
    for (size_t i = head; i < tail; ++i) {
        if (core_ops[i].len > 0) {
            push_merged(core_ops[i].op, core_ops[i].len);
        }
    }
    if (right_clip > 0) push_merged('S', right_clip);
    if (prev_len > 0) {
        char buf[16];
        int n = std::snprintf(buf, sizeof(buf), "%u%c", prev_len, prev_op);
        cigar_str_out.append(buf, static_cast<size_t>(n));
    }

    if (qsum != qlen || rsum == 0 || gpos_inout < ctg_start || gpos_inout + rsum > ctg_end) {
        return false;
    }
    ref_span_out = rsum;
    return true;
}

inline void append_uint(std::string& out, uint32_t v) {
    char buf[16];
    int i = 0;
    do {
        buf[i++] = static_cast<char>('0' + (v % 10u));
        v /= 10u;
    } while (v > 0);
    while (i > 0) out.push_back(buf[--i]);
}

inline void append_int(std::string& out, int32_t v) {
    if (v < 0) {
        out.push_back('-');
        append_uint(out, static_cast<uint32_t>(-static_cast<int64_t>(v)));
    } else {
        append_uint(out, static_cast<uint32_t>(v));
    }
}

inline void make_rc_seq_qual(
    const std::string& seq,
    const std::string& qual,
    std::string& rc_seq,
    std::string& rc_qual
) {
    static const char rc_tab[256] = {
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','T','N','G','N','N','N','C','N','N','N','N','N','N','N','N',
        'N','N','N','N','A','A','N','N','N','N','N','N','N','N','N','N',
        'N','T','N','G','N','N','N','C','N','N','N','N','N','N','N','N',
        'N','N','N','N','A','A','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N',
        'N','N','N','N','N','N','N','N','N','N','N','N','N','N','N','N'
    };
    const size_t n = seq.size();
    rc_seq.resize(n);
    for (size_t i = 0; i < n; ++i) {
        rc_seq[i] = rc_tab[static_cast<uint8_t>(seq[n - 1 - i])];
    }
    if (qual.size() == n) {
        rc_qual.resize(n);
        for (size_t i = 0; i < n; ++i) {
            rc_qual[i] = qual[n - 1 - i];
        }
    } else {
        rc_qual = "*";
    }
}

} // namespace prism
