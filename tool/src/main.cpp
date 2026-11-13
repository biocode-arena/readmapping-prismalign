#include "gz_reader.hpp"
#include "illumina_mapper.hpp"
#include "index.hpp"
#include "long_mapper.hpp"
#include "reference.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdio>
#include <cstdlib>
#include <deque>
#include <iostream>
#include <mutex>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

namespace prism {

struct ManifestInfo {
    std::string sample;
    std::string tech;
    std::vector<std::string> files;
};

static std::string trim_str(const std::string& s) {
    size_t b = 0;
    while (b < s.size() && static_cast<unsigned char>(s[b]) <= ' ') ++b;
    size_t e = s.size();
    while (e > b && static_cast<unsigned char>(s[e - 1]) <= ' ') --e;
    return s.substr(b, e - b);
}

static std::string dirname_of(const std::string& path) {
    size_t pos = path.find_last_of('/');
    if (pos == std::string::npos) return ".";
    if (pos == 0) return "/";
    return path.substr(0, pos);
}

static std::string resolve_rel_path(const std::string& base_dir, const std::string& rel) {
    if (!rel.empty() && rel[0] == '/') return rel;
    return base_dir + "/" + rel;
}

static ManifestInfo parse_manifest(const std::string& manifest_path) {
    GzReader rdr(manifest_path);
    std::string header, row;
    while (rdr.getline(header)) {
        header = trim_str(header);
        if (!header.empty()) break;
    }
    while (rdr.getline(row)) {
        row = trim_str(row);
        if (!row.empty()) break;
    }
    if (row.empty()) {
        throw std::runtime_error("Empty or missing data row in manifest: " + manifest_path);
    }

    std::vector<std::string> cols;
    size_t start = 0;
    while (true) {
        size_t tab = row.find('\t', start);
        if (tab == std::string::npos) {
            cols.push_back(trim_str(row.substr(start)));
            break;
        }
        cols.push_back(trim_str(row.substr(start, tab - start)));
        start = tab + 1;
    }
    if (cols.size() < 3) {
        throw std::runtime_error("Expected 3 tab-separated columns in manifest: " + manifest_path);
    }

    ManifestInfo info;
    info.sample = cols[0];
    info.tech = cols[1];
    for (char& c : info.tech) {
        if (c >= 'A' && c <= 'Z') c = static_cast<char>(c - 'A' + 'a');
    }

    const std::string mdir = dirname_of(manifest_path);
    const std::string& flist = cols[2];
    size_t fstart = 0;
    while (true) {
        size_t comma = flist.find(',', fstart);
        std::string item = (comma == std::string::npos)
                         ? trim_str(flist.substr(fstart))
                         : trim_str(flist.substr(fstart, comma - fstart));
        if (!item.empty()) {
            info.files.push_back(resolve_rel_path(mdir, item));
        }
        if (comma == std::string::npos) break;
        fstart = comma + 1;
    }
    return info;
}

static void write_sam_header(FILE* out_fp, const Reference& ref) {
    std::string hdr;
    hdr.reserve(ref.contigs.size() * 48 + 64);
    hdr.append("@HD\tVN:1.6\tSO:unsorted\n");
    for (const auto& ctg : ref.contigs) {
        hdr.append("@SQ\tSN:");
        hdr.append(ctg.name);
        hdr.append("\tLN:");
        append_uint(hdr, ctg.length);
        hdr.push_back('\n');
    }
    hdr.append("@PG\tID:PrismAlign\tPN:PrismAlign\tVN:0.1.0\n");
    if (std::fwrite(hdr.data(), 1, hdr.size(), out_fp) != hdr.size()) {
        throw std::runtime_error("Failed writing SAM header");
    }
}

static void run_illumina_pipeline(
    const Reference& ref,
    const SyncmerIndex& idx,
    const std::string& fq1_path,
    const std::string& fq2_path,
    FILE* out_fp,
    int num_threads
) {
    IlluminaMapper mapper(ref, idx);
    GzReader r1(fq1_path);
    GzReader r2(fq2_path);

    constexpr size_t CALIB_BATCH = 3072;
    constexpr size_t WORK_BATCH = 2048;

    // Read first calibration batch concurrently on 2 threads if available
    std::vector<FastqPair> first_batch;
    first_batch.reserve(CALIB_BATCH);
    {
        std::vector<FastqSingle> v1, v2;
        v1.reserve(CALIB_BATCH);
        v2.reserve(CALIB_BATCH);
        std::exception_ptr ep1 = nullptr, ep2 = nullptr;

        auto read_r1 = [&]() {
            try {
                FastqSingle rec;
                while (v1.size() < CALIB_BATCH && r1.read_fastq_record(rec.name, rec.seq, rec.qual)) {
                    v1.push_back(std::move(rec));
                }
            } catch (...) { ep1 = std::current_exception(); }
        };
        auto read_r2 = [&]() {
            try {
                FastqSingle rec;
                while (v2.size() < CALIB_BATCH && r2.read_fastq_record(rec.name, rec.seq, rec.qual)) {
                    v2.push_back(std::move(rec));
                }
            } catch (...) { ep2 = std::current_exception(); }
        };

        if (num_threads >= 2) {
            std::thread t(read_r2);
            read_r1();
            t.join();
        } else {
            read_r1();
            read_r2();
        }
        if (ep1) std::rethrow_exception(ep1);
        if (ep2) std::rethrow_exception(ep2);
        if (v1.size() != v2.size()) {
            throw std::runtime_error("Mismatched read counts between paired FASTQ files");
        }
        first_batch.resize(v1.size());
        for (size_t i = 0; i < v1.size(); ++i) {
            first_batch[i] = FastqPair{
                std::move(v1[i].name), std::move(v1[i].seq), std::move(v1[i].qual),
                std::move(v2[i].name), std::move(v2[i].seq), std::move(v2[i].qual)
            };
        }
    }

    if (first_batch.empty()) return;

    // Parallel insert-size calibration across all num_threads threads
    if (num_threads <= 1) {
        mapper.calibrate_insert_size(first_batch);
    } else {
        std::vector<std::vector<int32_t>> thread_spans(static_cast<size_t>(num_threads));
        std::atomic<size_t> next_cal{0};
        auto calib_fn = [&](int tid) {
            IlluminaWorkerScratch ws;
            auto& loc = thread_spans[static_cast<size_t>(tid)];
            loc.reserve(first_batch.size() / static_cast<size_t>(num_threads) + 64);
            while (true) {
                size_t beg = next_cal.fetch_add(64, std::memory_order_relaxed);
                if (beg >= first_batch.size()) break;
                size_t end = std::min(first_batch.size(), beg + 64);
                for (size_t i = beg; i < end; ++i) {
                    int32_t sp = 0;
                    if (mapper.sample_calib_span(first_batch[i], ws, sp)) {
                        loc.push_back(sp);
                    }
                }
            }
        };
        std::vector<std::thread> cpool;
        for (int t = 1; t < num_threads; ++t) cpool.emplace_back(calib_fn, t);
        calib_fn(0);
        for (auto& th : cpool) th.join();

        std::vector<int32_t> merged_spans;
        size_t total_sp = 0;
        for (const auto& v : thread_spans) total_sp += v.size();
        merged_spans.reserve(total_sp);
        for (const auto& v : thread_spans) merged_spans.insert(merged_spans.end(), v.begin(), v.end());
        mapper.finalize_insert_stats(merged_spans);
    }

    std::mutex out_mtx;
    auto flush_sam = [&](std::string& buf) {
        if (buf.empty()) return;
        std::lock_guard<std::mutex> lk(out_mtx);
        if (std::fwrite(buf.data(), 1, buf.size(), out_fp) != buf.size()) {
            throw std::runtime_error("Error writing SAM records");
        }
        buf.clear();
    };

    if (num_threads <= 1) {
        IlluminaWorkerScratch ws;
        std::string sam_buf;
        sam_buf.reserve(1u << 20);
        for (const auto& pr : first_batch) {
            mapper.map_pair(pr, ws, sam_buf);
            if (sam_buf.size() >= (1u << 20)) flush_sam(sam_buf);
        }
        std::vector<FastqPair>().swap(first_batch);
        FastqPair pr;
        while (true) {
            bool ok1 = r1.read_fastq_record(pr.name1, pr.seq1, pr.qual1);
            bool ok2 = r2.read_fastq_record(pr.name2, pr.seq2, pr.qual2);
            if (ok1 != ok2) throw std::runtime_error("Mismatched read counts in paired FASTQ");
            if (!ok1) break;
            mapper.map_pair(pr, ws, sam_buf);
            if (sam_buf.size() >= (1u << 20)) flush_sam(sam_buf);
        }
        flush_sam(sam_buf);
        return;
    }

    // Unified Cooperative Producer-Worker Pool:
    // Strictly <= num_threads OS threads total (num_threads - 1 spawned + main thread).
    // Any available worker opportunistically decompresses r1 or r2 in parallel when the
    // ready queue dips below watermark, and otherwise all num_threads cores map batches!
    std::mutex q_mtx;
    std::condition_variable cv;
    std::deque<std::vector<FastqSingle>> q1_ready, q2_ready;
    std::deque<std::vector<FastqPair>> pair_queue;
    bool r1_busy = false, r2_busy = false;
    bool r1_eof = false, r2_eof = false;
    std::exception_ptr worker_err = nullptr;
    const size_t max_pair_queue = static_cast<size_t>(std::max(8, num_threads * 3));
    constexpr size_t max_side_ready = 4;

    // Seed pair_queue immediately with chunks of first_batch so all workers start immediately
    for (size_t off = 0; off < first_batch.size(); off += WORK_BATCH) {
        size_t end = std::min(first_batch.size(), off + WORK_BATCH);
        std::vector<FastqPair> sub;
        sub.reserve(end - off);
        for (size_t i = off; i < end; ++i) {
            sub.push_back(std::move(first_batch[i]));
        }
        pair_queue.push_back(std::move(sub));
    }
    std::vector<FastqPair>().swap(first_batch);

    auto try_zip_locked = [&]() {
        while (!q1_ready.empty() && !q2_ready.empty()) {
            auto v1 = std::move(q1_ready.front());
            q1_ready.pop_front();
            auto v2 = std::move(q2_ready.front());
            q2_ready.pop_front();
            if (v1.size() != v2.size()) {
                throw std::runtime_error("Mismatched read counts between paired FASTQ files");
            }
            std::vector<FastqPair> batch(v1.size());
            for (size_t i = 0; i < v1.size(); ++i) {
                batch[i] = FastqPair{
                    std::move(v1[i].name), std::move(v1[i].seq), std::move(v1[i].qual),
                    std::move(v2[i].name), std::move(v2[i].seq), std::move(v2[i].qual)
                };
            }
            pair_queue.push_back(std::move(batch));
        }
    };

    auto worker_fn = [&]() {
        try {
            IlluminaWorkerScratch ws;
            std::string sam_buf;
            sam_buf.reserve(1u << 20);

            while (true) {
                int action = 0; // 1 = read r1, 2 = read r2, 3 = map batch
                std::vector<FastqPair> batch;

                {
                    std::unique_lock<std::mutex> lk(q_mtx);
                    while (true) {
                        if (worker_err) return;

                        // Keep pipeline topped up so workers never starve on GZIP I/O
                        if (!r1_busy && !r1_eof && q1_ready.size() < max_side_ready && pair_queue.size() < max_pair_queue) {
                            r1_busy = true;
                            action = 1;
                            break;
                        }
                        if (!r2_busy && !r2_eof && q2_ready.size() < max_side_ready && pair_queue.size() < max_pair_queue) {
                            r2_busy = true;
                            action = 2;
                            break;
                        }
                        if (!pair_queue.empty()) {
                            batch = std::move(pair_queue.front());
                            pair_queue.pop_front();
                            action = 3;
                            break;
                        }
                        if (r1_eof && !r1_busy && r2_eof && !r2_busy) {
                            if (!q1_ready.empty() || !q2_ready.empty()) {
                                throw std::runtime_error("Mismatched read counts between paired FASTQ files");
                            }
                            action = 0;
                            break;
                        }
                        cv.wait(lk);
                    }
                }

                if (action == 0) break;

                if (action == 1) {
                    std::vector<FastqSingle> v1;
                    v1.reserve(WORK_BATCH);
                    FastqSingle rec;
                    while (v1.size() < WORK_BATCH && r1.read_fastq_record(rec.name, rec.seq, rec.qual)) {
                        v1.push_back(std::move(rec));
                    }
                    bool hit_eof = (v1.size() < WORK_BATCH);
                    {
                        std::lock_guard<std::mutex> lk(q_mtx);
                        r1_busy = false;
                        if (!v1.empty()) q1_ready.push_back(std::move(v1));
                        if (hit_eof) r1_eof = true;
                        try_zip_locked();
                    }
                    cv.notify_all();
                } else if (action == 2) {
                    std::vector<FastqSingle> v2;
                    v2.reserve(WORK_BATCH);
                    FastqSingle rec;
                    while (v2.size() < WORK_BATCH && r2.read_fastq_record(rec.name, rec.seq, rec.qual)) {
                        v2.push_back(std::move(rec));
                    }
                    bool hit_eof = (v2.size() < WORK_BATCH);
                    {
                        std::lock_guard<std::mutex> lk(q_mtx);
                        r2_busy = false;
                        if (!v2.empty()) q2_ready.push_back(std::move(v2));
                        if (hit_eof) r2_eof = true;
                        try_zip_locked();
                    }
                    cv.notify_all();
                } else {
                    cv.notify_all();
                    for (const auto& pr : batch) {
                        mapper.map_pair(pr, ws, sam_buf);
                        if (sam_buf.size() >= (1u << 20)) flush_sam(sam_buf);
                    }
                }
            }

            flush_sam(sam_buf);
        } catch (...) {
            {
                std::lock_guard<std::mutex> lk(q_mtx);
                r1_busy = false;
                r2_busy = false;
                if (!worker_err) worker_err = std::current_exception();
            }
            cv.notify_all();
        }
    };

    std::vector<std::thread> pool;
    pool.reserve(static_cast<size_t>(num_threads - 1));
    for (int t = 1; t < num_threads; ++t) {
        pool.emplace_back(worker_fn);
    }
    worker_fn();
    for (auto& th : pool) th.join();

    if (worker_err) std::rethrow_exception(worker_err);
}

static void run_long_pipeline(
    const Reference& ref,
    const SyncmerIndex& idx,
    const std::string& fq_path,
    bool is_hifi,
    FILE* out_fp,
    int num_threads
) {
    LongMapper mapper(ref, idx, is_hifi);
    GzReader rdr(fq_path);

    std::mutex out_mtx;
    auto flush_sam = [&](std::string& buf) {
        if (buf.empty()) return;
        std::lock_guard<std::mutex> lk(out_mtx);
        if (std::fwrite(buf.data(), 1, buf.size(), out_fp) != buf.size()) {
            throw std::runtime_error("Error writing SAM records");
        }
        buf.clear();
    };

    if (num_threads <= 1) {
        LongWorkerScratch ws;
        std::string sam_buf;
        sam_buf.reserve(1u << 21);
        FastqSingle rec;
        while (rdr.read_fastq_record(rec.name, rec.seq, rec.qual)) {
            mapper.map_read(rec, ws, sam_buf);
            if (sam_buf.size() >= (1u << 21)) flush_sam(sam_buf);
        }
        flush_sam(sam_buf);
        return;
    }

    // Cooperative single-read work queue for fine-grained load balance across 0.5-95 kb reads
    std::mutex q_mtx;
    std::condition_variable cv;
    std::deque<FastqSingle> queue;
    bool rdr_busy = false;
    bool rdr_eof = false;
    std::exception_ptr worker_err = nullptr;
    const size_t max_queue = static_cast<size_t>(num_threads * 24);
    constexpr size_t READ_BURST = 16;

    auto worker_fn = [&]() {
        try {
            LongWorkerScratch ws;
            std::string sam_buf;
            sam_buf.reserve(1u << 21);
            while (true) {
                int action = 0; // 1 = read burst, 2 = map single read
                FastqSingle rec;
                {
                    std::unique_lock<std::mutex> lk(q_mtx);
                    while (true) {
                        if (worker_err) return;
                        if (!rdr_busy && !rdr_eof && queue.size() < max_queue) {
                            rdr_busy = true;
                            action = 1;
                            break;
                        }
                        if (!queue.empty()) {
                            rec = std::move(queue.front());
                            queue.pop_front();
                            action = 2;
                            break;
                        }
                        if (rdr_eof && !rdr_busy) {
                            action = 0;
                            break;
                        }
                        cv.wait(lk);
                    }
                }
                if (action == 0) break;
                if (action == 1) {
                    std::vector<FastqSingle> burst;
                    burst.reserve(READ_BURST);
                    FastqSingle tmp;
                    while (burst.size() < READ_BURST && rdr.read_fastq_record(tmp.name, tmp.seq, tmp.qual)) {
                        burst.push_back(std::move(tmp));
                    }
                    bool hit_eof = (burst.size() < READ_BURST);
                    bool have_inline = false;
                    if (!burst.empty()) {
                        rec = std::move(burst.back());
                        burst.pop_back();
                        have_inline = true;
                    }
                    {
                        std::lock_guard<std::mutex> lk(q_mtx);
                        rdr_busy = false;
                        for (auto& b : burst) queue.push_back(std::move(b));
                        if (hit_eof) rdr_eof = true;
                    }
                    cv.notify_all();
                    if (have_inline) {
                        mapper.map_read(rec, ws, sam_buf);
                        if (sam_buf.size() >= (1u << 21)) flush_sam(sam_buf);
                    }
                } else {
                    if (queue.size() < max_queue / 2) cv.notify_all();
                    mapper.map_read(rec, ws, sam_buf);
                    if (sam_buf.size() >= (1u << 21)) flush_sam(sam_buf);
                }
            }
            flush_sam(sam_buf);
        } catch (...) {
            {
                std::lock_guard<std::mutex> lk(q_mtx);
                rdr_busy = false;
                if (!worker_err) worker_err = std::current_exception();
            }
            cv.notify_all();
        }
    };

    std::vector<std::thread> pool;
    pool.reserve(static_cast<size_t>(num_threads - 1));
    for (int t = 1; t < num_threads; ++t) {
        pool.emplace_back(worker_fn);
    }
    worker_fn();
    for (auto& th : pool) th.join();

    if (worker_err) std::rethrow_exception(worker_err);
}

} // namespace prism

int main(int argc, char** argv) {
    if (argc < 5) {
        std::cerr << "Usage: prismalign <ref.fa> <manifest.tsv> <out.sam> <threads>\n";
        return 1;
    }

    try {
        const std::string ref_path = argv[1];
        const std::string manifest_path = argv[2];
        const std::string out_sam_path = argv[3];
        const int threads = std::clamp(std::atoi(argv[4]), 1, 256);

        auto t0 = std::chrono::steady_clock::now();

        prism::ManifestInfo manifest = prism::parse_manifest(manifest_path);

        prism::Reference ref;
        ref.load_fasta(ref_path);

        int k = 15, s = 11;
        if (manifest.tech == "illumina") {
            k = 15; s = 11;
        } else if (manifest.tech == "ont") {
            k = 15; s = 9;
        } else if (manifest.tech == "hifi") {
            k = 17; s = 11;
        } else {
            throw std::runtime_error("Unsupported technology in manifest: " + manifest.tech);
        }

        prism::SyncmerIndex index;
        index.build(ref, k, s, threads);

        auto t_idx = std::chrono::steady_clock::now();

        FILE* out_fp = std::fopen(out_sam_path.c_str(), "wb");
        if (!out_fp) {
            throw std::runtime_error("Cannot open output SAM file: " + out_sam_path);
        }
        std::vector<char> out_vbuf(4u << 20);
        std::setvbuf(out_fp, out_vbuf.data(), _IOFBF, out_vbuf.size());

        prism::write_sam_header(out_fp, ref);

        if (manifest.tech == "illumina") {
            if (manifest.files.size() < 2) {
                std::fclose(out_fp);
                throw std::runtime_error("Illumina manifest requires two FASTQ files");
            }
            prism::run_illumina_pipeline(ref, index, manifest.files[0], manifest.files[1], out_fp, threads);
        } else {
            if (manifest.files.empty()) {
                std::fclose(out_fp);
                throw std::runtime_error("Long-read manifest requires one FASTQ file");
            }
            bool is_hifi = (manifest.tech == "hifi");
            prism::run_long_pipeline(ref, index, manifest.files[0], is_hifi, out_fp, threads);
        }

        std::fflush(out_fp);
        std::fclose(out_fp);

        auto t_end = std::chrono::steady_clock::now();
        double dt_idx = std::chrono::duration<double>(t_idx - t0).count();
        double dt_tot = std::chrono::duration<double>(t_end - t0).count();
        std::cerr << "[PrismAlign] tech=" << manifest.tech
                  << " ref_bp=" << ref.total_bp
                  << " seeds=" << index.total_seeds
                  << " idx_s=" << dt_idx
                  << " total_s=" << dt_tot << "\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "[PrismAlign ERROR] " << ex.what() << "\n";
        return 1;
    }
}
