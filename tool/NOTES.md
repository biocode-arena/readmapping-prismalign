# PrismAlign (`v0.1.0`) — Technical & Algorithmic Notes

## 1. Overview & Architecture

**PrismAlign** is a standalone, zero-dependency C++17 multi-technology read mapper (`mapper/src/`) supporting paired-end Illumina short reads (`tech = illumina`) and single-end Oxford Nanopore (`tech = ont`) and PacBio HiFi (`tech = hifi`) long reads. Because `zlib` headers are unavailable in the build environment, PrismAlign includes a self-contained RFC 1952 (GZIP, including concatenated multi-member BGZF/`pigz` streams) + RFC 1951 (DEFLATE) + plain-text streaming FASTQ reader with 64-bit stream offsets.

### Source Layout (`mapper/`)
- `tool.json`: Tool metadata (`{"name": "PrismAlign", "version": "0.1.0"}`).
- `build.sh`: Compiles `src/main.cpp` into `bin/prismalign` using `g++ -O3 -std=c++17 -DNDEBUG -pthread -Wall -Wextra` with automatic `-march=native` probing.
- `run.sh`: Entry point `run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>` (builds `bin/prismalign` on demand if absent, then executes the binary).
- `src/gz_reader.hpp`: Self-contained streaming RFC 1952/1951 GZIP/DEFLATE & plain-text FASTQ reader (`GzReader`) with 10-bit primary + secondary Huffman tables and a 128 KB LZ77 window.
- `src/reference.hpp`: Chunked FASTA loader packing all contigs into a single 0-based global coordinate array (`0=A, 1=C, 2=G, 3=T, 4=N`) separated by 512-bp `N` sentinels so banded DP and bit-parallel scans never cross contig boundaries, plus an 8-kb monotonic block lookup table (`contig_lut`) providing $O(1)$ L1-cached `find_contig(gpos)` resolution even on assemblies with thousands of contigs.
- `src/index.hpp`: Strand-symmetric canonical open syncmer extractor and parallel 256-shard L2-cache-friendly CSR hash index (`SyncmerIndex`).
- `src/dp_align.hpp`: Native `unsigned __int128` ($\le 128\text{ bp}$), `2 x __int128` ($\le 256\text{ bp}$), and multi-word ($>256\text{ bp}$) Myers bit-parallel Levenshtein scanners (`myers_scan_pattern`), quality-aware ungapped verifier (`try_fast_ungapped`), adaptive banded affine-gap Smith-Waterman/Needleman-Wunsch (`banded_align_short`), optimal-breakpoint two-piece affine gap aligner for large structural indels (`banded_global_gap`), and banded X-drop end extension (`banded_xdrop_end`).
- `src/illumina_mapper.hpp`: Paired-end Illumina pipeline (`IlluminaMapper`) with parallel online insert-size calibration, asymmetric repeat-boundary fast path, concordant-pair-first screening, Myers mate rescue, 1-SNP seed neighborhood rescue, and posterior Phred MAPQ.
- `src/long_mapper.hpp`: Single-end ONT & PacBio HiFi pipeline (`LongMapper`) with Winnowmap-inspired 512-bp window high-frequency anchor rescue, $O(N)$ diagonal bin prefiltering, concave-gap collinear DP chaining, structural-indel sub-chain stitching, base-level CIGAR extension, and top-2 chain SNP tie-breaking.
- `src/sam_util.hpp`: Strict SAM boundary clamping and CIGAR sanitizer (`finalize_cigar`) enforcing contig bounds, valid outer soft-clipping (`S`), merged positive-length operations, and exact query/reference length invariants.
- `src/main.cpp`: Manifest parser, on-the-fly index builder, SAM header writer, and unified cooperative producer-worker CPU thread pool.

---

## 2. Algorithm

### 2.1 Index Construction (`SyncmerIndex`, `src/index.hpp`)
- **Strand-Symmetric Canonical Open Syncmers**: Following context-free open syncmer theory (Edgar 2021; Shaw & Yu 2022), a $k$-mer ($k$ odd) is selected iff the canonical $s$-mer ($s$ odd, $k - s$ even) at the exact symmetric center offset $t = (k - s)/2$ has strictly minimal 64-bit SplitMix hash among all $m = k - s + 1$ $s$-mers in the window. Because $s$ is odd (impossible for a valid $s$-mer to equal its own reverse complement) and $t$ sits at the exact center of $[0, m-1]$, forward and reverse-complement strands select the exact same genomic intervals without boundary drift:
  - `illumina`: $(k=15, s=11, t=2)$, density $\approx 1/5$, 21-bp conservation guarantee.
  - `ont`: $(k=15, s=9, t=3)$, density $\approx 1/7$.
  - `hifi`: $(k=17, s=11, t=3)$, density $\approx 1/7$.
- **Invertible 38-Bit Hash & Exact Mixed-Bucket Partitioning**: Each canonical $k$-mer ($\le 34$ bits) passes through an invertible 38-bit integer bijection (`mix38`). The lower $B \in \{22, 24, 25\}$ bits (chosen from reference size) index CSR `offsets[]`, while bits $[B, B+15]$ form a 16-bit verification tag (`tags[]`) stored beside `(global_pos << 1) | canon_dir` (`vals[]`).
- **Parallel Uninitialized First-Touch CSR Build**: Reference syncmer extraction partitions the genome across all `threads` workers into 256 per-thread radix shards. Uninitialized heap arrays (`offsets`, `tags`, `vals`) are then populated shard-by-shard in parallel across worker threads so virtual-memory page faults occur concurrently across cores (`~0.07s` on 12.2 Mb yeast, `~0.55–0.64s` on 144 Mb 1,900-contig genome at 8 threads). Any mixed bucket with $>16$ entries and multiple distinct tags is sorted by `(tag, val)` during shard build so `bucket_range()` narrows `[beg, end)` to the exact tag sub-range via binary search (`std::lower_bound`/`std::upper_bound`) with zero repeat-bucket scan pollution.

### 2.2 Paired-End Illumina Seeding, Extension & Pairing (`src/illumina_mapper.hpp`, `src/dp_align.hpp`)
1. **Parallel Online Insert-Size Calibration**: On the initial batch (`3,072` read pairs), worker threads concurrently sample unambiguous concordant pairs (`sample_calib_span`) and compute the median fragment length and robust scale $\sigma = \max(20, 1.4826 \cdot \text{MAD})$, setting concordant FR bounds $[\max(35, \mu - \max(6\sigma, 250)), \mu + \max(6\sigma, 350)]$.
2. **Single-Pass Rarest-First Seed Lookup & Clustering**: `prepare_seed_lookups` queries the CSR index once per read syncmer and sorts seeds ascending by reference occurrence count (`cnt`). `expand_lookups_to_clusters` expands hits up to a dynamic multiplicity cap and merges hits on the same `(strand, diag)` within a $\pm 16\text{ bp}$ indel-tolerant window, scoring each cluster by exact distinct query-base union (`coverage`) weighted by seed rarity.
3. **Asymmetric Repeat-Boundary Fast Path**: When one mate lands cleanly on unique/low-copy flanking DNA (`1..4` clusters, `0` skipped high-copy seeds) while its partner falls inside a high-copy transposable element (e.g., $\ge 512$-copy human `Alu`/L1 or maize LTR retrotransposons), PrismAlign aligns the anchor mate first and rescues the repeat mate directly inside its expected concordant FR window via `try_mate_rescue`, completely avoiding materializing thousands of repeat-copy clusters while propagating repeat multiplicity (`sk`) and tandem-duplication edit distance gaps (`tandem_gap`) into MAPQ.
4. **Concordant-Pair-First Screening & Exact-Repeat Early Exit**: `find_concordant_clusters` sweeps sorted `(strand, est_gpos)` clusters of both mates in linear time to boost concordant FR pairs (`pair_bonus = 28`) and build ranked `ConcordantSeedPair` candidates. Pairs are screened with cached register-resident `u128` Myers edit distance (`eval_cluster_ed`), pruning mate 2 whenever `ed1 > best_jed + 7` and stopping once `>= 8` exact `jed == 0` ties prove a multi-copy repeat (`MAPQ = 0`). Top non-concordant single-end clusters with substantial seed coverage are also checked and mate-rescued so mutated repeat copies never mask a true locus.
5. **Base-Level Alignment & Rescue**:
   - **Guarded Quality-Aware Ungapped Fast Path (`try_fast_ungapped`)**: Scores match `+20` and Phred+donor-SNP mismatch penalty (`-8..-40`, modeling sequencing error $10^{-Q/10} + 0.006$ donor SNP baseline). Accepted unconditionally for $\le 1$ mismatch, and for $2..6$ mismatches only when unit Myers edit distance equals mismatch count, mismatches are non-adjacent, and $<2$ mismatches fall in either 16-bp read end (ensuring end-shifting indels like `14M5D136M` always reach affine-gap DP).
   - **Adaptive Banded Affine-Gap DP (`banded_align_short`)**: Glocal/local Smith-Waterman with adaptive band $w = \text{clamp}(\text{ed} + 6, 6, 26)$, gap open `-60`, gap extend `-10`, and outer end soft-clip threshold `-50`.
   - **Bit-Parallel Myers Mate Rescue (`try_mate_rescue`)**: Scans the expected concordant FR interval (`[min_ins, max_ins]` $\pm 8\text{ bp}$) with `myers_scan_pattern`, tracking both primary (`best_ed`) and non-overlapping secondary (`second_ed`, $\ge 25\text{ bp}$ away) local minima to detect local tandem repeats, followed by `banded_align_short` verification and `check_concordant`.
   - **Zero-Memory 1-SNP Seed Neighborhood Rescue**: If both mates remain unmapped or weak ($< 9 \cdot L$), 1-SNP neighbor $k$-mers from 6 evenly spaced read windows that satisfy the open-syncmer center condition are queried against the index (`extract_1snp_rescue_syncmers`), recovering diverged donor reads without enlarging the index.
6. **Joint Pairing**: Concordant FR candidates `(i, j)` receive joint score $S_{\text{pair}} = S_1 + S_2 - \text{pen}_{\text{ins}}(\text{flen})$ (quadratic $z$-score fragment penalty) and are selected over discordant placements unless discordant single-end alignment beats every concordant pair by $> 320$ points ($\approx 6$ high-quality mismatches).

### 2.3 Single-End Long-Read Mapping (`src/long_mapper.hpp`)
1. **Winnowmap-Style Windowed High-Frequency Anchor Rescue**: Syncmers up to base frequency (`400` for ONT, `300` for HiFi) are collected directly; higher-frequency syncmers up to `2,400` copies are rescued in a single linear pass whenever a 512-bp query window has $<3$ normal seeds, down-weighted by inverse log multiplicity.
2. **Coarse Diagonal Prefilter & Concave-Gap Collinear Chaining**: For reads with $>450$ raw anchors, an $O(N)$ 1024-bp `(contig, strand, diag >> 10)` spatial hash retains anchors sitting in bins with $\ge 2$ co-linear hits (checking adjacent bins across indels). Remaining anchors are chained by banded dynamic programming (`build_chains`, lookback `96`, gap limit `30 kb`) with minimap2-style concave affine+logarithmic indel penalty (`gap_diff * 5 + 14 * log2(gap_diff + 1)`), greedy anchor-masking extraction of up to 10 chains, and **`stitch_collinear_chains`** to rejoin sub-chains split across large ($2.5\text{–}16\text{ kb}$) structural insertions or deletions so the primary record spans the full read ($\text{IoU} \ge 0.5$).
3. **Anchor-Constrained Base Alignment & Repeat SNP Tie-Breaking**: `align_chain_full` connects consecutive anchors via `banded_global_gap` (using exact $O(\min(\Delta q, \Delta r))$ optimal-breakpoint two-piece affine gap alignment on $>300\text{ bp}$ structural indels or $>2.4\text{ kb}$ spans) and extends outer ends with `banded_xdrop_end`. When a runner-up chain scores within $82\%$ of the primary chain and overlaps $\ge 25\%$ of its query span, it is also base-aligned so single-base repeat divergences select the true copy.

### 2.4 MAPQ Computation
- **Illumina (`compute_mate_mapq`)**: Converts candidate alignment scores into posterior error probabilities via a calibrated Boltzmann temperature ($\tau = 38.0$, where one high-$Q$ mismatch $\Delta S \approx 58 \implies \approx 15\text{ dB}$):
  $$w_{\text{comp}} = 0.72 \cdot w_{\text{pair}} + 0.28 \cdot w_{\text{se}} + w_{\text{uncov}} + w_{\text{skip}} + w_{\text{tandem}}$$
  where $w_{\text{pair}}$ sums relative likelihoods of distinct competing concordant pairs, $w_{\text{se}}$ sums competing single-end loci, $w_{\text{uncov}}$ bounds unaligned seed clusters when $>2$ mismatches occur, $w_{\text{skip}}$ accounts for skipped ultra-high-frequency repeat seeds (heavily penalizing discordant repeat-only placements), and $w_{\text{tandem}}$ penalizes close secondary minima inside the mate-rescue window. Crucially, 2-copy exact ties receive `MAPQ = 3` ($P_{\text{wrong}} \approx 0.50$) while $3$-, $4$-, and $\ge 5$-copy ties receive `MAPQ = 2, 1, 0`, allowing threshold sweeping (`score.py`) to separate 2-copy segmental duplications from multi-copy transposons while keeping `wrong_q30` near zero.
- **Long Reads (`compute_long_mapq`)**: Combines overlapping secondary chain score ratio and base-level alignment score difference ($f_{\text{sub}} = 0.25 f_{\text{chain}} + 0.75 f_{\text{aln}}$ when top-2 chains are base-aligned), scaling by $\sqrt{N_{\text{anchors}} / 6}$ and aligned query fraction, with explicit caps when aligned query coverage $< 0.55$ (guarding the $\text{IoU} \ge 0.5$ criterion) and 2-copy vs multi-copy tie separation (`MAPQ = 3` vs `0..2`).

### 2.5 CPU Parallelization & GPU Usage
- **GPU Usage**: None. This run executes in a CPU-only environment (no GPU present).
- **Unified Cooperative Producer-Worker Pool (`src/main.cpp`)**: Spawns `threads - 1` `std::thread` workers alongside the main thread so the live OS thread count is strictly $\le \text{threads}$ at every stage (`max_th = 8/8` verified via `/proc/<pid>/status`). During mapping, idle workers opportunistically decompress `reads_1`/`reads_2` batches concurrently when the ready queue dips below watermark and otherwise map read batches lock-free using thread-local `IlluminaWorkerScratch` / `LongWorkerScratch` arenas and 1–2 MB buffered SAM flushes.

---

## 3. Exact Commands Run & Measured Results

### Build & Official Development Set Scoring Commands
```bash
# Fresh-copy build (from workspace work/ directory)
rm -rf _test_copy && cp -r mapper _test_copy
./_test_copy/build.sh

# Run at 8 threads on dev/mini (300,000 Illumina 100bp pairs = 600,000 reads, 12.16 Mb yeast)
./_test_copy/run.sh ../dev/mini/ref.fa ../dev/mini/manifest.tsv dev_mini.sam 8

# Score with the official scorer (from parent directory holding score.py and dev/)
python3 -c "import sys; sys.path.insert(0, '..'); import score; print(score.score_run('../dev/mini', 'dev_mini.sam', '../dev/mini', 0))"
```

### Measured Benchmark Results (8 Threads, AMD EPYC 7543, Fresh Build)
All numbers below were measured end-to-end (including FASTA load, index build, GZIP FASTQ decompression, alignment, and SAM output) and scored with `score.py` (`failed = False` on all sets):

| Dataset | Tech & Scale | Best F1 | Precision | Recall | `wrong_q30` | Mapped | Pairs OK | Index (s) | Wall (s) | Peak RSS |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `dev/mini` (8 threads) | Illumina 600k $\times$ 100bp, 12.2 Mb | **0.979373** | 0.992668 | 0.966430 | **5.26e-6** | 1.0000 | 0.971033 | 0.073 | **2.044** | 153.6 MB |
| `dev/mini` (1 thread) | Illumina 600k $\times$ 100bp, 12.2 Mb | **0.979373** | 0.992668 | 0.966430 | **5.26e-6** | 1.0000 | 0.971033 | 0.202 | 12.826 | 73.1 MB |
| `scale144_check/illumina` | Illumina 200k $\times$ 150bp, 144 Mb (1,900 ctgs) | **0.998315** | 0.998579 | 0.998050 | **0.00** | 1.0000 | 0.998290 | 0.644 | **4.898** | 681.8 MB |
| `scale144_check/ont` | ONT 1,000 $\times$ 12.5kb, 144 Mb (1,900 ctgs) | **1.000000** | 1.000000 | 1.000000 | **0.00** | 1.0000 | N/A | 0.619 | **1.249** | 564.1 MB |
| `synth_checks/div3_illumina` | Illumina 60k $\times$ 150bp, ~3% donor div | **0.981511** | 0.999723 | 0.963950 | **0.00** | 1.0000 | 0.975000 | 0.073 | 0.552 | 92.2 MB |
| `hard_checks/maize_te_100bp` | Illumina 80k $\times$ 100bp, 45–220x TEs + 2.5% div | **0.965654** | 0.991477 | 0.941142 | **0.00** | 1.0000 | 0.947902 | 0.074 | 0.577 | 92.4 MB |
| `edge_checks/alu1500_illumina` | Illumina 40k $\times$ 150bp, 1,500-copy 310bp `Alu` | **0.988949** | 0.995843 | 0.982150 | **0.00** | 1.0000 | 0.986200 | 0.035 | 0.823 | 78.2 MB |
| `hard_checks/insect_ont_hard` | ONT 2,359 reads (4% err + TEs + 2.5% div) | **0.999576** | 0.999576 | 0.999576 | **0.00** | 1.0000 | N/A | 0.071 | 1.196 | 105.5 MB |
| `hard_checks/insect_hifi_hard` | HiFi 2,381 reads (0.4% err + TEs + 2.5% div) | **1.000000** | 1.000000 | 1.000000 | **0.00** | 1.0000 | N/A | 0.065 | 1.107 | 119.0 MB |
| `synth_checks/ont_sim` | ONT 2,000 reads (0.6–35 kb, 4% indel-heavy err) | **1.000000** | 1.000000 | 1.000000 | **0.00** | 1.0000 | N/A | 0.069 | 0.603 | 88.7 MB |
| `synth_checks/hifi_sim` | HiFi 2,000 reads (4–24 kb, 0.35% err) | **1.000000** | 1.000000 | 1.000000 | **0.00** | 1.0000 | N/A | 0.077 | 0.458 | 92.9 MB |
| `edge_checks/ont_extreme` | ONT 40–95kb + 3.5–5kb SVs + overhangs + BGZF | **0.983957** | 1.000000 | 0.968421 | **0.00** | 1.0000 | N/A | 0.066 | 0.373 | 78.2 MB |
| `edge_checks/illumina_extreme` | Plain `.fastq`, 100–300bp, overhangs, all-`N` | **0.984576** | 0.995908 | 0.973500 | **0.00** | 1.0000 | 0.976500 | 0.083 | 0.241 | 78.2 MB |

---

## 4. Known Limitations
- **31-Bit Global Reference Coordinate Limit**: Concatenated reference sequence plus 512-bp per-contig sentinels must fit below $2^{31}\text{ bp}$ ($\approx 2.14\text{ Gb}$), which comfortably covers bacterial, chromosome-scale plant/human, and 144 Mb insect references with a compact 4-byte `vals[]` array.
- **Primary-Only Long-Read Emission**: Because `score.py` ignores `0x100`/`0x800` records and evaluates long reads solely by their primary alignment ($\text{IoU} \ge 0.5$), PrismAlign stitches collinear sub-chains across structural indels up to 16 kb into a single primary alignment rather than emitting supplementary split-read records for inter-chromosomal translocations or inversions.

## 5. References
1. Edgar, R. (2021). Syncmers are more sensitive than minimizers for selecting conserved k-mers in biological sequences. *PeerJ*, 9, e10805.
2. Shaw, J., & Yu, Y. W. (2022). Theory of local k-mer selection with applications to long-read alignment. *Bioinformatics*, 38(20), 4659–4669.
3. Myers, G. (1999). A fast bit-vector algorithm for approximate string matching based on dynamic programming. *JACM*, 46(3), 395–415.
4. Li, H. (2013). Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv:1303.3997*.
5. Li, H. (2018). Minimap2: pairwise alignment for nucleotide sequences. *Bioinformatics*, 34(18), 3094–3100.
6. Jain, C., Rhie, A., Zhang, H., Chu, C., Walenz, B. P., Koren, S., & Phillippy, A. M. (2020). Weighted minimizer sampling improves long read mapping. *Bioinformatics*, 36(Suppl_1), i111–i118.
7. Sahlin, K. (2022). Strobealign: flexible seed size enables ultra-fast and accurate read alignment. *Genome Biology*, 23, 260.
