# Design card: prismalign (readmapping)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| pbmm2 | 0.000 | 0.000 |
| winnowmap | 0.447 | 0.405 |
| strobealign | 0.811 | 0.790 |
| minimap2 | 0.465 | 0.456 |
| snap-aligner | 0.548 | 0.423 |
| bwa-mem2 | 0.377 | 0.331 |
| lra | 0.345 | 0.238 |
| nextgenmap | 0.485 | 0.381 |
| dragmap | 0.433 | 0.349 |
| ngmlr | 0.469 | 0.381 |
| bowtie2 | 0.310 | 0.224 |

strobealign explains the largest share of this tool's components alone (0.790).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 6 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.280.

The reference tools score 0.000 to 1.000 against each other; this tool is within that range. Leave-one-out RUS of each reference, scored against the other references: pbmm2 1.000, winnowmap 0.036, strobealign 0.250, minimap2 0.062, snap-aligner 0.222, bwa-mem2 0.125, lra 0.062, nextgenmap 0.000, dragmap 0.143, ngmlr 0.222, bowtie2 0.119. Each reference is scored against the other 10 references and this tool against all 11, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| seeding | Weak short-read pairs trigger enumeration of single-base substitutions in evenly spaced windows, retaining mutated k-mers that pass the syncmer rule for exact lookup. | no family/method fits: bounded_backtracking requires index backtracking, whereas this mechanism explicitly generates variants for exact hash lookup; it is neither fuzzy hashing nor pigeonhole partitioning. |
| candidate_selection | Short-read candidates undergo direct-mismatch or bit-parallel edit-distance screening and edit-distance-relative pruning before affine alignment. | no family/method fits: the screening family has no direct edit-distance prefilter; embedding_hamming_prefilter requires randomized embeddings and relative_score_cutoff requires seed or chain support. Under scope rule 5 this screening is not final bounded_edit_distance alignment. |
| candidate_selection | Long-read anchors can be removed when neighboring diagonal bins have insufficient occupancy, with filtering reverted if too few anchors survive. | no family/method fits: this is an anchor-density prefilter before scored chaining, not diagonal groups ranked as candidate loci or a high-occurrence seed filter. |
| candidate_selection | Already scored long-read chains on the same contig and strand can be stitched across compatible gaps when weaker-chain support exceeds a gap-dependent cost. | no family/method fits: post-chaining stitching is not first-compatible single-pass seed merging, reanchoring, or fixed-segment read splitting; it creates a linear candidate rather than supplementary alignments. |
| base_level_alignment | Large internal gaps use two ungapped pieces around one length-difference gap, with breakpoint search or a fixed midpoint and a floored logarithmic gap penalty. | no family/method fits literally: concave_gap_cost specifies a smooth function, while floor(log2(L+1)) is stepped and not discretely concave; the restricted single-gap breakpoint strategy is neither banded global gap filling nor a free-long-gap affine variant. |
| alignment_selection | The mapper reports one winning placement per read or mate, retaining the first tied pair encountered and replacing the long-read primary only for a strictly better alignment score. | no family/method fits: the ontology lists overlap-based secondary marking, read-seeded random tie breaking and all-hits reporting, but no best-only score selection with encounter-order pair ties and unspecified single-sort ties. |

Slots in which the mapping found no component: split_and_structural_alignment, alignment_selection.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 120 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 ce899c85f2ec.
- Reference library: readmapping_sota_v1 (pbmm2, winnowmap, strobealign, minimap2, snap-aligner, bwa-mem2, lra, nextgenmap, dragmap, ngmlr, bowtie2).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
