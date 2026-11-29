# ADR-012: Symmetric Reciprocal-Best PAF Netting (`horizon_filter`)

## Status
Accepted (implemented in `src/paf_filter/{mod,net}.rs` and `src/bin/horizon_filter.rs`)

## Date
2026-11-29

## Context
Raw all-vs-all PAF alignments (e.g., from `wfmash`, `minimap2`, or `FastGA`) contain abundant repetitive, paralogous, and low-identity palindrome alignments. Purely greedy single-pass MDL netting can allow a deleted-region paralog that loses on the target axis to fall through and shadow a free target copy, or allow a longer low-identity palindrome to outrank a shorter high-identity ortholog.

## Decision
1. **Two netting ranking modes (`--net-score mdl|log-length-ani`):**
   - `mdl` (default): Ranks alignments by cumulative MDL bit-savings with deterministic tie-breaking (`paf_tie_key`) and interned contig IDs for `max_occ` overlap filtering.
   - `log-length-ani`: Precomputes `ani^2 * ln(max(aln_len, 2))` once per record before sorting and executes symmetric two-axis reciprocal-best netting (`keep_q[i] && keep_t[i]`), ensuring high-identity orthologs outrank longer low-identity palindromes and deleted-region paralogs cannot steal unrelated target intervals.
2. **Algorithmic fast paths:**
   - For `max_occ == 1`, `CoalescedIntervals` (`BTreeMap<usize, usize>`) tracks disjoint covered spans to answer `>= 50%` coverage queries in $O(\log I + k)$ with zero scratch sorting.
   - Counts-only filtering (no FASTA inputs) runs inline without Rayon thread-pool dispatch overhead and skips populating/sorting dropped records when `--keep-all` is unset.

## Alternatives Considered
- **Unbinned linear interval scans or Rayon over tiny counts-only batches:** Rejected due to $O(N^2)$ worst-case scaling on high-depth repetitive loci and thread-pool wake overhead on fast counts-only streams.

## Consequences
- `horizon_filter` combines calibrated MDL/CRC homology gating with fast, deterministic reciprocal-best PAF netting suitable for whole-genome pangenome graph pipelines.
