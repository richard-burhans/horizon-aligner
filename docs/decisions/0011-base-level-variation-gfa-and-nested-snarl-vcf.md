# ADR-011: Base-Level Variation GFA v1.1 and Nested Snarl VCFv4.2 Export

## Status
Accepted (implemented in `src/tba/variation_gfa.rs`, `src/bin/horizon_gfa/main.rs`, and `src/bin/horizon_resolve/{vcf,vcf_record,vcf_nested}.rs`)

## Date
2026-11-29

## Context
Interoperability with pangenome graph tools (`vg`, `odgi`, `bcftools`, `truvari`) requires base-level sequence-bearing GFA v1.1 graphs (`S` + `L` `0M` + `PanSN` `W` walks) and phased multi-sample VCFv4.2 calls that decompose both top-level Tarjan snarls (`LV=0`) and nested alleles inside complex structural variants (`LV=1`), including inversions (`SVTYPE=INV`).

## Decision
1. **Streaming variation GFA v1.1 (`src/tba/variation_gfa.rs`, `horizon_tba --variation-gfa`, `horizon_gfa from-maf`):**
   - Decomposes multi-species `TbaBlock`s into maximal column-equivalence runs, emitting `S` segments immediately while accumulating compact 24-byte `VarWalkVisit` records indexed once per block via `row_walk_idx` and deduplicating canonical oriented links in 16-byte `(u64, u64)` keys.
   - Prefers `'+'`-strand representatives for `SN:Z:`/`SO:i:` metadata; when an allele group contains only `'-'`-strand rows, emits the reverse-complement forward sequence and flips walk visit orientation so both rGFA coordinates and walk reconstruction spell exact forward contig DNA.
2. **Modular snarl + nested-bubble VCFv4.2 export (`src/bin/horizon_resolve/{vcf,vcf_record,vcf_nested}.rs`):**
   - Splits single-record allele extraction, inversion detection, and packed `Box<str>` VCF formatting into `vcf_record.rs` (keeping every source file strictly `< 1,000` LOC).
   - Accounts for non-`0M` closing and direct-bypass (`u -> v`) link overlaps so deletion lengths on `kM` graphs stay exact, and records pre-anchor `raw_ref_len` so multiallelic inversion+deletion sites report accurate `SVLEN`.
   - `--nested-snarls` discovers reference-anchored `LV=1` bubbles per chromosome and links them to enclosing `LV=0` records via `PS=`.

## Alternatives Considered
- **Rely solely on `vg deconstruct` for VCF calling:** Rejected because `vg` requires external C++ installation and memory-heavy GBZ/xg indexing; native `horizon_resolve --vcf` runs directly on GFA in low bounded RAM.

## Consequences
- Horizon produces standards-compliant GFA v1.1 variation graphs and `bcftools`/`truvari`-ready phased VCFv4.2 outputs (`LV=0`/`LV=1`, `SVTYPE=INV`) directly from a single pure-Rust suite.
