# Changelog

All notable changes to `horizon-aligner` are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] — Unreleased (Pre-Submission Freeze Candidate)

### Added
- **Unified pure-Rust CLI (`horizon` dispatcher + 12 specialist binaries):** `horizon_wga`, `horizon_tba`, `horizon_guide`, `horizon_merge`, `horizon_gfa`, `horizon_lift`, `horizon_clean`, `horizon_resolve`, `horizon_filter`, `horizon_locus`, `horizon_hal`, and `horizon_eval`.
- **Information-theoretic pairwise & DAG/POA alignment (`horizon_wga`):**
  - Strand-symmetric spaced-seed index (`FlatSeedIndex`, 12 bytes/entry + 16-bit prefix buckets) with radix seed sorting, SDUST + optional `--tantan` masking, `--respect-softmask`, and multi-tier fallback seeding (`LASTZ12`/`LASTZ11`, `w=10`/`w=9`, `MASK_RY18`, 6-frame `AA5`).
  - Online Beta–Bernoulli Bayesian Online Change-Point Detection (BOCPD) compositional segmentation paired with 3-state Pair-HMM Forward–Backward MEA alignment, optional Baum–Welch `--train-hmm`, and continuous `md:f:`/`mb:f:` PAF bit-score tags.
  - Calibrated abstention emitting explicit Horizon Bubbles (`# HB:Z:` / `HB:i:1`) for unalignable spans below the GC-matched Conformal Risk Control floor.
  - Native UCSC `--chain`, hierarchical `--net`, $O(R \log R)$ `--one-to-one` netting, and seeded topological DAG/POA sequence-to-graph alignment (`--graph`).
- **Native pangenome graph construction & inversion-aware VCF calling (`horizon_tba`, `horizon_guide`, `horizon_merge`, `horizon_resolve`, `horizon_gfa`):**
  - Reference-free Threaded Blockset Alignment (`horizon_tba`) with `--hinges`/`--auto-hinges`, atomic `--pairwise-dir` checkpointing, packed-RAM `--variation-gfa`, direct `--out-gz`, and `--progressive-ancestors` (`fitch` or Felsenstein `ml`).
  - MDL-calibrated `k`-copy e-graph paralog resolution (`horizon_resolve`) with $O(V + E)$ iterative Tarjan biedged bridge decomposition and phased nested-snarl VCFv4.2 export (`LV=0`/`LV=1`, indel-tolerant `SVTYPE=INV` detection).
  - Parallel incremental bidirected `rGFA` construction (`horizon_gfa rgfa`) with query-collinear balanced-inversion strand-flip grafting.
- **Bounded-memory streaming GFA/PAF/chain & pure-Rust zero-`libhdf5` HAL (`horizon_gfa`, `horizon_lift`, `horizon_clean`, `horizon_filter`, `horizon_locus`, `horizon_hal`):**
  - Single-pass counter-only `horizon_gfa stats` across plain, `.gz`/`.bgz`, `.zst`, and `stdin` ($O(\max_i |L_i|)$ RAM, 256 MiB line cap).
  - Exact UCSC `.chain` and PanSN GFA-walk BED/GFF3 coordinate liftover (`horizon_lift`).
  - Zero-alloc streaming PAF bio-CRC & reciprocal-best netting (`horizon_filter --net`).
  - Pure-Rust fail-closed `Read + Seek` HDF5 `v0`/`v1` HAL reader (`horizon_hal stats|liftover|to-maf|to-gfa`, fail-closed 262,144-fragment / 1,024-paralog-hop bounds) and `libhdf5`-compatible 4-MiB-windowed streaming Fitch progressive HAL writer (`halValidate`-verified).
- **Packaging & Verification Metadata:** `CITATION.cff`, `.zenodo.json`, MSRV Rust `1.88` CI matrix, `#![forbid(unsafe_code)]`, architecture map (`ARCHITECTURE.md`), technical manual (`docs/manual.md`), and `ADR-001`–`ADR-012`.
