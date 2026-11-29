# ADR-010: Native UCSC `.chain`/`.net` Serialization and Indexed Chain Liftover

## Status
Accepted (implemented in `src/formats/{ucsc,ucsc_net}.rs` and `src/bin/horizon_lift/{main,chain}.rs`)

## Date
2026-11-29

## Context
Coordinate liftover between genome assemblies is a core downstream consumer of whole-genome alignments, historically requiring external UCSC Kent `axtChain`, `chainNet`, and `liftOver` tools. Native emission and consumption of UCSC `.chain` and `.net` formats eliminates toolchain friction while preserving exact UCSC coordinate conventions.

## Decision
1. **Native UCSC `.chain` & `.net` builders (`src/formats/{ucsc,ucsc_net}.rs`):**
   - `horizon_wga --chain` chains scored colinear `AlignedRun` blocks into UCSC `.chain` format (descending score rank, 1-based IDs, reverse-strand `qStart = qSize - qFwdEnd`).
   - `horizon_wga --net` constructs hierarchical `fill`/`gap` trees (`top`, `syn`, `inv`, `dup`, `nonSyn`) using forward (`+`) query coordinates per the UCSC `.net` specification.
   - `parse_ucsc_chains_reader` streams `.chain[.gz|.zst]` line-by-line under `MAX_CHAIN_LINE_BYTES = 64 KiB` with checked coordinate arithmetic and zero per-line token `Vec` allocations.
2. **Indexed chain liftover (`horizon_lift --chain`):**
   - Per-target chains are indexed in a static augmented interval tree (`ChainIntervalTree`, $O(\log C + k)$ overlap queries) with `partition_point` binary search inside each chain's blocks and exact `(mapped_bp, score, Reverse(id))` tie-breaking.
   - Default `--bridge-bp 0` preserves gap-aware split reporting, `--bridge-bp N` coalesces query gaps `<= N` bp, and opt-in `--bridge-chain` sets `bridge_bp = usize::MAX` to match Kent `liftOver`'s single outer span across arbitrary query gaps within the winning chain.

## Alternatives Considered
- **Linear scan over all chains per BED feature:** Rejected because whole-genome chains (e.g., `dm3ToDm6` or mammalian chains with tens of thousands of chains) degrade to $O(F \cdot C)$.

## Consequences
- `horizon_lift --chain` handles multi-hundred-thousand-feature BED/GFF3 workloads in sub-second wall time with bounded decompression memory.
