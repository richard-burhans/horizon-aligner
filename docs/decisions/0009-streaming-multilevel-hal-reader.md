# ADR-009: Pure-Rust Streaming Multi-Level HAL Reader (`horizon_hal`)

## Status
Accepted (implemented in `src/hal/{hdf5_stream,stream_hal,stream_hal_genome,stream_hal_maf}.rs` and `src/bin/horizon_hal.rs`)

## Date
2026-11-29

## Context
Large comparative genomics alignments (e.g., 5.6 GiB orangutan HALs, 57 GiB 363-way avian HALs) cannot be loaded into RAM or processed via C++ `halTools` without heavy `libhdf5`/SonLib build dependencies. The existing fail-closed `Read + Seek` HDF5 reader enforced a `256 MiB` full-dataset buffer cap, which prevented random-access queries on multi-gigabyte `DNA_ARRAY`, `TOP_SEGMENT_ARRAY`, and `BOTTOM_SEGMENT_ARRAY` datasets.

## Decision
1. **Chunk-slice HDF5 `v0`/`v1` streaming (`src/hal/hdf5_stream.rs`):**
   - `Hdf5DatasetReader` opens 1D contiguous or zlib-chunked datasets without loading payloads, descending chunk B-trees in $O(\log C)$ (`query_chunk_btree_range`) to read and cache only overlapping chunks in a byte-bounded LRU cache (`DEFAULT_CHUNK_CACHE_CAP = 64`, `MAX_DATASET_CACHE_BYTES = 16 MiB`).
   - Raw B-tree nodes are validated before caching (checking signature, strictly decreasing `node_level < parent_level`, and exact body length) and stored as shared `Arc<[u8]>` entries under both count (`MAX_BTREE_NODE_CACHE = 512`) and total-byte (`MAX_BTREE_NODE_CACHE_BYTES = 16 MiB`) ceilings.
2. **Multi-level LCA streaming traversal (`src/hal/stream_hal*.rs`, `src/bin/horizon_hal.rs`):**
   - `StreamingHalFile` lazily loads per-genome `SEQIDX` offsets for intermediate ancestors and only decodes `SEQNAME_ARRAY` (clamped to `seq_offsets.len() - 1` prior to reading) for queried endpoints.
   - `step_up_into` and `step_down_into` reuse fragment buffers across tree hops and enforce `MAX_ACTIVE_FRAGMENTS = 262_144` on every push plus `MAX_SEGMENTS_SCANNED_PER_STEP = 4_194_304` and `MAX_PARALOG_RING_HOPS = 1_024` against crafted inputs.
   - `for_each_projected_block` uses advancing per-target cursors ($O(B + F)$) to project multi-level blocks to MAF v1 (`horizon_hal to-maf`) and variation GFA v1.1 (`horizon_hal to-gfa`).

## Alternatives Considered
- **Link `libhdf5` / C++ `halTools` via FFI:** Rejected because it breaks `#![forbid(unsafe_code)]`, complicates cross-platform static binaries, and reintroduces C++ memory-safety risks.

## Consequences
- `horizon_hal stats`, `liftover`, `to-maf`, and `to-gfa` operate directly on multi-gigabyte HAL files in bounded RAM with zero external C/C++ libraries.
