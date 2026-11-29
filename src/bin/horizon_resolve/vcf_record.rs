//! Single-snarl VCFv4.2 allele extraction, inversion detection, and packed record builder.

use horizon_aligner::dna::complement_base;
use std::collections::{HashMap, HashSet};
use std::fmt::Write as _;

use crate::resolve::SegSeqArena;
use crate::snarl::{PackedEdge, PackedGraph, PackedStep};
use crate::vcf::{HapId, TraversalEntry, VcfBuildCtx};

/// Normalize a DNA byte to the strict VCFv4.2 allele alphabet (`A`, `C`, `G`, `T`, `N`).
///
/// Draft genome assemblies occasionally contain IUPAC ambiguity codes (`R`, `Y`, `S`, `W`, `K`,
/// `M`, `B`, `D`, `H`, `V`, etc.), which VCFv4.2 forbids in `REF`/`ALT` alleles and `bcftools norm`
/// rejects (`Non-ACGTN reference/alternate allele`). Mapping any non-`ACGT` byte to `N` matches
/// `htslib`/`bcftools` reference normalization and ensures distinct IUPAC traversals that collapse
/// to the same sanitized sequence are deduplicated cleanly before `AC`/`AN`/`AT` emission.
#[inline]
const fn sanitize_vcf_base(b: u8) -> u8 {
    match b {
        b'A' | b'a' => b'A',
        b'C' | b'c' => b'C',
        b'G' | b'g' => b'G',
        b'T' | b't' => b'T',
        _ => b'N',
    }
}

/// O(1) zero-allocation lookup for the last base of oriented segment `step`.
#[inline]
fn last_oriented_base(seg_seqs: &SegSeqArena, step: PackedStep) -> u8 {
    let raw = seg_seqs.get(step.id()).unwrap_or_default();
    let b = if step.fwd() {
        raw.last().copied()
    } else {
        raw.first().copied().map(complement_base)
    };
    b.map_or(b'N', sanitize_vcf_base)
}

/// Append the first `len` oriented bases of `step` (clamped to segment length) into `out`.
#[inline]
fn append_oriented_prefix(seg_seqs: &SegSeqArena, step: PackedStep, len: usize, out: &mut Vec<u8>) {
    let Some(raw) = seg_seqs.get(step.id()) else {
        return;
    };
    let take = len.min(raw.len());
    if take == 0 {
        return;
    }
    if step.fwd() {
        out.extend(raw[..take].iter().copied().map(sanitize_vcf_base));
    } else {
        let start = raw.len() - take;
        out.extend(
            raw[start..]
                .iter()
                .rev()
                .map(|&b| sanitize_vcf_base(complement_base(b))),
        );
    }
}

fn render_traversal(
    graph: &PackedGraph,
    u: PackedStep,
    interior: &[PackedStep],
    v: PackedStep,
) -> String {
    let mut s = String::with_capacity((interior.len() + 2).saturating_mul(6));
    for &step in std::iter::once(&u)
        .chain(interior.iter())
        .chain(std::iter::once(&v))
    {
        s.push(if step.fwd() { '>' } else { '<' });
        graph.push_name(step.id(), &mut s);
    }
    s
}

/// Append oriented interior DNA bases (accounting for non-0M link overlaps, including any
/// direct bypass overlap `u -> v`) into a reusable buffer `out`.
/// Returns `false` if any interior segment lacks an explicit DNA sequence (`*`).
pub(super) fn extract_interior_seq_into(
    graph: &PackedGraph,
    seg_seqs: &SegSeqArena,
    u: PackedStep,
    interior: &[PackedStep],
    v: PackedStep,
    out: &mut Vec<u8>,
) -> bool {
    out.clear();
    let has_overlaps = !graph.link_overlaps.is_empty();
    let mut prev = u;
    for &step in interior {
        let Some(raw) = seg_seqs.get(step.id()) else {
            return false;
        };
        let ov = if has_overlaps {
            graph
                .link_overlaps
                .get(&PackedEdge::directed(prev, step))
                .copied()
                .unwrap_or(0) as usize
        } else {
            0
        };
        if ov < raw.len() {
            if step.fwd() {
                out.extend(raw[ov..].iter().copied().map(sanitize_vcf_base));
            } else {
                // Reverse-complement slice after skipping the first `ov` revcomp bases
                // (which correspond to the last `ov` forward bases of `raw`).
                let keep = raw.len() - ov;
                out.extend(
                    raw[..keep]
                        .iter()
                        .rev()
                        .map(|&b| sanitize_vcf_base(complement_base(b))),
                );
            }
        }
        prev = step;
    }
    // Account for closing link overlap into anchor `v` on non-0M GFA v1.0 graphs.
    // When a direct bypass edge `u -> v` itself carries a `direct_ov`M overlap, the bypass skips
    // `v[..direct_ov]`; non-empty traversals therefore end at `v[direct_ov..]` rather than `v[0..]`
    // so deletion length and allele deduplication stay exact.
    if has_overlaps && !interior.is_empty() {
        let close_ov = graph
            .link_overlaps
            .get(&PackedEdge::directed(prev, v))
            .copied()
            .unwrap_or(0) as usize;
        if close_ov > 0 {
            let new_len = out.len().saturating_sub(close_ov);
            out.truncate(new_len);
        }
        let direct_ov = graph
            .link_overlaps
            .get(&PackedEdge::directed(u, v))
            .copied()
            .unwrap_or(0) as usize;
        if direct_ov > 0 {
            append_oriented_prefix(seg_seqs, v, direct_ov, out);
        }
    }
    true
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(super) enum VariantClass {
    Snp,
    Mnv,
    Indel,
}

/// Single-allocation packed VCF record (`<REF><ALT_CSV><INFO\tGT\tGTS>`), replacing
/// ~80 per-site heap `String`/`Vec` allocations with one exact-fit `Box<str>`.
pub(super) struct VcfRecord {
    pub(super) pos: usize,
    /// 1-based position of the snarl's reference interior before any 1-bp left-anchor shift.
    pub(super) interior_pos_1: usize,
    pub(super) level: u8,
    pub(super) variant_class: VariantClass,
    pub(super) is_multiallelic: bool,
    pub(super) ref_len: u32,
    pub(super) alt_len: u32,
    payload: Box<str>,
}

impl VcfRecord {
    #[inline]
    pub(super) fn ref_allele(&self) -> &str {
        &self.payload[..self.ref_len as usize]
    }

    #[inline]
    pub(super) fn alt_csv(&self) -> &str {
        let s = self.ref_len as usize;
        &self.payload[s..s + self.alt_len as usize]
    }

    #[inline]
    pub(super) fn info_and_gts(&self) -> &str {
        &self.payload[(self.ref_len as usize) + (self.alt_len as usize)..]
    }
}

/// Minimum reference allele length (bp) to annotate an inverted snarl allele with `SVTYPE=INV`.
const MIN_SV_INV_BP: usize = 50;

/// Return `true` when an ALT allele represents a structural inversion (`>= MIN_SV_INV_BP` bp) of
/// `ref_seq`: either a deduplicated reverse-oriented graph traversal covering `>= 50%` of
/// `max(|REF|, |ALT|)` or an indel-tolerant 9-mer reverse-complement match (`>= 70%` RC k-mer
/// containment, `< 35%` forward containment).
fn is_inversion_allele(
    seg_seqs: &SegSeqArena,
    ref_seq: &[u8],
    alt_seq: &[u8],
    ref_interior: &[PackedStep],
    alt_interior: &[PackedStep],
) -> bool {
    const K: usize = 9;
    let rlen = ref_seq.len();
    let alen = alt_seq.len();
    if rlen < MIN_SV_INV_BP || alen < MIN_SV_INV_BP {
        return false;
    }
    let max_len = rlen.max(alen);
    if !ref_interior.is_empty() && !alt_interior.is_empty() {
        let mut ref_counts: HashMap<PackedStep, usize> = HashMap::new();
        for &r in ref_interior {
            *ref_counts.entry(r).or_insert(0) += 1;
        }
        let mut inverted_shared_bp = 0usize;
        for &a in alt_interior {
            if let Some(cnt) = ref_counts.get_mut(&a.rev())
                && *cnt > 0
            {
                *cnt -= 1;
                inverted_shared_bp = inverted_shared_bp.saturating_add(seg_seqs.seq_len(a.id()));
            }
        }
        if inverted_shared_bp >= MIN_SV_INV_BP && inverted_shared_bp.saturating_mul(2) >= max_len {
            return true;
        }
    }
    if rlen.abs_diff(alen) > (rlen / 5).max(50) || rlen < K || alen < K {
        return false;
    }
    let enc = |b: u8| -> Option<u32> {
        match b.to_ascii_uppercase() {
            b'A' => Some(0),
            b'C' => Some(1),
            b'G' => Some(2),
            b'T' => Some(3),
            _ => None,
        }
    };
    let mask = (1u32 << (2 * K)) - 1;
    let mut ref_kmers: HashSet<u32> = HashSet::with_capacity(rlen);
    let (mut code, mut valid) = (0u32, 0usize);
    for &b in ref_seq {
        if let Some(v) = enc(b) {
            code = ((code << 2) | v) & mask;
            valid += 1;
            if valid >= K {
                ref_kmers.insert(code);
            }
        } else {
            code = 0;
            valid = 0;
        }
    }
    if ref_kmers.len() < 16 {
        return false;
    }
    let (mut fwd_code, mut rc_code, mut a_valid) = (0u32, 0u32, 0usize);
    let (mut total, mut fwd_hits, mut rc_hits) = (0usize, 0usize, 0usize);
    let shift = 2 * (K - 1);
    for &b in alt_seq {
        if let Some(v) = enc(b) {
            fwd_code = ((fwd_code << 2) | v) & mask;
            rc_code = (rc_code >> 2) | ((3 - v) << shift);
            a_valid += 1;
            if a_valid >= K {
                total += 1;
                if ref_kmers.contains(&fwd_code) {
                    fwd_hits += 1;
                }
                if ref_kmers.contains(&rc_code) {
                    rc_hits += 1;
                }
            }
        } else {
            fwd_code = 0;
            rc_code = 0;
            a_valid = 0;
        }
    }
    total >= 16
        && rc_hits.saturating_mul(100) >= total.saturating_mul(70)
        && fwd_hits.saturating_mul(100) < total.saturating_mul(35)
}

/// Build a single polymorphic VCF record for anchor pair `(u, v)` on the current reference contig.
#[allow(clippy::too_many_arguments, clippy::too_many_lines)]
pub(super) fn build_vcf_record(
    ctx: &VcfBuildCtx<'_>,
    u: PackedStep,
    v: PackedStep,
    ref_interior: &[PackedStep],
    ref_interior_start_0: usize,
    ref_is_rev: bool,
    hap_map: &HashMap<HapId, TraversalEntry>,
    level: u8,
    scratch_int: &mut Vec<PackedStep>,
    scratch_seq: &mut Vec<u8>,
) -> Option<VcfRecord> {
    if !ctx.seg_seqs.has_seq(u.id()) || !ctx.seg_seqs.has_seq(v.id()) {
        return None;
    }
    if !extract_interior_seq_into(ctx.graph, ctx.seg_seqs, u, ref_interior, v, scratch_seq) {
        return None;
    }
    let ref_seq = scratch_seq.clone();
    let mut allele_seqs: Vec<Vec<u8>> = vec![ref_seq];
    let mut allele_travs: Vec<String> = Vec::new();
    let mut allele_to_idx: HashMap<Vec<u8>, usize> = HashMap::new();
    allele_to_idx.insert(allele_seqs[0].clone(), 0);
    let mut has_inversion = false;

    let mut per_sample_calls: Vec<Vec<Option<usize>>> = Vec::with_capacity(ctx.samples.len());
    for (_, haps) in ctx.samples {
        let mut hap_calls = Vec::with_capacity(haps.len());
        for &hap_id in haps {
            let Some(entry) = hap_map.get(&hap_id) else {
                hap_calls.push(None);
                continue;
            };
            let Some(oriented_int) = entry.orient_into(ref_is_rev, scratch_int) else {
                hap_calls.push(None);
                continue;
            };
            if extract_interior_seq_into(ctx.graph, ctx.seg_seqs, u, oriented_int, v, scratch_seq) {
                let aidx = if let Some(&idx) = allele_to_idx.get(scratch_seq.as_slice()) {
                    idx
                } else {
                    if allele_travs.is_empty() {
                        // Lazily render reference traversal only once a site proves polymorphic.
                        allele_travs.push(render_traversal(ctx.graph, u, ref_interior, v));
                    }
                    if !has_inversion
                        && is_inversion_allele(
                            ctx.seg_seqs,
                            &allele_seqs[0],
                            scratch_seq,
                            ref_interior,
                            oriented_int,
                        )
                    {
                        has_inversion = true;
                    }
                    let idx = allele_seqs.len();
                    let trav = render_traversal(ctx.graph, u, oriented_int, v);
                    let owned = scratch_seq.clone();
                    allele_to_idx.insert(owned.clone(), idx);
                    allele_seqs.push(owned);
                    allele_travs.push(trav);
                    idx
                };
                hap_calls.push(Some(aidx));
            } else {
                hap_calls.push(None);
            }
        }
        per_sample_calls.push(hap_calls);
    }

    if allele_seqs.len() <= 1 {
        return None;
    }

    // Record pre-anchor reference interior length so multiallelic inversion+deletion sites
    // do not inflate `SVLEN` by the +1 bp VCFv4.2 left-anchor base.
    let raw_ref_len = allele_seqs[0].len();

    // Apply VCFv4.2 1-bp left-anchor base rule whenever REF or any ALT is empty.
    let needs_anchor = allele_seqs.iter().any(Vec::is_empty);
    let vcf_pos = if needs_anchor {
        let anchor_base = last_oriented_base(ctx.seg_seqs, u);
        for a in &mut allele_seqs {
            a.insert(0, anchor_base);
        }
        ref_interior_start_0.max(1)
    } else {
        ref_interior_start_0.saturating_add(1)
    };

    let mut ac = vec![0usize; allele_seqs.len() - 1];
    let mut an = 0usize;
    let mut ns = 0usize;
    for calls in &per_sample_calls {
        let mut any_called = false;
        for call in calls {
            if let Some(aidx) = *call {
                any_called = true;
                an += 1;
                if aidx > 0 {
                    ac[aidx - 1] += 1;
                }
            }
        }
        if any_called {
            ns += 1;
        }
    }

    let ref_b_len = allele_seqs[0].len();
    let variant_class = if ref_b_len == 1 && allele_seqs[1..].iter().all(|a| a.len() == 1) {
        VariantClass::Snp
    } else if ref_b_len > 1 && allele_seqs[1..].iter().all(|a| a.len() == ref_b_len) {
        VariantClass::Mnv
    } else {
        VariantClass::Indel
    };
    let is_multiallelic = allele_seqs.len() > 2;

    let mut payload = String::with_capacity(
        allele_seqs[0].len()
            + allele_seqs[1..].iter().map(Vec::len).sum::<usize>()
            + allele_travs.iter().map(String::len).sum::<usize>()
            + ctx.samples.len().saturating_mul(3)
            + 48,
    );
    payload.push_str(&String::from_utf8_lossy(&allele_seqs[0]));
    let ref_len = u32::try_from(payload.len()).ok()?;
    for (idx, alt) in allele_seqs[1..].iter().enumerate() {
        if idx > 0 {
            payload.push(',');
        }
        payload.push_str(&String::from_utf8_lossy(alt));
    }
    let alt_len = u32::try_from(payload.len() - ref_len as usize).ok()?;

    payload.push_str("AT=");
    for (idx, trav) in allele_travs.iter().enumerate() {
        if idx > 0 {
            payload.push(',');
        }
        payload.push_str(trav);
    }
    payload.push_str(";AC=");
    for (idx, count) in ac.iter().enumerate() {
        if idx > 0 {
            payload.push(',');
        }
        let _ = write!(payload, "{count}");
    }
    if has_inversion {
        let svlen = raw_ref_len;
        let end_pos = vcf_pos.saturating_add(allele_seqs[0].len().saturating_sub(1));
        let _ = write!(
            payload,
            ";AN={an};NS={ns};SVTYPE=INV;END={end_pos};SVLEN={svlen};LV={level}\tGT"
        );
    } else {
        let _ = write!(payload, ";AN={an};NS={ns};LV={level}\tGT");
    }
    for calls in &per_sample_calls {
        payload.push('\t');
        for (h_idx, call) in calls.iter().enumerate() {
            if h_idx > 0 {
                payload.push('|');
            }
            if let Some(aidx) = *call {
                let _ = write!(payload, "{aidx}");
            } else {
                payload.push('.');
            }
        }
    }

    Some(VcfRecord {
        pos: vcf_pos,
        interior_pos_1: ref_interior_start_0.saturating_add(1),
        level,
        variant_class,
        is_multiallelic,
        ref_len,
        alt_len,
        payload: payload.into_boxed_str(),
    })
}
