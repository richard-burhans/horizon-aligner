//! Zero-allocation streaming PAF parser, parallel counts-only & sequence-aware SDUST+MDL+CRC
//! scorer, and compact interned interval netter for `horizon_filter`.
//!
//! Eliminates per-record `qname`/`tname`/`Vec<String>` heap allocations by borrowing fields
//! directly from 4 MiB line chunks, interning contig names once into dense `u32` IDs, and
//! retaining raw passing PAF lines in a single contiguous byte arena for netting.

use super::net::{BinnedIntervals, CoalescedIntervals, net_rank_score_fields};
use super::{
    IndexedSeq, NetScoreMode, PafFilterConfig, PafFilterStats, PafScoreFields, ScoreResult,
    base_floor_from_lens, calibrate_paf_operator_crc, lookup_contig, score_counts_only_raw,
    score_paf_fields_with_floor,
};
use crate::io_util::{open_text_reader, open_text_writer, read_bounded_line};
use anyhow::{Context, Result, bail};
use rayon::prelude::*;
use std::collections::{HashMap, HashSet};
use std::io::{self, BufRead, Write};
use std::path::Path;

const MAX_PAF_LINE_BYTES: usize = 256 * 1024 * 1024;
const CHUNK_TARGET_BYTES: usize = 4 * 1024 * 1024;
const CHUNK_MAX_LINES: usize = 4_096;
const PAR_MIN_LINES: usize = 256;

type CrcCache = HashMap<String, HashMap<String, f64>>;

struct BorrowedPafLine<'a> {
    qname: &'a str,
    qlen: usize,
    qstart: usize,
    qend: usize,
    strand: char,
    tname: &'a str,
    tlen: usize,
    tstart: usize,
    tend: usize,
    matches: usize,
    aln_len: usize,
    mapq: u8,
    cigar: Option<&'a str>,
    raw_line: &'a str,
}

#[derive(Clone, Copy)]
struct CompactNetRec {
    rank_score: f64,
    mdl_bits: f64,
    q_id: u32,
    t_id: u32,
    qstart: usize,
    qend: usize,
    tstart: usize,
    tend: usize,
    matches: usize,
    aln_len: usize,
    raw_off: usize,
    raw_len: usize,
    strand: char,
    mapq: u8,
}

#[derive(Default)]
struct ContigInterner {
    names: Vec<String>,
    map: HashMap<String, u32>,
}

impl ContigInterner {
    fn intern(&mut self, name: &str) -> Result<u32> {
        if let Some(&id) = self.map.get(name) {
            return Ok(id);
        }
        let id = u32::try_from(self.names.len()).context("contig interner exceeded u32::MAX")?;
        let owned = name.to_owned();
        self.names.push(owned.clone());
        self.map.insert(owned, id);
        Ok(id)
    }

    #[inline]
    fn get(&self, id: u32) -> &str {
        self.names[id as usize].as_str()
    }
}

fn next_str<'a>(it: &mut std::str::Split<'a, char>, name: &str) -> Result<&'a str> {
    it.next()
        .with_context(|| format!("missing PAF field {name}"))
}

fn next_usize(it: &mut std::str::Split<'_, char>, name: &str) -> Result<usize> {
    let s = it
        .next()
        .with_context(|| format!("missing PAF field {name}"))?;
    s.parse::<usize>()
        .with_context(|| format!("invalid integer in PAF field {name}: '{s}'"))
}

fn parse_paf_line_borrowed(trimmed: &str) -> Result<BorrowedPafLine<'_>> {
    let mut fields = trimmed.split('\t');
    let qname = next_str(&mut fields, "qname")?;
    let qlen = next_usize(&mut fields, "qlen")?;
    let qstart = next_usize(&mut fields, "qstart")?;
    let qend = next_usize(&mut fields, "qend")?;
    anyhow::ensure!(
        qstart <= qend && qend <= qlen,
        "invalid PAF query coordinates {qstart}..{qend} for qlen {qlen}"
    );
    let strand_str = fields.next().context("missing PAF field strand")?;
    let strand = match strand_str {
        "+" => '+',
        "-" => '-',
        other => bail!("invalid PAF strand '{other}'"),
    };
    let tname = next_str(&mut fields, "tname")?;
    let tlen = next_usize(&mut fields, "tlen")?;
    let tstart = next_usize(&mut fields, "tstart")?;
    let tend = next_usize(&mut fields, "tend")?;
    anyhow::ensure!(
        tstart <= tend && tend <= tlen,
        "invalid PAF target coordinates {tstart}..{tend} for tlen {tlen}"
    );
    let matches = next_usize(&mut fields, "matches")?;
    let aln_len = next_usize(&mut fields, "aln_len")?;
    let mapq_str = fields.next().context("missing PAF field mapq")?;
    let mapq = mapq_str
        .parse::<u8>()
        .with_context(|| format!("invalid PAF mapq '{mapq_str}'"))?;

    let mut cigar: Option<&str> = None;
    for tag in fields {
        if let Some(cg) = tag.strip_prefix("cg:Z:") {
            cigar = Some(cg);
            break;
        }
    }

    Ok(BorrowedPafLine {
        qname,
        qlen,
        qstart,
        qend,
        strand,
        tname,
        tlen,
        tstart,
        tend,
        matches,
        aln_len,
        mapq,
        cigar,
        raw_line: trimmed,
    })
}

fn write_raw_paf_line_with_mdl(
    out: &mut impl Write,
    raw_line: &str,
    mdl_bits: f64,
    hb: u8,
) -> io::Result<()> {
    let needs_tag_rewrite = raw_line.ends_with('\t')
        || raw_line.contains("\t\t")
        || raw_line.contains("\tmd:f:")
        || raw_line.contains("\tmb:f:")
        || raw_line.contains("\thb:i:");
    if !needs_tag_rewrite {
        out.write_all(raw_line.as_bytes())?;
        return writeln!(out, "\tmd:f:{mdl_bits:.2}\thb:i:{hb}");
    }
    let mut fields = raw_line.split('\t');
    for col_idx in 0..12 {
        let Some(col) = fields.next() else {
            break;
        };
        if col_idx > 0 {
            out.write_all(b"\t")?;
        }
        out.write_all(col.as_bytes())?;
    }
    for tag in fields {
        if tag.is_empty()
            || tag.starts_with("md:f:")
            || tag.starts_with("mb:f:")
            || tag.starts_with("hb:i:")
        {
            continue;
        }
        out.write_all(b"\t")?;
        out.write_all(tag.as_bytes())?;
    }
    writeln!(out, "\tmd:f:{mdl_bits:.2}\thb:i:{hb}")
}

fn read_line_chunk<R: BufRead>(
    reader: &mut R,
    line_scratch: &mut String,
    chunk_buf: &mut String,
    spans: &mut Vec<(usize, usize)>,
) -> Result<bool> {
    chunk_buf.clear();
    spans.clear();
    while chunk_buf.len() < CHUNK_TARGET_BYTES && spans.len() < CHUNK_MAX_LINES {
        let n = read_bounded_line(reader, line_scratch, MAX_PAF_LINE_BYTES, "PAF")?;
        if n == 0 {
            break;
        }
        let trimmed = line_scratch.trim_end_matches(&['\r', '\n'][..]);
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let start = chunk_buf.len();
        chunk_buf.push_str(trimmed);
        spans.push((start, chunk_buf.len()));
    }
    Ok(!spans.is_empty())
}

fn compact_tie_key<'a>(
    r: &CompactNetRec,
    interner: &'a ContigInterner,
) -> (
    &'a str,
    usize,
    usize,
    &'a str,
    usize,
    usize,
    char,
    usize,
    usize,
    u8,
) {
    (
        interner.get(r.q_id),
        r.qstart,
        r.qend,
        interner.get(r.t_id),
        r.tstart,
        r.tend,
        r.strand,
        r.matches,
        r.aln_len,
        r.mapq,
    )
}

fn single_axis_pass_compact(
    ranked: &[CompactNetRec],
    n_contigs: usize,
    max_occ: usize,
    on_query: bool,
) -> Vec<bool> {
    let mut keep = vec![false; ranked.len()];
    if max_occ == 1 {
        let mut occ: Vec<CoalescedIntervals> = (0..n_contigs)
            .map(|_| CoalescedIntervals::default())
            .collect();
        for (idx, rec) in ranked.iter().enumerate() {
            if rec.qend <= rec.qstart || rec.tend <= rec.tstart {
                continue;
            }
            let (id, start, end) = if on_query {
                (rec.q_id as usize, rec.qstart, rec.qend)
            } else {
                (rec.t_id as usize, rec.tstart, rec.tend)
            };
            let threshold = (end - start).div_ceil(2);
            if !occ[id].covered_bp_at_least(start, end, threshold) {
                occ[id].insert(start, end);
                keep[idx] = true;
            }
        }
        return keep;
    }

    let mut occ: Vec<BinnedIntervals> =
        (0..n_contigs).map(|_| BinnedIntervals::default()).collect();
    for (idx, rec) in ranked.iter().enumerate() {
        if rec.qend <= rec.qstart || rec.tend <= rec.tstart {
            continue;
        }
        let (id, start, end) = if on_query {
            (rec.q_id as usize, rec.qstart, rec.qend)
        } else {
            (rec.t_id as usize, rec.tstart, rec.tend)
        };
        if occ[id].overlap_count(start, end, max_occ) < max_occ {
            occ[id].insert(start, end);
            keep[idx] = true;
        }
    }
    keep
}

fn net_compact_records(
    mut ranked: Vec<CompactNetRec>,
    interner: &ContigInterner,
    max_occ: usize,
    mode: NetScoreMode,
    keep_dropped: bool,
) -> (Vec<CompactNetRec>, Vec<CompactNetRec>) {
    if max_occ == 0 {
        if keep_dropped {
            ranked.sort_unstable_by(|a, b| {
                compact_tie_key(a, interner).cmp(&compact_tie_key(b, interner))
            });
            return (Vec::new(), ranked);
        }
        return (Vec::new(), Vec::new());
    }

    ranked.sort_unstable_by(|a, b| {
        b.rank_score
            .total_cmp(&a.rank_score)
            .then_with(|| b.mdl_bits.total_cmp(&a.mdl_bits))
            .then_with(|| compact_tie_key(a, interner).cmp(&compact_tie_key(b, interner)))
    });

    let n_contigs = interner.names.len();
    let mut kept = Vec::new();
    let mut dropped = Vec::new();

    if mode == NetScoreMode::LogLengthAni {
        let keep_q = single_axis_pass_compact(&ranked, n_contigs, max_occ, true);
        let keep_t = single_axis_pass_compact(&ranked, n_contigs, max_occ, false);
        for (idx, rec) in ranked.into_iter().enumerate() {
            if keep_q[idx] && keep_t[idx] {
                kept.push(rec);
            } else if keep_dropped {
                dropped.push(rec);
            }
        }
    } else {
        let mut occ_q: Vec<BinnedIntervals> =
            (0..n_contigs).map(|_| BinnedIntervals::default()).collect();
        let mut occ_t: Vec<BinnedIntervals> =
            (0..n_contigs).map(|_| BinnedIntervals::default()).collect();
        for rec in ranked {
            let q_len = rec.qend.saturating_sub(rec.qstart);
            let t_len = rec.tend.saturating_sub(rec.tstart);
            let qid = rec.q_id as usize;
            let tid = rec.t_id as usize;
            let shadowed = q_len == 0
                || t_len == 0
                || occ_q[qid].overlap_count(rec.qstart, rec.qend, max_occ) >= max_occ
                || occ_t[tid].overlap_count(rec.tstart, rec.tend, max_occ) >= max_occ;
            if shadowed {
                if keep_dropped {
                    dropped.push(rec);
                }
                continue;
            }
            occ_q[qid].insert(rec.qstart, rec.qend);
            occ_t[tid].insert(rec.tstart, rec.tend);
            kept.push(rec);
        }
    }

    kept.sort_unstable_by(|a, b| compact_tie_key(a, interner).cmp(&compact_tie_key(b, interner)));
    if keep_dropped {
        dropped.sort_unstable_by(|a, b| {
            compact_tie_key(a, interner).cmp(&compact_tie_key(b, interner))
        });
    }
    (kept, dropped)
}

fn populate_crc_cache_for_chunk(
    lines: &[BorrowedPafLine<'_>],
    cfg: &PafFilterConfig,
    q_map: &HashMap<String, IndexedSeq>,
    t_ref: &HashMap<String, IndexedSeq>,
    crc_cache: &mut CrcCache,
) {
    let mut missing: Vec<(String, String, f64)> = Vec::new();
    let mut seen: HashSet<(&str, &str)> = HashSet::new();
    for rec in lines {
        let cached = crc_cache
            .get(rec.qname)
            .is_some_and(|m| m.contains_key(rec.tname));
        if !cached
            && seen.insert((rec.qname, rec.tname))
            && lookup_contig(q_map, rec.qname).is_some()
            && lookup_contig(t_ref, rec.tname).is_some()
        {
            missing.push((
                rec.qname.to_owned(),
                rec.tname.to_owned(),
                base_floor_from_lens(rec.qlen, rec.tlen),
            ));
        }
    }
    if missing.is_empty() {
        return;
    }
    let computed: Vec<(String, String, f64)> = missing
        .into_par_iter()
        .filter_map(|(qn, tn, base_floor)| {
            let (qs, _) = lookup_contig(q_map, &qn)?;
            let (ts, _) = lookup_contig(t_ref, &tn)?;
            let val = calibrate_paf_operator_crc(qs, ts, cfg.crc_n_cal, cfg.crc_alpha, base_floor);
            Some((qn, tn, val))
        })
        .collect();
    for (qn, tn, val) in computed {
        crc_cache.entry(qn).or_default().insert(tn, val);
    }
}

#[allow(clippy::too_many_arguments)]
fn consume_scored_line(
    rec: &BorrowedPafLine<'_>,
    res: ScoreResult,
    cfg: &PafFilterConfig,
    interner: &mut ContigInterner,
    raw_arena: &mut String,
    net_buf: &mut Vec<CompactNetRec>,
    out: &mut crate::io_util::TextWriter,
    stats: &mut PafFilterStats,
) -> Result<()> {
    stats.total += 1;
    let pass_len = rec.aln_len >= cfg.min_aln_len && res.nonrepeat_bp >= cfg.min_nonrepeat_bp;
    let pass_mdl = res.mdl_bits >= res.threshold_bits;
    let pass = pass_len && pass_mdl;

    if !pass {
        if pass_len {
            stats.filtered_mdl += 1;
        } else {
            stats.filtered_len += 1;
        }
    }

    if cfg.max_occ.is_some() {
        if pass {
            let q_id = interner.intern(rec.qname)?;
            let t_id = interner.intern(rec.tname)?;
            let raw_off = raw_arena.len();
            raw_arena.push_str(rec.raw_line);
            let raw_len = rec.raw_line.len();
            let rank_score =
                net_rank_score_fields(rec.aln_len, rec.matches, res.mdl_bits, cfg.net_score);
            net_buf.push(CompactNetRec {
                rank_score,
                mdl_bits: res.mdl_bits,
                q_id,
                t_id,
                qstart: rec.qstart,
                qend: rec.qend,
                tstart: rec.tstart,
                tend: rec.tend,
                matches: rec.matches,
                aln_len: rec.aln_len,
                raw_off,
                raw_len,
                strand: rec.strand,
                mapq: rec.mapq,
            });
        } else if cfg.keep_all {
            write_raw_paf_line_with_mdl(out, rec.raw_line, res.mdl_bits, 1)?;
        }
        return Ok(());
    }

    if pass || cfg.keep_all {
        if pass {
            stats.kept += 1;
        }
        let hb = u8::from(!pass);
        write_raw_paf_line_with_mdl(out, rec.raw_line, res.mdl_bits, hb)?;
    }
    Ok(())
}

struct StreamState {
    stats: PafFilterStats,
    interner: ContigInterner,
    raw_arena: String,
    net_buf: Vec<CompactNetRec>,
    crc_cache: CrcCache,
}

fn process_counts_chunk(
    chunk_buf: &str,
    spans: &[(usize, usize)],
    use_par: bool,
    cfg: &PafFilterConfig,
    state: &mut StreamState,
    out: &mut crate::io_util::TextWriter,
) -> Result<()> {
    let parse_and_score = |&(s, e): &(usize, usize)| -> Result<(BorrowedPafLine<'_>, ScoreResult)> {
        let line = parse_paf_line_borrowed(&chunk_buf[s..e])?;
        let threshold = cfg
            .min_bits_override
            .unwrap_or_else(|| base_floor_from_lens(line.qlen, line.tlen));
        let res = score_counts_only_raw(line.matches, line.aln_len, line.cigar, threshold);
        Ok((line, res))
    };
    if use_par && spans.len() >= PAR_MIN_LINES {
        let parsed: Vec<Result<(BorrowedPafLine<'_>, ScoreResult)>> =
            spans.par_iter().map(parse_and_score).collect();
        for item in parsed {
            let (line, res) = item?;
            consume_scored_line(
                &line,
                res,
                cfg,
                &mut state.interner,
                &mut state.raw_arena,
                &mut state.net_buf,
                out,
                &mut state.stats,
            )?;
        }
    } else {
        for span in spans {
            let (line, res) = parse_and_score(span)?;
            consume_scored_line(
                &line,
                res,
                cfg,
                &mut state.interner,
                &mut state.raw_arena,
                &mut state.net_buf,
                out,
                &mut state.stats,
            )?;
        }
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn process_seq_chunk(
    chunk_buf: &str,
    spans: &[(usize, usize)],
    use_par: bool,
    cfg: &PafFilterConfig,
    q_map: Option<&HashMap<String, IndexedSeq>>,
    t_ref: Option<&HashMap<String, IndexedSeq>>,
    state: &mut StreamState,
    out: &mut crate::io_util::TextWriter,
) -> Result<()> {
    let lines: Vec<BorrowedPafLine<'_>> = if use_par && spans.len() >= PAR_MIN_LINES {
        let res_vec: Vec<Result<BorrowedPafLine<'_>>> = spans
            .par_iter()
            .map(|&(s, e)| parse_paf_line_borrowed(&chunk_buf[s..e]))
            .collect();
        res_vec.into_iter().collect::<Result<Vec<_>>>()?
    } else {
        spans
            .iter()
            .map(|&(s, e)| parse_paf_line_borrowed(&chunk_buf[s..e]))
            .collect::<Result<Vec<_>>>()?
    };

    if cfg.min_bits_override.is_none()
        && cfg.crc_n_cal > 0
        && let (Some(qm), Some(tm)) = (q_map, t_ref)
    {
        populate_crc_cache_for_chunk(&lines, cfg, qm, tm, &mut state.crc_cache);
    }

    let crc_cache = &state.crc_cache;
    let scores: Vec<ScoreResult> = lines
        .par_iter()
        .map(|line| {
            let base_floor = base_floor_from_lens(line.qlen, line.tlen);
            let mut threshold_bits = cfg.min_bits_override.unwrap_or(base_floor);
            if cfg.min_bits_override.is_none()
                && cfg.crc_n_cal > 0
                && let Some(&crc_floor) = crc_cache.get(line.qname).and_then(|m| m.get(line.tname))
            {
                threshold_bits = threshold_bits.max(crc_floor);
            }
            let fields = PafScoreFields {
                qname: line.qname,
                qstart: line.qstart,
                qend: line.qend,
                strand: line.strand,
                tname: line.tname,
                tstart: line.tstart,
                tend: line.tend,
                matches: line.matches,
                aln_len: line.aln_len,
                cigar: line.cigar,
            };
            score_paf_fields_with_floor(&fields, q_map, t_ref, threshold_bits)
        })
        .collect();
    for (line, res) in lines.iter().zip(scores) {
        consume_scored_line(
            line,
            res,
            cfg,
            &mut state.interner,
            &mut state.raw_arena,
            &mut state.net_buf,
            out,
            &mut state.stats,
        )?;
    }
    Ok(())
}

pub(super) fn run_paf_filter_streaming(
    cfg: &PafFilterConfig,
    q_map: Option<&HashMap<String, IndexedSeq>>,
    t_ref: Option<&HashMap<String, IndexedSeq>>,
) -> Result<PafFilterStats> {
    let mut reader = open_text_reader(Path::new(&cfg.paf_path))
        .with_context(|| format!("opening PAF '{}'", cfg.paf_path))?;
    let mut out = open_text_writer(cfg.out_path.as_deref())?;
    let mut state = StreamState {
        stats: PafFilterStats::default(),
        interner: ContigInterner::default(),
        raw_arena: String::new(),
        net_buf: Vec::new(),
        crc_cache: HashMap::new(),
    };
    let mut line_scratch = String::new();
    let mut chunk_buf = String::with_capacity(CHUNK_TARGET_BYTES + 4096);
    let mut spans: Vec<(usize, usize)> = Vec::with_capacity(CHUNK_MAX_LINES);
    let use_par = rayon::current_num_threads() > 1;
    let has_seqs = q_map.is_some() && t_ref.is_some();

    while read_line_chunk(&mut reader, &mut line_scratch, &mut chunk_buf, &mut spans)? {
        if has_seqs {
            process_seq_chunk(
                &chunk_buf, &spans, use_par, cfg, q_map, t_ref, &mut state, &mut out,
            )?;
        } else {
            process_counts_chunk(&chunk_buf, &spans, use_par, cfg, &mut state, &mut out)?;
        }
    }
    drop(chunk_buf);
    drop(spans);
    drop(line_scratch);

    if let Some(k) = cfg.max_occ {
        let (netted, dropped) = net_compact_records(
            state.net_buf,
            &state.interner,
            k,
            cfg.net_score,
            cfg.keep_all,
        );
        state.stats.kept = netted.len();
        for rec in netted {
            let raw = &state.raw_arena[rec.raw_off..rec.raw_off + rec.raw_len];
            write_raw_paf_line_with_mdl(&mut out, raw, rec.mdl_bits, 0)?;
        }
        if cfg.keep_all {
            for rec in dropped {
                let raw = &state.raw_arena[rec.raw_off..rec.raw_off + rec.raw_len];
                write_raw_paf_line_with_mdl(&mut out, raw, rec.mdl_bits, 1)?;
            }
        }
    }

    out.finish()?;
    Ok(state.stats)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::paf::{PafRecord, stream_paf_records};
    use crate::paf_filter::net::net_top_k_partition_opts;
    use crate::paf_filter::{base_floor_for_record, score_paf_record_with_floor};
    use std::ops::ControlFlow;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn reference_filter(
        cfg: &PafFilterConfig,
        q_map: Option<&HashMap<String, IndexedSeq>>,
        t_ref: Option<&HashMap<String, IndexedSeq>>,
    ) -> Result<(PafFilterStats, String)> {
        let mut stats = PafFilterStats::default();
        let mut out = Vec::<u8>::new();
        let mut net_buf: Vec<(PafRecord, ScoreResult)> = Vec::new();
        stream_paf_records(&cfg.paf_path, |rec| {
            stats.total += 1;
            let threshold = cfg
                .min_bits_override
                .unwrap_or_else(|| base_floor_for_record(&rec));
            let res = score_paf_record_with_floor(&rec, q_map, t_ref, threshold);
            let pass_len =
                rec.aln_len >= cfg.min_aln_len && res.nonrepeat_bp >= cfg.min_nonrepeat_bp;
            let pass_mdl = res.mdl_bits >= res.threshold_bits;
            let pass = pass_len && pass_mdl;
            if !pass {
                if pass_len {
                    stats.filtered_mdl += 1;
                } else {
                    stats.filtered_len += 1;
                }
            }
            if cfg.max_occ.is_some() {
                if pass {
                    net_buf.push((rec, res));
                } else if cfg.keep_all {
                    rec.write_line_with_mdl(&mut out, res.mdl_bits, 1)?;
                }
            } else if pass || cfg.keep_all {
                if pass {
                    stats.kept += 1;
                }
                rec.write_line_with_mdl(&mut out, res.mdl_bits, u8::from(!pass))?;
            }
            Ok(ControlFlow::Continue(()))
        })?;
        if let Some(k) = cfg.max_occ {
            let (netted, dropped) =
                net_top_k_partition_opts(net_buf, k, cfg.net_score, cfg.keep_all);
            stats.kept = netted.len();
            for (rec, res) in netted {
                rec.write_line_with_mdl(&mut out, res.mdl_bits, 0)?;
            }
            if cfg.keep_all {
                for (rec, res) in dropped {
                    rec.write_line_with_mdl(&mut out, res.mdl_bits, 1)?;
                }
            }
        }
        Ok((stats, String::from_utf8(out)?))
    }

    #[test]
    fn fast_streaming_matches_reference_byte_for_byte_counts_and_seq_modes() {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map_or(0, |d| d.as_nanos());
        let dir = std::env::temp_dir().join(format!("hz_fast_stream_{nanos}"));
        std::fs::create_dir_all(&dir).expect("mkdir");
        let in_paf = dir.join("in.paf");
        let sample = "\
# header comment
q1\t10000\t0\t1000\t+\tt1\t10000\t0\t1000\t980\t1000\t60\ttp:A:P\tcg:Z:500=20X480=
q1\t10000\t100\t950\t+\tt1\t10000\t100\t950\t800\t850\t40\tmd:f:1.00\tmb:f:0.10\thb:i:1\tcg:Z:800=50X\t
q1\t10000\t2000\t3000\t-\tt2\t10000\t2000\t3000\t990\t1000\t60\t\tcg:Z:990=10X
q2\t10000\t0\t1000\t+\tt1\t10000\t50\t950\t900\t1000\t50\tcg:Z:450=100D450=
q2\t10000\t0\t20\t+\tt2\t10000\t0\t20\t12\t20\t10\tcg:Z:12=8X
q3\t10000\t500\t1500\t+\tt3\t10000\t500\t1500\t950\t1000\t60\tcg:Z:1000M
q3\t10000\t500\t1500\t-\tt3\t10000\t500\t1500\t950\t1000\t60\tcg:Z:1000M
";
        std::fs::write(&in_paf, sample).expect("write paf");

        // Also test sequence-aware mode with real complex DNA + tandem repeat.
        let mut s: u64 = 0xDEAD_BEEF_1234_5678;
        let bases = *b"ACGT";
        let dna: Vec<u8> = (0..10_000)
            .map(|_| {
                s = s.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
                bases[((s >> 32) & 3) as usize]
            })
            .collect();
        let mut q_map = HashMap::new();
        q_map.insert("q1".to_owned(), IndexedSeq::from_dna(dna.clone()));
        q_map.insert("q3".to_owned(), IndexedSeq::from_dna(dna.clone()));
        let mut t_map = HashMap::new();
        t_map.insert("t1".to_owned(), IndexedSeq::from_dna(dna.clone()));
        t_map.insert("t3".to_owned(), IndexedSeq::from_dna(dna));

        let cases = [
            (None, NetScoreMode::Mdl, false, false),
            (None, NetScoreMode::Mdl, true, false),
            (Some(1), NetScoreMode::Mdl, false, false),
            (Some(1), NetScoreMode::LogLengthAni, false, false),
            (Some(2), NetScoreMode::Mdl, false, false),
            (Some(2), NetScoreMode::LogLengthAni, true, false),
            (Some(1), NetScoreMode::Mdl, false, true),
            (Some(1), NetScoreMode::LogLengthAni, true, true),
        ];

        for (idx, (max_occ, net_score, keep_all, with_seq)) in cases.into_iter().enumerate() {
            let out_paf = dir.join(format!("out_{idx}.paf"));
            let cfg = PafFilterConfig {
                paf_path: in_paf.to_string_lossy().into_owned(),
                query_fa: None,
                target_fa: None,
                out_path: Some(out_paf.to_string_lossy().into_owned()),
                min_bits_override: None,
                crc_alpha: 0.05,
                crc_n_cal: 0,
                min_nonrepeat_bp: 0,
                min_aln_len: 0,
                keep_all,
                max_occ,
                net_score,
            };
            let qm = with_seq.then_some(&q_map);
            let tm = with_seq.then_some(&t_map);
            let fast_stats = run_paf_filter_streaming(&cfg, qm, tm).expect("fast");
            let fast_text = std::fs::read_to_string(&out_paf).expect("read out");
            let (ref_stats, ref_text) = reference_filter(&cfg, qm, tm).expect("ref");
            assert_eq!(fast_stats.total, ref_stats.total, "case {idx} total");
            assert_eq!(fast_stats.kept, ref_stats.kept, "case {idx} kept");
            assert_eq!(
                fast_stats.filtered_mdl, ref_stats.filtered_mdl,
                "case {idx} filtered_mdl"
            );
            assert_eq!(
                fast_stats.filtered_len, ref_stats.filtered_len,
                "case {idx} filtered_len"
            );
            assert_eq!(fast_text, ref_text, "case {idx} output mismatch");
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
