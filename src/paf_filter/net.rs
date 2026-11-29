//! Top-k interval netting and identity-weighted reciprocal-best filtering for scored PAF records.

use super::{NetScoreMode, ScoreResult};
use crate::paf::PafRecord;
use std::collections::{BTreeMap, HashMap};

/// Disjoint coalesced interval union backed by a `BTreeMap<start, end>`, answering exact
/// coverage queries (`max_occ == 1`) in `O(log I + k)` with zero scratch sorting.
#[derive(Default)]
pub(super) struct CoalescedIntervals {
    spans: BTreeMap<usize, usize>,
}

impl CoalescedIntervals {
    pub(super) fn covered_bp_at_least(&self, s: usize, e: usize, threshold: usize) -> bool {
        if threshold == 0 {
            return true;
        }
        if e <= s || (e - s) < threshold {
            return false;
        }
        let mut total = 0usize;
        if let Some((&_ps, &pe)) = self.spans.range(..=s).next_back()
            && pe > s
        {
            let ov = pe.min(e) - s;
            total += ov;
            if total >= threshold {
                return true;
            }
        }
        for (&ns, &ne) in self.spans.range((s + 1)..e) {
            let ov = ne.min(e) - ns;
            total += ov;
            if total >= threshold {
                return true;
            }
        }
        false
    }

    pub(super) fn insert(&mut self, mut s: usize, mut e: usize) {
        if e <= s {
            return;
        }
        if let Some((&ps, &pe)) = self.spans.range(..=s).next_back()
            && pe >= s
        {
            if pe >= e {
                return;
            }
            s = ps;
        }
        let to_remove: Vec<usize> = self
            .spans
            .range(s..=e)
            .map(|(&ns, &ne)| {
                if ne > e {
                    e = ne;
                }
                ns
            })
            .collect();
        for k in to_remove {
            self.spans.remove(&k);
        }
        self.spans.insert(s, e);
    }
}

#[derive(Default)]
pub(super) struct BinnedIntervals {
    ivs: Vec<(usize, usize)>,
    bins: HashMap<usize, Vec<usize>>,
    large_ivs: Vec<usize>,
    seen_stamp: Vec<u32>,
    cur_stamp: u32,
}

impl BinnedIntervals {
    const BIN_SHIFT: usize = 16;
    const MAX_BINS_PER_IV: usize = 1024;

    fn next_stamp(&mut self) -> u32 {
        if self.seen_stamp.len() < self.ivs.len() {
            self.seen_stamp.resize(self.ivs.len(), 0);
        }
        self.cur_stamp = self.cur_stamp.wrapping_add(1);
        if self.cur_stamp == 0 {
            self.seen_stamp.fill(0);
            self.cur_stamp = 1;
        }
        self.cur_stamp
    }

    pub(super) fn overlap_count(&mut self, s: usize, e: usize, max_occ: usize) -> usize {
        let len = e.saturating_sub(s);
        if len == 0 {
            return usize::MAX;
        }
        let half_len = len.div_ceil(2);
        let b0 = s >> Self::BIN_SHIFT;
        let b1 = (e - 1) >> Self::BIN_SHIFT;
        let stamp = self.next_stamp();
        let mut count = 0usize;

        let mut check_id = |id: usize| -> bool {
            if self.seen_stamp[id] == stamp {
                return false;
            }
            self.seen_stamp[id] = stamp;
            let (os, oe) = self.ivs[id];
            let ov = os.max(s);
            let oe_min = oe.min(e);
            if oe_min > ov && (oe_min - ov) >= half_len {
                count += 1;
                return count >= max_occ;
            }
            false
        };

        for &id in &self.large_ivs {
            if check_id(id) {
                return count;
            }
        }
        if b1.saturating_sub(b0) >= Self::MAX_BINS_PER_IV {
            for id in 0..self.ivs.len() {
                if check_id(id) {
                    return count;
                }
            }
            return count;
        }
        for bin in b0..=b1 {
            let Some(ids) = self.bins.get(&bin) else {
                continue;
            };
            for &id in ids {
                if check_id(id) {
                    return count;
                }
            }
        }
        count
    }

    pub(super) fn insert(&mut self, s: usize, e: usize) {
        if e <= s {
            return;
        }
        let id = self.ivs.len();
        self.ivs.push((s, e));
        let b0 = s >> Self::BIN_SHIFT;
        let b1 = (e - 1) >> Self::BIN_SHIFT;
        if b1.saturating_sub(b0) >= Self::MAX_BINS_PER_IV {
            self.large_ivs.push(id);
        } else {
            for bin in b0..=b1 {
                self.bins.entry(bin).or_default().push(id);
            }
        }
    }
}

fn paf_tie_key(
    r: &PafRecord,
) -> (
    &str,
    usize,
    usize,
    &str,
    usize,
    usize,
    char,
    usize,
    usize,
    u8,
) {
    (
        r.qname.as_str(),
        r.qstart,
        r.qend,
        r.tname.as_str(),
        r.tstart,
        r.tend,
        r.strand,
        r.matches,
        r.aln_len,
        r.mapq,
    )
}

pub(super) type ScoredPafVec = Vec<(PafRecord, ScoreResult)>;

#[allow(clippy::cast_precision_loss)]
pub(super) fn net_rank_score_fields(
    aln_len: usize,
    matches: usize,
    mdl_bits: f64,
    mode: NetScoreMode,
) -> f64 {
    match mode {
        NetScoreMode::Mdl => mdl_bits,
        NetScoreMode::LogLengthAni => {
            let aln_len_f = aln_len.max(1) as f64;
            let ani = (matches.min(aln_len) as f64 / aln_len_f).clamp(0.0, 1.0);
            let eff_len = aln_len.max(2) as f64;
            // Identity-weighted sublinear-length ranking matching sweepga's `log-length-ani`,
            // ensuring high-identity orthologs outrank longer low-identity palindromes.
            ani * ani * eff_len.ln()
        }
    }
}

fn net_rank_score(rec: &PafRecord, res: &ScoreResult, mode: NetScoreMode) -> f64 {
    net_rank_score_fields(rec.aln_len, rec.matches, res.mdl_bits, mode)
}

fn single_axis_pass(
    scored: &[(f64, PafRecord, ScoreResult)],
    max_occ: usize,
    on_query: bool,
) -> Vec<bool> {
    let mut keep = vec![false; scored.len()];
    if max_occ == 1 {
        let mut occ: HashMap<&str, CoalescedIntervals> = HashMap::new();
        for (idx, (_, rec, _)) in scored.iter().enumerate() {
            // Reject degenerate zero-length alignments on either axis before mutating axis state so
            // an invalid half-empty record cannot shadow valid alignments on the opposite axis.
            if rec.qend <= rec.qstart || rec.tend <= rec.tstart {
                continue;
            }
            let (name, start, end) = if on_query {
                (rec.qname.as_str(), rec.qstart, rec.qend)
            } else {
                (rec.tname.as_str(), rec.tstart, rec.tend)
            };
            let threshold = (end - start).div_ceil(2);
            let shadowed = occ
                .get(name)
                .is_some_and(|c| c.covered_bp_at_least(start, end, threshold));
            if !shadowed {
                occ.entry(name).or_default().insert(start, end);
                keep[idx] = true;
            }
        }
        return keep;
    }

    let mut occ: HashMap<&str, BinnedIntervals> = HashMap::new();
    for (idx, (_, rec, _)) in scored.iter().enumerate() {
        if rec.qend <= rec.qstart || rec.tend <= rec.tstart {
            continue;
        }
        let (name, start, end) = if on_query {
            (rec.qname.as_str(), rec.qstart, rec.qend)
        } else {
            (rec.tname.as_str(), rec.tstart, rec.tend)
        };
        let shadowed = occ
            .get_mut(name)
            .is_some_and(|b| b.overlap_count(start, end, max_occ) >= max_occ);
        if !shadowed {
            occ.entry(name).or_default().insert(start, end);
            keep[idx] = true;
        }
    }
    keep
}

pub(super) fn net_top_k_partition_opts(
    mut scored: ScoredPafVec,
    max_occ: usize,
    mode: NetScoreMode,
    keep_dropped: bool,
) -> (ScoredPafVec, ScoredPafVec) {
    if max_occ == 0 {
        if keep_dropped {
            scored.sort_unstable_by(|a, b| paf_tie_key(&a.0).cmp(&paf_tie_key(&b.0)));
            return (Vec::new(), scored);
        }
        return (Vec::new(), Vec::new());
    }
    let mut ranked: Vec<(f64, PafRecord, ScoreResult)> = scored
        .into_iter()
        .map(|(rec, res)| (net_rank_score(&rec, &res, mode), rec, res))
        .collect();
    ranked.sort_unstable_by(|a, b| {
        b.0.total_cmp(&a.0)
            .then_with(|| b.2.mdl_bits.total_cmp(&a.2.mdl_bits))
            .then_with(|| paf_tie_key(&a.1).cmp(&paf_tie_key(&b.1)))
    });

    let mut kept = Vec::new();
    let mut dropped = Vec::new();

    if mode == NetScoreMode::LogLengthAni {
        // Symmetric two-axis reciprocal-best netting (query-best ∩ target-best): a deleted-region
        // paralog that loses on target cannot fall through to steal an unrelated free target copy.
        let keep_q = single_axis_pass(&ranked, max_occ, true);
        let keep_t = single_axis_pass(&ranked, max_occ, false);
        for (idx, (_, rec, res)) in ranked.into_iter().enumerate() {
            if keep_q[idx] && keep_t[idx] {
                kept.push((rec, res));
            } else if keep_dropped {
                dropped.push((rec, res));
            }
        }
    } else {
        // Intern query and target contig names once to avoid cloning `String` keys per kept record.
        let mut q_ids: HashMap<String, usize> = HashMap::new();
        let mut t_ids: HashMap<String, usize> = HashMap::new();
        let mut occ_q: Vec<BinnedIntervals> = Vec::new();
        let mut occ_t: Vec<BinnedIntervals> = Vec::new();
        for (_, rec, res) in ranked {
            let q_len = rec.qend.saturating_sub(rec.qstart);
            let t_len = rec.tend.saturating_sub(rec.tstart);
            let shadowed = q_len == 0
                || t_len == 0
                || q_ids.get(rec.qname.as_str()).is_some_and(|&id| {
                    occ_q[id].overlap_count(rec.qstart, rec.qend, max_occ) >= max_occ
                })
                || t_ids.get(rec.tname.as_str()).is_some_and(|&id| {
                    occ_t[id].overlap_count(rec.tstart, rec.tend, max_occ) >= max_occ
                });
            if shadowed {
                if keep_dropped {
                    dropped.push((rec, res));
                }
                continue;
            }
            let qid = if let Some(&id) = q_ids.get(rec.qname.as_str()) {
                id
            } else {
                let id = occ_q.len();
                q_ids.insert(rec.qname.clone(), id);
                occ_q.push(BinnedIntervals::default());
                id
            };
            let tid = if let Some(&id) = t_ids.get(rec.tname.as_str()) {
                id
            } else {
                let id = occ_t.len();
                t_ids.insert(rec.tname.clone(), id);
                occ_t.push(BinnedIntervals::default());
                id
            };
            occ_q[qid].insert(rec.qstart, rec.qend);
            occ_t[tid].insert(rec.tstart, rec.tend);
            kept.push((rec, res));
        }
    }

    kept.sort_unstable_by(|a, b| paf_tie_key(&a.0).cmp(&paf_tie_key(&b.0)));
    if keep_dropped {
        dropped.sort_unstable_by(|a, b| paf_tie_key(&a.0).cmp(&paf_tie_key(&b.0)));
    }
    (kept, dropped)
}

/// Net scored PAF records deterministically using cumulative MDL ranking, retaining at most
/// `max_occ` records overlapping `>= 50%` on either query or target.
#[must_use]
pub fn net_top_k_records(
    scored: Vec<(PafRecord, ScoreResult)>,
    max_occ: usize,
) -> Vec<(PafRecord, ScoreResult)> {
    net_top_k_partition_opts(scored, max_occ, NetScoreMode::Mdl, false).0
}

/// Net scored PAF records deterministically under the requested [`NetScoreMode`] ranking,
/// retaining at most `max_occ` records overlapping `>= 50%` on either query or target.
#[must_use]
pub fn net_top_k_records_with_mode(
    scored: Vec<(PafRecord, ScoreResult)>,
    max_occ: usize,
    mode: NetScoreMode,
) -> Vec<(PafRecord, ScoreResult)> {
    net_top_k_partition_opts(scored, max_occ, mode, false).0
}
