//! Topological DAG / partial-order Pair-HMM MDL + BOCPD alignment.

use crate::bocpd::{
    BocpdScratch, MIN_POST_PROB, NEG_INF, base_probs, bocpd_gc_profile_into, joint_pair_bits,
    logsumexp2, logsumexp3,
};
use crate::mdl::dp::{HmmParams, NormalizedHmmParams};

/// Adaptive banded per-node DP grid (`abPOA`, Gao et al. 2021).
#[derive(Clone)]
struct DagBandGrid {
    bounds: std::sync::Arc<[(usize, usize, usize)]>, // (j_lo, j_hi, offset) per row 0..=nu
    data: Vec<f64>,
}

impl DagBandGrid {
    fn new(
        bounds: std::sync::Arc<[(usize, usize, usize)]>,
        total_cells: usize,
        init: f64,
    ) -> Option<Self> {
        let mut data = Vec::new();
        if data.try_reserve_exact(total_cells).is_err() {
            return None;
        }
        data.resize(total_cells, init);
        Some(Self { bounds, data })
    }

    #[inline]
    fn row_range(&self, i: usize) -> (usize, usize) {
        let (lo, hi, _) = self.bounds[i];
        (lo, hi)
    }

    #[inline]
    fn get(&self, i: usize, j: usize) -> f64 {
        let (lo, hi, off) = self.bounds[i];
        if j < lo || j > hi {
            NEG_INF
        } else {
            self.data[off + (j - lo)]
        }
    }

    #[inline]
    fn set(&mut self, i: usize, j: usize, val: f64) {
        let (lo, hi, off) = self.bounds[i];
        if j >= lo && j <= hi {
            self.data[off + (j - lo)] = val;
        }
    }
}

/// Maximum total banded DP cells allocated across all nodes (~1.28 GiB across 5 `f64` grids).
const MAX_DAG_DP_CELLS: usize = 32_000_000;

type NodeBounds = (Vec<(usize, usize, usize)>, usize);
type NodePlan = (std::sync::Arc<[(usize, usize, usize)]>, usize);

fn build_node_bounds(
    nu: usize,
    s_min: usize,
    s_max: usize,
    rem_min: usize,
    rem_max: usize,
    m: usize,
) -> Option<NodeBounds> {
    let mut bounds = Vec::with_capacity(nu + 1);
    let mut off = 0usize;
    let lo_denom = s_min + rem_max;
    let hi_denom = s_max + rem_min;
    let use_band = m > 128 && lo_denom > 0 && hi_denom > 0;
    let band_w = (m / 8).clamp(64, 512);
    for i in 0..=nu {
        let (j_lo, j_hi) = if use_band {
            let lo_est = super::dp::band_center(s_min + i, m, lo_denom);
            let hi_est = super::dp::band_center(s_max + i, m, hi_denom);
            (lo_est.saturating_sub(band_w), (hi_est + band_w).min(m))
        } else {
            (0, m)
        };
        let len = if j_hi >= j_lo {
            (j_hi - j_lo).checked_add(1)?
        } else {
            0
        };
        bounds.push((j_lo, j_hi, off));
        off = off.checked_add(len)?;
    }
    Some((bounds, off))
}

/// A topologically ordered node in a sequence DAG for partial-order MDL alignment.
#[derive(Debug, Clone)]
pub struct GraphNode {
    /// Segment identifier from GFA (optionally suffixed with orientation).
    pub name: String,
    /// Oriented DNA sequence.
    pub seq: Vec<u8>,
    /// Indices of predecessor nodes in the topological slice.
    pub preds: Vec<usize>,
}

/// Result of aligning a linear query sequence against a sequence DAG.
#[derive(Debug, Clone, PartialEq)]
pub struct GraphAlignment {
    /// Node indices traversed along the optimal MEA path.
    pub path_nodes: Vec<usize>,
    /// Kept base-pair matches `(node_idx, node_pos, query_pos)`.
    pub kept_pairs: Vec<(usize, usize, usize)>,
    /// Number of abstained Horizon Bubbles along the path.
    pub bubbles: usize,
    /// Total Forward partition-function MDL score (bits).
    pub score_bits: f64,
}

impl GraphAlignment {
    #[inline]
    fn abstained(query_len: usize) -> Self {
        Self {
            path_nodes: Vec::new(),
            kept_pairs: Vec::new(),
            bubbles: usize::from(query_len >= 6),
            score_bits: 0.0,
        }
    }
}

/// `(node_pos_opt, query_pos_opt, sub_bits, post_prob)` column record for DAG traceback.
type DagCol = (Option<(usize, usize)>, Option<usize>, f64, f64);

/// Precomputed log-space Pair-HMM transition weights for DAG forward/backward passes.
#[derive(Clone, Copy)]
struct DagHmmLog {
    id_prior: f64,
    ln2: f64,
    go: f64,
    ge: f64,
    ge_bits: f64,
    mm_ln: f64,
    im_ln: f64,
}

impl DagHmmLog {
    fn from_params(params: &HmmParams) -> Self {
        let NormalizedHmmParams {
            id_prior,
            go_bits,
            ge_bits,
            mm_bits,
            im_bits,
            ..
        } = params.normalized();
        let ln2 = 2.0_f64.ln();
        Self {
            id_prior,
            ln2,
            go: go_bits * ln2,
            ge: ge_bits * ln2,
            ge_bits,
            mm_ln: mm_bits * ln2,
            im_ln: im_bits * ln2,
        }
    }
}

fn alloc_dag_grids(template: &[DagBandGrid]) -> Option<Vec<DagBandGrid>> {
    template
        .iter()
        .map(|g| DagBandGrid::new(std::sync::Arc::clone(&g.bounds), g.data.len(), NEG_INF))
        .collect()
}

/// Forward pass over topologically ordered DAG nodes returning `(fm, sub_grids, z_fwd)`.
#[allow(clippy::too_many_arguments, clippy::similar_names)]
fn dag_forward_pass(
    nodes: &[GraphNode],
    seq_y: &[u8],
    unique_preds: &[Vec<usize>],
    succs: &[Vec<usize>],
    node_plans: Vec<NodePlan>,
    pi_nodes: &[Vec<[f64; 4]>],
    pi_y: &[[f64; 4]],
    hmm: DagHmmLog,
) -> Option<(Vec<DagBandGrid>, Vec<DagBandGrid>, f64)> {
    let num_nodes = nodes.len();
    let m = seq_y.len();
    let mut fm: Vec<DagBandGrid> = Vec::with_capacity(num_nodes);
    let mut fix: Vec<DagBandGrid> = Vec::with_capacity(num_nodes);
    let mut fiy: Vec<DagBandGrid> = Vec::with_capacity(num_nodes);
    let mut sub_grids: Vec<DagBandGrid> = Vec::with_capacity(num_nodes);

    for (bounds, cells) in node_plans {
        fm.push(DagBandGrid::new(
            std::sync::Arc::clone(&bounds),
            cells,
            NEG_INF,
        )?);
        fix.push(DagBandGrid::new(
            std::sync::Arc::clone(&bounds),
            cells,
            NEG_INF,
        )?);
        fiy.push(DagBandGrid::new(
            std::sync::Arc::clone(&bounds),
            cells,
            NEG_INF,
        )?);
        sub_grids.push(DagBandGrid::new(bounds, cells, 0.0)?);
    }

    for u in 0..num_nodes {
        let nu = nodes[u].seq.len();
        let (j0_lo, j0_hi) = fm[u].row_range(0);
        if unique_preds[u].is_empty() {
            fm[u].set(0, 0, 0.0);
            for j in (j0_lo.max(1))..=j0_hi {
                let cur = fiy[u].get(0, j);
                let from_left =
                    logsumexp2(fm[u].get(0, j - 1) + hmm.go, fiy[u].get(0, j - 1) + hmm.ge);
                fiy[u].set(0, j, logsumexp2(cur, from_left));
            }
        } else {
            for j in j0_lo..=j0_hi {
                let (mut sum_fm, mut sum_fix, mut sum_fiy) = (NEG_INF, NEG_INF, NEG_INF);
                for &p in &unique_preds[u] {
                    let pend = nodes[p].seq.len();
                    sum_fm = logsumexp2(sum_fm, fm[p].get(pend, j));
                    sum_fix = logsumexp2(sum_fix, fix[p].get(pend, j));
                    sum_fiy = logsumexp2(sum_fiy, fiy[p].get(pend, j));
                }
                fm[u].set(0, j, sum_fm);
                fix[u].set(0, j, sum_fix);
                fiy[u].set(0, j, sum_fiy);
            }
        }

        for i in 1..=nu {
            let (j_lo, j_hi) = fm[u].row_range(i);
            for j in j_lo..=j_hi {
                let v_fix = logsumexp2(fm[u].get(i - 1, j) + hmm.go, fix[u].get(i - 1, j) + hmm.ge);
                fix[u].set(i, j, v_fix);
                if j > 0 {
                    let v_fiy =
                        logsumexp2(fm[u].get(i, j - 1) + hmm.go, fiy[u].get(i, j - 1) + hmm.ge);
                    fiy[u].set(i, j, v_fiy);
                    let sb = joint_pair_bits(
                        nodes[u].seq[i - 1],
                        seq_y[j - 1],
                        pi_nodes[u][i - 1],
                        pi_y[j - 1],
                        hmm.id_prior,
                    );
                    sub_grids[u].set(i, j, sb);
                    let prev_fm = logsumexp3(
                        fm[u].get(i - 1, j - 1) + hmm.mm_ln,
                        fix[u].get(i - 1, j - 1) + hmm.im_ln,
                        fiy[u].get(i - 1, j - 1) + hmm.im_ln,
                    );
                    fm[u].set(i, j, prev_fm + sb * hmm.ln2);
                }
            }
        }
    }

    let mut z_fwd = NEG_INF;
    for u in 0..num_nodes {
        if succs[u].is_empty() {
            let nu = nodes[u].seq.len();
            z_fwd = logsumexp2(
                z_fwd,
                logsumexp3(fm[u].get(nu, m), fix[u].get(nu, m), fiy[u].get(nu, m)),
            );
        }
    }
    Some((fm, sub_grids, z_fwd))
}

/// Backward pass over reversed topological order returning match-state backward grids `bm`.
#[allow(clippy::similar_names)]
fn dag_backward_pass(
    nodes: &[GraphNode],
    m: usize,
    unique_preds: &[Vec<usize>],
    succs: &[Vec<usize>],
    fm: &[DagBandGrid],
    sub_grids: &[DagBandGrid],
    hmm: DagHmmLog,
) -> Option<Vec<DagBandGrid>> {
    let num_nodes = nodes.len();
    let mut bm = alloc_dag_grids(fm)?;
    let mut bix = alloc_dag_grids(fm)?;
    let mut biy = alloc_dag_grids(fm)?;

    for u in (0..num_nodes).rev() {
        let nu = nodes[u].seq.len();
        if succs[u].is_empty() {
            bm[u].set(nu, m, 0.0);
            bix[u].set(nu, m, 0.0);
            biy[u].set(nu, m, 0.0);
        } else {
            let (j_lo, j_hi) = bm[u].row_range(nu);
            for j in j_lo..=j_hi {
                let (mut s_bm, mut s_bix, mut s_biy) = (NEG_INF, NEG_INF, NEG_INF);
                for &s in &succs[u] {
                    s_bm = logsumexp2(s_bm, bm[s].get(0, j));
                    s_bix = logsumexp2(s_bix, bix[s].get(0, j));
                    s_biy = logsumexp2(s_biy, biy[s].get(0, j));
                }
                bm[u].set(nu, j, s_bm);
                bix[u].set(nu, j, s_bix);
                biy[u].set(nu, j, s_biy);
            }
        }

        for i in (0..=nu).rev() {
            let (j_lo, j_hi) = bm[u].row_range(i);
            for j in (j_lo..=j_hi).rev() {
                if i == nu && j == m {
                    continue;
                }
                let m_next = if i < nu && j < m {
                    let sb = sub_grids[u].get(i + 1, j + 1);
                    bm[u].get(i + 1, j + 1) + sb * hmm.ln2
                } else {
                    NEG_INF
                };
                let (ix_open, ix_ext) = if i < nu {
                    let v = bix[u].get(i + 1, j);
                    (v + hmm.go, v + hmm.ge)
                } else {
                    (NEG_INF, NEG_INF)
                };
                let allow_iy = i > 0 || unique_preds[u].is_empty();
                let (iy_open, iy_ext) = if allow_iy && j < m {
                    let v = biy[u].get(i, j + 1);
                    (v + hmm.go, v + hmm.ge)
                } else {
                    (NEG_INF, NEG_INF)
                };
                let cur_bm = bm[u].get(i, j);
                let cur_bix = bix[u].get(i, j);
                let cur_biy = biy[u].get(i, j);
                bm[u].set(
                    i,
                    j,
                    logsumexp2(cur_bm, logsumexp3(m_next + hmm.mm_ln, ix_open, iy_open)),
                );
                bix[u].set(
                    i,
                    j,
                    logsumexp2(cur_bix, logsumexp2(m_next + hmm.im_ln, ix_ext)),
                );
                biy[u].set(
                    i,
                    j,
                    logsumexp2(cur_biy, logsumexp2(m_next + hmm.im_ln, iy_ext)),
                );
            }
        }
    }
    Some(bm)
}

/// Forward-Backward MEA decoding and traceback over the DAG (reusing `fm`/`bm` in place).
#[allow(
    clippy::too_many_arguments,
    clippy::too_many_lines,
    clippy::similar_names,
    clippy::many_single_char_names
)]
fn dag_mea_decode_and_traceback(
    nodes: &[GraphNode],
    m: usize,
    unique_preds: &[Vec<usize>],
    succs: &[Vec<usize>],
    fm: &mut [DagBandGrid],
    bm: &mut [DagBandGrid],
    sub_grids: &[DagBandGrid],
    z_fwd: f64,
    ge_bits: f64,
) -> Option<(Vec<usize>, Vec<DagCol>)> {
    let num_nodes = nodes.len();
    for u in 0..num_nodes {
        let nu = nodes[u].seq.len();
        let (j0_lo, j0_hi) = fm[u].row_range(0);
        if unique_preds[u].is_empty() {
            for j in j0_lo..=j0_hi {
                fm[u].set(0, j, 0.0);
            }
        } else {
            for j in j0_lo..=j0_hi {
                let mut best_p = NEG_INF;
                for &p in &unique_preds[u] {
                    best_p = best_p.max(fm[p].get(nodes[p].seq.len(), j));
                }
                fm[u].set(0, j, best_p);
            }
            for j in (j0_lo.max(1))..=j0_hi {
                let left = fm[u].get(0, j - 1);
                if left > fm[u].get(0, j) {
                    fm[u].set(0, j, left);
                }
            }
        }

        for i in 1..=nu {
            let (j_lo, j_hi) = fm[u].row_range(i);
            for j in j_lo..=j_hi {
                let post_m = if j > 0 {
                    (fm[u].get(i, j) + bm[u].get(i, j) - z_fwd).min(0.0).exp()
                } else {
                    0.0
                };
                if j > 0 {
                    bm[u].set(i, j, post_m);
                }
                let d = if j > 0 {
                    fm[u].get(i - 1, j - 1) + (post_m - 0.25)
                } else {
                    NEG_INF
                };
                let up = fm[u].get(i - 1, j);
                let left = if j > 0 { fm[u].get(i, j - 1) } else { NEG_INF };
                fm[u].set(i, j, d.max(up).max(left));
            }
        }
    }

    let mut best_end_node = 0usize;
    let mut best_mea = NEG_INF;
    for u in 0..num_nodes {
        if succs[u].is_empty() {
            let sc = fm[u].get(nodes[u].seq.len(), m);
            if sc > best_mea {
                best_mea = sc;
                best_end_node = u;
            }
        }
    }
    if best_mea <= NEG_INF * 0.5 {
        return None;
    }

    let mut raw_cols: Vec<DagCol> = Vec::new();
    let mut path_nodes = vec![best_end_node];
    let mut u = best_end_node;
    let mut i = nodes[u].seq.len();
    let mut j = m;

    loop {
        if i == 0 {
            let cur = fm[u].get(0, j);
            if let Some(&p) = unique_preds[u]
                .iter()
                .find(|&&p| (fm[p].get(nodes[p].seq.len(), j) - cur).abs() < 1e-9)
            {
                u = p;
                i = nodes[u].seq.len();
                path_nodes.push(u);
                continue;
            }
            if j == 0 {
                break;
            }
            raw_cols.push((None, Some(j - 1), ge_bits, 0.0));
            j -= 1;
            continue;
        }

        let cur = fm[u].get(i, j);
        if cur <= NEG_INF * 0.5 {
            break;
        }
        let post_p = if j > 0 { bm[u].get(i, j) } else { 0.0 };
        let d = if j > 0 {
            fm[u].get(i - 1, j - 1) + (post_p - 0.25)
        } else {
            NEG_INF
        };
        let up = fm[u].get(i - 1, j);
        if j > 0 && (cur - d).abs() < 1e-9 {
            let sb = sub_grids[u].get(i, j);
            raw_cols.push((Some((u, i - 1)), Some(j - 1), sb, post_p));
            i -= 1;
            j -= 1;
        } else if (cur - up).abs() < 1e-9 {
            raw_cols.push((Some((u, i - 1)), None, ge_bits, 0.0));
            i -= 1;
        } else if j > 0 {
            raw_cols.push((None, Some(j - 1), ge_bits, 0.0));
            j -= 1;
        } else {
            break;
        }
    }

    raw_cols.reverse();
    path_nodes.reverse();
    Some((path_nodes, raw_cols))
}

struct DagPlan {
    unique_preds: Vec<Vec<usize>>,
    succs: Vec<Vec<usize>>,
    node_plans: Vec<NodePlan>,
}

/// Validate topological ordering, compute min/max prefix & suffix lengths, and plan per-node
/// adaptive bands within [`MAX_DAG_DP_CELLS`].
fn plan_dag_topology_and_bands(nodes: &[GraphNode], m: usize) -> Option<DagPlan> {
    let num_nodes = nodes.len();
    let mut unique_preds: Vec<Vec<usize>> = vec![Vec::new(); num_nodes];
    let mut succs: Vec<Vec<usize>> = vec![Vec::new(); num_nodes];
    for (u, node) in nodes.iter().enumerate() {
        for &p in &node.preds {
            if p >= u {
                return None;
            }
            if !unique_preds[u].contains(&p) {
                unique_preds[u].push(p);
                succs[p].push(u);
            }
        }
    }

    let mut start_min = vec![0usize; num_nodes];
    let mut start_max = vec![0usize; num_nodes];
    for u in 0..num_nodes {
        let (mut mn, mut mx, mut has_pred) = (usize::MAX, 0usize, false);
        for &p in &nodes[u].preds {
            has_pred = true;
            mn = mn.min(start_min[p] + nodes[p].seq.len());
            mx = mx.max(start_max[p] + nodes[p].seq.len());
        }
        if has_pred {
            start_min[u] = mn;
            start_max[u] = mx;
        }
    }
    let mut rem_min = vec![0usize; num_nodes];
    let mut rem_max = vec![0usize; num_nodes];
    for u in (0..num_nodes).rev() {
        let nu = nodes[u].seq.len();
        if succs[u].is_empty() {
            rem_min[u] = nu;
            rem_max[u] = nu;
        } else {
            let (mut mn, mut mx) = (usize::MAX, 0usize);
            for &s in &succs[u] {
                mn = mn.min(rem_min[s]);
                mx = mx.max(rem_max[s]);
            }
            rem_min[u] = nu + mn;
            rem_max[u] = nu + mx;
        }
    }

    let mut node_plans: Vec<NodePlan> = Vec::with_capacity(num_nodes);
    let mut total_cells = 0usize;
    for (u, nd) in nodes.iter().enumerate() {
        let (bounds, cells) = build_node_bounds(
            nd.seq.len(),
            start_min[u],
            start_max[u],
            rem_min[u],
            rem_max[u],
            m,
        )?;
        let next_total = total_cells.checked_add(cells)?;
        if next_total > MAX_DAG_DP_CELLS {
            return None;
        }
        total_cells = next_total;
        node_plans.push((bounds.into(), cells));
    }

    Some(DagPlan {
        unique_preds,
        succs,
        node_plans,
    })
}

/// Align `seq_y` against a topologically ordered sequence DAG `nodes` using
/// normalized Pair-HMM MDL + BOCPD DP with Forward-Backward posterior gating.
#[must_use]
pub fn align_seq_to_dag_mdl(
    nodes: &[GraphNode],
    seq_y: &[u8],
    params: &HmmParams,
    min_block_bits: f64,
) -> GraphAlignment {
    let m = seq_y.len();
    if nodes.is_empty() || m == 0 {
        return GraphAlignment::abstained(m);
    }

    let Some(DagPlan {
        unique_preds,
        succs,
        node_plans,
    }) = plan_dag_topology_and_bands(nodes, m)
    else {
        return GraphAlignment::abstained(m);
    };

    let mut bocpd_scratch = BocpdScratch::default();
    let mut gc_buf = Vec::new();
    bocpd_gc_profile_into(seq_y, 1.0 / 120.0, 80, &mut bocpd_scratch, &mut gc_buf);
    let pi_y: Vec<[f64; 4]> = gc_buf.iter().copied().map(base_probs).collect();
    let mut pi_nodes: Vec<Vec<[f64; 4]>> = Vec::with_capacity(nodes.len());
    for nd in nodes {
        bocpd_gc_profile_into(&nd.seq, 1.0 / 120.0, 80, &mut bocpd_scratch, &mut gc_buf);
        pi_nodes.push(gc_buf.iter().copied().map(base_probs).collect());
    }

    let hmm = DagHmmLog::from_params(params);
    let Some((mut fm, sub_grids, z_fwd)) = dag_forward_pass(
        nodes,
        seq_y,
        &unique_preds,
        &succs,
        node_plans,
        &pi_nodes,
        &pi_y,
        hmm,
    ) else {
        return GraphAlignment::abstained(m);
    };
    let score_bits = z_fwd / hmm.ln2;
    if z_fwd <= NEG_INF * 0.5 {
        return GraphAlignment {
            score_bits,
            ..GraphAlignment::abstained(m)
        };
    }

    let Some(mut bm) = dag_backward_pass(nodes, m, &unique_preds, &succs, &fm, &sub_grids, hmm)
    else {
        return GraphAlignment {
            score_bits,
            ..GraphAlignment::abstained(m)
        };
    };

    let Some((path_nodes, raw_cols)) = dag_mea_decode_and_traceback(
        nodes,
        m,
        &unique_preds,
        &succs,
        &mut fm,
        &mut bm,
        &sub_grids,
        z_fwd,
        hmm.ge_bits,
    ) else {
        return GraphAlignment {
            score_bits,
            ..GraphAlignment::abstained(m)
        };
    };

    let mut abstain = Vec::new();
    let dip_floor_bits = super::dp::dip_floor_bits_for_identity(params.identity_prior);
    let (raw_kept, bubbles) = super::dp::filter_mea_pairs_and_count_bubbles(
        &raw_cols,
        &mut abstain,
        MIN_POST_PROB,
        min_block_bits,
        dip_floor_bits,
    );
    let kept_pairs = raw_kept
        .into_iter()
        .map(|((nid, np), yp)| (nid, np, yp))
        .collect();

    GraphAlignment {
        path_nodes,
        kept_pairs,
        bubbles,
        score_bits,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dag_mdl_aligns_through_correct_bubble_branch() {
        let nodes = vec![
            GraphNode {
                name: "n0".into(),
                seq: b"ACGTACGTACGTACGTACGT".to_vec(),
                preds: vec![],
            },
            GraphNode {
                name: "n1".into(),
                seq: b"GGGGGGGGGGGGGGGGGGGG".to_vec(),
                preds: vec![0],
            },
            GraphNode {
                name: "n2".into(),
                seq: b"ATATATATATATATATATAT".to_vec(),
                preds: vec![0],
            },
            GraphNode {
                name: "n3".into(),
                seq: b"TGCATGCATGCATGCATGCA".to_vec(),
                preds: vec![1, 2],
            },
        ];
        let query = b"ACGTACGTACGTACGTACGTATATATATATATATATATATTGCATGCATGCATGCATGCA";
        let aln = align_seq_to_dag_mdl(&nodes, query, &HmmParams::default(), 10.0);
        assert_eq!(aln.path_nodes, vec![0, 2, 3]);
        assert_eq!(aln.kept_pairs.len(), 60);
        assert_eq!(aln.bubbles, 0);
        assert!(aln.score_bits > 60.0);
    }

    #[test]
    fn dag_rejects_empty_and_nontopological_preds() {
        let params = HmmParams::default();
        let empty = align_seq_to_dag_mdl(&[], b"ACGT", &params, 10.0);
        assert_eq!(empty.kept_pairs, [] as [(usize, usize, usize); 0]);

        let nodes = vec![GraphNode {
            name: "n0".into(),
            seq: b"ACGTACGTACGT".to_vec(),
            preds: vec![0],
        }];
        let bad_topo = align_seq_to_dag_mdl(&nodes, b"ACGTACGTACGT", &params, 10.0);
        assert_eq!(bad_topo.kept_pairs, [] as [(usize, usize, usize); 0]);
        assert_eq!(bad_topo.bubbles, 1);
    }

    #[test]
    fn dag_mdl_banded_aligns_shorter_branch_when_m_gt_128() {
        let n0 = b"ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT".to_vec();
        let long_branch = vec![b'G'; 1000];
        let short_branch = b"ATATATATATATATATATATATATATATATATATATATATATATATATATAT".to_vec();
        let n3 = b"TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA".to_vec();
        let mut query = n0.clone();
        query.extend_from_slice(&short_branch);
        query.extend_from_slice(&n3);
        let nodes = vec![
            GraphNode {
                name: "n0".into(),
                seq: n0,
                preds: vec![],
            },
            GraphNode {
                name: "long".into(),
                seq: long_branch,
                preds: vec![0],
            },
            GraphNode {
                name: "short".into(),
                seq: short_branch,
                preds: vec![0],
            },
            GraphNode {
                name: "n3".into(),
                seq: n3,
                preds: vec![1, 2],
            },
        ];
        let aln = align_seq_to_dag_mdl(&nodes, &query, &HmmParams::default(), 10.0);
        assert_eq!(aln.path_nodes, vec![0, 2, 3]);
        assert_eq!(aln.kept_pairs.len(), query.len());
    }

    #[test]
    fn dag_mdl_rejects_graph_exceeding_max_dag_dp_cells() {
        // A single 40,000-bp node against a 40,000-bp query has half_width=512 (width ~1025),
        // requiring ~41M cells > MAX_DAG_DP_CELLS (32M); must abstain immediately without DP.
        let seq = vec![b'A'; 40_000];
        let nodes = vec![GraphNode {
            name: "big".into(),
            seq: seq.clone(),
            preds: vec![],
        }];
        let aln = align_seq_to_dag_mdl(&nodes, &seq, &HmmParams::default(), 10.0);
        assert_eq!(aln.path_nodes, [] as [usize; 0]);
        assert_eq!(aln.kept_pairs, [] as [(usize, usize, usize); 0]);
        assert_eq!(aln.bubbles, 1);
    }
}
