//! Local mesh operators for 3D metric adaptation: edge split, collapse of interior/surface/crease vertices, 3-2 and 2-3 flips, interior and
//! boundary/interface edge removal, curved/interface/sheet 2-2 surface flips, and length-equalising smoothing (the 3D counterparts of `ops`).
//!
//! Operators use an incrementally maintained local incidence structure ([`LocalTopo3`], `F1.4`), order candidates deterministically
//! (`f64::total_cmp`, ties by sorted vertex IDs), and apply edits atomically with scale-invariant volume thresholds and NaN-safe quality
//! hysteresis. Cooperative cancellation (`crate::progress::check`) is polled cleanly inside sweep loops without panicking.

use super::field::MetricField;
use super::geom3::Geometry3;
use super::metric::{edge_length, Sym};
use super::topo::{ekey, Edge, FxMap, Sig};
use super::topo3::{fkey, tet_faces, tet_volume, VClass3, Work3};
use crate::mesh::quality::simplex_quality;
use crate::meshing::mis::{
    morton3_63, par_map, par_map_chunks, par_sort_by_unique_key, prefix_sum_offsets, world_bounds,
    MortonMisWorkspace,
};

/// Quality improvement hysteresis guarding reversible local flips and edge removals against floating-point ping-pong and `NaN`s.
const Q_HYST: f64 = 1e-12;

/// Thresholds of the operators.
#[derive(Clone, Debug)]
pub struct AdaptOptions3 {
    /// Edges longer than this (in the metric) are split. Default `sqrt 2`.
    pub lmax: f64,
    /// Edges shorter than this (in the metric) are collapsed. Default `1 / sqrt 2`.
    pub lmin: f64,
    pub max_iter: usize,
    pub smooth_sweeps: usize,
    pub smooth_relax: f64,
    /// A collapse may not create a tetrahedron below `min(collapse_qmin, quality it replaces)`.
    pub collapse_qmin: f64,
    /// A split may not create a tetrahedron below this quality.
    pub split_qmin: f64,
    /// During the first `sample_iters` iterations edges are also measured through the field value at their midpoint.
    pub sample_iters: usize,
    /// Runaway guard: stop when an iteration ends with more tetrahedra than this (a split cascade is stopped at twenty times it).
    pub max_cells: Option<usize>,
    /// Stop when an iteration's splits plus collapses are below this fraction of the tetrahedra.
    pub converge_frac: f64,
    /// Also try edge removal and surface flips after the 3-2 / 2-3 flips.
    pub edge_removal: bool,
    /// The collapse and flip sweeps of an iteration repeat until one changes at most this fraction of the tetrahedra (`0`: until one changes
    /// nothing).
    pub sweep_frac: f64,
    /// Optional explicit maximum Hausdorff chord deviation bound for curved-surface edge collapses (`T3`); when `None`, defaults to a
    /// metric-proportional bound (`min(0.12 * l_euc, 0.15 * h_target)`).
    pub max_chord_dev: Option<f64>,
}

impl Default for AdaptOptions3 {
    fn default() -> Self {
        AdaptOptions3 {
            lmax: std::f64::consts::SQRT_2,
            lmin: std::f64::consts::FRAC_1_SQRT_2,
            max_iter: 30,
            smooth_sweeps: 3,
            smooth_relax: 0.7,
            collapse_qmin: 0.1,
            split_qmin: 1e-3,
            sample_iters: 2,
            max_cells: None,
            converge_frac: 0.005,
            edge_removal: true,
            sweep_frac: 0.0,
            max_chord_dev: None,
        }
    }
}

/// Global snapshot of alive tetrahedron incidence (preserved for backward compatibility; sweeps use [`LocalTopo3`]).
pub struct Snap3 {
    pub edge_tets: FxMap<Edge, Vec<u32>>,
    pub vert_tets: Vec<Vec<u32>>,
}

pub fn snapshot(w: &Work3) -> Snap3 {
    let mut edge_tets: FxMap<Edge, Vec<u32>> = FxMap::default();
    let mut vert_tets = vec![vec![]; w.pts.len()];
    for (t, tt) in w.tets.iter().enumerate() {
        if !w.talive[t] {
            continue;
        }
        for i in 0..4 {
            vert_tets[tt[i] as usize].push(t as u32);
            for j in i + 1..4 {
                edge_tets
                    .entry(ekey(tt[i], tt[j]))
                    .or_default()
                    .push(t as u32);
            }
        }
    }
    Snap3 {
        edge_tets,
        vert_tets,
    }
}

/// Incrementally maintained local incidence of alive tetrahedra and crease edges on [`Work3`] (`F1.4` / `T4`).
///
/// Every per-vertex star (`vert_tets[v]`), per-edge ring (`edge_tets[e]`), and per-vertex crease-edge list (`vert_curves[v]`)
/// is maintained in strictly sorted ascending order with zero dead entries, matching a fresh [`snapshot`] deterministically.
#[derive(Clone, Debug, Default)]
pub struct LocalTopo3 {
    pub edge_tets: FxMap<Edge, Vec<u32>>,
    pub vert_tets: Vec<Vec<u32>>,
    pub vert_curves: Vec<Vec<Edge>>,
    n_pts: usize,
    n_tets: usize,
    n_curves: usize,
}

impl LocalTopo3 {
    /// Builds the local incidence from `w` in deterministic ascending cell/edge order.
    pub fn from_work(w: &Work3) -> Self {
        let mut edge_tets: FxMap<Edge, Vec<u32>> = FxMap::default();
        let mut vert_tets = vec![Vec::new(); w.pts.len()];
        for (t, tt) in w.tets.iter().enumerate() {
            if !w.talive[t] {
                continue;
            }
            let tid = t as u32;
            for i in 0..4 {
                vert_tets[tt[i] as usize].push(tid);
                for j in (i + 1)..4 {
                    edge_tets.entry(ekey(tt[i], tt[j])).or_default().push(tid);
                }
            }
        }
        let mut vert_curves = vec![Vec::new(); w.pts.len()];
        for &e in w.curve_of.keys() {
            if (e[0] as usize) < vert_curves.len() {
                vert_curves[e[0] as usize].push(e);
            }
            if (e[1] as usize) < vert_curves.len() {
                vert_curves[e[1] as usize].push(e);
            }
        }
        for vc in &mut vert_curves {
            if vc.len() > 1 {
                vc.sort_unstable();
                vc.dedup();
            }
        }
        LocalTopo3 {
            edge_tets,
            vert_tets,
            vert_curves,
            n_pts: w.pts.len(),
            n_tets: w.tets.len(),
            n_curves: w.curve_of.len(),
        }
    }

    #[inline]
    pub(crate) fn matches(&self, w: &Work3) -> bool {
        self.n_pts == w.pts.len()
            && self.n_tets == w.tets.len()
            && self.n_curves == w.curve_of.len()
    }

    #[inline]
    fn ensure_synced(&mut self, w: &Work3) {
        if !self.matches(w) {
            *self = Self::from_work(w);
        }
    }

    #[inline]
    fn ensure_vertices(&mut self, n_pts: usize) {
        if n_pts > self.vert_tets.len() {
            self.vert_tets.resize_with(n_pts, Vec::new);
            self.vert_curves.resize_with(n_pts, Vec::new);
        }
        self.n_pts = n_pts;
    }

    /// Removes alive tetrahedron `t` (with vertices `tt`) from `vert_tets` and `edge_tets`.
    #[inline]
    pub fn remove_tet(&mut self, t: u32, tt: [u32; 4]) {
        for i in 0..4 {
            let vt = &mut self.vert_tets[tt[i] as usize];
            if let Ok(pos) = vt.binary_search(&t) {
                vt.remove(pos);
            }
            for j in (i + 1)..4 {
                let ek = ekey(tt[i], tt[j]);
                let drop_key = if let Some(et) = self.edge_tets.get_mut(&ek) {
                    if let Ok(pos) = et.binary_search(&t) {
                        et.remove(pos);
                    }
                    et.is_empty()
                } else {
                    false
                };
                if drop_key {
                    self.edge_tets.remove(&ek);
                }
            }
        }
    }

    /// Inserts alive tetrahedron `t` (with vertices `tt`) into `vert_tets` and `edge_tets`, preserving sorted order.
    #[inline]
    pub fn insert_tet(&mut self, t: u32, tt: [u32; 4]) {
        self.ensure_vertices((tt[0].max(tt[1]).max(tt[2]).max(tt[3]) as usize + 1).max(self.n_pts));
        for i in 0..4 {
            let vt = &mut self.vert_tets[tt[i] as usize];
            if let Err(pos) = vt.binary_search(&t) {
                vt.insert(pos, t);
            }
            for j in (i + 1)..4 {
                let et = self.edge_tets.entry(ekey(tt[i], tt[j])).or_default();
                if let Err(pos) = et.binary_search(&t) {
                    et.insert(pos, t);
                }
            }
        }
        self.n_tets = self.n_tets.max(t as usize + 1);
    }

    #[inline]
    pub fn remove_curve_edge(&mut self, e: Edge) {
        for u in e {
            if let Some(vc) = self.vert_curves.get_mut(u as usize) {
                if let Ok(pos) = vc.binary_search(&e) {
                    vc.remove(pos);
                }
            }
        }
        self.n_curves = self.n_curves.saturating_sub(1);
    }

    #[inline]
    pub fn insert_curve_edge(&mut self, e: Edge) {
        self.ensure_vertices((e[0].max(e[1]) as usize + 1).max(self.n_pts));
        for u in e {
            let vc = &mut self.vert_curves[u as usize];
            if let Err(pos) = vc.binary_search(&e) {
                vc.insert(pos, e);
            }
        }
        self.n_curves += 1;
    }

    /// Updates tet IDs in place after [`Work3::compact_tets`]. Because dead tets were already removed on death and
    /// compaction is strictly order-preserving (`t0 < t1 => remap[t0] < remap[t1]`), all star lists stay sorted without re-sorting.
    pub(crate) fn remap_compacted(&mut self, remap: &[u32], new_n_tets: usize) {
        for vt in &mut self.vert_tets {
            for t in vt.iter_mut() {
                *t = remap[*t as usize];
            }
        }
        for et in self.edge_tets.values_mut() {
            for t in et.iter_mut() {
                *t = remap[*t as usize];
            }
        }
        self.n_tets = new_n_tets;
    }

    /// Returns all active edges in deterministic sorted order.
    pub fn all_edges(&self) -> Vec<Edge> {
        let mut e: Vec<Edge> = self.edge_tets.keys().copied().collect();
        e.sort_unstable();
        e
    }

    /// True if face `f` (`fkey(a, b, c)`) belongs to any alive tetrahedron ( optionally excluding `skip`).
    #[inline]
    fn has_face_excluding(&self, w: &Work3, f: [u32; 3], skip: &[u32]) -> bool {
        let Some(ts) = self.edge_tets.get(&ekey(f[0], f[1])) else {
            return false;
        };
        ts.iter().any(|&t| {
            !skip.contains(&t) && w.talive[t as usize] && w.tets[t as usize].contains(&f[2])
        })
    }

    /// Verifies exact parity between this incremental [`LocalTopo3`] and a fresh global [`LocalTopo3::from_work`] rebuild.
    pub fn check_against_work(&self, w: &Work3) -> Result<(), String> {
        let fresh = Self::from_work(w);
        if self.vert_tets != fresh.vert_tets {
            return Err("LocalTopo3::vert_tets out of sync with Work3".into());
        }
        if self.vert_curves != fresh.vert_curves {
            return Err("LocalTopo3::vert_curves out of sync with Work3".into());
        }
        if self.edge_tets.len() != fresh.edge_tets.len() {
            return Err(format!(
                "LocalTopo3::edge_tets count {} != fresh {}",
                self.edge_tets.len(),
                fresh.edge_tets.len()
            ));
        }
        for (e, ts) in &fresh.edge_tets {
            if self.edge_tets.get(e) != Some(ts) {
                return Err(format!("LocalTopo3::edge_tets mismatch on edge {e:?}"));
            }
        }
        Ok(())
    }
}

fn with_work_topo<R>(w: &mut Work3, f: impl FnOnce(&mut Work3, &mut LocalTopo3) -> R) -> R {
    let mut topo = w
        .topo_cache
        .take()
        .filter(|tp| tp.matches(w))
        .unwrap_or_else(|| LocalTopo3::from_work(w));
    let out = f(w, &mut topo);
    topo.n_pts = w.pts.len();
    topo.n_tets = w.tets.len();
    topo.n_curves = w.curve_of.len();
    w.topo_cache = Some(topo);
    out
}

/// Compacts dead tetrahedra on `w` while updating an externally held [`LocalTopo3`] in place.
pub fn compact_tets_with_topo(w: &mut Work3, topo: &mut LocalTopo3) {
    topo.ensure_synced(w);
    if w.talive.iter().all(|&a| a) {
        return;
    }
    let mut remap = vec![u32::MAX; w.tets.len()];
    let mut k = 0;
    for t in 0..w.tets.len() {
        if w.talive[t] {
            remap[t] = k as u32;
            w.tets[k] = w.tets[t];
            w.tlabel[k] = w.tlabel[t];
            k += 1;
        }
    }
    w.tets.truncate(k);
    w.tlabel.truncate(k);
    w.talive.clear();
    w.talive.resize(k, true);
    topo.remap_compacted(&remap, k);
    w.topo_cache = None;
}

#[inline]
fn cancelled() -> bool {
    crate::progress::is_cancelled()
}

#[inline]
fn qmin2(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        f64::NAN
    } else {
        a.min(b)
    }
}

fn qmin_iter(it: impl Iterator<Item = f64>) -> f64 {
    let mut m = f64::INFINITY;
    for q in it {
        m = qmin2(m, q);
    }
    m
}

#[inline]
fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

#[inline]
fn dist3(a: [f64; 3], b: [f64; 3]) -> f64 {
    norm3(sub3(a, b))
}

#[inline]
fn mid3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        0.5 * (a[0] + b[0]),
        0.5 * (a[1] + b[1]),
        0.5 * (a[2] + b[2]),
    ]
}

fn max_edge_len_of_verts(pts: &[[f64; 3]], vs: &[u32]) -> f64 {
    let mut mx = 0.0_f64;
    for (i, &vi) in vs.iter().enumerate() {
        let pi = pts[vi as usize];
        for &vj in &vs[(i + 1)..] {
            mx = mx.max(dist3(pi, pts[vj as usize]));
        }
    }
    mx
}

/// Metric length of the edge `(a, b)`.
pub fn elen(w: &Work3, a: u32, b: u32) -> f64 {
    let (pa, pb) = (w.pts[a as usize], w.pts[b as usize]);
    edge_length(
        &w.met[a as usize],
        &w.met[b as usize],
        &[pb[0] - pa[0], pb[1] - pa[1], pb[2] - pa[2]],
    )
}

/// Quantized positive edge-length key (~2.3e-10 relative resolution) so 1-ULP `libm`
/// differences across platforms do not scramble symmetric tie-break ordering.
#[inline]
fn quantized_len_bits(l: f64) -> u64 {
    const MASK: u64 = !((1u64 << 20) - 1);
    l.max(0.0).to_bits().saturating_add(1u64 << 19) & MASK
}

/// Mean-ratio quality in the metric of the tetrahedron `t` with the points and metrics of `w`.
pub fn tet_q(w: &Work3, t: &[u32; 4]) -> f64 {
    let p: [[f64; 3]; 4] = std::array::from_fn(|i| w.pts[t[i] as usize]);
    let m: [Sym<3>; 4] = std::array::from_fn(|i| w.met[t[i] as usize]);
    simplex_quality::<3>(&p, Some(&m))
}

/// All edges of the alive tetrahedra, sorted.
pub fn all_edges_of(w: &Work3) -> Vec<Edge> {
    if let Some(tp) = w.topo_cache.as_ref().filter(|tp| tp.matches(w)) {
        return tp.all_edges();
    }
    let snap = snapshot(w);
    let mut e: Vec<Edge> = snap.edge_tets.keys().copied().collect();
    e.sort_unstable();
    e
}

fn replace(t: &[u32; 4], from: u32, to: u32) -> [u32; 4] {
    std::array::from_fn(|i| if t[i] == from { to } else { t[i] })
}

fn locked(lock: &[bool], ts: &[u32]) -> bool {
    ts.iter()
        .any(|&t| lock.get(t as usize).copied().unwrap_or(true))
}

/// The surface patch an edge lies on, if one of the faces on it is a surface face.
fn patch_of_edge(w: &Work3, topo: &LocalTopo3, e: &Edge) -> Option<u32> {
    let ts = topo.edge_tets.get(e)?;
    let mut best: Option<([u32; 3], u32)> = None;
    for &t in ts {
        for (f, _) in tet_faces(&w.tets[t as usize]) {
            if f.contains(&e[0]) && f.contains(&e[1]) {
                if let Some(&p) = w.patch_of.get(&f) {
                    if best.is_none_or(|b| f < b.0) {
                        best = Some((f, p));
                    }
                }
            }
        }
    }
    best.map(|x| x.1)
}

/// Number of edges on a frozen curve or patch that are longer than `lmax`.
pub fn unresolved_frozen(w: &Work3, lmax: f64) -> usize {
    let local;
    let topo = if let Some(tp) = w.topo_cache.as_ref().filter(|tp| tp.matches(w)) {
        tp
    } else {
        local = LocalTopo3::from_work(w);
        &local
    };
    let edges = topo.all_edges();
    par_map_chunks(&edges, 256, 256, |_, chunk| {
        chunk
            .iter()
            .filter(|e| edge_frozen(w, topo, e) && elen(w, e[0], e[1]) > lmax)
            .count()
    })
    .into_iter()
    .sum()
}

fn edge_frozen(w: &Work3, topo: &LocalTopo3, e: &Edge) -> bool {
    if let Some(&c) = w.curve_of.get(e) {
        return w.curves[c as usize].frozen;
    }
    patch_of_edge(w, topo, e).is_some_and(|p| w.patches[p as usize].frozen)
}

/// Split every edge longer than `opt.lmax`. Returns the number of splits.
pub fn split_pass(
    w: &mut Work3,
    field: &dyn MetricField<3>,
    geom: &dyn Geometry3,
    opt: &AdaptOptions3,
    sample_mid: bool,
) -> usize {
    with_work_topo(w, |w, topo| {
        split_pass_with_topo(w, topo, field, geom, opt, sample_mid)
    })
}

/// Incremental [`LocalTopo3`] variant of [`split_pass`].
pub fn split_pass_with_topo(
    w: &mut Work3,
    topo: &mut LocalTopo3,
    field: &dyn MetricField<3>,
    geom: &dyn Geometry3,
    opt: &AdaptOptions3,
    sample_mid: bool,
) -> usize {
    if cancelled() {
        return 0;
    }
    topo.ensure_synced(w);
    let edges = topo.all_edges();
    if edges.is_empty() {
        return 0;
    }
    let (lo, inv_span) = world_bounds(&w.pts);

    struct SplitPlan {
        l_neg_bits: u64,
        morton: u64,
        e: Edge,
        m: [f64; 3],
        met_m: Sym<3>,
        curve: Option<u32>,
        patch: Option<u32>,
        ts: Vec<u32>,
        sf: Vec<[u32; 3]>,
    }

    let raw_plans: Vec<Option<SplitPlan>> = par_map(&edges, 64, |&e| {
        let mut l = elen(w, e[0], e[1]);
        if sample_mid && l > 0.3 && l <= opt.lmax {
            let (pa, pb) = (w.pts[e[0] as usize], w.pts[e[1] as usize]);
            let m = mid3(pa, pb);
            let mm = field.at(&m);
            let h = [
                0.5 * (pb[0] - pa[0]),
                0.5 * (pb[1] - pa[1]),
                0.5 * (pb[2] - pa[2]),
            ];
            l = edge_length(&w.met[e[0] as usize], &mm, &h)
                + edge_length(&mm, &w.met[e[1] as usize], &h);
        }
        if !(l > opt.lmax) || edge_frozen(w, topo, &e) {
            return None;
        }
        let ts_ref = topo.edge_tets.get(&e)?;
        if ts_ref.is_empty() {
            return None;
        }
        let [a, b] = e;
        let curve = w.curve_of.get(&e).copied();
        let patch = if curve.is_none() {
            patch_of_edge(w, topo, &e)
        } else {
            None
        };
        let (pa, pb) = (w.pts[a as usize], w.pts[b as usize]);
        let mut m = mid3(pa, pb);
        if let Some(c) = curve {
            m = geom.project_crease(m, c);
        } else if let Some(p) = patch {
            m = geom.project_surface(m, p);
        }
        let met_m = field.at(&m);
        let mid = u32::MAX;
        for &t in ts_ref {
            let tt = w.tets[t as usize];
            let old = tet_volume(&w.pts, &tt);
            for from in [b, a] {
                let child = replace(&tt, from, mid);
                let p: [[f64; 3]; 4] = std::array::from_fn(|i| {
                    if child[i] == mid {
                        m
                    } else {
                        w.pts[child[i] as usize]
                    }
                });
                let vol = crate::adapt::work::simplex_signed_measure::<3>(&p);
                let mm: [Sym<3>; 4] = std::array::from_fn(|i| {
                    if child[i] == mid {
                        met_m
                    } else {
                        w.met[child[i] as usize]
                    }
                });
                let q = simplex_quality::<3>(&p, Some(&mm));
                if !(vol > 1e-6 * old && q >= opt.split_qmin) {
                    return None;
                }
            }
        }
        let mut sf: Vec<[u32; 3]> = Vec::new();
        for &t in ts_ref {
            for (f, _) in tet_faces(&w.tets[t as usize]) {
                if f.contains(&a)
                    && f.contains(&b)
                    && w.patch_of.contains_key(&f)
                    && !sf.contains(&f)
                {
                    sf.push(f);
                }
            }
        }
        Some(SplitPlan {
            l_neg_bits: !quantized_len_bits(l),
            morton: morton3_63(m, lo, inv_span),
            e,
            m,
            met_m,
            curve,
            patch,
            ts: ts_ref.clone(),
            sf,
        })
    });

    let mut plans: Vec<SplitPlan> = raw_plans.into_iter().flatten().collect();
    if plans.is_empty() {
        return 0;
    }
    par_sort_by_unique_key(&mut plans, 128, |p| (p.l_neg_bits, p.morton, p.e));

    let mut lock = vec![false; w.tets.len()];
    let mut remaining: Vec<usize> = (0..plans.len()).collect();
    let mut mis_ws = MortonMisWorkspace::new();
    let mut n = 0usize;

    while !remaining.is_empty() {
        if cancelled() {
            break;
        }
        remaining.retain(|&i| !locked(&lock, &plans[i].ts));
        if remaining.is_empty() {
            break;
        }
        let (sel_idx, def_idx) =
            mis_ws.extract_independent_ordered(&remaining, w.tets.len(), |i| &plans[i].ts);
        if sel_idx.is_empty() {
            break;
        }

        let counts: Vec<usize> = sel_idx.iter().map(|&i| plans[i].ts.len()).collect();
        let (offsets, total_new_tets) = prefix_sum_offsets(&counts);
        let base_v = w.pts.len() as u32;
        let base_t = w.tets.len() as u32;
        w.pts.reserve(sel_idx.len());
        w.met.reserve(sel_idx.len());
        w.vclass.reserve(sel_idx.len());
        w.tets.reserve(total_new_tets);
        w.tlabel.reserve(total_new_tets);
        w.talive.reserve(total_new_tets);
        lock.reserve(total_new_tets);
        topo.ensure_vertices(w.pts.len() + sel_idx.len());

        for (local_i, &pi) in sel_idx.iter().enumerate() {
            let pl = &plans[pi];
            let [a, b] = pl.e;
            let mid = base_v + local_i as u32;
            w.pts.push(pl.m);
            w.met.push(pl.met_m);
            w.vclass.push(match (pl.curve, pl.patch) {
                (Some(c), _) => VClass3::Crease(c),
                (None, Some(p)) => VClass3::Surface(p),
                _ => VClass3::Interior,
            });
            let first_t = base_t + offsets[local_i] as u32;
            for (k, &t) in pl.ts.iter().enumerate() {
                let tt = w.tets[t as usize];
                let label = w.tlabel[t as usize];
                let child0 = replace(&tt, b, mid);
                let child1 = replace(&tt, a, mid);
                topo.remove_tet(t, tt);
                w.tets[t as usize] = child0;
                topo.insert_tet(t, child0);
                let t_new = first_t + k as u32;
                debug_assert_eq!(t_new as usize, w.tets.len());
                w.tets.push(child1);
                w.tlabel.push(label);
                w.talive.push(true);
                lock[t as usize] = true;
                lock.push(true);
                topo.insert_tet(t_new, child1);
            }
            for &f in &pl.sf {
                let c = *f.iter().find(|&&x| x != a && x != b).unwrap();
                let p = w.patch_of.remove(&f).unwrap();
                w.patch_of.insert(fkey(a, mid, c), p);
                w.patch_of.insert(fkey(mid, b, c), p);
            }
            if let Some(c) = w.curve_of.remove(&pl.e) {
                topo.remove_curve_edge(pl.e);
                let (e0, e1) = (ekey(a, mid), ekey(mid, b));
                w.curve_of.insert(e0, c);
                w.curve_of.insert(e1, c);
                topo.insert_curve_edge(e0);
                topo.insert_curve_edge(e1);
            }
        }
        topo.n_tets = w.tets.len();
        topo.n_curves = w.curve_of.len();
        n += sel_idx.len();
        remaining = def_idx;
    }
    n
}

fn neighbours(w: &Work3, topo: &LocalTopo3, v: u32) -> Vec<u32> {
    let mut n: Vec<u32> = Vec::new();
    for &t in &topo.vert_tets[v as usize] {
        n.extend(w.tets[t as usize].iter().copied().filter(|&x| x != v));
    }
    n.sort_unstable();
    n.dedup();
    n
}

/// Vertices joined to `v` by an edge of a surface face.
fn surface_nbrs(w: &Work3, topo: &LocalTopo3, v: u32) -> Vec<u32> {
    let mut n: Vec<u32> = Vec::new();
    for &t in &topo.vert_tets[v as usize] {
        for (f, _) in tet_faces(&w.tets[t as usize]) {
            if f.contains(&v) && w.patch_of.contains_key(&f) {
                n.extend(f.iter().copied().filter(|&x| x != v));
            }
        }
    }
    n.sort_unstable();
    n.dedup();
    n
}

/// The surface faces on the edge `e`, as `(face, patch)` sorted deterministically by `face`.
fn surface_faces_on(w: &Work3, topo: &LocalTopo3, e: &Edge) -> Vec<([u32; 3], u32)> {
    let mut out: Vec<([u32; 3], u32)> = Vec::new();
    let Some(ts) = topo.edge_tets.get(e) else {
        return out;
    };
    for &t in ts {
        for (f, _) in tet_faces(&w.tets[t as usize]) {
            if f.contains(&e[0]) && f.contains(&e[1]) {
                if let Some(&p) = w.patch_of.get(&f) {
                    if !out.iter().any(|x| x.0 == f) {
                        out.push((f, p));
                    }
                }
            }
        }
    }
    out.sort_unstable_by_key(|x| x.0);
    out
}

/// Unit normal of the face `f` of tetrahedron `t` pointing out of `t`.
fn outward_normal(pts: &[[f64; 3]], t: &[u32; 4], f: &[u32; 3]) -> [f64; 3] {
    let opp = *t.iter().find(|x| !f.contains(x)).unwrap();
    let (a, b, c) = (pts[f[0] as usize], pts[f[1] as usize], pts[f[2] as usize]);
    let mut n = cross3(sub3(b, a), sub3(c, a));
    let l = norm3(n).max(1e-300);
    let d = sub3(pts[opp as usize], a);
    if dot3(n, d) > 0.0 {
        n = [-n[0], -n[1], -n[2]];
    }
    [n[0] / l, n[1] / l, n[2] / l]
}

fn has_sheet_patches(w: &Work3) -> bool {
    w.patches.iter().any(|p| matches!(p.sig, Sig::Sheet(_)))
}

/// Minimum pairwise normal dot product among pre-collapse surface faces of `patch_id` incident to `a` (detects local patch curvature when
/// analytic `Geometry3` queries are `None`).
fn local_patch_min_dot(w: &Work3, topo: &LocalTopo3, a: u32, patch_id: u32) -> f64 {
    let mut norms: Vec<[f64; 3]> = Vec::new();
    let mut seen: Vec<[u32; 3]> = Vec::new();
    for &t in &topo.vert_tets[a as usize] {
        let tt = w.tets[t as usize];
        for (f, _) in tet_faces(&tt) {
            if f.contains(&a) && w.patch_of.get(&f) == Some(&patch_id) && !seen.contains(&f) {
                seen.push(f);
                let mut n = outward_normal(&w.pts, &tt, &f);
                if let Some(n0) = norms.first() {
                    // For two-sided sheets/interfaces visited from opposite tets, align hemisphere with first face.
                    if dot3(*n0, n) < 0.0
                        && matches!(
                            w.patches[patch_id as usize].sig,
                            Sig::Iface(_, _) | Sig::Sheet(_)
                        )
                    {
                        n = [-n[0], -n[1], -n[2]];
                    }
                }
                norms.push(n);
            }
        }
    }
    let mut min_d = 1.0_f64;
    for (i, &ni) in norms.iter().enumerate() {
        for &nj in &norms[(i + 1)..] {
            min_d = min_d.min(dot3(ni, nj));
        }
    }
    min_d
}

/// Can vertex `a` be merged into `b`? An interior vertex moves onto anything; a surface vertex only along an edge of its own patch;
/// a crease vertex only along its own curve; a corner never. Returns the worst new quality if valid.
fn collapse_eval(
    w: &Work3,
    topo: &LocalTopo3,
    a: u32,
    b: u32,
    geom: Option<&dyn Geometry3>,
    opt: &AdaptOptions3,
    has_sheets: bool,
) -> Option<f64> {
    let e = ekey(a, b);
    let edge_ts = topo.edge_tets.get(&e)?;
    if edge_ts.is_empty() {
        return None;
    }
    match w.vclass[a as usize] {
        VClass3::Corner => return None,
        VClass3::Surface(p) => {
            if w.patches[p as usize].frozen
                || !surface_faces_on(w, topo, &e).iter().any(|x| x.1 == p)
            {
                return None;
            }
        }
        VClass3::Crease(c) => {
            if w.curves[c as usize].frozen || w.curve_of.get(&e) != Some(&c) {
                return None;
            }
            match w.vclass[b as usize] {
                VClass3::Crease(cb) if cb == c => {}
                VClass3::Corner => {}
                _ => return None,
            }
        }
        VClass3::Interior => {}
    }
    if w.vclass[a as usize] != VClass3::Interior {
        // Surface link condition: common surface neighbours of a and b equal the apexes of surface faces on edge (a, b).
        let (sa, sb) = (surface_nbrs(w, topo, a), surface_nbrs(w, topo, b));
        let common: Vec<u32> = sa
            .iter()
            .copied()
            .filter(|x| sb.binary_search(x).is_ok())
            .collect();
        let mut opp: Vec<u32> = surface_faces_on(w, topo, &e)
            .iter()
            .map(|(f, _)| *f.iter().find(|&&x| x != a && x != b).unwrap())
            .collect();
        opp.sort_unstable();
        if has_sheets {
            opp.dedup();
        }
        if common != opp {
            return None;
        }
        // O(1) vertex-incident crease lookup (`Phase 0.3`): prevent collapsing a 3-edge crease loop onto a doubled crease edge.
        if let VClass3::Crease(_) = w.vclass[a as usize] {
            for &k in &topo.vert_curves[a as usize] {
                if !k.contains(&b) {
                    let o = if k[0] == a { k[1] } else { k[0] };
                    if w.curve_of.contains_key(&ekey(b, o)) {
                        return None;
                    }
                }
            }
        }
    }
    // Volume link condition: common volume neighbours of a and b equal the vertices opposite (a, b) in its incident tetrahedra.
    let mut link: Vec<u32> = Vec::new();
    for &t in edge_ts {
        link.extend(
            w.tets[t as usize]
                .iter()
                .copied()
                .filter(|&x| x != a && x != b),
        );
    }
    link.sort_unstable();
    link.dedup();
    let (na, nb) = (neighbours(w, topo, a), neighbours(w, topo, b));
    let common: Vec<u32> = na
        .iter()
        .copied()
        .filter(|x| nb.binary_search(x).is_ok())
        .collect();
    if common != link {
        return None;
    }

    // Track post-collapse surface patches on faces containing `b` so sheet/interface/boundary topology is strictly preserved.
    let mut post_patch_at_b: FxMap<[u32; 3], u32> = FxMap::default();
    for &t in &topo.vert_tets[b as usize] {
        let tt = w.tets[t as usize];
        for (f, _) in tet_faces(&tt) {
            if f.contains(&b) && !f.contains(&a) {
                if let Some(&p) = w.patch_of.get(&f) {
                    post_patch_at_b.insert(f, p);
                }
            }
        }
    }
    if w.vclass[a as usize] != VClass3::Interior {
        let mut moved_sf: Vec<([u32; 3], u32)> = Vec::new();
        for &t in &topo.vert_tets[a as usize] {
            let tt = w.tets[t as usize];
            if !tt.contains(&b) {
                for (f, _) in tet_faces(&tt) {
                    if f.contains(&a) {
                        if let Some(&p) = w.patch_of.get(&f) {
                            if !moved_sf.iter().any(|x| x.0 == f) {
                                moved_sf.push((f, p));
                            }
                        }
                    }
                }
            }
        }
        for (f, p) in moved_sf {
            let g = f.map(|x| if x == a { b } else { x });
            let f_new = fkey(g[0], g[1], g[2]);
            if w.patch_of.contains_key(&f_new) || post_patch_at_b.insert(f_new, p).is_some() {
                return None;
            }
        }
    }

    // Check manifold face counts, opposite-side orientation (sign-safe across scales), and patch consistency around `b`.
    let mut faces_at_b: FxMap<[u32; 3], (u8, bool, i32)> = FxMap::default();
    let mut reg_face = |f: [u32; 3], opp: u32, lab: i32| -> bool {
        let side = tet_volume(&w.pts, &[f[0], f[1], f[2], opp]);
        if !side.is_finite() || side == 0.0 {
            return false;
        }
        let side_pos = side > 0.0;
        match faces_at_b.get_mut(&f) {
            None => {
                faces_at_b.insert(f, (1, side_pos, lab));
                true
            }
            Some(entry) if entry.0 == 1 => {
                if entry.1 == side_pos {
                    return false;
                }
                entry.0 = 2;
                if entry.2 != lab {
                    post_patch_at_b.get(&f).is_some_and(|&p| {
                        matches!(w.patches[p as usize].sig, Sig::Iface(_, _) | Sig::Sheet(_))
                    })
                } else {
                    post_patch_at_b
                        .get(&f)
                        .is_none_or(|&p| matches!(w.patches[p as usize].sig, Sig::Sheet(_)))
                }
            }
            Some(_) => false,
        }
    };
    for &t in &topo.vert_tets[b as usize] {
        let tt = w.tets[t as usize];
        if !tt.contains(&a) {
            let lab = w.tlabel[t as usize];
            for (f, opp) in tet_faces(&tt) {
                if f.contains(&b) && !reg_face(f, opp, lab) {
                    return None;
                }
            }
        }
    }
    let mut worst = f64::INFINITY;
    for &t in &topo.vert_tets[a as usize] {
        let tt = w.tets[t as usize];
        if tt.contains(&b) {
            continue;
        }
        let nt = replace(&tt, a, b);
        if !(tet_volume(&w.pts, &nt) > 0.0) {
            return None;
        }
        let lab = w.tlabel[t as usize];
        for (f, opp) in tet_faces(&nt) {
            if f.contains(&b) && !reg_face(f, opp, lab) {
                return None;
            }
        }
        if w.vclass[a as usize] != VClass3::Interior {
            for (f, _) in tet_faces(&tt) {
                if f.contains(&a) && !f.contains(&b) {
                    let Some(&pid) = w.patch_of.get(&f) else {
                        continue;
                    };
                    let g = f.map(|x| if x == a { b } else { x });
                    let f_new = fkey(g[0], g[1], g[2]);
                    let (n0, n1) = (
                        outward_normal(&w.pts, &tt, &f),
                        outward_normal(&w.pts, &nt, &f_new),
                    );
                    let d01 = dot3(n0, n1);
                    if !(d01 > 0.0) {
                        return None;
                    }
                    // `T3`: Use analytic `Geometry3::surface_normal` + `max_chord_distance` when supplied, falling back cleanly
                    // to curvature-aware dihedral checking when `None`.
                    let mut used_analytic = false;
                    if let Some(gm) = geom {
                        let (p0, p1, p2) = (
                            w.pts[f_new[0] as usize],
                            w.pts[f_new[1] as usize],
                            w.pts[f_new[2] as usize],
                        );
                        let centroid = [
                            (p0[0] + p1[0] + p2[0]) / 3.0,
                            (p0[1] + p1[1] + p2[1]) / 3.0,
                            (p0[2] + p1[2] + p2[2]) / 3.0,
                        ];
                        let sn = gm.surface_normal(pid as usize, centroid);
                        let mut others = [0u32; 2];
                        let mut oi = 0;
                        for &vx in &f {
                            if vx != a {
                                others[oi] = vx;
                                oi += 1;
                            }
                        }
                        let dc0 = gm.max_chord_distance(
                            pid as usize,
                            w.pts[b as usize],
                            w.pts[others[0] as usize],
                        );
                        let dc1 = gm.max_chord_distance(
                            pid as usize,
                            w.pts[b as usize],
                            w.pts[others[1] as usize],
                        );
                        if sn.is_some() || dc0.is_some() || dc1.is_some() {
                            used_analytic = true;
                            if let Some(ns) = sn {
                                let sign = if dot3(n0, ns) >= 0.0 { 1.0 } else { -1.0 };
                                let n_ref = [sign * ns[0], sign * ns[1], sign * ns[2]];
                                if !(dot3(n1, n_ref) >= 0.5 && d01 >= 0.5) {
                                    return None;
                                }
                            } else if d01 < 0.75 {
                                return None;
                            }
                            for (u, dc_opt) in [(others[0], dc0), (others[1], dc1)] {
                                if let Some(dc) = dc_opt {
                                    let len_euc = dist3(w.pts[b as usize], w.pts[u as usize]);
                                    let len_met = elen(w, b, u).max(1e-12);
                                    let h_target = len_euc / len_met;
                                    let tol = opt
                                        .max_chord_dev
                                        .unwrap_or_else(|| (0.12 * len_euc).min(0.15 * h_target));
                                    if !(dc <= tol) {
                                        return None;
                                    }
                                }
                            }
                        }
                    }
                    if !used_analytic {
                        let min_star = local_patch_min_dot(w, topo, a, pid);
                        let min_cos = if min_star >= 1.0 - 1e-7 {
                            0.9
                        } else {
                            (min_star - 0.15).clamp(0.75, 0.9)
                        };
                        if d01 < min_cos {
                            return None;
                        }
                    }
                }
            }
        }
        let q = tet_q(w, &nt);
        let q_floor = opt.collapse_qmin.min(tet_q(w, &tt));
        if !(q >= q_floor) {
            return None;
        }
        for &x in &nt {
            if x != b && !(elen(w, b, x) <= opt.lmax) {
                return None;
            }
        }
        worst = qmin2(worst, q);
    }
    for (f, &(cnt, _, _)) in &faces_at_b {
        let ok = match post_patch_at_b.get(f) {
            Some(&p) => match w.patches[p as usize].sig {
                Sig::Bnd(_) => cnt == 1,
                Sig::Iface(_, _) | Sig::Sheet(_) => cnt == 2,
            },
            None => cnt == 2,
        };
        if !ok {
            return None;
        }
    }
    worst.is_finite().then_some(worst)
}

/// Collapse every edge shorter than `opt.lmin` that can be collapsed. Returns the number of collapses.
pub fn collapse_pass(w: &mut Work3, opt: &AdaptOptions3) -> usize {
    collapse_pass_with_geom(w, None, opt)
}

/// Like [`collapse_pass`], using an optional [`Geometry3`] oracle for analytic curved-surface normal and chord-deviation guards (`T3`).
pub fn collapse_pass_with_geom(
    w: &mut Work3,
    geom: Option<&dyn Geometry3>,
    opt: &AdaptOptions3,
) -> usize {
    with_work_topo(w, |w, topo| collapse_pass_with_topo(w, topo, geom, opt))
}

/// Incremental [`LocalTopo3`] variant of [`collapse_pass_with_geom`].
pub fn collapse_pass_with_topo(
    w: &mut Work3,
    topo: &mut LocalTopo3,
    geom: Option<&dyn Geometry3>,
    opt: &AdaptOptions3,
) -> usize {
    if cancelled() {
        return 0;
    }
    topo.ensure_synced(w);
    let has_sheets = has_sheet_patches(w);
    let edges = topo.all_edges();
    if edges.is_empty() {
        return 0;
    }
    let mut cand: Vec<(f64, Edge)> = par_map(&edges, 128, |&e| {
        let l = elen(w, e[0], e[1]);
        (l < opt.lmin).then_some((l, e))
    })
    .into_iter()
    .flatten()
    .collect();
    if cand.is_empty() {
        return 0;
    }
    par_sort_by_unique_key(&mut cand, 256, |&(l, e)| (quantized_len_bits(l), e));

    let (lo, inv_span) = world_bounds(&w.pts);
    let mut lock = vec![false; w.tets.len()];
    let mut n = 0usize;
    let mut mis_ws = MortonMisWorkspace::new();

    struct CollapsePlan {
        l_bits: u64,
        morton: u64,
        e: Edge,
        a: u32,
        b: u32,
        stencil_verts: Vec<u32>,
    }

    let apply_collapse =
        |w: &mut Work3, topo: &mut LocalTopo3, lock: &mut [bool], a: u32, b: u32| {
            let star_a = topo.vert_tets[a as usize].clone();
            let star_b = topo.vert_tets[b as usize].clone();
            if w.vclass[a as usize] != VClass3::Interior {
                let mut moved: Vec<[u32; 3]> = Vec::new();
                for &t in &star_a {
                    for (f, _) in tet_faces(&w.tets[t as usize]) {
                        if f.contains(&a) && w.patch_of.contains_key(&f) && !moved.contains(&f) {
                            moved.push(f);
                        }
                    }
                }
                for f in moved {
                    let p = w.patch_of.remove(&f).unwrap();
                    if !f.contains(&b) {
                        let g = f.map(|x| if x == a { b } else { x });
                        w.patch_of.insert(fkey(g[0], g[1], g[2]), p);
                    }
                }
                if let VClass3::Crease(_) = w.vclass[a as usize] {
                    let ces = topo.vert_curves[a as usize].clone();
                    for k in ces {
                        if let Some(c) = w.curve_of.remove(&k) {
                            topo.remove_curve_edge(k);
                            if !k.contains(&b) {
                                let o = if k[0] == a { k[1] } else { k[0] };
                                let nk = ekey(b, o);
                                w.curve_of.insert(nk, c);
                                topo.insert_curve_edge(nk);
                            }
                        }
                    }
                }
            }
            for &t in &star_a {
                let tt = w.tets[t as usize];
                topo.remove_tet(t, tt);
                if tt.contains(&b) {
                    w.talive[t as usize] = false;
                } else {
                    let nt = replace(&tt, a, b);
                    w.tets[t as usize] = nt;
                    topo.insert_tet(t, nt);
                }
                lock[t as usize] = true;
            }
            for &t in &star_b {
                lock[t as usize] = true;
            }
            topo.n_curves = w.curve_of.len();
        };

    let mut wave_edges = cand;
    for _wave in 0..4 {
        if cancelled() || wave_edges.is_empty() {
            break;
        }
        wave_edges.retain(|&(_, e)| {
            topo.edge_tets.contains_key(&e)
                && !topo.vert_tets[e[0] as usize].is_empty()
                && !topo.vert_tets[e[1] as usize].is_empty()
                && !locked(&lock, &topo.vert_tets[e[0] as usize])
                && !locked(&lock, &topo.vert_tets[e[1] as usize])
        });
        if wave_edges.is_empty() {
            break;
        }
        let evals: Vec<Option<CollapsePlan>> = par_map(&wave_edges, 32, |&(l, e)| {
            let mut best: Option<(f64, u32, u32)> = None;
            for (a, b) in [(e[0], e[1]), (e[1], e[0])] {
                if let Some(q) = collapse_eval(w, topo, a, b, geom, opt, has_sheets) {
                    if best.is_none_or(|x| q > x.0) {
                        best = Some((q, a, b));
                    }
                }
            }
            let (_, a, b) = best?;
            let star_a = &topo.vert_tets[a as usize];
            let star_b = &topo.vert_tets[b as usize];
            let mut sv = Vec::with_capacity((star_a.len() + star_b.len()) * 4);
            for &t in star_a.iter().chain(star_b.iter()) {
                sv.extend_from_slice(&w.tets[t as usize]);
            }
            sv.sort_unstable();
            sv.dedup();
            Some(CollapsePlan {
                l_bits: quantized_len_bits(l),
                morton: morton3_63(mid3(w.pts[a as usize], w.pts[b as usize]), lo, inv_span),
                e,
                a,
                b,
                stencil_verts: sv,
            })
        });

        let mut plans: Vec<CollapsePlan> = evals.into_iter().flatten().collect();
        if plans.is_empty() {
            wave_edges.clear();
            break;
        }
        par_sort_by_unique_key(&mut plans, 128, |p| (p.l_bits, p.morton, p.e));
        let ordered: Vec<usize> = (0..plans.len()).collect();
        let (sel_idx, def_idx) =
            mis_ws.extract_independent_ordered(&ordered, w.pts.len(), |i| &plans[i].stencil_verts);
        if sel_idx.is_empty() {
            wave_edges = def_idx
                .into_iter()
                .map(|i| (f64::from_bits(plans[i].l_bits), plans[i].e))
                .collect();
            break;
        }
        for i in sel_idx {
            let pl = &plans[i];
            apply_collapse(w, topo, &mut lock, pl.a, pl.b);
            n += 1;
        }
        wave_edges = def_idx
            .into_iter()
            .map(|i| (f64::from_bits(plans[i].l_bits), plans[i].e))
            .collect();
    }

    for (step, (_, e)) in wave_edges.into_iter().enumerate() {
        if (step & 63) == 0 && cancelled() {
            break;
        }
        if !topo.edge_tets.contains_key(&e) {
            continue;
        }
        let mut best: Option<(f64, u32, u32)> = None;
        for (a, b) in [(e[0], e[1]), (e[1], e[0])] {
            if topo.vert_tets[a as usize].is_empty()
                || topo.vert_tets[b as usize].is_empty()
                || locked(&lock, &topo.vert_tets[a as usize])
                || locked(&lock, &topo.vert_tets[b as usize])
            {
                continue;
            }
            if let Some(q) = collapse_eval(w, topo, a, b, geom, opt, has_sheets) {
                if best.is_none_or(|x| q > x.0) {
                    best = Some((q, a, b));
                }
            }
        }
        let Some((_, a, b)) = best else { continue };
        apply_collapse(w, topo, &mut lock, a, b);
        n += 1;
    }
    n
}

/// Quality-improving 3-2 and 2-3 flips of interior edges and faces. Returns the number of flips.
pub fn flip_pass(w: &mut Work3) -> usize {
    with_work_topo(w, flip_pass_with_topo)
}

/// Incremental [`LocalTopo3`] variant of [`flip_pass`].
pub fn flip_pass_with_topo(w: &mut Work3, topo: &mut LocalTopo3) -> usize {
    if cancelled() {
        return 0;
    }
    topo.ensure_synced(w);
    let (lo, inv_span) = world_bounds(&w.pts);
    let mut lock = vec![false; w.tets.len()];
    let mut mis_ws = MortonMisWorkspace::new();
    let mut n = 0usize;

    // 3-2: interior edges with three tetrahedra around them, evaluated in Morton MIS waves.
    struct Flip32Plan {
        morton: u64,
        e: Edge,
        ts: [u32; 3],
        new: [[u32; 4]; 2],
        label: i32,
        stencil_verts: [u32; 5],
    }

    let mut wave32: Vec<Edge> = topo
        .all_edges()
        .into_iter()
        .filter(|e| {
            !w.curve_of.contains_key(e)
                && topo
                    .edge_tets
                    .get(e)
                    .is_some_and(|ts| ts.len() == 3 && !locked(&lock, ts))
        })
        .collect();
    let eval32 = |w: &Work3, topo: &LocalTopo3, lock: &[bool], e: Edge| -> Option<Flip32Plan> {
        if w.curve_of.contains_key(&e) {
            return None;
        }
        let ts_ref = topo.edge_tets.get(&e)?;
        if ts_ref.len() != 3 || locked(lock, ts_ref) {
            return None;
        }
        let ts = [ts_ref[0], ts_ref[1], ts_ref[2]];
        let label = w.tlabel[ts[0] as usize];
        if ts.iter().any(|&t| w.tlabel[t as usize] != label) {
            return None;
        }
        if ts.iter().any(|&t| {
            tet_faces(&w.tets[t as usize])
                .iter()
                .any(|(f, _)| f.contains(&e[0]) && f.contains(&e[1]) && w.patch_of.contains_key(f))
        }) {
            return None;
        }
        let mut ring: Vec<u32> = ts
            .iter()
            .flat_map(|&t| {
                w.tets[t as usize]
                    .iter()
                    .copied()
                    .filter(|&x| x != e[0] && x != e[1])
            })
            .collect();
        ring.sort_unstable();
        ring.dedup();
        if ring.len() != 3 {
            return None;
        }
        let edge_scale = max_edge_len_of_verts(&w.pts, &[e[0], e[1], ring[0], ring[1], ring[2]]);
        let vol_tol = 1e-12 * edge_scale.powi(3);
        let sides = [e[0], e[1]].map(|apex| tet_volume(&w.pts, &[ring[0], ring[1], ring[2], apex]));
        if !sides[0].is_finite()
            || !sides[1].is_finite()
            || sides[0].abs() <= vol_tol
            || sides[1].abs() <= vol_tol
            || (sides[0] > 0.0) == (sides[1] > 0.0)
        {
            return None;
        }
        let rf = fkey(ring[0], ring[1], ring[2]);
        if w.patch_of.contains_key(&rf) || topo.has_face_excluding(w, rf, &ts) {
            return None;
        }
        let new = [e[0], e[1]].map(|apex| orient(w, [ring[0], ring[1], ring[2], apex]));
        let old_min = qmin_iter(ts.iter().map(|&t| tet_q(w, &w.tets[t as usize])));
        let new_min = qmin_iter(new.iter().map(|t| tet_q(w, t)));
        if !(new_min > old_min + Q_HYST) {
            return None;
        }
        Some(Flip32Plan {
            morton: morton3_63(
                mid3(w.pts[e[0] as usize], w.pts[e[1] as usize]),
                lo,
                inv_span,
            ),
            e,
            ts,
            new,
            label,
            stencil_verts: [e[0], e[1], ring[0], ring[1], ring[2]],
        })
    };
    let commit32 = |w: &mut Work3, topo: &mut LocalTopo3, lock: &mut Vec<bool>, pl: &Flip32Plan| {
        for t in pl.ts {
            let old_tt = w.tets[t as usize];
            topo.remove_tet(t, old_tt);
            w.talive[t as usize] = false;
            lock[t as usize] = true;
        }
        for t in pl.new {
            let tid = w.tets.len() as u32;
            w.tets.push(t);
            w.tlabel.push(pl.label);
            w.talive.push(true);
            lock.push(true);
            topo.insert_tet(tid, t);
        }
        topo.n_tets = w.tets.len();
    };

    for _wave in 0..4 {
        if cancelled() {
            return n;
        }
        if wave32.is_empty() {
            break;
        }
        let evals: Vec<Option<Flip32Plan>> = par_map(&wave32, 32, |&e| eval32(w, topo, &lock, e));

        let mut plans: Vec<Flip32Plan> = evals.into_iter().flatten().collect();
        if plans.is_empty() {
            wave32.clear();
            break;
        }
        par_sort_by_unique_key(&mut plans, 128, |p| (p.morton, p.e));
        let ordered: Vec<usize> = (0..plans.len()).collect();
        let (sel_idx, def_idx) =
            mis_ws.extract_independent_ordered(&ordered, w.pts.len(), |i| &plans[i].stencil_verts);
        if sel_idx.is_empty() {
            wave32 = def_idx.into_iter().map(|i| plans[i].e).collect();
            break;
        }
        let add_tets = sel_idx.len() * 2;
        w.tets.reserve(add_tets);
        w.tlabel.reserve(add_tets);
        w.talive.reserve(add_tets);
        lock.reserve(add_tets);
        for i in sel_idx {
            commit32(w, topo, &mut lock, &plans[i]);
            n += 1;
        }

        wave32 = def_idx
            .into_iter()
            .filter_map(|i| {
                let e = plans[i].e;
                (!w.curve_of.contains_key(&e)
                    && topo
                        .edge_tets
                        .get(&e)
                        .is_some_and(|ts| ts.len() == 3 && !locked(&lock, ts)))
                .then_some(e)
            })
            .collect();
    }

    for (step, e) in wave32.into_iter().enumerate() {
        if (step & 63) == 0 && cancelled() {
            return n;
        }
        if let Some(pl) = eval32(w, topo, &lock, e) {
            commit32(w, topo, &mut lock, &pl);
            n += 1;
        }
    }

    // 2-3: interior faces shared by two unlocked tetrahedra of one label, in Morton MIS waves.
    let mut raw_faces: Vec<([u32; 3], u32)> = par_map_chunks(&w.tets, 512, 512, |base, chunk| {
        let mut local = Vec::with_capacity(chunk.len() * 4);
        for (off, tt) in chunk.iter().enumerate() {
            let t = base + off;
            if t < lock.len() && w.talive[t] && !lock[t] {
                for (f, _) in tet_faces(tt) {
                    local.push((f, t as u32));
                }
            }
        }
        local
    })
    .into_iter()
    .flatten()
    .collect();
    par_sort_by_unique_key(&mut raw_faces, 1024, |&item| item);

    let mut wave23: Vec<([u32; 3], [u32; 2])> = Vec::new();
    let mut ridx = 0usize;
    while ridx < raw_faces.len() {
        let f = raw_faces[ridx].0;
        let mut end = ridx + 1;
        while end < raw_faces.len() && raw_faces[end].0 == f {
            end += 1;
        }
        if end - ridx == 2 && !w.patch_of.contains_key(&f) {
            let (t0, t1) = (raw_faces[ridx].1, raw_faces[ridx + 1].1);
            if w.tlabel[t0 as usize] == w.tlabel[t1 as usize] {
                wave23.push((f, [t0, t1]));
            }
        }
        ridx = end;
    }

    struct Flip23Plan {
        morton: u64,
        f: [u32; 3],
        old: [u32; 2],
        new: [[u32; 4]; 3],
        label: i32,
        stencil_verts: [u32; 5],
    }

    let eval23 = |w: &Work3,
                  topo: &LocalTopo3,
                  lock: &[bool],
                  f: [u32; 3],
                  [t1, t2]: [u32; 2]|
     -> Option<Flip23Plan> {
        if lock[t1 as usize]
            || lock[t2 as usize]
            || !w.talive[t1 as usize]
            || !w.talive[t2 as usize]
        {
            return None;
        }
        let opp = |t: u32| *w.tets[t as usize].iter().find(|x| !f.contains(x)).unwrap();
        let (p, q) = (opp(t1), opp(t2));
        if p == q
            || topo.edge_tets.contains_key(&ekey(p, q))
            || w.curve_of.contains_key(&ekey(p, q))
        {
            return None;
        }
        let edge_scale = max_edge_len_of_verts(&w.pts, &[p, q, f[0], f[1], f[2]]);
        let vol_tol = 1e-12 * edge_scale.powi(3);
        let raw = [[p, q, f[0], f[1]], [p, q, f[1], f[2]], [p, q, f[2], f[0]]];
        let vols = raw.map(|t| tet_volume(&w.pts, &t));
        if vols.iter().any(|v| !v.is_finite() || v.abs() <= vol_tol) {
            return None;
        }
        let pos = vols[0] > 0.0;
        if vols.iter().any(|&v| (v > 0.0) != pos) {
            return None;
        }
        let new = raw.map(|t| if pos { t } else { [t[1], t[0], t[2], t[3]] });
        let old_min = qmin2(
            tet_q(w, &w.tets[t1 as usize]),
            tet_q(w, &w.tets[t2 as usize]),
        );
        let new_min = qmin_iter(new.iter().map(|t| tet_q(w, t)));
        if !(new_min > old_min + Q_HYST) {
            return None;
        }
        let (p0, p1, p2) = (
            w.pts[f[0] as usize],
            w.pts[f[1] as usize],
            w.pts[f[2] as usize],
        );
        let fcen = [
            (p0[0] + p1[0] + p2[0]) / 3.0,
            (p0[1] + p1[1] + p2[1]) / 3.0,
            (p0[2] + p1[2] + p2[2]) / 3.0,
        ];
        Some(Flip23Plan {
            morton: morton3_63(fcen, lo, inv_span),
            f,
            old: [t1, t2],
            new,
            label: w.tlabel[t1 as usize],
            stencil_verts: [p, q, f[0], f[1], f[2]],
        })
    };
    let commit23 = |w: &mut Work3, topo: &mut LocalTopo3, lock: &mut Vec<bool>, pl: &Flip23Plan| {
        for t in pl.old {
            let old_tt = w.tets[t as usize];
            topo.remove_tet(t, old_tt);
            w.talive[t as usize] = false;
            lock[t as usize] = true;
        }
        for t in pl.new {
            let tid = w.tets.len() as u32;
            w.tets.push(t);
            w.tlabel.push(pl.label);
            w.talive.push(true);
            lock.push(true);
            topo.insert_tet(tid, t);
        }
        topo.n_tets = w.tets.len();
    };

    for _wave in 0..4 {
        if cancelled() || wave23.is_empty() {
            break;
        }
        let evals: Vec<Option<Flip23Plan>> =
            par_map(&wave23, 32, |&(f, old)| eval23(w, topo, &lock, f, old));

        let mut plans: Vec<Flip23Plan> = evals.into_iter().flatten().collect();
        if plans.is_empty() {
            wave23.clear();
            break;
        }
        par_sort_by_unique_key(&mut plans, 128, |p| (p.morton, p.f));
        let ordered: Vec<usize> = (0..plans.len()).collect();
        let (sel_idx, def_idx) =
            mis_ws.extract_independent_ordered(&ordered, w.pts.len(), |i| &plans[i].stencil_verts);
        if sel_idx.is_empty() {
            wave23 = def_idx
                .into_iter()
                .map(|i| (plans[i].f, plans[i].old))
                .collect();
            break;
        }
        let add_tets = sel_idx.len() * 3;
        w.tets.reserve(add_tets);
        w.tlabel.reserve(add_tets);
        w.talive.reserve(add_tets);
        lock.reserve(add_tets);
        for i in sel_idx {
            commit23(w, topo, &mut lock, &plans[i]);
            n += 1;
        }

        wave23 = def_idx
            .into_iter()
            .filter_map(|i| {
                let pl = &plans[i];
                let [t1, t2] = pl.old;
                (!lock[t1 as usize]
                    && !lock[t2 as usize]
                    && w.talive[t1 as usize]
                    && w.talive[t2 as usize])
                    .then_some((pl.f, pl.old))
            })
            .collect();
    }

    for (step, (f, old)) in wave23.into_iter().enumerate() {
        if (step & 63) == 0 && cancelled() {
            break;
        }
        if let Some(pl) = eval23(w, topo, &lock, f, old) {
            commit23(w, topo, &mut lock, &pl);
            n += 1;
        }
    }
    n
}

/// The tetrahedron with the vertex order that gives it positive volume.
fn orient(w: &Work3, t: [u32; 4]) -> [u32; 4] {
    if tet_volume(&w.pts, &t) < 0.0 {
        [t[1], t[0], t[2], t[3]]
    } else {
        t
    }
}

/// One sweep of length-equalising smoothing: every free vertex moves towards the position where its edges would have unit metric length
/// (projected onto its patch or curve when it lies on one), if that does not worsen the worst tetrahedron of its star.
pub fn smooth_pass(
    w: &mut Work3,
    field: &dyn MetricField<3>,
    geom: &dyn Geometry3,
    opt: &AdaptOptions3,
) -> usize {
    with_work_topo(w, |w, topo| {
        smooth_pass_with_topo(w, topo, field, geom, opt)
    })
}

fn eval_smooth_vertex(
    w: &Work3,
    topo: &LocalTopo3,
    field: &dyn MetricField<3>,
    geom: &dyn Geometry3,
    opt: &AdaptOptions3,
    has_sheets: bool,
    v: u32,
) -> Option<([f64; 3], Sym<3>)> {
    let class = w.vclass[v as usize];
    let star = &topo.vert_tets[v as usize];
    let mut nb: Vec<u32> = Vec::new();
    match class {
        VClass3::Crease(_) => {
            for &e in &topo.vert_curves[v as usize] {
                nb.push(if e[0] == v { e[1] } else { e[0] });
            }
            nb.sort_unstable();
            nb.dedup();
        }
        VClass3::Surface(p) => {
            for &t in star {
                for (f, _) in tet_faces(&w.tets[t as usize]) {
                    let on_patch = if has_sheets {
                        w.patch_of.get(&f) == Some(&p)
                    } else {
                        w.patch_of.contains_key(&f)
                    };
                    if f.contains(&v) && on_patch {
                        nb.extend(f.iter().copied().filter(|&x| x != v));
                    }
                }
            }
            nb.sort_unstable();
            nb.dedup();
        }
        _ => nb = neighbours(w, topo, v),
    }
    let xv = w.pts[v as usize];
    let (mut s, mut cnt) = ([0.0; 3], 0.0);
    for &n in &nb {
        let xn = w.pts[n as usize];
        let l = elen(w, v, n);
        if !(l >= 1e-12) {
            continue;
        }
        for k in 0..3 {
            s[k] += xn[k] + (xv[k] - xn[k]) / l;
        }
        cnt += 1.0;
    }
    if cnt == 0.0 {
        return None;
    }
    let r = opt.smooth_relax;
    let mut np: [f64; 3] = std::array::from_fn(|k| xv[k] + r * (s[k] / cnt - xv[k]));
    match class {
        VClass3::Crease(c) => np = geom.project_crease(np, c),
        VClass3::Surface(p) => np = geom.project_surface(np, p),
        _ => {}
    }
    if !np.iter().all(|x| x.is_finite()) {
        return None;
    }
    let new_met = field.at(&np);
    let old_min = qmin_iter(star.iter().map(|&t| tet_q(w, &w.tets[t as usize])));
    let mut new_min = f64::INFINITY;
    for &t in star {
        let tt = w.tets[t as usize];
        let p: [[f64; 3]; 4] = std::array::from_fn(|i| {
            if tt[i] == v {
                np
            } else {
                w.pts[tt[i] as usize]
            }
        });
        let m: [Sym<3>; 4] = std::array::from_fn(|i| {
            if tt[i] == v {
                new_met
            } else {
                w.met[tt[i] as usize]
            }
        });
        if !(crate::adapt::work::simplex_signed_measure::<3>(&p) > 0.0) {
            return None;
        }
        new_min = qmin2(new_min, simplex_quality::<3>(&p, Some(&m)));
    }
    (new_min >= old_min - 1e-12).then_some((np, new_met))
}

/// Incremental [`LocalTopo3`] variant of [`smooth_pass`].
pub fn smooth_pass_with_topo(
    w: &mut Work3,
    topo: &LocalTopo3,
    field: &dyn MetricField<3>,
    geom: &dyn Geometry3,
    opt: &AdaptOptions3,
) -> usize {
    if cancelled() {
        return 0;
    }
    let local;
    let topo = if topo.matches(w) {
        topo
    } else {
        local = LocalTopo3::from_work(w);
        &local
    };
    let has_sheets = has_sheet_patches(w);
    let mut cands: Vec<u32> = Vec::with_capacity(w.pts.len());
    for v in 0..w.pts.len() as u32 {
        let class = w.vclass[v as usize];
        let movable = match class {
            VClass3::Corner => false,
            VClass3::Surface(p) => !w.patches[p as usize].frozen,
            VClass3::Crease(c) => !w.curves[c as usize].frozen,
            VClass3::Interior => true,
        };
        if movable && !topo.vert_tets[v as usize].is_empty() {
            cands.push(v);
        }
    }
    if cands.is_empty() {
        return 0;
    }
    let (lo, inv_span) = world_bounds(&w.pts);
    let mut keyed: Vec<(u64, u32)> = par_map(&cands, 64, |&v| {
        (morton3_63(w.pts[v as usize], lo, inv_span), v)
    });
    par_sort_by_unique_key(&mut keyed, 256, |&item| item);
    let ordered: Vec<usize> = keyed.into_iter().map(|(_, v)| v as usize).collect();

    let mut mis_ws = MortonMisWorkspace::new();
    let batches =
        mis_ws.partition_independent_batches(&ordered, w.tets.len(), |v| &topo.vert_tets[v]);

    let mut moved = 0usize;
    for batch in batches {
        if cancelled() {
            break;
        }
        let updates: Vec<Option<([f64; 3], Sym<3>)>> = par_map(&batch, 32, |&v_us| {
            eval_smooth_vertex(w, topo, field, geom, opt, has_sheets, v_us as u32)
        });
        for (&v_us, upd) in batch.iter().zip(updates) {
            if let Some((np, new_met)) = upd {
                w.pts[v_us] = np;
                w.met[v_us] = new_met;
                moved += 1;
            }
        }
    }
    moved
}

/// The vertices around an interior edge `e` in cyclic order; `None` when the edge does not have a single closed ring.
fn ring_of(w: &Work3, ts: &[u32], e: &Edge) -> Option<Vec<u32>> {
    let mut pairs: Vec<[u32; 2]> = Vec::with_capacity(ts.len());
    for &t in ts {
        let o: Vec<u32> = w.tets[t as usize]
            .iter()
            .copied()
            .filter(|&x| x != e[0] && x != e[1])
            .collect();
        if o.len() != 2 {
            return None;
        }
        pairs.push([o[0], o[1]]);
    }
    let mut ring = vec![pairs[0][0], pairs[0][1]];
    let mut used = vec![false; pairs.len()];
    used[0] = true;
    for _ in 1..pairs.len() {
        let last = *ring.last().unwrap();
        let (i, next) = pairs.iter().enumerate().find_map(|(i, p)| {
            if used[i] {
                None
            } else if p[0] == last {
                Some((i, p[1]))
            } else if p[1] == last {
                Some((i, p[0]))
            } else {
                None
            }
        })?;
        used[i] = true;
        ring.push(next);
    }
    if ring.pop()? != ring[0] || ring.len() != pairs.len() {
        return None;
    }
    if (0..ring.len()).any(|i| ring[..i].contains(&ring[i])) {
        return None;
    }
    Some(ring)
}

/// Walks an open tetrahedral fan `ts` (`k >= 2` tets) around surface edge `e` from `u_start` to `u_end`, returning the `k + 1`
/// distinct path vertices `[u_start, ..., u_end]`.
fn open_path_of(w: &Work3, ts: &[u32], e: &Edge, u_start: u32, u_end: u32) -> Option<Vec<u32>> {
    if ts.len() < 2 || u_start == u_end {
        return None;
    }
    let mut pairs: Vec<[u32; 2]> = Vec::with_capacity(ts.len());
    for &t in ts {
        let o: Vec<u32> = w.tets[t as usize]
            .iter()
            .copied()
            .filter(|&x| x != e[0] && x != e[1])
            .collect();
        if o.len() != 2 {
            return None;
        }
        pairs.push([o[0], o[1]]);
    }
    let mut path = Vec::with_capacity(ts.len() + 1);
    path.push(u_start);
    let mut used = vec![false; pairs.len()];
    for _ in 0..pairs.len() {
        let last = *path.last().unwrap();
        let mut found: Option<(usize, u32)> = None;
        for (i, p) in pairs.iter().enumerate() {
            if used[i] {
                continue;
            }
            let next = if p[0] == last {
                Some(p[1])
            } else if p[1] == last {
                Some(p[0])
            } else {
                None
            };
            if let Some(nx) = next {
                if found.is_some() {
                    return None;
                }
                found = Some((i, nx));
            }
        }
        let (idx, nx) = found?;
        used[idx] = true;
        path.push(nx);
    }
    if *path.last()? != u_end || (0..path.len()).any(|i| path[..i].contains(&path[i])) {
        return None;
    }
    Some(path)
}

/// Checks whether swapping surface diagonal `e = [a, b]` to `[c, d]` across triangles `{a, b, c}` and `{a, b, d}` on `patch`
/// preserves coplanar geometry or curved-surface normal alignment & chord fidelity (`T1` / `T2`).
fn surface_quad_flip_ok(
    w: &Work3,
    patch: u32,
    e: Edge,
    c: u32,
    d: u32,
    geom: Option<&dyn Geometry3>,
) -> bool {
    let [a, b] = e;
    if c == d || w.curve_of.contains_key(&ekey(c, d)) {
        return false;
    }
    let (pa, pb, pc, pd) = (
        w.pts[a as usize],
        w.pts[b as usize],
        w.pts[c as usize],
        w.pts[d as usize],
    );
    let raw_o0 = cross3(sub3(pb, pa), sub3(pc, pa));
    let raw_o1 = cross3(sub3(pa, pb), sub3(pd, pb));
    let raw_n0 = cross3(sub3(pa, pc), sub3(pd, pc));
    let raw_n1 = cross3(sub3(pb, pd), sub3(pc, pd));
    let (lo0, lo1, ln0, ln1) = (norm3(raw_o0), norm3(raw_o1), norm3(raw_n0), norm3(raw_n1));
    let escale = max_edge_len_of_verts(&w.pts, &[a, b, c, d]);
    let area_tol = 1e-12 * escale * escale;
    if !(lo0 > area_tol && lo1 > area_tol && ln0 > area_tol && ln1 > area_tol) {
        return false;
    }
    let n_old_0 = [raw_o0[0] / lo0, raw_o0[1] / lo0, raw_o0[2] / lo0];
    let n_old_1 = [raw_o1[0] / lo1, raw_o1[1] / lo1, raw_o1[2] / lo1];
    let n_new_0 = [raw_n0[0] / ln0, raw_n0[1] / ln0, raw_n0[2] / ln0];
    let n_new_1 = [raw_n1[0] / ln1, raw_n1[1] / ln1, raw_n1[2] / ln1];
    if !(dot3(n_old_0, n_old_1) > 0.0 && dot3(n_new_0, n_new_1) > 0.0) {
        return false;
    }
    let sum_old = [
        n_old_0[0] + n_old_1[0],
        n_old_0[1] + n_old_1[1],
        n_old_0[2] + n_old_1[2],
    ];
    let lsum = norm3(sum_old);
    if !(lsum > 1e-12) {
        return false;
    }
    let n_avg = [sum_old[0] / lsum, sum_old[1] / lsum, sum_old[2] / lsum];
    if !(dot3(n_new_0, n_avg) >= 0.80 && dot3(n_new_1, n_avg) >= 0.80) {
        return false;
    }
    if let Some(n_sheet) = w.patches[patch as usize].normal {
        let (s0, s1) = (dot3(n_new_0, n_sheet), dot3(n_new_1, n_sheet));
        if !(s0.abs() > 0.1 && s1.abs() > 0.1 && (s0 > 0.0) == (s1 > 0.0)) {
            return false;
        }
    }

    let x = sub3(pd, pa);
    let coplanar_scale = lo0 * norm3(x);
    let coplanar = coplanar_scale > 1e-300 && dot3(raw_o0, x).abs() <= 1e-9 * coplanar_scale;
    if coplanar {
        return true;
    }

    if let Some(gm) = geom {
        for (pts3, nt) in [([pc, pa, pd], n_new_0), ([pd, pb, pc], n_new_1)] {
            let ctr = [
                (pts3[0][0] + pts3[1][0] + pts3[2][0]) / 3.0,
                (pts3[0][1] + pts3[1][1] + pts3[2][1]) / 3.0,
                (pts3[0][2] + pts3[1][2] + pts3[2][2]) / 3.0,
            ];
            if let Some(ns) = gm.surface_normal(patch as usize, ctr) {
                if dot3(nt, ns).abs() < 0.85 {
                    return false;
                }
                let s_avg = dot3(n_avg, ns);
                if s_avg.abs() > 1e-6 && dot3(nt, ns) * s_avg <= 0.0 {
                    return false;
                }
            }
        }
        let len_cd = dist3(pc, pd);
        let dev_old = gm
            .max_chord_distance(patch as usize, pa, pb)
            .unwrap_or_else(|| {
                let m = mid3(pa, pb);
                dist3(m, gm.project_surface(m, patch))
            });
        let dev_new = gm
            .max_chord_distance(patch as usize, pc, pd)
            .unwrap_or_else(|| {
                let m = mid3(pc, pd);
                dist3(m, gm.project_surface(m, patch))
            });
        return dev_new <= (1.5 * dev_old).max(0.08 * len_cd);
    }

    if matches!(w.patches[patch as usize].sig, Sig::Iface(_, _)) {
        return false;
    }
    let old_dot = dot3(n_old_0, n_old_1);
    old_dot >= 0.94
        && dot3(n_new_0, n_new_1) >= old_dot - 0.02
        && dot3(n_new_0, n_avg) >= 0.94
        && dot3(n_new_1, n_avg) >= 0.94
}

/// Optimal dynamic-programming triangulation of an open fan `path = [u_0, ..., u_k]` (`k >= 2`) around `e = [a, b]`,
/// returning `(worst_new_q, polygon_tris, root_split_vertex)` when valid and collision-free.
type CollapsePlan = (f64, Vec<(usize, usize, usize)>, u32);

fn solve_open_fan_dp(
    w: &Work3,
    topo: &LocalTopo3,
    e: Edge,
    path: &[u32],
    vol_tol: f64,
) -> Option<CollapsePlan> {
    let m = path.len();
    if m < 3 {
        return None;
    }
    let k_len = m - 1;
    let v0 = tet_volume(&w.pts, &[e[0], e[1], path[0], path[1]]);
    if !v0.is_finite() || v0.abs() <= vol_tol {
        return None;
    }
    let fan_pos = v0 > 0.0;
    for r in 1..k_len {
        let vr = tet_volume(&w.pts, &[e[0], e[1], path[r], path[r + 1]]);
        if !vr.is_finite() || vr.abs() <= vol_tol || (vr > 0.0) != fan_pos {
            return None;
        }
    }
    // Every chord (x, y) with y > x + 1 (including the closing surface diagonal (0, k_len)) must not already exist as a mesh edge.
    let chord_free = |x: usize, y: usize| -> bool {
        if y <= x + 1 {
            return true;
        }
        let ek = ekey(path[x], path[y]);
        !topo.edge_tets.contains_key(&ek) && !w.curve_of.contains_key(&ek)
    };
    if !chord_free(0, k_len) {
        return None;
    }
    let tri_q = |i: usize, r: usize, j: usize| -> f64 {
        if !chord_free(i, r) || !chord_free(r, j) || !chord_free(i, j) {
            return f64::NEG_INFINITY;
        }
        let (ci, cr, cj) = (path[i], path[r], path[j]);
        let va = tet_volume(&w.pts, &[ci, cr, cj, e[0]]);
        let vb = tet_volume(&w.pts, &[ci, cr, cj, e[1]]);
        if !va.is_finite()
            || !vb.is_finite()
            || va.abs() <= vol_tol
            || vb.abs() <= vol_tol
            || (vb > 0.0) != fan_pos
            || (va > 0.0) == fan_pos
        {
            return f64::NEG_INFINITY;
        }
        let ta = orient(w, [ci, cr, cj, e[0]]);
        let tb = orient(w, [ci, cr, cj, e[1]]);
        qmin2(tet_q(w, &ta), tet_q(w, &tb))
    };

    let mut best = vec![vec![(f64::INFINITY, 0usize); m]; m];
    for len in 2..m {
        for i in 0..(m - len) {
            let j = i + len;
            let mut b = (f64::NEG_INFINITY, 0usize);
            for r in (i + 1)..j {
                let q = qmin2(tri_q(i, r, j), qmin2(best[i][r].0, best[r][j].0));
                if q > b.0 {
                    b = (q, r);
                }
            }
            best[i][j] = b;
        }
    }
    let (q_new, root_r) = best[0][k_len];
    if !q_new.is_finite() || q_new <= 0.0 {
        return None;
    }
    let mut tris = Vec::with_capacity(k_len - 1);
    let mut stack = vec![(0usize, k_len)];
    while let Some((i, j)) = stack.pop() {
        if j - i < 2 {
            continue;
        }
        let r = best[i][j].1;
        tris.push((i, r, j));
        stack.push((i, r));
        stack.push((r, j));
    }
    Some((q_new, tris, path[root_r]))
}

/// Edge removal: replaces interior edges (`4..=7` tets) AND non-crease boundary/interface/sheet edges (`T2`, `2..=5` boundary tets or
/// `4..=6` two-sided interface/sheet tets) by the optimal DP triangulation of their ring/open-fan when quality strictly improves.
pub fn edge_removal_pass(w: &mut Work3) -> usize {
    edge_removal_pass_with_geom(w, None)
}

/// Like [`edge_removal_pass`], using an optional [`Geometry3`] oracle for curved boundary/interface edge removal (`T2`).
pub fn edge_removal_pass_with_geom(w: &mut Work3, geom: Option<&dyn Geometry3>) -> usize {
    with_work_topo(w, |w, topo| edge_removal_pass_with_topo(w, topo, geom))
}

type PatchSwap = (u32, [u32; 3], [u32; 3], [u32; 3], [u32; 3]);

struct EdgeRemovalPlan {
    morton: u64,
    e: Edge,
    old_tets: Vec<u32>,
    new_tets: Vec<([u32; 4], i32)>,
    patch_swap: Option<PatchSwap>,
    stencil_verts: Vec<u32>,
}

/// Incremental [`LocalTopo3`] variant of [`edge_removal_pass_with_geom`].
pub fn edge_removal_pass_with_topo(
    w: &mut Work3,
    topo: &mut LocalTopo3,
    geom: Option<&dyn Geometry3>,
) -> usize {
    if cancelled() {
        return 0;
    }
    topo.ensure_synced(w);
    let (lo, inv_span) = world_bounds(&w.pts);
    let mut lock = vec![false; w.tets.len()];
    let mut mis_ws = MortonMisWorkspace::new();
    let mut n_done = 0usize;

    let mut wave_edges: Vec<Edge> = topo
        .all_edges()
        .into_iter()
        .filter(|e| {
            !w.curve_of.contains_key(e)
                && topo
                    .edge_tets
                    .get(e)
                    .is_some_and(|ts| (2..=7).contains(&ts.len()) && !locked(&lock, ts))
        })
        .collect();

    let eval_er =
        |w: &Work3, topo: &LocalTopo3, lock: &[bool], e: Edge| -> Option<EdgeRemovalPlan> {
            if w.curve_of.contains_key(&e) {
                return None;
            }
            let ts_ref = topo.edge_tets.get(&e)?;
            let n = ts_ref.len();
            if !(2..=7).contains(&n) || locked(lock, ts_ref) {
                return None;
            }
            let ts = ts_ref.clone();
            let mut stencil_verts = Vec::with_capacity(n * 4);
            for &t in &ts {
                stencil_verts.extend_from_slice(&w.tets[t as usize]);
            }
            stencil_verts.sort_unstable();
            stencil_verts.dedup();
            let morton = morton3_63(
                mid3(w.pts[e[0] as usize], w.pts[e[1] as usize]),
                lo,
                inv_span,
            );
            let sf = surface_faces_on(w, topo, &e);

            if sf.is_empty() {
                if !(4..=7).contains(&n) {
                    return None;
                }
                let label = w.tlabel[ts[0] as usize];
                if ts.iter().any(|&t| w.tlabel[t as usize] != label) {
                    return None;
                }
                let ring = ring_of(w, &ts, &e)?;
                let mut all_vs = Vec::with_capacity(n + 2);
                all_vs.push(e[0]);
                all_vs.push(e[1]);
                all_vs.extend_from_slice(&ring);
                let vol_tol = 1e-12 * max_edge_len_of_verts(&w.pts, &all_vs).powi(3);
                let old_min = qmin_iter(ts.iter().map(|&t| tet_q(w, &w.tets[t as usize])));
                let adjacent = |a: usize, b: usize| b == a + 1 || (a == 0 && b == n - 1);
                let chord_ok = |a: usize, b: usize| -> bool {
                    let (lo_i, hi_i) = if a < b { (a, b) } else { (b, a) };
                    if adjacent(lo_i, hi_i) {
                        return true;
                    }
                    let ek = ekey(ring[lo_i], ring[hi_i]);
                    !topo.edge_tets.contains_key(&ek) && !w.curve_of.contains_key(&ek)
                };
                let fan_sum: f64 = (1..n - 1)
                    .map(|m| tet_volume(&w.pts, &[ring[0], ring[m], ring[m + 1], e[0]]))
                    .sum();
                if !fan_sum.is_finite() || fan_sum.abs() <= vol_tol {
                    return None;
                }
                let fan_pos = fan_sum > 0.0;
                let tri_q = |i: usize, k: usize, j: usize| -> f64 {
                    if !chord_ok(i, k) || !chord_ok(k, j) || !chord_ok(i, j) {
                        return f64::NEG_INFINITY;
                    }
                    let (ci, ck, cj) = (ring[i], ring[k], ring[j]);
                    let va = tet_volume(&w.pts, &[ci, ck, cj, e[0]]);
                    let vb = tet_volume(&w.pts, &[ci, ck, cj, e[1]]);
                    if !va.is_finite()
                        || !vb.is_finite()
                        || va.abs() <= vol_tol
                        || vb.abs() <= vol_tol
                        || (va > 0.0) != fan_pos
                        || (vb > 0.0) == fan_pos
                    {
                        return f64::NEG_INFINITY;
                    }
                    let ta = orient(w, [ci, ck, cj, e[0]]);
                    let tb = orient(w, [ci, ck, cj, e[1]]);
                    qmin2(tet_q(w, &ta), tet_q(w, &tb))
                };
                let mut best = vec![vec![(f64::INFINITY, 0usize); n]; n];
                for len in 2..n {
                    for i in 0..n - len {
                        let j = i + len;
                        let mut b = (f64::NEG_INFINITY, 0usize);
                        for k in i + 1..j {
                            let q = qmin2(tri_q(i, k, j), qmin2(best[i][k].0, best[k][j].0));
                            if q > b.0 {
                                b = (q, k);
                            }
                        }
                        best[i][j] = b;
                    }
                }
                let (q_new, _) = best[0][n - 1];
                if !(q_new > old_min + Q_HYST) {
                    return None;
                }
                let mut tris: Vec<(usize, usize, usize)> = Vec::with_capacity(n - 2);
                let mut stack = vec![(0usize, n - 1)];
                while let Some((i, j)) = stack.pop() {
                    if j - i < 2 {
                        continue;
                    }
                    let k = best[i][j].1;
                    tris.push((i, k, j));
                    stack.push((i, k));
                    stack.push((k, j));
                }
                let mut new_tets = Vec::with_capacity(tris.len() * 2);
                for (i, k, j) in tris {
                    for apex in [e[0], e[1]] {
                        new_tets.push((orient(w, [ring[i], ring[k], ring[j], apex]), label));
                    }
                }
                return Some(EdgeRemovalPlan {
                    morton,
                    e,
                    old_tets: ts,
                    new_tets,
                    patch_swap: None,
                    stencil_verts,
                });
            }

            if sf.len() != 2 || sf[0].1 != sf[1].1 {
                return None;
            }
            let patch = sf[0].1;
            let p_info = w.patches[patch as usize];
            if p_info.frozen {
                return None;
            }
            let u_start = *sf[0].0.iter().find(|&&x| x != e[0] && x != e[1]).unwrap();
            let u_end = *sf[1].0.iter().find(|&&x| x != e[0] && x != e[1]).unwrap();
            if !surface_quad_flip_ok(w, patch, e, u_start, u_end, geom) {
                return None;
            }
            let old_min = qmin_iter(ts.iter().map(|&t| tet_q(w, &w.tets[t as usize])));

            match p_info.sig {
                Sig::Bnd(_) => {
                    if !(2..=5).contains(&n) {
                        return None;
                    }
                    let label = w.tlabel[ts[0] as usize];
                    if ts.iter().any(|&t| w.tlabel[t as usize] != label) {
                        return None;
                    }
                    let path = open_path_of(w, &ts, &e, u_start, u_end)?;
                    let mut all_vs = Vec::with_capacity(path.len() + 2);
                    all_vs.push(e[0]);
                    all_vs.push(e[1]);
                    all_vs.extend_from_slice(&path);
                    let vol_tol = 1e-12 * max_edge_len_of_verts(&w.pts, &all_vs).powi(3);
                    let (q_new, tris, _) = solve_open_fan_dp(w, topo, e, &path, vol_tol)?;
                    if !(q_new > old_min + Q_HYST) {
                        return None;
                    }
                    let mut new_tets = Vec::with_capacity(tris.len() * 2);
                    for (i, r, j) in tris {
                        for apex in [e[0], e[1]] {
                            new_tets.push((orient(w, [path[i], path[r], path[j], apex]), label));
                        }
                    }
                    Some(EdgeRemovalPlan {
                        morton,
                        e,
                        old_tets: ts,
                        new_tets,
                        patch_swap: Some((
                            patch,
                            sf[0].0,
                            sf[1].0,
                            fkey(u_start, u_end, e[0]),
                            fkey(u_start, u_end, e[1]),
                        )),
                        stencil_verts,
                    })
                }
                Sig::Iface(l_lo, l_hi) => {
                    if !(4..=6).contains(&n) {
                        return None;
                    }
                    let ts_lo: Vec<u32> = ts
                        .iter()
                        .copied()
                        .filter(|&t| w.tlabel[t as usize] == l_lo)
                        .collect();
                    let ts_hi: Vec<u32> = ts
                        .iter()
                        .copied()
                        .filter(|&t| w.tlabel[t as usize] == l_hi)
                        .collect();
                    if ts_lo.len() < 2 || ts_hi.len() < 2 || ts_lo.len() + ts_hi.len() != n {
                        return None;
                    }
                    plan_two_sided_edge_removal(
                        w,
                        topo,
                        e,
                        morton,
                        patch,
                        sf[0].0,
                        sf[1].0,
                        u_start,
                        u_end,
                        &ts_lo,
                        l_lo,
                        &ts_hi,
                        l_hi,
                        old_min,
                        stencil_verts,
                    )
                }
                Sig::Sheet(_) => {
                    if !(4..=6).contains(&n) {
                        return None;
                    }
                    let (ts0, lab0, ts1, lab1) = split_two_sided_sheet_fans(w, &ts, e, sf[0].0)?;
                    plan_two_sided_edge_removal(
                        w,
                        topo,
                        e,
                        morton,
                        patch,
                        sf[0].0,
                        sf[1].0,
                        u_start,
                        u_end,
                        &ts0,
                        lab0,
                        &ts1,
                        lab1,
                        old_min,
                        stencil_verts,
                    )
                }
            }
        };
    let commit_er =
        |w: &mut Work3, topo: &mut LocalTopo3, lock: &mut Vec<bool>, pl: &EdgeRemovalPlan| {
            for &t in &pl.old_tets {
                let old_tt = w.tets[t as usize];
                topo.remove_tet(t, old_tt);
                w.talive[t as usize] = false;
                lock[t as usize] = true;
            }
            for &(nt, lab) in &pl.new_tets {
                let tid = w.tets.len() as u32;
                w.tets.push(nt);
                w.tlabel.push(lab);
                w.talive.push(true);
                lock.push(true);
                topo.insert_tet(tid, nt);
            }
            if let Some((patch, f0_old, f1_old, f0_new, f1_new)) = pl.patch_swap {
                w.patch_of.remove(&f0_old);
                w.patch_of.remove(&f1_old);
                w.patch_of.insert(f0_new, patch);
                w.patch_of.insert(f1_new, patch);
            }
            topo.n_tets = w.tets.len();
        };

    for _wave in 0..4 {
        if cancelled() || wave_edges.is_empty() {
            break;
        }
        let evals: Vec<Option<EdgeRemovalPlan>> =
            par_map(&wave_edges, 32, |&e| eval_er(w, topo, &lock, e));

        let mut plans: Vec<EdgeRemovalPlan> = evals.into_iter().flatten().collect();
        if plans.is_empty() {
            wave_edges.clear();
            break;
        }
        par_sort_by_unique_key(&mut plans, 128, |p| (p.morton, p.e));
        let ordered: Vec<usize> = (0..plans.len()).collect();
        let (sel_idx, def_idx) =
            mis_ws.extract_independent_ordered(&ordered, w.pts.len(), |i| &plans[i].stencil_verts);
        if sel_idx.is_empty() {
            wave_edges = def_idx.into_iter().map(|i| plans[i].e).collect();
            break;
        }
        let total_new: usize = sel_idx.iter().map(|&i| plans[i].new_tets.len()).sum();
        w.tets.reserve(total_new);
        w.tlabel.reserve(total_new);
        w.talive.reserve(total_new);
        lock.reserve(total_new);

        for pi in sel_idx {
            commit_er(w, topo, &mut lock, &plans[pi]);
            n_done += 1;
        }

        wave_edges = def_idx
            .into_iter()
            .filter_map(|i| {
                let e = plans[i].e;
                (!w.curve_of.contains_key(&e)
                    && topo
                        .edge_tets
                        .get(&e)
                        .is_some_and(|ts| (2..=7).contains(&ts.len()) && !locked(&lock, ts)))
                .then_some(e)
            })
            .collect();
    }

    for (step, e) in wave_edges.into_iter().enumerate() {
        if (step & 63) == 0 && cancelled() {
            break;
        }
        if let Some(pl) = eval_er(w, topo, &lock, e) {
            commit_er(w, topo, &mut lock, &pl);
            n_done += 1;
        }
    }
    n_done
}

/// Splits the tetrahedra around a two-sided `Sig::Sheet` edge into its two one-sided fans across non-patch interior faces.
fn split_two_sided_sheet_fans(
    w: &Work3,
    ts: &[u32],
    e: Edge,
    start_face: [u32; 3],
) -> Option<(Vec<u32>, i32, Vec<u32>, i32)> {
    let seeds: Vec<u32> = ts
        .iter()
        .copied()
        .filter(|&t| start_face.iter().all(|v| w.tets[t as usize].contains(v)))
        .collect();
    if seeds.len() != 2 {
        return None;
    }
    let collect_side = |seed: u32| -> Vec<u32> {
        let mut comp = vec![seed];
        let mut idx = 0;
        while idx < comp.len() {
            let cur = comp[idx];
            idx += 1;
            for (f, _) in tet_faces(&w.tets[cur as usize]) {
                if f.contains(&e[0]) && f.contains(&e[1]) && !w.patch_of.contains_key(&f) {
                    for &other in ts {
                        if !comp.contains(&other)
                            && f.iter().all(|v| w.tets[other as usize].contains(v))
                        {
                            comp.push(other);
                        }
                    }
                }
            }
        }
        comp.sort_unstable();
        comp
    };
    let ts0 = collect_side(seeds[0]);
    let ts1 = collect_side(seeds[1]);
    if ts0.len() < 2 || ts1.len() < 2 || ts0.len() + ts1.len() != ts.len() {
        return None;
    }
    if ts0.iter().any(|t| ts1.contains(t)) {
        return None;
    }
    let lab0 = w.tlabel[ts0[0] as usize];
    let lab1 = w.tlabel[ts1[0] as usize];
    if ts0.iter().any(|&t| w.tlabel[t as usize] != lab0)
        || ts1.iter().any(|&t| w.tlabel[t as usize] != lab1)
    {
        return None;
    }
    Some((ts0, lab0, ts1, lab1))
}

#[allow(clippy::too_many_arguments)]
fn plan_two_sided_edge_removal(
    w: &Work3,
    topo: &LocalTopo3,
    e: Edge,
    morton: u64,
    patch: u32,
    f0: [u32; 3],
    f1: [u32; 3],
    u_start: u32,
    u_end: u32,
    ts0: &[u32],
    lab0: i32,
    ts1: &[u32],
    lab1: i32,
    old_min: f64,
    stencil_verts: Vec<u32>,
) -> Option<EdgeRemovalPlan> {
    let path0 = open_path_of(w, ts0, &e, u_start, u_end)?;
    let path1 = open_path_of(w, ts1, &e, u_start, u_end)?;
    if path0[1..path0.len() - 1]
        .iter()
        .any(|v| path1[1..path1.len() - 1].contains(v))
    {
        return None;
    }
    let mut all_vs = Vec::with_capacity(path0.len() + path1.len());
    all_vs.push(e[0]);
    all_vs.push(e[1]);
    all_vs.extend_from_slice(&path0);
    all_vs.extend_from_slice(&path1[1..path1.len() - 1]);
    let vol_tol = 1e-12 * max_edge_len_of_verts(&w.pts, &all_vs).powi(3);
    let (q0, tris0, root0) = solve_open_fan_dp(w, topo, e, &path0, vol_tol)?;
    let (q1, tris1, root1) = solve_open_fan_dp(w, topo, e, &path1, vol_tol)?;
    let q_new = qmin2(q0, q1);
    if !(q_new > old_min + Q_HYST) {
        return None;
    }
    for apex in [e[0], e[1]] {
        let s0 = tet_volume(&w.pts, &[u_start, u_end, apex, root0]);
        let s1 = tet_volume(&w.pts, &[u_start, u_end, apex, root1]);
        if !s0.is_finite()
            || !s1.is_finite()
            || s0.abs() <= vol_tol
            || s1.abs() <= vol_tol
            || (s0 > 0.0) == (s1 > 0.0)
        {
            return None;
        }
    }
    let old_tets: Vec<u32> = ts0.iter().chain(ts1.iter()).copied().collect();
    let mut new_tets = Vec::with_capacity((tris0.len() + tris1.len()) * 2);
    for (path, tris, lab) in [(&path0, tris0, lab0), (&path1, tris1, lab1)] {
        for (i, r, j) in tris {
            for apex in [e[0], e[1]] {
                new_tets.push((orient(w, [path[i], path[r], path[j], apex]), lab));
            }
        }
    }
    Some(EdgeRemovalPlan {
        morton,
        e,
        old_tets,
        new_tets,
        patch_swap: Some((
            patch,
            f0,
            f1,
            fkey(u_start, u_end, e[0]),
            fkey(u_start, u_end, e[1]),
        )),
        stencil_verts,
    })
}

/// 2-2 surface diagonal swap (`T1`) across boundary (`Sig::Bnd`, 2 tets), material interface (`Sig::Iface`, 4 tets), and two-sided
/// interior sheet (`Sig::Sheet`, 4 tets) patches when quality improves and surface geometry/tags are preserved.
pub fn surface_flip_pass(w: &mut Work3) -> usize {
    surface_flip_pass_with_geom(w, None)
}

/// Like [`surface_flip_pass`], using an optional [`Geometry3`] oracle for curved surface normal & chord-deviation checks (`T1`).
pub fn surface_flip_pass_with_geom(w: &mut Work3, geom: Option<&dyn Geometry3>) -> usize {
    with_work_topo(w, |w, topo| surface_flip_pass_with_topo(w, topo, geom))
}

/// Incremental [`LocalTopo3`] variant of [`surface_flip_pass_with_geom`].
pub fn surface_flip_pass_with_topo(
    w: &mut Work3,
    topo: &mut LocalTopo3,
    geom: Option<&dyn Geometry3>,
) -> usize {
    if cancelled() {
        return 0;
    }
    topo.ensure_synced(w);
    let (lo, inv_span) = world_bounds(&w.pts);
    let mut lock = vec![false; w.tets.len()];
    let mut mis_ws = MortonMisWorkspace::new();
    let mut n_done = 0usize;

    struct SurfaceFlipPlan {
        morton: u64,
        e: Edge,
        old_tets: Vec<u32>,
        new_tets: Vec<([u32; 4], i32)>,
        patch: u32,
        f0_old: [u32; 3],
        f1_old: [u32; 3],
        f0_new: [u32; 3],
        f1_new: [u32; 3],
        stencil_verts: Vec<u32>,
    }

    let mut wave_edges: Vec<Edge> = topo
        .all_edges()
        .into_iter()
        .filter(|e| {
            !w.curve_of.contains_key(e)
                && topo
                    .edge_tets
                    .get(e)
                    .is_some_and(|ts| (ts.len() == 2 || ts.len() == 4) && !locked(&lock, ts))
        })
        .collect();

    let eval_sf =
        |w: &Work3, topo: &LocalTopo3, lock: &[bool], e: Edge| -> Option<SurfaceFlipPlan> {
            if w.curve_of.contains_key(&e) {
                return None;
            }
            let ts_ref = topo.edge_tets.get(&e)?;
            let n_ts = ts_ref.len();
            if (n_ts != 2 && n_ts != 4) || locked(lock, ts_ref) {
                return None;
            }
            let ts = ts_ref.clone();
            let sf = surface_faces_on(w, topo, &e);
            if sf.len() != 2 || sf[0].1 != sf[1].1 {
                return None;
            }
            let p = sf[0].1;
            let p_info = w.patches[p as usize];
            if p_info.frozen {
                return None;
            }
            let c = *sf[0].0.iter().find(|&&x| x != e[0] && x != e[1]).unwrap();
            let d = *sf[1].0.iter().find(|&&x| x != e[0] && x != e[1]).unwrap();
            if !surface_quad_flip_ok(w, p, e, c, d, geom) {
                return None;
            }
            let morton = morton3_63(
                mid3(w.pts[e[0] as usize], w.pts[e[1] as usize]),
                lo,
                inv_span,
            );

            match p_info.sig {
                Sig::Bnd(_) => {
                    if n_ts != 2 || w.tlabel[ts[0] as usize] != w.tlabel[ts[1] as usize] {
                        return None;
                    }
                    let others = |t: u32| -> Vec<u32> {
                        w.tets[t as usize]
                            .iter()
                            .copied()
                            .filter(|&y| y != e[0] && y != e[1])
                            .collect()
                    };
                    let (o0, o1) = (others(ts[0]), others(ts[1]));
                    let &xv = o0.iter().find(|y| o1.contains(y))?;
                    if xv == c || xv == d || w.patch_of.contains_key(&fkey(e[0], e[1], xv)) {
                        return None;
                    }
                    let cand_faces = [fkey(c, d, xv), fkey(c, d, e[0]), fkey(c, d, e[1])];
                    if cand_faces
                        .iter()
                        .any(|&f| w.patch_of.contains_key(&f) || topo.has_face_excluding(w, f, &ts))
                    {
                        return None;
                    }
                    let mut stencil_verts = vec![e[0], e[1], c, d, xv];
                    stencil_verts.sort_unstable();
                    stencil_verts.dedup();
                    let vol_tol = 1e-12 * max_edge_len_of_verts(&w.pts, &stencil_verts).powi(3);
                    let (va, vb) = (
                        tet_volume(&w.pts, &[c, xv, d, e[0]]),
                        tet_volume(&w.pts, &[c, xv, d, e[1]]),
                    );
                    if !va.is_finite()
                        || !vb.is_finite()
                        || va.abs() <= vol_tol
                        || vb.abs() <= vol_tol
                        || (va > 0.0) == (vb > 0.0)
                    {
                        return None;
                    }
                    let v_old0 = tet_volume(&w.pts, &[e[0], e[1], c, xv]);
                    let v_old1 = tet_volume(&w.pts, &[e[0], e[1], xv, d]);
                    if !v_old0.is_finite()
                        || !v_old1.is_finite()
                        || (v_old0 > 0.0) != (v_old1 > 0.0)
                        || (vb > 0.0) != (v_old0 > 0.0)
                    {
                        return None;
                    }
                    let new = [orient(w, [c, xv, d, e[0]]), orient(w, [c, xv, d, e[1]])];
                    let old_min = qmin_iter(ts.iter().map(|&t| tet_q(w, &w.tets[t as usize])));
                    let new_min = qmin_iter(new.iter().map(|t| tet_q(w, t)));
                    if !(new_min > old_min + Q_HYST) {
                        return None;
                    }
                    let label = w.tlabel[ts[0] as usize];
                    Some(SurfaceFlipPlan {
                        morton,
                        e,
                        old_tets: ts,
                        new_tets: vec![(new[0], label), (new[1], label)],
                        patch: p,
                        f0_old: sf[0].0,
                        f1_old: sf[1].0,
                        f0_new: fkey(c, d, e[0]),
                        f1_new: fkey(c, d, e[1]),
                        stencil_verts,
                    })
                }
                Sig::Iface(_, _) | Sig::Sheet(_) => {
                    if n_ts != 4 {
                        return None;
                    }
                    let tc: Vec<u32> = ts
                        .iter()
                        .copied()
                        .filter(|&t| sf[0].0.iter().all(|v| w.tets[t as usize].contains(v)))
                        .collect();
                    if tc.len() != 2 {
                        return None;
                    }
                    let apex_of_f0 = |t: u32| {
                        *w.tets[t as usize]
                            .iter()
                            .find(|v| !sf[0].0.contains(v))
                            .unwrap()
                    };
                    let (x0, x1) = (apex_of_f0(tc[0]), apex_of_f0(tc[1]));
                    if x0 == x1 || x0 == d || x1 == d {
                        return None;
                    }
                    let find_td = |x: u32| -> Option<u32> {
                        ts.iter().copied().find(|&t| {
                            t != tc[0]
                                && t != tc[1]
                                && sf[1].0.iter().all(|v| w.tets[t as usize].contains(v))
                                && w.tets[t as usize].contains(&x)
                        })
                    };
                    let (td0, td1) = (find_td(x0)?, find_td(x1)?);
                    let (lab0, lab1) = (w.tlabel[tc[0] as usize], w.tlabel[tc[1] as usize]);
                    if w.tlabel[td0 as usize] != lab0 || w.tlabel[td1 as usize] != lab1 {
                        return None;
                    }
                    if let Sig::Iface(l_lo, l_hi) = p_info.sig {
                        if !(lab0.min(lab1) == l_lo && lab0.max(lab1) == l_hi && lab0 != lab1) {
                            return None;
                        }
                    }
                    if w.patch_of.contains_key(&fkey(e[0], e[1], x0))
                        || w.patch_of.contains_key(&fkey(e[0], e[1], x1))
                    {
                        return None;
                    }
                    let cand_faces = [
                        fkey(c, d, x0),
                        fkey(c, d, x1),
                        fkey(c, d, e[0]),
                        fkey(c, d, e[1]),
                    ];
                    if cand_faces
                        .iter()
                        .any(|&f| w.patch_of.contains_key(&f) || topo.has_face_excluding(w, f, &ts))
                    {
                        return None;
                    }
                    let mut stencil_verts = vec![e[0], e[1], c, d, x0, x1];
                    stencil_verts.sort_unstable();
                    stencil_verts.dedup();
                    let vol_tol = 1e-12 * max_edge_len_of_verts(&w.pts, &stencil_verts).powi(3);
                    for x in [x0, x1] {
                        let va = tet_volume(&w.pts, &[c, x, d, e[0]]);
                        let vb = tet_volume(&w.pts, &[c, x, d, e[1]]);
                        let vo0 = tet_volume(&w.pts, &[e[0], e[1], c, x]);
                        let vo1 = tet_volume(&w.pts, &[e[0], e[1], x, d]);
                        if !va.is_finite()
                            || !vb.is_finite()
                            || !vo0.is_finite()
                            || !vo1.is_finite()
                            || va.abs() <= vol_tol
                            || vb.abs() <= vol_tol
                            || (va > 0.0) == (vb > 0.0)
                            || (vo0 > 0.0) != (vo1 > 0.0)
                            || (vb > 0.0) != (vo0 > 0.0)
                        {
                            return None;
                        }
                    }
                    for apex in [e[0], e[1]] {
                        let s0 = tet_volume(&w.pts, &[c, d, apex, x0]);
                        let s1 = tet_volume(&w.pts, &[c, d, apex, x1]);
                        if !s0.is_finite()
                            || !s1.is_finite()
                            || s0.abs() <= vol_tol
                            || s1.abs() <= vol_tol
                            || (s0 > 0.0) == (s1 > 0.0)
                        {
                            return None;
                        }
                    }
                    let new0 = [orient(w, [c, x0, d, e[0]]), orient(w, [c, x0, d, e[1]])];
                    let new1 = [orient(w, [c, x1, d, e[0]]), orient(w, [c, x1, d, e[1]])];
                    let old_min = qmin_iter(ts.iter().map(|&t| tet_q(w, &w.tets[t as usize])));
                    let new_min = qmin2(
                        qmin_iter(new0.iter().map(|t| tet_q(w, t))),
                        qmin_iter(new1.iter().map(|t| tet_q(w, t))),
                    );
                    if !(new_min > old_min + Q_HYST) {
                        return None;
                    }
                    Some(SurfaceFlipPlan {
                        morton,
                        e,
                        old_tets: ts,
                        new_tets: vec![
                            (new0[0], lab0),
                            (new0[1], lab0),
                            (new1[0], lab1),
                            (new1[1], lab1),
                        ],
                        patch: p,
                        f0_old: sf[0].0,
                        f1_old: sf[1].0,
                        f0_new: fkey(c, d, e[0]),
                        f1_new: fkey(c, d, e[1]),
                        stencil_verts,
                    })
                }
            }
        };
    let commit_sf =
        |w: &mut Work3, topo: &mut LocalTopo3, lock: &mut Vec<bool>, pl: &SurfaceFlipPlan| {
            for &t in &pl.old_tets {
                let old_tt = w.tets[t as usize];
                topo.remove_tet(t, old_tt);
                w.talive[t as usize] = false;
                lock[t as usize] = true;
            }
            for &(t, lab) in &pl.new_tets {
                let tid = w.tets.len() as u32;
                w.tets.push(t);
                w.tlabel.push(lab);
                w.talive.push(true);
                lock.push(true);
                topo.insert_tet(tid, t);
            }
            w.patch_of.remove(&pl.f0_old);
            w.patch_of.remove(&pl.f1_old);
            w.patch_of.insert(pl.f0_new, pl.patch);
            w.patch_of.insert(pl.f1_new, pl.patch);
            topo.n_tets = w.tets.len();
        };

    for _wave in 0..4 {
        if cancelled() || wave_edges.is_empty() {
            break;
        }
        let evals: Vec<Option<SurfaceFlipPlan>> =
            par_map(&wave_edges, 32, |&e| eval_sf(w, topo, &lock, e));

        let mut plans: Vec<SurfaceFlipPlan> = evals.into_iter().flatten().collect();
        if plans.is_empty() {
            wave_edges.clear();
            break;
        }
        par_sort_by_unique_key(&mut plans, 128, |p| (p.morton, p.e));
        let ordered: Vec<usize> = (0..plans.len()).collect();
        let (sel_idx, def_idx) =
            mis_ws.extract_independent_ordered(&ordered, w.pts.len(), |i| &plans[i].stencil_verts);
        if sel_idx.is_empty() {
            wave_edges = def_idx.into_iter().map(|i| plans[i].e).collect();
            break;
        }
        let total_new: usize = sel_idx.iter().map(|&i| plans[i].new_tets.len()).sum();
        w.tets.reserve(total_new);
        w.tlabel.reserve(total_new);
        w.talive.reserve(total_new);
        lock.reserve(total_new);

        for pi in sel_idx {
            commit_sf(w, topo, &mut lock, &plans[pi]);
            n_done += 1;
        }

        wave_edges = def_idx
            .into_iter()
            .filter_map(|i| {
                let e = plans[i].e;
                (!w.curve_of.contains_key(&e)
                    && topo
                        .edge_tets
                        .get(&e)
                        .is_some_and(|ts| (ts.len() == 2 || ts.len() == 4) && !locked(&lock, ts)))
                .then_some(e)
            })
            .collect();
    }

    for (step, e) in wave_edges.into_iter().enumerate() {
        if (step & 63) == 0 && cancelled() {
            break;
        }
        if let Some(pl) = eval_sf(w, topo, &lock, e) {
            commit_sf(w, topo, &mut lock, &pl);
            n_done += 1;
        }
    }

    n_done
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::adapt::field::UniformSize;
    use crate::adapt::geom3::{FacetGeometry, SphereProjector};
    use crate::adapt::metric::{identity, isotropic};
    use crate::adapt::topo3::{Face, PatchInfo, TopoOptions3};
    use crate::mesh::fixtures::box_tet;

    fn positive_tets(pts: &[[f64; 3]], raw: Vec<[u32; 4]>) -> Vec<[u32; 4]> {
        raw.into_iter()
            .map(|mut t| {
                if tet_volume(pts, &t) < 0.0 {
                    t.swap(2, 3);
                }
                assert!(tet_volume(pts, &t) > 0.0);
                t
            })
            .collect()
    }

    fn build_valid_work(
        pts: Vec<[f64; 3]>,
        met: Vec<Sym<3>>,
        tets: Vec<[u32; 4]>,
        tlabel: Vec<i32>,
        sheet_faces: &[(Face, i32, [f64; 3])],
    ) -> Work3 {
        let mut on_face: std::collections::BTreeMap<Face, Vec<(usize, u32)>> =
            std::collections::BTreeMap::new();
        for (ti, tt) in tets.iter().enumerate() {
            for (f, opp) in tet_faces(tt) {
                on_face.entry(f).or_default().push((ti, opp));
            }
        }
        let mut patches = Vec::new();
        let mut patch_of = FxMap::default();
        let mut pid_by_sig: std::collections::BTreeMap<Sig, u32> =
            std::collections::BTreeMap::new();
        for (f, ts) in &on_face {
            let sig_opt =
                if let Some(&(_, lab, n_ref)) = sheet_faces.iter().find(|(sf, _, _)| sf == f) {
                    let id = *pid_by_sig.entry(Sig::Sheet(lab)).or_insert_with(|| {
                        patches.push(PatchInfo {
                            sig: Sig::Sheet(lab),
                            frozen: false,
                            normal: Some(n_ref),
                            face_id: Some(lab),
                        });
                        (patches.len() - 1) as u32
                    });
                    patch_of.insert(*f, id);
                    continue;
                } else if ts.len() == 1 {
                    Some(Sig::Bnd(1))
                } else if w_diff(tlabel[ts[0].0], tlabel[ts[1].0]) {
                    let (a, b) = (tlabel[ts[0].0], tlabel[ts[1].0]);
                    Some(Sig::Iface(a.min(b), a.max(b)))
                } else {
                    None
                };
            if let Some(sig) = sig_opt {
                let id = *pid_by_sig.entry(sig).or_insert_with(|| {
                    patches.push(PatchInfo {
                        sig,
                        frozen: false,
                        normal: None,
                        face_id: Some(1),
                    });
                    (patches.len() - 1) as u32
                });
                patch_of.insert(*f, id);
            }
        }
        fn w_diff(a: i32, b: i32) -> bool {
            a != b
        }
        // Mark edges separating distinct patches as creases so Work3::check() holds on boundary-interface rims.
        let mut on_edge: std::collections::BTreeMap<Edge, Vec<u32>> =
            std::collections::BTreeMap::new();
        for (&f, &pid) in &patch_of {
            for (u, v) in [(f[0], f[1]), (f[0], f[2]), (f[1], f[2])] {
                on_edge.entry(ekey(u, v)).or_default().push(pid);
            }
        }
        let mut curve_of = FxMap::default();
        let mut curves = Vec::new();
        for (e, pids) in &on_edge {
            if pids.len() != 2 || pids[0] != pids[1] {
                if curves.is_empty() {
                    curves.push(crate::adapt::topo3::CurveInfo {
                        sigs: vec![Sig::Bnd(1)],
                        frozen: false,
                        crease_id: Some(0),
                    });
                }
                curve_of.insert(*e, 0);
            }
        }
        let mut n_crease = vec![0usize; pts.len()];
        for e in curve_of.keys() {
            n_crease[e[0] as usize] += 1;
            n_crease[e[1] as usize] += 1;
        }
        let mut v_patch: Vec<Option<u32>> = vec![None; pts.len()];
        for (&f, &pid) in &patch_of {
            for &v in &f {
                v_patch[v as usize] = Some(pid);
            }
        }
        let vclass = (0..pts.len())
            .map(|v| match (v_patch[v], n_crease[v]) {
                (None, 0) => VClass3::Interior,
                (Some(p), 0) => VClass3::Surface(p),
                (_, 2) => VClass3::Crease(0),
                _ => VClass3::Corner,
            })
            .collect();
        let n_t = tets.len();
        let w = Work3 {
            pts,
            met,
            vclass,
            tets,
            tlabel,
            talive: vec![true; n_t],
            patches,
            curves,
            patch_of,
            curve_of,
            topo_cache: None,
        };
        w.check().unwrap();
        w
    }

    #[test]
    fn collapse_eval_rejects_same_side_interior_face_overlap_without_sheets() {
        let pts = vec![
            [0.0, 0.0, -0.5],
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.2, 0.2, 0.8],
            [0.2, 0.2, 0.4],
        ];
        let tets = positive_tets(&pts, vec![[0, 1, 2, 3], [1, 2, 3, 4], [0, 2, 3, 5]]);
        let w = Work3 {
            pts,
            met: vec![identity::<3>(); 6],
            vclass: vec![VClass3::Interior; 6],
            tets,
            tlabel: vec![1, 1, 1],
            talive: vec![true, true, true],
            patches: vec![],
            curves: vec![],
            patch_of: FxMap::default(),
            curve_of: FxMap::default(),
            topo_cache: None,
        };
        let topo = LocalTopo3::from_work(&w);
        let opt = AdaptOptions3 {
            collapse_qmin: 0.0,
            ..AdaptOptions3::default()
        };
        assert!(collapse_eval(&w, &topo, 0, 1, None, &opt, false).is_none());
    }

    #[test]
    fn surface_flip_pass_blocks_colliding_face_without_sheets() {
        let pts = vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [1.0, -0.3, 0.0],
            [1.0, 0.3, 0.0],
            [1.0, 0.0, 0.8],
            [2.0, 0.0, 1.2],
        ];
        let tets = positive_tets(&pts, vec![[0, 1, 2, 4], [0, 3, 1, 4], [2, 3, 4, 5]]);
        let mut patch_of = FxMap::default();
        patch_of.insert(fkey(0, 1, 2), 0);
        patch_of.insert(fkey(0, 1, 3), 0);
        let mut w = Work3 {
            pts,
            met: vec![identity::<3>(); 6],
            vclass: vec![VClass3::Surface(0); 6],
            tets,
            tlabel: vec![1, 1, 1],
            talive: vec![true, true, true],
            patches: vec![PatchInfo {
                sig: Sig::Bnd(1),
                frozen: false,
                normal: None,
                face_id: Some(1),
            }],
            curves: vec![],
            patch_of,
            curve_of: FxMap::default(),
            topo_cache: None,
        };
        assert_eq!(surface_flip_pass(&mut w), 0);
    }

    #[test]
    fn two_three_flip_is_scale_invariant_at_nanometre_scale() {
        // Two flat slivers sharing interior face [0, 1, 2] with close apexes 3 and 4:
        // 2-3 flip replaces 2 poor tets with 3 high-quality tets around short edge (3, 4).
        let base_pts = [
            [1.0, 0.0, 0.0],
            [-0.5, 0.866_025_403_784_438_6, 0.0],
            [-0.5, -0.866_025_403_784_438_6, 0.0],
            [0.0, 0.0, 0.15],
            [0.0, 0.0, -0.15],
        ];
        let run_at_scale = |s: f64| -> (usize, usize) {
            let pts: Vec<[f64; 3]> = base_pts
                .iter()
                .map(|p| [p[0] * s, p[1] * s, p[2] * s])
                .collect();
            let tets = positive_tets(&pts, vec![[0, 1, 2, 3], [0, 2, 1, 4]]);
            let mut w = build_valid_work(pts, vec![isotropic::<3>(s); 5], tets, vec![1, 1], &[]);
            let flips = flip_pass(&mut w);
            w.check().unwrap();
            w.topo_cache
                .as_ref()
                .unwrap()
                .check_against_work(&w)
                .unwrap();
            (flips, w.n_alive())
        };
        let (f_unit, alive_unit) = run_at_scale(1.0);
        let (f_nano, alive_nano) = run_at_scale(1e-9);
        assert_eq!(f_unit, 1);
        assert_eq!(alive_unit, 3);
        assert_eq!((f_nano, alive_nano), (f_unit, alive_unit));
    }

    #[test]
    fn two_two_surface_flip_supports_interface_sheet_and_curved_sphere() {
        // 4-tet bipyramid over quad (0, 2, 1, 3) on z = 0 with stretched diagonal (0, 1) of length 2.6 vs (2, 3) of length 0.8.
        let pts = vec![
            [-1.3, 0.0, 0.0],
            [1.3, 0.0, 0.0],
            [0.0, -0.4, 0.0],
            [0.0, 0.4, 0.0],
            [0.0, 0.0, 0.9],
            [0.0, 0.0, -0.9],
        ];
        let raw_tets = vec![[0, 1, 2, 4], [0, 3, 1, 4], [0, 2, 1, 5], [0, 1, 3, 5]];

        // 1. Sig::Iface(1, 2) 2-2 flip preserving regions 1 (z > 0) and 2 (z < 0).
        let mut w_iface = build_valid_work(
            pts.clone(),
            vec![identity::<3>(); 6],
            positive_tets(&pts, raw_tets.clone()),
            vec![1, 1, 2, 2],
            &[],
        );
        let iface_pid = *w_iface.patch_of.get(&fkey(0, 1, 2)).unwrap();
        assert_eq!(w_iface.patches[iface_pid as usize].sig, Sig::Iface(1, 2));
        assert_eq!(surface_flip_pass(&mut w_iface), 1);
        w_iface.check().unwrap();
        assert_eq!(w_iface.patch_of.get(&fkey(2, 3, 0)), Some(&iface_pid));
        assert_eq!(w_iface.patch_of.get(&fkey(2, 3, 1)), Some(&iface_pid));

        // 2. Sig::Sheet(9) 2-2 flip inside uniform region 1 preserving sheet tag and normal.
        let sheet_faces = [
            (fkey(0, 1, 2), 9, [0.0, 0.0, 1.0]),
            (fkey(0, 1, 3), 9, [0.0, 0.0, 1.0]),
        ];
        let mut w_sheet = build_valid_work(
            pts.clone(),
            vec![identity::<3>(); 6],
            positive_tets(&pts, raw_tets),
            vec![1, 1, 1, 1],
            &sheet_faces,
        );
        let sheet_pid = *w_sheet.patch_of.get(&fkey(0, 1, 2)).unwrap();
        assert_eq!(w_sheet.patches[sheet_pid as usize].sig, Sig::Sheet(9));
        assert_eq!(surface_flip_pass(&mut w_sheet), 1);
        w_sheet.check().unwrap();
        let (m_sheet, _) = w_sheet.to_mesh();
        m_sheet.check_with_sheets(&[9]).unwrap();

        // 3. Curved outer boundary 2-2 flip on a sphere of radius R = 3.0 using `SphereProjector`.
        let r = 3.0_f64;
        let on_sphere = |x: f64, y: f64| -> [f64; 3] { [x, y, (r * r - x * x - y * y).sqrt()] };
        let c_pts = vec![
            on_sphere(-0.9, 0.0),
            on_sphere(0.9, 0.0),
            on_sphere(0.0, -0.35),
            on_sphere(0.0, 0.35),
            [0.0, 0.0, 1.8],
        ];
        let mut w_curv = build_valid_work(
            c_pts.clone(),
            vec![identity::<3>(); 5],
            positive_tets(&c_pts, vec![[0, 1, 2, 4], [0, 3, 1, 4]]),
            vec![1, 1],
            &[],
        );
        // Put the two spherical cap triangles on their own boundary patch (patch 1) separated from the side cone faces.
        w_curv.patches.push(PatchInfo {
            sig: Sig::Bnd(2),
            frozen: false,
            normal: None,
            face_id: Some(2),
        });
        if w_curv.curves.is_empty() {
            w_curv.curves.push(crate::adapt::topo3::CurveInfo {
                sigs: vec![Sig::Bnd(1), Sig::Bnd(2)],
                frozen: false,
                crease_id: Some(0),
            });
        }
        let cap_pid = (w_curv.patches.len() - 1) as u32;
        w_curv.patch_of.insert(fkey(0, 1, 2), cap_pid);
        w_curv.patch_of.insert(fkey(0, 1, 3), cap_pid);
        for (u, v) in [(0, 2), (2, 1), (1, 3), (3, 0)] {
            w_curv.curve_of.insert(ekey(u, v), 0);
        }
        w_curv.vclass = vec![
            VClass3::Crease(0),
            VClass3::Crease(0),
            VClass3::Crease(0),
            VClass3::Crease(0),
            VClass3::Surface(0),
        ];
        w_curv.topo_cache = None;
        w_curv.check().unwrap();
        let sp = SphereProjector::new([0.0, 0.0, 0.0], r);
        assert_eq!(surface_flip_pass_with_geom(&mut w_curv, Some(&sp)), 1);
        w_curv.check().unwrap();
        assert_eq!(w_curv.patch_of.get(&fkey(2, 3, 0)), Some(&cap_pid));
        assert_eq!(w_curv.patch_of.get(&fkey(2, 3, 1)), Some(&cap_pid));
    }

    #[test]
    fn boundary_and_interface_edge_removal_replaces_open_tet_fans_preserving_tags() {
        // 3-tet open boundary fan around long stretched boundary edge (0, 1) on z = 0:
        // path = [2, 3, 4, 5] where 2 and 5 lie on z = 0 and 3, 4 form an interior arch in z > 0.
        let pts = vec![
            [-1.4, 0.0, 0.0],   // 0 (e[0])
            [1.4, 0.0, 0.0],    // 1 (e[1])
            [0.0, -0.45, 0.0],  // 2 (u_start on z = 0)
            [0.0, -0.25, 0.55], // 3 (interior fan)
            [0.0, 0.25, 0.55],  // 4 (interior fan)
            [0.0, 0.45, 0.0],   // 5 (u_end on z = 0)
        ];
        let tets = positive_tets(&pts, vec![[0, 1, 2, 3], [0, 1, 3, 4], [0, 1, 4, 5]]);
        let mut w = build_valid_work(
            pts.clone(),
            vec![identity::<3>(); 6],
            tets,
            vec![1, 1, 1],
            &[],
        );
        // Separate z = 0 patch (pid_z0) from upper dome boundary faces so (0, 1) is an interior edge of patch pid_z0.
        w.patches.push(PatchInfo {
            sig: Sig::Bnd(2),
            frozen: false,
            normal: None,
            face_id: Some(2),
        });
        if w.curves.is_empty() {
            w.curves.push(crate::adapt::topo3::CurveInfo {
                sigs: vec![Sig::Bnd(1), Sig::Bnd(2)],
                frozen: false,
                crease_id: Some(0),
            });
        }
        let pid_z0 = (w.patches.len() - 1) as u32;
        w.patch_of.insert(fkey(0, 1, 2), pid_z0);
        w.patch_of.insert(fkey(0, 1, 5), pid_z0);
        for (u, v) in [(0, 2), (2, 1), (1, 5), (5, 0)] {
            w.curve_of.insert(ekey(u, v), 0);
        }
        for v in [0usize, 1, 2, 5] {
            w.vclass[v] = VClass3::Crease(0);
        }
        w.vclass[3] = VClass3::Surface(0);
        w.vclass[4] = VClass3::Surface(0);
        w.topo_cache = None;
        w.check().unwrap();

        assert_eq!(edge_removal_pass(&mut w), 1);
        w.check().unwrap();
        w.topo_cache
            .as_ref()
            .unwrap()
            .check_against_work(&w)
            .unwrap();
        assert_eq!(w.n_alive(), 4);
        assert!(!all_edges_of(&w).contains(&ekey(0, 1)));
        assert_eq!(w.patch_of.get(&fkey(2, 5, 0)), Some(&pid_z0));
        assert_eq!(w.patch_of.get(&fkey(2, 5, 1)), Some(&pid_z0));

        // 5-tet two-sided Sig::Iface(1, 2) edge removal: 3 tets in z > 0 (label 1) + 2 tets in z < 0 (label 2).
        let mut pts_if = pts;
        pts_if.push([0.0, 0.0, -0.65]); // 6 (apex on z < 0 side)
        let tets_if = positive_tets(
            &pts_if,
            vec![
                [0, 1, 2, 3],
                [0, 1, 3, 4],
                [0, 1, 4, 5],
                [0, 2, 1, 6],
                [0, 1, 5, 6],
            ],
        );
        let mut w_if = build_valid_work(
            pts_if,
            vec![identity::<3>(); 7],
            tets_if,
            vec![1, 1, 1, 2, 2],
            &[],
        );
        let iface_pid = w_if
            .patches
            .iter()
            .position(|p| p.sig == Sig::Iface(1, 2))
            .unwrap() as u32;
        assert_eq!(edge_removal_pass(&mut w_if), 1);
        w_if.check().unwrap();
        assert!(!all_edges_of(&w_if).contains(&ekey(0, 1)));
        assert_eq!(w_if.patch_of.get(&fkey(2, 5, 0)), Some(&iface_pid));
        assert_eq!(w_if.patch_of.get(&fkey(2, 5, 1)), Some(&iface_pid));
    }

    #[test]
    fn analytic_curved_collapse_guard_allows_smooth_sphere_coarsening_and_blocks_excess_chord() {
        // Build a curved cap fan around central vertex 0 at the north pole (0, 0, R) surrounded by a 4-vertex ring on the sphere,
        // steep enough (`ang = 0.78`, `dot(n0, n1) ~ 0.864 < 0.9`) that the old hardcoded `dot < 0.9` guard blocked coarsening.
        let r = 1.0_f64;
        let ang = 0.78_f64;
        let (sa, ca) = (ang.sin(), ang.cos());
        let pts = vec![
            [0.0, 0.0, r],          // 0: pole (Surface)
            [r * sa, 0.0, r * ca],  // 1: +x on ring
            [0.0, r * sa, r * ca],  // 2: +y on ring
            [-r * sa, 0.0, r * ca], // 3: -x on ring
            [0.0, -r * sa, r * ca], // 4: -y on ring
            [0.0, 0.0, -0.4],       // 5: bottom apex
        ];
        let tets = positive_tets(
            &pts,
            vec![[0, 1, 2, 5], [0, 2, 3, 5], [0, 3, 4, 5], [0, 4, 1, 5]],
        );
        let mut w = build_valid_work(
            pts,
            vec![isotropic::<3>(2.0); 6],
            tets,
            vec![1, 1, 1, 1],
            &[],
        );
        // Separate the 4 cap faces onto spherical patch `cap_pid` so vertex 0 has VClass3::Surface(cap_pid).
        w.patches.push(PatchInfo {
            sig: Sig::Bnd(2),
            frozen: false,
            normal: None,
            face_id: Some(2),
        });
        if w.curves.is_empty() {
            w.curves.push(crate::adapt::topo3::CurveInfo {
                sigs: vec![Sig::Bnd(1), Sig::Bnd(2)],
                frozen: false,
                crease_id: Some(0),
            });
        }
        let cap_pid = (w.patches.len() - 1) as u32;
        for f in [fkey(0, 1, 2), fkey(0, 2, 3), fkey(0, 3, 4), fkey(0, 4, 1)] {
            w.patch_of.insert(f, cap_pid);
        }
        for (u, v) in [(1, 2), (2, 3), (3, 4), (4, 1)] {
            w.curve_of.insert(ekey(u, v), 0);
        }
        w.vclass[0] = VClass3::Surface(cap_pid);
        w.vclass[1..=4].fill(VClass3::Crease(0));
        w.vclass[5] = VClass3::Surface(0);
        w.topo_cache = None;
        w.check().unwrap();

        let sp = SphereProjector::new([0.0, 0.0, 0.0], r);
        let topo = LocalTopo3::from_work(&w);
        // Tight chord limit (max_chord_dev = 0.01) blocks collapsing 0 -> 1 because the across-cap chord (1, 3) has sagitta ~ 0.289.
        let strict_opt = AdaptOptions3 {
            collapse_qmin: 0.01,
            lmax: 2.0,
            max_chord_dev: Some(0.01),
            ..AdaptOptions3::default()
        };
        assert!(collapse_eval(&w, &topo, 0, 1, Some(&sp), &strict_opt, false).is_none());

        // Permissive chord bound allows coarsening 0 -> 1 cleanly past the old 25.8-deg (`dot < 0.9`) wall while keeping Work3 valid.
        let coarse_opt = AdaptOptions3 {
            collapse_qmin: 0.01,
            lmax: 2.0,
            max_chord_dev: Some(0.35),
            ..AdaptOptions3::default()
        };
        assert!(collapse_eval(&w, &topo, 0, 1, Some(&sp), &coarse_opt, false).is_some());
        assert_eq!(collapse_pass_with_geom(&mut w, Some(&sp), &coarse_opt), 1);
        w.check().unwrap();
    }

    #[test]
    fn incremental_local_topo3_stays_in_exact_parity_across_all_sweeps_and_cancellation() {
        let m = box_tet([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], [3, 3, 3]);
        let fine = UniformSize(0.22);
        let mut w = Work3::from_mesh(&m, &fine, &TopoOptions3::default()).unwrap();
        let geom = FacetGeometry::from_work(&w);
        let opt = AdaptOptions3::default();
        let mut topo = LocalTopo3::from_work(&w);
        topo.check_against_work(&w).unwrap();

        assert!(split_pass_with_topo(&mut w, &mut topo, &fine, &geom, &opt, true) > 0);
        topo.check_against_work(&w).unwrap();
        w.check().unwrap();

        let _ = flip_pass_with_topo(&mut w, &mut topo);
        topo.check_against_work(&w).unwrap();
        w.check().unwrap();

        // Switch to a coarser metric so collapse, edge removal, surface flip, and smooth all exercise live mutations.
        let coarse = UniformSize(0.45);
        for (m_slot, pt) in w.met.iter_mut().zip(&w.pts) {
            *m_slot = coarse.at(pt);
        }
        assert!(collapse_pass_with_topo(&mut w, &mut topo, Some(&geom), &opt) > 0);
        topo.check_against_work(&w).unwrap();
        w.check().unwrap();

        let _ = edge_removal_pass_with_topo(&mut w, &mut topo, Some(&geom));
        topo.check_against_work(&w).unwrap();
        w.check().unwrap();

        let _ = surface_flip_pass_with_topo(&mut w, &mut topo, Some(&geom));
        topo.check_against_work(&w).unwrap();
        w.check().unwrap();

        let _ = smooth_pass_with_topo(&mut w, &topo, &coarse, &geom, &opt);
        topo.check_against_work(&w).unwrap();
        w.check().unwrap();

        compact_tets_with_topo(&mut w, &mut topo);
        topo.check_against_work(&w).unwrap();
        w.check().unwrap();

        // Cooperative cancellation exits cleanly without panicking and preserves mesh + topo invariants.
        let prog = crate::progress::Progress::new();
        prog.cancel();
        let _guard = crate::progress::install(&prog);
        assert_eq!(
            split_pass_with_topo(&mut w, &mut topo, &fine, &geom, &opt, false),
            0
        );
        assert_eq!(
            collapse_pass_with_topo(&mut w, &mut topo, Some(&geom), &opt),
            0
        );
        assert_eq!(flip_pass_with_topo(&mut w, &mut topo), 0);
        assert_eq!(
            edge_removal_pass_with_topo(&mut w, &mut topo, Some(&geom)),
            0
        );
        assert_eq!(
            surface_flip_pass_with_topo(&mut w, &mut topo, Some(&geom)),
            0
        );
        assert_eq!(smooth_pass_with_topo(&mut w, &topo, &fine, &geom, &opt), 0);
        w.check().unwrap();
        topo.check_against_work(&w).unwrap();
    }
}
