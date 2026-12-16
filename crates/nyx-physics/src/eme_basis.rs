// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Generative EME modal field basis (`EmeFieldBasis`) and analytical 3D evaluator (`EmeFieldEvaluator`).

use crate::error::Error;
use crate::result::SolveResult;
use femcore::edge::{cell_data, edge_basis, tri_g, CellData};
use femcore::fem::{geometry, shape, Geometry};
use femcore::linalg::csr::{c, C};
use femcore::mesh::SimplexMesh;
use femcore::section::PROP_SIGN;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

const MU0: f64 = 4.0e-7 * PI;

/// Compact 2D eigenmode basis for one BLAKE3-deduplicated slice in [`EmeFieldBasis`].
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
pub struct EmeBasisSlice {
    pub order: usize,
    pub n_modes: usize,
    pub n_edge_dofs: usize,
    pub n_scalar_dofs: usize,
    /// Flattened `[n_points, 2]` cross-section coordinates `(x, z)` in metres.
    pub points: Vec<f64>,
    /// Flattened `[n_cells, 3]` triangle vertex indices.
    pub cells: Vec<u32>,
    /// Per-triangle domain labels `[n_cells]`.
    pub cell_labels: Vec<i32>,
    pub neff_fwd: Vec<[f64; 2]>,
    pub neff_bwd: Vec<[f64; 2]>,
    pub beta_fwd: Vec<[f64; 2]>,
    pub beta_bwd: Vec<[f64; 2]>,
    /// Flattened `[n_modes * n_edge_dofs * 2]` tangential `E_t` DOFs (`re, im`).
    pub et: Vec<f64>,
    /// Flattened `[n_modes * n_scalar_dofs * 2]` axial `phi` DOFs (`re, im`).
    pub phi: Vec<f64>,
    /// Optional flattened `[n_cells * 18]` inverse permeability tensors `mu_r^{-1}` (wafer axes, empty when `I`).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mui_wafer: Vec<f64>,
}

/// Segment amplitude mapping along propagation `+y` in [`EmeFieldBasis`].
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
pub struct EmeBasisSegment {
    pub y_mesh_lo: f64,
    pub y_mesh_hi: f64,
    pub length_m: f64,
    pub unique_slice: usize,
    pub n_modes: usize,
    pub a_seg: Vec<[f64; 2]>,
    pub b_seg: Vec<[f64; 2]>,
}

/// Complete generative 3D EME modal field basis for analytical on-demand 2D slice & aperture evaluation.
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
pub struct EmeFieldBasis {
    pub freq_hz: f64,
    pub order: usize,
    pub slices: Vec<EmeBasisSlice>,
    pub segments: Vec<EmeBasisSegment>,
}

impl EmeFieldBasis {
    /// Extracts the [`EmeFieldBasis`] stored on `result.extensions.eme_basis`, if present.
    pub fn of(result: &SolveResult) -> Option<Self> {
        result.extensions.as_ref().and_then(|ext| ext.eme_basis.clone())
    }

    /// Returns the 3D wafer bounding box `(min3, max3)` spanned by slices `(x, z)` and segments `y`.
    pub fn bbox(&self) -> Option<([f64; 3], [f64; 3])> {
        let mut x_lo = f64::INFINITY;
        let mut x_hi = f64::NEG_INFINITY;
        let mut z_lo = f64::INFINITY;
        let mut z_hi = f64::NEG_INFINITY;
        let mut any_pt = false;
        for sl in &self.slices {
            for pt in sl.points.as_chunks::<2>().0 {
                any_pt = true;
                x_lo = x_lo.min(pt[0]);
                x_hi = x_hi.max(pt[0]);
                z_lo = z_lo.min(pt[1]);
                z_hi = z_hi.max(pt[1]);
            }
        }
        let y_lo = self.segments.first().map(|s| s.y_mesh_lo)?;
        let y_hi = self.segments.last().map(|s| s.y_mesh_hi)?;
        if !any_pt || y_hi < y_lo {
            return None;
        }
        Some(([x_lo, y_lo, z_lo], [x_hi, y_hi, z_hi]))
    }
}

struct Tri2dBvhNode {
    lo: [f64; 2],
    hi: [f64; 2],
    /// When `count > 0`, leaf range `first..first+count` in `Tri2dIndex::order`; otherwise `first` is left child and `first+1` is right child (`count == 0`).
    first: usize,
    count: usize,
}

struct Tri2dIndex {
    tri_aabbs: Vec<([f64; 2], [f64; 2])>,
    order: Vec<usize>,
    nodes: Vec<Tri2dBvhNode>,
    diag: f64,
    snap_dist: f64,
}

impl Tri2dIndex {
    fn build(points: &[f64], cells: &[u32], snap_rel: f64) -> Result<Self, Error> {
        let n_pts = points.len() / 2;
        let n_cells = cells.len() / 3;
        if n_cells == 0 || n_pts == 0 {
            return Err(Error::invalid("EME slice 2D mesh is empty"));
        }
        let mut tri_aabbs = Vec::with_capacity(n_cells);
        let mut g_lo = [f64::INFINITY; 2];
        let mut g_hi = [f64::NEG_INFINITY; 2];
        for c in 0..n_cells {
            let tri = &cells[c * 3..c * 3 + 3];
            let mut lo = [f64::INFINITY; 2];
            let mut hi = [f64::NEG_INFINITY; 2];
            for &vi in tri {
                let v = vi as usize;
                if v >= n_pts {
                    return Err(Error::invalid("EME slice 2D mesh vertex index out of bounds"));
                }
                let p = [points[v * 2], points[v * 2 + 1]];
                for k in 0..2 {
                    lo[k] = lo[k].min(p[k]);
                    hi[k] = hi[k].max(p[k]);
                    g_lo[k] = g_lo[k].min(p[k]);
                    g_hi[k] = g_hi[k].max(p[k]);
                }
            }
            tri_aabbs.push((lo, hi));
        }
        let diag = ((g_hi[0] - g_lo[0]).powi(2) + (g_hi[1] - g_lo[1]).powi(2)).sqrt();
        let mut order: Vec<usize> = (0..n_cells).collect();
        let mut nodes = Vec::new();
        let root_idx = 0;
        nodes.push(Tri2dBvhNode { lo: g_lo, hi: g_hi, first: 0, count: n_cells });
        Self::subdivide(&tri_aabbs, &mut order, &mut nodes, root_idx, 0, n_cells);
        Ok(Self { tri_aabbs, order, nodes, diag, snap_dist: snap_rel * diag })
    }

    fn subdivide(
        aabbs: &[([f64; 2], [f64; 2])],
        order: &mut [usize],
        nodes: &mut Vec<Tri2dBvhNode>,
        node_idx: usize,
        start: usize,
        end: usize,
    ) {
        let mut lo = [f64::INFINITY; 2];
        let mut hi = [f64::NEG_INFINITY; 2];
        for &c in &order[start..end] {
            let (alo, ahi) = aabbs[c];
            for k in 0..2 {
                lo[k] = lo[k].min(alo[k]);
                hi[k] = hi[k].max(ahi[k]);
            }
        }
        let count = end - start;
        nodes[node_idx].lo = lo;
        nodes[node_idx].hi = hi;
        if count <= 8 {
            nodes[node_idx].first = start;
            nodes[node_idx].count = count;
            return;
        }
        let axis = if (hi[0] - lo[0]) >= (hi[1] - lo[1]) { 0 } else { 1 };
        let mid = start + count / 2;
        order[start..end].select_nth_unstable_by(count / 2, |&a, &b| {
            let ca = aabbs[a].0[axis] + aabbs[a].1[axis];
            let cb = aabbs[b].0[axis] + aabbs[b].1[axis];
            ca.total_cmp(&cb)
        });
        let left_idx = nodes.len();
        nodes.push(Tri2dBvhNode { lo: [0.0; 2], hi: [0.0; 2], first: 0, count: 0 });
        nodes.push(Tri2dBvhNode { lo: [0.0; 2], hi: [0.0; 2], first: 0, count: 0 });
        nodes[node_idx].first = left_idx;
        nodes[node_idx].count = 0;
        Self::subdivide(aabbs, order, nodes, left_idx, start, mid);
        Self::subdivide(aabbs, order, nodes, left_idx + 1, mid, end);
    }

    #[inline]
    fn barycentric_tri(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> Option<[f64; 3]> {
        let v0 = [b[0] - a[0], b[1] - a[1]];
        let v1 = [c[0] - a[0], c[1] - a[1]];
        let vp = [p[0] - a[0], p[1] - a[1]];
        let det = v0[0] * v1[1] - v0[1] * v1[0];
        if det.abs() <= 1e-300 {
            return None;
        }
        let inv = 1.0 / det;
        let l1 = (vp[0] * v1[1] - vp[1] * v1[0]) * inv;
        let l2 = (v0[0] * vp[1] - v0[1] * vp[0]) * inv;
        let l0 = 1.0 - l1 - l2;
        Some([l0, l1, l2])
    }

    #[inline]
    fn closest_point_tri_bary(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> ([f64; 3], f64) {
        let ab = [b[0] - a[0], b[1] - a[1]];
        let ac = [c[0] - a[0], c[1] - a[1]];
        let ap = [p[0] - a[0], p[1] - a[1]];
        let d1 = ab[0] * ap[0] + ab[1] * ap[1];
        let d2 = ac[0] * ap[0] + ac[1] * ap[1];
        let dot = |q: [f64; 2]| (p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2);
        if d1 <= 0.0 && d2 <= 0.0 {
            return ([1.0, 0.0, 0.0], dot(a));
        }
        let bp = [p[0] - b[0], p[1] - b[1]];
        let d3 = ab[0] * bp[0] + ab[1] * bp[1];
        let d4 = ac[0] * bp[0] + ac[1] * bp[1];
        if d3 >= 0.0 && d4 <= d3 {
            return ([0.0, 1.0, 0.0], dot(b));
        }
        let vc = d1 * d4 - d3 * d2;
        if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
            let v = d1 / (d1 - d3);
            let q = [a[0] + v * ab[0], a[1] + v * ab[1]];
            return ([1.0 - v, v, 0.0], dot(q));
        }
        let cp = [p[0] - c[0], p[1] - c[1]];
        let d5 = ab[0] * cp[0] + ab[1] * cp[1];
        let d6 = ac[0] * cp[0] + ac[1] * cp[1];
        if d6 >= 0.0 && d5 <= d6 {
            return ([0.0, 0.0, 1.0], dot(c));
        }
        let vb = d5 * d2 - d1 * d6;
        if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
            let w = d2 / (d2 - d6);
            let q = [a[0] + w * ac[0], a[1] + w * ac[1]];
            return ([1.0 - w, 0.0, w], dot(q));
        }
        let va = d3 * d6 - d5 * d4;
        if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
            let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
            let q = [b[0] + w * (c[0] - b[0]), b[1] + w * (c[1] - b[1])];
            return ([0.0, 1.0 - w, w], dot(q));
        }
        let denom = 1.0 / (va + vb + vc);
        let v = vb * denom;
        let w = vc * denom;
        ([1.0 - v - w, v, w], 0.0)
    }

    #[inline]
    fn aabb_dist2(p: [f64; 2], lo: [f64; 2], hi: [f64; 2]) -> f64 {
        let dx = if p[0] < lo[0] {
            lo[0] - p[0]
        } else if p[0] > hi[0] {
            p[0] - hi[0]
        } else {
            0.0
        };
        let dy = if p[1] < lo[1] {
            lo[1] - p[1]
        } else if p[1] > hi[1] {
            p[1] - hi[1]
        } else {
            0.0
        };
        dx * dx + dy * dy
    }

    fn locate(&self, points: &[f64], cells: &[u32], p: [f64; 2]) -> Option<(usize, [f64; 3])> {
        let inside_tol = 1e-8;
        let box_tol = inside_tol * self.diag.max(1e-12);
        let mut cands = Vec::new();
        let mut stack = vec![0usize];
        while let Some(ni) = stack.pop() {
            let node = &self.nodes[ni];
            if p[0] < node.lo[0] - box_tol
                || p[0] > node.hi[0] + box_tol
                || p[1] < node.lo[1] - box_tol
                || p[1] > node.hi[1] + box_tol
            {
                continue;
            }
            if node.count > 0 {
                for &ci in &self.order[node.first..node.first + node.count] {
                    let (lo, hi) = self.tri_aabbs[ci];
                    if p[0] >= lo[0] - box_tol
                        && p[0] <= hi[0] + box_tol
                        && p[1] >= lo[1] - box_tol
                        && p[1] <= hi[1] + box_tol
                    {
                        cands.push(ci);
                    }
                }
            } else {
                stack.push(node.first);
                stack.push(node.first + 1);
            }
        }
        cands.sort_unstable();
        let pt = |vi: u32| -> [f64; 2] {
            let i = vi as usize * 2;
            [points[i], points[i + 1]]
        };
        for &ci in &cands {
            let t = &cells[ci * 3..ci * 3 + 3];
            if let Some(lam) = Self::barycentric_tri(p, pt(t[0]), pt(t[1]), pt(t[2])) {
                if lam[0].min(lam[1]).min(lam[2]) >= -inside_tol {
                    return Some((ci, lam));
                }
            }
        }
        if self.snap_dist <= 0.0 {
            return None;
        }
        let mut best_d2 = self.snap_dist * self.snap_dist;
        let mut best: Option<(usize, [f64; 3])> = None;
        stack.clear();
        stack.push(0);
        while let Some(ni) = stack.pop() {
            let node = &self.nodes[ni];
            if Self::aabb_dist2(p, node.lo, node.hi) > best_d2 {
                continue;
            }
            if node.count > 0 {
                for &ci in &self.order[node.first..node.first + node.count] {
                    if Self::aabb_dist2(p, self.tri_aabbs[ci].0, self.tri_aabbs[ci].1) > best_d2 {
                        continue;
                    }
                    let t = &cells[ci * 3..ci * 3 + 3];
                    let (lam, d2) = Self::closest_point_tri_bary(p, pt(t[0]), pt(t[1]), pt(t[2]));
                    if d2 < best_d2 || (d2 == best_d2 && best.is_some_and(|(bc, _)| ci < bc)) {
                        best_d2 = d2;
                        best = Some((ci, lam));
                    }
                }
            } else {
                let d_l = Self::aabb_dist2(p, self.nodes[node.first].lo, self.nodes[node.first].hi);
                let d_r = Self::aabb_dist2(p, self.nodes[node.first + 1].lo, self.nodes[node.first + 1].hi);
                if d_l < d_r {
                    if d_r <= best_d2 {
                        stack.push(node.first + 1);
                    }
                    if d_l <= best_d2 {
                        stack.push(node.first);
                    }
                } else {
                    if d_l <= best_d2 {
                        stack.push(node.first);
                    }
                    if d_r <= best_d2 {
                        stack.push(node.first + 1);
                    }
                }
            }
        }
        best
    }
}

struct PreparedSliceEval<'a> {
    sl: &'a EmeBasisSlice,
    mesh_2d: SimplexMesh,
    geo: Geometry,
    cd: CellData,
    index: Tri2dIndex,
}

/// Reusable analytical evaluator for `(E(x,y,z), H(x,y,z))` over an [`EmeFieldBasis`].
pub struct EmeFieldEvaluator<'a> {
    basis: &'a EmeFieldBasis,
    omega: f64,
    y_min: f64,
    y_max: f64,
    y_tol: f64,
    slices: Vec<PreparedSliceEval<'a>>,
}

#[inline]
fn stable_prop_factor(beta: [f64; 2], length_m: f64) -> C {
    let l = length_m.max(0.0);
    let decay = (beta[1].min(0.0) * l).max(-700.0).exp();
    let phase = -beta[0] * l;
    let (s, co) = phase.sin_cos();
    c(decay * co, decay * s)
}

#[inline]
fn slice_c(buf: &[f64], mode_idx: usize, stride: usize, dof: usize) -> C {
    let idx = (mode_idx * stride + dof) * 2;
    c(buf[idx], buf[idx + 1])
}

#[inline]
fn local_mui_at_cell(sl: &EmeBasisSlice, ci: usize) -> [[C; 3]; 3] {
    if sl.mui_wafer.len() < (ci + 1) * 18 {
        return [
            [c(1.0, 0.0), c(0.0, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c(1.0, 0.0), c(0.0, 0.0)],
            [c(0.0, 0.0), c(0.0, 0.0), c(1.0, 0.0)],
        ];
    }
    let raw = &sl.mui_wafer[ci * 18..(ci + 1) * 18];
    let w = |i: usize, j: usize| -> C {
        let p = (i * 3 + j) * 2;
        c(raw[p], raw[p + 1])
    };
    let axes = [0usize, 2, 1];
    let ps = PROP_SIGN;
    let mut loc = [[c(0.0, 0.0); 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            loc[i][j] = w(axes[i], axes[j]);
        }
    }
    [
        [loc[0][0], loc[0][1], loc[0][2] * ps],
        [loc[1][0], loc[1][1], loc[1][2] * ps],
        [loc[2][0] * ps, loc[2][1] * ps, loc[2][2]],
    ]
}

impl<'a> EmeFieldEvaluator<'a> {
    /// Builds 2D spatial lookup indices and Nédélec/Lagrange element caches per unique slice.
    pub fn new(basis: &'a EmeFieldBasis) -> Result<Self, Error> {
        if basis.segments.is_empty() || basis.slices.is_empty() {
            return Err(Error::invalid("EME field basis has no segments or slices"));
        }
        let mut slices = Vec::with_capacity(basis.slices.len());
        for sl in &basis.slices {
            let mesh_2d = SimplexMesh::new(
                2,
                sl.points.clone(),
                sl.cells.clone(),
                sl.cell_labels.clone(),
                Vec::new(),
                Vec::new(),
            );
            let geo = geometry(&mesh_2d);
            let cd = cell_data(&mesh_2d, sl.order);
            let index = Tri2dIndex::build(&sl.points, &sl.cells, 1e-3)?;
            slices.push(PreparedSliceEval { sl, mesh_2d, geo, cd, index });
        }
        let y_min = basis.segments.first().map_or(0.0, |s| s.y_mesh_lo);
        let y_max = basis.segments.last().map_or(0.0, |s| s.y_mesh_hi);
        let y_tol = 1e-9 * (y_max - y_min).abs().max(1e-12);
        let omega = (2.0 * PI * basis.freq_hz).max(1e-300);
        Ok(Self { basis, omega, y_min, y_max, y_tol, slices })
    }

    pub fn basis(&self) -> &'a EmeFieldBasis {
        self.basis
    }

    /// Evaluates `(E, H)` at 3D wafer point `[x, y, z]`; returns `None` outside geometry/propagation bounds.
    pub fn eval_eh(&self, pt: [f64; 3]) -> Option<([C; 3], [C; 3])> {
        let [x, y, z] = pt;
        if y < self.y_min - self.y_tol || y > self.y_max + self.y_tol {
            return None;
        }
        let seg_i = self.find_segment_for_y(y);
        let seg = self.basis.segments.get(seg_i)?;
        let psl = self.slices.get(seg.unique_slice)?;
        let (ci, lam2) = psl.index.locate(&psl.sl.points, &psl.sl.cells, [x, z])?;
        let sl = psl.sl;
        let order = sl.order;

        let nloc_e = if order == 1 { 3 } else { 8 };
        let nl = psl.mesh_2d.nloc(order);
        let g = tri_g(&psl.geo, ci);
        let mut w = [[0.0; 2]; 8];
        let mut curl = [0.0; 8];
        edge_basis(&lam2, &g, &psl.cd.sign[ci], order, &mut w[..nloc_e], &mut curl[..nloc_e]);
        let (nv2, dn) = shape(&lam2, order);
        let mut gn = [[0.0; 2]; 6];
        for a in 0..nl {
            gn[a][0] = (0..3).map(|b| dn[a * 3 + b] * g[b][0]).sum();
            gn[a][1] = (0..3).map(|b| dn[a * 3 + b] * g[b][1]).sum();
        }
        let mut pd = Vec::with_capacity(nl);
        psl.mesh_2d.cell_dofs(ci, order, &mut pd);

        let k_m = seg.n_modes.min(sl.n_modes).min(seg.a_seg.len()).min(seg.b_seg.len());
        let span_seg = (seg.y_mesh_hi - seg.y_mesh_lo).max(1e-30);
        let y_scale = seg.length_m / span_seg;
        let dy_fwd = ((y - seg.y_mesh_lo) * y_scale).clamp(0.0, seg.length_m);
        let dy_bwd = ((seg.y_mesh_hi - y) * y_scale).clamp(0.0, seg.length_m);
        let h_pref = c(0.0, -1.0 / (self.omega * MU0));
        let mui_loc = local_mui_at_cell(sl, ci);

        let (mut ex, mut ey, mut ez) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
        let (mut hx, mut hy, mut hz) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));

        for m in 0..k_m {
            let pf = c(seg.a_seg[m][0], seg.a_seg[m][1]) * stable_prop_factor(sl.beta_fwd[m], dy_fwd);
            let pb = c(seg.b_seg[m][0], seg.b_seg[m][1]) * stable_prop_factor(sl.beta_bwd[m], dy_bwd);
            let amp_t = pf + pb;
            let amp_y = pf - pb;

            let (mut ex_m, mut ez_m, mut curl_m) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for s in 0..nloc_e {
                let dof = psl.cd.gdofs[ci][s];
                let ce = slice_c(&sl.et, m, sl.n_edge_dofs, dof);
                ex_m += ce * w[s][0];
                ez_m += ce * w[s][1];
                curl_m += ce * curl[s];
            }

            let (mut phi_q, mut dpr0, mut dpr1) = (c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0));
            for a in 0..nl {
                let cp = slice_c(&sl.phi, m, sl.n_scalar_dofs, pd[a]);
                phi_q += cp * nv2[a];
                dpr0 += cp * gn[a][0];
                dpr1 += cp * gn[a][1];
            }

            let beta_f = c(sl.beta_fwd[m][0], sl.beta_fwd[m][1]);
            let jb = c(0.0, 1.0) * beta_f;

            ex += amp_t * ex_m;
            ez += amp_t * ez_m;
            ey += amp_y * (jb * phi_q);

            let v = [jb * (dpr1 + ez_m), -jb * (dpr0 + ex_m), curl_m];
            let hr = [
                mui_loc[0][0] * v[0] + mui_loc[0][1] * v[1] + mui_loc[0][2] * v[2],
                mui_loc[1][0] * v[0] + mui_loc[1][1] * v[1] + mui_loc[1][2] * v[2],
                mui_loc[2][0] * v[0] + mui_loc[2][1] * v[1] + mui_loc[2][2] * v[2],
            ];
            hx += amp_y * (hr[0] * h_pref);
            hz += amp_y * (hr[1] * h_pref);
            hy += amp_t * (hr[2] * h_pref);
        }

        Some(([ex, ey, ez], [hx, hy, hz]))
    }

    fn find_segment_for_y(&self, y: f64) -> usize {
        for (i, s) in self.basis.segments.iter().enumerate() {
            if y <= s.y_mesh_hi || i + 1 == self.basis.segments.len() {
                return i;
            }
        }
        0
    }
}
