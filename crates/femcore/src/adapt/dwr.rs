// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Goal-oriented Dual-Weighted Residual (DWR) utilities (`ADR 0152`):
//!
//! * Same-domain complex Zienkiewicz–Zhu Superconvergent Patch Recovery (`recover_spr_complex`)
//!   supporting `P1` and `P2` elements in 2D and 3D without smearing fields across material or PML
//!   interfaces (`mesh.cell_labels`).
//! * Equidistributed metric generation (`dwr_indicator_metrics_2d`, `dwr_indicator_metrics_3d`) directly
//!   from cellwise goal errors `eta[K] = |delta J_K|` (not squared!) with asymptotic exponent `1 / (2p + d)`.

use crate::adapt::metric::{intersect, isotropic, Sym};
use crate::fem::geometry;
use crate::fem_mixed::{
    cell_measure_mixed, lagrange_nloc, lagrange_ref_nodes, lagrange_shape_into, IsoparametricCell,
    LagrangeSpace,
};
use crate::linalg::csr::{c, C};
use crate::mesh::cells::CellType;
use crate::mesh::mixed::{cell_local_edges, MixedDiscretisation};
use crate::mesh::SimplexMesh;
use std::collections::{BTreeMap, BTreeSet};

/// Local polynomial fit descriptor around one `(domain_label, vertex)` patch.
#[derive(Clone)]
struct VertexPatchPoly {
    deg: usize,
    center: [f64; 3],
    inv_scale: f64,
    n_comp: usize,
    /// Flattened `(Re, Im)` coefficients `[term * n_comp + comp]` (max 10 terms).
    coeffs: Vec<C>,
}

impl VertexPatchPoly {
    #[inline]
    fn eval_at(&self, pos: [f64; 3], comp: usize) -> C {
        let dx = (pos[0] - self.center[0]) * self.inv_scale;
        let dy = (pos[1] - self.center[1]) * self.inv_scale;
        let dz = (pos[2] - self.center[2]) * self.inv_scale;
        let n = self.n_comp;
        match self.deg {
            0 => self.coeffs[comp],
            1 => {
                // Works uniformly in 2D (dz = 0) and 3D when coeffs has >= 3/4 terms stored
                let mut acc =
                    self.coeffs[comp] + self.coeffs[n + comp] * dx + self.coeffs[2 * n + comp] * dy;
                if self.coeffs.len() >= 4 * n {
                    acc += self.coeffs[3 * n + comp] * dz;
                }
                acc
            }
            2 => {
                if self.coeffs.len() == 6 * n {
                    let terms = [1.0, dx, dy, dx * dx, dx * dy, dy * dy];
                    let mut acc = c(0.0, 0.0);
                    for (t, &phi) in terms.iter().enumerate() {
                        acc += self.coeffs[t * n + comp] * phi;
                    }
                    acc
                } else {
                    let terms = [
                        1.0,
                        dx,
                        dy,
                        dz,
                        dx * dx,
                        dy * dy,
                        dz * dz,
                        dx * dy,
                        dx * dz,
                        dy * dz,
                    ];
                    let mut acc = c(0.0, 0.0);
                    for (t, &phi) in terms.iter().enumerate() {
                        acc += self.coeffs[t * n + comp] * phi;
                    }
                    acc
                }
            }
            _ => self.coeffs[comp],
        }
    }
}

/// Per-cell Lagrange `(order = 1 -> P1, order = 2 -> P2)` complex recovered field
/// built strictly inside each `mesh.cell_labels[ci]` domain.
///
/// Local DOF layout per cell matches canonical simplex ordering:
/// corner vertices `0..=dim`, followed (when `order >= 2`) by edge midpoints `(i, j)` in lexicographical
/// order `for i in 0..=dim { for j in (i + 1)..=dim }`.
#[derive(Clone, Debug)]
pub struct RecoveredCellField {
    pub dim: usize,
    pub order: usize,
    pub n_comp: usize,
    /// Per cell `ci`, flattened `[local_dof * n_comp + comp]`.
    pub cell_vals: Vec<Vec<C>>,
}

impl RecoveredCellField {
    /// Evaluates all `n_comp` recovered components at barycentric coordinates `bary` (`len == dim + 1`)
    /// inside cell `ci`, writing into `out[..n_comp]`.
    pub fn eval_into(&self, cell: usize, bary: &[f64], out: &mut [C]) {
        let nv = self.dim + 1;
        let cv = &self.cell_vals[cell];
        let n = self.n_comp;
        for v in out[..n].iter_mut() {
            *v = c(0.0, 0.0);
        }
        if self.order <= 1 {
            for a in 0..nv {
                let phi = bary[a];
                let base = a * n;
                for k in 0..n {
                    out[k] += cv[base + k] * phi;
                }
            }
        } else {
            for a in 0..nv {
                let la = bary[a];
                let phi = la * (2.0 * la - 1.0);
                let base = a * n;
                for k in 0..n {
                    out[k] += cv[base + k] * phi;
                }
            }
            let mut idx = nv;
            for i in 0..nv {
                for j in (i + 1)..nv {
                    let phi = 4.0 * bary[i] * bary[j];
                    let base = idx * n;
                    for k in 0..n {
                        out[k] += cv[base + k] * phi;
                    }
                    idx += 1;
                }
            }
        }
    }
}

/// Per-cell Lagrange complex recovered field on a [`MixedDiscretisation`], built strictly inside
/// each caller-supplied `cell_groups[ci]` domain.
#[derive(Clone, Debug)]
pub struct RecoveredMixedCellField {
    pub dim: usize,
    pub space: LagrangeSpace,
    pub n_comp: usize,
    pub cell_types: Vec<CellType>,
    /// Per cell `ci`, flattened `[local_dof * n_comp + comp]` matching [`lagrange_ref_nodes`].
    pub cell_vals: Vec<Vec<C>>,
}

impl RecoveredMixedCellField {
    /// Evaluates all `n_comp` recovered components at reference coordinates `xi` inside `cell`,
    /// writing into `out[..n_comp]`.
    pub fn eval_into(
        &self,
        cell: usize,
        xi: &[f64],
        out: &mut [C],
        vals_scratch: &mut Vec<f64>,
        dxi_scratch: &mut Vec<[f64; 3]>,
    ) {
        lagrange_shape_into(
            self.cell_types[cell],
            self.space,
            xi,
            vals_scratch,
            dxi_scratch,
        );
        let cv = &self.cell_vals[cell];
        let n = self.n_comp;
        out[..n].fill(c(0.0, 0.0));
        for (a, &phi) in vals_scratch.iter().enumerate() {
            let base = a * n;
            for k in 0..n {
                out[k] += cv[base + k] * phi;
            }
        }
    }
}

#[inline]
fn poly_terms(
    dim: usize,
    deg: usize,
    pos: [f64; 3],
    center: [f64; 3],
    inv_scale: f64,
    out: &mut [f64; 10],
) -> usize {
    let dx = (pos[0] - center[0]) * inv_scale;
    let dy = (pos[1] - center[1]) * inv_scale;
    let dz = if dim == 3 {
        (pos[2] - center[2]) * inv_scale
    } else {
        0.0
    };
    match (dim, deg) {
        (_, 0) => {
            out[0] = 1.0;
            1
        }
        (2, 1) => {
            out[0] = 1.0;
            out[1] = dx;
            out[2] = dy;
            3
        }
        (3, 1) => {
            out[0] = 1.0;
            out[1] = dx;
            out[2] = dy;
            out[3] = dz;
            4
        }
        (2, _) => {
            out[0] = 1.0;
            out[1] = dx;
            out[2] = dy;
            out[3] = dx * dx;
            out[4] = dx * dy;
            out[5] = dy * dy;
            6
        }
        (3, _) => {
            out[0] = 1.0;
            out[1] = dx;
            out[2] = dy;
            out[3] = dz;
            out[4] = dx * dx;
            out[5] = dy * dy;
            out[6] = dz * dz;
            out[7] = dx * dy;
            out[8] = dx * dz;
            out[9] = dy * dz;
            10
        }
        _ => {
            out[0] = 1.0;
            1
        }
    }
}

/// Solves `(X^T W X) c_k = X^T W y_k` via Gaussian elimination with partial pivoting,
/// returning `None` if the normal matrix is singular or poorly conditioned (`pivot <= 1e-10 * diag_max`).
#[allow(clippy::too_many_arguments)]
fn solve_patch_ls(
    dim: usize,
    deg: usize,
    n_comp: usize,
    center: [f64; 3],
    inv_scale: f64,
    patch_cells: &[usize],
    offsets: &[usize],
    sample_pos: &[[f64; 3]],
    sample_w: &[f64],
    sample_vals: &[C],
) -> Option<VertexPatchPoly> {
    let m = match (dim, deg) {
        (_, 0) => 1usize,
        (2, 1) => 3,
        (3, 1) => 4,
        (2, _) => 6,
        (3, _) => 10,
        _ => return None,
    };
    let n_samp: usize = patch_cells
        .iter()
        .map(|&ci| offsets[ci + 1] - offsets[ci])
        .sum();
    if n_samp < m {
        return None;
    }

    let mut mat = vec![0.0_f64; m * m];
    let rhs_cols = 2 * n_comp;
    let mut rhs = vec![0.0_f64; m * rhs_cols];
    let mut phi = [0.0_f64; 10];
    let mut w_sum = 0.0_f64;

    for &ci in patch_cells {
        for q in offsets[ci]..offsets[ci + 1] {
            let w = sample_w[q].abs();
            if w <= 0.0 {
                continue;
            }
            w_sum += w;
            let cnt = poly_terms(dim, deg, sample_pos[q], center, inv_scale, &mut phi);
            debug_assert_eq!(cnt, m);
            for i in 0..m {
                let wi = w * phi[i];
                for j in 0..m {
                    mat[i * m + j] += wi * phi[j];
                }
                let val_base = q * n_comp;
                let r_base = i * rhs_cols;
                for k in 0..n_comp {
                    let v = sample_vals[val_base + k];
                    rhs[r_base + 2 * k] += wi * v.re;
                    rhs[r_base + 2 * k + 1] += wi * v.im;
                }
            }
        }
    }
    if w_sum <= 0.0 {
        return None;
    }

    let max_diag = (0..m).map(|i| mat[i * m + i].abs()).fold(0.0_f64, f64::max);
    if max_diag <= 1e-300 || !max_diag.is_finite() {
        return None;
    }
    let piv_tol = 1e-10 * max_diag;

    for col in 0..m {
        let mut piv = col;
        let mut best = mat[col * m + col].abs();
        for r in (col + 1)..m {
            let v = mat[r * m + col].abs();
            if v > best {
                best = v;
                piv = r;
            }
        }
        if best <= piv_tol || !best.is_finite() {
            return None;
        }
        if piv != col {
            for k in col..m {
                mat.swap(col * m + k, piv * m + k);
            }
            for k in 0..rhs_cols {
                rhs.swap(col * rhs_cols + k, piv * rhs_cols + k);
            }
        }
        let inv_diag = 1.0 / mat[col * m + col];
        for r in (col + 1)..m {
            let f = mat[r * m + col] * inv_diag;
            if f == 0.0 {
                continue;
            }
            for k in col..m {
                let mk = mat[col * m + k];
                mat[r * m + k] -= f * mk;
            }
            for k in 0..rhs_cols {
                let rk = rhs[col * rhs_cols + k];
                rhs[r * rhs_cols + k] -= f * rk;
            }
        }
    }

    let mut sol = vec![0.0_f64; m * rhs_cols];
    for i in (0..m).rev() {
        let inv_d = 1.0 / mat[i * m + i];
        for k in 0..rhs_cols {
            let mut sum = rhs[i * rhs_cols + k];
            for j in (i + 1)..m {
                sum -= mat[i * m + j] * sol[j * rhs_cols + k];
            }
            let val = sum * inv_d;
            if !val.is_finite() {
                return None;
            }
            sol[i * rhs_cols + k] = val;
        }
    }

    let mut coeffs = Vec::with_capacity(m * n_comp);
    for t in 0..m {
        for k in 0..n_comp {
            coeffs.push(c(sol[t * rhs_cols + 2 * k], sol[t * rhs_cols + 2 * k + 1]));
        }
    }
    Some(VertexPatchPoly {
        deg,
        center,
        inv_scale,
        n_comp,
        coeffs,
    })
}

/// Recovers higher-order `(p+1)` continuous complex fields strictly inside each `mesh.cell_labels[ci]`
/// domain from element quadrature/superconvergent samples via Zienkiewicz–Zhu SPR.
pub fn recover_spr_complex(
    mesh: &SimplexMesh,
    order: usize,
    n_comp: usize,
    cell_sample_offsets: &[usize],
    sample_pos: &[[f64; 3]],
    sample_weight: &[f64],
    sample_vals: &[C],
) -> Result<RecoveredCellField, String> {
    recover_spr_complex_with_groups(
        mesh,
        &mesh.cell_labels,
        order,
        n_comp,
        cell_sample_offsets,
        sample_pos,
        sample_weight,
        sample_vals,
    )
}

#[allow(clippy::too_many_arguments)]
fn validate_spr_inputs(
    dim: usize,
    nc: usize,
    cell_groups: &[i32],
    n_comp: usize,
    cell_sample_offsets: &[usize],
    sample_pos: &[[f64; 3]],
    sample_weight: &[f64],
    sample_vals: &[C],
) -> Result<(), String> {
    if dim != 2 && dim != 3 {
        return Err(format!(
            "recover_spr_complex requires dim 2 or 3, got {dim}"
        ));
    }
    if cell_groups.len() != nc {
        return Err(format!(
            "expected {} cell_groups, got {}",
            nc,
            cell_groups.len()
        ));
    }
    if cell_sample_offsets.len() != nc + 1 {
        return Err(format!(
            "expected {} cell_sample_offsets, got {}",
            nc + 1,
            cell_sample_offsets.len()
        ));
    }
    if n_comp == 0 {
        return Err("recover_spr_complex requires n_comp >= 1".into());
    }
    let total_samples = cell_sample_offsets[nc];
    if sample_pos.len() != total_samples
        || sample_weight.len() != total_samples
        || sample_vals.len() != total_samples * n_comp
    {
        return Err("recover_spr_complex sample array length mismatch".into());
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn fit_vertex_patches<'a>(
    dim: usize,
    np: usize,
    nc: usize,
    cell_verts: impl Fn(usize) -> &'a [u32],
    point_3d: impl Fn(u32) -> [f64; 3],
    cell_groups: &[i32],
    target_deg: usize,
    n_comp: usize,
    cell_sample_offsets: &[usize],
    sample_pos: &[[f64; 3]],
    sample_weight: &[f64],
    sample_vals: &[C],
) -> Result<BTreeMap<(i32, u32), VertexPatchPoly>, String> {
    let min_samples_target = match (dim, target_deg) {
        (2, 1) => 4usize,
        (2, _) => 9,
        (3, 1) => 6,
        _ => 14,
    };

    let mut vert_to_cells: Vec<Vec<usize>> = vec![Vec::new(); np];
    let mut keys_set: BTreeSet<(i32, u32)> = BTreeSet::new();
    for ci in 0..nc {
        let grp = cell_groups[ci];
        for &v in cell_verts(ci) {
            vert_to_cells[v as usize].push(ci);
            keys_set.insert((grp, v));
        }
    }

    let mut patches: BTreeMap<(i32, u32), VertexPatchPoly> = BTreeMap::new();
    for (grp, v) in keys_set {
        let center = point_3d(v);
        let mut cell_set: BTreeSet<usize> = vert_to_cells[v as usize]
            .iter()
            .copied()
            .filter(|&ci| cell_groups[ci] == grp)
            .collect();

        // Expand at most 2 same-group rings so boundary/corner patches have enough samples for `target_deg`.
        for _ring in 0..2 {
            let s_cnt: usize = cell_set
                .iter()
                .map(|&ci| cell_sample_offsets[ci + 1] - cell_sample_offsets[ci])
                .sum();
            if s_cnt >= min_samples_target {
                break;
            }
            let frontier: Vec<usize> = cell_set.iter().copied().collect();
            let mut grew = false;
            for ci in frontier {
                for &w in cell_verts(ci) {
                    for &c2 in &vert_to_cells[w as usize] {
                        if cell_groups[c2] == grp && cell_set.insert(c2) {
                            grew = true;
                        }
                    }
                }
            }
            if !grew {
                break;
            }
        }
        let patch_cells: Vec<usize> = cell_set.into_iter().collect();
        let max_dist = patch_cells
            .iter()
            .flat_map(|&ci| {
                (cell_sample_offsets[ci]..cell_sample_offsets[ci + 1]).map(|q| sample_pos[q])
            })
            .map(|p| {
                let d2 = (p[0] - center[0]).powi(2)
                    + (p[1] - center[1]).powi(2)
                    + (p[2] - center[2]).powi(2);
                d2.sqrt()
            })
            .fold(0.0_f64, f64::max);
        let inv_scale = 1.0 / max_dist.max(1e-18);

        let mut fitted = None;
        for deg in (0..=target_deg).rev() {
            if let Some(poly) = solve_patch_ls(
                dim,
                deg,
                n_comp,
                center,
                inv_scale,
                &patch_cells,
                cell_sample_offsets,
                sample_pos,
                sample_weight,
                sample_vals,
            ) {
                fitted = Some(poly);
                break;
            }
        }
        let poly = fitted.ok_or_else(|| {
            format!("SPR recovery failed on empty patch (group={grp}, vertex={v})")
        })?;
        patches.insert((grp, v), poly);
    }
    Ok(patches)
}

/// Like [`recover_spr_complex`], isolating SPR patches by caller-supplied `cell_groups`
/// (`len == mesh.n_cells()`) so identical-material CAD seams recover smoothly while true material
/// and PML discontinuities stay strictly separated.
#[allow(clippy::too_many_arguments)]
pub fn recover_spr_complex_with_groups(
    mesh: &SimplexMesh,
    cell_groups: &[i32],
    order: usize,
    n_comp: usize,
    cell_sample_offsets: &[usize],
    sample_pos: &[[f64; 3]],
    sample_weight: &[f64],
    sample_vals: &[C],
) -> Result<RecoveredCellField, String> {
    let dim = mesh.dim;
    let nc = mesh.n_cells();
    let np = mesh.n_points();
    validate_spr_inputs(
        dim,
        nc,
        cell_groups,
        n_comp,
        cell_sample_offsets,
        sample_pos,
        sample_weight,
        sample_vals,
    )?;

    let nv = dim + 1;
    let eff_order = order.clamp(1, 2);
    let target_deg = if eff_order >= 2 { 2 } else { 1 };
    let point_3d = |v: u32| -> [f64; 3] {
        let p = mesh.point(v as usize);
        if dim == 2 {
            [p[0], p[1], 0.0]
        } else {
            [p[0], p[1], p[2]]
        }
    };
    let patches = fit_vertex_patches(
        dim,
        np,
        nc,
        |ci| mesh.cell(ci),
        point_3d,
        cell_groups,
        target_deg,
        n_comp,
        cell_sample_offsets,
        sample_pos,
        sample_weight,
        sample_vals,
    )?;

    let nloc = if eff_order == 1 {
        nv
    } else {
        nv + nv * (nv - 1) / 2
    };
    let mut cell_vals = Vec::with_capacity(nc);
    for ci in 0..nc {
        let grp = cell_groups[ci];
        let verts = mesh.cell(ci);
        let mut vals = vec![c(0.0, 0.0); nloc * n_comp];
        for a in 0..nv {
            let va = verts[a];
            let pa = patches.get(&(grp, va)).expect("patch exists");
            for k in 0..n_comp {
                vals[a * n_comp + k] = pa.coeffs[k];
            }
        }
        if eff_order >= 2 {
            let mut mid_idx = nv;
            for i in 0..nv {
                let vi = verts[i];
                let pi = point_3d(vi);
                let patch_i = patches.get(&(grp, vi)).expect("patch exists");
                for j in (i + 1)..nv {
                    let vj = verts[j];
                    let pj = point_3d(vj);
                    let patch_j = patches.get(&(grp, vj)).expect("patch exists");
                    let mid = [
                        0.5 * (pi[0] + pj[0]),
                        0.5 * (pi[1] + pj[1]),
                        0.5 * (pi[2] + pj[2]),
                    ];
                    for k in 0..n_comp {
                        vals[mid_idx * n_comp + k] =
                            0.5 * (patch_i.eval_at(mid, k) + patch_j.eval_at(mid, k));
                    }
                    mid_idx += 1;
                }
            }
        }
        cell_vals.push(vals);
    }

    Ok(RecoveredCellField {
        dim,
        order: eff_order,
        n_comp,
        cell_vals,
    })
}

/// Native mixed-cell (`Tri`/`Quad`/`Tet`/`Prism`/`Hex`) complex Zienkiewicz–Zhu SPR recovery
/// isolated by caller-supplied `cell_groups` (`len == mesh.n_cells()`).
#[allow(clippy::too_many_arguments)]
pub fn recover_spr_complex_with_groups_mixed(
    mesh: &MixedDiscretisation,
    cell_groups: &[i32],
    space: LagrangeSpace,
    n_comp: usize,
    cell_sample_offsets: &[usize],
    sample_pos: &[[f64; 3]],
    sample_weight: &[f64],
    sample_vals: &[C],
) -> Result<RecoveredMixedCellField, String> {
    let dim = mesh.dim;
    let nc = mesh.n_cells();
    let np = mesh.n_points();
    validate_spr_inputs(
        dim,
        nc,
        cell_groups,
        n_comp,
        cell_sample_offsets,
        sample_pos,
        sample_weight,
        sample_vals,
    )?;

    let eff_order = space.order();
    let target_deg = if eff_order >= 2 { 2 } else { 1 };
    let patches = fit_vertex_patches(
        dim,
        np,
        nc,
        |ci| mesh.cell(ci),
        |v| mesh.point3(v as usize),
        cell_groups,
        target_deg,
        n_comp,
        cell_sample_offsets,
        sample_pos,
        sample_weight,
        sample_vals,
    )?;

    let mut cell_vals = Vec::with_capacity(nc);
    for ci in 0..nc {
        let grp = cell_groups[ci];
        let ct = mesh.cell_type(ci);
        let verts = mesh.cell(ci);
        let nv = verts.len();
        let nloc = lagrange_nloc(ct, space);
        let mut vals = vec![c(0.0, 0.0); nloc * n_comp];
        for a in 0..nv {
            let pa = patches.get(&(grp, verts[a])).expect("patch exists");
            for k in 0..n_comp {
                vals[a * n_comp + k] = pa.coeffs[k];
            }
        }
        if eff_order >= 2 {
            let le = cell_local_edges(ct);
            let eids = mesh.cell_edge_ids(ci);
            for (e_idx, &(i, j)) in le.iter().enumerate() {
                let vi = verts[i];
                let vj = verts[j];
                let patch_i = patches.get(&(grp, vi)).expect("patch exists");
                let patch_j = patches.get(&(grp, vj)).expect("patch exists");
                let mid = mesh.edge_node(eids[e_idx] as usize).unwrap_or_else(|| {
                    let pi = mesh.point3(vi as usize);
                    let pj = mesh.point3(vj as usize);
                    [
                        0.5 * (pi[0] + pj[0]),
                        0.5 * (pi[1] + pj[1]),
                        0.5 * (pi[2] + pj[2]),
                    ]
                });
                let dst = (nv + e_idx) * n_comp;
                for k in 0..n_comp {
                    vals[dst + k] = 0.5 * (patch_i.eval_at(mid, k) + patch_j.eval_at(mid, k));
                }
            }
            let higher_start = nv + le.len();
            if nloc > higher_start {
                let iso = IsoparametricCell::from_mesh(mesh, ci);
                let ref_nodes = lagrange_ref_nodes(ct, space);
                let inv_nv = 1.0 / (nv as f64);
                for (node_idx, xi) in ref_nodes.iter().enumerate().take(nloc).skip(higher_start) {
                    let pos = iso.eval(&xi[..dim]).x;
                    let dst = node_idx * n_comp;
                    for &va in verts {
                        let pa = patches.get(&(grp, va)).expect("patch exists");
                        for k in 0..n_comp {
                            vals[dst + k] += pa.eval_at(pos, k) * inv_nv;
                        }
                    }
                }
            }
        }
        cell_vals.push(vals);
    }

    Ok(RecoveredMixedCellField {
        dim,
        space,
        n_comp,
        cell_types: mesh.cell_types.clone(),
        cell_vals,
    })
}

fn metric_floor_sizes<const D: usize>(
    floor: Option<&[Sym<D>]>,
    h_min: f64,
    h_max: f64,
) -> Option<Vec<f64>> {
    let fl = floor?;
    Some(
        fl.iter()
            .map(|m| {
                let mut lam_max = 0.0_f64;
                for i in 0..D {
                    let mut row = 0.0_f64;
                    for j in 0..D {
                        row += m[i][j].abs();
                    }
                    lam_max = lam_max.max(row);
                }
                if lam_max > 0.0 && lam_max.is_finite() {
                    (1.0 / lam_max.sqrt()).clamp(h_min, h_max)
                } else {
                    h_max
                }
            })
            .collect(),
    )
}

#[inline]
fn cell_unit_volume(ct: CellType) -> f64 {
    match ct {
        CellType::Tri | CellType::Prism => 3.0_f64.sqrt() * 0.25,
        CellType::Quad | CellType::Hex => 1.0,
        CellType::Tet => 2.0_f64.sqrt() / 12.0,
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_dwr_vertex_sizes<'a>(
    dim: usize,
    np: usize,
    nc: usize,
    cell_v: &[f64],
    cell_unit_vol: &[f64],
    cell_s: &[f64],
    cell_cap: &[f64],
    cell_verts: impl Fn(usize) -> &'a [u32],
    edges: &[(usize, usize, f64)],
    eta: &[f64],
    order: usize,
    h_max: f64,
    h_min: f64,
    target_cells: f64,
    h_floor_vert: Option<&[f64]>,
) -> Result<Vec<f64>, String> {
    let target = target_cells.max(1.0);
    let inv_dim = 1.0 / (dim as f64);
    let exp_alpha = 1.0 / (2.0 * (order.max(1) as f64) + (dim as f64));

    let mut max_eta = 0.0_f64;
    let mut min_pos_eta = f64::INFINITY;
    for (ci, &e) in eta.iter().enumerate() {
        if !e.is_finite() || e < 0.0 {
            return Err(format!("invalid DWR indicator eta[{ci}] = {e}"));
        }
        if e > 0.0 {
            max_eta = max_eta.max(e);
            min_pos_eta = min_pos_eta.min(e);
        }
    }
    if max_eta <= 0.0 {
        return Ok((0..np)
            .map(|vi| h_floor_vert.map_or(h_max, |hf| hf[vi]))
            .collect());
    }

    let min_ratio = if dim == 3 { 0.25 } else { 0.125 };
    let cell_h_for_tau = |tau: f64, ci: usize| -> f64 {
        let e = eta[ci];
        let cap = cell_cap[ci];
        if e <= 0.0 || tau <= 0.0 {
            cap
        } else {
            let ratio = (tau / e).powf(exp_alpha).clamp(min_ratio, 4.0);
            (cell_s[ci] * ratio).clamp(h_min, cap)
        }
    };

    let grade = 0.4_f64;
    let verts_and_count = |tau: f64| -> (Vec<f64>, f64) {
        let mut num = vec![0.0_f64; np];
        let mut den = vec![0.0_f64; np];
        for ci in 0..nc {
            let v = cell_v[ci];
            let h = cell_h_for_tau(tau, ci);
            let inv_hd = if dim == 2 {
                1.0 / (h * h)
            } else {
                1.0 / (h * h * h)
            };
            let w_inv = v * inv_hd;
            for &vi in cell_verts(ci) {
                num[vi as usize] += w_inv;
                den[vi as usize] += v;
            }
        }
        let mut h_verts: Vec<f64> = (0..np)
            .map(|vi| {
                let cap = h_floor_vert.map_or(h_max, |hf| hf[vi]);
                if den[vi] > 0.0 && num[vi] > 0.0 {
                    (den[vi] / num[vi]).powf(inv_dim).clamp(h_min, cap)
                } else {
                    cap
                }
            })
            .collect();
        for _ in 0..32 {
            let mut changed = false;
            for &(u, v, d) in edges {
                let gd = grade * d;
                let hu = h_verts[u];
                let hv = h_verts[v];
                if hu > hv + gd + 1e-15 * hu {
                    h_verts[u] = hv + gd;
                    changed = true;
                } else if hv > hu + gd + 1e-15 * hv {
                    h_verts[v] = hu + gd;
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        let mut sum = 0.0_f64;
        for ci in 0..nc {
            let vs = cell_verts(ci);
            let mut inv_hd_sum = 0.0_f64;
            for &vi in vs {
                let h = h_verts[vi as usize];
                inv_hd_sum += if dim == 2 {
                    1.0 / (h * h)
                } else {
                    1.0 / (h * h * h)
                };
            }
            let inv_hd_mean = inv_hd_sum / (vs.len().max(1) as f64);
            sum += (cell_v[ci] / cell_unit_vol[ci]) * inv_hd_mean;
        }
        (h_verts, sum)
    };

    let mut lo = (min_pos_eta * 1e-18).max(1e-300);
    let mut hi = (max_eta * 1e18).min(1e300);
    let (_, n_min) = verts_and_count(hi);
    let eff_target = if n_min >= target * 0.98 {
        n_min * 1.15
    } else {
        target
    };
    while verts_and_count(lo).1 < eff_target && lo > 1e-290 {
        lo *= 1e-4;
    }
    while verts_and_count(hi).1 > eff_target && hi < 1e290 {
        hi *= 1e4;
    }
    let mut llo = lo.ln();
    let mut lhi = hi.ln();
    for _ in 0..64 {
        let mid = 0.5 * (llo + lhi);
        let (_, n_pred) = verts_and_count(mid.exp());
        if n_pred > eff_target {
            llo = mid;
        } else {
            lhi = mid;
        }
    }
    let tau = (0.5 * (llo + lhi)).exp();
    Ok(verts_and_count(tau).0)
}

fn validate_dwr_metric_args(
    dim: usize,
    nc: usize,
    np: usize,
    eta: &[f64],
    h_max: f64,
    h_min_fraction: f64,
    h_floor_vert: Option<&[f64]>,
) -> Result<f64, String> {
    if dim != 2 && dim != 3 {
        return Err(format!(
            "dwr_indicator_metrics requires dim 2 or 3, got {dim}"
        ));
    }
    if eta.len() != nc {
        return Err(format!("{} DWR indicators for {nc} cells", eta.len()));
    }
    if !(h_max > 0.0 && h_max.is_finite()) {
        return Err(format!("invalid h_max ({h_max})"));
    }
    if let Some(hf) = h_floor_vert {
        if hf.len() != np {
            return Err(format!("{} floor vertex sizes for {np} points", hf.len()));
        }
    }
    Ok((h_max * h_min_fraction.clamp(1e-8, 0.5)).max(1e-18))
}

fn cell_cap_from_floor(
    dim: usize,
    vs: &[u32],
    h_floor_vert: &[f64],
    h_min: f64,
    h_max: f64,
) -> f64 {
    let inv_dim = 1.0 / (dim as f64);
    let mut inv_sum = 0.0_f64;
    for &vi in vs {
        let h = h_floor_vert[vi as usize];
        inv_sum += if dim == 2 {
            1.0 / (h * h)
        } else {
            1.0 / (h * h * h)
        };
    }
    let inv_mean = inv_sum / (vs.len().max(1) as f64);
    (1.0 / inv_mean.max(1e-300))
        .powf(inv_dim)
        .clamp(h_min, h_max)
}

fn dwr_vertex_sizes(
    mesh: &SimplexMesh,
    eta: &[f64],
    order: usize,
    h_max: f64,
    h_min_fraction: f64,
    target_cells: f64,
    h_floor_vert: Option<&[f64]>,
) -> Result<Vec<f64>, String> {
    let nc = mesh.n_cells();
    let np = mesh.n_points();
    let dim = mesh.dim;
    let h_min = validate_dwr_metric_args(dim, nc, np, eta, h_max, h_min_fraction, h_floor_vert)?;

    let geo = geometry(mesh);
    let unit_vol = if dim == 2 {
        3.0_f64.sqrt() * 0.25
    } else {
        2.0_f64.sqrt() / 12.0
    };
    let inv_dim = 1.0 / (dim as f64);

    let mut cell_s = vec![h_max; nc];
    let mut cell_v = vec![0.0_f64; nc];
    let cell_unit_vol = vec![unit_vol; nc];
    let mut cell_cap = vec![h_max; nc];
    for ci in 0..nc {
        let v = geo.vol[ci].abs().max(1e-300);
        cell_v[ci] = v;
        let vs = mesh.cell(ci);
        let n_e = (vs.len() * (vs.len().saturating_sub(1))) / 2;
        let mut e2_sum = 0.0_f64;
        for a in 0..vs.len() {
            let pa = mesh.point(vs[a] as usize);
            for b in (a + 1)..vs.len() {
                let pb = mesh.point(vs[b] as usize);
                let mut d2 = 0.0_f64;
                for k in 0..dim {
                    let dk = pa[k] - pb[k];
                    d2 += dk * dk;
                }
                e2_sum += d2;
            }
        }
        let rms_edge = if n_e > 0 {
            (e2_sum / (n_e as f64)).sqrt()
        } else {
            h_min
        };
        let s_vol = (v / unit_vol).powf(inv_dim);
        cell_s[ci] = s_vol.max(0.5 * rms_edge).max(h_min);
        if let Some(hf) = h_floor_vert {
            cell_cap[ci] = cell_cap_from_floor(dim, vs, hf, h_min, h_max);
        }
    }

    let mut raw_edges: Vec<(usize, usize)> = Vec::with_capacity(nc * if dim == 2 { 3 } else { 6 });
    for ci in 0..nc {
        let vs = mesh.cell(ci);
        for a in 0..vs.len() {
            for b in (a + 1)..vs.len() {
                let u = vs[a] as usize;
                let v = vs[b] as usize;
                raw_edges.push((u.min(v), u.max(v)));
            }
        }
    }
    raw_edges.sort_unstable();
    raw_edges.dedup();
    let edges: Vec<(usize, usize, f64)> = raw_edges
        .into_iter()
        .map(|(u, v)| {
            let pu = mesh.point(u);
            let pv = mesh.point(v);
            let mut d2 = 0.0_f64;
            for k in 0..dim {
                let dk = pu[k] - pv[k];
                d2 += dk * dk;
            }
            (u, v, d2.sqrt())
        })
        .collect();

    solve_dwr_vertex_sizes(
        dim,
        np,
        nc,
        &cell_v,
        &cell_unit_vol,
        &cell_s,
        &cell_cap,
        |ci| mesh.cell(ci),
        &edges,
        eta,
        order,
        h_max,
        h_min,
        target_cells,
        h_floor_vert,
    )
}

fn dwr_vertex_sizes_mixed(
    mesh: &MixedDiscretisation,
    eta: &[f64],
    order: usize,
    h_max: f64,
    h_min_fraction: f64,
    target_cells: f64,
    h_floor_vert: Option<&[f64]>,
) -> Result<Vec<f64>, String> {
    let nc = mesh.n_cells();
    let np = mesh.n_points();
    let dim = mesh.dim;
    let h_min = validate_dwr_metric_args(dim, nc, np, eta, h_max, h_min_fraction, h_floor_vert)?;

    let inv_dim = 1.0 / (dim as f64);
    let mut cell_s = vec![h_max; nc];
    let mut cell_v = vec![0.0_f64; nc];
    let mut cell_unit_vol = vec![1.0_f64; nc];
    let mut cell_cap = vec![h_max; nc];
    for ci in 0..nc {
        let ct = mesh.cell_type(ci);
        let uvol = cell_unit_volume(ct);
        cell_unit_vol[ci] = uvol;
        let v = cell_measure_mixed(mesh, ci).abs().max(1e-300);
        cell_v[ci] = v;
        let vs = mesh.cell(ci);
        let le = cell_local_edges(ct);
        let mut e2_sum = 0.0_f64;
        for &(a, b) in le {
            let pa = mesh.point(vs[a] as usize);
            let pb = mesh.point(vs[b] as usize);
            let mut d2 = 0.0_f64;
            for k in 0..dim {
                let dk = pa[k] - pb[k];
                d2 += dk * dk;
            }
            e2_sum += d2;
        }
        let rms_edge = if !le.is_empty() {
            (e2_sum / (le.len() as f64)).sqrt()
        } else {
            h_min
        };
        let s_vol = (v / uvol).powf(inv_dim);
        cell_s[ci] = s_vol.max(0.5 * rms_edge).max(h_min);
        if let Some(hf) = h_floor_vert {
            cell_cap[ci] = cell_cap_from_floor(dim, vs, hf, h_min, h_max);
        }
    }

    let mut raw_edges: Vec<(usize, usize)> = Vec::with_capacity(nc * if dim == 2 { 4 } else { 8 });
    for ci in 0..nc {
        let vs = mesh.cell(ci);
        for &(a, b) in cell_local_edges(mesh.cell_type(ci)) {
            let u = vs[a] as usize;
            let v = vs[b] as usize;
            raw_edges.push((u.min(v), u.max(v)));
        }
    }
    raw_edges.sort_unstable();
    raw_edges.dedup();
    let edges: Vec<(usize, usize, f64)> = raw_edges
        .into_iter()
        .map(|(u, v)| {
            let pu = mesh.point(u);
            let pv = mesh.point(v);
            let mut d2 = 0.0_f64;
            for k in 0..dim {
                let dk = pu[k] - pv[k];
                d2 += dk * dk;
            }
            (u, v, d2.sqrt())
        })
        .collect();

    solve_dwr_vertex_sizes(
        dim,
        np,
        nc,
        &cell_v,
        &cell_unit_vol,
        &cell_s,
        &cell_cap,
        |ci| mesh.cell(ci),
        &edges,
        eta,
        order,
        h_max,
        h_min,
        target_cells,
        h_floor_vert,
    )
}

fn metrics_from_h_verts<const D: usize>(
    h_verts: Vec<f64>,
    floor: Option<&[Sym<D>]>,
) -> Vec<Sym<D>> {
    h_verts
        .into_iter()
        .enumerate()
        .map(|(vi, h)| {
            let m = isotropic::<D>(h);
            match floor {
                Some(fl) => intersect(&m, &fl[vi]),
                None => m,
            }
        })
        .collect()
}

fn dwr_metrics_generic<const D: usize>(
    mesh: &SimplexMesh,
    eta: &[f64],
    order: usize,
    h_max: f64,
    h_min_fraction: f64,
    target_cells: f64,
    floor: Option<&[Sym<D>]>,
) -> Result<Vec<Sym<D>>, String> {
    if mesh.dim != D {
        return Err(format!("dwr_indicator_metrics requires a {D}D mesh"));
    }
    let np = mesh.n_points();
    if let Some(fl) = floor {
        if fl.len() != np {
            return Err(format!("{} floor metrics for {np} points", fl.len()));
        }
    }
    let h_min = (h_max * h_min_fraction.clamp(1e-8, 0.5)).max(1e-18);
    let h_floor = metric_floor_sizes(floor, h_min, h_max);
    let h_verts = dwr_vertex_sizes(
        mesh,
        eta,
        order,
        h_max,
        h_min_fraction,
        target_cells,
        h_floor.as_deref(),
    )?;
    Ok(metrics_from_h_verts(h_verts, floor))
}

fn dwr_metrics_mixed_generic<const D: usize>(
    mesh: &MixedDiscretisation,
    eta: &[f64],
    order: usize,
    h_max: f64,
    h_min_fraction: f64,
    target_cells: f64,
    floor: Option<&[Sym<D>]>,
) -> Result<Vec<Sym<D>>, String> {
    if mesh.dim != D {
        return Err(format!("dwr_indicator_metrics requires a {D}D mesh"));
    }
    let np = mesh.n_points();
    if let Some(fl) = floor {
        if fl.len() != np {
            return Err(format!("{} floor metrics for {np} points", fl.len()));
        }
    }
    let h_min = (h_max * h_min_fraction.clamp(1e-8, 0.5)).max(1e-18);
    let h_floor = metric_floor_sizes(floor, h_min, h_max);
    let h_verts = dwr_vertex_sizes_mixed(
        mesh,
        eta,
        order,
        h_max,
        h_min_fraction,
        target_cells,
        h_floor.as_deref(),
    )?;
    Ok(metrics_from_h_verts(h_verts, floor))
}

/// Converts cellwise 2D DWR goal error indicators `eta[ci] = |delta J_K|` (not squared!)
/// into vertex metric tensors for `femcore::meshing::adapt_to_metrics`, intersected with `floor`.
pub fn dwr_indicator_metrics_2d(
    mesh: &SimplexMesh,
    eta: &[f64],
    order: usize,
    h_max: f64,
    h_min_fraction: f64,
    target_cells: f64,
    floor: Option<&[Sym<2>]>,
) -> Result<Vec<Sym<2>>, String> {
    dwr_metrics_generic::<2>(mesh, eta, order, h_max, h_min_fraction, target_cells, floor)
}

/// Converts cellwise 3D DWR goal error indicators `eta[ci] = |delta J_K|` (not squared!)
/// into vertex metric tensors for `femcore::meshing::adapt3d::adapt_to_metrics3`, intersected with `floor`.
pub fn dwr_indicator_metrics_3d(
    mesh: &SimplexMesh,
    eta: &[f64],
    order: usize,
    h_max: f64,
    h_min_fraction: f64,
    target_cells: f64,
    floor: Option<&[Sym<3>]>,
) -> Result<Vec<Sym<3>>, String> {
    dwr_metrics_generic::<3>(mesh, eta, order, h_max, h_min_fraction, target_cells, floor)
}

/// Converts cellwise 2D DWR goal error indicators on a [`MixedDiscretisation`] into vertex metric tensors.
pub fn dwr_indicator_metrics_2d_mixed(
    mesh: &MixedDiscretisation,
    eta: &[f64],
    order: usize,
    h_max: f64,
    h_min_fraction: f64,
    target_cells: f64,
    floor: Option<&[Sym<2>]>,
) -> Result<Vec<Sym<2>>, String> {
    dwr_metrics_mixed_generic::<2>(mesh, eta, order, h_max, h_min_fraction, target_cells, floor)
}

/// Converts cellwise 3D DWR goal error indicators on a [`MixedDiscretisation`] into vertex metric tensors.
pub fn dwr_indicator_metrics_3d_mixed(
    mesh: &MixedDiscretisation,
    eta: &[f64],
    order: usize,
    h_max: f64,
    h_min_fraction: f64,
    target_cells: f64,
    floor: Option<&[Sym<3>]>,
) -> Result<Vec<Sym<3>>, String> {
    dwr_metrics_mixed_generic::<3>(mesh, eta, order, h_max, h_min_fraction, target_cells, floor)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fem::quad_rule;
    use crate::mesh::SimplexMesh;
    use crate::testkit::block;

    fn two_domain_2d_mesh(nx: usize, ny: usize) -> SimplexMesh {
        let mut pts = Vec::new();
        for iy in 0..=ny {
            for ix in 0..=nx {
                pts.extend_from_slice(&[(ix as f64) / (nx as f64), (iy as f64) / (ny as f64)]);
            }
        }
        let vid = |ix: usize, iy: usize| -> u32 { (iy * (nx + 1) + ix) as u32 };
        let mut cells = Vec::new();
        let mut labels = Vec::new();
        for iy in 0..ny {
            for ix in 0..nx {
                let lbl = if ix < nx / 2 { 1 } else { 2 };
                let (v00, v10, v11, v01) = (
                    vid(ix, iy),
                    vid(ix + 1, iy),
                    vid(ix + 1, iy + 1),
                    vid(ix, iy + 1),
                );
                cells.extend_from_slice(&[v00, v10, v11, v00, v11, v01]);
                labels.extend_from_slice(&[lbl, lbl]);
            }
        }
        SimplexMesh::new(2, pts, cells, labels, vec![], vec![])
    }

    #[test]
    fn spr_recovers_complex_linear_and_quadratic_with_zero_cross_domain_smearing() {
        let mesh2 = two_domain_2d_mesh(6, 6);
        let nc = mesh2.n_cells();

        let eval_f = |lbl: i32, x: f64, y: f64, quad: bool| -> C {
            if lbl == 1 {
                let lin = c(1.5, -0.7) * x + c(-0.8, 2.2) * y + c(3.0, 1.0);
                if quad {
                    lin + c(0.6, 0.3) * x * x - c(1.1, 0.4) * x * y + c(0.9, -0.5) * y * y
                } else {
                    lin
                }
            } else {
                // Sharp jump across x = 0.5 boundary!
                let lin = c(-4.0, 2.5) * x + c(5.0, -1.5) * y + c(-12.0, 4.0);
                if quad {
                    lin + c(-0.8, 0.9) * x * x + c(0.7, -0.3) * x * y - c(1.2, 0.6) * y * y
                } else {
                    lin
                }
            }
        };

        // 1. Order = 1 exact linear recovery across discontinuous 2-domain 2D mesh
        let mut offs1 = Vec::with_capacity(nc + 1);
        let mut pos1 = Vec::new();
        let mut w1 = Vec::new();
        let mut vals1 = Vec::new();
        offs1.push(0);
        for ci in 0..nc {
            let v = mesh2.cell(ci);
            let cx = (mesh2.point(v[0] as usize)[0]
                + mesh2.point(v[1] as usize)[0]
                + mesh2.point(v[2] as usize)[0])
                / 3.0;
            let cy = (mesh2.point(v[0] as usize)[1]
                + mesh2.point(v[1] as usize)[1]
                + mesh2.point(v[2] as usize)[1])
                / 3.0;
            pos1.push([cx, cy, 0.0]);
            w1.push(1.0);
            vals1.push(eval_f(mesh2.cell_labels[ci], cx, cy, false));
            offs1.push(pos1.len());
        }
        let rec1 = recover_spr_complex(&mesh2, 1, 1, &offs1, &pos1, &w1, &vals1).unwrap();
        let mut out = [c(0.0, 0.0)];
        for ci in 0..nc {
            let lbl = mesh2.cell_labels[ci];
            let v = mesh2.cell(ci);
            for (bary, vv) in [
                ([1.0, 0.0, 0.0], v[0]),
                ([0.0, 1.0, 0.0], v[1]),
                ([0.0, 0.0, 1.0], v[2]),
            ] {
                rec1.eval_into(ci, &bary, &mut out);
                let px = mesh2.point(vv as usize)[0];
                let py = mesh2.point(vv as usize)[1];
                let exact = eval_f(lbl, px, py, false);
                assert!(
                    (out[0] - exact).norm() < 1e-11,
                    "2D P1 SPR cell {ci} lbl {lbl}: got {:?} vs {exact:?}",
                    out[0]
                );
            }
        }

        // 2. Order = 2 exact quadratic recovery across discontinuous 2-domain 2D mesh
        let qr2 = quad_rule(2, 2);
        let mut offs2 = Vec::with_capacity(nc + 1);
        let mut pos2 = Vec::new();
        let mut w2 = Vec::new();
        let mut vals2 = Vec::new();
        offs2.push(0);
        for ci in 0..nc {
            let v = mesh2.cell(ci);
            let pts = [
                mesh2.point(v[0] as usize),
                mesh2.point(v[1] as usize),
                mesh2.point(v[2] as usize),
            ];
            for (l, &wq) in qr2.lam.iter().zip(&qr2.w) {
                let x = l[0] * pts[0][0] + l[1] * pts[1][0] + l[2] * pts[2][0];
                let y = l[0] * pts[0][1] + l[1] * pts[1][1] + l[2] * pts[2][1];
                pos2.push([x, y, 0.0]);
                w2.push(wq);
                vals2.push(eval_f(mesh2.cell_labels[ci], x, y, true));
            }
            offs2.push(pos2.len());
        }
        let rec2 = recover_spr_complex(&mesh2, 2, 1, &offs2, &pos2, &w2, &vals2).unwrap();
        for ci in 0..nc {
            let lbl = mesh2.cell_labels[ci];
            let v = mesh2.cell(ci);
            let pts = [
                mesh2.point(v[0] as usize),
                mesh2.point(v[1] as usize),
                mesh2.point(v[2] as usize),
            ];
            let bary = [0.25, 0.45, 0.30];
            rec2.eval_into(ci, &bary, &mut out);
            let x = bary[0] * pts[0][0] + bary[1] * pts[1][0] + bary[2] * pts[2][0];
            let y = bary[0] * pts[0][1] + bary[1] * pts[1][1] + bary[2] * pts[2][1];
            let exact = eval_f(lbl, x, y, true);
            assert!(
                (out[0] - exact).norm() < 1e-10,
                "2D P2 SPR cell {ci} lbl {lbl}: got {:?} vs {exact:?}",
                out[0]
            );
        }

        // 3. 3D P2 quadratic SPR check on block mesh
        let mesh3 = block(1.0, 1.0, 1.0, 3, 3, 3);
        let nc3 = mesh3.n_cells();
        let qr3 = quad_rule(3, 2);
        let eval_f3 = |p: [f64; 3]| -> C {
            c(1.0, 0.5)
                + c(0.4, -0.2) * p[0]
                + c(-0.3, 0.8) * p[1]
                + c(0.6, 0.1) * p[2]
                + c(0.5, -0.4) * p[0] * p[1]
                + c(-0.2, 0.3) * p[2] * p[2]
        };
        let mut offs3 = Vec::with_capacity(nc3 + 1);
        let mut pos3 = Vec::new();
        let mut w3 = Vec::new();
        let mut vals3 = Vec::new();
        offs3.push(0);
        for ci in 0..nc3 {
            let v = mesh3.cell(ci);
            for (l, &wq) in qr3.lam.iter().zip(&qr3.w) {
                let mut p = [0.0; 3];
                for a in 0..4 {
                    for k in 0..3 {
                        p[k] += l[a] * mesh3.point(v[a] as usize)[k];
                    }
                }
                pos3.push(p);
                w3.push(wq);
                vals3.push(eval_f3(p));
            }
            offs3.push(pos3.len());
        }
        let rec3 = recover_spr_complex(&mesh3, 2, 1, &offs3, &pos3, &w3, &vals3).unwrap();
        for ci in 0..nc3 {
            let v = mesh3.cell(ci);
            let bary = [0.2, 0.3, 0.15, 0.35];
            let mut p = [0.0; 3];
            for a in 0..4 {
                for k in 0..3 {
                    p[k] += bary[a] * mesh3.point(v[a] as usize)[k];
                }
            }
            rec3.eval_into(ci, &bary, &mut out);
            let exact = eval_f3(p);
            assert!(
                (out[0] - exact).norm() < 1e-10,
                "3D P2 SPR cell {ci}: got {:?} vs {exact:?}",
                out[0]
            );
        }
    }

    #[test]
    fn dwr_indicator_metrics_refine_high_error_and_are_deterministic() {
        let mesh2 = two_domain_2d_mesh(4, 4);
        let mut eta2 = vec![1e-8; mesh2.n_cells()];
        for ci in 0..mesh2.n_cells() {
            if mesh2.cell_labels[ci] == 1 {
                eta2[ci] = 1e-2;
            }
        }
        let m_a = dwr_indicator_metrics_2d(&mesh2, &eta2, 2, 0.5, 1e-3, 512.0, None).unwrap();
        let m_b = dwr_indicator_metrics_2d(&mesh2, &eta2, 2, 0.5, 1e-3, 512.0, None).unwrap();
        assert_eq!(m_a, m_b, "2D DWR metrics must be bit-identical");
        // Corner at (0, 0) in domain 1 must ask for strictly smaller h (larger M_00 = 1/h^2) than (1, 1) in domain 2
        assert!(m_a[0][0][0] > 10.0 * m_a[mesh2.n_points() - 1][0][0]);

        let mesh3 = block(1.0, 1.0, 1.0, 2, 2, 2);
        let eta3: Vec<f64> = (0..mesh3.n_cells())
            .map(|ci| if ci < mesh3.n_cells() / 2 { 1e-2 } else { 1e-7 })
            .collect();
        let m3_a = dwr_indicator_metrics_3d(&mesh3, &eta3, 1, 0.5, 1e-3, 256.0, None).unwrap();
        let m3_b = dwr_indicator_metrics_3d(&mesh3, &eta3, 1, 0.5, 1e-3, 256.0, None).unwrap();
        assert_eq!(m3_a, m3_b, "3D DWR metrics must be bit-identical");
    }

    #[test]
    fn mixed_spr_recovers_quadratic_polynomial_and_metrics_are_deterministic() {
        use crate::fem_mixed::quad_rule_mixed;
        use crate::mesh::cells::CellMesh;

        let (nx, ny) = (6usize, 6usize);
        let mut cm = CellMesh::<2>::new();
        for iy in 0..=ny {
            for ix in 0..=nx {
                cm.points
                    .push([(ix as f64) / (nx as f64), (iy as f64) / (ny as f64)]);
            }
        }
        let vid = |ix: usize, iy: usize| -> u32 { (iy * (nx + 1) + ix) as u32 };
        for iy in 0..ny {
            for ix in 0..nx {
                let (v00, v10, v11, v01) = (
                    vid(ix, iy),
                    vid(ix + 1, iy),
                    vid(ix + 1, iy + 1),
                    vid(ix, iy + 1),
                );
                if ix < nx / 2 {
                    cm.push_cell(CellType::Tri, &[v00, v10, v11], 1);
                    cm.push_cell(CellType::Tri, &[v00, v11, v01], 1);
                } else {
                    cm.push_cell(CellType::Quad, &[v00, v10, v11, v01], 2);
                }
            }
        }
        let mixed = MixedDiscretisation::from_cell_mesh::<2>(&cm).unwrap();
        let nc = mixed.n_cells();
        let eval_f = |lbl: i32, x: f64, y: f64| -> C {
            if lbl == 1 {
                c(1.5, -0.7) * x + c(-0.8, 2.2) * y + c(3.0, 1.0) + c(0.6, 0.3) * x * x
                    - c(1.1, 0.4) * x * y
                    + c(0.9, -0.5) * y * y
            } else {
                c(-4.0, 2.5) * x
                    + c(5.0, -1.5) * y
                    + c(-12.0, 4.0)
                    + c(-0.8, 0.9) * x * x
                    + c(0.7, -0.3) * x * y
                    - c(1.2, 0.6) * y * y
            }
        };

        let mut offs = Vec::with_capacity(nc + 1);
        let mut pos = Vec::new();
        let mut w = Vec::new();
        let mut vals = Vec::new();
        offs.push(0);
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for ci in 0..nc {
            let ct = mixed.cell_type(ci);
            let rule = quad_rule_mixed(ct, 2);
            let iso = IsoparametricCell::from_mesh(&mixed, ci);
            let lbl = mixed.cell_labels[ci];
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                pos.push(jg.x);
                w.push(wq * jg.det.abs());
                vals.push(eval_f(lbl, jg.x[0], jg.x[1]));
            }
            offs.push(pos.len());
        }

        let rec = recover_spr_complex_with_groups_mixed(
            &mixed,
            &mixed.cell_labels,
            LagrangeSpace::Order2Serendipity,
            1,
            &offs,
            &pos,
            &w,
            &vals,
        )
        .unwrap();
        let mut out = [c(0.0, 0.0)];
        let mut sv = Vec::new();
        let mut sdv = Vec::new();
        for ci in 0..nc {
            let ct = mixed.cell_type(ci);
            let xi = match ct {
                CellType::Tri => [0.25, 0.45],
                CellType::Quad => [0.35, -0.4],
                _ => unreachable!(),
            };
            let iso = IsoparametricCell::from_mesh(&mixed, ci);
            let p = iso.eval_into(&xi, &mut sn, &mut sdn).x;
            rec.eval_into(ci, &xi, &mut out, &mut sv, &mut sdv);
            let exact = eval_f(mixed.cell_labels[ci], p[0], p[1]);
            assert!(
                (out[0] - exact).norm() < 1e-10,
                "mixed SPR cell {ci} ({ct:?}): got {:?} vs {exact:?}",
                out[0]
            );
        }

        let eta: Vec<f64> = (0..nc)
            .map(|ci| {
                if mixed.cell_labels[ci] == 1 {
                    1e-2
                } else {
                    1e-8
                }
            })
            .collect();
        let m_a = dwr_indicator_metrics_2d_mixed(&mixed, &eta, 2, 0.5, 1e-3, 512.0, None).unwrap();
        let m_b = dwr_indicator_metrics_2d_mixed(&mixed, &eta, 2, 0.5, 1e-3, 512.0, None).unwrap();
        assert_eq!(m_a, m_b, "mixed 2D DWR metrics must be bit-identical");
        assert!(m_a[0][0][0] > 10.0 * m_a[mixed.n_points() - 1][0][0]);
    }
}
