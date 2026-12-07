// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Shared complex-valued scalar Lagrange finite-element assembly and direct solver helpers
//! over [`MixedDiscretisation`] for frequency-domain diffusion (`heat_harmonic`,
//! `axisymmetric_heat_harmonic`, `magnetodynamic`, `axisymmetric_magnetodynamic`).

use crate::common::{axi_weight, build_facet_to_cell_mixed};
use femcore::fem::free_dofs;
use femcore::fem_mixed::{
    eval_facet_jacobian, facet_lagrange_shape, facet_rule_mixed, lagrange_shape_into, quad_rule_mixed,
    IsoparametricCell, MixedLagrangeDofMap,
};
use femcore::linalg::csr::{CCoo, CCsr};
use femcore::linalg::driver::{DirectSolveCheck, DirectSolver};
use femcore::linalg::par::chunk_map;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::material::M3;
use femcore::mesh::mixed::MixedDiscretisation;

/// Deterministic chunked parallel assembly of a complex CSR matrix over cells `[0..nc)`.
pub(crate) fn assemble_parallel_complex<F>(nc: usize, nrows: usize, ncols: usize, f: F) -> CCsr
where
    F: Fn(std::ops::Range<usize>, &mut CCoo) + Sync,
{
    if nc == 0 {
        return CCsr::zeros(nrows, ncols);
    }
    let nparts = if nc < 2000 { 1 } else { nc.div_ceil(2048).min(16) };
    let chunk = nc.div_ceil(nparts).max(1);
    let nchunks = nc.div_ceil(chunk);
    let parts = chunk_map(nchunks, nchunks > 1, |pid| {
        let lo = pid * chunk;
        let hi = (lo + chunk).min(nc);
        let mut coo = CCoo::new(nrows, ncols);
        f(lo..hi, &mut coo);
        coo.to_csr()
    });
    CCsr::sum_all(parts)
}

/// Assembles a complex Helmholtz / eddy-current bilinear form over [`MixedDiscretisation`]:
/// `A_{ab} = \int_\Omega [ (\nabla \phi_a)^T D_c (\nabla \phi_b) + (m_{re,c} + j m_{im,c}) \phi_a \phi_b ] w dV`,
/// or, when `axi_azimuthal_curl == true` on an axisymmetric `(r, z)` mesh,
/// `A_{ab} = \int_\Omega [ D_c ( (\partial_r \phi_a + \phi_a/r)(\partial_r \phi_b + \phi_b/r) + \partial_z \phi_a \partial_z \phi_b ) + (m_{re,c} + j m_{im,c}) \phi_a \phi_b ] 2 \pi r dr dz`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn assemble_complex_helmholtz_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    diff_tensor: Option<&[M3]>,
    diff_scalar: &[f64],
    mass_re: &[f64],
    mass_im: &[f64],
    axisymmetric: bool,
    axi_azimuthal_curl: bool,
) -> CCsr {
    let d = mesh.dim;
    let n = dof_map.n_dofs;
    let base_deg = 2 * dof_map.space.order();

    assemble_parallel_complex(mesh.n_cells(), n, n, |range, coo| {
        let mut vals = Vec::new();
        let mut dxi = Vec::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        let mut grads: Vec<[f64; 3]> = Vec::new();
        let mut ke = Vec::new();

        for c in range {
            let ct = mesh.cell_type(c);
            let iso = IsoparametricCell::from_mesh(mesh, c);
            let deg =
                if iso.curved || axisymmetric || axi_azimuthal_curl { (base_deg + 4).max(8) } else { base_deg.max(2) };
            let rule = quad_rule_mixed(ct, deg);
            let dofs = dof_map.cell_dofs(c);
            let nloc = dofs.len();
            ke.clear();
            ke.resize(nloc * nloc, C64::ZERO);
            let m_c = C64::new(mass_re[c], mass_im[c]);

            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
                grads.clear();
                for a in 0..nloc {
                    grads.push(jac_k.map_grad(dxi[a]));
                }
                let weight = wq * jac_k.det.abs() * axi_weight(jac_k.x, axisymmetric);

                if axi_azimuthal_curl {
                    let dc = diff_scalar[c];
                    let inv_r = 1.0 / jac_k.x[0].max(1e-30);
                    for a in 0..nloc {
                        let gra = grads[a][0] + vals[a] * inv_r;
                        let gza = grads[a][1];
                        for b in 0..nloc {
                            let grb = grads[b][0] + vals[b] * inv_r;
                            let gzb = grads[b][1];
                            let stiff = dc * (gra * grb + gza * gzb);
                            let mass = m_c * (vals[a] * vals[b]);
                            ke[a * nloc + b] += C64::from_f64(weight) * (C64::from_f64(stiff) + mass);
                        }
                    }
                } else if let Some(kt) = diff_tensor {
                    let kc = &kt[c];
                    for a in 0..nloc {
                        let mut kg = [0.0; 3];
                        for i in 0..d {
                            for j in 0..d {
                                kg[i] += kc[i][j] * grads[a][j];
                            }
                        }
                        for b in 0..nloc {
                            let mut dot = 0.0;
                            for i in 0..d {
                                dot += kg[i] * grads[b][i];
                            }
                            let mass = m_c * (vals[a] * vals[b]);
                            ke[a * nloc + b] += C64::from_f64(weight) * (C64::from_f64(dot) + mass);
                        }
                    }
                } else {
                    let dc = diff_scalar[c];
                    for a in 0..nloc {
                        for b in 0..nloc {
                            let mut dot = 0.0;
                            for k in 0..d {
                                dot += grads[a][k] * grads[b][k];
                            }
                            let mass = m_c * (vals[a] * vals[b]);
                            ke[a * nloc + b] += C64::from_f64(weight) * (C64::from_f64(dc * dot) + mass);
                        }
                    }
                }
            }
            coo.push_block(dofs, dofs, &ke);
        }
    })
}

/// Assembles a complex boundary mass matrix `M_{ab} = \int_{\Gamma(labels)} coeff * \phi_a \phi_b w dS`.
pub(crate) fn assemble_complex_boundary_mass_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    coeff: C64,
    axisymmetric: bool,
) -> CCsr {
    let n = dof_map.n_dofs;
    if coeff == C64::ZERO || labels.is_empty() {
        return CCsr::zeros(n, n);
    }
    let deg = if axisymmetric || mesh.has_curved() {
        (2 * dof_map.space.order() + 4).max(8)
    } else {
        2 * dof_map.space.order() + 2
    };
    let mut coo = CCoo::new(n, n);
    let mut dofs = Vec::new();
    let mut ke = Vec::new();
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        dof_map.facet_dofs(mesh, f, &mut dofs);
        let nloc = dofs.len();
        ke.clear();
        ke.resize(nloc * nloc, C64::ZERO);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_factor, _) = eval_facet_jacobian(mesh, f, xi);
            let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
            let w = coeff * (wq * ds_factor * axi_weight(x_q, axisymmetric));
            for a in 0..nloc {
                for b in 0..nloc {
                    ke[a * nloc + b] += w * (nv[a] * nv[b]);
                }
            }
        }
        coo.push_block(&dofs, &dofs, &ke);
    }
    coo.to_csr()
}

/// Assembles a complex volumetric source vector `b_a = \int_\Omega (src_re[c] + j src_im[c]) \phi_a w dV`.
pub(crate) fn assemble_complex_source_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    src_re: &[f64],
    src_im: &[f64],
    axisymmetric: bool,
) -> Vec<C64> {
    let n = dof_map.n_dofs;
    let base_deg = 2 * dof_map.space.order();
    let mut out = vec![C64::ZERO; n];
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();

    for c in 0..mesh.n_cells() {
        let sc = C64::new(src_re[c], src_im[c]);
        if sc == C64::ZERO {
            continue;
        }
        let ct = mesh.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mesh, c);
        let deg = if iso.curved || axisymmetric { (base_deg + 4).max(8) } else { base_deg.max(2) };
        let rule = quad_rule_mixed(ct, deg);
        let dofs = dof_map.cell_dofs(c);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
            let w = sc * (wq * jac_k.det.abs() * axi_weight(jac_k.x, axisymmetric));
            for (a, &gd) in dofs.iter().enumerate() {
                out[gd] += w * vals[a];
            }
        }
    }
    out
}

/// Assembles a constant complex boundary load `b_a = \int_{\Gamma(labels)} val * \phi_a w dS`.
pub(crate) fn assemble_complex_boundary_load_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    val: C64,
    axisymmetric: bool,
) -> Vec<C64> {
    let mut out = vec![C64::ZERO; dof_map.n_dofs];
    if val == C64::ZERO || labels.is_empty() {
        return out;
    }
    let deg = if axisymmetric || mesh.has_curved() {
        (2 * dof_map.space.order() + 4).max(8)
    } else {
        2 * dof_map.space.order() + 2
    };
    let mut dofs = Vec::new();
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        dof_map.facet_dofs(mesh, f, &mut dofs);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_factor, _) = eval_facet_jacobian(mesh, f, xi);
            let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
            let w = val * (wq * ds_factor * axi_weight(x_q, axisymmetric));
            for (a, &gd) in dofs.iter().enumerate() {
                out[gd] += w * nv[a];
            }
        }
    }
    out
}

/// Computes the cell centroid `[x, y, z]` of cell `c` on a [`MixedDiscretisation`].
#[inline]
pub(crate) fn cell_centroid_mixed(mesh: &MixedDiscretisation, c: usize) -> [f64; 3] {
    let vs = mesh.cell(c);
    let mut cen = [0.0; 3];
    let inv = 1.0 / (vs.len().max(1) as f64);
    for &v in vs {
        let p = mesh.point3(v as usize);
        cen[0] += p[0] * inv;
        cen[1] += p[1] * inv;
        cen[2] += p[2] * inv;
    }
    cen
}

/// Orients the raw `n_hat` returned by `eval_facet_jacobian` to point outward from its owning cell.
#[inline]
pub(crate) fn orient_outward_normal(
    mesh: &MixedDiscretisation,
    cell_opt: Option<usize>,
    x_q: [f64; 3],
    n_hat: [f64; 3],
) -> [f64; 3] {
    let Some(c) = cell_opt else {
        return n_hat;
    };
    let cen = cell_centroid_mixed(mesh, c);
    let dot = (x_q[0] - cen[0]) * n_hat[0] + (x_q[1] - cen[1]) * n_hat[1] + (x_q[2] - cen[2]) * n_hat[2];
    if dot < 0.0 {
        [-n_hat[0], -n_hat[1], -n_hat[2]]
    } else {
        n_hat
    }
}

/// Assembles a spatially varying complex boundary load `b_a = \int_{\Gamma(labels)} f(x, n_out) * \phi_a w dS`
/// where `n_out` is oriented outward from the adjacent cell.
pub(crate) fn assemble_complex_boundary_load_fn_mixed(
    mesh: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    labels: &[i32],
    f_eval: impl Fn([f64; 3], [f64; 3]) -> C64,
    axisymmetric: bool,
) -> Vec<C64> {
    let mut out = vec![C64::ZERO; dof_map.n_dofs];
    if labels.is_empty() {
        return out;
    }
    let facet_to_cell = build_facet_to_cell_mixed(mesh);
    let deg = if axisymmetric || mesh.has_curved() {
        (2 * dof_map.space.order() + 4).max(8)
    } else {
        2 * dof_map.space.order() + 2
    };
    let mut dofs = Vec::new();
    for f in 0..mesh.n_facets() {
        if !labels.contains(&mesh.facet_labels[f]) {
            continue;
        }
        let ft = mesh.facet_type(f);
        let rule = facet_rule_mixed(ft, deg);
        dof_map.facet_dofs(mesh, f, &mut dofs);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let (x_q, ds_factor, n_raw) = eval_facet_jacobian(mesh, f, xi);
            let n_out = orient_outward_normal(mesh, facet_to_cell[f], x_q, n_raw);
            let val = f_eval(x_q, n_out);
            if val == C64::ZERO {
                continue;
            }
            let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
            let w = val * (wq * ds_factor * axi_weight(x_q, axisymmetric));
            for (a, &gd) in dofs.iter().enumerate() {
                out[gd] += w * nv[a];
            }
        }
    }
    out
}

/// Solves complex linear system(s) `A u^{(p)} = rhs^{(p)}` with Dirichlet constraints `u^{(p)}[fixed] = fixed_vals^{(p)}`
/// in a single sparse complex factorization via [`DirectSolver`].
pub(crate) fn solve_complex_direct_checked(
    a: &CCsr,
    rhs_list: &[Vec<C64>],
    fixed: &[usize],
    fixed_vals: &[Vec<C64>],
) -> Result<(Vec<Vec<C64>>, DirectSolveCheck, usize), String> {
    let n = a.nrows();
    if rhs_list.is_empty() {
        return Err("solve_complex_direct_checked requires at least one right-hand side".into());
    }
    if fixed_vals.len() != rhs_list.len() {
        return Err("fixed_vals length must match rhs_list length".into());
    }
    for (p, (r, fv)) in rhs_list.iter().zip(fixed_vals).enumerate() {
        if r.len() != n || fv.len() != fixed.len() {
            return Err(format!("RHS {p} or Dirichlet value length mismatch"));
        }
    }

    let free = free_dofs(n, fixed);
    let n_free = free.len();
    let mut solutions: Vec<Vec<C64>> = fixed_vals
        .iter()
        .map(|fv| {
            let mut u = vec![C64::ZERO; n];
            for (&d, &v) in fixed.iter().zip(fv) {
                u[d] = v;
            }
            u
        })
        .collect();

    if n_free == 0 {
        let trivial = CCsr::from_triplets(1, 1, &[(0, 0, C64::ONE)]).map_err(|e| e.to_string())?;
        let dummy = DirectSolver::<C64>::new(&trivial, false)?;
        let (_, chk) = dummy.try_solve_checked(&trivial, &[C64::ZERO])?;
        return Ok((solutions, chk, 0));
    }

    let aff = a.submatrix(&free, &free);
    let any_nonzero_dirichlet = fixed_vals.iter().any(|fv| fv.iter().any(|&v| v != C64::ZERO));
    let afx = if any_nonzero_dirichlet && !fixed.is_empty() { Some(a.submatrix(&free, fixed)) } else { None };

    let rhs_free_list: Vec<Vec<C64>> = rhs_list
        .iter()
        .zip(fixed_vals)
        .map(|(rhs, fv)| {
            if let Some(ref m_fx) = afx {
                let ax = m_fx.matvec(fv);
                free.iter().enumerate().map(|(row, &gd)| rhs[gd] - ax[row]).collect()
            } else {
                free.iter().map(|&gd| rhs[gd]).collect()
            }
        })
        .collect();

    let solver = DirectSolver::<C64>::new(&aff, false)?;
    let (u_free_list, chk) = solver.try_solve_many_checked(&aff, &rhs_free_list)?;
    for (p, u_free) in u_free_list.iter().enumerate() {
        for (a_idx, &gd) in free.iter().enumerate() {
            solutions[p][gd] = u_free[a_idx];
        }
    }
    Ok((solutions, chk, n_free))
}
