// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Elastic modes of a body of revolution (a ring, a disk, a wheel, a hemisphere) on its half-plane
//! cross-section: the displacement is `u(r, z) exp(-i m theta)` with azimuthal order `m`, and the
//! mesh has `x = r`, `y = z`. Supports both `SimplexMesh` and native `MixedDiscretisation` (`Tri` +
//! `Quad`, straight and curved), with full `2x2` `(r, z)` curvilinear Jacobians and `s_theta = r_tilde / r`
//! for Cylindrical and Spherical PMLs (including shells touching `r = 0`).

use crate::piezo_mat::PiezoCellMat;
use crate::pml::ResolvedPmlDomains;
use femcore::fem::*;
use femcore::fem_mixed::{lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap};
use femcore::linalg::csr::{c, CCoo, CCsr, C};
use femcore::material::{M3, M6};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::pml::{cell_stretches, radial_coordinate};
use femcore::props::{Pml, PmlDir};
use nyx_physics::Discretisation;
use std::collections::BTreeMap;

const AXISYM_VOIGT_PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)];

#[inline]
fn rotation_about_axis(axis: usize, theta: f64) -> M3 {
    let (sn, cs) = theta.sin_cos();
    let mut r = [[0.0; 3]; 3];
    let (a1, a2) = ((axis + 1) % 3, (axis + 2) % 3);
    r[axis][axis] = 1.0;
    r[a1][a1] = cs;
    r[a1][a2] = -sn;
    r[a2][a1] = sn;
    r[a2][a2] = cs;
    r
}

fn rel_frob_diff(a: &[f64], b: &[f64]) -> f64 {
    let norm: f64 = a.iter().map(|v| v * v).sum::<f64>().sqrt();
    if norm <= 0.0 {
        return 0.0;
    }
    let diff: f64 = a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>().sqrt();
    diff / norm
}

/// Rank-2 tensor `3x3` averaged over rotations about `axis` (`0, 1, or 2`).
pub fn average_tensor_about_axis(t3: &M3, axis: usize, samples: usize) -> M3 {
    let mut avg = [[0.0; 3]; 3];
    let inv_s = 1.0 / (samples as f64);
    for sidx in 0..samples {
        let r = rotation_about_axis(axis, 2.0 * std::f64::consts::PI * sidx as f64 / samples as f64);
        for i in 0..3 {
            for j in 0..3 {
                let mut sum = 0.0;
                for a in 0..3 {
                    for b in 0..3 {
                        sum += r[i][a] * r[j][b] * t3[a][b];
                    }
                }
                avg[i][j] += sum * inv_s;
            }
        }
    }
    avg
}

/// Piezoelectric stress-charge matrix `e_{iJ}` (`3x6` in cross-section `(r, z, theta)` axes and
/// Voigt order `(rr, zz, tt, rz, zt, rt)`) averaged over rotations about `axis` (`0, 1, or 2`).
pub fn average_piezo_about_axis(e: &[[f64; 6]; 3], axis: usize, samples: usize) -> [[f64; 6]; 3] {
    let mut t = [[[0.0; 3]; 3]; 3];
    for p in 0..3 {
        for (j, &(a, b)) in AXISYM_VOIGT_PAIRS.iter().enumerate() {
            t[p][a][b] = e[p][j];
            t[p][b][a] = e[p][j];
        }
    }
    let mut avg = [[[0.0; 3]; 3]; 3];
    let inv_s = 1.0 / (samples as f64);
    for sidx in 0..samples {
        let r = rotation_about_axis(axis, 2.0 * std::f64::consts::PI * sidx as f64 / samples as f64);
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let mut sum = 0.0;
                    for a in 0..3 {
                        for b in 0..3 {
                            for cc in 0..3 {
                                sum += r[i][a] * r[j][b] * r[k][cc] * t[a][b][cc];
                            }
                        }
                    }
                    avg[i][j][k] += sum * inv_s;
                }
            }
        }
    }
    let mut out = [[0.0; 6]; 3];
    for i in 0..3 {
        for (j, &(a, b)) in AXISYM_VOIGT_PAIRS.iter().enumerate() {
            out[i][j] = avg[i][a][b];
        }
    }
    out
}

/// Azimuthally averages `(c6, e, eps_re, eps_im, eta)` around symmetry axis `1` (`z`) and
/// checks rotational invariance per domain (warning if relative deviation `> 1e-3`, error if `> 5%`).
pub(crate) fn average_axisym_piezo_mats(mats: &mut [PiezoCellMat], cell_labels: &[i32]) -> Result<Vec<String>, String> {
    let mut warnings = Vec::new();
    let mut cached: BTreeMap<i32, PiezoCellMat> = BTreeMap::new();
    for (ci, mat) in mats.iter_mut().enumerate() {
        let dom = cell_labels[ci];
        if let Some(&avg_mat) = cached.get(&dom) {
            *mat = avg_mat;
            continue;
        }
        let c6_avg = average_about_axis(&mat.c6, 1, 16);
        let e_avg = average_piezo_about_axis(&mat.e, 1, 16);
        let eps_re_avg = average_tensor_about_axis(&mat.eps_re, 1, 16);
        let eps_im_avg = average_tensor_about_axis(&mat.eps_im, 1, 16);
        let eta_avg = average_about_axis(&mat.eta, 1, 16);

        let flatten6 = |m: &M6| -> Vec<f64> { m.iter().flat_map(|r| r.iter().copied()).collect() };
        let flatten36 = |m: &[[f64; 6]; 3]| -> Vec<f64> { m.iter().flat_map(|r| r.iter().copied()).collect() };
        let flatten3 = |m: &M3| -> Vec<f64> { m.iter().flat_map(|r| r.iter().copied()).collect() };

        let rel_c = if mat.mech_active { rel_frob_diff(&flatten6(&mat.c6), &flatten6(&c6_avg)) } else { 0.0 };
        let rel_e = if mat.mech_active && mat.elec_active {
            rel_frob_diff(&flatten36(&mat.e), &flatten36(&e_avg))
        } else {
            0.0
        };
        let rel_eps = if mat.elec_active { rel_frob_diff(&flatten3(&mat.eps_re), &flatten3(&eps_re_avg)) } else { 0.0 };
        let max_rel = rel_c.max(rel_e).max(rel_eps);
        if max_rel > 5e-2 {
            return Err(format!(
                "axisymmetric domain {dom}: material tensor (c6 rel={rel_c:.2e}, piezo e rel={rel_e:.2e}, eps rel={rel_eps:.2e}) exceeds 5% rotational invariance threshold ({:.1}%); axisymmetric piezoelectricity requires transversely isotropic symmetry (e.g. 6mm / inf m with c-axis along z)",
                max_rel * 100.0
            ));
        }
        if max_rel > 1e-3 {
            warnings.push(format!(
                "axisymmetric domain {dom}: slightly non-axisymmetric tensor azimuthally averaged (max rel dev {:.2e})",
                max_rel
            ));
        }

        let mut avg_mat = *mat;
        avg_mat.c6 = c6_avg;
        avg_mat.e = e_avg;
        avg_mat.eps_re = eps_re_avg;
        avg_mat.eps_im = eps_im_avg;
        avg_mat.eta = eta_avg;
        cached.insert(dom, avg_mat);
        *mat = avg_mat;
    }
    Ok(warnings)
}

/// The stiffness (solver Voigt order xx, yy, zz, xy, yz, xz in the frame of the cross-section)
/// averaged over rotations of the crystal about the axis `axis` (0, 1 or 2): what a ring sees when the
/// crystal axes stay fixed while the local frame turns around the ring.
pub fn average_about_axis(c6: &M6, axis: usize, samples: usize) -> M6 {
    let mut t = [[[[0.0; 3]; 3]; 3]; 3];
    for (i, &(a, b)) in AXISYM_VOIGT_PAIRS.iter().enumerate() {
        for (j, &(cc, d)) in AXISYM_VOIGT_PAIRS.iter().enumerate() {
            for (p, q) in [(a, b), (b, a)] {
                for (s, u) in [(cc, d), (d, cc)] {
                    t[p][q][s][u] = c6[i][j];
                }
            }
        }
    }
    let mut avg = [[[[0.0; 3]; 3]; 3]; 3];
    for sidx in 0..samples {
        let r = rotation_about_axis(axis, 2.0 * std::f64::consts::PI * sidx as f64 / samples as f64);
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let mut s = 0.0;
                        for a in 0..3 {
                            for b in 0..3 {
                                for cc in 0..3 {
                                    for d in 0..3 {
                                        s += r[i][a] * r[j][b] * r[k][cc] * r[l][d] * t[a][b][cc][d];
                                    }
                                }
                            }
                        }
                        avg[i][j][k][l] += s / samples as f64;
                    }
                }
            }
        }
    }
    let mut out = [[0.0; 6]; 6];
    for (i, &(a, b)) in AXISYM_VOIGT_PAIRS.iter().enumerate() {
        for (j, &(cc, d)) in AXISYM_VOIGT_PAIRS.iter().enumerate() {
            out[i][j] = avg[a][b][cc][d];
        }
    }
    out
}

/// Per-cell stretch `[s_r, s_z, s_theta]` of the absorbing layers of an axisymmetric model (mesh x = r, mesh y = z).
/// Retained for legacy per-cell callers (`tests/axisym_pml.rs`).
pub fn cylindrical_stretches(mesh: &Discretisation, pml: &std::collections::BTreeMap<i32, Pml>) -> Vec<[C; 3]> {
    let mut out = cell_stretches(mesh, pml);
    let mut boxes: std::collections::BTreeMap<i32, (f64, f64)> = Default::default();
    for ci in 0..mesh.n_cells() {
        let l = mesh.cell_labels[ci];
        if pml.get(&l).is_some_and(|p| p.x != PmlDir::Off) {
            let e = boxes.entry(l).or_insert((f64::INFINITY, f64::NEG_INFINITY));
            for &v in mesh.cell(ci) {
                let r = mesh.point(v as usize)[0];
                e.0 = e.0.min(r);
                e.1 = e.1.max(r);
            }
        }
    }
    for (ci, s) in out.iter_mut().enumerate() {
        let l = mesh.cell_labels[ci];
        let (Some(p), Some(&(lo, hi))) = (pml.get(&l), boxes.get(&l)) else { continue };
        let r = (0..3).map(|k| mesh.point(mesh.cell(ci)[k] as usize)[0]).sum::<f64>() / 3.0;
        s[2] = radial_coordinate(p, r, lo, hi) / r;
    }
    out
}

#[allow(clippy::erasing_op)]
fn accumulate_axisym_qpoint(
    nloc: usize,
    dm: &M6,
    m: f64,
    r: f64,
    ist: C,
    w_k: C,
    vals: &[f64],
    gr_gz: &[(C, C)],
    b0: &mut [C],
    b1: &mut [f64],
    b2: &mut [f64],
    db: &mut [C],
    ke: &mut [C],
) {
    let nd = 3 * nloc;
    let beta = c(0.0, -m / r) * ist;
    let beta_h = c(0.0, m / r) * ist;
    let inv_r = ist / r;
    b0[..6 * nd].iter_mut().for_each(|x| *x = c(0.0, 0.0));
    b1[..6 * nd].iter_mut().for_each(|x| *x = 0.0);
    b2[..6 * nd].iter_mut().for_each(|x| *x = 0.0);
    for a in 0..nloc {
        let (gx, gy) = gr_gz[a];
        let nv = vals[a];
        // rows: 0 rr, 1 zz, 2 tt, 3 rz, 4 zt, 5 rt ; components 0 u_r, 1 u_z, 2 u_t
        b0[0 * nd + 0 * nloc + a] = gx;
        b0[nd + nloc + a] = gy;
        b2[2 * nd + 0 * nloc + a] = nv;
        b1[2 * nd + 2 * nloc + a] = nv;
        b0[3 * nd + 0 * nloc + a] = gy;
        b0[3 * nd + nloc + a] = gx;
        b0[4 * nd + 2 * nloc + a] = gy;
        b1[4 * nd + nloc + a] = nv;
        b0[5 * nd + 2 * nloc + a] = gx;
        b2[5 * nd + 2 * nloc + a] = -nv;
        b1[5 * nd + 0 * nloc + a] = nv;
    }
    for s in 0..6 {
        for j in 0..nd {
            let mut acc = c(0.0, 0.0);
            for t in 0..6 {
                acc += (b0[t * nd + j] + beta * b1[t * nd + j] + inv_r * b2[t * nd + j]) * dm[s][t];
            }
            db[s * nd + j] = acc;
        }
    }
    let w_kr = w_k * r;
    for i in 0..nd {
        for j in 0..nd {
            let mut acc = c(0.0, 0.0);
            for s in 0..6 {
                let bh = b0[s * nd + i] + beta_h * b1[s * nd + i] + inv_r * b2[s * nd + i];
                acc += bh * db[s * nd + j];
            }
            ke[i * nd + j] += acc * w_kr;
        }
    }
}

/// Stiffness matrix over `3 * n_dofs(order)` unknowns (component blocks u_r, u_z, u_theta). `stretch` holds `[s_r, s_z, s_theta]` per cell
/// (`cylindrical_stretches`).
#[allow(clippy::erasing_op)]
pub fn assemble_stiffness_axisym(
    mesh: &Discretisation,
    c6: &[M6],
    order: usize,
    m: f64,
    stretch: Option<&[[C; 3]]>,
) -> Result<CCsr, String> {
    crate::problem::check_simplex_straight(mesh)?;
    let re = RefElement::new(2, order, 2 * order + 2);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = 3 * nloc;
    let n1 = mesh.n_dofs(order);
    let n = 3 * n1;
    let tol = axis_tolerance(mesh);
    let mut coo = CCoo::new(n, n);
    let (mut scratch, mut full) = (Vec::new(), Vec::new());
    let mut grad = vec![0.0; nloc * 2];
    let mut gr_gz = vec![(c(0.0, 0.0), c(0.0, 0.0)); nloc];
    let mut b0 = vec![c(0.0, 0.0); 6 * nd];
    let mut b1 = vec![0.0; 6 * nd];
    let mut b2 = vec![0.0; 6 * nd];
    let mut db = vec![c(0.0, 0.0); 6 * nd];
    let mut ke = vec![c(0.0, 0.0); nd * nd];
    for ci in 0..mesh.n_cells() {
        ke.iter_mut().for_each(|x| *x = c(0.0, 0.0));
        let dm = &c6[ci];
        let (sx, sy, st) = stretch.map_or((c(1.0, 0.0), c(1.0, 0.0), c(1.0, 0.0)), |s| (s[ci][0], s[ci][1], s[ci][2]));
        let ist = c(1.0, 0.0) / st;
        let det = sx * sy * st;
        let v = mesh.cell(ci);
        let xs = [mesh.point(v[0] as usize)[0], mesh.point(v[1] as usize)[0], mesh.point(v[2] as usize)[0]];
        if xs.iter().any(|&x| x < -tol) {
            return Err(format!("the mesh of an axisymmetric problem must lie in r >= 0 (cell {ci} crosses the axis)"));
        }
        for q in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, q, &mut grad);
            let lam = barycentric(&re, q, order);
            let r = lam[0] * xs[0] + lam[1] * xs[1] + lam[2] * xs[2];
            if r <= 0.0 {
                return Err(format!(
                    "cell {ci} of an axisymmetric problem has no extent in r (all vertices on the axis)"
                ));
            }
            for a in 0..nloc {
                gr_gz[a] = (c(grad[a * 2], 0.0) / sx, c(grad[a * 2 + 1], 0.0) / sy);
            }
            accumulate_axisym_qpoint(
                nloc,
                dm,
                m,
                r,
                ist,
                c(re.w[q], 0.0),
                &re.n[q],
                &gr_gz,
                &mut b0,
                &mut b1,
                &mut b2,
                &mut db,
                &mut ke,
            );
        }
        let vol = c(geo.vol[ci], 0.0) * det;
        ke.iter_mut().for_each(|x| *x *= vol);
        mesh.cell_dofs(ci, order, &mut scratch);
        full.clear();
        for k in 0..3 {
            full.extend(scratch.iter().map(|&d| d + k * n1));
        }
        coo.push_block(&full, &full, &ke);
    }
    Ok(coo.to_csr())
}

/// Damped 2D axisymmetric assembly returning `(K^*, M, Option<C_visc>)` on [`Discretisation`] (`SimplexMesh`).
pub(crate) fn assemble_axisym_damped_simplex(
    mesh: &Discretisation,
    c6: &[M6],
    eta_s: &[f64],
    eta6: &[M6],
    rho: &[f64],
    order: usize,
    m: f64,
    resolved: Option<&ResolvedPmlDomains>,
    inactive: &[i32],
) -> Result<(CCsr, CCsr, Option<CCsr>), String> {
    crate::problem::check_simplex_straight(mesh)?;
    let has_pml = resolved.is_some();
    let has_eta = crate::solid::has_any_viscosity(eta6);
    let re = RefElement::new(2, order, if has_pml { 2 * order + 4 } else { 2 * order + 2 });
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = 3 * nloc;
    let n1 = mesh.n_dofs(order);
    let n = 3 * n1;
    let tol = axis_tolerance(mesh);
    let mut kc = CCoo::new(n, n);
    let mut mc = CCoo::new(n, n);
    let mut cc = if has_eta { Some(CCoo::new(n, n)) } else { None };
    let (mut scratch, mut full) = (Vec::new(), Vec::new());
    let mut grad = vec![0.0; nloc * 2];
    let mut gr_gz = vec![(c(0.0, 0.0), c(0.0, 0.0)); nloc];
    let mut b0 = vec![c(0.0, 0.0); 6 * nd];
    let mut b1 = vec![0.0; 6 * nd];
    let mut b2 = vec![0.0; 6 * nd];
    let mut db = vec![c(0.0, 0.0); 6 * nd];
    let mut ke = vec![c(0.0, 0.0); nd * nd];
    let mut ce = vec![c(0.0, 0.0); if has_eta { nd * nd } else { 0 }];
    let mut me = vec![c(0.0, 0.0); nloc * nloc];
    let mut mblock = vec![c(0.0, 0.0); 9 * nloc * nloc];

    for ci in 0..mesh.n_cells() {
        let dom = mesh.cell_labels[ci];
        if inactive.contains(&dom) {
            continue;
        }
        let v = mesh.cell(ci);
        let p0 = mesh.point(v[0] as usize);
        let p1 = mesh.point(v[1] as usize);
        let p2 = mesh.point(v[2] as usize);
        let xs = [p0[0], p1[0], p2[0]];
        let zs = [p0[1], p1[1], p2[1]];
        if xs.iter().any(|&x| x < -tol) {
            return Err(format!("the mesh of an axisymmetric problem must lie in r >= 0 (cell {ci} crosses the axis)"));
        }

        ke.iter_mut().for_each(|x| *x = c(0.0, 0.0));
        let dm = &c6[ci];
        let eta_cell = eta_s.get(ci).copied().unwrap_or(0.0);
        let visc_m = eta6.get(ci);
        let cell_has_eta = visc_m.is_some_and(|m| m.iter().flatten().any(|&v| v != 0.0));
        if cell_has_eta {
            ce.iter_mut().for_each(|x| *x = c(0.0, 0.0));
        }
        me.iter_mut().for_each(|x| *x = c(0.0, 0.0));
        let vol = geo.vol[ci];

        for q in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, q, &mut grad);
            let lam = barycentric(&re, q, order);
            let r = lam[0] * xs[0] + lam[1] * xs[1] + lam[2] * xs[2];
            let z = lam[0] * zs[0] + lam[1] * zs[1] + lam[2] * zs[2];
            if r <= 0.0 {
                return Err(format!(
                    "cell {ci} of an axisymmetric problem has no extent in r (all vertices on the axis)"
                ));
            }
            let (jac, loss) = match resolved {
                Some(res) => res.eval_jacobian(dom, [r, 0.0, z], 2, true),
                None => (femcore::pml::PmlJacobian::identity(), c(1.0, 0.0)),
            };
            let ist = c(1.0, 0.0) / jac.s_theta;
            for a in 0..nloc {
                let (dr, dz) = (grad[a * 2], grad[a * 2 + 1]);
                let gr = jac.j_inv[0][0] * dr + jac.j_inv[1][0] * dz;
                let gz = jac.j_inv[0][1] * dr + jac.j_inv[1][1] * dz;
                gr_gz[a] = (gr, gz);
            }
            let w_eta = jac.det * (re.w[q] * vol);
            let w_k = w_eta * loss * c(1.0, eta_cell);
            accumulate_axisym_qpoint(
                nloc, dm, m, r, ist, w_k, &re.n[q], &gr_gz, &mut b0, &mut b1, &mut b2, &mut db, &mut ke,
            );
            if cell_has_eta {
                if let Some(em) = visc_m {
                    accumulate_axisym_qpoint(
                        nloc, em, m, r, ist, w_eta, &re.n[q], &gr_gz, &mut b0, &mut b1, &mut b2, &mut db, &mut ce,
                    );
                }
            }
            let w_mr = jac.det * (re.w[q] * vol * rho[ci] * r);
            let nv = &re.n[q];
            for a in 0..nloc {
                let wa = w_mr * nv[a];
                for bb in 0..nloc {
                    me[a * nloc + bb] += wa * nv[bb];
                }
            }
        }

        mesh.cell_dofs(ci, order, &mut scratch);
        full.clear();
        for k in 0..3 {
            full.extend(scratch.iter().map(|&d| d + k * n1));
        }
        kc.push_block(&full, &full, &ke);
        if cell_has_eta {
            if let Some(ref mut ccoo) = cc {
                ccoo.push_block(&full, &full, &ce);
            }
        }

        mblock.iter_mut().for_each(|x| *x = c(0.0, 0.0));
        for k in 0..3 {
            for a in 0..nloc {
                for bb in 0..nloc {
                    mblock[(k * nloc + a) * nd + k * nloc + bb] = me[a * nloc + bb];
                }
            }
        }
        mc.push_block(&full, &full, &mblock[..nd * nd]);
    }
    Ok((kc.to_csr(), mc.to_csr(), cc.map(|x| x.to_csr())))
}

/// Damped mixed-cell 2D axisymmetric assembly returning `(K^*, M, Option<C_visc>)`.
pub(crate) fn assemble_axisym_damped_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    c6: &[M6],
    eta_s: &[f64],
    eta6: &[M6],
    rho: &[f64],
    m: f64,
    resolved: Option<&ResolvedPmlDomains>,
    inactive: &[i32],
) -> Result<(CCsr, CCsr, Option<CCsr>), String> {
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let n = 3 * n1;
    let tol = axis_tolerance_mixed(mixed);
    let has_eta = crate::solid::has_any_viscosity(eta6);
    let mut kc = CCoo::new(n, n);
    let mut mc = CCoo::new(n, n);
    let mut cc = if has_eta { Some(CCoo::new(n, n)) } else { None };

    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut gr_gz = Vec::new();
    let mut b0 = Vec::new();
    let mut b1 = Vec::new();
    let mut b2 = Vec::new();
    let mut db = Vec::new();
    let mut ke = Vec::new();
    let mut ce = Vec::new();
    let mut me = Vec::new();
    let mut full = Vec::new();

    for ci in 0..mixed.n_cells() {
        let dom = mixed.cell_labels[ci];
        if inactive.contains(&dom) {
            continue;
        }
        for &v in mixed.cell(ci) {
            if mixed.point(v as usize)[0] < -tol {
                return Err(format!(
                    "the mesh of an axisymmetric problem must lie in r >= 0 (cell {ci} crosses the axis)"
                ));
            }
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let in_pml = resolved.is_some_and(|r| r.contains(dom));
        let deg = if in_pml || iso.curved { 2 * order + 4 } else { 2 * order + 2 };
        let rule = quad_rule_mixed(ct, deg);
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        let nd = 3 * nloc;
        let dm = &c6[ci];
        let eta_cell = eta_s.get(ci).copied().unwrap_or(0.0);
        let visc_m = eta6.get(ci);
        let cell_has_eta = visc_m.is_some_and(|m| m.iter().flatten().any(|&v| v != 0.0));

        gr_gz.resize(nloc, (c(0.0, 0.0), c(0.0, 0.0)));
        b0.resize(6 * nd, c(0.0, 0.0));
        b1.resize(6 * nd, 0.0);
        b2.resize(6 * nd, 0.0);
        db.resize(6 * nd, c(0.0, 0.0));
        ke.clear();
        ke.resize(nd * nd, c(0.0, 0.0));
        if cell_has_eta {
            ce.clear();
            ce.resize(nd * nd, c(0.0, 0.0));
        }
        me.clear();
        me.resize(nloc * nloc, c(0.0, 0.0));

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            let r = jg.x[0];
            let z = jg.x[1];
            if r <= 0.0 {
                return Err(format!(
                    "cell {ci} of an axisymmetric problem has non-positive radius r = {r:.3e} at a quadrature point"
                ));
            }
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let (jac, loss) = match resolved {
                Some(res) => res.eval_jacobian(dom, [r, 0.0, z], 2, true),
                None => (femcore::pml::PmlJacobian::identity(), c(1.0, 0.0)),
            };
            let ist = c(1.0, 0.0) / jac.s_theta;
            for a in 0..nloc {
                let gp = jg.map_grad(dxi[a]);
                let gr = jac.j_inv[0][0] * gp[0] + jac.j_inv[1][0] * gp[1];
                let gz = jac.j_inv[0][1] * gp[0] + jac.j_inv[1][1] * gp[1];
                gr_gz[a] = (gr, gz);
            }
            let w_da = wq * jg.det.abs();
            let w_eta = jac.det * w_da;
            let w_k = w_eta * loss * c(1.0, eta_cell);
            accumulate_axisym_qpoint(
                nloc, dm, m, r, ist, w_k, &vals, &gr_gz, &mut b0, &mut b1, &mut b2, &mut db, &mut ke,
            );
            if cell_has_eta {
                if let Some(em) = visc_m {
                    accumulate_axisym_qpoint(
                        nloc, em, m, r, ist, w_eta, &vals, &gr_gz, &mut b0, &mut b1, &mut b2, &mut db, &mut ce,
                    );
                }
            }
            let w_mr = jac.det * (w_da * rho[ci] * r);
            for a in 0..nloc {
                let wa = w_mr * vals[a];
                for bb in 0..nloc {
                    me[a * nloc + bb] += wa * vals[bb];
                }
            }
        }

        full.clear();
        for k in 0..3 {
            full.extend(cdofs.iter().map(|&gd| gd + k * n1));
        }
        kc.push_block(&full, &full, &ke);
        if cell_has_eta {
            if let Some(ref mut ccoo) = cc {
                ccoo.push_block(&full, &full, &ce);
            }
        }
        for k in 0..3 {
            let comp_dofs: Vec<usize> = cdofs.iter().map(|&gd| gd + k * n1).collect();
            mc.push_block(&comp_dofs, &comp_dofs, &me);
        }
    }
    Ok((kc.to_csr(), mc.to_csr(), cc.map(|x| x.to_csr())))
}

pub(crate) fn assemble_mass_axisym_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    rho: &[f64],
) -> CCsr {
    let space = dof_map.space;
    let deg_base = 2 * space.order() + 2;
    let n1 = dof_map.n_dofs;
    let n = 3 * n1;
    let mut mc = CCoo::new(n, n);
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut me = Vec::new();

    for ci in 0..mixed.n_cells() {
        if rho[ci] == 0.0 {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(ct, if iso.curved { deg_base.max(6) } else { deg_base });
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        me.clear();
        me.resize(nloc * nloc, c(0.0, 0.0));
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let w_mr = wq * jg.det.abs() * rho[ci] * jg.x[0].max(0.0);
            for a in 0..nloc {
                let wa = w_mr * vals[a];
                for bb in 0..nloc {
                    me[a * nloc + bb] += c(wa * vals[bb], 0.0);
                }
            }
        }
        for k in 0..3 {
            let comp_dofs: Vec<usize> = cdofs.iter().map(|&gd| gd + k * n1).collect();
            mc.push_block(&comp_dofs, &comp_dofs, &me);
        }
    }
    mc.to_csr()
}

pub(crate) fn mode_energy_axisym_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    rho: &[f64],
    class: &[usize],
    n_classes: usize,
    modes: &[Vec<C>],
) -> Vec<Vec<[f64; 3]>> {
    let space = dof_map.space;
    let deg_base = 2 * space.order() + 2;
    let n1 = dof_map.n_dofs;
    let mut out = vec![vec![[0.0f64; 3]; n_classes]; modes.len()];
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut me = Vec::new();

    for ci in 0..mixed.n_cells() {
        let cl = class[ci];
        if cl == usize::MAX || rho[ci] == 0.0 {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let rule = quad_rule_mixed(ct, if iso.curved { deg_base.max(6) } else { deg_base });
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        me.clear();
        me.resize(nloc * nloc, 0.0);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let w_mr = wq * jg.det.abs() * rho[ci] * jg.x[0].max(0.0);
            for a in 0..nloc {
                let wa = w_mr * vals[a];
                for bb in 0..nloc {
                    me[a * nloc + bb] += wa * vals[bb];
                }
            }
        }
        for (j, u) in modes.iter().enumerate() {
            for k in 0..3 {
                let mut acc = 0.0;
                for a in 0..nloc {
                    let ua = u[k * n1 + cdofs[a]];
                    for bb in 0..nloc {
                        acc += me[a * nloc + bb] * (ua.conj() * u[k * n1 + cdofs[bb]]).re;
                    }
                }
                out[j][cl][k] += acc;
            }
        }
    }
    out
}

/// Barycentric coordinates of quadrature point `q` of the reference element rule.
fn barycentric(re: &RefElement, q: usize, order: usize) -> [f64; 3] {
    if order == 1 {
        return [re.n[q][0], re.n[q][1], re.n[q][2]];
    }
    let nv = &re.n[q];
    [nv[0] + (nv[3] + nv[4]) / 2.0, nv[1] + (nv[3] + nv[5]) / 2.0, nv[2] + (nv[4] + nv[5]) / 2.0]
}

/// Mass matrix `rho r` over `3 * n_dofs` unknowns, with the PML stretch determinant `s_r s_z s_theta` as a complex weight.
pub fn assemble_mass_axisym(mesh: &Discretisation, rho: &[f64], order: usize, stretch: Option<&[[C; 3]]>) -> CCsr {
    let re = RefElement::new(2, order, 2 * order + 1);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let n1 = mesh.n_dofs(order);
    let n = 3 * n1;
    let mut coo = CCoo::new(n, n);
    let (mut scratch, mut full) = (Vec::new(), Vec::new());
    let mut me = vec![c(0.0, 0.0); nloc * nloc];
    let mut block = vec![c(0.0, 0.0); 9 * nloc * nloc];
    for ci in 0..mesh.n_cells() {
        me.iter_mut().for_each(|x| *x = c(0.0, 0.0));
        let v = mesh.cell(ci);
        let xs = [mesh.point(v[0] as usize)[0], mesh.point(v[1] as usize)[0], mesh.point(v[2] as usize)[0]];
        for q in 0..re.w.len() {
            let lam = barycentric(&re, q, order);
            let r = lam[0] * xs[0] + lam[1] * xs[1] + lam[2] * xs[2];
            for a in 0..nloc {
                for b in 0..nloc {
                    me[a * nloc + b] += c(re.w[q] * re.n[q][a] * re.n[q][b] * r, 0.0);
                }
            }
        }
        let det = stretch.map_or(c(1.0, 0.0), |s| s[ci][0] * s[ci][1] * s[ci][2]);
        let sc = det * (rho[ci] * geo.vol[ci]);
        block.iter_mut().for_each(|x| *x = c(0.0, 0.0));
        let nd = 3 * nloc;
        for k in 0..3 {
            for a in 0..nloc {
                for b in 0..nloc {
                    block[(k * nloc + a) * nd + k * nloc + b] = me[a * nloc + b] * sc;
                }
            }
        }
        mesh.cell_dofs(ci, order, &mut scratch);
        full.clear();
        for k in 0..3 {
            full.extend(scratch.iter().map(|&d| d + k * n1));
        }
        coo.push_block(&full, &full, &block[..nd * nd]);
    }
    coo.to_csr()
}

/// The kinetic-energy weight `int rho |u_k|^2 r dr dz` of every mode, split over the three displacement components (radial, axial,
/// azimuthal) and over classes of cells.
pub fn mode_energy_axisym(
    mesh: &Discretisation,
    rho: &[f64],
    order: usize,
    class: &[usize],
    n_classes: usize,
    modes: &[Vec<C>],
) -> Vec<Vec<[f64; 3]>> {
    let re = RefElement::new(2, order, 2 * order + 1);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let n1 = mesh.n_dofs(order);
    let mut out = vec![vec![[0.0f64; 3]; n_classes]; modes.len()];
    let mut dofs = Vec::new();
    let mut me = vec![0.0f64; nloc * nloc];
    for ci in 0..mesh.n_cells() {
        let cl = class[ci];
        if cl == usize::MAX || rho[ci] == 0.0 {
            continue;
        }
        me.iter_mut().for_each(|x| *x = 0.0);
        let v = mesh.cell(ci);
        let xs = [mesh.point(v[0] as usize)[0], mesh.point(v[1] as usize)[0], mesh.point(v[2] as usize)[0]];
        for q in 0..re.w.len() {
            let lam = barycentric(&re, q, order);
            let r = lam[0] * xs[0] + lam[1] * xs[1] + lam[2] * xs[2];
            for a in 0..nloc {
                for b in 0..nloc {
                    me[a * nloc + b] += re.w[q] * re.n[q][a] * re.n[q][b] * r;
                }
            }
        }
        let sc = rho[ci] * geo.vol[ci];
        mesh.cell_dofs(ci, order, &mut dofs);
        for (j, u) in modes.iter().enumerate() {
            for k in 0..3 {
                let mut acc = 0.0;
                for a in 0..nloc {
                    let ua = u[k * n1 + dofs[a]];
                    for b in 0..nloc {
                        acc += me[a * nloc + b] * (ua.conj() * u[k * n1 + dofs[b]]).re;
                    }
                }
                out[j][cl][k] += acc * sc;
            }
        }
    }
    out
}

/// Distance from the axis below which a point counts as on it: 1e-9 of the extent of the mesh.
pub fn axis_tolerance(mesh: &Discretisation) -> f64 {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..mesh.n_points() {
        let p = mesh.point(i);
        lo = lo.min(p[0].min(p[1]));
        hi = hi.max(p[0].max(p[1]));
    }
    1e-9 * (hi - lo).max(f64::MIN_POSITIVE)
}

pub(crate) fn axis_tolerance_mixed(mixed: &MixedDiscretisation) -> f64 {
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    for i in 0..mixed.n_points() {
        let p = mixed.point(i);
        lo = lo.min(p[0].min(p[1]));
        hi = hi.max(p[0].max(p[1]));
    }
    1e-9 * (hi - lo).max(f64::MIN_POSITIVE)
}

fn axis_mech_blocks(m: f64, has_axis: bool) -> Result<(u64, &'static [usize]), String> {
    if !has_axis {
        return Ok((0, &[]));
    }
    if (m - m.round()).abs() > 1e-9 {
        return Err(format!("the mesh touches the axis, so the azimuthal order must be an integer (got {m})"));
    }
    let m_abs = m.round().abs() as u64;
    let blocks: &'static [usize] = match m_abs {
        0 => &[0, 2],
        1 => &[1],
        _ => &[0, 1, 2],
    };
    Ok((m_abs, blocks))
}

fn fill_axisym_b_blocks(nloc: usize, vals: &[f64], gr_gz: &[(C, C)], b0: &mut [C], b1: &mut [f64], b2: &mut [f64]) {
    let nd = 3 * nloc;
    b0[..6 * nd].iter_mut().for_each(|x| *x = c(0.0, 0.0));
    b1[..6 * nd].iter_mut().for_each(|x| *x = 0.0);
    b2[..6 * nd].iter_mut().for_each(|x| *x = 0.0);
    for a in 0..nloc {
        let (gx, gy) = gr_gz[a];
        let nv = vals[a];
        // rows: 0 rr, 1 zz, 2 tt, 3 rz, 4 zt, 5 rt ; components 0 u_r, 1 u_z, 2 u_t
        b0[a] = gx;
        b0[nd + nloc + a] = gy;
        b2[2 * nd + a] = nv;
        b1[2 * nd + 2 * nloc + a] = nv;
        b0[3 * nd + a] = gy;
        b0[3 * nd + nloc + a] = gx;
        b0[4 * nd + 2 * nloc + a] = gy;
        b1[4 * nd + nloc + a] = nv;
        b0[5 * nd + 2 * nloc + a] = gx;
        b2[5 * nd + 2 * nloc + a] = -nv;
        b1[5 * nd + a] = nv;
    }
}

fn accum_axisym_mech_tensor(
    nd: usize,
    dm: &M6,
    beta: C,
    beta_h: C,
    inv_r: C,
    w_kr: C,
    b0: &[C],
    b1: &[f64],
    b2: &[f64],
    db: &mut [C],
    out: &mut [C],
) {
    for s in 0..6 {
        for j in 0..nd {
            let mut acc = c(0.0, 0.0);
            for t in 0..6 {
                acc += (b0[t * nd + j] + beta * b1[t * nd + j] + inv_r * b2[t * nd + j]) * dm[s][t];
            }
            db[s * nd + j] = acc;
        }
    }
    for i in 0..nd {
        for j in 0..nd {
            let mut acc = c(0.0, 0.0);
            for s in 0..6 {
                let bh = b0[s * nd + i] + beta_h * b1[s * nd + i] + inv_r * b2[s * nd + i];
                acc += bh * db[s * nd + j];
            }
            out[i * nd + j] += acc * w_kr;
        }
    }
}

#[allow(clippy::too_many_arguments, clippy::needless_range_loop)]
fn accumulate_axisym_piezo_qpoint(
    nloc: usize,
    mat: &PiezoCellMat,
    m: f64,
    r: f64,
    ist: C,
    w_k_no_r: C,
    w_coup_no_r: C,
    vals: &[f64],
    gr_gz: &[(C, C)],
    b0: &mut [C],
    b1: &mut [f64],
    b2: &mut [f64],
    db: &mut [C],
    ke_uu: &mut [C],
    ce_uu: Option<&mut [C]>,
    ke_up: &mut [C],
    ke_pu: &mut [C],
    ke_pp: &mut [C],
) {
    let nd = 3 * nloc;
    let beta = c(0.0, -m / r) * ist;
    let beta_h = c(0.0, m / r) * ist;
    let inv_r = ist / r;
    let w_kr = w_k_no_r * r;
    let w_cr = w_coup_no_r * r;

    if mat.mech_active {
        fill_axisym_b_blocks(nloc, vals, gr_gz, b0, b1, b2);
        accum_axisym_mech_tensor(nd, &mat.c6, beta, beta_h, inv_r, w_kr * c(1.0, mat.eta_s_eff), b0, b1, b2, db, ke_uu);
        if let Some(ce) = ce_uu {
            if mat.eta.iter().flatten().any(|&v| v != 0.0) {
                accum_axisym_mech_tensor(nd, &mat.eta, beta, beta_h, inv_r, w_cr, b0, b1, b2, db, ce);
            }
        }
    }

    if mat.elec_active {
        let mut bphi_t = Vec::with_capacity(nloc);
        let mut bphi_h = Vec::with_capacity(nloc);
        for a in 0..nloc {
            let (gr, gz) = gr_gz[a];
            let nv = vals[a];
            bphi_t.push([gr, gz, beta * nv]);
            bphi_h.push([gr, gz, beta_h * nv]);
        }
        if mat.mech_active && mat.e.iter().flatten().any(|&v| v != 0.0) {
            for i in 0..nd {
                let mut be_h = [c(0.0, 0.0); 3];
                for s in 0..6 {
                    let b_si = b0[s * nd + i] + beta_h * b1[s * nd + i] + inv_r * b2[s * nd + i];
                    for p in 0..3 {
                        be_h[p] += b_si * mat.e[p][s];
                    }
                }
                for a in 0..nloc {
                    let mut acc = c(0.0, 0.0);
                    for p in 0..3 {
                        acc += be_h[p] * bphi_t[a][p];
                    }
                    ke_up[i * nloc + a] += acc * w_cr;
                }
            }
            for j in 0..nd {
                let mut e_b = [c(0.0, 0.0); 3];
                for s in 0..6 {
                    let b_sj = b0[s * nd + j] + beta * b1[s * nd + j] + inv_r * b2[s * nd + j];
                    for p in 0..3 {
                        e_b[p] += mat.e[p][s] * b_sj;
                    }
                }
                for a in 0..nloc {
                    let mut acc = c(0.0, 0.0);
                    for p in 0..3 {
                        acc += bphi_h[a][p] * e_b[p];
                    }
                    ke_pu[a * nd + j] += acc * w_cr;
                }
            }
        }
        let mut eps_c = [[c(0.0, 0.0); 3]; 3];
        for p in 0..3 {
            for q in 0..3 {
                eps_c[p][q] = c(mat.eps_re[p][q], -mat.eps_im[p][q]);
            }
        }
        for b in 0..nloc {
            let mut eb = [c(0.0, 0.0); 3];
            for p in 0..3 {
                for q in 0..3 {
                    eb[p] += eps_c[p][q] * bphi_t[b][q];
                }
            }
            for a in 0..nloc {
                let mut acc = c(0.0, 0.0);
                for p in 0..3 {
                    acc += bphi_h[a][p] * eb[p];
                }
                ke_pp[a * nloc + b] += acc * w_cr;
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn push_axisym_piezo_cell(
    kc: &mut CCoo,
    mc: &mut CCoo,
    cc: &mut Option<CCoo>,
    n1: usize,
    cell_dofs: &[usize],
    mat: &PiezoCellMat,
    has_eta: bool,
    ke_uu: &[C],
    me: &[C],
    ce_uu: &[C],
    ke_up: &[C],
    ke_pu: &[C],
    ke_pp: &mut [C],
    u_dofs: &mut Vec<usize>,
    p_dofs: &mut Vec<usize>,
) {
    u_dofs.clear();
    for k in 0..3 {
        u_dofs.extend(cell_dofs.iter().map(|&d| d + k * n1));
    }
    p_dofs.clear();
    p_dofs.extend(cell_dofs.iter().map(|&d| d + 3 * n1));
    let nloc = cell_dofs.len();

    if mat.mech_active {
        kc.push_block(u_dofs, u_dofs, ke_uu);
        for k in 0..3 {
            let comp = &u_dofs[k * nloc..(k + 1) * nloc];
            mc.push_block(comp, comp, me);
        }
        if has_eta && mat.eta.iter().flatten().any(|&v| v != 0.0) {
            if let Some(c_coo) = cc.as_mut() {
                c_coo.push_block(u_dofs, u_dofs, ce_uu);
            }
        }
        if mat.elec_active && mat.e.iter().flatten().any(|&v| v != 0.0) {
            kc.push_block(u_dofs, p_dofs, ke_up);
            kc.push_block(p_dofs, u_dofs, ke_pu);
        }
    }
    if mat.elec_active {
        for x in ke_pp.iter_mut() {
            *x = -*x;
        }
        kc.push_block(p_dofs, p_dofs, ke_pp);
    }
}

/// Assembles 4-block `(u_r, u_z, u_theta, phi)` coupled piezoelectric axisymmetric matrices
/// `(K_full, M_uu, C_eta_opt)` on a 2D half-plane [`Discretisation`] (`SimplexMesh`).
pub(crate) fn assemble_axisym_piezo_simplex(
    mesh: &Discretisation,
    mats: &[PiezoCellMat],
    order: usize,
    m: f64,
    resolved: Option<&ResolvedPmlDomains>,
) -> Result<(CCsr, CCsr, Option<CCsr>), String> {
    crate::problem::check_simplex_straight(mesh)?;
    if mesh.dim != 2 {
        return Err("an axisymmetric model needs a 2D mesh".into());
    }
    let has_pml = resolved.is_some();
    let has_eta = mats.iter().any(|mat| mat.mech_active && mat.eta.iter().flatten().any(|&v| v != 0.0));
    let deg = if has_pml { 2 * order + 4 } else { 2 * order + 2 };
    let re = RefElement::new(2, order, deg);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = 3 * nloc;
    let n1 = mesh.n_dofs(order);
    let tol = axis_tolerance(mesh);
    let mut kc = CCoo::new(4 * n1, 4 * n1);
    let mut mc = CCoo::new(3 * n1, 3 * n1);
    let mut cc = if has_eta { Some(CCoo::new(3 * n1, 3 * n1)) } else { None };

    let (mut scratch, mut u_dofs, mut p_dofs) = (Vec::new(), Vec::new(), Vec::new());
    let mut grad = vec![0.0; nloc * 2];
    let mut gr_gz = vec![(c(0.0, 0.0), c(0.0, 0.0)); nloc];
    let mut b0 = vec![c(0.0, 0.0); 6 * nd];
    let mut b1 = vec![0.0; 6 * nd];
    let mut b2 = vec![0.0; 6 * nd];
    let mut db = vec![c(0.0, 0.0); 6 * nd];
    let mut ke_uu = vec![c(0.0, 0.0); nd * nd];
    let mut ce_uu = vec![c(0.0, 0.0); nd * nd];
    let mut ke_up = vec![c(0.0, 0.0); nd * nloc];
    let mut ke_pu = vec![c(0.0, 0.0); nloc * nd];
    let mut ke_pp = vec![c(0.0, 0.0); nloc * nloc];
    let mut me = vec![c(0.0, 0.0); nloc * nloc];

    for ci in 0..mesh.n_cells() {
        let mat = &mats[ci];
        if !mat.mech_active && !mat.elec_active {
            continue;
        }
        let dom = mesh.cell_labels[ci];
        let v = mesh.cell(ci);
        let p0 = mesh.point(v[0] as usize);
        let p1 = mesh.point(v[1] as usize);
        let p2 = mesh.point(v[2] as usize);
        let xs = [p0[0], p1[0], p2[0]];
        let zs = [p0[1], p1[1], p2[1]];
        if xs.iter().any(|&x| x < -tol) {
            return Err(format!("the mesh of an axisymmetric problem must lie in r >= 0 (cell {ci} crosses the axis)"));
        }

        let vol = geo.vol[ci];
        ke_uu.fill(c(0.0, 0.0));
        if has_eta {
            ce_uu.fill(c(0.0, 0.0));
        }
        ke_up.fill(c(0.0, 0.0));
        ke_pu.fill(c(0.0, 0.0));
        ke_pp.fill(c(0.0, 0.0));
        me.fill(c(0.0, 0.0));

        for qp in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, qp, &mut grad);
            let lam = barycentric(&re, qp, order);
            let r = lam[0] * xs[0] + lam[1] * xs[1] + lam[2] * xs[2];
            let z = lam[0] * zs[0] + lam[1] * zs[1] + lam[2] * zs[2];
            if r <= 0.0 {
                return Err(format!(
                    "cell {ci} of an axisymmetric problem has no extent in r (all vertices on the axis)"
                ));
            }
            let (jac, loss) = match resolved {
                Some(res) => res.eval_jacobian(dom, [r, 0.0, z], 2, true),
                None => (femcore::pml::PmlJacobian::identity(), c(1.0, 0.0)),
            };
            let ist = c(1.0, 0.0) / jac.s_theta;
            for a in 0..nloc {
                let (dr, dz) = (grad[a * 2], grad[a * 2 + 1]);
                gr_gz[a] = (jac.j_inv[0][0] * dr + jac.j_inv[1][0] * dz, jac.j_inv[0][1] * dr + jac.j_inv[1][1] * dz);
            }
            let w_coup_no_r = jac.det * (re.w[qp] * vol);
            let w_k_no_r = w_coup_no_r * loss;
            accumulate_axisym_piezo_qpoint(
                nloc,
                mat,
                m,
                r,
                ist,
                w_k_no_r,
                w_coup_no_r,
                &re.n[qp],
                &gr_gz,
                &mut b0,
                &mut b1,
                &mut b2,
                &mut db,
                &mut ke_uu,
                if has_eta { Some(&mut ce_uu) } else { None },
                &mut ke_up,
                &mut ke_pu,
                &mut ke_pp,
            );
            if mat.mech_active && mat.rho != 0.0 {
                let w_mr = jac.det * (re.w[qp] * vol * mat.rho * r);
                let nv = &re.n[qp];
                for a in 0..nloc {
                    let wa = w_mr * nv[a];
                    for bb in 0..nloc {
                        me[a * nloc + bb] += wa * nv[bb];
                    }
                }
            }
        }

        mesh.cell_dofs(ci, order, &mut scratch);
        push_axisym_piezo_cell(
            &mut kc,
            &mut mc,
            &mut cc,
            n1,
            &scratch,
            mat,
            has_eta,
            &ke_uu,
            &me,
            &ce_uu,
            &ke_up,
            &ke_pu,
            &mut ke_pp,
            &mut u_dofs,
            &mut p_dofs,
        );
    }
    Ok((kc.to_csr(), mc.to_csr(), cc.map(|x| x.to_csr())))
}

/// Native mixed-cell (`Tri` + `Quad`, straight and curved) 4-block `(u_r, u_z, u_theta, phi)`
/// coupled piezoelectric axisymmetric assembly.
pub(crate) fn assemble_axisym_piezo_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    mats: &[PiezoCellMat],
    m: f64,
    resolved: Option<&ResolvedPmlDomains>,
) -> Result<(CCsr, CCsr, Option<CCsr>), String> {
    if mixed.dim != 2 {
        return Err("an axisymmetric model needs a 2D mesh".into());
    }
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let has_eta = mats.iter().any(|mat| mat.mech_active && mat.eta.iter().flatten().any(|&v| v != 0.0));
    let tol = axis_tolerance_mixed(mixed);
    let mut kc = CCoo::new(4 * n1, 4 * n1);
    let mut mc = CCoo::new(3 * n1, 3 * n1);
    let mut cc = if has_eta { Some(CCoo::new(3 * n1, 3 * n1)) } else { None };

    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut gr_gz = Vec::new();
    let mut b0 = Vec::new();
    let mut b1 = Vec::new();
    let mut b2 = Vec::new();
    let mut db = Vec::new();
    let mut ke_uu = Vec::new();
    let mut ce_uu = Vec::new();
    let mut ke_up = Vec::new();
    let mut ke_pu = Vec::new();
    let mut ke_pp = Vec::new();
    let mut me = Vec::new();
    let (mut u_dofs, mut p_dofs) = (Vec::new(), Vec::new());

    for ci in 0..mixed.n_cells() {
        let mat = &mats[ci];
        if !mat.mech_active && !mat.elec_active {
            continue;
        }
        for &v in mixed.cell(ci) {
            if mixed.point(v as usize)[0] < -tol {
                return Err(format!(
                    "the mesh of an axisymmetric problem must lie in r >= 0 (cell {ci} crosses the axis)"
                ));
            }
        }
        let dom = mixed.cell_labels[ci];
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let in_pml = resolved.is_some_and(|r| r.contains(dom));
        let deg = if in_pml || iso.curved { 2 * order + 4 } else { 2 * order + 2 };
        let rule = quad_rule_mixed(ct, deg);
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        let nd = 3 * nloc;

        gr_gz.resize(nloc, (c(0.0, 0.0), c(0.0, 0.0)));
        b0.resize(6 * nd, c(0.0, 0.0));
        b1.resize(6 * nd, 0.0);
        b2.resize(6 * nd, 0.0);
        db.resize(6 * nd, c(0.0, 0.0));
        ke_uu.clear();
        ke_uu.resize(nd * nd, c(0.0, 0.0));
        if has_eta {
            ce_uu.clear();
            ce_uu.resize(nd * nd, c(0.0, 0.0));
        }
        ke_up.clear();
        ke_up.resize(nd * nloc, c(0.0, 0.0));
        ke_pu.clear();
        ke_pu.resize(nloc * nd, c(0.0, 0.0));
        ke_pp.clear();
        ke_pp.resize(nloc * nloc, c(0.0, 0.0));
        me.clear();
        me.resize(nloc * nloc, c(0.0, 0.0));

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            let r = jg.x[0];
            let z = jg.x[1];
            if r <= 0.0 {
                return Err(format!(
                    "cell {ci} of an axisymmetric problem has non-positive radius r = {r:.3e} at a quadrature point"
                ));
            }
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let (jac, loss) = match resolved {
                Some(res) => res.eval_jacobian(dom, [r, 0.0, z], 2, true),
                None => (femcore::pml::PmlJacobian::identity(), c(1.0, 0.0)),
            };
            let ist = c(1.0, 0.0) / jac.s_theta;
            for a in 0..nloc {
                let gp = jg.map_grad(dxi[a]);
                gr_gz[a] = (
                    jac.j_inv[0][0] * gp[0] + jac.j_inv[1][0] * gp[1],
                    jac.j_inv[0][1] * gp[0] + jac.j_inv[1][1] * gp[1],
                );
            }
            let w_da = wq * jg.det.abs();
            let w_coup_no_r = jac.det * w_da;
            let w_k_no_r = w_coup_no_r * loss;
            accumulate_axisym_piezo_qpoint(
                nloc,
                mat,
                m,
                r,
                ist,
                w_k_no_r,
                w_coup_no_r,
                &vals,
                &gr_gz,
                &mut b0,
                &mut b1,
                &mut b2,
                &mut db,
                &mut ke_uu,
                if has_eta { Some(&mut ce_uu) } else { None },
                &mut ke_up,
                &mut ke_pu,
                &mut ke_pp,
            );
            if mat.mech_active && mat.rho != 0.0 {
                let w_mr = jac.det * (w_da * mat.rho * r);
                for a in 0..nloc {
                    let wa = w_mr * vals[a];
                    for bb in 0..nloc {
                        me[a * nloc + bb] += wa * vals[bb];
                    }
                }
            }
        }

        push_axisym_piezo_cell(
            &mut kc,
            &mut mc,
            &mut cc,
            n1,
            cdofs,
            mat,
            has_eta,
            &ke_uu,
            &me,
            &ce_uu,
            &ke_up,
            &ke_pu,
            &mut ke_pp,
            &mut u_dofs,
            &mut p_dofs,
        );
    }
    Ok((kc.to_csr(), mc.to_csr(), cc.map(|x| x.to_csr())))
}

fn axis_constraints_from_coords(
    coords: &[f64],
    n1: usize,
    tol: f64,
    m: f64,
) -> Result<(Vec<(usize, usize)>, Vec<(usize, usize, C)>, Vec<usize>, usize), String> {
    let on_axis: Vec<usize> = (0..n1).filter(|&d| coords[2 * d] <= tol).collect();
    let (m_abs, blocks) = axis_mech_blocks(m, !on_axis.is_empty())?;
    if on_axis.is_empty() {
        return Ok((vec![], vec![], vec![], 0));
    }
    let pairs = on_axis.iter().flat_map(|&d| blocks.iter().map(move |&k| (k, d))).collect();
    // Exact algebraic regularity tie u_r(0, z) = i m u_theta(0, z) for |m| = 1 eliminates the 1/r penalty.
    let rels = if m_abs == 1 {
        let m_sign = m.round();
        on_axis.iter().map(|&d| (d, 2 * n1 + d, c(0.0, m_sign))).collect()
    } else {
        vec![]
    };
    let phi_fixed = if m_abs >= 1 { on_axis.clone() } else { vec![] };
    Ok((pairs, rels, phi_fixed, on_axis.len()))
}

/// The essential conditions on the axis `r = 0` (`0 u_r`, `1 u_z`, `2 u_theta`), and the number of dofs found on the axis.
pub fn axis_constraints(mesh: &Discretisation, order: usize, m: f64) -> Result<(Vec<(usize, usize)>, usize), String> {
    let (mech, _, _, count) = axis_constraints_piezo(mesh, order, m)?;
    Ok((mech, count))
}

/// Essential axis `r = 0` conditions plus exact `|m| = 1` MPC ties `(dest_ur, src_utheta, i*m)`.
pub(crate) fn axis_constraints_with_mpc(
    mesh: &Discretisation,
    order: usize,
    m: f64,
) -> Result<(Vec<(usize, usize)>, Vec<(usize, usize, C)>, usize), String> {
    let (mech, rels, _, count) = axis_constraints_piezo(mesh, order, m)?;
    Ok((mech, rels, count))
}

pub(crate) fn axis_constraints_mixed_with_mpc(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    m: f64,
) -> Result<(Vec<(usize, usize)>, Vec<(usize, usize, C)>, usize), String> {
    let (mech, rels, _, count) = axis_constraints_piezo_mixed(mixed, dof_map, m)?;
    Ok((mech, rels, count))
}

/// Coupled axisymmetric axis `r = 0` regularity constraints: `(mech_pairs, mech_rels, phi_fixed, on_axis_count)`.
/// At `m == 0`, `phi` has Neumann symmetry (`d_phi/d_r = 0`) and remains free on `r = 0`;
/// at `|m| == 1`, `u_r = i m u_theta` is enforced via `mech_rels`;
/// at `|m| >= 1`, `exp(-i m theta)` forces `phi(0, z) = 0`.
pub(crate) fn axis_constraints_piezo(
    mesh: &Discretisation,
    order: usize,
    m: f64,
) -> Result<(Vec<(usize, usize)>, Vec<(usize, usize, C)>, Vec<usize>, usize), String> {
    let tol = axis_tolerance(mesh);
    let coords = mesh.dof_coordinates(order);
    axis_constraints_from_coords(&coords, coords.len() / 2, tol, m)
}

pub(crate) fn axis_constraints_piezo_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    m: f64,
) -> Result<(Vec<(usize, usize)>, Vec<(usize, usize, C)>, Vec<usize>, usize), String> {
    let tol = axis_tolerance_mixed(mixed);
    let coords = dof_map.dof_coordinates(mixed);
    axis_constraints_from_coords(&coords, dof_map.n_dofs, tol, m)
}

#[inline]
fn axisym_b4(nloc: usize, nv: &[f64], grad: &[f64], r: f64, b: &mut [f64]) {
    let nd = 2 * nloc;
    let inv_r = 1.0 / r;
    b[..4 * nd].fill(0.0);
    for a in 0..nloc {
        let gr = grad[a * 2];
        let gz = grad[a * 2 + 1];
        // Strain ordering: [S_rr, S_zz, S_tt, gamma_rz], DOFs: [u_r(0..nloc), u_z(nloc..2*nloc)]
        b[a] = gr;
        b[nd + nloc + a] = gz;
        b[2 * nd + a] = nv[a] * inv_r;
        b[3 * nd + a] = gz;
        b[3 * nd + nloc + a] = gr;
    }
}

#[inline]
fn axisym_accum_static_qpoint(
    nloc: usize,
    nv: &[f64],
    grad: &[f64],
    r: f64,
    w_area: f64,
    c6_cell: &M6,
    eth4: Option<&[f64; 4]>,
    sig_res4: Option<&[f64; 4]>,
    b: &mut [f64],
    cb: &mut [f64],
    ke: Option<&mut [f64]>,
    fe: Option<&mut [f64]>,
) {
    let nd = 2 * nloc;
    let w_2pir = 2.0 * std::f64::consts::PI * r * w_area;
    axisym_b4(nloc, nv, grad, r, b);
    if let Some(ke) = ke {
        for s in 0..4 {
            for j in 0..nd {
                cb[s * nd + j] = (0..4).map(|t| c6_cell[s][t] * b[t * nd + j]).sum();
            }
        }
        for i in 0..nd {
            for j in i..nd {
                let acc: f64 = (0..4).map(|s| b[s * nd + i] * cb[s * nd + j]).sum();
                let v = w_2pir * acc;
                ke[i * nd + j] += v;
                if i != j {
                    ke[j * nd + i] += v;
                }
            }
        }
    }
    if let Some(fe) = fe {
        let mut sig4 = [0.0; 4];
        if let Some(eth) = eth4 {
            for s in 0..4 {
                sig4[s] += (0..4).map(|t| c6_cell[s][t] * eth[t]).sum::<f64>();
            }
        }
        if let Some(sr) = sig_res4 {
            for s in 0..4 {
                sig4[s] -= sr[s];
            }
        }
        for i in 0..nd {
            let acc: f64 = (0..4).map(|s| b[s * nd + i] * sig4[s]).sum();
            fe[i] += w_2pir * acc;
        }
    }
}

#[inline]
fn axisym_point_stress_strain(
    grad_u: &[f64],
    ur: f64,
    r_node: f64,
    axis_tol: f64,
    c6_cell: &M6,
    eth4: &[f64; 4],
    sig_res4: &[f64; 4],
) -> ([f64; 6], [f64; 6]) {
    // Total strain in axisymmetric order [rr, zz, tt, rz], with L'Hopital limit eps_tt -> du_r/dr on axis.
    let dur_dr = grad_u[0];
    let dur_dz = grad_u[1];
    let duz_dr = grad_u[2];
    let duz_dz = grad_u[3];
    let eps_tt = if r_node <= axis_tol { dur_dr } else { ur / r_node };
    let e4 = [dur_dr, duz_dz, eps_tt, dur_dz + duz_dr];
    let m4 = [e4[0] - eth4[0], e4[1] - eth4[1], e4[2] - eth4[2], e4[3] - eth4[3]];
    let mut stress = [0.0; 6];
    for s in 0..4 {
        stress[s] = (0..4).map(|t| c6_cell[s][t] * m4[t]).sum::<f64>() + sig_res4[s];
    }
    // Wafer Voigt order [xx, yy, zz, xy, yz, xz] where xx=rr, yy=theta-theta, zz=zz, xz=rz.
    let mut strain_wafer = [0.0; 6];
    for i in 0..4 {
        strain_wafer[femcore::section::PLANE_VOIGT[i]] = m4[i];
    }
    (stress, strain_wafer)
}

#[inline]
fn axisym_eth4(a: &M3, dt: f64) -> [f64; 4] {
    [a[0][0] * dt, a[1][1] * dt, a[2][2] * dt, 2.0 * a[0][1] * dt]
}

#[inline]
fn axisym_res4(sr: &M3) -> [f64; 4] {
    [sr[0][0], sr[1][1], sr[2][2], sr[0][1]]
}

fn axisym_cell_c6(spec: &crate::problem::Problem, cell_labels: &[i32]) -> Result<Vec<M6>, String> {
    let mut c6: Vec<M6> = crate::solid::problem_cell_stiffness(spec, cell_labels)?
        .iter()
        .map(|c| average_about_axis(&femcore::section::plane_stiffness(c, 2), 1, 16))
        .collect();
    for m in &mut c6 {
        // Torsionless static axisymmetric solves use [rr, zz, tt, rz], zeroing any numerical noise in [zt, rt].
        for i in 0..6 {
            for j in 0..6 {
                if i >= 4 || j >= 4 {
                    if i == j {
                        m[i][j] = m[i][j].abs();
                    } else {
                        m[i][j] = 0.0;
                    }
                }
            }
        }
    }
    Ok(c6)
}

fn axisym_static_constraints(
    spec: &crate::problem::Problem,
    coords: &[f64],
    n1: usize,
    tol: f64,
    untouched: Vec<usize>,
    mut boundary_dofs_fn: impl FnMut(&[i32]) -> Vec<usize>,
) -> Result<(Vec<usize>, Vec<f64>, bool), String> {
    let mut seen: BTreeMap<usize, f64> = BTreeMap::new();
    for dof in untouched {
        seen.insert(dof, 0.0);
    }
    for (d, x) in coords.as_chunks::<2>().0.iter().enumerate() {
        if x[0] < -tol {
            return Err(format!("the mesh of an axisymmetric problem must lie in r >= 0 (dof {d} at r = {})", x[0]));
        }
        if x[0] <= tol {
            seen.entry(d).or_insert(0.0);
        }
    }
    let axes = femcore::section::wafer_axes(2); // [0 (r/x), 2 (z)]
    let mut has_user_z_constraint = false;
    for bc in &spec.bcs {
        if let crate::problem::BcKind::Fixed { fixed, values } = &bc.kind {
            let bd = boundary_dofs_fn(&bc.labels);
            for (comp, &w) in axes.iter().enumerate() {
                if fixed[w] {
                    if comp == 1 && !bd.is_empty() {
                        has_user_z_constraint = true;
                    }
                    for &dof in &bd {
                        seen.entry(dof + comp * n1).or_insert(values[w]);
                    }
                }
            }
        }
    }
    let fixed: Vec<usize> = seen.keys().copied().collect();
    let vals: Vec<f64> = seen.values().copied().collect();
    Ok((fixed, vals, has_user_z_constraint))
}

fn solve_axisym_linear_system(
    k: &femcore::linalg::csr::RCsr,
    rhs_full: &[f64],
    fixed: &[usize],
    vals: &[f64],
) -> Result<(Vec<f64>, crate::diag::SmsDiag), String> {
    use femcore::linalg::driver::DirectSolver;
    let n = k.nrows();
    let free = free_dofs(n, fixed);
    let mut u = vec![0.0; n];
    for (&d, &v) in fixed.iter().zip(vals) {
        u[d] = v;
    }
    let mut diag = crate::diag::SmsDiag::new("direct_chol");
    if !free.is_empty() {
        let kff = k.submatrix(&free, &free);
        let rhs: Vec<f64> = if fixed.is_empty() || vals.iter().all(|&v| v == 0.0) {
            free.iter().map(|&i| rhs_full[i]).collect()
        } else {
            let kfx = k.submatrix(&free, fixed);
            let kx = kfx.matvec(vals);
            free.iter().enumerate().map(|(a, &i)| rhs_full[i] - kx[a]).collect()
        };
        let solver = DirectSolver::new(&kff, true)?;
        let (uf, chk) = solver.try_solve_checked(&kff, &rhs)?;
        diag.absorb_direct(&chk);
        for (a, &i) in free.iter().enumerate() {
            u[i] = uf[a];
        }
    }
    Ok((u, diag))
}

fn add_axisym_load_simplex(
    mesh: &Discretisation,
    bcs: &[crate::problem::Bc],
    order: usize,
    f: &mut [f64],
) -> Result<(), String> {
    use femcore::fem_mixed::facet_rule_mixed;
    use femcore::mesh::mixed::FacetType;
    let n1 = mesh.n_dofs(order);
    let deg = (2 * order + 4).max(6);
    let frule = facet_rule_mixed(FacetType::Edge2, deg);
    let axes = femcore::section::wafer_axes(2);
    let mut dofs = Vec::new();
    for bc in bcs {
        let Some(comps) = bc.kind.compile_load()? else { continue };
        for fc in facets_with(mesh, &bc.labels) {
            let fv = mesh.facet(fc);
            let p0 = mesh.point(fv[0] as usize);
            let p1 = mesh.point(fv[1] as usize);
            let ds = 0.5 * facet_measure(mesh, fc);
            if ds <= 0.0 {
                continue;
            }
            mesh.facet_dofs(fc, order, &mut dofs);
            for (xi, &wq) in frule.pts.iter().zip(&frule.w) {
                let lam = [0.5 * (1.0 - xi[0]), 0.5 * (1.0 + xi[0])];
                let r_q = (lam[0] * p0[0] + lam[1] * p1[0]).max(0.0);
                if r_q == 0.0 {
                    continue;
                }
                let z_q = lam[0] * p0[1] + lam[1] * p1[1];
                let (nv, _) = shape(&lam, order);
                let w_fac = wq * ds * (2.0 * std::f64::consts::PI * r_q);
                for (comp, &w) in axes.iter().enumerate() {
                    if comps[w].is_zero() {
                        continue;
                    }
                    let tq = comps[w].eval(r_q, 0.0, z_q, r_q)?;
                    let wt = w_fac * tq;
                    for (a, &gd) in dofs.iter().enumerate() {
                        f[comp * n1 + gd] += wt * nv[a];
                    }
                }
            }
        }
    }
    Ok(())
}

fn add_axisym_load_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    bcs: &[crate::problem::Bc],
    f: &mut [f64],
) -> Result<(), String> {
    use femcore::fem_mixed::{eval_facet_jacobian, facet_lagrange_shape, facet_rule_mixed};
    let n1 = dof_map.n_dofs;
    let deg = (2 * dof_map.space.order() + 4).max(6);
    let axes = femcore::section::wafer_axes(2);
    let mut dofs = Vec::new();
    for bc in bcs {
        let Some(comps) = bc.kind.compile_load()? else { continue };
        for fc in 0..mixed.n_facets() {
            if !bc.labels.contains(&mixed.facet_labels[fc]) {
                continue;
            }
            let ft = mixed.facet_type(fc);
            dof_map.facet_dofs(mixed, fc, &mut dofs);
            let rule = facet_rule_mixed(ft, deg);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let (x_q, ds, _n) = eval_facet_jacobian(mixed, fc, xi);
                let r_q = x_q[0].max(0.0);
                if ds <= 0.0 || r_q == 0.0 {
                    continue;
                }
                let z_q = x_q[1];
                let (nv, _) = facet_lagrange_shape(ft, dof_map.space, xi);
                let w_fac = wq * ds * (2.0 * std::f64::consts::PI * r_q);
                for (comp, &w) in axes.iter().enumerate() {
                    if comps[w].is_zero() {
                        continue;
                    }
                    let tq = comps[w].eval(r_q, 0.0, z_q, r_q)?;
                    let wt = w_fac * tq;
                    for (a, &gd) in dofs.iter().enumerate() {
                        f[comp * n1 + gd] += wt * nv[a];
                    }
                }
            }
        }
    }
    Ok(())
}

struct AxisymStaticState {
    u0: Vec<f64>,
    c6: Vec<M6>,
    alpha: Option<Vec<M3>>,
    t_field: Vec<f64>,
    tref: f64,
    sigma_res: Vec<M3>,
    sigma_res_raw: Vec<M3>,
}

pub(crate) struct AxisymPrestress {
    pub k_sigma: CCsr,
    pub max_vm: f64,
    pub warnings: Vec<(&'static str, String)>,
}

#[derive(Default)]
struct AxisymPrestressCheck {
    vol: f64,
    res_sq: f64,
    non_axisym_sq: f64,
    eff_sq: f64,
}

impl AxisymPrestressCheck {
    #[inline]
    fn push_qp(&mut self, w_vol_r: f64, raw: Option<&M3>, avg: &M3, eff4: &[f64; 4]) {
        let w = 2.0 * std::f64::consts::PI * w_vol_r;
        self.vol += w;
        if let Some(raw_m) = raw {
            let mut s_raw = 0.0;
            let mut s_diff = 0.0;
            for i in 0..3 {
                for j in 0..3 {
                    let d = raw_m[i][j] - avg[i][j];
                    s_raw += raw_m[i][j] * raw_m[i][j];
                    s_diff += d * d;
                }
            }
            self.res_sq += w * s_raw;
            self.non_axisym_sq += w * s_diff;
        }
        let eff_frob2 = eff4[0] * eff4[0] + eff4[1] * eff4[1] + eff4[2] * eff4[2] + 2.0 * eff4[3] * eff4[3];
        self.eff_sq += w * eff_frob2;
    }

    fn warnings(&self) -> Vec<(&'static str, String)> {
        if self.vol <= 0.0 || self.res_sq <= 0.0 {
            return Vec::new();
        }
        let res_rms = (self.res_sq / self.vol).sqrt();
        let non_axisym_rms = (self.non_axisym_sq / self.vol).sqrt();
        let eff_rms = (self.eff_sq / self.vol).sqrt();
        let mut out = Vec::new();
        if non_axisym_rms > 1e-6 * res_rms {
            out.push((
                "residual_stress_axisym_averaged",
                format!(
                    "prescribed residual_stress is non-axisymmetric (RMS deviation {non_axisym_rms:.3e} Pa vs {res_rms:.3e} Pa) and was azimuthally averaged about the z-axis (removing non-axisymmetric shear r-theta / z-theta components)"
                ),
            ));
        }
        if eff_rms < 0.1 * res_rms {
            out.push((
                "residual_stress_relaxed",
                format!(
                    "prescribed residual_stress relaxed statically to RMS {eff_rms:.3e} Pa (< 10% of prescribed {res_rms:.3e} Pa); constrain boundary displacements or add resisting supports to retain internal stress"
                ),
            ));
        }
        out
    }
}

fn axisym_static_assemble_solve_simplex(
    mesh: &Discretisation,
    spec: &crate::problem::Problem,
    include_residual_stress: bool,
    pml_clamped: &[usize],
) -> Result<(AxisymStaticState, crate::diag::SmsDiag), String> {
    use crate::problem::ThermalSource;
    use femcore::linalg::csr::Coo;
    use femcore::props::TensorKind;

    crate::problem::check_simplex_straight(mesh)?;
    if mesh.dim != 2 {
        return Err("the axisymmetric study needs a 2D mesh (the (r, z) half plane)".into());
    }
    let static_owned = crate::solid::prestress_static_spec(spec, spec.study.clone());
    let spec = &static_owned;
    crate::solid::check_labels_pub(mesh, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_simplex(mesh, spec, &mut spec_owned)?;
    let order = spec.order;
    let n1 = mesh.n_dofs(order);
    let tol = axis_tolerance(mesh);
    let coords = mesh.dof_coordinates(order);
    let untouched = untouched_dofs(mesh, order, 2, &spec.inactive);
    let (mut fixed, mut vals, mut has_z) =
        axisym_static_constraints(spec, &coords, n1, tol, untouched, |lbls| boundary_dofs(mesh, lbls, order))?;
    if spec.bcs.iter().any(|b| matches!(b.kind, crate::problem::BcKind::Pinned)) {
        let mut pin_map: BTreeMap<usize, f64> = fixed.iter().copied().zip(vals.iter().copied()).collect();
        let before_z = pin_map.keys().filter(|&&k| k >= n1).count();
        crate::solid::collect_axis_aligned_pinned_simplex(mesh, order, &spec.bcs, &mut pin_map)?;
        if pin_map.keys().filter(|&&k| k >= n1).count() > before_z {
            has_z = true;
        }
        fixed = pin_map.keys().copied().collect();
        vals = pin_map.values().copied().collect();
    }
    if !pml_clamped.is_empty() {
        crate::solid::merge_zero_fixed_nodes(&mut fixed, &mut vals, pml_clamped, 2, n1);
        has_z = true;
    }

    let c6 = axisym_cell_c6(spec, &mesh.cell_labels)?;
    let (sigma_res, sigma_res_raw): (Vec<M3>, Vec<M3>) = if include_residual_stress {
        let raw: Vec<M3> = spec
            .materials
            .cell_tensor_skipping(mesh, TensorKind::ResidualStress, Some(0.0), &spec.inactive)?
            .iter()
            .map(|s| femcore::section::plane_tensor(s, 2))
            .collect();
        let avg: Vec<M3> = raw.iter().map(|s| average_tensor_about_axis(s, 1, 16)).collect();
        (avg, raw)
    } else {
        (vec![[[0.0; 3]; 3]; mesh.n_cells()], Vec::new())
    };
    let alpha_opt: Option<Vec<M3>> = if spec.thermal.is_some() {
        Some(
            spec.materials
                .cell_tensor(mesh, TensorKind::Expansion, Some(0.0))?
                .iter()
                .map(|a| average_tensor_about_axis(&femcore::section::plane_tensor(a, 2), 1, 16))
                .collect(),
        )
    } else {
        None
    };
    let (t_field, tref) = match &spec.thermal {
        Some(th) => {
            let t = match &th.source {
                ThermalSource::Uniform(tv) => vec![*tv; n1],
                ThermalSource::Imported(t) if t.len() == n1 => t.clone(),
                ThermalSource::Imported(_) => {
                    return Err(
                        "no heat-transfer result on this mesh and element order; solve Heat transfer first".into()
                    );
                }
            };
            (t, th.t_ref)
        }
        None => (Vec::new(), 0.0),
    };

    let has_load = spec.bcs.iter().any(|b| b.kind.is_load());
    let has_nz_fixed = vals.iter().any(|&v| v != 0.0);
    let has_res = sigma_res.iter().any(|m| m.iter().flatten().any(|&v| v != 0.0));
    let need_solve = if matches!(spec.study, crate::problem::Study::AxisymmetricStatic) {
        if !has_z {
            return Err(
                "axisymmetric_static needs a fixed or symmetry constraint preventing rigid axial translation along z"
                    .into(),
            );
        }
        true
    } else {
        if (has_load || alpha_opt.is_some() || has_nz_fixed) && !has_z {
            return Err(
                "prestressed axisymmetric_eigenfrequency with loads, thermal expansion, or non-zero fixed displacements requires an axial (u_z) constraint"
                    .into(),
            );
        }
        has_load || alpha_opt.is_some() || has_nz_fixed || (has_res && has_z)
    };
    if !need_solve {
        return Ok((
            AxisymStaticState { u0: vec![0.0; 2 * n1], c6, alpha: alpha_opt, t_field, tref, sigma_res, sigma_res_raw },
            crate::diag::SmsDiag::new("none"),
        ));
    }

    let deg = (2 * order + 4).max(6);
    let re = RefElement::new(2, order, deg);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = 2 * nloc;
    let mut coo = Coo::new(2 * n1, 2 * n1);
    let mut f = vec![0.0; 2 * n1];
    let mut dofs = Vec::new();
    let mut full = Vec::new();
    let mut grad = vec![0.0; nloc * 2];
    let mut b = vec![0.0; 4 * nd];
    let mut cb = vec![0.0; 4 * nd];
    let mut ke = vec![0.0; nd * nd];
    let mut fe = vec![0.0; nd];

    for ci in 0..mesh.n_cells() {
        let dom = mesh.cell_labels[ci];
        if spec.inactive.contains(&dom) {
            continue;
        }
        let v = mesh.cell(ci);
        let xs = [mesh.point(v[0] as usize)[0], mesh.point(v[1] as usize)[0], mesh.point(v[2] as usize)[0]];
        if xs.iter().any(|&x| x < -tol) {
            return Err(format!("the mesh of an axisymmetric problem must lie in r >= 0 (cell {ci} crosses the axis)"));
        }
        mesh.cell_dofs(ci, order, &mut dofs);
        ke.fill(0.0);
        fe.fill(0.0);
        let sr4 = axisym_res4(&sigma_res[ci]);
        let need_rhs = alpha_opt.is_some() || has_res;
        for q in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, q, &mut grad);
            let lam = barycentric(&re, q, order);
            let r = lam[0] * xs[0] + lam[1] * xs[1] + lam[2] * xs[2];
            if r <= 0.0 {
                return Err(format!(
                    "cell {ci} of an axisymmetric problem has no extent in r (all vertices on the axis)"
                ));
            }
            let eth4 = alpha_opt.as_ref().map(|aa| {
                let tq: f64 = (0..nloc).map(|a| re.n[q][a] * t_field[dofs[a]]).sum();
                axisym_eth4(&aa[ci], tq - tref)
            });
            axisym_accum_static_qpoint(
                nloc,
                &re.n[q],
                &grad,
                r,
                re.w[q] * geo.vol[ci],
                &c6[ci],
                eth4.as_ref(),
                has_res.then_some(&sr4),
                &mut b,
                &mut cb,
                Some(&mut ke),
                need_rhs.then_some(&mut fe),
            );
        }
        full.clear();
        for k in 0..2 {
            full.extend(dofs.iter().map(|&d| d + k * n1));
        }
        coo.push_block(&full, &full, &ke);
        if need_rhs {
            for (&gd, &fv) in full.iter().zip(&fe) {
                f[gd] += fv;
            }
        }
    }
    add_axisym_load_simplex(mesh, &spec.bcs, order, &mut f)?;
    let k = coo.to_csr();
    let (u0, diag) = solve_axisym_linear_system(&k, &f, &fixed, &vals)?;
    Ok((AxisymStaticState { u0, c6, alpha: alpha_opt, t_field, tref, sigma_res, sigma_res_raw }, diag))
}

fn axisym_static_assemble_solve_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &crate::problem::Problem,
    include_residual_stress: bool,
    pml_clamped: &[usize],
) -> Result<(AxisymStaticState, crate::diag::SmsDiag), String> {
    use crate::problem::ThermalSource;
    use femcore::linalg::csr::Coo;
    use femcore::props::TensorKind;

    if mixed.dim != 2 {
        return Err("the axisymmetric study needs a 2D mesh (the (r, z) half plane)".into());
    }
    let static_owned = crate::solid::prestress_static_spec(spec, spec.study.clone());
    let spec = &static_owned;
    crate::solid::mixed_check_boundary_labels(mixed, &spec.bcs)?;
    let mut spec_owned = None;
    let spec = crate::solid::maybe_resolve_symmetry_mixed(mixed, spec, &mut spec_owned)?;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let tol = axis_tolerance_mixed(mixed);
    let coords = dof_map.dof_coordinates(mixed);
    let untouched = crate::solid::mixed_untouched_dofs(mixed, dof_map, 2, &spec.inactive);
    let (mut fixed, mut vals, mut has_z) =
        axisym_static_constraints(spec, &coords, n1, tol, untouched, |lbls| dof_map.boundary_dofs(mixed, lbls))?;
    if spec.bcs.iter().any(|b| matches!(b.kind, crate::problem::BcKind::Pinned)) {
        let mut pin_map: BTreeMap<usize, f64> = fixed.iter().copied().zip(vals.iter().copied()).collect();
        let before_z = pin_map.keys().filter(|&&k| k >= n1).count();
        crate::solid::collect_axis_aligned_pinned_mixed(mixed, dof_map, &spec.bcs, &mut pin_map)?;
        if pin_map.keys().filter(|&&k| k >= n1).count() > before_z {
            has_z = true;
        }
        fixed = pin_map.keys().copied().collect();
        vals = pin_map.values().copied().collect();
    }
    if !pml_clamped.is_empty() {
        crate::solid::merge_zero_fixed_nodes(&mut fixed, &mut vals, pml_clamped, 2, n1);
        has_z = true;
    }

    let c6 = axisym_cell_c6(spec, &mixed.cell_labels)?;
    let (sigma_res, sigma_res_raw): (Vec<M3>, Vec<M3>) = if include_residual_stress {
        let raw: Vec<M3> =
            crate::solid::mixed_cell_tensor(&spec.materials, mixed, TensorKind::ResidualStress, Some(0.0))?
                .iter()
                .map(|s| femcore::section::plane_tensor(s, 2))
                .collect();
        let avg: Vec<M3> = raw.iter().map(|s| average_tensor_about_axis(s, 1, 16)).collect();
        (avg, raw)
    } else {
        (vec![[[0.0; 3]; 3]; mixed.n_cells()], Vec::new())
    };
    let alpha_opt: Option<Vec<M3>> = if spec.thermal.is_some() {
        Some(
            crate::solid::mixed_cell_tensor(&spec.materials, mixed, TensorKind::Expansion, Some(0.0))?
                .iter()
                .map(|a| average_tensor_about_axis(&femcore::section::plane_tensor(a, 2), 1, 16))
                .collect(),
        )
    } else {
        None
    };
    let (t_field, tref) = match &spec.thermal {
        Some(th) => {
            let t = match &th.source {
                ThermalSource::Uniform(tv) => vec![*tv; n1],
                ThermalSource::Imported(t) if t.len() == n1 => t.clone(),
                ThermalSource::Imported(_) => {
                    return Err(
                        "no heat-transfer result on this mesh and element order; solve Heat transfer first".into()
                    );
                }
            };
            (t, th.t_ref)
        }
        None => (Vec::new(), 0.0),
    };

    let has_load = spec.bcs.iter().any(|b| b.kind.is_load());
    let has_nz_fixed = vals.iter().any(|&v| v != 0.0);
    let has_res = sigma_res.iter().any(|m| m.iter().flatten().any(|&v| v != 0.0));
    let need_solve = if matches!(spec.study, crate::problem::Study::AxisymmetricStatic) {
        if !has_z {
            return Err(
                "axisymmetric_static needs a fixed or symmetry constraint preventing rigid axial translation along z"
                    .into(),
            );
        }
        true
    } else {
        if (has_load || alpha_opt.is_some() || has_nz_fixed) && !has_z {
            return Err(
                "prestressed axisymmetric_eigenfrequency with loads, thermal expansion, or non-zero fixed displacements requires an axial (u_z) constraint"
                    .into(),
            );
        }
        has_load || alpha_opt.is_some() || has_nz_fixed || (has_res && has_z)
    };
    if !need_solve {
        return Ok((
            AxisymStaticState { u0: vec![0.0; 2 * n1], c6, alpha: alpha_opt, t_field, tref, sigma_res, sigma_res_raw },
            crate::diag::SmsDiag::new("none"),
        ));
    }

    let deg_base = (2 * order + 4).max(6);
    let mut coo = Coo::new(2 * n1, 2 * n1);
    let mut f = vec![0.0; 2 * n1];
    let mut full = Vec::new();
    let (mut vals_n, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut grad = Vec::new();
    let mut b = Vec::new();
    let mut cb = Vec::new();
    let mut ke = Vec::new();
    let mut fe = Vec::new();

    for ci in 0..mixed.n_cells() {
        let dom = mixed.cell_labels[ci];
        if spec.inactive.contains(&dom) {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        let nd = 2 * nloc;
        let rule = quad_rule_mixed(ct, if iso.curved { deg_base.max(8) } else { deg_base });
        grad.resize(nloc * 2, 0.0);
        b.resize(4 * nd, 0.0);
        cb.resize(4 * nd, 0.0);
        ke.resize(nd * nd, 0.0);
        ke.fill(0.0);
        fe.resize(nd, 0.0);
        fe.fill(0.0);
        let sr4 = axisym_res4(&sigma_res[ci]);
        let need_rhs = alpha_opt.is_some() || has_res;

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            if jg.x[0] < -tol {
                return Err(format!(
                    "the mesh of an axisymmetric problem must lie in r >= 0 (cell {ci} crosses the axis)"
                ));
            }
            if jg.x[0] <= 0.0 {
                return Err(format!(
                    "cell {ci} of an axisymmetric problem has no extent in r (quadrature point at r <= 0)"
                ));
            }
            lagrange_shape_into(ct, space, xi, &mut vals_n, &mut dxi);
            for a in 0..nloc {
                let gp = jg.map_grad(dxi[a]);
                grad[a * 2] = gp[0];
                grad[a * 2 + 1] = gp[1];
            }
            let eth4 = alpha_opt.as_ref().map(|aa| {
                let tq: f64 = (0..nloc).map(|a| vals_n[a] * t_field[cdofs[a]]).sum();
                axisym_eth4(&aa[ci], tq - tref)
            });
            axisym_accum_static_qpoint(
                nloc,
                &vals_n,
                &grad,
                jg.x[0],
                wq * jg.det.abs(),
                &c6[ci],
                eth4.as_ref(),
                has_res.then_some(&sr4),
                &mut b,
                &mut cb,
                Some(&mut ke),
                need_rhs.then_some(&mut fe),
            );
        }
        full.clear();
        for k in 0..2 {
            full.extend(cdofs.iter().map(|&d| d + k * n1));
        }
        coo.push_block(&full, &full, &ke);
        if need_rhs {
            for (&gd, &fv) in full.iter().zip(&fe) {
                f[gd] += fv;
            }
        }
    }
    add_axisym_load_mixed(mixed, dof_map, &spec.bcs, &mut f)?;
    let k = coo.to_csr();
    let (u0, diag) = solve_axisym_linear_system(&k, &f, &fixed, &vals)?;
    Ok((AxisymStaticState { u0, c6, alpha: alpha_opt, t_field, tref, sigma_res, sigma_res_raw }, diag))
}

fn finish_axisym_static_result(
    order: usize,
    n1: usize,
    u: &[f64],
    fields: Vec<nyx_physics::Field>,
    cell_fields: Vec<nyx_physics::CellField>,
    diag: crate::diag::SmsDiag,
    t0: std::time::Instant,
) -> nyx_physics::SolveResult {
    use nyx_physics::{Scalar, Solution, SolveResult};
    let umax = (0..n1).map(|i| u[i].hypot(u[n1 + i])).fold(0.0, f64::max);
    let vmax = fields.iter().find(|f| f.name == "von Mises").unwrap().values.iter().cloned().fold(0.0, f64::max);
    let (diagnostics, error_budget) = diag.finish();
    SolveResult {
        order: order as u8,
        dim: 2,
        solutions: vec![Solution { label: "static".into(), fields, cell_fields, ..Default::default() }],
        scalars: vec![("max |u| (m)".into(), Scalar::Num(umax)), ("max von Mises (Pa)".into(), Scalar::Num(vmax))],
        seconds: t0.elapsed().as_secs_f64(),
        dofs: 2 * n1,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        ..Default::default()
    }
}

/// Solves 2D axisymmetric static linear elasticity (`study.kind = "axisymmetric_static"`, `O4-1`) on `SimplexMesh`.
pub fn solve_axisymmetric_static(
    mesh: &Discretisation,
    spec: &crate::problem::Problem,
) -> Result<nyx_physics::SolveResult, String> {
    use femcore::fields::{gradients_at_nodes, node_average, CellFields};
    use nyx_physics::{cell_fields_of, Field};
    let t0 = std::time::Instant::now();
    let order = spec.order;
    let n1 = mesh.n_dofs(order);
    let nc = mesh.n_cells();
    let nloc = mesh.nloc(order);
    let tol = axis_tolerance(mesh);
    let (st, diag) = axisym_static_assemble_solve_simplex(mesh, spec, false, &[])?;
    let coords = mesh.dof_coordinates(order);
    let grad = gradients_at_nodes(mesh, &st.u0, 2, order);
    let mut s_all = vec![[0.0; 6]; nc * nloc];
    let mut st_all = vec![[0.0; 6]; nc * nloc];
    let mut dofs = Vec::new();
    for ci in 0..nc {
        if spec.inactive.contains(&mesh.cell_labels[ci]) {
            continue;
        }
        mesh.cell_dofs(ci, order, &mut dofs);
        let sr4 = axisym_res4(&st.sigma_res[ci]);
        for a in 0..nloc {
            let p = ci * nloc + a;
            let gd = dofs[a];
            let r_node = coords[2 * gd];
            let eth4 = match &st.alpha {
                Some(aa) => axisym_eth4(&aa[ci], st.t_field[gd] - st.tref),
                None => [0.0; 4],
            };
            let (s, e_w) =
                axisym_point_stress_strain(&grad[p * 4..p * 4 + 4], st.u0[gd], r_node, tol, &st.c6[ci], &eth4, &sr4);
            s_all[p] = s;
            st_all[p] = e_w;
        }
    }
    let vm: Vec<f64> = s_all.iter().map(crate::solid::von_mises).collect();
    let mut fields = vec![
        Field::vector("u", "m", &["x", "z"], &[st.u0[..n1].to_vec(), st.u0[n1..2 * n1].to_vec()]),
        Field::scalar("von Mises", "Pa", node_average(mesh, &vm, 1, order)),
    ];
    let mut cells = spec.compute_cell_fields.then(|| CellFields::new(mesh, order));
    if let Some(cf) = cells.as_mut() {
        cf.push_real("von Mises", "Pa", vm);
        for (k, ax) in ["x", "z"].iter().enumerate() {
            cf.push_real(format!("u{ax}"), "m", cell_values_at_nodes(mesh, &st.u0[k * n1..(k + 1) * n1], order));
        }
    }
    for &idx in &[0usize, 1, 3, 2] {
        let sname = femcore::section::stress_name(2, idx);
        let v: Vec<f64> = s_all.iter().map(|s| s[idx]).collect();
        fields.push(Field::scalar(sname, "Pa", node_average(mesh, &v, 1, order)));
        if let Some(cf) = cells.as_mut() {
            cf.push_real(sname, "Pa", v);
        }
    }
    let strain_nodal: Vec<Vec<f64>> = (0..6)
        .map(|k| {
            let v: Vec<f64> = st_all.iter().map(|e| e[k]).collect();
            node_average(mesh, &v, 1, order)
        })
        .collect();
    fields.push(Field::vector("S", "m/m", &["xx", "yy", "zz", "xy", "yz", "xz"], &strain_nodal));
    let cell_fields = cells.map_or_else(Vec::new, |cf| cell_fields_of(&cf));
    Ok(finish_axisym_static_result(order, n1, &st.u0, fields, cell_fields, diag, t0))
}

/// Solves 2D axisymmetric static linear elasticity (`study.kind = "axisymmetric_static"`, `O4-1`) on [`MixedDiscretisation`].
pub fn solve_axisymmetric_static_mixed(
    _raw_mesh: &nyx_physics::Mesh,
    mixed: &MixedDiscretisation,
    spec: &crate::problem::Problem,
) -> Result<nyx_physics::SolveResult, String> {
    use femcore::fem_mixed::lagrange_ref_nodes;
    use femcore::fields::{node_average_mixed, CellFields};
    use nyx_physics::{cell_fields_of, Field};
    let t0 = std::time::Instant::now();
    let order = spec.order;
    let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let dof_map = MixedLagrangeDofMap::new(mixed, space);
    let n1 = dof_map.n_dofs;
    let nc = mixed.n_cells();
    let stride = mixed.max_lagrange_nloc(space);
    let tol = axis_tolerance_mixed(mixed);
    let (st, diag) = axisym_static_assemble_solve_mixed(mixed, &dof_map, spec, false, &[])?;
    let coords = dof_map.dof_coordinates(mixed);
    let mut s_all = vec![[f64::NAN; 6]; nc * stride];
    let mut st_all = vec![[f64::NAN; 6]; nc * stride];
    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for mc in 0..nc {
        let cdofs = dof_map.cell_dofs(mc);
        let nloc = cdofs.len();
        let base = mc * stride;
        if spec.inactive.contains(&mixed.cell_labels[mc]) {
            for a in 0..nloc {
                s_all[base + a] = [0.0; 6];
                st_all[base + a] = [0.0; 6];
            }
            continue;
        }
        let ct = mixed.cell_type(mc);
        let iso = IsoparametricCell::from_mesh(mixed, mc);
        let ref_nodes = lagrange_ref_nodes(ct, space);
        let sr4 = axisym_res4(&st.sigma_res[mc]);
        for (a, xi) in ref_nodes.iter().enumerate() {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let mut g_phys = [0.0; 4];
            for (b_idx, &gd) in cdofs.iter().enumerate() {
                let gp = jg.map_grad(dxi[b_idx]);
                for comp in 0..2 {
                    let uc = st.u0[comp * n1 + gd];
                    g_phys[comp * 2] += uc * gp[0];
                    g_phys[comp * 2 + 1] += uc * gp[1];
                }
            }
            let gd_a = cdofs[a];
            let r_node = coords[2 * gd_a];
            let eth4 = match &st.alpha {
                Some(aa) => axisym_eth4(&aa[mc], st.t_field[gd_a] - st.tref),
                None => [0.0; 4],
            };
            let (s, e_w) = axisym_point_stress_strain(&g_phys, st.u0[gd_a], r_node, tol, &st.c6[mc], &eth4, &sr4);
            s_all[base + a] = s;
            st_all[base + a] = e_w;
        }
    }
    let extract = |all: &[[f64; 6]], idx: usize| -> Vec<f64> {
        let mut out = vec![f64::NAN; nc * stride];
        for mc in 0..nc {
            let nloc = dof_map.cell_dofs(mc).len();
            for a in 0..nloc {
                out[mc * stride + a] = all[mc * stride + a][idx];
            }
        }
        out
    };
    let mut vm_padded = vec![f64::NAN; nc * stride];
    for mc in 0..nc {
        let nloc = dof_map.cell_dofs(mc).len();
        for a in 0..nloc {
            vm_padded[mc * stride + a] = crate::solid::von_mises(&s_all[mc * stride + a]);
        }
    }
    let mut fields = vec![
        Field::vector("u", "m", &["x", "z"], &[st.u0[..n1].to_vec(), st.u0[n1..2 * n1].to_vec()]),
        Field::scalar("von Mises", "Pa", node_average_mixed(mixed, &vm_padded, 1, space)),
    ];
    let mut cells = spec.compute_cell_fields.then(|| CellFields::new_mixed(mixed, order));
    if let Some(cf) = cells.as_mut() {
        cf.push_real("von Mises", "Pa", vm_padded);
        for (k, ax) in ["x", "z"].iter().enumerate() {
            cf.push_real(
                format!("u{ax}"),
                "m",
                crate::solid::cell_values_mixed(&dof_map, stride, &st.u0[k * n1..(k + 1) * n1]),
            );
        }
    }
    for &idx in &[0usize, 1, 3, 2] {
        let sname = femcore::section::stress_name(2, idx);
        let comp_padded = extract(&s_all, idx);
        fields.push(Field::scalar(sname, "Pa", node_average_mixed(mixed, &comp_padded, 1, space)));
        if let Some(cf) = cells.as_mut() {
            cf.push_real(sname, "Pa", comp_padded);
        }
    }
    let strain_nodal: Vec<Vec<f64>> =
        (0..6).map(|k| node_average_mixed(mixed, &extract(&st_all, k), 1, space)).collect();
    fields.push(Field::vector("S", "m/m", &["xx", "yy", "zz", "xy", "yz", "xz"], &strain_nodal));
    let cell_fields = cells.map_or_else(Vec::new, |cf| cell_fields_of(&cf));
    Ok(finish_axisym_static_result(order, n1, &st.u0, fields, cell_fields, diag, t0))
}

/// Accumulates axisymmetric cylindrical geometric stiffness `K_sigma` (`3*nloc x 3*nloc` Hermitian in
/// `(u_r, u_z, u_theta)`) at one quadrature point with measure `w_area * r` (matching `assemble_stiffness_axisym`).
#[inline]
fn axisym_accum_k_sigma_qp(
    nv: &[f64],
    grad: &[f64],
    nloc: usize,
    r: f64,
    w_area: f64,
    m_az: f64,
    sig4: &[f64; 4], // [s_rr, s_zz, s_tt, s_rz]
    ke: &mut [C],
) {
    let nd = 3 * nloc;
    let w_r = w_area * r;
    let (s_rr, s_zz, s_tt, s_rz) = (sig4[0], sig4[1], sig4[2], sig4[3]);
    let inv_r2 = 1.0 / (r * r);
    let m2_r2 = (m_az * m_az) * inv_r2;
    let m2p1_r2 = (m_az * m_az + 1.0) * inv_r2;
    let two_m_r2 = (2.0 * m_az) * inv_r2;

    for a in 0..nloc {
        let (gr_a, gz_a) = (grad[a * 2], grad[a * 2 + 1]);
        let sg_r = s_rr * gr_a + s_rz * gz_a;
        let sg_z = s_rz * gr_a + s_zz * gz_a;
        for b in 0..nloc {
            let (gr_b, gz_b) = (grad[b * 2], grad[b * 2 + 1]);
            let k_rz = sg_r * gr_b + sg_z * gz_b;
            let nn = nv[a] * nv[b];
            let k00 = w_r * (k_rz + s_tt * m2p1_r2 * nn);
            let k11 = w_r * (k_rz + s_tt * m2_r2 * nn);
            let k02_im = -w_r * s_tt * two_m_r2 * nn;
            ke[a * nd + b] += c(k00, 0.0);
            ke[(nloc + a) * nd + (nloc + b)] += c(k11, 0.0);
            ke[(2 * nloc + a) * nd + (2 * nloc + b)] += c(k00, 0.0);
            // Exact Christoffel coupling between (u_r, u_theta) vanishes identically on rigid x-translation |m| = 1.
            ke[a * nd + (2 * nloc + b)] += c(0.0, k02_im);
            ke[(2 * nloc + a) * nd + b] += c(0.0, -k02_im);
        }
    }
}

/// Evaluates axisymmetric Cauchy prestress `[s_rr, s_zz, s_tt, s_rz]` and von Mises stress at `(r_q, z_q)` from static state.
#[inline]
fn eval_axisym_cauchy_at_qp(
    st: &AxisymStaticState,
    ci: usize,
    cdofs: &[usize],
    nv: &[f64],
    grad: &[f64],
    r_q: f64,
    n1: usize,
) -> ([f64; 4], f64) {
    let nloc = cdofs.len();
    let mut dur_dr = 0.0;
    let mut dur_dz = 0.0;
    let mut duz_dr = 0.0;
    let mut duz_dz = 0.0;
    let mut ur_q = 0.0;
    for (a, &gd) in cdofs.iter().enumerate() {
        let (gr, gz) = (grad[a * 2], grad[a * 2 + 1]);
        let (ur, uz) = (st.u0[gd], st.u0[n1 + gd]);
        dur_dr += ur * gr;
        dur_dz += ur * gz;
        duz_dr += uz * gr;
        duz_dz += uz * gz;
        ur_q += nv[a] * ur;
    }
    let eth4 = match &st.alpha {
        Some(aa) => {
            let tq: f64 = (0..nloc).map(|a| nv[a] * st.t_field[cdofs[a]]).sum();
            axisym_eth4(&aa[ci], tq - st.tref)
        }
        None => [0.0; 4],
    };
    let sr4 = axisym_res4(&st.sigma_res[ci]);
    let (s6, _) =
        axisym_point_stress_strain(&[dur_dr, dur_dz, duz_dr, duz_dz], ur_q, r_q, 0.0, &st.c6[ci], &eth4, &sr4);
    let vm = crate::solid::von_mises(&s6);
    ([s6[0], s6[1], s6[2], s6[3]], vm)
}

/// Computes axisymmetric static prestress state and assembles `K_sigma` (`3*n1 x 3*n1`) on `SimplexMesh` (`H3-5`).
pub(crate) fn assemble_axisym_prestress_simplex(
    mesh: &Discretisation,
    spec: &crate::problem::Problem,
    m_az: f64,
    pml_cells: &[bool],
    pml_clamped: &[usize],
) -> Result<AxisymPrestress, String> {
    let (st, _) = axisym_static_assemble_solve_simplex(mesh, spec, true, pml_clamped)?;
    let order = spec.order;
    let n1 = mesh.n_dofs(order);
    let deg = (2 * order + 4).max(6);
    let re = RefElement::new(2, order, deg);
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = 3 * nloc;
    let tol = axis_tolerance(mesh);
    let mut coo = CCoo::new(3 * n1, 3 * n1);
    let (mut dofs, mut full) = (Vec::new(), Vec::new());
    let mut grad = vec![0.0; nloc * 2];
    let mut ke = vec![c(0.0, 0.0); nd * nd];
    let mut max_vm = 0.0_f64;
    let mut check = AxisymPrestressCheck::default();

    for ci in 0..mesh.n_cells() {
        if spec.inactive.contains(&mesh.cell_labels[ci]) || pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        let v = mesh.cell(ci);
        let xs = [mesh.point(v[0] as usize)[0], mesh.point(v[1] as usize)[0], mesh.point(v[2] as usize)[0]];
        if xs.iter().any(|&x| x < -tol) {
            return Err(format!("the mesh of an axisymmetric problem must lie in r >= 0 (cell {ci} crosses the axis)"));
        }
        mesh.cell_dofs(ci, order, &mut dofs);
        ke.fill(c(0.0, 0.0));
        for q in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, q, &mut grad);
            let lam = barycentric(&re, q, order);
            let r = lam[0] * xs[0] + lam[1] * xs[1] + lam[2] * xs[2];
            if r <= 0.0 {
                return Err(format!(
                    "cell {ci} of an axisymmetric problem has no extent in r (all vertices on the axis)"
                ));
            }
            let (sig4, vm) = eval_axisym_cauchy_at_qp(&st, ci, &dofs, &re.n[q], &grad, r, n1);
            max_vm = max_vm.max(vm);
            let w_vol = re.w[q] * geo.vol[ci];
            check.push_qp(w_vol * r, st.sigma_res_raw.get(ci), &st.sigma_res[ci], &sig4);
            axisym_accum_k_sigma_qp(&re.n[q], &grad, nloc, r, w_vol, m_az, &sig4, &mut ke);
        }
        full.clear();
        for k in 0..3 {
            full.extend(dofs.iter().map(|&d| d + k * n1));
        }
        coo.push_block(&full, &full, &ke);
    }
    Ok(AxisymPrestress { k_sigma: coo.to_csr(), max_vm, warnings: check.warnings() })
}

/// Computes axisymmetric static prestress state and assembles `K_sigma` (`3*n1 x 3*n1`) on [`MixedDiscretisation`] (`H3-5`).
pub(crate) fn assemble_axisym_prestress_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    spec: &crate::problem::Problem,
    m_az: f64,
    pml_cells: &[bool],
    pml_clamped: &[usize],
) -> Result<AxisymPrestress, String> {
    let (st, _) = axisym_static_assemble_solve_mixed(mixed, dof_map, spec, true, pml_clamped)?;
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let deg_base = (2 * order + 4).max(6);
    let tol = axis_tolerance_mixed(mixed);
    let mut coo = CCoo::new(3 * n1, 3 * n1);
    let mut full = Vec::new();
    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut grad = Vec::new();
    let mut ke = Vec::new();
    let mut max_vm = 0.0_f64;
    let mut check = AxisymPrestressCheck::default();

    for ci in 0..mixed.n_cells() {
        if spec.inactive.contains(&mixed.cell_labels[ci]) || pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        let nd = 3 * nloc;
        let rule = quad_rule_mixed(ct, if iso.curved { deg_base.max(8) } else { deg_base });
        grad.resize(nloc * 2, 0.0);
        ke.resize(nd * nd, c(0.0, 0.0));
        ke.fill(c(0.0, 0.0));

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            if jg.x[0] < -tol {
                return Err(format!(
                    "the mesh of an axisymmetric problem must lie in r >= 0 (cell {ci} crosses the axis)"
                ));
            }
            if jg.x[0] <= 0.0 {
                return Err(format!(
                    "cell {ci} of an axisymmetric problem has no extent in r (quadrature point at r <= 0)"
                ));
            }
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            for a in 0..nloc {
                let gp = jg.map_grad(dxi[a]);
                grad[a * 2] = gp[0];
                grad[a * 2 + 1] = gp[1];
            }
            let (sig4, vm) = eval_axisym_cauchy_at_qp(&st, ci, cdofs, &vals, &grad, jg.x[0], n1);
            max_vm = max_vm.max(vm);
            let w_vol = wq * jg.det.abs();
            check.push_qp(w_vol * jg.x[0], st.sigma_res_raw.get(ci), &st.sigma_res[ci], &sig4);
            axisym_accum_k_sigma_qp(&vals, &grad, nloc, jg.x[0], w_vol, m_az, &sig4, &mut ke);
        }
        full.clear();
        for k in 0..3 {
            full.extend(cdofs.iter().map(|&d| d + k * n1));
        }
        coo.push_block(&full, &full, &ke);
    }
    Ok(AxisymPrestress { k_sigma: coo.to_csr(), max_vm, warnings: check.warnings() })
}

#[allow(dead_code)]
fn _uses_lagrange_space(_: LagrangeSpace) {}

#[inline]
fn accumulate_axisym_piezo_energy_qp(
    nloc: usize,
    mat: &PiezoCellMat,
    beta: C,
    inv_r: f64,
    w_rda: f64,
    vals: &[f64],
    gr_gz: &[(f64, f64)],
    u_cell: &[C],
    p_cell: &[C],
) -> (f64, f64) {
    let mut ue = 0.0;
    let mut ud = 0.0;
    if mat.mech_active {
        // rows: 0 rr, 1 zz, 2 tt, 3 rz, 4 zt, 5 rt ; comp 0 u_r, 1 u_z, 2 u_t
        let mut s = [c(0.0, 0.0); 6];
        for a in 0..nloc {
            let (gr, gz) = gr_gz[a];
            let nv = vals[a];
            let ur = u_cell[a];
            let uz = u_cell[nloc + a];
            let ut = u_cell[2 * nloc + a];
            s[0] += ur * gr;
            s[1] += uz * gz;
            s[2] += ur * (inv_r * nv) + ut * (beta * nv);
            s[3] += ur * gz + uz * gr;
            s[4] += ut * gz + uz * (beta * nv);
            s[5] += ut * (gr - inv_r * nv) + ur * (beta * nv);
        }
        for i in 0..6 {
            let mut cs = c(0.0, 0.0);
            for j in 0..6 {
                cs += s[j] * mat.c6[i][j];
            }
            ue += 0.5 * (s[i].conj() * cs).re;
        }
    }
    if mat.elec_active {
        let mut gp = [c(0.0, 0.0); 3];
        for a in 0..nloc {
            let (gr, gz) = gr_gz[a];
            let pa = p_cell[a];
            gp[0] += pa * gr;
            gp[1] += pa * gz;
            gp[2] += pa * (beta * vals[a]);
        }
        for i in 0..3 {
            let mut ep = c(0.0, 0.0);
            for j in 0..3 {
                ep += gp[j] * mat.eps_re[i][j];
            }
            ud += 0.5 * (gp[i].conj() * ep).re;
        }
    }
    (w_rda * ue, w_rda * ud)
}

/// Computes per-mode `(U_e, U_d)` elastic and dielectric energies over non-PML cells for
/// 4-block `(u_r, u_z, u_theta, phi)` axisymmetric piezoelectric modes.
pub(crate) fn piezo_mode_energies_simplex(
    mesh: &Discretisation,
    mats: &[PiezoCellMat],
    pml_cells: &[bool],
    order: usize,
    m: f64,
    vectors: &[Vec<C>],
) -> Vec<(f64, f64)> {
    let n1 = mesh.n_dofs(order);
    let re = RefElement::new(2, order, if order > 1 { 2 * order } else { 2 });
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let beta = c(0.0, m);
    let mut grad = vec![0.0; nloc * 2];
    let mut gr_gz = vec![(0.0, 0.0); nloc];
    let mut dofs = Vec::new();
    let mut u_cell = vec![c(0.0, 0.0); 3 * nloc];
    let mut p_cell = vec![c(0.0, 0.0); nloc];
    let mut out = vec![(0.0, 0.0); vectors.len()];

    for ci in 0..mesh.n_cells() {
        if pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        let mat = &mats[ci];
        if !mat.mech_active && !mat.elec_active {
            continue;
        }
        mesh.cell_dofs(ci, order, &mut dofs);
        let v = mesh.cell(ci);
        let r0 = mesh.point(v[0] as usize)[0];
        let r1 = mesh.point(v[1] as usize)[0];
        let r2 = mesh.point(v[2] as usize)[0];
        let vol = geo.vol[ci];
        for qp in 0..re.w.len() {
            shape_gradients(&re, &geo, ci, qp, &mut grad);
            let lam = barycentric(&re, qp, order);
            let rq = (lam[0] * r0 + lam[1] * r1 + lam[2] * r2).max(1e-30);
            let inv_r = if rq > 1e-18 { 1.0 / rq } else { 0.0 };
            for a in 0..nloc {
                gr_gz[a] = (grad[a * 2], grad[a * 2 + 1]);
            }
            let w_rda = re.w[qp] * vol * rq;
            for (mi, vec_m) in vectors.iter().enumerate() {
                for a in 0..nloc {
                    let gd = dofs[a];
                    u_cell[a] = vec_m[gd];
                    u_cell[nloc + a] = vec_m[n1 + gd];
                    u_cell[2 * nloc + a] = vec_m[2 * n1 + gd];
                    p_cell[a] = vec_m[3 * n1 + gd];
                }
                let (de, dd) = accumulate_axisym_piezo_energy_qp(
                    nloc, mat, beta, inv_r, w_rda, &re.n[qp], &gr_gz, &u_cell, &p_cell,
                );
                out[mi].0 += de;
                out[mi].1 += dd;
            }
        }
    }
    out
}

/// Native mixed-cell version of [`piezo_mode_energies_simplex`].
pub(crate) fn piezo_mode_energies_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    mats: &[PiezoCellMat],
    pml_cells: &[bool],
    m: f64,
    vectors: &[Vec<C>],
) -> Vec<(f64, f64)> {
    let space = dof_map.space;
    let order = space.order();
    let n1 = dof_map.n_dofs;
    let beta = c(0.0, m);
    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut gr_gz = Vec::new();
    let mut u_cell = Vec::new();
    let mut p_cell = Vec::new();
    let mut out = vec![(0.0, 0.0); vectors.len()];

    for ci in 0..mixed.n_cells() {
        if pml_cells.get(ci).copied().unwrap_or(false) {
            continue;
        }
        let mat = &mats[ci];
        if !mat.mech_active && !mat.elec_active {
            continue;
        }
        let ct = mixed.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(mixed, ci);
        let deg = if iso.curved { 2 * order + 2 } else { 2 * order + 1 };
        let rule = quad_rule_mixed(ct, deg);
        let cdofs = dof_map.cell_dofs(ci);
        let nloc = cdofs.len();
        gr_gz.resize(nloc, (0.0, 0.0));
        u_cell.resize(3 * nloc, c(0.0, 0.0));
        p_cell.resize(nloc, c(0.0, 0.0));

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let rq = jg.x[0].max(1e-30);
            let inv_r = if rq > 1e-18 { 1.0 / rq } else { 0.0 };
            for a in 0..nloc {
                let gp = jg.map_grad(dxi[a]);
                gr_gz[a] = (gp[0], gp[1]);
            }
            let w_rda = wq * jg.det.abs() * rq;
            for (mi, vec_m) in vectors.iter().enumerate() {
                for a in 0..nloc {
                    let gd = cdofs[a];
                    u_cell[a] = vec_m[gd];
                    u_cell[nloc + a] = vec_m[n1 + gd];
                    u_cell[2 * nloc + a] = vec_m[2 * n1 + gd];
                    p_cell[a] = vec_m[3 * n1 + gd];
                }
                let (de, dd) =
                    accumulate_axisym_piezo_energy_qp(nloc, mat, beta, inv_r, w_rda, &vals, &gr_gz, &u_cell, &p_cell);
                out[mi].0 += de;
                out[mi].1 += dd;
            }
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::material::piezo_e_global;
    use femcore::section::{plane_piezo_e, plane_piezo_e_textbook};

    #[test]
    fn axisym_rotational_invariance_checks_6mm_vs_3m() {
        // Wurtzite 6mm AlN (c-axis along z): plane_piezo_e_textbook matches plane_piezo_e
        let e_aln_tb =
            [[0.0, 0.0, 0.0, 0.0, -0.48, 0.0], [0.0, 0.0, 0.0, -0.48, 0.0, 0.0], [-0.58, -0.58, 1.55, 0.0, 0.0, 0.0]];
        let e_aln_plane = plane_piezo_e_textbook(&e_aln_tb);
        assert_eq!(e_aln_plane, plane_piezo_e(&piezo_e_global(&e_aln_tb, [0.0; 3]), 2));

        let e_aln_avg = average_piezo_about_axis(&e_aln_plane, 1, 16);
        let flat = |m: &[[f64; 6]; 3]| -> Vec<f64> { m.iter().flat_map(|r| r.iter().copied()).collect() };
        assert!(rel_frob_diff(&flat(&e_aln_plane), &flat(&e_aln_avg)) < 1e-13);

        // Tilted AlN by 30 deg breaks axial symmetry (> 5%)
        let e_tilted = plane_piezo_e(&piezo_e_global(&e_aln_tb, [0.0, 30.0, 0.0]), 2);
        let e_tilted_avg = average_piezo_about_axis(&e_tilted, 1, 16);
        assert!(rel_frob_diff(&flat(&e_tilted), &flat(&e_tilted_avg)) > 0.05);

        // Trigonal 3m LiNbO3 has e22 != 0 (3-fold term vanishes under azimuthal averaging -> > 5%)
        let e_ln_tb =
            [[0.0, 0.0, 0.0, 0.0, 3.69, -2.42], [-2.42, 2.42, 0.0, 3.69, 0.0, 0.0], [0.23, 0.23, 1.33, 0.0, 0.0, 0.0]];
        let e_ln_plane = plane_piezo_e_textbook(&e_ln_tb);
        let e_ln_avg = average_piezo_about_axis(&e_ln_plane, 1, 16);
        assert!(rel_frob_diff(&flat(&e_ln_plane), &flat(&e_ln_avg)) > 0.05);
    }
}
