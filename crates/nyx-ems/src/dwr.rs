// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Goal-oriented Dual-Weighted Residual (DWR) error estimators for 3D `nyx-ems` cavity and
//! driven studies including complex-stretched PML domains (`ADR 0152`).

use crate::cavity::{basis3_keyed, safe_curved_jacobian, EmwAssembly, EmwSolve, Ned3};
use crate::driven::DrivenAssembly;
use crate::mixed_ops::{c3_mul_vec, simplex_cell_materials_3d, EmPmlTable, C3};
use crate::modes::C0;
use crate::problem::Problem;
use femcore::adapt::dwr::recover_spr_complex_with_groups;
use femcore::fem::{geometry, quad_rule, CurvedTet};
use femcore::linalg::csr::{c, CCsr, C};
use femcore::linalg::driver::DirectSolver;
use femcore::linalg::sens::left_eigenvector;
use nyx_physics::{CellErrorIndicator, Discretisation};
use std::collections::BTreeMap;
use std::f64::consts::PI;

#[inline]
fn f64_sig(v: f64) -> u32 {
    if v.abs() <= 1e-30 {
        0
    } else {
        (v as f32).to_bits()
    }
}

fn ems_spr_cell_groups(mesh: &Discretisation, eps_0: &[C3], mu_inv_0: &[C3], pml_cells: &[bool]) -> Vec<i32> {
    let nc = mesh.n_cells();
    let mut groups = Vec::with_capacity(nc);
    let mut pml_map: BTreeMap<i32, i32> = BTreeMap::new();
    let mut next_neg = -1i32;
    let mut mat_map: BTreeMap<[u32; 36], i32> = BTreeMap::new();
    let mut next_pos = 1i32;
    for ci in 0..nc {
        if pml_cells[ci] {
            let lbl = mesh.cell_labels[ci];
            let id = *pml_map.entry(lbl).or_insert_with(|| {
                let cur = next_neg;
                next_neg -= 1;
                cur
            });
            groups.push(id);
        } else {
            let mut key = [0u32; 36];
            for i in 0..3 {
                for j in 0..3 {
                    let idx = i * 3 + j;
                    key[idx] = f64_sig(eps_0[ci][i][j].re);
                    key[9 + idx] = f64_sig(eps_0[ci][i][j].im);
                    key[18 + idx] = f64_sig(mu_inv_0[ci][i][j].re);
                    key[27 + idx] = f64_sig(mu_inv_0[ci][i][j].im);
                }
            }
            let id = *mat_map.entry(key).or_insert_with(|| {
                let cur = next_pos;
                next_pos += 1;
                cur
            });
            groups.push(id);
        }
    }
    groups
}

#[inline]
fn inv_c3(m: &C3) -> Result<C3, String> {
    let a00 = m[0][0];
    let a01 = m[0][1];
    let a02 = m[0][2];
    let a10 = m[1][0];
    let a11 = m[1][1];
    let a12 = m[1][2];
    let a20 = m[2][0];
    let a21 = m[2][1];
    let a22 = m[2][2];

    let c00 = a11 * a22 - a12 * a21;
    let c01 = -(a10 * a22 - a12 * a20);
    let c02 = a10 * a21 - a11 * a20;
    let c10 = -(a01 * a22 - a02 * a21);
    let c11 = a00 * a22 - a02 * a20;
    let c12 = -(a00 * a21 - a01 * a20);
    let c20 = a01 * a12 - a02 * a11;
    let c21 = -(a00 * a12 - a02 * a10);
    let c22 = a00 * a11 - a01 * a10;

    let det = a00 * c00 + a01 * c01 + a02 * c02;
    if det.norm() <= 1e-300 {
        return Err("singular 3x3 complex constitutive tensor in DWR estimator".into());
    }
    let id = c(1.0, 0.0) / det;
    Ok([[c00 * id, c10 * id, c20 * id], [c01 * id, c11 * id, c21 * id], [c02 * id, c12 * id, c22 * id]])
}

#[inline]
fn cdot(a: &[C; 3], b: &[C; 3]) -> C {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn eval_cell_e_and_curl(
    mesh: &Discretisation,
    geo: &femcore::fem::Geometry,
    ned: &Ned3,
    order: usize,
    ci: usize,
    lam: &[f64; 4],
    gs: &[[f64; 3]; 4],
    gid: &[(u32, u32); 4],
    curved: Option<&CurvedTet>,
    x_full: &[C],
    w_buf: &mut Vec<[f64; 3]>,
    cu_buf: &mut Vec<[f64; 3]>,
) -> ([f64; 3], [C; 3], [C; 3]) {
    let nb = ned.nb();
    match curved {
        Some(ct) => {
            let gq = safe_curved_jacobian(ct, lam, gs);
            basis3_keyed(order, lam, &gq, gid, w_buf, cu_buf);
        }
        None => basis3_keyed(order, lam, gs, gid, w_buf, cu_buf),
    }
    let cdofs = ned.cell_dofs(ci);
    let mut e = [c(0.0, 0.0); 3];
    let mut cu = [c(0.0, 0.0); 3];
    for s in 0..nb {
        let coef = x_full[cdofs[s] as usize];
        for k in 0..3 {
            e[k] += coef * w_buf[s][k];
            cu[k] += coef * cu_buf[s][k];
        }
    }
    let mut pos = [0.0; 3];
    match curved {
        Some(ct) => pos = ct.position(lam),
        None => {
            let v = mesh.cell(ci);
            for a in 0..4 {
                let pt = mesh.point(v[a] as usize);
                for k in 0..3 {
                    pos[k] += lam[a] * pt[k];
                }
            }
        }
    }
    let _ = geo;
    (pos, e, cu)
}

fn select_physical_cavity_mode(
    mesh: &Discretisation,
    asm: &EmwAssembly,
    solved: &EmwSolve,
) -> Result<(usize, C, Vec<C>), String> {
    if solved.freqs.is_empty() {
        return Err("compute_ems_cavity_dwr_indicator: no converged cavity modes".into());
    }
    let any_pml = asm.pml_cells.iter().any(|&p| p);
    let nc = mesh.n_cells();
    let geo = geometry(mesh);
    let (mut w_buf, mut cu_buf) = (Vec::new(), Vec::new());

    let mut best_phys: Option<(usize, C, Vec<C>, f64)> = None;
    let mut best_fb: Option<(usize, C, Vec<C>, f64)> = None;

    for &(fz, vec_idx) in &solved.freqs {
        let x_full = asm.red.expand(&solved.vectors[vec_idx]);
        let pml_frac = if any_pml {
            let mut ep = 0.0_f64;
            let mut etot = 0.0_f64;
            let lam = [0.25, 0.25, 0.25, 0.25];
            let mut gs = [[0.0; 3]; 4];
            for ci in 0..nc {
                for b in 0..4 {
                    for k in 0..3 {
                        gs[b][k] = geo.g[ci * 12 + b * 3 + k];
                    }
                }
                let gid = asm.ned.key_pairs(mesh, ci);
                let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
                let (_, e, _) = eval_cell_e_and_curl(
                    mesh,
                    &geo,
                    &asm.ned,
                    asm.order,
                    ci,
                    &lam,
                    &gs,
                    &gid,
                    curved.as_ref(),
                    &x_full,
                    &mut w_buf,
                    &mut cu_buf,
                );
                let n2 = (e[0].norm_sqr() + e[1].norm_sqr() + e[2].norm_sqr()) * geo.vol[ci].abs();
                etot += n2;
                if asm.pml_cells[ci] {
                    ep += n2;
                }
            }
            if etot > 0.0 {
                (ep / etot).clamp(0.0, 1.0)
            } else {
                0.0
            }
        } else {
            0.0
        };
        let dist = if asm.f_search > 0.0 { (fz.re - asm.f_search).abs() } else { fz.re.abs() };
        if pml_frac < 0.25 && best_phys.as_ref().is_none_or(|(_, _, _, bd)| dist < *bd) {
            best_phys = Some((vec_idx, fz, x_full.clone(), dist));
        }
        if best_fb.as_ref().is_none_or(|(_, _, _, blf)| pml_frac < *blf) {
            best_fb = Some((vec_idx, fz, x_full, pml_frac));
        }
    }
    let (v_idx, fz, x_full, _) = best_phys.or(best_fb).ok_or("no modes available")?;
    Ok((v_idx, fz, x_full))
}

fn eval_3d_dwr_primal_dual(
    mesh: &Discretisation,
    problem: &Problem,
    ned: &Ned3,
    order: usize,
    pml_cells: &[bool],
    f_ref_pml: f64,
    x_full: &[C],
    w_full_opt: Option<&[C]>,
    coeff_mass_or_k0sq: C,
) -> Result<Vec<C>, String> {
    let nc = mesh.n_cells();
    let geo = geometry(mesh);
    let (eps_0, mu_inv_0) = simplex_cell_materials_3d(mesh, problem)?;
    let pml_table = EmPmlTable::from_simplex(mesh, &problem.materials, f_ref_pml.max(1.0), true, false);
    let two_fields = w_full_opt.is_some();
    let n_comp = if two_fields { 12usize } else { 6usize };

    let qr_spr = quad_rule(3, if order == 1 { 1 } else { 2 });
    let (mut w_buf, mut cu_buf) = (Vec::new(), Vec::new());

    let mut offsets = Vec::with_capacity(nc + 1);
    let mut sample_pos = Vec::with_capacity(nc * qr_spr.w.len());
    let mut sample_w = Vec::with_capacity(nc * qr_spr.w.len());
    let mut sample_vals = Vec::with_capacity(nc * qr_spr.w.len() * n_comp);
    offsets.push(0);

    for ci in 0..nc {
        let mut gs = [[0.0; 3]; 4];
        for b in 0..4 {
            for k in 0..3 {
                gs[b][k] = geo.g[ci * 12 + b * 3 + k];
            }
        }
        let gid = ned.key_pairs(mesh, ci);
        let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
        let vol = geo.vol[ci].abs().max(1e-300);

        for (q, l) in qr_spr.lam.iter().enumerate() {
            let lam = [l[0], l[1], l[2], l[3]];
            let (pos, e_x, cu_x) = eval_cell_e_and_curl(
                mesh,
                &geo,
                ned,
                order,
                ci,
                &lam,
                &gs,
                &gid,
                curved.as_ref(),
                x_full,
                &mut w_buf,
                &mut cu_buf,
            );
            let (eps_eff, mu_inv_eff) = pml_table.eval_3d(ci, eps_0[ci], mu_inv_0[ci], pos);
            let h_x = c3_mul_vec(&mu_inv_eff, cu_x);
            let d_x = c3_mul_vec(&eps_eff, e_x);
            sample_pos.push(pos);
            sample_w.push((vol * qr_spr.w[q]).max(1e-300));
            sample_vals.extend_from_slice(&h_x);
            sample_vals.extend_from_slice(&d_x);

            if let Some(w_full) = w_full_opt {
                let (_, e_w, cu_w) = eval_cell_e_and_curl(
                    mesh,
                    &geo,
                    ned,
                    order,
                    ci,
                    &lam,
                    &gs,
                    &gid,
                    curved.as_ref(),
                    w_full,
                    &mut w_buf,
                    &mut cu_buf,
                );
                let h_w = c3_mul_vec(&mu_inv_eff, cu_w);
                let d_w = c3_mul_vec(&eps_eff, e_w);
                sample_vals.extend_from_slice(&h_w);
                sample_vals.extend_from_slice(&d_w);
            }
        }
        offsets.push(sample_pos.len());
    }

    let cell_groups = ems_spr_cell_groups(mesh, &eps_0, &mu_inv_0, pml_cells);
    let rec = recover_spr_complex_with_groups(
        mesh,
        &cell_groups,
        order,
        n_comp,
        &offsets,
        &sample_pos,
        &sample_w,
        &sample_vals,
    )?;

    let qr_int = quad_rule(3, 2 * order + 2);
    let mut rec_q = vec![c(0.0, 0.0); n_comp];
    let mut cell_residuals = vec![c(0.0, 0.0); nc];

    for ci in 0..nc {
        let mut gs = [[0.0; 3]; 4];
        for b in 0..4 {
            for k in 0..3 {
                gs[b][k] = geo.g[ci * 12 + b * 3 + k];
            }
        }
        let gid = ned.key_pairs(mesh, ci);
        let curved = mesh.cell_is_curved(ci).then(|| CurvedTet::new(mesh.cell_geometry_nodes(ci)));
        let vol = geo.vol[ci].abs();
        let mut acc_k = c(0.0, 0.0);

        for (q, l) in qr_int.lam.iter().enumerate() {
            let lam = [l[0], l[1], l[2], l[3]];
            let (pos, e_x, cu_x) = eval_cell_e_and_curl(
                mesh,
                &geo,
                ned,
                order,
                ci,
                &lam,
                &gs,
                &gid,
                curved.as_ref(),
                x_full,
                &mut w_buf,
                &mut cu_buf,
            );
            let (eps_eff, mu_inv_eff) = pml_table.eval_3d(ci, eps_0[ci], mu_inv_0[ci], pos);
            let eps_inv_eff = inv_c3(&eps_eff)?;
            let mu_eff = inv_c3(&mu_inv_eff)?;
            let h_x = c3_mul_vec(&mu_inv_eff, cu_x);
            let d_x = c3_mul_vec(&eps_eff, e_x);

            rec.eval_into(ci, &lam, &mut rec_q);
            let dh_x = [rec_q[0] - h_x[0], rec_q[1] - h_x[1], rec_q[2] - h_x[2]];
            let dd_x = [rec_q[3] - d_x[0], rec_q[4] - d_x[1], rec_q[5] - d_x[2]];

            let (dh_w, dd_w) = if let Some(w_full) = w_full_opt {
                let (_, e_w, cu_w) = eval_cell_e_and_curl(
                    mesh,
                    &geo,
                    ned,
                    order,
                    ci,
                    &lam,
                    &gs,
                    &gid,
                    curved.as_ref(),
                    w_full,
                    &mut w_buf,
                    &mut cu_buf,
                );
                let h_w = c3_mul_vec(&mu_inv_eff, cu_w);
                let d_w = c3_mul_vec(&eps_eff, e_w);
                (
                    [rec_q[6] - h_w[0], rec_q[7] - h_w[1], rec_q[8] - h_w[2]],
                    [rec_q[9] - d_w[0], rec_q[10] - d_w[1], rec_q[11] - d_w[2]],
                )
            } else {
                (dh_x, dd_x)
            };

            let mu_dh = c3_mul_vec(&mu_eff, dh_x);
            let ei_dd = c3_mul_vec(&eps_inv_eff, dd_x);
            let w_q = if let Some(ref ct) = curved {
                let dj = ct.jacobian(&lam).1.abs();
                let vc = if dj.is_finite() && dj > 0.0 { dj / 6.0 } else { vol };
                qr_int.w[q] * vc
            } else {
                qr_int.w[q] * vol
            };
            let integrand = cdot(&dh_w, &mu_dh) - coeff_mass_or_k0sq * cdot(&dd_w, &ei_dd);
            acc_k += integrand * w_q;
        }
        let _ = pml_cells[ci];
        cell_residuals[ci] = acc_k;
    }

    Ok(cell_residuals)
}

/// Evaluates goal-oriented DWR cellwise error indicator for `ems` `cavity` (including PML cells)
/// using same-domain SPR `(p+1)` recovery of $(\mathbf{H}, \mathbf{D})$.
pub fn compute_ems_cavity_dwr_indicator(
    mesh: &Discretisation,
    problem: &Problem,
    asm: &EmwAssembly,
    solved: &EmwSolve,
    goal: &str,
) -> Result<CellErrorIndicator, String> {
    let (vec_idx, f_h, x_full) = select_physical_cavity_mode(mesh, asm, solved)?;
    let x_red = &solved.vectors[vec_idx];
    let k0_h = (2.0 * PI * f_h) / C0;
    let lambda_k0 = k0_h * k0_h;

    let w_red_opt = if asm.is_non_symmetric {
        let y_l = left_eigenvector(&asm.kc, Some(&asm.mc), lambda_k0, x_red, 4)
            .map_err(|e| format!("cavity DWR left eigenvector failed: {e}"))?;
        let w_conj: Vec<C> = y_l.into_iter().map(|z| z.conj()).collect();
        Some(w_conj)
    } else {
        None
    };
    let w_red = w_red_opt.as_deref().unwrap_or(x_red);
    let w_full_opt = w_red_opt.as_ref().map(|wr| asm.red.expand(wr));

    let mx = asm.mc.matvec(x_red);
    let m_tot: C = w_red.iter().zip(&mx).map(|(&wi, &mxi)| wi * mxi).sum();
    if m_tot.norm() <= 1e-300 {
        return Err("compute_ems_cavity_dwr_indicator: zero modal mass norm".into());
    }

    let cell_res = eval_3d_dwr_primal_dual(
        mesh,
        problem,
        &asm.ned,
        asm.order,
        &asm.pml_cells,
        asm.f0,
        &x_full,
        w_full_opt.as_deref(),
        lambda_k0,
    )?;

    let any_pml = asm.pml_cells.iter().any(|&p| p);
    let two_pi = 2.0 * PI;
    let denom_df = (c(2.0 * two_pi * two_pi / (C0 * C0), 0.0) * f_h).max_norm_guard();
    let want_q = matches!(goal, "q_factor" | "anchor_loss")
        || (goal == "auto" && any_pml && f_h.im.abs() > 1e-12 * f_h.re.abs().max(1.0));

    let nc = mesh.n_cells();
    let mut delta_j = vec![0.0_f64; nc];
    let mut eta = vec![0.0_f64; nc];
    let mut eta_pml = 0.0_f64;
    let mut eta_all = 0.0_f64;
    for ci in 0..nc {
        let dlam_k = -cell_res[ci] / m_tot;
        let df_k = dlam_k / denom_df;
        let dj = if want_q && f_h.im.abs() > 1e-30 * f_h.re.abs().max(1.0) {
            let sgn = if f_h.im >= 0.0 { 1.0 } else { -1.0 };
            let fim = f_h.im.abs();
            df_k.re / (2.0 * fim) - sgn * (f_h.re / (2.0 * fim * fim)) * df_k.im
        } else {
            df_k.re
        };
        delta_j[ci] = dj;
        let ae = dj.abs();
        eta[ci] = ae;
        eta_all += ae;
        if asm.pml_cells[ci] {
            eta_pml += ae;
        }
    }

    let pml_share = if eta_all > 0.0 { (eta_pml / eta_all).clamp(0.0, 1.0) } else { 0.0 };
    let ind = CellErrorIndicator {
        eta,
        goal: goal.to_string(),
        est_error: delta_j.iter().sum(),
        includes_pml: any_pml,
        pml_share,
    };
    ind.validate_finite().map_err(|e| e.to_string())?;
    Ok(ind)
}

trait CMaxNormGuard {
    fn max_norm_guard(self) -> Self;
}

impl CMaxNormGuard for C {
    fn max_norm_guard(self) -> Self {
        if self.norm() > 1e-30 {
            self
        } else {
            c(1e-30, 0.0)
        }
    }
}

fn solve_complex_transpose_adjoint(a_mat: &CCsr, rhs: &[C]) -> Result<Vec<C>, String> {
    let n = a_mat.nrows();
    if n == 0 {
        return Ok(Vec::new());
    }
    let a_t = a_mat.transpose();
    let solver = DirectSolver::new_general_lu(&a_t)?;
    let mut sol = solver.try_solve(rhs)?;
    let ax = a_t.matvec(&sol);
    let res: Vec<C> = rhs.iter().zip(&ax).map(|(&r, &v)| r - v).collect();
    let dx = solver.try_solve(&res)?;
    for (s, &d) in sol.iter_mut().zip(&dx) {
        *s += d;
    }
    Ok(sol)
}

/// Evaluates goal-oriented DWR cellwise error indicator for `ems` `driven` (including PML cells)
/// at frequency `freq_hz` (`in_port = 0`, goal `"s21"` / `"energy"` / `"auto"`).
pub fn compute_ems_driven_dwr_indicator(
    mesh: &Discretisation,
    problem: &Problem,
    asm: &DrivenAssembly,
    freq_hz: f64,
    x_red: &[C],
    goal: &str,
) -> Result<CellErrorIndicator, String> {
    let omega = 2.0 * PI * freq_hz;
    let k0 = omega / C0;
    let k0_sq = c(k0 * k0, 0.0);

    let nred = asm.nred;
    let nsys = asm.n_sys();
    let x_red_fem = &x_red[..nred.min(x_red.len())];
    let mut g_hat = vec![c(0.0, 0.0); nsys];
    let want_energy = matches!(goal, "energy" | "field_power") || asm.ports.is_empty();
    if want_energy {
        let zero_c3: C3 = [[c(0.0, 0.0); 3]; 3];
        let mut eps_re = vec![zero_c3; mesh.n_cells()];
        let zero_mui = vec![zero_c3; mesh.n_cells()];
        let (eps_cells, _) = simplex_cell_materials_3d(mesh, problem)?;
        for ci in 0..mesh.n_cells() {
            if !asm.pml_cells[ci] {
                for a in 0..3 {
                    for b in 0..3 {
                        eps_re[ci][a][b] = c(eps_cells[ci][a][b].re, 0.0);
                    }
                }
            }
        }
        let (_, m_full) = crate::cavity::assemble_maxwell_with_pml(mesh, &asm.ned, &eps_re, &zero_mui, None);
        let m_red = femcore::periodic::congruence(&asm.red.prolong(), &m_full);
        let x_conj: Vec<C> = x_red_fem.iter().map(|z| z.conj()).collect();
        let mx = m_red.matvec(&x_conj);
        for (r, (&mxi, &d)) in mx.iter().zip(&asm.d_ruiz[..nred]).enumerate() {
            g_hat[r] = mxi * d;
        }
    } else {
        let in_port = 0usize;
        let out_port = if asm.ports.len() >= 2 { 1usize } else { 0usize };
        let (zw_out, _, _, _) =
            asm.ports[out_port].excitation_coeffs_complex(omega, &asm.waveports, &asm.floquet_ports);
        let inv_sqrt_2z = crate::driven::inv_sqrt_2z_c(zw_out);
        let delta = if out_port == in_port { c(1.0, 0.0) } else { c(0.0, 0.0) };
        let mut y_hat_sys = vec![c(0.0, 0.0); nsys];
        for (r, (&xr, &d)) in x_red_fem.iter().zip(&asm.d_ruiz[..nred]).enumerate() {
            y_hat_sys[r] = xr / d;
        }
        let s_pq = asm.ports[out_port].recv_dot(&y_hat_sys) * inv_sqrt_2z - delta;
        let pre = s_pq.conj() * (inv_sqrt_2z * 2.0);
        match &asm.ports[out_port].c_hat {
            Some((_, recv_v)) => {
                for (r, &rk) in recv_v.iter().enumerate() {
                    g_hat[r] = pre * rk;
                }
            }
            None => {
                for (r, &bk) in asm.ports[out_port].b_hat.iter().enumerate() {
                    g_hat[r] = pre * bk;
                }
            }
        }
    }

    let a_hat = asm.assemble_matrix_at(omega);
    let w_hat = solve_complex_transpose_adjoint(&a_hat, &g_hat)?;
    let w_red: Vec<C> = w_hat.iter().take(nred).zip(&asm.d_ruiz[..nred]).map(|(&wi, &di)| wi * di).collect();

    let x_full = asm.red.expand(x_red_fem);
    let w_full = asm.red.expand(&w_red);
    let cell_res = eval_3d_dwr_primal_dual(
        mesh,
        problem,
        &asm.ned,
        asm.order,
        &asm.pml_cells,
        freq_hz,
        &x_full,
        Some(&w_full),
        k0_sq,
    )?;

    let any_pml = asm.pml_cells.iter().any(|&p| p);
    let nc = mesh.n_cells();
    let mut delta_j = vec![0.0_f64; nc];
    let mut eta = vec![0.0_f64; nc];
    let mut eta_pml = 0.0_f64;
    let mut eta_all = 0.0_f64;
    for ci in 0..nc {
        let dj = cell_res[ci].re;
        delta_j[ci] = dj;
        let ae = dj.abs();
        eta[ci] = ae;
        eta_all += ae;
        if asm.pml_cells[ci] {
            eta_pml += ae;
        }
    }
    let pml_share = if eta_all > 0.0 { (eta_pml / eta_all).clamp(0.0, 1.0) } else { 0.0 };
    let ind = CellErrorIndicator {
        eta,
        goal: goal.to_string(),
        est_error: delta_j.iter().sum(),
        includes_pml: any_pml,
        pml_share,
    };
    ind.validate_finite().map_err(|e| e.to_string())?;
    Ok(ind)
}
