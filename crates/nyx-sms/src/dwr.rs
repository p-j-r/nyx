// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Goal-oriented Dual-Weighted Residual (DWR) error estimators for `nyx-sms` including
//! curvilinear/Cartesian PML domains (`ADR 0152`).

use crate::axisym::{average_about_axis, axis_tolerance, axis_tolerance_mixed};
use crate::pml::ResolvedPmlDomains;
use crate::problem::{Problem, Study};
use crate::solid::{cell_rho, d_matrix, mixed_cell_rho, mixed_cell_stiffness_skipping};
use femcore::adapt::dwr::{recover_spr_complex_with_groups, recover_spr_complex_with_groups_mixed};
use femcore::fem::{geometry, quad_rule, shape, shape_gradients, RefElement};
use femcore::fem_mixed::{
    cell_measure_mixed, lagrange_nloc, lagrange_shape_into, quad_rules_mixed_table, IsoparametricCell, LagrangeSpace,
};
use femcore::linalg::csr::{c, C};
use femcore::material::M6;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::section::{component_names, plane_stiffness};
use nyx_physics::{CellErrorIndicator, Discretisation, Scalar, SolveResult};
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

fn sms_spr_cell_groups_from_labels(
    cell_labels: &[i32],
    c6: &[M6],
    rho: &[f64],
    pml_cells: &[bool],
    inactive: &[i32],
) -> Vec<i32> {
    let nc = cell_labels.len();
    let mut groups = Vec::with_capacity(nc);
    let mut iso_map: BTreeMap<(bool, i32), i32> = BTreeMap::new();
    let mut next_neg = -1i32;
    let mut mat_map: BTreeMap<([u32; 36], u32), i32> = BTreeMap::new();
    let mut next_pos = 1i32;
    for (ci, &lbl) in cell_labels.iter().enumerate() {
        if pml_cells[ci] || inactive.contains(&lbl) {
            let key = (pml_cells[ci], lbl);
            let id = *iso_map.entry(key).or_insert_with(|| {
                let cur = next_neg;
                next_neg -= 1;
                cur
            });
            groups.push(id);
        } else {
            let mut ck = [0u32; 36];
            for i in 0..6 {
                for j in 0..6 {
                    ck[i * 6 + j] = f64_sig(c6[ci][i][j]);
                }
            }
            let rk = f64_sig(rho[ci]);
            let id = *mat_map.entry((ck, rk)).or_insert_with(|| {
                let cur = next_pos;
                next_pos += 1;
                cur
            });
            groups.push(id);
        }
    }
    groups
}

fn sms_spr_cell_groups(
    mesh: &Discretisation,
    c6: &[M6],
    rho: &[f64],
    pml_cells: &[bool],
    inactive: &[i32],
) -> Vec<i32> {
    sms_spr_cell_groups_from_labels(&mesh.cell_labels, c6, rho, pml_cells, inactive)
}

fn parse_sms_dwr_study(study: &Study) -> Result<(bool, bool, f64, f64), String> {
    match *study {
        Study::AxisymmetricEigenfrequency { azimuthal_order, f_search, .. } => {
            Ok((true, true, azimuthal_order as f64, f_search))
        }
        Study::Modes { wavevector, f_search, .. } => Ok((true, false, wavevector, f_search)),
        Study::Eigenfrequency { f_search, .. } => Ok((false, false, 0.0, f_search)),
        ref other => Err(format!(
            "compute_sms_dwr_indicator supports eigenfrequency/modes/axisymmetric_eigenfrequency, got '{}'",
            other.kind()
        )),
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn cross_section_strain_terms(
    is_axisym: bool,
    m_or_q: f64,
    dual_flip: f64,
    r_eff: f64,
    ist: C,
    ur: C,
    uz: C,
    ut: C,
    du_r: [C; 3],
    du_z: [C; 3],
) -> ([C; 6], [C; 6], [C; 3], [C; 3]) {
    let (inv_r, beta, beta_h) = if is_axisym {
        let ir = ist / r_eff;
        (ir, c(0.0, -m_or_q / r_eff) * ist, c(0.0, m_or_q / r_eff) * ist)
    } else {
        (c(0.0, 0.0), c(0.0, -m_or_q), c(0.0, m_or_q))
    };

    let eps_u = [
        du_r[0],
        du_z[1],
        inv_r * ur + beta * ut,
        du_z[0] + du_r[1],
        du_z[2] + beta * uz,
        du_r[2] - inv_r * ut + beta * ur,
    ];
    let (zu, eps_z) = if m_or_q == 0.0 {
        ([ur, uz, ut], eps_u)
    } else {
        let zr = ur;
        let zz = uz;
        let zt = ut * dual_flip;
        let eps_l = [
            du_r[0],
            du_z[1],
            inv_r * zr + beta_h * zt,
            du_z[0] + du_r[1],
            dual_flip * du_z[2] + beta_h * zz,
            dual_flip * (du_r[2] - inv_r * zt) + beta_h * zr,
        ];
        ([zr, zz, zt], eps_l)
    };
    (eps_u, eps_z, [ur, uz, ut], zu)
}

#[inline]
fn cartesian_voigt_strain(d: usize, g_mat: [[C; 3]; 3]) -> [C; 6] {
    if d == 2 {
        [g_mat[0][0], g_mat[1][1], g_mat[0][1] + g_mat[1][0], c(0.0, 0.0), c(0.0, 0.0), c(0.0, 0.0)]
    } else {
        [
            g_mat[0][0],
            g_mat[1][1],
            g_mat[2][2],
            g_mat[0][1] + g_mat[1][0],
            g_mat[1][2] + g_mat[2][1],
            g_mat[0][2] + g_mat[2][0],
        ]
    }
}

fn finalize_dwr_indicator(
    a_err_cells: &[C],
    m_tot: C,
    denom_df: C,
    goal: &str,
    any_pml: bool,
    f_h: C,
    pml_cells: &[bool],
) -> Result<CellErrorIndicator, String> {
    if m_tot.norm() <= 1e-300 {
        return Err("compute_sms_dwr_indicator: zero modal mass norm".into());
    }
    let nc = a_err_cells.len();
    let mut delta_j = vec![0.0_f64; nc];
    let mut eta = vec![0.0_f64; nc];
    let mut eta_pml = 0.0_f64;
    let mut eta_all = 0.0_f64;
    for ci in 0..nc {
        let dlam_k = -a_err_cells[ci] / m_tot;
        let df_k = dlam_k / denom_df;
        let dj = eval_q_or_freq_delta(goal, any_pml, f_h, df_k);
        delta_j[ci] = dj;
        let ae = dj.abs();
        eta[ci] = ae;
        eta_all += ae;
        if pml_cells[ci] {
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

fn extract_layer_fraction(result: &SolveResult, mode_idx: usize) -> f64 {
    let key = format!("layer fraction {}", mode_idx + 1);
    result
        .scalars
        .iter()
        .find_map(|(k, v)| match v {
            Scalar::Num(x) if k == &key => Some(*x),
            _ => None,
        })
        .unwrap_or(0.0)
}

fn select_physical_mode(result: &SolveResult, f_search: f64) -> Result<(usize, C), String> {
    if result.solutions.is_empty() {
        return Err("compute_sms_dwr_indicator: SolveResult has no solutions".into());
    }
    let mode_freq = |j: usize| -> C {
        let sol = &result.solutions[j];
        match sol.eigenvalue {
            Some([fr, fi]) => c(fr, fi),
            None => c(sol.value.unwrap_or(0.0), 0.0),
        }
    };
    let mut best_phys: Option<(usize, C, f64)> = None;
    let mut best_fallback: Option<(usize, C, f64)> = None;
    for j in 0..result.solutions.len() {
        let lf = extract_layer_fraction(result, j);
        let fz = mode_freq(j);
        let dist = if f_search > 0.0 {
            (fz.re - f_search).abs()
        } else if fz.re > 0.0 {
            fz.re
        } else {
            f64::MAX
        };
        if lf < 0.25 && best_phys.is_none_or(|(_, _, bd)| dist < bd) {
            best_phys = Some((j, fz, dist));
        }
        if best_fallback.is_none_or(|(_, _, blf)| lf < blf) {
            best_fallback = Some((j, fz, lf));
        }
    }
    let (idx, fz, _) = best_phys.or(best_fallback).ok_or("no modes available in SolveResult")?;
    Ok((idx, fz))
}

fn read_cell_displacement_vectors(
    result: &SolveResult,
    mode_idx: usize,
    names: &[&str],
    nc: usize,
    nloc: usize,
) -> Result<Vec<Vec<C>>, String> {
    let sol = &result.solutions[mode_idx];
    let mut out = Vec::with_capacity(names.len());
    for &nm in names {
        let cf =
            sol.cell_fields.iter().find(|cf| cf.name == nm).ok_or_else(|| {
                format!("compute_sms_dwr_indicator: missing cell field '{nm}' on mode {}", mode_idx + 1)
            })?;
        if cf.nloc != nloc || cf.re.len() != nc * nloc {
            return Err(format!(
                "cell field '{nm}' shape mismatch: got {} values (nloc={}), expected {} (nloc={nloc})",
                cf.re.len(),
                cf.nloc,
                nc * nloc
            ));
        }
        let vec_c: Vec<C> = if cf.im.len() == cf.re.len() {
            cf.re.iter().zip(&cf.im).map(|(&re, &im)| c(re, im)).collect()
        } else {
            cf.re.iter().map(|&re| c(re, 0.0)).collect()
        };
        out.push(vec_c);
    }
    Ok(out)
}

#[inline]
fn eval_q_or_freq_delta(goal: &str, any_pml: bool, f_h: C, df_k: C) -> f64 {
    let want_q = matches!(goal, "q_factor" | "anchor_loss")
        || (goal == "auto" && any_pml && f_h.im.abs() > 1e-12 * f_h.re.abs().max(1.0));
    if want_q && f_h.im.abs() > 1e-30 * f_h.re.abs().max(1.0) {
        let sgn = if f_h.im >= 0.0 { 1.0 } else { -1.0 };
        let fim = f_h.im.abs();
        df_k.re / (2.0 * fim) - sgn * (f_h.re / (2.0 * fim * fim)) * df_k.im
    } else {
        df_k.re
    }
}

/// Evaluates goal-oriented DWR cellwise error indicator for `nyx-sms` eigenfrequency/waveguide
/// studies (`axisymmetric_eigenfrequency`, `modes`, `eigenfrequency`), including complex-stretched
/// PML domains when present.
pub fn compute_sms_dwr_indicator(
    mesh: &Discretisation,
    problem: &Problem,
    result: &SolveResult,
    goal: &str,
) -> Result<CellErrorIndicator, String> {
    if problem.uses_piezoelectric() {
        return compute_sms_elastic_dwr(mesh, problem, result, goal);
    }
    compute_sms_elastic_dwr(mesh, problem, result, goal)
}

fn compute_sms_elastic_dwr(
    mesh: &Discretisation,
    problem: &Problem,
    result: &SolveResult,
    goal: &str,
) -> Result<CellErrorIndicator, String> {
    let d = mesh.dim;
    let order = problem.order.clamp(1, 2);
    let nc = mesh.n_cells();
    let nloc = mesh.nloc(order);
    let geo = geometry(mesh);

    let (is_cross, is_axisym, m_or_q, f_search) = parse_sms_dwr_study(&problem.study)?;
    if d != 2 && (is_cross || d != 3) {
        return Err(format!("unsupported mesh dim {d} for compute_sms_dwr_indicator"));
    }

    let (mode_idx, f_h) = select_physical_mode(result, f_search)?;
    let two_pi = 2.0 * PI;
    let denom_df = c(2.0 * two_pi * two_pi, 0.0) * f_h;
    if denom_df.norm() <= 1e-30 {
        return Err("compute_sms_dwr_indicator: near-zero modal frequency".into());
    }

    let mut c6 = problem.materials.cell_stiffness_skipping(mesh, &problem.inactive)?;
    let rho = cell_rho(&problem.materials, mesh, &problem.inactive)?;

    let (resolved, pml_cells) = if problem.materials.has_pml() {
        let res = ResolvedPmlDomains::from_simplex(mesh, problem, is_cross && is_axisym, f_search)?;
        let mask: Vec<bool> = (0..nc).map(|ci| res.contains(mesh.cell_labels[ci])).collect();
        (Some(res), mask)
    } else {
        (None, vec![false; nc])
    };
    let any_pml = pml_cells.iter().any(|&b| b);

    if is_cross {
        c6 = c6.iter().map(|c| plane_stiffness(c, 2)).collect();
        if is_axisym {
            for m in &mut c6 {
                *m = average_about_axis(m, 1, 16);
            }
        }
        let cell_groups = sms_spr_cell_groups(mesh, &c6, &rho, &pml_cells, &problem.inactive);
        let u_comps = read_cell_displacement_vectors(result, mode_idx, &["ux", "uz", "uy"], nc, nloc)?;
        let tol = if is_axisym { axis_tolerance(mesh) } else { 0.0 };
        let dual_flip = if m_or_q != 0.0 { -1.0 } else { 1.0 };
        let n_comp = if m_or_q != 0.0 { 12usize } else { 6usize };

        let qr_spr = quad_rule(2, if order == 1 { 1 } else { 2 });
        let re_spr = RefElement::new(2, order, if order == 1 { 1 } else { 2 });
        let mut grad = vec![0.0; nloc * 2];

        let mut offsets = Vec::with_capacity(nc + 1);
        let mut sample_pos = Vec::with_capacity(nc * qr_spr.w.len());
        let mut sample_w = Vec::with_capacity(nc * qr_spr.w.len());
        let mut sample_vals = Vec::with_capacity(nc * qr_spr.w.len() * n_comp);
        offsets.push(0);

        let eval_strain = |ci: usize,
                           lam: &[f64],
                           vals: &[f64],
                           grad_ref: &[f64]|
         -> Result<([f64; 3], C, C, C, [C; 6], [C; 6], [C; 3], [C; 3]), String> {
            let v = mesh.cell(ci);
            let p0 = mesh.point(v[0] as usize);
            let p1 = mesh.point(v[1] as usize);
            let p2 = mesh.point(v[2] as usize);
            let r = lam[0] * p0[0] + lam[1] * p1[0] + lam[2] * p2[0];
            let z = lam[0] * p0[1] + lam[1] * p1[1] + lam[2] * p2[1];
            if is_axisym && r < -tol {
                return Err(format!("axisymmetric cell {ci} crosses r = 0"));
            }
            let r_eff = if is_axisym { r.max(1e-30) } else { 1.0 };

            let (gr_gz, ist, jac_det, loss) = if let Some(ref res) = resolved {
                let (jac, loss) = res.eval_jacobian(mesh.cell_labels[ci], [r, 0.0, z], 2, is_axisym);
                let mut gg = vec![(c(0.0, 0.0), c(0.0, 0.0)); nloc];
                for a in 0..nloc {
                    let (dr, dz) = (grad_ref[a * 2], grad_ref[a * 2 + 1]);
                    gg[a] = (jac.j_inv[0][0] * dr + jac.j_inv[1][0] * dz, jac.j_inv[0][1] * dr + jac.j_inv[1][1] * dz);
                }
                (gg, c(1.0, 0.0) / jac.s_theta, jac.det, loss)
            } else {
                let mut gg = vec![(c(0.0, 0.0), c(0.0, 0.0)); nloc];
                for a in 0..nloc {
                    gg[a] = (c(grad_ref[a * 2], 0.0), c(grad_ref[a * 2 + 1], 0.0));
                }
                (gg, c(1.0, 0.0), c(1.0, 0.0), c(1.0, 0.0))
            };

            let cell_off = ci * nloc;
            let mut ur = c(0.0, 0.0);
            let mut uz = c(0.0, 0.0);
            let mut ut = c(0.0, 0.0);
            let (mut du_r, mut du_z) = ([c(0.0, 0.0); 3], [c(0.0, 0.0); 3]);
            for a in 0..nloc {
                let ux_a = u_comps[0][cell_off + a];
                let uz_a = u_comps[1][cell_off + a];
                let ut_a = u_comps[2][cell_off + a];
                let nv = vals[a];
                ur += ux_a * nv;
                uz += uz_a * nv;
                ut += ut_a * nv;
                let (gx, gz) = gr_gz[a];
                du_r[0] += ux_a * gx;
                du_z[0] += ux_a * gz;
                du_r[1] += uz_a * gx;
                du_z[1] += uz_a * gz;
                du_r[2] += ut_a * gx;
                du_z[2] += ut_a * gz;
            }
            let (eps_u, eps_z, u_vec, z_vec) =
                cross_section_strain_terms(is_axisym, m_or_q, dual_flip, r_eff, ist, ur, uz, ut, du_r, du_z);
            Ok(([r, z, 0.0], c(r_eff, 0.0), jac_det, loss, eps_u, eps_z, u_vec, z_vec))
        };

        for ci in 0..nc {
            let inactive_cell = problem.inactive.contains(&mesh.cell_labels[ci]);
            let v = mesh.cell(ci);
            let p0 = mesh.point(v[0] as usize);
            let p1 = mesh.point(v[1] as usize);
            let p2 = mesh.point(v[2] as usize);
            if inactive_cell {
                let cx = (p0[0] + p1[0] + p2[0]) / 3.0;
                let cz = (p0[1] + p1[1] + p2[1]) / 3.0;
                sample_pos.push([cx, cz, 0.0]);
                sample_w.push(geo.vol[ci].max(1e-300));
                sample_vals.extend(std::iter::repeat_n(c(0.0, 0.0), n_comp));
                offsets.push(sample_pos.len());
                continue;
            }
            for q in 0..qr_spr.w.len() {
                let lam = &qr_spr.lam[q];
                let (vals, _) = shape(lam, order);
                shape_gradients(&re_spr, &geo, ci, q.min(re_spr.w.len() - 1), &mut grad);
                let (pos, _r_c, jac_det, _loss, eps_u, eps_z, _, _) = eval_strain(ci, lam, &vals, &grad)?;
                sample_pos.push(pos);
                sample_w.push((jac_det.norm() * geo.vol[ci] * qr_spr.w[q]).max(1e-300));
                sample_vals.extend_from_slice(&eps_u);
                if n_comp == 12 {
                    sample_vals.extend_from_slice(&eps_z);
                }
            }
            offsets.push(sample_pos.len());
        }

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

        let int_deg = 2 * order + 4;
        let qr_int = quad_rule(2, int_deg);
        let re_int = RefElement::new(2, order, int_deg);
        let mut grad_int = vec![0.0; nloc * 2];
        let mut rec_q = vec![c(0.0, 0.0); n_comp];

        let mut a_err_cells = vec![c(0.0, 0.0); nc];
        let mut m_tot = c(0.0, 0.0);

        for ci in 0..nc {
            if problem.inactive.contains(&mesh.cell_labels[ci]) {
                continue;
            }
            let dm = &c6[ci];
            let vol = geo.vol[ci];
            let mut err_k = c(0.0, 0.0);
            for q in 0..qr_int.w.len() {
                let lam = &qr_int.lam[q];
                let (vals, _) = shape(lam, order);
                shape_gradients(&re_int, &geo, ci, q, &mut grad_int);
                let (_pos, r_c, jac_det, loss, eps_u, eps_z, u_vec, z_vec) = eval_strain(ci, lam, &vals, &grad_int)?;
                rec.eval_into(ci, &lam[..3], &mut rec_q);
                let mut de_u = [c(0.0, 0.0); 6];
                let mut de_z = [c(0.0, 0.0); 6];
                for s in 0..6 {
                    de_u[s] = rec_q[s] - eps_u[s];
                    de_z[s] = if n_comp == 12 { rec_q[6 + s] - eps_z[s] } else { de_u[s] };
                }
                let mut bil = c(0.0, 0.0);
                for s in 0..6 {
                    let mut row_s = c(0.0, 0.0);
                    for t in 0..6 {
                        row_s += de_u[t] * dm[s][t];
                    }
                    bil += de_z[s] * row_s;
                }
                let w_kr = jac_det * loss * r_c * (qr_int.w[q] * vol);
                err_k += w_kr * bil;

                let w_mr = jac_det * r_c * (qr_int.w[q] * vol * rho[ci]);
                m_tot += w_mr * (z_vec[0] * u_vec[0] + z_vec[1] * u_vec[1] + z_vec[2] * u_vec[2]);
            }
            a_err_cells[ci] = err_k;
        }

        return finalize_dwr_indicator(&a_err_cells, m_tot, denom_df, goal, any_pml, f_h, &pml_cells);
    }

    // 2D / 3D Cartesian `Study::Eigenfrequency`
    let ax_names = component_names(d);
    let field_names: Vec<String> = ax_names.iter().map(|ax| format!("u{ax}")).collect();
    let name_refs: Vec<&str> = field_names.iter().map(String::as_str).collect();
    let u_comps = read_cell_displacement_vectors(result, mode_idx, &name_refs, nc, nloc)?;
    let ns = if d == 2 { 3 } else { 6 };
    let dmats: Vec<Vec<f64>> = c6.iter().map(|c_cell| d_matrix(c_cell, d, problem.plane)).collect();

    let qr_spr = quad_rule(d, if order == 1 { 1 } else { 2 });
    let re_spr = RefElement::new(d, order, if order == 1 { 1 } else { 2 });
    let mut grad = vec![0.0; nloc * d];

    let mut offsets = Vec::with_capacity(nc + 1);
    let mut sample_pos = Vec::with_capacity(nc * qr_spr.w.len());
    let mut sample_w = Vec::with_capacity(nc * qr_spr.w.len());
    let mut sample_vals = Vec::with_capacity(nc * qr_spr.w.len() * ns);
    offsets.push(0);

    let eval_cart_strain =
        |ci: usize, lam: &[f64], vals: &[f64], grad_ref: &[f64]| -> ([f64; 3], C, C, [C; 6], [C; 3]) {
            let v = mesh.cell(ci);
            let mut xw = [0.0_f64; 3];
            for a in 0..=d {
                let p = mesh.point(v[a] as usize);
                for k in 0..d {
                    xw[k] += lam[a] * p[k];
                }
            }
            let mut gr = vec![[c(0.0, 0.0); 3]; nloc];
            let (jac_det, loss) = if let Some(ref res) = resolved {
                let x_wafer = if d == 2 { [xw[0], 0.0, xw[1]] } else { xw };
                let (jac, loss) = res.eval_jacobian(mesh.cell_labels[ci], x_wafer, d, false);
                for a in 0..nloc {
                    for i in 0..d {
                        let mut sum = c(0.0, 0.0);
                        for j in 0..d {
                            sum += jac.j_inv[j][i] * grad_ref[a * d + j];
                        }
                        gr[a][i] = sum;
                    }
                }
                (jac.det, loss)
            } else {
                for a in 0..nloc {
                    for i in 0..d {
                        gr[a][i] = c(grad_ref[a * d + i], 0.0);
                    }
                }
                (c(1.0, 0.0), c(1.0, 0.0))
            };

            let off = ci * nloc;
            let mut uv = [c(0.0, 0.0); 3];
            let mut g_mat = [[c(0.0, 0.0); 3]; 3];
            for a in 0..nloc {
                for k in 0..d {
                    let uk = u_comps[k][off + a];
                    uv[k] += uk * vals[a];
                    for j in 0..d {
                        g_mat[k][j] += uk * gr[a][j];
                    }
                }
            }
            let eps = cartesian_voigt_strain(d, g_mat);
            (xw, jac_det, loss, eps, uv)
        };

    for ci in 0..nc {
        if problem.inactive.contains(&mesh.cell_labels[ci]) {
            let v = mesh.cell(ci);
            let mut xw = [0.0_f64; 3];
            let inv = 1.0 / ((d + 1) as f64);
            for a in 0..=d {
                let p = mesh.point(v[a] as usize);
                for k in 0..d {
                    xw[k] += inv * p[k];
                }
            }
            sample_pos.push(xw);
            sample_w.push(geo.vol[ci].max(1e-300));
            sample_vals.extend(std::iter::repeat_n(c(0.0, 0.0), ns));
            offsets.push(sample_pos.len());
            continue;
        }
        for q in 0..qr_spr.w.len() {
            let lam = &qr_spr.lam[q];
            let (vals, _) = shape(lam, order);
            shape_gradients(&re_spr, &geo, ci, q.min(re_spr.w.len() - 1), &mut grad);
            let (pos, jac_det, _, eps, _) = eval_cart_strain(ci, lam, &vals, &grad);
            sample_pos.push(pos);
            sample_w.push((jac_det.norm() * geo.vol[ci] * qr_spr.w[q]).max(1e-300));
            sample_vals.extend_from_slice(&eps[..ns]);
        }
        offsets.push(sample_pos.len());
    }

    let cell_groups = sms_spr_cell_groups(mesh, &c6, &rho, &pml_cells, &problem.inactive);
    let rec =
        recover_spr_complex_with_groups(mesh, &cell_groups, order, ns, &offsets, &sample_pos, &sample_w, &sample_vals)?;

    let int_deg = 2 * order + 2;
    let qr_int = quad_rule(d, int_deg);
    let re_int = RefElement::new(d, order, int_deg);
    let mut grad_int = vec![0.0; nloc * d];
    let mut rec_q = vec![c(0.0, 0.0); ns];

    let mut a_err_cells = vec![c(0.0, 0.0); nc];
    let mut m_tot = c(0.0, 0.0);
    for ci in 0..nc {
        if problem.inactive.contains(&mesh.cell_labels[ci]) {
            continue;
        }
        let dm = &dmats[ci];
        let vol = geo.vol[ci];
        let mut err_k = c(0.0, 0.0);
        for q in 0..qr_int.w.len() {
            let lam = &qr_int.lam[q];
            let (vals, _) = shape(lam, order);
            shape_gradients(&re_int, &geo, ci, q, &mut grad_int);
            let (_, jac_det, loss, eps, uv) = eval_cart_strain(ci, lam, &vals, &grad_int);
            rec.eval_into(ci, &lam[..=d], &mut rec_q);
            let mut bil = c(0.0, 0.0);
            for s in 0..ns {
                let mut rs = c(0.0, 0.0);
                for t in 0..ns {
                    rs += (rec_q[t] - eps[t]) * dm[s * ns + t];
                }
                bil += (rec_q[s] - eps[s]) * rs;
            }
            err_k += jac_det * loss * (qr_int.w[q] * vol) * bil;
            m_tot += jac_det * (qr_int.w[q] * vol * rho[ci]) * (uv[0] * uv[0] + uv[1] * uv[1] + uv[2] * uv[2]);
        }
        a_err_cells[ci] = err_k;
    }

    finalize_dwr_indicator(&a_err_cells, m_tot, denom_df, goal, any_pml, f_h, &pml_cells)
}

/// Evaluates goal-oriented DWR cellwise error indicator natively on a [`MixedDiscretisation`]
/// (`Tri`/`Quad` in 2D, `Tet`/`Prism`/`Hex` in 3D) for `nyx-sms` eigenfrequency and waveguide
/// studies, including structured curvilinear/Cartesian PML domains.
pub fn compute_sms_dwr_indicator_mixed(
    mesh: &MixedDiscretisation,
    problem: &Problem,
    result: &SolveResult,
    goal: &str,
) -> Result<CellErrorIndicator, String> {
    let d = mesh.dim;
    let order = problem.order.clamp(1, 2);
    let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let nc = mesh.n_cells();
    let stride = mesh.max_lagrange_nloc(space);

    let (is_cross, is_axisym, m_or_q, f_search) = parse_sms_dwr_study(&problem.study)?;
    if d != 2 && (is_cross || d != 3) {
        return Err(format!("unsupported mixed mesh dim {d} for compute_sms_dwr_indicator_mixed"));
    }

    let (mode_idx, f_h) = select_physical_mode(result, f_search)?;
    let two_pi = 2.0 * PI;
    let denom_df = c(2.0 * two_pi * two_pi, 0.0) * f_h;
    if denom_df.norm() <= 1e-30 {
        return Err("compute_sms_dwr_indicator_mixed: near-zero modal frequency".into());
    }

    let mut c6 = mixed_cell_stiffness_skipping(&problem.materials, mesh, &problem.inactive)?;
    let rho = mixed_cell_rho(&problem.materials, mesh, &problem.inactive)?;

    let (resolved, pml_cells) = if problem.materials.has_pml() {
        let res = ResolvedPmlDomains::from_mixed(mesh, problem, is_cross && is_axisym, f_search)?;
        let mask: Vec<bool> = (0..nc).map(|ci| res.contains(mesh.cell_labels[ci])).collect();
        (Some(res), mask)
    } else {
        (None, vec![false; nc])
    };
    let any_pml = pml_cells.iter().any(|&b| b);

    let cell_centroid_3d = |ci: usize| -> [f64; 3] {
        let vs = mesh.cell(ci);
        let inv = 1.0 / (vs.len().max(1) as f64);
        let mut cen = [0.0_f64; 3];
        for &vi in vs {
            let p = mesh.point3(vi as usize);
            for k in 0..3 {
                cen[k] += inv * p[k];
            }
        }
        cen
    };

    if is_cross {
        c6 = c6.iter().map(|cm| plane_stiffness(cm, 2)).collect();
        if is_axisym {
            for m in &mut c6 {
                *m = average_about_axis(m, 1, 16);
            }
        }
        let cell_groups = sms_spr_cell_groups_from_labels(&mesh.cell_labels, &c6, &rho, &pml_cells, &problem.inactive);
        let u_comps = read_cell_displacement_vectors(result, mode_idx, &["ux", "uz", "uy"], nc, stride)?;
        let tol = if is_axisym { axis_tolerance_mixed(mesh) } else { 0.0 };
        let dual_flip = if m_or_q != 0.0 { -1.0 } else { 1.0 };
        let n_comp = if m_or_q != 0.0 { 12usize } else { 6usize };

        let eval_mixed_cross = |ci: usize,
                                nloc: usize,
                                phys_x: [f64; 3],
                                map_grads: &[[f64; 3]],
                                vals: &[f64]|
         -> Result<([f64; 3], C, C, C, [C; 6], [C; 6], [C; 3], [C; 3]), String> {
            let r = phys_x[0];
            let z = phys_x[1];
            if is_axisym && r < -tol {
                return Err(format!("axisymmetric cell {ci} crosses r = 0"));
            }
            let r_eff = if is_axisym { r.max(1e-30) } else { 1.0 };

            let (jac_pml, ist, jac_det, loss) = if let Some(ref res) = resolved {
                let (jac, loss) = res.eval_jacobian(mesh.cell_labels[ci], [r, 0.0, z], 2, is_axisym);
                (Some(jac), c(1.0, 0.0) / jac.s_theta, jac.det, loss)
            } else {
                (None, c(1.0, 0.0), c(1.0, 0.0), c(1.0, 0.0))
            };

            let cell_off = ci * stride;
            let mut ur = c(0.0, 0.0);
            let mut uz = c(0.0, 0.0);
            let mut ut = c(0.0, 0.0);
            let (mut du_r, mut du_z) = ([c(0.0, 0.0); 3], [c(0.0, 0.0); 3]);
            for a in 0..nloc {
                // Only slots 0..nloc are valid in cell_values_mixed; nloc..stride hold f64::NAN.
                let ux_a = u_comps[0][cell_off + a];
                let uz_a = u_comps[1][cell_off + a];
                let ut_a = u_comps[2][cell_off + a];
                let nv = vals[a];
                ur += ux_a * nv;
                uz += uz_a * nv;
                ut += ut_a * nv;
                let gp = map_grads[a];
                let (gx, gz) = if let Some(ref jp) = jac_pml {
                    (jp.j_inv[0][0] * gp[0] + jp.j_inv[1][0] * gp[1], jp.j_inv[0][1] * gp[0] + jp.j_inv[1][1] * gp[1])
                } else {
                    (c(gp[0], 0.0), c(gp[1], 0.0))
                };
                du_r[0] += ux_a * gx;
                du_z[0] += ux_a * gz;
                du_r[1] += uz_a * gx;
                du_z[1] += uz_a * gz;
                du_r[2] += ut_a * gx;
                du_z[2] += ut_a * gz;
            }
            let (eps_u, eps_z, u_vec, z_vec) =
                cross_section_strain_terms(is_axisym, m_or_q, dual_flip, r_eff, ist, ur, uz, ut, du_r, du_z);
            Ok(([r, z, 0.0], c(r_eff, 0.0), jac_det, loss, eps_u, eps_z, u_vec, z_vec))
        };

        let qr_spr = quad_rules_mixed_table(if order == 1 { 1 } else { 2 });
        let mut offsets = Vec::with_capacity(nc + 1);
        let mut sample_pos = Vec::new();
        let mut sample_w = Vec::new();
        let mut sample_vals = Vec::new();
        offsets.push(0);

        let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let mut gp_buf = Vec::new();
        for ci in 0..nc {
            if problem.inactive.contains(&mesh.cell_labels[ci]) {
                sample_pos.push(cell_centroid_3d(ci));
                sample_w.push(cell_measure_mixed(mesh, ci).max(1e-300));
                sample_vals.extend(std::iter::repeat_n(c(0.0, 0.0), n_comp));
                offsets.push(sample_pos.len());
                continue;
            }
            let ct = mesh.cell_type(ci);
            let nloc = lagrange_nloc(ct, space);
            let iso = IsoparametricCell::from_mesh(mesh, ci);
            let rule = &qr_spr[ct.code() as usize];
            gp_buf.resize(nloc, [0.0; 3]);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
                for a in 0..nloc {
                    gp_buf[a] = jg.map_grad(dxi[a]);
                }
                let (pos, _r_c, jac_det, _loss, eps_u, eps_z, _, _) =
                    eval_mixed_cross(ci, nloc, jg.x, &gp_buf[..nloc], &vals[..nloc])?;
                sample_pos.push(pos);
                sample_w.push((jac_det.norm() * wq * jg.det.abs()).max(1e-300));
                sample_vals.extend_from_slice(&eps_u);
                if n_comp == 12 {
                    sample_vals.extend_from_slice(&eps_z);
                }
            }
            offsets.push(sample_pos.len());
        }

        let rec = recover_spr_complex_with_groups_mixed(
            mesh,
            &cell_groups,
            space,
            n_comp,
            &offsets,
            &sample_pos,
            &sample_w,
            &sample_vals,
        )?;

        let qr_int = quad_rules_mixed_table(2 * order + 4);
        let mut rec_q = vec![c(0.0, 0.0); n_comp];
        let mut sv = Vec::new();
        let mut sdv = Vec::new();
        let mut a_err_cells = vec![c(0.0, 0.0); nc];
        let mut m_tot = c(0.0, 0.0);

        for ci in 0..nc {
            if problem.inactive.contains(&mesh.cell_labels[ci]) {
                continue;
            }
            let ct = mesh.cell_type(ci);
            let nloc = lagrange_nloc(ct, space);
            let iso = IsoparametricCell::from_mesh(mesh, ci);
            let rule = &qr_int[ct.code() as usize];
            let dm = &c6[ci];
            gp_buf.resize(nloc, [0.0; 3]);
            let mut err_k = c(0.0, 0.0);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jg = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
                for a in 0..nloc {
                    gp_buf[a] = jg.map_grad(dxi[a]);
                }
                let (_pos, r_c, jac_det, loss, eps_u, eps_z, u_vec, z_vec) =
                    eval_mixed_cross(ci, nloc, jg.x, &gp_buf[..nloc], &vals[..nloc])?;
                rec.eval_into(ci, xi, &mut rec_q, &mut sv, &mut sdv);
                let mut de_u = [c(0.0, 0.0); 6];
                let mut de_z = [c(0.0, 0.0); 6];
                for s in 0..6 {
                    de_u[s] = rec_q[s] - eps_u[s];
                    de_z[s] = if n_comp == 12 { rec_q[6 + s] - eps_z[s] } else { de_u[s] };
                }
                let mut bil = c(0.0, 0.0);
                for s in 0..6 {
                    let mut row_s = c(0.0, 0.0);
                    for t in 0..6 {
                        row_s += de_u[t] * dm[s][t];
                    }
                    bil += de_z[s] * row_s;
                }
                let w_da = wq * jg.det.abs();
                let w_kr = jac_det * loss * r_c * w_da;
                err_k += w_kr * bil;

                let w_mr = jac_det * r_c * (w_da * rho[ci]);
                m_tot += w_mr * (z_vec[0] * u_vec[0] + z_vec[1] * u_vec[1] + z_vec[2] * u_vec[2]);
            }
            a_err_cells[ci] = err_k;
        }

        return finalize_dwr_indicator(&a_err_cells, m_tot, denom_df, goal, any_pml, f_h, &pml_cells);
    }

    // 2D / 3D Cartesian `Study::Eigenfrequency` on MixedDiscretisation
    let ax_names = component_names(d);
    let field_names: Vec<String> = ax_names.iter().map(|ax| format!("u{ax}")).collect();
    let name_refs: Vec<&str> = field_names.iter().map(String::as_str).collect();
    let u_comps = read_cell_displacement_vectors(result, mode_idx, &name_refs, nc, stride)?;
    let ns = if d == 2 { 3 } else { 6 };
    let dmats: Vec<Vec<f64>> = c6.iter().map(|c_cell| d_matrix(c_cell, d, problem.plane)).collect();

    let eval_mixed_cart = |ci: usize,
                           nloc: usize,
                           phys_x: [f64; 3],
                           map_grads: &[[f64; 3]],
                           vals: &[f64]|
     -> ([f64; 3], C, C, [C; 6], [C; 3]) {
        let (jac_pml, jac_det, loss) = if let Some(ref res) = resolved {
            let x_wafer = femcore::section::wafer_point(&phys_x[..d], d);
            let (jac, loss) = res.eval_jacobian(mesh.cell_labels[ci], x_wafer, d, false);
            (Some(jac), jac.det, loss)
        } else {
            (None, c(1.0, 0.0), c(1.0, 0.0))
        };

        let off = ci * stride;
        let mut uv = [c(0.0, 0.0); 3];
        let mut g_mat = [[c(0.0, 0.0); 3]; 3];
        for a in 0..nloc {
            let gp = map_grads[a];
            let mut ga = [c(0.0, 0.0); 3];
            if let Some(ref jac) = jac_pml {
                for i in 0..d {
                    let mut acc = c(0.0, 0.0);
                    for j in 0..d {
                        acc += jac.j_inv[j][i] * gp[j];
                    }
                    ga[i] = acc;
                }
            } else {
                for i in 0..d {
                    ga[i] = c(gp[i], 0.0);
                }
            }
            for k in 0..d {
                let uk = u_comps[k][off + a];
                uv[k] += uk * vals[a];
                for j in 0..d {
                    g_mat[k][j] += uk * ga[j];
                }
            }
        }
        (phys_x, jac_det, loss, cartesian_voigt_strain(d, g_mat), uv)
    };

    let qr_spr = quad_rules_mixed_table(if order == 1 { 1 } else { 2 });
    let mut offsets = Vec::with_capacity(nc + 1);
    let mut sample_pos = Vec::new();
    let mut sample_w = Vec::new();
    let mut sample_vals = Vec::new();
    offsets.push(0);

    let (mut vals, mut dxi, mut sn, mut sdn) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    let mut gp_buf = Vec::new();
    for ci in 0..nc {
        if problem.inactive.contains(&mesh.cell_labels[ci]) {
            sample_pos.push(cell_centroid_3d(ci));
            sample_w.push(cell_measure_mixed(mesh, ci).max(1e-300));
            sample_vals.extend(std::iter::repeat_n(c(0.0, 0.0), ns));
            offsets.push(sample_pos.len());
            continue;
        }
        let ct = mesh.cell_type(ci);
        let nloc = lagrange_nloc(ct, space);
        let iso = IsoparametricCell::from_mesh(mesh, ci);
        let rule = &qr_spr[ct.code() as usize];
        gp_buf.resize(nloc, [0.0; 3]);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            for a in 0..nloc {
                gp_buf[a] = jg.map_grad(dxi[a]);
            }
            let (pos, jac_det, _, eps, _) = eval_mixed_cart(ci, nloc, jg.x, &gp_buf[..nloc], &vals[..nloc]);
            sample_pos.push(pos);
            sample_w.push((jac_det.norm() * wq * jg.det.abs()).max(1e-300));
            sample_vals.extend_from_slice(&eps[..ns]);
        }
        offsets.push(sample_pos.len());
    }

    let cell_groups = sms_spr_cell_groups_from_labels(&mesh.cell_labels, &c6, &rho, &pml_cells, &problem.inactive);
    let rec = recover_spr_complex_with_groups_mixed(
        mesh,
        &cell_groups,
        space,
        ns,
        &offsets,
        &sample_pos,
        &sample_w,
        &sample_vals,
    )?;

    let qr_int = quad_rules_mixed_table(2 * order + 2);
    let mut rec_q = vec![c(0.0, 0.0); ns];
    let mut sv = Vec::new();
    let mut sdv = Vec::new();
    let mut a_err_cells = vec![c(0.0, 0.0); nc];
    let mut m_tot = c(0.0, 0.0);
    for ci in 0..nc {
        if problem.inactive.contains(&mesh.cell_labels[ci]) {
            continue;
        }
        let ct = mesh.cell_type(ci);
        let nloc = lagrange_nloc(ct, space);
        let iso = IsoparametricCell::from_mesh(mesh, ci);
        let rule = &qr_int[ct.code() as usize];
        let dm = &dmats[ci];
        gp_buf.resize(nloc, [0.0; 3]);
        let mut err_k = c(0.0, 0.0);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jg = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            for a in 0..nloc {
                gp_buf[a] = jg.map_grad(dxi[a]);
            }
            let (_, jac_det, loss, eps, uv) = eval_mixed_cart(ci, nloc, jg.x, &gp_buf[..nloc], &vals[..nloc]);
            rec.eval_into(ci, xi, &mut rec_q, &mut sv, &mut sdv);
            let mut bil = c(0.0, 0.0);
            for s in 0..ns {
                let mut rs = c(0.0, 0.0);
                for t in 0..ns {
                    rs += (rec_q[t] - eps[t]) * dm[s * ns + t];
                }
                bil += (rec_q[s] - eps[s]) * rs;
            }
            let w_da = wq * jg.det.abs();
            err_k += jac_det * loss * w_da * bil;
            m_tot += jac_det * (w_da * rho[ci]) * (uv[0] * uv[0] + uv[1] * uv[1] + uv[2] * uv[2]);
        }
        a_err_cells[ci] = err_k;
    }

    finalize_dwr_indicator(&a_err_cells, m_tot, denom_df, goal, any_pml, f_h, &pml_cells)
}
