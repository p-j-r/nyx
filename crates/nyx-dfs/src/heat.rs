// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Heat transfer on P1/P2 simplices and native mixed cells (`Quad`, `Prism`, `Hex`), stationary and transient:
//! `rho Cp dT/dt - div(k grad T) = Q`, `T = T0`, `-n.q = q0`, `-n.q = h (Text - T)`, plus stationary
//! `far_field` Robin / Bayliss-Turkel and domain-applied static `infinite_element` conditions.
//! Three stages (ADR 9): `assemble_heat`, `solve_heat_states`, `heat_fields`; `solve_heat` runs them.

use crate::common::{
    assemble_boundary_load_field, assemble_boundary_load_mixed_weighted, assemble_boundary_mass_mixed_weighted,
    assemble_farfield_robin_mixed_weighted, assemble_ie_outer_robin_mixed, assemble_ie_outer_robin_mixed_weighted,
    assemble_laplace_ie_mixed, assemble_laplace_ie_mixed_weighted, assemble_mass_mixed_weighted, assemble_source_field,
    assemble_source_mixed_weighted, axi_weight, cell_tensor_gradient, cell_tensor_mixed, cell_values_at_nodes_mixed,
    cell_values_mixed, check_bcs_active_mixed, check_bcs_active_simplex, classify_ie_outer_facets_mixed, components,
    dirichlet_constraints_field, domain_prop_or, farfield_centroid_mixed_weighted, integrate_boundary_scalar_mixed,
    mesh_has_curved_edges, minmax, plane_tensors, plane_tensors_mixed, resolve_ie_domains_mixed,
    sample_mixed_gradients_at_nodes, validate_axisymmetric_mixed,
};
use crate::diag::{amg_solve_free_checked, solve_spd_checked, solve_spd_mixed_checked, DfsDiag};
use crate::problem::{BcKind, Problem, Study, SIGMA_SB};
use femcore::expr::eval_at;
use femcore::fem::*;
use femcore::fem_mixed::{
    eval_facet_jacobian, facet_lagrange_shape, facet_rule_mixed, lagrange_shape_into, quad_rule_mixed,
    IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::fields::{gradients_at_nodes, node_average, node_average_mixed, CellFields};
use femcore::linalg::csr::RCsr as Csr;
use femcore::linalg::direct::Definiteness;
use femcore::linalg::driver::{backward_residual, backward_residual_many, dense_gen_eigh as gen_eigh, DirectSolver};
use femcore::linalg::snes::{newton, LineSearch, NewtonOptions};
use femcore::linalg::ts::bdf::{bdf_solve, BdfOptions};
use femcore::material::M3;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::props::{LinearSolver, TensorKind};
use femcore::vvuq::{SourceField, UniformSource};
use nyx_physics::{
    cell_fields_of, discretise, discretise_mixed, CellField, Discretisation, Field, Mesh, Scalar, Solution, SolveResult,
};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

fn check_transient_heat_guards(spec: &Problem) -> Result<(), String> {
    if matches!(spec.study, Study::HeatTransient { .. }) {
        if spec.has_infinite_element() {
            return Err(
                "infinite_element cannot be used with heat_transient: frequency-independent spatial coordinate stretching distorts volumetric heat capacity (rho * Cp * det(J_IE)) across transient diffusion timescales; use unstretched (s_u = 1) geometrically graded layers of diffusion-length thickness d = sqrt(4 * D_max * t_end * ln(1/R_0)) instead"
                    .into(),
            );
        }
        if spec.bcs.iter().any(|bc| matches!(bc.kind, BcKind::FarField { .. })) {
            return Err(
                "far_field asymptotic Laplace Robin boundary condition is only valid for stationary heat transfer (heat_stationary), not heat_transient; use unstretched geometrically graded diffusion-length layers d = sqrt(4 * D_max * t_end * ln(1/R_0))"
                    .into(),
            );
        }
    }
    Ok(())
}

fn reject_curved_simplex(mesh: &Discretisation) -> Result<(), String> {
    if mesh.has_curved() {
        return Err("unsupported: heat transfer does not support 3D curved simplex edge nodes (R32)".into());
    }
    Ok(())
}

pub(crate) fn resolve_cell_perfusion(
    cell_labels: &[i32],
    spec: &Problem,
) -> Result<(Vec<f64>, Vec<f64>, bool), String> {
    let nc = cell_labels.len();
    let mut wb = Vec::with_capacity(nc);
    let mut wb_tb = Vec::with_capacity(nc);
    let mut any_pos = false;
    let mut checked = BTreeMap::<i32, (f64, f64)>::new();
    for &dom in cell_labels {
        let (w, wt) = if let Some(&pair) = checked.get(&dom) {
            pair
        } else {
            let w = domain_prop_or(&spec.materials, dom, "w_b", "perfusion", spec.perfusion);
            if !w.is_finite() || w < 0.0 {
                return Err(format!("domain {dom} blood perfusion w_b = {w} must be >= 0"));
            }
            let tb = spec.materials.get(dom, "t_blood").unwrap_or(spec.t_blood);
            if !tb.is_finite() {
                return Err(format!("domain {dom} blood temperature t_blood = {tb} must be finite"));
            }
            if w > 0.0 {
                any_pos = true;
            }
            let pair = (w, w * tb);
            checked.insert(dom, pair);
            pair
        };
        wb.push(w);
        wb_tb.push(wt);
    }
    Ok((wb, wb_tb, any_pos))
}

pub(crate) fn push_flux_power_map(scalars: &mut Vec<(String, Scalar)>, flux_by_label: BTreeMap<i32, f64>) {
    if flux_by_label.is_empty() {
        return;
    }
    let mut total = 0.0;
    for (lab, p_lab) in flux_by_label {
        total += p_lab;
        scalars.push((format!("P_in {lab} (W)"), Scalar::Num(p_lab)));
    }
    scalars.push(("P_in (W)".into(), Scalar::Num(total)));
}

fn append_flux_power_scalars_simplex(scalars: &mut Vec<(String, Scalar)>, mesh: &Discretisation, spec: &Problem) {
    if !spec.study.is_heat_stationary() {
        return;
    }
    let mut by_lab = BTreeMap::<i32, f64>::new();
    for bc in &spec.bcs {
        if let BcKind::Flux(q0) = bc.kind {
            for &lab in &bc.labels {
                let meas: f64 =
                    (0..mesh.n_facets()).filter(|&f| mesh.facet_labels[f] == lab).map(|f| facet_measure(mesh, f)).sum();
                *by_lab.entry(lab).or_insert(0.0) += q0 * meas;
            }
        }
    }
    push_flux_power_map(scalars, by_lab);
}

fn append_flux_power_scalars_mixed(
    scalars: &mut Vec<(String, Scalar)>,
    mixed: &MixedDiscretisation,
    spec: &Problem,
    axisymmetric: bool,
) {
    if !spec.study.is_heat_stationary() {
        return;
    }
    let mut by_lab = BTreeMap::<i32, f64>::new();
    for bc in &spec.bcs {
        if let BcKind::Flux(q0) = bc.kind {
            for &lab in &bc.labels {
                let p_lab = integrate_boundary_scalar_mixed(mixed, &[lab], q0, axisymmetric);
                *by_lab.entry(lab).or_insert(0.0) += p_lab;
            }
        }
    }
    push_flux_power_map(scalars, by_lab);
}

/// Options controlling transient BDF2 time integration in [`solve_heat_states_with_source`] and
/// [`solve_heat_bdf2_with_source`].
#[derive(Clone, Copy, Debug)]
pub struct TransientHeatOptions {
    /// Substeps per output interval (`8` by default).
    pub bdf2_substeps: usize,
    /// Force BDF2 time integration even when `free <= 2500` (bypassing dense `gen_eigh`).
    pub force_bdf2: bool,
}

impl Default for TransientHeatOptions {
    fn default() -> Self {
        Self { bdf2_substeps: 8, force_bdf2: false }
    }
}

fn format_time_label(t: f64) -> String {
    if t == 0.0 {
        "t = 0 s".to_string()
    } else if t.abs() < 1e-3 || t.abs() >= 1e4 {
        format!("t = {t:.4e} s")
    } else {
        format!("t = {t:.6} s").replace(".000000", "")
    }
}

#[inline]
fn phi1_exp(z: f64) -> f64 {
    if z.abs() <= 1e-15 {
        1.0 - 0.5 * z
    } else {
        -((-z).exp_m1()) / z
    }
}

#[inline]
fn eig_mode_residual(kff: &Csr, mff: &Csr, k_fro: f64, m_fro: f64, vk: &[f64], lk: f64) -> f64 {
    let kv = kff.matvec(vk);
    let mv = mff.matvec(vk);
    let kv_n = kv.iter().map(|x| x * x).sum::<f64>().sqrt();
    let mv_n = mv.iter().map(|x| x * x).sum::<f64>().sqrt();
    let vk_n = vk.iter().map(|x| x * x).sum::<f64>().sqrt();
    let r2: f64 = kv.iter().zip(&mv).map(|(&a, &b)| (a - lk * b).powi(2)).sum();
    let vec_denom = kv_n + lk.abs() * mv_n;
    let fro_scale = (k_fro + lk.abs() * m_fro) * vk_n;
    let denom = if vec_denom < 1e-10 * fro_scale { fro_scale + 1e-30 } else { vec_denom + 1e-30 };
    r2.sqrt() / denom
}

#[allow(clippy::too_many_arguments)]
fn check_farfield_robin_conductance(
    dim: usize,
    bbox: ([f64; 3], [f64; 3]),
    n_dofs: usize,
    ktensor: &[M3],
    k_vol_diag: &[f64],
    row_sums: &[f64],
    ref_labels: &[i32],
    has_explicit_center: bool,
) -> Option<nyx_physics::DiagnosticWarning> {
    let (lo, hi) = bbox;
    let (l_max, l_min) = if dim == 2 {
        let dx = (hi[0] - lo[0]).abs();
        let dz = (hi[1] - lo[1]).abs();
        (dx.max(dz), dx.min(dz))
    } else {
        let dx = (hi[0] - lo[0]).abs();
        let dy = (hi[1] - lo[1]).abs();
        let dz = (hi[2] - lo[2]).abs();
        (dx.max(dy).max(dz), dx.min(dy).min(dz))
    };
    let aspect = if l_min > 0.0 { l_max / l_min } else { f64::INFINITY };
    let g_robin: f64 = row_sums.iter().copied().filter(|v| v.is_finite() && *v > 0.0).sum();
    let k_mean = if ktensor.is_empty() {
        0.0
    } else {
        let sum_tr: f64 = ktensor.iter().map(|t| (0..dim).map(|i| t[i][i].abs()).sum::<f64>() / dim as f64).sum();
        sum_tr / ktensor.len() as f64
    };
    let g_dom = if dim == 2 { k_mean } else { k_mean * l_max.max(1e-30) };
    let k_diag_max = k_vol_diag.iter().copied().fold(0.0_f64, f64::max);
    let cond_lb = if g_robin > 0.0 { (n_dofs.max(1) as f64) * k_diag_max / g_robin } else { f64::INFINITY };
    let thin_unreferenced = ref_labels.is_empty() && aspect > 5.0;
    let weak_conductance = g_dom > 0.0 && g_robin <= 1e-2 * g_dom;
    let extreme_ill_cond = ref_labels.is_empty() && k_diag_max > 0.0 && cond_lb > 1e7;
    if !thin_unreferenced && !weak_conductance && !extreme_ill_cond {
        return None;
    }
    let unit = if dim == 2 { "W/(m*K)" } else { "W/K" };
    let center_hint = if ref_labels.is_empty() && !has_explicit_center {
        " (no fixed-temperature reference boundary or explicit 'center' was provided, so the multipole center defaulted to the bounding-box midpoint)"
    } else {
        ""
    };
    Some(nyx_physics::DiagnosticWarning {
        code: "farfield_robin_ill_conditioned".into(),
        severity: nyx_physics::DiagnosticSeverity::Warning,
        message: format!(
            "far_field Robin thermal conductance G_robin = {g_robin:.3e} {unit} is weak or ill-conditioned relative to domain stiffness G_dom = {g_dom:.3e} {unit} (bbox aspect ratio = {aspect:.1}, lower-bound condition estimate = {cond_lb:.2e}){center_hint}; spherical 1/r far_field assumes a well-proportioned enclosing domain — consider adding a fixed-temperature/convection sink, specifying 'center', or padding thin/high-aspect-ratio geometry"
        ),
    })
}

fn lagrange3_eval(tq: f64, t0: f64, t1: f64, t2: f64, y0: f64, y1: f64, y2: f64) -> f64 {
    let l0 = ((tq - t1) * (tq - t2)) / ((t0 - t1) * (t0 - t2));
    let l1 = ((tq - t0) * (tq - t2)) / ((t1 - t0) * (t1 - t2));
    let l2 = ((tq - t0) * (tq - t1)) / ((t2 - t0) * (t2 - t1));
    l0 * y0 + l1 * y1 + l2 * y2
}

#[allow(clippy::too_many_arguments)]
fn solve_linear_heat_adaptive_bdf_uniform(
    n: usize,
    free: &[usize],
    fixed: &[usize],
    vals: &[f64],
    kff: &Csr,
    mff: &Csr,
    kfx: &Csr,
    f: &[f64],
    y0: &[f64],
    times: &[f64],
    t_end: f64,
    tol_opt: f64,
    kind_label: &str,
    is_singular_neumann: bool,
) -> Result<(HeatStates, DfsDiag), String> {
    let kx = if fixed.is_empty() { vec![0.0; free.len()] } else { kfx.matvec(vals) };
    let rhs0: Vec<f64> = free.iter().enumerate().map(|(a, &i)| f[i] - kx[a]).collect();

    let rtol = if tol_opt > 0.0 && tol_opt < 1e-4 { tol_opt.max(1e-6) } else { 1e-4 };
    let mut bdf_opts = BdfOptions::new(rtol, (rtol * 1e-4).min(1e-8));
    bdf_opts.max_order = 2;
    bdf_opts.definiteness = Definiteness::PositiveDefinite;
    bdf_opts.min_step_rel = (1e-14 * t_end.min(1.0)).max(f64::MIN_POSITIVE);

    let mut diag = DfsDiag::new("ts_bdf_adaptive");
    let (sol, ts_opt) = if is_singular_neumann {
        let y0f: Vec<f64> = free.iter().map(|&i| y0[i]).collect();
        let sol = bdf_solve(mff, kff, &mut |_, fv| fv.copy_from_slice(&rhs0), 0.0, t_end, &y0f, times, &bdf_opts)
            .map_err(|e| format!("adaptive BDF heat solver failed: {e}"))?;
        (sol, None)
    } else {
        let s0 = DirectSolver::new(kff, true)?;
        let (ts, chk0) = s0.try_solve_checked(kff, &rhs0)?;
        diag.absorb_direct(&chk0);
        let y0f: Vec<f64> = free.iter().enumerate().map(|(a, &i)| y0[i] - ts[a]).collect();
        let sol = bdf_solve(mff, kff, &mut |_, fv| fv.fill(0.0), 0.0, t_end, &y0f, times, &bdf_opts)
            .map_err(|e| format!("adaptive BDF heat solver failed: {e}"))?;
        (sol, Some(ts))
    };

    let mut out = vec![vec![0.0; n]; times.len()];
    for (j, y_free) in sol.y.iter().enumerate() {
        for (&i, &v) in fixed.iter().zip(vals) {
            out[j][i] = v;
        }
        if let Some(ref ts) = ts_opt {
            for (a, &i) in free.iter().enumerate() {
                out[j][i] = ts[a] + y_free[a];
            }
        } else {
            for (a, &i) in free.iter().enumerate() {
                out[j][i] = y_free[a];
            }
        }
    }
    diag.solver_kind = "ts_bdf_adaptive".into();
    diag.iterations = Some(sol.stats.steps);
    let log = vec![format!(
        "adaptive BDF(1-2), {} steps ({} rejected, {} factorizations, {} symbolic; {} free{kind_label} dofs)",
        sol.stats.steps,
        sol.stats.rejected,
        sol.stats.factorizations,
        sol.stats.symbolic_analyses,
        free.len(),
    )];
    Ok((HeatStates { times: times.to_vec(), temps: out, log }, diag))
}

#[allow(clippy::too_many_arguments)]
fn solve_linear_heat_adaptive_bdf_forcing(
    n: usize,
    free: &[usize],
    fixed: &[usize],
    kff: &Csr,
    mff: &Csr,
    kfx: &Csr,
    mfx: &Csr,
    y0: &[f64],
    times: &[f64],
    t_end: f64,
    tol_opt: f64,
    forcing_at: &mut dyn FnMut(f64) -> Result<(Vec<f64>, Vec<f64>), String>,
) -> Result<(HeatStates, DfsDiag), String> {
    let y0f: Vec<f64> = free.iter().map(|&i| y0[i]).collect();
    let rtol = if tol_opt > 0.0 && tol_opt < 1e-4 { tol_opt.max(1e-6) } else { 1e-4 };
    let mut bdf_opts = BdfOptions::new(rtol, (rtol * 1e-4).min(1e-8));
    bdf_opts.max_order = 2;
    bdf_opts.definiteness = Definiteness::PositiveDefinite;
    bdf_opts.min_step_rel = (1e-14 * t_end.min(1.0)).max(f64::MIN_POSITIVE);

    let mut cb_err: Option<String> = None;
    let delta = (1e-6 * t_end).max(1e-24);
    let sol = {
        let mut force_cb = |t: f64, fv: &mut [f64]| {
            if cb_err.is_some() {
                fv.fill(0.0);
                return;
            }
            match forcing_at(t) {
                Ok((fs, d_t)) => {
                    let kx = if fixed.is_empty() { vec![0.0; free.len()] } else { kfx.matvec(&d_t) };
                    let mxd = if fixed.is_empty() {
                        vec![0.0; free.len()]
                    } else {
                        let (tp, tm, denom) = if t <= delta {
                            (t + delta, t, delta)
                        } else if t + delta >= t_end {
                            (t, t - delta, delta)
                        } else {
                            (t + delta, t - delta, 2.0 * delta)
                        };
                        match (forcing_at(tp), forcing_at(tm)) {
                            (Ok((_, dp)), Ok((_, dm))) => {
                                let ddot: Vec<f64> = dp.iter().zip(&dm).map(|(p, m)| (p - m) / denom).collect();
                                mfx.matvec(&ddot)
                            }
                            (Err(e), _) | (_, Err(e)) => {
                                cb_err = Some(e);
                                vec![0.0; free.len()]
                            }
                        }
                    };
                    for (a, &i) in free.iter().enumerate() {
                        fv[a] = fs[i] - kx[a] - mxd[a];
                    }
                }
                Err(e) => {
                    cb_err = Some(e);
                    fv.fill(0.0);
                }
            }
        };
        bdf_solve(mff, kff, &mut force_cb, 0.0, t_end, &y0f, times, &bdf_opts)
            .map_err(|e| format!("adaptive BDF heat solver failed: {e}"))?
    };
    if let Some(err) = cb_err {
        return Err(err);
    }

    let mut out = vec![vec![0.0; n]; times.len()];
    for (j, (&tj, y_free)) in times.iter().zip(&sol.y).enumerate() {
        if !fixed.is_empty() {
            let (_, d_t) = forcing_at(tj)?;
            for (&i, &v) in fixed.iter().zip(&d_t) {
                out[j][i] = v;
            }
        }
        for (a, &i) in free.iter().enumerate() {
            out[j][i] = y_free[a];
        }
    }
    let mut diag = DfsDiag::new("ts_bdf_adaptive");
    diag.solver_kind = "ts_bdf_adaptive".into();
    diag.converged = true;
    diag.iterations = Some(sol.stats.steps);
    let log = vec![format!(
        "adaptive BDF(1-2), {} steps ({} rejected, {} factorizations, {} symbolic; {} free dofs)",
        sol.stats.steps,
        sol.stats.rejected,
        sol.stats.factorizations,
        sol.stats.symbolic_analyses,
        free.len()
    )];
    Ok((HeatStates { times: times.to_vec(), temps: out, log }, diag))
}

#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn solve_nonlinear_heat_adaptive_bdf(
    times: &[f64],
    n: usize,
    free: &[usize],
    fixed: &[usize],
    t0_full: &[f64],
    d_init: &[f64],
    has_rad: bool,
    rtol: f64,
    atol: f64,
    dirichlet_at: &mut dyn FnMut(f64) -> Result<Vec<f64>, String>,
    step_solver: &mut dyn FnMut(
        f64,
        f64,
        f64,
        &[f64],
        &[f64],
        &[f64],
        &[f64],
    ) -> Result<(Option<Vec<f64>>, usize, f64), String>,
) -> Result<(Vec<Vec<f64>>, usize, usize, usize, f64), String> {
    let t_end = *times.last().unwrap();
    let n_free = free.len();
    let mut out = vec![vec![0.0; n]; times.len()];
    out[0].copy_from_slice(t0_full);

    let mut total_iters = 0usize;
    let mut accepted_steps = 0usize;
    let mut rejected_steps = 0usize;
    let mut max_rel_res = 0.0_f64;

    let min_dt = 1e-12 * t_end;
    let max_steps = 10_000usize;
    let n_out = (times.len() - 1).max(1);
    let mut dt = (t_end / ((n_out * 4).max(16) as f64)).min(t_end);

    let u0: Vec<f64> = free.iter().map(|&gd| t0_full[gd]).collect();
    let d0 = d_init.to_vec();

    // History points ordered oldest -> newest (up to 3 accepted points)
    let mut hist: Vec<(f64, Vec<f64>, Vec<f64>)> = vec![(0.0, u0.clone(), d0.clone())];
    let mut next_out = 1usize;

    let emit_outputs = |t_curr: f64,
                        hist: &[(f64, Vec<f64>, Vec<f64>)],
                        next_out: &mut usize,
                        out: &mut [Vec<f64>],
                        dirichlet_at: &mut dyn FnMut(f64) -> Result<Vec<f64>, String>|
     -> Result<(), String> {
        while *next_out < times.len() && times[*next_out] <= t_curr + 1e-12 * t_end {
            let tq = times[*next_out].min(t_curr);
            let dq = dirichlet_at(tq)?;
            for (&gd, &v) in fixed.iter().zip(&dq) {
                out[*next_out][gd] = v;
            }
            let len = hist.len();
            if len >= 3 {
                let (ta, ua, _) = &hist[len - 3];
                let (tb, ub, _) = &hist[len - 2];
                let (tc, uc, _) = &hist[len - 1];
                for (r, &gd) in free.iter().enumerate() {
                    let mut val = lagrange3_eval(tq, *ta, *tb, *tc, ua[r], ub[r], uc[r]);
                    if has_rad && val <= 0.0 {
                        let s = (tq - *tb) / (*tc - *tb).max(1e-30);
                        val = (1.0 - s) * ub[r] + s * uc[r];
                    }
                    out[*next_out][gd] = val;
                }
            } else {
                let (tb, ub, _) = &hist[len - 2];
                let (tc, uc, _) = &hist[len - 1];
                let s = (tq - *tb) / (*tc - *tb).max(1e-30);
                for (r, &gd) in free.iter().enumerate() {
                    out[*next_out][gd] = (1.0 - s) * ub[r] + s * uc[r];
                }
            }
            *next_out += 1;
        }
        Ok(())
    };

    // Step 1: initial step selection by Richardson BDF1 step-doubling
    loop {
        femcore::progress::check()?;
        if dt < min_dt {
            return Err("adaptive nonlinear heat step size underflow at t = 0".into());
        }
        let h_half = 0.5 * dt;
        let d1_full = dirichlet_at(dt)?;
        let d_h = dirichlet_at(h_half)?;
        let (u_full_opt, it_f, res_f) = step_solver(dt, dt, 1.0, &u0, &d1_full, &d0, &u0)?;
        let (u_h1_opt, it_h1, res_h1) = step_solver(h_half, h_half, 1.0, &u0, &d_h, &d0, &u0)?;
        total_iters += it_f + it_h1;
        let Some(u_full) = u_full_opt else {
            rejected_steps += 1;
            dt *= 0.5;
            continue;
        };
        let Some(u_h1) = u_h1_opt else {
            rejected_steps += 1;
            dt *= 0.5;
            continue;
        };
        let (u_h2_opt, it_h2, res_h2) = step_solver(dt, h_half, 1.0, &u_h1, &d1_full, &d_h, &u_h1)?;
        total_iters += it_h2;
        let Some(u_h2) = u_h2_opt else {
            rejected_steps += 1;
            dt *= 0.5;
            continue;
        };
        let mut s2 = 0.0_f64;
        for i in 0..n_free {
            let sc = atol + rtol * u_h2[i].abs().max(u0[i].abs()).max(1.0);
            let d = (u_h2[i] - u_full[i]) / sc;
            s2 += d * d;
        }
        let err = (s2 / n_free.max(1) as f64).sqrt();
        if err > 1.0 && h_half > min_dt {
            rejected_steps += 1;
            dt *= (0.9 / err.sqrt()).clamp(0.2, 0.5);
            continue;
        }
        max_rel_res = max_rel_res.max(res_f).max(res_h1).max(res_h2);
        hist.push((h_half, u_h1, d_h));
        hist.push((dt, u_h2, d1_full));
        accepted_steps += 2;
        emit_outputs(dt, &hist, &mut next_out, &mut out, dirichlet_at)?;
        let grow = if err > 1e-12 { (0.9 / err.sqrt()).clamp(0.5, 2.0) } else { 1.5 };
        dt = (h_half * grow).max(min_dt);
        break;
    }

    let mut t_cur = hist.last().unwrap().0;
    let mut dt_prev = hist[2].0 - hist[1].0;
    let mut total_attempts = 2usize;

    while t_cur < t_end && next_out < times.len() {
        femcore::progress::check()?;
        total_attempts += 1;
        if total_attempts > max_steps {
            return Err(format!("adaptive nonlinear heat step limit ({max_steps}) reached at t = {t_cur:.3e}"));
        }
        if t_cur + dt > t_end || t_end - (t_cur + dt) < 1e-12 * t_end {
            dt = t_end - t_cur;
        }
        if dt < min_dt {
            return Err(format!("adaptive nonlinear heat step size underflow at t = {t_cur:.3e}"));
        }
        let t_next = t_cur + dt;
        let len = hist.len();
        let (_, ref u_cur, ref d_cur) = hist[len - 1];
        let (_, ref u_prev, ref d_prev) = hist[len - 2];

        let r = dt / dt_prev.max(min_dt);
        let alpha_0 = (1.0 + 2.0 * r) / (1.0 + r);
        let alpha_1 = 1.0 + r;
        let alpha_2 = (r * r) / (1.0 + r);
        let u_hist: Vec<f64> = (0..n_free).map(|i| alpha_1 * u_cur[i] - alpha_2 * u_prev[i]).collect();
        let d_hist: Vec<f64> = (0..fixed.len()).map(|i| alpha_1 * d_cur[i] - alpha_2 * d_prev[i]).collect();
        let d_next = dirichlet_at(t_next)?;

        let (ta, ua, _) = &hist[len - 3];
        let (tb, ub, _) = &hist[len - 2];
        let (tc, uc, _) = &hist[len - 1];
        let u_pred: Vec<f64> =
            (0..n_free).map(|i| lagrange3_eval(t_next, *ta, *tb, *tc, ua[i], ub[i], uc[i])).collect();
        let u_guess: Vec<f64> = if has_rad {
            u_pred.iter().enumerate().map(|(i, &p)| if p > 0.0 { p } else { uc[i].max(1.0) }).collect()
        } else {
            u_pred.clone()
        };

        let (u_opt, it_s, res_s) = step_solver(t_next, dt, alpha_0, &u_hist, &d_next, &d_hist, &u_guess)?;
        total_iters += it_s;
        let Some(u_new) = u_opt else {
            rejected_steps += 1;
            dt *= 0.5;
            continue;
        };

        let mut s2 = 0.0_f64;
        for i in 0..n_free {
            let sc = atol + rtol * u_new[i].abs().max(u_cur[i].abs()).max(1.0);
            let d = (2.0 / 9.0) * (u_new[i] - u_pred[i]) / sc;
            s2 += d * d;
        }
        let err = (s2 / n_free.max(1) as f64).sqrt();
        if err > 1.0 && dt > min_dt * 2.0 {
            rejected_steps += 1;
            dt *= (0.9 * err.powf(-1.0 / 3.0)).clamp(0.2, 0.5);
            continue;
        }

        max_rel_res = max_rel_res.max(res_s);
        accepted_steps += 1;
        hist.push((t_next, u_new, d_next));
        if hist.len() > 3 {
            hist.remove(0);
        }
        emit_outputs(t_next, &hist, &mut next_out, &mut out, dirichlet_at)?;
        t_cur = t_next;
        dt_prev = dt;
        let grow = if err > 1e-12 { (0.9 * err.powf(-1.0 / 3.0)).clamp(0.5, 2.0) } else { 2.0 };
        dt = (dt * grow).max(min_dt);
    }

    Ok((out, total_iters, accepted_steps, rejected_steps, max_rel_res))
}

/// Stage 1 of heat transfer: conductivity matrix, load, Dirichlet dofs and the conductivity tensors (for the flux).
pub struct HeatSystem {
    pub k: Csr,
    pub f: Vec<f64>,
    pub ktensor: Vec<M3>,
    pub fixed: Vec<usize>,
    pub vals: Vec<f64>,
    pub has_convection: bool,
    pub(crate) warnings: Vec<nyx_physics::DiagnosticWarning>,
}

pub fn assemble_heat(mesh: &Discretisation, spec: &Problem) -> Result<HeatSystem, String> {
    match mesh.dim {
        2 => assemble_heat_with_source::<2, UniformSource>(mesh, spec, &UniformSource),
        3 => assemble_heat_with_source::<3, UniformSource>(mesh, spec, &UniformSource),
        d => Err(format!("unsupported mesh dimension {d} in heat transfer")),
    }
}

pub fn assemble_heat_with_source<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    source: &S,
) -> Result<HeatSystem, String> {
    if spec.study.is_axisymmetric() {
        return Err(
            "assemble_heat does not support axisymmetric_heat_stationary directly; use solve_heat or solve_heat_mixed"
                .into(),
        );
    }
    if mesh.dim != 2 {
        reject_curved_simplex(mesh)?;
    } else if mesh.has_curved() {
        return Err("unsupported: heat transfer simplex assembly does not support 2D curved edge nodes directly; use solve_heat or solve_heat_mixed".into());
    }
    check_transient_heat_guards(spec)?;
    if !source.is_uniform() && mesh.dim != D {
        return Err(format!("SourceField<{D}> called on {}D mesh", mesh.dim));
    }
    let order = spec.order;
    check_bcs_active_simplex(mesh, &spec.bcs, &[])?;
    let ktensor = plane_tensors(mesh, spec.materials.cell_tensor(mesh, TensorKind::Conductivity, None)?);
    for (c, kt) in ktensor.iter().enumerate() {
        if (0..mesh.dim).any(|i| !kt[i][i].is_finite() || kt[i][i] <= 0.0) {
            return Err(format!(
                "domain {} thermal conductivity 'k' must be positive (got {:?})",
                mesh.cell_labels[c], kt[0][0]
            ));
        }
    }
    let k_scalar: Vec<f64> = ktensor.iter().map(|t| t[0][0]).collect();

    let mut ie_rat_facets = Vec::new();
    let mut ie_exp_facets = Vec::new();
    let mut ie_map_opt = None;
    let mut mixed_opt = None;
    let mut dof_map_opt = None;

    let mut k = if spec.has_infinite_element() {
        let mixed = MixedDiscretisation::from_simplex_mesh(mesh)?;
        let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
        let dof_map = MixedLagrangeDofMap::new(&mixed, space);
        let ie_map = resolve_ie_domains_mixed(&mixed, spec)?;
        let (rf, ef) = classify_ie_outer_facets_mixed(&mixed, &ie_map);
        let km = assemble_laplace_ie_mixed(&mixed, &dof_map, &k_scalar, Some(&ktensor), &ie_map);
        ie_rat_facets = rf;
        ie_exp_facets = ef;
        ie_map_opt = Some(ie_map);
        mixed_opt = Some(mixed);
        dof_map_opt = Some(dof_map);
        km
    } else if spec.materials.has_tensor(TensorKind::Conductivity) {
        assemble_laplace_tensor(mesh, order, &ktensor)
    } else {
        assemble_laplace(mesh, order, &k_scalar)
    };

    let (wb, wb_tb, has_perfusion) = resolve_cell_perfusion(&mesh.cell_labels, spec)?;
    if has_perfusion {
        k = k.add_scaled(&assemble_mass(mesh, order, &wb), 1.0);
    }
    let n = k.nrows();
    let k_vol_diag = k.diagonal();
    let mut warnings = Vec::new();
    let q = spec.materials.cell_values(mesh, "Q", Some(0.0))?;
    let mut f = if source.is_uniform() {
        if q.iter().any(|&x| x != 0.0) {
            assemble_source(mesh, order, &q)
        } else {
            vec![0.0; n]
        }
    } else {
        let extra = q.iter().any(|&x| x != 0.0).then_some(q.as_slice());
        assemble_source_field::<D, S>(mesh, order, source, 0.0, extra)?
    };
    if has_perfusion && wb_tb.iter().any(|&v| v != 0.0) {
        let fp = assemble_source(mesh, order, &wb_tb);
        for (fi, &pi) in f.iter_mut().zip(&fp) {
            *fi += pi;
        }
    }
    assemble_imported_heat_loads_simplex(mesh, order, spec, &mut f)?;
    let mut tfix: BTreeMap<i32, f64> = BTreeMap::new();
    let mut dirichlet_labels: BTreeSet<i32> = BTreeSet::new();
    let mut has_convection = false;
    let mut has_radiation = false;
    for bc in &spec.bcs {
        if let BcKind::FarField { order: ff_order, decay_power, center } = &bc.kind {
            if !(1..=2).contains(ff_order) {
                return Err(format!("far_field condition 'order' must be 1 or 2, got {ff_order}"));
            }
            if !decay_power.is_finite() || *decay_power <= 0.0 {
                return Err(format!("far_field condition 'decay_power' must be positive, got {decay_power}"));
            }
            if let Some(c) = center {
                if c.iter().any(|x| !x.is_finite()) {
                    return Err("far_field condition 'center' has a NaN or infinite coordinate".into());
                }
            }
        }
        for &lab in &bc.labels {
            match &bc.kind {
                BcKind::Temperature(t) => {
                    tfix.insert(lab, *t);
                    dirichlet_labels.insert(lab);
                }
                BcKind::Flux(q0) => {
                    if source.is_uniform() {
                        let l = assemble_boundary_load(mesh, &[lab], *q0, order);
                        f.iter_mut().zip(&l).for_each(|(a, b)| *a += b);
                    } else {
                        let l = assemble_boundary_load_field::<D, S>(mesh, &[lab], order, source, 0.0)?;
                        f.iter_mut().zip(&l).for_each(|(a, b)| *a += b);
                    }
                }
                BcKind::Convection { h, text } => {
                    has_convection |= *h != 0.0;
                    k = k.add_scaled(&assemble_boundary_mass(mesh, &[lab], order, *h), 1.0);
                    if source.is_uniform() {
                        let l = assemble_boundary_load(mesh, &[lab], h * text, order);
                        f.iter_mut().zip(&l).for_each(|(a, b)| *a += b);
                    } else {
                        let l = assemble_boundary_load_field::<D, S>(mesh, &[lab], order, source, 0.0)?;
                        f.iter_mut().zip(&l).for_each(|(a, b)| *a += b);
                    }
                }
                BcKind::Radiation { emissivity, view_factor, .. } => {
                    has_radiation |= *emissivity * *view_factor > 0.0;
                }
                BcKind::FarField { .. } | BcKind::InfiniteElement(_) => {}
                other => return Err(format!("'{}' is not a heat-transfer boundary condition", other.name())),
            }
        }
    }

    let ref_labels: Vec<i32> = tfix.keys().copied().collect();
    let k_perm = FarFieldPermittivity::Tensor(&ktensor);
    for bc in &spec.bcs {
        if let BcKind::FarField { order: ff_order, decay_power, center } = &bc.kind {
            let ff_labs: Vec<i32> = bc.labels.iter().copied().filter(|l| !tfix.contains_key(l)).collect();
            if !ff_labs.is_empty() {
                let c = center.unwrap_or_else(|| farfield_centroid(mesh, &ref_labels));
                let k_far = assemble_farfield_robin(mesh, &ff_labs, order, *ff_order, *decay_power, c, 1.0, k_perm);
                let ones = vec![1.0; n];
                let row_sums = k_far.matvec(&ones);
                if row_sums.iter().any(|&v| v > 0.0) {
                    has_convection = true;
                }
                if let Some(w) = check_farfield_robin_conductance(
                    mesh.dim,
                    mesh.bbox(),
                    n,
                    &ktensor,
                    &k_vol_diag,
                    &row_sums,
                    &ref_labels,
                    center.is_some(),
                ) {
                    warnings.push(w);
                }
                k = k.add_scaled(&k_far, 1.0);
                let t_inf = spec.farfield_t_inf;
                if t_inf != 0.0 {
                    for (fi, &rs) in f.iter_mut().zip(&row_sums) {
                        *fi += rs * t_inf;
                    }
                }
            }
        }
    }

    if !ie_exp_facets.is_empty() {
        if let (Some(mixed), Some(dof_map), Some(ie_map)) = (&mixed_opt, &dof_map_opt, &ie_map_opt) {
            let k_ie_rob = assemble_ie_outer_robin_mixed(mixed, dof_map, &ie_exp_facets, ie_map, 1.0, k_perm);
            let ones = vec![1.0; n];
            let row_sums = k_ie_rob.matvec(&ones);
            if row_sums.iter().any(|&v| v > 0.0) {
                has_convection = true;
            }
            k = k.add_scaled(&k_ie_rob, 1.0);
            let t_inf = spec.farfield_t_inf;
            if t_inf != 0.0 {
                for (fi, &rs) in f.iter_mut().zip(&row_sums) {
                    *fi += rs * t_inf;
                }
            }
        }
    }

    let (mut fixed, mut vals) = if tfix.is_empty() {
        (vec![], vec![])
    } else if source.is_uniform() {
        dirichlet_constraints(mesh, &tfix, order)
    } else {
        dirichlet_constraints_field::<D, S>(mesh, &dirichlet_labels, order, source, 0.0)
    };

    if !ie_rat_facets.is_empty() {
        if let (Some(mixed), Some(dof_map)) = (&mixed_opt, &dof_map_opt) {
            let fixed_set: BTreeSet<usize> = fixed.iter().copied().collect();
            let mut ie_dofs = BTreeSet::new();
            let mut fbuf = Vec::new();
            for &f_idx in &ie_rat_facets {
                dof_map.facet_dofs(mixed, f_idx, &mut fbuf);
                for &d in &fbuf {
                    if !fixed_set.contains(&d) {
                        ie_dofs.insert(d);
                    }
                }
            }
            if !ie_dofs.is_empty() {
                let mut pairs: Vec<(usize, f64)> = fixed.into_iter().zip(vals).collect();
                for d in ie_dofs {
                    pairs.push((d, spec.farfield_t_inf));
                }
                pairs.sort_by_key(|p| p.0);
                fixed = pairs.iter().map(|p| p.0).collect();
                vals = pairs.iter().map(|p| p.1).collect();
            }
        }
    }

    let is_singular_neumann = fixed.is_empty() && !has_convection && !has_radiation && !has_perfusion;
    if spec.study.is_heat_stationary() && is_singular_neumann {
        return Err("heat transfer needs a fixed-temperature, convection, or radiation boundary (or nonzero perfusion w_b; an all-insulated body with w_b = 0 has no unique solution)".into());
    }
    Ok(HeatSystem { k, f, ktensor, fixed, vals, has_convection, warnings })
}

/// Assembles a domain-wise conservatively projected per-cell heat source `cv` (`nc * mesh.nloc(order)`)
/// into a consistent Lagrange load vector `f_i = sum_c int_{K_c} phi_i Q_c(x) dV` of length `mesh.n_dofs(order)`.
pub(crate) fn assemble_imported_cell_heat_source_simplex(
    mesh: &Discretisation,
    order: usize,
    cv: &[f64],
) -> Result<Vec<f64>, String> {
    let nc = mesh.n_cells();
    let nloc = mesh.nloc(order);
    let n = mesh.n_dofs(order);
    if cv.len() != nc * nloc {
        return Err(format!(
            "projected per-cell 'heat_source' length {} does not match cells * nloc ({} * {} = {})",
            cv.len(),
            nc,
            nloc,
            nc * nloc
        ));
    }
    let re = RefElement::new(mesh.dim, order, (2 * order).max(2));
    let geo = geometry(mesh);
    let mut out = vec![0.0; n];
    let mut dofs = Vec::new();
    for c in 0..nc {
        mesh.cell_dofs(c, order, &mut dofs);
        let base = c * nloc;
        let vol = geo.vol[c];
        for q in 0..re.w.len() {
            let mut q_val = 0.0;
            for b in 0..nloc {
                q_val += re.n[q][b] * cv[base + b];
            }
            let wq = re.w[q] * vol * q_val;
            for a in 0..nloc {
                out[dofs[a]] += wq * re.n[q][a];
            }
        }
    }
    Ok(out)
}

pub(crate) fn assemble_imported_heat_loads_simplex(
    mesh: &Discretisation,
    order: usize,
    spec: &Problem,
    f: &mut [f64],
) -> Result<(), String> {
    if let Some(ref cv) = spec.heat_source_cell_nodes {
        let f_imp = assemble_imported_cell_heat_source_simplex(mesh, order, cv)?;
        for (fi, &bi) in f.iter_mut().zip(&f_imp) {
            *fi += bi;
        }
    }
    if let Some(ref hs) = spec.heat_source {
        let f_imp = assemble_imported_heat_source_simplex(mesh, order, hs)?;
        for (fi, &bi) in f.iter_mut().zip(&f_imp) {
            *fi += bi;
        }
    }
    for (hs, scale) in &spec.heat_source_extra {
        let f_imp = assemble_imported_heat_source_simplex(mesh, order, hs)?;
        for (fi, &bi) in f.iter_mut().zip(&f_imp) {
            *fi += bi * *scale;
        }
    }
    Ok(())
}

/// Assembles an imported volumetric `heat_source` vector (`W/m^3`, cellwise or P1/P2 nodal) into a consistent
/// Lagrange load vector `f_i = int_Omega phi_i Q_imp(x) dV` of length `mesh.n_dofs(order)`.
pub(crate) fn assemble_imported_heat_source_simplex(
    mesh: &Discretisation,
    order: usize,
    hs: &[f64],
) -> Result<Vec<f64>, String> {
    let n = mesh.n_dofs(order);
    let nv = mesh.n_points();
    let nc = mesh.n_cells();
    let n2 = mesh.n_dofs(2);
    if hs.len() == n {
        let m1 = assemble_mass(mesh, order, &vec![1.0; nc]);
        Ok(m1.matvec(hs))
    } else if hs.len() == nc {
        Ok(assemble_source(mesh, order, hs))
    } else if order == 2 && hs.len() == nv {
        let mut q2 = vec![0.0; n];
        q2[..nv].copy_from_slice(hs);
        for (e, &(a, b)) in mesh.edges().iter().enumerate() {
            q2[nv + e] = 0.5 * (hs[a as usize] + hs[b as usize]);
        }
        let m1 = assemble_mass(mesh, 2, &vec![1.0; nc]);
        Ok(m1.matvec(&q2))
    } else if order == 1 && hs.len() == n2 {
        let re1 = RefElement::new(mesh.dim, 1, 4);
        let qrule = quad_rule(mesh.dim, 4);
        let geo = geometry(mesh);
        let shapes2: Vec<Vec<f64>> = qrule.lam.iter().map(|lam| shape(lam, 2).0).collect();
        let mut out = vec![0.0; n];
        let mut d1 = Vec::new();
        let mut d2 = Vec::new();
        for c in 0..nc {
            mesh.cell_dofs(c, 1, &mut d1);
            mesh.cell_dofs(c, 2, &mut d2);
            for q in 0..re1.w.len() {
                let q_val: f64 = shapes2[q].iter().zip(&d2).map(|(&nb, &gd)| nb * hs[gd]).sum();
                let wq = re1.w[q] * geo.vol[c] * q_val;
                for a in 0..re1.nloc {
                    out[d1[a]] += wq * re1.n[q][a];
                }
            }
        }
        Ok(out)
    } else {
        Err(format!(
            "imported 'heat_source' length {} does not match mesh DOFs ({n}), vertices ({nv}), P2 DOFs ({n2}), or cells ({nc})",
            hs.len()
        ))
    }
}

fn assemble_imported_cell_heat_source_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    cv: &[f64],
    axisymmetric: bool,
) -> Result<Vec<f64>, String> {
    let space = dof_map.space;
    let stride = mixed.max_lagrange_nloc(space);
    let nc = mixed.n_cells();
    let expected = nc * stride;
    if cv.len() != expected {
        return Err(format!(
            "imported mixed cell 'heat_source' has {} values; expected {expected} ({nc} cells * {stride} stride)",
            cv.len()
        ));
    }
    let order = space.order();
    let mut f = vec![0.0; dof_map.n_dofs];
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    for c in 0..nc {
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let deg = if iso.curved || axisymmetric { (2 * order + 4).max(8) } else { (2 * order).max(2) };
        let qrule = quad_rule_mixed(ct, deg);
        let cdofs = dof_map.cell_dofs(c);
        let nloc_c = cdofs.len();
        let row = &cv[c * stride..c * stride + nloc_c];
        for (xi, &wq_ref) in qrule.pts.iter().zip(&qrule.w) {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let wq = wq_ref * jac.det.abs() * axi_weight(jac.x, axisymmetric);
            let q_qp: f64 = vals[..nloc_c].iter().zip(row).map(|(&na, &qv)| na * qv).sum();
            for (a, &gd) in cdofs.iter().enumerate() {
                f[gd] += wq * q_qp * vals[a];
            }
        }
    }
    Ok(f)
}

fn assemble_imported_heat_source_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    hs: &[f64],
    axisymmetric: bool,
) -> Result<Vec<f64>, String> {
    let n = dof_map.n_dofs;
    let nv = mixed.n_points();
    let nc = mixed.n_cells();
    if hs.len() == n {
        let m1 = assemble_mass_mixed_weighted(mixed, dof_map, &vec![1.0; nc], axisymmetric);
        Ok(m1.matvec(hs))
    } else if hs.len() == nc {
        Ok(assemble_source_mixed_weighted(mixed, dof_map, hs, axisymmetric))
    } else if hs.len() == nv {
        let mut qm = vec![0.0; n];
        qm[..nv].copy_from_slice(&hs[..nv]);
        for (e, &(a, b)) in mixed.edges.iter().enumerate() {
            if nv + e < n {
                qm[nv + e] = 0.5 * (hs[a as usize] + hs[b as usize]);
            }
        }
        let m1 = assemble_mass_mixed_weighted(mixed, dof_map, &vec![1.0; nc], axisymmetric);
        Ok(m1.matvec(&qm))
    } else {
        Err(format!(
            "imported 'heat_source' length {} does not match mixed DOFs ({n}), vertices ({nv}), or cells ({nc})",
            hs.len()
        ))
    }
}

fn heat_fields_with_spec(
    mesh: &Discretisation,
    spec: &Problem,
    t: &[f64],
    ktensor: &[M3],
    order: usize,
) -> (Vec<Field>, Vec<CellField>) {
    if spec.k_curves.is_empty() {
        return heat_fields_inner(mesh, t, ktensor, order, spec.compute_cell_fields);
    }
    let d = mesh.dim;
    let nc = mesh.n_cells();
    let nloc = mesh.nloc(order);
    let mut g = gradients_at_nodes(mesh, t, 1, order);
    let mut pd = Vec::new();
    for c in 0..nc {
        mesh.cell_dofs(c, order, &mut pd);
        let dom = mesh.cell_labels[c];
        for a in 0..nloc {
            let base = (c * nloc + a) * d;
            let gv: Vec<f64> = g[base..base + d].to_vec();
            let kc = match spec.k_curves.get(&dom) {
                Some((curve, euler)) => femcore::section::plane_tensor(&curve.eval_matrix_global(t[pd[a]], *euler), d),
                None => ktensor[c],
            };
            for i in 0..d {
                g[base + i] = -(0..d).map(|j| kc[i][j] * gv[j]).sum::<f64>();
            }
        }
    }
    let q = node_average(mesh, &g, d, order);
    let qc = components(&q, d);
    let names = femcore::section::component_names(d);
    let fields = vec![Field::scalar("T", "K", t.to_vec()), Field::vector("q", "W/m^2", names, &qc)];
    let cell_fields = if spec.compute_cell_fields {
        let mut cf = CellFields::new(mesh, order);
        cf.push_real("T", "K", cell_values_at_nodes(mesh, t, order));
        cf.push_components("q", names, "W/m^2", &g);
        cell_fields_of(&cf)
    } else {
        Vec::new()
    };
    (fields, cell_fields)
}

fn radiation_facet_rule(facet_dim: usize) -> Quad {
    if facet_dim == 1 {
        // 5-point Gauss-Legendre rule on [0, 1] (exact to degree 9 for T^4 * phi_a)
        let s = 2.0 * (10.0_f64 / 7.0).sqrt();
        let x1 = (5.0 - s).sqrt() / 3.0;
        let x2 = (5.0 + s).sqrt() / 3.0;
        let w0 = 128.0 / 225.0;
        let w1 = (322.0 + 13.0 * 70.0_f64.sqrt()) / 900.0;
        let w2 = (322.0 - 13.0 * 70.0_f64.sqrt()) / 900.0;
        let xs = [-x2, -x1, 0.0, x1, x2];
        let ws = [w2, w1, w0, w1, w2];
        Quad {
            lam: xs.iter().map(|&xi| vec![0.5 * (1.0 - xi), 0.5 * (1.0 + xi)]).collect(),
            w: ws.iter().map(|&w| 0.5 * w).collect(),
        }
    } else {
        quad_rule(2, 4)
    }
}

#[derive(Clone)]
struct RadFacetSimplex {
    dofs: Vec<usize>,
    measure: f64,
    alpha_rad: f64,
    t_amb4: f64,
    t_ambient: f64,
}

fn collect_radiation_facets_simplex(mesh: &Discretisation, spec: &Problem) -> Vec<RadFacetSimplex> {
    let mut out = Vec::new();
    let mut dofs = Vec::new();
    for bc in &spec.bcs {
        if let BcKind::Radiation { emissivity, t_ambient, view_factor } = bc.kind {
            let alpha = emissivity * view_factor * SIGMA_SB;
            if alpha <= 0.0 {
                continue;
            }
            let t_amb4 = t_ambient.powi(4);
            for f in facets_with(mesh, &bc.labels) {
                mesh.facet_dofs(f, spec.order, &mut dofs);
                let m = facet_measure(mesh, f);
                if m > 0.0 {
                    out.push(RadFacetSimplex { dofs: dofs.clone(), measure: m, alpha_rad: alpha, t_amb4, t_ambient });
                }
            }
        }
    }
    out
}

fn assemble_linear_boundary_robin_simplex(mesh: &Discretisation, spec: &Problem, ktensor: &[M3]) -> Csr {
    let order = spec.order;
    let n = mesh.n_dofs(order);
    let mut k_bnd = Csr::zeros(n, n);
    let mut tfix: BTreeSet<i32> = BTreeSet::new();
    for bc in &spec.bcs {
        for &lab in &bc.labels {
            match &bc.kind {
                BcKind::Temperature(_) => {
                    tfix.insert(lab);
                }
                BcKind::Convection { h, .. } if *h != 0.0 => {
                    k_bnd = k_bnd.add_scaled(&assemble_boundary_mass(mesh, &[lab], order, *h), 1.0);
                }
                _ => {}
            }
        }
    }
    let ref_labels: Vec<i32> = tfix.iter().copied().collect();
    let k_perm = FarFieldPermittivity::Tensor(ktensor);
    for bc in &spec.bcs {
        if let BcKind::FarField { order: ff_order, decay_power, center } = &bc.kind {
            let ff_labs: Vec<i32> = bc.labels.iter().copied().filter(|l| !tfix.contains(l)).collect();
            if !ff_labs.is_empty() {
                let c = center.unwrap_or_else(|| farfield_centroid(mesh, &ref_labels));
                let k_far = assemble_farfield_robin(mesh, &ff_labs, order, *ff_order, *decay_power, c, 1.0, k_perm);
                k_bnd = k_bnd.add_scaled(&k_far, 1.0);
            }
        }
    }
    if spec.has_infinite_element() {
        if let Ok(mixed) = MixedDiscretisation::from_simplex_mesh(mesh) {
            let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
            let dof_map = MixedLagrangeDofMap::new(&mixed, space);
            if let Ok(ie_map) = resolve_ie_domains_mixed(&mixed, spec) {
                let (_, ie_exp_facets) = classify_ie_outer_facets_mixed(&mixed, &ie_map);
                if !ie_exp_facets.is_empty() {
                    let k_ie_rob =
                        assemble_ie_outer_robin_mixed(&mixed, &dof_map, &ie_exp_facets, &ie_map, 1.0, k_perm);
                    k_bnd = k_bnd.add_scaled(&k_ie_rob, 1.0);
                }
            }
        }
    }
    k_bnd
}

fn build_simplex_free_csr_template(
    mesh: &Discretisation,
    order: usize,
    n_free: usize,
    inv_free: &[usize],
    rad_facets: &[RadFacetSimplex],
    extra_ff: &Csr,
) -> (Vec<usize>, Vec<u32>) {
    let mut rows: Vec<Vec<u32>> = vec![Vec::new(); n_free];
    for r in 0..n_free {
        rows[r].push(r as u32);
    }
    for r in 0..extra_ff.nrows() {
        rows[r].extend_from_slice(extra_ff.row(r).0);
    }
    let mut dofs = Vec::new();
    for c in 0..mesh.n_cells() {
        mesh.cell_dofs(c, order, &mut dofs);
        for &ga in &dofs {
            let ra = inv_free[ga];
            if ra == usize::MAX {
                continue;
            }
            for &gb in &dofs {
                let rb = inv_free[gb];
                if rb != usize::MAX {
                    rows[ra].push(rb as u32);
                }
            }
        }
    }
    for rf in rad_facets {
        for &ga in &rf.dofs {
            let ra = inv_free[ga];
            if ra == usize::MAX {
                continue;
            }
            for &gb in &rf.dofs {
                let rb = inv_free[gb];
                if rb != usize::MAX {
                    rows[ra].push(rb as u32);
                }
            }
        }
    }
    let mut indptr = Vec::with_capacity(n_free + 1);
    indptr.push(0);
    let mut indices = Vec::new();
    for row in &mut rows {
        row.sort_unstable();
        row.dedup();
        indices.extend_from_slice(row);
        indptr.push(indices.len());
    }
    (indptr, indices)
}

#[inline]
fn add_to_csr_template(indptr: &[usize], indices: &[u32], values: &mut [f64], row: usize, col: usize, val: f64) {
    if val == 0.0 {
        return;
    }
    let range = indptr[row]..indptr[row + 1];
    let col_u32 = col as u32;
    if let Ok(pos) = indices[range.clone()].binary_search(&col_u32) {
        values[range.start + pos] += val;
    }
}

fn copy_csr_into_template(src: &Csr, indptr: &[usize], indices: &[u32], values: &mut [f64]) {
    for r in 0..src.nrows() {
        let (cols, vals) = src.row(r);
        let range = indptr[r]..indptr[r + 1];
        for (&c, &v) in cols.iter().zip(vals) {
            if v != 0.0 {
                if let Ok(pos) = indices[range.clone()].binary_search(&c) {
                    values[range.start + pos] += v;
                }
            }
        }
    }
}

/// Solves nonlinear stationary and transient (BDF2) heat transfer via `femcore::linalg::snes::newton`
/// with exact analytical radiation (`+4 eps F sigma_SB T^3`) and material (`k'(T)`, `Cp'(T)`) tangents
/// and fixed symbolic factorization reuse across Newton steps.
fn solve_nonlinear_heat_states_simplex<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    sys: &HeatSystem,
    source: &S,
    opts: Option<TransientHeatOptions>,
) -> Result<(HeatStates, DfsDiag), String> {
    let dim = mesh.dim;
    let order = spec.order;
    let n = sys.k.nrows();
    let free = free_dofs(n, &sys.fixed);
    let n_free = free.len();
    let mut inv_free = vec![usize::MAX; n];
    for (r, &gd) in free.iter().enumerate() {
        inv_free[gd] = r;
    }

    let rad_facets = collect_radiation_facets_simplex(mesh, spec);
    let has_rad = !rad_facets.is_empty();
    let has_k_curve = !spec.k_curves.is_empty();
    let frule = radiation_facet_rule(dim - 1);
    let fshapes: Vec<Vec<f64>> = frule.lam.iter().map(|lam| shape(lam, order).0).collect();

    let deg = (2 * order).max(2);
    let re = RefElement::new(dim, order, deg);
    let geo = geometry(mesh);

    // Base linear matrix on free DOFs when k is constant, or linear Robin + perfusion matrix when k(T) varies
    let k_lin_full = if has_k_curve {
        let mut kl = assemble_linear_boundary_robin_simplex(mesh, spec, &sys.ktensor);
        let (wb, _, has_perf) = resolve_cell_perfusion(&mesh.cell_labels, spec)?;
        if has_perf {
            kl = kl.add_scaled(&assemble_mass(mesh, order, &wb), 1.0);
        }
        kl
    } else {
        sys.k.clone()
    };
    let k_lin_ff = k_lin_full.submatrix(&free, &free);
    let k_lin_fx = k_lin_full.submatrix(&free, &sys.fixed);

    let (indptr, indices) = build_simplex_free_csr_template(mesh, order, n_free, &inv_free, &rad_facets, &k_lin_ff);

    // Helper evaluating stationary internal + radiation forces on `u_free` (given fixed `u_dir`)
    let eval_stat_res = |u_free: &[f64], u_dir: &[f64], f_load: &[f64], out: &mut [f64]| {
        if n_free == 0 {
            return;
        }
        let mut t_full = vec![0.0; n];
        for (&gd, &v) in sys.fixed.iter().zip(u_dir) {
            t_full[gd] = v;
        }
        for (r, &gd) in free.iter().enumerate() {
            t_full[gd] = u_free[r];
        }

        // Guard against non-physical negative absolute temperature on radiation facets during line search
        if has_rad {
            for rf in &rad_facets {
                for fshape in &fshapes {
                    let tq: f64 = fshape.iter().zip(&rf.dofs).map(|(&na, &gd)| na * t_full[gd]).sum();
                    if !tq.is_finite() || tq < 0.0 {
                        out.fill(f64::NAN);
                        return;
                    }
                }
            }
        }

        let kx = if sys.fixed.is_empty() { vec![0.0; n_free] } else { k_lin_fx.matvec(u_dir) };
        let ku = k_lin_ff.matvec(u_free);
        for r in 0..n_free {
            out[r] = ku[r] + kx[r] - f_load[free[r]];
        }

        if has_k_curve {
            let chunks: Vec<usize> = (0..mesh.n_cells()).collect();
            let parts = femcore::par::map_chunks(&chunks, 256, |slice| {
                let mut loc = vec![0.0; n_free];
                let mut dofs = Vec::new();
                let mut grad = vec![0.0; re.nloc * dim];
                for &c in slice {
                    mesh.cell_dofs(c, order, &mut dofs);
                    let dom = mesh.cell_labels[c];
                    for q in 0..re.w.len() {
                        shape_gradients(&re, &geo, c, q, &mut grad);
                        let mut tq = 0.0;
                        let mut gt = [0.0; 3];
                        for a in 0..re.nloc {
                            let ta = t_full[dofs[a]];
                            tq += ta * re.n[q][a];
                            for i in 0..dim {
                                gt[i] += ta * grad[a * dim + i];
                            }
                        }
                        let kc = match spec.k_curves.get(&dom) {
                            Some((curve, euler)) => {
                                femcore::section::plane_tensor(&curve.eval_matrix_global(tq, *euler), dim)
                            }
                            None => sys.ktensor[c],
                        };
                        let mut flux = [0.0; 3];
                        for i in 0..dim {
                            for j in 0..dim {
                                flux[i] += kc[i][j] * gt[j];
                            }
                        }
                        let wq = re.w[q] * geo.vol[c];
                        for a in 0..re.nloc {
                            let ra = inv_free[dofs[a]];
                            if ra != usize::MAX {
                                let mut dot = 0.0;
                                for i in 0..dim {
                                    dot += grad[a * dim + i] * flux[i];
                                }
                                loc[ra] += wq * dot;
                            }
                        }
                    }
                }
                loc
            });
            for part in parts {
                for r in 0..n_free {
                    out[r] += part[r];
                }
            }
        }

        for rf in &rad_facets {
            for (q, fshape) in fshapes.iter().enumerate() {
                let tq: f64 = fshape.iter().zip(&rf.dofs).map(|(&na, &gd)| na * t_full[gd]).sum();
                let q_rad = rf.alpha_rad * (tq.powi(4) - rf.t_amb4);
                let wq = frule.w[q] * rf.measure * q_rad;
                for (a, &gd) in rf.dofs.iter().enumerate() {
                    let ra = inv_free[gd];
                    if ra != usize::MAX {
                        out[ra] += wq * fshape[a];
                    }
                }
            }
        }
    };

    let eval_stat_jac_values = |u_free: &[f64], u_dir: &[f64], values: &mut [f64]| {
        values.fill(0.0);
        copy_csr_into_template(&k_lin_ff, &indptr, &indices, values);

        let mut t_full = vec![0.0; n];
        for (&gd, &v) in sys.fixed.iter().zip(u_dir) {
            t_full[gd] = v;
        }
        for (r, &gd) in free.iter().enumerate() {
            t_full[gd] = u_free[r];
        }

        if has_k_curve {
            let nloc = re.nloc;
            let chunks: Vec<usize> = (0..mesh.n_cells()).collect();
            let parts = femcore::par::map_chunks(&chunks, 256, |slice| {
                let mut triplets: Vec<(usize, usize, f64)> = Vec::with_capacity(slice.len() * nloc * nloc);
                let mut dofs = Vec::new();
                let mut grad = vec![0.0; nloc * dim];
                let mut ke = vec![0.0; nloc * nloc];
                for &c in slice {
                    ke.fill(0.0);
                    mesh.cell_dofs(c, order, &mut dofs);
                    let dom = mesh.cell_labels[c];
                    for q in 0..re.w.len() {
                        shape_gradients(&re, &geo, c, q, &mut grad);
                        let mut tq = 0.0;
                        let mut gt = [0.0; 3];
                        for a in 0..nloc {
                            let ta = t_full[dofs[a]];
                            tq += ta * re.n[q][a];
                            for i in 0..dim {
                                gt[i] += ta * grad[a * dim + i];
                            }
                        }
                        let (kc, dkc) = match spec.k_curves.get(&dom) {
                            Some((curve, euler)) => (
                                femcore::section::plane_tensor(&curve.eval_matrix_global(tq, *euler), dim),
                                femcore::section::plane_tensor(&curve.eval_matrix_deriv_global(tq, *euler), dim),
                            ),
                            None => (sys.ktensor[c], [[0.0; 3]; 3]),
                        };
                        let mut dflux = [0.0; 3];
                        for i in 0..dim {
                            for j in 0..dim {
                                dflux[i] += dkc[i][j] * gt[j];
                            }
                        }
                        let wq = re.w[q] * geo.vol[c];
                        for a in 0..nloc {
                            let mut kg_a = [0.0; 3];
                            let mut ga_dot_dflux = 0.0;
                            for i in 0..dim {
                                ga_dot_dflux += grad[a * dim + i] * dflux[i];
                                for j in 0..dim {
                                    kg_a[i] += kc[j][i] * grad[a * dim + j];
                                }
                            }
                            for b in 0..nloc {
                                let mut diff_ab = 0.0;
                                for i in 0..dim {
                                    diff_ab += kg_a[i] * grad[b * dim + i];
                                }
                                ke[a * nloc + b] += wq * (diff_ab + ga_dot_dflux * re.n[q][b]);
                            }
                        }
                    }
                    for a in 0..nloc {
                        let ra = inv_free[dofs[a]];
                        if ra == usize::MAX {
                            continue;
                        }
                        for b in 0..nloc {
                            let rb = inv_free[dofs[b]];
                            if rb != usize::MAX {
                                triplets.push((ra, rb, ke[a * nloc + b]));
                            }
                        }
                    }
                }
                triplets
            });
            for part in parts {
                for (ra, rb, v) in part {
                    add_to_csr_template(&indptr, &indices, values, ra, rb, v);
                }
            }
        }

        for rf in &rad_facets {
            let nfloc = rf.dofs.len();
            for (q, fshape) in fshapes.iter().enumerate() {
                let tq: f64 = fshape.iter().zip(&rf.dofs).map(|(&na, &gd)| na * t_full[gd]).sum();
                let h_tan = 4.0 * rf.alpha_rad * tq.max(0.0).powi(3);
                let wq = frule.w[q] * rf.measure * h_tan;
                for a in 0..nfloc {
                    let ra = inv_free[rf.dofs[a]];
                    if ra == usize::MAX {
                        continue;
                    }
                    for b in 0..nfloc {
                        let rb = inv_free[rf.dofs[b]];
                        if rb != usize::MAX {
                            add_to_csr_template(&indptr, &indices, values, ra, rb, wq * fshape[a] * fshape[b]);
                        }
                    }
                }
            }
        }
    };

    let mut log = Vec::new();
    match &spec.study {
        Study::HeatStationary => {
            if sys.fixed.is_empty() && !sys.has_convection && !spec.has_radiation() {
                return Err("heat transfer needs a fixed-temperature, convection, or radiation boundary (an all-insulated body has no unique solution)".into());
            }
            if n_free == 0 {
                let mut t = vec![0.0; n];
                for (&gd, &v) in sys.fixed.iter().zip(&sys.vals) {
                    t[gd] = v;
                }
                let mut diag = DfsDiag::new("snes_newton");
                for w in &sys.warnings {
                    log.push(format!("warning [{}]: {}", w.code, w.message));
                    diag.push_warning(&w.code, w.severity, w.message.clone());
                }
                return Ok((HeatStates { times: vec![], temps: vec![t], log }, diag));
            }
            // Linearized positive-definite warm start `u0`
            let mut ref_sum = 0.0;
            let mut ref_cnt = 0usize;
            for &v in &sys.vals {
                if v > 0.0 {
                    ref_sum += v;
                    ref_cnt += 1;
                }
            }
            for rf in &rad_facets {
                if rf.t_ambient > 0.0 {
                    ref_sum += rf.t_ambient;
                    ref_cnt += 1;
                }
            }
            let t_ref_init = if ref_cnt > 0 { (ref_sum / ref_cnt as f64).max(4.0) } else { 293.15 };

            let mut k_init = sys.k.clone();
            let mut f_init = sys.f.clone();
            for bc in &spec.bcs {
                if let BcKind::Radiation { emissivity, t_ambient, view_factor } = bc.kind {
                    let alpha = emissivity * view_factor * SIGMA_SB;
                    if alpha > 0.0 {
                        let h0 = 4.0 * alpha * t_ref_init.powi(3);
                        let q0 = alpha * (3.0 * t_ref_init.powi(4) + t_ambient.powi(4));
                        k_init = k_init.add_scaled(&assemble_boundary_mass(mesh, &bc.labels, order, h0), 1.0);
                        let l0 = assemble_boundary_load(mesh, &bc.labels, q0, order);
                        for (fi, &li) in f_init.iter_mut().zip(&l0) {
                            *fi += li;
                        }
                    }
                }
            }
            let k_init_ff = k_init.submatrix(&free, &free);
            let k_init_fx = k_init.submatrix(&free, &sys.fixed);
            let kx0 = if sys.fixed.is_empty() { vec![0.0; n_free] } else { k_init_fx.matvec(&sys.vals) };
            let rhs0: Vec<f64> = free.iter().enumerate().map(|(r, &gd)| f_init[gd] - kx0[r]).collect();
            let mut u0 = DirectSolver::new(&k_init_ff, true)
                .and_then(|s| s.try_solve(&rhs0))
                .unwrap_or_else(|_| vec![t_ref_init; n_free]);
            if has_rad {
                for v in &mut u0 {
                    if !v.is_finite() || *v <= 0.0 {
                        *v = t_ref_init.max(1.0);
                    }
                }
            }

            let rhs_scale = rhs0.iter().map(|x| x * x).sum::<f64>().sqrt().max(1.0);
            let diag_ku_scale: f64 =
                k_init_ff.diagonal().iter().zip(&u0).map(|(d, u)| (d * u).powi(2)).sum::<f64>().sqrt();
            let res_scale = rhs_scale.max(diag_ku_scale);
            let user_tol = if spec.tol > 0.0 { spec.tol } else { 1e-10 };
            let n_opts = NewtonOptions {
                rtol: user_tol.min(1e-10),
                atol: (user_tol * 1e-2).clamp(1e-13, 1e-10) * res_scale,
                stol: 1e-14,
                max_it: 50,
                line_search: LineSearch::Backtracking { c: 1e-4, alpha_min: 1e-8 },
                definiteness: if has_k_curve { Definiteness::General } else { Definiteness::PositiveDefinite },
                jacobian_lag: 1,
            };
            let mut f_fn = |u: &[f64], fx: &mut [f64]| eval_stat_res(u, &sys.vals, &sys.f, fx);
            let mut jac_fn = |u: &[f64]| -> Csr {
                let mut values = vec![0.0; indptr[n_free]];
                eval_stat_jac_values(u, &sys.vals, &mut values);
                Csr::try_new(n_free, n_free, indptr.clone(), indices.clone(), values)
                    .expect("fixed-pattern nonlinear thermal Jacobian CSR")
            };
            let nl = newton(&mut f_fn, &mut jac_fn, &u0, &n_opts)
                .map_err(|e| format!("nonlinear thermal Newton linear solve failed: {e}"))?;
            let last_norm = nl.residual_norms.last().copied().unwrap_or(f64::NAN);
            if !nl.reason.is_converged() {
                return Err(format!(
                    "nonlinear thermal Newton solver failed to converge ({:?} after {} iterations, residual {:.3e})",
                    nl.reason, nl.iterations, last_norm
                ));
            }

            let mut t_sol = vec![0.0; n];
            for (&gd, &v) in sys.fixed.iter().zip(&sys.vals) {
                t_sol[gd] = v;
            }
            for (r, &gd) in free.iter().enumerate() {
                t_sol[gd] = nl.x[r];
            }

            let mut diag = DfsDiag::new("snes_newton");
            diag.iterations = Some(nl.iterations);
            diag.converged = true;
            diag.max_algebraic_residual = last_norm / res_scale;
            log.push(format!(
                "nonlinear heat Newton: {} iteration(s), {} symbolic factorisation(s), residual {:.2e}",
                nl.iterations, nl.symbolic_analyses, diag.max_algebraic_residual
            ));
            Ok((HeatStates { times: vec![], temps: vec![t_sol], log }, diag))
        }
        Study::HeatTransient { t_end, n_out, t0: t0_expr } => {
            check_transient_heat_guards(spec)?;
            if *t_end <= 0.0 || *n_out < 1 {
                return Err("end time must be positive and at least one output time is needed".into());
            }
            let rho = spec.materials.cell_values(mesh, "rho", Some(1.0))?;
            let cp_const = spec.materials.cell_values(mesh, "Cp", Some(1.0))?;
            let has_cp_curve = !spec.cp_curves.is_empty();
            let rcp_const: Vec<f64> = rho.iter().zip(&cp_const).map(|(a, b)| a * b).collect();
            let m_const = (!has_cp_curve).then(|| assemble_mass(mesh, order, &rcp_const));
            let m_const_ff = m_const.as_ref().map(|m| m.submatrix(&free, &free));
            let m_const_fx = m_const.as_ref().map(|m| m.submatrix(&free, &sys.fixed));

            let times: Vec<f64> = (0..=*n_out).map(|j| t_end * j as f64 / *n_out as f64).collect();
            let sub = opts.map_or(8, |o| o.bdf2_substeps).max(1);

            let mut dirichlet_labels = BTreeSet::new();
            for bc in &spec.bcs {
                if matches!(bc.kind, BcKind::Temperature(_)) {
                    dirichlet_labels.extend(bc.labels.iter().copied());
                }
            }
            let coords = mesh.dof_coordinates(order);
            let mut t0_vec = eval_at(t0_expr, &coords, dim).map_err(|e| format!("initial temperature: {e}"))?;
            let ud_prev = if source.is_uniform() {
                sys.vals.clone()
            } else if dirichlet_labels.is_empty() {
                vec![]
            } else {
                dirichlet_constraints_field::<D, S>(mesh, &dirichlet_labels, order, source, 0.0).1
            };
            for (&gd, &v) in sys.fixed.iter().zip(&ud_prev) {
                t0_vec[gd] = v;
            }

            let mut out = vec![vec![0.0; n]; times.len()];
            out[0].copy_from_slice(&t0_vec);
            if n_free == 0 {
                for j in 1..times.len() {
                    let ud_j = if source.is_uniform() {
                        sys.vals.clone()
                    } else {
                        dirichlet_constraints_field::<D, S>(mesh, &dirichlet_labels, order, source, times[j]).1
                    };
                    for (&gd, &v) in sys.fixed.iter().zip(&ud_j) {
                        out[j][gd] = v;
                    }
                }
                return Ok((HeatStates { times, temps: out, log }, DfsDiag::new("snes_newton_bdf2")));
            }

            let def = if has_k_curve || has_cp_curve { Definiteness::General } else { Definiteness::PositiveDefinite };

            if spec.time_stepper == "adaptive" {
                let rad_on = spec.has_radiation();
                let mut dirichlet_at = |t_time: f64| -> Result<Vec<f64>, String> {
                    if source.is_uniform() {
                        Ok(sys.vals.clone())
                    } else if dirichlet_labels.is_empty() {
                        Ok(vec![])
                    } else {
                        Ok(dirichlet_constraints_field::<D, S>(mesh, &dirichlet_labels, order, source, t_time).1)
                    }
                };
                let mut step_solver = |t_time: f64,
                                       dt_s: f64,
                                       alpha_0: f64,
                                       u_hist_free: &[f64],
                                       d_next: &[f64],
                                       d_hist: &[f64],
                                       u_guess: &[f64]|
                 -> Result<(Option<Vec<f64>>, usize, f64), String> {
                    let f_step = if source.is_uniform() {
                        sys.f.clone()
                    } else {
                        let (mut fs, _) = assemble_heat_forcing_and_dirichlet_at::<D, S>(
                            mesh,
                            spec,
                            source,
                            t_time,
                            &dirichlet_labels,
                        )?;
                        let _ = &mut fs;
                        fs
                    };
                    let mut t_hist_full = vec![0.0; n];
                    for (k_i, &gd) in sys.fixed.iter().enumerate() {
                        t_hist_full[gd] = d_hist[k_i];
                    }
                    for (r, &gd) in free.iter().enumerate() {
                        t_hist_full[gd] = u_hist_free[r];
                    }
                    let d_bdf: Vec<f64> =
                        (0..sys.fixed.len()).map(|k_i| (alpha_0 * d_next[k_i] - d_hist[k_i]) / dt_s).collect();

                    let mut step_res = |u: &[f64], fx: &mut [f64]| {
                        eval_stat_res(u, d_next, &f_step, fx);
                        if fx.first().is_some_and(|v| !v.is_finite()) {
                            return;
                        }
                        if let (Some(mff), Some(mfx)) = (&m_const_ff, &m_const_fx) {
                            let du: Vec<f64> =
                                u.iter().zip(u_hist_free).map(|(&ui, &uhi)| (alpha_0 * ui - uhi) / dt_s).collect();
                            let m_du = mff.matvec(&du);
                            let m_dd = if sys.fixed.is_empty() { vec![0.0; n_free] } else { mfx.matvec(&d_bdf) };
                            for r in 0..n_free {
                                fx[r] += m_du[r] + m_dd[r];
                            }
                        } else {
                            let mut t_full = vec![0.0; n];
                            for (&gd, &v) in sys.fixed.iter().zip(d_next) {
                                t_full[gd] = v;
                            }
                            for (r, &gd) in free.iter().enumerate() {
                                t_full[gd] = u[r];
                            }
                            let chunks: Vec<usize> = (0..mesh.n_cells()).collect();
                            let parts = femcore::par::map_chunks(&chunks, 256, |slice| {
                                let mut loc = vec![0.0; n_free];
                                let mut dofs = Vec::new();
                                for &c in slice {
                                    mesh.cell_dofs(c, order, &mut dofs);
                                    let dom = mesh.cell_labels[c];
                                    let rho_c = rho[c];
                                    for q in 0..re.w.len() {
                                        let mut tq = 0.0;
                                        let mut thq = 0.0;
                                        for a in 0..re.nloc {
                                            let na = re.n[q][a];
                                            tq += t_full[dofs[a]] * na;
                                            thq += t_hist_full[dofs[a]] * na;
                                        }
                                        let cp_q = spec.cp_curves.get(&dom).map_or(cp_const[c], |cv| cv.eval(tq));
                                        let rate = (alpha_0 * tq - thq) / dt_s;
                                        let wq = re.w[q] * geo.vol[c] * rho_c * cp_q * rate;
                                        for a in 0..re.nloc {
                                            let ra = inv_free[dofs[a]];
                                            if ra != usize::MAX {
                                                loc[ra] += wq * re.n[q][a];
                                            }
                                        }
                                    }
                                }
                                loc
                            });
                            for part in parts {
                                for r in 0..n_free {
                                    fx[r] += part[r];
                                }
                            }
                        }
                    };
                    let mut step_jac = |u: &[f64]| -> Csr {
                        let mut values = vec![0.0; indptr[n_free]];
                        eval_stat_jac_values(u, d_next, &mut values);
                        if let Some(mff) = &m_const_ff {
                            let scale_m = alpha_0 / dt_s;
                            for r in 0..mff.nrows() {
                                let (cols, vals) = mff.row(r);
                                let range = indptr[r]..indptr[r + 1];
                                for (&c_col, &v) in cols.iter().zip(vals) {
                                    if v != 0.0 {
                                        if let Ok(pos) = indices[range.clone()].binary_search(&c_col) {
                                            values[range.start + pos] += scale_m * v;
                                        }
                                    }
                                }
                            }
                        } else {
                            let mut t_full = vec![0.0; n];
                            for (&gd, &v) in sys.fixed.iter().zip(d_next) {
                                t_full[gd] = v;
                            }
                            for (r, &gd) in free.iter().enumerate() {
                                t_full[gd] = u[r];
                            }
                            let nloc = re.nloc;
                            let chunks: Vec<usize> = (0..mesh.n_cells()).collect();
                            let parts = femcore::par::map_chunks(&chunks, 256, |slice| {
                                let mut triplets = Vec::with_capacity(slice.len() * nloc * nloc);
                                let mut dofs = Vec::new();
                                let mut me = vec![0.0; nloc * nloc];
                                for &c in slice {
                                    me.fill(0.0);
                                    mesh.cell_dofs(c, order, &mut dofs);
                                    let dom = mesh.cell_labels[c];
                                    let rho_c = rho[c];
                                    for q in 0..re.w.len() {
                                        let mut tq = 0.0;
                                        let mut thq = 0.0;
                                        for a in 0..nloc {
                                            let na = re.n[q][a];
                                            tq += t_full[dofs[a]] * na;
                                            thq += t_hist_full[dofs[a]] * na;
                                        }
                                        let (cp_q, dcp_q) = spec
                                            .cp_curves
                                            .get(&dom)
                                            .map_or((cp_const[c], 0.0), |cv| (cv.eval(tq), cv.eval_deriv(tq)));
                                        let coeff = (rho_c / dt_s) * (alpha_0 * cp_q + dcp_q * (alpha_0 * tq - thq));
                                        let wq = re.w[q] * geo.vol[c] * coeff;
                                        for a in 0..nloc {
                                            let na = re.n[q][a];
                                            for b in 0..nloc {
                                                me[a * nloc + b] += wq * na * re.n[q][b];
                                            }
                                        }
                                    }
                                    for a in 0..nloc {
                                        let ra = inv_free[dofs[a]];
                                        if ra == usize::MAX {
                                            continue;
                                        }
                                        for b in 0..nloc {
                                            let rb = inv_free[dofs[b]];
                                            if rb != usize::MAX {
                                                triplets.push((ra, rb, me[a * nloc + b]));
                                            }
                                        }
                                    }
                                }
                                triplets
                            });
                            for part in parts {
                                for (ra, rb, v) in part {
                                    add_to_csr_template(&indptr, &indices, &mut values, ra, rb, v);
                                }
                            }
                        }
                        Csr::try_new(n_free, n_free, indptr.clone(), indices.clone(), values)
                            .expect("fixed-pattern nonlinear transient Jacobian CSR")
                    };

                    let ref_norm = u_guess.iter().map(|x| x * x).sum::<f64>().sqrt().max(1.0);
                    let diag_ku_scale: f64 =
                        k_lin_ff.diagonal().iter().zip(u_guess).map(|(d, u)| (d * u).powi(2)).sum::<f64>().sqrt();
                    let res_scale = (ref_norm / dt_s.max(1e-12)).max(diag_ku_scale);
                    let n_opts = NewtonOptions {
                        rtol: 1e-11,
                        atol: 1e-12 * res_scale,
                        stol: 1e-14,
                        max_it: 30,
                        line_search: LineSearch::Backtracking { c: 1e-4, alpha_min: 1e-8 },
                        definiteness: def,
                        jacobian_lag: 1,
                    };
                    match newton(&mut step_res, &mut step_jac, u_guess, &n_opts) {
                        Ok(nl) if nl.reason.is_converged() => {
                            let valid = nl.x.iter().all(|&v| v.is_finite() && (!rad_on || v > 0.0));
                            if !valid {
                                return Ok((None, nl.iterations, 0.0));
                            }
                            let last_norm = nl.residual_norms.last().copied().unwrap_or(0.0);
                            let f0 = nl.residual_norms.first().copied().unwrap_or(1.0).max(res_scale);
                            Ok((Some(nl.x), nl.iterations, last_norm / f0))
                        }
                        Ok(nl) => Ok((None, nl.iterations, 0.0)),
                        Err(_) => Ok((None, 0, 0.0)),
                    }
                };

                let rtol = if spec.tol > 0.0 && spec.tol < 1e-4 { spec.tol.max(1e-6) } else { 1e-4 };
                let (adapt_out, total_iters, acc_steps, rej_steps, max_rel) = solve_nonlinear_heat_adaptive_bdf(
                    &times,
                    n,
                    &free,
                    &sys.fixed,
                    &t0_vec,
                    &ud_prev,
                    rad_on,
                    rtol,
                    (rtol * 1e-2).min(1e-6),
                    &mut dirichlet_at,
                    &mut step_solver,
                )?;
                let mut diag = DfsDiag::new("snes_newton_bdf2_adaptive");
                diag.iterations = Some(total_iters);
                diag.converged = true;
                diag.max_algebraic_residual = max_rel;
                log.push(format!(
                    "adaptive nonlinear BDF(1-2), {} steps ({} rejected, {} free dofs, {} total Newton iterations)",
                    acc_steps, rej_steps, n_free, total_iters
                ));
                return Ok((HeatStates { times, temps: adapt_out, log }, diag));
            }

            let run_bdf_chain = |sub_steps: usize,
                                 mut record_out: Option<&mut Vec<Vec<f64>>>|
             -> Result<(Vec<f64>, usize, f64), String> {
                let dt_s = times[1] / sub_steps as f64;
                let mut u_prev: Vec<f64> = free.iter().map(|&gd| t0_vec[gd]).collect();
                let mut u_cur = u_prev.clone();
                let mut d_prev = ud_prev.clone();
                let mut d_cur = d_prev.clone();
                let mut chain_iters = 0usize;
                let mut chain_max_rel = 0.0_f64;

                for step in 1..=sub_steps * n_out {
                    femcore::progress::check()?;
                    let t_time = step as f64 * dt_s;
                    let (f_step, d_next) = if source.is_uniform() {
                        (sys.f.clone(), sys.vals.clone())
                    } else {
                        assemble_heat_forcing_and_dirichlet_at::<D, S>(mesh, spec, source, t_time, &dirichlet_labels)?
                    };
                    // BDF1 on step 1: alpha_0 = 1.0, u_hist = u_cur; BDF2 on step >= 2: alpha_0 = 1.5, u_hist = 2 u_cur - 0.5 u_prev
                    let alpha_0 = if step == 1 { 1.0 } else { 1.5 };
                    let mut t_hist_full = vec![0.0; n];
                    if step == 1 {
                        for (&gd, &v) in sys.fixed.iter().zip(&d_cur) {
                            t_hist_full[gd] = v;
                        }
                        for (r, &gd) in free.iter().enumerate() {
                            t_hist_full[gd] = u_cur[r];
                        }
                    } else {
                        for (k_i, &gd) in sys.fixed.iter().enumerate() {
                            t_hist_full[gd] = 2.0 * d_cur[k_i] - 0.5 * d_prev[k_i];
                        }
                        for (r, &gd) in free.iter().enumerate() {
                            t_hist_full[gd] = 2.0 * u_cur[r] - 0.5 * u_prev[r];
                        }
                    }
                    let u_hist_free: Vec<f64> = free.iter().map(|&gd| t_hist_full[gd]).collect();
                    let d_bdf: Vec<f64> = (0..sys.fixed.len())
                        .map(|k_i| (alpha_0 * d_next[k_i] - t_hist_full[sys.fixed[k_i]]) / dt_s)
                        .collect();

                    let mut step_res = |u: &[f64], fx: &mut [f64]| {
                        eval_stat_res(u, &d_next, &f_step, fx);
                        if fx.first().is_some_and(|v| !v.is_finite()) {
                            return;
                        }
                        if let (Some(mff), Some(mfx)) = (&m_const_ff, &m_const_fx) {
                            let du: Vec<f64> =
                                u.iter().zip(&u_hist_free).map(|(&ui, &uhi)| (alpha_0 * ui - uhi) / dt_s).collect();
                            let m_du = mff.matvec(&du);
                            let m_dd = if sys.fixed.is_empty() { vec![0.0; n_free] } else { mfx.matvec(&d_bdf) };
                            for r in 0..n_free {
                                fx[r] += m_du[r] + m_dd[r];
                            }
                        } else {
                            let mut t_full = vec![0.0; n];
                            for (&gd, &v) in sys.fixed.iter().zip(&d_next) {
                                t_full[gd] = v;
                            }
                            for (r, &gd) in free.iter().enumerate() {
                                t_full[gd] = u[r];
                            }
                            let chunks: Vec<usize> = (0..mesh.n_cells()).collect();
                            let parts = femcore::par::map_chunks(&chunks, 256, |slice| {
                                let mut loc = vec![0.0; n_free];
                                let mut dofs = Vec::new();
                                for &c in slice {
                                    mesh.cell_dofs(c, order, &mut dofs);
                                    let dom = mesh.cell_labels[c];
                                    let rho_c = rho[c];
                                    for q in 0..re.w.len() {
                                        let mut tq = 0.0;
                                        let mut thq = 0.0;
                                        for a in 0..re.nloc {
                                            let na = re.n[q][a];
                                            tq += t_full[dofs[a]] * na;
                                            thq += t_hist_full[dofs[a]] * na;
                                        }
                                        let cp_q = match spec.cp_curves.get(&dom) {
                                            Some(curve) => curve.eval(tq),
                                            None => cp_const[c],
                                        };
                                        let rate = (alpha_0 * tq - thq) / dt_s;
                                        let wq = re.w[q] * geo.vol[c] * rho_c * cp_q * rate;
                                        for a in 0..re.nloc {
                                            let ra = inv_free[dofs[a]];
                                            if ra != usize::MAX {
                                                loc[ra] += wq * re.n[q][a];
                                            }
                                        }
                                    }
                                }
                                loc
                            });
                            for part in parts {
                                for r in 0..n_free {
                                    fx[r] += part[r];
                                }
                            }
                        }
                    };

                    let mut step_jac = |u: &[f64]| -> Csr {
                        let mut values = vec![0.0; indptr[n_free]];
                        eval_stat_jac_values(u, &d_next, &mut values);
                        if let Some(mff) = &m_const_ff {
                            let scale_m = alpha_0 / dt_s;
                            for r in 0..mff.nrows() {
                                let (cols, vals) = mff.row(r);
                                let range = indptr[r]..indptr[r + 1];
                                for (&c_col, &v) in cols.iter().zip(vals) {
                                    if v != 0.0 {
                                        if let Ok(pos) = indices[range.clone()].binary_search(&c_col) {
                                            values[range.start + pos] += scale_m * v;
                                        }
                                    }
                                }
                            }
                        } else {
                            let mut t_full = vec![0.0; n];
                            for (&gd, &v) in sys.fixed.iter().zip(&d_next) {
                                t_full[gd] = v;
                            }
                            for (r, &gd) in free.iter().enumerate() {
                                t_full[gd] = u[r];
                            }
                            let nloc = re.nloc;
                            let chunks: Vec<usize> = (0..mesh.n_cells()).collect();
                            let parts = femcore::par::map_chunks(&chunks, 256, |slice| {
                                let mut triplets = Vec::with_capacity(slice.len() * nloc * nloc);
                                let mut dofs = Vec::new();
                                let mut me = vec![0.0; nloc * nloc];
                                for &c in slice {
                                    me.fill(0.0);
                                    mesh.cell_dofs(c, order, &mut dofs);
                                    let dom = mesh.cell_labels[c];
                                    let rho_c = rho[c];
                                    for q in 0..re.w.len() {
                                        let mut tq = 0.0;
                                        let mut thq = 0.0;
                                        for a in 0..nloc {
                                            let na = re.n[q][a];
                                            tq += t_full[dofs[a]] * na;
                                            thq += t_hist_full[dofs[a]] * na;
                                        }
                                        let (cp_q, dcp_q) = match spec.cp_curves.get(&dom) {
                                            Some(curve) => (curve.eval(tq), curve.eval_deriv(tq)),
                                            None => (cp_const[c], 0.0),
                                        };
                                        let coeff = (rho_c / dt_s) * (alpha_0 * cp_q + dcp_q * (alpha_0 * tq - thq));
                                        let wq = re.w[q] * geo.vol[c] * coeff;
                                        for a in 0..nloc {
                                            let na = re.n[q][a];
                                            for b in 0..nloc {
                                                me[a * nloc + b] += wq * na * re.n[q][b];
                                            }
                                        }
                                    }
                                    for a in 0..nloc {
                                        let ra = inv_free[dofs[a]];
                                        if ra == usize::MAX {
                                            continue;
                                        }
                                        for b in 0..nloc {
                                            let rb = inv_free[dofs[b]];
                                            if rb != usize::MAX {
                                                triplets.push((ra, rb, me[a * nloc + b]));
                                            }
                                        }
                                    }
                                }
                                triplets
                            });
                            for part in parts {
                                for (ra, rb, v) in part {
                                    add_to_csr_template(&indptr, &indices, &mut values, ra, rb, v);
                                }
                            }
                        }
                        Csr::try_new(n_free, n_free, indptr.clone(), indices.clone(), values)
                            .expect("fixed-pattern nonlinear transient Jacobian CSR")
                    };

                    let ref_norm = u_cur.iter().map(|x| x * x).sum::<f64>().sqrt().max(1.0);
                    let diag_ku_scale: f64 =
                        k_lin_ff.diagonal().iter().zip(&u_cur).map(|(d, u)| (d * u).powi(2)).sum::<f64>().sqrt();
                    let res_scale = (ref_norm / dt_s.max(1e-12)).max(diag_ku_scale);
                    let n_opts = NewtonOptions {
                        rtol: 1e-11,
                        atol: 1e-12 * res_scale,
                        stol: 1e-14,
                        max_it: 30,
                        line_search: LineSearch::Backtracking { c: 1e-4, alpha_min: 1e-8 },
                        definiteness: def,
                        jacobian_lag: 1,
                    };
                    let nl = newton(&mut step_res, &mut step_jac, &u_cur, &n_opts)
                        .map_err(|e| format!("nonlinear transient Newton step {step} failed: {e}"))?;
                    let last_norm = nl.residual_norms.last().copied().unwrap_or(f64::NAN);
                    if !nl.reason.is_converged() {
                        return Err(format!(
                            "nonlinear transient Newton step {step} failed to converge ({:?} after {} iterations, residual {:.3e})",
                            nl.reason, nl.iterations, last_norm
                        ));
                    }
                    chain_iters += nl.iterations;
                    let f0 = nl.residual_norms.first().copied().unwrap_or(1.0).max(res_scale);
                    chain_max_rel = chain_max_rel.max(last_norm / f0);
                    u_prev = std::mem::replace(&mut u_cur, nl.x);
                    d_prev = std::mem::replace(&mut d_cur, d_next);
                    if let Some(out_rows) = record_out.as_deref_mut() {
                        if step % sub_steps == 0 {
                            let idx = step / sub_steps;
                            for (&gd, &v) in sys.fixed.iter().zip(&d_cur) {
                                out_rows[idx][gd] = v;
                            }
                            for (r, &gd) in free.iter().enumerate() {
                                out_rows[idx][gd] = u_cur[r];
                            }
                        }
                    }
                }
                Ok((u_cur, chain_iters, chain_max_rel))
            };

            let (u_end, total_newton_iters, max_rel_res) = run_bdf_chain(sub, Some(&mut out))?;
            let mut diag = DfsDiag::new("snes_newton_bdf2");
            diag.iterations = Some(total_newton_iters);
            diag.converged = true;
            diag.max_algebraic_residual = max_rel_res;
            if n_free <= 500 {
                if let Ok((u_half, _, _)) = run_bdf_chain(2 * sub, None) {
                    let diff_sq: f64 = u_half.iter().zip(&u_end).map(|(a, b)| (a - b).powi(2)).sum();
                    let norm_h = u_half.iter().map(|x| x * x).sum::<f64>().sqrt().max(1e-30);
                    diag.set_temporal_rel(diff_sq.sqrt() / (3.0 * norm_h));
                }
            }
            log.push(format!(
                "nonlinear BDF2, {} steps ({} free dofs, {} total Newton iterations)",
                sub * n_out,
                n_free,
                total_newton_iters
            ));
            Ok((HeatStates { times, temps: out, log }, diag))
        }
        Study::Electrostatic
        | Study::AxisymmetricElectrostatic
        | Study::Conduction
        | Study::AxisymmetricConduction
        | Study::AxisymmetricHeatStationary
        | Study::HeatHarmonic { .. }
        | Study::AxisymmetricHeatHarmonic { .. }
        | Study::Magnetostatic { .. }
        | Study::Magnetodynamic { .. }
        | Study::AxisymmetricMagnetodynamic { .. } => {
            Err("heat transfer simplex solver supports heat_stationary and heat_transient".into())
        }
    }
}

fn heat_fields_inner(
    mesh: &Discretisation,
    t: &[f64],
    ktensor: &[M3],
    order: usize,
    compute_cf: bool,
) -> (Vec<Field>, Vec<CellField>) {
    let qcell = cell_tensor_gradient(mesh, t, order, ktensor, -1.0);
    let q = node_average(mesh, &qcell, mesh.dim, order);
    let qc = components(&q, mesh.dim);
    let names = femcore::section::component_names(mesh.dim);
    let fields = vec![Field::scalar("T", "K", t.to_vec()), Field::vector("q", "W/m^2", names, &qc)];
    let cell_fields = if compute_cf {
        let mut cf = CellFields::new(mesh, order);
        cf.push_real("T", "K", cell_values_at_nodes(mesh, t, order));
        cf.push_components("q", femcore::section::component_names(mesh.dim), "W/m^2", &qcell);
        cell_fields_of(&cf)
    } else {
        Vec::new()
    };
    (fields, cell_fields)
}

/// Stage 3 of heat transfer: `T` and `q` (flat names `|q|`, `qx`, `qz` come from `Solution::flat_fields`) and the same per cell without
/// averaging.
pub fn heat_fields(mesh: &Discretisation, t: &[f64], ktensor: &[M3], order: usize) -> (Vec<Field>, CellFields) {
    let qcell = cell_tensor_gradient(mesh, t, order, ktensor, -1.0);
    let q = node_average(mesh, &qcell, mesh.dim, order);
    let qc = components(&q, mesh.dim);
    let names = femcore::section::component_names(mesh.dim);
    let fields = vec![Field::scalar("T", "K", t.to_vec()), Field::vector("q", "W/m^2", names, &qc)];
    let mut cf = CellFields::new(mesh, order);
    cf.push_real("T", "K", cell_values_at_nodes(mesh, t, order));
    cf.push_components("q", femcore::section::component_names(mesh.dim), "W/m^2", &qcell);
    (fields, cf)
}

/// Stage 2 of heat transfer: the temperature at every dof, for the stationary study (one state) or at each output
/// time of the transient one.
pub struct HeatStates {
    /// output times, empty for the stationary study
    pub times: Vec<f64>,
    pub temps: Vec<Vec<f64>>,
    pub log: Vec<String>,
}

fn assemble_heat_forcing_and_dirichlet_at<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    source: &S,
    t: f64,
    dirichlet_labels: &BTreeSet<i32>,
) -> Result<(Vec<f64>, Vec<f64>), String> {
    let order = spec.order;
    let q = spec.materials.cell_values(mesh, "Q", Some(0.0))?;
    let (_, wb_tb, has_perfusion) = resolve_cell_perfusion(&mesh.cell_labels, spec)?;
    let extra = q.iter().any(|&x| x != 0.0).then_some(q.as_slice());
    let mut f = assemble_source_field::<D, S>(mesh, order, source, t, extra)?;
    if has_perfusion && wb_tb.iter().any(|&v| v != 0.0) {
        let fp = assemble_source(mesh, order, &wb_tb);
        for (fi, &pi) in f.iter_mut().zip(&fp) {
            *fi += pi;
        }
    }
    assemble_imported_heat_loads_simplex(mesh, order, spec, &mut f)?;
    for bc in &spec.bcs {
        let l_opt = match &bc.kind {
            BcKind::Flux(q0) => Some(if source.is_uniform() {
                assemble_boundary_load(mesh, &bc.labels, *q0, order)
            } else {
                assemble_boundary_load_field::<D, S>(mesh, &bc.labels, order, source, t)?
            }),
            BcKind::Convection { h, text } => Some(if source.is_uniform() {
                assemble_boundary_load(mesh, &bc.labels, *h * *text, order)
            } else {
                assemble_boundary_load_field::<D, S>(mesh, &bc.labels, order, source, t)?
            }),
            _ => None,
        };
        if let Some(l) = l_opt {
            f.iter_mut().zip(&l).for_each(|(a, b)| *a += b);
        }
    }
    let (_, u_dir) = if dirichlet_labels.is_empty() {
        (vec![], vec![])
    } else {
        dirichlet_constraints_field::<D, S>(mesh, dirichlet_labels, order, source, t)
    };
    Ok((f, u_dir))
}

pub fn solve_heat_states(mesh: &Discretisation, spec: &Problem, sys: &HeatSystem) -> Result<HeatStates, String> {
    Ok(solve_heat_states_checked(mesh, spec, sys)?.0)
}

pub(crate) fn solve_heat_states_checked(
    mesh: &Discretisation,
    spec: &Problem,
    sys: &HeatSystem,
) -> Result<(HeatStates, DfsDiag), String> {
    match mesh.dim {
        2 => solve_heat_states_with_source_checked::<2, UniformSource>(mesh, spec, sys, &UniformSource, None),
        3 => solve_heat_states_with_source_checked::<3, UniformSource>(mesh, spec, sys, &UniformSource, None),
        d => Err(format!("unsupported mesh dimension {d} in heat transfer")),
    }
}

pub fn solve_heat_states_with_source<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    sys: &HeatSystem,
    source: &S,
    opts: Option<TransientHeatOptions>,
) -> Result<HeatStates, String> {
    Ok(solve_heat_states_with_source_checked::<D, S>(mesh, spec, sys, source, opts)?.0)
}

pub(crate) fn solve_heat_states_with_source_checked<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    sys: &HeatSystem,
    source: &S,
    opts: Option<TransientHeatOptions>,
) -> Result<(HeatStates, DfsDiag), String> {
    reject_curved_simplex(mesh)?;
    if !source.is_uniform() && mesh.dim != D {
        return Err(format!("SourceField<{D}> called on {}D mesh", mesh.dim));
    }
    let order = spec.order;
    let n = sys.k.nrows();
    if spec.is_nonlinear_heat() {
        let (mut hs, mut diag) = solve_nonlinear_heat_states_simplex::<D, S>(mesh, spec, sys, source, opts)?;
        for w in &sys.warnings {
            if !diag.warnings.iter().any(|existing| existing.code == w.code && existing.message == w.message) {
                hs.log.push(format!("warning [{}]: {}", w.code, w.message));
                diag.push_warning(&w.code, w.severity, w.message.clone());
            }
        }
        return Ok((hs, diag));
    }
    let mut log = vec![];
    let emit_sys_warnings = |log_out: &mut Vec<String>, diag_out: &mut DfsDiag| {
        for w in &sys.warnings {
            log_out.push(format!("warning [{}]: {}", w.code, w.message));
            diag_out.push_warning(&w.code, w.severity, w.message.clone());
        }
    };
    let (_, _, has_perfusion) = resolve_cell_perfusion(&mesh.cell_labels, spec)?;
    match &spec.study {
        Study::HeatStationary => {
            if sys.fixed.is_empty() && !sys.has_convection && !spec.has_radiation() && !has_perfusion {
                return Err("heat transfer needs a fixed-temperature, convection, or radiation boundary (or nonzero perfusion w_b; an all-insulated body with w_b = 0 has no unique solution)".into());
            }
            let tol = if spec.tol > 0.0 { spec.tol } else { 1e-10 };
            let (t, note, mut diag) =
                solve_spd_checked(mesh, order, 1, spec.solver, &sys.k, &sys.f, &sys.fixed, &sys.vals, tol, true)?;
            emit_sys_warnings(&mut log, &mut diag);
            log.extend(note);
            Ok((HeatStates { times: vec![], temps: vec![t], log }, diag))
        }
        Study::HeatTransient { t_end, n_out, t0: t0_expr } => {
            check_transient_heat_guards(spec)?;
            if *t_end <= 0.0 || *n_out < 1 {
                return Err("end time must be positive and at least one output time is needed".into());
            }
            let is_singular_neumann =
                sys.fixed.is_empty() && !sys.has_convection && !spec.has_radiation() && !has_perfusion;
            let rho = spec.materials.cell_values(mesh, "rho", Some(1.0))?;
            let cp = spec.materials.cell_values(mesh, "Cp", Some(1.0))?;
            let rcp: Vec<f64> = rho.iter().zip(&cp).map(|(a, b)| a * b).collect();
            let m = assemble_mass(mesh, order, &rcp);
            let times: Vec<f64> = (0..=*n_out).map(|j| t_end * j as f64 / *n_out as f64).collect();
            let free = free_dofs(n, &sys.fixed);
            let kff = sys.k.submatrix(&free, &free);
            let mff = m.submatrix(&free, &free);
            let kfx = sys.k.submatrix(&free, &sys.fixed);
            let force_bdf2 = opts.is_some_and(|o| o.force_bdf2) || !source.is_uniform();
            if spec.time_stepper == "adaptive" && free.len() <= 50_000 {
                let mut dirichlet_labels = BTreeSet::new();
                for bc in &spec.bcs {
                    if matches!(bc.kind, BcKind::Temperature(_)) {
                        dirichlet_labels.extend(bc.labels.iter().copied());
                    }
                }
                let coords = mesh.dof_coordinates(order);
                let mut y0 = eval_at(t0_expr, &coords, mesh.dim).map_err(|e| format!("initial temperature: {e}"))?;
                if source.is_uniform() {
                    for (&i, &v) in sys.fixed.iter().zip(&sys.vals) {
                        y0[i] = v;
                    }
                    let (mut hs, mut diag) = solve_linear_heat_adaptive_bdf_uniform(
                        n,
                        &free,
                        &sys.fixed,
                        &sys.vals,
                        &kff,
                        &mff,
                        &kfx,
                        &sys.f,
                        &y0,
                        &times,
                        *t_end,
                        spec.tol,
                        "",
                        is_singular_neumann,
                    )?;
                    emit_sys_warnings(&mut log, &mut diag);
                    log.append(&mut hs.log);
                    return Ok((HeatStates { times: hs.times, temps: hs.temps, log }, diag));
                } else {
                    let (_, ud0) = if dirichlet_labels.is_empty() {
                        (vec![], vec![])
                    } else {
                        dirichlet_constraints_field::<D, S>(mesh, &dirichlet_labels, order, source, 0.0)
                    };
                    for (&i, &v) in sys.fixed.iter().zip(&ud0) {
                        y0[i] = v;
                    }
                    let mfx = m.submatrix(&free, &sys.fixed);
                    let mut forcing_at = |t_eval: f64| -> Result<(Vec<f64>, Vec<f64>), String> {
                        assemble_heat_forcing_and_dirichlet_at::<D, S>(mesh, spec, source, t_eval, &dirichlet_labels)
                    };
                    let (mut hs, mut diag) = solve_linear_heat_adaptive_bdf_forcing(
                        n,
                        &free,
                        &sys.fixed,
                        &kff,
                        &mff,
                        &kfx,
                        &mfx,
                        &y0,
                        &times,
                        *t_end,
                        spec.tol,
                        &mut forcing_at,
                    )?;
                    emit_sys_warnings(&mut log, &mut diag);
                    log.append(&mut hs.log);
                    return Ok((HeatStates { times: hs.times, temps: hs.temps, log }, diag));
                }
            } else if spec.time_stepper == "adaptive" && free.len() > 50_000 {
                log.push(format!(
                    "adaptive time_stepper requested for {} free dofs (> 50000); using fixed BDF2 AMG-CG",
                    free.len()
                ));
            }
            let dense_limit = 2500;
            let use_amg = match spec.solver {
                LinearSolver::Direct => false,
                LinearSolver::Iterative => true,
                LinearSolver::Auto => femcore::fem::amg_wanted(mesh.dim, free.len()) && free.len() > 2500,
            };

            if free.len() <= dense_limit && !force_bdf2 {
                let kx = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { kfx.matvec(&sys.vals) };
                let rhs0: Vec<f64> = free.iter().enumerate().map(|(a, &i)| sys.f[i] - kx[a]).collect();
                let tol = if spec.tol > 0.0 { spec.tol } else { 1e-10 };
                let mut diag = DfsDiag::new("dense_eigh");
                emit_sys_warnings(&mut log, &mut diag);
                let coords = mesh.dof_coordinates(order);
                let mut y0 = eval_at(t0_expr, &coords, mesh.dim).map_err(|e| format!("initial temperature: {e}"))?;
                for (&i, &v) in sys.fixed.iter().zip(&sys.vals) {
                    y0[i] = v;
                }
                let mut out = vec![vec![0.0; n]; times.len()];
                for row in out.iter_mut() {
                    for (&i, &v) in sys.fixed.iter().zip(&sys.vals) {
                        row[i] = v;
                    }
                }
                let (lam, vecs) = gen_eigh(&kff.to_dense(), &mff.to_dense(), free.len())?;
                let k_fro = kff.values().iter().map(|x| x * x).sum::<f64>().sqrt();
                let m_fro = mff.values().iter().map(|x| x * x).sum::<f64>().sqrt();
                for (k_i, (vk, &lk)) in vecs.iter().zip(&lam).enumerate() {
                    let res = eig_mode_residual(&kff, &mff, k_fro, m_fro, vk, lk);
                    if k_i == 0 {
                        diag.per_mode_residuals.push(res);
                    }
                    diag.max_algebraic_residual = diag.max_algebraic_residual.max(res);
                }
                if is_singular_neumann {
                    let y0f: Vec<f64> = free.iter().map(|&i| y0[i]).collect();
                    let myf = mff.matvec(&y0f);
                    let c: Vec<f64> = vecs.iter().map(|v| v.iter().zip(&myf).map(|(a, b)| a * b).sum()).collect();
                    let f_proj: Vec<f64> = vecs.iter().map(|v| v.iter().zip(&rhs0).map(|(a, b)| a * b).sum()).collect();
                    let lam_max = lam.iter().copied().fold(0.0_f64, f64::max);
                    for (j, &t) in times.iter().enumerate() {
                        for (k, v) in vecs.iter().enumerate() {
                            let lk = if lam[k] <= 1e-12 * lam_max { 0.0 } else { lam[k] };
                            let z = lk * t;
                            let w = (-z).exp() * c[k] + t * phi1_exp(z) * f_proj[k];
                            for (a, &i) in free.iter().enumerate() {
                                out[j][i] += w * v[a];
                            }
                        }
                    }
                } else {
                    let ts: Vec<f64> = if use_amg {
                        let (u, _note, d0) = solve_spd_checked(
                            mesh,
                            order,
                            1,
                            spec.solver,
                            &sys.k,
                            &sys.f,
                            &sys.fixed,
                            &sys.vals,
                            tol,
                            true,
                        )?;
                        diag.max_algebraic_residual = diag.max_algebraic_residual.max(d0.max_algebraic_residual);
                        diag.iterations = d0.iterations;
                        free.iter().map(|&i| u[i]).collect()
                    } else {
                        let s0 = DirectSolver::new(&kff, true)?;
                        let (u, chk) = s0.try_solve_checked(&kff, &rhs0)?;
                        diag.absorb_direct_keep_kind(&chk);
                        u
                    };
                    let y0f: Vec<f64> = free.iter().enumerate().map(|(a, &i)| y0[i] - ts[a]).collect();
                    let myf = mff.matvec(&y0f);
                    let c: Vec<f64> = vecs.iter().map(|v| v.iter().zip(&myf).map(|(a, b)| a * b).sum()).collect();
                    for (j, &t) in times.iter().enumerate() {
                        for (a, &i) in free.iter().enumerate() {
                            out[j][i] = ts[a];
                        }
                        for (k, v) in vecs.iter().enumerate() {
                            let w = (-lam[k] * t).exp() * c[k];
                            for (a, &i) in free.iter().enumerate() {
                                out[j][i] += w * v[a];
                            }
                        }
                    }
                }
                log.push(format!("exact semi-discrete solution (dense eigendecomposition, {} free dofs)", free.len()));
                Ok((HeatStates { times, temps: out, log }, diag))
            } else {
                let sub = opts.map_or(8, |o| o.bdf2_substeps).max(1);
                let dt = times[1] / sub as f64;
                let a1 = mff.scaled(1.0 / dt).add_scaled(&kff, 1.0);
                let a2 = mff.scaled(1.5 / dt).add_scaled(&kff, 1.0);
                let amg_sys = if use_amg {
                    let a2_full = m.scaled(1.5 / dt).add_scaled(&sys.k, 1.0);
                    femcore::fem::AmgSystem::new(mesh, order, 1, &a2_full, &sys.fixed).ok()
                } else {
                    None
                };
                let amg_sys = match amg_sys {
                    Some(a) if spec.solver == LinearSolver::Iterative || a.convergence_factor() < 0.7 => Some(a),
                    _ => None,
                };
                let a1_full = if amg_sys.is_some() { Some(m.scaled(1.0 / dt).add_scaled(&sys.k, 1.0)) } else { None };
                let (s1, s2) = if amg_sys.is_some() {
                    (None, None)
                } else {
                    (Some(DirectSolver::new(&a1, true)?), Some(DirectSolver::new(&a2, true)?))
                };
                let amg_tol = if spec.tol > 0.0 { spec.tol.min(1e-12) } else { 1e-12 };
                let mut diag = DfsDiag::new(if amg_sys.is_some() { "amg_pcg" } else { "direct_chol" });
                emit_sys_warnings(&mut log, &mut diag);

                let run_step = |use_s1: bool,
                                rhs: &[f64],
                                mat1: Option<&Csr>,
                                mat2: Option<&Csr>,
                                s1_d: Option<&DirectSolver<f64>>,
                                s2_d: Option<&DirectSolver<f64>>,
                                d_track: Option<&mut DfsDiag>|
                 -> Result<Vec<f64>, String> {
                    if let Some(a) = &amg_sys {
                        let mat = if use_s1 { mat1 } else { mat2 };
                        let (sol, its, rel) = amg_solve_free_checked(a, mat, n, &free, rhs, amg_tol, 800)?;
                        let a_step = if use_s1 { &a1 } else { &a2 };
                        let bw_rel = if d_track.is_some() {
                            backward_residual_many(
                                a_step,
                                std::slice::from_ref(&rhs.to_vec()),
                                std::slice::from_ref(&sol),
                            )
                        } else {
                            rel
                        };
                        if let Some(dtk) = d_track {
                            dtk.record_amg(its, rel.max(bw_rel), rel <= 1e-7);
                        }
                        if rel > 1e-7 {
                            return Err(format!("the iterative solver did not converge ({its} iterations, residual {rel:.2e}); choose the direct solver"));
                        }
                        Ok(sol)
                    } else {
                        let s = if use_s1 { s1_d.unwrap() } else { s2_d.unwrap() };
                        let a_step = if use_s1 { &a1 } else { &a2 };
                        let (sol, chk) = if d_track.is_some() {
                            s.try_solve_checked(a_step, rhs)?
                        } else {
                            (
                                s.try_solve(rhs)?,
                                femcore::linalg::driver::DirectSolveCheck {
                                    algebraic_residual: 0.0,
                                    rcond_estimate: None,
                                    stats: s.stats(),
                                    diagnostics: s.diagnostics(),
                                    cholesky_fallbacks: 0,
                                    pivot_growth: 1.0,
                                    solver_kind: "direct_chol",
                                },
                            )
                        };
                        if let Some(dtk) = d_track {
                            dtk.absorb_direct(&chk);
                        }
                        Ok(sol)
                    }
                };
                if let Some(a) = &amg_sys {
                    log.push(format!(
                        "time steps by AMG-CG: {} levels {:?}, setup {:.1} s",
                        a.n_levels(),
                        a.sizes(),
                        a.setup_seconds
                    ));
                }

                let mut out = vec![vec![0.0; n]; times.len()];
                let mut temporal_rel_est = None;
                let can_step_halve = free.len() <= 25_000 || amg_sys.is_some();

                if source.is_uniform() {
                    let kx = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { kfx.matvec(&sys.vals) };
                    let rhs0: Vec<f64> = free.iter().enumerate().map(|(a, &i)| sys.f[i] - kx[a]).collect();
                    let coords = mesh.dof_coordinates(order);
                    let mut y0 =
                        eval_at(t0_expr, &coords, mesh.dim).map_err(|e| format!("initial temperature: {e}"))?;
                    for (&i, &v) in sys.fixed.iter().zip(&sys.vals) {
                        y0[i] = v;
                    }
                    for row in out.iter_mut() {
                        for (&i, &v) in sys.fixed.iter().zip(&sys.vals) {
                            row[i] = v;
                        }
                    }
                    if is_singular_neumann {
                        let y0f: Vec<f64> = free.iter().map(|&i| y0[i]).collect();
                        for (a, &i) in free.iter().enumerate() {
                            out[0][i] = y0f[a];
                        }
                        let mut yprev = y0f.clone();
                        let my0 = mff.matvec(&y0f);
                        let rhs1: Vec<f64> = my0.iter().zip(&rhs0).map(|(v, f0)| v / dt + f0).collect();
                        let mut y =
                            run_step(true, &rhs1, a1_full.as_ref(), None, s1.as_ref(), s2.as_ref(), Some(&mut diag))?;
                        for s in 1..=sub * n_out {
                            if s > 1 {
                                let my = mff.matvec(&y);
                                let mp = mff.matvec(&yprev);
                                let rhs: Vec<f64> =
                                    (0..free.len()).map(|a| (2.0 * my[a] - 0.5 * mp[a]) / dt + rhs0[a]).collect();
                                let ynew = run_step(
                                    false,
                                    &rhs,
                                    a1_full.as_ref(),
                                    None,
                                    s1.as_ref(),
                                    s2.as_ref(),
                                    Some(&mut diag),
                                )?;
                                yprev = std::mem::replace(&mut y, ynew);
                            }
                            if s % sub == 0 {
                                for (a, &i) in free.iter().enumerate() {
                                    out[s / sub][i] = y[a];
                                }
                            }
                        }
                        if can_step_halve {
                            let sub_h = 2 * sub;
                            let dt_h = dt * 0.5;
                            let a1_h_full = amg_sys.as_ref().map(|_| m.scaled(1.0 / dt_h).add_scaled(&sys.k, 1.0));
                            let a2_h_full = amg_sys.as_ref().map(|_| m.scaled(1.5 / dt_h).add_scaled(&sys.k, 1.0));
                            let (s1_h, s2_h) = if amg_sys.is_some() {
                                (None, None)
                            } else {
                                let a1h = mff.scaled(1.0 / dt_h).add_scaled(&kff, 1.0);
                                let a2h = mff.scaled(1.5 / dt_h).add_scaled(&kff, 1.0);
                                (Some(DirectSolver::new(&a1h, true)?), Some(DirectSolver::new(&a2h, true)?))
                            };
                            let mut yp_h = y0f.clone();
                            let rhs1_h: Vec<f64> = my0.iter().zip(&rhs0).map(|(v, f0)| v / dt_h + f0).collect();
                            let mut y_h = if let Some(a) = &amg_sys {
                                amg_solve_free_checked(a, a1_h_full.as_ref(), n, &free, &rhs1_h, amg_tol, 800)?.0
                            } else {
                                s1_h.as_ref().unwrap().try_solve(&rhs1_h)?
                            };
                            for _step in 2..=sub_h * n_out {
                                let my = mff.matvec(&y_h);
                                let mp = mff.matvec(&yp_h);
                                let rhs: Vec<f64> =
                                    (0..free.len()).map(|a| (2.0 * my[a] - 0.5 * mp[a]) / dt_h + rhs0[a]).collect();
                                let ynew = if let Some(a) = &amg_sys {
                                    amg_solve_free_checked(a, a2_h_full.as_ref(), n, &free, &rhs, amg_tol, 800)?.0
                                } else {
                                    s2_h.as_ref().unwrap().try_solve(&rhs)?
                                };
                                yp_h = std::mem::replace(&mut y_h, ynew);
                            }
                            let diff_sq: f64 = y_h.iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum();
                            let norm_h = y_h.iter().map(|x| x * x).sum::<f64>().sqrt();
                            temporal_rel_est = Some(diff_sq.sqrt() / (3.0 * norm_h.max(1e-30)));
                        }
                    } else {
                        let ts: Vec<f64> = if use_amg {
                            match solve_spd_checked(
                                mesh,
                                order,
                                1,
                                spec.solver,
                                &sys.k,
                                &sys.f,
                                &sys.fixed,
                                &sys.vals,
                                amg_tol,
                                true,
                            ) {
                                Ok((u, _, _)) => free.iter().map(|&i| u[i]).collect(),
                                Err(_) if spec.solver == LinearSolver::Auto => {
                                    let s0 = DirectSolver::new(&kff, true)?;
                                    let (u, chk) = s0.try_solve_checked(&kff, &rhs0)?;
                                    if !chk.algebraic_residual.is_finite() || chk.algebraic_residual > 1e-3 {
                                        return Err(format!(
                                            "steady heat direct fallback backward residual too large: {:.3e}",
                                            chk.algebraic_residual
                                        ));
                                    }
                                    u
                                }
                                Err(e) => return Err(e),
                            }
                        } else {
                            let s0 = DirectSolver::new(&kff, true)?;
                            let (u, chk) = s0.try_solve_checked(&kff, &rhs0)?;
                            if !chk.algebraic_residual.is_finite() || chk.algebraic_residual > 1e-3 {
                                return Err(format!(
                                    "steady heat direct solve backward residual too large: {:.3e}",
                                    chk.algebraic_residual
                                ));
                            }
                            u
                        };
                        let y0f: Vec<f64> = free.iter().enumerate().map(|(a, &i)| y0[i] - ts[a]).collect();
                        let mut yprev = y0f.clone();
                        let my0 = mff.matvec(&y0f);
                        let mut y = run_step(
                            true,
                            &my0.iter().map(|v| v / dt).collect::<Vec<_>>(),
                            a1_full.as_ref(),
                            None,
                            s1.as_ref(),
                            s2.as_ref(),
                            Some(&mut diag),
                        )?;
                        for (a, &i) in free.iter().enumerate() {
                            out[0][i] = ts[a] + y0f[a];
                        }
                        for s in 1..=sub * n_out {
                            if s > 1 {
                                let my = mff.matvec(&y);
                                let mp = mff.matvec(&yprev);
                                let rhs: Vec<f64> = my.iter().zip(&mp).map(|(a, b)| (2.0 * a - 0.5 * b) / dt).collect();
                                let ynew = run_step(
                                    false,
                                    &rhs,
                                    a1_full.as_ref(),
                                    None,
                                    s1.as_ref(),
                                    s2.as_ref(),
                                    Some(&mut diag),
                                )?;
                                yprev = std::mem::replace(&mut y, ynew);
                            }
                            if s % sub == 0 {
                                for (a, &i) in free.iter().enumerate() {
                                    out[s / sub][i] = ts[a] + y[a];
                                }
                            }
                        }
                        if can_step_halve {
                            let sub_h = 2 * sub;
                            let dt_h = dt * 0.5;
                            let a1_h_full = amg_sys.as_ref().map(|_| m.scaled(1.0 / dt_h).add_scaled(&sys.k, 1.0));
                            let a2_h_full = amg_sys.as_ref().map(|_| m.scaled(1.5 / dt_h).add_scaled(&sys.k, 1.0));
                            let (s1_h, s2_h) = if amg_sys.is_some() {
                                (None, None)
                            } else {
                                let a1h = mff.scaled(1.0 / dt_h).add_scaled(&kff, 1.0);
                                let a2h = mff.scaled(1.5 / dt_h).add_scaled(&kff, 1.0);
                                (Some(DirectSolver::new(&a1h, true)?), Some(DirectSolver::new(&a2h, true)?))
                            };
                            let mut yp_h = y0f.clone();
                            let mut y_h = if let Some(a) = &amg_sys {
                                amg_solve_free_checked(
                                    a,
                                    a1_h_full.as_ref(),
                                    n,
                                    &free,
                                    &my0.iter().map(|v| v / dt_h).collect::<Vec<_>>(),
                                    amg_tol,
                                    800,
                                )?
                                .0
                            } else {
                                s1_h.as_ref().unwrap().try_solve(&my0.iter().map(|v| v / dt_h).collect::<Vec<_>>())?
                            };
                            for _step in 2..=sub_h * n_out {
                                let my = mff.matvec(&y_h);
                                let mp = mff.matvec(&yp_h);
                                let rhs: Vec<f64> =
                                    my.iter().zip(&mp).map(|(a, b)| (2.0 * a - 0.5 * b) / dt_h).collect();
                                let ynew = if let Some(a) = &amg_sys {
                                    amg_solve_free_checked(a, a2_h_full.as_ref(), n, &free, &rhs, amg_tol, 800)?.0
                                } else {
                                    s2_h.as_ref().unwrap().try_solve(&rhs)?
                                };
                                yp_h = std::mem::replace(&mut y_h, ynew);
                            }
                            let diff_sq: f64 = y_h.iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum();
                            let norm_h = (0..free.len()).map(|a| (ts[a] + y_h[a]).powi(2)).sum::<f64>().sqrt();
                            let _ = out.last();
                            temporal_rel_est = Some(diff_sq.sqrt() / (3.0 * norm_h.max(1e-30)));
                        }
                    }
                } else {
                    let mut dirichlet_labels = BTreeSet::new();
                    for bc in &spec.bcs {
                        if matches!(bc.kind, BcKind::Temperature(_)) {
                            dirichlet_labels.extend(bc.labels.iter().copied());
                        }
                    }
                    let mfx = m.submatrix(&free, &sys.fixed);
                    let coords = mesh.dof_coordinates(order);
                    let mut t0_vec =
                        eval_at(t0_expr, &coords, mesh.dim).map_err(|e| format!("initial temperature: {e}"))?;
                    let (_, mut ud_prev) = if dirichlet_labels.is_empty() {
                        (vec![], vec![])
                    } else {
                        dirichlet_constraints_field::<D, S>(mesh, &dirichlet_labels, order, source, 0.0)
                    };
                    for (&i, &v) in sys.fixed.iter().zip(&ud_prev) {
                        t0_vec[i] = v;
                    }
                    out[0].copy_from_slice(&t0_vec);
                    let mut t_prev: Vec<f64> = free.iter().map(|&i| t0_vec[i]).collect();

                    let (f1, mut ud_cur) =
                        assemble_heat_forcing_and_dirichlet_at::<D, S>(mesh, spec, source, dt, &dirichlet_labels)?;
                    let kx1 = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { kfx.matvec(&ud_cur) };
                    let ud_diff: Vec<f64> = ud_cur.iter().zip(&ud_prev).map(|(a, b)| (a - b) / dt).collect();
                    let mxd1 = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { mfx.matvec(&ud_diff) };
                    let mt0 = mff.matvec(&t_prev);
                    let rhs1: Vec<f64> =
                        free.iter().enumerate().map(|(a, &i)| mt0[a] / dt + f1[i] - kx1[a] - mxd1[a]).collect();
                    let mut t_cur =
                        run_step(true, &rhs1, a1_full.as_ref(), None, s1.as_ref(), s2.as_ref(), Some(&mut diag))?;
                    if 1 % sub == 0 {
                        for (&i, &v) in sys.fixed.iter().zip(&ud_cur) {
                            out[1 / sub][i] = v;
                        }
                        for (a, &i) in free.iter().enumerate() {
                            out[1 / sub][i] = t_cur[a];
                        }
                    }

                    for s in 2..=sub * n_out {
                        let ts_eval = s as f64 * dt;
                        let (fs, ud_s) = assemble_heat_forcing_and_dirichlet_at::<D, S>(
                            mesh,
                            spec,
                            source,
                            ts_eval,
                            &dirichlet_labels,
                        )?;
                        let kxs = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { kfx.matvec(&ud_s) };
                        let ud_bdf: Vec<f64> = (0..sys.fixed.len())
                            .map(|k| (1.5 * ud_s[k] - 2.0 * ud_cur[k] + 0.5 * ud_prev[k]) / dt)
                            .collect();
                        let mxs = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { mfx.matvec(&ud_bdf) };
                        let mtc = mff.matvec(&t_cur);
                        let mtp = mff.matvec(&t_prev);
                        let rhs_s: Vec<f64> = free
                            .iter()
                            .enumerate()
                            .map(|(a, &i)| (2.0 * mtc[a] - 0.5 * mtp[a]) / dt + fs[i] - kxs[a] - mxs[a])
                            .collect();
                        let t_new =
                            run_step(false, &rhs_s, a1_full.as_ref(), None, s1.as_ref(), s2.as_ref(), Some(&mut diag))?;
                        t_prev = std::mem::replace(&mut t_cur, t_new);
                        ud_prev = std::mem::replace(&mut ud_cur, ud_s);
                        if s % sub == 0 {
                            let idx = s / sub;
                            for (&i, &v) in sys.fixed.iter().zip(&ud_cur) {
                                out[idx][i] = v;
                            }
                            for (a, &i) in free.iter().enumerate() {
                                out[idx][i] = t_cur[a];
                            }
                        }
                    }

                    if can_step_halve {
                        let sub_h = 2 * sub;
                        let dt_h = dt * 0.5;
                        let a1_h_full = amg_sys.as_ref().map(|_| m.scaled(1.0 / dt_h).add_scaled(&sys.k, 1.0));
                        let a2_h_full = amg_sys.as_ref().map(|_| m.scaled(1.5 / dt_h).add_scaled(&sys.k, 1.0));
                        let a2h_ff_opt = a2_h_full.as_ref().map(|af| af.submatrix(&free, &free));
                        let (s1_h, s2_h) = if amg_sys.is_some() {
                            (None, None)
                        } else {
                            let a1h = mff.scaled(1.0 / dt_h).add_scaled(&kff, 1.0);
                            let a2h = mff.scaled(1.5 / dt_h).add_scaled(&kff, 1.0);
                            (Some(DirectSolver::new(&a1h, true)?), Some(DirectSolver::new(&a2h, true)?))
                        };
                        let mut s2_h_fb: Option<DirectSolver<f64>> = None;
                        let mut ud_p_h = if dirichlet_labels.is_empty() {
                            vec![]
                        } else {
                            dirichlet_constraints_field::<D, S>(mesh, &dirichlet_labels, order, source, 0.0).1
                        };
                        let mut tp_h: Vec<f64> = free.iter().map(|&i| t0_vec[i]).collect();
                        let (f1h, mut ud_c_h) = assemble_heat_forcing_and_dirichlet_at::<D, S>(
                            mesh,
                            spec,
                            source,
                            dt_h,
                            &dirichlet_labels,
                        )?;
                        let kx1h = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { kfx.matvec(&ud_c_h) };
                        let ud_dh: Vec<f64> = ud_c_h.iter().zip(&ud_p_h).map(|(a, b)| (a - b) / dt_h).collect();
                        let mxd1h = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { mfx.matvec(&ud_dh) };
                        let rhs1h: Vec<f64> = free
                            .iter()
                            .enumerate()
                            .map(|(a, &i)| mt0[a] / dt_h + f1h[i] - kx1h[a] - mxd1h[a])
                            .collect();
                        let mut tc_h = if let Some(a) = &amg_sys {
                            let (sol, _its, rel) =
                                amg_solve_free_checked(a, a1_h_full.as_ref(), n, &free, &rhs1h, amg_tol, 800)?;
                            let a1h_ff = a1_h_full.as_ref().unwrap().submatrix(&free, &free);
                            let bw_rel = backward_residual(&a1h_ff, &rhs1h, &sol);
                            let max_rel = rel.max(bw_rel);
                            if max_rel.is_finite() && max_rel <= 1e-7 {
                                sol
                            } else {
                                DirectSolver::new(&a1h_ff, true)?.try_solve(&rhs1h)?
                            }
                        } else {
                            s1_h.as_ref().unwrap().try_solve(&rhs1h)?
                        };
                        for s in 2..=sub_h * n_out {
                            let ts_eval = s as f64 * dt_h;
                            let (fs, ud_s) = assemble_heat_forcing_and_dirichlet_at::<D, S>(
                                mesh,
                                spec,
                                source,
                                ts_eval,
                                &dirichlet_labels,
                            )?;
                            let kxs = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { kfx.matvec(&ud_s) };
                            let ud_bdf: Vec<f64> = (0..sys.fixed.len())
                                .map(|k| (1.5 * ud_s[k] - 2.0 * ud_c_h[k] + 0.5 * ud_p_h[k]) / dt_h)
                                .collect();
                            let mxs = if sys.fixed.is_empty() { vec![0.0; free.len()] } else { mfx.matvec(&ud_bdf) };
                            let mtc = mff.matvec(&tc_h);
                            let mtp = mff.matvec(&tp_h);
                            let rhs_s: Vec<f64> = free
                                .iter()
                                .enumerate()
                                .map(|(a, &i)| (2.0 * mtc[a] - 0.5 * mtp[a]) / dt_h + fs[i] - kxs[a] - mxs[a])
                                .collect();
                            let t_new = if let Some(a) = &amg_sys {
                                let (sol, _its, rel) =
                                    amg_solve_free_checked(a, a2_h_full.as_ref(), n, &free, &rhs_s, amg_tol, 800)?;
                                let a2h_ff = a2h_ff_opt.as_ref().unwrap();
                                let bw_rel = backward_residual(a2h_ff, &rhs_s, &sol);
                                let max_rel = rel.max(bw_rel);
                                if max_rel.is_finite() && max_rel <= 1e-7 {
                                    sol
                                } else {
                                    if s2_h_fb.is_none() {
                                        s2_h_fb = Some(DirectSolver::new(a2h_ff, true)?);
                                    }
                                    s2_h_fb.as_ref().unwrap().try_solve(&rhs_s)?
                                }
                            } else {
                                s2_h.as_ref().unwrap().try_solve(&rhs_s)?
                            };
                            tp_h = std::mem::replace(&mut tc_h, t_new);
                            ud_p_h = std::mem::replace(&mut ud_c_h, ud_s);
                        }
                        let diff_sq: f64 = tc_h.iter().zip(&t_cur).map(|(a, b)| (a - b).powi(2)).sum();
                        let norm_h = tc_h.iter().map(|x| x * x).sum::<f64>().sqrt();
                        temporal_rel_est = Some(diff_sq.sqrt() / (3.0 * norm_h.max(1e-30)));
                    }
                }
                if let Some(t_rel) = temporal_rel_est {
                    diag.set_temporal_rel(t_rel);
                }
                log.push(format!(
                    "BDF2, {} steps ({} free dofs; {})",
                    sub * n_out,
                    free.len(),
                    if force_bdf2 && free.len() <= dense_limit {
                        "opt-in BDF2 mode"
                    } else {
                        "too large for the exact dense method"
                    }
                ));
                if amg_sys.is_some() {
                    if let Some(its) = diag.iterations {
                        log.push(format!(
                            "AMG-CG BDF2 total iterations = {its}, max residual = {:.2e}",
                            diag.max_algebraic_residual
                        ));
                    }
                }
                Ok((HeatStates { times, temps: out, log }, diag))
            }
        }
        Study::Electrostatic
        | Study::AxisymmetricElectrostatic
        | Study::Conduction
        | Study::AxisymmetricConduction
        | Study::AxisymmetricHeatStationary
        | Study::HeatHarmonic { .. }
        | Study::AxisymmetricHeatHarmonic { .. }
        | Study::Magnetostatic { .. }
        | Study::Magnetodynamic { .. }
        | Study::AxisymmetricMagnetodynamic { .. } => {
            Err("heat transfer simplex solver supports heat_stationary and heat_transient".into())
        }
    }
}

pub fn solve_heat_with_source<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    source: &S,
) -> Result<SolveResult, String> {
    solve_heat_bdf2_with_source::<D, S>(mesh, spec, source, TransientHeatOptions::default())
}

pub fn solve_heat_bdf2_with_source<const D: usize, S: SourceField<D>>(
    mesh: &Discretisation,
    spec: &Problem,
    source: &S,
    opts: TransientHeatOptions,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    let order = spec.order;
    let sys = assemble_heat_with_source::<D, S>(mesh, spec, source)?;
    let use_opts = if opts.force_bdf2 || !source.is_uniform() { Some(opts) } else { None };
    let (st, diag) = solve_heat_states_with_source_checked::<D, S>(mesh, spec, &sys, source, use_opts)?;
    let (diagnostics, error_budget) = diag.finish();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut solutions = vec![];
    for (j, row) in st.temps.iter().enumerate() {
        let (a, b) = minmax(row);
        lo = lo.min(a);
        hi = hi.max(b);
        let (fields, cell_fields) = heat_fields_with_spec(mesh, spec, row, &sys.ktensor, order);
        let (label, value) = match st.times.get(j) {
            Some(&t) => (format_time_label(t), Some(t)),
            None => ("stationary".to_string(), None),
        };
        solutions.push(Solution { label, fields, cell_fields, value, ..Default::default() });
    }
    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order: order as u8,
        dim: mesh.dim as u8,
        solutions,
        scalars: vec![("T min (K)".into(), Scalar::Num(lo)), ("T max (K)".into(), Scalar::Num(hi))],
        mode_scalars: Vec::new(),
        log: st.log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: sys.k.nrows(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

pub fn solve_heat(mesh: &Discretisation, spec: &Problem) -> Result<SolveResult, String> {
    if spec.study.is_axisymmetric() || mesh.has_curved() {
        let m = Mesh::from_solver_mesh(mesh).map_err(|e| e.to_string())?;
        return solve_heat_mixed(&m, spec);
    }
    let t0 = Instant::now();
    let order = spec.order;
    let sys = assemble_heat(mesh, spec)?;
    let (st, diag) = solve_heat_states_checked(mesh, spec, &sys)?;
    let (diagnostics, error_budget) = diag.finish();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut solutions = vec![];
    for (j, row) in st.temps.iter().enumerate() {
        let (a, b) = minmax(row);
        lo = lo.min(a);
        hi = hi.max(b);
        let (fields, cell_fields) = heat_fields_with_spec(mesh, spec, row, &sys.ktensor, order);
        let (label, value) = match st.times.get(j) {
            Some(&t) => (format_time_label(t), Some(t)),
            None => ("stationary".to_string(), None),
        };
        solutions.push(Solution { label, fields, cell_fields, value, ..Default::default() });
    }
    let mut scalars = vec![("T min (K)".into(), Scalar::Num(lo)), ("T max (K)".into(), Scalar::Num(hi))];
    append_flux_power_scalars_simplex(&mut scalars, mesh, spec);
    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order: order as u8,
        dim: mesh.dim as u8,
        solutions,
        scalars,
        mode_scalars: Vec::new(),
        log: st.log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: sys.k.nrows(),
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

fn heat_fields_mixed(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    t_mixed: &[f64],
    ktensor: &[M3],
    order: usize,
    compute_cf: bool,
) -> (Vec<Field>, Vec<CellField>) {
    let space = if order <= 1 {
        femcore::fem_mixed::LagrangeSpace::Order1
    } else {
        femcore::fem_mixed::LagrangeSpace::Order2Serendipity
    };
    let scale = vec![-1.0; mixed.n_cells()];
    let qcell = sample_mixed_gradients_at_nodes(mixed, dof_map, t_mixed, Some(ktensor), &scale);
    let q = node_average_mixed(mixed, &qcell, mixed.dim, space);
    let qc = components(&q, mixed.dim);
    let names = femcore::section::component_names(mixed.dim);
    let fields = vec![Field::scalar("T", "K", t_mixed.to_vec()), Field::vector("q", "W/m^2", names, &qc)];
    let cell_fields = if compute_cf {
        let mut cf = CellFields::new_mixed(mixed, order);
        cf.push_real("T", "K", cell_values_at_nodes_mixed(mixed, dof_map, t_mixed));
        cf.push_components("q", names, "W/m^2", &qcell);
        cell_fields_of(&cf)
    } else {
        Vec::new()
    };
    (fields, cell_fields)
}

/// Solves stationary, axisymmetric stationary, or transient heat transfer natively on mixed
/// (`Tri`/`Quad`/`Prism`/`Hex`), 2D/3D curved simplex (`Tri6`/`Tet10`), axisymmetric `(r, z)`, and Infinite Element meshes,
/// preserving the pure-simplex fast path when Cartesian straight simplices without IE are solved.
pub fn solve_heat_mixed(mesh: &Mesh, spec: &Problem) -> Result<SolveResult, String> {
    if !spec.study.is_heat() {
        return Err("heat transfer supports stationary, axisymmetric stationary, and transient studies".into());
    }
    check_transient_heat_guards(spec)?;
    let axisymmetric = spec.study.is_axisymmetric();
    if mesh.is_pure_simplex() && !spec.has_infinite_element() && !axisymmetric && !mesh_has_curved_edges(mesh) {
        let d = discretise(mesh).map_err(|e| e.to_string())?;
        return solve_heat(&d, spec);
    }

    let t0 = Instant::now();
    let order = spec.order;
    let mixed = discretise_mixed(mesh).map_err(|e| e.to_string())?;
    crate::common::validate_curved_tets_mixed(&mixed)?;
    if axisymmetric {
        validate_axisymmetric_mixed(&mixed)?;
    }
    let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let dof_map = MixedLagrangeDofMap::new(&mixed, space);

    check_bcs_active_mixed(&mixed, &spec.bcs, &[])?;
    let ie_map = resolve_ie_domains_mixed(&mixed, spec)?;
    let ktensor =
        plane_tensors_mixed(&mixed, cell_tensor_mixed(&spec.materials, &mixed, TensorKind::Conductivity, None)?);
    for (c, kt) in ktensor.iter().enumerate() {
        if (0..mixed.dim).any(|i| !kt[i][i].is_finite() || kt[i][i] <= 0.0) {
            return Err(format!(
                "domain {} thermal conductivity 'k' must be positive (got {:?})",
                mixed.cell_labels[c], kt[0][0]
            ));
        }
    }
    let k_scalar: Vec<f64> = ktensor.iter().map(|t| t[0][0]).collect();
    let has_aniso_k = spec.materials.has_tensor(TensorKind::Conductivity);

    let mut k = assemble_laplace_ie_mixed_weighted(
        &mixed,
        &dof_map,
        &k_scalar,
        has_aniso_k.then_some(ktensor.as_slice()),
        &ie_map,
        axisymmetric,
    );
    let (wb, wb_tb, has_perfusion) = resolve_cell_perfusion(&mixed.cell_labels, spec)?;
    if has_perfusion {
        k = k.add_scaled(&assemble_mass_mixed_weighted(&mixed, &dof_map, &wb, axisymmetric), 1.0);
    }
    let n = dof_map.n_dofs;
    let k_vol_diag = k.diagonal();
    let mut warnings = Vec::new();
    let q = cell_values_mixed(&spec.materials, &mixed, "Q", Some(0.0))?;
    let mut f = if q.iter().any(|&x| x != 0.0) {
        assemble_source_mixed_weighted(&mixed, &dof_map, &q, axisymmetric)
    } else {
        vec![0.0; n]
    };
    if has_perfusion && wb_tb.iter().any(|&v| v != 0.0) {
        let fp = assemble_source_mixed_weighted(&mixed, &dof_map, &wb_tb, axisymmetric);
        for (fi, &pi) in f.iter_mut().zip(&fp) {
            *fi += pi;
        }
    }
    if let Some(ref cv) = spec.heat_source_cell_nodes {
        let f_imp = assemble_imported_cell_heat_source_mixed(&mixed, &dof_map, cv, axisymmetric)?;
        for (fi, &bi) in f.iter_mut().zip(&f_imp) {
            *fi += bi;
        }
    }
    if let Some(ref hs) = spec.heat_source {
        let f_imp = assemble_imported_heat_source_mixed(&mixed, &dof_map, hs, axisymmetric)?;
        for (fi, &bi) in f.iter_mut().zip(&f_imp) {
            *fi += bi;
        }
    }
    for (hs, scale) in &spec.heat_source_extra {
        let f_imp = assemble_imported_heat_source_mixed(&mixed, &dof_map, hs, axisymmetric)?;
        for (fi, &bi) in f.iter_mut().zip(&f_imp) {
            *fi += bi * *scale;
        }
    }

    let mut tfix: BTreeMap<i32, f64> = BTreeMap::new();
    let mut has_convection = false;
    let mut has_radiation = false;
    for bc in &spec.bcs {
        if let BcKind::FarField { order: ff_order, decay_power, center } = &bc.kind {
            if !(1..=2).contains(ff_order) {
                return Err(format!("far_field condition 'order' must be 1 or 2, got {ff_order}"));
            }
            if !decay_power.is_finite() || *decay_power <= 0.0 {
                return Err(format!("far_field condition 'decay_power' must be positive, got {decay_power}"));
            }
            if let Some(c) = center {
                if c.iter().any(|x| !x.is_finite()) {
                    return Err("far_field condition 'center' has a NaN or infinite coordinate".into());
                }
            }
        }
        for &lab in &bc.labels {
            match &bc.kind {
                BcKind::Temperature(t) => {
                    tfix.insert(lab, *t);
                }
                BcKind::Flux(q0) => {
                    let l = assemble_boundary_load_mixed_weighted(&mixed, &dof_map, &[lab], *q0, axisymmetric);
                    f.iter_mut().zip(&l).for_each(|(a, b)| *a += b);
                }
                BcKind::Convection { h, text } => {
                    has_convection |= *h != 0.0;
                    k = k.add_scaled(
                        &assemble_boundary_mass_mixed_weighted(&mixed, &dof_map, &[lab], *h, axisymmetric),
                        1.0,
                    );
                    let l = assemble_boundary_load_mixed_weighted(&mixed, &dof_map, &[lab], h * text, axisymmetric);
                    f.iter_mut().zip(&l).for_each(|(a, b)| *a += b);
                }
                BcKind::Radiation { emissivity, view_factor, .. } => {
                    has_radiation |= *emissivity * *view_factor > 0.0;
                }
                BcKind::FarField { .. } | BcKind::InfiniteElement(_) => {}
                other => return Err(format!("'{}' is not a heat-transfer boundary condition", other.name())),
            }
        }
    }

    let ref_labels: Vec<i32> = tfix.keys().copied().collect();
    let k_perm = FarFieldPermittivity::Tensor(&ktensor);
    for bc in &spec.bcs {
        if let BcKind::FarField { order: ff_order, decay_power, center } = &bc.kind {
            let ff_labs: Vec<i32> = bc.labels.iter().copied().filter(|l| !tfix.contains_key(l)).collect();
            if !ff_labs.is_empty() {
                let c = center.unwrap_or_else(|| farfield_centroid_mixed_weighted(&mixed, &ref_labels, axisymmetric));
                let k_far = assemble_farfield_robin_mixed_weighted(
                    &mixed,
                    &dof_map,
                    &ff_labs,
                    *ff_order,
                    *decay_power,
                    c,
                    1.0,
                    k_perm,
                    axisymmetric,
                );
                let ones = vec![1.0; n];
                let row_sums = k_far.matvec(&ones);
                if row_sums.iter().any(|&v| v > 0.0) {
                    has_convection = true;
                }
                if let Some(w) = check_farfield_robin_conductance(
                    mixed.dim,
                    mixed.bbox(),
                    n,
                    &ktensor,
                    &k_vol_diag,
                    &row_sums,
                    &ref_labels,
                    center.is_some(),
                ) {
                    warnings.push(w);
                }
                k = k.add_scaled(&k_far, 1.0);
                let t_inf = spec.farfield_t_inf;
                if t_inf != 0.0 {
                    for (fi, &rs) in f.iter_mut().zip(&row_sums) {
                        *fi += rs * t_inf;
                    }
                }
            }
        }
    }

    let (ie_rat_facets, ie_exp_facets) = classify_ie_outer_facets_mixed(&mixed, &ie_map);
    if !ie_exp_facets.is_empty() {
        let k_ie_rob = assemble_ie_outer_robin_mixed_weighted(
            &mixed,
            &dof_map,
            &ie_exp_facets,
            &ie_map,
            1.0,
            k_perm,
            axisymmetric,
        );
        let ones = vec![1.0; n];
        let row_sums = k_ie_rob.matvec(&ones);
        if row_sums.iter().any(|&v| v > 0.0) {
            has_convection = true;
        }
        k = k.add_scaled(&k_ie_rob, 1.0);
        let t_inf = spec.farfield_t_inf;
        if t_inf != 0.0 {
            for (fi, &rs) in f.iter_mut().zip(&row_sums) {
                *fi += rs * t_inf;
            }
        }
    }

    let (mut fixed, mut vals) = dof_map.dirichlet_constraints(&mixed, &tfix);
    if !ie_rat_facets.is_empty() {
        let fixed_set: BTreeSet<usize> = fixed.iter().copied().collect();
        let mut ie_dofs = BTreeSet::new();
        let mut fbuf = Vec::new();
        for &f_idx in &ie_rat_facets {
            dof_map.facet_dofs(&mixed, f_idx, &mut fbuf);
            for &d in &fbuf {
                if !fixed_set.contains(&d) {
                    ie_dofs.insert(d);
                }
            }
        }
        if !ie_dofs.is_empty() {
            let mut pairs: Vec<(usize, f64)> = fixed.into_iter().zip(vals).collect();
            for d in ie_dofs {
                pairs.push((d, spec.farfield_t_inf));
            }
            pairs.sort_by_key(|p| p.0);
            fixed = pairs.iter().map(|p| p.0).collect();
            vals = pairs.iter().map(|p| p.1).collect();
        }
    }

    let is_singular_neumann = fixed.is_empty() && !has_convection && !has_radiation && !has_perfusion;
    if spec.study.is_heat_stationary() && is_singular_neumann {
        return Err("heat transfer needs a fixed-temperature, convection, or radiation boundary (or nonzero perfusion w_b; an all-insulated body with w_b = 0 has no unique solution)".into());
    }

    if spec.is_nonlinear_heat() {
        let mut res =
            solve_nonlinear_heat_mixed_impl(t0, &mixed, &dof_map, &ie_map, spec, &k, &f, &ktensor, &fixed, &vals)?;
        append_flux_power_scalars_mixed(&mut res.scalars, &mixed, spec, axisymmetric);
        if !warnings.is_empty() {
            if let Some(ref mut d) = res.diagnostics {
                for w in &warnings {
                    res.log.push(format!("warning [{}]: {}", w.code, w.message));
                    d.warnings.push(w.clone());
                }
            }
        }
        return Ok(res);
    }

    let mut log = Vec::new();
    let mut diag = DfsDiag::new("direct_chol");
    let (times, temps_mixed) = match &spec.study {
        Study::HeatStationary | Study::AxisymmetricHeatStationary => {
            let coords = dof_map.dof_coordinates(&mixed);
            let (t_sol, note, d0) = solve_spd_mixed_checked(spec.solver, mixed.dim, &coords, &k, &f, &fixed, &vals)?;
            diag = d0;
            log.extend(note);
            (vec![], vec![t_sol])
        }
        Study::HeatTransient { t_end, n_out, t0: t0_expr } => {
            if *t_end <= 0.0 || *n_out < 1 {
                return Err("end time must be positive and at least one output time is needed".into());
            }
            let rho = cell_values_mixed(&spec.materials, &mixed, "rho", Some(1.0))?;
            let cp = cell_values_mixed(&spec.materials, &mixed, "Cp", Some(1.0))?;
            let rcp: Vec<f64> = rho.iter().zip(&cp).map(|(a, b)| a * b).collect();
            let m = assemble_mass_mixed_weighted(&mixed, &dof_map, &rcp, axisymmetric);
            let times: Vec<f64> = (0..=*n_out).map(|j| t_end * j as f64 / *n_out as f64).collect();
            let free = free_dofs(n, &fixed);
            let kff = k.submatrix(&free, &free);
            let mff = m.submatrix(&free, &free);
            let kfx = k.submatrix(&free, &fixed);
            let coords = dof_map.dof_coordinates(&mixed);
            let mut y0 = eval_at(t0_expr, &coords, mixed.dim).map_err(|e| format!("initial temperature: {e}"))?;
            for (&i, &v) in fixed.iter().zip(&vals) {
                y0[i] = v;
            }
            if spec.time_stepper == "adaptive" && free.len() <= 50_000 {
                let (mut hs, d_adapt) = solve_linear_heat_adaptive_bdf_uniform(
                    n,
                    &free,
                    &fixed,
                    &vals,
                    &kff,
                    &mff,
                    &kfx,
                    &f,
                    &y0,
                    &times,
                    *t_end,
                    spec.tol,
                    " mixed-cell",
                    is_singular_neumann,
                )?;
                diag = d_adapt;
                log.append(&mut hs.log);
                (hs.times, hs.temps)
            } else {
                if spec.time_stepper == "adaptive" && free.len() > 50_000 {
                    log.push(format!(
                        "adaptive time_stepper requested for {} free mixed-cell dofs (> 50000); using fixed BDF2",
                        free.len()
                    ));
                }
                let kx = if fixed.is_empty() { vec![0.0; free.len()] } else { kfx.matvec(&vals) };
                let rhs0: Vec<f64> = free.iter().enumerate().map(|(a, &i)| f[i] - kx[a]).collect();
                let mut out = vec![vec![0.0; n]; times.len()];
                for row in out.iter_mut() {
                    for (&i, &v) in fixed.iter().zip(&vals) {
                        row[i] = v;
                    }
                }
                let dense_limit = 2500;
                if free.len() <= dense_limit {
                    diag.solver_kind = "dense_eigh".into();
                    let ts_opt = if is_singular_neumann {
                        None
                    } else {
                        let s0 = DirectSolver::new(&kff, true)?;
                        let (ts, chk0) = s0.try_solve_checked(&kff, &rhs0)?;
                        diag.absorb_direct(&chk0);
                        diag.solver_kind = "dense_eigh".into();
                        Some(ts)
                    };
                    let (lam, vecs) = gen_eigh(&kff.to_dense(), &mff.to_dense(), free.len())?;
                    let k_fro = kff.values().iter().map(|x| x * x).sum::<f64>().sqrt();
                    let m_fro = mff.values().iter().map(|x| x * x).sum::<f64>().sqrt();
                    for (k_i, (vk, &lk)) in vecs.iter().zip(&lam).enumerate() {
                        let res = eig_mode_residual(&kff, &mff, k_fro, m_fro, vk, lk);
                        if k_i == 0 {
                            diag.per_mode_residuals.push(res);
                        }
                        diag.max_algebraic_residual = diag.max_algebraic_residual.max(res);
                    }
                    if let Some(ts) = ts_opt {
                        let y0f: Vec<f64> = free.iter().enumerate().map(|(a, &i)| y0[i] - ts[a]).collect();
                        let myf = mff.matvec(&y0f);
                        let c: Vec<f64> = vecs.iter().map(|v| v.iter().zip(&myf).map(|(a, b)| a * b).sum()).collect();
                        for (j, &t) in times.iter().enumerate() {
                            for (a, &i) in free.iter().enumerate() {
                                out[j][i] = ts[a];
                            }
                            for (idx, v) in vecs.iter().enumerate() {
                                let w = (-lam[idx] * t).exp() * c[idx];
                                for (a, &i) in free.iter().enumerate() {
                                    out[j][i] += w * v[a];
                                }
                            }
                        }
                    } else {
                        let y0f: Vec<f64> = free.iter().map(|&i| y0[i]).collect();
                        let myf = mff.matvec(&y0f);
                        let c: Vec<f64> = vecs.iter().map(|v| v.iter().zip(&myf).map(|(a, b)| a * b).sum()).collect();
                        let f_proj: Vec<f64> =
                            vecs.iter().map(|v| v.iter().zip(&rhs0).map(|(a, b)| a * b).sum()).collect();
                        let lam_max = lam.iter().copied().fold(0.0_f64, f64::max);
                        for (j, &t) in times.iter().enumerate() {
                            for (idx, v) in vecs.iter().enumerate() {
                                let lk = if lam[idx] <= 1e-12 * lam_max { 0.0 } else { lam[idx] };
                                let z = lk * t;
                                let w = (-z).exp() * c[idx] + t * phi1_exp(z) * f_proj[idx];
                                for (a, &i) in free.iter().enumerate() {
                                    out[j][i] += w * v[a];
                                }
                            }
                        }
                    }
                    log.push(format!(
                        "exact semi-discrete solution (dense eigendecomposition, {} free mixed-cell dofs)",
                        free.len()
                    ));
                } else {
                    let sub = 8usize;
                    let dt = times[1] / sub as f64;
                    let a1 = mff.scaled(1.0 / dt).add_scaled(&kff, 1.0);
                    let a2 = mff.scaled(1.5 / dt).add_scaled(&kff, 1.0);
                    let s1 = DirectSolver::new(&a1, true)?;
                    let s2 = DirectSolver::new(&a2, true)?;
                    if is_singular_neumann {
                        let y0f: Vec<f64> = free.iter().map(|&i| y0[i]).collect();
                        let mut yprev = y0f.clone();
                        let my0 = mff.matvec(&y0f);
                        let rhs1: Vec<f64> = my0.iter().zip(&rhs0).map(|(v, f0)| v / dt + f0).collect();
                        let (mut y, chk1) = s1.try_solve_checked(&a1, &rhs1)?;
                        diag.absorb_direct(&chk1);
                        for (a, &i) in free.iter().enumerate() {
                            out[0][i] = y0f[a];
                        }
                        for s in 1..=sub * n_out {
                            if s > 1 {
                                let my = mff.matvec(&y);
                                let mp = mff.matvec(&yprev);
                                let rhs: Vec<f64> =
                                    (0..free.len()).map(|a| (2.0 * my[a] - 0.5 * mp[a]) / dt + rhs0[a]).collect();
                                let (ynew, chks) = s2.try_solve_checked(&a2, &rhs)?;
                                diag.absorb_direct(&chks);
                                yprev = std::mem::replace(&mut y, ynew);
                            }
                            if s % sub == 0 {
                                for (a, &i) in free.iter().enumerate() {
                                    out[s / sub][i] = y[a];
                                }
                            }
                        }
                        if free.len() <= 25_000 {
                            let sub_h = 2 * sub;
                            let dt_h = dt * 0.5;
                            let a1h = mff.scaled(1.0 / dt_h).add_scaled(&kff, 1.0);
                            let a2h = mff.scaled(1.5 / dt_h).add_scaled(&kff, 1.0);
                            let s1h = DirectSolver::new(&a1h, true)?;
                            let s2h = DirectSolver::new(&a2h, true)?;
                            let mut yp_h = y0f.clone();
                            let rhs1_h: Vec<f64> = my0.iter().zip(&rhs0).map(|(v, f0)| v / dt_h + f0).collect();
                            let mut y_h = s1h.try_solve(&rhs1_h)?;
                            for _ in 2..=sub_h * n_out {
                                let my = mff.matvec(&y_h);
                                let mp = mff.matvec(&yp_h);
                                let rhs: Vec<f64> =
                                    (0..free.len()).map(|a| (2.0 * my[a] - 0.5 * mp[a]) / dt_h + rhs0[a]).collect();
                                let ynew = s2h.try_solve(&rhs)?;
                                yp_h = std::mem::replace(&mut y_h, ynew);
                            }
                            let diff_sq: f64 = y_h.iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum();
                            let norm_h = y_h.iter().map(|x| x * x).sum::<f64>().sqrt();
                            diag.set_temporal_rel(diff_sq.sqrt() / (3.0 * norm_h.max(1e-30)));
                        }
                    } else {
                        let s0 = DirectSolver::new(&kff, true)?;
                        let (ts, chk0) = s0.try_solve_checked(&kff, &rhs0)?;
                        diag.absorb_direct(&chk0);
                        let y0f: Vec<f64> = free.iter().enumerate().map(|(a, &i)| y0[i] - ts[a]).collect();
                        let mut yprev = y0f.clone();
                        let my0 = mff.matvec(&y0f);
                        let rhs1: Vec<f64> = my0.iter().map(|v| v / dt).collect();
                        let (mut y, chk1) = s1.try_solve_checked(&a1, &rhs1)?;
                        diag.absorb_direct(&chk1);
                        for (a, &i) in free.iter().enumerate() {
                            out[0][i] = ts[a] + y0f[a];
                        }
                        for s in 1..=sub * n_out {
                            if s > 1 {
                                let my = mff.matvec(&y);
                                let mp = mff.matvec(&yprev);
                                let rhs: Vec<f64> = my.iter().zip(&mp).map(|(a, b)| (2.0 * a - 0.5 * b) / dt).collect();
                                let (ynew, chks) = s2.try_solve_checked(&a2, &rhs)?;
                                diag.absorb_direct(&chks);
                                yprev = std::mem::replace(&mut y, ynew);
                            }
                            if s % sub == 0 {
                                for (a, &i) in free.iter().enumerate() {
                                    out[s / sub][i] = ts[a] + y[a];
                                }
                            }
                        }
                        if free.len() <= 25_000 {
                            let sub_h = 2 * sub;
                            let dt_h = dt * 0.5;
                            let a1h = mff.scaled(1.0 / dt_h).add_scaled(&kff, 1.0);
                            let a2h = mff.scaled(1.5 / dt_h).add_scaled(&kff, 1.0);
                            let s1h = DirectSolver::new(&a1h, true)?;
                            let s2h = DirectSolver::new(&a2h, true)?;
                            let mut yp_h = y0f.clone();
                            let mut y_h = s1h.try_solve(&my0.iter().map(|v| v / dt_h).collect::<Vec<_>>())?;
                            for _ in 2..=sub_h * n_out {
                                let my = mff.matvec(&y_h);
                                let mp = mff.matvec(&yp_h);
                                let rhs: Vec<f64> =
                                    my.iter().zip(&mp).map(|(a, b)| (2.0 * a - 0.5 * b) / dt_h).collect();
                                let ynew = s2h.try_solve(&rhs)?;
                                yp_h = std::mem::replace(&mut y_h, ynew);
                            }
                            let diff_sq: f64 = y_h.iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum();
                            let norm_h = (0..free.len()).map(|a| (ts[a] + y_h[a]).powi(2)).sum::<f64>().sqrt();
                            diag.set_temporal_rel(diff_sq.sqrt() / (3.0 * norm_h.max(1e-30)));
                        }
                    }
                    log.push(format!("BDF2, {} steps ({} free mixed-cell dofs)", sub * n_out, free.len()));
                }
                (times, out)
            }
        }
        Study::Electrostatic
        | Study::AxisymmetricElectrostatic
        | Study::Conduction
        | Study::AxisymmetricConduction
        | Study::Magnetostatic { .. }
        | Study::HeatHarmonic { .. }
        | Study::AxisymmetricHeatHarmonic { .. }
        | Study::Magnetodynamic { .. }
        | Study::AxisymmetricMagnetodynamic { .. } => {
            return Err("heat transfer supports the stationary and transient studies".into());
        }
    };
    for w in &warnings {
        log.push(format!("warning [{}]: {}", w.code, w.message));
        diag.push_warning(&w.code, w.severity, w.message.clone());
    }
    let (diagnostics, error_budget) = diag.finish();

    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut solutions = Vec::with_capacity(temps_mixed.len());
    for (j, row) in temps_mixed.iter().enumerate() {
        let (fields, cell_fields) = heat_fields_mixed(&mixed, &dof_map, row, &ktensor, order, spec.compute_cell_fields);
        let (a, b) = minmax(row);
        lo = lo.min(a);
        hi = hi.max(b);
        let (label, value) = match times.get(j) {
            Some(&t) => (format_time_label(t), Some(t)),
            None => ("stationary".to_string(), None),
        };
        solutions.push(Solution { label, fields, cell_fields, value, ..Default::default() });
    }

    let mut scalars = vec![("T min (K)".into(), Scalar::Num(lo)), ("T max (K)".into(), Scalar::Num(hi))];
    append_flux_power_scalars_mixed(&mut scalars, &mixed, spec, axisymmetric);
    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order: order as u8,
        dim: mixed.dim as u8,
        solutions,
        scalars,
        mode_scalars: Vec::new(),
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

#[allow(clippy::too_many_arguments)]
fn solve_nonlinear_heat_mixed_impl(
    t0: Instant,
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    ie_map: &BTreeMap<i32, crate::common::ResolvedIeDomain>,
    spec: &Problem,
    k_base: &Csr,
    f: &[f64],
    ktensor: &[M3],
    fixed: &[usize],
    vals: &[f64],
) -> Result<SolveResult, String> {
    let dim = mixed.dim;
    let order = spec.order;
    let space = dof_map.space;
    let n = dof_map.n_dofs;
    let axisymmetric = spec.study.is_axisymmetric();
    let free = free_dofs(n, fixed);
    let n_free = free.len();
    let mut inv_free = vec![usize::MAX; n];
    for (r, &gd) in free.iter().enumerate() {
        inv_free[gd] = r;
    }

    // Collect mixed radiation facets
    let mut rad_facets: Vec<(usize, f64, f64, f64)> = Vec::new(); // (facet_idx, alpha_rad, t_amb4, t_amb)
    for bc in &spec.bcs {
        if let BcKind::Radiation { emissivity, t_ambient, view_factor } = bc.kind {
            let alpha = emissivity * view_factor * SIGMA_SB;
            if alpha <= 0.0 {
                continue;
            }
            let t_amb4 = t_ambient.powi(4);
            for fi in 0..mixed.n_facets() {
                if bc.labels.contains(&mixed.facet_labels[fi]) {
                    rad_facets.push((fi, alpha, t_amb4, t_ambient));
                }
            }
        }
    }
    let has_rad = !rad_facets.is_empty();
    let has_k_curve = !spec.k_curves.is_empty();
    let (wb, _, has_perfusion) = resolve_cell_perfusion(&mixed.cell_labels, spec)?;

    // Linear boundary + perfusion matrix when k(T) varies, else full k_base
    let k_lin_full = if has_k_curve {
        let zeros = vec![0.0; mixed.n_cells()];
        let k0_vol = assemble_laplace_ie_mixed_weighted(mixed, dof_map, &zeros, None, ie_map, axisymmetric);
        let mut kb = k0_vol;
        if has_perfusion {
            kb = kb.add_scaled(&assemble_mass_mixed_weighted(mixed, dof_map, &wb, axisymmetric), 1.0);
        }
        let mut tfix_set = BTreeSet::new();
        for bc in &spec.bcs {
            for &lab in &bc.labels {
                match &bc.kind {
                    BcKind::Temperature(_) => {
                        tfix_set.insert(lab);
                    }
                    BcKind::Convection { h, .. } if *h != 0.0 => {
                        kb = kb.add_scaled(
                            &assemble_boundary_mass_mixed_weighted(mixed, dof_map, &[lab], *h, axisymmetric),
                            1.0,
                        );
                    }
                    _ => {}
                }
            }
        }
        let ref_labels: Vec<i32> = tfix_set.iter().copied().collect();
        let k_perm = FarFieldPermittivity::Tensor(ktensor);
        for bc in &spec.bcs {
            if let BcKind::FarField { order: ff_order, decay_power, center } = &bc.kind {
                let ff_labs: Vec<i32> = bc.labels.iter().copied().filter(|l| !tfix_set.contains(l)).collect();
                if !ff_labs.is_empty() {
                    let c =
                        center.unwrap_or_else(|| farfield_centroid_mixed_weighted(mixed, &ref_labels, axisymmetric));
                    let k_far = assemble_farfield_robin_mixed_weighted(
                        mixed,
                        dof_map,
                        &ff_labs,
                        *ff_order,
                        *decay_power,
                        c,
                        1.0,
                        k_perm,
                        axisymmetric,
                    );
                    kb = kb.add_scaled(&k_far, 1.0);
                }
            }
        }
        let (_, ie_exp_facets) = classify_ie_outer_facets_mixed(mixed, ie_map);
        if !ie_exp_facets.is_empty() {
            let k_ie_rob = assemble_ie_outer_robin_mixed_weighted(
                mixed,
                dof_map,
                &ie_exp_facets,
                ie_map,
                1.0,
                k_perm,
                axisymmetric,
            );
            kb = kb.add_scaled(&k_ie_rob, 1.0);
        }
        kb
    } else {
        k_base.clone()
    };
    let k_lin_ff = k_lin_full.submatrix(&free, &free);
    let k_lin_fx = k_lin_full.submatrix(&free, fixed);

    // Build fixed CSR sparsity pattern on free DOFs
    let mut rows: Vec<Vec<u32>> = vec![Vec::new(); n_free];
    for r in 0..n_free {
        rows[r].push(r as u32);
        rows[r].extend_from_slice(k_lin_ff.row(r).0);
    }
    for c in 0..mixed.n_cells() {
        let cdofs = dof_map.cell_dofs(c);
        for &ga in cdofs {
            let ra = inv_free[ga];
            if ra == usize::MAX {
                continue;
            }
            for &gb in cdofs {
                let rb = inv_free[gb];
                if rb != usize::MAX {
                    rows[ra].push(rb as u32);
                }
            }
        }
    }
    let mut fbuf = Vec::new();
    for &(fi, _, _, _) in &rad_facets {
        dof_map.facet_dofs(mixed, fi, &mut fbuf);
        for &ga in &fbuf {
            let ra = inv_free[ga];
            if ra == usize::MAX {
                continue;
            }
            for &gb in &fbuf {
                let rb = inv_free[gb];
                if rb != usize::MAX {
                    rows[ra].push(rb as u32);
                }
            }
        }
    }
    let mut indptr = Vec::with_capacity(n_free + 1);
    indptr.push(0);
    let mut indices = Vec::new();
    for row in &mut rows {
        row.sort_unstable();
        row.dedup();
        indices.extend_from_slice(row);
        indptr.push(indices.len());
    }

    let eval_mixed_stat_res = |u_free: &[f64], out: &mut [f64]| {
        if n_free == 0 {
            return;
        }
        let mut t_full = vec![0.0; n];
        for (&gd, &v) in fixed.iter().zip(vals) {
            t_full[gd] = v;
        }
        for (r, &gd) in free.iter().enumerate() {
            t_full[gd] = u_free[r];
        }
        let kx = if fixed.is_empty() { vec![0.0; n_free] } else { k_lin_fx.matvec(vals) };
        let ku = k_lin_ff.matvec(u_free);
        for r in 0..n_free {
            out[r] = ku[r] + kx[r] - f[free[r]];
        }
        if has_k_curve {
            let mut vals_s = Vec::new();
            let mut dxi = Vec::new();
            let mut sn = Vec::new();
            let mut sdn = Vec::new();
            for c in 0..mixed.n_cells() {
                let ct = mixed.cell_type(c);
                let iso = IsoparametricCell::from_mesh(mixed, c);
                let qdeg = if iso.curved || axisymmetric { (2 * order + 4).max(8) } else { (2 * order).max(2) };
                let rule = quad_rule_mixed(ct, qdeg);
                let cdofs = dof_map.cell_dofs(c);
                let dom = mixed.cell_labels[c];
                for (xi, &wq_ref) in rule.pts.iter().zip(&rule.w) {
                    let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                    lagrange_shape_into(ct, space, xi, &mut vals_s, &mut dxi);
                    let grads: Vec<[f64; 3]> = dxi.iter().map(|&g_ref| jac.map_grad(g_ref)).collect();
                    let mut tq = 0.0;
                    let mut gt = [0.0; 3];
                    for (a, &gd) in cdofs.iter().enumerate() {
                        let ta = t_full[gd];
                        tq += ta * vals_s[a];
                        for i in 0..dim {
                            gt[i] += ta * grads[a][i];
                        }
                    }
                    let kc = match spec.k_curves.get(&dom) {
                        Some((curve, euler)) => {
                            femcore::section::plane_tensor(&curve.eval_matrix_global(tq, *euler), dim)
                        }
                        None => ktensor[c],
                    };
                    let mut flux = [0.0; 3];
                    for i in 0..dim {
                        for j in 0..dim {
                            flux[i] += kc[i][j] * gt[j];
                        }
                    }
                    let wq = wq_ref * jac.det.abs() * axi_weight(jac.x, axisymmetric);
                    for (a, &gd) in cdofs.iter().enumerate() {
                        let ra = inv_free[gd];
                        if ra != usize::MAX {
                            let mut dot = 0.0;
                            for i in 0..dim {
                                dot += grads[a][i] * flux[i];
                            }
                            out[ra] += wq * dot;
                        }
                    }
                }
            }
        }
        let fdeg = if axisymmetric || mixed.has_curved() { (2 * order + 4).max(8) } else { 2 * order + 4 };
        let mut fdofs = Vec::new();
        for &(fi, alpha, t_amb4, _) in &rad_facets {
            let ft = mixed.facet_type(fi);
            let frule = facet_rule_mixed(ft, fdeg);
            dof_map.facet_dofs(mixed, fi, &mut fdofs);
            for (xi, &wq_ref) in frule.pts.iter().zip(&frule.w) {
                let (x_q, ds, _) = eval_facet_jacobian(mixed, fi, xi);
                let (nv, _) = facet_lagrange_shape(ft, space, xi);
                let tq: f64 = nv.iter().zip(&fdofs).map(|(&na, &gd)| na * t_full[gd]).sum();
                if !tq.is_finite() || tq < 0.0 {
                    out.fill(f64::NAN);
                    return;
                }
                let wq = wq_ref * ds * alpha * (tq.powi(4) - t_amb4) * axi_weight(x_q, axisymmetric);
                for (a, &gd) in fdofs.iter().enumerate() {
                    let ra = inv_free[gd];
                    if ra != usize::MAX {
                        out[ra] += wq * nv[a];
                    }
                }
            }
        }
    };

    let eval_mixed_stat_jac = |u_free: &[f64], values: &mut [f64]| {
        values.fill(0.0);
        copy_csr_into_template(&k_lin_ff, &indptr, &indices, values);
        let mut t_full = vec![0.0; n];
        for (&gd, &v) in fixed.iter().zip(vals) {
            t_full[gd] = v;
        }
        for (r, &gd) in free.iter().enumerate() {
            t_full[gd] = u_free[r];
        }
        if has_k_curve {
            let mut vals_s = Vec::new();
            let mut dxi = Vec::new();
            let mut sn = Vec::new();
            let mut sdn = Vec::new();
            for c in 0..mixed.n_cells() {
                let ct = mixed.cell_type(c);
                let iso = IsoparametricCell::from_mesh(mixed, c);
                let qdeg = if iso.curved || axisymmetric { (2 * order + 4).max(8) } else { (2 * order).max(2) };
                let rule = quad_rule_mixed(ct, qdeg);
                let cdofs = dof_map.cell_dofs(c);
                let nloc = cdofs.len();
                let dom = mixed.cell_labels[c];
                for (xi, &wq_ref) in rule.pts.iter().zip(&rule.w) {
                    let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                    lagrange_shape_into(ct, space, xi, &mut vals_s, &mut dxi);
                    let grads: Vec<[f64; 3]> = dxi.iter().map(|&g_ref| jac.map_grad(g_ref)).collect();
                    let mut tq = 0.0;
                    let mut gt = [0.0; 3];
                    for (a, &gd) in cdofs.iter().enumerate() {
                        let ta = t_full[gd];
                        tq += ta * vals_s[a];
                        for i in 0..dim {
                            gt[i] += ta * grads[a][i];
                        }
                    }
                    let (kc, dkc) = match spec.k_curves.get(&dom) {
                        Some((curve, euler)) => (
                            femcore::section::plane_tensor(&curve.eval_matrix_global(tq, *euler), dim),
                            femcore::section::plane_tensor(&curve.eval_matrix_deriv_global(tq, *euler), dim),
                        ),
                        None => (ktensor[c], [[0.0; 3]; 3]),
                    };
                    let mut dflux = [0.0; 3];
                    for i in 0..dim {
                        for j in 0..dim {
                            dflux[i] += dkc[i][j] * gt[j];
                        }
                    }
                    let wq = wq_ref * jac.det.abs() * axi_weight(jac.x, axisymmetric);
                    for a in 0..nloc {
                        let ra = inv_free[cdofs[a]];
                        if ra == usize::MAX {
                            continue;
                        }
                        let mut ga_dot_df = 0.0;
                        let mut kg_a = [0.0; 3];
                        for i in 0..dim {
                            ga_dot_df += grads[a][i] * dflux[i];
                            for j in 0..dim {
                                kg_a[i] += kc[j][i] * grads[a][j];
                            }
                        }
                        for b in 0..nloc {
                            let rb = inv_free[cdofs[b]];
                            if rb != usize::MAX {
                                let mut diff_ab = 0.0;
                                for i in 0..dim {
                                    diff_ab += kg_a[i] * grads[b][i];
                                }
                                add_to_csr_template(
                                    &indptr,
                                    &indices,
                                    values,
                                    ra,
                                    rb,
                                    wq * (diff_ab + ga_dot_df * vals_s[b]),
                                );
                            }
                        }
                    }
                }
            }
        }
        let fdeg = if axisymmetric || mixed.has_curved() { (2 * order + 4).max(8) } else { 2 * order + 4 };
        let mut fdofs = Vec::new();
        for &(fi, alpha, _, _) in &rad_facets {
            let ft = mixed.facet_type(fi);
            let frule = facet_rule_mixed(ft, fdeg);
            dof_map.facet_dofs(mixed, fi, &mut fdofs);
            for (xi, &wq_ref) in frule.pts.iter().zip(&frule.w) {
                let (x_q, ds, _) = eval_facet_jacobian(mixed, fi, xi);
                let (nv, _) = facet_lagrange_shape(ft, space, xi);
                let tq: f64 = nv.iter().zip(&fdofs).map(|(&na, &gd)| na * t_full[gd]).sum();
                let wq = wq_ref * ds * 4.0 * alpha * tq.max(0.0).powi(3) * axi_weight(x_q, axisymmetric);
                for (a, &ga) in fdofs.iter().enumerate() {
                    let ra = inv_free[ga];
                    if ra == usize::MAX {
                        continue;
                    }
                    for (b, &gb) in fdofs.iter().enumerate() {
                        let rb = inv_free[gb];
                        if rb != usize::MAX {
                            add_to_csr_template(&indptr, &indices, values, ra, rb, wq * nv[a] * nv[b]);
                        }
                    }
                }
            }
        }
    };

    let mut log = Vec::new();
    let mut diag = DfsDiag::new("snes_newton");
    let (times, temps_mixed) = match &spec.study {
        Study::HeatStationary | Study::AxisymmetricHeatStationary => {
            let mut ref_sum = 0.0;
            let mut ref_cnt = 0usize;
            for &v in vals {
                if v > 0.0 {
                    ref_sum += v;
                    ref_cnt += 1;
                }
            }
            for &(_, _, _, ta) in &rad_facets {
                if ta > 0.0 {
                    ref_sum += ta;
                    ref_cnt += 1;
                }
            }
            let t_ref_init = if ref_cnt > 0 { (ref_sum / ref_cnt as f64).max(4.0) } else { 293.15 };
            let mut k_init = k_base.clone();
            let mut f_init = f.to_vec();
            for bc in &spec.bcs {
                if let BcKind::Radiation { emissivity, t_ambient, view_factor } = bc.kind {
                    let alpha = emissivity * view_factor * SIGMA_SB;
                    if alpha > 0.0 {
                        let h0 = 4.0 * alpha * t_ref_init.powi(3);
                        let q0 = alpha * (3.0 * t_ref_init.powi(4) + t_ambient.powi(4));
                        k_init = k_init.add_scaled(
                            &assemble_boundary_mass_mixed_weighted(mixed, dof_map, &bc.labels, h0, axisymmetric),
                            1.0,
                        );
                        let l0 = assemble_boundary_load_mixed_weighted(mixed, dof_map, &bc.labels, q0, axisymmetric);
                        for (fi, &li) in f_init.iter_mut().zip(&l0) {
                            *fi += li;
                        }
                    }
                }
            }
            let k_init_ff = k_init.submatrix(&free, &free);
            let k_init_fx = k_init.submatrix(&free, fixed);
            let kx0 = if fixed.is_empty() { vec![0.0; n_free] } else { k_init_fx.matvec(vals) };
            let rhs0: Vec<f64> = free.iter().enumerate().map(|(r, &gd)| f_init[gd] - kx0[r]).collect();
            let mut u0 = DirectSolver::new(&k_init_ff, true)
                .and_then(|s| s.try_solve(&rhs0))
                .unwrap_or_else(|_| vec![t_ref_init; n_free]);
            if has_rad {
                for v in &mut u0 {
                    if !v.is_finite() || *v <= 0.0 {
                        *v = t_ref_init.max(1.0);
                    }
                }
            }
            let rhs_scale = rhs0.iter().map(|x| x * x).sum::<f64>().sqrt().max(1.0);
            let diag_ku_scale: f64 =
                k_init_ff.diagonal().iter().zip(&u0).map(|(d, u)| (d * u).powi(2)).sum::<f64>().sqrt();
            let res_scale = rhs_scale.max(diag_ku_scale);
            let user_tol = if spec.tol > 0.0 { spec.tol } else { 1e-10 };
            let n_opts = NewtonOptions {
                rtol: user_tol.min(1e-10),
                atol: (user_tol * 1e-2).clamp(1e-13, 1e-10) * res_scale,
                stol: 1e-14,
                max_it: 50,
                line_search: LineSearch::Backtracking { c: 1e-4, alpha_min: 1e-8 },
                definiteness: if has_k_curve { Definiteness::General } else { Definiteness::PositiveDefinite },
                jacobian_lag: 1,
            };
            let mut f_fn = |u: &[f64], fx: &mut [f64]| eval_mixed_stat_res(u, fx);
            let mut jac_fn = |u: &[f64]| -> Csr {
                let mut values = vec![0.0; indptr[n_free]];
                eval_mixed_stat_jac(u, &mut values);
                Csr::try_new(n_free, n_free, indptr.clone(), indices.clone(), values)
                    .expect("fixed-pattern mixed thermal Jacobian CSR")
            };
            let nl = newton(&mut f_fn, &mut jac_fn, &u0, &n_opts)
                .map_err(|e| format!("nonlinear mixed thermal Newton failed: {e}"))?;
            let last_norm = nl.residual_norms.last().copied().unwrap_or(f64::NAN);
            if !nl.reason.is_converged() {
                return Err(format!(
                    "nonlinear mixed thermal Newton failed to converge ({:?} after {} iterations, residual {:.3e})",
                    nl.reason, nl.iterations, last_norm
                ));
            }
            let mut t_sol = vec![0.0; n];
            for (&gd, &v) in fixed.iter().zip(vals) {
                t_sol[gd] = v;
            }
            for (r, &gd) in free.iter().enumerate() {
                t_sol[gd] = nl.x[r];
            }
            diag.iterations = Some(nl.iterations);
            diag.converged = true;
            diag.max_algebraic_residual = last_norm / res_scale;
            log.push(format!(
                "nonlinear mixed heat Newton: {} iteration(s), residual {:.2e}",
                nl.iterations, diag.max_algebraic_residual
            ));
            (vec![], vec![t_sol])
        }
        Study::HeatTransient { t_end, n_out, t0: t0_expr } => {
            if *t_end <= 0.0 || *n_out < 1 {
                return Err("end time must be positive and at least one output time is needed".into());
            }
            let rho = cell_values_mixed(&spec.materials, mixed, "rho", Some(1.0))?;
            let cp_const = cell_values_mixed(&spec.materials, mixed, "Cp", Some(1.0))?;
            let has_cp_curve = !spec.cp_curves.is_empty();
            let rcp: Vec<f64> = rho.iter().zip(&cp_const).map(|(a, b)| a * b).collect();
            let m_const = assemble_mass_mixed_weighted(mixed, dof_map, &rcp, axisymmetric);
            let mff = m_const.submatrix(&free, &free);

            let times: Vec<f64> = (0..=*n_out).map(|j| t_end * j as f64 / *n_out as f64).collect();
            let sub = 8usize;
            let dt = times[1] / sub as f64;
            let coords = dof_map.dof_coordinates(mixed);
            let mut y0 = eval_at(t0_expr, &coords, dim).map_err(|e| format!("initial temperature: {e}"))?;
            for (&gd, &v) in fixed.iter().zip(vals) {
                y0[gd] = v;
            }
            let mut out = vec![vec![0.0; n]; times.len()];
            out[0].copy_from_slice(&y0);
            let def = if has_k_curve || has_cp_curve { Definiteness::General } else { Definiteness::PositiveDefinite };
            let rad_on = spec.has_radiation();
            type MixedNlStepResult = (Option<Vec<f64>>, usize, f64, String);
            let run_mixed_nl_step = |dt_s: f64,
                                     alpha_0: f64,
                                     u_hist: &[f64],
                                     d_hist: &[f64],
                                     u_guess: &[f64]|
             -> Result<MixedNlStepResult, String> {
                let mut t_hist_full = vec![0.0; n];
                for (k_i, &gd) in fixed.iter().enumerate() {
                    t_hist_full[gd] = d_hist[k_i];
                }
                for (r, &gd) in free.iter().enumerate() {
                    t_hist_full[gd] = u_hist[r];
                }
                let mut step_res = |u: &[f64], fx: &mut [f64]| {
                    eval_mixed_stat_res(u, fx);
                    if fx.first().is_some_and(|v| !v.is_finite()) {
                        return;
                    }
                    if !has_cp_curve {
                        let du: Vec<f64> =
                            u.iter().zip(u_hist).map(|(&ui, &uhi)| (alpha_0 * ui - uhi) / dt_s).collect();
                        let m_du = mff.matvec(&du);
                        for r in 0..n_free {
                            fx[r] += m_du[r];
                        }
                    } else {
                        let mut t_full = vec![0.0; n];
                        for (&gd, &v) in fixed.iter().zip(vals) {
                            t_full[gd] = v;
                        }
                        for (r, &gd) in free.iter().enumerate() {
                            t_full[gd] = u[r];
                        }
                        let mut vals_s = Vec::new();
                        let mut dxi = Vec::new();
                        let mut sn = Vec::new();
                        let mut sdn = Vec::new();
                        for c in 0..mixed.n_cells() {
                            let ct = mixed.cell_type(c);
                            let iso = IsoparametricCell::from_mesh(mixed, c);
                            let qdeg = if iso.curved { (2 * order + 4).max(8) } else { (2 * order).max(2) };
                            let rule = quad_rule_mixed(ct, qdeg);
                            let cdofs = dof_map.cell_dofs(c);
                            let dom = mixed.cell_labels[c];
                            let rho_c = rho[c];
                            for (xi, &wq_ref) in rule.pts.iter().zip(&rule.w) {
                                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                                lagrange_shape_into(ct, space, xi, &mut vals_s, &mut dxi);
                                let mut tq = 0.0;
                                let mut thq = 0.0;
                                for (a, &gd) in cdofs.iter().enumerate() {
                                    tq += t_full[gd] * vals_s[a];
                                    thq += t_hist_full[gd] * vals_s[a];
                                }
                                let cp_q = spec.cp_curves.get(&dom).map_or(cp_const[c], |cv| cv.eval(tq));
                                let wq = wq_ref
                                    * jac.det.abs()
                                    * axi_weight(jac.x, axisymmetric)
                                    * rho_c
                                    * cp_q
                                    * (alpha_0 * tq - thq)
                                    / dt_s;
                                for (a, &gd) in cdofs.iter().enumerate() {
                                    let ra = inv_free[gd];
                                    if ra != usize::MAX {
                                        fx[ra] += wq * vals_s[a];
                                    }
                                }
                            }
                        }
                    }
                };
                let mut step_jac = |u: &[f64]| -> Csr {
                    let mut values = vec![0.0; indptr[n_free]];
                    eval_mixed_stat_jac(u, &mut values);
                    if !has_cp_curve {
                        let sm = alpha_0 / dt_s;
                        for r in 0..mff.nrows() {
                            let (cols, vs) = mff.row(r);
                            let range = indptr[r]..indptr[r + 1];
                            for (&col, &v) in cols.iter().zip(vs) {
                                if v != 0.0 {
                                    if let Ok(pos) = indices[range.clone()].binary_search(&col) {
                                        values[range.start + pos] += sm * v;
                                    }
                                }
                            }
                        }
                    } else {
                        let mut t_full = vec![0.0; n];
                        for (&gd, &v) in fixed.iter().zip(vals) {
                            t_full[gd] = v;
                        }
                        for (r, &gd) in free.iter().enumerate() {
                            t_full[gd] = u[r];
                        }
                        let mut vals_s = Vec::new();
                        let mut dxi = Vec::new();
                        let mut sn = Vec::new();
                        let mut sdn = Vec::new();
                        for c in 0..mixed.n_cells() {
                            let ct = mixed.cell_type(c);
                            let iso = IsoparametricCell::from_mesh(mixed, c);
                            let qdeg = if iso.curved { (2 * order + 4).max(8) } else { (2 * order).max(2) };
                            let rule = quad_rule_mixed(ct, qdeg);
                            let cdofs = dof_map.cell_dofs(c);
                            let dom = mixed.cell_labels[c];
                            let rho_c = rho[c];
                            for (xi, &wq_ref) in rule.pts.iter().zip(&rule.w) {
                                let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                                lagrange_shape_into(ct, space, xi, &mut vals_s, &mut dxi);
                                let mut tq = 0.0;
                                let mut thq = 0.0;
                                for (a, &gd) in cdofs.iter().enumerate() {
                                    tq += t_full[gd] * vals_s[a];
                                    thq += t_hist_full[gd] * vals_s[a];
                                }
                                let (cp_q, dcp_q) = spec
                                    .cp_curves
                                    .get(&dom)
                                    .map_or((cp_const[c], 0.0), |cv| (cv.eval(tq), cv.eval_deriv(tq)));
                                let wq = wq_ref
                                    * jac.det.abs()
                                    * axi_weight(jac.x, axisymmetric)
                                    * (rho_c / dt_s)
                                    * (alpha_0 * cp_q + dcp_q * (alpha_0 * tq - thq));
                                for (a, &ga) in cdofs.iter().enumerate() {
                                    let ra = inv_free[ga];
                                    if ra == usize::MAX {
                                        continue;
                                    }
                                    for (b, &gb) in cdofs.iter().enumerate() {
                                        let rb = inv_free[gb];
                                        if rb != usize::MAX {
                                            add_to_csr_template(
                                                &indptr,
                                                &indices,
                                                &mut values,
                                                ra,
                                                rb,
                                                wq * vals_s[a] * vals_s[b],
                                            );
                                        }
                                    }
                                }
                            }
                        }
                    }
                    Csr::try_new(n_free, n_free, indptr.clone(), indices.clone(), values)
                        .expect("fixed-pattern mixed transient Jacobian CSR")
                };
                let ref_norm = u_guess.iter().map(|x| x * x).sum::<f64>().sqrt().max(1.0);
                let diag_ku_scale: f64 =
                    k_lin_ff.diagonal().iter().zip(u_guess).map(|(d, u)| (d * u).powi(2)).sum::<f64>().sqrt();
                let res_scale = (ref_norm / dt_s.max(1e-12)).max(diag_ku_scale);
                let n_opts = NewtonOptions {
                    rtol: 1e-11,
                    atol: 1e-12 * res_scale,
                    stol: 1e-14,
                    max_it: 30,
                    line_search: LineSearch::Backtracking { c: 1e-4, alpha_min: 1e-8 },
                    definiteness: def,
                    jacobian_lag: 1,
                };
                match newton(&mut step_res, &mut step_jac, u_guess, &n_opts) {
                    Ok(nl) if nl.reason.is_converged() => {
                        let valid = nl.x.iter().all(|&v| v.is_finite() && (!rad_on || v > 0.0));
                        let last_norm = nl.residual_norms.last().copied().unwrap_or(0.0);
                        let f0 = nl.residual_norms.first().copied().unwrap_or(1.0).max(res_scale);
                        if valid {
                            Ok((Some(nl.x), nl.iterations, last_norm / f0, String::new()))
                        } else {
                            Ok((None, nl.iterations, 0.0, format!("{:?}", nl.reason)))
                        }
                    }
                    Ok(nl) => Ok((None, nl.iterations, 0.0, format!("{:?}", nl.reason))),
                    Err(e) => Err(e.to_string()),
                }
            };

            if spec.time_stepper == "adaptive" {
                let mut dirichlet_at = |_t: f64| -> Result<Vec<f64>, String> { Ok(vals.to_vec()) };
                let mut step_solver = |_t_time: f64,
                                       dt_s: f64,
                                       alpha_0: f64,
                                       u_hist: &[f64],
                                       _d_next: &[f64],
                                       d_hist: &[f64],
                                       u_guess: &[f64]|
                 -> Result<(Option<Vec<f64>>, usize, f64), String> {
                    match run_mixed_nl_step(dt_s, alpha_0, u_hist, d_hist, u_guess) {
                        Ok((u_opt, its, rel, _)) => Ok((u_opt, its, rel)),
                        Err(_) => Ok((None, 0, 0.0)),
                    }
                };
                let rtol = if spec.tol > 0.0 && spec.tol < 1e-4 { spec.tol.max(1e-6) } else { 1e-4 };
                let (adapt_out, total_iters, acc_steps, rej_steps, max_rel) = solve_nonlinear_heat_adaptive_bdf(
                    &times,
                    n,
                    &free,
                    fixed,
                    &y0,
                    vals,
                    rad_on,
                    rtol,
                    (rtol * 1e-2).min(1e-6),
                    &mut dirichlet_at,
                    &mut step_solver,
                )?;
                diag.solver_kind = "snes_newton_bdf2_adaptive".into();
                diag.iterations = Some(total_iters);
                diag.converged = true;
                diag.max_algebraic_residual = max_rel;
                log.push(format!(
                    "adaptive nonlinear mixed BDF(1-2), {} steps ({} rejected, {} total Newton iterations)",
                    acc_steps, rej_steps, total_iters
                ));
                (times, adapt_out)
            } else {
                let mut u_prev: Vec<f64> = free.iter().map(|&gd| y0[gd]).collect();
                let mut u_cur = u_prev.clone();
                let mut total_iters = 0usize;
                let mut max_res = 0.0_f64;
                for step in 1..=sub * n_out {
                    femcore::progress::check()?;
                    let alpha_0 = if step == 1 { 1.0 } else { 1.5 };
                    let u_hist: Vec<f64> = if step == 1 {
                        u_cur.clone()
                    } else {
                        (0..n_free).map(|r| 2.0 * u_cur[r] - 0.5 * u_prev[r]).collect()
                    };
                    let d_hist: Vec<f64> =
                        if step == 1 { vals.to_vec() } else { vals.iter().map(|&v| 1.5 * v).collect() };
                    let (u_opt, its, rel, reason) = run_mixed_nl_step(dt, alpha_0, &u_hist, &d_hist, &u_cur)
                        .map_err(|e| format!("nonlinear mixed transient Newton step {step} failed: {e}"))?;
                    let Some(x_new) = u_opt else {
                        return Err(format!(
                            "nonlinear mixed transient Newton step {step} failed to converge ({reason})"
                        ));
                    };
                    total_iters += its;
                    max_res = max_res.max(rel);
                    u_prev = std::mem::replace(&mut u_cur, x_new);
                    if step % sub == 0 {
                        let idx = step / sub;
                        for (&gd, &v) in fixed.iter().zip(vals) {
                            out[idx][gd] = v;
                        }
                        for (r, &gd) in free.iter().enumerate() {
                            out[idx][gd] = u_cur[r];
                        }
                    }
                }
                diag.solver_kind = "snes_newton_bdf2".into();
                diag.iterations = Some(total_iters);
                diag.converged = true;
                diag.max_algebraic_residual = max_res;
                log.push(format!(
                    "nonlinear mixed BDF2, {} steps ({} total Newton iterations)",
                    sub * n_out,
                    total_iters
                ));
                (times, out)
            }
        }
        Study::Electrostatic
        | Study::AxisymmetricElectrostatic
        | Study::Conduction
        | Study::AxisymmetricConduction
        | Study::Magnetostatic { .. }
        | Study::HeatHarmonic { .. }
        | Study::AxisymmetricHeatHarmonic { .. }
        | Study::Magnetodynamic { .. }
        | Study::AxisymmetricMagnetodynamic { .. } => {
            return Err("heat transfer supports the stationary and transient studies".into());
        }
    };
    let (diagnostics, error_budget) = diag.finish();
    let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut solutions = Vec::with_capacity(temps_mixed.len());
    for (j, row) in temps_mixed.iter().enumerate() {
        let k_eval_opt: Option<Vec<M3>> = if has_k_curve {
            Some(
                (0..mixed.n_cells())
                    .map(|c| {
                        let dom = mixed.cell_labels[c];
                        if let Some((curve, euler)) = spec.k_curves.get(&dom) {
                            let cdofs = dof_map.cell_dofs(c);
                            let tc = cdofs.iter().map(|&d| row[d]).sum::<f64>() / (cdofs.len().max(1) as f64);
                            femcore::section::plane_tensor(&curve.eval_matrix_global(tc, *euler), dim)
                        } else {
                            ktensor[c]
                        }
                    })
                    .collect(),
            )
        } else {
            None
        };
        let k_for_q = k_eval_opt.as_deref().unwrap_or(ktensor);
        let (fields, cell_fields) = heat_fields_mixed(mixed, dof_map, row, k_for_q, order, spec.compute_cell_fields);
        let (a, b) = minmax(row);
        lo = lo.min(a);
        hi = hi.max(b);
        let (label, value) = match times.get(j) {
            Some(&t) => (format_time_label(t), Some(t)),
            None => ("stationary".to_string(), None),
        };
        solutions.push(Solution { label, fields, cell_fields, value, ..Default::default() });
    }
    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order: order as u8,
        dim: dim as u8,
        solutions,
        scalars: vec![("T min (K)".into(), Scalar::Num(lo)), ("T max (K)".into(), Scalar::Num(hi))],
        mode_scalars: Vec::new(),
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: n,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}
