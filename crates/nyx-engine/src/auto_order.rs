// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unconditional discretization error estimation and automatic `hp` order/refinement control
//! (`order = "auto"`, Phase 7 of `docs/architecture/PLAN_HIGH_ORDER_3D.md`).
//!
//! Neither unconditional estimate method name contains `"indicator"` or `"residual"` so
//! single-solve runs without an explicit convergence check or Prager–Synge bound remain in
//! `ValidationTier::Exploratory` (`validated.rs`).

use crate::meshing::{FemcoreMesher, MeshedModel};
use crate::project::Project;
use crate::solve::{build_solve_ctx_with_project, solve_spec_fixed_opts};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::progress::Progress;
use nyx_physics::{
    CapacitanceMatrixData, DrivenPortData, Error, HpModalData, Mesh, NumericalErrorBudget, ProblemSpec, Registry,
    Scalar, SolveResult, SpatialErrorEstimate,
};
use std::collections::BTreeMap;
use std::sync::Arc;

/// Default relative error target when `order = "auto"` is requested without `target_error` or `mesh.target_tol`.
const DEFAULT_AUTO_TARGET_ERROR: f64 = 1e-3;

/// Maximum number of `order >= 3` `hp` solves inside `solve_auto_order` (total solves including `p = 2` is at most 5).
const MAX_AUTO_HP_SOLVES: usize = 4;

/// Refinement factor applied once on non-swept singular 3D meshes.
const SINGULAR_H_REFINE_FACTOR: f64 = 0.65;

/// PML-dominated mode filter threshold matching `bench3d` and validation suites.
const PML_LAYER_FRACTION_CUTOFF: f64 = 0.25;

/// Computed tail energy metrics from an `HpModalData` payload and reconstructed `HpDofMap`.
struct HpTailStats {
    eta_field: f64,
    top10_energy_share: f64,
}

/// Computes the Euclidean bounding-box diagonal of `model`'s mesh vertices (falling back to evaluated CAD bounds).
pub(crate) fn model_bbox_diag_m(model: &MeshedModel) -> f64 {
    let diag = match model.mesh().as_ref() {
        Mesh::D2(cm) if !cm.points.is_empty() => {
            let mut lo = [f64::INFINITY; 2];
            let mut hi = [f64::NEG_INFINITY; 2];
            for p in &cm.points {
                for a in 0..2 {
                    lo[a] = lo[a].min(p[a]);
                    hi[a] = hi[a].max(p[a]);
                }
            }
            (hi[0] - lo[0]).hypot(hi[1] - lo[1])
        }
        Mesh::D3(cm) if !cm.points.is_empty() => {
            let mut lo = [f64::INFINITY; 3];
            let mut hi = [f64::NEG_INFINITY; 3];
            for p in &cm.points {
                for a in 0..3 {
                    lo[a] = lo[a].min(p[a]);
                    hi[a] = hi[a].max(p[a]);
                }
            }
            let (dx, dy, dz) = (hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
            (dx * dx + dy * dy + dz * dz).sqrt()
        }
        _ => model.evaluated().bounds().diagonal(),
    };
    if diag.is_finite() && diag > 0.0 {
        diag
    } else {
        0.0
    }
}

/// Replaces `result.error_budget.spatial_discretization` while preserving `algebraic_rel`, `temporal_rel`,
/// and `model_truncation_rel`, and updating combined uncertainty / ratio fields consistently.
fn set_spatial_estimate(result: &mut SolveResult, sp: SpatialErrorEstimate) {
    let alg_rel = result
        .error_budget
        .as_ref()
        .map(|b| b.algebraic_rel)
        .or_else(|| result.diagnostics.as_ref().map(|d| d.max_algebraic_residual))
        .unwrap_or(0.0);
    let alg_rel = if alg_rel.is_finite() { alg_rel.max(0.0) } else { 0.0 };
    let rel = if sp.rel_bound.is_finite() && sp.rel_bound >= 0.0 { sp.rel_bound } else { 0.05 };
    let budget = result
        .error_budget
        .get_or_insert_with(|| NumericalErrorBudget { algebraic_rel: alg_rel, ..Default::default() });
    budget.algebraic_rel = alg_rel;
    budget.spatial_discretization = Some(sp);
    budget.combined_num_uncertainty_rel = Some(alg_rel.hypot(rel));
    budget.alg_below_disc_ratio = (rel > 0.0).then_some(alg_rel / rel);
}

fn is_modal_result(result: &SolveResult) -> bool {
    result.solutions.iter().any(|s| s.eigenvalue.is_some())
        || matches!(result.study.as_str(), "eigenfrequency" | "cavity" | "bloch")
}

/// Computes `eta_field = max_sol (||u_top|| / ||u||)` and `top10_energy_share` from `HpModalData`.
fn compute_hp_tail_stats(result: &SolveResult, mixed: &MixedDiscretisation) -> Option<HpTailStats> {
    let hp = HpModalData::of(result)?;
    if hp.n_comp == 0 || hp.solutions.is_empty() || mixed.n_cells() == 0 {
        return None;
    }
    let dm = hp.reconstruct_dof_map(mixed);
    if dm.n_dofs == 0 {
        return None;
    }
    let expected = hp.n_comp.checked_mul(dm.n_dofs)?;
    let dof_ord = dm.dof_orders(mixed);
    let global_max_p = dof_ord.iter().copied().max().unwrap_or(hp.order);
    let nc = mixed.n_cells();
    let n_comp = hp.n_comp;
    let top_k = (nc / 10).max(1);

    let mut max_eta = 0.0_f64;
    let mut max_top10 = 0.0_f64;
    let mut any_valid = false;
    let mut cell_top_energy = vec![0.0_f64; nc];
    let mut dof_e = vec![0.0_f64; dm.n_dofs];

    for (sol_idx, sol) in hp.solutions.iter().enumerate() {
        if sol.re.len() != expected {
            continue;
        }
        // Skip PML-dominated modes when computing tail stats on open cavities.
        if let Some(lf) = scalar_num(result, &format!("layer fraction {}", sol_idx + 1)) {
            if lf >= PML_LAYER_FRACTION_CUTOFF {
                continue;
            }
        }
        let has_im = sol.im.len() == expected;
        let mut total_e = 0.0_f64;
        let mut top_e = 0.0_f64;
        for (d, slot) in dof_e.iter_mut().enumerate() {
            let base = d * n_comp;
            let mut ed = 0.0_f64;
            for c_idx in 0..n_comp {
                let re = sol.re[base + c_idx];
                let im = if has_im { sol.im[base + c_idx] } else { 0.0 };
                if re.is_finite() && im.is_finite() {
                    ed += re * re + im * im;
                }
            }
            *slot = ed;
            total_e += ed;
            if dof_ord[d] == global_max_p {
                top_e += ed;
            }
        }
        if total_e <= 0.0 || !total_e.is_finite() {
            continue;
        }
        any_valid = true;
        let eta = (top_e / total_e).max(0.0).sqrt();
        if eta > max_eta {
            max_eta = eta;
        }

        let mut sum_cell_top = 0.0_f64;
        for (c, ct_slot) in cell_top_energy.iter_mut().enumerate() {
            let cell_max_p = dm.spec.cell_orders[c];
            let mut ce = 0.0_f64;
            for &gd in dm.cell_dofs(c) {
                if dof_ord[gd] == cell_max_p {
                    ce += dof_e[gd];
                }
            }
            *ct_slot = ce;
            sum_cell_top += ce;
        }
        if sum_cell_top > 0.0 && sum_cell_top.is_finite() {
            cell_top_energy.sort_by(|a, b| b.total_cmp(a));
            let head: f64 = cell_top_energy.iter().take(top_k).sum();
            let share = (head / sum_cell_top).clamp(0.0, 1.0);
            if share > max_top10 {
                max_top10 = share;
            }
        }
    }

    any_valid.then_some(HpTailStats { eta_field: max_eta, top10_energy_share: max_top10 })
}

/// Computes deterministic mean cell bounding-box diagonal (striding above 50k cells for O(1) cost).
fn mean_cell_diam(mesh: &Mesh) -> Option<f64> {
    let nc = mesh.n_cells();
    if nc == 0 {
        return None;
    }
    let step = (nc / 50_000).max(1);
    let mut sum = 0.0_f64;
    let mut count = 0usize;
    match mesh {
        Mesh::D2(cm) => {
            for c in (0..nc).step_by(step) {
                let mut lo = [f64::INFINITY; 2];
                let mut hi = [f64::NEG_INFINITY; 2];
                for &v in cm.cell(c) {
                    let p = cm.points[v as usize];
                    lo[0] = lo[0].min(p[0]);
                    hi[0] = hi[0].max(p[0]);
                    lo[1] = lo[1].min(p[1]);
                    hi[1] = hi[1].max(p[1]);
                }
                sum += (hi[0] - lo[0]).hypot(hi[1] - lo[1]);
                count += 1;
            }
        }
        Mesh::D3(cm) => {
            for c in (0..nc).step_by(step) {
                let mut lo = [f64::INFINITY; 3];
                let mut hi = [f64::NEG_INFINITY; 3];
                for &v in cm.cell(c) {
                    let p = cm.points[v as usize];
                    lo[0] = lo[0].min(p[0]);
                    hi[0] = hi[0].max(p[0]);
                    lo[1] = lo[1].min(p[1]);
                    hi[1] = hi[1].max(p[1]);
                    lo[2] = lo[2].min(p[2]);
                    hi[2] = hi[2].max(p[2]);
                }
                let (dx, dy, dz) = (hi[0] - lo[0], hi[1] - lo[1], hi[2] - lo[2]);
                sum += (dx * dx + dy * dy + dz * dz).sqrt();
                count += 1;
            }
        }
    }
    (count > 0).then_some(sum / count as f64)
}

/// Attaches a deterministic non-certifying spatial discretization error estimate when none is present.
///
/// Method names deliberately avoid `"indicator"` and `"residual"` so unchecked runs remain
/// `ValidationTier::Exploratory`.
pub(crate) fn attach_estimated_error(result: &mut SolveResult, mesh: &Mesh, bbox_diag_m: f64) {
    if result.error_budget.as_ref().and_then(|b| b.spatial_discretization.as_ref()).is_some() {
        return;
    }

    if HpModalData::of(result).is_some() && mesh.dim() == 3 && mesh.n_cells() > 0 {
        if let Ok(mixed) = mesh.discretise_mixed() {
            if let Some(stats) = compute_hp_tail_stats(result, &mixed) {
                let raw = if is_modal_result(result) { stats.eta_field * stats.eta_field } else { stats.eta_field };
                let rel_bound = raw.clamp(1e-15, 1.0);
                let obs_p = HpModalData::of(result).map(|h| h.order).unwrap_or(result.order).max(1) as f64;
                set_spatial_estimate(
                    result,
                    SpatialErrorEstimate {
                        method: "hp_modal_tail_estimate".into(),
                        rel_bound,
                        is_epistemic_bound: false,
                        observed_order: Some(obs_p),
                        ..Default::default()
                    },
                );
                return;
            }
        }
    }

    let p = result.order.max(1) as i32;
    let rel_bound = if mesh.n_cells() == 0 || !(bbox_diag_m.is_finite() && bbox_diag_m > 0.0) {
        0.05
    } else if let Some(h_mean) = mean_cell_diam(mesh) {
        let ratio = (h_mean / bbox_diag_m).clamp(1e-4, 1.0);
        let est = ratio.powi(p) * 0.25;
        if est.is_finite() {
            est.clamp(1e-12, 1.0)
        } else {
            0.05
        }
    } else {
        0.05
    };
    set_spatial_estimate(
        result,
        SpatialErrorEstimate {
            method: "apriori_mesh_order_estimate".into(),
            rel_bound,
            is_epistemic_bound: false,
            observed_order: Some(p as f64),
            ..Default::default()
        },
    );
}

fn scalar_num(res: &SolveResult, exact_name: &str) -> Option<f64> {
    res.scalars.iter().find(|(n, _)| n == exact_name).and_then(|(_, v)| match v {
        Scalar::Num(x) if x.is_finite() => Some(*x),
        _ => None,
    })
}

fn is_hp_capable_3d(spec: &ProblemSpec, dim: usize) -> bool {
    if dim != 3 {
        return false;
    }
    matches!(
        (spec.physics.as_str(), spec.study.kind.as_str()),
        ("sms", "eigenfrequency" | "static")
            | ("dfs", "electrostatic" | "heat_stationary" | "conduction")
            | ("ems", "cavity" | "bloch" | "driven")
    )
}

#[derive(Clone, Copy, Debug)]
struct ModalPoint {
    f_re: f64,
    q: Option<f64>,
}

fn extract_physical_modes(res: &SolveResult) -> Vec<ModalPoint> {
    let mut raw = Vec::new();
    let mut f_scale = 0.0_f64;
    for (j, sol) in res.solutions.iter().enumerate() {
        if let Some(lf) = scalar_num(res, &format!("layer fraction {}", j + 1)) {
            if lf >= PML_LAYER_FRACTION_CUTOFF {
                continue;
            }
        }
        let Some(f_re) = sol.value.or_else(|| sol.eigenvalue.map(|ev| ev[0])) else {
            continue;
        };
        if !f_re.is_finite() || f_re.abs() <= 1e-12 {
            continue;
        }
        f_scale = f_scale.max(f_re.abs());
        let f_im = sol.eigenvalue.map(|ev| ev[1]).unwrap_or(0.0);
        // Ignore rounding-noise imaginary parts on lossless resonators so Q noise never skews matching.
        let q = if f_im.is_finite() && f_im.abs() > 1e-7 * f_re.abs() {
            scalar_num(res, &format!("Q{}", j + 1))
                .filter(|q| q.is_finite() && *q > 0.0 && *q < 1e7)
                .or_else(|| Some(f_re.abs() / (2.0 * f_im.abs())))
        } else {
            None
        };
        raw.push(ModalPoint { f_re, q });
    }
    // Exclude rigid-body / near-zero numerical nullspace modes (e.g. ~200 Hz next to GHz modes).
    let zero_floor = 1e-4 * f_scale;
    raw.into_iter().filter(|m| m.f_re.abs() > zero_floor).collect()
}

fn mode_distance(a: ModalPoint, b: ModalPoint) -> (f64, f64, f64) {
    let d_f = (a.f_re - b.f_re).abs() / a.f_re.abs().max(b.f_re.abs()).max(1e-30);
    let d_q = match (a.q, b.q) {
        (Some(qa), Some(qb)) => (qa - qb).abs() / qa.max(qb).max(1e-30),
        _ => 0.0,
    };
    let match_d = d_f.hypot(0.1 * d_q);
    (match_d, d_f, d_f.max(d_q))
}

fn compare_modal_results(a: &SolveResult, b: &SolveResult) -> Option<f64> {
    let ma = extract_physical_modes(a);
    let mb = extract_physical_modes(b);
    if ma.is_empty() || mb.is_empty() {
        return None;
    }

    // 1. Mutual-nearest matching across (f_re, Q).
    let best_b_for_a: Vec<(usize, f64)> = ma
        .iter()
        .map(|&pa| {
            let mut best = (0usize, f64::INFINITY);
            for (j, &pb) in mb.iter().enumerate() {
                let (d, _, _) = mode_distance(pa, pb);
                if d < best.1 {
                    best = (j, d);
                }
            }
            best
        })
        .collect();
    let best_a_for_b: Vec<(usize, f64)> = mb
        .iter()
        .map(|&pb| {
            let mut best = (0usize, f64::INFINITY);
            for (i, &pa) in ma.iter().enumerate() {
                let (d, _, _) = mode_distance(pa, pb);
                if d < best.1 {
                    best = (i, d);
                }
            }
            best
        })
        .collect();

    let mut used_a = vec![false; ma.len()];
    let mut used_b = vec![false; mb.len()];
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    for (i, &(j, _)) in best_b_for_a.iter().enumerate() {
        if best_a_for_b[j].0 == i && !used_a[i] && !used_b[j] {
            let (_, d_f, _) = mode_distance(ma[i], mb[j]);
            if d_f <= 0.25 {
                used_a[i] = true;
                used_b[j] = true;
                pairs.push((i, j));
            }
        }
    }

    // 2. Complete degenerate clusters (e.g. spherical cavity triplets) via sorted greedy bipartite matching.
    let mut cands: Vec<(f64, usize, usize)> = Vec::new();
    for (i, &pa) in ma.iter().enumerate() {
        if used_a[i] {
            continue;
        }
        for (j, &pb) in mb.iter().enumerate() {
            if used_b[j] {
                continue;
            }
            let (d, d_f, _) = mode_distance(pa, pb);
            if d_f <= 0.25 {
                cands.push((d, i, j));
            }
        }
    }
    cands.sort_by(|x, y| x.0.total_cmp(&y.0).then(x.1.cmp(&y.1)).then(x.2.cmp(&y.2)));
    for (_, i, j) in cands {
        if !used_a[i] && !used_b[j] {
            used_a[i] = true;
            used_b[j] = true;
            pairs.push((i, j));
        }
    }

    if pairs.is_empty() {
        return None;
    }
    let worst = pairs.into_iter().map(|(i, j)| mode_distance(ma[i], mb[j]).2).fold(0.0_f64, f64::max);
    worst.is_finite().then_some(worst)
}

fn is_meta_scalar(name: &str) -> bool {
    name == "field frame"
        || name == "tls metadata"
        || name == "maxwell_raw_asymmetry_rel"
        || name.starts_with("coupled_")
        || name.starts_with("layer fraction")
        || name.starts_with("QNM residual")
        || name.starts_with("toar_")
        || name == "converged"
        || name == "hdm_solves"
        || name == "rom_dim"
        || name == "max_residual"
        || name == "V min (V)"
        || name == "T min (K)"
}

fn compare_results(a: &SolveResult, b: &SolveResult) -> f64 {
    if is_modal_result(a) && is_modal_result(b) {
        if let Some(d) = compare_modal_results(a, b) {
            return d;
        }
    }

    let mut worst = 0.0_f64;
    let mut compared = false;

    // Capacitance matrix (electrostatic).
    if let (Some(ca), Some(cb)) = (CapacitanceMatrixData::of(a), CapacitanceMatrixData::of(b)) {
        for (ra, rb) in ca.maxwell_matrix_f.iter().zip(&cb.maxwell_matrix_f) {
            for (&va, &vb) in ra.iter().zip(rb) {
                let denom = va.abs().max(vb.abs());
                if denom > 0.0 && va.is_finite() && vb.is_finite() {
                    worst = worst.max((va - vb).abs() / denom);
                    compared = true;
                }
            }
        }
    }

    // Driven S-parameters (`n_freqs x P x P` complex `[re, im]`).
    if let (Some(da), Some(db)) = (DrivenPortData::of(a), DrivenPortData::of(b)) {
        let mut s_worst = 0.0_f64;
        for (&fa, sa) in da.freqs_hz.iter().zip(&da.s_matrix) {
            if let Some((j, _)) = db
                .freqs_hz
                .iter()
                .enumerate()
                .find(|(_, &fb)| (fa - fb).abs() <= 1e-9 * fa.abs().max(fb.abs()).max(1.0))
            {
                let sb = &db.s_matrix[j];
                for (ra, rb) in sa.iter().zip(sb) {
                    for (ea, eb) in ra.iter().zip(rb) {
                        let dr = ea[0] - eb[0];
                        let di = ea[1] - eb[1];
                        let mag_b = eb[0].hypot(eb[1]);
                        let diff = dr.hypot(di) / mag_b.max(1e-3);
                        if diff.is_finite() {
                            s_worst = s_worst.max(diff);
                            compared = true;
                        }
                    }
                }
            }
        }
        worst = worst.max(s_worst);
    }

    if !compared {
        // Global numeric physical scalars (static mechanics, heat, conduction).
        let scale = a
            .scalars
            .iter()
            .filter(|(n, _)| !is_meta_scalar(n))
            .filter_map(|(_, v)| match v {
                Scalar::Num(x) if x.is_finite() => Some(x.abs()),
                _ => None,
            })
            .fold(0.0_f64, f64::max);
        let floor = 1e-12 * scale;
        for (na, va) in &a.scalars {
            if is_meta_scalar(na) {
                continue;
            }
            let Scalar::Num(xa) = va else { continue };
            if !xa.is_finite() {
                continue;
            }
            if let Some(xb) = scalar_num(b, na) {
                let denom = xa.abs().max(xb.abs());
                if denom > floor && denom > 0.0 {
                    worst = worst.max((xa - xb).abs() / denom);
                    compared = true;
                }
            }
        }
    }

    if !compared {
        // Solution values fallback.
        for (sa, sb) in a.solutions.iter().zip(&b.solutions) {
            if let (Some(va), Some(vb)) = (sa.value, sb.value) {
                let denom = va.abs().max(vb.abs());
                if denom > 0.0 && va.is_finite() && vb.is_finite() {
                    worst = worst.max((va - vb).abs() / denom);
                    compared = true;
                }
            }
        }
    }

    if compared {
        worst
    } else {
        1.0
    }
}

/// Computes maximum material contrast ratio (`max_eps/min_eps` or `max_E/min_E`) across active regions.
fn material_contrast(
    registry: &Registry,
    project: &Project,
    model: &MeshedModel,
    spec: &ProblemSpec,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
) -> f64 {
    let Some(p) = registry.get(&spec.physics) else {
        return 1.0;
    };
    let empty_models = BTreeMap::new();
    let Ok(ctx) =
        build_solve_ctx_with_project(registry, model, p, spec, library, progress, &[], &empty_models, Some(project))
    else {
        return 1.0;
    };
    let props = p.properties();
    let Ok(mats) = nyx_physics::decode::materials_by_label(spec, &ctx, &props) else {
        return 1.0;
    };

    let active_labels: std::collections::BTreeSet<i32> = match model.mesh().as_ref() {
        Mesh::D2(cm) => cm.label.iter().copied().collect(),
        Mesh::D3(cm) => cm.label.iter().copied().collect(),
    };
    let mut eps_lo = f64::INFINITY;
    let mut eps_hi = 0.0_f64;
    let mut e_lo = f64::INFINITY;
    let mut e_hi = 0.0_f64;

    for d in active_labels {
        let eps = mats
            .aniso
            .get(&d)
            .and_then(|a| a.permittivity.as_ref())
            .map(|t| {
                let m = femcore::material::tensor_global(t, mats.aniso[&d].euler_deg);
                m[0][0].abs().max(m[1][1].abs()).max(m[2][2].abs())
            })
            .or_else(|| mats.get(d, "eps_r").map(f64::abs));
        if let Some(ev) = eps.filter(|x| x.is_finite() && *x > 0.0) {
            eps_lo = eps_lo.min(ev);
            eps_hi = eps_hi.max(ev);
        }

        let emod = mats
            .aniso
            .get(&d)
            .and_then(|a| a.stiffness.as_ref())
            .map(|c| {
                let m = femcore::material::stiffness_global(c, mats.aniso[&d].euler_deg);
                m[0][0].abs().max(m[1][1].abs()).max(m[2][2].abs())
            })
            .or_else(|| mats.get(d, "E").map(f64::abs));
        if let Some(ev) = emod.filter(|x| x.is_finite() && *x > 0.0) {
            e_lo = e_lo.min(ev);
            e_hi = e_hi.max(ev);
        }
    }

    let eps_ratio = if eps_hi > 0.0 && eps_lo.is_finite() && eps_lo > 0.0 { eps_hi / eps_lo } else { 1.0 };
    let e_ratio = if e_hi > 0.0 && e_lo.is_finite() && e_lo > 0.0 { e_hi / e_lo } else { 1.0 };
    eps_ratio.max(e_ratio)
}

fn tail_top10(res: &SolveResult, model: &MeshedModel) -> f64 {
    if HpModalData::of(res).is_some() && model.mesh().dim() == 3 && model.mesh().n_cells() > 0 {
        if let Ok(mixed) = model.try_mixed_mesh() {
            if let Some(stats) = compute_hp_tail_stats(res, &mixed) {
                return stats.top10_energy_share;
            }
        }
    }
    0.0
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct MeshCacheKey {
    edge_grading: bool,
    h_scale_bits: u64,
    geom_order: Option<u8>,
}

/// Runs automatic polynomial order and singularity-aware mesh refinement for `spec.auto_order == true`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn solve_auto_order(
    registry: &Registry,
    project: &Project,
    base_model: &Arc<MeshedModel>,
    spec: &ProblemSpec,
    library: &Arc<femcore::material::Library>,
    progress: &Arc<Progress>,
    done: &[(String, SolveResult)],
    chain_models: &BTreeMap<String, Arc<MeshedModel>>,
    compute_cell_fields: bool,
) -> Result<(Arc<MeshedModel>, SolveResult), Error> {
    let base_settings = project.mesh_for(&spec.physics);
    let dim = base_model.mesh().dim();

    let run_fixed = |local_proj: &Project, model: &MeshedModel, order: u8| -> Result<SolveResult, Error> {
        let mut s = spec.clone();
        s.order = order;
        s.auto_order = false;
        solve_spec_fixed_opts(
            registry,
            local_proj,
            model,
            &s,
            library,
            progress,
            done,
            chain_models,
            compute_cell_fields,
        )
    };

    if !is_hp_capable_3d(spec, dim) {
        let fallback_order = if matches!(spec.study.kind.as_str(), "fdtd" | "dgtd") { 1 } else { 2 };
        let mut res = run_fixed(project, base_model, fallback_order)?;
        res.log.push(format!(
            "auto_order: fallback to order {fallback_order} ({}::{} on {dim}D mesh does not use 3D hp)",
            spec.physics, spec.study.kind
        ));
        return Ok((base_model.clone(), res));
    }

    let tol = spec.target_error.or(base_settings.target_tol).unwrap_or(DEFAULT_AUTO_TARGET_ERROR);
    let contrast = material_contrast(registry, project, base_model, spec, library, progress);
    let is_swept = base_settings.sweep.is_some();
    let base_edge_grading = base_settings.edge_grading;
    let base_curved = base_settings.curved;
    let base_geom_order = base_settings.geom_order;
    let n_base_cells = base_model.mesh().n_cells();

    let mut mesh_cache: BTreeMap<MeshCacheKey, Arc<MeshedModel>> = BTreeMap::new();
    mesh_cache.insert(
        MeshCacheKey { edge_grading: base_edge_grading, h_scale_bits: 1.0_f64.to_bits(), geom_order: base_geom_order },
        base_model.clone(),
    );

    let mut trace: Vec<String> = vec![format!(
        "auto_order: target_error={tol:.3e}, material_contrast={contrast:.2}, swept={is_swept}, curved={base_curved}"
    )];

    let build_step = |order: u8,
                      edge_grading: bool,
                      h_scale: f64,
                      mesh_cache: &mut BTreeMap<MeshCacheKey, Arc<MeshedModel>>|
     -> Result<(Arc<MeshedModel>, SolveResult), Error> {
        let target_go = if base_curved && base_geom_order.is_none() && order >= 3 {
            Some(order.min(femcore::hp::MAX_HP_ORDER as u8))
        } else {
            base_geom_order
        };
        let key = MeshCacheKey { edge_grading, h_scale_bits: h_scale.to_bits(), geom_order: target_go };

        let mut local_proj = if (h_scale - 1.0).abs() > 1e-12 {
            crate::convergence::refined(project, h_scale, true, Some(order))
        } else {
            project.clone()
        };
        if let Some(ls) = local_proj.spec_mut(&spec.physics) {
            ls.order = order;
            ls.auto_order = false;
        }
        local_proj.mesh.edge_grading = edge_grading;
        local_proj.mesh.geom_order = target_go;
        if let Some(own) = local_proj.mesh_by_physics.get_mut(&spec.physics) {
            own.edge_grading = edge_grading;
            own.geom_order = target_go;
        }

        let model = if let Some(cached) = mesh_cache.get(&key) {
            cached.clone()
        } else {
            let sizing = if local_proj.mesh.physics_sizing {
                registry
                    .get(&spec.physics)
                    .map(|p| p.sizing(local_proj.spec(&spec.physics).unwrap_or(spec), Some(library)))
                    .filter(|s| !s.wavelengths.is_empty())
            } else {
                None
            };
            let mut m = crate::meshing::mesh_project(&FemcoreMesher, &local_proj, &local_proj.mesh, sizing.as_ref())?;
            if let Some(active) = &local_proj.mesh.active_domains {
                m = m.restrict_to_active(active)?;
            }
            let arc = Arc::new(m);
            mesh_cache.insert(key, arc.clone());
            arc
        };

        let res = run_fixed(&local_proj, &model, order)?;
        Ok((model, res))
    };

    // 1. Baseline solve at p = 2 (always reuses base_model).
    let (model_2, res_2) = build_step(2, base_edge_grading, 1.0, &mut mesh_cache)?;
    trace.push(format!("  try p=2 (dofs={}): {:.3} s", res_2.dofs, res_2.seconds));

    // 2. First high-order solve at p = 3; clean fallback to p = 2 on Error::Unsupported.
    let (model_3, mut res_3) = match build_step(3, base_edge_grading, 1.0, &mut mesh_cache) {
        Ok(pair) => pair,
        Err(Error::Unsupported(msg)) => {
            let mut out = res_2;
            trace.push(format!("  fallback p=2: order >= 3 unsupported ({msg})"));
            out.log.extend(trace);
            return Ok((model_2, out));
        }
        Err(e) => return Err(e),
    };
    let delta_23 = compare_results(&res_2, &res_3);
    let top10_3 = tail_top10(&res_3, &model_3);
    trace.push(format!(
        "  try p=3 (dofs={}): {:.3} s, delta_23={delta_23:.3e}, top10={top10_3:.3}",
        res_3.dofs, res_3.seconds
    ));

    if delta_23 <= tol {
        trace.push(format!("  stop p=3 (early): delta_23={delta_23:.3e} <= tol={tol:.3e}"));
        set_spatial_estimate(
            &mut res_3,
            SpatialErrorEstimate {
                method: "hp_auto_two_order_comparison".into(),
                rel_bound: delta_23.clamp(1e-15, 1.0),
                is_epistemic_bound: false,
                observed_order: Some(3.0),
                ..Default::default()
            },
        );
        res_3.log.extend(trace);
        return Ok((model_3, res_3));
    }
    // On smooth homogeneous problems (low contrast, non-localized top-order energy),
    // delta_23 is dominated by the p=2 error, so p=3 is already well below delta_23.
    if contrast < 4.0 && top10_3 < 0.40 && delta_23 <= 2.5 * tol {
        let est = (0.25 * delta_23).clamp(1e-15, 1.0);
        trace.push(format!(
            "  stop p=3 (smooth early): delta_23={delta_23:.3e} <= 2.5*tol, top10={top10_3:.3}, est={est:.3e}"
        ));
        set_spatial_estimate(
            &mut res_3,
            SpatialErrorEstimate {
                method: "hp_auto_two_order_comparison".into(),
                rel_bound: est,
                is_epistemic_bound: false,
                observed_order: Some(3.0),
                ..Default::default()
            },
        );
        res_3.log.extend(trace);
        return Ok((model_3, res_3));
    }

    let mut hp_solves = 1usize;
    let mut cur_order = 3u8;
    let mut cur_delta = delta_23;
    let mut cur_err_est = delta_23;
    let mut prev_delta_same_mesh = true;
    let mut cur_edge_grading = base_edge_grading;
    let mut cur_h_scale = 1.0_f64;
    let mut did_refine = base_edge_grading;
    let mut cur_model = model_3;
    let mut cur_res = res_3;
    let mut first_jump = true;
    let mut last_method = "hp_auto_two_order_comparison";
    let mut last_obs_order = 3.0_f64;

    // 3. Immediate singularity branch only for sharp faceted high-contrast interfaces
    //    (skip on curved geometries where localized smooth modes also have high top10 share).
    if !did_refine && !base_curved && contrast >= 4.0 && top10_3 > 0.70 && hp_solves < MAX_AUTO_HP_SOLVES {
        let can_refine_nonswept =
            is_swept || (n_base_cells <= 1500 && cur_res.dofs <= 25_000 && cur_res.seconds <= 2.0);
        if !can_refine_nonswept {
            did_refine = true;
            trace.push(format!(
                "  skipping global h*=0.65 on large 3D mesh ({n_base_cells} cells, {} dofs); use swept edge_grading=true or local add_size for sharp singularities",
                cur_res.dofs
            ));
        } else {
            let next_eg = is_swept;
            let next_hs = if is_swept { 1.0 } else { SINGULAR_H_REFINE_FACTOR };
            let branch = if is_swept { "edge_grading=true" } else { "h*=0.65" };
            match build_step(3, next_eg, next_hs, &mut mesh_cache) {
                Ok((ref_model, ref_res)) => {
                    hp_solves += 1;
                    let delta_ref = compare_results(&cur_res, &ref_res);
                    let top10_ref = tail_top10(&ref_res, &ref_model);
                    trace.push(format!(
                        "  singularity branch ({branch}) p=3 (dofs={}): {:.3} s, delta={delta_ref:.3e}, top10={top10_ref:.3}",
                        ref_res.dofs, ref_res.seconds
                    ));
                    cur_edge_grading = next_eg;
                    cur_h_scale = next_hs;
                    did_refine = true;
                    prev_delta_same_mesh = false;
                    cur_model = ref_model;
                    cur_res = ref_res;
                    cur_delta = delta_ref;
                    cur_err_est = delta_ref;
                    if cur_delta <= tol {
                        trace.push(format!("  stop p=3 ({branch}): delta={cur_delta:.3e} <= tol={tol:.3e}"));
                        set_spatial_estimate(
                            &mut cur_res,
                            SpatialErrorEstimate {
                                method: "hp_auto_two_order_comparison".into(),
                                rel_bound: cur_delta.clamp(1e-15, 1.0),
                                is_epistemic_bound: false,
                                observed_order: Some(3.0),
                                ..Default::default()
                            },
                        );
                        cur_res.log.extend(trace);
                        return Ok((cur_model, cur_res));
                    }
                }
                Err(Error::Solver(msg)) if msg.contains("out of memory") => {
                    trace.push(format!("  skip singularity branch ({branch}): out of memory ({msg})"));
                }
                Err(e) => return Err(e),
            }
        }
    }

    // 4. Smooth p-jump loop (with optional single singularity branch if r_obs > 0.35 or top10 > 0.50).
    while hp_solves < MAX_AUTO_HP_SOLVES {
        if cur_order >= femcore::hp::MAX_HP_ORDER as u8 {
            break;
        }
        let mut p_next = if first_jump && cur_order == 3 {
            first_jump = false;
            if cur_delta <= 1000.0 * tol {
                4
            } else if cur_delta <= 20000.0 * tol {
                5
            } else {
                6
            }
        } else {
            (cur_order + 1).min(femcore::hp::MAX_HP_ORDER as u8)
        };
        let project_dofs = |target_p: u8| -> f64 {
            (cur_res.dofs.max(1) as f64) * (target_p as f64 / cur_order.max(1) as f64).powi(3)
        };
        if p_next >= 5 && cur_order < 4 && project_dofs(p_next) > 350_000.0 {
            p_next = 4;
        }
        let proj_dofs = project_dofs(p_next);
        if p_next >= 5 && (proj_dofs > 350_000.0 || (cur_res.seconds > 20.0 && proj_dofs > 200_000.0)) {
            trace.push(format!(
                "  stop p={cur_order} (cost guard): projected p={p_next} (~{proj_dofs:.0} dofs) exceeds safe auto direct-solver budget; use swept edge_grading=true or local add_size for sharper singularities"
            ));
            break;
        }

        let (next_model, next_res) = match build_step(p_next, cur_edge_grading, cur_h_scale, &mut mesh_cache) {
            Ok(pair) => pair,
            Err(Error::Unsupported(msg)) => {
                trace.push(format!("  stop p={cur_order}: p={p_next} unsupported ({msg})"));
                break;
            }
            Err(Error::Solver(msg)) if msg.contains("out of memory") => {
                trace.push(format!("  stop p={cur_order}: p={p_next} ran out of memory ({msg})"));
                break;
            }
            Err(e) => return Err(e),
        };
        hp_solves += 1;

        let delta_next = compare_results(&cur_res, &next_res);
        let step_p = (p_next - cur_order).max(1) as f64;
        let next_top10 = tail_top10(&next_res, &next_model);

        if !prev_delta_same_mesh {
            // First p-step after a mesh change: cannot divide by the cross-mesh delta.
            trace.push(format!(
                "  try p={p_next} (eg={cur_edge_grading}, hs={cur_h_scale:.2}, dofs={}): {:.3} s, delta={delta_next:.3e}, top10={next_top10:.3}",
                next_res.dofs, next_res.seconds
            ));
            cur_model = next_model;
            cur_res = next_res;
            cur_order = p_next;
            cur_delta = delta_next;
            cur_err_est = delta_next;
            prev_delta_same_mesh = true;
            last_method = "hp_auto_two_order_comparison";
            last_obs_order = p_next as f64;
            if cur_delta <= tol {
                trace.push(format!("  stop p={cur_order} (post-refine): delta={cur_delta:.3e} <= tol={tol:.3e}"));
                set_spatial_estimate(
                    &mut cur_res,
                    SpatialErrorEstimate {
                        method: "hp_auto_two_order_comparison".into(),
                        rel_bound: cur_delta.clamp(1e-15, 1.0),
                        is_epistemic_bound: false,
                        observed_order: Some(cur_order as f64),
                        ..Default::default()
                    },
                );
                cur_res.log.extend(trace);
                return Ok((cur_model, cur_res));
            }
            continue;
        }

        let r_obs = if cur_delta > 0.0 && delta_next > 0.0 { (delta_next / cur_delta).powf(1.0 / step_p) } else { 0.0 };
        trace.push(format!(
            "  try p={p_next} (eg={cur_edge_grading}, hs={cur_h_scale:.2}, dofs={}): {:.3} s, delta={delta_next:.3e}, r_obs={r_obs:.3}, top10={next_top10:.3}",
            next_res.dofs, next_res.seconds
        ));

        if r_obs < 0.5 {
            // Exact geometric-series remainder |e_p| ≈ delta * r / (1 - r).
            let factor = if r_obs > 0.0 { (r_obs / (1.0 - r_obs)).clamp(0.05, 0.99) } else { 0.05 };
            let err_est = (delta_next * factor).max(1e-15);
            let obs_ord = if r_obs > 0.0 { (-r_obs.ln()).max(0.0) } else { p_next as f64 };
            last_method = "hp_auto_p_convergence";
            last_obs_order = obs_ord;
            cur_model = next_model;
            cur_res = next_res;
            cur_order = p_next;
            cur_delta = delta_next;
            cur_err_est = err_est;
            prev_delta_same_mesh = true;
            if err_est <= tol {
                trace.push(format!("  stop p={cur_order} (p-convergence): err_est={err_est:.3e} <= tol={tol:.3e}"));
                set_spatial_estimate(
                    &mut cur_res,
                    SpatialErrorEstimate {
                        method: "hp_auto_p_convergence".into(),
                        rel_bound: err_est.clamp(1e-15, 1.0),
                        is_epistemic_bound: false,
                        observed_order: Some(obs_ord),
                        ..Default::default()
                    },
                );
                cur_res.log.extend(trace);
                return Ok((cur_model, cur_res));
            }
            continue;
        }

        cur_model = next_model;
        cur_res = next_res;
        cur_order = p_next;
        cur_delta = delta_next;
        cur_err_est = delta_next;
        prev_delta_same_mesh = true;
        last_method = "hp_auto_two_order_comparison";
        last_obs_order = p_next as f64;

        // Trigger singularity refinement once when p-convergence stalls.
        if !did_refine && (r_obs > 0.35 || next_top10 > 0.50) && hp_solves < MAX_AUTO_HP_SOLVES {
            let can_refine_nonswept =
                is_swept || (n_base_cells <= 1500 && cur_res.dofs <= 25_000 && cur_res.seconds <= 2.0);
            if !can_refine_nonswept {
                did_refine = true;
                trace.push(format!(
                    "  skipping global h*=0.65 on large 3D mesh ({n_base_cells} cells, {} dofs); use swept edge_grading=true or local add_size for sharp singularities",
                    cur_res.dofs
                ));
            } else {
                let next_eg = is_swept;
                let next_hs = if is_swept { 1.0 } else { SINGULAR_H_REFINE_FACTOR };
                let branch = if is_swept { "edge_grading=true" } else { "h*=0.65" };
                let p_ref = cur_order.min(4);
                let (ref_model, ref_res) = match build_step(p_ref, next_eg, next_hs, &mut mesh_cache) {
                    Ok(pair) => pair,
                    Err(Error::Solver(msg)) if msg.contains("out of memory") => {
                        trace.push(format!("  skip singularity branch ({branch}): out of memory ({msg})"));
                        break;
                    }
                    Err(e) => return Err(e),
                };
                hp_solves += 1;
                let delta_ref = compare_results(&cur_res, &ref_res);
                let top10_ref = tail_top10(&ref_res, &ref_model);
                trace.push(format!(
                    "  singularity branch ({branch}) p={p_ref} (dofs={}): {:.3} s, delta={delta_ref:.3e}, top10={top10_ref:.3}",
                    ref_res.dofs, ref_res.seconds
                ));
                cur_edge_grading = next_eg;
                cur_h_scale = next_hs;
                did_refine = true;
                prev_delta_same_mesh = false;
                cur_model = ref_model;
                cur_res = ref_res;
                cur_order = p_ref;
                cur_delta = delta_ref;
                cur_err_est = delta_ref;
                if cur_delta <= tol {
                    trace.push(format!("  stop p={cur_order} ({branch}): delta={cur_delta:.3e} <= tol={tol:.3e}"));
                    set_spatial_estimate(
                        &mut cur_res,
                        SpatialErrorEstimate {
                            method: "hp_auto_two_order_comparison".into(),
                            rel_bound: cur_delta.clamp(1e-15, 1.0),
                            is_epistemic_bound: false,
                            observed_order: Some(cur_order as f64),
                            ..Default::default()
                        },
                    );
                    cur_res.log.extend(trace);
                    return Ok((cur_model, cur_res));
                }
            }
        }
    }

    trace.push(format!("  stop p={cur_order} (budget reached): est={cur_err_est:.3e}, tol={tol:.3e}"));
    set_spatial_estimate(
        &mut cur_res,
        SpatialErrorEstimate {
            method: last_method.into(),
            rel_bound: cur_err_est.clamp(1e-15, 1.0),
            is_epistemic_bound: false,
            observed_order: Some(last_obs_order),
            ..Default::default()
        },
    );
    cur_res.log.extend(trace);
    Ok((cur_model, cur_res))
}
