// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Lazy multi-grid convergence runner and Roache GCI report aggregator.

use super::extrapolate::{
    check_capacitance_extrapolation_bounds, default_extrapolate_order, extrapolate_capacitance,
    is_conforming_volumetric_fem_cap,
};
use super::matching::{
    is_noise, is_unit_fraction_name, noise_modes, numbers_of, pair_modes, quantity_matches, skip_scalar_reason,
    Matching,
};
use super::{check_factor, force_single_adapt_pass, project_has_multi_pass_amr, refined, ConvergenceJob};
use crate::meshing::MeshedModel;
use crate::queue::SolveSummary;
use femcore::progress::Progress;
use femcore::vvuq::{roache_gci, RoacheGciRegime, RoacheGciReport};
use nyx_physics::{
    CapacitanceMatrixData, DiagnosticSeverity, DiagnosticWarning, Error, SolveResult, SpatialErrorEstimate,
};
use serde_json::{json, Value};
use std::sync::Arc;

pub(super) fn gci_regime_str(r: RoacheGciRegime) -> &'static str {
    match r {
        RoacheGciRegime::Monotonic => "monotonic",
        RoacheGciRegime::Oscillatory => "oscillatory",
        RoacheGciRegime::NonConvergent => "non_convergent",
    }
}

/// Orders `ladder` indices for building and solving: present grid first, then comparison grids by distance from `1.0`.
pub(super) fn build_order(ladder: &[(f64, bool)]) -> Vec<usize> {
    let mut order: Vec<usize> = (0..ladder.len()).collect();
    order.sort_by(|&a, &b| {
        ladder[b].1.cmp(&ladder[a].1).then_with(|| (ladder[a].0 - 1.0).abs().total_cmp(&(ladder[b].0 - 1.0).abs()))
    });
    order
}

pub(super) struct GridLevel {
    pub(super) summary: Arc<SolveSummary>,
    pub(super) pair: Option<(Arc<MeshedModel>, Arc<SolveResult>)>,
    pub(super) dim: Option<u8>,
    pub(super) extrapolate_order: Option<f64>,
    pub(super) reused: bool,
    pub(super) worker_isolated: bool,
    pub(super) max_alg_res: f64,
}

#[allow(clippy::too_many_lines)]
pub(super) fn check(
    job: &ConvergenceJob,
    progress: &Arc<Progress>,
    physics: &str,
    factor: f64,
    tolerance: Option<f64>,
    matching: &Matching,
) -> Result<Value, Error> {
    let this = job;
    check_factor(factor)?;
    this.limits.validate()?;
    let spec = this
        .project
        .spec(physics)
        .ok_or_else(|| Error::invalid(format!("the project has no problem for '{physics}'")))?;
    if spec.physics == "ems" && spec.study.kind == "eme" {
        return check_eme(this, progress, physics, factor, tolerance);
    }
    let targets = vec![physics.to_string()];
    let t0 = std::time::Instant::now();
    let scale_sizes = this.limits.scale_sizes;
    let sizing_order = this.scratch(this.project.clone()).sizing().map(|s| s.order);
    let had_amr = project_has_multi_pass_amr(&this.project);
    let mut base_project = this.project.clone();
    force_single_adapt_pass(&mut base_project);

    let mut warnings: Vec<DiagnosticWarning> = Vec::new();
    if had_amr {
        warnings.push(DiagnosticWarning {
            code: "adapt_passes_downgraded".into(),
            severity: DiagnosticSeverity::Warning,
            message: "convergence_check forced adapt_passes = 1 on scratch copies because single-solve scaling cannot preserve multi-pass adaptive mesh topology".into(),
        });
    }
    if let Some(tol) = tolerance {
        if tol > 0.05 {
            warnings.push(DiagnosticWarning {
                code: "loose_tolerance".into(),
                severity: DiagnosticSeverity::Warning,
                message: format!(
                    "convergence tolerance {tol:.3e} exceeds 0.05 (5%); checked status rests on a loose threshold"
                ),
            });
        }
    }

    let ladder = this.ladder(factor)?;
    let order = build_order(&ladder);
    let need_fields = !matches!(matching, Matching::Index) || this.limits.extrapolate.is_some();
    let need_full_present = had_amr || need_fields;
    let present_reusable =
        if !need_full_present { this.reuse.as_ref().and_then(|(stages, key)| stages.solve(key)) } else { None };

    // Lazily mesh and solve one grid level at a time in `order`, checking predictive RAM admission
    // before meshing comparison grids and dropping heavy models/field arrays when only scalars are needed.
    let chain_key = crate::estimate::chain_key_for_project(&base_project, &targets);
    let mut present_cells_and_dim: Option<(usize, u8)> = present_reusable
        .as_ref()
        .map(|sum| (sum.cells, this.project.mesh.sweep.as_ref().map_or(this.project.geometry.dim, |_| 3)));
    let mut level_slots: Vec<Option<GridLevel>> = std::iter::repeat_with(|| None).take(ladder.len()).collect();
    for &idx in &order {
        let (scale, is_present) = ladder[idx];
        if is_present {
            if let Some(sum) = &present_reusable {
                let _stage = femcore::progress::stage(
                    "convergence check: the solve on the present mesh (reused from an earlier solve)",
                );
                level_slots[idx] = Some(GridLevel {
                    summary: sum.clone(),
                    pair: None,
                    dim: present_cells_and_dim.map(|(_, d)| d),
                    extrapolate_order: None,
                    reused: true,
                    worker_isolated: false,
                    max_alg_res: this.present_residual.unwrap_or(0.0),
                });
                continue;
            }
            let model = {
                let _stage = femcore::progress::stage("convergence check: building the present mesh");
                this.mesh_inline(&base_project)?
            };
            present_cells_and_dim = Some((model.mesh().n_cells(), model.mesh().dim() as u8));
            let _stage = femcore::progress::stage("convergence check: solving the present mesh");
            let (model, r, used_worker) =
                this.solve_grid(base_project.clone(), model, &targets, physics, progress, need_fields)?;
            let cells = model.mesh().n_cells();
            let dim = model.mesh().dim() as u8;
            let ext_ord = default_extrapolate_order(&model, &r);
            let summary = Arc::new(SolveSummary::of(&r, cells));
            let max_alg_res = r.diagnostics.as_ref().map(|d| d.max_algebraic_residual).unwrap_or(0.0);
            level_slots[idx] = Some(GridLevel {
                summary,
                pair: need_fields.then_some((model, r)),
                dim: Some(dim),
                extrapolate_order: Some(ext_ord),
                reused: false,
                worker_isolated: used_worker,
                max_alg_res,
            });
        } else {
            let label = if scale < 1.0 { "finer" } else { "coarser" };
            let other_project = refined(&base_project, scale, scale_sizes, sizing_order);
            // Predictive admission before building comparison meshes (especially 3-grid fine meshes).
            if scale < 1.0 {
                if let Some((p_cells, p_dim)) = present_cells_and_dim.filter(|&(c, d)| c > 0 && d > 0) {
                    let est_cells = ((p_cells as f64) / scale.powi(p_dim as i32)).ceil().max(1.0) as u64;
                    if let Some(est) = this.history.estimate(&chain_key, p_dim, est_cells) {
                        crate::estimate::admit_with_ceiling(
                            &est,
                            this.limits.force,
                            &this.memory_probe,
                            progress,
                            this.memory_wait_timeout,
                            this.memory_ceiling,
                        )?;
                    } else if let Some(cold) = crate::estimate::analytical_cold_start_estimate_for_cells(
                        &other_project,
                        &targets,
                        p_dim,
                        est_cells,
                    ) {
                        crate::estimate::admit_cold_start(
                            &cold,
                            this.limits.force,
                            &this.memory_probe,
                            progress,
                            this.memory_ceiling,
                        )?;
                    }
                }
            }
            let other_model = {
                let _stage = femcore::progress::stage(format!(
                    "convergence check: the {label} mesh (element size times {scale})"
                ));
                this.mesh_inline(&other_project)?
            };
            let (other_cells, other_dim) = (other_model.mesh().n_cells() as u64, other_model.mesh().dim() as u8);
            if let Some(max) = this.limits.max_cells.filter(|m| other_cells > *m) {
                return Err(Error::invalid(format!(
                    "the {label} mesh would have {other_cells} cells, more than max_cells {max}: the check was not started. Coarsen the present mesh first (a larger h or adapt_scale), use a factor nearer 1 (now {scale}), or raise max_cells"
                )));
            }
            if let Some(max) = this.limits.max_seconds {
                let cost =
                    crate::preview::cost_of_project(&this.history, &other_project, &targets, other_dim, other_cells);
                if let Some(s) = cost["solve"]["seconds"].as_f64().filter(|s| *s > max) {
                    return Err(Error::invalid(format!(
                        "the solve on the {label} mesh ({other_cells} cells) is expected to take about {s:.0} s from the solves this machine has run, more than max_seconds {max}: the check was not started. Coarsen the mesh, use a factor nearer 1 (now {scale}), or raise max_seconds"
                    )));
                }
            }
            let _stage = femcore::progress::stage(format!("convergence check: solving the {label} mesh"));
            let (other_model, r, used_worker) =
                this.solve_grid(other_project, other_model, &targets, physics, progress, need_fields)?;
            let ext_ord = default_extrapolate_order(&other_model, &r);
            let summary = Arc::new(SolveSummary::of(&r, other_cells as usize));
            let max_alg_res = r.diagnostics.as_ref().map(|d| d.max_algebraic_residual).unwrap_or(0.0);
            level_slots[idx] = Some(GridLevel {
                summary,
                pair: need_fields.then_some((other_model, r)),
                dim: Some(other_dim),
                extrapolate_order: Some(ext_ord),
                reused: false,
                worker_isolated: used_worker,
                max_alg_res,
            });
        }
    }
    let levels: Vec<GridLevel> = level_slots.into_iter().flatten().collect();

    let dim_val = levels
        .iter()
        .find_map(|l| l.dim.map(f64::from))
        .unwrap_or_else(|| this.project.mesh.sweep.as_ref().map_or(this.project.geometry.dim as f64, |_| 3.0));
    let fine_lvl = &levels[0];
    let coarse_lvl = levels.last().expect("ladder has >= 2 levels");
    let med_lvl_opt = (levels.len() == 3).then(|| &levels[1]);
    let self_reused = levels.iter().any(|l| l.reused);
    let any_worker = levels.iter().any(|l| l.worker_isolated);
    let max_alg_res = levels.iter().map(|l| l.max_alg_res).fold(0.0_f64, f64::max);

    let cells_fine = fine_lvl.summary.cells as u64;
    let cells_coarse = coarse_lvl.summary.cells as u64;
    let cells_med = med_lvl_opt.map(|m| m.summary.cells as u64);

    let (r21, r32, r_eff) = if let Some(med_lvl) = med_lvl_opt {
        let r21 = (cells_fine as f64 / (med_lvl.summary.cells.max(1) as f64)).powf(1.0 / dim_val);
        let r32 = (med_lvl.summary.cells as f64 / (coarse_lvl.summary.cells.max(1) as f64)).powf(1.0 / dim_val);
        (r21, Some(r32), r21.min(r32))
    } else {
        let r21 = (cells_fine as f64 / (cells_coarse.max(1) as f64)).powf(1.0 / dim_val);
        (r21, None, r21)
    };
    let low_r = r_eff < 1.3;
    if low_r {
        warnings.push(DiagnosticWarning {
            code: "low_refinement_ratio".into(),
            severity: DiagnosticSeverity::Warning,
            message: format!(
                "effective grid refinement ratio r_eff = {r_eff:.3} < 1.3; falling back to conservative bracket and withholding mesh-checked certification"
            ),
        });
    }

    // Build `(name, coarse, refined)` and optional 3-grid `[phi1, phi2, phi3]` ordered fine-to-coarse.
    struct QuadRow {
        name: String,
        coarse: f64,
        medium: Option<f64>,
        refined: f64,
    }
    let mut compared_quad: Vec<QuadRow> = vec![];
    let mut matched = None;
    let push_2grid = |out: &mut Vec<QuadRow>, a: &[(String, f64)], b: &[(String, f64)]| {
        for (name, xc) in a {
            if let Some((_, xf)) = b.iter().find(|(n, _)| n == name) {
                out.push(QuadRow { name: name.clone(), coarse: *xc, medium: None, refined: *xf });
            }
        }
    };
    let push_3grid =
        |out: &mut Vec<QuadRow>, c_vals: &[(String, f64)], m_vals: &[(String, f64)], f_vals: &[(String, f64)]| {
            for (name, xf) in f_vals {
                if let (Some((_, xm)), Some((_, xc))) =
                    (m_vals.iter().find(|(n, _)| n == name), c_vals.iter().find(|(n, _)| n == name))
                {
                    out.push(QuadRow { name: name.clone(), coarse: *xc, medium: Some(*xm), refined: *xf });
                }
            }
        };

    match matching {
        Matching::Index => {
            if let Some(med_lvl) = med_lvl_opt {
                push_3grid(
                    &mut compared_quad,
                    &coarse_lvl.summary.numbers,
                    &med_lvl.summary.numbers,
                    &fine_lvl.summary.numbers,
                );
            } else {
                push_2grid(&mut compared_quad, &coarse_lvl.summary.numbers, &fine_lvl.summary.numbers);
            }
        }
        Matching::Nearest | Matching::Track(_) => {
            let (_, fine_r) =
                fine_lvl.pair.as_ref().expect("a check that pairs modes solves every mesh with full results");
            let (_, coarse_r) =
                coarse_lvl.pair.as_ref().expect("a check that pairs modes solves every mesh with full results");
            if let Some(med_lvl) = med_lvl_opt {
                let (_, med_r) =
                    med_lvl.pair.as_ref().expect("a check that pairs modes solves every mesh with full results");
                let (pairs_mf, lone_med, lone_fine) = pair_modes(med_r, fine_r, matching, "medium", "refined")?;
                let (pairs_cf, _, _) = pair_modes(coarse_r, fine_r, matching, "coarse", "refined")?;
                for &(im, jf, _) in &pairs_mf {
                    if let Some(&(ic, _, _)) = pairs_cf.iter().find(|p| p.1 == jf) {
                        push_3grid(
                            &mut compared_quad,
                            &numbers_of(coarse_r, ic, ic),
                            &numbers_of(med_r, im, ic),
                            &numbers_of(fine_r, jf, ic),
                        );
                    }
                }
                matched = Some((pairs_mf, lone_med, lone_fine));
            } else {
                let (pairs, lone_coarse, lone_fine) = pair_modes(coarse_r, fine_r, matching, "present", "refined")?;
                for &(i, j, _) in &pairs {
                    push_2grid(&mut compared_quad, &numbers_of(coarse_r, i, i), &numbers_of(fine_r, j, i));
                }
                matched = Some((pairs, lone_coarse, lone_fine));
            }
        }
    }

    let simple_pairs: Vec<(String, f64, f64)> =
        compared_quad.iter().map(|q| (q.name.clone(), q.medium.unwrap_or(q.coarse), q.refined)).collect();
    let noise = noise_modes(&simple_pairs);
    let active_quad: Vec<&QuadRow> = match &this.limits.quantities {
        None => compared_quad.iter().collect(),
        Some(qs) => {
            let matched_rows: Vec<&QuadRow> =
                compared_quad.iter().filter(|q| qs.iter().any(|f| quantity_matches(&q.name, f))).collect();
            if matched_rows.is_empty() {
                let available: Vec<&str> = compared_quad.iter().map(|q| q.name.as_str()).collect();
                return Err(Error::invalid(format!(
                    "no quantity matched `quantities` {:?} (available quantities: {})",
                    qs,
                    if available.is_empty() { "none".to_string() } else { available.join(", ") }
                )));
            }
            matched_rows
        }
    };

    let p_th = this.limits.extrapolate_order.unwrap_or_else(|| {
        fine_lvl.extrapolate_order.unwrap_or_else(|| {
            let order = this.project.spec(physics).map_or(2, |s| s.order.max(1));
            (2 * order as usize) as f64
        })
    });

    let mut rows = vec![];
    let mut worst = 0.0f64;
    let mut worst_name = String::new();
    let mut all = true;
    let mut worst_gci = 0.0_f64;
    let mut worst_gci_report: Option<RoacheGciReport> = None;
    let mut any_non_convergent = false;
    let mut any_oscillatory = false;
    let sum_abs_q: f64 = active_quad
        .iter()
        .filter(|q| q.name.starts_with("scalar Q ") && q.name.ends_with(" (C)") && q.name != "scalar Q total (C)")
        .map(|q| q.medium.unwrap_or(q.coarse).abs().max(q.refined.abs()))
        .sum();

    for q in &active_quad {
        let x_prev = q.medium.unwrap_or(q.coarse);
        let y = q.refined;
        let is_unit_fraction = is_unit_fraction_name(&q.name);
        let scale = x_prev.abs().max(y.abs());
        let rel = if is_unit_fraction {
            (x_prev - y).abs()
        } else if scale <= 1e-30 {
            0.0
        } else {
            (x_prev - y).abs() / scale
        };
        if is_noise(&q.name, &noise) {
            let mut row = json!({
                "quantity": q.name, "coarse": q.coarse, "refined": y,
                "difference": y - x_prev, "relative": rel, "converged": tolerance.map(|_| true), "noise": true,
            });
            if let Some(m) = q.medium {
                row["medium"] = json!(m);
            }
            row["why"] = json!("imaginary part at the rounding level of this mode: not counted");
            rows.push(row);
            continue;
        }
        let auto_skip = if this.limits.quantities.is_none() {
            skip_scalar_reason(&q.name).or_else(|| {
                (q.name == "scalar Q total (C)" && sum_abs_q > 0.0 && scale <= 1.0e-8 * sum_abs_q)
                    .then_some("net charge at round-off level relative to terminal charges: not counted")
            })
        } else {
            None
        };
        if let Some(why) = auto_skip {
            let mut row = json!({
                "quantity": q.name, "coarse": q.coarse, "refined": y,
                "difference": y - x_prev, "relative": rel, "converged": tolerance.map(|_| true), "noise": true,
            });
            if let Some(m) = q.medium {
                row["medium"] = json!(m);
            }
            row["why"] = json!(why);
            rows.push(row);
            continue;
        }

        if let Some(xm) = q.medium {
            let r32_v = r32.expect("3-grid sets r32");
            let phi = [y, xm, q.coarse];
            let max_mag = phi.iter().map(|v| v.abs()).fold(0.0_f64, f64::max).max(1e-30);
            let max_step = (phi[0] - phi[1]).abs().max((phi[1] - phi[2]).abs());
            if low_r {
                let p_min = phi[0].min(phi[1]).min(phi[2]);
                let p_max = phi[0].max(phi[1]).max(phi[2]);
                let denom = if is_unit_fraction { 1.0 } else { max_mag };
                let bracket = ((p_max - p_min).max(3.0 * (phi[0] - phi[1]).abs())) / denom;
                if bracket > worst_gci || worst_name.is_empty() {
                    worst_gci = bracket;
                }
                if rel > worst || worst_name.is_empty() {
                    worst_name = q.name.clone();
                }
                worst = worst.max(rel);
                let pass = tolerance.map(|t| bracket <= t);
                all &= pass.unwrap_or(true);
                rows.push(json!({
                    "quantity": q.name, "coarse": q.coarse, "medium": xm, "refined": y,
                    "difference": y - xm, "relative": rel, "gci_21": bracket, "regime": "low_refinement_ratio",
                    "converged": pass,
                }));
            } else {
                let report = if max_step <= 1e-12 * max_mag {
                    RoacheGciReport {
                        regime: RoacheGciRegime::Monotonic,
                        convergence_ratio: 0.0,
                        r21,
                        r32: r32_v,
                        observed_order: Some(p_th),
                        gci_21: 0.0,
                        gci_32: Some(0.0),
                        safety_factor: 1.25,
                        in_asymptotic_range: true,
                        extrapolated_value: Some(phi[0]),
                    }
                } else {
                    roache_gci(phi, r21, r32_v, p_th).map_err(Error::invalid)?
                };
                match report.regime {
                    RoacheGciRegime::NonConvergent => any_non_convergent = true,
                    RoacheGciRegime::Oscillatory => any_oscillatory = true,
                    RoacheGciRegime::Monotonic => {}
                }
                let eff_err = if is_unit_fraction {
                    let denom = phi[0].abs().max(1e-30);
                    (report.gci_21 * denom).max(rel)
                } else {
                    report.gci_21
                };
                if eff_err >= worst_gci || worst_gci_report.is_none() {
                    worst_gci = eff_err;
                    worst_gci_report = Some(report.clone());
                }
                if eff_err > worst || worst_name.is_empty() {
                    worst_name = q.name.clone();
                }
                worst = worst.max(eff_err);
                let row_ok = tolerance.map(|t| eff_err <= t && report.regime != RoacheGciRegime::NonConvergent);
                all &= row_ok.unwrap_or(report.regime != RoacheGciRegime::NonConvergent);
                rows.push(json!({
                    "quantity": q.name, "coarse": q.coarse, "medium": xm, "refined": y,
                    "difference": y - xm, "relative": rel, "gci_21": eff_err, "gci_32": report.gci_32,
                    "observed_order": report.observed_order, "safety_factor": report.safety_factor,
                    "in_asymptotic_range": report.in_asymptotic_range,
                    "regime": gci_regime_str(report.regime),
                    "converged": row_ok,
                }));
            }
        } else {
            if rel > worst || worst_name.is_empty() {
                worst_name = q.name.clone();
            }
            worst = worst.max(rel);
            let pass = tolerance.map(|t| rel <= t);
            all &= pass.unwrap_or(true);
            rows.push(json!({
                "quantity": q.name, "coarse": q.coarse, "refined": y,
                "difference": y - q.coarse, "relative": rel, "converged": pass,
            }));
        }
    }
    if rows.is_empty() {
        return Err(Error::invalid(match matching {
            Matching::Index => "the result has no eigenvalue, value or numeric scalar to compare",
            _ => "no mode of the present mesh could be paired with a mode of the finer mesh",
        }));
    }

    let overall_regime = if low_r {
        Some("low_refinement_ratio")
    } else if this.limits.grids >= 3 {
        if any_non_convergent {
            Some("non_convergent")
        } else if any_oscillatory {
            Some("oscillatory")
        } else {
            Some("monotonic")
        }
    } else {
        None
    };

    let converged_val = if this.limits.grids >= 3 {
        if any_non_convergent {
            tolerance.map(|_| false).or(Some(false))
        } else {
            tolerance.map(|_| all)
        }
    } else {
        tolerance.map(|_| all)
    };

    let mut cells_json = json!({ "coarse": cells_coarse, "refined": cells_fine });
    let mut unknowns_json = json!({ "coarse": coarse_lvl.summary.dofs, "refined": fine_lvl.summary.dofs });
    if let (Some(cm), Some(ml)) = (cells_med, med_lvl_opt) {
        cells_json["medium"] = json!(cm);
        unknowns_json["medium"] = json!(ml.summary.dofs);
    }

    let spatial_estimate = if this.limits.grids >= 3 && !low_r {
        SpatialErrorEstimate {
            method: "roache_gci_3grid".into(),
            rel_bound: worst_gci,
            is_epistemic_bound: false,
            observed_order: worst_gci_report.as_ref().and_then(|r| r.observed_order),
            refinement_ratio: Some(r_eff),
            safety_factor: worst_gci_report.as_ref().map(|r| r.safety_factor),
            extrapolated_scalars_only: this.limits.apply_extrapolated.then_some(true),
        }
    } else if low_r {
        SpatialErrorEstimate {
            method: "conservative_bracket".into(),
            rel_bound: if this.limits.grids >= 3 { worst_gci } else { worst },
            is_epistemic_bound: false,
            observed_order: None,
            refinement_ratio: Some(r_eff),
            safety_factor: Some(3.0),
            extrapolated_scalars_only: this.limits.apply_extrapolated.then_some(true),
        }
    } else {
        SpatialErrorEstimate {
            method: "two_grid_delta".into(),
            rel_bound: worst,
            is_epistemic_bound: false,
            observed_order: None,
            refinement_ratio: Some(r_eff),
            safety_factor: None,
            extrapolated_scalars_only: this.limits.apply_extrapolated.then_some(true),
        }
    };

    let mut out = json!({
        "physics": physics, "factor": factor, "grids": this.limits.grids,
        "scale_sizes": scale_sizes, "tolerance": tolerance,
        "r_eff": r_eff,
        "max_algebraic_residual": max_alg_res,
        "worker_isolated": any_worker,
        "cells": cells_json,
        "unknowns": unknowns_json,
        "coarse_reused": self_reused,
        "seconds": t0.elapsed().as_secs_f64(),
        "worst_relative": worst,
        "worst_quantity": worst_name,
        "quantities": rows.len(),
        "noise_modes": noise,
        "matching": "index",
        "converged": converged_val,
        "warnings": warnings,
        "spatial_error_estimate": spatial_estimate,
        "rows": rows,
        "note": "the project was not changed; compare with a smaller factor if the difference is still falling",
    });

    if this.limits.grids >= 3 {
        out["gci"] = json!({
            "grids": 3,
            "r21": r21,
            "r32": r32,
            "r_eff": r_eff,
            "theoretical_order": p_th,
            "observed_order": worst_gci_report.as_ref().and_then(|r| r.observed_order),
            "gci_21": worst_gci,
            "gci_32": worst_gci_report.as_ref().and_then(|r| r.gci_32),
            "safety_factor": worst_gci_report.as_ref().map_or(3.0, |r| r.safety_factor),
            "in_asymptotic_range": worst_gci_report.as_ref().is_some_and(|r| r.in_asymptotic_range),
            "oscillatory": any_oscillatory,
            "low_refinement_fallback": low_r,
            "regime": overall_regime.unwrap_or("monotonic"),
        });
    }

    if let Some(qs) = &this.limits.quantities {
        out["quantities_filter"] = json!(qs);
    }
    if let Some((pairs, lone_coarse, lone_fine)) = matched {
        let mode = if matches!(matching, Matching::Track(_)) { "track" } else { "nearest" };
        out["matching"] = json!(mode);
        out["match"] = json!(mode);
        if let Matching::Track(filter) = matching {
            out["track"] = filter.to_json();
        }
        out["pairs"] = pairs.iter().map(|(i, j, d)| json!({ "coarse": i, "refined": j, "distance": d })).collect();
        out["unpaired"] = json!({ "coarse": lone_coarse, "refined": lone_fine });
        out["note"] = json!("the project was not changed; modes are paired by their eigenvalues: a quantity carries the index of the mode on the present mesh and `pairs` gives its index on the finer one; rows, worst_relative and converged cover the paired modes only");
    }
    if let Some(method) = &this.limits.extrapolate {
        let next_lvl = med_lvl_opt.unwrap_or(coarse_lvl);
        let (_, coarse_r) =
            next_lvl.pair.as_ref().expect("Richardson extrapolation solves both meshes with full results");
        let (fine_m, fine_r) =
            fine_lvl.pair.as_ref().expect("Richardson extrapolation solves both meshes with full results");
        let r = if factor < 1.0 { 1.0 / factor } else { factor };
        let order = this.limits.extrapolate_order.unwrap_or_else(|| default_extrapolate_order(fine_m, fine_r));
        let rp = r.powf(order);
        let w1 = rp / (rp - 1.0);
        let w0 = w1 - 1.0;

        let is_conforming_fem = is_conforming_volumetric_fem_cap(fine_r);
        let mut apply_extrap_ok = this.limits.apply_extrapolated;
        let mut extrap_bounds_json = Value::Null;
        let (cap_json, per_entry_rel, max_entry_rel) = match (
            CapacitanceMatrixData::of(coarse_r),
            CapacitanceMatrixData::of(fine_r),
        ) {
            (Some(cc), Some(cf)) => {
                let (cap_r, per_rel, max_rel) = extrapolate_capacitance(&cc, &cf, method, r, order)?;
                let bounds = check_capacitance_extrapolation_bounds(&cc, &cf, &cap_r, is_conforming_fem);
                let reliable = !is_conforming_fem || (bounds.monotone_diagonal && !bounds.upper_bound_violated);
                if is_conforming_fem && !bounds.monotone_diagonal {
                    let terms: Vec<String> = bounds
                        .diag_increased_terminals
                        .iter()
                        .map(|&i| cf.terminals.get(i).cloned().unwrap_or_else(|| i.to_string()))
                        .collect();
                    warnings.push(DiagnosticWarning {
                        code: "non_monotonic_capacitance_refinement".into(),
                        severity: DiagnosticSeverity::Warning,
                        message: format!(
                            "conforming volumetric FEM capacitance diagonal increased on refinement for terminal(s) {:?} (non-nested mesh or unresolved singularity; min Loewner eig(C_coarse - C_fine) = {:.3e} F)",
                            terms, bounds.loewner_min_eig_coarse_minus_fine
                        ),
                    });
                }
                if bounds.upper_bound_violated {
                    let terms: Vec<String> = bounds
                        .extrap_exceeds_fine_diag_terminals
                        .iter()
                        .map(|&i| cf.terminals.get(i).cloned().unwrap_or_else(|| i.to_string()))
                        .collect();
                    warnings.push(DiagnosticWarning {
                        code: "extrapolation_violates_fem_upper_bound".into(),
                        severity: DiagnosticSeverity::Warning,
                        message: format!(
                            "Richardson extrapolation moved above the conforming volumetric FEM upper bound (diagonal terminal(s) {:?}, min Loewner eig(C_fine - C_extrap) = {:.3e} F); refusing to promote extrapolated matrix or mark converged",
                            terms, bounds.loewner_min_eig_fine_minus_extrap
                        ),
                    });
                    apply_extrap_ok = false;
                }
                if is_conforming_fem && !reliable {
                    out["converged"] = json!(false);
                }
                out["warnings"] = json!(warnings);
                extrap_bounds_json = json!({
                    "monotone_diagonal": bounds.monotone_diagonal,
                    "monotone_loewner": bounds.monotone_loewner,
                    "upper_bound_violated": bounds.upper_bound_violated,
                    "extrapolation_reliable": reliable,
                    "diag_increased_terminals": bounds.diag_increased_terminals,
                    "loewner_min_eig_coarse_minus_fine": bounds.loewner_min_eig_coarse_minus_fine,
                    "loewner_min_eig_fine_minus_extrap": bounds.loewner_min_eig_fine_minus_extrap,
                });
                (serde_json::to_value(&cap_r).unwrap_or(Value::Null), json!(per_rel), json!(max_rel))
            }
            _ if method == "richardson_log_spd" => {
                return Err(Error::invalid(
                    "`extrapolate: \"richardson_log_spd\"` requires a multi-terminal capacitance matrix (`dfs` electrostatic study with `terminal` conditions)",
                ));
            }
            _ => (Value::Null, Value::Null, Value::Null),
        };

        let mut ext_scalars = serde_json::Map::new();
        for (name, x_c, x_f) in &simple_pairs {
            if is_noise(name, &noise) || skip_scalar_reason(name).is_some() {
                continue;
            }
            let val = if method == "richardson_log_spd" && *x_f > 1e-30 && *x_c > 1e-30 {
                (w1 * x_f.ln() - w0 * x_c.ln()).exp()
            } else if method == "richardson_log_spd" && *x_f < -1e-30 && *x_c < -1e-30 {
                -(w1 * x_f.abs().ln() - w0 * x_c.abs().ln()).exp()
            } else {
                w1 * x_f - w0 * x_c
            };
            if val.is_finite() {
                ext_scalars.insert(name.clone(), json!(val));
            }
        }

        let mut ext_obj = json!({
            "method": method,
            "order": order,
            "r": r,
            "weight_fine": w1,
            "apply_extrapolated": apply_extrap_ok,
            "capacitance_matrix": cap_json,
            "per_entry_rel_error": per_entry_rel,
            "max_entry_rel_error": max_entry_rel,
            "scalars": ext_scalars,
        });
        if let Some(b_map) = extrap_bounds_json.as_object() {
            for (k, v) in b_map {
                ext_obj[k] = v.clone();
            }
        }
        out["extrapolated"] = ext_obj;
    }
    Ok(out)
}

fn scale_eme_study_params(params: &mut Value, mult: usize) -> Result<(), Error> {
    if !params.is_object() {
        *params = json!({});
    }
    let Some(obj) = params.as_object_mut() else {
        return Err(Error::invalid("eme study params must be an object"));
    };
    obj.insert("reconstruct_fields".into(), json!("none"));
    if mult <= 1 {
        return Ok(());
    }
    let has_grid_json = obj.get("grid_json").and_then(Value::as_str).is_some_and(|s| !s.trim().is_empty());
    if has_grid_json {
        #[cfg(feature = "ems")]
        {
            let raw = obj["grid_json"].as_str().unwrap_or("");
            let spec: nyx_ems::EmeGridSpec = serde_json::from_str(raw)
                .map_err(|e| Error::invalid(format!("eme convergence_check: invalid 'grid_json': {e}")))?;
            let scaled = spec.refine_slices(mult);
            let txt = serde_json::to_string(&scaled).map_err(|e| {
                Error::invalid(format!("eme convergence_check: failed to serialize scaled grid_json: {e}"))
            })?;
            obj.insert("grid_json".into(), json!(txt));
            return Ok(());
        }
        #[cfg(not(feature = "ems"))]
        {
            return Err(Error::unsupported("eme convergence_check requires the `ems` feature"));
        }
    }

    let kind = obj.get("grid_kind").and_then(Value::as_str).unwrap_or("uniform");
    let scale_lengths = |map: &mut serde_json::Map<String, Value>| -> Result<(), Error> {
        let Some(arr) = map.get("lengths").and_then(Value::as_array) else {
            return Err(Error::invalid("eme convergence_check: 'explicit' grid_kind requires non-empty 'lengths'"));
        };
        if arr.is_empty() {
            return Err(Error::invalid("eme convergence_check: 'explicit' grid_kind requires non-empty 'lengths'"));
        }
        let mut out = Vec::with_capacity(arr.len().saturating_mul(mult));
        for item in arr {
            let l = item
                .as_f64()
                .filter(|x| *x > 0.0 && x.is_finite())
                .ok_or_else(|| Error::invalid("eme convergence_check: lengths entries must be positive finite"))?;
            let sub = l / (mult as f64);
            for _ in 0..mult {
                out.push(json!(sub));
            }
        }
        map.insert("lengths".into(), Value::Array(out));
        Ok(())
    };

    match kind {
        "uniform" | "" => {
            let base_n = obj.get("n_cells").and_then(Value::as_u64).unwrap_or(10).max(1) as usize;
            obj.insert("n_cells".into(), json!(base_n.saturating_mul(mult)));
        }
        "adaptive_taper" => {
            let base_n = obj.get("n_cells").and_then(Value::as_u64).unwrap_or(10).max(2) as usize;
            let base_max = obj.get("max_cells").and_then(Value::as_u64).unwrap_or(256).max(base_n as u64) as usize;
            let base_tol = obj.get("adapt_tol").and_then(Value::as_f64).unwrap_or(1e-3);
            obj.insert("n_cells".into(), json!(base_n.saturating_mul(mult)));
            obj.insert("max_cells".into(), json!(base_max.saturating_mul(mult)));
            obj.insert("adapt_tol".into(), json!((base_tol / (mult as f64)).clamp(1e-7, 0.99)));
        }
        "explicit" => scale_lengths(obj)?,
        "periodic_subgrid" => {
            if obj.get("lengths").and_then(Value::as_array).is_some_and(|a| !a.is_empty()) {
                scale_lengths(obj)?;
            } else {
                let base_n = obj.get("n_cells").and_then(Value::as_u64).unwrap_or(10).max(1) as usize;
                obj.insert("n_cells".into(), json!(base_n.saturating_mul(mult)));
            }
        }
        other => {
            return Err(Error::invalid(format!(
                "eme convergence_check: unsupported grid_kind '{other}' without 'grid_json'"
            )));
        }
    }
    Ok(())
}

fn extract_eme_s21_r_p1(res: &SolveResult) -> Result<(f64, f64), Error> {
    let dpd = nyx_physics::DrivenPortData::of(res);
    let r_p1 = res
        .scalar("R_p1")
        .or_else(|| dpd.as_ref().and_then(|d| d.s_matrix.first()?.first()?.first()).map(|c| c[0] * c[0] + c[1] * c[1]))
        .ok_or_else(|| Error::invalid("EME solve did not produce `R_p1` / `DrivenPortData` S11"))?;
    let s21_sq = res
        .scalar("T_21")
        .or_else(|| dpd.as_ref().and_then(|d| d.s_matrix.first()?.get(1)?.first()).map(|c| c[0] * c[0] + c[1] * c[1]))
        .ok_or_else(|| {
            Error::invalid(
                "EME slice-refinement convergence_check requires at least 2 exposed terminal ports (`T_21` / S21)",
            )
        })?;
    Ok((s21_sq, r_p1))
}

fn check_eme(
    job: &ConvergenceJob,
    progress: &Arc<Progress>,
    physics: &str,
    factor: f64,
    tolerance: Option<f64>,
) -> Result<Value, Error> {
    let t0 = std::time::Instant::now();
    let mults = job.limits.slice_multipliers.clone().unwrap_or_else(|| vec![1, 2, 4]);
    let targets = vec![physics.to_string()];
    let mut base_project = job.project.clone();
    force_single_adapt_pass(&mut base_project);

    let model = {
        let _stage = femcore::progress::stage("EME convergence check: building fixed 3D mesh");
        job.mesh_inline(&base_project)?
    };
    if !model.mesh().is_pure_simplex() {
        return Err(Error::unsupported("EME requires a pure-simplex mesh without Quad, Prism, or Hex cells"));
    }
    let mesh_cells = model.mesh().n_cells() as u64;
    if let Some(max) = job.limits.max_cells.filter(|&m| mesh_cells > m) {
        return Err(Error::invalid(format!(
            "the EME 3D mesh has {mesh_cells} cells, more than max_cells {max}: the check was not started"
        )));
    }

    struct EmeLevel {
        mult: usize,
        total_segments: u64,
        unique_slices: u64,
        s21_sq: f64,
        r_p1: f64,
        max_alg_res: f64,
        worker_isolated: bool,
        seconds: f64,
        dofs: usize,
    }

    let mut levels = Vec::with_capacity(mults.len());
    for &mult in &mults {
        let _stage = femcore::progress::stage(format!("EME convergence check: solving {mult}x axial slices"));
        let mut sub_proj = base_project.clone();
        {
            let sp = sub_proj.need_spec(physics)?;
            scale_eme_study_params(&mut sp.study.params, mult)?;
        }
        let (_, r, used_worker) = job.solve_grid(sub_proj, model.clone(), &targets, physics, progress, false)?;
        let has_3d_or_basis = r.solutions.iter().any(|s| !s.cell_fields.is_empty())
            || r.extensions.as_ref().and_then(|e| e.eme_basis.as_ref()).is_some();
        if has_3d_or_basis {
            return Err(Error::invalid(
                "internal: EME convergence_check expected reconstruct_fields = \"none\" with no field reconstruction",
            ));
        }
        let (s21_sq, r_p1) = extract_eme_s21_r_p1(&r)?;
        let total_segments = r.scalar("total_segments").map(|x| x.round().max(1.0) as u64).unwrap_or(mult as u64);
        let unique_slices = r.scalar("unique_slices").map(|x| x.round().max(1.0) as u64).unwrap_or(total_segments);
        let max_alg_res = r.diagnostics.as_ref().map(|d| d.max_algebraic_residual).unwrap_or(0.0);
        levels.push(EmeLevel {
            mult,
            total_segments,
            unique_slices,
            s21_sq,
            r_p1,
            max_alg_res,
            worker_isolated: used_worker,
            seconds: r.seconds,
            dofs: r.dofs,
        });
    }

    let n_lvls = levels.len();
    let prev = &levels[n_lvls - 2];
    let fine = &levels[n_lvls - 1];
    let rel_s21 = (fine.s21_sq - prev.s21_sq).abs() / fine.s21_sq.abs().max(prev.s21_sq.abs()).max(1e-12);
    let abs_r = (fine.r_p1 - prev.r_p1).abs();
    let max_rel_delta = rel_s21.max(abs_r);
    let (worst_quantity, _) = if rel_s21 >= abs_r { ("s21_sq", rel_s21) } else { ("r_p1", abs_r) };

    let r21 = if fine.total_segments > prev.total_segments && prev.total_segments > 0 {
        (fine.total_segments as f64) / (prev.total_segments as f64)
    } else {
        (fine.mult as f64) / (prev.mult as f64)
    };
    let obs_order = if n_lvls >= 3 {
        let c_lvl = &levels[n_lvls - 3];
        let r32 = if prev.total_segments > c_lvl.total_segments && c_lvl.total_segments > 0 {
            (prev.total_segments as f64) / (c_lvl.total_segments as f64)
        } else {
            (prev.mult as f64) / (c_lvl.mult as f64)
        };
        let phi = [fine.s21_sq, prev.s21_sq, c_lvl.s21_sq];
        if (phi[0] - phi[1]).abs() > 1e-12 && (phi[1] - phi[2]).abs() > 1e-12 && r21 > 1.0 && r32 > 1.0 {
            roache_gci(phi, r21, r32, 2.0)
                .ok()
                .and_then(|rep| rep.observed_order)
                .filter(|&p| p.is_finite() && (0.5..=4.0).contains(&p))
        } else {
            None
        }
    } else {
        None
    };
    let p_ext = obs_order.unwrap_or(2.0);
    let rp = r21.powf(p_ext);
    let richardson_s21_sq =
        if rp > 1.0 + 1e-12 { ((rp * fine.s21_sq - prev.s21_sq) / (rp - 1.0)).max(0.0) } else { fine.s21_sq };

    let default_tol = tolerance.unwrap_or(1e-2);
    let converged_bool = max_rel_delta <= default_tol;
    let max_alg_res = levels.iter().map(|l| l.max_alg_res).fold(0.0_f64, f64::max);
    let any_worker = levels.iter().any(|l| l.worker_isolated);

    let s21_vals: Vec<f64> = levels.iter().map(|l| l.s21_sq).collect();
    let r_p1_vals: Vec<f64> = levels.iter().map(|l| l.r_p1).collect();
    let coarse = &levels[0];
    let med_opt = (n_lvls >= 3).then(|| &levels[n_lvls - 2]);

    let mut row_s21 = json!({
        "quantity": "scalar T_21",
        "coarse": coarse.s21_sq,
        "refined": fine.s21_sq,
        "difference": fine.s21_sq - prev.s21_sq,
        "relative": rel_s21,
        "converged": tolerance.map_or(rel_s21 <= default_tol, |t| rel_s21 <= t),
    });
    let mut row_r = json!({
        "quantity": "scalar R_p1",
        "coarse": coarse.r_p1,
        "refined": fine.r_p1,
        "difference": fine.r_p1 - prev.r_p1,
        "relative": abs_r,
        "converged": tolerance.map_or(abs_r <= default_tol, |t| abs_r <= t),
    });
    if let Some(m) = med_opt {
        row_s21["medium"] = json!(m.s21_sq);
        row_r["medium"] = json!(m.r_p1);
    }
    let rows = vec![row_s21, row_r];

    let mut cells_json = json!({ "coarse": coarse.total_segments, "refined": fine.total_segments });
    let mut unknowns_json = json!({ "coarse": coarse.dofs, "refined": fine.dofs });
    if let Some(m) = med_opt {
        cells_json["medium"] = json!(m.total_segments);
        unknowns_json["medium"] = json!(m.dofs);
    }

    let level_reports: Vec<Value> = levels
        .iter()
        .map(|l| {
            json!({
                "multiplier": l.mult,
                "total_segments": l.total_segments,
                "unique_slices": l.unique_slices,
                "s21_sq": l.s21_sq,
                "r_p1": l.r_p1,
                "dofs": l.dofs,
                "seconds": l.seconds,
                "reconstruct_fields": "none",
            })
        })
        .collect();

    let spatial_estimate = SpatialErrorEstimate {
        method: "eme_slice_refinement".into(),
        rel_bound: max_rel_delta,
        is_epistemic_bound: false,
        observed_order: obs_order,
        refinement_ratio: Some(r21),
        safety_factor: None,
        extrapolated_scalars_only: None,
    };

    Ok(json!({
        "physics": physics,
        "study": "eme",
        "mode": "eme_slice_refinement",
        "factor": factor,
        "grids": n_lvls.min(3),
        "slice_multipliers": mults,
        "reconstruct_fields": "none",
        "tolerance": tolerance,
        "s21_sq": s21_vals,
        "r_p1": r_p1_vals,
        "max_rel_delta": max_rel_delta,
        "richardson_s21_sq": richardson_s21_sq,
        "converged": converged_bool,
        "worst_relative": max_rel_delta,
        "worst_quantity": worst_quantity,
        "quantities": rows.len(),
        "matching": "index",
        "r_eff": r21,
        "cells": cells_json,
        "mesh_cells": mesh_cells,
        "unknowns": unknowns_json,
        "max_algebraic_residual": max_alg_res,
        "worker_isolated": any_worker,
        "seconds": t0.elapsed().as_secs_f64(),
        "levels": level_reports,
        "rows": rows,
        "spatial_error_estimate": spatial_estimate,
        "note": "EME slice-refinement convergence keeps the 3D simplex mesh fixed, forces reconstruct_fields = \"none\", and compares S21^2 and R_p1 across axial slice multipliers.",
    }))
}
