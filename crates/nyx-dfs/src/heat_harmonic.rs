// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Frequency-domain linear harmonic heat transfer (`heat_harmonic` and `axisymmetric_heat_harmonic`)
//! under `e^{+j omega t}` time convention:
//! `-div(k grad T) + (w_b + j omega rho Cp) T = Q_re + j Q_im`.

use crate::common::{
    axi_weight, cell_tensor_mixed, cell_values_at_nodes_mixed, cell_values_mixed, check_bcs_active_mixed, components,
    domain_prop_or, minmax, plane_tensors_mixed, sample_mixed_gradients_at_nodes, validate_axisymmetric_mixed,
    validate_curved_tets_mixed,
};
use crate::complex_scalar::{
    assemble_complex_boundary_load_mixed, assemble_complex_boundary_mass_mixed, assemble_complex_helmholtz_mixed,
    assemble_complex_source_mixed, solve_complex_direct_checked,
};
use crate::diag::DfsDiag;
use crate::problem::{BcKind, Problem, Study};
use femcore::fem_mixed::{
    lagrange_nloc, lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::fields::{node_average_mixed, CellFields};
use femcore::linalg::scalar::{Scalar, C64};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::props::TensorKind;
use nyx_physics::{
    cell_fields_of, discretise_mixed, Discretisation, Field, Mesh, Scalar as NyxScalar, Solution, SolveResult,
};
use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::time::Instant;

fn push_real_source_into_rhs(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    axisymmetric: bool,
    sign_im: bool,
    src_vals: &[f64],
    scale: f64,
    rhs: &mut [C64],
) {
    if src_vals.is_empty() || scale == 0.0 {
        return;
    }
    let nc = mixed.n_cells();
    let nv = mixed.n_points();
    let n_dofs = dof_map.n_dofs;
    let base_deg = 2 * dof_map.space.order();
    let factor = if sign_im { C64::new(0.0, scale) } else { C64::new(scale, 0.0) };

    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    for c in 0..nc {
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let deg = if iso.curved || axisymmetric { (base_deg + 4).max(8) } else { base_deg.max(2) };
        let rule = quad_rule_mixed(ct, deg);
        let cdofs = dof_map.cell_dofs(c);
        let nloc = cdofs.len();
        let nloc_p1 = lagrange_nloc(ct, LagrangeSpace::Order1).min(nloc);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
            let q_val = if src_vals.len() == n_dofs {
                cdofs.iter().zip(&vals).map(|(&gd, &phi)| phi * src_vals[gd]).sum()
            } else if src_vals.len() == nv {
                let cv = mixed.cell(c);
                (0..nloc_p1).map(|a| vals[a] * src_vals[cv[a] as usize]).sum()
            } else if src_vals.len() == nc {
                src_vals[c]
            } else {
                src_vals.first().copied().unwrap_or(0.0)
            };
            if q_val == 0.0 {
                continue;
            }
            let w = factor * (q_val * wq * jac_k.det.abs() * axi_weight(jac_k.x, axisymmetric));
            for (a, &gd) in cdofs.iter().enumerate() {
                rhs[gd] += w * vals[a];
            }
        }
    }
}

fn push_cell_nodes_source_into_rhs(
    mixed: &MixedDiscretisation,
    dof_map: &MixedLagrangeDofMap,
    axisymmetric: bool,
    cell_nodes: &[f64],
    rhs: &mut [C64],
) {
    let nc = mixed.n_cells();
    let stride = mixed.max_lagrange_nloc(dof_map.space);
    if cell_nodes.len() != nc * stride {
        return;
    }
    let base_deg = 2 * dof_map.space.order();
    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    for c in 0..nc {
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let deg = if iso.curved || axisymmetric { (base_deg + 4).max(8) } else { base_deg.max(2) };
        let rule = quad_rule_mixed(ct, deg);
        let cdofs = dof_map.cell_dofs(c);
        let nloc = cdofs.len();
        let row = &cell_nodes[c * stride..(c + 1) * stride];
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
            let q_val: f64 = vals[..nloc].iter().zip(&row[..nloc]).map(|(&phi, &v)| phi * v).sum();
            if q_val == 0.0 {
                continue;
            }
            let w = C64::from_f64(q_val * wq * jac_k.det.abs() * axi_weight(jac_k.x, axisymmetric));
            for (a, &gd) in cdofs.iter().enumerate() {
                rhs[gd] += w * vals[a];
            }
        }
    }
}

/// Solves `Study::HeatHarmonic` or `Study::AxisymmetricHeatHarmonic` on a [`Discretisation`].
pub fn solve_heat_harmonic(mesh: &Discretisation, spec: &Problem) -> Result<SolveResult, String> {
    let cm = Mesh::from_solver_mesh(mesh).map_err(|e| e.to_string())?;
    solve_heat_harmonic_mixed(&cm, spec)
}

/// Solves `Study::HeatHarmonic` or `Study::AxisymmetricHeatHarmonic` on any 2D/3D/axisymmetric [`Mesh`].
pub fn solve_heat_harmonic_mixed(mesh: &Mesh, spec: &Problem) -> Result<SolveResult, String> {
    let freq = match &spec.study {
        Study::HeatHarmonic { freq } => *freq,
        Study::AxisymmetricHeatHarmonic { freq } => *freq,
        other => {
            return Err(format!(
                "solve_heat_harmonic_mixed requires heat_harmonic or axisymmetric_heat_harmonic study, got '{}'",
                other.kind()
            ));
        }
    };
    if !freq.is_finite() || freq < 0.0 {
        return Err(format!("heat_harmonic frequency 'freq' must be finite and >= 0, got {freq}"));
    }
    let axisymmetric = spec.study.is_axisymmetric();
    let omega = 2.0 * PI * freq;

    let t0 = Instant::now();
    let order = spec.order;
    let mixed = discretise_mixed(mesh).map_err(|e| e.to_string())?;
    validate_curved_tets_mixed(&mixed)?;
    if axisymmetric {
        validate_axisymmetric_mixed(&mixed)?;
    }
    let dim = mixed.dim;
    let nc = mixed.n_cells();
    let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let dof_map = MixedLagrangeDofMap::new(&mixed, space);

    check_bcs_active_mixed(&mixed, &spec.bcs, &[])?;

    let k_raw = cell_tensor_mixed(&spec.materials, &mixed, TensorKind::Conductivity, None)?;
    let k_tensor = plane_tensors_mixed(&mixed, k_raw);
    for (c, kc) in k_tensor.iter().enumerate() {
        for i in 0..dim {
            if !kc[i][i].is_finite() || kc[i][i] <= 0.0 {
                return Err(format!(
                    "domain {} has non-positive thermal conductivity k[{i}][{i}] = {}",
                    mixed.cell_labels[c], kc[i][i]
                ));
            }
        }
    }

    let rho = if omega > 0.0 {
        cell_values_mixed(&spec.materials, &mixed, "rho", None)?
    } else {
        cell_values_mixed(&spec.materials, &mixed, "rho", Some(0.0))?
    };
    let cp = if omega > 0.0 {
        cell_values_mixed(&spec.materials, &mixed, "Cp", None)?
    } else {
        cell_values_mixed(&spec.materials, &mixed, "Cp", Some(0.0))?
    };
    if omega > 0.0 {
        for c in 0..nc {
            if !rho[c].is_finite() || rho[c] <= 0.0 || !cp[c].is_finite() || cp[c] <= 0.0 {
                return Err(format!(
                    "heat_harmonic with freq > 0 requires positive rho and Cp on domain {} (got rho={}, Cp={})",
                    mixed.cell_labels[c], rho[c], cp[c]
                ));
            }
        }
    }
    let omega_rho_cp: Vec<f64> = (0..nc).map(|c| omega * rho[c] * cp[c]).collect();

    let wb: Vec<f64> = {
        let mut out = Vec::with_capacity(nc);
        let mut any_neg = None;
        for c in 0..nc {
            let dom = mixed.cell_labels[c];
            let w = domain_prop_or(&spec.materials, dom, "w_b", "perfusion", spec.perfusion);
            if !w.is_finite() || w < 0.0 {
                any_neg = Some((dom, w));
                break;
            }
            out.push(w);
        }
        if let Some((dom, w)) = any_neg {
            return Err(format!("domain {dom} blood perfusion w_b = {w} must be >= 0"));
        }
        out
    };
    let any_wb = wb.iter().any(|&w| w > 0.0);

    let q_re = cell_values_mixed(&spec.materials, &mixed, "Q", Some(0.0))?;
    let q_im = cell_values_mixed(&spec.materials, &mixed, "Q_im", Some(0.0))?;

    let mut a = assemble_complex_helmholtz_mixed(
        &mixed,
        &dof_map,
        Some(&k_tensor),
        &[],
        &wb,
        &omega_rho_cp,
        axisymmetric,
        false,
    );
    let mut rhs = assemble_complex_source_mixed(&mixed, &dof_map, &q_re, &q_im, axisymmetric);

    if let Some(ref cn) = spec.heat_source_cell_nodes {
        push_cell_nodes_source_into_rhs(&mixed, &dof_map, axisymmetric, cn, &mut rhs);
    } else if let Some(ref hs) = spec.heat_source {
        push_real_source_into_rhs(&mixed, &dof_map, axisymmetric, false, hs, 1.0, &mut rhs);
    }
    for (hs, scale) in &spec.heat_source_extra {
        push_real_source_into_rhs(&mixed, &dof_map, axisymmetric, false, hs, *scale, &mut rhs);
    }
    if let Some(ref hsi) = spec.heat_source_im {
        push_real_source_into_rhs(&mixed, &dof_map, axisymmetric, true, hsi, 1.0, &mut rhs);
    }

    let mut t_fix: BTreeMap<i32, f64> = BTreeMap::new();
    let mut has_conv = false;
    for bc in &spec.bcs {
        match &bc.kind {
            BcKind::Temperature(val) => {
                for &lab in &bc.labels {
                    t_fix.insert(lab, *val);
                }
            }
            BcKind::Flux(q0) => {
                if *q0 != 0.0 {
                    let b_flux = assemble_complex_boundary_load_mixed(
                        &mixed,
                        &dof_map,
                        &bc.labels,
                        C64::from_f64(*q0),
                        axisymmetric,
                    );
                    for (r, &b) in rhs.iter_mut().zip(&b_flux) {
                        *r += b;
                    }
                }
            }
            BcKind::Convection { h, text } => {
                if *h < 0.0 {
                    return Err(format!("convection heat transfer coefficient h = {h} must be >= 0"));
                }
                if *h > 0.0 {
                    has_conv = true;
                    let m_conv = assemble_complex_boundary_mass_mixed(
                        &mixed,
                        &dof_map,
                        &bc.labels,
                        C64::from_f64(*h),
                        axisymmetric,
                    );
                    a = a.add_scaled(&m_conv, C64::ONE);
                    if *text != 0.0 {
                        let b_conv = assemble_complex_boundary_load_mixed(
                            &mixed,
                            &dof_map,
                            &bc.labels,
                            C64::from_f64(*h * *text),
                            axisymmetric,
                        );
                        for (r, &b) in rhs.iter_mut().zip(&b_conv) {
                            *r += b;
                        }
                    }
                }
            }
            other => {
                return Err(format!("'{}' is not a harmonic heat-transfer boundary condition", other.name()));
            }
        }
    }

    let (fixed, fixed_re) = dof_map.dirichlet_constraints(&mixed, &t_fix);
    let fixed_c: Vec<C64> = fixed_re.into_iter().map(C64::from_f64).collect();
    if fixed.is_empty() && omega == 0.0 && !has_conv && !any_wb {
        return Err("heat_harmonic at freq = 0 Hz needs a fixed-temperature, convection, or perfusion sink".into());
    }

    let (sols, chk, n_free) = solve_complex_direct_checked(&a, &[rhs.clone()], &fixed, &[fixed_c])?;
    let t_sol = &sols[0];
    let mut diag = DfsDiag::new(chk.solver_kind);
    diag.absorb_direct(&chk);
    let log = vec![format!(
        "{} ({n_free} free dofs, freq = {freq:.6e} Hz, eps_alg = {:.2e})",
        spec.study.kind(),
        chk.algebraic_residual
    )];

    let n = dof_map.n_dofs;
    let t_re: Vec<f64> = t_sol.iter().map(|z| z.re).collect();
    let t_im: Vec<f64> = t_sol.iter().map(|z| z.im).collect();
    let t_mag: Vec<f64> = t_sol.iter().map(|z| z.norm()).collect();

    let scale_neg = vec![-1.0; nc];
    let q_re_cell = sample_mixed_gradients_at_nodes(&mixed, &dof_map, &t_re, Some(&k_tensor), &scale_neg);
    let q_im_cell = sample_mixed_gradients_at_nodes(&mixed, &dof_map, &t_im, Some(&k_tensor), &scale_neg);
    let q_re_nodal = node_average_mixed(&mixed, &q_re_cell, dim, space);
    let q_im_nodal = node_average_mixed(&mixed, &q_im_cell, dim, space);
    let q_re_comp = components(&q_re_nodal, dim);
    let q_im_comp = components(&q_im_nodal, dim);
    let names = femcore::section::component_names(dim);

    // Compute exact energy-balance integrals at Gauss points:
    //   grad_T_k_grad_T = int (grad T* . k grad T) w dV
    //   re_q_t = Re(rhs . T^*) + sum_{Dirichlet flux balance}
    let mut grad_t_k_grad_t = 0.0_f64;
    let mut vol_total = 0.0_f64;
    let mut k_iso_sum = 0.0_f64;
    let mut rho_cp_sum = 0.0_f64;
    {
        let mut vals = Vec::new();
        let mut dxi = Vec::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for c in 0..nc {
            let ct = mixed.cell_type(c);
            let iso = IsoparametricCell::from_mesh(&mixed, c);
            let deg = if iso.curved || axisymmetric {
                (2 * dof_map.space.order() + 4).max(8)
            } else {
                (2 * dof_map.space.order()).max(2)
            };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(c);
            let kc = &k_tensor[c];
            let k_trace_mean = (0..dim).map(|i| kc[i][i]).sum::<f64>() / (dim as f64);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
                let w = wq * jac_k.det.abs() * axi_weight(jac_k.x, axisymmetric);
                vol_total += w;
                k_iso_sum += w * k_trace_mean;
                rho_cp_sum += w * rho[c] * cp[c];
                let mut g_re = [0.0; 3];
                let mut g_im = [0.0; 3];
                for (a_idx, &gd) in cdofs.iter().enumerate() {
                    let g = jac_k.map_grad(dxi[a_idx]);
                    let zv = t_sol[gd];
                    for k_ax in 0..dim {
                        g_re[k_ax] += zv.re * g[k_ax];
                        g_im[k_ax] += zv.im * g[k_ax];
                    }
                }
                for i in 0..dim {
                    for j in 0..dim {
                        grad_t_k_grad_t += w * kc[i][j] * (g_re[i] * g_re[j] + g_im[i] * g_im[j]);
                    }
                }
            }
        }
    }

    let rhs_t_dot: C64 = rhs.iter().zip(t_sol).map(|(&r, &t)| r * t.conj()).sum();
    let max_t_mag = minmax(&t_mag).1;

    let fields = vec![
        Field::scalar("Re T", "K", t_re.clone()),
        Field::scalar("Im T", "K", t_im.clone()),
        Field::scalar("|T|", "K", t_mag),
        Field::vector("Re q", "W/m^2", names, &q_re_comp),
        Field::vector("Im q", "W/m^2", names, &q_im_comp),
    ];
    let cell_fields = if spec.compute_cell_fields {
        let t_cell_re = cell_values_at_nodes_mixed(&mixed, &dof_map, &t_re);
        let t_cell_im = cell_values_at_nodes_mixed(&mixed, &dof_map, &t_im);
        let mut cf = CellFields::new_mixed(&mixed, order);
        cf.push_complex("T", "K", t_cell_re, t_cell_im);
        let comp_q_re = components(&q_re_cell, dim);
        let comp_q_im = components(&q_im_cell, dim);
        for (idx, ax) in names.iter().enumerate().take(dim) {
            cf.push_complex(format!("q{ax}"), "W/m^2", comp_q_re[idx].clone(), comp_q_im[idx].clone());
        }
        cell_fields_of(&cf)
    } else {
        Vec::new()
    };

    let mut scalars = vec![
        ("freq (Hz)".into(), NyxScalar::Num(freq)),
        ("max |T| (K)".into(), NyxScalar::Num(max_t_mag)),
        ("grad_T_k_grad_T (W K)".into(), NyxScalar::Num(grad_t_k_grad_t)),
        ("Re int(Q* T) (W K)".into(), NyxScalar::Num(rhs_t_dot.re)),
    ];
    if omega > 0.0 && vol_total > 0.0 && rho_cp_sum > 0.0 {
        let k_mean = k_iso_sum / vol_total;
        let rc_mean = rho_cp_sum / vol_total;
        let l_th = (2.0 * k_mean / (omega * rc_mean)).sqrt();
        scalars.push(("thermal diffusion length l_th (m)".into(), NyxScalar::Num(l_th)));
    }

    let (diagnostics, error_budget) = diag.finish();
    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order: order as u8,
        dim: dim as u8,
        solutions: vec![Solution {
            label: format!("{} (f = {freq:.4e} Hz)", spec.study.kind()),
            fields,
            cell_fields,
            value: Some(freq),
            ..Default::default()
        }],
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
