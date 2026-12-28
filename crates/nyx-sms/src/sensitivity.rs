// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Discrete adjoint and eigenvalue sensitivities for `nyx-sms` (ADR 142):
//!
//! * `static`: exact discrete compliance sensitivity (`f^T u`, self-adjoint `-u^T dK/dp u + 2 df/dp^T u`
//!   via `femcore::linalg::opt::adjoint_gradient` and cached Cholesky solves) with respect to CAD shape
//!   parameters (`ParamVar`), isotropic elastic moduli (`MaterialScalar`), and Helmholtz-filtered SIMP/RAMP
//!   stiffness topology densities (`TopologyDensity`).
//! * `eigenfrequency`, `modes` (2D elastic waveguide), and `axisymmetric_eigenfrequency`: exact modal
//!   eigenfrequency `Re(f)` and quality-factor `Q` sensitivities via `femcore::linalg::sens::{eigenvalue_derivative,
//!   left_eigenvector, match_modes}` across real symmetric, PML complex-symmetric, and Floquet-reduced pencils.

use crate::cross_section::{assemble_cross_section, solve_cross_section_modes, CrossSection};
use crate::hp_piezo::assemble_piezo_hp_for_sens;
use crate::hp_solid::assemble_solid_hp_for_sens;
use crate::piezo::{
    piezo_complex_equilibrated_scaling, solve_piezo_eigen_modes, solve_piezo_real_schur, solve_static_with_adjoint_rhs,
    PiezoModeSolved,
};
use crate::piezo_asm::{assemble_piezo_eigen_simplex, assemble_piezo_static_simplex, sub_csr, PiezoEigenAssembly};
use crate::piezo_driven::{assemble_piezo_driven, run_piezo_driven_core, PiezoDrivenAssembly};
use crate::problem::{decode, Problem, Study};
use crate::solid::{assemble_solid, assemble_static, b_matrix, cell_rho, d_matrix, dof_layout, setup};
use crate::Sms;
use femcore::fem::{assemble_mass, free_dofs, geometry, shape_gradients, RefElement};
use femcore::hp::assemble::{hp_cell_elastic_complex_dots, hp_cell_elastic_strain_dots};
use femcore::linalg::csr::{c, CCoo, CCsr, RCsr as Csr, C};
use femcore::linalg::direct::Definiteness;
use femcore::linalg::driver::{eigs_sym, DirectSolver, EigOpts};
use femcore::linalg::equilibrate::scale_symmetric;
use femcore::linalg::nep::NonlinearEigenProblem;
use femcore::linalg::opt::adjoint_gradient;
use femcore::linalg::prom::y_to_z_and_s_checked;
use femcore::linalg::sens::{
    biorthogonalize_cluster, degenerate_eigenvalue_derivative, detect_degenerate_cluster, eigenvalue_derivative,
    invert_small_c64, left_eigenvector, match_modes, nonlinear_eigenvalue_derivative, rotated_cluster_cell_derivatives,
};
use femcore::material::{Stiffness, Tensor, M6};
use femcore::topology::{displace_mesh, displace_simplex_mesh, ramp_interpolate, simp_interpolate};
use nyx_physics::{
    check_mesh, validate_spec, Ctx, DesignParam, Discretisation, Error, EvaluatedTopologyParam, Mesh,
    MixedDiscretisation, Physics, ProblemSpec, SensitivityObjective, SensitivityReport, SensitivityRequest,
    TrackedModeBasis,
};
use std::collections::BTreeMap;
use std::f64::consts::PI;

/// Evaluates `Sms::sensitivity` on `mesh`.
pub fn compute_sensitivity(
    physics: &Sms,
    mesh: &Mesh,
    spec: &ProblemSpec,
    ctx: &mut Ctx,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    req.validate_finite()?;
    validate_spec(physics, spec)?;
    physics.validate(spec, mesh)?;
    check_mesh(mesh)?;
    ctx.check()?;

    let base_problem = decode(spec, ctx)?;

    if base_problem.order >= 3 {
        if mesh.dim() != 3 {
            return Err(Error::Unsupported(format!(
                "sms order={} sensitivity supports 3D meshes only, got {}D",
                base_problem.order,
                mesh.dim()
            )));
        }
        return match base_problem.study {
            Study::Static if base_problem.uses_piezoelectric() => {
                piezo_static_hp_sensitivity(mesh, ctx, &base_problem, req)
            }
            Study::Static => static_hp_sensitivity(mesh, ctx, &base_problem, req),
            Study::Eigenfrequency { .. } if base_problem.uses_piezoelectric() => {
                piezo_eigen_hp_sensitivity(mesh, ctx, &base_problem, req)
            }
            Study::Eigenfrequency { .. } => eigen_solid_hp_sensitivity(mesh, ctx, &base_problem, req),
            ref other => Err(Error::Unsupported(format!(
                "sms study '{}' does not support order={} sensitivities (supported: static, eigenfrequency in 3D)",
                other.kind(),
                base_problem.order
            ))),
        };
    }

    match base_problem.study {
        Study::Static if base_problem.uses_piezoelectric() => piezo_static_sensitivity(mesh, ctx, &base_problem, req),
        Study::Static => static_sensitivity(mesh, ctx, &base_problem, req),
        Study::AxisymmetricStatic => {
            Err(Error::Unsupported("adjoint sensitivity is not yet supported for 'axisymmetric_static'".into()))
        }
        Study::Eigenfrequency { .. } if base_problem.uses_piezoelectric() => {
            piezo_eigen_sensitivity(mesh, ctx, &base_problem, req)
        }
        Study::Eigenfrequency { .. } => eigen_solid_sensitivity(mesh, ctx, &base_problem, req),
        Study::Driven { .. } => piezo_driven_sensitivity(mesh, ctx, &base_problem, req),
        Study::Modes { wavevector, .. } => {
            cross_section_sensitivity(mesh, ctx, &base_problem, req, CrossSection::Waveguide(wavevector))
        }
        Study::AxisymmetricEigenfrequency { azimuthal_order, .. } => {
            cross_section_sensitivity(mesh, ctx, &base_problem, req, CrossSection::Axisymmetric(azimuthal_order as f64))
        }
    }
}

fn build_topology_states_mixed(
    mixed: &MixedDiscretisation,
    ctx: &Ctx,
    req: &SensitivityRequest,
) -> Result<BTreeMap<usize, EvaluatedTopologyParam>, Error> {
    let mut out = BTreeMap::new();
    for (idx, param) in req.params.iter().enumerate() {
        if let DesignParam::TopologyDensity { domain, filter_radius, beta, eta, initial_density, densities, .. } = param
        {
            let dom_labels = ctx.resolver.domains(domain)?;
            if dom_labels.is_empty() {
                return Err(Error::invalid(format!("TopologyDensity domain '{domain}' resolved to zero mesh domains")));
            }
            let cached = req.topology_filters.get(&idx);
            let st = EvaluatedTopologyParam::build_mixed(
                mixed,
                &dom_labels,
                *filter_radius,
                *beta,
                *eta,
                *initial_density,
                densities,
                cached,
            )?;
            out.insert(idx, st);
        }
    }
    Ok(out)
}

fn build_topology_states(
    simplex: &Discretisation,
    ctx: &Ctx,
    req: &SensitivityRequest,
) -> Result<BTreeMap<usize, EvaluatedTopologyParam>, Error> {
    let mut out = BTreeMap::new();
    for (idx, param) in req.params.iter().enumerate() {
        if let DesignParam::TopologyDensity { domain, filter_radius, beta, eta, initial_density, densities, .. } = param
        {
            let dom_labels = ctx.resolver.domains(domain)?;
            if dom_labels.is_empty() {
                return Err(Error::invalid(format!("TopologyDensity domain '{domain}' resolved to zero mesh domains")));
            }
            let cached = req.topology_filters.get(&idx);
            let st = EvaluatedTopologyParam::build(
                simplex,
                &dom_labels,
                *filter_radius,
                *beta,
                *eta,
                *initial_density,
                densities,
                cached,
            )?;
            out.insert(idx, st);
        }
    }
    Ok(out)
}

#[inline]
fn eval_scalar_interp(rho_bar: f64, val_min: f64, val_max: f64, simp_penalty: f64, ramp_q: Option<f64>) -> (f64, f64) {
    match ramp_q {
        Some(q) => ramp_interpolate(rho_bar, val_min, val_max, q),
        None => simp_interpolate(rho_bar, val_min, val_max, simp_penalty),
    }
}

fn scale_m6(m: &M6, s: f64) -> M6 {
    let mut out = [[0.0; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            out[i][j] = s * m[i][j];
        }
    }
    out
}

/// Elementwise unscaled elastic strain energy bilinear form `u_c^T K_c(base_c6[c]) v_c`.
fn cell_elastic_strain_dots(
    mesh: &Discretisation,
    order: usize,
    plane: crate::problem::Plane,
    thickness: f64,
    base_c6: &[M6],
    u: &[f64],
    v: &[f64],
    cells: &[usize],
) -> Vec<f64> {
    let d = mesh.dim;
    let re = RefElement::new(d, order, if order > 1 { 2 * (order - 1) } else { 1 });
    let geo = geometry(mesh);
    let nloc = re.nloc;
    let nd = d * nloc;
    let ns = if d == 2 { 3 } else { 6 };
    let thk = if d == 2 { thickness } else { 1.0 };
    const CHUNK: usize = 256;
    let parts = femcore::par::map_chunks(cells, CHUNK, |slice| {
        let mut out = Vec::with_capacity(slice.len());
        let (mut scratch, mut full) = (Vec::new(), Vec::new());
        let mut grad = vec![0.0; nloc * d];
        let mut b = vec![0.0; ns * nd];
        let mut eu = [0.0; 6];
        let mut ev = [0.0; 6];
        for &c in slice {
            let dm = d_matrix(&base_c6[c], d, plane);
            dof_layout(mesh, order, c, &mut scratch, &mut full);
            let mut acc = 0.0;
            for q in 0..re.w.len() {
                shape_gradients(&re, &geo, c, q, &mut grad);
                b_matrix(&grad, nloc, d, &mut b);
                for s in 0..ns {
                    let mut su = 0.0;
                    let mut sv = 0.0;
                    for j in 0..nd {
                        let b_sj = b[s * nd + j];
                        su += b_sj * u[full[j]];
                        sv += b_sj * v[full[j]];
                    }
                    eu[s] = su;
                    ev[s] = sv;
                }
                let mut quad_q = 0.0;
                for s in 0..ns {
                    for t in 0..ns {
                        quad_q += eu[s] * dm[s * ns + t] * ev[t];
                    }
                }
                acc += re.w[q] * quad_q;
            }
            out.push(geo.vol[c] * thk * acc);
        }
        out
    });
    parts.into_iter().flatten().collect()
}

/// Elementwise complex elastic bilinear form `y_c^H K_c(base_c6[c]) x_c` and mass `y_c^H M_c(base_rho[c]) x_c`.
fn cell_complex_modal_dots(
    mesh: &Discretisation,
    order: usize,
    plane: crate::problem::Plane,
    thickness: f64,
    base_c6: &[M6],
    base_rho: &[f64],
    y_full: &[C],
    x_full: &[C],
    cells: &[usize],
) -> Vec<(C, C)> {
    let d = mesh.dim;
    let re_k = RefElement::new(d, order, if order > 1 { 2 * (order - 1) } else { 1 });
    let re_m = RefElement::new(d, order, 2 * order);
    let geo = geometry(mesh);
    let nloc = re_k.nloc;
    let nd = d * nloc;
    let ns = if d == 2 { 3 } else { 6 };
    let thk = if d == 2 { thickness } else { 1.0 };
    const CHUNK: usize = 256;
    let parts = femcore::par::map_chunks(cells, CHUNK, |slice| {
        let mut out = Vec::with_capacity(slice.len());
        let (mut scratch, mut full) = (Vec::new(), Vec::new());
        let mut grad = vec![0.0; nloc * d];
        let mut b = vec![0.0; ns * nd];
        let mut ey = [c(0.0, 0.0); 6];
        let mut ex = [c(0.0, 0.0); 6];
        for &ci in slice {
            let dm = d_matrix(&base_c6[ci], d, plane);
            dof_layout(mesh, order, ci, &mut scratch, &mut full);
            let mut k_acc = c(0.0, 0.0);
            for q in 0..re_k.w.len() {
                shape_gradients(&re_k, &geo, ci, q, &mut grad);
                b_matrix(&grad, nloc, d, &mut b);
                for s in 0..ns {
                    let mut sy = c(0.0, 0.0);
                    let mut sx = c(0.0, 0.0);
                    for j in 0..nd {
                        let b_sj = b[s * nd + j];
                        sy += y_full[full[j]] * b_sj;
                        sx += x_full[full[j]] * b_sj;
                    }
                    ey[s] = sy;
                    ex[s] = sx;
                }
                let mut quad_q = c(0.0, 0.0);
                for s in 0..ns {
                    for t in 0..ns {
                        quad_q += ey[s].conj() * ex[t] * dm[s * ns + t];
                    }
                }
                k_acc += quad_q * re_k.w[q];
            }
            let mut m_acc = c(0.0, 0.0);
            let n1 = mesh.n_dofs(order);
            for q in 0..re_m.w.len() {
                let mut dot_q = c(0.0, 0.0);
                for comp in 0..d {
                    let mut uq_y = c(0.0, 0.0);
                    let mut uq_x = c(0.0, 0.0);
                    for a in 0..nloc {
                        let na = re_m.n[q][a];
                        let gd = comp * n1 + scratch[a];
                        uq_y += y_full[gd] * na;
                        uq_x += x_full[gd] * na;
                    }
                    dot_q += uq_y.conj() * uq_x;
                }
                m_acc += dot_q * re_m.w[q];
            }
            let vol_t = geo.vol[ci] * thk;
            out.push((k_acc * vol_t, m_acc * (vol_t * base_rho[ci])));
        }
        out
    });
    parts.into_iter().flatten().collect()
}

fn static_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    let SensitivityObjective::Compliance { target } = &req.objective else {
        return Err(Error::Unsupported(format!("sms static supports Compliance objective, got '{:?}'", req.objective)));
    };
    let simplex = nyx_physics::discretise_simplex_only(mesh, "SMS adjoint sensitivity")?;
    let order = base_problem.order;
    let topo_states = build_topology_states(&simplex, ctx, req)?;

    let assemble_with_topo =
        |m_cur: &Discretisation, prob: &Problem| -> Result<(crate::solid::Setup, Csr, Vec<f64>, Vec<M6>), String> {
            let mut st = setup(m_cur, prob)?;
            let base_c6 = st.c6.clone();
            for (idx, param) in req.params.iter().enumerate() {
                if let DesignParam::TopologyDensity { simp_penalty, ramp_q, val_min, val_max, .. } = param {
                    let ts = &topo_states[&idx];
                    for (&c_idx, &rb) in ts.filter.design_cells().iter().zip(&ts.rho_bar) {
                        let (scale, _) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                        st.c6[c_idx] = scale_m6(&base_c6[c_idx], scale);
                    }
                }
            }
            let k = assemble_solid(m_cur, &st.c6, order, prob.plane, prob.thickness);
            let asm = assemble_static(m_cur, prob, &st, k)?;
            Ok((st, asm.k, asm.f, base_c6))
        };

    let (st, k_mat, f_vec, base_c6) = assemble_with_topo(&simplex, base_problem).map_err(Error::from_kernel)?;
    let n = k_mat.nrows();
    let free = free_dofs(n, &st.fixed);
    let mut u_full = vec![0.0; n];
    for (&d, &v) in st.fixed.iter().zip(&st.vals) {
        u_full[d] = v;
    }
    let mut lam_full = vec![0.0; n];

    let comp = if st.vals.iter().all(|&v| v == 0.0) && !free.is_empty() {
        // Homogeneous Dirichlet static compliance `f^T u`: wire `femcore::linalg::opt::adjoint_gradient`
        let kff = k_mat.submatrix(&free, &free);
        let ff: Vec<f64> = free.iter().map(|&gi| f_vec[gi]).collect();
        let (c_val, _, uf) =
            adjoint_gradient(&kff, &ff, &ff, 0, |_, _| Vec::new(), |_| None, Definiteness::PositiveDefinite)
                .map_err(|e| Error::Solver(e.to_string()))?;
        for (a, &gi) in free.iter().enumerate() {
            u_full[gi] = uf[a];
            lam_full[gi] = uf[a];
        }
        c_val
    } else {
        if !free.is_empty() {
            let kff = k_mat.submatrix(&free, &free);
            let kfx = k_mat.submatrix(&free, &st.fixed);
            let kx = kfx.matvec(&st.vals);
            let rhs: Vec<f64> = free.iter().enumerate().map(|(a, &gi)| f_vec[gi] - kx[a]).collect();
            let solver = DirectSolver::new(&kff, true).map_err(Error::from_kernel)?;
            let uf = solver.try_solve(&rhs).map_err(Error::from_kernel)?;
            let gf: Vec<f64> = free.iter().map(|&gi| f_vec[gi]).collect();
            let lf = solver.try_solve(&gf).map_err(Error::from_kernel)?;
            for (a, &gi) in free.iter().enumerate() {
                u_full[gi] = uf[a];
                lam_full[gi] = lf[a];
            }
        }
        f_vec.iter().zip(&u_full).map(|(fi, ui)| fi * ui).sum()
    };

    let mut aux_scalars = BTreeMap::new();
    aux_scalars.insert("compliance".into(), comp);
    let (objective, chain_mult) = match target {
        Some(t) => (0.5 * (comp - t).powi(2), comp - t),
        None => (comp, 1.0),
    };

    let char_len = {
        let (lo, hi) = simplex.bbox();
        (0..simplex.dim).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());
    let mut projected_densities = BTreeMap::new();
    let mut volume_fractions = BTreeMap::new();
    let mut volume_fraction_gradients = BTreeMap::new();

    // For J = f^T u with K_{ff} u_f = f_f - K_{fd} u_d (u_d fixed):
    // d(f^T u)/dp = (df/dp)^T u + lam_f^T (df_f/dp - (dK_{ff}/dp u_f + dK_{fd}/dp u_d))
    //             = (df/dp)^T u + lam_full^T (df/dp - (dK/dp) u_full).
    let contract_static = |kp: &Csr, km: &Csr, fp: &[f64], fm: &[f64], inv_2h: f64| -> f64 {
        let dk = Csr::axpby(inv_2h, kp, -inv_2h, km);
        let dku = dk.matvec(&u_full);
        let mut acc = 0.0;
        for i in 0..n {
            let df_i = (fp[i] - fm[i]) * inv_2h;
            acc += df_i * u_full[i] + lam_full[i] * (df_i - dku[i]);
        }
        chain_mult * acc
    };

    for (idx, param) in req.params.iter().enumerate() {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                if doms.is_empty() {
                    return Err(Error::invalid(format!("region '{region}' resolved to no mesh domains")));
                }
                let p0 = base_problem.materials.get(doms[0], property).ok_or_else(|| {
                    Error::invalid(format!("material property '{property}' not set on region '{region}'"))
                })?;
                let h = 3e-5 * p0.abs().max(1.0);
                let inv_2h = 1.0 / (2.0 * h);
                let mut prob_p = base_problem.clone();
                let mut prob_m = base_problem.clone();
                for &d in &doms {
                    prob_p.materials.domains.entry(d).or_default().insert(property.clone(), p0 + h);
                    prob_m.materials.domains.entry(d).or_default().insert(property.clone(), p0 - h);
                }
                let (st_p, kp, fp, _) = assemble_with_topo(&simplex, &prob_p).map_err(Error::from_kernel)?;
                let (st_m, km, fm, _) = assemble_with_topo(&simplex, &prob_m).map_err(Error::from_kernel)?;
                let load_unchanged =
                    fp.iter().zip(&fm).all(|(a, b)| (a - b).abs() == 0.0) && base_problem.infinite_elements.is_empty();
                let g = if load_unchanged {
                    // Evaluate directly in element strain space `(B u)^T dC (B lam)` so rigid-body
                    // displacements cancel identically before constitutive differentiation.
                    let all_cells: Vec<usize> = (0..simplex.n_cells()).collect();
                    let dc6: Vec<M6> = st_p
                        .c6
                        .iter()
                        .zip(&st_m.c6)
                        .map(|(cp, cm)| {
                            let mut d6 = [[0.0; 6]; 6];
                            for r in 0..6 {
                                for c_i in 0..6 {
                                    d6[r][c_i] = (cp[r][c_i] - cm[r][c_i]) * inv_2h;
                                }
                            }
                            d6
                        })
                        .collect();
                    let edots = cell_elastic_strain_dots(
                        &simplex,
                        order,
                        base_problem.plane,
                        base_problem.thickness,
                        &dc6,
                        &lam_full,
                        &u_full,
                        &all_cells,
                    );
                    -chain_mult * edots.iter().sum::<f64>()
                } else {
                    contract_static(&kp, &km, &fp, &fm, inv_2h)
                };
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_simplex_mesh(&simplex, h, vel).map_err(Error::from_kernel)?;
                let mm = displace_simplex_mesh(&simplex, -h, vel).map_err(Error::from_kernel)?;
                let (_, kp, fp, _) = assemble_with_topo(&mp, base_problem).map_err(Error::from_kernel)?;
                let (_, km, fm, _) = assemble_with_topo(&mm, base_problem).map_err(Error::from_kernel)?;
                let g = contract_static(&kp, &km, &fp, &fm, 1.0 / (2.0 * h));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { simp_penalty, ramp_q, val_min, val_max, .. } => {
                let ts = &topo_states[&idx];
                let dcells = ts.filter.design_cells();
                let edots = cell_elastic_strain_dots(
                    &simplex,
                    order,
                    base_problem.plane,
                    base_problem.thickness,
                    &base_c6,
                    &lam_full,
                    &u_full,
                    dcells,
                );
                let dj_dbar: Vec<f64> = ts
                    .rho_bar
                    .iter()
                    .zip(&edots)
                    .map(|(&rb, &edot)| {
                        let (_, dw) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                        chain_mult * (-dw * edot)
                    })
                    .collect();
                let g_rho = ts.pullback(&dj_dbar)?;
                let (vf, vf_grad) = ts.volume_fraction_and_grad()?;
                aux_scalars.insert(format!("volume_fraction_{idx}"), vf);
                projected_densities.insert(idx, ts.rho_bar.clone());
                volume_fractions.insert(idx, vf);
                volume_fraction_gradients.insert(idx, vf_grad);
                flat_gradient.extend_from_slice(&g_rho);
                gradients.push(g_rho);
            }
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities,
        volume_fractions,
        volume_fraction_gradients,
        mode_basis: None,
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}

/// Converts `(f, df/dp)` in complex Hz into objective value and scalar derivative `dJ/dp`.
fn eval_freq_or_q_objective(obj: &SensitivityObjective, f_hz: C) -> Result<(f64, C, BTreeMap<String, f64>), Error> {
    let mut scalars = BTreeMap::new();
    scalars.insert("f_re_hz".into(), f_hz.re);
    scalars.insert("f_im_hz".into(), f_hz.im);
    match obj {
        SensitivityObjective::Eigenfrequency { target_hz, scale_hz, .. } => match target_hz {
            None => Ok((f_hz.re, c(1.0, 0.0), scalars)),
            Some(ft) => {
                let sc = scale_hz.unwrap_or_else(|| ft.abs().max(1.0));
                let diff = (f_hz.re - ft) / sc;
                Ok((0.5 * diff * diff, c(diff / sc, 0.0), scalars))
            }
        },
        SensitivityObjective::QualityFactor { inverse, .. } => {
            let re = f_hz.re;
            let im = f_hz.im.abs();
            let sgn_im = if f_hz.im >= 0.0 { 1.0 } else { -1.0 };
            if *inverse {
                let inv_q = 2.0 * im / re.abs().max(1e-30);
                scalars.insert("inv_q".into(), inv_q);
                let sgn_re = if re >= 0.0 { 1.0 } else { -1.0 };
                let d_re = -2.0 * im * sgn_re / (re * re).max(1e-30);
                let d_im = 2.0 * sgn_im / re.abs().max(1e-30);
                Ok((inv_q, c(d_re, d_im), scalars))
            } else {
                if im <= 1e-30 * re.abs() {
                    return Err(Error::invalid(
                        "QualityFactor sensitivity requires a lossy/PML mode with non-zero Im(f) (or set inverse = true)",
                    ));
                }
                let q = re.abs() / (2.0 * im);
                scalars.insert("Q".into(), q);
                let sgn_re = if re >= 0.0 { 1.0 } else { -1.0 };
                let d_re = sgn_re / (2.0 * im);
                let d_im = -re.abs() * sgn_im / (2.0 * im * im);
                Ok((q, c(d_re, d_im), scalars))
            }
        }
        other => Err(Error::Unsupported(format!(
            "sms modal sensitivity supports Eigenfrequency and QualityFactor, got '{other:?}'"
        ))),
    }
}

fn target_mode_index(obj: &SensitivityObjective) -> usize {
    match obj {
        SensitivityObjective::Eigenfrequency { mode, .. } | SensitivityObjective::QualityFactor { mode, .. } => *mode,
        _ => 0,
    }
}

/// Evaluates directional objective derivative `g_k` across all `m` sorted branches of a degenerate cluster,
/// storing `degenerate_split_{param_idx}_{k}` in `aux_scalars` and returning the `rank`-th branch slope.
fn select_degenerate_branch(
    dir_dlam: &[C],
    rank: usize,
    dlam_to_df: C,
    df_weight: C,
    param_idx: usize,
    aux_scalars: &mut BTreeMap<String, f64>,
) -> f64 {
    let mut g_sel = 0.0_f64;
    for (k, &dlam) in dir_dlam.iter().enumerate() {
        let df = dlam * dlam_to_df;
        let gk = df_weight.re * df.re + df_weight.im * df.im;
        aux_scalars.insert(format!("degenerate_split_{param_idx}_{k}"), gk);
        if k == rank {
            g_sel = gk;
        }
    }
    g_sel
}

fn eigen_solid_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    let Study::Eigenfrequency { n_modes, f_search } = base_problem.study else {
        return Err(Error::invalid("expected Eigenfrequency study"));
    };
    if base_problem.materials.has_pml() || !base_problem.periodic.is_empty() {
        return Err(Error::Unsupported(
            "3D/2D solid eigenfrequency sensitivity with PML or periodic BCs is supported on cross_section ('modes' / 'axisymmetric_eigenfrequency') studies"
                .into(),
        ));
    }

    let simplex = nyx_physics::discretise_simplex_only(mesh, "SMS adjoint sensitivity")?;
    let order = base_problem.order;
    let d = simplex.dim;
    let thk = if d == 2 { base_problem.thickness } else { 1.0 };
    let topo_states = build_topology_states(&simplex, ctx, req)?;

    let assemble_km =
        |m_cur: &Discretisation, prob: &Problem| -> Result<(Vec<usize>, Csr, Csr, Vec<M6>, Vec<f64>), String> {
            let mut st = setup(m_cur, prob)?;
            let base_c6 = st.c6.clone();
            let base_rho = cell_rho(&prob.materials, m_cur, &prob.inactive)?;
            let mut rho = base_rho.clone();
            for (idx, param) in req.params.iter().enumerate() {
                if let DesignParam::TopologyDensity { simp_penalty, ramp_q, val_min, val_max, .. } = param {
                    let ts = &topo_states[&idx];
                    for (&c_idx, &rb) in ts.filter.design_cells().iter().zip(&ts.rho_bar) {
                        let (k_scale, _) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                        let (m_scale, _) = simp_interpolate(rb, (*val_min).max(1e-6), *val_max, 1.0);
                        st.c6[c_idx] = scale_m6(&base_c6[c_idx], k_scale);
                        rho[c_idx] = base_rho[c_idx] * m_scale;
                    }
                }
            }
            let k = assemble_solid(m_cur, &st.c6, order, prob.plane, prob.thickness);
            let rho_t: Vec<f64> = rho.iter().map(|&r| r * thk).collect();
            let m1 = assemble_mass(m_cur, order, &rho_t);
            let blocks: Vec<&Csr> = (0..d).map(|_| &m1).collect();
            let m = Csr::block_diag(&blocks);
            let free = free_dofs(k.nrows(), &st.fixed);
            Ok((free, k, m, base_c6, base_rho))
        };

    let (free, k_full, m_full, base_c6, base_rho) = assemble_km(&simplex, base_problem).map_err(Error::from_kernel)?;
    let mode_idx = target_mode_index(&req.objective);
    let ask_modes = n_modes.max(mode_idx + 1);
    if ask_modes + 1 >= free.len() {
        return Err(Error::invalid("requested mode count exceeds free degrees of freedom"));
    }
    let kff = k_full.submatrix(&free, &free);
    let mff = m_full.submatrix(&free, &free);
    let sigma = if f_search > 0.0 { (2.0 * PI * f_search).powi(2) } else { -1.0 };
    let pairs = eigs_sym(&kff, &mff, sigma, ask_modes, &EigOpts::default(), None).map_err(Error::from_kernel)?;

    let mut order_idx: Vec<usize> = (0..pairs.values.len()).collect();
    order_idx.sort_by(|&a, &b| pairs.values[a].total_cmp(&pairs.values[b]));
    let mut evals: Vec<C> = order_idx.iter().map(|&i| c(pairs.values[i], 0.0)).collect();
    let mut evecs: Vec<Vec<C>> =
        order_idx.iter().map(|&i| pairs.vectors[i].iter().map(|&v| c(v, 0.0)).collect()).collect();

    let mf_c = mff.to_complex();
    if let Some(ref ref_basis) = req.reference_modes {
        if ref_basis.eigenvectors.len() == evecs.len()
            && ref_basis.eigenvectors.first().is_some_and(|v| v.len() == free.len())
        {
            let matched = match_modes(&ref_basis.eigenvectors, &evecs, Some(&mf_c), 0.1, 0.05);
            let old_evals = evals.clone();
            let old_evecs = evecs.clone();
            for (old_k, &new_j) in matched.assignment.iter().enumerate() {
                evals[old_k] = old_evals[new_j];
                evecs[old_k] = old_evecs[new_j].clone();
            }
        }
    }

    if mode_idx >= evals.len() {
        return Err(Error::invalid(format!("requested mode {mode_idx} not found (converged {} modes)", evals.len())));
    }
    let lambda = evals[mode_idx];
    let x_free = &evecs[mode_idx];
    let y_free = x_free.clone(); // Real symmetric `(K, M)` -> `y = x`
    let f_hz = c(lambda.re.max(0.0).sqrt() / (2.0 * PI), 0.0);
    if f_hz.re <= 1e-12 {
        return Err(Error::invalid(
            "target mode is a zero-frequency rigid-body mode; add fixed boundary constraints or select a higher mode",
        ));
    }

    let (objective, df_weight, mut aux_scalars) = eval_freq_or_q_objective(&req.objective, f_hz)?;
    // lambda = (2 pi f)^2 => df/dp = dlambda/dp / (8 pi^2 f)
    let dlam_to_df = c(1.0 / (8.0 * PI * PI * f_hz.re), 0.0);

    // Keep canonical solver mode-index order returned by `detect_degenerate_cluster`;
    // re-sorting degenerate eigenvalues by `(Re, Im)` depends on ~1e-15 rounding noise
    // and can swap `cluster_rank` across branches.
    let cluster = detect_degenerate_cluster(&evals, mode_idx, 1e-5);
    let cluster_rank = cluster.iter().position(|&i| i == mode_idx).unwrap_or(0);
    let is_degenerate = cluster.len() > 1;
    if is_degenerate {
        aux_scalars.insert("degenerate_cluster_size".into(), cluster.len() as f64);
    }
    let x_cluster: Vec<Vec<C>> = cluster.iter().map(|&i| evecs[i].clone()).collect();
    let y_cluster: Vec<Vec<C>> = x_cluster.clone();

    let mut x_full = vec![c(0.0, 0.0); k_full.nrows()];
    for (a, &gi) in free.iter().enumerate() {
        x_full[gi] = x_free[a];
    }
    let mx_f = mf_c.matvec(x_free);
    let denom_ymx: C = y_free.iter().zip(&mx_f).map(|(&yi, &mxi)| yi.conj() * mxi).sum();

    let char_len = {
        let (lo, hi) = simplex.bbox();
        (0..simplex.dim).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());
    let mut projected_densities = BTreeMap::new();
    let mut volume_fractions = BTreeMap::new();
    let mut volume_fraction_gradients = BTreeMap::new();

    for (idx, param) in req.params.iter().enumerate() {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                if doms.is_empty() {
                    return Err(Error::invalid(format!("region '{region}' resolved to no mesh domains")));
                }
                let p0 = base_problem.materials.get(doms[0], property).ok_or_else(|| {
                    Error::invalid(format!("material property '{property}' not set on region '{region}'"))
                })?;
                let h = 1e-6 * p0.abs().max(1e-6);
                let mut prob_p = base_problem.clone();
                let mut prob_m = base_problem.clone();
                for &dom in &doms {
                    prob_p.materials.domains.entry(dom).or_default().insert(property.clone(), p0 + h);
                    prob_m.materials.domains.entry(dom).or_default().insert(property.clone(), p0 - h);
                }
                let (_, kp, mp_mat, _, _) = assemble_km(&simplex, &prob_p).map_err(Error::from_kernel)?;
                let (_, km, mm_mat, _, _) = assemble_km(&simplex, &prob_m).map_err(Error::from_kernel)?;
                let inv_2h = 1.0 / (2.0 * h);
                let dk_f = kp
                    .submatrix(&free, &free)
                    .add_scaled(&km.submatrix(&free, &free), -1.0)
                    .scaled(inv_2h)
                    .to_complex();
                let dm_f = mp_mat
                    .submatrix(&free, &free)
                    .add_scaled(&mm_mat.submatrix(&free, &free), -1.0)
                    .scaled(inv_2h)
                    .to_complex();
                let g = if is_degenerate {
                    let deg = degenerate_eigenvalue_derivative(
                        lambda,
                        &x_cluster,
                        &y_cluster,
                        Some(&mf_c),
                        &dk_f,
                        Some(&dm_f),
                    )
                    .map_err(|e| Error::Solver(e.to_string()))?;
                    select_degenerate_branch(
                        &deg.directional_derivatives,
                        cluster_rank,
                        dlam_to_df,
                        df_weight,
                        idx,
                        &mut aux_scalars,
                    )
                } else {
                    let dlam = eigenvalue_derivative(lambda, x_free, &y_free, Some(&mf_c), &dk_f, Some(&dm_f));
                    let df = dlam * dlam_to_df;
                    df_weight.re * df.re + df_weight.im * df.im
                };
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_simplex_mesh(&simplex, h, vel).map_err(Error::from_kernel)?;
                let mm = displace_simplex_mesh(&simplex, -h, vel).map_err(Error::from_kernel)?;
                let (_, kp, mp_mat, _, _) = assemble_km(&mp, base_problem).map_err(Error::from_kernel)?;
                let (_, km, mm_mat, _, _) = assemble_km(&mm, base_problem).map_err(Error::from_kernel)?;
                let inv_2h = 1.0 / (2.0 * h);
                let dk_f = kp
                    .submatrix(&free, &free)
                    .add_scaled(&km.submatrix(&free, &free), -1.0)
                    .scaled(inv_2h)
                    .to_complex();
                let dm_f = mp_mat
                    .submatrix(&free, &free)
                    .add_scaled(&mm_mat.submatrix(&free, &free), -1.0)
                    .scaled(inv_2h)
                    .to_complex();
                let g = if is_degenerate {
                    let deg = degenerate_eigenvalue_derivative(
                        lambda,
                        &x_cluster,
                        &y_cluster,
                        Some(&mf_c),
                        &dk_f,
                        Some(&dm_f),
                    )
                    .map_err(|e| Error::Solver(e.to_string()))?;
                    select_degenerate_branch(
                        &deg.directional_derivatives,
                        cluster_rank,
                        dlam_to_df,
                        df_weight,
                        idx,
                        &mut aux_scalars,
                    )
                } else {
                    let dlam = eigenvalue_derivative(lambda, x_free, &y_free, Some(&mf_c), &dk_f, Some(&dm_f));
                    let df = dlam * dlam_to_df;
                    df_weight.re * df.re + df_weight.im * df.im
                };
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { simp_penalty, ramp_q, val_min, val_max, .. } => {
                let ts = &topo_states[&idx];
                let dcells = ts.filter.design_cells();
                let dj_dbar: Vec<f64> = if is_degenerate {
                    let (xb, yb) = biorthogonalize_cluster(&x_cluster, &y_cluster, Some(&mf_c))
                        .map_err(|e| Error::Solver(e.to_string()))?;
                    let mc = cluster.len();
                    let expand_vec = |xf: &[C]| -> Vec<C> {
                        let mut out = vec![c(0.0, 0.0); k_full.nrows()];
                        for (a, &gi) in free.iter().enumerate() {
                            out[gi] = xf[a];
                        }
                        out
                    };
                    if mc <= 4 {
                        let x_fulls: Vec<Vec<C>> = xb.iter().map(|v| expand_vec(v)).collect();
                        let y_fulls: Vec<Vec<C>> = yb.iter().map(|v| expand_vec(v)).collect();
                        let mut pair_dots = vec![vec![Vec::new(); mc]; mc];
                        for a in 0..mc {
                            for b in 0..mc {
                                pair_dots[a][b] = cell_complex_modal_dots(
                                    &simplex,
                                    order,
                                    base_problem.plane,
                                    base_problem.thickness,
                                    &base_c6,
                                    &base_rho,
                                    &y_fulls[a],
                                    &x_fulls[b],
                                    dcells,
                                );
                            }
                        }
                        let mut h_cells = Vec::with_capacity(dcells.len());
                        for (slot, &rb) in ts.rho_bar.iter().enumerate() {
                            let (_, dk_w) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                            let (_, dm_w) = simp_interpolate(rb, (*val_min).max(1e-6), *val_max, 1.0);
                            let mut h_cell = vec![vec![c(0.0, 0.0); mc]; mc];
                            for a in 0..mc {
                                for b in 0..mc {
                                    let (k_dot, m_dot) = pair_dots[a][b][slot];
                                    h_cell[a][b] = k_dot * dk_w - lambda * m_dot * dm_w;
                                }
                            }
                            h_cells.push(h_cell);
                        }
                        let (dir_dlam, per_cell) = rotated_cluster_cell_derivatives(&h_cells, cluster_rank)
                            .map_err(|e| Error::Solver(e.to_string()))?;
                        let _ = select_degenerate_branch(
                            &dir_dlam,
                            cluster_rank,
                            dlam_to_df,
                            df_weight,
                            idx,
                            &mut aux_scalars,
                        );
                        per_cell
                            .into_iter()
                            .map(|dlam| {
                                let df = dlam * dlam_to_df;
                                df_weight.re * df.re + df_weight.im * df.im
                            })
                            .collect()
                    } else {
                        let xf_r = expand_vec(&xb[cluster_rank]);
                        let yf_r = expand_vec(&yb[cluster_rank]);
                        let km_dots = cell_complex_modal_dots(
                            &simplex,
                            order,
                            base_problem.plane,
                            base_problem.thickness,
                            &base_c6,
                            &base_rho,
                            &yf_r,
                            &xf_r,
                            dcells,
                        );
                        ts.rho_bar
                            .iter()
                            .zip(&km_dots)
                            .map(|(&rb, &(k_dot, m_dot))| {
                                let (_, dk_w) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                                let (_, dm_w) = simp_interpolate(rb, (*val_min).max(1e-6), *val_max, 1.0);
                                let dlam = k_dot * dk_w - lambda * m_dot * dm_w;
                                let df = dlam * dlam_to_df;
                                df_weight.re * df.re + df_weight.im * df.im
                            })
                            .collect()
                    }
                } else {
                    let km_dots = cell_complex_modal_dots(
                        &simplex,
                        order,
                        base_problem.plane,
                        base_problem.thickness,
                        &base_c6,
                        &base_rho,
                        &x_full,
                        &x_full,
                        dcells,
                    );
                    ts.rho_bar
                        .iter()
                        .zip(&km_dots)
                        .map(|(&rb, &(k_dot, m_dot))| {
                            let (_, dk_w) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                            let (_, dm_w) = simp_interpolate(rb, (*val_min).max(1e-6), *val_max, 1.0);
                            let num = k_dot * dk_w - lambda * m_dot * dm_w;
                            let dlam = num / denom_ymx;
                            let df = dlam * dlam_to_df;
                            df_weight.re * df.re + df_weight.im * df.im
                        })
                        .collect()
                };
                let g_rho = ts.pullback(&dj_dbar)?;
                let (vf, vf_grad) = ts.volume_fraction_and_grad()?;
                aux_scalars.insert(format!("volume_fraction_{idx}"), vf);
                projected_densities.insert(idx, ts.rho_bar.clone());
                volume_fractions.insert(idx, vf);
                volume_fraction_gradients.insert(idx, vf_grad);
                flat_gradient.extend_from_slice(&g_rho);
                gradients.push(g_rho);
            }
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities,
        volume_fractions,
        volume_fraction_gradients,
        mode_basis: Some(TrackedModeBasis { eigenvalues: evals, eigenvectors: evecs, mass_matrix: Some(mf_c) }),
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}

fn cross_section_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
    kind: CrossSection,
) -> Result<SensitivityReport, Error> {
    if req.params.iter().any(|p| matches!(p, DesignParam::TopologyDensity { .. })) {
        return Err(Error::Unsupported(
            "TopologyDensity on sms cross-section waveguide/axisymmetric modes is not yet enabled; use MaterialScalar or ParamVar"
                .into(),
        ));
    }
    let simplex = nyx_physics::discretise_simplex_only(mesh, "SMS adjoint sensitivity")?;
    let asm = assemble_cross_section(&simplex, base_problem, kind).map_err(Error::from_kernel)?;
    if asm.cf.is_some() || asm.cf_complex.is_some() {
        return Err(Error::Unsupported(
            "cross-section sensitivity with quadratic low-reflecting boundary damping is not supported yet; use PML absorbing layers"
                .into(),
        ));
    }
    let solved = solve_cross_section_modes(&asm).map_err(Error::from_kernel)?;
    let mode_idx = target_mode_index(&req.objective);

    // Reconstruct reduced eigenvectors from `solved.modes.vectors`
    let n_conv = solved.modes.freqs.len();
    if mode_idx >= n_conv {
        return Err(Error::invalid(format!("requested mode {mode_idx} out of range (converged {n_conv} modes)")));
    }
    let mut freqs = solved.modes.freqs.clone();
    let mut red_vecs: Vec<Vec<C>> = solved
        .modes
        .vectors
        .iter()
        .map(|u_full| {
            if let Some(ref red) = asm.red {
                red.roots.iter().map(|&r| u_full[r]).collect()
            } else {
                asm.free.iter().map(|&gi| u_full[gi]).collect()
            }
        })
        .collect();

    if let Some(ref ref_basis) = req.reference_modes {
        if ref_basis.eigenvectors.len() == red_vecs.len()
            && ref_basis.eigenvectors.first().is_some_and(|v| v.len() == asm.kf.nrows())
        {
            let matched = match_modes(&ref_basis.eigenvectors, &red_vecs, Some(&asm.mf), 0.1, 0.05);
            let old_f = freqs.clone();
            let old_v = red_vecs.clone();
            for (old_k, &new_j) in matched.assignment.iter().enumerate() {
                freqs[old_k] = old_f[new_j];
                red_vecs[old_k] = old_v[new_j].clone();
            }
        }
    }

    let f_hz = freqs[mode_idx];
    let omega = f_hz * (2.0 * PI);
    let lambda = omega * omega;
    let x_red = &red_vecs[mode_idx];
    let is_herm = asm.kf.is_hermitian(1e-10) && asm.mf.is_hermitian(1e-10);
    let is_sym = asm.kf.is_symmetric(1e-10) && asm.mf.is_symmetric(1e-10);
    let left_of = |lam_i: C, xv: &[C]| -> Result<Vec<C>, Error> {
        if is_herm {
            Ok(xv.to_vec())
        } else if is_sym {
            Ok(xv.iter().map(|z| z.conj()).collect())
        } else {
            left_eigenvector(&asm.kf, Some(&asm.mf), lam_i, xv, 4).map_err(|e| Error::Solver(e.to_string()))
        }
    };
    let y_red = left_of(lambda, x_red)?;

    let (objective, df_weight, mut aux_scalars) = eval_freq_or_q_objective(&req.objective, f_hz)?;
    let dlam_to_df = c(1.0, 0.0) / (f_hz * (8.0 * PI * PI));

    let evals: Vec<C> = freqs.iter().map(|&f| (f * (2.0 * PI)) * (f * (2.0 * PI))).collect();
    // Keep canonical solver mode-index order returned by `detect_degenerate_cluster`;
    // re-sorting degenerate eigenvalues by `(Re, Im)` depends on ~1e-15 rounding noise
    // and can swap `cluster_rank` across branches.
    let cluster = detect_degenerate_cluster(&evals, mode_idx, 1e-5);
    let cluster_rank = cluster.iter().position(|&i| i == mode_idx).unwrap_or(0);
    let is_degenerate = cluster.len() > 1;
    let (x_cluster, y_cluster): (Vec<Vec<C>>, Vec<Vec<C>>) = if is_degenerate {
        aux_scalars.insert("degenerate_cluster_size".into(), cluster.len() as f64);
        let xs: Vec<Vec<C>> = cluster.iter().map(|&i| red_vecs[i].clone()).collect();
        let mut ys = Vec::with_capacity(cluster.len());
        for &i in &cluster {
            ys.push(left_of(evals[i], &red_vecs[i])?);
        }
        (xs, ys)
    } else {
        (Vec::new(), Vec::new())
    };

    let char_len = {
        let (lo, hi) = simplex.bbox();
        (0..simplex.dim).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());

    for (idx, param) in req.params.iter().enumerate() {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                if doms.is_empty() {
                    return Err(Error::invalid(format!("region '{region}' resolved to no mesh domains")));
                }
                let p0 = base_problem.materials.get(doms[0], property).ok_or_else(|| {
                    Error::invalid(format!("material property '{property}' not set on region '{region}'"))
                })?;
                let h = 1e-6 * p0.abs().max(1e-6);
                let mut prob_p = base_problem.clone();
                let mut prob_m = base_problem.clone();
                for &dom in &doms {
                    prob_p.materials.domains.entry(dom).or_default().insert(property.clone(), p0 + h);
                    prob_m.materials.domains.entry(dom).or_default().insert(property.clone(), p0 - h);
                }
                let asm_p = assemble_cross_section(&simplex, &prob_p, kind).map_err(Error::from_kernel)?;
                let asm_m = assemble_cross_section(&simplex, &prob_m, kind).map_err(Error::from_kernel)?;
                let inv_2h = c(1.0 / (2.0 * h), 0.0);
                let dk = CCsr::axpby(inv_2h, &asm_p.kf, -inv_2h, &asm_m.kf);
                let dm = CCsr::axpby(inv_2h, &asm_p.mf, -inv_2h, &asm_m.mf);
                let g = if is_degenerate {
                    let deg =
                        degenerate_eigenvalue_derivative(lambda, &x_cluster, &y_cluster, Some(&asm.mf), &dk, Some(&dm))
                            .map_err(|e| Error::Solver(e.to_string()))?;
                    select_degenerate_branch(
                        &deg.directional_derivatives,
                        cluster_rank,
                        dlam_to_df,
                        df_weight,
                        idx,
                        &mut aux_scalars,
                    )
                } else {
                    let dlam = eigenvalue_derivative(lambda, x_red, &y_red, Some(&asm.mf), &dk, Some(&dm));
                    let df = dlam * dlam_to_df;
                    df_weight.re * df.re + df_weight.im * df.im
                };
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_simplex_mesh(&simplex, h, vel).map_err(Error::from_kernel)?;
                let mm = displace_simplex_mesh(&simplex, -h, vel).map_err(Error::from_kernel)?;
                let asm_p = assemble_cross_section(&mp, base_problem, kind).map_err(Error::from_kernel)?;
                let asm_m = assemble_cross_section(&mm, base_problem, kind).map_err(Error::from_kernel)?;
                let inv_2h = c(1.0 / (2.0 * h), 0.0);
                let dk = CCsr::axpby(inv_2h, &asm_p.kf, -inv_2h, &asm_m.kf);
                let dm = CCsr::axpby(inv_2h, &asm_p.mf, -inv_2h, &asm_m.mf);
                let g = if is_degenerate {
                    let deg =
                        degenerate_eigenvalue_derivative(lambda, &x_cluster, &y_cluster, Some(&asm.mf), &dk, Some(&dm))
                            .map_err(|e| Error::Solver(e.to_string()))?;
                    select_degenerate_branch(
                        &deg.directional_derivatives,
                        cluster_rank,
                        dlam_to_df,
                        df_weight,
                        idx,
                        &mut aux_scalars,
                    )
                } else {
                    let dlam = eigenvalue_derivative(lambda, x_red, &y_red, Some(&asm.mf), &dk, Some(&dm));
                    let df = dlam * dlam_to_df;
                    df_weight.re * df.re + df_weight.im * df.im
                };
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { .. } => {
                return Err(Error::Unsupported(
                    "topology_density is not supported on 2D sms cross-section modes".into(),
                ));
            }
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }
    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities: BTreeMap::new(),
        volume_fractions: BTreeMap::new(),
        volume_fraction_gradients: BTreeMap::new(),
        mode_basis: Some(TrackedModeBasis { eigenvalues: evals, eigenvectors: red_vecs, mass_matrix: Some(asm.mf) }),
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}

// ---------------------------------------------------------------------------
// Piezoelectric sensitivities: static, eigenfrequency / Q, driven multi-port
// ---------------------------------------------------------------------------

fn pad_block_to(mat: &CCsr, n_u: usize, n_tot: usize) -> CCsr {
    let mut coo = CCoo::new(n_tot, n_tot);
    for r in 0..n_u.min(mat.nrows()) {
        let (cols, vals) = mat.row(r);
        for (&col, &v) in cols.iter().zip(vals) {
            coo.push(r, col as usize, v);
        }
    }
    coo.to_csr()
}

fn transpose_ccsr(a: &CCsr) -> CCsr {
    let mut coo = CCoo::new(a.ncols(), a.nrows());
    for r in 0..a.nrows() {
        let (cols, vals) = a.row(r);
        for (&col, &v) in cols.iter().zip(vals) {
            coo.push(col as usize, r, v);
        }
    }
    coo.to_csr()
}

fn perturb_tensor_diag(t: &Tensor, h: f64) -> Tensor {
    match *t {
        Tensor::Uniaxial { perp, par } => Tensor::Uniaxial { perp: perp + h, par: par + h },
        Tensor::Diagonal { x, y, z } => Tensor::Diagonal { x: x + h, y: y + h, z: z + h },
        Tensor::Symmetric { xx, yy, zz, xy, yz, xz } => {
            Tensor::Symmetric { xx: xx + h, yy: yy + h, zz: zz + h, xy, yz, xz }
        }
    }
}

fn tensor_trace_avg(t: &Tensor) -> f64 {
    match t {
        Tensor::Uniaxial { perp, par } => (2.0 * perp + par) / 3.0,
        Tensor::Diagonal { x, y, z } => (x + y + z) / 3.0,
        Tensor::Symmetric { xx, yy, zz, .. } => (xx + yy + zz) / 3.0,
    }
}

fn perturb_piezo_material(base: &Problem, doms: &[i32], property: &str) -> Result<(Problem, Problem, f64), Error> {
    if doms.is_empty() {
        return Err(Error::invalid("material region resolved to zero mesh domains"));
    }
    let d0 = doms[0];
    let mut prob_p = base.clone();
    let mut prob_m = base.clone();

    match property {
        "e33" | "e_33" | "e31" | "e_31" | "e15" | "e_15" => {
            let e_tb = base.materials.aniso.get(&d0).and_then(|a| a.piezo_e).ok_or_else(|| {
                Error::invalid(format!("domain {d0} has no anisotropic piezo_e tensor for '{property}'"))
            })?;
            let p0 = match property {
                "e33" | "e_33" => e_tb[2][2],
                "e31" | "e_31" => e_tb[2][0],
                _ => e_tb[0][4],
            };
            let h = 1e-4 * p0.abs().max(0.1);
            for &d in doms {
                let mut ep = prob_p
                    .materials
                    .aniso
                    .get(&d)
                    .and_then(|a| a.piezo_e)
                    .ok_or_else(|| Error::invalid(format!("domain {d} missing piezo_e tensor")))?;
                let mut em = ep;
                match property {
                    "e33" | "e_33" => {
                        ep[2][2] += h;
                        em[2][2] -= h;
                    }
                    "e31" | "e_31" => {
                        ep[2][0] += h;
                        ep[2][1] += h;
                        em[2][0] -= h;
                        em[2][1] -= h;
                    }
                    _ => {
                        ep[0][4] += h;
                        ep[1][3] += h;
                        em[0][4] -= h;
                        em[1][3] -= h;
                    }
                }
                prob_p.materials.aniso.get_mut(&d).unwrap().piezo_e = Some(ep);
                prob_m.materials.aniso.get_mut(&d).unwrap().piezo_e = Some(em);
            }
            Ok((prob_p, prob_m, h))
        }
        "c11" | "c12" | "c13" | "c33" | "c44" => {
            let st0 = base.materials.aniso.get(&d0).and_then(|a| a.stiffness.as_ref()).ok_or_else(|| {
                Error::invalid(format!("domain {d0} has no anisotropic stiffness tensor for '{property}'"))
            })?;
            let shift_stiffness = |st: &Stiffness, dh: f64| -> Result<(f64, Stiffness), Error> {
                match (st, property) {
                    (&Stiffness::Hexagonal { c11, c12, c13, c33, c44 }, "c11") => {
                        Ok((c11, Stiffness::Hexagonal { c11: c11 + dh, c12, c13, c33, c44 }))
                    }
                    (&Stiffness::Hexagonal { c11, c12, c13, c33, c44 }, "c12") => {
                        Ok((c12, Stiffness::Hexagonal { c11, c12: c12 + dh, c13, c33, c44 }))
                    }
                    (&Stiffness::Hexagonal { c11, c12, c13, c33, c44 }, "c13") => {
                        Ok((c13, Stiffness::Hexagonal { c11, c12, c13: c13 + dh, c33, c44 }))
                    }
                    (&Stiffness::Hexagonal { c11, c12, c13, c33, c44 }, "c33") => {
                        Ok((c33, Stiffness::Hexagonal { c11, c12, c13, c33: c33 + dh, c44 }))
                    }
                    (&Stiffness::Hexagonal { c11, c12, c13, c33, c44 }, "c44") => {
                        Ok((c44, Stiffness::Hexagonal { c11, c12, c13, c33, c44: c44 + dh }))
                    }
                    (&Stiffness::Cubic { c11, c12, c44 }, "c11") => {
                        Ok((c11, Stiffness::Cubic { c11: c11 + dh, c12, c44 }))
                    }
                    (&Stiffness::Cubic { c11, c12, c44 }, "c12") => {
                        Ok((c12, Stiffness::Cubic { c11, c12: c12 + dh, c44 }))
                    }
                    (&Stiffness::Cubic { c11, c12, c44 }, "c44") => {
                        Ok((c44, Stiffness::Cubic { c11, c12, c44: c44 + dh }))
                    }
                    (other, _) => Err(Error::Unsupported(format!(
                        "property '{property}' perturbation not supported on {} stiffness",
                        other.name()
                    ))),
                }
            };
            let (p0, _) = shift_stiffness(st0, 0.0)?;
            let h = 1e-4 * p0.abs().max(1.0);
            for &d in doms {
                let st = base
                    .materials
                    .aniso
                    .get(&d)
                    .and_then(|a| a.stiffness.as_ref())
                    .ok_or_else(|| Error::invalid(format!("domain {d} missing stiffness tensor")))?;
                prob_p.materials.aniso.get_mut(&d).unwrap().stiffness = Some(shift_stiffness(st, h)?.1);
                prob_m.materials.aniso.get_mut(&d).unwrap().stiffness = Some(shift_stiffness(st, -h)?.1);
            }
            Ok((prob_p, prob_m, h))
        }
        "eps_r" => {
            if let Some(an) = base.materials.aniso.get(&d0).and_then(|a| a.permittivity.as_ref()) {
                let p0 = tensor_trace_avg(an);
                let h = 1e-4 * p0.abs().max(1.0);
                for &d in doms {
                    if let Some(ap) = prob_p.materials.aniso.get_mut(&d).and_then(|a| a.permittivity.as_mut()) {
                        *ap = perturb_tensor_diag(ap, h);
                    } else {
                        let s = base.materials.get(d, "eps_r").unwrap_or(1.0);
                        prob_p.materials.domains.entry(d).or_default().insert("eps_r".into(), s + h);
                    }
                    if let Some(am) = prob_m.materials.aniso.get_mut(&d).and_then(|a| a.permittivity.as_mut()) {
                        *am = perturb_tensor_diag(am, -h);
                    } else {
                        let s = base.materials.get(d, "eps_r").unwrap_or(1.0);
                        prob_m.materials.domains.entry(d).or_default().insert("eps_r".into(), s - h);
                    }
                }
                Ok((prob_p, prob_m, h))
            } else {
                let p0 = base.materials.get(d0, "eps_r").unwrap_or(1.0);
                let h = 1e-4 * p0.abs().max(1.0);
                for &d in doms {
                    prob_p.materials.domains.entry(d).or_default().insert("eps_r".into(), p0 + h);
                    prob_m.materials.domains.entry(d).or_default().insert("eps_r".into(), p0 - h);
                }
                Ok((prob_p, prob_m, h))
            }
        }
        _ => {
            if (property == "E" || property == "nu")
                && base.materials.aniso.get(&d0).and_then(|a| a.stiffness.as_ref()).is_some()
            {
                return Err(Error::invalid(format!(
                    "domain {d0} uses an anisotropic stiffness tensor; use 'c11'/'c12'/'c13'/'c33'/'c44' instead of '{property}'"
                )));
            }
            let p0 = base.materials.get(d0, property).unwrap_or(0.0);
            let h = if property == "nu" { 1e-5 * p0.abs().max(1e-3) } else { 1e-4 * p0.abs().max(1.0) };
            for &d in doms {
                prob_p.materials.domains.entry(d).or_default().insert(property.to_string(), p0 + h);
                prob_m.materials.domains.entry(d).or_default().insert(property.to_string(), p0 - h);
            }
            Ok((prob_p, prob_m, h))
        }
    }
}

fn piezo_static_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    if req.params.iter().any(|p| matches!(p, DesignParam::TopologyDensity { .. })) {
        return Err(Error::Unsupported(
            "topology_density on piezoelectric studies is not yet enabled; use MaterialScalar or ParamVar".into(),
        ));
    }
    let SensitivityObjective::Compliance { target } = &req.objective else {
        return Err(Error::Unsupported(format!(
            "sms piezoelectric static supports Compliance objective, got '{:?}'",
            req.objective
        )));
    };
    let simplex = nyx_physics::discretise_simplex_only(mesh, "SMS adjoint sensitivity")?;
    let asm = assemble_piezo_static_simplex(&simplex, base_problem).map_err(Error::from_kernel)?;
    let f_full_c: Vec<C> = asm.f_full.iter().map(|&v| c(v, 0.0)).collect();
    let adj_rhs_red: Vec<f64> = asm.constraints.red_all.restrict_rhs(&f_full_c).into_iter().map(|z| z.re).collect();
    let (x_red, x_full, lam_red) = solve_static_with_adjoint_rhs(&asm, &adj_rhs_red).map_err(Error::from_kernel)?;

    let comp: f64 = asm.f_full.iter().zip(&x_full).map(|(&fi, &xi)| fi * xi).sum();
    let mut aux_scalars = BTreeMap::new();
    aux_scalars.insert("compliance".into(), comp);
    let (objective, chain_mult) = match target {
        Some(t) => (0.5 * (comp - t).powi(2), comp - t),
        None => (comp, 1.0),
    };

    let char_len = {
        let (lo, hi) = simplex.bbox();
        (0..simplex.dim).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let contract = |asm_p: &crate::piezo_asm::PiezoStaticAssembly,
                    asm_m: &crate::piezo_asm::PiezoStaticAssembly,
                    inv_2h: f64|
     -> f64 {
        let df_x: f64 =
            asm_p.f_full.iter().zip(&asm_m.f_full).zip(&x_full).map(|((&fp, &fm), &xi)| (fp - fm) * inv_2h * xi).sum();
        let dk = Csr::axpby(inv_2h, &asm_p.k_red, -inv_2h, &asm_m.k_red);
        let dk_x = dk.matvec(&x_red);
        let adj: f64 = lam_red
            .iter()
            .zip(asm_p.rhs_red.iter().zip(&asm_m.rhs_red))
            .zip(&dk_x)
            .map(|((&li, (&rp, &rm)), &dkxi)| li * ((rp - rm) * inv_2h - dkxi))
            .sum();
        chain_mult * (df_x + adj)
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());

    for param in &req.params {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                let (prob_p, prob_m, h) = perturb_piezo_material(base_problem, &doms, property)?;
                let asm_p = assemble_piezo_static_simplex(&simplex, &prob_p).map_err(Error::from_kernel)?;
                let asm_m = assemble_piezo_static_simplex(&simplex, &prob_m).map_err(Error::from_kernel)?;
                let g = contract(&asm_p, &asm_m, 1.0 / (2.0 * h));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_simplex_mesh(&simplex, h, vel).map_err(Error::from_kernel)?;
                let mm = displace_simplex_mesh(&simplex, -h, vel).map_err(Error::from_kernel)?;
                let asm_p = assemble_piezo_static_simplex(&mp, base_problem).map_err(Error::from_kernel)?;
                let asm_m = assemble_piezo_static_simplex(&mm, base_problem).map_err(Error::from_kernel)?;
                let g = contract(&asm_p, &asm_m, 1.0 / (2.0 * h));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { .. } => unreachable!(),
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities: BTreeMap::new(),
        volume_fractions: BTreeMap::new(),
        volume_fraction_gradients: BTreeMap::new(),
        mode_basis: None,
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}

fn piezo_eigen_complex_mats(asm: &PiezoEigenAssembly) -> (CCsr, Option<CCsr>, CCsr) {
    let n_u = asm.constraints.n_u_red;
    let n_tot = asm.constraints.red_all.n_reduced();
    if !asm.is_complex {
        let k = asm.k_red_real.as_ref().expect("real K_red").to_complex();
        let m_uu = asm.m_uu_red_real.as_ref().expect("real M_uu_red").to_complex();
        (k, None, pad_block_to(&m_uu, n_u, n_tot))
    } else {
        let k = asm.k_red_c.as_ref().expect("complex K_red").clone();
        let m_uu = asm.m_uu_red_c.as_ref().expect("complex M_uu_red");
        let c_opt =
            if asm.has_damping { asm.c_uu_red_c.as_ref().map(|cuu| pad_block_to(cuu, n_u, n_tot)) } else { None };
        (k, c_opt, pad_block_to(m_uu, n_u, n_tot))
    }
}

fn piezo_eigen_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    if req.params.iter().any(|p| matches!(p, DesignParam::TopologyDensity { .. })) {
        return Err(Error::Unsupported(
            "topology_density on piezoelectric eigenfrequency is not yet enabled; use MaterialScalar or ParamVar"
                .into(),
        ));
    }
    let simplex = nyx_physics::discretise_simplex_only(mesh, "SMS adjoint sensitivity")?;
    let asm = assemble_piezo_eigen_simplex(&simplex, base_problem).map_err(Error::from_kernel)?;
    let solved: PiezoModeSolved = solve_piezo_eigen_modes(&asm).map_err(Error::from_kernel)?;
    if solved.freqs.is_empty() {
        return Err(Error::Solver("no converged piezoelectric eigenfrequencies found".into()));
    }
    let (k_red, c_opt, m_full) = piezo_eigen_complex_mats(&asm);
    let n_u = asm.constraints.n_u_red;
    let n_tot = asm.constraints.red_all.n_reduced();
    let mode_idx = target_mode_index(&req.objective);

    let is_qep = c_opt.is_some();
    let mut freqs = solved.freqs.clone();
    let mut red_vecs = solved.reduced_vecs.clone();
    let mut evals: Vec<C> = freqs
        .iter()
        .map(|&f| {
            let w = f * (2.0 * PI);
            if is_qep {
                w
            } else {
                w * w
            }
        })
        .collect();

    if let Some(ref ref_basis) = req.reference_modes {
        if ref_basis.eigenvectors.len() == red_vecs.len()
            && ref_basis.eigenvectors.first().is_some_and(|v| v.len() == n_tot)
        {
            let matched = match_modes(&ref_basis.eigenvectors, &red_vecs, Some(&m_full), 0.1, 0.05);
            let (old_f, old_e, old_x) = (freqs.clone(), evals.clone(), red_vecs.clone());
            for (ok, &nj) in matched.assignment.iter().enumerate() {
                freqs[ok] = old_f[nj];
                evals[ok] = old_e[nj];
                red_vecs[ok] = old_x[nj].clone();
            }
        }
    }

    if mode_idx >= freqs.len() {
        return Err(Error::invalid(format!(
            "requested mode {mode_idx} out of range (converged {} modes)",
            freqs.len()
        )));
    }

    let mut f_val = freqs[mode_idx];
    let mut lambda = evals[mode_idx];
    let x_free = &red_vecs[mode_idx];

    // Keep canonical solver mode-index order returned by `detect_degenerate_cluster`;
    // re-sorting degenerate eigenvalues by `(Re, Im)` depends on ~1e-15 rounding noise
    // and can swap `cluster_rank` across branches.
    let cluster = detect_degenerate_cluster(&evals, mode_idx, 1e-5);
    let cluster_rank = cluster.iter().position(|&i| i == mode_idx).unwrap_or(0);
    let is_degenerate = cluster.len() > 1 && !is_qep;

    let left_of_gep = |lam_i: C, x_i: &[C]| -> Result<Vec<C>, Error> {
        if asm.is_hermitian {
            Ok(x_i.to_vec())
        } else if asm.n_pairs == 0 {
            Ok(x_i.iter().map(|z| z.conj()).collect())
        } else {
            let d_sc = piezo_complex_equilibrated_scaling(n_tot, n_u, &k_red, &m_full, lam_i.norm());
            let k_hat = scale_symmetric(&k_red, &d_sc);
            let m_hat = scale_symmetric(&m_full, &d_sc);
            let x_hat: Vec<C> = x_i.iter().zip(&d_sc).map(|(&xi, &di)| xi / di).collect();
            let y_hat =
                left_eigenvector(&k_hat, Some(&m_hat), lam_i, &x_hat, 4).map_err(|e| Error::Solver(e.to_string()))?;
            Ok(y_hat.iter().zip(&d_sc).map(|(&yi, &di)| yi * di).collect())
        }
    };

    let mut y_free = if let Some(ref c_full) = c_opt {
        if asm.n_pairs == 0 {
            x_free.iter().map(|z| z.conj()).collect()
        } else {
            let p_w = CCsr::axpby(
                c(1.0, 0.0),
                &CCsr::axpby(c(1.0, 0.0), &k_red, lambda * c(0.0, 1.0), c_full),
                -(lambda * lambda),
                &m_full,
            );
            let d_sc = piezo_complex_equilibrated_scaling(n_tot, n_u, &p_w, &m_full, lambda.norm_sqr());
            let p_hat = scale_symmetric(&p_w, &d_sc);
            let x_hat: Vec<C> = x_free.iter().zip(&d_sc).map(|(&xi, &di)| xi / di).collect();
            let y_hat =
                left_eigenvector(&p_hat, None, c(0.0, 0.0), &x_hat, 4).map_err(|e| Error::Solver(e.to_string()))?;
            y_hat.iter().zip(&d_sc).map(|(&yi, &di)| yi * di).collect()
        }
    } else {
        left_of_gep(lambda, x_free)?
    };

    let mut x_polished = x_free.clone();
    let nep_qep = c_opt
        .as_ref()
        .map(|c_full| {
            NonlinearEigenProblem::polynomial(vec![k_red.clone(), c_full.map(|v| v * c(0.0, 1.0)), m_full.map(|v| -v)])
                .map_err(|e| Error::Solver(e.to_string()))
        })
        .transpose()?;

    if let (Some(ref nep), Some(ref c_full)) = (&nep_qep, &c_opt) {
        for _ in 0..2 {
            let mut r_vec = vec![c(0.0, 0.0); n_tot];
            nep.apply(lambda, &x_polished, &mut r_vec);
            let cx = c_full.matvec(&x_polished);
            let mx = m_full.matvec(&x_polished);
            let num_r: C = y_free.iter().zip(&r_vec).map(|(&yi, &ri)| yi.conj() * ri).sum();
            let den_dp: C = y_free
                .iter()
                .zip(cx.iter().zip(&mx))
                .map(|(&yi, (&cxi, &mxi))| yi.conj() * (c(0.0, 1.0) * cxi - lambda * 2.0 * mxi))
                .sum();
            if den_dp.norm() > 1e-30 && num_r.re.is_finite() && num_r.im.is_finite() {
                lambda -= num_r / den_dp;
                f_val = lambda / (2.0 * PI);
            }
            if asm.n_pairs == 0 {
                // Polish complex-symmetric QEP right & left eigenvector `(x, y = conj(x))` at updated lambda
                let p_w = CCsr::axpby(
                    c(1.0, 0.0),
                    &CCsr::axpby(c(1.0, 0.0), &k_red, lambda * c(0.0, 1.0), c_full),
                    -(lambda * lambda),
                    &m_full,
                );
                let d_sc = piezo_complex_equilibrated_scaling(n_tot, n_u, &p_w, &m_full, lambda.norm_sqr());
                let p_hat = scale_symmetric(&p_w, &d_sc);
                let y_hat: Vec<C> = x_polished.iter().zip(&d_sc).map(|(&xi, &di)| xi.conj() / di).collect();
                if let Ok(y_new_hat) = left_eigenvector(&p_hat, None, c(0.0, 0.0), &y_hat, 2) {
                    let y_new: Vec<C> = y_new_hat.iter().zip(&d_sc).map(|(&yi, &di)| yi * di).collect();
                    let yn = y_new.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt().max(1e-30);
                    y_free = y_new.into_iter().map(|z| z / yn).collect();
                    x_polished = y_free.iter().map(|z| z.conj()).collect();
                }
            }
        }
    } else if !is_degenerate {
        let kx = k_red.matvec(&x_polished);
        let mx = m_full.matvec(&x_polished);
        let ykx: C = y_free.iter().zip(&kx).map(|(&yi, &kxi)| yi.conj() * kxi).sum();
        let ymx: C = y_free.iter().zip(&mx).map(|(&yi, &mxi)| yi.conj() * mxi).sum();
        if ymx.norm() > 1e-30 {
            let lam_rq = ykx / ymx;
            if lam_rq.re.is_finite() && lam_rq.im.is_finite() {
                lambda = lam_rq;
                let mut ff = lambda.sqrt() / (2.0 * PI);
                if ff.re < 0.0 {
                    ff = -ff;
                }
                f_val = ff;
            }
        }
    }
    let x_free = &x_polished;

    let (x_cluster, y_cluster): (Vec<Vec<C>>, Vec<Vec<C>>) = if is_degenerate {
        let mut xs = Vec::with_capacity(cluster.len());
        let mut ys = Vec::with_capacity(cluster.len());
        for &i in &cluster {
            xs.push(red_vecs[i].clone());
            ys.push(left_of_gep(evals[i], &red_vecs[i])?);
        }
        (xs, ys)
    } else {
        (Vec::new(), Vec::new())
    };

    let (objective, df_weight, mut aux_scalars) = eval_freq_or_q_objective(&req.objective, f_val)?;
    if is_degenerate {
        aux_scalars.insert("degenerate_cluster_size".into(), cluster.len() as f64);
    }
    let dlam_to_df = c(1.0, 0.0) / (f_val * (2.0 * (2.0 * PI) * (2.0 * PI)));

    let char_len = {
        let (lo, hi) = simplex.bbox();
        (0..simplex.dim).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let contract_asm = |idx: usize,
                        asm_p: &PiezoEigenAssembly,
                        asm_m: &PiezoEigenAssembly,
                        inv_2h: C,
                        aux: &mut BTreeMap<String, f64>|
     -> Result<f64, Error> {
        let (kp, cp_opt, mp) = piezo_eigen_complex_mats(asm_p);
        let (km, cm_opt, mm) = piezo_eigen_complex_mats(asm_m);
        let dk = CCsr::axpby(inv_2h, &kp, -inv_2h, &km);
        let dm = CCsr::axpby(inv_2h, &mp, -inv_2h, &mm);
        if let Some(ref nep) = nep_qep {
            let dc = match (&cp_opt, &cm_opt) {
                (Some(cp), Some(cm)) => CCsr::axpby(inv_2h, cp, -inv_2h, cm),
                _ => CCsr::zeros(n_tot, n_tot),
            };
            let dnep = NonlinearEigenProblem::polynomial(vec![dk, dc.map(|v| v * c(0.0, 1.0)), dm.map(|v| -v)])
                .map_err(|e| Error::Solver(e.to_string()))?;
            let dw = nonlinear_eigenvalue_derivative(nep, &dnep, lambda, x_free, &y_free);
            let df = dw / (2.0 * PI);
            Ok(df_weight.re * df.re + df_weight.im * df.im)
        } else if is_degenerate {
            let deg = degenerate_eigenvalue_derivative(lambda, &x_cluster, &y_cluster, Some(&m_full), &dk, Some(&dm))
                .map_err(|e| Error::Solver(e.to_string()))?;
            Ok(select_degenerate_branch(&deg.directional_derivatives, cluster_rank, dlam_to_df, df_weight, idx, aux))
        } else {
            let dlam = eigenvalue_derivative(lambda, x_free, &y_free, Some(&m_full), &dk, Some(&dm));
            let df = dlam * dlam_to_df;
            Ok(df_weight.re * df.re + df_weight.im * df.im)
        }
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());

    for (idx, param) in req.params.iter().enumerate() {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                let (prob_p, prob_m, h) = perturb_piezo_material(base_problem, &doms, property)?;
                let asm_p = assemble_piezo_eigen_simplex(&simplex, &prob_p).map_err(Error::from_kernel)?;
                let asm_m = assemble_piezo_eigen_simplex(&simplex, &prob_m).map_err(Error::from_kernel)?;
                let g = contract_asm(idx, &asm_p, &asm_m, c(1.0 / (2.0 * h), 0.0), &mut aux_scalars)?;
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_simplex_mesh(&simplex, h, vel).map_err(Error::from_kernel)?;
                let mm = displace_simplex_mesh(&simplex, -h, vel).map_err(Error::from_kernel)?;
                let asm_p = assemble_piezo_eigen_simplex(&mp, base_problem).map_err(Error::from_kernel)?;
                let asm_m = assemble_piezo_eigen_simplex(&mm, base_problem).map_err(Error::from_kernel)?;
                let g = contract_asm(idx, &asm_p, &asm_m, c(1.0 / (2.0 * h), 0.0), &mut aux_scalars)?;
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { .. } => unreachable!(),
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities: BTreeMap::new(),
        volume_fractions: BTreeMap::new(),
        volume_fraction_gradients: BTreeMap::new(),
        mode_basis: Some(TrackedModeBasis { eigenvalues: evals, eigenvectors: red_vecs, mass_matrix: Some(m_full) }),
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}

struct PiezoDrivenFreqAdjoint {
    omega: f64,
    x_cols: Vec<Vec<C>>,
    z_rows: Vec<Vec<C>>,
    wy_mat: Vec<Vec<C>>,
}

fn piezo_driven_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    if req.params.iter().any(|p| matches!(p, DesignParam::TopologyDensity { .. })) {
        return Err(Error::Unsupported(
            "topology_density on piezoelectric driven sweeps is not yet enabled; use MaterialScalar or ParamVar".into(),
        ));
    }
    let simplex = nyx_physics::discretise_simplex_only(mesh, "SMS adjoint sensitivity")?;
    let asm = assemble_piezo_driven(&simplex, base_problem).map_err(Error::from_kernel)?;
    let core_out = run_piezo_driven_core(&asm).map_err(Error::from_kernel)?;
    let all_freqs = &core_out.driven_data.freqs_hz;
    let p_ports = asm.port_names.len();

    let (active_freqs, in_port, out_ports, effective_targets, single_target) = match &req.objective {
        SensitivityObjective::Transmission { out_port, in_port, freq_index, target } => {
            if *out_port >= p_ports || *in_port >= p_ports {
                return Err(Error::invalid(format!(
                    "port index ({out_port}, {in_port}) out of range for {p_ports} ports"
                )));
            }
            let f_idxs = match freq_index {
                Some(fi) if *fi >= all_freqs.len() => {
                    return Err(Error::invalid(format!(
                        "freq_index {fi} out of range for {} frequencies",
                        all_freqs.len()
                    )));
                }
                Some(fi) => vec![*fi],
                None => (0..all_freqs.len()).collect(),
            };
            (f_idxs, *in_port, vec![*out_port], Vec::new(), Some(*target))
        }
        SensitivityObjective::SplitterBalance { in_port, out_ports, freq_index, targets } => {
            if *in_port >= p_ports || out_ports.iter().any(|&p| p >= p_ports) {
                return Err(Error::invalid("splitter_balance port index out of range"));
            }
            let f_idxs = match freq_index {
                Some(fi) if *fi >= all_freqs.len() => {
                    return Err(Error::invalid("splitter_balance freq_index out of range"));
                }
                Some(fi) => vec![*fi],
                None => (0..all_freqs.len()).collect(),
            };
            let eff = if targets.is_empty() {
                vec![1.0 / (out_ports.len().max(1) as f64); out_ports.len()]
            } else {
                targets.clone()
            };
            (f_idxs, *in_port, out_ports.clone(), eff, None)
        }
        other => {
            return Err(Error::Unsupported(format!(
                "sms driven supports Transmission and SplitterBalance, got '{other:?}'"
            )));
        }
    };

    let nf = active_freqs.len().max(1) as f64;
    let sqrt_z0: Vec<f64> = asm.z0_ports.iter().map(|&z| z.max(1e-30).sqrt()).collect();
    let recv_hat: Vec<Vec<C>> = asm.b_recv_hat.as_ref().unwrap_or(&asm.b_drive_hat).clone();

    let mut per_freq_sols: Vec<(usize, f64, Vec<Vec<C>>, Vec<Vec<C>>, Vec<Vec<C>>, Vec<Vec<C>>)> =
        Vec::with_capacity(active_freqs.len());

    for &fi in &active_freqs {
        let omega = 2.0 * PI * all_freqs[fi];
        let a_hat = asm.assemble_hat_at(omega);
        let fac = DirectSolver::new(&a_hat, false).map_err(Error::from_kernel)?;
        let x_hat_cols = fac.try_solve_many(&asm.b_drive_hat).map_err(Error::from_kernel)?;
        let z_hat_rows = if asm.b_recv_hat.is_none() {
            x_hat_cols.clone()
        } else {
            let a_hat_t = transpose_ccsr(&a_hat);
            let fac_t = DirectSolver::new(&a_hat_t, false).map_err(Error::from_kernel)?;
            fac_t.try_solve_many(&recv_hat).map_err(Error::from_kernel)?
        };
        let x_cols: Vec<Vec<C>> =
            x_hat_cols.into_iter().map(|xh| xh.into_iter().zip(&asm.d_ruiz).map(|(v, &d)| v * d).collect()).collect();
        let z_rows: Vec<Vec<C>> =
            z_hat_rows.into_iter().map(|zh| zh.into_iter().zip(&asm.d_ruiz).map(|(v, &d)| v * d).collect()).collect();

        let mut y_k = vec![vec![c(0.0, 0.0); p_ports]; p_ports];
        for p in 0..p_ports {
            let br_p = asm.b_recv_unscaled.as_ref().map_or(&asm.b_drive_unscaled[p], |v| &v[p]);
            for q in 0..p_ports {
                let inner: C = br_p.iter().zip(&x_cols[q]).map(|(&b, &x)| b * x).sum();
                y_k[p][q] = c(0.0, -omega) * (asm.k_pp[p][q] - inner);
            }
        }
        let (s_out, _, _, _) = y_to_z_and_s_checked(&y_k, &asm.z0_ports);
        let s_mat: Vec<Vec<C>> = s_out.iter().map(|row| row.iter().map(|&[r, i]| c(r, i)).collect()).collect();

        let mut a_y = vec![vec![c(0.0, 0.0); p_ports]; p_ports];
        for a in 0..p_ports {
            a_y[a][a] = c(1.0, 0.0);
            for b in 0..p_ports {
                a_y[a][b] += y_k[a][b] * (sqrt_z0[a] * sqrt_z0[b]);
            }
        }
        let u_mat = invert_small_c64(&a_y).map_err(|e| Error::Solver(e.to_string()))?;
        per_freq_sols.push((fi, omega, x_cols, z_rows, s_mat, u_mat));
    }

    let mut aux_scalars = BTreeMap::new();
    let mut port_weights = vec![0.0_f64; out_ports.len()];
    let mut mean_mags = vec![0.0_f64; out_ports.len()];
    for (_, _, _, _, s_mat, _) in &per_freq_sols {
        for (mi, &p) in out_ports.iter().enumerate() {
            mean_mags[mi] += s_mat[p][in_port].norm_sqr() / nf;
        }
    }

    let objective = if let Some(target_opt) = single_target {
        let m = mean_mags[0];
        aux_scalars.insert("S_mag_sq".into(), m);
        match target_opt {
            None => {
                port_weights[0] = 1.0 / nf;
                m
            }
            Some(t) => {
                port_weights[0] = (m - t) / nf;
                0.5 * (m - t) * (m - t)
            }
        }
    } else {
        let mut obj = 0.0;
        for (mi, &p) in out_ports.iter().enumerate() {
            aux_scalars.insert(format!("S_{p}_{in_port}_mag_sq"), mean_mags[mi]);
            let diff = mean_mags[mi] - effective_targets[mi];
            obj += 0.5 * diff * diff;
            port_weights[mi] = diff / nf;
        }
        obj
    };

    let adj_freqs: Vec<PiezoDrivenFreqAdjoint> = per_freq_sols
        .into_iter()
        .map(|(_, omega, x_cols, z_rows, s_mat, u_mat)| {
            let mut gs_col = vec![c(0.0, 0.0); p_ports];
            for (mi, &p) in out_ports.iter().enumerate() {
                gs_col[p] += s_mat[p][in_port].conj() * (2.0 * port_weights[mi]);
            }
            let mut wy_mat = vec![vec![c(0.0, 0.0); p_ports]; p_ports];
            for a in 0..p_ports {
                let u_gs_a: C = (0..p_ports).map(|p| u_mat[p][a] * gs_col[p]).sum();
                for b in 0..p_ports {
                    wy_mat[a][b] = u_gs_a * u_mat[b][in_port] * (-2.0 * sqrt_z0[a] * sqrt_z0[b]);
                }
            }
            PiezoDrivenFreqAdjoint { omega, x_cols, z_rows, wy_mat }
        })
        .collect();

    let char_len = {
        let (lo, hi) = simplex.bbox();
        (0..simplex.dim).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let contract_driven = |asm_p: &PiezoDrivenAssembly, asm_m: &PiezoDrivenAssembly, inv_2h: C| -> f64 {
        let mut total_g = 0.0;
        for pf in &adj_freqs {
            let a_p = asm_p.assemble_unscaled_at(pf.omega);
            let a_m = asm_m.assemble_unscaled_at(pf.omega);
            let da = CCsr::axpby(inv_2h, &a_p, -inv_2h, &a_m);
            let dax_cols: Vec<Vec<C>> = (0..p_ports).map(|b| da.matvec(&pf.x_cols[b])).collect();
            let scale_w = c(0.0, -pf.omega);
            for a in 0..p_ports {
                let br_p = asm_p.b_recv_unscaled.as_ref().map_or(&asm_p.b_drive_unscaled[a], |v| &v[a]);
                let br_m = asm_m.b_recv_unscaled.as_ref().map_or(&asm_m.b_drive_unscaled[a], |v| &v[a]);
                for b in 0..p_ports {
                    let wt = pf.wy_mat[a][b] * scale_w;
                    let dk_pp = (asm_p.k_pp[a][b] - asm_m.k_pp[a][b]) * inv_2h;
                    let dbr_x: C =
                        br_p.iter().zip(br_m).zip(&pf.x_cols[b]).map(|((&rp, &rm), &xb)| (rp - rm) * inv_2h * xb).sum();
                    let z_dbd: C = pf.z_rows[a]
                        .iter()
                        .zip(asm_p.b_drive_unscaled[b].iter().zip(&asm_m.b_drive_unscaled[b]))
                        .map(|(&za, (&dp, &dm))| za * (dp - dm) * inv_2h)
                        .sum();
                    let z_dax: C = pf.z_rows[a].iter().zip(&dax_cols[b]).map(|(&za, &dx)| za * dx).sum();
                    total_g += (wt * (dk_pp - dbr_x - z_dbd + z_dax)).re;
                }
            }
        }
        total_g
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());

    for param in &req.params {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                let (prob_p, prob_m, h) = perturb_piezo_material(base_problem, &doms, property)?;
                let asm_p = assemble_piezo_driven(&simplex, &prob_p).map_err(Error::from_kernel)?;
                let asm_m = assemble_piezo_driven(&simplex, &prob_m).map_err(Error::from_kernel)?;
                let g = contract_driven(&asm_p, &asm_m, c(1.0 / (2.0 * h), 0.0));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_simplex_mesh(&simplex, h, vel).map_err(Error::from_kernel)?;
                let mm = displace_simplex_mesh(&simplex, -h, vel).map_err(Error::from_kernel)?;
                let asm_p = assemble_piezo_driven(&mp, base_problem).map_err(Error::from_kernel)?;
                let asm_m = assemble_piezo_driven(&mm, base_problem).map_err(Error::from_kernel)?;
                let g = contract_driven(&asm_p, &asm_m, c(1.0 / (2.0 * h), 0.0));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { .. } => unreachable!(),
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities: BTreeMap::new(),
        volume_fractions: BTreeMap::new(),
        volume_fraction_gradients: BTreeMap::new(),
        mode_basis: None,
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}

// ---------------------------------------------------------------------------
// High-order 3D (`p = 3..=8`) solid & piezoelectric sensitivities
// ---------------------------------------------------------------------------

fn sms_hp_err(text: String) -> Error {
    if let Some(rest) = text.strip_prefix("unsupported: ") {
        Error::Unsupported(rest.to_owned())
    } else {
        Error::from_kernel(text)
    }
}

fn static_hp_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    let SensitivityObjective::Compliance { target } = &req.objective else {
        return Err(Error::Unsupported(format!("sms static supports Compliance objective, got '{:?}'", req.objective)));
    };
    let mixed = mesh.discretise_mixed().map_err(Error::from_kernel)?;
    let topo_states = build_topology_states_mixed(&mixed, ctx, req)?;
    let mut k_scales: Vec<(usize, f64)> = Vec::new();
    for (idx, param) in req.params.iter().enumerate() {
        if let DesignParam::TopologyDensity { simp_penalty, ramp_q, val_min, val_max, .. } = param {
            let ts = &topo_states[&idx];
            for (&c_idx, &rb) in ts.filter.design_cells().iter().zip(&ts.rho_bar) {
                let (scale, _) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                k_scales.push((c_idx, scale));
            }
        }
    }
    let ks_ref = (!k_scales.is_empty()).then_some(k_scales.as_slice());

    let asm = assemble_solid_hp_for_sens(&mixed, base_problem, false, ks_ref, None).map_err(sms_hp_err)?;
    let n = asm.k.nrows();
    let mut u_full = vec![0.0; n];
    let mut lam_full = vec![0.0; n];

    let comp = if let Some((ref red, ref g_vals)) = asm.red {
        let nred = red.n_reduced();
        if nred == 0 {
            u_full.copy_from_slice(g_vals);
        } else {
            let kr = red.congruence_real(&asm.k).map_err(Error::from_kernel)?;
            let rhs_r = red.lift_rhs(&asm.k, &asm.f, g_vals);
            let f_c: Vec<C> = asm.f.iter().map(|&v| c(v, 0.0)).collect();
            let adj_r: Vec<f64> = red.restrict_rhs(&f_c).into_iter().map(|z| z.re).collect();
            let solver = DirectSolver::new(&kr, true).map_err(Error::from_kernel)?;
            let u_r = solver.try_solve(&rhs_r).map_err(Error::from_kernel)?;
            let l_r = solver.try_solve(&adj_r).map_err(Error::from_kernel)?;
            u_full = red.expand_with(&u_r, g_vals);
            let l_c: Vec<C> = l_r.iter().map(|&v| c(v, 0.0)).collect();
            lam_full = red.expand(&l_c).into_iter().map(|z| z.re).collect();
        }
        asm.f.iter().zip(&u_full).map(|(fi, ui)| fi * ui).sum()
    } else {
        let free = free_dofs(n, &asm.fixed);
        for (&d, &v) in asm.fixed.iter().zip(&asm.fixed_vals) {
            u_full[d] = v;
        }
        if asm.fixed_vals.iter().all(|&v| v == 0.0) && !free.is_empty() {
            let kff = asm.k.submatrix(&free, &free);
            let ff: Vec<f64> = free.iter().map(|&gi| asm.f[gi]).collect();
            let (c_val, _, uf) =
                adjoint_gradient(&kff, &ff, &ff, 0, |_, _| Vec::new(), |_| None, Definiteness::PositiveDefinite)
                    .map_err(|e| Error::Solver(e.to_string()))?;
            for (a, &gi) in free.iter().enumerate() {
                u_full[gi] = uf[a];
                lam_full[gi] = uf[a];
            }
            c_val
        } else {
            if !free.is_empty() {
                let kff = asm.k.submatrix(&free, &free);
                let kfx = asm.k.submatrix(&free, &asm.fixed);
                let kx = kfx.matvec(&asm.fixed_vals);
                let rhs: Vec<f64> = free.iter().enumerate().map(|(a, &gi)| asm.f[gi] - kx[a]).collect();
                let solver = DirectSolver::new(&kff, true).map_err(Error::from_kernel)?;
                let uf = solver.try_solve(&rhs).map_err(Error::from_kernel)?;
                let gf: Vec<f64> = free.iter().map(|&gi| asm.f[gi]).collect();
                let lf = solver.try_solve(&gf).map_err(Error::from_kernel)?;
                for (a, &gi) in free.iter().enumerate() {
                    u_full[gi] = uf[a];
                    lam_full[gi] = lf[a];
                }
            }
            asm.f.iter().zip(&u_full).map(|(fi, ui)| fi * ui).sum()
        }
    };

    let mut aux_scalars = BTreeMap::new();
    aux_scalars.insert("compliance".into(), comp);
    let (objective, chain_mult) = match target {
        Some(t) => (0.5 * (comp - t).powi(2), comp - t),
        None => (comp, 1.0),
    };

    let char_len = {
        let (lo, hi) = mixed.bbox();
        (0..3).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let contract_static = |kp: &Csr, km: &Csr, fp: &[f64], fm: &[f64], inv_2h: f64| -> f64 {
        let dk = Csr::axpby(inv_2h, kp, -inv_2h, km);
        let dku = dk.matvec(&u_full);
        let mut acc = 0.0;
        for i in 0..n {
            let df_i = (fp[i] - fm[i]) * inv_2h;
            acc += df_i * u_full[i] + lam_full[i] * (df_i - dku[i]);
        }
        chain_mult * acc
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());
    let mut projected_densities = BTreeMap::new();
    let mut volume_fractions = BTreeMap::new();
    let mut volume_fraction_gradients = BTreeMap::new();

    for (idx, param) in req.params.iter().enumerate() {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                if doms.is_empty() {
                    return Err(Error::invalid(format!("region '{region}' resolved to no mesh domains")));
                }
                let p0 = base_problem.materials.get(doms[0], property).ok_or_else(|| {
                    Error::invalid(format!("material property '{property}' not set on region '{region}'"))
                })?;
                let h = 3e-5 * p0.abs().max(1.0);
                let inv_2h = 1.0 / (2.0 * h);
                let mut prob_p = base_problem.clone();
                let mut prob_m = base_problem.clone();
                for &d in &doms {
                    prob_p.materials.domains.entry(d).or_default().insert(property.clone(), p0 + h);
                    prob_m.materials.domains.entry(d).or_default().insert(property.clone(), p0 - h);
                }
                let asm_p = assemble_solid_hp_for_sens(&mixed, &prob_p, false, ks_ref, None).map_err(sms_hp_err)?;
                let asm_m = assemble_solid_hp_for_sens(&mixed, &prob_m, false, ks_ref, None).map_err(sms_hp_err)?;
                let load_unchanged = asm_p.f.iter().zip(&asm_m.f).all(|(a, b)| (a - b).abs() == 0.0);
                let g = if load_unchanged {
                    let all_cells: Vec<usize> = (0..mixed.n_cells()).collect();
                    let cp_all = crate::solid::problem_cell_stiffness(&prob_p, &mixed.cell_labels)
                        .map_err(Error::from_kernel)?;
                    let cm_all = crate::solid::problem_cell_stiffness(&prob_m, &mixed.cell_labels)
                        .map_err(Error::from_kernel)?;
                    let mut dc6: Vec<M6> = cp_all
                        .iter()
                        .zip(&cm_all)
                        .map(|(cp, cm)| {
                            let mut d6 = [[0.0; 6]; 6];
                            for r in 0..6 {
                                for c_i in 0..6 {
                                    d6[r][c_i] = (cp[r][c_i] - cm[r][c_i]) * inv_2h;
                                }
                            }
                            d6
                        })
                        .collect();
                    for &(c_idx, sc) in &k_scales {
                        dc6[c_idx] = scale_m6(&dc6[c_idx], sc);
                    }
                    let edots = hp_cell_elastic_strain_dots(&mixed, &asm.dof_map, &dc6, &lam_full, &u_full, &all_cells);
                    -chain_mult * edots.iter().sum::<f64>()
                } else {
                    contract_static(&asm_p.k, &asm_m.k, &asm_p.f, &asm_m.f, inv_2h)
                };
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_mesh(mesh, h, vel)
                    .map_err(Error::from_kernel)?
                    .discretise_mixed()
                    .map_err(Error::from_kernel)?;
                let mm = displace_mesh(mesh, -h, vel)
                    .map_err(Error::from_kernel)?
                    .discretise_mixed()
                    .map_err(Error::from_kernel)?;
                let asm_p = assemble_solid_hp_for_sens(&mp, base_problem, false, ks_ref, None).map_err(sms_hp_err)?;
                let asm_m = assemble_solid_hp_for_sens(&mm, base_problem, false, ks_ref, None).map_err(sms_hp_err)?;
                debug_assert_eq!(asm_p.dof_map.n_dofs, asm.dof_map.n_dofs);
                debug_assert_eq!(asm_m.dof_map.n_dofs, asm.dof_map.n_dofs);
                let g = contract_static(&asm_p.k, &asm_m.k, &asm_p.f, &asm_m.f, 1.0 / (2.0 * h));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { simp_penalty, ramp_q, val_min, val_max, .. } => {
                let ts = &topo_states[&idx];
                let dcells = ts.filter.design_cells();
                let edots = hp_cell_elastic_strain_dots(&mixed, &asm.dof_map, &asm.base_c6, &lam_full, &u_full, dcells);
                let dj_dbar: Vec<f64> = ts
                    .rho_bar
                    .iter()
                    .zip(&edots)
                    .map(|(&rb, &edot)| {
                        let (_, dw) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                        chain_mult * (-dw * edot)
                    })
                    .collect();
                let g_rho = ts.pullback(&dj_dbar)?;
                let (vf, vf_grad) = ts.volume_fraction_and_grad()?;
                aux_scalars.insert(format!("volume_fraction_{idx}"), vf);
                projected_densities.insert(idx, ts.rho_bar.clone());
                volume_fractions.insert(idx, vf);
                volume_fraction_gradients.insert(idx, vf_grad);
                flat_gradient.extend_from_slice(&g_rho);
                gradients.push(g_rho);
            }
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities,
        volume_fractions,
        volume_fraction_gradients,
        mode_basis: None,
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}

fn eigen_solid_hp_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    let Study::Eigenfrequency { n_modes, f_search } = base_problem.study else {
        return Err(Error::invalid("expected Eigenfrequency study"));
    };
    let mixed = mesh.discretise_mixed().map_err(Error::from_kernel)?;
    let topo_states = build_topology_states_mixed(&mixed, ctx, req)?;
    let mut k_scales: Vec<(usize, f64)> = Vec::new();
    let mut m_scales: Vec<(usize, f64)> = Vec::new();
    for (idx, param) in req.params.iter().enumerate() {
        if let DesignParam::TopologyDensity { simp_penalty, ramp_q, val_min, val_max, .. } = param {
            let ts = &topo_states[&idx];
            for (&c_idx, &rb) in ts.filter.design_cells().iter().zip(&ts.rho_bar) {
                let (ks, _) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                let (ms, _) = simp_interpolate(rb, (*val_min).max(1e-6), *val_max, 1.0);
                k_scales.push((c_idx, ks));
                m_scales.push((c_idx, ms));
            }
        }
    }
    let ks_ref = (!k_scales.is_empty()).then_some(k_scales.as_slice());
    let ms_ref = (!m_scales.is_empty()).then_some(m_scales.as_slice());

    let asm = assemble_solid_hp_for_sens(&mixed, base_problem, true, ks_ref, ms_ref).map_err(sms_hp_err)?;
    let m_full = asm.m.as_ref().expect("mass assembled for eigenfrequency");
    let n = asm.k.nrows();
    let free = free_dofs(n, &asm.fixed);
    let mode_idx = target_mode_index(&req.objective);
    let ask_modes = n_modes.max(mode_idx + 1);
    let kff = asm.k.submatrix(&free, &free);
    let mff = m_full.submatrix(&free, &free);
    let sigma = if f_search > 0.0 { (2.0 * PI * f_search).powi(2) } else { -1.0 };
    let pairs = if crate::diag::use_small_dense_gep(free.len(), ask_modes) {
        crate::diag::dense_gep_real_spd(&kff, &mff, sigma, ask_modes).map_err(Error::from_kernel)?
    } else {
        if ask_modes + 1 >= free.len() {
            return Err(Error::invalid("requested mode count exceeds free degrees of freedom"));
        }
        eigs_sym(&kff, &mff, sigma, ask_modes, &EigOpts::default(), None).map_err(Error::from_kernel)?
    };

    let mut order_idx: Vec<usize> = (0..pairs.values.len()).collect();
    order_idx.sort_by(|&a, &b| pairs.values[a].total_cmp(&pairs.values[b]));
    let mut evals: Vec<C> = order_idx.iter().map(|&i| c(pairs.values[i], 0.0)).collect();
    let mut evecs: Vec<Vec<C>> =
        order_idx.iter().map(|&i| pairs.vectors[i].iter().map(|&v| c(v, 0.0)).collect()).collect();

    let mf_c = mff.to_complex();
    if let Some(ref ref_basis) = req.reference_modes {
        if ref_basis.eigenvectors.len() == evecs.len()
            && ref_basis.eigenvectors.first().is_some_and(|v| v.len() == free.len())
        {
            let matched = match_modes(&ref_basis.eigenvectors, &evecs, Some(&mf_c), 0.1, 0.05);
            let old_evals = evals.clone();
            let old_evecs = evecs.clone();
            for (old_k, &new_j) in matched.assignment.iter().enumerate() {
                evals[old_k] = old_evals[new_j];
                evecs[old_k] = old_evecs[new_j].clone();
            }
        }
    }

    if mode_idx >= evals.len() {
        return Err(Error::invalid(format!("requested mode {mode_idx} not found (converged {} modes)", evals.len())));
    }
    let lambda = evals[mode_idx];
    let x_free = &evecs[mode_idx];
    let y_free = x_free.clone();
    let f_hz = c(lambda.re.max(0.0).sqrt() / (2.0 * PI), 0.0);
    if f_hz.re <= 1e-12 {
        return Err(Error::invalid(
            "target mode is a zero-frequency rigid-body mode; add fixed boundary constraints or select a higher mode",
        ));
    }

    let (objective, df_weight, mut aux_scalars) = eval_freq_or_q_objective(&req.objective, f_hz)?;
    let dlam_to_df = c(1.0 / (8.0 * PI * PI * f_hz.re), 0.0);
    let cluster = detect_degenerate_cluster(&evals, mode_idx, 1e-5);
    let cluster_rank = cluster.iter().position(|&i| i == mode_idx).unwrap_or(0);
    let is_degenerate = cluster.len() > 1;
    if is_degenerate {
        aux_scalars.insert("degenerate_cluster_size".into(), cluster.len() as f64);
    }
    let x_cluster: Vec<Vec<C>> = cluster.iter().map(|&i| evecs[i].clone()).collect();
    let y_cluster: Vec<Vec<C>> = x_cluster.clone();

    let mut x_full = vec![c(0.0, 0.0); n];
    for (a, &gi) in free.iter().enumerate() {
        x_full[gi] = x_free[a];
    }
    let mx_f = mf_c.matvec(x_free);
    let denom_ymx: C = y_free.iter().zip(&mx_f).map(|(&yi, &mxi)| yi.conj() * mxi).sum();

    let char_len = {
        let (lo, hi) = mixed.bbox();
        (0..3).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());
    let mut projected_densities = BTreeMap::new();
    let mut volume_fractions = BTreeMap::new();
    let mut volume_fraction_gradients = BTreeMap::new();

    for (idx, param) in req.params.iter().enumerate() {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                if doms.is_empty() {
                    return Err(Error::invalid(format!("region '{region}' resolved to no mesh domains")));
                }
                let p0 = base_problem.materials.get(doms[0], property).ok_or_else(|| {
                    Error::invalid(format!("material property '{property}' not set on region '{region}'"))
                })?;
                let h = 1e-6 * p0.abs().max(1e-6);
                let mut prob_p = base_problem.clone();
                let mut prob_m = base_problem.clone();
                for &dom in &doms {
                    prob_p.materials.domains.entry(dom).or_default().insert(property.clone(), p0 + h);
                    prob_m.materials.domains.entry(dom).or_default().insert(property.clone(), p0 - h);
                }
                let asm_p = assemble_solid_hp_for_sens(&mixed, &prob_p, true, ks_ref, ms_ref).map_err(sms_hp_err)?;
                let asm_m = assemble_solid_hp_for_sens(&mixed, &prob_m, true, ks_ref, ms_ref).map_err(sms_hp_err)?;
                let inv_2h = 1.0 / (2.0 * h);
                let dk_f = asm_p
                    .k
                    .submatrix(&free, &free)
                    .add_scaled(&asm_m.k.submatrix(&free, &free), -1.0)
                    .scaled(inv_2h)
                    .to_complex();
                let dm_f = asm_p
                    .m
                    .as_ref()
                    .unwrap()
                    .submatrix(&free, &free)
                    .add_scaled(&asm_m.m.as_ref().unwrap().submatrix(&free, &free), -1.0)
                    .scaled(inv_2h)
                    .to_complex();
                let g = if is_degenerate {
                    let deg = degenerate_eigenvalue_derivative(
                        lambda,
                        &x_cluster,
                        &y_cluster,
                        Some(&mf_c),
                        &dk_f,
                        Some(&dm_f),
                    )
                    .map_err(|e| Error::Solver(e.to_string()))?;
                    select_degenerate_branch(
                        &deg.directional_derivatives,
                        cluster_rank,
                        dlam_to_df,
                        df_weight,
                        idx,
                        &mut aux_scalars,
                    )
                } else {
                    let dlam = eigenvalue_derivative(lambda, x_free, &y_free, Some(&mf_c), &dk_f, Some(&dm_f));
                    let df = dlam * dlam_to_df;
                    df_weight.re * df.re + df_weight.im * df.im
                };
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_mesh(mesh, h, vel)
                    .map_err(Error::from_kernel)?
                    .discretise_mixed()
                    .map_err(Error::from_kernel)?;
                let mm = displace_mesh(mesh, -h, vel)
                    .map_err(Error::from_kernel)?
                    .discretise_mixed()
                    .map_err(Error::from_kernel)?;
                let asm_p = assemble_solid_hp_for_sens(&mp, base_problem, true, ks_ref, ms_ref).map_err(sms_hp_err)?;
                let asm_m = assemble_solid_hp_for_sens(&mm, base_problem, true, ks_ref, ms_ref).map_err(sms_hp_err)?;
                debug_assert_eq!(asm_p.dof_map.n_dofs, asm.dof_map.n_dofs);
                debug_assert_eq!(asm_m.dof_map.n_dofs, asm.dof_map.n_dofs);
                let inv_2h = 1.0 / (2.0 * h);
                let dk_f = asm_p
                    .k
                    .submatrix(&free, &free)
                    .add_scaled(&asm_m.k.submatrix(&free, &free), -1.0)
                    .scaled(inv_2h)
                    .to_complex();
                let dm_f = asm_p
                    .m
                    .as_ref()
                    .unwrap()
                    .submatrix(&free, &free)
                    .add_scaled(&asm_m.m.as_ref().unwrap().submatrix(&free, &free), -1.0)
                    .scaled(inv_2h)
                    .to_complex();
                let g = if is_degenerate {
                    let deg = degenerate_eigenvalue_derivative(
                        lambda,
                        &x_cluster,
                        &y_cluster,
                        Some(&mf_c),
                        &dk_f,
                        Some(&dm_f),
                    )
                    .map_err(|e| Error::Solver(e.to_string()))?;
                    select_degenerate_branch(
                        &deg.directional_derivatives,
                        cluster_rank,
                        dlam_to_df,
                        df_weight,
                        idx,
                        &mut aux_scalars,
                    )
                } else {
                    let dlam = eigenvalue_derivative(lambda, x_free, &y_free, Some(&mf_c), &dk_f, Some(&dm_f));
                    let df = dlam * dlam_to_df;
                    df_weight.re * df.re + df_weight.im * df.im
                };
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { simp_penalty, ramp_q, val_min, val_max, .. } => {
                let ts = &topo_states[&idx];
                let dcells = ts.filter.design_cells();
                let dj_dbar: Vec<f64> = if is_degenerate {
                    let (xb, yb) = biorthogonalize_cluster(&x_cluster, &y_cluster, Some(&mf_c))
                        .map_err(|e| Error::Solver(e.to_string()))?;
                    let mc = cluster.len();
                    let expand_vec = |xf: &[C]| -> Vec<C> {
                        let mut out = vec![c(0.0, 0.0); n];
                        for (a, &gi) in free.iter().enumerate() {
                            out[gi] = xf[a];
                        }
                        out
                    };
                    if mc <= 4 {
                        let x_fulls: Vec<Vec<C>> = xb.iter().map(|v| expand_vec(v)).collect();
                        let y_fulls: Vec<Vec<C>> = yb.iter().map(|v| expand_vec(v)).collect();
                        let mut pair_dots = vec![vec![Vec::new(); mc]; mc];
                        for a in 0..mc {
                            for b in 0..mc {
                                pair_dots[a][b] = hp_cell_elastic_complex_dots(
                                    &mixed,
                                    &asm.dof_map,
                                    &asm.base_c6,
                                    &asm.base_rho,
                                    &y_fulls[a],
                                    &x_fulls[b],
                                    dcells,
                                );
                            }
                        }
                        let mut h_cells = Vec::with_capacity(dcells.len());
                        for (slot, &rb) in ts.rho_bar.iter().enumerate() {
                            let (_, dk_w) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                            let (_, dm_w) = simp_interpolate(rb, (*val_min).max(1e-6), *val_max, 1.0);
                            let mut h_cell = vec![vec![c(0.0, 0.0); mc]; mc];
                            for a in 0..mc {
                                for b in 0..mc {
                                    let (k_dot, m_dot) = pair_dots[a][b][slot];
                                    h_cell[a][b] = k_dot * dk_w - lambda * m_dot * dm_w;
                                }
                            }
                            h_cells.push(h_cell);
                        }
                        let (dir_dlam, per_cell) = rotated_cluster_cell_derivatives(&h_cells, cluster_rank)
                            .map_err(|e| Error::Solver(e.to_string()))?;
                        let _ = select_degenerate_branch(
                            &dir_dlam,
                            cluster_rank,
                            dlam_to_df,
                            df_weight,
                            idx,
                            &mut aux_scalars,
                        );
                        per_cell
                            .into_iter()
                            .map(|dlam| {
                                let df = dlam * dlam_to_df;
                                df_weight.re * df.re + df_weight.im * df.im
                            })
                            .collect()
                    } else {
                        let xf_r = expand_vec(&xb[cluster_rank]);
                        let yf_r = expand_vec(&yb[cluster_rank]);
                        let km_dots = hp_cell_elastic_complex_dots(
                            &mixed,
                            &asm.dof_map,
                            &asm.base_c6,
                            &asm.base_rho,
                            &yf_r,
                            &xf_r,
                            dcells,
                        );
                        ts.rho_bar
                            .iter()
                            .zip(&km_dots)
                            .map(|(&rb, &(k_dot, m_dot))| {
                                let (_, dk_w) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                                let (_, dm_w) = simp_interpolate(rb, (*val_min).max(1e-6), *val_max, 1.0);
                                let dlam = k_dot * dk_w - lambda * m_dot * dm_w;
                                let df = dlam * dlam_to_df;
                                df_weight.re * df.re + df_weight.im * df.im
                            })
                            .collect()
                    }
                } else {
                    let km_dots = hp_cell_elastic_complex_dots(
                        &mixed,
                        &asm.dof_map,
                        &asm.base_c6,
                        &asm.base_rho,
                        &x_full,
                        &x_full,
                        dcells,
                    );
                    ts.rho_bar
                        .iter()
                        .zip(&km_dots)
                        .map(|(&rb, &(k_dot, m_dot))| {
                            let (_, dk_w) = eval_scalar_interp(rb, *val_min, *val_max, *simp_penalty, *ramp_q);
                            let (_, dm_w) = simp_interpolate(rb, (*val_min).max(1e-6), *val_max, 1.0);
                            let dlam = (k_dot * dk_w - lambda * m_dot * dm_w) / denom_ymx;
                            let df = dlam * dlam_to_df;
                            df_weight.re * df.re + df_weight.im * df.im
                        })
                        .collect()
                };
                let g_rho = ts.pullback(&dj_dbar)?;
                let (vf, vf_grad) = ts.volume_fraction_and_grad()?;
                aux_scalars.insert(format!("volume_fraction_{idx}"), vf);
                projected_densities.insert(idx, ts.rho_bar.clone());
                volume_fractions.insert(idx, vf);
                volume_fraction_gradients.insert(idx, vf_grad);
                flat_gradient.extend_from_slice(&g_rho);
                gradients.push(g_rho);
            }
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities,
        volume_fractions,
        volume_fraction_gradients,
        mode_basis: Some(TrackedModeBasis { eigenvalues: evals, eigenvectors: evecs, mass_matrix: Some(mf_c) }),
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}

fn piezo_static_hp_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    if req.params.iter().any(|p| matches!(p, DesignParam::TopologyDensity { .. })) {
        return Err(Error::Unsupported(
            "topology_density on piezoelectric studies is not yet enabled; use MaterialScalar or ParamVar".into(),
        ));
    }
    let SensitivityObjective::Compliance { target } = &req.objective else {
        return Err(Error::Unsupported(format!(
            "sms piezoelectric static supports Compliance objective, got '{:?}'",
            req.objective
        )));
    };
    let mixed = mesh.discretise_mixed().map_err(Error::from_kernel)?;
    let asm = assemble_piezo_hp_for_sens(&mixed, base_problem, false).map_err(sms_hp_err)?;
    let f_full_c: Vec<C> = asm.f_full.iter().map(|&v| c(v, 0.0)).collect();
    let adj_rhs_red: Vec<f64> = asm.constraints.red_all.restrict_rhs(&f_full_c).into_iter().map(|z| z.re).collect();
    let (x_red, lam_red) = if asm.n_tot_red == 0 {
        (Vec::new(), Vec::new())
    } else {
        let solver = DirectSolver::new(&asm.k_red, false).map_err(Error::from_kernel)?;
        let xr = solver.try_solve(&asm.rhs_red).map_err(Error::from_kernel)?;
        let lr = solver.try_solve(&adj_rhs_red).map_err(Error::from_kernel)?;
        (xr, lr)
    };
    let x_full = asm.constraints.red_all.expand_with(&x_red, &asm.constraints.g_all);

    let comp: f64 = asm.f_full.iter().zip(&x_full).map(|(&fi, &xi)| fi * xi).sum();
    let mut aux_scalars = BTreeMap::new();
    aux_scalars.insert("compliance".into(), comp);
    let (objective, chain_mult) = match target {
        Some(t) => (0.5 * (comp - t).powi(2), comp - t),
        None => (comp, 1.0),
    };

    let char_len = {
        let (lo, hi) = mixed.bbox();
        (0..3).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let contract = |asm_p: &crate::hp_piezo::PiezoHpAssembly,
                    asm_m: &crate::hp_piezo::PiezoHpAssembly,
                    inv_2h: f64|
     -> f64 {
        let df_x: f64 =
            asm_p.f_full.iter().zip(&asm_m.f_full).zip(&x_full).map(|((&fp, &fm), &xi)| (fp - fm) * inv_2h * xi).sum();
        let f_dg: f64 = asm
            .f_full
            .iter()
            .zip(asm_p.constraints.g_all.iter().zip(&asm_m.constraints.g_all))
            .map(|(&fi, (&gp, &gm))| fi * (gp - gm) * inv_2h)
            .sum();
        let dk = Csr::axpby(inv_2h, &asm_p.k_red, -inv_2h, &asm_m.k_red);
        let dk_x = dk.matvec(&x_red);
        let adj: f64 = lam_red
            .iter()
            .zip(asm_p.rhs_red.iter().zip(&asm_m.rhs_red))
            .zip(&dk_x)
            .map(|((&li, (&rp, &rm)), &dkxi)| li * ((rp - rm) * inv_2h - dkxi))
            .sum();
        chain_mult * (df_x + f_dg + adj)
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());

    for param in &req.params {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                let (prob_p, prob_m, h) = perturb_piezo_material(base_problem, &doms, property)?;
                let asm_p = assemble_piezo_hp_for_sens(&mixed, &prob_p, false).map_err(sms_hp_err)?;
                let asm_m = assemble_piezo_hp_for_sens(&mixed, &prob_m, false).map_err(sms_hp_err)?;
                let g = contract(&asm_p, &asm_m, 1.0 / (2.0 * h));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_mesh(mesh, h, vel)
                    .map_err(Error::from_kernel)?
                    .discretise_mixed()
                    .map_err(Error::from_kernel)?;
                let mm = displace_mesh(mesh, -h, vel)
                    .map_err(Error::from_kernel)?
                    .discretise_mixed()
                    .map_err(Error::from_kernel)?;
                let asm_p = assemble_piezo_hp_for_sens(&mp, base_problem, false).map_err(sms_hp_err)?;
                let asm_m = assemble_piezo_hp_for_sens(&mm, base_problem, false).map_err(sms_hp_err)?;
                debug_assert_eq!(asm_p.n_tot_red, asm.n_tot_red);
                debug_assert_eq!(asm_m.n_tot_red, asm.n_tot_red);
                let g = contract(&asm_p, &asm_m, 1.0 / (2.0 * h));
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { .. } => unreachable!(),
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities: BTreeMap::new(),
        volume_fractions: BTreeMap::new(),
        volume_fraction_gradients: BTreeMap::new(),
        mode_basis: None,
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}

fn piezo_eigen_hp_sensitivity(
    mesh: &Mesh,
    ctx: &mut Ctx,
    base_problem: &Problem,
    req: &SensitivityRequest,
) -> Result<SensitivityReport, Error> {
    if req.params.iter().any(|p| matches!(p, DesignParam::TopologyDensity { .. })) {
        return Err(Error::Unsupported(
            "topology_density on piezoelectric eigenfrequency is not yet enabled; use MaterialScalar or ParamVar"
                .into(),
        ));
    }
    let Study::Eigenfrequency { n_modes, f_search } = base_problem.study else {
        return Err(Error::invalid("expected Eigenfrequency study"));
    };
    let mixed = mesh.discretise_mixed().map_err(Error::from_kernel)?;
    let asm = assemble_piezo_hp_for_sens(&mixed, base_problem, true).map_err(sms_hp_err)?;
    let m_uu_red = asm.m_uu_red.as_ref().expect("mass assembled for piezo eigenfrequency");
    let k_pp_red = sub_csr(&asm.k_red, asm.n_u_red, asm.n_tot_red, asm.n_u_red, asm.n_tot_red);
    let k_pu_red = sub_csr(&asm.k_red, asm.n_u_red, asm.n_tot_red, 0, asm.n_u_red);
    let mode_idx = target_mode_index(&req.objective);
    let nm_ask = n_modes.max(mode_idx + 1);
    crate::diag::check_mode_count_for_dofs(nm_ask, asm.n_u_red, "free mechanical dofs").map_err(Error::from_kernel)?;
    let solved = solve_piezo_real_schur(
        asm.n_u_red,
        asm.n_tot_red,
        nm_ask,
        f_search,
        &asm.k_red,
        m_uu_red,
        &k_pp_red,
        &k_pu_red,
    )
    .map_err(Error::from_kernel)?;
    if solved.freqs.is_empty() {
        return Err(Error::Solver("no converged coupled piezoelectric eigenfrequencies found".into()));
    }

    let k_red_c = asm.k_red.to_complex();
    let m_full = pad_block_to(&m_uu_red.to_complex(), asm.n_u_red, asm.n_tot_red);
    let mut freqs: Vec<C> = solved.freqs.iter().map(|&f| c(f, 0.0)).collect();
    let mut red_vecs: Vec<Vec<C>> =
        solved.reduced_vecs.iter().map(|v| v.iter().map(|&x| c(x, 0.0)).collect()).collect();
    let mut evals: Vec<C> = freqs
        .iter()
        .map(|&f| {
            let w = f * (2.0 * PI);
            w * w
        })
        .collect();

    if let Some(ref ref_basis) = req.reference_modes {
        if ref_basis.eigenvectors.len() == red_vecs.len()
            && ref_basis.eigenvectors.first().is_some_and(|v| v.len() == asm.n_tot_red)
        {
            let matched = match_modes(&ref_basis.eigenvectors, &red_vecs, Some(&m_full), 0.1, 0.05);
            let (old_f, old_e, old_x) = (freqs.clone(), evals.clone(), red_vecs.clone());
            for (ok, &nj) in matched.assignment.iter().enumerate() {
                freqs[ok] = old_f[nj];
                evals[ok] = old_e[nj];
                red_vecs[ok] = old_x[nj].clone();
            }
        }
    }
    if mode_idx >= freqs.len() {
        return Err(Error::invalid(format!(
            "requested mode {mode_idx} out of range (converged {} modes)",
            freqs.len()
        )));
    }

    let mut f_val = freqs[mode_idx];
    let mut lambda = evals[mode_idx];
    let x_polished = red_vecs[mode_idx].clone();
    let cluster = detect_degenerate_cluster(&evals, mode_idx, 1e-5);
    let cluster_rank = cluster.iter().position(|&i| i == mode_idx).unwrap_or(0);
    let is_degenerate = cluster.len() > 1;
    if !is_degenerate {
        let kx = k_red_c.matvec(&x_polished);
        let mx = m_full.matvec(&x_polished);
        let ykx: C = x_polished.iter().zip(&kx).map(|(&yi, &kxi)| yi.conj() * kxi).sum();
        let ymx: C = x_polished.iter().zip(&mx).map(|(&yi, &mxi)| yi.conj() * mxi).sum();
        if ymx.norm() > 1e-30 {
            let lam_rq = ykx / ymx;
            if lam_rq.re.is_finite() && lam_rq.im.is_finite() {
                lambda = lam_rq;
                let mut ff = lambda.sqrt() / (2.0 * PI);
                if ff.re < 0.0 {
                    ff = -ff;
                }
                f_val = ff;
            }
        }
    }
    let y_free = x_polished.clone();
    let x_cluster: Vec<Vec<C>> =
        if is_degenerate { cluster.iter().map(|&i| red_vecs[i].clone()).collect() } else { Vec::new() };
    let y_cluster: Vec<Vec<C>> = x_cluster.clone();

    let (objective, df_weight, mut aux_scalars) = eval_freq_or_q_objective(&req.objective, f_val)?;
    if is_degenerate {
        aux_scalars.insert("degenerate_cluster_size".into(), cluster.len() as f64);
    }
    let dlam_to_df = c(1.0, 0.0) / (f_val * (8.0 * PI * PI));

    let char_len = {
        let (lo, hi) = mixed.bbox();
        (0..3).map(|a| hi[a] - lo[a]).fold(0.0f64, f64::max).max(1e-9)
    };

    let contract_asm = |idx: usize,
                        asm_p: &crate::hp_piezo::PiezoHpAssembly,
                        asm_m: &crate::hp_piezo::PiezoHpAssembly,
                        inv_2h: C,
                        aux: &mut BTreeMap<String, f64>|
     -> Result<f64, Error> {
        let kp = asm_p.k_red.to_complex();
        let km = asm_m.k_red.to_complex();
        let mp = pad_block_to(&asm_p.m_uu_red.as_ref().unwrap().to_complex(), asm_p.n_u_red, asm_p.n_tot_red);
        let mm = pad_block_to(&asm_m.m_uu_red.as_ref().unwrap().to_complex(), asm_m.n_u_red, asm_m.n_tot_red);
        let dk = CCsr::axpby(inv_2h, &kp, -inv_2h, &km);
        let dm = CCsr::axpby(inv_2h, &mp, -inv_2h, &mm);
        if is_degenerate {
            let deg = degenerate_eigenvalue_derivative(lambda, &x_cluster, &y_cluster, Some(&m_full), &dk, Some(&dm))
                .map_err(|e| Error::Solver(e.to_string()))?;
            Ok(select_degenerate_branch(&deg.directional_derivatives, cluster_rank, dlam_to_df, df_weight, idx, aux))
        } else {
            let dlam = eigenvalue_derivative(lambda, &x_polished, &y_free, Some(&m_full), &dk, Some(&dm));
            let df = dlam * dlam_to_df;
            Ok(df_weight.re * df.re + df_weight.im * df.im)
        }
    };

    let mut gradients = Vec::with_capacity(req.params.len());
    let mut flat_gradient = Vec::new();
    let mut param_names = Vec::with_capacity(req.params.len());

    for (idx, param) in req.params.iter().enumerate() {
        param_names.push(param.label());
        match param {
            DesignParam::MaterialScalar { region, property, .. } => {
                let doms = ctx.resolver.domains(region)?;
                let (prob_p, prob_m, h) = perturb_piezo_material(base_problem, &doms, property)?;
                let asm_p = assemble_piezo_hp_for_sens(&mixed, &prob_p, true).map_err(sms_hp_err)?;
                let asm_m = assemble_piezo_hp_for_sens(&mixed, &prob_m, true).map_err(sms_hp_err)?;
                let g = contract_asm(idx, &asm_p, &asm_m, c(1.0 / (2.0 * h), 0.0), &mut aux_scalars)?;
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::ParamVar { name, .. } => {
                let Some(vel) = req.shape_velocities.get(name) else {
                    return Err(Error::invalid(format!("missing precomputed shape velocity for parameter '{name}'")));
                };
                let h = vel.optimal_step(char_len, 1e-6);
                let mp = displace_mesh(mesh, h, vel)
                    .map_err(Error::from_kernel)?
                    .discretise_mixed()
                    .map_err(Error::from_kernel)?;
                let mm = displace_mesh(mesh, -h, vel)
                    .map_err(Error::from_kernel)?
                    .discretise_mixed()
                    .map_err(Error::from_kernel)?;
                let asm_p = assemble_piezo_hp_for_sens(&mp, base_problem, true).map_err(sms_hp_err)?;
                let asm_m = assemble_piezo_hp_for_sens(&mm, base_problem, true).map_err(sms_hp_err)?;
                debug_assert_eq!(asm_p.n_tot_red, asm.n_tot_red);
                debug_assert_eq!(asm_m.n_tot_red, asm.n_tot_red);
                let g = contract_asm(idx, &asm_p, &asm_m, c(1.0 / (2.0 * h), 0.0), &mut aux_scalars)?;
                gradients.push(vec![g]);
                flat_gradient.push(g);
            }
            DesignParam::TopologyDensity { .. } => unreachable!(),
            DesignParam::EmeSegmentLength { .. } => {
                return Err(Error::invalid("eme_segment_length applies only to ems 'eme' studies"));
            }
        }
    }

    let rep = SensitivityReport {
        objective,
        gradients,
        flat_gradient,
        param_names,
        aux_scalars,
        projected_densities: BTreeMap::new(),
        volume_fractions: BTreeMap::new(),
        volume_fraction_gradients: BTreeMap::new(),
        mode_basis: Some(TrackedModeBasis { eigenvalues: evals, eigenvectors: red_vecs, mass_matrix: Some(m_full) }),
        log: Vec::new(),
    };
    rep.check_finite()?;
    Ok(rep)
}
