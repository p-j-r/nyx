// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Analyses of results as engine commands: a result is solved once, an analysis is a function of it and of the mesh it was solved on
//! (`nyx-analysis`, ADR 56). The window draws the typed `ModeAnalysis`; the MCP server gets the same through `analyse`, as plain JSON.

use crate::engine::Engine;
use crate::meshing::MeshedModel;
use femcore::material::{
    isotropic_stiffness, rotate_m6_textbook, rotate_tensor, rotation, stiffness_global, Anisotropy, Library, M3, M6,
};
use femcore::optical::C0;
use nyx_analysis::{
    analyze_saw_bloch_sweep, analyze_saw_modes, analyze_saw_pair, box_modes_with_params, fit_pce, network_with_params,
    optomechanics_scan_modes, optomechanics_scan_triple_resonances, optomechanics_with_stokes_meshes, saw_with_params,
    tls_participation_quasi_electrostatic, transmission_line_with_vacuum_and_params, uq_cqed_with_companion_and_params,
    Analysis, BackwardScatteringRoute, BeamOverlapAnalysis, BoxModesAnalysis, CapacitanceMatrixAnalysis,
    CavityMetricsAnalysis, DissipationAnalysis, EprAnalysis, FarFieldAnalysis, HamiltonianAnalysis,
    InductanceMatrixAnalysis, JonesAnalysis, KineticInductanceAnalysis, ModeAnalysis, ModeVolumeAnalysis,
    NetworkAnalysis, OptomechanicsAnalysis, OptomechanicsDomainMat, OptomechanicsOptions, PceDistribution, PceOptions,
    PceParamSpec, PiezoResonatorAnalysis, PolarizationAnalysis, SawAnalysis, SawBlochPointInput, SawOptions,
    ThermoOpticAnalysis, ThermoelasticQAnalysis, TlsParticipationAnalysis, TransmissionLineAnalysis,
    TripleResonanceOptions, UqCqedAnalysis, WallLossAnalysis,
};
use nyx_physics::{
    CapacitanceMatrixData, CircuitRom, Ctx, Error, FieldFrame, LabelResolver, MaterialAssign, ProblemSpec, Registry,
    SolveResult, TransferredField,
};
use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::sync::Arc;

type StashedSlot = (String, Arc<MeshedModel>, Arc<SolveResult>, Option<ProblemSpec>);
type SawBlochOwned = (f64, Arc<MeshedModel>, Arc<SolveResult>, Option<Arc<SolveResult>>);

#[inline]
fn solver_to_textbook_m6(m: &M6) -> M6 {
    const TO_SOLVER: [usize; 6] = [0, 1, 2, 4, 5, 3];
    let mut out = [[0.0_f64; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            out[i][j] = m[TO_SOLVER[i]][TO_SOLVER[j]];
        }
    }
    out
}

fn infer_spec_opt_freq_hz(spec: &ProblemSpec) -> Option<f64> {
    spec.study
        .params
        .get("freq")
        .or_else(|| spec.study.params.get("f_search"))
        .or_else(|| spec.params.get("freq"))
        .or_else(|| spec.params.get("f_search"))
        .and_then(Value::as_f64)
        .filter(|f| *f > 0.0 && f.is_finite())
}

fn sample_dfs_temperature_for_model(
    dfs_model: &MeshedModel,
    dfs_res: &SolveResult,
    target_model: &MeshedModel,
    target_result: &SolveResult,
) -> Option<Vec<f64>> {
    let t_vals = extract_dfs_temperature_values(dfs_res)?;
    let dfs_mixed = dfs_model.result_mixed_mesh(dfs_res);
    let target_mixed = target_model.result_mixed_mesh(target_result);
    let same_mesh = femcore::transfer::same_mixed_mesh(&dfs_mixed, &target_mixed);
    let target_order = target_result.field_sample_order();
    let target_space = if target_order <= 1 {
        femcore::fem_mixed::LagrangeSpace::Order1
    } else {
        femcore::fem_mixed::LagrangeSpace::Order2Serendipity
    };
    let target_ndof = femcore::fem_mixed::MixedLagrangeDofMap::new(&target_mixed, target_space).n_dofs;
    if same_mesh && (t_vals.len() == target_ndof || t_vals.len() == target_mixed.n_points()) {
        return Some(t_vals);
    }
    let tf = TransferredField {
        physics: "dfs".into(),
        field: "temperature".into(),
        mesh: dfs_model.mesh().clone(),
        discretisation: None,
        mixed_discretisation: Some(dfs_mixed),
        domain_names: dfs_model.domain_name_map(),
        boundary_names: dfs_model.boundary_name_map(),
        order: dfs_res.field_sample_order(),
        components: 1,
        values: t_vals,
        cell_fields: vec![],
    };
    if let Ok(sampled) =
        tf.sample_dofs_mixed(&target_mixed, &target_model.domain_name_map(), femcore::fem_mixed::LagrangeSpace::Order1)
    {
        if !sampled.values.is_empty() && sampled.found.iter().any(|&ok| ok) {
            return Some(sampled.values);
        }
    }
    None
}

fn extract_dfs_temperature_values(dfs_res: &SolveResult) -> Option<Vec<f64>> {
    let sol = dfs_res.solutions.first()?;
    if let Some(v) = sol.flat("temperature") {
        return Some(v);
    }
    sol.fields
        .iter()
        .find(|f| matches!(f.name.as_str(), "temperature" | "T" | "t"))
        .or_else(|| sol.fields.first())
        .map(|f| f.values.clone())
}

fn mean_positive_temp(tf: Option<&Vec<f64>>) -> Option<f64> {
    let vals = tf?;
    let (mut sum, mut cnt) = (0.0_f64, 0usize);
    for &v in vals {
        if v.is_finite() && v > 0.0 {
            sum += v;
            cnt += 1;
        }
    }
    (cnt > 0).then(|| sum / (cnt as f64))
}

fn extract_dn_dt_by_id(
    spec: &ProblemSpec,
    model: &MeshedModel,
    lib: Option<&Arc<Library>>,
    inferred_lam: Option<f64>,
    t_eval: f64,
    mat_ref_temp: &mut Option<f64>,
) -> std::collections::BTreeMap<i32, f64> {
    let mut dn_dt_by_id: std::collections::BTreeMap<i32, f64> = std::collections::BTreeMap::new();
    for (region, assign) in &spec.materials {
        let Ok(ids) = LabelResolver::domains(model, region) else { continue };
        let inline_dn_dt = assign.inline_overrides().and_then(|m| {
            m.get("dn_dT").or_else(|| m.get("dn_dt")).and_then(|v| match v {
                nyx_physics::PropValue::Scalar(s) => Some(*s),
                _ => None,
            })
        });
        if let Some(slope) = inline_dn_dt {
            for id in ids {
                dn_dt_by_id.insert(id, slope);
            }
        } else if let Some(name) = assign.library_name() {
            if let Some(lib_ref) = lib {
                if let Ok(mat) = lib_ref.require(name) {
                    if let Some(opt) = mat.optical.as_ref() {
                        mat_ref_temp.get_or_insert(opt.reference_temperature);
                        let lam = inferred_lam.unwrap_or(1.55e-6);
                        let slope = match (opt.nk(0, lam, Some(t_eval + 0.5)), opt.nk(0, lam, Some(t_eval - 0.5))) {
                            (Ok(hi), Ok(lo)) => hi.0 - lo.0,
                            _ => opt.axes.model(0).dn_dt,
                        };
                        for id in ids {
                            dn_dt_by_id.insert(id, slope);
                        }
                    }
                }
            }
        } else if let MaterialAssign::Props(m) = assign {
            if let Some(&slope) = m.get("dn_dT").or_else(|| m.get("dn_dt")) {
                for id in ids {
                    dn_dt_by_id.insert(id, slope);
                }
            }
        }
    }
    dn_dt_by_id
}

/// Populates [`OptomechanicsOptions`] domain maps, temperature bath field `T(x)` from an optional
/// `dfs` thermal solve, and full optical + mechanical stiffness (`c6`), phonon viscosity (`eta6`),
/// structural loss factor, electro-optic `r^S_Ik`, thermo-optic `dn/dT`, thermal curves, and PML flags (`is_pml`)
/// in textbook Voigt order for both `Engine::analyse_with` and `solve.rs`'s Brillouin-thermal coupled loop.
#[allow(clippy::too_many_arguments)]
pub(crate) fn populate_optomechanics_options_from_specs(
    registry: &Registry,
    library: Option<&Arc<Library>>,
    opt_model: &MeshedModel,
    opt_spec: Option<&ProblemSpec>,
    opt_result: &SolveResult,
    mech_model: &MeshedModel,
    mech_spec: Option<&ProblemSpec>,
    mech_result: &SolveResult,
    dfs_pair: Option<(&MeshedModel, &SolveResult)>,
    explicit_mat_keys: &BTreeSet<String>,
    opts: &mut OptomechanicsOptions,
) -> Result<(), Error> {
    if opts.opt_domain_names.is_empty() {
        opts.opt_domain_names = opt_model.domain_name_map();
    }
    if opts.opt_boundary_names.is_empty() {
        opts.opt_boundary_names = opt_model.boundary_name_map();
    }
    if opts.mech_domain_names.is_empty() {
        opts.mech_domain_names = mech_model.domain_name_map();
    }
    if opts.mech_boundary_names.is_empty() {
        opts.mech_boundary_names = mech_model.boundary_name_map();
    }

    if opts.temperature_field.is_none() && opts.temperature_k.is_none() {
        if let Some((dfs_model, dfs_res)) = dfs_pair {
            opts.temperature_field = sample_dfs_temperature_for_model(dfs_model, dfs_res, mech_model, mech_result);
        }
    }
    if opts.opt_temperature_field.is_none() && opts.temperature_k.is_none() {
        if let Some((dfs_model, dfs_res)) = dfs_pair {
            opts.opt_temperature_field = sample_dfs_temperature_for_model(dfs_model, dfs_res, opt_model, opt_result);
        }
    }

    let t_ref_k = mean_positive_temp(opts.temperature_field.as_ref())
        .or(opts.temperature_k)
        .filter(|t| t.is_finite() && *t > 0.0)
        .unwrap_or(293.15);
    let t_opt_ref_k = mean_positive_temp(opts.opt_temperature_field.as_ref())
        .filter(|t| t.is_finite() && *t > 0.0)
        .unwrap_or(t_ref_k);

    if let Some(opt_spec) = opt_spec {
        if opts.optical_freq_hz.is_none() {
            let solved_freq = matches!(opt_result.study.as_str(), "cavity" | "axisymmetric_modes" | "driven")
                .then(|| {
                    opt_result.solutions.get(opts.optical_mode_index).and_then(|sol| {
                        sol.value
                            .filter(|f| *f > 0.0 && f.is_finite())
                            .or_else(|| sol.eigenvalue.map(|e| e[0]).filter(|f| *f > 0.0 && f.is_finite()))
                    })
                })
                .flatten();
            if let Some(f) = solved_freq.or_else(|| infer_spec_opt_freq_hz(opt_spec)) {
                opts.optical_freq_hz = Some(f);
            }
        }
        let mut opt_pml_domains = BTreeSet::new();
        for bc in &opt_spec.bcs {
            if bc.kind == "pml" {
                if let Ok(ids) = LabelResolver::domains(opt_model, &bc.on) {
                    opt_pml_domains.extend(ids);
                }
            }
        }
        let wl = opts.optical_freq_hz.filter(|f| *f > 0.0).map(|f| C0 / f);
        let mut mat_ref_temp = None;
        let dn_dt_by_id = extract_dn_dt_by_id(opt_spec, opt_model, library, wl, t_opt_ref_k, &mut mat_ref_temp);
        let mut ctx = Ctx::new(opt_model);
        ctx.library = library.cloned();
        ctx.temperature = Some(t_opt_ref_k);
        ctx.wavelength = wl;
        let props = registry.get(&opt_spec.physics).map(|p| p.properties()).unwrap_or_default();
        let all_opt_overridden = opt_model
            .labels()
            .domains
            .iter()
            .filter(|d| !opt_pml_domains.contains(&d.id))
            .all(|d| explicit_mat_keys.contains(&d.name));
        let mats = match nyx_physics::decode::materials_by_label(opt_spec, &ctx, &props) {
            Ok(m) => Some(m),
            Err(e) => {
                if !opt_spec.materials.is_empty() && !all_opt_overridden {
                    let at = match (opts.optical_freq_hz, wl) {
                        (Some(f), Some(w)) => format!(" at {f:.4e} Hz (lambda = {:.4} um)", w * 1e6),
                        (Some(f), None) => format!(" at {f:.4e} Hz"),
                        (None, Some(w)) => format!(" at lambda = {:.4} um", w * 1e6),
                        (None, None) => String::new(),
                    };
                    return Err(Error::invalid(format!(
                        "optomechanics: failed to evaluate optical materials{at}: {e}"
                    )));
                }
                None
            }
        };
        if let Some(mats) = mats {
            for d in &opt_model.labels().domains {
                if explicit_mat_keys.contains(&d.name) {
                    continue;
                }
                let an = mats.aniso.get(&d.id);
                let (eps_r, eps_im) = match mats.domain_full_complex_permittivity(d.id, Some(1.0)) {
                    Ok(ec) => {
                        let mut re = [[0.0_f64; 3]; 3];
                        let mut im = [[0.0_f64; 3]; 3];
                        for i in 0..3 {
                            for j in 0..3 {
                                re[i][j] = ec[i][j].re;
                                im[i][j] = -ec[i][j].im;
                            }
                        }
                        (re, im)
                    }
                    Err(_) => (
                        femcore::material::iso_tensor(mats.get(d.id, "eps_r").unwrap_or(1.0)),
                        femcore::material::iso_tensor(mats.get(d.id, "eps_r_im").unwrap_or(0.0)),
                    ),
                };
                let (mu_re, mu_im) = match mats.domain_full_complex_permeability(d.id, Some(1.0)) {
                    Ok(mc) => {
                        let mut re = [[0.0_f64; 3]; 3];
                        let mut im = [[0.0_f64; 3]; 3];
                        for i in 0..3 {
                            for j in 0..3 {
                                re[i][j] = mc[i][j].re;
                                im[i][j] = -mc[i][j].im;
                            }
                        }
                        (re, im)
                    }
                    Err(_) => (
                        femcore::material::iso_tensor(mats.get(d.id, "mu_r").unwrap_or(1.0)),
                        femcore::material::iso_tensor(mats.get(d.id, "mu_r_im").unwrap_or(0.0)),
                    ),
                };
                let pe = an.and_then(|a| {
                    a.photoelastic.as_ref().map(|p| femcore::material::coupled::photoelastic_global(p, a.euler_deg))
                });
                let eo = an.and_then(|a| {
                    a.electro_optic.as_ref().map(|r| femcore::material::coupled::electro_optic_global(r, a.euler_deg))
                });
                let dn_dt = dn_dt_by_id.get(&d.id).copied().filter(|x| x.is_finite() && *x != 0.0);
                let opt_is_pml = opt_pml_domains.contains(&d.id);
                let entry = opts.domain_materials.entry(d.name.clone()).or_insert_with(|| OptomechanicsDomainMat {
                    eps_r,
                    eps_im,
                    mu_re,
                    mu_im,
                    photoelastic: pe,
                    electro_optic: eo,
                    rho: 0.0,
                    is_pml: opt_is_pml,
                    t_ref_k: t_opt_ref_k,
                    dn_dt_per_k: dn_dt,
                    ..Default::default()
                });
                entry.eps_r = eps_r;
                entry.eps_im = eps_im;
                entry.mu_re = mu_re;
                entry.mu_im = mu_im;
                entry.t_ref_k = t_opt_ref_k;
                if opt_is_pml {
                    entry.is_pml = true;
                }
                if entry.photoelastic.is_none() {
                    entry.photoelastic = pe;
                }
                if entry.electro_optic.is_none() {
                    entry.electro_optic = eo;
                }
                if entry.dn_dt_per_k.is_none() {
                    entry.dn_dt_per_k = dn_dt;
                }
            }
        }
        #[cfg(feature = "ems")]
        if let Ok(ems_prob) = nyx_ems::decode(opt_spec, &ctx) {
            if ems_prob
                .periodic
                .iter()
                .any(|p| femcore::periodic::phase_factor(p.phase) != femcore::linalg::csr::c(1.0, 0.0))
            {
                opts.opt_k_t_nonzero = true;
            }
            let eval_f = opts.optical_freq_hz.unwrap_or_else(|| match &ems_prob.study {
                nyx_ems::Study::Modes { freq, .. }
                | nyx_ems::Study::Bloch { freq, .. }
                | nyx_ems::Study::Eme { freq, .. } => *freq,
                nyx_ems::Study::AxisymmetricModes { f_search, .. } | nyx_ems::Study::Cavity { f_search, .. } => {
                    *f_search
                }
                _ => opt_spec
                    .study
                    .params
                    .get("freq")
                    .or_else(|| opt_spec.study.params.get("f_search"))
                    .and_then(Value::as_f64)
                    .unwrap_or(193.414e12),
            });
            for sh in &ems_prob.sheet_2d {
                if sh.is_non_symmetric() {
                    opts.opt_sheet_2d_nonreciprocal = true;
                }
                if let Ok(s) = sh.eval_tensor_at(eval_f, None, None) {
                    if (s[0][1] - s[1][0]).norm() > 1e-12 {
                        opts.opt_sheet_2d_nonreciprocal = true;
                    }
                    if s[0][1].norm() > 1e-12 || s[1][0].norm() > 1e-12 {
                        opts.opt_sheet_2d_coupled = true;
                    }
                }
            }
        }
    }

    if let Some(mech_spec) = mech_spec {
        if opts.acoustic_wavevector.is_none() && mech_result.scalar("wavevector").is_none() {
            if let Some(q) = mech_spec.study.params.get("wavevector").and_then(Value::as_f64) {
                opts.acoustic_wavevector = Some(q);
            }
        }
        if opts.mechanical_azimuthal_order.is_none() && mech_result.scalar("azimuthal_order").is_none() {
            if let Some(m) = mech_spec.study.params.get("azimuthal_order").and_then(Value::as_i64) {
                opts.mechanical_azimuthal_order = Some(m);
            }
        }
        let mut pml_domains = BTreeSet::new();
        for bc in &mech_spec.bcs {
            if bc.kind == "pml" {
                if let Ok(ids) = LabelResolver::domains(mech_model, &bc.on) {
                    pml_domains.extend(ids);
                }
            }
        }
        let mut nu_overridden_ids = BTreeSet::new();
        for (region, assign) in &mech_spec.materials {
            if assign.inline_overrides().is_some_and(|m| m.contains_key("nu")) {
                if let Ok(ids) = LabelResolver::domains(mech_model, region) {
                    nu_overridden_ids.extend(ids);
                }
            }
        }
        let spatial_temp = opts.temperature_field.is_some();
        let mech_spec_unscaled;
        let mech_decode_spec = if spatial_temp && mech_spec.params.get("temperature").is_some() {
            let mut s = mech_spec.clone();
            if let Some(obj) = s.params.as_object_mut() {
                obj.remove("temperature");
            }
            mech_spec_unscaled = Some(s);
            mech_spec_unscaled.as_ref().unwrap()
        } else {
            mech_spec
        };
        let mut ctx = Ctx::new(mech_model);
        ctx.library = library.cloned();
        ctx.temperature = if spatial_temp { None } else { Some(t_ref_k) };
        let props = registry.get(&mech_spec.physics).map(|p| p.properties()).unwrap_or_default();
        let all_mech_overridden = mech_model
            .labels()
            .domains
            .iter()
            .filter(|d| !pml_domains.contains(&d.id))
            .all(|d| explicit_mat_keys.contains(&d.name));
        let mech_mats = match nyx_physics::decode::materials_by_label(mech_decode_spec, &ctx, &props) {
            Ok(m) => Some(m),
            Err(e) => {
                if !mech_decode_spec.materials.is_empty() && !all_mech_overridden {
                    return Err(Error::invalid(format!(
                        "optomechanics: failed to evaluate mechanical materials at T = {t_ref_k:.2} K: {e}"
                    )));
                }
                None
            }
        };
        if let Some(mats) = mech_mats {
            for d in &mech_model.labels().domains {
                if explicit_mat_keys.contains(&d.name) {
                    continue;
                }
                let rho = mats.get(d.id, "rho").unwrap_or(0.0);
                let an = mats.aniso.get(&d.id);
                let pe = an.and_then(|a| {
                    a.photoelastic.as_ref().map(|p| femcore::material::coupled::photoelastic_global(p, a.euler_deg))
                });
                let eo = an.and_then(|a| {
                    a.electro_optic.as_ref().map(|r| femcore::material::coupled::electro_optic_global(r, a.euler_deg))
                });
                let c_temp_curve =
                    if nu_overridden_ids.contains(&d.id) { None } else { an.and_then(|a| a.stiffness_t.clone()) };
                let viscosity_temp_curve = an.and_then(|a| a.viscosity_t.clone());
                let c6 = if let Some(st) = an.and_then(|a| a.stiffness.as_ref()) {
                    let c_sol = stiffness_global(st, an.map_or([0.0; 3], |a| a.euler_deg));
                    let mut c_tb = solver_to_textbook_m6(&c_sol);
                    let scale = if spatial_temp {
                        c_temp_curve
                            .as_ref()
                            .map(|cv| cv.at_ref())
                            .filter(|s| s.is_finite() && *s > 0.0)
                            .unwrap_or_else(|| an.map_or(1.0, |a| a.stiffness_scale_at(t_ref_k)))
                    } else if matches!(st, femcore::material::Stiffness::General(_)) {
                        // decode::materials_by_label already scaled Stiffness::General at ctx.temperature.
                        1.0
                    } else {
                        an.map_or(1.0, |a| a.stiffness_scale_at(t_ref_k))
                    };
                    if (scale - 1.0).abs() > 0.0 {
                        for row in &mut c_tb {
                            for v in row {
                                *v *= scale;
                            }
                        }
                    }
                    Some(c_tb)
                } else if let (Some(e), Some(nu)) = (mats.get(d.id, "E"), mats.get(d.id, "nu")) {
                    let scale = if spatial_temp {
                        c_temp_curve
                            .as_ref()
                            .map(|cv| cv.at_ref())
                            .filter(|s| s.is_finite() && *s > 0.0)
                            .unwrap_or_else(|| an.map_or(1.0, |a| a.stiffness_scale_at(t_ref_k)))
                    } else {
                        // decode::materials_by_label already scaled scalar E at ctx.temperature.
                        1.0
                    };
                    let c_sol = isotropic_stiffness(e * scale, nu);
                    Some(solver_to_textbook_m6(&c_sol))
                } else {
                    None
                };
                let euler = an.map_or([0.0; 3], |a| a.euler_deg);
                let eta6 = if spatial_temp {
                    if viscosity_temp_curve.is_some() {
                        an.and_then(|a| a.viscosity).and_then(|v_cryst| {
                            v_cryst.iter().flatten().any(|v| v.abs() > 0.0).then(|| rotate_m6_textbook(&v_cryst, euler))
                        })
                    } else if let Some(v_cryst) = an.and_then(|a| a.viscosity_at(t_ref_k)) {
                        Some(rotate_m6_textbook(&v_cryst, euler))
                    } else {
                        mats.get(d.id, "eta")
                            .filter(|&x| x.is_finite() && x > 0.0)
                            .map(|eta_s| solver_to_textbook_m6(&isotropic_stiffness(eta_s, 0.0)))
                    }
                } else if let Some(v_cryst) = an.and_then(|a| a.viscosity) {
                    // decode::materials_by_label already evaluated viscosity_at(ctx.temperature).
                    Some(rotate_m6_textbook(&v_cryst, euler))
                } else if let Some(v_cryst) = an.and_then(|a| a.viscosity_at(t_ref_k)) {
                    Some(rotate_m6_textbook(&v_cryst, euler))
                } else {
                    mats.get(d.id, "eta")
                        .filter(|&x| x.is_finite() && x > 0.0)
                        .map(|eta_s| solver_to_textbook_m6(&isotropic_stiffness(eta_s, 0.0)))
                };
                let loss_factor = an
                    .map_or(0.0, Anisotropy::effective_loss_factor)
                    .max(mats.get(d.id, "loss_factor").unwrap_or(0.0).max(0.0));
                let is_pml = pml_domains.contains(&d.id);

                let entry = opts.domain_materials.entry(d.name.clone()).or_insert_with(|| OptomechanicsDomainMat {
                    eps_r: femcore::material::iso_tensor(1.0),
                    photoelastic: pe,
                    electro_optic: eo,
                    rho,
                    c6,
                    eta6,
                    loss_factor,
                    is_pml,
                    c_temp_curve: c_temp_curve.clone(),
                    viscosity_temp_curve: viscosity_temp_curve.clone(),
                    ..Default::default()
                });
                if rho > 0.0 {
                    entry.rho = rho;
                }
                if entry.photoelastic.is_none() {
                    entry.photoelastic = pe;
                }
                if entry.electro_optic.is_none() {
                    entry.electro_optic = eo;
                }
                if entry.c6.is_none() {
                    entry.c6 = c6;
                }
                if entry.eta6.is_none() {
                    entry.eta6 = eta6;
                }
                if entry.c_temp_curve.is_none() {
                    entry.c_temp_curve = c_temp_curve;
                }
                if entry.viscosity_temp_curve.is_none() {
                    entry.viscosity_temp_curve = viscosity_temp_curve;
                }
                if entry.loss_factor <= 0.0 && loss_factor > 0.0 {
                    entry.loss_factor = loss_factor;
                }
                if is_pml {
                    entry.is_pml = true;
                }
            }
        }
    }
    Ok(())
}

#[cfg(feature = "ems")]
struct Chi2OverlapAnalysis;

#[cfg(feature = "ems")]
impl Analysis for Chi2OverlapAnalysis {
    fn id(&self) -> &'static str {
        "chi2_overlap"
    }

    fn name(&self) -> &'static str {
        "Second-harmonic nonlinear chi(2) overlap & QPM phase-matching"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        result.physics == "ems" && result.study == "modes" && !result.solutions.is_empty()
    }

    fn run(&self, _mesh: &nyx_physics::Mesh, _result: &SolveResult) -> Result<Value, Error> {
        Err(Error::invalid("chi2_overlap requires a second-harmonic result via 'harmonic_slot', 'harmonic_physics', or 'harmonic_result'"))
    }
}

#[cfg(feature = "ems")]
struct EoVpiAnalysis;

#[cfg(feature = "ems")]
impl Analysis for EoVpiAnalysis {
    fn id(&self) -> &'static str {
        "eo_vpi"
    }

    fn name(&self) -> &'static str {
        "Electro-optic Pockels V_pi * L & RF-optical overlap"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        ((result.physics == "ems" && result.study == "modes")
            || (result.physics == "dfs" && result.study == "electrostatic"))
            && !result.solutions.is_empty()
    }

    fn run(&self, _mesh: &nyx_physics::Mesh, _result: &SolveResult) -> Result<Value, Error> {
        Err(Error::invalid("eo_vpi requires both an optical 'ems::modes' solve and an electrostatic 'dfs' solve"))
    }
}

#[cfg(feature = "ems")]
struct NrpsAnalysis;

#[cfg(feature = "ems")]
impl Analysis for NrpsAnalysis {
    fn id(&self) -> &'static str {
        "nrps"
    }

    fn name(&self) -> &'static str {
        "Non-reciprocal phase shift (NRPS) & MZI isolator metrics"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        result.physics == "ems" && result.study == "modes" && !result.solutions.is_empty()
    }

    fn run(&self, _mesh: &nyx_physics::Mesh, _result: &SolveResult) -> Result<Value, Error> {
        Err(Error::invalid("nrps requires a backward mode solve via 'bwd_slot', 'bwd_physics', or 'bwd_result'"))
    }
}

/// The analyses of this build.
pub fn analyses() -> Vec<Box<dyn Analysis>> {
    #[allow(unused_mut)]
    let mut out: Vec<Box<dyn Analysis>> = vec![
        Box::new(PolarizationAnalysis),
        Box::new(CapacitanceMatrixAnalysis),
        Box::new(InductanceMatrixAnalysis),
        Box::new(TransmissionLineAnalysis),
        Box::new(KineticInductanceAnalysis),
        Box::new(EprAnalysis),
        Box::new(HamiltonianAnalysis),
        Box::new(TlsParticipationAnalysis),
        Box::new(NetworkAnalysis),
        Box::new(JonesAnalysis),
        Box::new(PiezoResonatorAnalysis),
        Box::new(SawAnalysis),
        Box::new(UqCqedAnalysis),
        Box::new(FarFieldAnalysis),
        Box::new(BeamOverlapAnalysis),
        Box::new(ThermoOpticAnalysis),
        Box::new(ModeVolumeAnalysis),
        Box::new(WallLossAnalysis),
        Box::new(CavityMetricsAnalysis),
        Box::new(DissipationAnalysis),
        Box::new(ThermoelasticQAnalysis),
        Box::new(OptomechanicsAnalysis),
        Box::new(BoxModesAnalysis),
    ];
    #[cfg(feature = "ems")]
    {
        out.push(Box::new(FdtdTimeMonitorAnalysis));
        out.push(Box::new(FdtdFieldMonitorAnalysis));
        out.push(Box::new(Chi2OverlapAnalysis));
        out.push(Box::new(EoVpiAnalysis));
        out.push(Box::new(NrpsAnalysis));
    }
    out
}

/// True when `params` carries tabulated `Y(w)` or Touchstone `.s1p` data for standalone `network` analysis.
pub(crate) fn has_tabulated_network_inputs(params: &Value) -> bool {
    let Some(obj) = params.as_object() else { return false };
    let has_ts = ["touchstone", "s1p", "s2p", "s3p", "s4p", "snp", "touchstone_s1p", "touchstone_snp"]
        .iter()
        .any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));
    let has_y = obj.get("freqs_hz").is_some_and(|v| !v.is_null())
        && (obj.get("y_re").is_some_and(|v| !v.is_null())
            || obj.get("y_im").is_some_and(|v| !v.is_null())
            || obj.get("y").is_some_and(|v| !v.is_null()));
    has_ts || has_y
}

fn parse_f64_vec(v: &Value, name: &str) -> Result<Vec<f64>, Error> {
    let arr = v.as_array().ok_or_else(|| Error::invalid(format!("parameter '{name}' must be a list of numbers")))?;
    let mut out = Vec::with_capacity(arr.len());
    for (i, x) in arr.iter().enumerate() {
        let f = x
            .as_f64()
            .filter(|n| n.is_finite())
            .ok_or_else(|| Error::invalid(format!("parameter '{name}[{i}]' must be a finite number")))?;
        out.push(f);
    }
    Ok(out)
}

fn floating_pair_weights(cap_opt: Option<&CapacitanceMatrixData>, i_minus: usize, i_plus: usize) -> (f64, f64) {
    if let Some(cap) = cap_opt {
        let m = &cap.maxwell_matrix_f;
        if i_minus < m.len() && i_plus < m.len() && i_plus < m[i_minus].len() && i_minus < m[i_plus].len() {
            let s_m = (m[i_minus][i_minus] + m[i_minus][i_plus]).max(0.0);
            let s_p = (m[i_plus][i_plus] + m[i_plus][i_minus]).max(0.0);
            if s_m + s_p > 1e-30 {
                return (-s_p / (s_m + s_p), s_m / (s_m + s_p));
            }
        }
    }
    (-0.5, 0.5)
}

impl Engine {
    /// The mesh a result was solved on, and the result itself (`Stored.model`, ADR 90), accepting active physics or stashed slots.
    pub(crate) fn analysis_inputs(
        &self,
        physics: &str,
    ) -> Result<(std::sync::Arc<crate::meshing::MeshedModel>, std::sync::Arc<nyx_physics::SolveResult>), Error> {
        let stored = self.require_stored_result(physics)?;
        Ok((stored.model.clone(), stored.result.clone()))
    }

    fn run_hybrid_quasi_electrostatic_tls(
        &self,
        physics: &str,
        model: &std::sync::Arc<crate::meshing::MeshedModel>,
        result: &std::sync::Arc<nyx_physics::SolveResult>,
        params: &Value,
    ) -> Result<Value, Error> {
        let ep_opt =
            params.get("electrostatic_physics").or_else(|| params.get("electro_physics")).filter(|v| !v.is_null());
        let (electro_phys, electro_model, electro_result) = if let Some(ep_val) = ep_opt {
            let ep =
                ep_val.as_str().map(str::trim).filter(|s| !s.is_empty()).ok_or_else(|| {
                    Error::invalid("parameter 'electrostatic_physics' must be a non-empty physics code")
                })?;
            let (em, er) = self.analysis_inputs(ep)?;
            if er.study != "electrostatic" {
                return Err(Error::invalid(format!(
                    "electrostatic_physics '{ep}' holds a '{}' result, expected an 'electrostatic' study of dfs",
                    er.study
                )));
            }
            (ep.to_string(), em, er)
        } else {
            if result.study != "electrostatic" {
                return Err(Error::invalid(format!(
                    "modal_voltages without `electrostatic_physics` requires an 'electrostatic' result (got '{}')",
                    result.study
                )));
            }
            (physics.to_string(), model.clone(), result.clone())
        };

        let n_sol = electro_result.solutions.len();
        if n_sol == 0 {
            return Err(Error::invalid(format!(
                "electrostatic result '{electro_phys}' has no saved electric-field solutions (solve with save_fields: true)"
            )));
        }

        let explicit_mv = match params.get("modal_voltages").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => {
                let rows = v
                    .as_array()
                    .ok_or_else(|| Error::invalid("parameter 'modal_voltages' must be a list of voltage vectors"))?;
                if rows.is_empty() {
                    return Err(Error::invalid("parameter 'modal_voltages' must not be empty"));
                }
                let mut mv = Vec::with_capacity(rows.len());
                for (m, r) in rows.iter().enumerate() {
                    mv.push(parse_f64_vec(r, &format!("modal_voltages[{m}]"))?);
                }
                Some(mv)
            }
        };
        let explicit_mf = match params.get("modal_freqs_hz").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => Some(parse_f64_vec(v, "modal_freqs_hz")?),
        };

        let (modal_voltages, modal_freqs_hz) = if let Some(mv) = explicit_mv {
            let mf = if let Some(mf) = explicit_mf {
                mf
            } else if let Some(rom) = CircuitRom::of(result) {
                if rom.modes.len() < mv.len() {
                    return Err(Error::invalid(format!(
                        "modal_voltages has {} mode(s), but CircuitRom only has {} mode(s); pass `modal_freqs_hz` explicitly",
                        mv.len(),
                        rom.modes.len()
                    )));
                }
                rom.modes.iter().take(mv.len()).map(|m| m.freq_hz).collect()
            } else if result.solutions.len() >= mv.len()
                && result.solutions.iter().take(mv.len()).all(|s| s.eigenvalue.is_some())
            {
                result.solutions.iter().take(mv.len()).map(|s| s.eigenvalue.unwrap()[0].abs()).collect()
            } else {
                return Err(Error::invalid(
                    "pass `modal_freqs_hz` alongside `modal_voltages` when the target result has no eigenmode frequencies",
                ));
            };
            (mv, mf)
        } else {
            let rom = CircuitRom::of(result).ok_or_else(|| {
                Error::invalid(
                    "hybrid quasi-electrostatic tls_participation requires CircuitRom on the target physics (add lumped_jj or lumped_port on ems cavity) or explicit `modal_voltages`",
                )
            })?;
            if rom.modes.is_empty() {
                return Err(Error::invalid("CircuitRom has no converged modes"));
            }
            let cap_opt = CapacitanceMatrixData::of(&electro_result);
            let find_term = |t_val: &Value| -> Result<usize, Error> {
                if let Some(idx) = t_val.as_u64() {
                    let i = idx as usize;
                    if i < n_sol {
                        return Ok(i);
                    }
                    return Err(Error::invalid(format!(
                        "terminal index {i} is out of bounds for {n_sol} electrostatic solution(s)"
                    )));
                }
                if let Some(name) = t_val.as_str() {
                    if let Some(ref cap) = cap_opt {
                        if let Some(pos) = cap.terminals.iter().position(|t| t == name) {
                            if pos < n_sol {
                                return Ok(pos);
                            }
                        }
                        return Err(Error::invalid(format!(
                            "terminal '{name}' not found in electrostatic terminals {:?}",
                            cap.terminals
                        )));
                    }
                }
                Err(Error::invalid("port_terminals entry must be a terminal name string or 0-based solution index"))
            };

            let n_ports = rom.ports.len();
            let mut port_map: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n_ports];
            if let Some(pt_val) = params.get("port_terminals").filter(|v| !v.is_null()) {
                let pt_obj = pt_val.as_object().ok_or_else(|| {
                    Error::invalid(
                        "parameter 'port_terminals' must be an object mapping port names to a terminal name or [minus_pad, plus_pad]",
                    )
                })?;
                for (p_idx, port) in rom.ports.iter().enumerate() {
                    if let Some(spec) = pt_obj.get(&port.name).filter(|v| !v.is_null()) {
                        if let Some(arr) = spec.as_array() {
                            if arr.len() != 2 {
                                return Err(Error::invalid(format!(
                                    "port_terminals['{}'] array must have 2 entries [minus_pad, plus_pad]",
                                    port.name
                                )));
                            }
                            let im = find_term(&arr[0])?;
                            let ip = find_term(&arr[1])?;
                            let (wm, wp) = floating_pair_weights(cap_opt.as_ref(), im, ip);
                            port_map[p_idx] = vec![(im, wm), (ip, wp)];
                        } else {
                            port_map[p_idx] = vec![(find_term(spec)?, 1.0)];
                        }
                    }
                }
            } else {
                let mut named_matches = 0usize;
                if let Some(ref cap) = cap_opt {
                    for (p_idx, port) in rom.ports.iter().enumerate() {
                        if let Some(pos) = cap.terminals.iter().position(|t| t == &port.name) {
                            if pos < n_sol {
                                port_map[p_idx] = vec![(pos, 1.0)];
                                named_matches += 1;
                            }
                        }
                    }
                }
                if named_matches == 0 {
                    let jj_indices: Vec<usize> = rom
                        .ports
                        .iter()
                        .enumerate()
                        .filter_map(|(i, p)| (p.kind == "lumped_jj").then_some(i))
                        .collect();
                    if n_ports == n_sol {
                        for (p_idx, pm) in port_map.iter_mut().enumerate().take(n_ports) {
                            *pm = vec![(p_idx, 1.0)];
                        }
                    } else if n_ports == 1 && n_sol == 2 {
                        let (w0, w1) = floating_pair_weights(cap_opt.as_ref(), 0, 1);
                        port_map[0] = vec![(0, w0), (1, w1)];
                    } else if !jj_indices.is_empty() && jj_indices.len() == n_sol {
                        for (sol_i, &p_idx) in jj_indices.iter().enumerate() {
                            port_map[p_idx] = vec![(sol_i, 1.0)];
                        }
                    } else if jj_indices.len() == 1 && n_sol == 2 {
                        let (w0, w1) = floating_pair_weights(cap_opt.as_ref(), 0, 1);
                        port_map[jj_indices[0]] = vec![(0, w0), (1, w1)];
                    } else {
                        return Err(Error::invalid(format!(
                            "cannot auto-map {} CircuitRom port(s) to {} electrostatic terminal solution(s); specify `port_terminals` or `modal_voltages` in params",
                            n_ports, n_sol
                        )));
                    }
                }
            }

            let mut mv = Vec::new();
            let mut mf = Vec::new();
            for (m_idx, mode_row) in rom.modes.iter().enumerate() {
                let mut best_norm2 = 0.0_f64;
                let mut best_phasor = [1.0_f64, 0.0_f64];
                for (p_idx, &[vr, vi]) in mode_row.v_mj.iter().enumerate() {
                    if p_idx < port_map.len() && !port_map[p_idx].is_empty() {
                        let n2 = vr * vr + vi * vi;
                        if n2 > best_norm2 {
                            best_norm2 = n2;
                            best_phasor = [vr, vi];
                        }
                    }
                }
                let b_norm = best_phasor[0].hypot(best_phasor[1]);
                let mut w_vec = vec![0.0_f64; n_sol];
                if b_norm > 1e-30 {
                    let (br, bi) = (best_phasor[0] / b_norm, best_phasor[1] / b_norm);
                    for (p_idx, &[vr, vi]) in mode_row.v_mj.iter().enumerate() {
                        if p_idx < port_map.len() {
                            let v_signed = vr * br + vi * bi;
                            for &(sol_i, coeff) in &port_map[p_idx] {
                                w_vec[sol_i] += coeff * v_signed;
                            }
                        }
                    }
                }
                if w_vec.iter().any(|&x| x.abs() > 1e-30) {
                    let freq = explicit_mf.as_ref().and_then(|fs| fs.get(m_idx).copied()).unwrap_or(mode_row.freq_hz);
                    mv.push(w_vec);
                    mf.push(freq);
                }
            }
            if mv.is_empty() {
                return Err(Error::invalid(
                    "all CircuitRom modes have zero terminal voltage on the mapped electrostatic terminals",
                ));
            }
            (mv, mf)
        };

        let enriched_tls =
            self.populate_post_params("tls_participation", &electro_phys, &electro_model, &electro_result, params);
        let modes = tls_participation_quasi_electrostatic(
            electro_model.mesh(),
            &electro_result,
            &modal_voltages,
            &modal_freqs_hz,
            &enriched_tls,
        )?;
        let sel = match params.get("solution").filter(|v| !v.is_null()) {
            None => 0usize,
            Some(v) => {
                let s =
                    v.as_u64().ok_or_else(|| Error::invalid("parameter 'solution' must be a non-negative integer"))?
                        as usize;
                if s >= modes.len() {
                    return Err(Error::invalid(format!(
                        "solution index {s} is out of bounds (hybrid quasi-electrostatic TLS evaluated {} mode(s))",
                        modes.len()
                    )));
                }
                s
            }
        };

        let mut v = modes[sel].to_json();
        let combined_stale = self.is_stale(physics) || (electro_phys != physics && self.is_stale(&electro_phys));
        let validated = if electro_phys != physics {
            self.validated_of(&[physics.to_string(), electro_phys.clone()])
        } else {
            self.validated_json(physics)
        };
        if let Some(o) = v.as_object_mut() {
            o.insert("quasi_electrostatic".into(), json!(true));
            o.insert("electrostatic_physics".into(), json!(electro_phys));
            o.insert("modes".into(), json!(modes.iter().map(|m| m.to_json()).collect::<Vec<_>>()));
            o.insert("analysis".into(), json!("tls_participation"));
            o.insert("physics".into(), json!(physics));
            o.insert("stale".into(), json!(combined_stale));
            o.insert("age_s".into(), json!(self.result_age(physics)));
            o.insert("validated".into(), validated);
        }
        Ok(v)
    }

    /// The polarization analysis of the modes of `physics`, typed (what the Analysis tab draws).
    pub fn polarization(&self, physics: &str) -> Result<ModeAnalysis, Error> {
        let (model, result) = self.analysis_inputs(physics)?;
        nyx_analysis::polarization(model.mesh(), &result)
    }

    /// Whether the polarization applies to the latest result of `physics`.
    pub fn polarization_applies(&self, physics: &str) -> bool {
        self.results.get(physics).is_some_and(|s| nyx_analysis::polarization_applies(&s.result))
    }

    /// Lists the analyses and says which apply to which result.
    pub fn list_analyses(&self) -> Value {
        json!(analyses()
            .iter()
            .map(|a| json!({
                "analysis": a.id(),
                "name": a.name(),
                "applies_to": self.results.iter().filter(|(_, s)| a.applies_to(&s.result)).map(|(k, _)| k.clone()).collect::<Vec<_>>(),
                "stale": self.results.iter().filter(|(_, s)| a.applies_to(&s.result)).map(|(k, _)| (k.clone(), self.is_stale(k))).collect::<std::collections::BTreeMap<_, _>>(),
            }))
            .collect::<Vec<_>>())
    }

    /// Runs one analysis on the latest result of `physics` and returns its JSON.
    pub fn analyse(&self, analysis: &str, physics: &str) -> Result<Value, Error> {
        self.analyse_with(analysis, physics, &Value::Null)
    }

    /// Runs one analysis on the latest result of `physics` with optional `params` and returns its JSON.
    pub fn analyse_with(&self, analysis: &str, physics: &str, params: &Value) -> Result<Value, Error> {
        let all = analyses();
        let a = all.iter().find(|a| a.id() == analysis).ok_or_else(|| {
            Error::invalid(format!(
                "there is no analysis '{analysis}' (they are: {})",
                all.iter().map(|a| a.id()).collect::<Vec<_>>().join(", ")
            ))
        })?;
        if analysis == "optomechanics"
            && params.get("mechanical_result").is_none_or(Value::is_null)
            && params.get("optical_result").is_none_or(Value::is_null)
        {
            return self.run_optomechanics_analysis(physics, params);
        }
        #[cfg(feature = "ems")]
        if matches!(analysis, "chi2_overlap" | "eo_vpi" | "nrps") {
            return match analysis {
                "chi2_overlap" => self.run_chi2_overlap_analysis(physics, params),
                "eo_vpi" => self.run_eo_vpi_analysis(physics, params),
                "nrps" => self.run_nrps_analysis(physics, params),
                _ => unreachable!(),
            };
        }
        if analysis == "saw" {
            return self.run_saw_analysis(physics, params);
        }
        if analysis == "box_modes" {
            let mut v = box_modes_with_params(params)?.to_json();
            if let Some(o) = v.as_object_mut() {
                o.insert("analysis".into(), json!(analysis));
                o.insert("physics".into(), json!(physics));
                o.insert("stale".into(), json!(false));
                o.insert("age_s".into(), Value::Null);
                o.insert("validated".into(), self.validated_json(physics));
            }
            return Ok(v);
        }
        if analysis == "network" && !self.results.contains_key(physics) && has_tabulated_network_inputs(params) {
            let placeholder = SolveResult::default();
            let mut v = network_with_params(&placeholder, params)?.to_json();
            if let Some(o) = v.as_object_mut() {
                o.insert("analysis".into(), json!(analysis));
                o.insert("physics".into(), json!(physics));
                o.insert("stale".into(), json!(false));
                o.insert("age_s".into(), Value::Null);
                o.insert("validated".into(), self.validated_json(physics));
            }
            return Ok(v);
        }
        let (model, result) = self.analysis_inputs(physics)?;
        if analysis == "network" && !a.applies_to(&result) && has_tabulated_network_inputs(params) {
            let mut v = network_with_params(&result, params)?.to_json();
            if let Some(o) = v.as_object_mut() {
                o.insert("analysis".into(), json!(analysis));
                o.insert("physics".into(), json!(physics));
                o.insert("stale".into(), json!(self.is_stale(physics)));
                o.insert("age_s".into(), json!(self.result_age(physics)));
                o.insert("validated".into(), self.validated_json(physics));
            }
            return Ok(v);
        }
        if analysis == "tls_participation"
            && (params
                .get("electrostatic_physics")
                .or_else(|| params.get("electro_physics"))
                .is_some_and(|v| !v.is_null())
                || params.get("modal_voltages").is_some_and(|v| !v.is_null()))
        {
            return self.run_hybrid_quasi_electrostatic_tls(physics, &model, &result, params);
        }
        if analysis == "uq_cqed"
            && params
                .get("electrostatic_physics")
                .or_else(|| params.get("electro_physics"))
                .is_some_and(|v| !v.is_null())
        {
            let ep_val = params.get("electrostatic_physics").or_else(|| params.get("electro_physics")).unwrap();
            let ep =
                ep_val.as_str().map(str::trim).filter(|s| !s.is_empty()).ok_or_else(|| {
                    Error::invalid("parameter 'electrostatic_physics' must be a non-empty physics code")
                })?;
            let (em, er) = self.analysis_inputs(ep)?;
            let mut v = uq_cqed_with_companion_and_params(Some(model.mesh()), &result, Some((em.mesh(), &er)), params)?
                .to_json();
            let combined_stale = self.is_stale(physics) || (ep != physics && self.is_stale(ep));
            let validated = if ep != physics {
                self.validated_of(&[physics.to_string(), ep.to_string()])
            } else {
                self.validated_json(physics)
            };
            if let Some(o) = v.as_object_mut() {
                o.insert("analysis".into(), json!(analysis));
                o.insert("physics".into(), json!(physics));
                o.insert("electrostatic_physics".into(), json!(ep));
                o.insert("stale".into(), json!(combined_stale));
                o.insert("age_s".into(), json!(self.result_age(physics)));
                o.insert("validated".into(), validated);
            }
            return Ok(v);
        }
        if !a.applies_to(&result) {
            return Err(Error::invalid(format!(
                "the {analysis} analysis does not apply to the {} result of '{physics}'",
                result.study
            )));
        }
        let mut v = if analysis == "transmission_line" {
            self.run_transmission_line_analysis(physics, &model, &result, params)?
        } else {
            let mut enriched_params;
            let effective_params = if matches!(
                analysis,
                "thermo_optic"
                    | "mode_volume"
                    | "wall_loss"
                    | "cavity_metrics"
                    | "dissipation"
                    | "thermoelastic_q"
                    | "tls_participation"
                    | "farfield"
                    | "overlap_beam"
            ) {
                enriched_params = self.populate_post_params(analysis, physics, &model, &result, params);
                if analysis == "cavity_metrics" {
                    if let Some(slot_name) =
                        enriched_params.get("companion_slot").and_then(Value::as_str).map(str::to_string)
                    {
                        if !enriched_params.get("f_companion_hz").is_some_and(|v| !v.is_null()) {
                            let comp = self
                                .saved_results
                                .get(&slot_name)
                                .map(|(r, _)| r)
                                .or_else(|| self.results.get(&slot_name))
                                .ok_or_else(|| {
                                    Error::invalid(format!(
                                        "cavity_metrics companion_slot '{slot_name}' has no solved result"
                                    ))
                                })?;
                            let comp_idx = enriched_params
                                .get("companion_solution")
                                .and_then(Value::as_u64)
                                .or_else(|| {
                                    enriched_params
                                        .get("companion_mode")
                                        .and_then(Value::as_u64)
                                        .and_then(|m| m.checked_sub(1))
                                })
                                .unwrap_or(0) as usize;
                            let f_comp = comp
                                .result
                                .solutions
                                .get(comp_idx)
                                .and_then(|s| s.eigenvalue.map(|e| e[0]).or(s.value))
                                .filter(|f| f.is_finite() && *f > 0.0)
                                .ok_or_else(|| {
                                    Error::invalid(format!(
                                        "cavity_metrics companion_slot '{slot_name}' solution {comp_idx} has no positive finite frequency"
                                    ))
                                })?;
                            if let Some(o) = enriched_params.as_object_mut() {
                                o.insert("f_companion_hz".into(), json!(f_comp));
                            }
                        }
                    }
                }
                &enriched_params
            } else {
                params
            };
            a.run_with_params(model.mesh(), &result, effective_params)?
        };
        if let Some(o) = v.as_object_mut() {
            o.insert("analysis".into(), json!(analysis));
            o.insert("physics".into(), json!(physics));
            o.insert("stale".into(), json!(self.is_stale(physics)));
            o.insert("age_s".into(), json!(self.result_age(physics)));
            o.insert("validated".into(), self.validated_json(physics));
        }
        Ok(v)
    }

    /// Evaluates a zero-re-solve analytical post-solve EME sweep (`length`, `periodicity`, or `modes`)
    /// on the cached `EmeData` of `physics` (defaulting to `"ems"`).
    pub fn eme_sweep(&self, args: &Value) -> Result<Value, Error> {
        #[cfg(not(feature = "ems"))]
        {
            let _ = args;
            return Err(Error::Unsupported(
                "eme_sweep requires nyx-engine built with the `ems` physics feature".into(),
            ));
        }
        #[cfg(feature = "ems")]
        {
            let physics = args.get("physics").and_then(Value::as_str).unwrap_or("ems");
            let mode = args
                .get("mode")
                .and_then(Value::as_str)
                .ok_or_else(|| Error::invalid("`mode` is required ('length', 'periodicity', or 'modes')"))?;
            let (_model, result) = self.analysis_inputs(physics)?;
            if result.study != "eme" {
                return Err(Error::invalid(format!(
                    "eme_sweep requires a solved 'eme' result on '{physics}', found study '{}'",
                    result.study
                )));
            }
            let data = nyx_ems::EmeData::of(&result).ok_or_else(|| {
                Error::invalid(format!("result of '{physics}' does not carry cached EME cascade data"))
            })?;

            let compute_peaks = match args.get("compute_peaks").filter(|v| !v.is_null()) {
                None => true,
                Some(v) => v.as_bool().ok_or_else(|| Error::invalid("`compute_peaks` must be a boolean"))?,
            };
            let include_s_matrix = match args.get("include_s_matrix").filter(|v| !v.is_null()) {
                None => true,
                Some(v) => v.as_bool().ok_or_else(|| Error::invalid("`include_s_matrix` must be a boolean"))?,
            };

            let report = match mode {
                "length" => {
                    let seg = match args.get("segment").filter(|v| !v.is_null()) {
                        None => 0usize,
                        Some(v) => {
                            v.as_u64().ok_or_else(|| Error::invalid("`segment` must be a non-negative integer"))?
                                as usize
                        }
                    };
                    let lengths_val = args
                        .get("lengths")
                        .ok_or_else(|| Error::invalid("`lengths` is required when mode = 'length'"))?;
                    let lengths = parse_f64_vec(lengths_val, "lengths")?;
                    nyx_ems::eme_length_sweep_with_options(&data, seg, &lengths, compute_peaks, include_s_matrix)
                        .map_err(Error::invalid)?
                }
                "periodicity" => {
                    let subgrid = match args.get("subgrid").filter(|v| !v.is_null()) {
                        None => 0usize,
                        Some(v) => {
                            v.as_u64().ok_or_else(|| Error::invalid("`subgrid` must be a non-negative integer"))?
                                as usize
                        }
                    };
                    let reps_arr = args.get("reps").and_then(Value::as_array).ok_or_else(|| {
                        Error::invalid("`reps` must be a non-empty list of positive integers when mode = 'periodicity'")
                    })?;
                    let mut reps = Vec::with_capacity(reps_arr.len());
                    for (i, rv) in reps_arr.iter().enumerate() {
                        let r =
                            rv.as_u64().filter(|&n| n >= 1).ok_or_else(|| {
                                Error::invalid(format!("parameter 'reps[{i}]' must be an integer >= 1"))
                            })? as usize;
                        reps.push(r);
                    }
                    nyx_ems::eme_periodicity_sweep_with_options(&data, subgrid, &reps, compute_peaks, include_s_matrix)
                        .map_err(Error::invalid)?
                }
                "modes" => {
                    let mc_arr = args.get("mode_counts").and_then(Value::as_array).ok_or_else(|| {
                        Error::invalid(
                            "`mode_counts` must be a non-empty list of positive integers when mode = 'modes'",
                        )
                    })?;
                    let mut mode_counts = Vec::with_capacity(mc_arr.len());
                    for (i, mv) in mc_arr.iter().enumerate() {
                        let m = mv.as_u64().filter(|&n| n >= 1).ok_or_else(|| {
                            Error::invalid(format!("parameter 'mode_counts[{i}]' must be an integer >= 1"))
                        })? as usize;
                        mode_counts.push(m);
                    }
                    nyx_ems::eme_mode_sweep_with_options(&data, &mode_counts, compute_peaks, include_s_matrix)
                        .map_err(Error::invalid)?
                }
                other => {
                    return Err(Error::invalid(format!(
                        "unknown eme_sweep mode '{other}' (expected 'length', 'periodicity', or 'modes')"
                    )));
                }
            };

            let mut v = serde_json::to_value(&report).map_err(|e| Error::invalid(e.to_string()))?;
            if let Some(o) = v.as_object_mut() {
                o.insert("physics".into(), json!(physics));
                o.insert("stale".into(), json!(self.is_stale(physics)));
                o.insert("age_s".into(), json!(self.result_age(physics)));
                o.insert("validated".into(), self.validated_json(physics));
            }
            Ok(v)
        }
    }

    /// Runs a Floquet active-reflection scan over `(theta_deg, phi_deg)` scan angles (`FR-G-5`).
    pub fn active_reflection(&mut self, args: &Value) -> Result<Value, Error> {
        #[cfg(not(feature = "ems"))]
        {
            let _ = args;
            return Err(Error::Unsupported(
                "active_reflection requires nyx-engine built with the `ems` physics feature".into(),
            ));
        }
        #[cfg(feature = "ems")]
        {
            let physics = args.get("physics").and_then(Value::as_str).unwrap_or("ems").to_string();
            let port_name =
                args.get("port").and_then(Value::as_str).map(str::trim).filter(|s| !s.is_empty()).map(str::to_string);

            let parse_deg_list = |v: &Value, key: &str| -> Result<Vec<f64>, Error> {
                if let Some(x) = v.as_f64() {
                    if !x.is_finite() {
                        return Err(Error::invalid(format!("`{key}` must be finite")));
                    }
                    return Ok(vec![x]);
                }
                parse_f64_vec(v, key)
            };

            enum ScanSpec {
                Pairs(Vec<(f64, f64)>),
                Grid { thetas: Vec<f64>, phis: Vec<f64> },
            }
            let scan = if let Some(av) = args.get("angles").filter(|v| !v.is_null()) {
                let arr = av.as_array().ok_or_else(|| {
                    Error::invalid("`angles` must be a non-empty array of [theta_deg, phi_deg] pairs")
                })?;
                if arr.is_empty() {
                    return Err(Error::invalid("`angles` must not be empty"));
                }
                let mut pairs = Vec::with_capacity(arr.len());
                for (i, item) in arr.iter().enumerate() {
                    let pair = item
                        .as_array()
                        .filter(|p| p.len() == 2)
                        .ok_or_else(|| Error::invalid(format!("`angles[{i}]` must be [theta_deg, phi_deg]")))?;
                    let th = pair[0].as_f64().filter(|x| x.is_finite()).ok_or_else(|| {
                        Error::invalid(format!("`angles[{i}][0]` (theta_deg) must be a finite number"))
                    })?;
                    let ph = pair[1]
                        .as_f64()
                        .filter(|x| x.is_finite())
                        .ok_or_else(|| Error::invalid(format!("`angles[{i}][1]` (phi_deg) must be a finite number")))?;
                    pairs.push((th, ph));
                }
                ScanSpec::Pairs(pairs)
            } else {
                let tv = args
                    .get("theta_deg")
                    .filter(|v| !v.is_null())
                    .ok_or_else(|| Error::invalid("`theta_deg` (or `angles`) is required for active_reflection"))?;
                let thetas = parse_deg_list(tv, "theta_deg")?;
                let phis = match args.get("phi_deg").filter(|v| !v.is_null()) {
                    Some(pv) => parse_deg_list(pv, "phi_deg")?,
                    None => vec![0.0],
                };
                ScanSpec::Grid { thetas, phis }
            };

            if self.results.get(&physics).is_none_or(|_| self.is_stale(&physics)) && self.model().is_none() {
                self.mesh_now()?;
            }
            let raw_spec = self
                .project
                .spec(&physics)
                .ok_or_else(|| Error::invalid(format!("no problem specification stored for '{physics}'")))?
                .clone();
            let lib = self.library()?;
            let mut resolved_spec = crate::project::resolve_spec_param_exprs(&self.project.geometry, &raw_spec)?;
            let p_desc = crate::physics_for(&self.registry, &physics)?;
            if self
                .project
                .geometry
                .features
                .iter()
                .any(|f| !f.suppressed && matches!(f.op, geom::model::Op::Pml { .. }))
                || resolved_spec
                    .bcs
                    .iter()
                    .any(|b| matches!(b.kind.as_str(), "pml" | "infinite_element") && b.on.contains('*'))
            {
                if let Ok(ev) = femcore::meshing::geomdrive::evaluate(&self.project.geometry) {
                    crate::pml::resolve_wildcard_pml_bcs(
                        p_desc,
                        &self.project.geometry,
                        Some(&lib),
                        Some(&ev),
                        &mut resolved_spec,
                    )?;
                }
            }
            nyx_physics::validate_spec(p_desc, &resolved_spec)?;

            let model = if let Some(st) = self.results.get(&physics).filter(|_| !self.is_stale(&physics)) {
                st.model.clone()
            } else {
                let base =
                    self.model().ok_or_else(|| Error::invalid("failed to obtain mesh for active_reflection"))?.clone();
                let mut local = std::collections::BTreeMap::new();
                crate::solve::model_for_physics(
                    &self.registry,
                    &self.project,
                    &physics,
                    &base,
                    &lib,
                    &crate::meshing::FemcoreMesher,
                    &mut local,
                )?
            };
            let disc = nyx_physics::discretise(model.mesh())?;
            let progress = femcore::progress::current().unwrap_or_else(femcore::progress::Progress::new);
            let ctx = crate::solve::build_solve_ctx_with_project(
                &self.registry,
                &model,
                p_desc,
                &resolved_spec,
                &lib,
                &progress,
                &[],
                &std::collections::BTreeMap::new(),
                Some(&self.project),
            )?;
            let mut problem = nyx_ems::decode(&resolved_spec, &ctx)?;
            problem.apply_transferred_inputs(model.mesh(), &ctx)?;
            let pts = match scan {
                ScanSpec::Pairs(pairs) => {
                    nyx_ems::floquet_port::sweep_active_reflection_pairs(&disc, &problem, &pairs, port_name.as_deref())
                }
                ScanSpec::Grid { thetas, phis } => nyx_ems::floquet_port::sweep_active_reflection(
                    &disc,
                    &problem,
                    &thetas,
                    &phis,
                    port_name.as_deref(),
                ),
            }
            .map_err(Error::from_kernel)?;

            let points: Vec<Value> = pts
                .iter()
                .map(|pt| {
                    let s00 = femcore::linalg::csr::c(pt.s00_re, pt.s00_im);
                    let one = femcore::linalg::csr::c(1.0, 0.0);
                    let denom = one - s00;
                    let z_norm = if denom.norm_sqr() > 1e-24 {
                        let z = (one + s00) / denom;
                        json!([z.re, z.im])
                    } else {
                        Value::Null
                    };
                    json!({
                        "theta_deg": pt.theta_deg,
                        "phi_deg": pt.phi_deg,
                        "freq_hz": pt.freq_hz,
                        "te_tm": pt.te_tm,
                        "s00": [pt.s00_re, pt.s00_im],
                        "active_reflection_mag": pt.active_reflection_mag,
                        "active_reflection_db": pt.active_reflection_db,
                        "scan_vswr": pt.scan_vswr,
                        "scan_loss_db": pt.scan_loss_db,
                        "scan_impedance_norm": z_norm,
                    })
                })
                .collect();

            Ok(json!({
                "physics": physics,
                "port": port_name,
                "count": points.len(),
                "points": points,
            }))
        }
    }

    fn resolve_slot_entry(&self, key: &str) -> Result<StashedSlot, Error> {
        let (stored, spec) = self.stored_result_with_spec(key).ok_or_else(|| {
            Error::invalid(format!(
                "there is no stashed or solved result named '{key}' (call stash_result first){}",
                self.available_results_suffix()
            ))
        })?;
        Ok((stored.result.physics.clone(), stored.model.clone(), stored.result.clone(), spec.cloned()))
    }

    fn resolve_slot_array(&self, params: &Value, key: &str) -> Result<Vec<StashedSlot>, Error> {
        let Some(v) = params.get(key).filter(|v| !v.is_null()) else {
            return Ok(Vec::new());
        };
        let arr =
            v.as_array().ok_or_else(|| Error::invalid(format!("parameter '{key}' must be an array of slot names")))?;
        if arr.is_empty() {
            return Err(Error::invalid(format!("parameter '{key}' must not be empty")));
        }
        let mut out = Vec::with_capacity(arr.len());
        for (i, item) in arr.iter().enumerate() {
            let name = item
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Error::invalid(format!("parameter '{key}[{i}]' must be a non-empty slot name")))?;
            out.push(self.resolve_slot_entry(name)?);
        }
        Ok(out)
    }

    fn stamp_analysis_meta(
        &self,
        v: &mut Value,
        analysis: &str,
        physics: &str,
        extra: &[(&str, &str)],
        phys_keys: &[String],
    ) {
        let combined_stale = phys_keys.iter().any(|k| self.is_stale(k));
        let validated = if phys_keys.len() > 1 { self.validated_of(phys_keys) } else { self.validated_json(physics) };
        if let Some(o) = v.as_object_mut() {
            o.insert("analysis".into(), json!(analysis));
            o.insert("physics".into(), json!(physics));
            for &(k, val) in extra {
                o.insert(k.into(), json!(val));
            }
            o.insert("stale".into(), json!(combined_stale));
            o.insert("age_s".into(), json!(self.result_age(physics)));
            o.insert("validated".into(), validated);
        }
    }

    fn run_saw_analysis(&self, physics: &str, params: &Value) -> Result<Value, Error> {
        let obj = params.as_object();
        let has_slot_top = obj.is_some_and(|o| {
            ["open_slot", "short_slot", "shorted_slot"].iter().any(|k| o.get(*k).is_some_and(|v| !v.is_null()))
        });
        let has_bloch_slots = obj.and_then(|o| o.get("bloch_sweep").and_then(Value::as_array)).is_some_and(|arr| {
            arr.iter().any(|item| {
                item.as_object().is_some_and(|io| {
                    ["open_slot", "slot", "short_slot", "shorted_slot"]
                        .iter()
                        .any(|k| io.get(*k).is_some_and(|v| !v.is_null()))
                })
            })
        });

        if !has_slot_top && !has_bloch_slots {
            let (model, result) = self.analysis_inputs(physics)?;
            if !SawAnalysis.applies_to(&result) {
                return Err(Error::invalid(format!(
                    "the saw analysis does not apply to the {} result of '{physics}'",
                    result.study
                )));
            }
            let mut v = saw_with_params(model.mesh(), &result, params)?;
            self.stamp_analysis_meta(&mut v, "saw", physics, &[], &[physics.to_string()]);
            return Ok(v);
        }

        let opts = SawOptions::from_params(params)?;
        if has_bloch_slots {
            let arr = obj.and_then(|o| o.get("bloch_sweep").and_then(Value::as_array)).unwrap();
            if arr.is_empty() {
                return Err(Error::invalid("parameter 'bloch_sweep' must not be empty"));
            }
            let mut owned: Vec<SawBlochOwned> = Vec::with_capacity(arr.len());
            for (i, item) in arr.iter().enumerate() {
                let io = item
                    .as_object()
                    .ok_or_else(|| Error::invalid(format!("bloch_sweep[{i}] must be a JSON object")))?;
                let phase_rad = io
                    .get("phase_rad")
                    .or_else(|| io.get("bloch_phase_rad"))
                    .and_then(Value::as_f64)
                    .filter(|x| x.is_finite() && *x >= 0.0)
                    .ok_or_else(|| {
                        Error::invalid(format!("bloch_sweep[{i}].phase_rad must be non-negative and finite"))
                    })?;
                let (open_model, open_res) =
                    if let Some(sv) = io.get("open_slot").or_else(|| io.get("slot")).filter(|v| !v.is_null()) {
                        let sname = sv.as_str().map(str::trim).filter(|s| !s.is_empty()).ok_or_else(|| {
                            Error::invalid(format!("bloch_sweep[{i}].open_slot must be a non-empty slot name"))
                        })?;
                        let (_, m, r, _) = self.resolve_slot_entry(sname)?;
                        (m, r)
                    } else {
                        let ov = io.get("open_result").or_else(|| io.get("result")).ok_or_else(|| {
                            Error::invalid(format!("bloch_sweep[{i}] requires 'open_slot' or 'open_result'"))
                        })?;
                        let r: SolveResult = serde_json::from_value(ov.clone())
                            .map_err(|e| Error::invalid(format!("invalid bloch_sweep[{i}].open_result: {e}")))?;
                        let (m, _) = self.analysis_inputs(physics)?;
                        (m, Arc::new(r))
                    };
                let short_res = if let Some(sv) =
                    io.get("short_slot").or_else(|| io.get("shorted_slot")).filter(|v| !v.is_null())
                {
                    let sname = sv.as_str().map(str::trim).filter(|s| !s.is_empty()).ok_or_else(|| {
                        Error::invalid(format!("bloch_sweep[{i}].short_slot must be a non-empty slot name"))
                    })?;
                    let (_, _, r, _) = self.resolve_slot_entry(sname)?;
                    Some(r)
                } else if let Some(sv) =
                    io.get("short_result").or_else(|| io.get("shorted_result")).filter(|v| !v.is_null())
                {
                    let r: SolveResult = serde_json::from_value(sv.clone())
                        .map_err(|e| Error::invalid(format!("invalid bloch_sweep[{i}].short_result: {e}")))?;
                    Some(Arc::new(r))
                } else {
                    None
                };
                owned.push((phase_rad, open_model, open_res, short_res));
            }
            let mesh = &owned[0].1;
            let inputs: Vec<SawBlochPointInput<'_>> = owned
                .iter()
                .map(|(ph, _, o, s)| SawBlochPointInput {
                    phase_rad: *ph,
                    open_result: o.as_ref(),
                    short_result: s.as_deref(),
                })
                .collect();
            let mut v = analyze_saw_bloch_sweep(mesh.mesh(), &inputs, &opts)?.to_json();
            self.stamp_analysis_meta(&mut v, "saw", physics, &[], &[physics.to_string()]);
            return Ok(v);
        }

        let (open_model, open_res) = if let Some(sv) = obj.and_then(|o| o.get("open_slot")).filter(|v| !v.is_null()) {
            let sname = sv
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Error::invalid("parameter 'open_slot' must be a non-empty slot name"))?;
            let (_, m, r, _) = self.resolve_slot_entry(sname)?;
            (m, r)
        } else if let Some(ov) = obj.and_then(|o| o.get("open_result")).filter(|v| !v.is_null()) {
            let r: SolveResult = serde_json::from_value(ov.clone())
                .map_err(|e| Error::invalid(format!("invalid 'open_result' in params: {e}")))?;
            let (m, _) = self.analysis_inputs(physics)?;
            (m, Arc::new(r))
        } else {
            let (m, r) = self.analysis_inputs(physics)?;
            if !SawAnalysis.applies_to(&r) {
                return Err(Error::invalid(format!(
                    "the saw analysis does not apply to the {} result of '{physics}'",
                    r.study
                )));
            }
            (m, r)
        };

        let short_res = if let Some(sv) =
            obj.and_then(|o| o.get("short_slot").or_else(|| o.get("shorted_slot"))).filter(|v| !v.is_null())
        {
            let sname = sv
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Error::invalid("parameter 'short_slot' must be a non-empty slot name"))?;
            let (_, _, r, _) = self.resolve_slot_entry(sname)?;
            Some(r)
        } else if let Some(sv) =
            obj.and_then(|o| o.get("shorted_result").or_else(|| o.get("short_result"))).filter(|v| !v.is_null())
        {
            let r: SolveResult = serde_json::from_value(sv.clone())
                .map_err(|e| Error::invalid(format!("invalid 'shorted_result' in params: {e}")))?;
            Some(Arc::new(r))
        } else {
            None
        };

        let mut v = match short_res {
            Some(ref sr) => analyze_saw_pair(open_model.mesh(), &open_res, sr, &opts)?.to_json(),
            None => analyze_saw_modes(open_model.mesh(), &open_res, &opts)?.to_json(),
        };
        self.stamp_analysis_meta(&mut v, "saw", physics, &[], &[physics.to_string()]);
        Ok(v)
    }

    #[cfg(feature = "ems")]
    fn parse_mode_index_opt(params: &Value, idx_key: &str, one_based_key: &str) -> Result<Option<usize>, Error> {
        if let Some(v) = params.get(idx_key).filter(|v| !v.is_null()) {
            let idx = v
                .as_u64()
                .ok_or_else(|| Error::invalid(format!("parameter '{idx_key}' must be a non-negative integer")))?;
            return Ok(Some(idx as usize));
        }
        if let Some(v) = params.get(one_based_key).filter(|v| !v.is_null()) {
            let m = v
                .as_u64()
                .filter(|&n| n >= 1)
                .ok_or_else(|| Error::invalid(format!("parameter '{one_based_key}' must be an integer >= 1")))?;
            return Ok(Some((m - 1) as usize));
        }
        Ok(None)
    }

    #[cfg(feature = "ems")]
    fn run_chi2_overlap_analysis(&self, physics: &str, params: &Value) -> Result<Value, Error> {
        let (fund_phys, fund_model, fund_res, fund_spec_saved) =
            if let Some(sv) = params.get("fundamental_slot").filter(|v| !v.is_null()) {
                let name = sv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'fundamental_slot' must be a non-empty slot name"))?;
                self.resolve_slot_entry(name)?
            } else if let Some(pv) = params.get("fundamental_physics").filter(|v| !v.is_null()) {
                let p = pv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'fundamental_physics' must be a non-empty key"))?;
                self.resolve_slot_entry(p)?
            } else if let Some(rv) = params.get("fundamental_result").filter(|v| !v.is_null()) {
                let r: SolveResult = serde_json::from_value(rv.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'fundamental_result': {e}")))?;
                let (m, _) = self.analysis_inputs(physics)?;
                (physics.to_string(), m, Arc::new(r), self.project.spec(physics).cloned())
            } else {
                let (p, m, r, sp) = self.resolve_slot_entry(physics)?;
                if !Chi2OverlapAnalysis.applies_to(&r) {
                    return Err(Error::invalid(format!(
                        "the chi2_overlap analysis does not apply to the {} result of '{physics}'",
                        r.study
                    )));
                }
                (p, m, r, sp)
            };

        let (harm_phys, _harm_model, harm_res, harm_spec_saved) =
            if let Some(sv) = params.get("harmonic_slot").filter(|v| !v.is_null()) {
                let name = sv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'harmonic_slot' must be a non-empty slot name"))?;
                self.resolve_slot_entry(name)?
            } else if let Some(pv) = params.get("harmonic_physics").filter(|v| !v.is_null()) {
                let p = pv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'harmonic_physics' must be a non-empty key"))?;
                self.resolve_slot_entry(p)?
            } else if let Some(rv) = params.get("harmonic_result").filter(|v| !v.is_null()) {
                let r: SolveResult = serde_json::from_value(rv.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'harmonic_result': {e}")))?;
                (fund_phys.clone(), fund_model.clone(), Arc::new(r), None)
            } else {
                return Err(Error::invalid(
                    "chi2_overlap requires 'harmonic_slot', 'harmonic_physics', or 'harmonic_result'",
                ));
            };

        let mut opts = nyx_ems::Chi2OverlapOptions::default();
        if let Some(i) = Self::parse_mode_index_opt(params, "fundamental_solution", "fundamental_mode")? {
            opts.fundamental_solution = i;
        }
        if let Some(i) = Self::parse_mode_index_opt(params, "harmonic_solution", "harmonic_mode")? {
            opts.harmonic_solution = i;
        }
        if let Some(v) = params.get("qpm_period_m").filter(|v| !v.is_null()) {
            let p = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'qpm_period_m' must be positive and finite"))?;
            opts.qpm_period_m = Some(p);
        }
        if let Some(v) = params.get("qpm_order").filter(|v| !v.is_null()) {
            let o = v
                .as_u64()
                .filter(|&n| n >= 1)
                .ok_or_else(|| Error::invalid("parameter 'qpm_order' must be an integer >= 1"))?;
            opts.qpm_order = Some(o as usize);
        }
        if let Some(v) = params.get("qpm_duty_cycle").filter(|v| !v.is_null()) {
            let d = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0 && *x < 1.0)
                .ok_or_else(|| Error::invalid("parameter 'qpm_duty_cycle' must be strictly between 0 and 1"))?;
            opts.qpm_duty_cycle = Some(d);
        }
        if let Some(v) = params.get("length_m").filter(|v| !v.is_null()) {
            let l = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'length_m' must be positive and finite"))?;
            opts.length_m = l;
        }
        if let Some(v) = params.get("pump_power_w").filter(|v| !v.is_null()) {
            let p = v
                .as_f64()
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| Error::invalid("parameter 'pump_power_w' must be finite and >= 0"))?;
            opts.pump_power_w = p;
        }

        let fund_spec_ref = fund_spec_saved.as_ref().or_else(|| self.project.spec(&fund_phys));
        let harm_spec_ref = harm_spec_saved.as_ref().or_else(|| self.project.spec(&harm_phys));

        let f1 = if let Some(v) = params.get("freq_1_hz").filter(|v| !v.is_null()) {
            v.as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'freq_1_hz' must be positive and finite"))?
        } else if let Some(f) =
            nyx_ems::read_mode_freq_hz(&fund_res).or_else(|| fund_spec_ref.and_then(infer_spec_opt_freq_hz))
        {
            f
        } else {
            return Err(Error::invalid("chi2_overlap could not determine fundamental frequency (pass 'freq_1_hz')"));
        };
        let f2 = if let Some(v) = params.get("freq_2_hz").filter(|v| !v.is_null()) {
            v.as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'freq_2_hz' must be positive and finite"))?
        } else {
            nyx_ems::read_mode_freq_hz(&harm_res)
                .or_else(|| harm_spec_ref.and_then(infer_spec_opt_freq_hz))
                .unwrap_or(2.0 * f1)
        };
        opts.freq_1_hz = Some(f1);
        opts.freq_2_hz = Some(f2);

        let default_spec = ProblemSpec::new("ems", 1, "modes");
        let fs = fund_spec_ref.unwrap_or(&default_spec);
        let hs = harm_spec_ref.unwrap_or(fs);
        let lib = self.library().ok();
        let domain_mats = nyx_ems::chi2_domains_from_problem_specs(
            fund_model.mesh(),
            fs,
            hs,
            lib.as_ref(),
            fund_model.as_ref(),
            f1,
            f2,
        )
        .map_err(Error::invalid)?;

        let rep = nyx_ems::compute_chi2_overlap(fund_model.mesh(), &fund_res, &harm_res, &domain_mats, &opts)
            .map_err(Error::invalid)?;
        let mut v = serde_json::to_value(&rep).map_err(|e| Error::invalid(e.to_string()))?;
        let keys =
            if harm_phys != fund_phys { vec![fund_phys.clone(), harm_phys.clone()] } else { vec![fund_phys.clone()] };
        self.stamp_analysis_meta(
            &mut v,
            "chi2_overlap",
            physics,
            &[("fundamental_physics", &fund_phys), ("harmonic_physics", &harm_phys)],
            &keys,
        );
        Ok(v)
    }

    #[cfg(feature = "ems")]
    fn run_eo_vpi_analysis(&self, physics: &str, params: &Value) -> Result<Value, Error> {
        let primary_is_dfs = params.get("mode_slot").or_else(|| params.get("optical_slot")).is_none()
            && self.stored_result(physics).is_some_and(|s| s.result.physics == "dfs");

        let (opt_phys, opt_model, opt_res, opt_spec_saved) =
            if let Some(sv) = params.get("mode_slot").or_else(|| params.get("optical_slot")).filter(|v| !v.is_null()) {
                let name = sv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'mode_slot' must be a non-empty slot name"))?;
                self.resolve_slot_entry(name)?
            } else if let Some(pv) = params.get("optical_physics").filter(|v| !v.is_null()) {
                let p = pv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'optical_physics' must be a non-empty key"))?;
                self.resolve_slot_entry(p)?
            } else if let Some(rv) = params.get("optical_result").filter(|v| !v.is_null()) {
                let r: SolveResult = serde_json::from_value(rv.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'optical_result': {e}")))?;
                let (m, _) = self.analysis_inputs(physics)?;
                ("ems".to_string(), m, Arc::new(r), self.project.spec("ems").cloned())
            } else if primary_is_dfs {
                self.resolve_slot_entry("ems")?
            } else {
                let (p, m, r, sp) = self.resolve_slot_entry(physics)?;
                if !EoVpiAnalysis.applies_to(&r) {
                    return Err(Error::invalid(format!(
                        "the eo_vpi analysis does not apply to the {} result of '{physics}'",
                        r.study
                    )));
                }
                (p, m, r, sp)
            };

        let (dc_phys, _dc_model, dc_res, _dc_spec_saved) = if let Some(sv) =
            params.get("dc_slot").or_else(|| params.get("electrostatic_slot")).filter(|v| !v.is_null())
        {
            let name = sv
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Error::invalid("parameter 'dc_slot' must be a non-empty slot name"))?;
            self.resolve_slot_entry(name)?
        } else if let Some(pv) =
            params.get("dc_physics").or_else(|| params.get("electrostatic_physics")).filter(|v| !v.is_null())
        {
            let p = pv
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Error::invalid("parameter 'dc_physics' must be a non-empty key"))?;
            self.resolve_slot_entry(p)?
        } else if let Some(rv) = params.get("dc_result").filter(|v| !v.is_null()) {
            let r: SolveResult =
                serde_json::from_value(rv.clone()).map_err(|e| Error::invalid(format!("invalid 'dc_result': {e}")))?;
            ("dfs".to_string(), opt_model.clone(), Arc::new(r), None)
        } else if primary_is_dfs {
            self.resolve_slot_entry(physics)?
        } else {
            self.resolve_slot_entry("dfs")?
        };

        let mut opts = nyx_ems::EoVpiOptions::default();
        if let Some(i) = Self::parse_mode_index_opt(params, "mode_solution", "mode")? {
            opts.mode_solution = i;
        }
        if let Some(v) = params.get("dc_solution").filter(|v| !v.is_null()) {
            opts.dc_solution =
                v.as_u64().ok_or_else(|| Error::invalid("parameter 'dc_solution' must be a non-negative integer"))?
                    as usize;
        }
        if let Some(v) = params.get("voltage_v").filter(|v| !v.is_null()) {
            let vv = v
                .as_f64()
                .filter(|x| x.is_finite() && x.abs() > 1e-15)
                .ok_or_else(|| Error::invalid("parameter 'voltage_v' must be non-zero and finite"))?;
            opts.voltage_v = Some(vv);
        }
        if let Some(v) = params.get("gap_m").filter(|v| !v.is_null()) {
            let g = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'gap_m' must be positive and finite"))?;
            opts.gap_m = Some(g);
        }
        if let Some(v) = params.get("length_m").filter(|v| !v.is_null()) {
            let l = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'length_m' must be positive and finite"))?;
            opts.length_m = Some(l);
        }

        let opt_spec_ref = opt_spec_saved.as_ref().or_else(|| self.project.spec(&opt_phys));
        let freq_hz = if let Some(v) = params.get("freq_hz").filter(|v| !v.is_null()) {
            v.as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'freq_hz' must be positive and finite"))?
        } else if let Some(f) =
            nyx_ems::read_mode_freq_hz(&opt_res).or_else(|| opt_spec_ref.and_then(infer_spec_opt_freq_hz))
        {
            f
        } else {
            return Err(Error::invalid("eo_vpi could not determine optical frequency (pass 'freq_hz')"));
        };
        opts.freq_hz = Some(freq_hz);

        let default_spec = ProblemSpec::new("ems", 1, "modes");
        let os = opt_spec_ref.unwrap_or(&default_spec);
        let lib = self.library().ok();
        let domain_eo =
            nyx_ems::eo_domains_from_problem_spec(opt_model.mesh(), os, lib.as_ref(), opt_model.as_ref(), freq_hz)
                .map_err(Error::invalid)?;

        let rep =
            nyx_ems::compute_eo_vpi(opt_model.mesh(), &dc_res, &opt_res, &domain_eo, &opts).map_err(Error::invalid)?;
        let mut v = serde_json::to_value(&rep).map_err(|e| Error::invalid(e.to_string()))?;
        let keys = if dc_phys != opt_phys { vec![opt_phys.clone(), dc_phys.clone()] } else { vec![opt_phys.clone()] };
        self.stamp_analysis_meta(
            &mut v,
            "eo_vpi",
            physics,
            &[("optical_physics", &opt_phys), ("dc_physics", &dc_phys)],
            &keys,
        );
        Ok(v)
    }

    #[cfg(feature = "ems")]
    fn run_nrps_analysis(&self, physics: &str, params: &Value) -> Result<Value, Error> {
        let (fwd_phys, fwd_model, fwd_res, fwd_spec_saved) =
            if let Some(sv) = params.get("fwd_slot").filter(|v| !v.is_null()) {
                let name = sv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'fwd_slot' must be a non-empty slot name"))?;
                self.resolve_slot_entry(name)?
            } else if let Some(pv) = params.get("fwd_physics").filter(|v| !v.is_null()) {
                let p = pv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'fwd_physics' must be a non-empty key"))?;
                self.resolve_slot_entry(p)?
            } else if let Some(rv) = params.get("fwd_result").filter(|v| !v.is_null()) {
                let r: SolveResult = serde_json::from_value(rv.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'fwd_result': {e}")))?;
                let (m, _) = self.analysis_inputs(physics)?;
                (physics.to_string(), m, Arc::new(r), self.project.spec(physics).cloned())
            } else {
                let (p, m, r, sp) = self.resolve_slot_entry(physics)?;
                if !NrpsAnalysis.applies_to(&r) {
                    return Err(Error::invalid(format!(
                        "the nrps analysis does not apply to the {} result of '{physics}'",
                        r.study
                    )));
                }
                (p, m, r, sp)
            };

        let (bwd_phys, _bwd_model, bwd_res, bwd_spec_saved) =
            if let Some(sv) = params.get("bwd_slot").filter(|v| !v.is_null()) {
                let name = sv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'bwd_slot' must be a non-empty slot name"))?;
                self.resolve_slot_entry(name)?
            } else if let Some(pv) = params.get("bwd_physics").filter(|v| !v.is_null()) {
                let p = pv
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("parameter 'bwd_physics' must be a non-empty key"))?;
                self.resolve_slot_entry(p)?
            } else if let Some(rv) = params.get("bwd_result").filter(|v| !v.is_null()) {
                let r: SolveResult = serde_json::from_value(rv.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'bwd_result': {e}")))?;
                (fwd_phys.clone(), fwd_model.clone(), Arc::new(r), None)
            } else {
                return Err(Error::invalid("nrps requires 'bwd_slot', 'bwd_physics', or 'bwd_result'"));
            };

        let mut opts = nyx_ems::NrpsOptions {
            fwd_solution: Self::parse_mode_index_opt(params, "fwd_solution", "fwd_mode")?,
            bwd_solution: Self::parse_mode_index_opt(params, "bwd_solution", "bwd_mode")?,
            ..Default::default()
        };
        if let Some(v) = params.get("length_m").filter(|v| !v.is_null()) {
            let l = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'length_m' must be positive and finite"))?;
            opts.length_m = Some(l);
        }
        if let Some(v) = params.get("excess_loss_db").filter(|v| !v.is_null()) {
            let e = v
                .as_f64()
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| Error::invalid("parameter 'excess_loss_db' must be finite and >= 0"))?;
            opts.excess_loss_db = e;
        }
        let fwd_spec_ref = fwd_spec_saved.as_ref().or_else(|| self.project.spec(&fwd_phys));
        let bwd_spec_ref = bwd_spec_saved.as_ref().or_else(|| self.project.spec(&bwd_phys));
        if let Some(v) = params.get("freq_hz").filter(|v| !v.is_null()) {
            let f = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid("parameter 'freq_hz' must be positive and finite"))?;
            opts.freq_hz = Some(f);
        } else {
            opts.freq_hz = nyx_ems::read_mode_freq_hz(&fwd_res)
                .or_else(|| nyx_ems::read_mode_freq_hz(&bwd_res))
                .or_else(|| fwd_spec_ref.and_then(infer_spec_opt_freq_hz))
                .or_else(|| bwd_spec_ref.and_then(infer_spec_opt_freq_hz));
        }

        let rep =
            nyx_ems::compute_nrps_report(&fwd_res, &bwd_res, Some(fwd_model.mesh()), &opts).map_err(Error::invalid)?;
        let mut v = serde_json::to_value(&rep).map_err(|e| Error::invalid(e.to_string()))?;
        let keys = if bwd_phys != fwd_phys { vec![fwd_phys.clone(), bwd_phys.clone()] } else { vec![fwd_phys.clone()] };
        self.stamp_analysis_meta(
            &mut v,
            "nrps",
            physics,
            &[("fwd_physics", &fwd_phys), ("bwd_physics", &bwd_phys)],
            &keys,
        );
        Ok(v)
    }

    fn populate_engine_optomechanics_options(
        &self,
        params: &Value,
        opt: &StashedSlot,
        mech: &StashedSlot,
        stokes_slot: Option<&StashedSlot>,
        extra_models: &[&Arc<MeshedModel>],
        opts: &mut OptomechanicsOptions,
    ) -> Result<(), Error> {
        let (opt_phys, opt_model, opt_result, opt_spec_saved) = opt;
        let (mech_phys, mech_model, mech_result, mech_spec_saved) = mech;
        let mut fill_opt_labels = |m: &Arc<MeshedModel>| {
            for d in &m.labels().domains {
                opts.opt_domain_names.entry(d.id).or_insert_with(|| d.name.clone());
            }
            for b in &m.labels().boundaries {
                opts.opt_boundary_names.entry(b.id).or_insert_with(|| b.name.clone());
            }
        };
        fill_opt_labels(opt_model);
        for d in &mech_model.labels().domains {
            opts.mech_domain_names.entry(d.id).or_insert_with(|| d.name.clone());
        }
        for b in &mech_model.labels().boundaries {
            opts.mech_boundary_names.entry(b.id).or_insert_with(|| b.name.clone());
        }
        if let Some((_, ref sm, _, _)) = stokes_slot {
            for d in &sm.labels().domains {
                opts.stokes_domain_names.entry(d.id).or_insert_with(|| d.name.clone());
            }
            for b in &sm.labels().boundaries {
                opts.stokes_boundary_names.entry(b.id).or_insert_with(|| b.name.clone());
            }
        }
        for m in extra_models {
            fill_opt_labels(m);
            for d in &m.labels().domains {
                opts.mech_domain_names.entry(d.id).or_insert_with(|| d.name.clone());
            }
            for b in &m.labels().boundaries {
                opts.mech_boundary_names.entry(b.id).or_insert_with(|| b.name.clone());
            }
        }

        let explicit_mat_keys: BTreeSet<String> = params
            .get("domain_materials")
            .and_then(Value::as_object)
            .map(|o| o.keys().cloned().collect())
            .unwrap_or_default();

        let lib = self.library().ok();
        let opt_spec_ref = opt_spec_saved.as_ref().or_else(|| self.project.spec(opt_phys));
        if let Some(opt_spec) = opt_spec_ref {
            if opts.optical_azimuthal_order.is_none() && opt_result.scalar("azimuthal_order").is_none() {
                if let Some(m) = opt_spec.study.params.get("azimuthal_order").and_then(Value::as_i64) {
                    opts.optical_azimuthal_order = Some(m);
                }
            }
            if opts.optical_freq_hz.is_none() {
                let solved_freq = matches!(opt_result.study.as_str(), "cavity" | "axisymmetric_modes" | "driven")
                    .then(|| {
                        opt_result.solutions.get(opts.optical_mode_index).and_then(|sol| {
                            sol.value
                                .filter(|f| *f > 0.0 && f.is_finite())
                                .or_else(|| sol.eigenvalue.map(|e| e[0]).filter(|f| *f > 0.0 && f.is_finite()))
                        })
                    })
                    .flatten();
                if let Some(f) = solved_freq.or_else(|| infer_spec_opt_freq_hz(opt_spec)) {
                    opts.optical_freq_hz = Some(f);
                }
            }
            let wl = opts.optical_freq_hz.filter(|f| *f > 0.0).map(|f| femcore::optical::C0 / f);
            let mut ctx = Ctx::new(opt_model.as_ref());
            ctx.library = lib.clone();
            ctx.wavelength = wl;
            let props = self.registry.get(opt_phys).map(|p| p.properties()).unwrap_or_default();
            let all_opt_overridden = opt_model.labels().domains.iter().all(|d| explicit_mat_keys.contains(&d.name));
            let mats = match nyx_physics::decode::materials_by_label(opt_spec, &ctx, &props) {
                Ok(m) => Some(m),
                Err(e) => {
                    if !opt_spec.materials.is_empty() && !all_opt_overridden {
                        let at = match (opts.optical_freq_hz, wl) {
                            (Some(f), Some(w)) => format!(" at {f:.4e} Hz (lambda = {:.4} um)", w * 1e6),
                            (Some(f), None) => format!(" at {f:.4e} Hz"),
                            (None, Some(w)) => format!(" at lambda = {:.4} um", w * 1e6),
                            (None, None) => String::new(),
                        };
                        return Err(Error::invalid(format!(
                            "optomechanics: failed to evaluate optical materials{at}: {e}"
                        )));
                    }
                    None
                }
            };
            if let Some(mats) = mats {
                for d in &opt_model.labels().domains {
                    if explicit_mat_keys.contains(&d.name) {
                        continue;
                    }
                    let eps_r = if let Some(an) = mats.aniso.get(&d.id) {
                        if let Some(ref p) = an.permittivity {
                            femcore::material::tensor_global(p, an.euler_deg)
                        } else {
                            femcore::material::iso_tensor(mats.get(d.id, "eps_r").unwrap_or(1.0))
                        }
                    } else {
                        femcore::material::iso_tensor(mats.get(d.id, "eps_r").unwrap_or(1.0))
                    };
                    let pe = mats.aniso.get(&d.id).and_then(|an| {
                        an.photoelastic
                            .as_ref()
                            .map(|p| femcore::material::coupled::photoelastic_global(p, an.euler_deg))
                    });
                    let entry = opts.domain_materials.entry(d.name.clone()).or_insert_with(|| OptomechanicsDomainMat {
                        eps_r,
                        photoelastic: pe,
                        rho: 0.0,
                        ..Default::default()
                    });
                    entry.eps_r = eps_r;
                    if entry.photoelastic.is_none() {
                        entry.photoelastic = pe;
                    }
                }
            }
        }

        if let Some((_, _, ref sr, ref stokes_spec_saved)) = stokes_slot {
            let stokes_spec_ref = stokes_spec_saved.as_ref().or_else(|| self.project.spec(&sr.physics));
            if let Some(stokes_spec) = stokes_spec_ref {
                if opts.stokes_azimuthal_order.is_none() && sr.scalar("azimuthal_order").is_none() {
                    if let Some(m) = stokes_spec.study.params.get("azimuthal_order").and_then(Value::as_i64) {
                        opts.stokes_azimuthal_order = Some(m);
                    }
                }
                if opts.stokes_freq_hz.is_none() {
                    let st_idx = opts.stokes_mode_index.unwrap_or(0);
                    let solved_freq = matches!(sr.study.as_str(), "cavity" | "axisymmetric_modes" | "driven")
                        .then(|| {
                            sr.solutions.get(st_idx).and_then(|sol| {
                                sol.value
                                    .filter(|f| *f > 0.0 && f.is_finite())
                                    .or_else(|| sol.eigenvalue.map(|e| e[0]).filter(|f| *f > 0.0 && f.is_finite()))
                            })
                        })
                        .flatten();
                    if let Some(f) = solved_freq.or_else(|| infer_spec_opt_freq_hz(stokes_spec)) {
                        opts.stokes_freq_hz = Some(f);
                    }
                }
            }
        }

        let mech_spec_ref = mech_spec_saved.as_ref().or_else(|| self.project.spec(mech_phys));
        let dfs_pair = self.results.get("dfs").map(|s| (s.model.as_ref(), s.result.as_ref()));
        populate_optomechanics_options_from_specs(
            &self.registry,
            lib.as_ref(),
            opt_model.as_ref(),
            opt_spec_ref,
            opt_result,
            mech_model.as_ref(),
            mech_spec_ref,
            mech_result,
            dfs_pair,
            &explicit_mat_keys,
            opts,
        )
    }

    fn solve_backward_stokes_readonly(
        &self,
        opt_phys: &str,
        opt_model: &MeshedModel,
        opt_spec: &ProblemSpec,
        opt_result: &SolveResult,
        opt_idx: usize,
    ) -> Result<(SolveResult, usize), Error> {
        let mut bwd_spec = opt_spec.clone();
        match opt_result.study.as_str() {
            "modes" => {
                let Some(neff_re) = opt_result
                    .solutions
                    .get(opt_idx)
                    .and_then(|s| s.eigenvalue)
                    .map(|e| e[0])
                    .filter(|n| n.is_finite() && n.abs() > 1e-12)
                else {
                    return Err(Error::invalid(
                        "automatic backward optical solve requires a finite nonzero pump effective index n_eff",
                    ));
                };
                if !bwd_spec.study.params.is_object() {
                    bwd_spec.study.params = Value::Object(serde_json::Map::new());
                }
                let p_obj = bwd_spec.study.params.as_object_mut().expect("object inserted above");
                p_obj.remove("neff_target");
                p_obj.insert("n_target".into(), json!(-neff_re));
                let orig_min = p_obj.remove("min_neff").and_then(|v| v.as_f64()).filter(|v| v.is_finite());
                let orig_max = p_obj.remove("max_neff").and_then(|v| v.as_f64()).filter(|v| v.is_finite());
                match (orig_min, orig_max) {
                    (Some(lo), Some(hi)) if lo * hi >= 0.0 && lo >= 0.0 => {
                        p_obj.insert("min_neff".into(), json!(-hi));
                        p_obj.insert("max_neff".into(), json!(-lo));
                    }
                    (Some(lo), None) if lo > 0.0 => {
                        p_obj.insert("max_neff".into(), json!(-lo));
                    }
                    (None, Some(hi)) if hi > 0.0 => {
                        p_obj.insert("min_neff".into(), json!(-hi));
                    }
                    (Some(lo), Some(hi)) => {
                        p_obj.insert("min_neff".into(), json!(lo));
                        p_obj.insert("max_neff".into(), json!(hi));
                    }
                    _ => {}
                }
                let n_modes_cur = p_obj.get("n_modes").and_then(Value::as_u64).unwrap_or(1) as usize;
                let min_bwd = opt_result.solutions.len().max(2).max(n_modes_cur);
                p_obj.insert("n_modes".into(), json!(min_bwd));

                for bc in &mut bwd_spec.bcs {
                    if bc.kind == "periodic" {
                        if let Some(ph) = bc.params.get("phase").and_then(Value::as_f64).filter(|v| v.is_finite()) {
                            if let Some(obj) = bc.params.as_object_mut() {
                                obj.insert("phase".into(), json!(-ph));
                            }
                        }
                    }
                }
            }
            "axisymmetric_modes" => {
                let m_p = opt_result
                    .scalar("azimuthal_order")
                    .or_else(|| opt_spec.study.params.get("azimuthal_order").and_then(Value::as_f64))
                    .map(|v| v.round() as i64)
                    .unwrap_or(0);
                if let Some(p_obj) = bwd_spec.study.params.as_object_mut() {
                    p_obj.insert("azimuthal_order".into(), json!(-m_p));
                }
            }
            other => {
                return Err(Error::invalid(format!(
                    "automatic nonreciprocal backward SBS solve only supports 2D 'modes' or 'axisymmetric_modes' (got '{other}')"
                )));
            }
        }

        let physics_impl = crate::physics_for(&self.registry, opt_phys)?;
        let mut ctx = Ctx::new(opt_model);
        ctx.library = self.library().ok();
        ctx.temperature = bwd_spec.params.get("temperature").and_then(Value::as_f64);
        let mut bwd_result = physics_impl.solve_prepared(opt_model.prepared(), &bwd_spec, &mut ctx)?;
        crate::solve::name_domains(&mut bwd_result, opt_model);

        let bwd_idx = if opt_result.study == "modes" {
            #[cfg(feature = "ems")]
            {
                nyx_ems::best_backward_mode_overlap_index(opt_model.mesh(), opt_result, opt_idx, &bwd_result)
                    .map_err(Error::invalid)?
            }
            #[cfg(not(feature = "ems"))]
            {
                0usize
            }
        } else {
            0usize
        };
        Ok((bwd_result, bwd_idx))
    }

    fn run_optomechanics_analysis(&self, physics: &str, params: &Value) -> Result<Value, Error> {
        let lookup_slot = |slot_key: &str| -> Result<Option<StashedSlot>, Error> {
            let Some(v) = params.get(slot_key).filter(|v| !v.is_null()) else {
                return Ok(None);
            };
            let name = v
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Error::invalid(format!("parameter '{slot_key}' must be a non-empty slot name")))?;
            let (stored, spec) = self.saved_results.get(name).ok_or_else(|| {
                Error::invalid(format!("there is no stashed result named '{name}' (call stash_result first)"))
            })?;
            Ok(Some((stored.result.physics.clone(), stored.model.clone(), stored.result.clone(), spec.clone())))
        };

        let opt_slot = lookup_slot("optical_slot")?;
        let stokes_slot = lookup_slot("stokes_slot")?;
        let mech_slot = lookup_slot("mechanical_slot")?;
        let opt_slots_arr = self.resolve_slot_array(params, "optical_slots")?;
        let mech_slots_arr = self.resolve_slot_array(params, "mechanical_slots")?;

        let has_opt_list = params.get("optical_results").is_some_and(|v| !v.is_null());
        let has_mech_list = params.get("mechanical_results").is_some_and(|v| !v.is_null());
        let scan_triple = params.get("scan_triple").and_then(Value::as_bool).unwrap_or(false)
            || !opt_slots_arr.is_empty()
            || !mech_slots_arr.is_empty()
            || has_opt_list
            || has_mech_list;

        let primary_is_sms = opt_slot.is_none()
            && mech_slot.is_none()
            && self.stored_result(physics).is_some_and(|s| s.result.physics == "sms");

        let default_opt = || -> Result<StashedSlot, Error> {
            if primary_is_sms {
                let op = params
                    .get("optical_physics")
                    .and_then(Value::as_str)
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .unwrap_or("ems");
                let (om, or) = self.analysis_inputs(op)?;
                Ok((op.to_string(), om, or, None))
            } else {
                let (om, or) = self.analysis_inputs(physics)?;
                Ok((physics.to_string(), om, or, None))
            }
        };

        let default_mech = || -> Result<StashedSlot, Error> {
            if primary_is_sms {
                let (mm, mr) = self.analysis_inputs(physics)?;
                Ok((physics.to_string(), mm, mr, None))
            } else {
                let mp = params
                    .get("mechanical_physics")
                    .and_then(Value::as_str)
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .unwrap_or("sms");
                let (mm, mr) = self.analysis_inputs(mp)?;
                Ok((mp.to_string(), mm, mr, None))
            }
        };

        let mut opts = OptomechanicsOptions::from_params(params)?;
        if scan_triple {
            let triple_opts = TripleResonanceOptions::from_params(params)?;
            let mut opt_entries: Vec<StashedSlot> = Vec::new();
            if let Some(s) = opt_slot {
                opt_entries.push(s);
            }
            opt_entries.extend(opt_slots_arr);
            if let Some(s) = stokes_slot.clone() {
                opt_entries.push(s);
            }
            let base_opt = if opt_entries.is_empty() { default_opt()? } else { opt_entries[0].clone() };
            if opt_entries.is_empty() && !has_opt_list {
                opt_entries.push(base_opt.clone());
            }
            if let Some(v) = params.get("optical_results").filter(|v| !v.is_null()) {
                let extra: Vec<SolveResult> = serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'optical_results' array in params: {e}")))?;
                for r in extra {
                    opt_entries.push((base_opt.0.clone(), base_opt.1.clone(), Arc::new(r), base_opt.3.clone()));
                }
            }

            let mut mech_entries: Vec<StashedSlot> = Vec::new();
            if let Some(s) = mech_slot {
                mech_entries.push(s);
            }
            mech_entries.extend(mech_slots_arr);
            let base_mech = if mech_entries.is_empty() { default_mech()? } else { mech_entries[0].clone() };
            if mech_entries.is_empty() && !has_mech_list {
                mech_entries.push(base_mech.clone());
            }
            if let Some(v) = params.get("mechanical_results").filter(|v| !v.is_null()) {
                let extra: Vec<SolveResult> = serde_json::from_value(v.clone())
                    .map_err(|e| Error::invalid(format!("invalid 'mechanical_results' array in params: {e}")))?;
                for r in extra {
                    mech_entries.push((base_mech.0.clone(), base_mech.1.clone(), Arc::new(r), base_mech.3.clone()));
                }
            }
            if opt_entries.is_empty() || mech_entries.is_empty() {
                return Err(Error::invalid(
                    "optomechanics triple-resonance scan requires at least one optical and one mechanical result",
                ));
            }

            let extra_models: Vec<&Arc<MeshedModel>> =
                opt_entries.iter().chain(mech_entries.iter()).map(|e| &e.1).collect();
            self.populate_engine_optomechanics_options(
                params,
                &opt_entries[0],
                &mech_entries[0],
                stokes_slot.as_ref(),
                &extra_models,
                &mut opts,
            )?;
            let opt_refs: Vec<(&nyx_physics::Mesh, &SolveResult)> =
                opt_entries.iter().map(|(_, m, r, _)| (m.mesh().as_ref(), r.as_ref())).collect();
            let mech_refs: Vec<(&nyx_physics::Mesh, &SolveResult)> =
                mech_entries.iter().map(|(_, m, r, _)| (m.mesh().as_ref(), r.as_ref())).collect();
            let mut v = optomechanics_scan_triple_resonances(&opt_refs, &mech_refs, &opts, &triple_opts)?.to_json();
            let keys = if opt_entries[0].0 != mech_entries[0].0 {
                vec![opt_entries[0].0.clone(), mech_entries[0].0.clone()]
            } else {
                vec![opt_entries[0].0.clone()]
            };
            self.stamp_analysis_meta(
                &mut v,
                "optomechanics",
                physics,
                &[("optical_physics", &opt_entries[0].0), ("mechanical_physics", &mech_entries[0].0)],
                &keys,
            );
            return Ok(v);
        }

        let opt_entry = match opt_slot {
            Some(s) => s,
            None => default_opt()?,
        };
        let mech_entry = match mech_slot {
            Some(s) => s,
            None => default_mech()?,
        };
        self.populate_engine_optomechanics_options(
            params,
            &opt_entry,
            &mech_entry,
            stokes_slot.as_ref(),
            &[],
            &mut opts,
        )?;
        let (opt_phys, opt_model, opt_result, opt_spec_saved) = opt_entry;
        let (mech_phys, mech_model, mech_result, _) = mech_entry;

        let auto_bwd_solve: Option<SolveResult> = if stokes_slot.is_none()
            && opts.scattering == nyx_analysis::ScatteringDirection::Backward
            && opt_model.mesh().dim() == 2
        {
            let opt_outside: BTreeSet<i32> =
                FieldFrame::of(&opt_result).map(|f| f.outside.into_iter().collect()).unwrap_or_default();
            let opt_disc = opt_model.mesh().discretise_mixed().map_err(Error::invalid)?;
            let (route, _) = opts.classify_backward_scattering_route(&opt_disc, &opt_outside);
            let sol_has_bwd = opt_result.solutions.get(opts.optical_mode_index).is_some_and(|s| {
                ["Ex_bwd", "Ey_bwd", "Ez_bwd"].iter().all(|name| s.cell_fields.iter().any(|f| f.name == *name))
            });
            let need_bwd_solve = match route {
                BackwardScatteringRoute::ReciprocalUncoupledFlipEy => false,
                BackwardScatteringRoute::ReciprocalCoupledTranspose => !sol_has_bwd,
                BackwardScatteringRoute::NonreciprocalOrBlochSolve => true,
            };
            if need_bwd_solve {
                let opt_spec_ref =
                    opt_spec_saved.as_ref().or_else(|| self.project.spec(&opt_phys)).ok_or_else(|| {
                        Error::invalid("cannot run automatic backward optical solve without a problem specification")
                    })?;
                let (bwd_res, bwd_idx) = self.solve_backward_stokes_readonly(
                    &opt_phys,
                    &opt_model,
                    opt_spec_ref,
                    &opt_result,
                    opts.optical_mode_index,
                )?;
                opts.stokes_mode_index = Some(bwd_idx);
                Some(bwd_res)
            } else {
                None
            }
        } else {
            None
        };

        let stokes_pair = stokes_slot
            .as_ref()
            .map(|(_, sm, sr, _)| (sm.mesh().as_ref(), sr.as_ref()))
            .or_else(|| auto_bwd_solve.as_ref().map(|sr| (opt_model.mesh().as_ref(), sr)));
        let mut v = if opts.scan_modes {
            optomechanics_scan_modes(
                opt_model.mesh(),
                &opt_result,
                stokes_pair,
                mech_model.mesh(),
                &mech_result,
                &opts,
            )?
        } else {
            optomechanics_with_stokes_meshes(
                opt_model.mesh(),
                &opt_result,
                stokes_pair,
                mech_model.mesh(),
                &mech_result,
                &opts,
            )?
            .to_json()
        };
        let keys =
            if opt_phys != mech_phys { vec![opt_phys.clone(), mech_phys.clone()] } else { vec![physics.to_string()] };
        self.stamp_analysis_meta(
            &mut v,
            "optomechanics",
            physics,
            &[("optical_physics", &opt_phys), ("mechanical_physics", &mech_phys)],
            &keys,
        );
        Ok(v)
    }

    pub(crate) fn cmd_macromodel_export(&self, args: &Value) -> Result<Value, Error> {
        let path_str = args.get("path").and_then(Value::as_str).ok_or_else(|| Error::invalid("`path` is required"))?;
        let req_phys = match args.get("physics") {
            None | Some(Value::Null) => None,
            Some(Value::String(s)) => Some(s.as_str()),
            Some(_) => return Err(Error::invalid("`physics` must be a string")),
        };
        let physics: &str = match req_phys {
            Some(p) => {
                let st =
                    self.results.get(p).ok_or_else(|| Error::invalid(format!("no solved result for physics '{p}'")))?;
                if !nyx_analysis::network_applies(&st.result) {
                    return Err(Error::invalid(format!("physics '{p}' carries neither CircuitRom nor DrivenPortData")));
                }
                p
            }
            None => {
                if self.results.get("ems").is_some_and(|st| nyx_analysis::network_applies(&st.result)) {
                    "ems"
                } else {
                    let matching: Vec<&str> = self
                        .results
                        .iter()
                        .filter(|(_, st)| nyx_analysis::network_applies(&st.result))
                        .map(|(k, _)| k.as_str())
                        .collect();
                    match matching.as_slice() {
                        [only] => only,
                        [] => {
                            return Err(Error::invalid(
                                "no solved CircuitRom or DrivenPortData result is available for macromodel_export",
                            ))
                        }
                        _ => return Err(Error::invalid("multiple network results exist; pass `physics` explicitly")),
                    }
                }
            }
        };

        let format = match args.get("format") {
            None | Some(Value::Null) => {
                if std::path::Path::new(path_str)
                    .extension()
                    .and_then(|s| s.to_str())
                    .is_some_and(|e| e.eq_ignore_ascii_case("va"))
                {
                    "verilog_a"
                } else {
                    "spice"
                }
            }
            Some(Value::String(s)) => match s.as_str() {
                "spice" | "verilog_a" | "both" => s.as_str(),
                other => {
                    return Err(Error::invalid(format!(
                        "`format` must be 'spice', 'verilog_a', or 'both', not '{other}'"
                    )))
                }
            },
            Some(_) => return Err(Error::invalid("`format` must be a string")),
        };

        let mut mm_opts = serde_json::Map::new();
        if let Some(v) = args.get("order").filter(|v| !v.is_null()) {
            let ord = v.as_u64().ok_or_else(|| Error::invalid("`order` must be a positive integer"))?;
            mm_opts.insert("order".into(), json!(ord));
        }
        if let Some(v) = args.get("enforce_passivity").filter(|v| !v.is_null()) {
            let b = v.as_bool().ok_or_else(|| Error::invalid("`enforce_passivity` must be a boolean"))?;
            mm_opts.insert("enforce_passivity".into(), json!(b));
        }
        if let Some(v) = args.get("enforce_reciprocal").filter(|v| !v.is_null()) {
            let b = v.as_bool().ok_or_else(|| Error::invalid("`enforce_reciprocal` must be a boolean"))?;
            mm_opts.insert("enforce_reciprocal".into(), json!(b));
        }
        if let Some(v) = args.get("model_name").filter(|v| !v.is_null()) {
            let s = v.as_str().ok_or_else(|| Error::invalid("`model_name` must be a string"))?;
            mm_opts.insert("model_name".into(), json!(s));
        }

        let mut net_params_obj = match args.get("network_params") {
            None | Some(Value::Null) => serde_json::Map::new(),
            Some(Value::Object(m)) => m.clone(),
            Some(_) => return Err(Error::invalid("`network_params` must be an object")),
        };
        net_params_obj.insert("macromodel".into(), Value::Object(mm_opts));

        let st = &self.results[physics];
        let report = network_with_params(&st.result, &Value::Object(net_params_obj))?;
        let mm = report.macromodel.ok_or_else(|| Error::invalid("network analysis did not produce a macromodel"))?;

        let write_netlist = |dest: &std::path::Path, text: &str| -> Result<(), Error> {
            crate::path_guard::write_atomic_exclusive(dest, text.as_bytes())
                .map_err(|e| Error::invalid(format!("write macromodel '{}': {e}", dest.display())))
        };
        let main_path = std::path::Path::new(path_str);
        let verilog_a_path: Option<String> = match format {
            "spice" => {
                write_netlist(main_path, &mm.spice_subckt)?;
                None
            }
            "verilog_a" => {
                write_netlist(main_path, &mm.verilog_a)?;
                None
            }
            "both" => {
                let va_buf = main_path.with_extension("va");
                let va_str =
                    va_buf.to_str().ok_or_else(|| Error::invalid("non-UTF8 Verilog-A sibling path"))?.to_string();
                let checked_va = if !self.path_roots.is_empty() {
                    crate::path_guard::check_path(&self.path_roots, "macromodel_export", "path", &va_str)?
                } else {
                    va_buf
                };
                write_netlist(main_path, &mm.spice_subckt)?;
                write_netlist(&checked_va, &mm.verilog_a)?;
                Some(checked_va.to_string_lossy().into_owned())
            }
            _ => unreachable!(),
        };

        let mut out = json!({
            "path": path_str,
            "format": format,
            "physics": physics,
            "model_name": mm.model_name,
            "ports": mm.port_names,
            "z0_ohm": mm.z0_ohm,
            "order": mm.order,
            "is_reciprocal": mm.is_reciprocal,
            "vf_iters": mm.vf_iters,
            "vf_rms_err": mm.vf_rms_err,
            "final_rms_err": mm.final_rms_err,
            "max_rel_err": mm.max_rel_err,
            "passivity": mm.passivity,
        });
        if let Some(vp) = verilog_a_path {
            out["verilog_a_path"] = json!(vp);
        }
        Ok(out)
    }

    pub(crate) fn cmd_pce_surrogate(&mut self, args: &Value) -> Result<Value, Error> {
        let has_sweep = args.get("sweep").is_some_and(|v| !v.is_null());
        let has_inline = args.get("parameters").is_some_and(|v| !v.is_null())
            || args.get("samples").is_some_and(|v| !v.is_null())
            || args.get("values").is_some_and(|v| !v.is_null());

        if has_sweep && has_inline {
            return Err(Error::invalid(
                "pass either `sweep` + `quantity` or inline `parameters`/`samples`/`values`, not both",
            ));
        }
        if !has_sweep && !has_inline {
            return Err(Error::invalid("pass either `sweep` + `quantity` or inline `parameters`, `samples`, `values`"));
        }

        let mut opts = PceOptions::default();
        if let Some(v) = args.get("max_degree").filter(|v| !v.is_null()) {
            let deg = v.as_u64().ok_or_else(|| Error::invalid("`max_degree` must be an integer"))?;
            if deg > 16 {
                return Err(Error::invalid("`max_degree` must be <= 16"));
            }
            opts.max_degree = deg as usize;
        }
        if let Some(v) = args.get("q_norm").filter(|v| !v.is_null()) {
            opts.q_norm = v.as_f64().ok_or_else(|| Error::invalid("`q_norm` must be a number"))?;
        }
        if let Some(v) = args.get("min_q2_loo").filter(|v| !v.is_null()) {
            opts.min_q2_loo = v.as_f64().ok_or_else(|| Error::invalid("`min_q2_loo` must be a number"))?;
        }
        if let Some(v) = args.get("strict_guard").filter(|v| !v.is_null()) {
            opts.strict_guard = v.as_bool().ok_or_else(|| Error::invalid("`strict_guard` must be a boolean"))?;
        }
        if let Some(v) = args.get("unit").filter(|v| !v.is_null()) {
            opts.unit = v.as_str().ok_or_else(|| Error::invalid("`unit` must be a string"))?.to_string();
        }

        let (params, samples, values): (Vec<PceParamSpec>, Vec<Vec<f64>>, Vec<f64>) = if has_sweep {
            let id = args
                .get("sweep")
                .and_then(Value::as_u64)
                .ok_or_else(|| Error::invalid("`sweep` must be a non-negative integer (>= 0) id"))?;
            let quantity = args
                .get("quantity")
                .and_then(Value::as_str)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Error::invalid("`quantity` is required when fitting PCE from a sweep"))?;
            opts.qoi_name = args.get("qoi_name").and_then(Value::as_str).unwrap_or(quantity).to_string();

            let wait_s = args.get("wait_s").and_then(Value::as_f64).unwrap_or(300.0);
            let tbl = self.sweep_table(&json!({ "sweep": id, "wait_s": wait_s }))?;
            if tbl.get("complete").and_then(Value::as_bool) != Some(true) {
                return Err(Error::invalid(format!(
                    "sweep {id} is not complete yet; increase `wait_s` or wait for completion"
                )));
            }
            let dims = self
                .sweeps
                .get(&id)
                .and_then(|sw| sw.qmc_dims.as_ref())
                .ok_or_else(|| {
                    Error::invalid(format!(
                        "sweep {id} does not carry QMC sampling marginals; launch with `sampling` or pass inline parameters/samples/values"
                    ))
                })?
                .clone();

            let p_specs: Vec<PceParamSpec> = dims
                .iter()
                .map(|d| PceParamSpec {
                    name: d.col_name.clone(),
                    dist: match d.distribution {
                        crate::qmc::MarginDistribution::Uniform { min, max } => PceDistribution::Uniform { min, max },
                        crate::qmc::MarginDistribution::Normal { mean, sigma, .. } => {
                            PceDistribution::Normal { mean, sigma }
                        }
                    },
                })
                .collect();

            let rows = tbl
                .get("points")
                .and_then(Value::as_array)
                .ok_or_else(|| Error::invalid("sweep_table missing `points` array"))?;
            let mut xs = Vec::new();
            let mut ys = Vec::new();
            for row in rows {
                if row.get("state").and_then(Value::as_str) != Some("done") {
                    continue;
                }
                let coords: Vec<f64> = row
                    .get("params")
                    .and_then(Value::as_array)
                    .ok_or_else(|| Error::invalid("QMC sweep row missing `params` array"))?
                    .iter()
                    .map(|v| v.as_f64().ok_or_else(|| Error::invalid("non-numeric QMC param value")))
                    .collect::<Result<Vec<_>, _>>()?;
                if coords.len() != p_specs.len() {
                    return Err(Error::invalid("QMC row parameter count mismatch"));
                }
                let y = extract_sweep_row_quantity(row, quantity)?;
                xs.push(coords);
                ys.push(y);
            }
            if ys.is_empty() {
                return Err(Error::invalid(format!("sweep {id} has no completed (`done`) samples")));
            }
            (p_specs, xs, ys)
        } else {
            let p_val =
                args.get("parameters").ok_or_else(|| Error::invalid("`parameters` is required in inline mode"))?;
            let s_val = args.get("samples").ok_or_else(|| Error::invalid("`samples` is required in inline mode"))?;
            let v_val = args.get("values").ok_or_else(|| Error::invalid("`values` is required in inline mode"))?;
            if let Some(qoi) = args.get("qoi_name").and_then(Value::as_str) {
                opts.qoi_name = qoi.to_string();
            }
            let p_specs: Vec<PceParamSpec> = serde_json::from_value(p_val.clone())
                .map_err(|e| Error::invalid(format!("invalid `parameters`: {e}")))?;
            let xs: Vec<Vec<f64>> =
                serde_json::from_value(s_val.clone()).map_err(|e| Error::invalid(format!("invalid `samples`: {e}")))?;
            let ys: Vec<f64> =
                serde_json::from_value(v_val.clone()).map_err(|e| Error::invalid(format!("invalid `values`: {e}")))?;
            (p_specs, xs, ys)
        };

        let report = fit_pce(&params, &samples, &values, &opts)?;
        serde_json::to_value(&report).map_err(|e| Error::invalid(format!("serialize PceReport: {e}")))
    }

    fn run_transmission_line_analysis(
        &self,
        physics: &str,
        model: &MeshedModel,
        result: &SolveResult,
        params: &Value,
    ) -> Result<Value, Error> {
        let want_vacuum = match params.get("vacuum_solve").filter(|v| !v.is_null()) {
            Some(v) => {
                v.as_bool().ok_or_else(|| Error::invalid("transmission_line: 'vacuum_solve' must be a boolean"))?
            }
            None => false,
        };
        let stripped;
        let forwarded = if let Some(obj) = params.as_object() {
            let mut m = obj.clone();
            m.remove("vacuum_solve");
            stripped = Value::Object(m);
            &stripped
        } else {
            params
        };
        let has_ref = forwarded.get("c0_per_m").is_some_and(|v| !v.is_null())
            || forwarded.get("vacuum_result").is_some_and(|v| !v.is_null());
        let vac_res =
            if want_vacuum && !has_ref { Some(self.solve_electrostatic_vacuum(physics, model)?) } else { None };
        let rep = transmission_line_with_vacuum_and_params(model.mesh(), result, vac_res.as_ref(), forwarded)?;
        serde_json::to_value(rep).map_err(|e| Error::invalid(format!("transmission_line serialize: {e}")))
    }

    fn solve_electrostatic_vacuum(&self, physics: &str, model: &MeshedModel) -> Result<SolveResult, Error> {
        #[cfg(not(feature = "dfs"))]
        {
            let _ = (physics, model);
            Err(Error::Unsupported(
                "transmission_line vacuum_solve requires nyx-engine built with the `dfs` physics feature".into(),
            ))
        }
        #[cfg(feature = "dfs")]
        {
            let spec = self
                .project
                .spec(physics)
                .ok_or_else(|| Error::invalid(format!("no problem specification stored for '{physics}'")))?
                .clone();
            let mut ctx = Ctx::new(model);
            ctx.library = self.library().ok();
            ctx.temperature = spec.params.get("temperature").and_then(Value::as_f64);
            let mut problem = nyx_dfs::decode(&spec, &ctx)?;
            problem.adapt_passes = 1;
            problem.materials.default.insert("eps_r".into(), 1.0);
            problem.materials.default.remove("eps_r_im");
            problem.materials.default.remove("tan_delta");
            for d in &model.labels().domains {
                let props = problem.materials.domains.entry(d.id).or_default();
                props.insert("eps_r".into(), 1.0);
                props.remove("eps_r_im");
                props.remove("tan_delta");
            }
            for props in problem.materials.domains.values_mut() {
                props.insert("eps_r".into(), 1.0);
                props.remove("eps_r_im");
                props.remove("tan_delta");
            }
            for an in problem.materials.aniso.values_mut() {
                an.permittivity = None;
                an.permittivity_im = None;
            }
            let progress = femcore::progress::current().unwrap_or_else(femcore::progress::Progress::new);
            let _guard = femcore::progress::install(&progress);
            nyx_dfs::run(model.mesh(), &problem, &progress)
        }
    }

    fn populate_post_params(
        &self,
        analysis: &str,
        physics: &str,
        model: &MeshedModel,
        result: &SolveResult,
        params: &Value,
    ) -> Value {
        let mut obj = params.as_object().cloned().unwrap_or_default();

        let dn_entry = obj.entry("domain_names").or_insert_with(|| json!({}));
        if let Some(dn_map) = dn_entry.as_object_mut() {
            for (id, name) in model.domain_name_map() {
                dn_map.entry(id.to_string()).or_insert_with(|| json!(name));
            }
        }
        if matches!(analysis, "wall_loss" | "cavity_metrics" | "tls_participation" | "thermoelastic_q") {
            let bn_entry = obj.entry("boundary_names").or_insert_with(|| json!({}));
            if let Some(bn_map) = bn_entry.as_object_mut() {
                for (id, name) in model.boundary_name_map() {
                    bn_map.entry(id.to_string()).or_insert_with(|| json!(name));
                }
            }
        }
        if analysis == "tls_participation" {
            return Value::Object(obj);
        }

        let spec_opt = self.project.spec(physics);
        if analysis == "dissipation" {
            self.populate_dissipation_post_params(physics, model, result, spec_opt, &mut obj);
            return Value::Object(obj);
        }
        if analysis == "thermoelastic_q" {
            self.populate_thermoelastic_post_params(physics, model, result, spec_opt, &mut obj);
            return Value::Object(obj);
        }
        if analysis == "farfield" {
            let sym_unset = obj.get("symmetry").is_none_or(Value::is_null);
            if sym_unset {
                if let Some(sym) = spec_opt
                    .and_then(|s| s.study.params.get("symmetry"))
                    .and_then(Value::as_str)
                    .map(str::trim)
                    .filter(|s| !s.is_empty() && !s.eq_ignore_ascii_case("none"))
                {
                    obj.insert("symmetry".into(), json!(sym));
                }
            }
            let surface_unset =
                obj.get("surface").is_none_or(Value::is_null) && obj.get("box").is_none_or(Value::is_null);
            if surface_unset && nyx_physics::FieldFrame::of(result).is_none_or(|f| f.outside.is_empty()) {
                if let Some(spec) = spec_opt {
                    let mut rad_labels: Vec<i32> = Vec::new();
                    for bc in &spec.bcs {
                        if bc.kind == "radiation" {
                            if let Ok(bs) = LabelResolver::boundaries(model, &bc.on) {
                                rad_labels.extend(bs);
                            }
                        }
                    }
                    rad_labels.sort_unstable();
                    rad_labels.dedup();
                    if !rad_labels.is_empty() {
                        obj.insert("surface".into(), json!({ "kind": "labels", "labels": rad_labels }));
                    }
                }
            }
            let power_unset = !obj.contains_key("use_port_power") && !obj.contains_key("input_power_w");
            if power_unset && nyx_physics::DrivenPortData::of(result).is_some() {
                obj.insert("use_port_power".into(), json!(true));
            }
            return Value::Object(obj);
        }

        let sol_idx = obj.get("solution").and_then(Value::as_u64).unwrap_or(0) as usize;
        let is_freq_eig =
            matches!(result.study.as_str(), "cavity" | "axisymmetric_modes" | "bloch_bands" | "eigenfrequency");
        let inferred_lam = obj
            .get("wavelength_m")
            .and_then(Value::as_f64)
            .or_else(|| obj.get("wavelength_um").and_then(Value::as_f64).map(|u| u * 1.0e-6))
            .or_else(|| result.scalar("wavelength"))
            .or_else(|| {
                is_freq_eig
                    .then(|| result.solutions.get(sol_idx))
                    .flatten()
                    .and_then(|s| s.eigenvalue.map(|e| e[0]).or(s.value))
                    .filter(|f| *f > 0.0 && f.is_finite())
                    .map(|f| C0 / f)
            })
            .or_else(|| {
                spec_opt.and_then(|s| {
                    s.study
                        .params
                        .get("wavelength")
                        .and_then(Value::as_f64)
                        .filter(|w| *w > 0.0 && w.is_finite())
                        .or_else(|| infer_spec_opt_freq_hz(s).map(|f| C0 / f))
                })
            });
        if matches!(analysis, "thermo_optic" | "mode_volume")
            && !obj.contains_key("wavelength_m")
            && !obj.contains_key("wavelength_um")
        {
            if let Some(lam) = inferred_lam.filter(|w| w.is_finite() && *w > 0.0) {
                obj.insert("wavelength_m".into(), json!(lam));
            }
        }
        if analysis == "overlap_beam" && !obj.contains_key("freq_hz") && !obj.contains_key("f_hz") {
            if let Some(lam) = inferred_lam.filter(|w| w.is_finite() && *w > 0.0) {
                obj.insert("freq_hz".into(), json!(C0 / lam));
            }
        }
        if matches!(analysis, "wall_loss" | "cavity_metrics") {
            if !obj.contains_key("freq_hz") && !obj.contains_key("f_hz") {
                if let Some(f_hz) = spec_opt.and_then(infer_spec_opt_freq_hz) {
                    let has_sol_freq = result
                        .solutions
                        .get(sol_idx)
                        .and_then(|s| s.eigenvalue.map(|e| e[0]).or(s.value))
                        .is_some_and(|f| f.is_finite() && f > 0.0);
                    if !has_sol_freq {
                        obj.insert("freq_hz".into(), json!(f_hz));
                    }
                } else if !obj.contains_key("wavelength_m") && !obj.contains_key("wavelength_um") {
                    if let Some(lam) = inferred_lam.filter(|w| w.is_finite() && *w > 0.0) {
                        obj.insert("wavelength_m".into(), json!(lam));
                    }
                }
            }
            if !obj.contains_key("axisymmetric") {
                let is_axisym = result.study == "axisymmetric_modes"
                    || spec_opt.is_some_and(|s| {
                        s.study.kind == "axisymmetric_modes"
                            || s.study.params.get("axisymmetric").and_then(Value::as_bool) == Some(true)
                    });
                if is_axisym {
                    obj.insert("axisymmetric".into(), json!(true));
                } else if model.mesh().dim() == 3 {
                    obj.insert("axisymmetric".into(), json!(false));
                }
            }
            if !obj.contains_key("azimuthal_order") {
                if let Some(m_az) = result.scalar("azimuthal_order").or_else(|| {
                    spec_opt.and_then(|s| {
                        s.study
                            .params
                            .get("azimuthal_order")
                            .or_else(|| s.study.params.get("m"))
                            .and_then(Value::as_f64)
                    })
                }) {
                    obj.insert("azimuthal_order".into(), json!(m_az));
                }
            }
        }

        let lib = self.library().ok();
        let mut mat_ref_temp: Option<f64> = None;
        if let Some(spec) = spec_opt {
            let mut pml_domains = BTreeSet::new();
            for bc in &spec.bcs {
                if bc.kind == "pml" {
                    if let Ok(ids) = LabelResolver::domains(model, &bc.on) {
                        pml_domains.extend(ids);
                    }
                }
            }
            let t_eval = obj
                .get("t_ref_k")
                .and_then(Value::as_f64)
                .or_else(|| spec.params.get("temperature").and_then(Value::as_f64))
                .filter(|t| t.is_finite() && *t > 0.0)
                .unwrap_or(293.15);

            let dn_dt_by_id = if matches!(analysis, "thermo_optic" | "mode_volume") {
                extract_dn_dt_by_id(spec, model, lib.as_ref(), inferred_lam, t_eval, &mut mat_ref_temp)
            } else {
                std::collections::BTreeMap::new()
            };

            let mut ctx = Ctx::new(model);
            ctx.library = lib;
            ctx.temperature = Some(t_eval);
            ctx.wavelength = inferred_lam;
            let props = self.registry.get(physics).map(|p| p.properties()).unwrap_or_default();
            if let Ok(mats) = nyx_physics::decode::materials_by_label(spec, &ctx, &props) {
                let dm_entry = obj.entry("domain_materials").or_insert_with(|| json!({}));
                if let Some(dm_map) = dm_entry.as_object_mut() {
                    for d in &model.labels().domains {
                        let eps_r = if let Some(t) = mats.aniso.get(&d.id).and_then(|an| an.permittivity.as_ref()) {
                            let an = &mats.aniso[&d.id];
                            let g = femcore::material::tensor_global(t, an.euler_deg);
                            (g[0][0] + g[1][1] + g[2][2]) / 3.0
                        } else {
                            mats.get(d.id, "eps_r").or_else(|| mats.get(d.id, "n").map(|n| n * n)).unwrap_or(1.0)
                        };
                        let dn_dt = dn_dt_by_id.get(&d.id).copied().unwrap_or(0.0);
                        let is_pml = pml_domains.contains(&d.id);
                        let entry = dm_map.entry(d.name.clone()).or_insert_with(|| json!({}));
                        if let Some(mobj) = entry.as_object_mut() {
                            mobj.entry("eps_r").or_insert_with(|| json!(eps_r));
                            if dn_dt != 0.0 {
                                mobj.entry("dn_dT").or_insert_with(|| json!(dn_dt));
                            }
                            if is_pml {
                                mobj.entry("is_pml").or_insert_with(|| json!(true));
                            }
                        }
                    }
                }
                if matches!(analysis, "wall_loss" | "cavity_metrics") {
                    for d in &model.labels().domains {
                        if let Some(mu_r) =
                            mats.get(d.id, "mu_r").filter(|m| m.is_finite() && *m > 0.0 && (*m - 1.0).abs() > 1e-12)
                        {
                            let doms = obj.entry("domains").or_insert_with(|| json!({}));
                            if let Some(dmap) = doms.as_object_mut() {
                                let entry = dmap.entry(d.name.clone()).or_insert_with(|| json!({}));
                                if let Some(mobj) = entry.as_object_mut() {
                                    mobj.entry("mu_r").or_insert_with(|| json!(mu_r));
                                }
                            }
                        }
                    }
                }
            }
        }

        if analysis == "thermo_optic" {
            if !obj.contains_key("t_ref_k") {
                if let Some(tref) = spec_opt
                    .and_then(|s| s.params.get("temperature").and_then(Value::as_f64))
                    .or(mat_ref_temp)
                    .filter(|t| t.is_finite() && *t > 0.0)
                {
                    obj.insert("t_ref_k".into(), json!(tref));
                }
            }
            let has_temp_override = obj.contains_key("temperature_field")
                || obj.contains_key("delta_t_field")
                || obj.contains_key("delta_t_k");
            if !has_temp_override {
                if let Some(dfs_slot) = self.results.get("dfs") {
                    if let Some(sampled) = sample_dfs_temperature_for_model(
                        dfs_slot.model.as_ref(),
                        dfs_slot.result.as_ref(),
                        model,
                        result,
                    ) {
                        obj.insert("temperature_field".into(), json!(sampled));
                    }
                }
            }
        }

        Value::Object(obj)
    }

    fn populate_dissipation_post_params(
        &self,
        physics: &str,
        model: &MeshedModel,
        result: &SolveResult,
        spec_opt: Option<&ProblemSpec>,
        obj: &mut serde_json::Map<String, Value>,
    ) {
        let Some(spec) = spec_opt else { return };
        if !obj.contains_key("temperature_k") && !obj.contains_key("T_K") && !obj.contains_key("t_k") {
            if let Some(t_k) = spec
                .params
                .get("temperature")
                .or_else(|| spec.study.params.get("temperature"))
                .and_then(Value::as_f64)
                .filter(|t| t.is_finite() && *t > 0.0)
            {
                obj.insert("temperature_k".into(), json!(t_k));
            }
        }
        if !obj.contains_key("freq_hz") && !obj.contains_key("f_hz") {
            if let Some(f_hz) = spec
                .study
                .params
                .get("freq_hz")
                .or_else(|| spec.study.params.get("freq"))
                .or_else(|| spec.params.get("freq_hz"))
                .and_then(Value::as_f64)
                .or_else(|| result.scalar("frequency"))
                .filter(|f| f.is_finite() && *f > 0.0)
            {
                obj.insert("freq_hz".into(), json!(f_hz));
            }
        }
        if !obj.contains_key("axisymmetric") {
            let is_axisym = result.study.contains("axisym")
                || spec.study.kind.contains("axisym")
                || spec.study.params.get("axisymmetric").and_then(Value::as_bool) == Some(true);
            if is_axisym {
                obj.insert("axisymmetric".into(), json!(true));
            }
        }
        if !obj.contains_key("plane") {
            if let Some(p) = spec.study.params.get("plane").and_then(Value::as_str) {
                obj.insert("plane".into(), json!(p));
            }
        }
        if !obj.contains_key("thickness_m") && !obj.contains_key("thickness") {
            if let Some(th) =
                spec.study.params.get("thickness").and_then(Value::as_f64).filter(|x| x.is_finite() && *x > 0.0)
            {
                obj.insert("thickness_m".into(), json!(th));
            }
        }
        if !obj.contains_key("inactive") {
            let mut inact = BTreeSet::new();
            for bc in &spec.bcs {
                if matches!(bc.kind.as_str(), "pml" | "infinite_element" | "inactive") {
                    if let Ok(ids) = LabelResolver::domains(model, &bc.on) {
                        inact.extend(ids);
                    }
                }
            }
            if !inact.is_empty() {
                obj.insert("inactive".into(), json!(inact.into_iter().collect::<Vec<_>>()));
            }
        }

        let has_top_e = ["e_pa", "E", "youngs_modulus_pa"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));
        let has_top_nu = ["nu", "sigma", "poisson_ratio"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));
        let has_top_phi =
            ["phi", "loss_angle", "loss_angles"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));

        let lib = self.library().ok();
        let mut inline_phi: std::collections::BTreeMap<i32, f64> = std::collections::BTreeMap::new();
        for (region, assign) in &spec.materials {
            let phi_opt = match assign {
                MaterialAssign::Props(m) => {
                    m.get("phi").or_else(|| m.get("loss_angle")).or_else(|| m.get("loss_factor")).copied()
                }
                MaterialAssign::PropsTensor(m) | MaterialAssign::Override { overrides: m, .. } => {
                    m.get("phi").or_else(|| m.get("loss_angle")).or_else(|| m.get("loss_factor")).and_then(
                        |v| match v {
                            nyx_physics::PropValue::Scalar(s) => Some(*s),
                            _ => None,
                        },
                    )
                }
                MaterialAssign::Named(_) | MaterialAssign::Oriented { .. } => None,
            };
            if let Some(phi) = phi_opt.filter(|p| p.is_finite() && *p >= 0.0) {
                if let Ok(ids) = LabelResolver::domains(model, region) {
                    for id in ids {
                        inline_phi.insert(id, phi);
                    }
                }
            }
        }

        let mut ctx = Ctx::new(model);
        ctx.library = lib;
        ctx.temperature = obj.get("temperature_k").and_then(Value::as_f64);
        let props = self.registry.get(physics).map(|p| p.properties()).unwrap_or_default();
        if let Ok(mats) = nyx_physics::decode::materials_by_label(spec, &ctx, &props) {
            for d in &model.labels().domains {
                let id_key = d.id.to_string();
                let user_dom = obj.get("domains").and_then(Value::as_object);
                let user_has_key = |keys: &[&str]| -> bool {
                    user_dom.is_some_and(|dm| {
                        [id_key.as_str(), d.name.as_str()].iter().any(|k| {
                            dm.get(*k)
                                .and_then(Value::as_object)
                                .is_some_and(|m| keys.iter().any(|pk| m.contains_key(*pk)))
                        })
                    })
                };
                let e_opt = if !has_top_e && !user_has_key(&["e_pa", "E", "youngs_modulus_pa"]) {
                    mats.get(d.id, "E").filter(|x| x.is_finite() && *x > 0.0)
                } else {
                    None
                };
                let nu_opt = if !has_top_nu && !user_has_key(&["nu", "sigma", "poisson_ratio"]) {
                    mats.get(d.id, "nu").filter(|x| x.is_finite() && *x > -1.0 && *x < 0.5)
                } else {
                    None
                };
                let phi_opt = if !has_top_phi && !user_has_key(&["phi", "loss_angle"]) {
                    mats.aniso
                        .get(&d.id)
                        .and_then(|an| an.loss_factor)
                        .or_else(|| inline_phi.get(&d.id).copied())
                        .filter(|p| p.is_finite() && *p >= 0.0)
                } else {
                    None
                };
                if e_opt.is_none() && nu_opt.is_none() && phi_opt.is_none() {
                    continue;
                }
                let doms = obj.entry("domains").or_insert_with(|| json!({}));
                if let Some(dmap) = doms.as_object_mut() {
                    let entry = dmap.entry(d.name.clone()).or_insert_with(|| json!({}));
                    if let Some(mobj) = entry.as_object_mut() {
                        if let Some(e) = e_opt {
                            mobj.entry("e_pa").or_insert_with(|| json!(e));
                        }
                        if let Some(nu) = nu_opt {
                            mobj.entry("nu").or_insert_with(|| json!(nu));
                        }
                        if let Some(phi) = phi_opt {
                            mobj.entry("phi").or_insert_with(|| json!(phi));
                        }
                    }
                }
            }
        }
    }

    fn populate_thermoelastic_post_params(
        &self,
        physics: &str,
        model: &MeshedModel,
        result: &SolveResult,
        spec_opt: Option<&ProblemSpec>,
        obj: &mut serde_json::Map<String, Value>,
    ) {
        if !obj.contains_key("axisymmetric") {
            let is_axisym = result.study == "axisymmetric_eigenfrequency"
                || result.study.contains("axisym")
                || spec_opt.is_some_and(|s| s.study.kind.contains("axisym"));
            if is_axisym {
                obj.insert("axisymmetric".into(), json!(true));
            }
        }
        if !obj.contains_key("azimuthal_order") && !obj.contains_key("m") {
            if let Some(m_az) = result.scalar("azimuthal_order").or_else(|| {
                spec_opt.and_then(|s| {
                    s.study.params.get("azimuthal_order").or_else(|| s.study.params.get("m")).and_then(Value::as_f64)
                })
            }) {
                obj.insert("azimuthal_order".into(), json!(m_az));
            }
        }
        if !obj.contains_key("wavevector") && !obj.contains_key("q") {
            if let Some(q_wg) = result.scalar("wavevector").or_else(|| {
                spec_opt.and_then(|s| {
                    s.study.params.get("wavevector").or_else(|| s.study.params.get("q")).and_then(Value::as_f64)
                })
            }) {
                obj.insert("wavevector".into(), json!(q_wg));
            }
        }
        let Some(spec) = spec_opt else { return };

        let lib = self.library().ok();
        let dfs_spec_opt = self.project.spec("dfs");
        if !obj.contains_key("temperature_k")
            && !obj.contains_key("temperature_K")
            && !obj.contains_key("t0_k")
            && !obj.contains_key("T0")
            && !obj.contains_key("temperature")
        {
            let spec_t = spec
                .params
                .get("temperature")
                .or_else(|| spec.study.params.get("temperature"))
                .and_then(Value::as_f64)
                .filter(|t| t.is_finite() && *t > 0.0)
                .or_else(|| {
                    dfs_spec_opt.and_then(|ds| {
                        ds.params
                            .get("temperature")
                            .or_else(|| ds.study.params.get("temperature"))
                            .and_then(Value::as_f64)
                            .filter(|t| t.is_finite() && *t > 0.0)
                    })
                })
                .or_else(|| {
                    let lib_ref = lib.as_ref()?;
                    spec.materials.values().find_map(|assign| {
                        let (mat_name, _) = assign.library_ref()?;
                        lib_ref.require(mat_name).ok()?.reference_temperature.filter(|t| t.is_finite() && *t > 0.0)
                    })
                });
            if let Some(t_k) = spec_t {
                obj.insert("temperature_k".into(), json!(t_k));
            }
        }
        let t_eval = ["temperature_k", "temperature_K", "t0_k", "T0", "temperature"]
            .iter()
            .find_map(|k| obj.get(*k).and_then(Value::as_f64))
            .filter(|t| t.is_finite() && *t > 0.0)
            .unwrap_or(293.15);

        if !obj.contains_key("plane") {
            if let Some(p) = spec.params.get("plane").or_else(|| spec.study.params.get("plane")).and_then(Value::as_str)
            {
                obj.insert("plane".into(), json!(p));
            }
        }
        if !obj.contains_key("thickness_m") && !obj.contains_key("thickness") {
            if let Some(th) = spec
                .params
                .get("thickness")
                .or_else(|| spec.study.params.get("thickness"))
                .and_then(Value::as_f64)
                .filter(|x| x.is_finite() && *x > 0.0)
            {
                obj.insert("thickness_m".into(), json!(th));
            }
        }
        if !obj.contains_key("inactive") {
            let mut inact = BTreeSet::new();
            for bc in &spec.bcs {
                if matches!(bc.kind.as_str(), "pml" | "infinite_element" | "inactive") {
                    if let Ok(ids) = LabelResolver::domains(model, &bc.on) {
                        inact.extend(ids);
                    }
                }
            }
            if !inact.is_empty() {
                obj.insert("inactive".into(), json!(inact.into_iter().collect::<Vec<_>>()));
            }
        }

        let prop_to_m3 = |pv: &nyx_physics::PropValue| -> Option<M3> {
            match pv {
                nyx_physics::PropValue::Scalar(s) => Some([[*s, 0.0, 0.0], [0.0, *s, 0.0], [0.0, 0.0, *s]]),
                nyx_physics::PropValue::Diag([x, y, z]) => Some([[*x, 0.0, 0.0], [0.0, *y, 0.0], [0.0, 0.0, *z]]),
                nyx_physics::PropValue::Sym6([xx, yy, zz, xy, xz, yz]) => {
                    Some([[*xx, *xy, *xz], [*xy, *yy, *yz], [*xz, *yz, *zz]])
                }
                nyx_physics::PropValue::Matrix(m) => Some(*m),
                nyx_physics::PropValue::Matrix3x6(_) => None,
            }
        };
        let m3_to_json = |m: &M3| -> Value {
            let refv = m[0][0].abs().max(m[1][1].abs()).max(m[2][2].abs()).max(1e-30);
            let iso = (m[0][0] - m[1][1]).abs() <= 1e-12 * refv
                && (m[0][0] - m[2][2]).abs() <= 1e-12 * refv
                && m[0][1].abs() <= 1e-12 * refv
                && m[0][2].abs() <= 1e-12 * refv
                && m[1][2].abs() <= 1e-12 * refv;
            if iso {
                json!(m[0][0])
            } else {
                json!(m)
            }
        };

        #[derive(Default, Clone)]
        struct DomainThermalCache {
            k: Option<M3>,
            cp: Option<f64>,
            alpha: Option<M3>,
            rho: Option<f64>,
        }
        let mut thermal_cache: std::collections::BTreeMap<i32, DomainThermalCache> = std::collections::BTreeMap::new();

        let mut collect_from_spec = |src_spec: &ProblemSpec, overwrite: bool| {
            for (region, assign) in &src_spec.materials {
                let Ok(ids) = LabelResolver::domains(model, region) else { continue };
                let mut k_val: Option<M3> = None;
                let mut cp_val: Option<f64> = None;
                let mut alpha_val: Option<M3> = None;
                let mut rho_val: Option<f64> = None;

                if let Some((mat_name, euler)) = assign.library_ref() {
                    if let Some(lib_ref) = lib.as_ref() {
                        if let Ok(mat) = lib_ref.require(mat_name) {
                            let rot = rotation(euler);
                            k_val =
                                mat.thermal_conductivity_at(Some(t_eval)).map(|tp| rotate_tensor(&tp.matrix(), &rot));
                            cp_val = mat.specific_heat_at(Some(t_eval));
                            alpha_val =
                                mat.thermal_expansion_at(Some(t_eval)).map(|tp| rotate_tensor(&tp.matrix(), &rot));
                            rho_val = mat.density;
                        }
                    }
                }
                if let MaterialAssign::Props(m) = assign {
                    if let Some(&v) = m.get("k") {
                        k_val = Some([[v, 0.0, 0.0], [0.0, v, 0.0], [0.0, 0.0, v]]);
                    }
                    if let Some(&v) = m.get("Cp").or_else(|| m.get("cp")) {
                        cp_val = Some(v);
                    }
                    if let Some(&v) = m.get("alpha") {
                        alpha_val = Some([[v, 0.0, 0.0], [0.0, v, 0.0], [0.0, 0.0, v]]);
                    }
                    if let Some(&v) = m.get("rho") {
                        rho_val = Some(v);
                    }
                } else if let Some(m) = assign.inline_overrides() {
                    if let Some(pv) = m.get("k") {
                        k_val = prop_to_m3(pv).or(k_val);
                    }
                    if let Some(nyx_physics::PropValue::Scalar(v)) = m.get("Cp").or_else(|| m.get("cp")) {
                        cp_val = Some(*v);
                    }
                    if let Some(pv) = m.get("alpha") {
                        alpha_val = prop_to_m3(pv).or(alpha_val);
                    }
                    if let Some(nyx_physics::PropValue::Scalar(v)) = m.get("rho") {
                        rho_val = Some(*v);
                    }
                }
                for id in ids {
                    let entry = thermal_cache.entry(id).or_default();
                    if let Some(k) = k_val {
                        if overwrite || entry.k.is_none() {
                            entry.k = Some(k);
                        }
                    }
                    if let Some(cp) = cp_val {
                        if overwrite || entry.cp.is_none() {
                            entry.cp = Some(cp);
                        }
                    }
                    if let Some(alpha) = alpha_val {
                        if overwrite || entry.alpha.is_none() {
                            entry.alpha = Some(alpha);
                        }
                    }
                    if let Some(rho) = rho_val {
                        if overwrite || entry.rho.is_none() {
                            entry.rho = Some(rho);
                        }
                    }
                }
            }
        };

        collect_from_spec(spec, true);
        if let Some(ds) = dfs_spec_opt {
            collect_from_spec(ds, false);
        }

        let has_top_k =
            ["k", "k_w_per_mk", "thermal_conductivity"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));
        let has_top_rho = ["rho", "density"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));
        let has_top_cp = ["Cp", "cp", "specific_heat", "c_p"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));
        let has_top_alpha = ["alpha", "thermal_expansion"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));
        let has_top_e = ["e_pa", "E", "youngs_modulus_pa"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));
        let has_top_nu = ["nu", "sigma", "poissons_ratio"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));
        let has_top_c6 = ["c6", "stiffness"].iter().any(|k| obj.get(*k).is_some_and(|v| !v.is_null()));

        let mut ctx = Ctx::new(model);
        ctx.library = lib;
        ctx.temperature = Some(t_eval);
        let props = self.registry.get(physics).map(|p| p.properties()).unwrap_or_default();
        let mats_opt = nyx_physics::decode::materials_by_label(spec, &ctx, &props).ok();

        for d in &model.labels().domains {
            let id_key = d.id.to_string();
            let user_has_key = |keys: &[&str]| -> bool {
                obj.get("domains").and_then(Value::as_object).is_some_and(|dm| {
                    [id_key.as_str(), d.name.as_str()].iter().any(|k| {
                        dm.get(*k).and_then(Value::as_object).is_some_and(|m| keys.iter().any(|pk| m.contains_key(*pk)))
                    })
                })
            };

            let tc = thermal_cache.get(&d.id);
            let k_opt = (!has_top_k && !user_has_key(&["k", "k_w_per_mk", "thermal_conductivity"]))
                .then(|| tc.and_then(|t| t.k))
                .flatten();
            let cp_opt = (!has_top_cp && !user_has_key(&["Cp", "cp", "specific_heat", "c_p"]))
                .then(|| tc.and_then(|t| t.cp))
                .flatten();
            let alpha_opt = (!has_top_alpha && !user_has_key(&["alpha", "thermal_expansion"]))
                .then(|| tc.and_then(|t| t.alpha))
                .flatten();
            let rho_opt = if !has_top_rho && !user_has_key(&["rho", "density"]) {
                mats_opt
                    .as_ref()
                    .and_then(|m| m.get(d.id, "rho"))
                    .or_else(|| tc.and_then(|t| t.rho))
                    .filter(|x| x.is_finite() && *x > 0.0)
            } else {
                None
            };

            let mut c6_opt: Option<M6> = None;
            let mut e_opt: Option<f64> = None;
            let mut nu_opt: Option<f64> = None;
            if let Some(ref mats) = mats_opt {
                let an = mats.aniso.get(&d.id);
                if let Some(st) = an.and_then(|a| a.stiffness.as_ref()) {
                    if !has_top_c6
                        && !has_top_e
                        && !user_has_key(&["c6", "stiffness", "e_pa", "E", "youngs_modulus_pa"])
                    {
                        let c_sol = stiffness_global(st, an.map_or([0.0; 3], |a| a.euler_deg));
                        let mut c_tb = solver_to_textbook_m6(&c_sol);
                        let scale = if matches!(st, femcore::material::Stiffness::General(_)) {
                            1.0
                        } else {
                            an.map_or(1.0, |a| a.stiffness_scale_at(t_eval))
                        };
                        if (scale - 1.0).abs() > 0.0 {
                            for row in &mut c_tb {
                                for v in row {
                                    *v *= scale;
                                }
                            }
                        }
                        c6_opt = Some(c_tb);
                    }
                } else {
                    if !has_top_e
                        && !has_top_c6
                        && !user_has_key(&["e_pa", "E", "youngs_modulus_pa", "c6", "stiffness"])
                    {
                        e_opt = mats.get(d.id, "E").filter(|x| x.is_finite() && *x > 0.0);
                    }
                    if !has_top_nu
                        && !has_top_c6
                        && !user_has_key(&["nu", "sigma", "poissons_ratio", "c6", "stiffness"])
                    {
                        nu_opt = mats.get(d.id, "nu").filter(|x| x.is_finite() && *x > -1.0 && *x < 0.5);
                    }
                }
            }

            if k_opt.is_none()
                && cp_opt.is_none()
                && alpha_opt.is_none()
                && rho_opt.is_none()
                && c6_opt.is_none()
                && e_opt.is_none()
                && nu_opt.is_none()
            {
                continue;
            }
            let doms = obj.entry("domains").or_insert_with(|| json!({}));
            if let Some(dmap) = doms.as_object_mut() {
                let entry = dmap.entry(d.name.clone()).or_insert_with(|| json!({}));
                if let Some(mobj) = entry.as_object_mut() {
                    if let Some(k) = k_opt {
                        mobj.entry("k").or_insert_with(|| m3_to_json(&k));
                    }
                    if let Some(cp) = cp_opt {
                        mobj.entry("Cp").or_insert_with(|| json!(cp));
                    }
                    if let Some(alpha) = alpha_opt {
                        mobj.entry("alpha").or_insert_with(|| m3_to_json(&alpha));
                    }
                    if let Some(rho) = rho_opt {
                        mobj.entry("rho").or_insert_with(|| json!(rho));
                    }
                    if let Some(c6) = c6_opt {
                        mobj.entry("c6").or_insert_with(|| json!(c6));
                    }
                    if let Some(e) = e_opt {
                        mobj.entry("e_pa").or_insert_with(|| json!(e));
                    }
                    if let Some(nu) = nu_opt {
                        mobj.entry("nu").or_insert_with(|| json!(nu));
                    }
                }
            }
        }
    }
}

fn extract_sweep_row_quantity(row: &Value, quantity: &str) -> Result<f64, Error> {
    if let Some(numbers) = row.get("numbers").and_then(Value::as_object) {
        if let Some((phys, key)) = quantity.split_once('.') {
            if let Some(val) = numbers.get(phys).and_then(Value::as_object).and_then(|o| o.get(key)) {
                return val
                    .as_f64()
                    .ok_or_else(|| Error::invalid(format!("quantity '{quantity}' is not a finite scalar")));
            }
        }
        let mut found: Option<(&str, f64)> = None;
        for (phys, map_val) in numbers {
            if let Some(val) = map_val.as_object().and_then(|o| o.get(quantity)) {
                let f = val
                    .as_f64()
                    .ok_or_else(|| Error::invalid(format!("quantity '{quantity}' in '{phys}' is not a scalar")))?;
                if found.is_some() {
                    return Err(Error::invalid(format!(
                        "quantity '{quantity}' is ambiguous across physics; qualify as '<physics>.{quantity}'"
                    )));
                }
                found = Some((phys.as_str(), f));
            }
        }
        if let Some((_, f)) = found {
            return Ok(f);
        }
    }
    if let Some(val) = row.get("metrics").and_then(Value::as_object).and_then(|m| m.get(quantity)) {
        return val.as_f64().ok_or_else(|| Error::invalid(format!("metric '{quantity}' is not a finite scalar")));
    }
    Err(Error::invalid(format!("quantity '{quantity}' not found in sweep row")))
}

#[cfg(feature = "ems")]
struct FdtdTimeMonitorAnalysis;

#[cfg(feature = "ems")]
impl Analysis for FdtdTimeMonitorAnalysis {
    fn id(&self) -> &'static str {
        "fdtd_time_monitor"
    }

    fn name(&self) -> &'static str {
        "FDTD time-monitor waveform and DFT spectroscopy"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        result.physics == "ems" && result.study == "fdtd" && nyx_ems::FdtdMonitorData::of(result).is_some()
    }

    fn run(&self, mesh: &nyx_physics::Mesh, result: &SolveResult) -> Result<Value, Error> {
        self.run_with_params(mesh, result, &Value::Null)
    }

    fn run_with_params(&self, _mesh: &nyx_physics::Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        if let Some(obj) = params.as_object() {
            for k in obj.keys() {
                if !matches!(k.as_str(), "name" | "freqs_hz" | "normalize" | "start_time_s" | "end_time_s" | "window") {
                    return Err(Error::invalid(format!("unknown fdtd_time_monitor parameter '{k}'")));
                }
            }
        }
        let mdata = nyx_ems::FdtdMonitorData::of(result)
            .ok_or_else(|| Error::invalid("fdtd_time_monitor requires an ems fdtd result carrying FdtdMonitorData"))?;
        let available: Vec<&str> = mdata.time_monitors.iter().map(|m| m.name.as_str()).collect();
        let name =
            params.get("name").and_then(Value::as_str).map(str::trim).filter(|s| !s.is_empty()).ok_or_else(|| {
                Error::invalid(format!(
                    "fdtd_time_monitor requires parameter 'name' (available time monitors: {})",
                    if available.is_empty() { "none".to_string() } else { available.join(", ") }
                ))
            })?;
        let freqs_opt = match params.get("freqs_hz").filter(|v| !v.is_null()) {
            Some(v) => {
                let arr = v
                    .as_array()
                    .ok_or_else(|| Error::invalid("fdtd_time_monitor: 'freqs_hz' must be an array of Hz"))?;
                let mut freqs = Vec::with_capacity(arr.len());
                for item in arr {
                    let f = item
                        .as_f64()
                        .filter(|f| f.is_finite() && *f > 0.0)
                        .ok_or_else(|| Error::invalid("fdtd_time_monitor: every freq in 'freqs_hz' must be > 0"))?;
                    freqs.push(f);
                }
                Some(freqs)
            }
            None => None,
        };
        if let Some(freqs) = freqs_opt {
            let normalize = match params.get("normalize").filter(|v| !v.is_null()) {
                Some(v) => {
                    v.as_bool().ok_or_else(|| Error::invalid("fdtd_time_monitor: 'normalize' must be a boolean"))?
                }
                None => true,
            };
            let start_time_s = match params.get("start_time_s").filter(|v| !v.is_null()) {
                Some(v) => Some(
                    v.as_f64()
                        .filter(|t| t.is_finite())
                        .ok_or_else(|| Error::invalid("fdtd_time_monitor: 'start_time_s' must be finite"))?,
                ),
                None => None,
            };
            let end_time_s = match params.get("end_time_s").filter(|v| !v.is_null()) {
                Some(v) => Some(
                    v.as_f64()
                        .filter(|t| t.is_finite())
                        .ok_or_else(|| Error::invalid("fdtd_time_monitor: 'end_time_s' must be finite"))?,
                ),
                None => None,
            };
            let window = match params.get("window").filter(|v| !v.is_null()) {
                Some(v) => Some(v.as_str().ok_or_else(|| Error::invalid("fdtd_time_monitor: 'window' must be text"))?),
                None => None,
            };
            let dft = mdata
                .dft_time_monitor(name, &freqs, normalize, start_time_s, end_time_s, window)
                .map_err(Error::invalid)?;
            return serde_json::to_value(dft).map_err(|e| Error::invalid(format!("fdtd_time_monitor serialize: {e}")));
        }
        let tm =
            mdata.time_monitor(name).ok_or_else(|| Error::invalid(format!("FDTD time monitor '{name}' not found")))?;
        Ok(json!({
            "monitor": tm,
            "stacked_resonances": mdata.stacked_resonances,
        }))
    }
}

#[cfg(feature = "ems")]
struct FdtdFieldMonitorAnalysis;

#[cfg(feature = "ems")]
impl Analysis for FdtdFieldMonitorAnalysis {
    fn id(&self) -> &'static str {
        "fdtd_field_monitor"
    }

    fn name(&self) -> &'static str {
        "FDTD Yee-grid point field DFT monitors and stacked resonances"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        result.physics == "ems" && result.study == "fdtd" && nyx_ems::FdtdMonitorData::of(result).is_some()
    }

    fn run(&self, mesh: &nyx_physics::Mesh, result: &SolveResult) -> Result<Value, Error> {
        self.run_with_params(mesh, result, &Value::Null)
    }

    fn run_with_params(&self, _mesh: &nyx_physics::Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        if let Some(obj) = params.as_object() {
            for k in obj.keys() {
                if k != "name" {
                    return Err(Error::invalid(format!("unknown fdtd_field_monitor parameter '{k}'")));
                }
            }
        }
        let mdata = nyx_ems::FdtdMonitorData::of(result)
            .ok_or_else(|| Error::invalid("fdtd_field_monitor requires an ems fdtd result carrying FdtdMonitorData"))?;
        if let Some(name_val) = params.get("name").filter(|v| !v.is_null()) {
            let name = name_val
                .as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Error::invalid("fdtd_field_monitor: 'name' must be a non-empty string"))?;
            let fm = mdata
                .field_monitor(name)
                .ok_or_else(|| Error::invalid(format!("FDTD point field monitor '{name}' not found")))?;
            return serde_json::to_value(fm).map_err(|e| Error::invalid(format!("fdtd_field_monitor serialize: {e}")));
        }
        Ok(json!({
            "field_monitors": mdata.field_monitors,
            "stacked_resonances": mdata.stacked_resonances,
        }))
    }
}
