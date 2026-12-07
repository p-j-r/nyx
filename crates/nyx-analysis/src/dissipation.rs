// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Levin fluctuation-dissipation mechanical loss and Brownian thermal-noise analysis (`DissipationAnalysis`, `id: "dissipation"`).
//!
//! Integrates distributed elastic energy $U_{\text{el}} = \int w_{\text{el}}(\mathbf{x})\,dV$ and dissipated power
//! $W_{\text{diss}} = \int \omega \phi(\mathbf{x}) w_{\text{el}}(\mathbf{x})\,dV$ over 2D planar, 2D axisymmetric
//! ($2\pi r\,dr\,dz$), or 3D finite-element static solutions, and computes the single-sided displacement thermal-noise
//! spectral density via Levin (Phys. Rev. D 57, 659 (1998), Eq. 6):
//!
//! $$S_x(f) = \frac{8 k_B T W_{\text{diss}}}{\omega^2 F_0^2} = \frac{4 k_B T}{\omega F_0^2} \sum_d \phi_d U_{\text{el},d}$$
//!
//! Note: Under harmonic pressure of peak amplitude $F_0$, $w_{\text{el}} = \frac{1}{2}\boldsymbol{\sigma}:\boldsymbol{\varepsilon}$ is the
//! peak elastic energy density and $W_{\text{diss}} = \omega \phi U_{\text{el}}$ is the cycle-averaged dissipated power,
//! giving factor **8** in single-sided $S_x(f)$ (consistent with Levin's Gaussian half-space closed form
//! $S_x(f) = 2\sqrt{2}\, k_B T \phi (1 - \sigma^2) / (\pi^{3/2} f E w) = 2 k_B T \phi (1 - \sigma^2) / (\pi^{3/2} f E a)$ where $a = w / \sqrt{2}$).

use crate::Analysis;
use femcore::fem_mixed::{
    lagrange_nloc, lagrange_shape_into, quad_rule_mixed, quad_rules_mixed_table, IsoparametricCell, LagrangeSpace,
    MixedLagrangeDofMap,
};
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::MixedDiscretisation;
use nyx_physics::{CellField, Error, Field, Mesh, SolveResult};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// Boltzmann constant `k_B` (J/K, 2019 SI exact).
pub const K_B: f64 = 1.380_649e-23;

/// Per-domain elastic energy, loss participation, dissipated power, and noise contribution.
#[derive(Clone, Debug, PartialEq)]
pub struct DomainDissipation {
    pub label: i32,
    pub name: String,
    pub phi: f64,
    pub volume_m3: f64,
    pub elastic_energy_j: f64,
    pub energy_participation: f64,
    pub dissipated_power_w: f64,
    pub noise_contribution_m2_hz: f64,
}

impl DomainDissipation {
    pub fn to_json(&self) -> Value {
        json!({
            "label": self.label,
            "name": self.name,
            "phi": self.phi,
            "volume_m3": self.volume_m3,
            "elastic_energy_J": self.elastic_energy_j,
            "energy_participation": self.energy_participation,
            "dissipated_power_W": self.dissipated_power_w,
            "noise_contribution_m2_Hz": self.noise_contribution_m2_hz,
        })
    }
}

/// Output of [`dissipation_with_params`] / [`DissipationAnalysis`].
#[derive(Clone, Debug, PartialEq)]
pub struct DissipationReport {
    pub axisymmetric: bool,
    pub temperature_k: f64,
    pub freq_hz: f64,
    pub omega_rad_s: f64,
    pub force_n: f64,
    pub u_el_j: f64,
    pub w_diss_w: f64,
    pub phi_eff: f64,
    pub q_mech: f64,
    pub s_x_m2_hz: f64,
    pub s_x_two_sided_m2_hz: f64,
    pub x_rms_noise_m_rt_hz: f64,
    pub psd_convention: String,
    pub field_source: String,
    pub domains: Vec<DomainDissipation>,
}

impl DissipationReport {
    pub fn to_json(&self) -> Value {
        json!({
            "axisymmetric": self.axisymmetric,
            "temperature_K": self.temperature_k,
            "freq_Hz": self.freq_hz,
            "omega_rad_s": self.omega_rad_s,
            "force_N": self.force_n,
            "u_el_J": self.u_el_j,
            "w_diss_W": self.w_diss_w,
            "phi_eff": self.phi_eff,
            "q_mech": self.q_mech,
            "s_x_m2_Hz": self.s_x_m2_hz,
            "s_x_two_sided_m2_Hz": self.s_x_two_sided_m2_hz,
            "x_rms_noise_m_rt_Hz": self.x_rms_noise_m_rt_hz,
            "psd_convention": self.psd_convention,
            "field_source": self.field_source,
            "domains": self.domains.iter().map(DomainDissipation::to_json).collect::<Vec<_>>(),
        })
    }
}

#[derive(Clone, Copy, Debug)]
struct IsotropicMat {
    e_pa: f64,
    nu: f64,
}

#[derive(Clone, Debug, Default)]
struct DomainConfig {
    names_by_label: BTreeMap<i32, String>,
    phi_default: Option<f64>,
    phi_by_label: BTreeMap<i32, f64>,
    phi_by_name: BTreeMap<String, f64>,
    mat_default: Option<IsotropicMat>,
    mat_by_label: BTreeMap<i32, IsotropicMat>,
    mat_by_name: BTreeMap<String, IsotropicMat>,
    inactive_labels: BTreeSet<i32>,
}

impl DomainConfig {
    fn resolve_name(&self, label: i32) -> String {
        self.names_by_label.get(&label).cloned().unwrap_or_else(|| format!("domain_{label}"))
    }

    fn resolve_phi(&self, label: i32, name: &str) -> Result<f64, Error> {
        let phi = self
            .phi_by_label
            .get(&label)
            .copied()
            .or_else(|| self.phi_by_name.get(name).copied())
            .or(self.phi_default)
            .ok_or_else(|| {
                Error::invalid(format!(
                    "missing mechanical loss angle 'phi' for domain {label} ('{name}'); specify params.phi or params.domains['{label}'].phi"
                ))
            })?;
        if !phi.is_finite() || phi < 0.0 {
            return Err(Error::invalid(format!(
                "loss angle phi for domain {label} must be >= 0 and finite, got {phi}"
            )));
        }
        Ok(phi)
    }

    fn resolve_mat(&self, label: i32, name: &str) -> Option<IsotropicMat> {
        self.mat_by_label.get(&label).copied().or_else(|| self.mat_by_name.get(name).copied()).or(self.mat_default)
    }
}

fn parse_pos_num(map: &serde_json::Map<String, Value>, keys: &[&str], label: &str) -> Result<Option<f64>, Error> {
    for &k in keys {
        if let Some(v) = map.get(k).filter(|v| !v.is_null()) {
            let val = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid(format!("'{k}' ({label}) must be finite and > 0")))?;
            return Ok(Some(val));
        }
    }
    Ok(None)
}

fn parse_nonneg_num(map: &serde_json::Map<String, Value>, keys: &[&str], label: &str) -> Result<Option<f64>, Error> {
    for &k in keys {
        if let Some(v) = map.get(k).filter(|v| !v.is_null()) {
            let val = v
                .as_f64()
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| Error::invalid(format!("'{k}' ({label}) must be finite and >= 0")))?;
            return Ok(Some(val));
        }
    }
    Ok(None)
}

fn parse_nu(map: &serde_json::Map<String, Value>) -> Result<Option<f64>, Error> {
    for &k in &["nu", "poissons_ratio", "sigma"] {
        if let Some(v) = map.get(k).filter(|v| !v.is_null()) {
            let nu = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > -1.0 && *x < 0.5)
                .ok_or_else(|| Error::invalid(format!("Poisson's ratio '{k}' must lie in (-1, 0.5)")))?;
            return Ok(Some(nu));
        }
    }
    Ok(None)
}

fn parse_domain_config(params: &Value) -> Result<DomainConfig, Error> {
    let mut cfg = DomainConfig::default();
    let Some(obj) = params.as_object() else {
        if params.is_null() {
            return Ok(cfg);
        }
        return Err(Error::invalid("dissipation params must be a JSON object or null"));
    };

    if let Some(dn) = obj.get("domain_names").filter(|v| !v.is_null()) {
        let map = dn.as_object().ok_or_else(|| Error::invalid("domain_names must be an object"))?;
        for (k, v) in map {
            let lbl: i32 =
                k.parse().map_err(|_| Error::invalid(format!("domain_names key '{k}' must be an integer")))?;
            let name = v.as_str().ok_or_else(|| Error::invalid("domain_names values must be strings"))?;
            cfg.names_by_label.insert(lbl, name.to_string());
        }
    }

    if let Some(inact) = obj.get("inactive").filter(|v| !v.is_null()) {
        let arr = inact.as_array().ok_or_else(|| Error::invalid("inactive must be an array of integer labels"))?;
        for v in arr {
            let lbl =
                v.as_i64().ok_or_else(|| Error::invalid("inactive entries must be integer domain labels"))? as i32;
            cfg.inactive_labels.insert(lbl);
        }
    }

    cfg.phi_default = parse_nonneg_num(obj, &["phi", "loss_angle"], "loss angle")?;
    let def_e = parse_pos_num(obj, &["e_pa", "E", "youngs_modulus_pa"], "Young's modulus")?;
    let def_nu = parse_nu(obj)?;
    if let (Some(e_pa), Some(nu)) = (def_e, def_nu) {
        cfg.mat_default = Some(IsotropicMat { e_pa, nu });
    } else if def_e.is_some() != def_nu.is_some() {
        return Err(Error::invalid("top-level elastic constants require both E ('e_pa') and nu ('nu' / 'sigma')"));
    }

    if let Some(phi_map) = obj.get("loss_angles").filter(|v| !v.is_null()) {
        let map = phi_map.as_object().ok_or_else(|| Error::invalid("loss_angles must be a JSON object"))?;
        for (k, v) in map {
            let phi = v
                .as_f64()
                .filter(|x| x.is_finite() && *x >= 0.0)
                .ok_or_else(|| Error::invalid(format!("loss_angles['{k}'] must be finite and >= 0")))?;
            if let Ok(lbl) = k.parse::<i32>() {
                cfg.phi_by_label.insert(lbl, phi);
            } else {
                cfg.phi_by_name.insert(k.clone(), phi);
            }
        }
    }

    if let Some(doms) = obj.get("domains").filter(|v| !v.is_null()) {
        let map = doms.as_object().ok_or_else(|| Error::invalid("domains must be a JSON object"))?;
        for (k, v) in map {
            let dm = v.as_object().ok_or_else(|| Error::invalid(format!("domains['{k}'] must be a JSON object")))?;
            let lbl_opt = k.parse::<i32>().ok();
            if let Some(name) = dm.get("name").and_then(Value::as_str) {
                if let Some(lbl) = lbl_opt {
                    cfg.names_by_label.insert(lbl, name.to_string());
                }
            }
            if let Some(phi) = parse_nonneg_num(dm, &["phi", "loss_angle"], "domain loss angle")? {
                if let Some(lbl) = lbl_opt {
                    cfg.phi_by_label.insert(lbl, phi);
                } else {
                    cfg.phi_by_name.insert(k.clone(), phi);
                }
            }
            let e_opt = parse_pos_num(dm, &["e_pa", "E", "youngs_modulus_pa"], "domain Young's modulus")?.or(def_e);
            let nu_opt = parse_nu(dm)?.or(def_nu);
            if let (Some(e_pa), Some(nu)) = (e_opt, nu_opt) {
                let mat = IsotropicMat { e_pa, nu };
                if let Some(lbl) = lbl_opt {
                    cfg.mat_by_label.insert(lbl, mat);
                } else {
                    cfg.mat_by_name.insert(k.clone(), mat);
                }
            }
        }
    }

    Ok(cfg)
}

fn find_cell_field<'a>(sol: &'a nyx_physics::Solution, names: &[&str]) -> Option<&'a CellField> {
    names.iter().find_map(|name| sol.cell_fields.iter().find(|cf| cf.name == *name))
}

fn find_nodal_field<'a>(sol: &'a nyx_physics::Solution, names: &[&str]) -> Option<&'a Field> {
    names.iter().find_map(|name| sol.field(name))
}

#[inline]
fn has_mech_fields(sol: &nyx_physics::Solution) -> bool {
    find_cell_field(sol, &["elastic_energy_density", "w_el", "ux", "ur", "sxx", "srr"]).is_some()
        || find_nodal_field(sol, &["elastic_energy_density", "w_el", "u", "ux", "ur", "sxx", "srr", "S"]).is_some()
}

/// True when `result` is an `sms` static or axisymmetric static solid mechanics solve.
pub fn dissipation_applies(result: &SolveResult) -> bool {
    if result.physics != "sms" || result.solutions.is_empty() {
        return false;
    }
    let study_ok = matches!(result.study.as_str(), "static" | "axisymmetric_static" | "solid_static")
        || (result.study.is_empty()
            && result.solutions.first().is_some_and(|s| s.value.is_none() && s.eigenvalue.is_none()));
    study_ok && result.solutions.first().is_some_and(has_mech_fields)
}

enum FieldSource<'a> {
    Cell { cf: &'a CellField, stride: usize },
    Nodal { values: &'a [f64], n_comps: usize, comp: usize },
}

impl<'a> FieldSource<'a> {
    fn eval(&self, ci: usize, dof_map: Option<&MixedLagrangeDofMap>, sh: &[f64], cloc: usize) -> f64 {
        let mut val = 0.0;
        match self {
            Self::Cell { cf, stride } => {
                let base = ci * stride;
                let end = (base + cloc).min(cf.re.len());
                for (a, &v) in cf.re[base..end].iter().enumerate() {
                    val += sh[a] * v;
                }
            }
            Self::Nodal { values, n_comps, comp } => {
                let cdofs = dof_map.expect("nodal dof map").cell_dofs(ci);
                for (a, &gd) in cdofs.iter().take(cloc).enumerate() {
                    let v = values.get(gd * n_comps + comp).copied().unwrap_or(0.0);
                    val += sh[a] * v;
                }
            }
        }
        val
    }

    fn eval_grad(
        &self,
        ci: usize,
        dof_map: Option<&MixedLagrangeDofMap>,
        dsh_phys: &[[f64; 3]],
        cloc: usize,
    ) -> [f64; 3] {
        let mut g = [0.0; 3];
        match self {
            Self::Cell { cf, stride } => {
                let base = ci * stride;
                let end = (base + cloc).min(cf.re.len());
                for (a, &v) in cf.re[base..end].iter().enumerate() {
                    g[0] += v * dsh_phys[a][0];
                    g[1] += v * dsh_phys[a][1];
                    g[2] += v * dsh_phys[a][2];
                }
            }
            Self::Nodal { values, n_comps, comp } => {
                let cdofs = dof_map.expect("nodal dof map").cell_dofs(ci);
                for (a, &gd) in cdofs.iter().take(cloc).enumerate() {
                    let v = values.get(gd * n_comps + comp).copied().unwrap_or(0.0);
                    g[0] += v * dsh_phys[a][0];
                    g[1] += v * dsh_phys[a][1];
                    g[2] += v * dsh_phys[a][2];
                }
            }
        }
        g
    }
}

#[inline]
fn space_from_order(order: usize, stride_hint: Option<usize>, disc: &MixedDiscretisation) -> LagrangeSpace {
    if order <= 1 {
        LagrangeSpace::Order1
    } else if stride_hint.is_some_and(|s| s == disc.max_lagrange_nloc(LagrangeSpace::Order2Tensor)) {
        LagrangeSpace::Order2Tensor
    } else {
        LagrangeSpace::Order2Serendipity
    }
}

fn resolve_scalar_source<'a>(
    sol: &'a nyx_physics::Solution,
    names: &[&str],
    disc: &MixedDiscretisation,
    fallback_order: u8,
) -> Option<(FieldSource<'a>, LagrangeSpace)> {
    let nc = disc.n_cells();
    if let Some(cf) = find_cell_field(sol, names) {
        let stride = cf.re.len().checked_div(nc).unwrap_or(cf.nloc).max(1);
        let ord = cf.sample_order.unwrap_or(fallback_order) as usize;
        let sp = space_from_order(ord, Some(stride), disc);
        return Some((FieldSource::Cell { cf, stride }, sp));
    }
    if let Some(f) = find_nodal_field(sol, names) {
        if f.components.len() <= 1 && !f.values.is_empty() {
            let ord = f.sample_order.unwrap_or(fallback_order) as usize;
            let sp = space_from_order(ord, None, disc);
            return Some((FieldSource::Nodal { values: &f.values, n_comps: 1, comp: 0 }, sp));
        }
    }
    None
}

fn resolve_disp_sources<'a>(
    sol: &'a nyx_physics::Solution,
    disc: &MixedDiscretisation,
    is_axisym: bool,
    fallback_order: u8,
) -> Option<(Vec<FieldSource<'a>>, LagrangeSpace)> {
    let dim = disc.dim;
    let cell_names: &[&[&str]] = if is_axisym {
        &[&["ur", "ux"], &["uz", "uy"]]
    } else if dim == 2 {
        &[&["ux"], &["uz", "uy"]]
    } else {
        &[&["ux"], &["uy"], &["uz"]]
    };
    let mut cell_found = Vec::with_capacity(cell_names.len());
    let mut space = space_from_order(fallback_order as usize, None, disc);
    for cand in cell_names {
        if let Some((src, sp)) = resolve_scalar_source(sol, cand, disc, fallback_order) {
            space = sp;
            cell_found.push(src);
        }
    }
    if cell_found.len() == cell_names.len() {
        return Some((cell_found, space));
    }

    if let Some(u_field) = find_nodal_field(sol, &["u"]) {
        let n_comps = u_field.components.len().max(1);
        if n_comps >= dim && !u_field.values.is_empty() {
            let ord = u_field.sample_order.unwrap_or(fallback_order) as usize;
            let sp = space_from_order(ord, None, disc);
            let srcs = (0..dim).map(|c| FieldSource::Nodal { values: &u_field.values, n_comps, comp: c }).collect();
            return Some((srcs, sp));
        }
    }
    None
}

fn resolve_stress_sources<'a>(
    sol: &'a nyx_physics::Solution,
    disc: &MixedDiscretisation,
    is_axisym: bool,
    fallback_order: u8,
) -> Option<([Option<FieldSource<'a>>; 6], LagrangeSpace)> {
    let names: [&[&str]; 6] = if is_axisym {
        [&["srr", "sxx"], &["stt", "syy"], &["szz"], &["sxy"], &["syz"], &["srz", "sxz"]]
    } else {
        [&["sxx"], &["syy"], &["szz"], &["sxy"], &["syz"], &["sxz"]]
    };
    let mut any = false;
    let mut space = space_from_order(fallback_order as usize, None, disc);
    let mut out: [Option<FieldSource<'a>>; 6] = [None, None, None, None, None, None];
    for (k, cand) in names.iter().enumerate() {
        if let Some((src, sp)) = resolve_scalar_source(sol, cand, disc, fallback_order) {
            any = true;
            space = sp;
            out[k] = Some(src);
        }
    }
    any.then_some((out, space))
}

fn resolve_strain_sources<'a>(
    sol: &'a nyx_physics::Solution,
    disc: &MixedDiscretisation,
    is_axisym: bool,
    fallback_order: u8,
) -> Option<([Option<FieldSource<'a>>; 6], LagrangeSpace)> {
    let names: [&[&str]; 6] = if is_axisym {
        [&["err", "exx"], &["ett", "eyy"], &["ezz"], &["exy", "gxy"], &["eyz", "gyz"], &["erz", "exz", "gxz"]]
    } else {
        [&["exx"], &["eyy"], &["ezz"], &["exy", "gxy"], &["eyz", "gyz"], &["exz", "gxz"]]
    };
    let mut cell_out: [Option<FieldSource<'a>>; 6] = [None, None, None, None, None, None];
    let mut any_cell = false;
    let mut space = space_from_order(fallback_order as usize, None, disc);
    for (k, cand) in names.iter().enumerate() {
        if let Some((src, sp)) = resolve_scalar_source(sol, cand, disc, fallback_order) {
            any_cell = true;
            space = sp;
            cell_out[k] = Some(src);
        }
    }
    if any_cell {
        return Some((cell_out, space));
    }
    if let Some(s_field) = find_nodal_field(sol, &["S", "strain"]) {
        if s_field.components.len() == 6 && !s_field.values.is_empty() {
            let ord = s_field.sample_order.unwrap_or(fallback_order) as usize;
            let sp = space_from_order(ord, None, disc);
            let out =
                [0, 1, 2, 3, 4, 5].map(|c| Some(FieldSource::Nodal { values: &s_field.values, n_comps: 6, comp: c }));
            return Some((out, sp));
        }
    }
    None
}

/// Isotropic elastic energy density `1/2 lambda tr(eps)^2 + mu sum(eps_ij^2)` given tensor strain `[xx, yy, zz, gxy, gyz, gxz]` (engineering shear).
#[inline]
fn iso_energy_from_strain(eps: &[f64; 6], mat: IsotropicMat) -> f64 {
    let (e, nu) = (mat.e_pa, mat.nu);
    let mu = e / (2.0 * (1.0 + nu));
    let lambda = (e * nu) / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let tr = eps[0] + eps[1] + eps[2];
    let diag_sq = eps[0] * eps[0] + eps[1] * eps[1] + eps[2] * eps[2];
    let shear_sq = 0.5 * (eps[3] * eps[3] + eps[4] * eps[4] + eps[5] * eps[5]);
    0.5 * lambda * tr * tr + mu * (diag_sq + shear_sq)
}

/// Isotropic elastic energy density from stress `[sxx, syy, szz, sxy, syz, sxz]`.
#[inline]
fn iso_energy_from_stress(sig: &[f64; 6], mat: IsotropicMat) -> f64 {
    let (e, nu) = (mat.e_pa, mat.nu);
    let tr = sig[0] + sig[1] + sig[2];
    let sum_sq = sig[0] * sig[0]
        + sig[1] * sig[1]
        + sig[2] * sig[2]
        + 2.0 * (sig[3] * sig[3] + sig[4] * sig[4] + sig[5] * sig[5]);
    ((1.0 + nu) * sum_sq - nu * tr * tr) / (2.0 * e)
}

/// Integrates Levin thermal noise using default load (`F0 = 1 N`) and parameters supplied in `params`.
pub fn dissipation(mesh: &Mesh, result: &SolveResult) -> Result<DissipationReport, Error> {
    dissipation_with_params(mesh, result, &Value::Null)
}

/// Integrates $W_{\text{diss}} = \int \omega \phi(\mathbf{x}) w_{\text{el}}(\mathbf{x})\,dV$ and computes
/// Levin's single-sided Brownian displacement PSD $S_x(f) = 8 k_B T W_{\text{diss}} / (\omega^2 F_0^2)$.
pub fn dissipation_with_params(mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<DissipationReport, Error> {
    if !dissipation_applies(result) {
        return Err(Error::invalid(
            "dissipation requires a nyx-sms static or axisymmetric_static SolveResult with elastic fields",
        ));
    }

    let obj = params.as_object();
    let cfg = parse_domain_config(params)?;

    let temperature_k = obj
        .and_then(|m| parse_pos_num(m, &["temperature_k", "temperature_K", "T"], "temperature").transpose())
        .transpose()?
        .unwrap_or(293.15);
    let freq_hz = obj
        .and_then(|m| parse_pos_num(m, &["freq_hz", "freq_Hz", "f_hz"], "frequency").transpose())
        .transpose()?
        .unwrap_or(1.0);
    let force_n = obj
        .and_then(|m| parse_pos_num(m, &["force_n", "force_N", "f0_n"], "force").transpose())
        .transpose()?
        .unwrap_or(1.0);
    let thickness_m = obj
        .and_then(|m| parse_pos_num(m, &["thickness_m", "thickness"], "2D planar thickness").transpose())
        .transpose()?
        .unwrap_or(1.0);
    let plane_stress = obj
        .and_then(|m| m.get("plane").and_then(Value::as_str))
        .is_some_and(|s| s.eq_ignore_ascii_case("plane_stress") || s.eq_ignore_ascii_case("stress"));

    let sol_idx = match obj.and_then(|m| m.get("solution")).filter(|v| !v.is_null()) {
        None => 0usize,
        Some(v) => v.as_u64().ok_or_else(|| Error::invalid("solution must be a non-negative integer"))? as usize,
    };
    let sol = result
        .solutions
        .get(sol_idx)
        .ok_or_else(|| Error::invalid(format!("solution index {sol_idx} out of range")))?;

    let disc = crate::resolve_result_mixed(mesh, result)?;
    if disc.n_cells() == 0 {
        return Err(Error::invalid("mesh has no elements"));
    }

    let is_axisym = obj.and_then(|m| m.get("axisymmetric").and_then(Value::as_bool)).unwrap_or_else(|| {
        disc.dim == 2
            && (result.study.contains("axisym")
                || find_cell_field(sol, &["ur", "srr"]).is_some()
                || find_nodal_field(sol, &["ur", "srr"]).is_some())
    });
    if is_axisym && disc.dim != 2 {
        return Err(Error::invalid("axisymmetric dissipation requires a 2D mesh in (r, z)"));
    }

    let nc = disc.n_cells();
    let fallback_order = result.order.max(1);

    enum EvalMode<'a> {
        EnergyDensity(FieldSource<'a>),
        StressStrain(Box<[Option<FieldSource<'a>>; 6]>, Box<[Option<FieldSource<'a>>; 6]>),
        Disp(Vec<FieldSource<'a>>),
        StressOnly([Option<FieldSource<'a>>; 6]),
        StrainOnly([Option<FieldSource<'a>>; 6]),
    }

    let mut need_mats = false;
    let (eval_mode, field_space, field_source_label): (EvalMode<'_>, LagrangeSpace, &'static str) =
        if let Some((w_src, sp)) =
            resolve_scalar_source(sol, &["elastic_energy_density", "w_el"], &disc, fallback_order)
        {
            (EvalMode::EnergyDensity(w_src), sp, "elastic_energy_density")
        } else if let (Some((sig, sp_s)), Some((eps, _))) = (
            resolve_stress_sources(sol, &disc, is_axisym, fallback_order),
            resolve_strain_sources(sol, &disc, is_axisym, fallback_order),
        ) {
            (EvalMode::StressStrain(Box::new(sig), Box::new(eps)), sp_s, "stress_strain")
        } else if let Some((u_srcs, sp_u)) = resolve_disp_sources(sol, &disc, is_axisym, fallback_order) {
            need_mats = true;
            (EvalMode::Disp(u_srcs), sp_u, "displacement_elastic")
        } else if let Some((sig, sp_s)) = resolve_stress_sources(sol, &disc, is_axisym, fallback_order) {
            need_mats = true;
            (EvalMode::StressOnly(sig), sp_s, "stress_isotropic")
        } else if let Some((eps, sp_e)) = resolve_strain_sources(sol, &disc, is_axisym, fallback_order) {
            need_mats = true;
            (EvalMode::StrainOnly(eps), sp_e, "strain_isotropic")
        } else {
            return Err(Error::invalid(
                "dissipation requires elastic_energy_density, stress/strain, or displacement fields",
            ));
        };

    // Build DOF map only if needed by nodal Field fallback
    let needs_dof_map = match &eval_mode {
        EvalMode::EnergyDensity(s) => matches!(s, FieldSource::Nodal { .. }),
        EvalMode::StressStrain(sig, eps) => {
            sig.iter().chain(eps.iter()).flatten().any(|s| matches!(s, FieldSource::Nodal { .. }))
        }
        EvalMode::Disp(u) => u.iter().any(|s| matches!(s, FieldSource::Nodal { .. })),
        EvalMode::StressOnly(s) | EvalMode::StrainOnly(s) => {
            s.iter().flatten().any(|x| matches!(x, FieldSource::Nodal { .. }))
        }
    };
    let dof_map_owned = needs_dof_map.then(|| MixedLagrangeDofMap::new(&disc, field_space));
    let dof_map = dof_map_owned.as_ref();

    let q_deg = if field_space.order() >= 2 { 6 } else { 4 };
    let rules_3d = (disc.dim == 3).then(|| quad_rules_mixed_table(q_deg));
    let tri_rule = (disc.dim == 2).then(|| quad_rule_mixed(CellType::Tri, q_deg));
    let quad_rule = (disc.dim == 2).then(|| quad_rule_mixed(CellType::Quad, q_deg));

    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut fsh = Vec::new();
    let mut fdn = Vec::new();
    let mut dsh_phys = Vec::new();

    let mut vol_by_label: BTreeMap<i32, f64> = BTreeMap::new();
    let mut u_by_label: BTreeMap<i32, f64> = BTreeMap::new();

    // Cache domain resolution per label
    let mut phi_by_lbl: BTreeMap<i32, f64> = BTreeMap::new();
    let mut mat_by_lbl: BTreeMap<i32, Option<IsotropicMat>> = BTreeMap::new();
    for &lbl in &disc.cell_labels {
        if cfg.inactive_labels.contains(&lbl) || phi_by_lbl.contains_key(&lbl) {
            continue;
        }
        let dname = cfg.resolve_name(lbl);
        let phi = cfg.resolve_phi(lbl, &dname)?;
        let mat = cfg.resolve_mat(lbl, &dname);
        if need_mats && mat.is_none() {
            return Err(Error::invalid(format!(
                "dissipation field source '{field_source_label}' requires Young's modulus 'e_pa' and Poisson's ratio 'nu' for domain {lbl} ('{dname}')"
            )));
        }
        phi_by_lbl.insert(lbl, phi);
        mat_by_lbl.insert(lbl, mat);
    }

    for ci in 0..nc {
        let lbl = disc.cell_labels[ci];
        if cfg.inactive_labels.contains(&lbl) {
            continue;
        }
        let ct = disc.cell_type(ci);
        let cloc = lagrange_nloc(ct, field_space);
        let iso = IsoparametricCell::from_mesh(&disc, ci);
        let mat_opt = mat_by_lbl[&lbl];

        let qpts_wts: (&[[f64; 3]], &[f64]) = if disc.dim == 3 {
            let r = &rules_3d.as_ref().unwrap()[ct.code() as usize];
            (&r.pts, &r.w)
        } else {
            let r = match ct {
                CellType::Tri => tri_rule.as_ref().unwrap(),
                _ => quad_rule.as_ref().unwrap(),
            };
            (&r.pts, &r.w)
        };

        let mut cell_vol = 0.0_f64;
        let mut cell_uel = 0.0_f64;

        for (xi, &wq) in qpts_wts.0.iter().zip(qpts_wts.1) {
            let jac = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, field_space, xi, &mut fsh, &mut fdn);
            let measure = if is_axisym {
                2.0 * PI * jac.x[0].max(0.0)
            } else if disc.dim == 2 {
                thickness_m
            } else {
                1.0
            };
            let dvol = wq * jac.det.abs() * measure;
            cell_vol += dvol;

            let w_el = match &eval_mode {
                EvalMode::EnergyDensity(src) => src.eval(ci, dof_map, &fsh, cloc).max(0.0),
                EvalMode::StressStrain(sig_srcs, eps_srcs) => {
                    let mut acc = 0.0;
                    for k in 0..6 {
                        if let (Some(ss), Some(es)) = (&sig_srcs[k], &eps_srcs[k]) {
                            acc += ss.eval(ci, dof_map, &fsh, cloc) * es.eval(ci, dof_map, &fsh, cloc);
                        }
                    }
                    (0.5 * acc).max(0.0)
                }
                EvalMode::Disp(u_srcs) => {
                    dsh_phys.resize(cloc, [0.0; 3]);
                    for a in 0..cloc {
                        dsh_phys[a] = jac.map_grad(fdn[a]);
                    }
                    let mat = mat_opt.unwrap();
                    if disc.dim == 3 {
                        let gx = u_srcs[0].eval_grad(ci, dof_map, &dsh_phys, cloc);
                        let gy = u_srcs[1].eval_grad(ci, dof_map, &dsh_phys, cloc);
                        let gz = u_srcs[2].eval_grad(ci, dof_map, &dsh_phys, cloc);
                        let eps = [gx[0], gy[1], gz[2], gx[1] + gy[0], gy[2] + gz[1], gx[2] + gz[0]];
                        iso_energy_from_strain(&eps, mat)
                    } else if is_axisym {
                        let ur = u_srcs[0].eval(ci, dof_map, &fsh, cloc);
                        let gr = u_srcs[0].eval_grad(ci, dof_map, &dsh_phys, cloc);
                        let gz = u_srcs[1].eval_grad(ci, dof_map, &dsh_phys, cloc);
                        // At r -> 0 regularity implies e_theta = lim(u_r / r) = d(u_r)/dr
                        let r = jac.x[0];
                        let e_theta = if r.abs() <= 1.0e-15 { gr[0] } else { ur / r };
                        let eps = [gr[0], e_theta, gz[1], 0.0, 0.0, gr[1] + gz[0]];
                        iso_energy_from_strain(&eps, mat)
                    } else {
                        let gx = u_srcs[0].eval_grad(ci, dof_map, &dsh_phys, cloc);
                        let gz = u_srcs[1].eval_grad(ci, dof_map, &dsh_phys, cloc);
                        if plane_stress {
                            let e_xx = gx[0];
                            let e_zz = gz[1];
                            let g_xz = gx[1] + gz[0];
                            let (e, nu) = (mat.e_pa, mat.nu);
                            let c = e / (1.0 - nu * nu);
                            0.5 * c
                                * (e_xx * e_xx + e_zz * e_zz + 2.0 * nu * e_xx * e_zz + 0.5 * (1.0 - nu) * g_xz * g_xz)
                        } else {
                            let eps = [gx[0], 0.0, gz[1], 0.0, 0.0, gx[1] + gz[0]];
                            iso_energy_from_strain(&eps, mat)
                        }
                    }
                }
                EvalMode::StressOnly(sig_srcs) => {
                    let mut sig = [0.0; 6];
                    for k in 0..6 {
                        if let Some(ss) = &sig_srcs[k] {
                            sig[k] = ss.eval(ci, dof_map, &fsh, cloc);
                        }
                    }
                    iso_energy_from_stress(&sig, mat_opt.unwrap()).max(0.0)
                }
                EvalMode::StrainOnly(eps_srcs) => {
                    let mut eps = [0.0; 6];
                    for k in 0..6 {
                        if let Some(es) = &eps_srcs[k] {
                            eps[k] = es.eval(ci, dof_map, &fsh, cloc);
                        }
                    }
                    iso_energy_from_strain(&eps, mat_opt.unwrap()).max(0.0)
                }
            };
            cell_uel += dvol * w_el;
        }
        *vol_by_label.entry(lbl).or_insert(0.0) += cell_vol;
        *u_by_label.entry(lbl).or_insert(0.0) += cell_uel;
    }

    let omega_rad_s = 2.0 * PI * freq_hz;
    let u_el_j: f64 = u_by_label.values().sum();
    let psd_prefactor = (8.0 * K_B * temperature_k) / (omega_rad_s * omega_rad_s * force_n * force_n);

    let mut w_diss_w = 0.0_f64;
    let mut domains = Vec::with_capacity(u_by_label.len());
    for (&lbl, &u_dom) in &u_by_label {
        let name = cfg.resolve_name(lbl);
        let phi = phi_by_lbl[&lbl];
        let volume_m3 = vol_by_label.get(&lbl).copied().unwrap_or(0.0);
        let energy_participation = if u_el_j > 0.0 { u_dom / u_el_j } else { 0.0 };
        let dissipated_power_w = omega_rad_s * phi * u_dom;
        let noise_contribution_m2_hz = psd_prefactor * dissipated_power_w;
        w_diss_w += dissipated_power_w;
        domains.push(DomainDissipation {
            label: lbl,
            name,
            phi,
            volume_m3,
            elastic_energy_j: u_dom,
            energy_participation,
            dissipated_power_w,
            noise_contribution_m2_hz,
        });
    }

    let phi_eff = if u_el_j > 0.0 { w_diss_w / (omega_rad_s * u_el_j) } else { 0.0 };
    let q_mech = if phi_eff > 0.0 { 1.0 / phi_eff } else { f64::INFINITY };
    let s_x_m2_hz = psd_prefactor * w_diss_w;
    let s_x_two_sided_m2_hz = 0.5 * s_x_m2_hz;

    Ok(DissipationReport {
        axisymmetric: is_axisym,
        temperature_k,
        freq_hz,
        omega_rad_s,
        force_n,
        u_el_j,
        w_diss_w,
        phi_eff,
        q_mech,
        s_x_m2_hz,
        s_x_two_sided_m2_hz,
        x_rms_noise_m_rt_hz: s_x_m2_hz.sqrt(),
        psd_convention: "single_sided_levin_8kT".into(),
        field_source: field_source_label.into(),
        domains,
    })
}

/// Levin mechanical dissipation & thermal-noise analysis behind the [`Analysis`] trait (`id: "dissipation"`).
pub struct DissipationAnalysis;

impl Analysis for DissipationAnalysis {
    fn id(&self) -> &'static str {
        "dissipation"
    }

    fn name(&self) -> &'static str {
        "Levin mechanical dissipation and Brownian thermal noise"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        dissipation_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        Ok(dissipation(mesh, result)?.to_json())
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        Ok(dissipation_with_params(mesh, result, params)?.to_json())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::farfield::gauss_legendre;
    use femcore::mesh::cells::CellMesh;
    use nyx_physics::Solution;

    fn bessel_j0_j1(x: f64) -> (f64, f64) {
        if x < 1.0e-8 {
            return (1.0 - 0.25 * x * x, 0.5 * x * (1.0 - x * x / 8.0));
        }
        // Standard Cephes-style rational/asymptotic approximation or series/Hankel
        if x < 8.0 {
            let mut j0 = 1.0_f64;
            let mut t0 = 1.0_f64;
            let mut j1 = 0.5 * x;
            let mut t1 = 0.5 * x;
            let x2 = -0.25 * x * x;
            for n in 1..40 {
                let nf = n as f64;
                t0 *= x2 / (nf * nf);
                j0 += t0;
                t1 *= x2 / (nf * (nf + 1.0));
                j1 += t1;
                if t0.abs() < 1.0e-16 && t1.abs() < 1.0e-16 {
                    break;
                }
            }
            (j0, j1)
        } else {
            // Hankel asymptotic expansion for |x| >= 8 (accurate to < 1e-13)
            let z = 8.0 / x;
            let z2 = z * z;
            let xx0 = x - 0.25 * PI;
            let p0 = 1.0 - 0.109_862_862_7e-2 * z2 + 0.273_451_040_7e-4 * z2 * z2 - 0.207_337_063_9e-5 * z2 * z2 * z2;
            let q0 = -0.156_249_999_5e-1 * z + 0.143_048_876_5e-3 * z * z2 - 0.691_114_765_1e-5 * z * z2 * z2;
            let j0 = (2.0 / (PI * x)).sqrt() * (p0 * xx0.cos() - q0 * xx0.sin());

            let xx1 = x - 0.75 * PI;
            let p1 = 1.0 + 0.183_105e-2 * z2 - 0.351_639_649_6e-4 * z2 * z2 + 0.245_752_017_4e-5 * z2 * z2 * z2;
            let q1 = 0.046_874_999_95 * z - 0.200_269_087_3e-3 * z * z2 + 0.844_919_909_6e-5 * z * z2 * z2;
            let j1 = (2.0 / (PI * x)).sqrt() * (p1 * xx1.cos() - q1 * xx1.sin());
            (j0, j1)
        }
    }

    #[test]
    fn levin_gaussian_half_space_axisymmetric_matches_closed_form_factor_8() {
        // Elastic half-space z >= 0 (fused silica E = 72 GPa, sigma = 0.17, phi = 4e-7, T = 295 K, f = 100 Hz)
        // under Gaussian beam p(r) = (2 F0 / (pi w^2)) exp(-2 r^2 / w^2) with w = 1 mm, a = w / sqrt(2).
        let e_pa = 72.0e9_f64;
        let sigma = 0.17_f64;
        let phi = 4.0e-7_f64;
        let temp_k = 295.0_f64;
        let freq_hz = 100.0_f64;
        let f0_n = 1.0_f64;
        let w_beam = 1.0e-3_f64;
        let a_beam = w_beam / 2.0_f64.sqrt();

        // Graded 2D axisymmetric P1 mesh over [0, 30*w] x [0, 30*w] with dense sampling near (0, 0)
        let n_r = 44usize;
        let n_z = 44usize;
        let r_max = 30.0 * w_beam;
        let make_coords = |n: usize| -> Vec<f64> {
            (0..=n)
                .map(|i| {
                    let s = (i as f64) / (n as f64);
                    // Polynomial + linear blend concentrates resolution inside r, z <= 3*w
                    r_max * (0.04 * s + 0.96 * s.powi(3))
                })
                .collect()
        };
        let rs = make_coords(n_r);
        let zs = make_coords(n_z);

        let mut cm = CellMesh::<2>::new();
        for &z in &zs {
            for &r in &rs {
                cm.points.push([r, z]);
            }
        }
        let vid = |i: usize, j: usize| (j * (n_r + 1) + i) as u32;
        for j in 0..n_z {
            for i in 0..n_r {
                cm.push_cell(CellType::Quad, &[vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)], 1);
            }
        }

        // Exact Boussinesq–Hankel displacement (u_r, u_z) at all vertices via Gauss–Legendre k-quadrature
        // Integrand decays as exp(-k^2 w^2 / 8) exp(-k z); cutoff k_max = 10 / w yields < 1e-6 truncation
        let (gl_t, gl_w) = gauss_legendre(96);
        let k_max = 12.0 / w_beam;
        let half_k = 0.5 * k_max;
        let pre = (1.0 + sigma) * f0_n / (2.0 * PI * e_pa);
        let nv = cm.points.len();
        let mut ur = vec![0.0_f64; nv];
        let mut uz = vec![0.0_f64; nv];

        for (idx, pt) in cm.points.iter().enumerate() {
            let (r, z) = (pt[0], pt[1]);
            let mut sum_r = 0.0_f64;
            let mut sum_z = 0.0_f64;
            for (&t, &wt) in gl_t.iter().zip(&gl_w) {
                let k = half_k * (t + 1.0);
                let dk = half_k * wt;
                let pk_exp = (-0.125 * k * k * w_beam * w_beam - k * z).exp();
                let (j0, j1) = bessel_j0_j1(k * r);
                sum_r += dk * pk_exp * (-(1.0 - 2.0 * sigma) + k * z) * j1;
                sum_z += dk * pk_exp * (2.0 * (1.0 - sigma) + k * z) * j0;
            }
            ur[idx] = pre * sum_r;
            uz[idx] = pre * sum_z;
        }

        let res = SolveResult {
            physics: "sms".into(),
            study: "axisymmetric_static".into(),
            order: 1,
            dim: 2,
            solutions: vec![Solution {
                label: "static".into(),
                fields: vec![Field::vector("u", "m", &["x", "z"], &[ur, uz])],
                ..Default::default()
            }],
            ..Default::default()
        };
        let mesh = Mesh::D2(cm);
        assert!(DissipationAnalysis.applies_to(&res));

        let rep = dissipation_with_params(
            &mesh,
            &res,
            &json!({
                "temperature_k": temp_k,
                "freq_hz": freq_hz,
                "force_n": f0_n,
                "phi": phi,
                "e_pa": e_pa,
                "nu": sigma
            }),
        )
        .unwrap();

        // Levin closed-form half-space (with Gaussian a = w / sqrt(2) and factor 8 in single-sided PSD)
        let u_exact = (1.0 - sigma * sigma) * f0_n * f0_n / (2.0 * PI.sqrt() * e_pa * w_beam);
        let u_exact_a = (1.0 - sigma * sigma) * f0_n * f0_n / (2.0 * (2.0 * PI).sqrt() * e_pa * a_beam);
        assert!((u_exact - u_exact_a).abs() / u_exact < 1.0e-12);

        let sx_exact = 2.0 * K_B * temp_k * phi * (1.0 - sigma * sigma) / (PI.powf(1.5) * freq_hz * e_pa * w_beam);
        let rel_u = (rep.u_el_j - u_exact).abs() / u_exact;
        let rel_sx = (rep.s_x_m2_hz - sx_exact).abs() / sx_exact;
        assert!(
            rel_u < 0.03,
            "axisymmetric U_el={} vs Levin half-space exact={} (rel={rel_u:.4})",
            rep.u_el_j,
            u_exact
        );
        assert!(rel_sx < 0.03, "Levin S_x={} vs closed form={} (rel={rel_sx:.4})", rep.s_x_m2_hz, sx_exact);
        assert!((rep.s_x_two_sided_m2_hz - 0.5 * rep.s_x_m2_hz).abs() < 1.0e-35);
    }

    #[test]
    fn bar_two_domains_and_all_field_sources_agree_to_machine_precision() {
        // 3D hex bar L = 2m (domain 1 on x in [0,1] phi_1 = 1e-4, domain 2 on x in [1,2] phi_2 = 3e-4),
        // area A = 1 m^2, uniform uniaxial stress sigma_xx = P = 100 Pa -> eps_xx = P/E, eps_yy = eps_zz = -nu P/E.
        let mut cm = CellMesh::<3>::new();
        let coords_x = [0.0, 1.0, 2.0];
        for &z in &[0.0, 1.0] {
            for &y in &[0.0, 1.0] {
                for &x in &coords_x {
                    cm.points.push([x, y, z]);
                }
            }
        }
        let v = |ix: usize, iy: usize, iz: usize| (iz * 6 + iy * 3 + ix) as u32;
        cm.push_cell(
            CellType::Hex,
            &[v(0, 0, 0), v(1, 0, 0), v(1, 1, 0), v(0, 1, 0), v(0, 0, 1), v(1, 0, 1), v(1, 1, 1), v(0, 1, 1)],
            1,
        );
        cm.push_cell(
            CellType::Hex,
            &[v(1, 0, 0), v(2, 0, 0), v(2, 1, 0), v(1, 1, 0), v(1, 0, 1), v(2, 0, 1), v(2, 1, 1), v(1, 1, 1)],
            2,
        );

        let e_pa = 1.0e11_f64;
        let nu = 0.25_f64;
        let sig_xx = 100.0_f64;
        let force_n = sig_xx; // A = 1 m^2
        let w_exact = 0.5 * sig_xx * sig_xx / e_pa;
        let u_exact_tot = 2.0 * w_exact; // V = 2 m^3

        let mut ux = Vec::with_capacity(cm.points.len());
        let mut uy = Vec::with_capacity(cm.points.len());
        let mut uz = Vec::with_capacity(cm.points.len());
        for pt in &cm.points {
            ux.push((sig_xx / e_pa) * pt[0]);
            uy.push((-nu * sig_xx / e_pa) * pt[1]);
            uz.push((-nu * sig_xx / e_pa) * pt[2]);
        }

        let res_u = SolveResult {
            physics: "sms".into(),
            study: "static".into(),
            order: 1,
            dim: 3,
            solutions: vec![Solution {
                label: "static".into(),
                fields: vec![Field::vector("u", "m", &["x", "y", "z"], &[ux, uy, uz])],
                ..Default::default()
            }],
            ..Default::default()
        };
        let res_w = SolveResult {
            physics: "sms".into(),
            study: "static".into(),
            order: 1,
            dim: 3,
            solutions: vec![Solution {
                label: "static".into(),
                cell_fields: vec![CellField {
                    name: "elastic_energy_density".into(),
                    unit: "J/m^3".into(),
                    nloc: 8,
                    re: vec![w_exact; 16],
                    im: vec![],
                    sample_order: Some(1),
                }],
                ..Default::default()
            }],
            ..Default::default()
        };
        let res_sig = SolveResult {
            physics: "sms".into(),
            study: "static".into(),
            order: 1,
            dim: 3,
            solutions: vec![Solution {
                label: "static".into(),
                cell_fields: vec![CellField {
                    name: "sxx".into(),
                    unit: "Pa".into(),
                    nloc: 8,
                    re: vec![sig_xx; 16],
                    im: vec![],
                    sample_order: Some(1),
                }],
                ..Default::default()
            }],
            ..Default::default()
        };

        let p_json = json!({
            "temperature_k": 300.0,
            "freq_hz": 50.0,
            "force_n": force_n,
            "e_pa": e_pa,
            "nu": nu,
            "domain_names": { "1": "substrate", "2": "coating" },
            "domains": {
                "substrate": { "phi": 1.0e-4 },
                "coating": { "phi": 3.0e-4 }
            }
        });
        let mesh = Mesh::D3(cm);
        let rep_u = dissipation_with_params(&mesh, &res_u, &p_json).unwrap();
        let rep_w = dissipation_with_params(&mesh, &res_w, &p_json).unwrap();
        let rep_sig = dissipation_with_params(&mesh, &res_sig, &p_json).unwrap();

        assert!((rep_u.u_el_j - u_exact_tot).abs() / u_exact_tot < 1.0e-12);
        assert!((rep_w.u_el_j - u_exact_tot).abs() / u_exact_tot < 1.0e-12);
        assert!((rep_sig.u_el_j - u_exact_tot).abs() / u_exact_tot < 1.0e-12);
        assert!((rep_u.phi_eff - 2.0e-4).abs() < 1.0e-15);
        assert!((rep_u.q_mech - 5000.0).abs() < 1.0e-9);
        assert!((rep_u.w_diss_w - rep_w.w_diss_w).abs() < 1.0e-20);
        assert!((rep_u.s_x_m2_hz - rep_sig.s_x_m2_hz).abs() / rep_u.s_x_m2_hz < 1.0e-12);
    }
}
