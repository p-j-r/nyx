// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Thermoelastic damping (Zener / Lifshitz-Roukes finite-element quality factor) analysis (`id: "thermoelastic_q"`).
//!
//! Given a mechanical eigenmode $\tilde{\mathbf{u}}(\mathbf{x})$ at angular frequency $\omega = 2\pi f$
//! under the $\mathrm{e}^{+\mathrm{j}\omega t}$ convention (`sms::eigenfrequency`, `sms::axisymmetric_eigenfrequency`,
//! or `sms::modes`), solves the frequency-domain coupled heat equation on the same mesh:
//!
//! $$-\nabla\cdot(\mathbf{k}\nabla\tilde{\theta}) + \mathrm{j}\omega \rho C_p \tilde{\theta} = -\mathrm{j}\omega T_0 (\boldsymbol{\beta} : \tilde{\boldsymbol{\varepsilon}})$$
//!
//! with default adiabatic (or user-specified `isothermal_boundaries`) thermal boundary conditions.
//! Reports BOTH the guaranteed non-negative gradient-entropy dissipation
//!
//! $$Q_{\text{TED}}^{-1} = \frac{P_{\text{TED}}}{\omega W_{\text{el}}}, \qquad
//! P_{\text{TED}} = \frac{1}{2 T_0}\int_{\Omega} \tilde{\mathbf{g}}^H \mathbf{k} \tilde{\mathbf{g}}\,dV$$
//!
//! and the thermoelastic work-integral cross-check (`energy_balance_rel_err`), frequency shift
//! $\Delta f / f = -\operatorname{Re}(W_{\text{work}}) / (4 W_{\text{el}}) \to +\frac{1}{2}\Delta_E$ (adiabatic limit),
//! and per-domain participation.

use crate::Analysis;
use femcore::fem_mixed::{
    lagrange_nloc, lagrange_shape_into, quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::linalg::csr::CCoo;
use femcore::linalg::driver::DirectSolver;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::material::{isotropic_stiffness, M3, M6};
use femcore::mesh::mixed::MixedDiscretisation;
use nyx_physics::{CellField, Error, Field, Mesh, Solution, SolveResult};
use serde_json::{json, Value};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;

/// Map from textbook Voigt `(xx, yy, zz, yz, xz, xy)` into solver Voigt `(xx, yy, zz, xy, yz, xz)`.
const TO_SOLVER: [usize; 6] = [0, 1, 2, 4, 5, 3];

/// Per-domain elastic energy, thermoelastic dissipation, and temperature rise.
#[derive(Clone, Debug, PartialEq)]
pub struct DomainThermoelasticLoss {
    pub label: i32,
    pub name: String,
    pub volume_m3: f64,
    pub elastic_energy_j: f64,
    pub energy_participation: f64,
    pub dissipated_power_w: f64,
    pub q_ted_inv_contribution: f64,
    pub max_delta_t_k: f64,
    pub delta_t_rms_k: f64,
}

impl DomainThermoelasticLoss {
    pub fn to_json(&self) -> Value {
        json!({
            "label": self.label,
            "name": self.name,
            "volume_m3": self.volume_m3,
            "elastic_energy_J": self.elastic_energy_j,
            "energy_participation": self.energy_participation,
            "dissipated_power_W": self.dissipated_power_w,
            "q_ted_inv_contribution": self.q_ted_inv_contribution,
            "max_delta_t_k": self.max_delta_t_k,
            "delta_t_rms_k": self.delta_t_rms_k,
        })
    }
}

/// Output report of [`thermoelastic_q_with_params`] / [`ThermoelasticQAnalysis`].
#[derive(Clone, Debug, PartialEq)]
pub struct ThermoelasticQReport {
    pub solution: usize,
    pub freq_hz: f64,
    pub omega_rad_s: f64,
    pub temperature_k: f64,
    pub axisymmetric: bool,
    pub waveguide: bool,
    pub plane_stress: bool,
    pub azimuthal_order: Option<f64>,
    pub wavevector_rad_m: Option<f64>,
    pub u_el_j: f64,
    pub p_ted_w: f64,
    pub q_ted_inv: f64,
    pub q_ted: Option<f64>,
    pub q_ted_inv_work: f64,
    pub energy_balance_rel_err: f64,
    pub delta_f_over_f: f64,
    pub f_shifted_hz: f64,
    pub f_im_ted_hz: f64,
    pub max_delta_t_k: f64,
    pub algebraic_residual: f64,
    pub n_free_dofs: usize,
    pub domains: Vec<DomainThermoelasticLoss>,
}

impl ThermoelasticQReport {
    pub fn to_json(&self) -> Value {
        json!({
            "solution": self.solution,
            "freq_hz": self.freq_hz,
            "omega_rad_s": self.omega_rad_s,
            "temperature_k": self.temperature_k,
            "axisymmetric": self.axisymmetric,
            "waveguide": self.waveguide,
            "plane_stress": self.plane_stress,
            "azimuthal_order": self.azimuthal_order,
            "wavevector_rad_m": self.wavevector_rad_m,
            "u_el_J": self.u_el_j,
            "p_ted_W": self.p_ted_w,
            "q_ted_inv": self.q_ted_inv,
            "q_ted": self.q_ted,
            "q_ted_inv_work": self.q_ted_inv_work,
            "energy_balance_rel_err": self.energy_balance_rel_err,
            "delta_f_over_f": self.delta_f_over_f,
            "f_shifted_hz": self.f_shifted_hz,
            "f_im_ted_hz": self.f_im_ted_hz,
            "max_delta_t_k": self.max_delta_t_k,
            "algebraic_residual": self.algebraic_residual,
            "n_free_dofs": self.n_free_dofs,
            "domains": self.domains.iter().map(DomainThermoelasticLoss::to_json).collect::<Vec<_>>(),
        })
    }
}

#[derive(Clone, Copy, Debug)]
struct DomainProps {
    k: M3,
    rho: f64,
    cp: f64,
}

#[derive(Clone, Debug, Default)]
struct RawDomainOverride {
    k: Option<M3>,
    rho: Option<f64>,
    cp: Option<f64>,
    alpha: Option<M3>,
    e_pa: Option<f64>,
    nu: Option<f64>,
    c6_textbook: Option<M6>,
}

#[derive(Clone, Debug, Default)]
struct TedConfig {
    domain_names: BTreeMap<i32, String>,
    boundary_ids_by_name: BTreeMap<String, Vec<i32>>,
    inactive_labels: BTreeSet<i32>,
    isothermal_labels: Vec<i32>,
    defaults: RawDomainOverride,
    by_label: BTreeMap<i32, RawDomainOverride>,
    by_name: BTreeMap<String, RawDomainOverride>,
}

impl TedConfig {
    fn resolve_name(&self, label: i32) -> String {
        self.domain_names.get(&label).cloned().unwrap_or_else(|| format!("domain_{label}"))
    }

    fn resolve_domain(
        &self,
        label: i32,
        name: &str,
        dim: usize,
        is_axisym: bool,
        plane_stress: bool,
    ) -> Result<(DomainProps, M6, [f64; 6]), Error> {
        let ov_id = self.by_label.get(&label);
        let ov_nm = self.by_name.get(name);
        let pick_m3 = |f: fn(&RawDomainOverride) -> Option<M3>| -> Option<M3> {
            ov_id.and_then(f).or_else(|| ov_nm.and_then(f)).or_else(|| f(&self.defaults))
        };
        let pick_f64 = |f: fn(&RawDomainOverride) -> Option<f64>| -> Option<f64> {
            ov_id.and_then(f).or_else(|| ov_nm.and_then(f)).or_else(|| f(&self.defaults))
        };
        let pick_m6 = |f: fn(&RawDomainOverride) -> Option<M6>| -> Option<M6> {
            ov_id.and_then(f).or_else(|| ov_nm.and_then(f)).or_else(|| f(&self.defaults))
        };

        let mut k = pick_m3(|o| o.k).ok_or_else(|| {
            Error::invalid(format!(
                "missing thermal conductivity 'k' for domain {label} ('{name}'); supply params.k or params.domains['{label}'].k"
            ))
        })?;
        for (ax, row) in k.iter().enumerate().take(dim) {
            if !row[ax].is_finite() || row[ax] <= 0.0 {
                return Err(Error::invalid(format!(
                    "thermal conductivity k[{ax}][{ax}] for domain {label} ('{name}') must be > 0, got {}",
                    row[ax]
                )));
            }
        }
        if is_axisym && (!k[1][1].is_finite() || k[1][1] < 0.0) {
            return Err(Error::invalid(format!(
                "azimuthal thermal conductivity k_theta for domain {label} must be >= 0"
            )));
        }

        let rho = pick_f64(|o| o.rho).ok_or_else(|| {
            Error::invalid(format!(
                "missing density 'rho' for domain {label} ('{name}'); supply params.rho or params.domains['{label}'].rho"
            ))
        })?;
        if !rho.is_finite() || rho <= 0.0 {
            return Err(Error::invalid(format!("density rho for domain {label} must be finite and > 0, got {rho}")));
        }

        let cp = pick_f64(|o| o.cp).ok_or_else(|| {
            Error::invalid(format!(
                "missing specific heat 'Cp' for domain {label} ('{name}'); supply params.Cp or params.domains['{label}'].Cp"
            ))
        })?;
        if !cp.is_finite() || cp <= 0.0 {
            return Err(Error::invalid(format!(
                "specific heat Cp for domain {label} must be finite and > 0, got {cp}"
            )));
        }

        let mut alpha = pick_m3(|o| o.alpha).ok_or_else(|| {
            Error::invalid(format!(
                "missing thermal expansion 'alpha' for domain {label} ('{name}'); supply params.alpha or params.domains['{label}'].alpha"
            ))
        })?;

        let mut c6_solver = if let Some(c_tb) = pick_m6(|o| o.c6_textbook) {
            textbook_to_solver_m6(&c_tb)
        } else if let (Some(e_pa), Some(nu)) = (pick_f64(|o| o.e_pa), pick_f64(|o| o.nu)) {
            if !e_pa.is_finite() || e_pa <= 0.0 {
                return Err(Error::invalid(format!("Young's modulus E for domain {label} must be > 0, got {e_pa}")));
            }
            if !nu.is_finite() || nu <= -1.0 || nu >= 0.5 {
                return Err(Error::invalid(format!(
                    "Poisson's ratio nu for domain {label} must lie in (-1, 0.5), got {nu}"
                )));
            }
            isotropic_stiffness(e_pa, nu)
        } else {
            return Err(Error::invalid(format!(
                "missing elastic constants ('c6' or 'e_pa'/'nu') for domain {label} ('{name}')"
            )));
        };

        if is_axisym {
            k = average_m3_about_z(&k);
            alpha = average_m3_about_z(&alpha);
            c6_solver = average_c6_solver_about_z(&c6_solver);
        }

        let alpha_v = [alpha[0][0], alpha[1][1], alpha[2][2], alpha[0][1], alpha[1][2], alpha[0][2]];
        let mut beta = [0.0_f64; 6];
        for i in 0..6 {
            for j in 0..6 {
                beta[i] += c6_solver[i][j] * alpha_v[j];
            }
        }

        let mut c_eff = c6_solver;
        let mut beta_eff = beta;
        if dim == 2 && plane_stress {
            // Solver Voigt index 1 is out-of-plane `yy` (`sigma_yy = 0` plane-stress static condensation).
            let c11 = c6_solver[1][1];
            if c11.abs() > 1.0e-30 {
                for i in 0..6 {
                    beta_eff[i] = beta[i] - (c6_solver[i][1] / c11) * beta[1];
                    for j in 0..6 {
                        c_eff[i][j] = c6_solver[i][j] - c6_solver[i][1] * c6_solver[1][j] / c11;
                    }
                }
            }
        }

        Ok((DomainProps { k, rho, cp }, c_eff, beta_eff))
    }
}

#[inline]
fn textbook_to_solver_m6(m: &M6) -> M6 {
    let mut out = [[0.0_f64; 6]; 6];
    for i in 0..6 {
        for j in 0..6 {
            out[TO_SOLVER[i]][TO_SOLVER[j]] = m[i][j];
        }
    }
    out
}

#[inline]
fn average_m3_about_z(m: &M3) -> M3 {
    let perp = 0.5 * (m[0][0] + m[1][1]);
    [[perp, 0.0, 0.0], [0.0, perp, 0.0], [0.0, 0.0, m[2][2]]]
}

fn average_c6_solver_about_z(c_solver: &M6) -> M6 {
    const SAMPLES: usize = 16;
    const S_TO_T: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (0, 2)];
    let mut t4 = [[[[0.0_f64; 3]; 3]; 3]; 3];
    for (i, &(a, b)) in S_TO_T.iter().enumerate() {
        for (j, &(c, d)) in S_TO_T.iter().enumerate() {
            let v = c_solver[i][j];
            for (p, q) in [(a, b), (b, a)] {
                for (s, u) in [(c, d), (d, c)] {
                    t4[p][q][s][u] = v;
                }
            }
        }
    }
    let mut avg = [[[[0.0_f64; 3]; 3]; 3]; 3];
    let inv = 1.0 / (SAMPLES as f64);
    for step in 0..SAMPLES {
        let th = 2.0 * PI * (step as f64) * inv;
        let (sn, cs) = th.sin_cos();
        let r = [[cs, -sn, 0.0], [sn, cs, 0.0], [0.0, 0.0, 1.0]];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    for l in 0..3 {
                        let mut sum = 0.0;
                        for a in 0..3 {
                            for b in 0..3 {
                                for c in 0..3 {
                                    for d in 0..3 {
                                        sum += r[i][a] * r[j][b] * r[k][c] * r[l][d] * t4[a][b][c][d];
                                    }
                                }
                            }
                        }
                        avg[i][j][k][l] += inv * sum;
                    }
                }
            }
        }
    }
    let mut out = [[0.0_f64; 6]; 6];
    for (i, &(a, b)) in S_TO_T.iter().enumerate() {
        for (j, &(c, d)) in S_TO_T.iter().enumerate() {
            out[i][j] = avg[a][b][c][d];
        }
    }
    out
}

fn parse_pos_num(map: &serde_json::Map<String, Value>, keys: &[&str], label: &str) -> Result<Option<f64>, Error> {
    for &k in keys {
        if let Some(v) = map.get(k).filter(|v| !v.is_null()) {
            let x = v
                .as_f64()
                .filter(|x| x.is_finite() && *x > 0.0)
                .ok_or_else(|| Error::invalid(format!("'{k}' ({label}) must be finite and > 0")))?;
            return Ok(Some(x));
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

fn parse_m3_opt(map: &serde_json::Map<String, Value>, keys: &[&str], label: &str) -> Result<Option<M3>, Error> {
    for &k in keys {
        let Some(v) = map.get(k).filter(|v| !v.is_null()) else { continue };
        if let Some(s) = v.as_f64() {
            if !s.is_finite() {
                return Err(Error::invalid(format!("'{k}' ({label}) must be finite")));
            }
            return Ok(Some([[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]]));
        }
        let arr = v
            .as_array()
            .ok_or_else(|| Error::invalid(format!("'{k}' ({label}) must be a number, 3-vector, or 3x3 matrix")))?;
        if arr.len() == 3 && arr[0].is_number() {
            let mut d = [0.0; 3];
            for (i, item) in arr.iter().enumerate() {
                d[i] = item
                    .as_f64()
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| Error::invalid(format!("'{k}[{i}]' must be finite")))?;
            }
            return Ok(Some([[d[0], 0.0, 0.0], [0.0, d[1], 0.0], [0.0, 0.0, d[2]]]));
        }
        if arr.len() == 3 && arr[0].is_array() {
            let mut m = [[0.0; 3]; 3];
            for (i, row_v) in arr.iter().enumerate() {
                let row = row_v
                    .as_array()
                    .filter(|r| r.len() == 3)
                    .ok_or_else(|| Error::invalid(format!("'{k}' 3x3 row {i} must have length 3")))?;
                for (j, cell) in row.iter().enumerate() {
                    m[i][j] = cell
                        .as_f64()
                        .filter(|x| x.is_finite())
                        .ok_or_else(|| Error::invalid(format!("'{k}[{i}][{j}]' must be finite")))?;
                }
            }
            return Ok(Some(m));
        }
        if arr.len() == 6 && arr[0].is_number() {
            let mut s = [0.0; 6];
            for (i, item) in arr.iter().enumerate() {
                s[i] = item
                    .as_f64()
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| Error::invalid(format!("'{k}[{i}]' must be finite")))?;
            }
            return Ok(Some([[s[0], s[5], s[4]], [s[5], s[1], s[3]], [s[4], s[3], s[2]]]));
        }
        return Err(Error::invalid(format!("'{k}' ({label}) has unsupported shape")));
    }
    Ok(None)
}

fn parse_m6_opt(map: &serde_json::Map<String, Value>, keys: &[&str], label: &str) -> Result<Option<M6>, Error> {
    for &k in keys {
        let Some(v) = map.get(k).filter(|v| !v.is_null()) else { continue };
        let rows = v
            .as_array()
            .filter(|a| a.len() == 6)
            .ok_or_else(|| Error::invalid(format!("'{k}' ({label}) must be a 6x6 matrix")))?;
        let mut m = [[0.0_f64; 6]; 6];
        for (i, rv) in rows.iter().enumerate() {
            let r = rv
                .as_array()
                .filter(|a| a.len() == 6)
                .ok_or_else(|| Error::invalid(format!("'{k}' row {i} must have length 6")))?;
            for (j, cv) in r.iter().enumerate() {
                m[i][j] = cv
                    .as_f64()
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| Error::invalid(format!("'{k}[{i}][{j}]' must be finite")))?;
            }
        }
        return Ok(Some(m));
    }
    Ok(None)
}

fn parse_override_map(map: &serde_json::Map<String, Value>) -> Result<RawDomainOverride, Error> {
    Ok(RawDomainOverride {
        k: parse_m3_opt(map, &["k", "k_w_per_mk", "thermal_conductivity"], "thermal conductivity")?,
        rho: parse_pos_num(map, &["rho", "density"], "density")?,
        cp: parse_pos_num(map, &["Cp", "cp", "specific_heat", "c_p"], "specific heat")?,
        alpha: parse_m3_opt(map, &["alpha", "thermal_expansion"], "thermal expansion")?,
        e_pa: parse_pos_num(map, &["e_pa", "E", "youngs_modulus_pa"], "Young's modulus")?,
        nu: parse_nu(map)?,
        c6_textbook: parse_m6_opt(map, &["c6", "stiffness"], "stiffness matrix")?,
    })
}

fn parse_config(params: &Value) -> Result<TedConfig, Error> {
    let mut cfg = TedConfig::default();
    let Some(obj) = params.as_object() else {
        if params.is_null() {
            return Ok(cfg);
        }
        return Err(Error::invalid("thermoelastic_q params must be a JSON object or null"));
    };

    if let Some(dn) = obj.get("domain_names").filter(|v| !v.is_null()) {
        let map = dn.as_object().ok_or_else(|| Error::invalid("domain_names must be an object"))?;
        for (k, v) in map {
            let lbl: i32 =
                k.parse().map_err(|_| Error::invalid(format!("domain_names key '{k}' must be an integer")))?;
            let name = v.as_str().ok_or_else(|| Error::invalid("domain_names values must be strings"))?;
            cfg.domain_names.insert(lbl, name.to_string());
        }
    }

    if let Some(bn) = obj.get("boundary_names").filter(|v| !v.is_null()) {
        let map = bn.as_object().ok_or_else(|| Error::invalid("boundary_names must be an object"))?;
        for (k, v) in map {
            let lbl: i32 =
                k.parse().map_err(|_| Error::invalid(format!("boundary_names key '{k}' must be an integer")))?;
            let name = v.as_str().ok_or_else(|| Error::invalid("boundary_names values must be strings"))?;
            cfg.boundary_ids_by_name.entry(name.to_string()).or_default().push(lbl);
        }
    }

    if let Some(inact) = obj.get("inactive").filter(|v| !v.is_null()) {
        let arr =
            inact.as_array().ok_or_else(|| Error::invalid("inactive must be an array of integer domain labels"))?;
        for v in arr {
            let lbl = v.as_i64().ok_or_else(|| Error::invalid("inactive entries must be integer labels"))? as i32;
            cfg.inactive_labels.insert(lbl);
        }
    }

    if let Some(iso) = obj.get("isothermal_boundaries").filter(|v| !v.is_null()) {
        let arr = iso
            .as_array()
            .ok_or_else(|| Error::invalid("isothermal_boundaries must be an array of boundary names or labels"))?;
        for v in arr {
            if let Some(id) = v.as_i64() {
                cfg.isothermal_labels.push(id as i32);
            } else if let Some(name) = v.as_str() {
                let ids = cfg.boundary_ids_by_name.get(name).ok_or_else(|| {
                    Error::invalid(format!("isothermal boundary '{name}' does not match any named boundary"))
                })?;
                cfg.isothermal_labels.extend(ids.iter().copied());
            } else {
                return Err(Error::invalid("isothermal_boundaries entries must be boundary names or integer labels"));
            }
        }
    }

    cfg.defaults = parse_override_map(obj)?;

    if let Some(doms) = obj.get("domains").filter(|v| !v.is_null()) {
        let map = doms.as_object().ok_or_else(|| Error::invalid("domains must be a JSON object"))?;
        for (k, v) in map {
            let dm = v.as_object().ok_or_else(|| Error::invalid(format!("domains['{k}'] must be a JSON object")))?;
            let lbl_opt = k.parse::<i32>().ok();
            if let Some(name) = dm.get("name").and_then(Value::as_str) {
                if let Some(lbl) = lbl_opt {
                    cfg.domain_names.insert(lbl, name.to_string());
                }
            }
            let ov = parse_override_map(dm)?;
            if let Some(lbl) = lbl_opt {
                cfg.by_label.insert(lbl, ov);
            } else {
                cfg.by_name.insert(k.clone(), ov);
            }
        }
    }

    Ok(cfg)
}

enum ComplexDispComp<'a> {
    Cell { cf: &'a CellField, stride: usize },
    Nodal { re: &'a [f64], im: Option<&'a [f64]>, n_comps: usize, comp: usize },
    Zero,
}

impl<'a> ComplexDispComp<'a> {
    fn eval(&self, ci: usize, dof_map: Option<&MixedLagrangeDofMap>, sh: &[f64], cloc: usize) -> C64 {
        match self {
            Self::Zero => C64::ZERO,
            Self::Cell { cf, stride } => {
                let base = ci * stride;
                let end = (base + cloc).min(cf.re.len());
                let mut re = 0.0;
                for (a, &v) in cf.re[base..end].iter().enumerate() {
                    re += sh[a] * v;
                }
                let mut im = 0.0;
                if cf.im.len() >= end {
                    for (a, &v) in cf.im[base..end].iter().enumerate() {
                        im += sh[a] * v;
                    }
                }
                C64::new(re, im)
            }
            Self::Nodal { re, im, n_comps, comp } => {
                let cdofs = dof_map.expect("nodal dof map").cell_dofs(ci);
                let mut rv = 0.0;
                let mut iv = 0.0;
                for (a, &gd) in cdofs.iter().take(cloc).enumerate() {
                    let idx = gd * n_comps + comp;
                    rv += sh[a] * re.get(idx).copied().unwrap_or(0.0);
                    if let Some(im_s) = im {
                        iv += sh[a] * im_s.get(idx).copied().unwrap_or(0.0);
                    }
                }
                C64::new(rv, iv)
            }
        }
    }

    fn eval_grad(
        &self,
        ci: usize,
        dof_map: Option<&MixedLagrangeDofMap>,
        dsh_phys: &[[f64; 3]],
        cloc: usize,
    ) -> [C64; 3] {
        let mut g = [C64::ZERO; 3];
        match self {
            Self::Zero => g,
            Self::Cell { cf, stride } => {
                let base = ci * stride;
                let end = (base + cloc).min(cf.re.len());
                for (a, &vr) in cf.re[base..end].iter().enumerate() {
                    let vi = cf.im.get(base + a).copied().unwrap_or(0.0);
                    let z = C64::new(vr, vi);
                    for k in 0..3 {
                        g[k] += z * dsh_phys[a][k];
                    }
                }
                g
            }
            Self::Nodal { re, im, n_comps, comp } => {
                let cdofs = dof_map.expect("nodal dof map").cell_dofs(ci);
                for (a, &gd) in cdofs.iter().take(cloc).enumerate() {
                    let idx = gd * n_comps + comp;
                    let vr = re.get(idx).copied().unwrap_or(0.0);
                    let vi = im.and_then(|s| s.get(idx).copied()).unwrap_or(0.0);
                    let z = C64::new(vr, vi);
                    for k in 0..3 {
                        g[k] += z * dsh_phys[a][k];
                    }
                }
                g
            }
        }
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

fn find_cell_comp<'a>(
    sol: &'a Solution,
    names: &[&str],
    disc: &MixedDiscretisation,
    fallback_order: u8,
) -> Option<(ComplexDispComp<'a>, LagrangeSpace)> {
    let nc = disc.n_cells();
    for &name in names {
        if let Some(cf) = sol.cell_fields.iter().find(|c| c.name == name) {
            let stride = cf.re.len().checked_div(nc).unwrap_or(cf.nloc).max(1);
            let ord = cf.sample_order.unwrap_or(fallback_order) as usize;
            let sp = space_from_order(ord, Some(stride), disc);
            return Some((ComplexDispComp::Cell { cf, stride }, sp));
        }
    }
    None
}

fn find_nodal_scalar<'a>(sol: &'a Solution, names: &[&str]) -> Option<&'a Field> {
    names.iter().find_map(|name| sol.field(name)).filter(|f| f.components.len() <= 1 && !f.values.is_empty())
}

fn resolve_disp_components<'a>(
    sol: &'a Solution,
    disc: &MixedDiscretisation,
    need_three_comp: bool,
    is_axisym: bool,
    fallback_order: u8,
) -> Result<([ComplexDispComp<'a>; 3], LagrangeSpace), Error> {
    let dim = disc.dim;
    let c0_names: &[&str] = if is_axisym { &["ux", "ur"] } else { &["ux"] };
    let c1_names: &[&str] = if dim == 3 { &["uy"] } else { &["uz", "uy"] };
    let c2_names: &[&str] = if dim == 3 { &["uz"] } else { &["uy", "ut"] };

    if let (Some((c0, sp0)), Some((c1, sp1))) =
        (find_cell_comp(sol, c0_names, disc, fallback_order), find_cell_comp(sol, c1_names, disc, fallback_order))
    {
        let _ = sp1;
        if dim == 3 || need_three_comp {
            let c2 = find_cell_comp(sol, c2_names, disc, fallback_order).map_or(ComplexDispComp::Zero, |(c, _)| c);
            return Ok(([c0, c1, c2], sp0));
        }
        return Ok(([c0, c1, ComplexDispComp::Zero], sp0));
    }

    if let Some(u_field) = sol.field("u") {
        let nc = u_field.components.len();
        if nc >= 2 && !u_field.values.is_empty() {
            let ord = u_field.sample_order.unwrap_or(fallback_order) as usize;
            let sp = space_from_order(ord, None, disc);
            let c0 = ComplexDispComp::Nodal { re: &u_field.values, im: None, n_comps: nc, comp: 0 };
            let c1 = ComplexDispComp::Nodal { re: &u_field.values, im: None, n_comps: nc, comp: 1 };
            let c2 = if nc >= 3 {
                ComplexDispComp::Nodal { re: &u_field.values, im: None, n_comps: nc, comp: 2 }
            } else {
                ComplexDispComp::Zero
            };
            return Ok(([c0, c1, c2], sp));
        }
    }

    let r0 = find_nodal_scalar(sol, &["Re ux", "ux", "ur"]);
    let r1 = find_nodal_scalar(sol, if dim == 3 { &["Re uy", "uy"] } else { &["Re uz", "uz"] });
    if let (Some(f0), Some(f1)) = (r0, r1) {
        let ord = f0.sample_order.unwrap_or(fallback_order) as usize;
        let sp = space_from_order(ord, None, disc);
        let c0 = ComplexDispComp::Nodal { re: &f0.values, im: None, n_comps: 1, comp: 0 };
        let c1 = ComplexDispComp::Nodal { re: &f1.values, im: None, n_comps: 1, comp: 0 };
        let c2 = if let Some(f2) = find_nodal_scalar(sol, if dim == 3 { &["Re uz", "uz"] } else { &["Re uy", "uy"] }) {
            ComplexDispComp::Nodal { re: &f2.values, im: None, n_comps: 1, comp: 0 }
        } else {
            ComplexDispComp::Zero
        };
        return Ok(([c0, c1, c2], sp));
    }

    Err(Error::invalid(
        "solution contains no mechanical displacement field ('ux'/'uz'/'uy' cell_fields or 'u' nodal field)",
    ))
}

/// True when `result` is an `sms` modal solve (`eigenfrequency`, `axisymmetric_eigenfrequency`, or `modes`).
pub fn thermoelastic_q_applies(result: &SolveResult) -> bool {
    result.physics == "sms"
        && matches!(result.study.as_str(), "eigenfrequency" | "axisymmetric_eigenfrequency" | "modes")
        && !result.solutions.is_empty()
}

/// Computes the finite-element Zener / Lifshitz-Roukes thermoelastic damping quality factor `Q_TED`
/// and thermoelastic frequency shift `Delta f / f` for a solved `sms` eigenmode.
pub fn thermoelastic_q_with_params(
    mesh: &Mesh,
    result: &SolveResult,
    params: &Value,
) -> Result<ThermoelasticQReport, Error> {
    if !thermoelastic_q_applies(result) {
        return Err(Error::invalid(
            "thermoelastic_q requires a nyx-sms eigenfrequency, axisymmetric_eigenfrequency, or modes SolveResult",
        ));
    }

    let cfg = parse_config(params)?;
    let obj = params.as_object();

    let sol_idx = match obj.and_then(|m| m.get("solution")).filter(|v| !v.is_null()) {
        Some(v) => v.as_u64().ok_or_else(|| Error::invalid("solution must be a non-negative integer"))? as usize,
        None => match obj.and_then(|m| m.get("mode")).filter(|v| !v.is_null()) {
            Some(v) => {
                let m = v.as_u64().filter(|&x| x >= 1).ok_or_else(|| Error::invalid("mode must be >= 1"))?;
                (m - 1) as usize
            }
            None => 0usize,
        },
    };
    let sol = result.solutions.get(sol_idx).ok_or_else(|| {
        Error::invalid(format!("solution index {sol_idx} out of bounds (have {})", result.solutions.len()))
    })?;

    let temperature_k = obj
        .and_then(|m| {
            parse_pos_num(m, &["temperature_k", "temperature_K", "t0_k", "T0", "temperature"], "temperature")
                .transpose()
        })
        .transpose()?
        .unwrap_or(293.15);

    let freq_hz = obj
        .and_then(|m| parse_pos_num(m, &["freq_hz", "freq_Hz", "f_hz"], "frequency").transpose())
        .transpose()?
        .or_else(|| sol.eigenvalue.map(|e| e[0]).or(sol.value).filter(|f| f.is_finite() && *f > 0.0))
        .ok_or_else(|| Error::invalid("eigenmode has no positive modal frequency (or pass params.freq_hz)"))?;
    let omega = 2.0 * PI * freq_hz;

    let disc = crate::resolve_result_mixed(mesh, result)?;
    let nc = disc.n_cells();
    let dim = disc.dim;
    if nc == 0 {
        return Err(Error::invalid("mesh has no elements"));
    }

    let is_axisym = obj
        .and_then(|m| m.get("axisymmetric").and_then(Value::as_bool))
        .unwrap_or_else(|| result.study == "axisymmetric_eigenfrequency" || result.study.contains("axisym"));
    if is_axisym && dim != 2 {
        return Err(Error::invalid("axisymmetric thermoelastic_q requires a 2D mesh in (r, z)"));
    }
    let is_waveguide = obj
        .and_then(|m| m.get("waveguide").and_then(Value::as_bool))
        .unwrap_or_else(|| !is_axisym && dim == 2 && result.study == "modes");
    let plane_stress = if dim == 2 && !is_axisym && !is_waveguide {
        obj.and_then(|m| m.get("plane").and_then(Value::as_str))
            .is_some_and(|s| s.eq_ignore_ascii_case("stress") || s.eq_ignore_ascii_case("plane_stress"))
    } else {
        false
    };
    let thickness_m = if dim == 2 && !is_axisym && !is_waveguide {
        obj.and_then(|m| parse_pos_num(m, &["thickness_m", "thickness"], "2D planar thickness").transpose())
            .transpose()?
            .unwrap_or(1.0)
    } else {
        1.0
    };

    let m_az_opt = if is_axisym {
        let m = obj
            .and_then(|o| o.get("azimuthal_order").or_else(|| o.get("m")).and_then(Value::as_f64))
            .or_else(|| result.scalar("azimuthal_order"))
            .unwrap_or(0.0);
        Some(m)
    } else {
        None
    };
    let q_wg_opt = if is_waveguide {
        let q = obj
            .and_then(|o| o.get("wavevector").or_else(|| o.get("q")).and_then(Value::as_f64))
            .or_else(|| result.scalar("wavevector"))
            .unwrap_or(0.0);
        Some(q)
    } else {
        None
    };
    let m_az = m_az_opt.unwrap_or(0.0);
    let q_wg = q_wg_opt.unwrap_or(0.0);

    let fallback_order = result.order.max(1);
    let (u_comps, u_space) = resolve_disp_components(sol, &disc, is_axisym || is_waveguide, is_axisym, fallback_order)?;
    let use_u_nodal =
        matches!(&u_comps[0], ComplexDispComp::Nodal { .. }) || matches!(&u_comps[1], ComplexDispComp::Nodal { .. });
    let u_dof_map = use_u_nodal.then(|| MixedLagrangeDofMap::new(&disc, u_space));

    let t_order = obj
        .and_then(|m| m.get("thermal_order").or_else(|| m.get("order")).and_then(Value::as_u64))
        .unwrap_or_else(|| if u_space == LagrangeSpace::Order1 { 1 } else { 2 }) as usize;
    let t_space = if t_order <= 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let t_dof_map = MixedLagrangeDofMap::new(&disc, t_space);
    let n_tdof = t_dof_map.n_dofs;

    // Resolve unique active domain materials once per domain label.
    let mut active_labels = BTreeSet::new();
    let mut cell_active = vec![false; nc];
    for (lbl, active) in disc.cell_labels.iter().zip(&mut cell_active) {
        if !cfg.inactive_labels.contains(lbl) {
            *active = true;
            active_labels.insert(*lbl);
        }
    }
    if active_labels.is_empty() {
        return Err(Error::invalid("no active domains remain after excluding inactive regions"));
    }

    let mut dom_data: BTreeMap<i32, (DomainProps, M6, [f64; 6])> = BTreeMap::new();
    for &lbl in &active_labels {
        let name = cfg.resolve_name(lbl);
        let parsed = cfg.resolve_domain(lbl, &name, dim, is_axisym, plane_stress)?;
        dom_data.insert(lbl, parsed);
    }

    // Track touched DOFs so strictly inactive domains get zero-pinned cleanly.
    let mut touched_dofs = vec![false; n_tdof];
    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    for p_idx in 0..disc.n_points() {
        let x0 = disc.point(p_idx)[0];
        x_min = x_min.min(x0);
        x_max = x_max.max(x0);
    }
    let char_len = (x_max - x_min).abs().max(1.0e-12);

    // Helper: evaluate modal strain (solver Voigt complex vector) and thermoelastic quantities at a Gauss point.
    let max_ord = u_space.order().max(t_space.order());
    let mut coo = CCoo::new(n_tdof, n_tdof);
    let mut rhs = vec![C64::ZERO; n_tdof];
    let mut u_el_by_dom: BTreeMap<i32, f64> = BTreeMap::new();
    let mut vol_by_dom: BTreeMap<i32, f64> = BTreeMap::new();

    let mut u_sh = Vec::new();
    let mut u_dxi = Vec::new();
    let mut t_sh = Vec::new();
    let mut t_dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();
    let mut sn_dsh = Vec::new();
    let mut ke = Vec::new();

    let eval_strain = |ci: usize, jac_x: [f64; 3], u_vals: &[f64], u_dsh: &[[f64; 3]], u_cloc: usize| -> [C64; 6] {
        let mut u_pt = [C64::ZERO; 3];
        let mut u_grad = [[C64::ZERO; 3]; 3];
        for k in 0..3 {
            u_pt[k] = u_comps[k].eval(ci, u_dof_map.as_ref(), u_vals, u_cloc);
            u_grad[k] = u_comps[k].eval_grad(ci, u_dof_map.as_ref(), u_dsh, u_cloc);
        }
        if dim == 3 {
            [
                u_grad[0][0],
                u_grad[1][1],
                u_grad[2][2],
                u_grad[0][1] + u_grad[1][0],
                u_grad[1][2] + u_grad[2][1],
                u_grad[0][2] + u_grad[2][0],
            ]
        } else if is_axisym {
            // Components: 0 = u_r, 1 = u_z, 2 = u_theta ; coords: x[0]=r, x[1]=z
            let r = jac_x[0];
            let dur_dr = u_grad[0][0];
            let dur_dz = u_grad[0][1];
            let duz_dr = u_grad[1][0];
            let duz_dz = u_grad[1][1];
            let dut_dr = u_grad[2][0];
            let dut_dz = u_grad[2][1];
            let (e_tt, g_tz, g_rt) = if r.abs() <= 1.0e-15 * char_len {
                if m_az == 0.0 {
                    (dur_dr, C64::ZERO, C64::ZERO)
                } else {
                    (C64::ZERO, C64::ZERO, C64::ZERO)
                }
            } else {
                let inv_r = 1.0 / r;
                let im_over_r = C64::new(0.0, -m_az * inv_r);
                (
                    u_pt[0] * inv_r + im_over_r * u_pt[2],
                    dut_dz + im_over_r * u_pt[1],
                    dut_dr - u_pt[2] * inv_r + im_over_r * u_pt[0],
                )
            };
            [dur_dr, e_tt, duz_dz, g_rt, g_tz, dur_dz + duz_dr]
        } else if is_waveguide {
            // Components: 0 = u_x, 1 = u_z, 2 = u_y ; exp(-j q y) -> d/dy = -j q
            let dux_dx = u_grad[0][0];
            let dux_dz = u_grad[0][1];
            let duz_dx = u_grad[1][0];
            let duz_dz = u_grad[1][1];
            let duy_dx = u_grad[2][0];
            let duy_dz = u_grad[2][1];
            let iq = C64::new(0.0, -q_wg);
            [dux_dx, iq * u_pt[2], duz_dz, duy_dx + iq * u_pt[0], duy_dz + iq * u_pt[1], dux_dz + duz_dx]
        } else {
            // 2D planar (x, z), components: 0 = u_x, 1 = u_z
            [u_grad[0][0], C64::ZERO, u_grad[1][1], C64::ZERO, C64::ZERO, u_grad[0][1] + u_grad[1][0]]
        }
    };

    for (ci, &active) in cell_active.iter().enumerate() {
        if !active {
            continue;
        }
        let lbl = disc.cell_labels[ci];
        let (ref dp, ref c_eff, ref beta_eff) = dom_data[&lbl];
        let ct = disc.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(&disc, ci);
        let deg = if iso.curved || is_axisym { (2 * max_ord + 4).max(8) } else { (2 * max_ord + 2).max(4) };
        let rule = quad_rule_mixed(ct, deg);

        let u_cloc = lagrange_nloc(ct, u_space);
        let t_dofs = t_dof_map.cell_dofs(ci);
        let nl = t_dofs.len();
        for &d in t_dofs {
            touched_dofs[d] = true;
        }

        ke.clear();
        ke.resize(nl * nl, C64::ZERO);
        let mut cell_vol = 0.0_f64;
        let mut cell_uel = 0.0_f64;

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_safe_into(xi, &mut sn, &mut sdn);
            if u_space == t_space {
                lagrange_shape_into(ct, t_space, xi, &mut t_sh, &mut t_dxi);
                u_sh.clear();
                u_sh.extend_from_slice(&t_sh);
                u_dxi.clear();
                u_dxi.extend_from_slice(&t_dxi);
            } else {
                lagrange_shape_into(ct, t_space, xi, &mut t_sh, &mut t_dxi);
                lagrange_shape_into(ct, u_space, xi, &mut u_sh, &mut u_dxi);
            }

            sn_dsh.resize(u_cloc, [0.0; 3]);
            for a in 0..u_cloc {
                sn_dsh[a] = jac.map_grad(u_dxi[a]);
            }

            let dvol = wq * jac.det.abs() * if is_axisym { 2.0 * PI * jac.x[0].max(0.0) } else { thickness_m };
            cell_vol += dvol;

            let eps = eval_strain(ci, jac.x, &u_sh, &sn_dsh, u_cloc);
            let mut eps_c_eps = 0.0_f64;
            let mut beta_eps = C64::ZERO;
            for i in 0..6 {
                beta_eps += beta_eff[i] * eps[i];
                let mut ce = C64::ZERO;
                for j in 0..6 {
                    ce += c_eff[i][j] * eps[j];
                }
                eps_c_eps += (eps[i].conj() * ce).re;
            }
            cell_uel += 0.5 * dvol * eps_c_eps.max(0.0);

            // Heat RHS: -j omega T0 (beta : eps)
            let q_src = C64::new(0.0, -omega * temperature_k) * beta_eps;
            for a in 0..nl {
                rhs[t_dofs[a]] += q_src * (dvol * t_sh[a]);
            }

            // Thermal complex gradients g_tilde_a in R^3 (or C^3 when m != 0 or q != 0)
            let mut t_grad3: Vec<[C64; 3]> = Vec::with_capacity(nl);
            for a in 0..nl {
                let g23 = jac.map_grad(t_dxi[a]);
                if dim == 3 {
                    t_grad3.push([C64::from_f64(g23[0]), C64::from_f64(g23[1]), C64::from_f64(g23[2])]);
                } else if is_axisym {
                    let g_t = if m_az != 0.0 && jac.x[0].abs() > 1.0e-15 * char_len {
                        C64::new(0.0, -m_az / jac.x[0]) * t_sh[a]
                    } else {
                        C64::ZERO
                    };
                    t_grad3.push([C64::from_f64(g23[0]), g_t, C64::from_f64(g23[1])]);
                } else if is_waveguide {
                    let g_y = if q_wg != 0.0 { C64::new(0.0, -q_wg) * t_sh[a] } else { C64::ZERO };
                    t_grad3.push([C64::from_f64(g23[0]), g_y, C64::from_f64(g23[1])]);
                } else {
                    t_grad3.push([C64::from_f64(g23[0]), C64::ZERO, C64::from_f64(g23[1])]);
                }
            }

            let m_fac = C64::new(0.0, omega * dp.rho * dp.cp * dvol);
            for a in 0..nl {
                let ga = t_grad3[a];
                for b in 0..nl {
                    let gb = t_grad3[b];
                    let cond = ga[0].conj() * (dp.k[0][0] * gb[0] + dp.k[0][1] * gb[1] + dp.k[0][2] * gb[2])
                        + ga[1].conj() * (dp.k[1][0] * gb[0] + dp.k[1][1] * gb[1] + dp.k[1][2] * gb[2])
                        + ga[2].conj() * (dp.k[2][0] * gb[0] + dp.k[2][1] * gb[1] + dp.k[2][2] * gb[2]);
                    ke[a * nl + b] += cond * dvol + m_fac * (t_sh[a] * t_sh[b]);
                }
            }
        }

        coo.push_block(t_dofs, t_dofs, &ke);
        *vol_by_dom.entry(lbl).or_insert(0.0) += cell_vol;
        *u_el_by_dom.entry(lbl).or_insert(0.0) += cell_uel;
    }

    let u_el_total: f64 = u_el_by_dom.values().sum();
    if !(u_el_total.is_finite() && u_el_total > 0.0) {
        return Err(Error::invalid("modal elastic strain energy is zero on active domains"));
    }

    let a_mat = coo.to_csr();
    let mut fixed_set = BTreeSet::new();
    for (d, &touched) in touched_dofs.iter().enumerate() {
        if !touched {
            fixed_set.insert(d);
        }
    }
    if !cfg.isothermal_labels.is_empty() {
        for d in t_dof_map.boundary_dofs(&disc, &cfg.isothermal_labels) {
            fixed_set.insert(d);
        }
    }
    if is_axisym && m_az.abs() > 0.0 {
        let coords = t_dof_map.dof_coordinates(&disc);
        for d in 0..n_tdof {
            if coords[d * dim].abs() <= 1.0e-12 * char_len {
                fixed_set.insert(d);
            }
        }
    }

    let free: Vec<usize> = (0..n_tdof).filter(|d| !fixed_set.contains(d)).collect();
    let n_free_dofs = free.len();
    let mut theta = vec![C64::ZERO; n_tdof];
    let algebraic_residual = if n_free_dofs > 0 {
        let rhs_f: Vec<C64> = free.iter().map(|&d| rhs[d]).collect();
        let rhs_norm = rhs_f.iter().map(|z| z.norm_sqr()).sum::<f64>().sqrt();
        if rhs_norm > 0.0 {
            let aff = a_mat.submatrix(&free, &free);
            let solver = DirectSolver::<C64>::new(&aff, false).map_err(Error::from_kernel)?;
            let (theta_f, chk) = solver.try_solve_checked(&aff, &rhs_f).map_err(Error::from_kernel)?;
            for (i, &d) in free.iter().enumerate() {
                theta[d] = theta_f[i];
            }
            chk.algebraic_residual
        } else {
            0.0
        }
    } else {
        0.0
    };

    // Integrate entropy dissipation P_TED and complex thermoelastic work W_work per domain.
    let mut p_by_dom: BTreeMap<i32, f64> = BTreeMap::new();
    let mut w_work_total = C64::ZERO;
    let mut max_dt_by_dom: BTreeMap<i32, f64> = BTreeMap::new();
    let mut dt2_vol_by_dom: BTreeMap<i32, f64> = BTreeMap::new();
    let mut max_delta_t_k = 0.0_f64;

    for (ci, &active) in cell_active.iter().enumerate() {
        if !active {
            continue;
        }
        let lbl = disc.cell_labels[ci];
        let (ref dp, _, ref beta_eff) = dom_data[&lbl];
        let ct = disc.cell_type(ci);
        let iso = IsoparametricCell::from_mesh(&disc, ci);
        let deg = if iso.curved || is_axisym { (2 * max_ord + 4).max(8) } else { (2 * max_ord + 2).max(4) };
        let rule = quad_rule_mixed(ct, deg);

        let u_cloc = lagrange_nloc(ct, u_space);
        let t_dofs = t_dof_map.cell_dofs(ci);

        let mut p_cell = 0.0_f64;
        let mut cell_max_dt = 0.0_f64;
        let mut cell_dt2 = 0.0_f64;

        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac = iso.eval_safe_into(xi, &mut sn, &mut sdn);
            if u_space == t_space {
                lagrange_shape_into(ct, t_space, xi, &mut t_sh, &mut t_dxi);
                u_sh.clear();
                u_sh.extend_from_slice(&t_sh);
                u_dxi.clear();
                u_dxi.extend_from_slice(&t_dxi);
            } else {
                lagrange_shape_into(ct, t_space, xi, &mut t_sh, &mut t_dxi);
                lagrange_shape_into(ct, u_space, xi, &mut u_sh, &mut u_dxi);
            }
            sn_dsh.resize(u_cloc, [0.0; 3]);
            for a in 0..u_cloc {
                sn_dsh[a] = jac.map_grad(u_dxi[a]);
            }

            let dvol = wq * jac.det.abs() * if is_axisym { 2.0 * PI * jac.x[0].max(0.0) } else { thickness_m };

            let mut th_val = C64::ZERO;
            let mut g_th = [C64::ZERO; 3];
            for (a, &gd) in t_dofs.iter().enumerate() {
                let tv = theta[gd];
                th_val += tv * t_sh[a];
                let g23 = jac.map_grad(t_dxi[a]);
                if dim == 3 {
                    g_th[0] += tv * g23[0];
                    g_th[1] += tv * g23[1];
                    g_th[2] += tv * g23[2];
                } else {
                    g_th[0] += tv * g23[0];
                    g_th[2] += tv * g23[1];
                }
            }
            if dim == 2 {
                if is_axisym && m_az != 0.0 && jac.x[0].abs() > 1.0e-15 * char_len {
                    g_th[1] = C64::new(0.0, -m_az / jac.x[0]) * th_val;
                } else if is_waveguide && q_wg != 0.0 {
                    g_th[1] = C64::new(0.0, -q_wg) * th_val;
                }
            }

            let mut g_k_g = 0.0_f64;
            for p in 0..3 {
                for q in 0..3 {
                    g_k_g += (g_th[p].conj() * dp.k[p][q] * g_th[q]).re;
                }
            }
            p_cell += dvol * 0.5 / temperature_k * g_k_g.max(0.0);

            let th_abs = th_val.norm();
            cell_max_dt = cell_max_dt.max(th_abs);
            cell_dt2 += dvol * (th_abs * th_abs);

            let eps = eval_strain(ci, jac.x, &u_sh, &sn_dsh, u_cloc);
            let mut beta_eps = C64::ZERO;
            for i in 0..6 {
                beta_eps += beta_eff[i] * eps[i];
            }
            w_work_total += beta_eps.conj() * th_val * dvol;
        }

        *p_by_dom.entry(lbl).or_insert(0.0) += p_cell;
        max_delta_t_k = max_delta_t_k.max(cell_max_dt);
        let cur_max = max_dt_by_dom.entry(lbl).or_insert(0.0);
        *cur_max = (*cur_max).max(cell_max_dt);
        *dt2_vol_by_dom.entry(lbl).or_insert(0.0) += cell_dt2;
    }

    let p_ted_w: f64 = p_by_dom.values().sum();
    let q_ted_inv = p_ted_w / (omega * u_el_total);
    // Below ~1e-25 is pure floating-point roundoff from zero volumetric strain (e.g. pure shear/torsion modes).
    let q_ted = (q_ted_inv > 1.0e-25 && (1.0 / q_ted_inv).is_finite()).then(|| 1.0 / q_ted_inv);
    let q_ted_inv_work = -w_work_total.im / (2.0 * u_el_total);
    let energy_balance_rel_err =
        if q_ted_inv > 0.0 { (q_ted_inv - q_ted_inv_work).abs() / q_ted_inv } else { q_ted_inv_work.abs() };
    let delta_f_over_f = -w_work_total.re / (4.0 * u_el_total);
    let f_shifted_hz = freq_hz * (1.0 + delta_f_over_f);
    let f_im_ted_hz = 0.5 * freq_hz * q_ted_inv;

    let mut domains = Vec::with_capacity(active_labels.len());
    for &lbl in &active_labels {
        let volume_m3 = vol_by_dom.get(&lbl).copied().unwrap_or(0.0);
        let elastic_energy_j = u_el_by_dom.get(&lbl).copied().unwrap_or(0.0);
        let dissipated_power_w = p_by_dom.get(&lbl).copied().unwrap_or(0.0);
        let max_dt = max_dt_by_dom.get(&lbl).copied().unwrap_or(0.0);
        let dt2 = dt2_vol_by_dom.get(&lbl).copied().unwrap_or(0.0);
        let delta_t_rms_k = if volume_m3 > 0.0 { (dt2 / volume_m3).sqrt() } else { 0.0 };
        domains.push(DomainThermoelasticLoss {
            label: lbl,
            name: cfg.resolve_name(lbl),
            volume_m3,
            elastic_energy_j,
            energy_participation: elastic_energy_j / u_el_total,
            dissipated_power_w,
            q_ted_inv_contribution: dissipated_power_w / (omega * u_el_total),
            max_delta_t_k: max_dt,
            delta_t_rms_k,
        });
    }

    Ok(ThermoelasticQReport {
        solution: sol_idx,
        freq_hz,
        omega_rad_s: omega,
        temperature_k,
        axisymmetric: is_axisym,
        waveguide: is_waveguide,
        plane_stress,
        azimuthal_order: m_az_opt,
        wavevector_rad_m: q_wg_opt,
        u_el_j: u_el_total,
        p_ted_w,
        q_ted_inv,
        q_ted,
        q_ted_inv_work,
        energy_balance_rel_err,
        delta_f_over_f,
        f_shifted_hz,
        f_im_ted_hz,
        max_delta_t_k,
        algebraic_residual,
        n_free_dofs,
        domains,
    })
}

/// Zener / Lifshitz-Roukes thermoelastic damping analysis behind the [`Analysis`] trait (`id: "thermoelastic_q"`).
pub struct ThermoelasticQAnalysis;

impl Analysis for ThermoelasticQAnalysis {
    fn id(&self) -> &'static str {
        "thermoelastic_q"
    }

    fn name(&self) -> &'static str {
        "Thermoelastic damping quality factor (Zener / Lifshitz-Roukes)"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        thermoelastic_q_applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        Ok(thermoelastic_q_with_params(mesh, result, &Value::Null)?.to_json())
    }

    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, params: &Value) -> Result<Value, Error> {
        Ok(thermoelastic_q_with_params(mesh, result, params)?.to_json())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
    use femcore::fields::CellFields;
    use femcore::mesh::cells::{CellMesh, CellType};
    use nyx_physics::{cell_fields_of, Solution};

    fn lifshitz_roukes_2000(xi_tilde: f64, delta_e: f64) -> (f64, f64) {
        // Lifshitz & Roukes, PRB 61, 5600 (2000), Eqs. (17) & (19)
        //Note: for large xi_tilde, divide by cosh + cos safely via tanh/exp
        let ratio_loss =
            if xi_tilde > 40.0 { 1.0 } else { (xi_tilde.sinh() + xi_tilde.sin()) / (xi_tilde.cosh() + xi_tilde.cos()) };
        let ratio_shift =
            if xi_tilde > 40.0 { 1.0 } else { (xi_tilde.sinh() - xi_tilde.sin()) / (xi_tilde.cosh() + xi_tilde.cos()) };
        let q_inv = delta_e * (6.0 / (xi_tilde * xi_tilde) - 6.0 / (xi_tilde * xi_tilde * xi_tilde) * ratio_loss);
        let df_over_f = 0.5 * delta_e * (1.0 - 6.0 / (xi_tilde * xi_tilde * xi_tilde) * ratio_shift);
        (q_inv, df_over_f)
    }

    #[test]
    fn lifshitz_roukes_flexural_beam_matches_analytical_across_regimes() {
        // Pure-bending Euler-Bernoulli / plane-stress beam kinematics:
        // u_x(x, z) = -kappa * x * z
        // u_z(x, z) = 0.5 * kappa * (x^2 + nu * z^2)
        // Exact plane-stress strain: eps_xx = -kappa * z, eps_zz = -nu * eps_xx = +nu * kappa * z, gamma_xz = 0!
        let length = 100.0e-6_f64;
        let height = 10.0e-6_f64;
        let e_pa = 130.0e9_f64;
        let nu = 0.28_f64;
        let rho = 2329.0_f64;
        let cp = 700.0_f64;
        let k = 148.0_f64;
        let alpha = 2.6e-6_f64;
        let t0 = 300.0_f64;
        let kappa = 1.0_f64;

        let nx = 6usize;
        let nz = 16usize;
        let mut cm = CellMesh::<2>::new();
        for j in 0..=nz {
            let z = -0.5 * height + height * (j as f64) / (nz as f64);
            for i in 0..=nx {
                let x = length * (i as f64) / (nx as f64);
                cm.points.push([x, z]);
            }
        }
        let vid = |i: usize, j: usize| (j * (nx + 1) + i) as u32;
        for j in 0..nz {
            for i in 0..nx {
                cm.push_cell(CellType::Quad, &[vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)], 1);
            }
        }

        let disc = femcore::mesh::mixed::MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let space = LagrangeSpace::Order2Serendipity;
        let dof_map = MixedLagrangeDofMap::new(&disc, space);
        let coords = dof_map.dof_coordinates(&disc);
        let stride = disc.max_lagrange_nloc(space);

        let mut ux_cell = vec![0.0_f64; disc.n_cells() * stride];
        let mut uz_cell = vec![0.0_f64; disc.n_cells() * stride];
        for c in 0..disc.n_cells() {
            let cdofs = dof_map.cell_dofs(c);
            for (ln, &gd) in cdofs.iter().enumerate() {
                let x = coords[gd * 2];
                let z = coords[gd * 2 + 1];
                ux_cell[c * stride + ln] = -kappa * x * z;
                uz_cell[c * stride + ln] = 0.5 * kappa * (x * x + nu * z * z);
            }
        }
        let mut cf = CellFields::new_mixed(&disc, 2);
        cf.push_complex("ux", "a.u.", ux_cell, vec![0.0; disc.n_cells() * stride]);
        cf.push_complex("uz", "a.u.", uz_cell, vec![0.0; disc.n_cells() * stride]);
        let cell_fields = cell_fields_of(&cf);

        let chi = k / (rho * cp);
        let delta_e = e_pa * alpha * alpha * t0 / (rho * cp);
        let mesh = Mesh::D2(cm);

        for &xi_t in &[0.5_f64, PI / 2.0_f64.sqrt(), 5.0, 20.0] {
            let omega = 2.0 * chi * (xi_t / height).powi(2);
            let freq_hz = omega / (2.0 * PI);
            let res = SolveResult {
                physics: "sms".into(),
                study: "eigenfrequency".into(),
                order: 2,
                dim: 2,
                solutions: vec![Solution {
                    label: "mode 1".into(),
                    value: Some(freq_hz),
                    eigenvalue: Some([freq_hz, 0.0]),
                    cell_fields: cell_fields.clone(),
                    ..Default::default()
                }],
                ..Default::default()
            };
            assert!(ThermoelasticQAnalysis.applies_to(&res));

            let rep = thermoelastic_q_with_params(
                &mesh,
                &res,
                &json!({
                    "temperature_k": t0,
                    "plane": "stress",
                    "k": k,
                    "rho": rho,
                    "Cp": cp,
                    "alpha": alpha,
                    "e_pa": e_pa,
                    "nu": nu,
                }),
            )
            .unwrap();

            let (want_q_inv, want_df) = lifshitz_roukes_2000(xi_t, delta_e);
            let rel_q = (rep.q_ted_inv - want_q_inv).abs() / want_q_inv;
            let rel_df = if want_df > 1e-10 { (rep.delta_f_over_f - want_df).abs() / want_df } else { 0.0 };
            assert!(
                rel_q < 1.0e-3,
                "xi_tilde={xi_t}: got Q^-1={} vs LR={}, rel={rel_q:.3e}",
                rep.q_ted_inv,
                want_q_inv
            );
            assert!(
                rel_df < 1.0e-3,
                "xi_tilde={xi_t}: got df/f={} vs LR={}, rel={rel_df:.3e}",
                rep.delta_f_over_f,
                want_df
            );
            assert!(
                rep.energy_balance_rel_err < 1.0e-10,
                "xi_tilde={xi_t}: energy_balance_rel_err={}",
                rep.energy_balance_rel_err
            );
            assert!(rep.algebraic_residual < 1.0e-12);
        }

        // High-frequency adiabatic limit check: xi_tilde = 60 => df/f -> +0.5 * Delta_E
        let omega_ad = 2.0 * chi * (60.0 / height).powi(2);
        let res_ad = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            order: 2,
            dim: 2,
            solutions: vec![Solution {
                label: "adiabatic".into(),
                value: Some(omega_ad / (2.0 * PI)),
                eigenvalue: Some([omega_ad / (2.0 * PI), 0.0]),
                cell_fields,
                ..Default::default()
            }],
            ..Default::default()
        };
        let rep_ad = thermoelastic_q_with_params(
            &mesh,
            &res_ad,
            &json!({
                "temperature_k": t0,
                "plane": "stress",
                "k": k,
                "rho": rho,
                "Cp": cp,
                "alpha": alpha,
                "e_pa": e_pa,
                "nu": nu,
            }),
        )
        .unwrap();
        let rel_ad = (rep_ad.delta_f_over_f - 0.5 * delta_e).abs() / (0.5 * delta_e);
        assert!(rel_ad < 5.0e-3, "adiabatic df/f={} vs 0.5*Delta_E={}", rep_ad.delta_f_over_f, 0.5 * delta_e);
    }

    #[test]
    fn pure_shear_mode_yields_null_q_ted_and_isothermal_boundary_preserves_energy_balance() {
        // Pure shear displacement (u_x = z, u_z = x) has zero trace (tr(eps) = 0), so zero TED: q_ted == None
        let mut cm = CellMesh::<2>::new();
        for j in 0..=4 {
            for i in 0..=4 {
                cm.points.push([0.1 * (i as f64) / 4.0, 0.1 * (j as f64) / 4.0]);
            }
        }
        let vid = |i: usize, j: usize| (j * 5 + i) as u32;
        for j in 0..4 {
            for i in 0..4 {
                cm.push_cell(CellType::Quad, &[vid(i, j), vid(i + 1, j), vid(i + 1, j + 1), vid(i, j + 1)], 1);
            }
        }
        // Label outer boundary facets on x = 0.1 as facet label 2
        for j in 0..4 {
            cm.push_facet(&[vid(4, j), vid(4, j + 1)], 2);
        }
        let disc = femcore::mesh::mixed::MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let space = LagrangeSpace::Order1;
        let dof_map = MixedLagrangeDofMap::new(&disc, space);
        let coords = dof_map.dof_coordinates(&disc);
        let stride = disc.max_lagrange_nloc(space);

        // 1) Pure shear (ux = z, uz = x) => q_ted == None
        let mut ux_shear = vec![0.0; disc.n_cells() * stride];
        let mut uz_shear = vec![0.0; disc.n_cells() * stride];
        // 2) Uniform radial-like dilation (ux = x, uz = z) + isothermal boundary => finite Q_TED & energy balance
        let mut ux_dil = vec![0.0; disc.n_cells() * stride];
        let mut uz_dil = vec![0.0; disc.n_cells() * stride];
        for c in 0..disc.n_cells() {
            for (ln, &gd) in dof_map.cell_dofs(c).iter().enumerate() {
                let (x, z) = (coords[gd * 2], coords[gd * 2 + 1]);
                ux_shear[c * stride + ln] = z;
                uz_shear[c * stride + ln] = x;
                ux_dil[c * stride + ln] = x;
                uz_dil[c * stride + ln] = z;
            }
        }
        let mut cf_shear = CellFields::new_mixed(&disc, 1);
        cf_shear.push_complex("ux", "a.u.", ux_shear, vec![0.0; disc.n_cells() * stride]);
        cf_shear.push_complex("uz", "a.u.", uz_shear, vec![0.0; disc.n_cells() * stride]);
        let res_shear = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            order: 1,
            dim: 2,
            solutions: vec![Solution {
                label: "shear".into(),
                value: Some(1.0e4),
                eigenvalue: Some([1.0e4, 0.0]),
                cell_fields: cell_fields_of(&cf_shear),
                ..Default::default()
            }],
            ..Default::default()
        };
        let mesh = Mesh::D2(cm);
        let base_mat = json!({
            "temperature_k": 300.0,
            "plane": "stress",
            "k": 148.0,
            "rho": 2329.0,
            "Cp": 700.0,
            "alpha": 2.6e-6,
            "e_pa": 130e9,
            "nu": 0.28,
            "boundary_names": { "2": "clamp" },
            "isothermal_boundaries": ["clamp"],
        });
        let rep_shear = thermoelastic_q_with_params(&mesh, &res_shear, &base_mat).unwrap();
        assert!(rep_shear.q_ted_inv < 1.0e-30, "unexpected non-zero Q^-1 on pure shear: {}", rep_shear.q_ted_inv);
        assert_eq!(rep_shear.q_ted, None);
        let rep_shear_json = rep_shear.to_json();
        assert_eq!(rep_shear_json["q_ted"], Value::Null);

        let mut cf_dil = CellFields::new_mixed(&disc, 1);
        cf_dil.push_complex("ux", "a.u.", ux_dil, vec![0.0; disc.n_cells() * stride]);
        cf_dil.push_complex("uz", "a.u.", uz_dil, vec![0.0; disc.n_cells() * stride]);
        let res_dil = SolveResult {
            physics: "sms".into(),
            study: "eigenfrequency".into(),
            order: 1,
            dim: 2,
            solutions: vec![Solution {
                label: "dilation".into(),
                value: Some(1.0e4),
                eigenvalue: Some([1.0e4, 0.0]),
                cell_fields: cell_fields_of(&cf_dil),
                ..Default::default()
            }],
            ..Default::default()
        };
        let rep_dil = thermoelastic_q_with_params(&mesh, &res_dil, &base_mat).unwrap();
        assert!(rep_dil.q_ted.unwrap().is_finite() && rep_dil.q_ted.unwrap() > 0.0);
        assert!(
            rep_dil.energy_balance_rel_err < 1.0e-11,
            "isothermal BC broke discrete energy balance: {}",
            rep_dil.energy_balance_rel_err
        );
    }
}
