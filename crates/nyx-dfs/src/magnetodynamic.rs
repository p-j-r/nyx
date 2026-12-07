// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Time-harmonic magnetodynamic / eddy-current & skin-effect solver (`magnetodynamic` and
//! `axisymmetric_magnetodynamic`, `e^{+j omega t}` convention):
//!
//! * 2D Planar (`A_y` out-of-plane vector potential, `B = curl(A_y y_hat)`):
//!   `-div(nu grad A_y) + j omega sigma(T) A_y = J_{s,y}`, supporting massive coils with
//!   multi-coil complex impedance matrix `Z'(f) = Y'(f)^{-1}` (Ohm/m), stranded coils,
//!   `current_terminal`, tangential `magnetic_field`, `far_field`, `london_sheet`, and `ground`.
//! * 2D Axisymmetric (`A_phi` azimuthal vector potential, `B_r = -dA_phi/dz`, `B_z = dA_phi/dr + A_phi/r`):
//!   `curl(nu curl(A_phi phi_hat)) + j omega sigma(T) A_phi phi_hat = J_{s,phi} phi_hat` with
//!   automatic `A_phi = 0` on `r = 0`, complex loop impedance matrix `Z(f)` (Ohm), and `Q_joule`.
//! * 3D `A`-`psi` (`Nedelec` `A` in `H(curl)` + conducting-domain P1 `psi = V / (j omega)`):
//!   coupled symmetric complex `A`-`psi` block solve (and decoupled DC `f = 0` limit), supporting
//!   `voltage`/`potential`, `current_density`/`current_terminal`, `ground`, and `magnetic_field`.

use crate::common::{
    assemble_farfield_robin_mixed, assemble_mass_mixed_weighted, axi_weight, boundary_measure_mixed,
    build_facet_to_cell_mixed, cell_values_at_nodes_mixed, cell_values_mixed, check_bcs_active_mixed,
    check_domain_labels_mixed, components, farfield_centroid_mixed, minmax, validate_axisymmetric_mixed,
    validate_curved_tets_mixed,
};
use crate::complex_scalar::{
    assemble_complex_boundary_load_fn_mixed, assemble_complex_boundary_load_mixed,
    assemble_complex_boundary_mass_mixed, assemble_complex_helmholtz_mixed, assemble_parallel_complex,
    orient_outward_normal, solve_complex_direct_checked,
};
use crate::diag::{solve_spd_direct_checked, DfsDiag};
use crate::magneto::MU0;
use crate::problem::{Bc, BcKind, Problem, Study};
use femcore::edge_mixed::{eval_cell_basis_3d, NedEvalScratch, NedMixed};
use femcore::farfield::FarFieldPermittivity;
use femcore::fem::assemble_parallel;
use femcore::fem_mixed::{
    eval_facet_jacobian, facet_lagrange_shape, facet_rule_mixed, lagrange_ref_nodes, lagrange_shape_into,
    quad_rule_mixed, IsoparametricCell, LagrangeSpace, MixedLagrangeDofMap,
};
use femcore::fields::CellFields;
use femcore::linalg::driver::DirectSolver;
use femcore::linalg::scalar::{Scalar, C64};
use femcore::material::{self, M3};
use femcore::mesh::mixed::MixedDiscretisation;
use nyx_physics::{
    cell_fields_of, cell_fields_of_with_order, discretise_mixed, Discretisation, Field, InductanceMatrixData, Mesh,
    Scalar as NyxScalar, Solution, SolveResult,
};
use serde_json::json;
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::PI;
use std::time::Instant;

#[inline]
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn solve_dense_complex_linear(n: usize, a: &[Vec<C64>], rhs_cols: &[Vec<C64>]) -> Result<Vec<Vec<C64>>, String> {
    if n == 0 {
        return Ok(Vec::new());
    }
    let nrhs = rhs_cols.len();
    let mut m: Vec<Vec<C64>> = (0..n)
        .map(|i| {
            let mut row = Vec::with_capacity(n + nrhs);
            row.extend_from_slice(&a[i]);
            for rhs in rhs_cols {
                row.push(rhs[i]);
            }
            row
        })
        .collect();

    for col in 0..n {
        let mut piv_row = col;
        let mut piv_val = m[col][col].norm();
        for r in (col + 1)..n {
            let v = m[r][col].norm();
            if v > piv_val {
                piv_val = v;
                piv_row = r;
            }
        }
        if !piv_val.is_finite() || piv_val <= 1e-30 {
            return Err(format!("singular complex coil admittance matrix at pivot {col} (|diag| = {piv_val:.3e})"));
        }
        if piv_row != col {
            m.swap(col, piv_row);
        }
        let inv_piv = C64::ONE / m[col][col];
        for c in col..(n + nrhs) {
            m[col][c] *= inv_piv;
        }
        let piv_slice = m[col].clone();
        for r in 0..n {
            if r == col {
                continue;
            }
            let factor = m[r][col];
            if factor == C64::ZERO {
                continue;
            }
            for c in col..(n + nrhs) {
                m[r][c] -= factor * piv_slice[c];
            }
        }
    }

    Ok((0..nrhs).map(|k| (0..n).map(|r| m[r][n + k]).collect()).collect())
}

fn invert_dense_complex(n: usize, a: &[Vec<C64>]) -> Result<Vec<Vec<C64>>, String> {
    let eye: Vec<Vec<C64>> = (0..n)
        .map(|k| {
            let mut e = vec![C64::ZERO; n];
            e[k] = C64::ONE;
            e
        })
        .collect();
    let cols = solve_dense_complex_linear(n, a, &eye)?;
    Ok((0..n).map(|r| (0..n).map(|c| cols[c][r]).collect()).collect())
}

fn base_sigma_tensors_mixed(mesh: &MixedDiscretisation, spec: &Problem) -> Result<Vec<M3>, String> {
    let mut by_domain = BTreeMap::<i32, M3>::new();
    for d in mesh.domain_labels() {
        let t = match spec.materials.aniso.get(&d).and_then(|a| a.electrical_conductivity.as_ref()) {
            Some(ten) => material::tensor_global(ten, spec.materials.aniso[&d].euler_deg),
            None => {
                let s = spec.materials.get(d, "sigma").unwrap_or(0.0);
                if !s.is_finite() || s < 0.0 {
                    return Err(format!("domain {d} has invalid electrical conductivity sigma = {s} (must be >= 0)"));
                }
                material::iso_tensor(s)
            }
        };
        by_domain.insert(d, t);
    }
    Ok(mesh.cell_labels.iter().map(|l| by_domain[l]).collect())
}

struct SigmaEval<'a> {
    base: Vec<M3>,
    spec: &'a Problem,
    tcn: Option<&'a [f64]>,
    stride: usize,
    t_mixed: Option<Vec<f64>>,
    has_temp_sigma: bool,
}

impl<'a> SigmaEval<'a> {
    fn new(mesh: &MixedDiscretisation, dof_map: &MixedLagrangeDofMap, spec: &'a Problem) -> Result<Self, String> {
        let base = base_sigma_tensors_mixed(mesh, spec)?;
        let stride = mesh.max_lagrange_nloc(dof_map.space);
        let tcn = spec
            .temperature_cell_nodes
            .as_deref()
            .filter(|cv| !spec.sigma_curves.is_empty() && cv.len() == mesh.n_cells() * stride);
        let has_temp_sigma = !spec.sigma_curves.is_empty() && (spec.temperature_field.is_some() || tcn.is_some());
        let tf = spec.temperature_field.as_deref().unwrap_or(&[]);
        let t_mixed = (has_temp_sigma && tcn.is_none()).then(|| {
            let nv = mesh.n_points();
            if tf.len() == dof_map.n_dofs {
                tf.to_vec()
            } else if tf.len() >= nv {
                let mut tm = vec![293.15; dof_map.n_dofs];
                tm[..nv].copy_from_slice(&tf[..nv]);
                for (e, &(a, b)) in mesh.edges.iter().enumerate() {
                    if nv + e < tm.len() {
                        tm[nv + e] = 0.5 * (tf[a as usize] + tf[b as usize]);
                    }
                }
                tm
            } else {
                vec![tf.first().copied().unwrap_or(293.15); dof_map.n_dofs]
            }
        });
        Ok(Self { base, spec, tcn, stride, t_mixed, has_temp_sigma })
    }

    #[inline]
    fn temp_at_quad(&self, c: usize, cdofs: &[usize], vals: &[f64]) -> Option<f64> {
        if !self.has_temp_sigma {
            return None;
        }
        let nloc = cdofs.len();
        if let Some(cv) = self.tcn {
            let row = &cv[c * self.stride..(c + 1) * self.stride];
            Some(vals[..nloc].iter().zip(&row[..nloc]).map(|(&na, &tv)| na * tv).sum())
        } else {
            self.t_mixed.as_ref().map(|tm| vals[..nloc].iter().zip(cdofs).map(|(&na, &gd)| na * tm[gd]).sum())
        }
    }

    #[inline]
    fn tensor_at(&self, mesh: &MixedDiscretisation, c: usize, temp_k: Option<f64>) -> M3 {
        let dom = mesh.cell_labels[c];
        match (temp_k, self.spec.sigma_curves.get(&dom)) {
            (Some(tk), Some((curve, euler))) => curve.eval_matrix_global(tk, *euler),
            _ => self.base[c],
        }
    }

    #[inline]
    fn out_of_plane_2d(&self, mesh: &MixedDiscretisation, c: usize, axisymmetric: bool, temp_k: Option<f64>) -> f64 {
        let t = self.tensor_at(mesh, c, temp_k);
        let val = if axisymmetric { 0.5 * (t[0][0] + t[1][1]) } else { t[1][1] };
        val.max(0.0)
    }

    fn cell_midpoint_out_of_plane_2d(
        &self,
        mesh: &MixedDiscretisation,
        dof_map: &MixedLagrangeDofMap,
        axisymmetric: bool,
    ) -> Vec<f64> {
        (0..mesh.n_cells())
            .map(|c| {
                let dom = mesh.cell_labels[c];
                if !self.has_temp_sigma || !self.spec.sigma_curves.contains_key(&dom) {
                    return self.out_of_plane_2d(mesh, c, axisymmetric, None);
                }
                let cdofs = dof_map.cell_dofs(c);
                let nloc = cdofs.len();
                let tk_mid = if let Some(cv) = self.tcn {
                    let row = &cv[c * self.stride..(c + 1) * self.stride];
                    Some(row[..nloc].iter().sum::<f64>() / (nloc.max(1) as f64))
                } else {
                    self.t_mixed
                        .as_ref()
                        .map(|tm| cdofs.iter().map(|&d| tm[d]).sum::<f64>() / (cdofs.len().max(1) as f64))
                };
                self.out_of_plane_2d(mesh, c, axisymmetric, tk_mid)
            })
            .collect()
    }
}

#[derive(Clone, Debug)]
struct CoilGroup {
    name: String,
    domains: Vec<i32>,
    current: f64,
    turns: usize,
    stranded: bool,
}

#[derive(Clone, Debug)]
struct BoundaryCurrentTerminal {
    labels: Vec<i32>,
    current: f64,
    direction: [f64; 3],
}

type FarFieldSpec = (Vec<i32>, usize, f64, Option<[f64; 3]>);

#[derive(Clone, Debug)]
struct MagnetodynamicBcs {
    coils: Vec<CoilGroup>,
    current_terminals: Vec<BoundaryCurrentTerminal>,
    h_bcs: Vec<(Vec<i32>, [f64; 3])>,
    sheet_lk: BTreeMap<i32, f64>,
    voltage_vals: BTreeMap<i32, f64>,
    current_densities: Vec<(Vec<i32>, f64)>,
    ground_labels: Vec<i32>,
    far_fields: Vec<FarFieldSpec>,
}

fn collect_magnetodynamic_bcs(mesh: &MixedDiscretisation, spec: &Problem) -> Result<MagnetodynamicBcs, String> {
    let non_coil_bcs: Vec<Bc> = spec.bcs.iter().filter(|b| !matches!(b.kind, BcKind::Coil { .. })).cloned().collect();
    check_bcs_active_mixed(mesh, &non_coil_bcs, &[])?;
    check_domain_labels_mixed(
        mesh,
        spec.bcs.iter().filter(|b| matches!(b.kind, BcKind::Coil { .. })).flat_map(|b| b.labels.iter().copied()),
    )?;

    let mut out = MagnetodynamicBcs {
        coils: Vec::new(),
        current_terminals: Vec::new(),
        h_bcs: Vec::new(),
        sheet_lk: BTreeMap::new(),
        voltage_vals: BTreeMap::new(),
        current_densities: Vec::new(),
        ground_labels: Vec::new(),
        far_fields: Vec::new(),
    };

    for bc in &spec.bcs {
        match &bc.kind {
            BcKind::Coil { name, current, turns, stranded } => {
                let nm = name.trim();
                if nm.is_empty() {
                    return Err("coil condition requires a non-empty 'name'".into());
                }
                if bc.labels.is_empty() {
                    return Err(format!("coil '{nm}' matched no mesh domains"));
                }
                if let Some(ex) = out.coils.iter_mut().find(|c| c.name == nm) {
                    if ex.stranded != *stranded || ex.turns != *turns {
                        return Err(format!("coil '{nm}' has inconsistent 'stranded' or 'turns' settings"));
                    }
                    for &d in &bc.labels {
                        if !ex.domains.contains(&d) {
                            ex.domains.push(d);
                        }
                    }
                } else {
                    out.coils.push(CoilGroup {
                        name: nm.to_string(),
                        domains: bc.labels.clone(),
                        current: *current,
                        turns: *turns,
                        stranded: *stranded,
                    });
                }
            }
            BcKind::CurrentTerminal { current, direction, .. } => {
                out.current_terminals.push(BoundaryCurrentTerminal {
                    labels: bc.labels.clone(),
                    current: *current,
                    direction: *direction,
                });
            }
            BcKind::FluxLoop { name, .. } => {
                return Err(format!(
                    "flux_loop '{name}' is for magnetostatic London loops; in magnetodynamics use 'coil', 'current_terminal', 'voltage'/'current_density', or 'magnetic_field'"
                ));
            }
            BcKind::MagneticField { h } => {
                out.h_bcs.push((bc.labels.clone(), *h));
            }
            BcKind::LondonSheet { l_k_sq } => {
                for &lab in &bc.labels {
                    out.sheet_lk.insert(lab, *l_k_sq);
                }
            }
            BcKind::Voltage(v) | BcKind::Potential(v) => {
                for &lab in &bc.labels {
                    out.voltage_vals.insert(lab, *v);
                }
            }
            BcKind::CurrentDensity(jn) => {
                out.current_densities.push((bc.labels.clone(), *jn));
            }
            BcKind::Ground => {
                for &lab in &bc.labels {
                    if !out.ground_labels.contains(&lab) {
                        out.ground_labels.push(lab);
                    }
                }
            }
            BcKind::FarField { order, decay_power, center } => {
                out.far_fields.push((bc.labels.clone(), *order, *decay_power, *center));
            }
            other => {
                return Err(format!("'{}' is not a magnetodynamics boundary condition", other.name()));
            }
        }
    }
    Ok(out)
}

#[allow(clippy::too_many_arguments)]
fn push_impedance_outputs(
    scalars: &mut Vec<(String, NyxScalar)>,
    names: &[String],
    z_mat: &[Vec<C64>],
    r_dc_vec: &[f64],
    l_dc_mat: &[Vec<f64>],
    currents: &[f64],
    freq: f64,
    omega: f64,
    formulation: &str,
    z_unit: &str,
    l_unit: &str,
) {
    let m = names.len();
    if m == 0 {
        return;
    }
    let mut l_mat = vec![vec![0.0_f64; m]; m];
    let mut r_ac_vec = vec![0.0_f64; m];
    let mut ratio_vec = vec![1.0_f64; m];
    for i in 0..m {
        r_ac_vec[i] = z_mat[i][i].re;
        ratio_vec[i] = if r_dc_vec[i] > 0.0 { r_ac_vec[i] / r_dc_vec[i] } else { 1.0 };
        for j in 0..m {
            l_mat[i][j] = if omega > 0.0 { z_mat[i][j].im / omega } else { l_dc_mat[i][j] };
        }
    }
    let mut p_ac_sum = 0.0_f64;
    let mut p_dc_sum = 0.0_f64;
    for i in 0..m {
        let mut v_i = C64::ZERO;
        for j in 0..m {
            v_i += z_mat[i][j] * currents[j];
        }
        p_ac_sum += 0.5 * (v_i.re * currents[i]);
        p_dc_sum += 0.5 * r_dc_vec[i] * currents[i] * currents[i];
    }
    let r_dc_tot: f64 = r_dc_vec.iter().sum();
    let ratio_tot = if p_dc_sum > 0.0 { p_ac_sum / p_dc_sum } else { 1.0 };
    // Push aggregate keys before per-coil keys because SolveResult::scalar matches by starts_with().
    scalars.push(("R_ac_over_R_dc".into(), NyxScalar::Num(ratio_tot)));
    scalars.push((format!("R_dc_total ({z_unit})"), NyxScalar::Num(r_dc_tot)));
    if m == 1 {
        scalars.push((format!("R_ac ({z_unit})"), NyxScalar::Num(r_ac_vec[0])));
        scalars.push((format!("R_dc ({z_unit})"), NyxScalar::Num(r_dc_vec[0])));
        scalars.push((format!("L ({l_unit})"), NyxScalar::Num(l_mat[0][0])));
    }
    for i in 0..m {
        scalars.push((format!("R_ac_{} ({z_unit})", names[i]), NyxScalar::Num(r_ac_vec[i])));
        scalars.push((format!("R_dc_{} ({z_unit})", names[i]), NyxScalar::Num(r_dc_vec[i])));
        scalars.push((format!("R_ac_over_R_dc_{}", names[i]), NyxScalar::Num(ratio_vec[i])));
        scalars.push((format!("L_{} ({l_unit})", names[i]), NyxScalar::Num(l_mat[i][i])));
    }

    let ind = InductanceMatrixData {
        terminals: names.to_vec(),
        inductance_matrix_h: l_mat,
        formulation: formulation.to_string(),
    };
    scalars.push(ind.scalar());

    let z_re: Vec<Vec<f64>> = z_mat.iter().map(|r| r.iter().map(|z| z.re).collect()).collect();
    let z_im: Vec<Vec<f64>> = z_mat.iter().map(|r| r.iter().map(|z| z.im).collect()).collect();
    let z_payload = json!({
        "terminals": names,
        "freq_hz": freq,
        "unit": z_unit,
        "inductance_unit": l_unit,
        "formulation": formulation,
        "z_re": z_re,
        "z_im": z_im,
        "r_ac": r_ac_vec,
        "r_dc": r_dc_vec,
        "r_ac_over_r_dc": ratio_vec,
        "r_ac_over_r_dc_total": ratio_tot,
    });
    scalars.push(("impedance_matrix_data".into(), NyxScalar::Text(z_payload.to_string())));
}

// ------------------------------------------------------------------ Path 1 & 2: 2D Planar & 2D Axisymmetric

fn solve_2d_magnetodynamic(
    mesh: &Mesh,
    mixed: &MixedDiscretisation,
    spec: &Problem,
    freq: f64,
    axisymmetric: bool,
) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    if axisymmetric {
        validate_axisymmetric_mixed(mixed)?;
    }
    let _ = mesh;
    let order = spec.order;
    let omega = 2.0 * PI * freq;
    let space = if order == 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
    let dof_map = MixedLagrangeDofMap::new(mixed, space);
    let n = dof_map.n_dofs;
    let nc = mixed.n_cells();

    let bcs = collect_magnetodynamic_bcs(mixed, spec)?;
    if !bcs.voltage_vals.is_empty() || !bcs.current_densities.is_empty() {
        return Err(
            "2D/axisymmetric magnetodynamics uses 'coil', 'current_terminal', or 'magnetic_field' excitations (3D uses 'voltage'/'current_density')"
                .into(),
        );
    }
    if bcs.coils.is_empty() && bcs.current_terminals.is_empty() && bcs.h_bcs.is_empty() {
        return Err(
            "magnetodynamics needs at least one 'coil', 'current_terminal', or 'magnetic_field' excitation".into()
        );
    }
    if axisymmetric && !bcs.far_fields.is_empty() {
        return Err("axisymmetric_magnetodynamic does not support 2D Cartesian 'far_field' boundaries".into());
    }

    let mu_r = cell_values_mixed(&spec.materials, mixed, "mu_r", Some(1.0))?;
    if mu_r.iter().any(|&m| !m.is_finite() || m <= 0.0) {
        return Err("material property 'mu_r' must be positive and finite".into());
    }
    let inv_mu: Vec<f64> = mu_r.iter().map(|&m| 1.0 / (MU0 * m)).collect();

    let sigma_eval = SigmaEval::new(mixed, &dof_map, spec)?;
    let sigma_cell = sigma_eval.cell_midpoint_out_of_plane_2d(mixed, &dof_map, axisymmetric);
    let omega_sigma: Vec<f64> = sigma_cell.iter().map(|&s| omega * s).collect();
    let zero_mass = vec![0.0_f64; nc];
    let any_pos_sigma = sigma_cell.iter().any(|&s| s > 0.0);

    // Massive vs stranded coils
    let mut massive_coils = Vec::new();
    let mut stranded_coils = Vec::new();
    for c in &bcs.coils {
        if c.stranded {
            stranded_coils.push(c.clone());
        } else {
            massive_coils.push(c.clone());
        }
    }
    for mc in &massive_coils {
        let has_sig =
            mixed.cell_labels.iter().enumerate().any(|(ci, lab)| mc.domains.contains(lab) && sigma_cell[ci] > 0.0);
        if !has_sig {
            return Err(format!(
                "massive coil '{}' requires positive electrical conductivity 'sigma' (> 0 S/m) on its domain(s)",
                mc.name
            ));
        }
    }

    let mut a = assemble_complex_helmholtz_mixed(
        mixed,
        &dof_map,
        None,
        &inv_mu,
        &zero_mass,
        &omega_sigma,
        axisymmetric,
        axisymmetric,
    );

    let mut ff_labels = BTreeSet::new();
    for (labs, _, _, _) in &bcs.far_fields {
        ff_labels.extend(labs.iter().copied());
    }
    let has_far_field = !bcs.far_fields.is_empty();
    let term_labels: BTreeSet<i32> = bcs.current_terminals.iter().flat_map(|t| t.labels.iter().copied()).collect();
    let ref_labels: Vec<i32> = term_labels.iter().copied().collect();
    let inv_mur_only: Vec<f64> = mu_r.iter().map(|&m| 1.0 / m).collect();
    for (labs, ff_order, decay_pow, center) in &bcs.far_fields {
        let ff_labs: Vec<i32> = labs.iter().copied().filter(|l| !bcs.ground_labels.contains(l)).collect();
        if !ff_labs.is_empty() {
            let c = center.unwrap_or_else(|| farfield_centroid_mixed(mixed, &ref_labels));
            let k_far = assemble_farfield_robin_mixed(
                mixed,
                &dof_map,
                &ff_labs,
                *ff_order,
                *decay_pow,
                c,
                1.0 / MU0,
                FarFieldPermittivity::Scalar(&inv_mur_only),
            );
            a = a.add_scaled(&k_far.to_complex(), C64::ONE);
        }
    }

    let mut ground_labels = bcs.ground_labels.clone();
    for (&lab, &lk) in &bcs.sheet_lk {
        if !term_labels.contains(&lab) {
            if lk > 0.0 {
                let m_sc = assemble_complex_boundary_mass_mixed(
                    mixed,
                    &dof_map,
                    &[lab],
                    C64::from_f64(1.0 / lk),
                    axisymmetric,
                );
                a = a.add_scaled(&m_sc, C64::ONE);
            } else if !ground_labels.contains(&lab) {
                ground_labels.push(lab);
            }
        }
    }

    let h_labels: BTreeSet<i32> = bcs.h_bcs.iter().flat_map(|(ls, _)| ls.iter().copied()).collect();
    let has_h_bc = !bcs.h_bcs.is_empty();
    if ground_labels.is_empty() && !has_far_field && (!has_h_bc || omega == 0.0 || !any_pos_sigma) {
        for f in 0..mixed.n_facets() {
            let lab = mixed.facet_labels[f];
            if mixed.exterior_facets[f]
                && !term_labels.contains(&lab)
                && !bcs.sheet_lk.contains_key(&lab)
                && !ff_labels.contains(&lab)
                && !h_labels.contains(&lab)
                && !ground_labels.contains(&lab)
            {
                ground_labels.push(lab);
            }
        }
    }

    let mut fixed_set: BTreeSet<usize> = dof_map.boundary_dofs(mixed, &ground_labels).into_iter().collect();
    if axisymmetric {
        // Exact axis symmetry condition A_phi(r = 0, z) = 0
        let coords = dof_map.dof_coordinates(mixed);
        for d in 0..n {
            if coords[d * 2].abs() <= 1e-12 {
                fixed_set.insert(d);
            }
        }
    }
    if fixed_set.is_empty() && !has_far_field && (omega == 0.0 || !any_pos_sigma) && n > 0 {
        fixed_set.insert(0);
    }
    let fixed: Vec<usize> = fixed_set.into_iter().collect();

    // Compute coil cross-sectional areas (for stranded J_s) and DC conductances G_dc
    let n_mc = massive_coils.len();
    let mut g_dc = vec![0.0_f64; n_mc];
    let mut massive_rhs: Vec<Vec<C64>> = (0..n_mc).map(|_| vec![C64::ZERO; n]).collect();
    let mut coil_domain_to_idx: BTreeMap<i32, usize> = BTreeMap::new();
    for (p, mc) in massive_coils.iter().enumerate() {
        for &d in &mc.domains {
            coil_domain_to_idx.insert(d, p);
        }
    }

    let mut stranded_area: BTreeMap<usize, f64> = BTreeMap::new();
    let mut stranded_domain_to_idx: BTreeMap<i32, usize> = BTreeMap::new();
    for (s_idx, sc) in stranded_coils.iter().enumerate() {
        for &d in &sc.domains {
            stranded_domain_to_idx.insert(d, s_idx);
        }
    }

    {
        let base_deg = 2 * dof_map.space.order();
        let mut vals = Vec::new();
        let mut dxi = Vec::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();
        for c in 0..nc {
            let dom = mixed.cell_labels[c];
            let mc_opt = coil_domain_to_idx.get(&dom).copied();
            let sc_opt = stranded_domain_to_idx.get(&dom).copied();
            if mc_opt.is_none() && sc_opt.is_none() {
                continue;
            }
            let ct = mixed.cell_type(c);
            let iso = IsoparametricCell::from_mesh(mixed, c);
            let deg = if iso.curved || axisymmetric { (base_deg + 4).max(8) } else { base_deg.max(4) };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(c);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
                let area_w = wq * jac_k.det.abs();
                if let Some(s_idx) = sc_opt {
                    *stranded_area.entry(s_idx).or_insert(0.0) += area_w;
                }
                if let Some(p) = mc_opt {
                    let tk = sigma_eval.temp_at_quad(c, cdofs, &vals);
                    let sig = sigma_eval.out_of_plane_2d(mixed, c, axisymmetric, tk);
                    if axisymmetric {
                        let r = jac_k.x[0].max(1e-30);
                        g_dc[p] += area_w * sig / (2.0 * PI * r);
                    } else {
                        g_dc[p] += area_w * sig;
                    }
                    // For both 2D planar and 2D axisym (2*pi*r cancels 1/(2*pi*r)), unit-V RHS is int sigma * phi_a dr dz
                    let rhs_w = area_w * sig;
                    for (a_idx, &gd) in cdofs.iter().enumerate() {
                        massive_rhs[p][gd] += C64::from_f64(rhs_w * vals[a_idx]);
                    }
                }
            }
        }
    }

    // Build external RHS (stranded coils + current_terminal + magnetic_field)
    let mut ext_rhs = vec![C64::ZERO; n];
    let mut has_ext_rhs = false;
    if !stranded_coils.is_empty() {
        let mut js_cell = vec![0.0_f64; nc];
        for (s_idx, sc) in stranded_coils.iter().enumerate() {
            let area = stranded_area.get(&s_idx).copied().unwrap_or(0.0);
            if area <= 0.0 {
                return Err(format!("stranded coil '{}' has zero cross-sectional area", sc.name));
            }
            let j_s = (sc.turns as f64) * sc.current / area;
            for c in 0..nc {
                if sc.domains.contains(&mixed.cell_labels[c]) {
                    js_cell[c] = j_s;
                }
            }
        }
        let b_str = crate::complex_scalar::assemble_complex_source_mixed(
            mixed,
            &dof_map,
            &js_cell,
            &vec![0.0; nc],
            axisymmetric,
        );
        for (dst, &src) in ext_rhs.iter_mut().zip(&b_str) {
            if src != C64::ZERO {
                has_ext_rhs = true;
                *dst += src;
            }
        }
    }
    for ct in &bcs.current_terminals {
        let width = boundary_measure_mixed(mixed, &ct.labels);
        if width <= 0.0 {
            return Err("current_terminal has zero boundary measure".into());
        }
        let j_surf = C64::from_f64(ct.current / width);
        let b_ct = assemble_complex_boundary_load_mixed(mixed, &dof_map, &ct.labels, j_surf, axisymmetric);
        for (dst, &src) in ext_rhs.iter_mut().zip(&b_ct) {
            if src != C64::ZERO {
                has_ext_rhs = true;
                *dst += src;
            }
        }
    }
    for (labs, h0) in &bcs.h_bcs {
        let b_h = assemble_complex_boundary_load_fn_mixed(
            mixed,
            &dof_map,
            labs,
            |_x, n_out| C64::from_f64(h0[2] * n_out[0] - h0[0] * n_out[1]),
            axisymmetric,
        );
        for (dst, &src) in ext_rhs.iter_mut().zip(&b_h) {
            if src != C64::ZERO {
                has_ext_rhs = true;
                *dst += src;
            }
        }
    }

    // Assemble all RHS columns into ONE complex direct solve
    let mut all_rhs = massive_rhs;
    let ext_col = if has_ext_rhs || all_rhs.is_empty() {
        let idx = all_rhs.len();
        all_rhs.push(ext_rhs);
        Some(idx)
    } else {
        None
    };
    let fixed_zeros = vec![vec![C64::ZERO; fixed.len()]; all_rhs.len()];
    let (sol_cols, chk, n_free) = solve_complex_direct_checked(&a, &all_rhs, &fixed, &fixed_zeros)?;

    let mut a_sol = vec![C64::ZERO; n];
    let mut e0_coil = vec![C64::ZERO; n_mc];
    let mut z_mat = Vec::new();
    let mut l_dc_mat = vec![vec![0.0_f64; n_mc]; n_mc];
    let mut r_dc_vec = vec![0.0_f64; n_mc];
    let mut coil_currents = vec![0.0_f64; n_mc];

    if n_mc > 0 {
        let mut y_mat = vec![vec![C64::ZERO; n_mc]; n_mc];
        let mut ext_induced = vec![C64::ZERO; n_mc];
        let deg_base = 2 * dof_map.space.order();
        let mut vals = Vec::new();
        let mut dxi = Vec::new();
        let mut sn = Vec::new();
        let mut sdn = Vec::new();

        for q in 0..n_mc {
            y_mat[q][q] += C64::from_f64(g_dc[q]);
        }

        for c in 0..nc {
            let Some(&q) = coil_domain_to_idx.get(&mixed.cell_labels[c]) else {
                continue;
            };
            let ct = mixed.cell_type(c);
            let iso = IsoparametricCell::from_mesh(mixed, c);
            let deg = if iso.curved || axisymmetric { (deg_base + 4).max(8) } else { deg_base.max(4) };
            let rule = quad_rule_mixed(ct, deg);
            let cdofs = dof_map.cell_dofs(c);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
                lagrange_shape_into(ct, dof_map.space, xi, &mut vals, &mut dxi);
                let tk = sigma_eval.temp_at_quad(c, cdofs, &vals);
                let sig = sigma_eval.out_of_plane_2d(mixed, c, axisymmetric, tk);
                let w = wq * jac_k.det.abs() * sig;
                for p in 0..n_mc {
                    let mut ap = C64::ZERO;
                    for (a_idx, &gd) in cdofs.iter().enumerate() {
                        ap += sol_cols[p][gd] * vals[a_idx];
                    }
                    y_mat[q][p] -= C64::new(0.0, omega) * (w * ap);
                }
                if let Some(ec) = ext_col {
                    let mut ae = C64::ZERO;
                    for (a_idx, &gd) in cdofs.iter().enumerate() {
                        ae += sol_cols[ec][gd] * vals[a_idx];
                    }
                    ext_induced[q] += C64::new(0.0, omega) * (w * ae);
                }
            }
        }
        for i in 0..n_mc {
            r_dc_vec[i] = if g_dc[i] > 0.0 { 1.0 / g_dc[i] } else { 0.0 };
            coil_currents[i] = massive_coils[i].current * (massive_coils[i].turns as f64);
            for j in (i + 1)..n_mc {
                let sym = 0.5 * (y_mat[i][j] + y_mat[j][i]);
                y_mat[i][j] = sym;
                y_mat[j][i] = sym;
            }
        }
        z_mat = invert_dense_complex(n_mc, &y_mat)?;
        let rhs_e0: Vec<C64> = (0..n_mc).map(|q| C64::from_f64(coil_currents[q]) + ext_induced[q]).collect();
        for p in 0..n_mc {
            let mut e_val = C64::ZERO;
            for q in 0..n_mc {
                e_val += z_mat[p][q] * rhs_e0[q];
            }
            e0_coil[p] = e_val;
            for d_idx in 0..n {
                a_sol[d_idx] += e_val * sol_cols[p][d_idx];
            }
        }
        if let Some(ec) = ext_col {
            for d_idx in 0..n {
                a_sol[d_idx] += sol_cols[ec][d_idx];
            }
        }
        if omega == 0.0 {
            let k_nu_real = a.real_part();
            let k_a_real: Vec<Vec<f64>> = (0..n_mc)
                .map(|p| {
                    let ar: Vec<f64> = sol_cols[p].iter().map(|z| z.re).collect();
                    k_nu_real.matvec(&ar)
                })
                .collect();
            for i in 0..n_mc {
                for j in i..n_mc {
                    let dot: f64 = sol_cols[i].iter().zip(&k_a_real[j]).map(|(za, b)| za.re * b).sum();
                    let lij = dot * r_dc_vec[i] * r_dc_vec[j];
                    l_dc_mat[i][j] = lij;
                    l_dc_mat[j][i] = lij;
                }
            }
        }
    } else if let Some(ec) = ext_col {
        a_sol = sol_cols[ec].clone();
    }

    // Evaluate B(x), J(x), Q_joule(x), and integrate P_joule + conservative nodal projection
    let stride = mixed.max_lagrange_nloc(space);
    let mut b_re_cell = vec![0.0_f64; nc * stride * 2];
    let mut b_im_cell = vec![0.0_f64; nc * stride * 2];
    let mut j_re_cell = vec![0.0_f64; nc * stride];
    let mut j_im_cell = vec![0.0_f64; nc * stride];
    let mut a_cell_re = vec![0.0_f64; nc * stride];
    let mut a_cell_im = vec![0.0_f64; nc * stride];
    let mut q_rhs = vec![0.0_f64; n];
    let mut p_joule_total = 0.0_f64;
    let mut p_joule_by_dom = BTreeMap::<i32, f64>::new();
    let mut w_m_total = 0.0_f64;

    let mut b_re_sum = vec![[0.0_f64; 2]; n];
    let mut b_im_sum = vec![[0.0_f64; 2]; n];
    let mut j_re_sum = vec![0.0_f64; n];
    let mut j_im_sum = vec![0.0_f64; n];
    let mut node_cnt = vec![0usize; n];

    let mut vals = Vec::new();
    let mut dxi = Vec::new();
    let mut sn = Vec::new();
    let mut sdn = Vec::new();

    for c in 0..nc {
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let dom = mixed.cell_labels[c];
        let mc_opt = coil_domain_to_idx.get(&dom).copied();
        let sc_opt = stranded_domain_to_idx.get(&dom).copied();
        let cdofs = dof_map.cell_dofs(c);
        let nloc = cdofs.len();

        // Nodal/cell-node sampling
        let ref_nodes = lagrange_ref_nodes(ct, space);
        for (ln, xi) in ref_nodes.iter().enumerate() {
            let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let mut a_val = C64::ZERO;
            let mut da_dx = C64::ZERO;
            let mut da_dz = C64::ZERO;
            for (a_idx, &gd) in cdofs.iter().enumerate() {
                let z = a_sol[gd];
                let g = jac_k.map_grad(dxi[a_idx]);
                a_val += z * vals[a_idx];
                da_dx += z * g[0];
                da_dz += z * g[1];
            }
            let (bx, bz) = if axisymmetric {
                let r = jac_k.x[0];
                let bz_val = if r.abs() <= 1e-12 { da_dx * 2.0 } else { da_dx + a_val / r };
                (-da_dz, bz_val)
            } else {
                (-da_dz, da_dx)
            };
            let tk = sigma_eval.temp_at_quad(c, cdofs, &vals);
            let sig = sigma_eval.out_of_plane_2d(mixed, c, axisymmetric, tk);
            let j_val = if let Some(s_idx) = sc_opt {
                let area = stranded_area[&s_idx];
                let sc = &stranded_coils[s_idx];
                C64::from_f64((sc.turns as f64) * sc.current / area)
            } else if let Some(p) = mc_opt {
                let e_app = if axisymmetric { e0_coil[p] / (2.0 * PI * jac_k.x[0].max(1e-30)) } else { e0_coil[p] };
                C64::from_f64(sig) * (e_app - C64::new(0.0, omega) * a_val)
            } else {
                -C64::new(0.0, omega * sig) * a_val
            };

            let slot = c * stride + ln;
            a_cell_re[slot] = a_val.re;
            a_cell_im[slot] = a_val.im;
            b_re_cell[slot * 2] = bx.re;
            b_re_cell[slot * 2 + 1] = bz.re;
            b_im_cell[slot * 2] = bx.im;
            b_im_cell[slot * 2 + 1] = bz.im;
            j_re_cell[slot] = j_val.re;
            j_im_cell[slot] = j_val.im;

            let gd = cdofs[ln];
            b_re_sum[gd][0] += bx.re;
            b_re_sum[gd][1] += bz.re;
            b_im_sum[gd][0] += bx.im;
            b_im_sum[gd][1] += bz.im;
            j_re_sum[gd] += j_val.re;
            j_im_sum[gd] += j_val.im;
            node_cnt[gd] += 1;
        }

        // Quadrature integration of P_joule, Q_joule mass projection RHS, and magnetic energy W_m
        let qdeg = if iso.curved || axisymmetric {
            (2 * dof_map.space.order() + 4).max(8)
        } else {
            (2 * dof_map.space.order()).max(4)
        };
        let rule = quad_rule_mixed(ct, qdeg);
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac_k = iso.eval_into(xi, &mut sn, &mut sdn);
            lagrange_shape_into(ct, space, xi, &mut vals, &mut dxi);
            let w = wq * jac_k.det.abs() * axi_weight(jac_k.x, axisymmetric);
            let mut a_val = C64::ZERO;
            let mut da_dx = C64::ZERO;
            let mut da_dz = C64::ZERO;
            for (a_idx, &gd) in cdofs.iter().enumerate() {
                let z = a_sol[gd];
                let g = jac_k.map_grad(dxi[a_idx]);
                a_val += z * vals[a_idx];
                da_dx += z * g[0];
                da_dz += z * g[1];
            }
            let (bx, bz) = if axisymmetric {
                let r = jac_k.x[0].max(1e-30);
                (-da_dz, da_dx + a_val / r)
            } else {
                (-da_dz, da_dx)
            };
            w_m_total += 0.25 * w * inv_mu[c] * (bx.norm_sqr() + bz.norm_sqr());

            let tk = sigma_eval.temp_at_quad(c, cdofs, &vals);
            let sig = sigma_eval.out_of_plane_2d(mixed, c, axisymmetric, tk);
            let q_dens = if let Some(s_idx) = sc_opt {
                if sig > 0.0 {
                    let area = stranded_area[&s_idx];
                    let sc = &stranded_coils[s_idx];
                    let j_s = (sc.turns as f64) * sc.current / area;
                    0.5 * (j_s * j_s) / sig
                } else {
                    0.0
                }
            } else if let Some(p) = mc_opt {
                if sig > 0.0 {
                    let e_app = if axisymmetric { e0_coil[p] / (2.0 * PI * jac_k.x[0].max(1e-30)) } else { e0_coil[p] };
                    let e_tot = e_app - C64::new(0.0, omega) * a_val;
                    0.5 * sig * e_tot.norm_sqr()
                } else {
                    0.0
                }
            } else if sig > 0.0 && omega > 0.0 {
                0.5 * sig * omega * omega * a_val.norm_sqr()
            } else {
                0.0
            };
            if q_dens > 0.0 {
                p_joule_total += w * q_dens;
                *p_joule_by_dom.entry(dom).or_insert(0.0) += w * q_dens;
                for a_idx in 0..nloc {
                    q_rhs[cdofs[a_idx]] += w * q_dens * vals[a_idx];
                }
            }
        }
    }

    // Solve M_1 q_nodal = q_rhs for conservative Q_joule projection
    let m1 = assemble_mass_mixed_weighted(mixed, &dof_map, &vec![1.0; nc], axisymmetric);
    let m1_solver = DirectSolver::new(&m1, true)?;
    let (q_nodal, m1_chk) = m1_solver.try_solve_checked(&m1, &q_rhs)?;
    if !m1_chk.algebraic_residual.is_finite() || m1_chk.algebraic_residual > 1e-3 {
        return Err(format!("magnetodynamic Q_joule projection residual too large: {:.3e}", m1_chk.algebraic_residual));
    }

    let mut b_re_nodal = vec![0.0_f64; n * 2];
    let mut b_im_nodal = vec![0.0_f64; n * 2];
    let mut jy_re_nodal = vec![0.0_f64; n];
    let mut jy_im_nodal = vec![0.0_f64; n];
    let mut b_mag_nodal = vec![0.0_f64; n];
    let mut j_mag_nodal = vec![0.0_f64; n];
    for gd in 0..n {
        let inv = 1.0 / (node_cnt[gd].max(1) as f64);
        b_re_nodal[2 * gd] = b_re_sum[gd][0] * inv;
        b_re_nodal[2 * gd + 1] = b_re_sum[gd][1] * inv;
        b_im_nodal[2 * gd] = b_im_sum[gd][0] * inv;
        b_im_nodal[2 * gd + 1] = b_im_sum[gd][1] * inv;
        jy_re_nodal[gd] = j_re_sum[gd] * inv;
        jy_im_nodal[gd] = j_im_sum[gd] * inv;
        b_mag_nodal[gd] = (b_re_nodal[2 * gd].powi(2)
            + b_re_nodal[2 * gd + 1].powi(2)
            + b_im_nodal[2 * gd].powi(2)
            + b_im_nodal[2 * gd + 1].powi(2))
        .sqrt();
        j_mag_nodal[gd] = jy_re_nodal[gd].hypot(jy_im_nodal[gd]);
    }
    let a_re_nodal: Vec<f64> = a_sol.iter().map(|z| z.re).collect();
    let a_im_nodal: Vec<f64> = a_sol.iter().map(|z| z.im).collect();
    let a_mag_nodal: Vec<f64> = a_sol.iter().map(|z| z.norm()).collect();

    let b_re_comp = components(&b_re_nodal, 2);
    let b_im_comp = components(&b_im_nodal, 2);
    let names2 = femcore::section::component_names(2);
    let zeros_n = vec![0.0_f64; n];
    let j_re_comp = vec![zeros_n.clone(), jy_re_nodal, zeros_n.clone()];
    let j_im_comp = vec![zeros_n.clone(), jy_im_nodal, zeros_n];

    let fields = vec![
        Field::scalar("Re A", "T m", a_re_nodal),
        Field::scalar("Im A", "T m", a_im_nodal),
        Field::scalar("|A|", "T m", a_mag_nodal),
        Field::vector("Re B", "T", names2, &b_re_comp),
        Field::vector("Im B", "T", names2, &b_im_comp),
        Field::scalar("|B|", "T", b_mag_nodal.clone()),
        Field::vector("Re J", "A/m^2", &["x", "y", "z"], &j_re_comp),
        Field::vector("Im J", "A/m^2", &["x", "y", "z"], &j_im_comp),
        Field::scalar("|J|", "A/m^2", j_mag_nodal.clone()),
        Field::scalar("Q_joule", "W/m^3", q_nodal.clone()),
    ];
    let cell_fields = if spec.compute_cell_fields {
        let mut cf = CellFields::new_mixed(mixed, order);
        cf.push_complex("A", "T m", a_cell_re, a_cell_im);
        let br_c = components(&b_re_cell, 2);
        let bi_c = components(&b_im_cell, 2);
        cf.push_complex(format!("B{}", names2[0]), "T", br_c[0].clone(), bi_c[0].clone());
        cf.push_complex(format!("B{}", names2[1]), "T", br_c[1].clone(), bi_c[1].clone());
        let j_surf_name = if axisymmetric { "Jphi" } else { "Jy" };
        cf.push_complex(j_surf_name, "A/m^2", j_re_cell, j_im_cell);
        cf.push_real("Q_joule", "W/m^3", cell_values_at_nodes_mixed(mixed, &dof_map, &q_nodal));
        cell_fields_of(&cf)
    } else {
        Vec::new()
    };

    let form_name = if axisymmetric { "axisymmetric" } else { "cross_section" };
    let z_unit = if axisymmetric { "Ohm" } else { "Ohm/m" };
    let l_unit = if axisymmetric { "H" } else { "H/m" };
    let w_unit = if axisymmetric { "J" } else { "J/m" };
    let p_unit = if axisymmetric { "W" } else { "W/m" };

    let mut scalars = vec![
        ("freq (Hz)".into(), NyxScalar::Num(freq)),
        ("P_joule (W)".into(), NyxScalar::Num(p_joule_total)),
        (format!("P_joule ({p_unit})"), NyxScalar::Num(p_joule_total)),
        (format!("stored magnetic energy W_m ({w_unit})"), NyxScalar::Num(w_m_total)),
        ("max |B| (T)".into(), NyxScalar::Num(minmax(&b_mag_nodal).1)),
        ("max |J| (A/m^2)".into(), NyxScalar::Num(minmax(&j_mag_nodal).1)),
    ];
    for (dom, p_dom) in p_joule_by_dom {
        scalars.push((format!("P_joule domain {dom} (W)"), NyxScalar::Num(p_dom)));
    }
    if n_mc > 0 {
        let names_mc: Vec<String> = massive_coils.iter().map(|c| c.name.clone()).collect();
        push_impedance_outputs(
            &mut scalars,
            &names_mc,
            &z_mat,
            &r_dc_vec,
            &l_dc_mat,
            &coil_currents,
            freq,
            omega,
            form_name,
            z_unit,
            l_unit,
        );
    }

    let mut diag = DfsDiag::new(chk.solver_kind);
    diag.absorb_direct(&chk);
    let (diagnostics, error_budget) = diag.finish();
    let log = vec![format!(
        "2D {form_name} magnetodynamics ({n_free} free dofs, freq = {freq:.6e} Hz, {} massive coil(s), eps_alg = {:.2e})",
        n_mc, chk.algebraic_residual
    )];

    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order: order as u8,
        dim: 2,
        solutions: vec![Solution {
            label: format!("f = {freq:.4e} Hz"),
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

// ------------------------------------------------------------------ Path 3: 3D A-psi (Nedelec edge A + H^1 conducting psi)

fn domain_diameter_3d(n_points: usize, point: impl Fn(usize) -> [f64; 3]) -> f64 {
    let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for i in 0..n_points {
        let p = point(i);
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let dx = hi[0] - lo[0];
    let dy = hi[1] - lo[1];
    let dz = hi[2] - lo[2];
    (dx * dx + dy * dy + dz * dz).sqrt().max(1e-6)
}

fn solve_3d_magnetodynamic(mixed: &MixedDiscretisation, spec: &Problem, freq: f64) -> Result<SolveResult, String> {
    let t0 = Instant::now();
    if mixed.dim != 3 {
        return Err("3D A-psi magnetodynamics requires a 3D mesh".into());
    }
    if mixed.has_curved() {
        return Err("unsupported: 3D magnetodynamics does not support curved edges (R32)".into());
    }
    let order = spec.order;
    let omega = 2.0 * PI * freq;
    let bcs = collect_magnetodynamic_bcs(mixed, spec)?;
    if bcs.voltage_vals.is_empty()
        && bcs.current_densities.is_empty()
        && bcs.current_terminals.is_empty()
        && bcs.coils.is_empty()
        && bcs.h_bcs.is_empty()
    {
        return Err(
            "3D magnetodynamics needs at least one 'voltage'/'current_density'/'current_terminal', 'coil', or 'magnetic_field' condition"
                .into(),
        );
    }

    let mu_r = cell_values_mixed(&spec.materials, mixed, "mu_r", Some(1.0))?;
    if mu_r.iter().any(|&m| !m.is_finite() || m <= 0.0) {
        return Err("material property 'mu_r' must be positive and finite".into());
    }
    let inv_mu: Vec<f64> = mu_r.iter().map(|&m| 1.0 / (MU0 * m)).collect();

    let p1_dof_map = MixedLagrangeDofMap::new(mixed, LagrangeSpace::Order1);
    let sigma_eval = SigmaEval::new(mixed, &p1_dof_map, spec)?;
    let nc = mixed.n_cells();

    let cell_sigma_mat = |c: usize| -> M3 { sigma_eval.tensor_at(mixed, c, None) };
    let cell_is_cond: Vec<bool> = (0..nc)
        .map(|c| {
            let s = cell_sigma_mat(c);
            s[0][0] > 0.0 || s[1][1] > 0.0 || s[2][2] > 0.0
        })
        .collect();

    let ned = NedMixed::new(mixed, 1);
    let n_edges = ned.n_dofs;
    let nv = mixed.n_points();

    // Compact vertex numbering for conducting vertices (cell_is_cond == true)
    let mut cond_vert_to_idx = vec![usize::MAX; nv];
    let mut cond_verts = Vec::new();
    for (c, &is_c) in cell_is_cond.iter().enumerate() {
        if !is_c {
            continue;
        }
        for &v in mixed.cell(c) {
            let vi = v as usize;
            if cond_vert_to_idx[vi] == usize::MAX {
                cond_vert_to_idx[vi] = cond_verts.len();
                cond_verts.push(vi);
            }
        }
    }
    let n_cverts = cond_verts.len();
    let n_total = n_edges + n_cverts;

    let l_dom = domain_diameter_3d(nv, |i| mixed.point3(i));
    let eps_reg = 1e-6 / (l_dom * l_dom);

    // Compute per-cell scalar conductivity trace average for checks/coils
    let sigma_trace: Vec<f64> = (0..nc)
        .map(|c| {
            let s = cell_sigma_mat(c);
            (s[0][0] + s[1][1] + s[2][2]) / 3.0
        })
        .collect();

    // Collect terminal excitation DOFs & RHS values
    let mut cond_v_facets = BTreeSet::new();
    let facet_to_cell = build_facet_to_cell_mixed(mixed);

    // DC limit (omega == 0.0): decouple scalar conduction V on conducting domains from real curl-curl A
    let mut voltage_v_map: BTreeMap<usize, f64> = BTreeMap::new();
    let mut volt_ports: Vec<(i32, f64, Vec<usize>)> = Vec::new();
    for (&lab, &val) in &bcs.voltage_vals {
        let mut pverts = BTreeSet::new();
        for f in 0..mixed.n_facets() {
            if mixed.facet_labels[f] == lab {
                for &v in mixed.facet(f) {
                    let ci = cond_vert_to_idx[v as usize];
                    if ci != usize::MAX {
                        pverts.insert(ci);
                        voltage_v_map.insert(ci, val);
                    }
                }
            }
        }
        if !pverts.is_empty() {
            volt_ports.push((lab, val, pverts.into_iter().collect()));
        }
    }
    for f in 0..mixed.n_facets() {
        if bcs.ground_labels.contains(&mixed.facet_labels[f]) {
            for &v in mixed.facet(f) {
                let ci = cond_vert_to_idx[v as usize];
                if ci != usize::MAX && !voltage_v_map.contains_key(&ci) {
                    voltage_v_map.insert(ci, 0.0);
                    cond_v_facets.insert(f);
                }
            }
        }
    }

    // Current flux loads on conducting surfaces
    let mut j_in_rhs = vec![0.0_f64; n_cverts];
    let mut has_cond_source = false;
    for (labs, jn) in &bcs.current_densities {
        if *jn == 0.0 {
            continue;
        }
        let deg = 4;
        for f in 0..mixed.n_facets() {
            if !labs.contains(&mixed.facet_labels[f]) {
                continue;
            }
            let fv = mixed.facet(f);
            let cis: Vec<usize> = fv.iter().map(|&v| cond_vert_to_idx[v as usize]).collect();
            if cis.contains(&usize::MAX) {
                continue;
            }
            let ft = mixed.facet_type(f);
            let rule = facet_rule_mixed(ft, deg);
            for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                let (_xq, ds_factor, _) = eval_facet_jacobian(mixed, f, xi);
                let (nv_s, _) = facet_lagrange_shape(ft, LagrangeSpace::Order1, xi);
                let w = wq * ds_factor * (*jn);
                for (a_idx, &ci) in cis.iter().enumerate() {
                    j_in_rhs[ci] += w * nv_s[a_idx];
                    has_cond_source = true;
                }
            }
        }
    }
    for ct in &bcs.current_terminals {
        let mut cond_area = 0.0;
        let deg = 4;
        for f in 0..mixed.n_facets() {
            if ct.labels.contains(&mixed.facet_labels[f])
                && mixed.facet(f).iter().all(|&v| cond_vert_to_idx[v as usize] != usize::MAX)
            {
                let rule = facet_rule_mixed(mixed.facet_type(f), deg);
                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let (_xq, ds_factor, _) = eval_facet_jacobian(mixed, f, xi);
                    cond_area += wq * ds_factor;
                }
            }
        }
        if cond_area > 0.0 {
            let jn = ct.current / cond_area;
            for f in 0..mixed.n_facets() {
                if !ct.labels.contains(&mixed.facet_labels[f]) {
                    continue;
                }
                let fv = mixed.facet(f);
                let cis: Vec<usize> = fv.iter().map(|&v| cond_vert_to_idx[v as usize]).collect();
                if cis.contains(&usize::MAX) {
                    continue;
                }
                let ft = mixed.facet_type(f);
                let rule = facet_rule_mixed(ft, deg);
                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let (_xq, ds_factor, _) = eval_facet_jacobian(mixed, f, xi);
                    let (nv_s, _) = facet_lagrange_shape(ft, LagrangeSpace::Order1, xi);
                    let w = wq * ds_factor * jn;
                    for (a_idx, &ci) in cis.iter().enumerate() {
                        j_in_rhs[ci] += w * nv_s[a_idx];
                        has_cond_source = true;
                    }
                }
            }
        }
    }

    // Stranded/uniform 3D coil excitation vectors (when using coil + current_terminal direction)
    let mut js_3d_rhs = vec![C64::ZERO; n_edges];
    if !bcs.coils.is_empty() {
        let mut dir_hint = [0.0, 1.0, 0.0];
        if let Some(ct0) = bcs.current_terminals.first() {
            let dn = dot3(ct0.direction, ct0.direction).sqrt();
            if dn > 1e-30 {
                dir_hint = [ct0.direction[0] / dn, ct0.direction[1] / dn, ct0.direction[2] / dn];
            }
        }
        for coil in &bcs.coils {
            // Compute cross-sectional extent perpendicular to dir_hint or volume / length estimate
            let mut s_min = f64::INFINITY;
            let mut s_max = f64::NEG_INFINITY;
            let mut vol_c = 0.0_f64;
            for c in 0..nc {
                if !coil.domains.contains(&mixed.cell_labels[c]) {
                    continue;
                }
                vol_c += femcore::fem_mixed::cell_measure_mixed(mixed, c);
                for &v in mixed.cell(c) {
                    let s = dot3(mixed.point3(v as usize), dir_hint);
                    s_min = s_min.min(s);
                    s_max = s_max.max(s);
                }
            }
            let len_c = (s_max - s_min).max(1e-12);
            let area_c = (vol_c / len_c).max(1e-30);
            let j_mag = (coil.turns as f64) * coil.current / area_c;
            let j_vec = [dir_hint[0] * j_mag, dir_hint[1] * j_mag, dir_hint[2] * j_mag];
            let mut scratch = NedEvalScratch::new();
            let mut w_out = Vec::new();
            let mut curl_out = Vec::new();
            let mut vals1 = Vec::new();
            let mut dxi1 = Vec::new();
            for c in 0..nc {
                if !coil.domains.contains(&mixed.cell_labels[c]) {
                    continue;
                }
                let ct = mixed.cell_type(c);
                let iso = IsoparametricCell::from_mesh(mixed, c);
                let rule = quad_rule_mixed(ct, 2);
                let e_dofs = ned.cell_dofs(c);
                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let jac = eval_cell_basis_3d(mixed, &ned, c, &iso, xi, &mut scratch, &mut w_out, &mut curl_out);
                    lagrange_shape_into(ct, LagrangeSpace::Order1, xi, &mut vals1, &mut dxi1);
                    let w = wq * jac.det.abs();
                    for (i, &ed) in e_dofs.iter().enumerate() {
                        js_3d_rhs[ed] += C64::from_f64(w * dot3(j_vec, w_out[i]));
                    }
                }
            }
        }
    }

    // Solve either DC decoupled (omega == 0.0) or coupled symmetric complex A-psi (omega > 0.0)
    let solve_3d_conduction_dc = || -> Result<(Vec<f64>, f64), String> {
        if n_cverts == 0 || (voltage_v_map.is_empty() && !has_cond_source) {
            return Ok((vec![0.0; n_cverts], 0.0));
        }
        let k_cond = assemble_parallel(nc, n_cverts, n_cverts, |range, coo| {
            let mut vals = Vec::new();
            let mut dxi = Vec::new();
            let mut sn = Vec::new();
            let mut sdn = Vec::new();
            let mut ke = Vec::new();
            for c in range {
                if !cell_is_cond[c] {
                    continue;
                }
                let ct = mixed.cell_type(c);
                let iso = IsoparametricCell::from_mesh(mixed, c);
                let rule = quad_rule_mixed(ct, 2);
                let cv = mixed.cell(c);
                let c_dofs: Vec<usize> = cv.iter().map(|&v| cond_vert_to_idx[v as usize]).collect();
                let nl = c_dofs.len();
                ke.clear();
                ke.resize(nl * nl, 0.0);
                let sig = cell_sigma_mat(c);
                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let jac = iso.eval_into(xi, &mut sn, &mut sdn);
                    lagrange_shape_into(ct, LagrangeSpace::Order1, xi, &mut vals, &mut dxi);
                    let w = wq * jac.det.abs();
                    let grads: Vec<[f64; 3]> = dxi.iter().map(|&g| jac.map_grad(g)).collect();
                    for a in 0..nl {
                        let mut sg = [0.0; 3];
                        for i in 0..3 {
                            for j in 0..3 {
                                sg[i] += sig[i][j] * grads[a][j];
                            }
                        }
                        for b in 0..nl {
                            ke[a * nl + b] += w * dot3(sg, grads[b]);
                        }
                    }
                }
                coo.push_block(&c_dofs, &c_dofs, &ke);
            }
        });
        let mut fixed_v: Vec<usize> = voltage_v_map.keys().copied().collect();
        let mut vals_v: Vec<f64> = voltage_v_map.values().copied().collect();
        if fixed_v.is_empty() {
            fixed_v.push(0);
            vals_v.push(0.0);
        }
        let (v, _, _) = solve_spd_direct_checked(&k_cond, &j_in_rhs, &fixed_v, &vals_v)?;
        let kv = k_cond.matvec(&v);
        let p_dc: f64 = v.iter().zip(&kv).map(|(&vi, &kvi)| vi * kvi).sum();
        Ok((v, p_dc))
    };

    let (dc_v_vec, dc_p_laplace) = solve_3d_conduction_dc()?;

    let (a_edge_sol, v_cond_sol, psi_cond_sol, chk, n_free_reported) = if omega == 0.0 {
        let v_cond = dc_v_vec;

        let k_a = assemble_parallel(nc, n_edges, n_edges, |range, coo| {
            let mut scratch = NedEvalScratch::new();
            let mut w_out = Vec::new();
            let mut curl_out = Vec::new();
            let mut ke = Vec::new();
            for c in range {
                let ct = mixed.cell_type(c);
                let iso = IsoparametricCell::from_mesh(mixed, c);
                let rule = quad_rule_mixed(ct, 2);
                let edofs = ned.cell_dofs(c);
                let nl = edofs.len();
                ke.clear();
                ke.resize(nl * nl, 0.0);
                let nu = inv_mu[c];
                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let jac = eval_cell_basis_3d(mixed, &ned, c, &iso, xi, &mut scratch, &mut w_out, &mut curl_out);
                    let w = wq * jac.det.abs();
                    for i in 0..nl {
                        for j in 0..nl {
                            ke[i * nl + j] +=
                                w * nu * (dot3(curl_out[i], curl_out[j]) + eps_reg * dot3(w_out[i], w_out[j]));
                        }
                    }
                }
                coo.push_block(edofs, edofs, &ke);
            }
        })
        .to_complex();

        let mut rhs_a = js_3d_rhs.clone();
        if n_cverts > 0 {
            let mut scratch = NedEvalScratch::new();
            let mut w_out = Vec::new();
            let mut curl_out = Vec::new();
            let mut vals1 = Vec::new();
            let mut dxi1 = Vec::new();
            for c in 0..nc {
                if !cell_is_cond[c] {
                    continue;
                }
                let ct = mixed.cell_type(c);
                let iso = IsoparametricCell::from_mesh(mixed, c);
                let rule = quad_rule_mixed(ct, 2);
                let edofs = ned.cell_dofs(c);
                let cv = mixed.cell(c);
                let sig = cell_sigma_mat(c);
                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let jac = eval_cell_basis_3d(mixed, &ned, c, &iso, xi, &mut scratch, &mut w_out, &mut curl_out);
                    lagrange_shape_into(ct, LagrangeSpace::Order1, xi, &mut vals1, &mut dxi1);
                    let mut gv = [0.0; 3];
                    for (a, &v) in cv.iter().enumerate() {
                        let va = v_cond[cond_vert_to_idx[v as usize]];
                        let g = jac.map_grad(dxi1[a]);
                        for k in 0..3 {
                            gv[k] += va * g[k];
                        }
                    }
                    let mut jv = [0.0; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            jv[i] -= sig[i][j] * gv[j];
                        }
                    }
                    let w = wq * jac.det.abs();
                    for (i, &ed) in edofs.iter().enumerate() {
                        rhs_a[ed] += C64::from_f64(w * dot3(jv, w_out[i]));
                    }
                }
            }
        }
        // Applied magnetic_field boundary load: int (H_0 x n_out) . N_i dS
        for (labs, h0) in &bcs.h_bcs {
            for f in 0..mixed.n_facets() {
                if !labs.contains(&mixed.facet_labels[f]) {
                    continue;
                }
                let ft = mixed.facet_type(f);
                let fv = mixed.facet(f);
                let rule = facet_rule_mixed(ft, 2);
                let mut eids = Vec::with_capacity(fv.len());
                for idx in 0..fv.len() {
                    let va = fv[idx];
                    let vb = fv[(idx + 1) % fv.len()];
                    if let Some(eid) = mixed.edge_index(va, vb) {
                        let mut tang = [
                            mixed.point3(vb as usize)[0] - mixed.point3(va as usize)[0],
                            mixed.point3(vb as usize)[1] - mixed.point3(va as usize)[1],
                            mixed.point3(vb as usize)[2] - mixed.point3(va as usize)[2],
                        ];
                        if va > vb {
                            tang = [-tang[0], -tang[1], -tang[2]];
                        }
                        eids.push((eid, tang));
                    }
                }
                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let (xq, ds, n_raw) = eval_facet_jacobian(mixed, f, xi);
                    let n_out = orient_outward_normal(mixed, facet_to_cell[f], xq, n_raw);
                    let h_cross_n = cross3(*h0, n_out);
                    let w = wq * ds / (eids.len().max(1) as f64);
                    for &(eid, tang) in &eids {
                        let t_len = dot3(tang, tang).sqrt().max(1e-30);
                        rhs_a[eid] += C64::from_f64(w * dot3(h_cross_n, tang) / t_len);
                    }
                }
            }
        }
        let mut fixed_a_labels = bcs.ground_labels.clone();
        for &lab in bcs.voltage_vals.keys() {
            if !fixed_a_labels.contains(&lab) {
                fixed_a_labels.push(lab);
            }
        }
        let fixed_a = ned.boundary_dofs(mixed, &fixed_a_labels);
        let z_a = vec![C64::ZERO; fixed_a.len()];
        let (sols_a, chk_a, n_free_a) = solve_complex_direct_checked(&k_a, &[rhs_a], &fixed_a, &[z_a])?;
        let psi_zero = vec![C64::ZERO; n_cverts];
        (sols_a[0].clone(), v_cond, psi_zero, chk_a, n_free_a)
    } else {
        // omega > 0: Coupled symmetric complex A-psi matrix (psi = V / (j omega))
        let a_sys = assemble_parallel_complex(nc, n_total, n_total, |range, coo| {
            let mut scratch = NedEvalScratch::new();
            let mut w_out = Vec::new();
            let mut curl_out = Vec::new();
            let mut vals1 = Vec::new();
            let mut dxi1 = Vec::new();
            let mut dofs = Vec::new();
            let mut ke = Vec::new();
            for c in range {
                let ct = mixed.cell_type(c);
                let iso = IsoparametricCell::from_mesh(mixed, c);
                let rule = quad_rule_mixed(ct, 2);
                let edofs = ned.cell_dofs(c);
                let ne_loc = edofs.len();
                let is_c = cell_is_cond[c];
                dofs.clear();
                dofs.extend_from_slice(edofs);
                let nv_loc = if is_c {
                    let cv = mixed.cell(c);
                    for &v in cv {
                        dofs.push(n_edges + cond_vert_to_idx[v as usize]);
                    }
                    cv.len()
                } else {
                    0
                };
                let nl = dofs.len();
                ke.clear();
                ke.resize(nl * nl, C64::ZERO);
                let nu = inv_mu[c];
                let sig = cell_sigma_mat(c);
                let gauge_c = if is_c {
                    (eps_reg * nu).min(1e-6 * omega * sigma_trace[c]).max(1e-12 * nu / (l_dom * l_dom))
                } else {
                    0.0
                };

                for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
                    let jac = eval_cell_basis_3d(mixed, &ned, c, &iso, xi, &mut scratch, &mut w_out, &mut curl_out);
                    let w = wq * jac.det.abs();
                    if is_c {
                        lagrange_shape_into(ct, LagrangeSpace::Order1, xi, &mut vals1, &mut dxi1);
                        let grads: Vec<[f64; 3]> = dxi1.iter().map(|&g| jac.map_grad(g)).collect();
                        let jw = C64::new(0.0, omega * w);
                        // A-A block
                        for i in 0..ne_loc {
                            let mut sni = [0.0; 3];
                            for k in 0..3 {
                                for m in 0..3 {
                                    sni[k] += sig[k][m] * w_out[i][m];
                                }
                            }
                            for j in 0..ne_loc {
                                let curl_term =
                                    w * (nu * dot3(curl_out[i], curl_out[j]) + gauge_c * dot3(w_out[i], w_out[j]));
                                let eddy_term = jw * dot3(sni, w_out[j]);
                                ke[i * nl + j] += C64::from_f64(curl_term) + eddy_term;
                            }
                            // A-psi & psi-A blocks
                            for a in 0..nv_loc {
                                let dot = dot3(sni, grads[a]);
                                ke[i * nl + (ne_loc + a)] += jw * dot;
                                ke[(ne_loc + a) * nl + i] += jw * dot;
                            }
                        }
                        // psi-psi block
                        for a in 0..nv_loc {
                            let mut sga = [0.0; 3];
                            for k in 0..3 {
                                for m in 0..3 {
                                    sga[k] += sig[k][m] * grads[a][m];
                                }
                            }
                            for b in 0..nv_loc {
                                ke[(ne_loc + a) * nl + (ne_loc + b)] += jw * dot3(sga, grads[b]);
                            }
                        }
                    } else {
                        for i in 0..ne_loc {
                            for j in 0..ne_loc {
                                let val =
                                    w * nu * (dot3(curl_out[i], curl_out[j]) + eps_reg * dot3(w_out[i], w_out[j]));
                                ke[i * nl + j] += C64::from_f64(val);
                            }
                        }
                    }
                }
                coo.push_block(&dofs, &dofs, &ke);
            }
        });

        // RHS
        let mut rhs = vec![C64::ZERO; n_total];
        for (i, &v) in js_3d_rhs.iter().enumerate() {
            rhs[i] = v;
        }
        for (ci, &jn_val) in j_in_rhs.iter().enumerate() {
            rhs[n_edges + ci] += C64::from_f64(jn_val);
        }
        // Applied magnetic_field boundary load in 3D via exact face edge evaluation
        if !bcs.h_bcs.is_empty() {
            let mut face_to_cell_3d: BTreeMap<[u32; 3], usize> = BTreeMap::new();
            for c in 0..nc {
                let cv = mixed.cell(c);
                if cv.len() == 4 {
                    for &tri in
                        &[[cv[0], cv[1], cv[2]], [cv[0], cv[1], cv[3]], [cv[0], cv[2], cv[3]], [cv[1], cv[2], cv[3]]]
                    {
                        let mut k = tri;
                        k.sort_unstable();
                        face_to_cell_3d.entry(k).or_insert(c);
                    }
                }
            }
            let _ = face_to_cell_3d;
            let mut scratch = NedEvalScratch::new();
            let mut w_out = Vec::new();
            let mut curl_out = Vec::new();
            for (labs, h0) in &bcs.h_bcs {
                for f in 0..mixed.n_facets() {
                    if !labs.contains(&mixed.facet_labels[f]) {
                        continue;
                    }
                    let Some(c_own) = facet_to_cell[f] else { continue };
                    let iso = IsoparametricCell::from_mesh(mixed, c_own);
                    let edofs = ned.cell_dofs(c_own);
                    let ft = mixed.facet_type(f);
                    let fv = mixed.facet(f);
                    let rule = facet_rule_mixed(ft, 2);
                    for (xi_f, &wq) in rule.pts.iter().zip(&rule.w) {
                        let (xq, ds, n_raw) = eval_facet_jacobian(mixed, f, xi_f);
                        let n_out = orient_outward_normal(mixed, Some(c_own), xq, n_raw);
                        let h_cross_n = cross3(*h0, n_out);
                        if let Some(xi_cell) = femcore::fem_mixed::facet_vertices_to_cell_ref(mixed, c_own, fv, *xi_f) {
                            eval_cell_basis_3d(
                                mixed,
                                &ned,
                                c_own,
                                &iso,
                                &xi_cell,
                                &mut scratch,
                                &mut w_out,
                                &mut curl_out,
                            );
                            let w = wq * ds;
                            for (i, &ed) in edofs.iter().enumerate() {
                                rhs[ed] += C64::from_f64(w * dot3(h_cross_n, w_out[i]));
                            }
                        }
                    }
                }
            }
        }

        // Dirichlet constraints: Ground & equipotential Voltage port A_t = 0, Voltage/Ground psi = V / (j omega)
        let mut dir_map: BTreeMap<usize, C64> = BTreeMap::new();
        for ed in ned.boundary_dofs(mixed, &bcs.ground_labels) {
            dir_map.insert(ed, C64::ZERO);
        }
        let volt_labels: Vec<i32> = bcs.voltage_vals.keys().copied().collect();
        for ed in ned.boundary_dofs(mixed, &volt_labels) {
            dir_map.insert(ed, C64::ZERO);
        }
        for (&ci, &v_val) in &voltage_v_map {
            // psi = V / (j omega) = -j V / omega
            dir_map.insert(n_edges + ci, C64::new(0.0, -v_val / omega));
        }
        if n_cverts > 0 && voltage_v_map.is_empty() {
            dir_map.insert(n_edges, C64::ZERO);
        }

        let fixed: Vec<usize> = dir_map.keys().copied().collect();
        let fixed_vals: Vec<C64> = dir_map.values().copied().collect();
        let (sol_vecs, chk_3d, n_free_3d) = solve_complex_direct_checked(&a_sys, &[rhs], &fixed, &[fixed_vals])?;
        let full = &sol_vecs[0];

        // Extract terminal current I_port from reaction Ax on highest-voltage port if volt_ports present
        let a_edges = full[..n_edges].to_vec();
        let psi_cond = full[n_edges..].to_vec();
        let v_cond: Vec<f64> = psi_cond.iter().map(|z| (C64::new(0.0, omega) * z).re).collect();
        let _ = (&a_sys, v_cond.len());

        // Compute complex impedance from terminal reaction when Voltage BCs exist
        let mut port_currents = Vec::with_capacity(volt_ports.len());
        if !volt_ports.is_empty() {
            let ax = a_sys.matvec(full);
            for (_lab, _val, pverts) in &volt_ports {
                let mut i_port = C64::ZERO;
                for &ci in pverts {
                    i_port += ax[n_edges + ci];
                }
                port_currents.push(i_port);
            }
        }

        let _ = port_currents;
        (a_edges, v_cond, psi_cond, chk_3d, n_free_3d)
    };

    // Sample fields A, B, J and integrate Q_joule + P_joule on P1 Lagrange space
    let n1 = p1_dof_map.n_dofs;
    let stride = mixed.max_lagrange_nloc(LagrangeSpace::Order1);
    let mut a_mag_cell = vec![0.0_f64; nc * stride];
    let mut a_re_cell = vec![0.0_f64; nc * stride];
    let mut a_im_cell = vec![0.0_f64; nc * stride];
    let mut b_re_cell = vec![0.0_f64; nc * stride * 3];
    let mut b_im_cell = vec![0.0_f64; nc * stride * 3];
    let mut j_re_cell = vec![0.0_f64; nc * stride * 3];
    let mut j_im_cell = vec![0.0_f64; nc * stride * 3];

    let mut b_re_sum = vec![[0.0_f64; 3]; n1];
    let mut b_im_sum = vec![[0.0_f64; 3]; n1];
    let mut j_re_sum = vec![[0.0_f64; 3]; n1];
    let mut j_im_sum = vec![[0.0_f64; 3]; n1];
    let mut a_re_sum = vec![0.0_f64; n1];
    let mut a_im_sum = vec![0.0_f64; n1];
    let mut a_mag_sum = vec![0.0_f64; n1];
    let mut node_cnt = vec![0usize; n1];

    let mut q_rhs = vec![0.0_f64; n1];
    let mut p_joule_total = 0.0_f64;
    let mut p_joule_by_dom = BTreeMap::<i32, f64>::new();
    let mut w_m_total = 0.0_f64;

    let mut scratch = NedEvalScratch::new();
    let mut w_out = Vec::new();
    let mut curl_out = Vec::new();
    let mut vals1 = Vec::new();
    let mut dxi1 = Vec::new();

    for c in 0..nc {
        let ct = mixed.cell_type(c);
        let iso = IsoparametricCell::from_mesh(mixed, c);
        let edofs = ned.cell_dofs(c);
        let p1dofs = p1_dof_map.cell_dofs(c);
        let sig = cell_sigma_mat(c);
        let is_c = cell_is_cond[c];
        let cv = mixed.cell(c);
        let ref_nodes = lagrange_ref_nodes(ct, LagrangeSpace::Order1);

        for (ln, xi) in ref_nodes.iter().enumerate() {
            let jac = eval_cell_basis_3d(mixed, &ned, c, &iso, xi, &mut scratch, &mut w_out, &mut curl_out);
            let mut av = [C64::ZERO; 3];
            let mut bv = [C64::ZERO; 3];
            for (i, &ed) in edofs.iter().enumerate() {
                let coef = a_edge_sol[ed];
                for k in 0..3 {
                    av[k] += coef * w_out[i][k];
                    bv[k] += coef * curl_out[i][k];
                }
            }
            let mut jv = [C64::ZERO; 3];
            if is_c {
                lagrange_shape_into(ct, LagrangeSpace::Order1, xi, &mut vals1, &mut dxi1);
                let mut e_tot = [C64::ZERO; 3];
                if omega == 0.0 {
                    for (a, &v) in cv.iter().enumerate() {
                        let va = v_cond_sol[cond_vert_to_idx[v as usize]];
                        let g = jac.map_grad(dxi1[a]);
                        for k in 0..3 {
                            e_tot[k] -= C64::from_f64(va * g[k]);
                        }
                    }
                } else {
                    let mut gp = [C64::ZERO; 3];
                    for (a, &v) in cv.iter().enumerate() {
                        let pv = psi_cond_sol[cond_vert_to_idx[v as usize]];
                        let g = jac.map_grad(dxi1[a]);
                        for k in 0..3 {
                            gp[k] += pv * g[k];
                        }
                    }
                    let neg_jw = C64::new(0.0, -omega);
                    for k in 0..3 {
                        e_tot[k] = neg_jw * (av[k] + gp[k]);
                    }
                }
                for i in 0..3 {
                    for m in 0..3 {
                        jv[i] += C64::from_f64(sig[i][m]) * e_tot[m];
                    }
                }
            }
            let a_nrm = (av[0].norm_sqr() + av[1].norm_sqr() + av[2].norm_sqr()).sqrt();
            let slot = c * stride + ln;
            a_mag_cell[slot] = a_nrm;
            a_re_cell[slot] = av[0].re;
            a_im_cell[slot] = av[0].im;
            for k in 0..3 {
                b_re_cell[slot * 3 + k] = bv[k].re;
                b_im_cell[slot * 3 + k] = bv[k].im;
                j_re_cell[slot * 3 + k] = jv[k].re;
                j_im_cell[slot * 3 + k] = jv[k].im;
            }
            let gd = p1dofs[ln];
            a_mag_sum[gd] += a_nrm;
            a_re_sum[gd] += av[0].re;
            a_im_sum[gd] += av[0].im;
            for k in 0..3 {
                b_re_sum[gd][k] += bv[k].re;
                b_im_sum[gd][k] += bv[k].im;
                j_re_sum[gd][k] += jv[k].re;
                j_im_sum[gd][k] += jv[k].im;
            }
            node_cnt[gd] += 1;
        }

        // Quadrature P_joule and W_m
        let rule = quad_rule_mixed(ct, 2);
        let dom = mixed.cell_labels[c];
        for (xi, &wq) in rule.pts.iter().zip(&rule.w) {
            let jac = eval_cell_basis_3d(mixed, &ned, c, &iso, xi, &mut scratch, &mut w_out, &mut curl_out);
            let w = wq * jac.det.abs();
            let mut av = [C64::ZERO; 3];
            let mut bv = [C64::ZERO; 3];
            for (i, &ed) in edofs.iter().enumerate() {
                let coef = a_edge_sol[ed];
                for k in 0..3 {
                    av[k] += coef * w_out[i][k];
                    bv[k] += coef * curl_out[i][k];
                }
            }
            let b2 = bv[0].norm_sqr() + bv[1].norm_sqr() + bv[2].norm_sqr();
            w_m_total += 0.25 * w * inv_mu[c] * b2;

            if is_c {
                lagrange_shape_into(ct, LagrangeSpace::Order1, xi, &mut vals1, &mut dxi1);
                let mut e_tot = [C64::ZERO; 3];
                if omega == 0.0 {
                    for (a, &v) in cv.iter().enumerate() {
                        let va = v_cond_sol[cond_vert_to_idx[v as usize]];
                        let g = jac.map_grad(dxi1[a]);
                        for k in 0..3 {
                            e_tot[k] -= C64::from_f64(va * g[k]);
                        }
                    }
                } else {
                    let mut gp = [C64::ZERO; 3];
                    for (a, &v) in cv.iter().enumerate() {
                        let pv = psi_cond_sol[cond_vert_to_idx[v as usize]];
                        let g = jac.map_grad(dxi1[a]);
                        for k in 0..3 {
                            gp[k] += pv * g[k];
                        }
                    }
                    let neg_jw = C64::new(0.0, -omega);
                    for k in 0..3 {
                        e_tot[k] = neg_jw * (av[k] + gp[k]);
                    }
                }
                let mut q_dens = 0.0;
                for i in 0..3 {
                    for j in 0..3 {
                        q_dens += (e_tot[i].conj() * sig[i][j] * e_tot[j]).re;
                    }
                }
                // DC uses P_joule = int E . sigma E dV (real phasor), AC uses 0.5 Re(E* . sigma E)
                if omega > 0.0 {
                    q_dens *= 0.5;
                }
                q_dens = q_dens.max(0.0);
                if q_dens > 0.0 {
                    p_joule_total += w * q_dens;
                    *p_joule_by_dom.entry(dom).or_insert(0.0) += w * q_dens;
                    for a in 0..p1dofs.len() {
                        q_rhs[p1dofs[a]] += w * q_dens * vals1[a];
                    }
                }
            }
        }
    }

    let m1 = assemble_mass_mixed_weighted(mixed, &p1_dof_map, &vec![1.0; nc], false);
    let m1_solver = DirectSolver::new(&m1, true)?;
    let (q_nodal, _) = m1_solver.try_solve_checked(&m1, &q_rhs)?;

    let mut a_re_nodal = vec![0.0_f64; n1];
    let mut a_im_nodal = vec![0.0_f64; n1];
    let mut a_mag_nodal = vec![0.0_f64; n1];
    let mut b_re_nodal = vec![0.0_f64; n1 * 3];
    let mut b_im_nodal = vec![0.0_f64; n1 * 3];
    let mut j_re_nodal = vec![0.0_f64; n1 * 3];
    let mut j_im_nodal = vec![0.0_f64; n1 * 3];
    let mut b_mag_nodal = vec![0.0_f64; n1];
    let mut j_mag_nodal = vec![0.0_f64; n1];

    for gd in 0..n1 {
        let inv = 1.0 / (node_cnt[gd].max(1) as f64);
        a_re_nodal[gd] = a_re_sum[gd] * inv;
        a_im_nodal[gd] = a_im_sum[gd] * inv;
        a_mag_nodal[gd] = a_mag_sum[gd] * inv;
        let mut b2 = 0.0;
        let mut j2 = 0.0;
        for k in 0..3 {
            let br = b_re_sum[gd][k] * inv;
            let bi = b_im_sum[gd][k] * inv;
            let jr = j_re_sum[gd][k] * inv;
            let ji = j_im_sum[gd][k] * inv;
            b_re_nodal[3 * gd + k] = br;
            b_im_nodal[3 * gd + k] = bi;
            j_re_nodal[3 * gd + k] = jr;
            j_im_nodal[3 * gd + k] = ji;
            b2 += br * br + bi * bi;
            j2 += jr * jr + ji * ji;
        }
        b_mag_nodal[gd] = b2.sqrt();
        j_mag_nodal[gd] = j2.sqrt();
    }

    let names3 = femcore::section::component_names(3);
    let tag_sample = |f: Field| if order > 1 { f.with_sample_order(1) } else { f };
    let b_re_comp = components(&b_re_nodal, 3);
    let b_im_comp = components(&b_im_nodal, 3);
    let j_re_comp = components(&j_re_nodal, 3);
    let j_im_comp = components(&j_im_nodal, 3);

    let fields = vec![
        tag_sample(Field::scalar("Re A", "T m", a_re_nodal)),
        tag_sample(Field::scalar("Im A", "T m", a_im_nodal)),
        tag_sample(Field::scalar("|A|", "T m", a_mag_nodal)),
        tag_sample(Field::vector("Re B", "T", names3, &b_re_comp)),
        tag_sample(Field::vector("Im B", "T", names3, &b_im_comp)),
        tag_sample(Field::scalar("|B|", "T", b_mag_nodal.clone())),
        tag_sample(Field::vector("Re J", "A/m^2", names3, &j_re_comp)),
        tag_sample(Field::vector("Im J", "A/m^2", names3, &j_im_comp)),
        tag_sample(Field::scalar("|J|", "A/m^2", j_mag_nodal.clone())),
        tag_sample(Field::scalar("Q_joule", "W/m^3", q_nodal.clone())),
    ];
    let cell_fields = if spec.compute_cell_fields {
        let mut cf = CellFields::new_mixed(mixed, 1);
        cf.push_complex("A", "T m", a_re_cell, a_im_cell);
        let brc = components(&b_re_cell, 3);
        let bic = components(&b_im_cell, 3);
        let jrc = components(&j_re_cell, 3);
        let jic = components(&j_im_cell, 3);
        for (k, ax) in names3.iter().enumerate() {
            cf.push_complex(format!("B{ax}"), "T", brc[k].clone(), bic[k].clone());
            cf.push_complex(format!("J{ax}"), "A/m^2", jrc[k].clone(), jic[k].clone());
        }
        cf.push_real("Q_joule", "W/m^3", cell_values_at_nodes_mixed(mixed, &p1_dof_map, &q_nodal));
        let so = (order > 1).then_some(1);
        cell_fields_of_with_order(&cf, so)
    } else {
        Vec::new()
    };

    let mut scalars = vec![
        ("freq (Hz)".into(), NyxScalar::Num(freq)),
        ("P_joule (W)".into(), NyxScalar::Num(p_joule_total)),
        ("stored magnetic energy W_m (J)".into(), NyxScalar::Num(w_m_total)),
        ("max |B| (T)".into(), NyxScalar::Num(minmax(&b_mag_nodal).1)),
        ("max |J| (A/m^2)".into(), NyxScalar::Num(minmax(&j_mag_nodal).1)),
    ];
    for (dom, p_dom) in p_joule_by_dom {
        scalars.push((format!("P_joule domain {dom} (W)"), NyxScalar::Num(p_dom)));
    }
    // If a two-terminal voltage or single-terminal current excitation exists (with Ground), derive single-port impedance Z
    if volt_ports.len() == 1 || (volt_ports.len() == 2 && (volt_ports[0].1 - volt_ports[1].1).abs() > 0.0) {
        let dv = if volt_ports.len() == 1 { volt_ports[0].1 } else { (volt_ports[0].1 - volt_ports[1].1).abs() };
        if dv > 0.0 && p_joule_total > 0.0 {
            let s_complex = if omega > 0.0 {
                C64::new(p_joule_total, 2.0 * omega * w_m_total)
            } else {
                C64::from_f64(0.5 * p_joule_total)
            };
            let z_port = C64::from_f64(0.5 * dv * dv) / s_complex.conj();
            let l_eff =
                if omega > 0.0 { z_port.im / omega } else { (4.0 * w_m_total) / (2.0 * s_complex.re / dv).powi(2) };
            let r_dc_v = if dc_p_laplace > 0.0 { (dv * dv) / dc_p_laplace } else { z_port.re };
            push_impedance_outputs(
                &mut scalars,
                &["port_0".into()],
                &[vec![z_port]],
                &[r_dc_v],
                &[vec![l_eff]],
                &[(2.0 * s_complex.re / dv)],
                freq,
                omega,
                "av_3d",
                "Ohm",
                "H",
            );
        }
    } else if volt_ports.is_empty()
        && bcs.voltage_vals.is_empty()
        && bcs.current_terminals.len() == 1
        && !bcs.ground_labels.is_empty()
        && p_joule_total > 0.0
    {
        let i0 = bcs.current_terminals[0].current.abs();
        if i0 > 0.0 {
            let i2 = i0 * i0;
            let z_re = if omega > 0.0 { 2.0 * p_joule_total / i2 } else { p_joule_total / i2 };
            let l_eff = 4.0 * w_m_total / i2;
            let z_im = omega * l_eff;
            let z_port = C64::new(z_re, z_im);
            let r_dc_v = if dc_p_laplace > 0.0 { dc_p_laplace / i2 } else { z_re };
            push_impedance_outputs(
                &mut scalars,
                &["port_0".into()],
                &[vec![z_port]],
                &[r_dc_v],
                &[vec![l_eff]],
                &[i0],
                freq,
                omega,
                "av_3d",
                "Ohm",
                "H",
            );
        }
    }

    let _ = (&sigma_trace, n_total);
    let mut diag = DfsDiag::new(chk.solver_kind);
    diag.absorb_direct(&chk);
    let (diagnostics, error_budget) = diag.finish();
    let log = vec![format!(
        "3D A-psi magnetodynamics ({n_free_reported} free dofs, freq = {freq:.6e} Hz, eps_alg = {:.2e})",
        chk.algebraic_residual
    )];

    Ok(SolveResult {
        physics: "dfs".into(),
        study: spec.study.kind().into(),
        order: order as u8,
        dim: 3,
        solutions: vec![Solution {
            label: format!("f = {freq:.4e} Hz"),
            fields,
            cell_fields,
            value: Some(freq),
            ..Default::default()
        }],
        scalars,
        mode_scalars: Vec::new(),
        log,
        seconds: t0.elapsed().as_secs_f64(),
        dofs: n_total,
        diagnostics: Some(diagnostics),
        error_budget: Some(error_budget),
        extensions: None,
    })
}

/// Solves `Study::Magnetodynamic` or `Study::AxisymmetricMagnetodynamic` on a [`Discretisation`].
pub fn solve_magnetodynamic(mesh: &Discretisation, spec: &Problem) -> Result<SolveResult, String> {
    let cm = Mesh::from_solver_mesh(mesh).map_err(|e| e.to_string())?;
    solve_magnetodynamic_mixed(&cm, spec)
}

/// Solves `Study::Magnetodynamic` or `Study::AxisymmetricMagnetodynamic` on any 2D/3D/axisymmetric [`Mesh`].
pub fn solve_magnetodynamic_mixed(mesh: &Mesh, spec: &Problem) -> Result<SolveResult, String> {
    let (freq, formulation, axisymmetric) = match &spec.study {
        Study::Magnetodynamic { freq, formulation } => (*freq, formulation.as_str(), false),
        Study::AxisymmetricMagnetodynamic { freq } => (*freq, "axisymmetric", true),
        other => {
            return Err(format!(
                "solve_magnetodynamic_mixed requires magnetodynamic or axisymmetric_magnetodynamic study, got '{}'",
                other.kind()
            ));
        }
    };
    if !freq.is_finite() || freq < 0.0 {
        return Err(format!("magnetodynamic frequency 'freq' must be finite and >= 0, got {freq}"));
    }
    let mixed = discretise_mixed(mesh).map_err(|e| e.to_string())?;
    validate_curved_tets_mixed(&mixed)?;

    if axisymmetric {
        return solve_2d_magnetodynamic(mesh, &mixed, spec, freq, true);
    }
    match (mesh.dim(), formulation) {
        (2, "auto" | "cross_section") => solve_2d_magnetodynamic(mesh, &mixed, spec, freq, false),
        (3, "auto" | "av_3d") => solve_3d_magnetodynamic(&mixed, spec, freq),
        (2, other) => {
            Err(format!("2D magnetodynamic formulation '{other}' is unsupported (use 'auto' or 'cross_section')"))
        }
        (3, other) => Err(format!("3D magnetodynamic formulation '{other}' is unsupported (use 'auto' or 'av_3d')")),
        (d, _) => Err(format!("magnetodynamics supports 2D and 3D meshes, got {d}D")),
    }
}
