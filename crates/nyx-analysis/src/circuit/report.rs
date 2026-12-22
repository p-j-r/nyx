// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! High-level superconducting circuit quantization pipeline (`quantize_circuit`),
//! handle-backed inspection & export (`inspect_circuit`, `export_circuit`),
//! and deterministic parallel 1D/2D parameter sweeps (`sweep_circuit`).

use crate::circuit::assemble::{solve_ir_spectrum_targeted, SpectrumSolution, MAX_HILBERT_DIM};
use crate::circuit::basis::{build_mode_bases, ModeBasis};
use crate::circuit::bode_fano::{compute_bode_fano_bounds, BodeFanoRequest};
use crate::circuit::bounds::compute_spectral_bounds;
use crate::circuit::deprit::{analyze_circuit_deprit, DepritRequest};
use crate::circuit::dynamics::{optimize_circuit_krotov, time_evolve_circuit, KrotovOptions, TimeEvolveRequest};
use crate::circuit::effective::{
    analyze_bare_and_dissipation, analyze_spectrum, compute_csm_multi_block, compute_matrix_elements,
    compute_spectral_derivatives, CsmBlockSpec, DerivativeResult, InspectOperatorKind, InspectOperatorTarget,
    SpectralSummary,
};
use crate::circuit::floquet::{compute_floquet_analysis, FloquetRequest};
use crate::circuit::hd::{
    default_static_hierarchy, solve_adaptive_ml_mctdh, solve_hierarchical_targeted, validate_hierarchy, SolvedHdNode,
};
use crate::circuit::instanton::{analyze_circuit_instanton, InstantonRequest};
use crate::circuit::ir::{compile_hamiltonian_ir, CircuitDerivParam, HamiltonianIr};
use crate::circuit::kyp::synthesize_kyp_multiport;
use crate::circuit::noise::{compute_coherence, CoherenceRequest};
use crate::circuit::open_system::{compute_open_system, OpenSystemRequest};
use crate::circuit::transform::{transform_circuit, TransformSummary, TransformedCircuit};
use crate::circuit::weyl::analyze_effective_hamiltonian_gate;
use femcore::par::map_chunks;
use nyx_physics::{CircuitBranchKind, CircuitRom, CircuitSpec, Error, ExtendedBasis};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};

const MAX_SUMMARY_BYTES: usize = 48 * 1024;
const TARGET_SUMMARY_BYTES: usize = 16 * 1024;

fn default_chi_convention() -> String {
    "full_shift_2chi".to_string()
}

/// Summary report produced by `quantize_circuit`.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CircuitQuantizeReport {
    #[serde(skip_serializing_if = "Option::is_none")]
    pub circuit_name: Option<String>,
    pub solver_used: String,
    pub used_hierarchy: bool,
    pub hilbert_dim: usize,
    pub reduced_dim: usize,
    pub iterations: usize,
    pub max_residual: f64,
    pub basis_cutoffs_used: Vec<usize>,
    pub adaptive_retried: bool,
    pub transform: TransformSummary,
    pub spectrum: SpectralSummary,
    #[serde(default)]
    pub bare_freqs_hz: Vec<f64>,
    #[serde(default)]
    pub g_matrix_hz: Vec<Vec<f64>>,
    #[serde(default)]
    pub kappa_hz: Vec<f64>,
    #[serde(default)]
    pub t1_purcell_s: Option<f64>,
    #[serde(default = "default_chi_convention")]
    pub chi_convention: String,
}

impl CircuitQuantizeReport {
    /// Serializes a compact JSON summary kept within `[16 KiB, 48 KiB]` for engine/MCP tool responses.
    pub fn to_summary_json(&self) -> Value {
        let mut val = serde_json::to_value(self).unwrap_or_else(|_| json!({}));
        let sp = &self.spectrum;
        if let Some(spec) = val.get_mut("spectrum").and_then(Value::as_object_mut) {
            let opt_vec = |vals: &[f64], flags: &[bool]| -> Value {
                json!(vals
                    .iter()
                    .enumerate()
                    .map(|(i, &v)| flags.get(i).copied().unwrap_or(true).then_some(v))
                    .collect::<Vec<_>>())
            };
            spec.insert("f01_hz".into(), opt_vec(&sp.f01_hz, &sp.labeled_modes));
            spec.insert("f12_hz".into(), opt_vec(&sp.f12_hz, &sp.f12_labeled));
            spec.insert("f02_hz".into(), opt_vec(&sp.f02_hz, &sp.f12_labeled));
            spec.insert("alpha_hz".into(), opt_vec(&sp.alpha_hz, &sp.f12_labeled));
            let chi_opt: Vec<Vec<Option<f64>>> = sp
                .chi_matrix_hz
                .iter()
                .enumerate()
                .map(|(a, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(b, &v)| {
                            let ok = if a == b {
                                sp.labeled_modes.get(a).copied().unwrap_or(true)
                            } else {
                                sp.chi_labeled.get(a).and_then(|r| r.get(b)).copied().unwrap_or(true)
                            };
                            ok.then_some(v)
                        })
                        .collect()
                })
                .collect();
            spec.insert("chi_matrix_hz".into(), json!(chi_opt));
        }
        let serialized_len = |v: &Value| serde_json::to_vec(v).map_or(0, |b| b.len());

        if serialized_len(&val) > TARGET_SUMMARY_BYTES {
            if let Some(obj) = val.as_object_mut() {
                if let Some(spec) = obj.get_mut("spectrum").and_then(Value::as_object_mut) {
                    if serialized_len(&json!(spec)) > TARGET_SUMMARY_BYTES / 2 {
                        if let Some(arr) = spec.get_mut("evals_hz").and_then(Value::as_array_mut) {
                            arr.truncate(16);
                        }
                        if let Some(arr) = spec.get_mut("evals_rel_hz").and_then(Value::as_array_mut) {
                            arr.truncate(16);
                        }
                    }
                }
            }
        }
        if serialized_len(&val) > MAX_SUMMARY_BYTES {
            if let Some(obj) = val.as_object_mut() {
                if let Some(spec) = obj.get_mut("spectrum").and_then(Value::as_object_mut) {
                    spec.insert("h_eff".into(), Value::String("truncated_use_circuit_inspect".into()));
                }
            }
        }
        val
    }
}

/// Persistent handle state retained in engine LRU cache for zero-resolve inspect/export queries.
#[derive(Clone, Debug)]
pub struct CircuitHandleState {
    pub spec: CircuitSpec,
    pub tc: TransformedCircuit,
    pub bases: Vec<ModeBasis>,
    pub ir: HamiltonianIr,
    pub solution: SpectrumSolution,
    pub hd_root: Option<SolvedHdNode>,
    pub report: CircuitQuantizeReport,
}

/// Inspection query dispatched on a previously solved `CircuitHandleState`.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(tag = "query", rename_all = "snake_case")]
pub enum CircuitInspectQuery {
    Levels,
    EffectiveHamiltonian,
    Basis,
    MatrixElement {
        operator: InspectOperatorKind,
        #[serde(default)]
        mode: Option<usize>,
        #[serde(default)]
        junction: Option<String>,
        #[serde(default)]
        n_states: Option<usize>,
    },
    Derivative {
        param_kind: String,
        param_key: String,
    },
    Coherence {
        #[serde(default)]
        request: Box<CoherenceRequest>,
    },
    GateInvariants {
        #[serde(default)]
        gate_time_s: Option<f64>,
    },
    SpectralBounds {
        #[serde(default)]
        max_levels: Option<usize>,
    },
    BlockDiagonalize {
        blocks: Vec<CsmBlockSpec>,
    },
    Floquet {
        request: Box<FloquetRequest>,
    },
    BodeFano {
        #[serde(default)]
        request: Box<BodeFanoRequest>,
    },
    KypSynthesis {
        #[serde(default)]
        g_gyr_r: Option<Vec<Vec<f64>>>,
    },
    TimeEvolve {
        #[serde(default)]
        request: Box<TimeEvolveRequest>,
    },
    KrotovOptimize {
        #[serde(default)]
        options: Box<KrotovOptions>,
    },
    OpenSystem {
        #[serde(default)]
        request: Box<OpenSystemRequest>,
    },
    Instanton {
        #[serde(default)]
        request: Box<InstantonRequest>,
    },
    DepritNormalForm {
        #[serde(default)]
        request: Box<DepritRequest>,
    },
}

/// One sweep axis targeting a named circuit parameter.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CircuitSweepAxis {
    pub param_kind: String,
    pub param_key: String,
    pub values: Vec<f64>,
}

/// 1D or 2D sweep specification evaluated deterministically in parallel.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CircuitSweepRequest {
    pub axis_a: CircuitSweepAxis,
    #[serde(default)]
    pub axis_b: Option<CircuitSweepAxis>,
    #[serde(default)]
    pub with_derivative: bool,
}

/// Single evaluated sweep grid point.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CircuitSweepPoint {
    pub i: usize,
    pub j: usize,
    pub param_a: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub param_b: Option<f64>,
    pub evals_rel_hz: Vec<f64>,
    pub f01_hz: Vec<f64>,
    pub alpha_hz: Vec<f64>,
    pub chi_matrix_hz: Vec<Vec<f64>>,
    pub max_boundary_occupation: f64,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub derivative: Option<DerivativeResult>,
}

/// Output summary of a 1D/2D circuit sweep.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CircuitSweepReport {
    pub axis_a_kind: String,
    pub axis_a_key: String,
    pub axis_a_values: Vec<f64>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis_b_kind: Option<String>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub axis_b_key: Option<String>,
    #[serde(skip_serializing_if = "Vec::is_empty")]
    pub axis_b_values: Vec<f64>,
    pub points: Vec<CircuitSweepPoint>,
}

fn solve_once(
    spec: &CircuitSpec,
    tc: &TransformedCircuit,
    adaptive_retried: bool,
) -> Result<(CircuitQuantizeReport, CircuitHandleState), Error> {
    let bases = build_mode_bases(tc, spec)?;
    let ir = compile_hamiltonian_ir(tc, &bases)?;
    let n_modes = bases.len();
    let basis_cutoffs_used: Vec<usize> = bases.iter().map(ModeBasis::dim).collect();
    let mut extra_warnings = Vec::new();

    let (solution, hd_root, used_hierarchy, reduced_dim) = if spec.basis.adaptive_hd
        && (spec.basis.hierarchy.is_some() || ir.d_tot > MAX_HILBERT_DIM || n_modes >= 2)
    {
        let tree = if let Some(ref explicit) = spec.basis.hierarchy {
            validate_hierarchy(explicit, n_modes)?;
            explicit.clone()
        } else {
            default_static_hierarchy(&ir, spec.basis.n_evals)
        };
        let (root, diag) = solve_adaptive_ml_mctdh(
            &ir,
            &tree,
            spec.basis.n_evals,
            spec.basis.eigensolver,
            spec.basis.tol,
            spec.basis.target_energy_hz,
            1.0e-4,
            4,
        )?;
        if !diag.converged {
            extra_warnings.push(format!(
                "adaptive ML-MCTDH stopped after {} iterations with max natural-orbital tail weight {:.3e} > 1e-4",
                diag.iterations, diag.max_discarded_natural_orbital_weight
            ));
        }
        let rdim = root.ir.d_tot;
        let sol = root.solution.clone();
        (sol, Some(root), true, rdim)
    } else if let Some(ref tree) = spec.basis.hierarchy {
        validate_hierarchy(tree, n_modes)?;
        let root = solve_hierarchical_targeted(
            &ir,
            tree,
            spec.basis.n_evals,
            spec.basis.eigensolver,
            spec.basis.tol,
            true,
            spec.basis.target_energy_hz,
        )?;
        let rdim = root.ir.d_tot;
        let sol = root.solution.clone();
        (sol, Some(root), true, rdim)
    } else if ir.d_tot > MAX_HILBERT_DIM {
        let auto_tree = default_static_hierarchy(&ir, spec.basis.n_evals);
        extra_warnings.push(format!(
            "flat Hilbert dimension {} > {MAX_HILBERT_DIM}; automatically switched to static Hierarchical Diagonalization",
            ir.d_tot
        ));
        let root = solve_hierarchical_targeted(
            &ir,
            &auto_tree,
            spec.basis.n_evals,
            spec.basis.eigensolver,
            spec.basis.tol,
            true,
            spec.basis.target_energy_hz,
        )?;
        let rdim = root.ir.d_tot;
        let sol = root.solution.clone();
        (sol, Some(root), true, rdim)
    } else {
        let sol = solve_ir_spectrum_targeted(
            &ir,
            spec.basis.n_evals,
            spec.basis.eigensolver,
            spec.basis.tol,
            spec.basis.target_energy_hz,
        )?;
        (sol, None, false, ir.d_tot)
    };

    let mut spectrum = analyze_spectrum(&bases, &ir, &solution, hd_root.as_ref())?;
    spectrum.warnings.extend(extra_warnings);
    let lin_diss = analyze_bare_and_dissipation(tc, &spectrum)?;

    let report = CircuitQuantizeReport {
        circuit_name: spec.name.clone(),
        solver_used: solution.solver_used.clone(),
        used_hierarchy,
        hilbert_dim: ir.d_tot,
        reduced_dim,
        iterations: solution.iterations,
        max_residual: solution.max_residual,
        basis_cutoffs_used,
        adaptive_retried,
        transform: tc.summary.clone(),
        spectrum,
        bare_freqs_hz: lin_diss.bare_freqs_hz,
        g_matrix_hz: lin_diss.g_matrix_hz,
        kappa_hz: lin_diss.kappa_hz,
        t1_purcell_s: lin_diss.t1_purcell_s,
        chi_convention: default_chi_convention(),
    };

    let state =
        CircuitHandleState { spec: spec.clone(), tc: tc.clone(), bases, ir, solution, hd_root, report: report.clone() };
    Ok((report, state))
}

/// Runs the full superconducting circuit quantization pipeline:
/// graph/irrotational gauge -> 3-stage unimodular transform -> spectral IR -> dense/LOBPCG/HD solve
/// -> optional one-shot adaptive cutoff refinement -> Hungarian labeling & Unitary Löwdin `H_eff`.
pub fn quantize_circuit(spec: &CircuitSpec) -> Result<(CircuitQuantizeReport, CircuitHandleState), Error> {
    let tc = transform_circuit(spec)?;
    let (mut report, mut state) = solve_once(spec, &tc, false)?;

    if spec.basis.adaptive_ho_cutoff && report.spectrum.max_boundary_occupation > 1.0e-4 {
        let mut bumped_spec = spec.clone();
        let mut changed = false;
        for (m, &occ) in report.spectrum.boundary_occupation_by_mode.iter().enumerate() {
            if occ > 1.0e-4 {
                let cur = state.bases[m].dim();
                let next_raw = (cur + (cur / 2).max(8)).min(161);
                let next = match &state.bases[m] {
                    ModeBasis::Periodic { .. } => {
                        if next_raw % 2 == 0 {
                            next_raw + 1
                        } else {
                            next_raw
                        }
                    }
                    ModeBasis::Harmonic { .. }
                    | ModeBasis::SincDvr { .. }
                    | ModeBasis::PoDvr { .. }
                    | ModeBasis::ZakModular { .. } => next_raw,
                };
                if next > cur {
                    bumped_spec.basis.mode_cutoffs.insert(m, next);
                    changed = true;
                }
            }
        }
        if !changed && spec.basis.extended_basis == ExtendedBasis::Harmonic {
            bumped_spec.basis.n_ho_cut = (spec.basis.n_ho_cut + 12).min(160);
            changed = bumped_spec.basis.n_ho_cut > spec.basis.n_ho_cut;
        }
        if changed {
            (report, state) = solve_once(&bumped_spec, &tc, true)?;
        }
    }

    Ok((report, state))
}

/// Parses `(param_kind, param_key)` into a canonical `CircuitDerivParam`.
pub fn parse_deriv_param(param_kind: &str, param_key: &str) -> Result<CircuitDerivParam, Error> {
    match param_kind {
        "flux_phi0" | "flux" => Ok(CircuitDerivParam::FluxPhi0(param_key.to_string())),
        "ej_hz" | "ej" | "e_j_hz" => Ok(CircuitDerivParam::JunctionEj(param_key.to_string())),
        "offset_charge" | "n_g" | "ng" => Ok(CircuitDerivParam::OffsetCharge(param_key.to_string())),
        other => Err(Error::invalid(format!(
            "unsupported circuit derivative param_kind '{other}' (expected 'flux_phi0', 'ej_hz', or 'offset_charge')"
        ))),
    }
}

/// Queries a solved circuit handle for levels, effective Hamiltonian, basis stats,
/// operator matrix elements, Hellmann–Feynman/SOS spectral derivatives, or coherence.
pub fn inspect_circuit(state: &CircuitHandleState, query: &CircuitInspectQuery) -> Result<Value, Error> {
    inspect_circuit_with_rom(state, query, None)
}

/// Same as [`inspect_circuit`], supplying an optional passive `CircuitRom` for `coherence` Purcell evaluation.
pub fn inspect_circuit_with_rom(
    state: &CircuitHandleState,
    query: &CircuitInspectQuery,
    rom: Option<&CircuitRom>,
) -> Result<Value, Error> {
    match query {
        CircuitInspectQuery::Levels => {
            let sp = &state.report.spectrum;
            let opt_vec = |vals: &[f64], flags: &[bool]| -> Vec<Option<f64>> {
                vals.iter().enumerate().map(|(i, &v)| flags.get(i).copied().unwrap_or(true).then_some(v)).collect()
            };
            let chi_opt: Vec<Vec<Option<f64>>> = sp
                .chi_matrix_hz
                .iter()
                .enumerate()
                .map(|(a, row)| {
                    row.iter()
                        .enumerate()
                        .map(|(b, &v)| {
                            let ok = if a == b {
                                sp.labeled_modes.get(a).copied().unwrap_or(true)
                            } else {
                                sp.chi_labeled.get(a).and_then(|r| r.get(b)).copied().unwrap_or(true)
                            };
                            ok.then_some(v)
                        })
                        .collect()
                })
                .collect();
            Ok(json!({
                "evals_hz": sp.evals_hz,
                "evals_rel_hz": sp.evals_rel_hz,
                "f01_hz": opt_vec(&sp.f01_hz, &sp.labeled_modes),
                "f12_hz": opt_vec(&sp.f12_hz, &sp.f12_labeled),
                "f02_hz": opt_vec(&sp.f02_hz, &sp.f12_labeled),
                "alpha_hz": opt_vec(&sp.alpha_hz, &sp.f12_labeled),
                "chi_matrix_hz": chi_opt,
                "labeled_modes": sp.labeled_modes,
                "labeled_states": sp.labeled_states,
                "min_label_overlap": sp.min_label_overlap,
                "warnings": sp.warnings,
            }))
        }
        CircuitInspectQuery::EffectiveHamiltonian => Ok(json!({
            "h_eff": state.report.spectrum.h_eff,
        })),
        CircuitInspectQuery::Basis => Ok(json!({
            "solver_used": state.report.solver_used,
            "used_hierarchy": state.report.used_hierarchy,
            "hilbert_dim": state.report.hilbert_dim,
            "reduced_dim": state.report.reduced_dim,
            "basis_cutoffs_used": state.report.basis_cutoffs_used,
            "boundary_occupation_by_mode": state.report.spectrum.boundary_occupation_by_mode,
            "max_boundary_occupation": state.report.spectrum.max_boundary_occupation,
            "transform": state.report.transform,
            "warnings": state.report.spectrum.warnings,
        })),
        CircuitInspectQuery::MatrixElement { operator, mode, junction, n_states } => {
            let target = match (junction, mode) {
                (Some(j), _) => InspectOperatorTarget::Junction(j.clone()),
                (None, Some(m)) => InspectOperatorTarget::Mode(*m),
                (None, None) => {
                    return Err(Error::invalid(
                        "matrix_element query requires either `mode` (0..n_modes) or `junction` branch name",
                    ));
                }
            };
            let n_keep = n_states.unwrap_or(state.solution.evecs.len()).max(1);
            let res = compute_matrix_elements(
                &state.tc,
                &state.bases,
                &state.ir,
                &state.solution,
                state.hd_root.as_ref(),
                *operator,
                &target,
                n_keep,
            )?;
            serde_json::to_value(res).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::Derivative { param_kind, param_key } => {
            let p = parse_deriv_param(param_kind, param_key)?;
            let deriv = compute_spectral_derivatives(
                &state.spec,
                &state.tc,
                &state.bases,
                &state.solution,
                state.hd_root.as_ref(),
                &state.report.spectrum,
                &p,
            )?;
            serde_json::to_value(deriv).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::Coherence { request } => {
            let rep = compute_coherence(state, request, rom)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::GateInvariants { gate_time_s } => {
            let h_eff = state.report.spectrum.h_eff.as_ref().ok_or_else(|| {
                Error::invalid(
                    "gate_invariants requires a 4x4 two-qubit computational effective Hamiltonian (`h_eff` is unavailable)",
                )
            })?;
            let rep = analyze_effective_hamiltonian_gate(h_eff, *gate_time_s)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::SpectralBounds { max_levels } => {
            let rep = compute_spectral_bounds(&state.ir, &state.solution, *max_levels)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::BlockDiagonalize { blocks } => {
            let rep = compute_csm_multi_block(&state.tc, &state.bases, &state.ir, &state.solution, blocks)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::Floquet { request } => {
            let rep = compute_floquet_analysis(state, request)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::BodeFano { request } => {
            let rep = compute_bode_fano_bounds(rom, request)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::KypSynthesis { g_gyr_r } => {
            let rom_ref = rom.ok_or_else(|| {
                Error::invalid("kyp_synthesis query requires a passive CircuitRom supplied via `em_slot`")
            })?;
            let rep = synthesize_kyp_multiport(rom_ref, g_gyr_r.as_deref())?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::TimeEvolve { request } => {
            let rep = time_evolve_circuit(state, request)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::KrotovOptimize { options } => {
            let rep = optimize_circuit_krotov(state, options)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::OpenSystem { request } => {
            let rep = compute_open_system(state, request)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::Instanton { request } => {
            let rep = analyze_circuit_instanton(&state.tc, request)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
        CircuitInspectQuery::DepritNormalForm { request } => {
            let rep = analyze_circuit_deprit(&state.tc, request)?;
            serde_json::to_value(rep).map_err(|e| Error::invalid(e.to_string()))
        }
    }
}

/// Serializes full circuit quantization results into `"json"` or `"csv"` text.
pub fn export_circuit(state: &CircuitHandleState, format: &str) -> Result<String, Error> {
    match format.to_ascii_lowercase().as_str() {
        "json" => serde_json::to_string_pretty(&state.report).map_err(|e| Error::invalid(e.to_string())),
        "csv" => {
            let mut out = String::from("level,energy_hz,energy_rel_hz\n");
            for (k, (&e_abs, &e_rel)) in
                state.report.spectrum.evals_hz.iter().zip(&state.report.spectrum.evals_rel_hz).enumerate()
            {
                out.push_str(&format!("{k},{e_abs:.15e},{e_rel:.15e}\n"));
            }
            Ok(out)
        }
        other => Err(Error::invalid(format!("unsupported circuit export format '{other}' (expected 'json' or 'csv')"))),
    }
}

fn apply_sweep_param(spec: &mut CircuitSpec, param_kind: &str, param_key: &str, val: f64) -> Result<(), Error> {
    if !val.is_finite() {
        return Err(Error::invalid(format!("sweep value for {param_kind}:{param_key} must be finite, got {val}")));
    }
    match param_kind {
        "flux_phi0" | "flux" => {
            spec.loop_flux_phi0.insert(param_key.to_string(), val);
        }
        "offset_charge" | "n_g" | "ng" => {
            spec.offset_charges.insert(param_key.to_string(), val);
        }
        "ej_hz" | "ej" | "e_j_hz" => {
            let mut found = false;
            for b in &mut spec.branches {
                if b.name == param_key {
                    if let CircuitBranchKind::Junction { e_j_hz, .. } = &mut b.kind {
                        *e_j_hz = val;
                        found = true;
                        break;
                    }
                }
            }
            if !found {
                return Err(Error::invalid(format!("junction branch '{param_key}' not found in sweep")));
            }
        }
        "c_f" => {
            let mut found = false;
            for b in &mut spec.branches {
                if b.name == param_key {
                    match &mut b.kind {
                        CircuitBranchKind::Capacitor { c_f } => {
                            *c_f = val;
                            found = true;
                            break;
                        }
                        CircuitBranchKind::Junction { c_j_f, .. } => {
                            *c_j_f = val;
                            found = true;
                            break;
                        }
                        CircuitBranchKind::Inductor { .. }
                        | CircuitBranchKind::Resistor { .. }
                        | CircuitBranchKind::Port { .. } => {}
                    }
                }
            }
            if !found {
                return Err(Error::invalid(format!("capacitive branch '{param_key}' not found in sweep")));
            }
        }
        "r_ohm" => {
            let mut found = false;
            for b in &mut spec.branches {
                if b.name == param_key {
                    if let CircuitBranchKind::Resistor { r_ohm } = &mut b.kind {
                        *r_ohm = val;
                        found = true;
                        break;
                    }
                }
            }
            if !found {
                return Err(Error::invalid(format!("resistor branch '{param_key}' not found in sweep")));
            }
        }
        "z0_ohm" => {
            let mut found = false;
            for b in &mut spec.branches {
                if b.name == param_key {
                    if let CircuitBranchKind::Port { z0_ohm } = &mut b.kind {
                        *z0_ohm = val;
                        found = true;
                        break;
                    }
                }
            }
            if !found {
                return Err(Error::invalid(format!("port branch '{param_key}' not found in sweep")));
            }
        }
        "l_h" => {
            let mut found = false;
            for b in &mut spec.branches {
                if b.name == param_key {
                    if let CircuitBranchKind::Inductor { l_h } = &mut b.kind {
                        *l_h = val;
                        found = true;
                        break;
                    }
                }
            }
            if !found {
                return Err(Error::invalid(format!("inductor branch '{param_key}' not found in sweep")));
            }
        }
        other => {
            return Err(Error::invalid(format!(
                "unsupported sweep param_kind '{other}' (expected 'flux_phi0', 'offset_charge', 'ej_hz', 'c_f', or 'l_h')"
            )));
        }
    }
    Ok(())
}

/// Runs a deterministic parallel 1D or 2D parameter sweep over `spec`.
pub fn sweep_circuit(spec: &CircuitSpec, req: &CircuitSweepRequest) -> Result<CircuitSweepReport, Error> {
    if req.axis_a.values.is_empty() {
        return Err(Error::invalid("sweep axis_a values must not be empty"));
    }
    if let Some(ref ab) = req.axis_b {
        if ab.values.is_empty() {
            return Err(Error::invalid("sweep axis_b values must not be empty"));
        }
    }

    let n_a = req.axis_a.values.len();
    let n_b = req.axis_b.as_ref().map_or(1, |b| b.values.len());
    let mut coords = Vec::with_capacity(n_a * n_b);
    for i in 0..n_a {
        for j in 0..n_b {
            coords.push((i, j));
        }
    }

    let deriv_param = if req.with_derivative {
        Some(parse_deriv_param(&req.axis_a.param_kind, &req.axis_a.param_key)?)
    } else {
        None
    };

    let results: Vec<Result<CircuitSweepPoint, Error>> = map_chunks(&coords, 1, |chunk| {
        let &(i, j) = &chunk[0];
        let va = req.axis_a.values[i];
        let vb = req.axis_b.as_ref().map(|b| b.values[j]);
        let mut pspec = spec.clone();
        apply_sweep_param(&mut pspec, &req.axis_a.param_kind, &req.axis_a.param_key, va)?;
        if let (Some(ref ab), Some(vb_val)) = (&req.axis_b, vb) {
            apply_sweep_param(&mut pspec, &ab.param_kind, &ab.param_key, vb_val)?;
        }
        let (rep, st) = quantize_circuit(&pspec)?;
        let deriv = match deriv_param {
            Some(ref dp) => Some(compute_spectral_derivatives(
                &st.spec,
                &st.tc,
                &st.bases,
                &st.solution,
                st.hd_root.as_ref(),
                &st.report.spectrum,
                dp,
            )?),
            None => None,
        };
        Ok(CircuitSweepPoint {
            i,
            j,
            param_a: va,
            param_b: vb,
            evals_rel_hz: rep.spectrum.evals_rel_hz,
            f01_hz: rep.spectrum.f01_hz,
            alpha_hz: rep.spectrum.alpha_hz,
            chi_matrix_hz: rep.spectrum.chi_matrix_hz,
            max_boundary_occupation: rep.spectrum.max_boundary_occupation,
            derivative: deriv,
        })
    });

    let mut points = Vec::with_capacity(results.len());
    for r in results {
        points.push(r?);
    }

    Ok(CircuitSweepReport {
        axis_a_kind: req.axis_a.param_kind.clone(),
        axis_a_key: req.axis_a.param_key.clone(),
        axis_a_values: req.axis_a.values.clone(),
        axis_b_kind: req.axis_b.as_ref().map(|b| b.param_kind.clone()),
        axis_b_key: req.axis_b.as_ref().map(|b| b.param_key.clone()),
        axis_b_values: req.axis_b.as_ref().map_or_else(Vec::new, |b| b.values.clone()),
        points,
    })
}
