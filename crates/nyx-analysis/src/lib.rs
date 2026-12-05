// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx-analysis: analyses of results. An analysis is a function of a `SolveResult` (and the mesh it was solved on); results do not carry an
//! `analysis` of their own (restructure phase 5, ADR 56).
//!
//! * `polarization`: Stokes parameters, Poincare sphere, mode classes and the drawings of them (was `femcore::polarization`)
//! * `modes`: the polarization of a set of modes, the table, the CSV and the degenerate groups (was `femcore::analysis`)
//! * `samples`: the modes of a `SolveResult` as weighted samples of the field (what a mode study of `ems` states in its result)
//! * `capacitance`: multi-terminal Maxwell/mutual capacitance matrix, 3D matched-asymptotic finite-thickness correction, and charging
//!   energy matrix (`capacitance_matrix`) and magnetostatic inductance matrix (`inductance_matrix`) from `dfs` results
//! * `network`: unified multi-port microwave network, QEP, Schur Black-Box Quantization (BBQ), Taubin `S_21` circle-fit, and Touchstone (`.sNp`)
//!
//! `polarization(mesh, result)` is the typed entry point (the window draws from it); `PolarizationAnalysis` is the same through the
//! `Analysis` trait, which returns plain JSON, so that the engine, the window and the MCP server can list and run analyses uniformly. Group
//! index is a later analysis.

pub mod beam;
pub mod bode_fano_core;
pub mod canvas;
pub mod capacitance;
pub mod circuit;
pub mod epr;
pub mod farfield;
pub mod figure;
pub mod hamiltonian;
pub mod macromodel;
pub mod modes;
pub mod modeview;
pub mod network;
pub mod optomechanics;
pub mod passivity;
pub mod pce;
pub mod piezo_resonator;
pub mod polarization;
pub mod raster;
pub mod samples;
pub mod section;
pub mod tls;
pub mod uq;
pub mod uq_core;
pub mod view3d;

pub use beam::{
    beam_from_params, beam_overlap, beam_plane_samples, bessel_j, bessel_k, bessel_k_scaled, overlap_beam_applies,
    overlap_beam_with_params, solve_lp_mode, Beam, BeamOverlapAnalysis, BeamShape, LpMode, OverlapReport,
};
pub use capacitance::{
    capacitance_matrix, capacitance_matrix_applies, capacitance_matrix_with_mesh_and_params,
    capacitance_matrix_with_params, extrapolate_open_box_maxwell, inductance_matrix, inductance_matrix_applies,
    CapacitanceMatrixAnalysis, InductanceMatrixAnalysis, OpenBoxExtrapolation,
};
pub use circuit::{
    compute_coherence, export_circuit,
    fem_bridge::{build_circuit_spec_from_fem, circuit_spec_from_rom, FemBridgeOptions, FemJunctionOverlay},
    foster::{eval_foster_z_open, synthesize_foster_network, FosterMode, FosterNetwork, FosterOptions},
    inspect_circuit, inspect_circuit_with_rom, quantize_circuit, sweep_circuit, CircuitHandleState,
    CircuitInspectQuery, CircuitQuantizeReport, CircuitSweepAxis, CircuitSweepPoint, CircuitSweepReport,
    CircuitSweepRequest, CoherenceReport, CoherenceRequest, InspectOperatorKind, NoiseChannelRate, PurcellPortInput,
    TlsInterfaceInput,
};
pub use epr::{epr, epr_applies, epr_with_params, is_nonlinear_port, squid_effective_ej, EprAnalysis, EprReport};
pub use farfield::{
    farfield_applies, farfield_with_params, medium_from_params, sample_surface, surface_flux, surface_from_params,
    CellSampler, Equivalence, FarFieldAnalysis, FieldSelection, Medium, Radiator, SampledSurface, Sampling,
    SurfaceSample, SurfaceSpec,
};
pub use hamiltonian::{
    hamiltonian, hamiltonian_applies, hamiltonian_with_params, resolve_sweep_port, FluxSweepPoint, HamiltonianAnalysis,
    HamiltonianReport,
};
pub use macromodel::{
    emit_spice_subcircuit, emit_verilog_a, eval_macromodel_s, fit_s_macromodel, verify_spice_subcircuit_s_matrix,
    MacromodelOptions, MacromodelReport, PassivityReport, PoleResidue,
};
pub use modes::{analyze_modes, AnalysisOptions, GroupReport, ModeAnalysis, ModeInput, ModeRow, ResolveAxis, Resolved};
pub use network::{
    network, network_applies, network_with_params, BbqMode, NetworkAnalysis, NetworkReport, QepMode, S21CircleFit,
};
pub use optomechanics::{
    average_photoelastic_about_z, optomechanics_applies, optomechanics_with_meshes, optomechanics_with_stokes_meshes,
    OptomechanicsAnalysis, OptomechanicsDomainMat, OptomechanicsOptions, OptomechanicsReport, ScatteringDirection,
    HBAR,
};
pub use pce::{eval_pce, fit_pce, PceDistribution, PceOptions, PceParamSpec, PceReport};
pub use piezo_resonator::{
    mbvd_admittance, piezo_resonator_applies, piezo_resonator_with_params, PiezoModeMetrics, PiezoResonatorAnalysis,
    PiezoResonatorReport,
};
pub use samples::{polarization_input, PolarizationInput};
pub use tls::{
    tls_participation, tls_participation_applies, tls_participation_quasi_electrostatic, tls_participation_with_params,
    tls_r0_plateau_check, QuasiElectrostaticTlsMode, R0PlateauCheck, TlsParticipationAnalysis, TlsReport,
};
pub use uq::{
    ambegaokar_baratoff_ej_hz, uq_cqed, uq_cqed_applies, uq_cqed_with_companion_and_params,
    uq_cqed_with_mesh_and_params, uq_cqed_with_params, UqCqedAnalysis, UqCqedReport,
};
pub use uq_core::{outer_pbox, AleatoricEstimate, EpistemicInterval, PBoxEnvelope, UqParameterSpec, UqQuantity};

use nyx_physics::{Error, Mesh, SolveResult};
use serde_json::{json, Value};

/// Selects the [`femcore::fem_mixed::LagrangeSpace`] matching padded cell-field stride `nloc` on `mixed`.
pub(crate) fn infer_cell_field_space(
    mixed: &femcore::mesh::MixedDiscretisation,
    nloc: usize,
) -> Result<femcore::fem_mixed::LagrangeSpace, Error> {
    use femcore::fem_mixed::LagrangeSpace;
    for space in [LagrangeSpace::Order1, LagrangeSpace::Order2Serendipity, LagrangeSpace::Order2Tensor] {
        if mixed.max_lagrange_nloc(space) == nloc {
            return Ok(space);
        }
    }
    Err(Error::invalid(format!(
        "{nloc} nodes per cell does not match Order1 ({}), Order2Serendipity ({}), or Order2Tensor ({}) on this {}D mesh",
        mixed.max_lagrange_nloc(LagrangeSpace::Order1),
        mixed.max_lagrange_nloc(LagrangeSpace::Order2Serendipity),
        mixed.max_lagrange_nloc(LagrangeSpace::Order2Tensor),
        mixed.dim
    )))
}

/// Resolves the [`femcore::mesh::MixedDiscretisation`] matching `result`'s stored fields,
/// preferring native `discretise_mixed` and falling back to split simplex discretisation only for
/// legacy pre-mixed results whose cell/DOF arrays match `mesh.discretise()`.
pub(crate) fn resolve_result_mixed(
    mesh: &Mesh,
    result: &SolveResult,
) -> Result<femcore::mesh::MixedDiscretisation, Error> {
    use femcore::mesh::cells::CellType;
    let mixed = nyx_physics::discretise_mixed(mesh)?;
    if !mixed.is_pure_simplex() {
        if let Some(sol) = result.solutions.first() {
            let matches_mixed = if let Some(cf) = sol.cell_fields.first() {
                cf.nloc > 0 && cf.re.len() == mixed.n_cells() * cf.nloc
            } else if let Some(f) = sol.fields.first() {
                let ord = f.sample_order.map(|o| o as usize).unwrap_or_else(|| result.field_sample_order());
                let comps = f.components.len().max(1);
                let n1 = mixed.n_points();
                let n2s = n1 + mixed.n_edges();
                let n2t = if mixed.dim == 2 {
                    n2s + mixed.cell_types.iter().filter(|&&t| t == CellType::Quad).count()
                } else {
                    n2s + mixed.n_quad_faces() + mixed.cell_types.iter().filter(|&&t| t == CellType::Hex).count()
                };
                let expected = if ord <= 1 { n1 } else { n2s };
                f.values.len() == expected * comps || (ord > 1 && f.values.len() == n2t * comps)
            } else {
                true
            };
            if !matches_mixed {
                let simp = nyx_physics::discretise(mesh)?;
                return femcore::mesh::MixedDiscretisation::from_simplex_mesh(&simp).map_err(Error::invalid);
            }
        }
    }
    Ok(mixed)
}

/// One analysis: a name, a test of whether it applies to a result, and the run, which returns plain JSON data.
pub trait Analysis: Send + Sync {
    /// Short identifier (`polarization`).
    fn id(&self) -> &'static str;
    fn name(&self) -> &'static str;
    /// True when the result has what the analysis needs (a mode study with an electric field, ...).
    fn applies_to(&self, result: &SolveResult) -> bool;
    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error>;
    /// Runs the analysis with optional JSON parameters (`params`); defaults to `self.run`.
    fn run_with_params(&self, mesh: &Mesh, result: &SolveResult, _params: &Value) -> Result<Value, Error> {
        self.run(mesh, result)
    }
}

/// The polarization of the modes of `result`, solved on `mesh`.
pub fn polarization(mesh: &Mesh, result: &SolveResult) -> Result<ModeAnalysis, Error> {
    let input = polarization_input(mesh, result)?;
    Ok(analyze_modes(&input.modes, &input.options))
}

/// Whether `polarization` can analyse `result`.
pub fn polarization_applies(result: &SolveResult) -> bool {
    samples::applies(result)
}

/// The polarization analysis behind the `Analysis` trait.
pub struct PolarizationAnalysis;

impl Analysis for PolarizationAnalysis {
    fn id(&self) -> &'static str {
        "polarization"
    }

    fn name(&self) -> &'static str {
        "Polarization of the modes"
    }

    fn applies_to(&self, result: &SolveResult) -> bool {
        samples::applies(result)
    }

    fn run(&self, mesh: &Mesh, result: &SolveResult) -> Result<Value, Error> {
        let a = polarization(mesh, result)?;
        let report = |m: &polarization::ModeReport| {
            json!({
                "class": m.class.label(), "s": m.sphere, "dop": m.dop, "chi_deg": m.chi_deg, "psi_deg": m.psi_deg,
                "te_fraction": m.te_fraction, "long_fraction": m.long_fraction
            })
        };
        let rows: Vec<Value> = a
            .rows
            .iter()
            .enumerate()
            .map(|(i, r)| {
                json!({
                    "mode": i + 1, "label": r.label, "value": [r.neff.0, r.neff.1],
                    "report": r.report.as_ref().map(report), "group": r.group.map(|g| g + 1)
                })
            })
            .collect();
        let groups: Vec<Value> = a
            .groups
            .iter()
            .map(|g| {
                json!({
                    "members": g.members.iter().map(|i| i + 1).collect::<Vec<_>>(),
                    "invariant": g.invariant.as_ref().map(report), "overlap": g.overlap, "note": g.note
                })
            })
            .collect();
        Ok(json!({ "value_label": a.value_label, "rows": rows, "groups": groups, "table": a.table() }))
    }
}
