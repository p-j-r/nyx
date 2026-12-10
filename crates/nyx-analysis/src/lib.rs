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
pub mod box_modes;
pub mod canvas;
pub mod capacitance;
pub mod cavity_metrics;
pub mod circuit;
pub mod dissipation;
pub mod epr;
pub mod farfield;
pub mod figure;
pub mod hamiltonian;
pub mod ieee370;
pub mod jones;
pub mod kinetic_inductance;
pub mod macromodel;
pub mod mode_volume;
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
pub mod thermo_optic;
pub mod thermoelastic;
pub mod tls;
pub mod transmission_line;
pub mod uq;
pub mod uq_core;
pub mod view3d;

pub use beam::{
    beam_from_params, beam_overlap, beam_plane_samples, bessel_j, bessel_k, bessel_k_scaled, overlap_beam_applies,
    overlap_beam_with_params, solve_lp_mode, Beam, BeamOverlapAnalysis, BeamShape, LpMode, OverlapReport,
};
pub use box_modes::{
    box_modes, box_modes_applies, box_modes_with_params, BoxLayer, BoxMode, BoxModesAnalysis, BoxModesParams,
    BoxModesReport,
};
pub use capacitance::{
    capacitance_matrix, capacitance_matrix_applies, capacitance_matrix_with_mesh_and_params,
    capacitance_matrix_with_params, extrapolate_open_box_maxwell, inductance_matrix, inductance_matrix_applies,
    CapacitanceMatrixAnalysis, InductanceMatrixAnalysis, OpenBoxExtrapolation,
};
pub use cavity_metrics::{
    cavity_analysis_applies, cavity_metrics, cavity_metrics_with_params, wall_loss, wall_loss_with_params,
    BoundaryWallLoss, CavityMetricsAnalysis, CavityMetricsReport, WallLossAnalysis, WallLossReport,
};
pub use circuit::{
    compute_coherence, export_circuit,
    fem_bridge::{build_circuit_spec_from_fem, circuit_spec_from_rom, FemBridgeOptions, FemJunctionOverlay},
    foster::{
        eval_foster_z_open, synthesize_foster_from_port_data, synthesize_foster_network, FosterMode, FosterNetwork,
        FosterOptions, PortFosterDiagnostic, PortFosterOptions, PortFosterResult,
    },
    inspect_circuit, inspect_circuit_with_rom, quantize_circuit, sweep_circuit, CircuitHandleState,
    CircuitInspectQuery, CircuitQuantizeReport, CircuitSweepAxis, CircuitSweepPoint, CircuitSweepReport,
    CircuitSweepRequest, CoherenceReport, CoherenceRequest, InspectOperatorKind, NoiseChannelRate, PurcellPortInput,
    TlsInterfaceInput,
};
pub use dissipation::{
    dissipation, dissipation_applies, dissipation_with_params, DissipationAnalysis, DissipationReport,
    DomainDissipation, K_B,
};
pub use epr::{epr, epr_applies, epr_with_params, is_nonlinear_port, squid_effective_ej, EprAnalysis, EprReport};
pub use farfield::{
    farfield_applies, farfield_with_params, medium_from_params, sample_surface, surface_flux, surface_from_params,
    CellSampler, Equivalence, FarFieldAnalysis, FieldSelection, Medium, Radiator, SampledSurface, Sampling,
    SurfaceSample, SurfaceSpec, SymmetryPlane, SymmetryWall,
};
pub use hamiltonian::{
    hamiltonian, hamiltonian_applies, hamiltonian_with_params, resolve_sweep_port, FluxSweepPoint, HamiltonianAnalysis,
    HamiltonianReport,
};
pub use ieee370::{compute_p370_quality, P370QualityReport};
pub use jones::{jones, jones_applies, jones_with_params, JonesAnalysis, JonesFreqRow, JonesReport};
pub use kinetic_inductance::{
    kinetic_inductance, kinetic_inductance_applies, kinetic_inductance_with_params,
    kinetic_inductance_with_pec_and_params, KineticInductanceAnalysis, KineticInductanceReport, KineticModeRow,
    LengthSweepFit,
};
pub use macromodel::{
    emit_spice_subcircuit, emit_verilog_a, eval_macromodel_s, fit_s_macromodel, verify_spice_subcircuit_s_matrix,
    MacromodelOptions, MacromodelReport, PassivityReport, PoleResidue,
};
pub use mode_volume::{mode_volume_applies, mode_volume_with_params, ModeVolumeAnalysis};
pub use modes::{analyze_modes, AnalysisOptions, GroupReport, ModeAnalysis, ModeInput, ModeRow, ResolveAxis, Resolved};
pub use network::{
    bbq_from_tabulated_admittance, bbq_from_touchstone_s1p, network, network_applies, network_with_params,
    parse_touchstone_s1p, BbqMode, MixedModeReport, NetworkAnalysis, NetworkReport, QepMode, S21CircleFit,
    TabulatedBbqReport, TouchstoneGrid,
};
pub use optomechanics::{
    average_electro_optic_about_z, average_photoelastic_about_z, compute_brillouin_phonon_heating,
    optomechanics_applies, optomechanics_scan_modes, optomechanics_scan_pairs, optomechanics_scan_triple_resonances,
    optomechanics_with_meshes, optomechanics_with_stokes_meshes, propagate_sbs_envelope, track_mode_index,
    BackwardScatteringRoute, BrillouinHeatingField, BrillouinHeatingParams, OptomechanicsAnalysis,
    OptomechanicsDomainMat, OptomechanicsOptions, OptomechanicsReport, OptomechanicsTripleCandidate,
    SbsPropagationParams, SbsPropagationResult, ScatteringDirection, TripleResonanceOptions, TripleResonanceScanReport,
    HBAR, KB, RIGID_BODY_FREQ_THRESHOLD_HZ,
};
pub use pce::{eval_pce, fit_pce, PceDistribution, PceOptions, PceParamSpec, PceReport};
pub use piezo_resonator::{
    analyze_saw_bloch_sweep, analyze_saw_modes, analyze_saw_pair, mbvd_admittance, piezo_resonator_applies,
    piezo_resonator_with_params, saw_applies, saw_with_params, PiezoModeMetrics, PiezoResonatorAnalysis,
    PiezoResonatorReport, SawAnalysis, SawBlochPoint, SawBlochPointInput, SawBlochSweepReport, SawModeCandidate,
    SawOptions, SawPairReport, SawPolarization, SawResultReport, SawSurface,
};
pub use samples::{classify_axisymmetric_modes, polarization_input, AxisymmetricModeClass, PolarizationInput};
pub use thermo_optic::{thermo_optic_applies, thermo_optic_with_params, ThermoOpticAnalysis};
pub use thermoelastic::{
    thermoelastic_q_applies, thermoelastic_q_with_params, DomainThermoelasticLoss, ThermoelasticQAnalysis,
    ThermoelasticQReport,
};
pub use tls::{
    tls_participation, tls_participation_applies, tls_participation_quasi_electrostatic, tls_participation_with_params,
    tls_r0_plateau_check, QuasiElectrostaticTlsMode, R0PlateauCheck, TlsDistanceBin, TlsParticipationAnalysis,
    TlsReport,
};
pub use transmission_line::{
    transmission_line, transmission_line_applies, transmission_line_with_params,
    transmission_line_with_vacuum_and_params, TransmissionLineAnalysis, TransmissionLineReport,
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

/// Resolves the native [`femcore::mesh::MixedDiscretisation`] for `mesh`.
pub(crate) fn resolve_result_mixed(
    mesh: &Mesh,
    _result: &SolveResult,
) -> Result<femcore::mesh::MixedDiscretisation, Error> {
    nyx_physics::discretise_mixed(mesh)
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
        let axisym =
            if result.study == "axisymmetric_modes" { classify_axisymmetric_modes(mesh, result).ok() } else { None };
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
                let mut row = json!({
                    "mode": i + 1, "label": r.label, "value": [r.neff.0, r.neff.1],
                    "report": r.report.as_ref().map(report), "group": r.group.map(|g| g + 1)
                });
                if let (Some(cls), Some(obj)) = (axisym.as_ref().and_then(|v| v.get(i)), row.as_object_mut()) {
                    obj.insert(
                        "axisymmetric_class".into(),
                        json!({
                            "pol": cls.pol,
                            "m": cls.m,
                            "n_r": cls.n_r,
                            "n_z": cls.n_z,
                            "l_est": cls.l_est,
                            "radial_e_fraction": cls.radial_e_fraction,
                            "azimuthal_fraction": cls.azimuthal_fraction,
                            "label": cls.label,
                        }),
                    );
                }
                row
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
        let mut out = json!({ "value_label": a.value_label, "rows": rows, "groups": groups, "table": a.table() });
        if !a.groups.is_empty() {
            if let Some(obj) = out.as_object_mut() {
                obj.insert(
                    "note".into(),
                    json!("degenerate eigenmodes span an invariant subspace: individual psi_deg linear orientation angles (e.g. +-45 deg) reflect the solver's arbitrary basis choice for symmetric structures; use groups / resolved pair for basis-independent polarization"),
                );
            }
        }
        Ok(out)
    }
}
