// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx-ems: electromagnetic waves (`ems`, ADR 12): guided modes of a 2D cross-section (real or complex, with absorbing layers and
//! tilted crystals), axisymmetric modes, and the eigenfrequencies of 3D cavities and Floquet cells.
//!
//! The crate holds the typed problem (`problem`, decoded from the envelope by `problem::decode`), the kernels in the three stages of ADR 9
//! (`modes`: real waveguide modes, `modes_complex`: complex modes with PML or a tilted crystal, `axisym`: bodies of revolution,
//! `cavity`: 3D eigenfrequencies; `optical`: the modes as a field-evaluable set, for tests of the fields) and the `Physics`
//! implementation below. Moved here from `femcore::{ems, ems_pml, ems_axisym, ems3d}` in restructure phase 4 (ADR 41, 45). The study is named
//! in the problem (waveguide `modes` versus `cavity`), not guessed from the mesh dimension (ROUGH_SPOTS R10).
//!
//! The polarization of the modes is not computed here (phase 5, ADR 56): a mode study puts the complex field of every mode in its cell fields
//! and states its frame in the scalar `field frame` (`nyx_physics::FieldFrame`); `nyx_analysis::polarization` reads that.

// The kernels index several arrays with one loop variable, the form that matches the formulas (as in femcore).
#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity)]

pub mod axisym;
pub mod bloch;
pub mod bloch_bands;
pub mod cavity;
pub mod dgtd;
#[cfg(feature = "gpu")]
pub mod dgtd_gpu;
pub(crate) mod diag;
pub mod driven;
pub mod dwr;
pub mod eme;
pub mod excitation;
pub mod fdm;
pub mod fdtd;
pub mod floquet_port;
pub mod heat_source;
pub mod hp_bloch;
pub mod hp_cavity;
pub mod hp_driven;
pub mod hp_qnm;
pub mod ibc;
pub mod mixed_ops;
pub mod modes;
pub mod modes_complex;
pub mod nonlinear;
pub mod optical;
pub mod planar_ie;
pub mod ports;
pub mod problem;
pub mod qnm;
pub mod rom;
pub mod sensitivity;

pub use axisym::{
    assemble_axisym, assemble_axisym_dispersive_qnm, assemble_axisym_mixed, assemble_axisym_with_bcs,
    axisym_fields_cells, axisym_gradient_matrix, axisym_magnetic_flux_b, axisym_mixed_magnetic_flux_b,
    power_along_theta, solve_axisym_dispersive_qnm, solve_axisym_dispersive_qnm_modes, solve_axisym_modes,
    solve_axisym_pairs, solve_axisymmetric, solve_axisymmetric_mixed, AxiAssembly, AxiMaterial, AxiModes,
    AxiQnmAssembly, AxisymModeSummary,
};
pub use bloch::{
    assemble_bloch, assemble_bloch_mixed, bloch_fields_cells, solve_bloch, solve_bloch_eigen, solve_bloch_mixed,
    BlochAssembly, BlochSolve,
};
pub use bloch_bands::{parse_bloch_k_path, solve_bloch_bands_mixed};
pub use cavity::{
    assemble_emw_eigen, assemble_emw_eigen_mixed, emw_eigen_fields, solve_cavity, solve_cavity_mixed,
    solve_cavity_mixed_ams, solve_emw_modes, EmwAssembly, EmwSolve, MixedCavityMasks,
};
pub use dgtd::{
    assemble_dgtd, compute_total_energy, dg_nloc, dg_ref_nodes, dg_shape_into, dgtd_fields, run_dgtd, solve_dgtd,
    DgtdAssembly, DgtdCell, DgtdCellFace, DgtdConfig, DgtdData, DgtdDipoleSource, DgtdDispersionPole, DgtdFaceKind,
    DgtdFaceQp, DgtdFlux, DgtdFluxMonitor, DgtdFluxMonitorSpec, DgtdFluxSpectrum, DgtdPolarization, DgtdPort,
    DgtdProbe, DgtdPulse, DgtdSolve, DgtdState, DgtdTimeSeries, DgtdTimeStepper, DGTD_DATA_KEY, DGTD_FLUX_CHOICES,
    DGTD_POL_CHOICES, DGTD_PULSE_CHOICES, DGTD_STEPPER_CHOICES,
};
pub use driven::{
    assemble_emw_driven, assemble_emw_driven_mixed, solve_driven, solve_driven_mixed, solve_driven_mixed_with_options,
    solve_driven_with_options, DrivenAssembly, DrivenOptions,
};
pub use eme::{
    assemble_eme, compute_eme_sweep_peaks, conformal_bend_coord, eme_fields, eme_grating_coupling,
    eme_interface_couplings, eme_length_sweep, eme_length_sweep_with_options, eme_mode_sweep,
    eme_mode_sweep_with_options, eme_nominal_segment_lengths, eme_periodicity_sweep,
    eme_periodicity_sweep_with_options, eme_set_spec_segment_lengths, eme_slice_classifications,
    evaluate_eme_length_sensitivity_from_data, solve_eme, solve_eme_cascade, EmeAssembly, EmeBasisSegment,
    EmeBasisSlice, EmeCascade, EmeCascadeNode, EmeData, EmeFieldBasis, EmeGratingCoupling, EmeGridSpec,
    EmeInterfaceCoupling, EmeInterfaceOverlap, EmeModeClassification, EmeSweepExtremum, EmeSweepPoint,
    EmeSweepPortPeaks, EmeSweepReport, EmeUniqueSliceSummary, EME_DATA_KEY, EME_GRID_KIND_CHOICES,
};
pub use excitation::{BeamModel, Excitation, ExcitationSpec, PreparedExcitation};
pub use fdm::find_resonances_fdm;
pub use fdtd::{
    assemble_fdtd, dft_trace_at_freqs, fdtd_fields, find_resonances_prony, find_resonances_prony_stacked,
    find_resonances_prony_with_opts, run_fdtd, solve_fdtd, DispersiveDomainSpec, FdtdAssembly, FdtdBcFace,
    FdtdBoundaries, FdtdDim, FdtdMonitorData, FdtdMonitorSpec, FdtdSolve, FdtdSourceSpec, FdtdStudyConfig,
    FdtdWaveform, FieldMonitorResult, GridOverrideBox, GridSpec, LayerRefinementSpec, PointFieldDft, Pol2d,
    PronyResonance, ResonanceExtractionOpts, ResonanceFinderConfig, SubpixelMode, SusceptibilityPole,
    TimeMonitorDftResult, YeeFields, YeeGrid, FDTD_DATA_KEY,
};
pub use floquet_port::{assemble_floquet_ports_3d, AssembledFloquetPort, FloquetHarmonic};
pub use mixed_ops::{eigs_mixed_curl_curl_ams, solve_mixed_curl_curl_iterative, EmPmlTable};
pub use modes::{
    assemble_modes, assemble_modes_mixed, assemble_modes_with_bcs, mode_fields, mode_fields_cells, n_unknowns,
    solve_mode_pairs, solve_modes, solve_modes_tensor, solve_waveguide, solve_waveguide_mixed, EpsCell, ModeAssembly,
    Modes, C0,
};
pub use modes_complex::{
    assemble_modes_complex, assemble_modes_complex_mixed, assemble_modes_complex_with_bcs,
    best_backward_mode_overlap_index, biorthogonal_poynting_overlap, classify_mode_class, compute_nrps_report,
    filter_and_sort_guided_modes, mode_fields_complex, mode_fields_complex_cells, read_mode_freq_hz,
    solve_mode_pairs_complex, solve_modes_complex, solve_waveguide_complex, solve_waveguide_complex_mixed,
    GuidedModeFilter, ModeAssemblyC, ModesC, NrpsModePair, NrpsOptions, NrpsReport, WaveguideModeClass,
};
pub use nonlinear::{
    assemble_nonlinear_driven, assemble_nonlinear_modes, chi2_domains_from_problem_specs, chi2_domains_from_problems,
    compute_chi2_overlap, compute_eo_vpi, eo_domains_from_problem, eo_domains_from_problem_spec,
    euler_from_crystal_axes, eval_chi2_residual_and_jacobian, eval_chi3_residual_and_jacobian, nonlinear_driven_fields,
    nonlinear_modes_fields, solve_nonlinear_driven, solve_nonlinear_driven_system, solve_nonlinear_modes,
    solve_nonlinear_modes_continuation, Chi2CouplingMode, Chi2OverlapDomainMaterial, Chi2OverlapOptions,
    Chi2OverlapReport, EoVpiDomainMaterial, EoVpiOptions, EoVpiReport, NonlinearContinuation, NonlinearDrivenAssembly,
    NonlinearDrivenSolve, NonlinearDrivenSpec, NonlinearDrivenStep, NonlinearModeStep, NonlinearModesAssembly,
    NonlinearModesSolve, NonlinearModesSpec, NonlinearProcess, NonlinearSolverKind, StaticRealPattern,
    WaferCutOrientation, CHI2_COUPLING_CHOICES, NONLINEAR_CONTINUATION_CHOICES, NONLINEAR_PROCESS_CHOICES,
    NONLINEAR_SOLVER_CHOICES,
};
pub use optical::{solve_optical, solve_optical_wafer};
pub use planar_ie::{
    assemble_planar_ie, assemble_planar_ie_dense_matrix_at, assemble_planar_ie_efie_matrix_at, planar_ie_fields,
    solve_planar_ie, solve_planar_ie_system, PlanarIeAssembly, PlanarIeSweep,
};
pub use ports::{
    assemble_lumped_ports_3d, assemble_waveports_3d, validate_port_contacts_3d, AssembledLumpedPort, AssembledWavePort,
};
pub use problem::{
    decode, symmetry_facet_flags, BlochBandsSpec, BlochKPoint, BranchTerminalGeom, DiffractionPortBc, EmeFieldMode,
    EmeModeSelection, LumpedElementBc, LumpedElementTopology, LumpedJjBc, LumpedPortBc, LumpedPortSource, PlanarIeSpec,
    Problem, Sheet2dBc, Study, SurfaceImpedanceBc, Symmetry, TdBackend, TdPrecision, ThermoOpticDomain, WavePortBc,
    BLOCH_BANDS_POL_CHOICES, CAVITY_SOLVER_CHOICES, DRIVEN_SOLVER_CHOICES, DRIVEN_SWEEP_MODE_CHOICES,
    EME_RECONSTRUCT_FIELDS_CHOICES, IBC_MODE_CHOICES, PLANAR_IE_SOLVER_CHOICES, PLANAR_IE_SWEEP_MODE_CHOICES,
    SYMMETRY_CHOICES, TD_BACKEND_CHOICES, TD_PRECISION_CHOICES,
};
pub use qnm::{
    assemble_dispersive_qnm, solve_dispersive_qnm, solve_dispersive_qnm_modes, DispersiveQnmAssembly,
    DispersiveQnmConfig, DispersiveQnmSolve, DomainDispersion, QnmModeMetrics,
};
pub use rom::{rom_complex_eigenfrequencies, rom_eigenfrequencies};

use femcore::progress::{self, Progress};
use nyx_physics::Mesh;
use nyx_physics::*;
use std::sync::Arc;

pub struct Ems;

/// Descriptor of a scattered-field excitation condition (FR-36): common parameters (name, direction, polarization, amplitude,
/// phase, background, scattered-field output) followed by the kind-specific `extra` ones.
fn exc_desc(kind: &str, name: &str, doc: &str, extra: Vec<ParamDesc>) -> BcDesc {
    let mut params = vec![ParamDesc::text("name", "Excitation name", "", "unique excitation identifier").required()];
    if kind != "dipole" {
        params.push(
            ParamDesc::vector(
                "direction",
                "Propagation direction",
                "",
                3,
                "unit propagation vector k_hat in wafer axes",
            )
            .default_vector(vec![0.0, 0.0, -1.0]),
        );
        params.push(
            ParamDesc::vector(
                "polarization",
                "Polarization (real part)",
                "",
                3,
                "electric polarization; its component along k_hat is removed",
            )
            .default_vector(vec![1.0, 0.0, 0.0]),
        );
        params.push(
            ParamDesc::vector(
                "polarization_im",
                "Polarization (imaginary part)",
                "",
                3,
                "imaginary part for elliptical polarization",
            )
            .default_vector(vec![0.0, 0.0, 0.0]),
        );
        params.push(ParamDesc::number(
            "amplitude",
            "Amplitude",
            "V/m",
            1.0,
            "field amplitude (plane wave) or focal amplitude (beams)",
        ));
        params.push(ParamDesc::number("phase", "Phase", "rad", 0.0, "phase at the origin / focus"));
    }
    params.extend(extra);
    params.push(
        ParamDesc::number(
            "eps_bg",
            "Background permittivity",
            "",
            1.0,
            "real part of the homogeneous background eps_r",
        )
        .range(Some(f64::MIN_POSITIVE), None),
    );
    params.push(ParamDesc::number(
        "eps_bg_im",
        "Background permittivity (imaginary)",
        "",
        0.0,
        "imaginary part (<= 0 for loss with exp(+i w t))",
    ));
    params
        .push(ParamDesc::number("mu_bg", "Background permeability", "", 1.0, "").range(Some(f64::MIN_POSITIVE), None));
    params.push(ParamDesc::boolean(
        "keep_scattered",
        "Keep scattered fields",
        true,
        "also emit the scattered cell fields Esx..Esz, Hsx..Hsz",
    ));
    BcDesc { kind: kind.into(), name: name.into(), doc: doc.into(), applies: Applies::Domain, params }
}

impl Physics for Ems {
    fn id(&self) -> &'static str {
        "ems"
    }

    fn name(&self) -> &'static str {
        "Electromagnetic waves"
    }

    fn studies(&self) -> Vec<StudyDesc> {
        let sym_param = || {
            ParamDesc::choice(
                "symmetry",
                "Midplane symmetry",
                &SYMMETRY_CHOICES,
                "none",
                "auto-detect exterior facets on x = 0 and/or z = 0 and apply PEC or PMC symmetry (on x >= 0, z >= 0: TE0 is pec_x_pmc_z, TM0 is pmc_x_pec_z)",
            )
        };
        vec![
            StudyDesc {
                kind: "modes".into(),
                name: "Waveguide modes".into(),
                doc: "Guided modes of a 2D cross-section at a frequency under exp(+j omega t) time dependence, propagating along +y as exp(-j beta y); the eigenvalue [re, im] is n_eff = n - j k so passive loss or leakage decays with Im(n_eff) < 0 (e.g. [2.45, -1e-5] gives ~3.52 dB/cm at 1550 nm via 8.686 * k0 * (-Im(n_eff)) / 100). Supports cylindrical conformal bending (`bend_radius`), region-confined filtering (`guided_in`, `min_fraction`, `sort_by_neff`), effective-index windowing (`min_neff`, `max_neff`), and cutoff-aware guided filtering (`guided_only`, `cladding_domains`).".into(),
                dims: Dims::Two,
                params: vec![
                    ParamDesc::number("freq", "Frequency", "Hz", 1.934e14, "").required().range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("n_target", "Effective index near", "", 1.0, "the modes are searched around this index"),
                    ParamDesc::boolean("evanescent", "Evanescent target", false, "search an imaginary effective index"),
                    ParamDesc::integer("n_modes", "Number of modes", 4, 1, ""),
                    ParamDesc::number(
                        "min_neff",
                        "Minimum Re(n_eff)",
                        "",
                        0.0,
                        "optional lower bound on Re(n_eff) to retain modes; under guided_only defaults to cladding_n_eff_cutoff + 1e-4",
                    ),
                    ParamDesc::number(
                        "max_neff",
                        "Maximum Re(n_eff)",
                        "",
                        0.0,
                        "optional upper bound on Re(n_eff) to retain modes",
                    ),
                    ParamDesc::boolean(
                        "guided_only",
                        "Guided modes only",
                        false,
                        "retain only guided core modes above cladding_n_eff_cutoff + 1e-4 (when min_neff is omitted) and auto-raise default n_target to n_max_core",
                    ),
                    ParamDesc::names(
                        "cladding_domains",
                        "Cladding domains",
                        "optional region name(s) explicitly designating cladding domains for cladding_n_eff_cutoff",
                    ),
                    ParamDesc::number(
                        "bend_radius",
                        "Cylindrical bend radius",
                        "m",
                        0.0,
                        "optional in-plane bend radius R_bend in metres along x (0 disables bending)",
                    ),
                    ParamDesc::text(
                        "guided_in",
                        "Guided region(s)",
                        "",
                        "optional region name or comma-separated region list to filter guided modes by electric-energy fraction",
                    ),
                    ParamDesc::number(
                        "min_fraction",
                        "Minimum guided fraction",
                        "",
                        0.0,
                        "minimum electric-energy fraction in `guided_in` region(s) required to retain a mode (defaults to 0.2 when `guided_in` is set)",
                    )
                    .range(Some(0.0), Some(1.0)),
                    ParamDesc::boolean(
                        "sort_by_neff",
                        "Sort modes by Re(n_eff)",
                        false,
                        "sort kept modes by descending Re(n_eff) and annotate `mode class N`",
                    ),
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "axisymmetric_modes".into(),
                name: "Axisymmetric modes".into(),
                doc: "Whispering-gallery and other modes of a body of revolution; the mesh is the (r, z) half plane with x = r. Each mode exports electric-energy shares per non-PML region as 'share in <region> N' alongside frequency, Q (when lossy), and group velocity 'v_g N (m/s)' / 'n_g N' (for m != 0). Set dispersive = true for split-term Drude/Lorentz/Sellmeier + rational-PML TOAR-NLEIGS quasinormal modes and Sauvan/Lalanne V_eff / Purcell F_P.".into(),
                dims: Dims::Two,
                params: vec![
                    ParamDesc::number("f_search", "Search around", "Hz", 1.934e14, "the modes nearest this frequency are returned")
                        .required()
                        .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer("azimuthal_order", "Azimuthal order", 0, -100000, "the field goes as exp(-j m theta); m > 0 runs along +y")
                        .range(Some(-100000.0), Some(100000.0)),
                    ParamDesc::integer("n_modes", "Number of modes", 4, 1, ""),
                    ParamDesc::boolean("allow_empty", "Allow empty result", false, "return an empty solutions list with a warning instead of an error when no modes converge near f_search"),
                    ParamDesc::boolean("dispersive", "Dispersive QNM solver", false, "solve split-term frequency-dependent Drude/Lorentz/Sellmeier and rational-PML Maxwell nonlinear eigenproblem via TOAR-NLEIGS with unconjugated Sauvan/Lalanne QNM normalization"),
                    ParamDesc::number("qnm_radius_frac", "QNM search radius fraction", "", 0.25, "fractional search radius Delta_omega / omega_0 in (0, 0.95) for TOAR-NLEIGS when dispersive = true").range(Some(0.01), Some(0.94)),
                    ParamDesc::numbers("qnm_probe", "QNM probe position", "m", "optional [r, z, 0] or [x, y, z] probe location in m for complex mode volume V_eff and Purcell factor F_P"),
                    ParamDesc::numbers("qnm_dipole", "QNM dipole orientation", "", "optional dipole orientation [ux, uy, uz] at qnm_probe"),
                ],
            },
            StudyDesc {
                kind: "cavity".into(),
                name: "Cavity eigenfrequencies".into(),
                doc: "Resonant frequencies of a 3D cavity or one period of a Floquet cell (set dispersive = true for split-term Drude/Lorentz/Sellmeier + rational-PML TOAR-NLEIGS quasinormal modes and Sauvan/Lalanne V_eff / Purcell F_P).".into(),
                dims: Dims::Three,
                params: vec![
                    ParamDesc::integer("n_modes", "Number of modes", 6, 1, ""),
                    ParamDesc::number("f_search", "Search around", "Hz", 10e9, "").required().range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::choice(
                        "solver",
                        "Eigensolver backend",
                        &CAVITY_SOLVER_CHOICES,
                        "auto",
                        "3D cavity eigensolver backend ('auto', 'direct', 'ams_jd' Jacobi-Davidson preconditioned by AMS, or 'mixed_fp32' mixed-precision shift-invert)",
                    ),
                    ParamDesc::boolean(
                        "exclude_static",
                        "Exclude zero-frequency static modes",
                        false,
                        "filter out near-zero-frequency curl-free/DC static modes (f < 1e-6 * f_search) before taking n_modes",
                    ),
                    ParamDesc::number("f_min", "Minimum frequency", "Hz", 0.0, "optional minimum frequency cutoff in Hz to filter static DC / low-frequency modes (0 or null keeps all modes)").range(Some(0.0), None),
                    ParamDesc::boolean(
                        "perturbative_q",
                        "Perturbative Q (real eigensolve)",
                        false,
                        "solve the lossless reactive real symmetric eigenproblem (retaining reactive kinetic inductance and real permittivity) and compute quality factor Q perturbatively in Stage 3 without complex factorization",
                    ),
                    ParamDesc::boolean("dispersive", "Dispersive QNM solver", false, "solve split-term frequency-dependent Drude/Lorentz/Sellmeier and rational-PML Maxwell nonlinear eigenproblem via TOAR-NLEIGS with unconjugated Sauvan/Lalanne QNM normalization"),
                    ParamDesc::number("qnm_radius_frac", "QNM search radius fraction", "", 0.25, "fractional search radius Delta_omega / omega_0 in (0, 0.95) for TOAR-NLEIGS when dispersive = true").range(Some(0.01), Some(0.94)),
                    ParamDesc::numbers("qnm_probe", "QNM probe position", "m", "optional [x, y, z] probe location in m for complex mode volume V_eff and Purcell factor F_P"),
                    ParamDesc::numbers("qnm_dipole", "QNM dipole orientation", "", "optional dipole orientation [ux, uy, uz] at qnm_probe"),
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "bloch".into(),
                name: "3D Bloch modes".into(),
                doc: "Fixed-frequency 3D Floquet-Bloch modes of a periodic waveguide or grating unit cell along +y as exp(-j k_y y), returning complex Bloch index n_B = k_y / k_0, loss alpha, and Poynting group index n_g.".into(),
                dims: Dims::Three,
                params: vec![
                    ParamDesc::number("freq", "Frequency", "Hz", 1.934e14, "").required().range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("n_target", "Bloch index near", "", 1.5, "the modes are searched around this Bloch index").required(),
                    ParamDesc::integer("n_modes", "Number of modes", 6, 1, ""),
                    ParamDesc {
                        name: "brillouin_zone".into(),
                        label: "Brillouin zone".into(),
                        unit: "".into(),
                        kind: ParamKind::Integer { default: 1, min: None, max: None },
                        required: false,
                        doc: "Brillouin zone index m shifting the target to n_target + (m - 1) * lambda_0 / Lambda".into(),
                    },
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "bloch_bands".into(),
                name: "2D Bloch band structure".into(),
                doc: "2D (x, z) scalar Helmholtz photonic-crystal Bloch band structure omega(kx, kz) for TM (E_y) or TE (H_y) polarization, supporting curved P2 elements, optional out-of-plane wavevector ky, Hellmann-Feynman group velocity v_g, and full k_path gap maps.".into(),
                dims: Dims::Two,
                params: vec![
                    ParamDesc::choice(
                        "polarization",
                        "2D polarization",
                        &BLOCH_BANDS_POL_CHOICES,
                        "tm",
                        "2D scalar Helmholtz polarization: 'tm' (out-of-plane E_y) or 'te' (out-of-plane H_y)",
                    ),
                    ParamDesc::number("kx", "Wavevector kx", "rad/m", 0.0, "Bloch wavevector component along wafer x"),
                    ParamDesc::number("kz", "Wavevector kz", "rad/m", 0.0, "Bloch wavevector component along wafer z"),
                    ParamDesc::number("ky", "Out-of-plane wavevector ky", "rad/m", 0.0, "optional out-of-plane wavevector component along y (eliminates 3D slab spurious modes)"),
                    ParamDesc::integer("n_modes", "Number of bands", 6, 1, "number of frequency bands computed at each k-point"),
                    ParamDesc::number("f_search", "Search frequency", "Hz", 0.0, "target frequency in Hz (0 finds the lowest bands near omega = 0)").range(Some(0.0), None),
                    ParamDesc::text(
                        "k_path",
                        "k-point sweep path JSON",
                        "",
                        "optional JSON array of [kx, kz], [kx, kz, label], or {\"kx\": ..., \"kz\": ..., \"label\": ...} points for a full band-structure sweep and gap search",
                    ),
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "driven".into(),
                name: "Driven frequency sweep".into(),
                doc: "Driven frequency-domain multi-port S/Z/Y sweep and scattered-field sweep on a 3D mesh with lumped, waveguide, and Floquet ports, accelerated by greedy Hermite/Galerkin reduced-order modeling or Adaptive AAA. By default, port sweeps retain field solutions at all frequencies when n_points <= 8 (and no analytical excitations are present), otherwise storing one representative solution at the sweep frequency minimizing |S11| (1-port) or |S21| (multi-port), and excitation sweeps retain all solutions when n_points * n_excitations <= 8 else nearest midband; set store_fields_at to capture field snapshots at specific sweep frequencies.".into(),
                dims: Dims::Three,
                params: vec![
                    ParamDesc::number("f_min", "Start frequency", "Hz", 4.0e9, "minimum sweep frequency (required unless freqs_hz is given)").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("f_max", "Stop frequency", "Hz", 8.0e9, "maximum sweep frequency (>= f_min, required unless freqs_hz is given)").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer("n_points", "Frequency points", 201, 1, "number of uniformly spaced frequencies in [f_min, f_max]"),
                    ParamDesc::numbers("freqs_hz", "Explicit frequencies", "Hz", "optional explicit ascending frequency grid in Hz; overrides f_min, f_max, and n_points when non-empty"),
                    ParamDesc::number("prom_tol", "PROM residual tolerance", "", 1e-3, "relative residual tolerance for Hermite/Galerkin PROM fast sweep (0 or null disables PROM and solves point-by-point HDM)").range(Some(0.0), None),
                    ParamDesc::integer("max_hdm_solves", "Maximum HDM solves", 16, 1, "maximum number of greedy full-order HDM anchor factorizations during PROM sweep").range(Some(1.0), Some(64.0)),
                    ParamDesc::boolean("strict_prom_tol", "Strict PROM tolerance", false, "return an error if max_prom_residual still exceeds prom_tol after max_hdm_solves"),
                    ParamDesc::numbers("seed_freqs_hz", "Seed anchor frequencies", "Hz", "optional initial PROM anchor frequencies merged with [f_min, f_mid, f_max]"),
                    ParamDesc::numbers("store_fields_at", "Store field snapshots at frequencies", "Hz", "optional list of frequencies (Hz) at which to retain full 3D field solutions (each mapped to the nearest sweep frequency)"),
                    ParamDesc::choice(
                        "solver",
                        "Linear solver backend",
                        &["auto", "direct", "lblt", "blr", "mixed", "ams_fgmres"],
                        "auto",
                        "sparse linear solver backend for driven frequency-domain solves ('auto', 'direct', 'lblt', 'blr', 'mixed', or 'ams_fgmres')",
                    ),
                    ParamDesc::number(
                        "blr_tol",
                        "BLR compression tolerance",
                        "",
                        1e-6,
                        "relative low-rank compression tolerance for the 'blr' multifrontal LU backend",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::choice(
                        "sweep_mode",
                        "Sweep acceleration mode",
                        &["auto", "prom", "adaptive_aaa", "uniform"],
                        "auto",
                        "frequency sweep acceleration tier ('auto', 'prom', 'adaptive_aaa', or 'uniform' point-by-point HDM)",
                    ),
                    ParamDesc::number(
                        "aaa_tol",
                        "AAA sweep tolerance",
                        "",
                        1e-3,
                        "relative S-matrix Frobenius convergence tolerance for Adaptive AAA/Loewner sweeps",
                    )
                    .range(Some(f64::MIN_POSITIVE), None),
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "eme".into(),
                name: "Eigenmode expansion (EME)".into(),
                doc: "3D bidirectional eigenmode expansion along +y over uniform, explicit, composite, or periodic cross-section segments with BLAKE3 slice deduplication, exact cross-power interface scattering matrices, Redheffer star products, cylindrical bends, and thermo-optic coupling.".into(),
                dims: Dims::Three,
                params: vec![
                    ParamDesc::number("freq", "Frequency", "Hz", 1.934e14, "operating optical or microwave frequency")
                        .required()
                        .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("n_target", "Effective index near", "", 1.5, "default target effective index for 2D slice mode searches"),
                    ParamDesc::boolean("evanescent", "Evanescent target", false, "search around an imaginary effective index"),
                    ParamDesc::integer("n_modes", "Modes per slice", 6, 1, "default number of eigenmodes solved per unique 2D cross-section"),
                    ParamDesc::choice(
                        "grid_kind",
                        "Segment partition kind",
                        &EME_GRID_KIND_CHOICES,
                        "uniform",
                        "partition kind along +y ('uniform', 'explicit', 'periodic_subgrid', 'adaptive_taper', or 'json' for nested composite/periodic specs)",
                    ),
                    ParamDesc::integer("n_cells", "Uniform slice count", 10, 1, "number of uniform slices along +y (or initial seed slices for 'adaptive_taper' or per unit cell)"),
                    ParamDesc::numbers("lengths", "Explicit segment lengths", "m", "explicit positive segment lengths L_c in metres along +y"),
                    ParamDesc::integer("num_reps", "Periodic repetitions", 1, 1, "unit-cell repetition count N_rep for 'periodic_subgrid'"),
                    ParamDesc::number(
                        "adapt_tol",
                        "Adaptive taper overlap tolerance",
                        "",
                        1e-3,
                        "maximum allowed fundamental-mode interface scattering loss 1 - |O_00|^2 before bisecting adjacent taper slices for grid_kind = 'adaptive_taper'",
                    )
                    .range(Some(f64::MIN_POSITIVE), Some(1.0)),
                    ParamDesc::integer(
                        "max_adapt_passes",
                        "Maximum adaptive taper passes",
                        3,
                        0,
                        "maximum number of adaptive interface-bisection refinement passes for grid_kind = 'adaptive_taper'",
                    ),
                    ParamDesc::integer(
                        "max_cells",
                        "Maximum adaptive taper slices",
                        256,
                        2,
                        "maximum total number of EME slices allowed during grid_kind = 'adaptive_taper' refinement",
                    ),
                    ParamDesc::number(
                        "bend_radius",
                        "Cylindrical bend radius",
                        "m",
                        0.0,
                        "optional in-plane bend radius R_bend in metres along x (0 disables bending)",
                    ),
                    ParamDesc::text(
                        "grid_json",
                        "Nested grid specification JSON",
                        "",
                        "optional serialized EmeGridSpec JSON ('uniform', 'explicit', 'periodic_subgrid', 'adaptive_taper', or 'composite') overriding flat grid parameters",
                    ),
                    ParamDesc::numbers(
                        "y_range",
                        "Propagation y bounds",
                        "m",
                        "optional [y0, y1] propagation interval in metres along +y; defaults to the mesh y-bounds",
                    ),
                    ParamDesc::integer(
                        "port_modes",
                        "Exposed terminal modes per end",
                        0,
                        0,
                        "number of end-slice modes exposed in DrivenPortData when no waveport conditions are set (0 exposes all solved modes)",
                    ),
                    ParamDesc::number(
                        "port_z0_ohm",
                        "Reference circuit impedance",
                        "Ohm",
                        50.0,
                        "reference impedance Z_0 for S-to-Z/Y conversion when no waveport z0_ohm is set",
                    )
                    .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::choice(
                        "reconstruct_fields",
                        "Electric field reconstruction mode",
                        &EME_RECONSTRUCT_FIELDS_CHOICES,
                        "basis",
                        "electric-field reconstruction: \"basis\" (default: compact 2D slice modal basis + segment amplitudes), \"none\" (S-parameters only), or \"3d\" (full 3D volumetric reconstruction on the mesh; also accepts bool false -> \"none\", true -> \"3d\")",
                    ),
                    ParamDesc::choice(
                        "mode_selection",
                        "Mode selection strategy",
                        &["nearest", "highest_guided"],
                        "nearest",
                        "nearest: search modes closest to n_target; highest_guided: compute per-slice max core index n_max_domain and solve downward from n_max_domain + 0.05",
                    ),
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "nonlinear_driven".into(),
                name: "Nonlinear harmonic-balance & coupled-wave driven".into(),
                doc: "3D frequency-domain nonlinear optics solver: single-tone chi^(3) Kerr + TPA + FCA/FCD Harmonic Balance FEM (with power-ramp and pseudo-arclength optical bistability continuation) and multi-harmonic chi^(2) / chi^(3) XPM Coupled-Wave FEM (SHG, SFG, DFG, OPA, depleted or undepleted, with Gauss-point QPM poling).".into(),
                dims: Dims::Three,
                params: vec![
                    ParamDesc::choice(
                        "process",
                        "Nonlinear process",
                        &NONLINEAR_PROCESS_CHOICES,
                        "auto",
                        "nonlinear interaction kind ('auto', 'chi3', 'chi3_xpm', 'shg', 'sfg', 'dfg', or 'opa')",
                    ),
                    ParamDesc::number("freq", "Primary / pump frequency", "Hz", 1.934_144_89e14, "primary optical or microwave frequency f_1")
                        .required()
                        .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number(
                        "freq_2",
                        "Secondary / signal frequency",
                        "Hz",
                        0.0,
                        "secondary/signal frequency f_2 in Hz for non-degenerate 'sfg', 'dfg', 'opa', or 'chi3_xpm'",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::number("power_w", "Input pump power", "W", 1.0, "incident pump optical power in Watts")
                        .range(Some(0.0), None),
                    ParamDesc::numbers("powers_w", "Explicit power sweep", "W", "optional sequence of incident pump powers in Watts for power_ramp continuation"),
                    ParamDesc::number("power_min_w", "Minimum sweep power", "W", 0.0, "starting power in Watts for multi-step sweeps or arclength continuation")
                        .range(Some(0.0), None),
                    ParamDesc::number("power_max_w", "Maximum sweep power", "W", 0.0, "maximum power in Watts for multi-step sweeps or arclength continuation")
                        .range(Some(0.0), None),
                    ParamDesc::integer("n_steps", "Sweep steps", 1, 1, "number of uniform power steps when powers_w is empty"),
                    ParamDesc::integer("drive_port", "Primary drive port index", 0, 0, "0-based port index driven by power_w"),
                    ParamDesc::numbers("port_powers_w", "Per-port pump powers", "W", "optional per-port incident pump powers in Watts (enables arbitrary polarization/ellipticity mixtures)"),
                    ParamDesc::numbers("port_phases_rad", "Per-port pump phases", "rad", "optional per-port incident pump phases in radians"),
                    ParamDesc::number("signal_power_w", "Signal / seed power", "W", 0.0, "incident signal/seed power in Watts for 'sfg', 'dfg', 'opa', 'chi3_xpm', or seeded 'shg'")
                        .range(Some(0.0), None),
                    ParamDesc::integer("signal_port", "Signal port index", 0, 0, "0-based port index for the secondary/signal wave"),
                    ParamDesc::number("signal_phase_rad", "Signal phase", "rad", 0.0, "incident phase of the secondary/signal wave in radians"),
                    ParamDesc::choice(
                        "continuation",
                        "Continuation method",
                        &NONLINEAR_CONTINUATION_CHOICES,
                        "power_ramp",
                        "'power_ramp' for monotonic power sweeps or 'arclength' for Keller pseudo-arclength continuation across bistable S-curve turning points",
                    ),
                    ParamDesc::choice(
                        "coupling",
                        "Harmonic coupling mode",
                        &CHI2_COUPLING_CHOICES,
                        "depleted",
                        "'depleted' solves the fully coupled multi-harmonic system with exact pump depletion and Manley-Rowe conservation; 'undepleted' omits back-action onto the pump",
                    ),
                    ParamDesc::choice(
                        "nl_solver",
                        "Nonlinear solver",
                        &NONLINEAR_SOLVER_CHOICES,
                        "newton",
                        "'newton' (sparse direct LU reusing symbolic factorization) or 'jfnk' (LU-preconditioned Jacobian-free Newton-Krylov)",
                    ),
                    ParamDesc::number("rtol", "Relative residual tolerance", "", 1e-10, "nonlinear convergence relative residual tolerance")
                        .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer("max_it", "Max Newton iterations", 40, 1, "maximum nonlinear iterations per step"),
                    ParamDesc::number("arclength_ds", "Initial arclength step", "", 0.08, "dimensionless initial step size Delta s for pseudo-arclength continuation")
                        .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer("arclength_max_steps", "Max arclength steps", 240, 1, "maximum continuation steps along the pseudo-arclength curve"),
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "nonlinear_modes".into(),
                name: "Nonlinear waveguide modes".into(),
                doc: "2D cross-section nonlinear waveguide mode analysis computing vectorial nonlinear parameter gamma (1/(W*m)), effective mode area A_eff (m^2), TPA figure of merit, and fixed-power Newton continuation n_eff(P).".into(),
                dims: Dims::Two,
                params: vec![
                    ParamDesc::number("freq", "Frequency", "Hz", 1.934_144_89e14, "operating optical frequency")
                        .required()
                        .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("n_target", "Effective index near", "", 1.8, "target effective index for the baseline linear mode search"),
                    ParamDesc::boolean("evanescent", "Evanescent target", false, "search around an imaginary effective index"),
                    ParamDesc::integer("mode_index", "Mode index", 1, 1, "1-based index of the guided mode to track across optical power P"),
                    ParamDesc::number("power_w", "Guided optical power", "W", 1.0, "guided Poynting power P in Watts when powers_w is empty")
                        .range(Some(0.0), None),
                    ParamDesc::numbers("powers_w", "Explicit guided powers", "W", "optional sequence of guided optical powers P >= 0 in Watts"),
                    ParamDesc::number("rtol", "Relative residual tolerance", "", 1e-10, "bordered Newton relative residual tolerance")
                        .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer("max_it", "Max Newton iterations", 30, 1, "maximum Newton iterations per power point"),
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "dgtd".into(),
                name: "Discontinuous Galerkin time-domain (DGTD)".into(),
                doc: "High-order curved and mixed-cell 2D/3D Discontinuous Galerkin time-domain solver with pre-inverted element mass matrices, Rankine-Hugoniot upwind and energy-conserving central fluxes, penetrable zero-thickness 2D sheet jumps, dispersive ADE poles, instantaneous chi^(2)/chi^(3) Kerr + QPM + TPA/FCA nonlinearity, FEM-seeded waveguide modal ports, and power-of-two Local Time-Stepping (LTS).".into(),
                dims: Dims::Both,
                params: vec![
                    ParamDesc::number("t_final", "Simulation duration", "s", 1.0e-13, "total physical time-stepping duration")
                        .required()
                        .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("cfl", "CFL factor", "", 0.8, "Courant-Friedrichs-Lewy local stability multiplier")
                        .range(Some(f64::MIN_POSITIVE), Some(2.0)),
                    ParamDesc::choice(
                        "flux",
                        "Numerical Riemann flux",
                        &DGTD_FLUX_CHOICES,
                        "upwind",
                        "element-interface Riemann flux ('upwind' Rankine-Hugoniot or 'central' energy-conserving)",
                    ),
                    ParamDesc::choice(
                        "time_stepper",
                        "Explicit time integrator",
                        &DGTD_STEPPER_CHOICES,
                        "lts",
                        "time integration scheme ('lts' multi-rate power-of-two local time-stepping, 'lserk4', or 'rk4')",
                    ),
                    ParamDesc::integer(
                        "max_lts_tiers",
                        "Maximum LTS tiers",
                        6,
                        1,
                        "maximum number of power-of-two local time-stepping CFL tiers L (dt_ell = 2^ell dt_0; 1 forces uniform stepping)",
                    )
                    .range(Some(1.0), Some(12.0)),
                    ParamDesc::choice(
                        "polarization",
                        "2D/3D polarization",
                        &DGTD_POL_CHOICES,
                        "full",
                        "active electromagnetic polarization ('full' 6-component, 2D 'tm', or 2D 'te')",
                    ),
                    ParamDesc::integer(
                        "basis_order",
                        "Polynomial basis order override",
                        0,
                        0,
                        "optional DG polynomial basis order p in 1..=3 (0 uses the problem element order)",
                    )
                    .range(Some(0.0), Some(3.0)),
                    ParamDesc::choice(
                        "pulse",
                        "Source pulse waveform",
                        &DGTD_PULSE_CHOICES,
                        "gaussian",
                        "broadband source pulse waveform ('gaussian' carrier or 'ricker' wavelet)",
                    ),
                    ParamDesc::number("f0", "Carrier / peak frequency", "Hz", 1.934e14, "source pulse center frequency")
                        .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number(
                        "fwidth",
                        "Pulse bandwidth",
                        "Hz",
                        0.0,
                        "Gaussian pulse bandwidth parameter f_width (0 defaults to 0.25 * f0)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::number(
                        "pulse_amplitude",
                        "Pulse amplitude",
                        "",
                        1.0,
                        "source pulse peak amplitude scale factor A (incident port peak power scales as A^2)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::number(
                        "f_min",
                        "Monitor start frequency",
                        "Hz",
                        0.0,
                        "optional start frequency for running DFT monitors (0 uses f0)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::number(
                        "f_max",
                        "Monitor stop frequency",
                        "Hz",
                        0.0,
                        "optional stop frequency for running DFT monitors (>= f_min)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::integer(
                        "n_freqs",
                        "Monitor frequency points",
                        1,
                        1,
                        "number of uniformly spaced DFT monitor frequencies in [f_min, f_max]",
                    ),
                    ParamDesc::numbers(
                        "freqs_hz",
                        "Explicit monitor frequencies",
                        "Hz",
                        "optional explicit ascending frequency grid in Hz for running DFT monitors",
                    ),
                    ParamDesc::integer(
                        "excited_port",
                        "Excited port index",
                        1,
                        1,
                        "1-based index of the driven waveport or lumped port",
                    ),
                    ParamDesc::text(
                        "absorbing_on",
                        "Silver-Muller absorbing boundaries",
                        "",
                        "optional comma-separated boundary selectors treated as first-order Silver-Muller absorbing boundaries",
                    ),
                    ParamDesc::text(
                        "flux_monitors_on",
                        "Surface Poynting flux monitors",
                        "",
                        "optional comma-separated boundary or interface selectors recorded as running DFT Poynting flux monitors",
                    ),
                    ParamDesc::choice(
                        "backend",
                        "Compute backend",
                        &TD_BACKEND_CHOICES,
                        "auto",
                        "time-domain compute backend ('auto', 'cpu', or 'gpu'; 'gpu' requires --features gpu)",
                    ),
                    ParamDesc::choice(
                        "precision",
                        "GPU floating-point precision",
                        &TD_PRECISION_CHOICES,
                        "auto",
                        "GPU floating-point precision ('auto' picks f64 for nonlinear runs when SHADER_F64 is supported, otherwise scaled f32)",
                    ),
                    ParamDesc::boolean(
                        "nonlinear",
                        "Enable nonlinear polarization",
                        false,
                        "opt-in activation for material [nonlinear] chi^(2)/chi^(3) Kerr, SHG, QPM, and TPA/FCA terms (false auto-skips library [nonlinear] blocks for linear speed)",
                    ),
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "fdtd".into(),
                name: "Finite-difference time-domain (FDTD)".into(),
                doc: "2D and 3D SIMD structured subpixel Yee FDTD solver with Farjadpour polarized dielectric averaging, Dey-Mittra conformal PEC, Drude/Lorentz ADE dispersion, instantaneous chi^(2)/chi^(3) Kerr + QPM + TPA/FCA nonlinearity, CFS-PML/Absorber/Bloch boundaries, FEM-seeded ModeSource and ModeMonitor ports, broadband DFT/flux/diffraction monitors, and Prony cavity resonance extraction.".into(),
                dims: Dims::Both,
                params: vec![
                    ParamDesc::number(
                        "wavelength_min",
                        "Minimum free-space wavelength",
                        "m",
                        1.5e-6,
                        "shortest free-space wavelength lambda_min resolved by the automatic Yee grid",
                    )
                    .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number(
                        "min_steps_per_wave",
                        "Grid steps per wavelength",
                        "",
                        16.0,
                        "minimum Yee cells per medium wavelength lambda_min / n_max",
                    )
                    .range(Some(4.0), None),
                    ParamDesc::number(
                        "run_time",
                        "Simulation run time",
                        "s",
                        0.0,
                        "physical simulation duration in seconds (0 selects automatic pulse + transit window)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::integer(
                        "max_steps",
                        "Maximum time steps",
                        0,
                        0,
                        "optional cap on leapfrog time steps (0 = uncapped)",
                    ),
                    ParamDesc::number("courant", "Courant factor", "", 0.95, "CFL stability factor in (0, 1)")
                        .range(Some(1e-3), Some(0.999_999)),
                    ParamDesc::number(
                        "shutoff_energy_ratio",
                        "Auto-shutoff energy ratio",
                        "",
                        1e-9,
                        "early termination threshold on field energy relative to peak energy (0 disables early shutoff)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::choice(
                        "polarization_2d",
                        "2D polarization",
                        &["tm_ey", "te_hy", "full"],
                        "tm_ey",
                        "active Maxwell subsystem on 2D cross-section meshes",
                    ),
                    ParamDesc::choice(
                        "subpixel",
                        "Subpixel dielectric averaging",
                        &["polarized", "volumetric", "staircased"],
                        "polarized",
                        "anisotropic interface subpixel permittivity averaging mode",
                    ),
                    ParamDesc::boolean(
                        "conformal_pec",
                        "Dey-Mittra conformal PEC",
                        true,
                        "enable stabilized Dey-Mittra fractional edge/face updates on curved PEC boundaries",
                    ),
                    ParamDesc::number(
                        "port_z0_ohm",
                        "Reference circuit impedance",
                        "Ohm",
                        0.0,
                        "optional reference impedance Z_0 for DrivenPortData S->Z/Y conversion (0 uses modal wave impedance)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::numbers(
                        "freqs_hz",
                        "Monitor frequencies",
                        "Hz",
                        "optional monitor frequency grid in Hz applied to the default field monitor when config_json omits monitors",
                    ),
                    ParamDesc::text(
                        "config_json",
                        "FDTD configuration JSON",
                        "",
                        "optional serialized FdtdStudyConfig JSON (see docs/FDTD.md and examples/21_soi_fdtd_pulse.nyx.json). Top-level keys: run_time_s, max_steps, courant, shutoff_energy_ratio, polarization_2d, subpixel, conformal_pec, dm_min_edge_frac, outside_is_pec, pec_domains, dispersive_domains ({'<dom_id>': {eps_inf, poles: [{omega_0, gamma, strength}]}}), grid ({auto, uniform_dl, explicit_vertices, bounds_override, layer_refinements, override_boxes, snap_planes, max_fdtd_cells}), boundaries ({faces: [x_minus, x_plus, y_minus, y_plus, z_minus, z_plus]} with kind 'cpml' | 'absorber' | 'pec' | 'pmc' | 'periodic'), sources (kind 'mode_source' | 'plane_wave' | 'gaussian_beam' | 'tfsf' | 'point_dipole' with waveform.kind 'gaussian_pulse' | 'ricker' | 'continuous_wave'), monitors (kind 'field_monitor' | 'flux_monitor' | 'mode_monitor' | 'diffraction_monitor' | 'field_time_monitor'), port_z0_ohm, backend, precision, nonlinear, gpu_min_cells, resonance_finder",
                    ),
                    ParamDesc::choice(
                        "backend",
                        "Compute backend",
                        &TD_BACKEND_CHOICES,
                        "auto",
                        "time-domain compute backend ('auto', 'cpu', or 'gpu'; 'gpu' requires --features gpu)",
                    ),
                    ParamDesc::choice(
                        "precision",
                        "GPU floating-point precision",
                        &TD_PRECISION_CHOICES,
                        "auto",
                        "GPU floating-point precision ('auto' picks f64 for nonlinear runs when SHADER_F64 is supported, otherwise scaled f32)",
                    ),
                    ParamDesc::boolean(
                        "nonlinear",
                        "Enable nonlinear polarization",
                        false,
                        "opt-in activation for material [nonlinear] chi^(2)/chi^(3) Kerr, SHG, QPM, and TPA/FCA terms (false auto-skips library [nonlinear] blocks for linear speed)",
                    ),
                    sym_param(),
                ],
            },
            StudyDesc {
                kind: "planar_ie".into(),
                name: "2.5D layered planar integral equation".into(),
                doc: "2.5D full-wave layered planar MoM solver using frequency-balanced A-EFIE, 2D DST/DCT Precorrected-FFT in a grounded PEC box, Weinstein-Aronszajn box-pole deflation, Adaptive AAA sweeps, and right-preconditioned GcroDr.".into(),
                dims: Dims::Three,
                params: vec![
                    ParamDesc::number("f_min", "Start frequency", "Hz", 4.0e9, "minimum sweep frequency (required unless freqs_hz is given)").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("f_max", "Stop frequency", "Hz", 8.0e9, "maximum sweep frequency (>= f_min, required unless freqs_hz is given)").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer("n_points", "Frequency points", 201, 1, "number of uniformly spaced frequencies in [f_min, f_max]"),
                    ParamDesc::numbers("freqs_hz", "Explicit frequencies", "Hz", "optional explicit ascending frequency grid in Hz; overrides f_min, f_max, and n_points when non-empty"),
                    ParamDesc::choice(
                        "sweep_mode",
                        "Sweep acceleration mode",
                        &PLANAR_IE_SWEEP_MODE_CHOICES,
                        "auto",
                        "frequency sweep acceleration mode ('auto', 'adaptive_aaa', or 'uniform')",
                    ),
                    ParamDesc::number(
                        "aaa_tol",
                        "AAA sweep tolerance",
                        "",
                        1.0e-3,
                        "relative S-matrix Frobenius tolerance for Adaptive AAA sweeps",
                    )
                    .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer("max_hdm_solves", "Maximum HDM solves", 24, 1, "maximum full-order HDM evaluations allowed in Adaptive AAA").range(Some(1.0), Some(64.0)),
                    ParamDesc::choice(
                        "solver",
                        "Linear solver backend",
                        &PLANAR_IE_SOLVER_CHOICES,
                        "auto",
                        "linear solver dispatch ('auto', 'direct', or 'gcrodr')",
                    ),
                    ParamDesc::integer("grid_nx", "P-FFT grid Nx", 0, 0, "optional power-of-two x grid count (0 = automatic)").range(Some(0.0), None),
                    ParamDesc::integer("grid_ny", "P-FFT grid Ny", 0, 0, "optional power-of-two y grid count (0 = automatic)").range(Some(0.0), None),
                    ParamDesc::number("pole_margin_frac", "Box pole scan margin", "", 0.20, "fractional sweep margin scanned for box cavity poles in [0, 5]").range(Some(0.0), Some(5.0)),
                    ParamDesc::boolean("enable_pole_deflation", "Deflate box cavity poles", true, "deflate rectangular cavity box TE/TM poles via Weinstein-Aronszajn bordering"),
                    ParamDesc::integer("near_radius", "Near-field precorrection radius", 2, 1, "FFT cell radius for analytical Wilton static precorrection").range(Some(1.0), Some(8.0)),
                    ParamDesc::number("tol", "Iterative tolerance", "", 1.0e-7, "relative residual tolerance for matrix-free GcroDr").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer("adapt_passes", "Adaptive refinement passes", 1, 1, "adaptive mesh passes (fixed-panel planar_ie supports adapt_passes = 1 only)").range(Some(1.0), None),
                ],
            },
        ]
    }

    fn bc_kinds(&self) -> Vec<BcDesc> {
        let dir = |n: &str, l: &str| {
            ParamDesc::choice(
                n,
                l,
                &["off", "plus", "minus"],
                "off",
                "which side of the region the layer absorbs towards",
            )
        };
        vec![
            BcDesc {
                kind: "pml".into(),
                name: "Perfectly matched layer".into(),
                doc: "Absorbing layer by coordinate stretching in the region (Cartesian, cylindrical, or spherical; kappa-polynomial or rational profile). Outer walls not otherwise described are perfect electric conductors.".into(),
                applies: Applies::Domain,
                params: vec![
                    dir("x", "Absorb along x"),
                    dir("y", "Absorb along y (3D only)"),
                    dir("z", "Absorb along z"),
                    ParamDesc::number("strength", "Strength", "", 3.0, "stretch s = re - j strength t^order"),
                    ParamDesc::number("order", "Order", "", 2.0, ""),
                    ParamDesc::number("re", "Real part", "", 1.0, ""),
                    ParamDesc::choice(
                        "coord",
                        "Coordinate system",
                        &["auto", "cartesian", "cylindrical", "spherical"],
                        "auto",
                        "coordinate topology of the absorbing layer",
                    ),
                    ParamDesc::vector(
                        "center",
                        "Center",
                        "m",
                        3,
                        "origin [x, y, z] in wafer coordinates for cylindrical or spherical layers",
                    )
                    .default_vector(vec![0.0, 0.0, 0.0]),
                    ParamDesc::vector(
                        "axis",
                        "Cylinder axis",
                        "",
                        3,
                        "unit cylinder axis [ax, ay, az] in wafer coordinates",
                    )
                    .default_vector(vec![0.0, 0.0, 1.0]),
                    ParamDesc::number(
                        "r_in",
                        "Inner radius",
                        "m",
                        0.0,
                        "inner interface radius for cylindrical or spherical shells",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::number(
                        "r_thickness",
                        "Radial thickness",
                        "m",
                        0.0,
                        "radial shell thickness for cylindrical layers",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::boolean(
                        "radial_on",
                        "Absorb radially",
                        true,
                        "enable radial coordinate stretching in cylindrical layers",
                    ),
                    dir("axial", "Absorb axially"),
                    ParamDesc::number(
                        "z_in",
                        "Axial start",
                        "m",
                        0.0,
                        "axial coordinate along cylinder axis where endcap stretching starts",
                    ),
                    ParamDesc::number(
                        "z_thickness",
                        "Axial thickness",
                        "m",
                        0.0,
                        "axial endcap thickness for cylindrical layers",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::number(
                        "thickness",
                        "Shell thickness",
                        "m",
                        0.0,
                        "shell thickness for spherical layers (or fallback radial/axial thickness)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::choice(
                        "profile",
                        "Stretching profile",
                        &["kappa_polynomial", "rational"],
                        "kappa_polynomial",
                        "coordinate-stretching law along normalized depth t in [0, 1]",
                    ),
                    ParamDesc::number(
                        "kappa_max",
                        "Maximum real stretch",
                        "",
                        1.0,
                        "peak real evanescent stretch kappa_max >= 1 for kappa_polynomial",
                    )
                    .range(Some(1.0), None),
                    ParamDesc::number(
                        "curvature",
                        "Rational curvature",
                        "",
                        0.9,
                        "pole parameter c in [0, 1) for rational stretching",
                    )
                    .range(Some(0.0), Some(0.999_999)),
                    ParamDesc::boolean(
                        "auto_scale",
                        "Auto-scale parameters",
                        false,
                        "calibrate strength and profile automatically from study wavelength and target_reflection",
                    ),
                    ParamDesc::number(
                        "target_reflection",
                        "Target reflection",
                        "",
                        1e-6,
                        "target normal-incidence amplitude reflection R_0 when auto_scale is enabled",
                    )
                    .range(Some(1e-15), Some(0.5)),
                    ParamDesc::vector(
                        "bounds_lo",
                        "Slab lower bounds",
                        "m",
                        3,
                        "optional explicit lower [x, y, z] slab bounds for Cartesian layers",
                    ),
                    ParamDesc::vector(
                        "bounds_hi",
                        "Slab upper bounds",
                        "m",
                        3,
                        "optional explicit upper [x, y, z] slab bounds for Cartesian layers",
                    ),
                ],
            },
            BcDesc {
                kind: "periodic".into(),
                name: "Floquet-periodic pair".into(),
                doc: "The dofs on `on` are the dofs on `dest` shifted by the cell and multiplied by exp(-j phase) (cavity, bloch, and driven studies).".into(),
                applies: Applies::Boundary,
                params: vec![ParamDesc::text("dest", "Destination boundary", "", "a boundary selector").required(), ParamDesc::number("phase", "Phase advance", "rad", 0.0, "k . d over the period")],
            },
            BcDesc {
                kind: "pmc".into(),
                name: "Magnetic wall (mirror plane)".into(),
                doc: "Perfect magnetic conductor on the boundary: the field is free there (tangential H zero). On a mirror plane of the structure it keeps the modes that are even under the reflection (the tangential electric field even, the normal one odd), such as the TE-like modes of a slab with the plane at its mid-plane.".into(),
                applies: Applies::Boundary,
                params: vec![],
            },
            BcDesc {
                kind: "pec".into(),
                name: "Perfect electric conductor".into(),
                doc: "Perfect electric conductor (tangential E = 0) on an interior 2D conductive sheet or outer boundary face.".into(),
                applies: Applies::Boundary,
                params: vec![],
            },
            BcDesc {
                kind: "open".into(),
                name: "Open boundary (2D asymptotic)".into(),
                doc: "2D cylindrical asymptotic outer boundary condition (du/dn + (1/(2r)) u = 0) for waveguide 'modes' studies; replaces the default outer PEC wall so guided modes decay radially without artificial box reflections (unsupported on 3D studies).".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::vector(
                        "origin",
                        "Reference center",
                        "m",
                        3,
                        "Optional reference origin [x, y, z] for radial distance r; defaults to mesh bounding-box centroid",
                    ),
                    ParamDesc::number(
                        "eps_ext",
                        "Exterior relative permittivity",
                        "",
                        1.0,
                        "Exterior relative permittivity used to characterize radiative cutoff (default 1.0)",
                    )
                    .range(Some(f64::MIN_POSITIVE), None),
                ],
            },
            BcDesc {
                kind: "symmetry".into(),
                name: "Mirror symmetry plane".into(),
                doc: "Electromagnetic mirror symmetry on any boundary plane: 'even' imposes PMC (tangential E even, normal E odd; H_y = 0 in TE) and 'odd' imposes PEC (tangential E odd, tangential E = 0; E_y = 0 in TM).".into(),
                applies: Applies::Boundary,
                params: vec![ParamDesc::choice(
                    "parity",
                    "Field parity",
                    &["even", "odd"],
                    "even",
                    "'even' (PMC mirror wall) or 'odd' (PEC mirror wall)",
                )],
            },
            BcDesc {
                kind: "surface_impedance".into(),
                name: "Superconducting / resistive surface impedance".into(),
                doc: "Kinetic-inductance, resistive, or normal-metal skin-effect sheet impedance Z_s = R_s + i omega L_k_sq on a 2D sheet or boundary face. When `sigma` > 0 or `copper_foil` is set (or `material` names a normal conductor carrying bulk conductivity), evaluates Z_s(omega) = (1 + i) sqrt(omega mu_0 mu_r / (2 sigma)) with optional Hammerstad-Jensen or Huray surface-roughness resistance scaling. When `material` or inline BCS parameters (`tc`, `gap_0_eV`, `lambda_l`, `xi_0`, `mean_free_path`, `sigma_n`, `dynes_gamma_eV`, `r_res`, `x_qp_floor`) are supplied, evaluates arbitrary-purity BCS surface impedance at `(temperature, thickness, f_ref, film_model)`. For kinetic-inductance sheets (`L_k_sq > 0`) in `direct` mode, resolve strips and gaps with at least 4 elements across strip width at order 1 (at least 2 at order 2), or use `ibc_mode = \"perturbative\"` / `\"auto\"` when `L_k_sq / mu_0` is much smaller than the strip width.".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::number("L_k_sq", "Sheet kinetic inductance", "H/sq", 0.0, "sheet kinetic inductance per square").range(Some(0.0), None),
                    ParamDesc::number("R_s", "Surface resistance", "Ohm/sq", 0.0, "sheet surface resistance per square").range(Some(0.0), None),
                    ParamDesc::number("sigma", "Bulk electrical conductivity", "S/m", 0.0, "bulk electrical conductivity for normal-metal skin-effect Z_s = (1 + i) sqrt(omega mu_0 mu_r / (2 sigma))").range(Some(0.0), None),
                    ParamDesc::boolean("copper_foil", "Copper foil preset", false, "PCB copper foil preset (sigma = 5.8e7 S/m, mu_r = 1, defaulting to Hammerstad roughness R_q = 1 um when roughness_model is omitted)"),
                    ParamDesc::number("mu_r", "Relative permeability", "", 1.0, "relative permeability used with normal-metal bulk conductivity sigma").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::choice("roughness_model", "Surface roughness model", &["none", "hammerstad", "huray"], "none", "conductor surface roughness model scaling skin-effect R_s"),
                    ParamDesc::number("roughness_rq", "RMS surface roughness R_q", "m", 0.0, "Hammerstad-Jensen RMS roughness height R_q").range(Some(0.0), None),
                    ParamDesc::number("huray_radius", "Huray sphere radius a", "m", 0.0, "Huray snowball nodule sphere radius a").range(Some(0.0), None),
                    ParamDesc::number("huray_ratio", "Huray snowball area ratio", "", 0.0, "Huray snowball surface area ratio N * 4 pi a^2 / A_flat").range(Some(0.0), None),
                    ParamDesc::text("material", "Conductor material", "", "optional material from the library (or inline spec.materials) with [superconducting] or bulk electrical conductivity"),
                    ParamDesc::number("thickness", "Film thickness", "m", 0.0, "film thickness for BCS surface impedance").range(Some(0.0), None),
                    ParamDesc::number("temperature", "Temperature", "K", 0.01, "operating temperature for material surface impedance (defaults to global params.temp_k when present)").range(Some(0.0), None),
                    ParamDesc::number("f_ref", "Reference frequency", "Hz", 0.0, "reference frequency for Z_s evaluation (0 or null uses the study/mode/sweep frequency)").range(Some(0.0), None),
                    ParamDesc::choice("film_model", "Thin-film model", &["two_sided", "kerr", "thin_limit"], "two_sided", "thin-film current distribution model"),
                    ParamDesc::boolean("lossless", "Lossless kinetic inductance", false, "zero surface resistance R_s after evaluation so 3D cavity solves use the fast real symmetric eigensolver while retaining reactive inductance"),
                    ParamDesc::choice(
                        "ibc_mode",
                        "IBC formulation mode",
                        &["direct", "perturbative", "auto", "perturbative_q"],
                        "direct",
                        "surface-impedance formulation: 'direct' adds Robin stiffness directly to the system matrix, 'perturbative' enforces strong PEC during eigensolve and computes Wheeler surface-current shifts in Stage 3, 'perturbative_q' keeps reactive inductance in a real symmetric eigensolve and computes resistive Q in Stage 3, and 'auto' selects 'perturbative' for sub-grid P1 thin films",
                    ),
                    ParamDesc::number("tc", "BCS critical temperature T_c", "K", 0.0, "inline BCS superconductor critical temperature T_c (> 0 enables inline BCS surface impedance)").range(Some(0.0), None),
                    ParamDesc::number("gap_0_eV", "BCS zero-T gap Delta(0)", "eV", 0.0, "inline zero-temperature superconducting gap in eV (0 uses 1.7638 k_B T_c)").range(Some(0.0), None),
                    ParamDesc::number("lambda_l", "London penetration depth lambda_L", "m", 0.0, "inline clean-limit London penetration depth").range(Some(0.0), None),
                    ParamDesc::number("xi_0", "BCS coherence length xi_0", "m", 0.0, "inline Pippard/BCS coherence length").range(Some(0.0), None),
                    ParamDesc::number("mean_free_path", "Electron mean free path ell", "m", 0.0, "inline electron mean free path").range(Some(0.0), None),
                    ParamDesc::number("sigma_n", "Normal-state conductivity sigma_n", "S/m", 0.0, "inline normal-state conductivity just above T_c").range(Some(0.0), None),
                    ParamDesc::number("dynes_gamma_eV", "Dynes broadening Gamma", "eV", 0.0, "inline Dynes pair-breaking broadening Gamma in eV").range(Some(0.0), None),
                    ParamDesc::number("r_res", "Residual surface resistance R_res", "Ohm/sq", 0.0, "inline non-BCS residual sheet resistance floor").range(Some(0.0), None),
                    ParamDesc::number("x_qp_floor", "Quasiparticle floor x_qp", "", 0.0, "inline normalized excess quasiparticle density floor").range(Some(0.0), None),
                ],
            },
            BcDesc {
                kind: "lumped_jj".into(),
                name: "Lumped Josephson junction".into(),
                doc: "Lumped Josephson junction / nonlinear port sheet across two conductors in a 3D cavity study, assembled as a rank-1 terminal operator (or distributed sheet) and exported in the passive Craig-Bampton CircuitRom.".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::text("name", "Port name", "", "unique terminal identifier").required(),
                    ParamDesc::number("L_j", "Josephson inductance", "H", 0.0, "linearized Josephson inductance").range(Some(0.0), None),
                    ParamDesc::number("E_j_Hz", "Josephson energy E_J / h", "Hz", 0.0, "Josephson energy in Hz (alternative to L_j)").range(Some(0.0), None),
                    ParamDesc::number("C_j", "Junction capacitance", "F", 0.0, "intrinsic parallel junction capacitance").range(Some(0.0), None),
                    ParamDesc::number("E_l_Hz", "Parallel inductive energy E_L / h", "Hz", 0.0, "parallel superinductance energy in Hz").range(Some(0.0), None),
                    ParamDesc::number("phi_ext_rad", "External flux bias", "rad", 0.0, "external reduced flux bias phi_ext = 2 pi Phi_ext / Phi_0"),
                    ParamDesc::number("n_g", "Offset charge", "2e", 0.0, "gate offset charge in Cooper-pair units"),
                    ParamDesc::number("squid_asymmetry", "SQUID junction asymmetry", "", 0.0, "optional DC-SQUID junction asymmetry d in [0, 1)").range(Some(0.0), Some(1.0)),
                    ParamDesc::vector("direction", "Direction", "", 3, "unit vector along junction current flow").default_vector(vec![1.0, 0.0, 0.0]),
                    ParamDesc::choice("formulation", "Formulation", &["rank1", "distributed_sheet"], "rank1", "lumped terminal operator formulation"),
                ],
            },
            BcDesc {
                kind: "lumped_port".into(),
                name: "Lumped sheet port".into(),
                doc: "Lumped voltage/current sheet port with reference impedance Z_0 across two conductors in a 3D cavity or driven study.".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::text("name", "Port name", "", "unique port identifier").required(),
                    ParamDesc::number("Z_0", "Reference impedance", "Ohm", 50.0, "reference port impedance").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("z0_ohm", "Reference impedance alias", "Ohm", 0.0, "optional alias for Z_0 in Ohms").range(Some(0.0), None),
                    ParamDesc::number("v_source", "Open-circuit source voltage", "V", 0.0, "optional Thevenin open-circuit voltage amplitude V_s for driven field excitation"),
                    ParamDesc::number("v_source_phase_deg", "Source voltage phase", "deg", 0.0, "phase of the Thevenin open-circuit source voltage in degrees"),
                    ParamDesc::number("z_source", "Source internal impedance", "Ohm", 0.0, "optional internal source impedance Z_s in Ohms (omit to use port Z_0; 0 selects an ideal voltage source)").range(Some(0.0), None),
                    ParamDesc::vector("direction", "Direction", "", 3, "unit vector along port current flow").default_vector(vec![1.0, 0.0, 0.0]),
                    ParamDesc::boolean("complex_damping", "Complex port damping", false, "include resistive port damping directly in 3D cavity eigensolve (when false, cavity stays real and exports port damping in CircuitRom)"),
                    ParamDesc::choice("mode", "Port mode", &["single", "cpw_even"], "single", "single-gap port ('single') or balanced two-slot CPW even mode ('cpw_even')"),
                ],
            },
            BcDesc {
                kind: "lumped_element".into(),
                name: "Passive lumped RLC / Pi / Touchstone element".into(),
                doc: "Passive lumped resistor/inductor/capacitor, Pi-network airbridge, or tabulated Touchstone S-parameter sheet across two conductors in a 3D cavity or driven study.".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::text("name", "Element name", "", "optional passive element identifier"),
                    ParamDesc::number("r_ohm", "Resistance", "Ohm", 0.0, "lumped resistance R in Ohms (0 leaves resistive branch unconnected)").range(Some(0.0), None),
                    ParamDesc::number("l_h", "Inductance", "H", 0.0, "lumped inductance L in Henries (0 omits inductive branch)").range(Some(0.0), None),
                    ParamDesc::number("c_f", "Capacitance", "F", 0.0, "lumped capacitance C in Farads (0 omits capacitive branch)").range(Some(0.0), None),
                    ParamDesc::number("r_series_ohm", "Pi series resistance", "Ohm", 0.0, "series resistance of a pi_network branch in Ohms").range(Some(0.0), None),
                    ParamDesc::number("l_series_h", "Pi series inductance", "H", 0.0, "series inductance of a pi_network branch in Henries").range(Some(0.0), None),
                    ParamDesc::number("c_series_f", "Pi series capacitance", "F", 0.0, "series capacitance of a pi_network branch in Farads").range(Some(0.0), None),
                    ParamDesc::number("g_shunt_start_s", "Pi start shunt conductance", "S", 0.0, "start-terminal shunt conductance of a pi_network branch in Siemens").range(Some(0.0), None),
                    ParamDesc::number("c_shunt_start_f", "Pi start shunt capacitance", "F", 0.0, "start-terminal shunt capacitance of a pi_network branch in Farads").range(Some(0.0), None),
                    ParamDesc::number("g_shunt_end_s", "Pi end shunt conductance", "S", 0.0, "end-terminal shunt conductance of a pi_network branch in Siemens").range(Some(0.0), None),
                    ParamDesc::number("c_shunt_end_f", "Pi end shunt capacitance", "F", 0.0, "end-terminal shunt capacitance of a pi_network branch in Farads").range(Some(0.0), None),
                    ParamDesc::text("touchstone", "Touchstone S-parameter text", "", "Touchstone .s1p or .s2p file contents for tabulated_sparam topology"),
                    ParamDesc::number("z0_ohm", "Reference impedance", "Ohm", 0.0, "optional Touchstone reference impedance override in Ohms (0 uses Touchstone header R)").range(Some(0.0), None),
                    ParamDesc::choice("topology", "Branch topology", &["parallel", "series", "pi_network", "tabulated_sparam"], "parallel", "connection topology of the passive lumped element"),
                    ParamDesc::vector("direction", "Direction", "", 3, "unit vector along element current flow").default_vector(vec![1.0, 0.0, 0.0]),
                    ParamDesc::choice("mode", "Gap mode", &["single", "cpw_even"], "single", "single-gap sheet ('single') or balanced two-slot CPW even mode ('cpw_even')"),
                ],
            },
            BcDesc {
                kind: "lumped_branch".into(),
                name: "Unified lumped circuit branch".into(),
                doc: "Unified lumped circuit branch (RLC, Pi-network, tabulated S-parameter, Thevenin port, or Josephson junction) across a 3D gap sheet or CPW bridge.".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::text("name", "Branch name", "", "unique lumped branch identifier"),
                    ParamDesc::choice("model", "Branch model", &["rlc", "pi_network", "tabulated_sparam", "thevenin_port", "josephson_junction"], "rlc", "lumped branch physical model"),
                    ParamDesc::vector("start", "Start coordinate", "m", 3, "start terminal position [x, y, z] in meters").default_vector(vec![0.0, 0.0, 0.0]),
                    ParamDesc::vector("end", "End coordinate", "m", 3, "end terminal position [x, y, z] in meters").default_vector(vec![0.0, 0.0, 0.0]),
                    ParamDesc::number("width_m", "Sheet width", "m", 0.0, "transverse sheet width in meters (0 infers from sheet geometry)").range(Some(0.0), None),
                    ParamDesc::choice("topology", "RLC topology", &["parallel", "series"], "parallel", "connection topology when model='rlc'"),
                    ParamDesc::number("r_ohm", "Resistance", "Ohm", 0.0, "lumped resistance R in Ohms").range(Some(0.0), None),
                    ParamDesc::number("l_h", "Inductance", "H", 0.0, "lumped inductance L in Henries").range(Some(0.0), None),
                    ParamDesc::number("c_f", "Capacitance", "F", 0.0, "lumped capacitance C in Farads").range(Some(0.0), None),
                    ParamDesc::number("r_series_ohm", "Pi series resistance", "Ohm", 0.0, "series resistance of a pi_network branch in Ohms").range(Some(0.0), None),
                    ParamDesc::number("l_series_h", "Pi series inductance", "H", 0.0, "series inductance of a pi_network branch in Henries").range(Some(0.0), None),
                    ParamDesc::number("c_series_f", "Pi series capacitance", "F", 0.0, "series capacitance of a pi_network branch in Farads").range(Some(0.0), None),
                    ParamDesc::number("g_shunt_start_s", "Pi start shunt conductance", "S", 0.0, "start-terminal shunt conductance of a pi_network branch in Siemens").range(Some(0.0), None),
                    ParamDesc::number("c_shunt_start_f", "Pi start shunt capacitance", "F", 0.0, "start-terminal shunt capacitance of a pi_network branch in Farads").range(Some(0.0), None),
                    ParamDesc::number("g_shunt_end_s", "Pi end shunt conductance", "S", 0.0, "end-terminal shunt conductance of a pi_network branch in Siemens").range(Some(0.0), None),
                    ParamDesc::number("c_shunt_end_f", "Pi end shunt capacitance", "F", 0.0, "end-terminal shunt capacitance of a pi_network branch in Farads").range(Some(0.0), None),
                    ParamDesc::text("touchstone", "Touchstone S-parameter text", "", "Touchstone .s1p or .s2p text when model='tabulated_sparam'"),
                    ParamDesc::number("z0_ohm", "Reference impedance", "Ohm", 0.0, "optional impedance in Ohms (0 uses Touchstone header R or Z_0)").range(Some(0.0), None),
                    ParamDesc::number("Z_0", "Port impedance", "Ohm", 50.0, "reference impedance when model='thevenin_port'").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("v_source", "Open-circuit source voltage", "V", 0.0, "Thevenin open-circuit voltage amplitude V_s when model='thevenin_port'"),
                    ParamDesc::number("v_source_phase_deg", "Source voltage phase", "deg", 0.0, "phase of Thevenin source voltage in degrees"),
                    ParamDesc::number("z_source", "Source internal impedance", "Ohm", 0.0, "internal source impedance in Ohms when model='thevenin_port'").range(Some(0.0), None),
                    ParamDesc::boolean("complex_damping", "Complex port damping", false, "include resistive port damping in 3D cavity eigensolve when model='thevenin_port'"),
                    ParamDesc::number("L_j", "Josephson inductance", "H", 0.0, "linearized Josephson inductance when model='josephson_junction'").range(Some(0.0), None),
                    ParamDesc::number("E_j_Hz", "Josephson energy E_J / h", "Hz", 0.0, "Josephson energy in Hz when model='josephson_junction'").range(Some(0.0), None),
                    ParamDesc::number("C_j", "Junction capacitance", "F", 0.0, "junction capacitance when model='josephson_junction'").range(Some(0.0), None),
                    ParamDesc::number("E_l_Hz", "Parallel inductive energy E_L / h", "Hz", 0.0, "parallel superinductance energy in Hz when model='josephson_junction'").range(Some(0.0), None),
                    ParamDesc::number("phi_ext_rad", "External flux bias", "rad", 0.0, "external reduced flux bias when model='josephson_junction'"),
                    ParamDesc::number("n_g", "Offset charge", "2e", 0.0, "gate offset charge when model='josephson_junction'"),
                    ParamDesc::number("squid_asymmetry", "SQUID junction asymmetry", "", 0.0, "DC-SQUID junction asymmetry in [0, 1) when model='josephson_junction'").range(Some(0.0), Some(1.0)),
                    ParamDesc::choice("formulation", "JJ formulation", &["rank1", "distributed_sheet"], "rank1", "lumped JJ terminal formulation when model='josephson_junction'"),
                    ParamDesc::vector("direction", "Direction", "", 3, "unit vector along branch current flow").default_vector(vec![1.0, 0.0, 0.0]),
                    ParamDesc::choice("mode", "Gap mode", &["single", "cpw_even"], "single", "single-gap sheet ('single') or balanced two-slot CPW even mode ('cpw_even')"),
                ],
            },
            BcDesc {
                kind: "radiation".into(),
                name: "First-order radiation absorbing boundary".into(),
                doc: "First-order Silver-Müller / Sommerfeld absorbing boundary condition (n x (curl E) + i k_0 sqrt(eps_r/mu_r) E_t = 0) on an exterior radiation box face. Best when placed >= lambda/4–lambda/2 from radiators and excited near normal incidence; use `add_absorbing_layer` + `add_pml_conditions` (`pml`) for grazing angles, compact boxes, or broadband sweeps.".into(),
                applies: Applies::Boundary,
                params: vec![],
            },
            BcDesc {
                kind: "waveport".into(),
                name: "Waveguide boundary port".into(),
                doc: "2D boundary-mode waveguide or electrostatic TEM port on an exterior face (or unilateral Huygens interior cross-section when interior=true) in a 3D driven, EME, or DGTD study.".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::text("name", "Port name", "", "unique port identifier").required(),
                    ParamDesc::integer("mode", "Mode index", 1, 1, "1-based index of the guided/TEM boundary mode"),
                    ParamDesc::number("n_eff_guess", "Effective index guess", "", 0.0, "optional target effective index for 2D boundary-mode selection (sorts propagating modes by |n_eff - n_eff_guess|)").range(Some(0.0), None),
                    ParamDesc::number("z0_ohm", "Reference circuit impedance", "Ohm", 0.0, "optional circuit reference impedance Z_0 for DrivenPortData and S->Z/Y conversion (0 or null uses TEM Laplace Z_0 when tem=true or modal wave impedance otherwise)").range(Some(0.0), None),
                    ParamDesc::number("Z_0", "Reference circuit impedance alias", "Ohm", 0.0, "optional alias for z0_ohm").range(Some(0.0), None),
                    ParamDesc::boolean("tem", "TEM mode", false, "solve the 2D electrostatic Laplace problem between disjoint port conductors for a TEM / quasi-TEM mode and compute characteristic impedance Z_0 = sqrt(L'/C')"),
                    ParamDesc::boolean("interior", "Interior unilateral Huygens port", false, "embed a unilateral Huygens surface equivalence port on an interior cross-section inside PML/domain boundaries (omits the exterior Robin DtN condition)"),
                    ParamDesc::numbers("direction", "Propagation direction", "", "optional unit launch propagation vector [dx, dy, dz] pointing into the downstream DUT half-space (required when interior=true)"),
                ],
            },
            BcDesc {
                kind: "sheet_2d".into(),
                name: "Zero-thickness 2D material sheet".into(),
                doc: "Penetrable zero-thickness 2D material sheet (e.g. monolayer Kubo graphene or anisotropic 2D crystal) with 2x2 tangential surface conductivity tensor sigma_2D(omega, T, mu_c, B_0) in Siemens.".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::text("material", "2D sheet material", "", "optional material from the library with a [sheet_2d] block"),
                    ParamDesc::choice("model", "Sheet dispersion model", &["kubo_graphene", "anisotropic", "constant"], "kubo_graphene", "surface conductivity model when material is omitted"),
                    ParamDesc::number("mu_c_eV", "Chemical potential", "eV", 0.3, "Dirac Fermi level / chemical potential mu_c in eV"),
                    ParamDesc::number("tau_s", "Relaxation time", "s", 0.5e-12, "carrier momentum relaxation time tau in seconds").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("temperature", "Temperature", "K", 300.0, "sheet temperature T in Kelvin").range(Some(0.0), None),
                    ParamDesc::number("v_f", "Fermi velocity", "m/s", 1.0e6, "Dirac Fermi velocity v_F in m/s").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("b_0", "Out-of-plane magnetic bias", "T", 0.0, "static out-of-plane magnetic flux density B_0 in Tesla (Hall effect)"),
                    ParamDesc::number("n_layers", "Number of layers", "", 1.0, "effective number of decoupled 2D layers").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("theta_deg", "In-plane rotation", "deg", 0.0, "in-plane rotation angle of principal axes (u, v) in degrees"),
                    ParamDesc::number("sigma_uu_re", "Principal-u real conductivity", "S", 0.0, "inline real sheet conductivity along principal axis u").range(Some(0.0), None),
                    ParamDesc::number("sigma_uu_im", "Principal-u imag conductivity", "S", 0.0, "inline imaginary sheet conductivity along principal axis u"),
                    ParamDesc::number("sigma_vv_re", "Principal-v real conductivity", "S", 0.0, "inline real sheet conductivity along principal axis v").range(Some(0.0), None),
                    ParamDesc::number("sigma_vv_im", "Principal-v imag conductivity", "S", 0.0, "inline imaginary sheet conductivity along principal axis v"),
                    ParamDesc::number("sigma_xy_re", "Antisymmetric Hall real conductivity", "S", 0.0, "inline antisymmetric Hall real part sigma_xy = -sigma_yx"),
                    ParamDesc::number("sigma_xy_im", "Antisymmetric Hall imag conductivity", "S", 0.0, "inline antisymmetric Hall imaginary part sigma_xy = -sigma_yx"),
                    ParamDesc::number("c_ox", "Gate oxide capacitance", "F/m^2", 0.0, "gate oxide capacitance per unit area C_ox for electrostatic chemical-potential gating").range(Some(0.0), None),
                    ParamDesc::number("eps_ox", "Gate oxide relative permittivity", "", 0.0, "gate oxide relative permittivity eps_ox (used with d_ox when c_ox is 0)").range(Some(0.0), None),
                    ParamDesc::number("d_ox", "Gate oxide thickness", "m", 0.0, "gate oxide thickness d_ox in metres (used with eps_ox when c_ox is 0)").range(Some(0.0), None),
                    ParamDesc::number("v_cnp", "Charge-neutrality voltage", "V", 0.0, "gate voltage offset V_CNP at the Dirac charge-neutrality point"),
                    ParamDesc::number("v_gate", "Uniform gate voltage", "V", 0.0, "uniform gate potential bias V_gate when no spatially varying potential field is imported"),
                    ParamDesc::number("f_ref", "Reference frequency", "Hz", 0.0, "reference frequency for conductivity evaluation (0 uses the study frequency)").range(Some(0.0), None),
                ],
            },
            BcDesc {
                kind: "diffraction_port".into(),
                name: "Floquet diffraction port".into(),
                doc: "Planar unit-cell face of a transversely Floquet-periodic driven study expanded in orthonormal TE/TM Rayleigh-Floquet harmonics; every propagating order is an S-matrix channel ('name:(m,n)TE|TM', |S|^2 = diffraction efficiency, S[to][from]), evanescent orders enter the exact DtN operator. Polarisation basis: tm_hat = kt/|kt| for oblique modes or axes_t[0] (e1, +x on a z-normal face) at normal incidence kt=0; te_hat = a_n x tm_hat (+y on a z-normal face with a_n=+z).".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::text("name", "Port name", "", "unique port identifier").required(),
                    ParamDesc::integer("m_max", "Max order along axis 1", -1, -1, "largest |m| of the Rayleigh harmonics along the first transverse axis (-1: automatic, all propagating orders at f_max plus one evanescent ring)"),
                    ParamDesc::integer("n_max", "Max order along axis 2", -1, -1, "largest |n| along the second transverse axis (-1: automatic)"),
                ],
            },
            exc_desc("plane_wave", "Plane-wave excitation", "Scattered-field plane wave E = A exp(i phase) p exp(-i k k_hat.(r - origin)) in the background (eps_bg, mu_bg); 'on' selects the scatterer (contrast) domains.", vec![
                ParamDesc::vector("origin", "Phase origin", "m", 3, "point where the incident phase equals 'phase'").default_vector(vec![0.0, 0.0, 0.0]),
            ]),
            exc_desc("gaussian_beam", "Gaussian-beam excitation", "Scattered-field Gaussian beam of waist w0 focused at 'focus' (exact complex-source/sink beam by default, or the paraxial model); 'on' selects the contrast domains.", vec![
                ParamDesc::vector("focus", "Focus", "m", 3, "beam focus").default_vector(vec![0.0, 0.0, 0.0]),
                ParamDesc::number("waist", "Waist radius w0", "m", 1e-6, "1/e field radius at the focus").range(Some(f64::MIN_POSITIVE), None),
                ParamDesc::choice("model", "Beam model", &["complex_source", "paraxial"], "complex_source", "exact complex-source/sink beam or first-order paraxial Gaussian"),
            ]),
            exc_desc("astigmatic_gaussian_beam", "Astigmatic Gaussian-beam excitation", "Scattered-field elliptical paraxial Gaussian beam with waists (waist_x, waist_y) at axial foci (focus_x, focus_y) relative to 'focus'.", vec![
                ParamDesc::vector("focus", "Reference point", "m", 3, "beam reference point on the axis").default_vector(vec![0.0, 0.0, 0.0]),
                ParamDesc::number("waist_x", "Waist along x_axis", "m", 1e-6, "").range(Some(f64::MIN_POSITIVE), None),
                ParamDesc::number("waist_y", "Waist along y", "m", 1e-6, "").range(Some(f64::MIN_POSITIVE), None),
                ParamDesc::number("focus_x", "Axial focus of x", "m", 0.0, "axial offset of the x waist from 'focus'"),
                ParamDesc::number("focus_y", "Axial focus of y", "m", 0.0, "axial offset of the y waist from 'focus'"),
                ParamDesc::vector("x_axis", "Transverse x axis", "", 3, "projected onto the plane normal to the direction").default_vector(vec![1.0, 0.0, 0.0]),
            ]),
            exc_desc("thin_lens_beam", "Focused thin-lens excitation", "Scattered-field vectorial angular-spectrum focus of an aplanatic lens of numerical aperture NA (Gauss-Legendre x trapezoid superposition of exact plane waves).", vec![
                ParamDesc::vector("focus", "Focus", "m", 3, "geometric focus").default_vector(vec![0.0, 0.0, 0.0]),
                ParamDesc::number("NA", "Numerical aperture", "", 0.5, "n_bg sin(theta_max)").range(Some(f64::MIN_POSITIVE), None),
                ParamDesc::vector("x_axis", "Transverse x axis", "", 3, "pupil x axis").default_vector(vec![1.0, 0.0, 0.0]),
                ParamDesc::number("filling", "Pupil filling factor", "", 0.0, "Gaussian pupil apodization exp(-(sin theta / sin theta_max)^2 / filling^2); 0 = uniform").range(Some(0.0), None),
                ParamDesc::integer("n_theta", "Polar quadrature points", 32, 2, ""),
                ParamDesc::integer("n_phi", "Azimuthal quadrature points", 48, 4, ""),
            ]),
            exc_desc("dipole", "Point-dipole excitation", "Hertzian electric (C m) or magnetic (A m^2) point dipole radiating into the background; it must lie outside the contrast domains selected by 'on'.", vec![
                ParamDesc::vector("position", "Position", "m", 3, "").default_vector(vec![0.0, 0.0, 0.0]),
                ParamDesc::vector("moment", "Moment (real part)", "", 3, "dipole moment, C m (electric) or A m^2 (magnetic)").default_vector(vec![1e-20, 0.0, 0.0]),
                ParamDesc::vector("moment_im", "Moment (imaginary part)", "", 3, "").default_vector(vec![0.0, 0.0, 0.0]),
                ParamDesc::boolean("magnetic", "Magnetic dipole", false, "magnetic instead of electric dipole"),
            ]),
        ]
    }

    fn properties(&self) -> Vec<PropDesc> {
        use PropKind::*;
        let mut props = vec![
            // phase 6 turns the optical properties into dispersion models evaluated at the study wavelength
            PropDesc::new("eps_r", "Relative permittivity", "", Tensor, &[], Some(1.0)),
            PropDesc::new("eps_r_im", "Imaginary permittivity", "", Tensor, &[], Some(0.0)),
            PropDesc::new("loss_tangent", "Dielectric loss tangent", "", Tensor, &[], Some(0.0)),
            PropDesc::new("sigma", "Bulk electrical conductivity", "S/m", Tensor, &[], Some(0.0)),
            PropDesc::new("mu_r", "Relative permeability", "", Scalar, &[], Some(1.0)),
            PropDesc::new(
                "djordjevic_sarkar",
                "Enable Djordjevic-Sarkar dispersion (0 or 1)",
                "",
                Scalar,
                &[],
                Some(0.0),
            ),
            PropDesc::new("loss_ref_freq", "Dispersion loss reference frequency", "Hz", Scalar, &[], Some(1.0e9)),
            PropDesc::new("f_low", "Djordjevic-Sarkar lower cutoff frequency", "Hz", Scalar, &[], Some(1.0e3)),
            PropDesc::new("f_high", "Djordjevic-Sarkar upper cutoff frequency", "Hz", Scalar, &[], Some(1.0e12)),
            PropDesc::new("debye_delta_eps", "Single-pole Debye relaxation strength", "", Scalar, &[], Some(0.0)),
            PropDesc::new("debye_tau", "Single-pole Debye relaxation time", "s", Scalar, &[], Some(0.0)),
            // FR-41 (ADR 143) inline chi^(3) Kerr, TPA, FCA/FCD, chi^(2) d_iJ, and QPM properties (shared by harmonic-balance and time-domain solvers):
            PropDesc::new(
                "n_2",
                "Nonlinear Kerr index",
                "m^2/W",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "chi3_xxxx",
                "Third-order susceptibility chi3_xxxx",
                "m^2/V^2",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "chi3_xxyy",
                "Third-order susceptibility chi3_xxyy",
                "m^2/V^2",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "chi3_xyxy",
                "Third-order susceptibility chi3_xyxy",
                "m^2/V^2",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "chi3_xyyx",
                "Third-order susceptibility chi3_xyyx",
                "m^2/V^2",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "b_over_a",
                "Maker-Terhune cross-polarization ratio B/A",
                "",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(1.0),
            ),
            PropDesc::new(
                "beta_tpa",
                "Two-photon absorption coefficient",
                "m/W",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "sigma_fca",
                "Free-carrier absorption cross-section",
                "m^2",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "k_fcd",
                "Free-carrier dispersion coefficient",
                "m^3",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "tau_c",
                "Free-carrier lifetime",
                "s",
                Scalar,
                &["nonlinear_driven", "nonlinear_modes", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "chi2_d",
                "Second-order nonlinear tensor d_iJ",
                "m/V",
                Matrix3x6,
                &["nonlinear_driven", "dgtd", "fdtd"],
                None,
            ),
            PropDesc::new(
                "qpm_sign",
                "Uniform QPM poling sign (+1 or -1)",
                "",
                Scalar,
                &["nonlinear_driven", "dgtd", "fdtd"],
                Some(1.0),
            ),
            PropDesc::new(
                "qpm_period",
                "Periodic QPM poling period",
                "m",
                Scalar,
                &["nonlinear_driven", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "Lambda_qpm",
                "Periodic QPM poling period alias",
                "m",
                Scalar,
                &["nonlinear_driven", "dgtd", "fdtd"],
                Some(0.0),
            ),
            PropDesc::new(
                "qpm_duty_cycle",
                "Periodic QPM positive-domain duty cycle",
                "",
                Scalar,
                &["nonlinear_driven", "dgtd", "fdtd"],
                Some(0.5),
            ),
            PropDesc::new(
                "qpm_phase_offset",
                "Periodic QPM spatial phase offset",
                "m",
                Scalar,
                &["nonlinear_driven", "dgtd", "fdtd"],
                Some(0.0),
            ),
        ];
        for i in 1..=3 {
            for j in 1..=6 {
                let key: &'static str = match (i, j) {
                    (1, 1) => "d11",
                    (1, 2) => "d12",
                    (1, 3) => "d13",
                    (1, 4) => "d14",
                    (1, 5) => "d15",
                    (1, 6) => "d16",
                    (2, 1) => "d21",
                    (2, 2) => "d22",
                    (2, 3) => "d23",
                    (2, 4) => "d24",
                    (2, 5) => "d25",
                    (2, 6) => "d26",
                    (3, 1) => "d31",
                    (3, 2) => "d32",
                    (3, 3) => "d33",
                    (3, 4) => "d34",
                    (3, 5) => "d35",
                    _ => "d36",
                };
                props.push(PropDesc::new(key, key, "m/V", Scalar, &["nonlinear_driven", "dgtd", "fdtd"], Some(0.0)));
            }
        }
        props
    }

    fn params(&self) -> Vec<ParamDesc> {
        vec![ParamDesc::choice(
            "eo_state",
            "Electro-optic strain state",
            &["clamped", "free"],
            "clamped",
            "selects high-frequency clamped linear electro-optic Pockels tensor r^S ('clamped') or low-frequency free tensor r^T = r^S + p d ('free')",
        )]
    }

    fn fields(&self, study: &str) -> Vec<FieldDesc> {
        // The fields are scalar arrays under the flat names of the window (wafer axes: x lateral, z normal, y along the propagation). A
        // real mode (real solver) has the signed components `Ex`, `Ey`, `Ez`; a complex one (absorbing layers, tilted crystal, loss) has
        // their real parts `Re Ex`, ... after the phase is rotated so that the largest component is real. The complex components are the
        // per-cell fields `Ex`, `Ey`, `Ez` of the solution.
        match study {
            "modes" => vec![
                FieldDesc::new("|E|", "a.u.", &[], "magnitude of the electric field, scaled to a maximum of 1"),
                FieldDesc::new("|Exz|", "a.u.", &[], "magnitude of the transverse (in-plane) part"),
                FieldDesc::new("|Ey|", "a.u.", &[], "magnitude of the longitudinal part (along the propagation)"),
                FieldDesc::new("Ex", "a.u.", &[], "lateral component (real solver; `Re Ex` for a complex mode)"),
                FieldDesc::new(
                    "Ey",
                    "a.u.",
                    &[],
                    "component along the propagation (real solver; `Re Ey` for a complex mode)",
                ),
                FieldDesc::new("Ez", "a.u.", &[], "surface-normal component (real solver; `Re Ez` for a complex mode)"),
                FieldDesc::new(
                    "|H|",
                    "A/m",
                    &[],
                    "magnitude of the magnetic field consistently normalized to |E|_max = 1 V/m",
                ),
                FieldDesc::new(
                    "Hx",
                    "A/m",
                    &[],
                    "lateral magnetic component (real solver; `Re Hx` for a complex mode)",
                ),
                FieldDesc::new(
                    "Hy",
                    "A/m",
                    &[],
                    "component along the propagation (real solver; `Re Hy` for a complex mode)",
                ),
                FieldDesc::new(
                    "Hz",
                    "A/m",
                    &[],
                    "surface-normal magnetic component (real solver; `Re Hz` for a complex mode)",
                ),
            ],
            "bloch" => vec![
                FieldDesc::new("|E|", "a.u.", &[], "magnitude of the electric field, scaled to a maximum of 1"),
                FieldDesc::new("|Exz|", "a.u.", &[], "magnitude of the transverse (in-plane) part"),
                FieldDesc::new("|Ey|", "a.u.", &[], "magnitude of the longitudinal part (along the propagation)"),
                FieldDesc::new(
                    "Re Ex",
                    "a.u.",
                    &[],
                    "real part of the lateral component, phase chosen so that the largest component is real",
                ),
                FieldDesc::new("Re Ey", "a.u.", &[], "real part of the y component (along the propagation)"),
                FieldDesc::new("Re Ez", "a.u.", &[], "real part of the surface-normal component"),
                FieldDesc::new(
                    "|H|",
                    "A/m",
                    &[],
                    "magnitude of the magnetic field consistently normalized to |E|_max = 1 V/m (per-cell complex Hx, Hy, Hz emitted in A/m)",
                ),
                FieldDesc::new("Re Hx", "A/m", &[], "real part of the lateral magnetic component"),
                FieldDesc::new("Re Hy", "A/m", &[], "real part of the y magnetic component"),
                FieldDesc::new("Re Hz", "A/m", &[], "real part of the surface-normal magnetic component"),
            ],
            "nonlinear_modes" => vec![
                FieldDesc::new("|E|", "a.u.", &[], "magnitude of the electric field, scaled to a maximum of 1"),
                FieldDesc::new("|Exz|", "a.u.", &[], "magnitude of the transverse (in-plane) part"),
                FieldDesc::new("|Ey|", "a.u.", &[], "magnitude of the longitudinal part (along the propagation)"),
                FieldDesc::new(
                    "Re Ex",
                    "a.u.",
                    &[],
                    "real part of the lateral component, phase chosen so that the largest component is real",
                ),
                FieldDesc::new("Re Ey", "a.u.", &[], "real part of the y component (along the propagation)"),
                FieldDesc::new("Re Ez", "a.u.", &[], "real part of the surface-normal component"),
                FieldDesc::new(
                    "|H|",
                    "A/m",
                    &[],
                    "magnitude of the magnetic field consistently normalized to |E|_max = 1 V/m",
                ),
                FieldDesc::new(
                    "Hx",
                    "A/m",
                    &[],
                    "lateral magnetic component (real solver; `Re Hx` for a complex mode)",
                ),
                FieldDesc::new(
                    "Hy",
                    "A/m",
                    &[],
                    "component along the propagation (real solver; `Re Hy` for a complex mode)",
                ),
                FieldDesc::new(
                    "Hz",
                    "A/m",
                    &[],
                    "surface-normal magnetic component (real solver; `Re Hz` for a complex mode)",
                ),
            ],
            "axisymmetric_modes" => vec![
                FieldDesc::new("|E|", "a.u.", &[], "magnitude of the electric field, scaled to a maximum of 1"),
                FieldDesc::new(
                    "Re Ex",
                    "a.u.",
                    &[],
                    "real part of the radial component, phase chosen so that the largest component is real",
                ),
                FieldDesc::new("Re Ey", "a.u.", &[], "real part of the azimuthal component"),
                FieldDesc::new("Re Ez", "a.u.", &[], "real part of the axial (z) component"),
                FieldDesc::new(
                    "|H|",
                    "A/m",
                    &[],
                    "magnitude of the magnetic field consistently normalized to |E|_max = 1 V/m",
                ),
                FieldDesc::new("Re Hx", "A/m", &[], "real part of the radial magnetic component"),
                FieldDesc::new("Re Hy", "A/m", &[], "real part of the azimuthal magnetic component"),
                FieldDesc::new("Re Hz", "A/m", &[], "real part of the axial (z) magnetic component"),
            ],
            "cavity" | "driven" => vec![
                FieldDesc::new("|E|", "a.u.", &[], "magnitude of the electric field, scaled to a maximum of 1"),
                FieldDesc::new(
                    "Re Ex",
                    "a.u.",
                    &[],
                    "real part of the lateral component, phase chosen so that the largest component is real",
                ),
                FieldDesc::new("Re Ey", "a.u.", &[], "real part of the y component"),
                FieldDesc::new("Re Ez", "a.u.", &[], "real part of the surface-normal component"),
                FieldDesc::new(
                    "|H|",
                    "A/m",
                    &[],
                    "magnitude of the magnetic field (per-cell complex Hx, Hy, Hz emitted in A/m)",
                ),
                FieldDesc::new(
                    "Re Hx",
                    "A/m",
                    &[],
                    "real part of the lateral magnetic component (per-cell Hx emitted in A/m)",
                ),
                FieldDesc::new(
                    "Re Hy",
                    "A/m",
                    &[],
                    "real part of the y magnetic component (per-cell Hy emitted in A/m)",
                ),
                FieldDesc::new(
                    "Re Hz",
                    "A/m",
                    &[],
                    "real part of the surface-normal magnetic component (per-cell Hz emitted in A/m)",
                ),
            ],
            "bloch_bands" | "eme" | "nonlinear_driven" | "dgtd" | "fdtd" => vec![
                FieldDesc::new("|E|", "a.u.", &[], "magnitude of the electric field, scaled to a maximum of 1"),
                FieldDesc::new(
                    "Re Ex",
                    "a.u.",
                    &[],
                    "real part of the lateral component, phase chosen so that the largest component is real",
                ),
                FieldDesc::new("Re Ey", "a.u.", &[], "real part of the y component (along the propagation)"),
                FieldDesc::new("Re Ez", "a.u.", &[], "real part of the surface-normal component"),
            ],
            "planar_ie" => vec![
                FieldDesc::new("|E|", "a.u.", &[], "magnitude of normalized sheet surface current density, scaled to a maximum of 1"),
                FieldDesc::new("|J_s|", "A/m", &[], "magnitude of sheet surface current density"),
                FieldDesc::new("Re Jsx", "A/m", &[], "real part of x-directed sheet surface current"),
                FieldDesc::new("Re Jsy", "A/m", &[], "real part of y-directed sheet surface current"),
                FieldDesc::new("Re q", "C", &[], "real part of panel charge"),
            ],
            _ => vec![],
        }
    }

    fn exports(&self) -> Vec<FieldLink> {
        vec![
            FieldLink::new("ems.E", "optical_field"),
            FieldLink::new("ems.Q_opt", "heat_source").with_combine(nyx_physics::CombineOp::Sum),
        ]
    }

    fn study_exports(&self, study: &str) -> Vec<FieldLink> {
        match study {
            "modes" | "cavity" | "axisymmetric_modes" => vec![
                FieldLink::new("ems.E", "optical_field").with_default_solution(nyx_physics::DefaultSolution::First),
                FieldLink::new("ems.Q_opt", "heat_source")
                    .with_combine(nyx_physics::CombineOp::Sum)
                    .with_default_solution(nyx_physics::DefaultSolution::First),
            ],
            "bloch" | "bloch_bands" => {
                vec![FieldLink::new("ems.E", "optical_field").with_default_solution(nyx_physics::DefaultSolution::First)]
            }
            "eme" | "nonlinear_driven" | "nonlinear_modes" | "dgtd" | "fdtd" | "planar_ie" => {
                vec![FieldLink::new("ems.E", "optical_field")]
            }
            _ => self.exports(),
        }
    }

    fn spec_exports(
        &self,
        spec: &ProblemSpec,
        library: Option<&std::sync::Arc<femcore::material::Library>>,
    ) -> Vec<FieldLink> {
        if !matches!(spec.study.kind.as_str(), "modes" | "cavity" | "axisymmetric_modes" | "driven") {
            return self.study_exports(&spec.study.kind);
        }
        let lossy_bc = spec.bcs.iter().any(|bc| match bc.kind.as_str() {
            "sheet_2d" => true,
            "surface_impedance" => {
                let lossless = bc.params.get("lossless").and_then(|v| v.as_bool()).unwrap_or(false);
                let rs = bc.params.get("R_s").and_then(|v| v.as_f64()).unwrap_or(0.0);
                let sigma = bc.params.get("sigma").and_then(|v| v.as_f64()).unwrap_or(0.0);
                let has_mat = bc.params.get("material").and_then(|v| v.as_str()).is_some_and(|s| !s.trim().is_empty());
                !lossless && (rs > 0.0 || sigma > 0.0 || has_mat)
            }
            _ => false,
        });
        let lossy_mat = if lossy_bc {
            true
        } else {
            let f_ref = spec
                .study
                .params
                .get("freq")
                .and_then(|v| v.as_f64())
                .or_else(|| spec.study.params.get("f_search").and_then(|v| v.as_f64()))
                .or_else(|| {
                    spec.study.params.get("freqs_hz").and_then(|v| v.as_array()).and_then(|a| {
                        let first = a.first().and_then(|x| x.as_f64());
                        let last = a.last().and_then(|x| x.as_f64());
                        match (first, last) {
                            (Some(a), Some(b)) if a > 0.0 && b > 0.0 => Some(0.5 * (a + b)),
                            _ => None,
                        }
                    })
                })
                .or_else(|| {
                    let a = spec.study.params.get("f_min").and_then(|v| v.as_f64());
                    let b = spec.study.params.get("f_max").and_then(|v| v.as_f64());
                    match (a, b) {
                        (Some(f0), Some(f1)) if f0 > 0.0 && f1 >= f0 => Some(0.5 * (f0 + f1)),
                        _ => None,
                    }
                });
            let lam = f_ref.filter(|f| *f > 0.0 && f.is_finite()).map(|f| C0 / f);
            match nyx_physics::decode::materials_by_region(spec, library, lam, &self.properties()) {
                Ok((_, mats)) => mats.has_complex_permittivity() || mats.has_conductive_loss(),
                Err(_) => true,
            }
        };
        if lossy_mat {
            self.study_exports(&spec.study.kind)
        } else if spec.study.kind == "driven" {
            vec![FieldLink::new("ems.E", "optical_field")]
        } else {
            vec![FieldLink::new("ems.E", "optical_field").with_default_solution(nyx_physics::DefaultSolution::First)]
        }
    }

    fn imports(&self) -> Vec<FieldLink> {
        vec![
            FieldLink::new("ems.temperature", "temperature"),
            FieldLink::new("ems.potential", "potential"),
            FieldLink::new("ems.electric_field", "electric_field"),
            FieldLink::new("ems.strain", "strain"),
        ]
    }

    fn study_imports(&self, study: &str) -> Vec<FieldLink> {
        if study == "fdtd" {
            vec![]
        } else {
            self.imports()
        }
    }

    fn validate(&self, spec: &ProblemSpec, mesh: &Mesh) -> Result<(), Error> {
        if spec.study.kind == "planar_ie" {
            return validate_mesh_free_planar_spec(spec, mesh.first_non_finite(), mesh.dim());
        }
        if matches!(spec.study.kind.as_str(), "cavity" | "bloch" | "driven") && spec.order >= 3 {
            hp_cavity::check_ems_hp_spec(mesh.dim(), spec)?;
        } else {
            let max_order = if spec.study.kind == "dgtd" { 3 } else { 2 };
            if !(1..=max_order).contains(&spec.order) {
                return Err(Error::Unsupported(format!("ems supports element order 1 and 2, not {}", spec.order)));
            }
        }
        if matches!(spec.study.kind.as_str(), "fdtd" | "dgtd" | "eme") {
            PreparedMesh::from_mesh(mesh.clone()).check_geometry_only()?;
        } else {
            check_mesh(mesh)?;
        }
        // the study names the kernel, the mesh must be of its dimension
        let studies = self.studies();
        if let Some(sd) = studies.iter().find(|s| s.kind == spec.study.kind) {
            let ok = match sd.dims {
                Dims::Two => mesh.dim() == 2,
                Dims::Three => mesh.dim() == 3,
                Dims::Both => true,
            };
            if !ok {
                return Err(Error::invalid(format!(
                    "the study '{}' needs a {} mesh, this one is {}D",
                    sd.kind,
                    if sd.dims == Dims::Two { "2D" } else { "3D" },
                    mesh.dim()
                )));
            }
        }
        Ok(())
    }

    fn validate_prepared(&self, spec: &ProblemSpec, mesh: &PreparedMesh) -> Result<(), Error> {
        if spec.study.kind == "planar_ie" {
            return validate_mesh_free_planar_spec(spec, mesh.mesh().first_non_finite(), mesh.dim());
        }
        if matches!(spec.study.kind.as_str(), "cavity" | "bloch" | "driven") && spec.order >= 3 {
            hp_cavity::check_ems_hp_spec(mesh.dim(), spec)?;
        } else {
            let max_order = if spec.study.kind == "dgtd" { 3 } else { 2 };
            if !(1..=max_order).contains(&spec.order) {
                return Err(Error::Unsupported(format!("ems supports element order 1 and 2, not {}", spec.order)));
            }
        }
        if matches!(spec.study.kind.as_str(), "fdtd" | "dgtd" | "eme") {
            mesh.check_geometry_only()?;
        } else {
            mesh.check()?;
        }
        // the study names the kernel, the mesh must be of its dimension
        let studies = self.studies();
        if let Some(sd) = studies.iter().find(|s| s.kind == spec.study.kind) {
            let ok = match sd.dims {
                Dims::Two => mesh.dim() == 2,
                Dims::Three => mesh.dim() == 3,
                Dims::Both => true,
            };
            if !ok {
                return Err(Error::invalid(format!(
                    "the study '{}' needs a {} mesh, this one is {}D",
                    sd.kind,
                    if sd.dims == Dims::Two { "2D" } else { "3D" },
                    mesh.dim()
                )));
            }
        }
        Ok(())
    }

    fn sizing(&self, spec: &ProblemSpec, library: Option<&std::sync::Arc<femcore::material::Library>>) -> Sizing {
        use femcore::material::tensor_global;
        use femcore::meshing::physics_size::{optical_wavelength, speed_of_light};
        let empty = Sizing { order: spec.order, headroom: 1.0, wavelengths: Default::default() };
        let studies = self.studies();
        let Some(sd) = studies.iter().find(|s| s.kind == spec.study.kind) else { return empty };
        let sp = nyx_physics::decode::Params::new(&spec.study.params, &sd.params);
        // a mode study resolves the wave at its frequency; the eigenfrequency studies find modes above the one they search around
        let (freq, headroom) = match spec.study.kind.as_str() {
            "modes" | "bloch" | "eme" | "nonlinear_modes" => (sp.number("freq").unwrap_or(0.0), 1.0),
            "nonlinear_driven" => {
                let f1 = sp.number("freq").unwrap_or(0.0);
                let f2 = sp.number("freq_2").unwrap_or(0.0);
                let proc = sp.text("process").unwrap_or_default();
                let f_hi = match proc.as_str() {
                    "shg" => 2.0 * f1,
                    "sfg" => f1 + f2.max(0.0),
                    "chi3_xpm" | "dfg" | "opa" => f1.max(f2),
                    _ => f1,
                };
                (f_hi, 1.0)
            }
            "cavity" | "axisymmetric_modes" | "bloch_bands" => (sp.number("f_search").unwrap_or(0.0), 1.5),
            "driven" | "dgtd" | "planar_ie" => {
                let f_hi = sp
                    .optional_numbers("freqs_hz")
                    .ok()
                    .flatten()
                    .and_then(|fs| fs.into_iter().filter(|f| f.is_finite() && *f > 0.0).reduce(f64::max))
                    .or_else(|| sp.number("f_max").ok().filter(|&f| f > 0.0))
                    .or_else(|| sp.number("f0").ok())
                    .unwrap_or(0.0);
                (f_hi, 1.0)
            }
            "fdtd" => {
                let lam = sp.number("wavelength_min").unwrap_or(0.0);
                let f_hi = if lam > 0.0 && lam.is_finite() { speed_of_light() / lam } else { 0.0 };
                (f_hi, 1.0)
            }
            _ => return empty,
        };
        if !(freq > 0.0 && freq.is_finite()) {
            return empty;
        }
        let lam0 = speed_of_light() / freq;
        let Ok((names, m)) = nyx_physics::decode::materials_by_region(spec, library, Some(lam0), &self.properties())
        else {
            return empty;
        };
        let mut wavelengths = std::collections::BTreeMap::new();
        for (i, region) in names.iter().enumerate() {
            let label = i as i32 + 1;
            let eps = match m
                .aniso
                .get(&label)
                .and_then(|a| a.permittivity.as_ref().map(|t| tensor_global(t, a.euler_deg)))
            {
                Some(t) => t,
                None => {
                    let e = m.get(label, "eps_r").unwrap_or(1.0);
                    [[e, 0.0, 0.0], [0.0, e, 0.0], [0.0, 0.0, e]]
                }
            };
            wavelengths.insert(region.clone(), optical_wavelength(&eps, m.get(label, "mu_r").unwrap_or(1.0), lam0));
        }
        Sizing { order: spec.order, headroom, wavelengths }
    }

    fn solve(&self, mesh: &Mesh, spec: &ProblemSpec, ctx: &mut Ctx) -> Result<SolveResult, Error> {
        validate_spec(self, spec)?;
        let prepared = ctx.ensure_prepared(mesh);
        self.validate_prepared(spec, &prepared)?;
        let mut problem = decode(spec, ctx)?;
        if spec.study.kind != "planar_ie" {
            problem.apply_transferred_inputs(mesh, ctx)?;
        }
        let pm_ref = ctx.planar_model.as_deref();
        run_prepared_with_planar_model(&prepared, &problem, &ctx.progress, pm_ref)
    }

    fn sensitivity(
        &self,
        mesh: &Mesh,
        spec: &ProblemSpec,
        ctx: &mut Ctx,
        req: &SensitivityRequest,
    ) -> Result<SensitivityReport, Error> {
        crate::sensitivity::compute_sensitivity(self, mesh, spec, ctx, req)
    }
}

fn validate_mesh_free_planar_spec(
    spec: &ProblemSpec,
    non_finite_pt: Option<(usize, usize)>,
    mesh_dim: usize,
) -> Result<(), Error> {
    if spec.order != 1 {
        return Err(Error::Unsupported(format!(
            "planar_ie uses lowest-order RWG/pulse planar bases (order = 1), not order {}",
            spec.order
        )));
    }
    if let Some((i, k)) = non_finite_pt {
        return Err(Error::NonFinite(format!(
            "the mesh has a non-finite coordinate (point {i}, axis {k}): NaN or infinity in the geometry"
        )));
    }
    if mesh_dim != 3 {
        return Err(Error::invalid(format!(
            "the study 'planar_ie' needs a 3D mesh/model context, this one is {mesh_dim}D"
        )));
    }
    if spec.study.params.get("adapt_passes").and_then(|v| v.as_i64()).unwrap_or(1) > 1 {
        return Err(Error::Unsupported(
            "planar_ie is a fixed-panel 2.5D MoM solver and does not support 'adapt_passes > 1'".into(),
        ));
    }
    for bc in &spec.bcs {
        if matches!(
            bc.kind.as_str(),
            "pml"
                | "radiation"
                | "waveport"
                | "diffraction_port"
                | "floquet_port"
                | "periodic"
                | "open"
                | "pmc"
                | "sheet_2d"
                | "symmetry"
                | "plane_wave"
                | "gaussian_beam"
                | "astigmatic_gaussian_beam"
                | "thin_lens_beam"
                | "dipole"
        ) {
            return Err(Error::Unsupported(format!(
                "planar_ie uses a layered grounded PEC box Green's function and does not support '{}' conditions",
                bc.kind
            )));
        }
    }
    Ok(())
}

/// Solves a typed problem: checks the numbers, runs the kernel of the study under `progress` (stage log, cancellation) and appends the
/// stage log to the result. `Physics::solve` is this after `decode`; code that already has mesh numbers calls it directly.
pub fn run(mesh: &Mesh, problem: &Problem, progress: &Arc<Progress>) -> Result<SolveResult, Error> {
    let prepared = PreparedMesh::from_mesh(mesh.clone());
    run_prepared_with_planar_model(&prepared, problem, progress, None)
}

/// Cached variant of [`run`] skipping `MixedDiscretisation` for `Fdtd`/`Dgtd`/`Eme` and reusing
/// cached validation and `MixedDiscretisation` from [`PreparedMesh`] for FEM studies.
pub fn run_prepared(
    prepared: &PreparedMesh,
    problem: &Problem,
    progress: &Arc<Progress>,
) -> Result<SolveResult, Error> {
    run_prepared_with_planar_model(prepared, problem, progress, None)
}

/// Cached variant of [`run_prepared`] accepting an explicit [`femcore::planar::PlanarModel`] for `Study::PlanarIe`.
pub fn run_prepared_with_planar_model(
    prepared: &PreparedMesh,
    problem: &Problem,
    progress: &Arc<Progress>,
    planar_model: Option<&femcore::planar::PlanarModel>,
) -> Result<SolveResult, Error> {
    let _installed = progress::install(progress);
    let first_line = progress.log().len();
    if matches!(problem.study, Study::Cavity { .. } | Study::Bloch { .. } | Study::Driven { .. }) && problem.order >= 3
    {
        hp_cavity::check_ems_hp_problem(prepared.mesh().dim(), problem)?;
    } else {
        let max_order = if matches!(problem.study, Study::Dgtd(_)) { 3 } else { 2 };
        if !(1..=max_order).contains(&problem.order) {
            return Err(Error::invalid("element order must be 1 or 2"));
        }
    }
    if progress.is_cancelled() {
        return Err(Error::Cancelled);
    }
    let mesh = prepared.mesh();
    problem.check_finite().map_err(Error::NonFinite)?;
    if matches!(problem.study, Study::Cavity { .. })
        && problem.lumped_elements.iter().any(|le| le.topology == LumpedElementTopology::TabulatedSParam)
    {
        return Err(Error::Unsupported("tabulated_sparam lumped_element requires study='driven', not 'cavity'".into()));
    }
    // a layer along y has no meaning in the plane of a cross-section (x-z)
    if mesh.dim() == 2 {
        if let Some((dom, _)) = problem.materials.pml.iter().find(|(_, p)| p.y != femcore::props::PmlDir::Off) {
            return Err(Error::invalid(format!("the perfectly matched layer of domain {dom} absorbs along y, which is out of the plane of a 2D cross-section (x-z): use z for the direction of the surface normal")));
        }
    }
    let (mut result, check_mixed): (SolveResult, Option<std::sync::Arc<MixedDiscretisation>>) =
        if matches!(problem.study, Study::PlanarIe(_)) {
            let Some(pm) = planar_model else {
                return Err(Error::Unsupported(
                    "planar_ie requires a PlanarModel via Ctx::planar_model or run_prepared_with_planar_model".into(),
                ));
            };
            let _s = progress::stage(format!(
                "solving 2.5D planar_ie via A-EFIE P-FFT ({} sheet panels, {} RWG edges)",
                pm.panels.len(),
                pm.edges.len(),
            ));
            let res = solve_planar_ie(pm, problem).map_err(Error::from_kernel)?;
            (res, None)
        } else if matches!(problem.study, Study::Eme { .. } | Study::Dgtd(_) | Study::Fdtd(..)) {
            prepared.check_geometry_only()?;
            let _s = progress::stage(format!(
                "solving EM waves (time-domain / EME) on a {}D mesh of {} cells",
                mesh.dim(),
                mesh.n_cells()
            ));
            let res = match problem.study {
                Study::Eme { .. } => {
                    if !mesh.is_pure_simplex() {
                        return Err(Error::unsupported(
                            "EME requires a pure-simplex mesh without Quad, Prism, or Hex cells",
                        ));
                    }
                    solve_eme(mesh, problem)
                }
                Study::Dgtd(_) => run_dgtd(mesh, problem),
                Study::Fdtd(..) => {
                    if !mesh.is_pure_simplex() {
                        return Err(Error::unsupported(
                            "FDTD requires a pure-simplex mesh without Quad, Prism, or Hex cells",
                        ));
                    }
                    run_fdtd(mesh, problem)
                }
                _ => unreachable!(),
            }
            .map_err(Error::from_kernel)?;
            let cm = if matches!(problem.study, Study::Dgtd(_)) && !mesh.is_pure_simplex() {
                Some(std::sync::Arc::new(nyx_physics::discretise_mixed(mesh)?))
            } else {
                None
            };
            (res, cm)
        } else {
            let _s = progress::stage(format!(
                "solving EM waves (mode analysis) on a {}D mesh of {} cells",
                mesh.dim(),
                mesh.n_cells()
            ));
            let mixed = prepared.check_and_mixed()?;
            let force_mixed = matches!(problem.study, Study::BlochBands(_))
                || (matches!(problem.study, Study::Cavity { .. })
                    && problem.dispersive_qnm.is_none()
                    && problem.cavity_solver == "ams_jd");
            let use_mixed =
                force_mixed || !mixed.is_pure_simplex() || (mesh.dim() == 2 && !mixed.edge_nodes.is_empty());
            if matches!(problem.study, Study::Cavity { .. }) && problem.order >= 3 {
                let res = if problem.dispersive_qnm.is_some() {
                    hp_qnm::solve_dispersive_qnm_hp(mesh, &mixed, problem)
                } else {
                    hp_cavity::solve_cavity_hp(mesh, &mixed, problem)
                }
                .map_err(Error::from_kernel)?;
                (res, Some(mixed))
            } else if matches!(problem.study, Study::Bloch { .. }) && problem.order >= 3 {
                let res = hp_bloch::solve_bloch_hp(mesh, &mixed, problem).map_err(Error::from_kernel)?;
                (res, Some(mixed))
            } else if matches!(problem.study, Study::Driven { .. }) && problem.order >= 3 {
                let res = hp_driven::solve_driven_hp(mesh, &mixed, problem).map_err(Error::from_kernel)?;
                (res, Some(mixed))
            } else if use_mixed {
                if mixed.dim == 3 && matches!(problem.study, Study::Cavity { .. } | Study::Driven { .. }) {
                    mixed_ops::validate_port_contacts_3d_mixed(&mixed, problem).map_err(Error::invalid)?;
                }
                let (res, is_native_mixed) = match problem.study {
                    Study::Modes { .. } => (solve_waveguide_mixed(mesh, &mixed, problem), true),
                    Study::AxisymmetricModes { .. } => {
                        if problem.dispersive_qnm.is_some() {
                            let d = discretise(mesh)?;
                            (solve_axisym_dispersive_qnm(&d, problem), false)
                        } else {
                            (solve_axisymmetric_mixed(mesh, &mixed, problem), true)
                        }
                    }
                    Study::Cavity { .. } => {
                        if problem.dispersive_qnm.is_some() {
                            let d = nyx_physics::discretise_simplex_only(mesh, "dispersive QNM cavity solver")?;
                            validate_port_contacts_3d(&d, problem).map_err(Error::invalid)?;
                            (solve_dispersive_qnm(&d, problem), false)
                        } else if problem.cavity_solver == "ams_jd" {
                            (solve_cavity_mixed_ams(mesh, &mixed, problem), true)
                        } else {
                            (solve_cavity_mixed(mesh, &mixed, problem), true)
                        }
                    }
                    Study::Bloch { .. } => (solve_bloch_mixed(mesh, &mixed, problem), true),
                    Study::BlochBands(_) => (solve_bloch_bands_mixed(mesh, &mixed, problem), true),
                    Study::Driven { .. } => (solve_driven_mixed(mesh, &mixed, problem), true),
                    Study::Eme { .. } => (solve_eme(mesh, problem), false),
                    Study::NonlinearDriven(_) => {
                        let d = nyx_physics::discretise_simplex_only(mesh, "nonlinear driven EM solver")?;
                        validate_port_contacts_3d(&d, problem).map_err(Error::invalid)?;
                        (solve_nonlinear_driven(&d, problem), false)
                    }
                    Study::NonlinearModes(_) => {
                        let d = nyx_physics::discretise_simplex_only(mesh, "nonlinear waveguide modes solver")?;
                        (solve_nonlinear_modes(&d, problem), false)
                    }
                    Study::Dgtd(_) => (run_dgtd(mesh, problem), !mesh.is_pure_simplex()),
                    Study::Fdtd(..) => (run_fdtd(mesh, problem), false),
                    Study::PlanarIe(_) => unreachable!("planar_ie handled above"),
                };
                (res.map_err(Error::from_kernel)?, is_native_mixed.then_some(mixed))
            } else {
                let d = discretise(mesh)?;
                if d.dim == 3
                    && matches!(problem.study, Study::Cavity { .. } | Study::Driven { .. } | Study::NonlinearDriven(_))
                {
                    validate_port_contacts_3d(&d, problem).map_err(Error::invalid)?;
                }
                let res = match problem.study {
                    Study::Modes { .. } => solve_waveguide(&d, problem),
                    Study::AxisymmetricModes { .. } => solve_axisymmetric(&d, problem),
                    Study::Cavity { .. } => solve_cavity(&d, problem),
                    Study::Bloch { .. } => solve_bloch(&d, problem),
                    Study::BlochBands(_) => unreachable!(),
                    Study::Driven { .. } => solve_driven(&d, problem),
                    Study::Eme { .. } => solve_eme(mesh, problem),
                    Study::NonlinearDriven(_) => solve_nonlinear_driven(&d, problem),
                    Study::NonlinearModes(_) => solve_nonlinear_modes(&d, problem),
                    Study::Dgtd(_) => run_dgtd(mesh, problem),
                    Study::Fdtd(..) => run_fdtd(mesh, problem),
                    Study::PlanarIe(_) => unreachable!("planar_ie handled above"),
                }
                .map_err(Error::from_kernel)?;
                (res, None)
            }
        };
    if matches!(problem.study, Study::Modes { .. })
        && (!problem.guided_domains.is_empty() || problem.min_fraction > 0.0 || problem.sort_by_neff)
    {
        filter_and_sort_guided_modes(
            &mut result,
            &GuidedModeFilter {
                guided_domains: problem.guided_domains.clone(),
                min_fraction: problem.min_fraction,
                max_layer_fraction: None,
                sort_by_neff: problem.sort_by_neff,
                max_modes: None,
            },
        )
        .map_err(Error::from_kernel)?;
    }
    if let Some(ref mixed) = check_mixed {
        nyx_physics::check_result_finite_mixed(&result, mixed)?;
    } else {
        check_result_finite(&result)?;
    }
    if !problem.compute_cell_fields {
        for sol in &mut result.solutions {
            sol.cell_fields.clear();
            sol.cell_fields.shrink_to_fit();
        }
    }
    nyx_physics::append_permittivity_provenance(
        &problem.permittivity_provenance,
        "ems",
        problem.study.kind(),
        &mut result,
    );
    result.log.extend(progress.log().into_iter().skip(first_line));
    diag::maybe_warn_fewer_modes(problem, &mut result);
    Ok(result)
}
