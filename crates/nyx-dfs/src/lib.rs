// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx-dfs: diffusion physics (`dfs`, ADR 12): electrostatics and heat transfer, stationary and transient.
//!
//! The crate holds the typed problem (`problem`, decoded from the envelope by `problem::decode`), the kernels in the three stages of ADR 9
//! (`electro`: `assemble_electrostatics`, `solve_potential`, `electrostatics_fields`; `heat`: `assemble_heat`, `solve_heat_states`,
//! `heat_fields`) and the `Physics` implementation below. Moved here from `femcore::dfs` in restructure phase 4 (ADR 41).

// The kernels index several arrays with one loop variable, the form that matches the formulas (as in femcore).
#![allow(clippy::needless_range_loop)]

pub mod ac_loss;
mod common;
mod complex_scalar;
pub mod conduction;
mod diag;
pub mod electro;
pub mod heat;
pub mod heat_harmonic;
pub mod hp_scalar;
pub mod magneto;
pub mod magnetodynamic;
pub mod planar_bem;
pub mod problem;
pub mod sensitivity;

pub use conduction::{
    assemble_conduction, conduction_fields, solve_conduction, solve_conduction_mixed, solve_conduction_potential,
    ConductionAssembly,
};
pub use electro::{
    assemble_electrostatics, electrostatics_fields, solve_electrostatics, solve_electrostatics_mixed, solve_potential,
    ElectroAssembly, EPS0,
};
pub use heat::{assemble_heat, heat_fields, solve_heat, solve_heat_mixed, solve_heat_states, HeatStates, HeatSystem};
pub use heat_harmonic::{solve_heat_harmonic, solve_heat_harmonic_mixed};
pub use hp_scalar::{
    check_dfs_hp_problem, check_dfs_hp_spec, is_supported_hp_order, solve_conduction_hp, solve_electrostatics_hp,
    solve_heat_stationary_hp, MAX_DFS_HP_ORDER,
};
pub use magneto::{solve_magnetostatics, solve_magnetostatics_mixed, solve_planar_stream_from_model, MU0};
pub use magnetodynamic::{solve_magnetodynamic, solve_magnetodynamic_mixed};
pub use planar_bem::{layered_greens_function, solve_planar_bem, solve_planar_bem_with_planar_model, LayeredStack};
pub use problem::{decode, Bc, BcKind, IeCoordKind, IeProfile, InfiniteElementSpec, Problem, Study, SIGMA_SB};

use femcore::progress::{self, Progress};
use nyx_physics::*;
use std::sync::Arc;

pub struct Dfs;

const WAFER: [&str; 3] = ["x", "y", "z"];

impl Physics for Dfs {
    fn id(&self) -> &'static str {
        "dfs"
    }

    fn name(&self) -> &'static str {
        "Diffusion (electrostatics, heat transfer, magnetostatics)"
    }

    fn studies(&self) -> Vec<StudyDesc> {
        let singular_edges_param = || {
            ParamDesc::choice(
                "singular_edges",
                "Singular edge enrichment",
                &["none", "quarter_point"],
                "none",
                "quarter_point: Barsoum 1/4-point mid-edge node shift on P2 elements meeting open conductor sheet tips/rim edges",
            )
        };
        let freq_param = || {
            ParamDesc::number(
                "freq",
                "Operating frequency",
                "Hz",
                0.0,
                "operating frequency for AC quasi-static dielectric loss (G and Q_diel; 0 for DC)",
            )
            .range(Some(0.0), None)
        };
        let bioheat_params = || -> Vec<ParamDesc> {
            vec![
                ParamDesc::number(
                    "w_b",
                    "Blood perfusion coefficient",
                    "W/(m^3 K)",
                    0.0,
                    "default volumetric Pennes bioheat blood perfusion rate w_b >= 0 (overridden per domain by material 'w_b' or 'perfusion')",
                )
                .range(Some(0.0), None),
                ParamDesc::number(
                    "perfusion",
                    "Blood perfusion coefficient (alias)",
                    "W/(m^3 K)",
                    0.0,
                    "alias for default volumetric Pennes bioheat perfusion rate w_b >= 0",
                )
                .range(Some(0.0), None),
                ParamDesc::number(
                    "t_blood",
                    "Blood reference temperature",
                    "K",
                    310.15,
                    "arterial blood reference temperature for Pennes bioheat perfusion (default 310.15 K)",
                ),
            ]
        };
        vec![
            StudyDesc {
                kind: "electrostatic".into(),
                name: "Electrostatics".into(),
                doc: "Potential, field, and multi-terminal capacitance matrix: div(eps grad V) = -rho_v.".into(),
                dims: Dims::Both,
                params: vec![
                    ParamDesc::choice(
                        "formulation",
                        "Formulation",
                        &["volumetric_fem", "planar_bem", "auto"],
                        "volumetric_fem",
                        "volumetric_fem: 2D/3D finite elements; planar_bem: 2D layered-dielectric boundary elements on planar conductor sheets; auto: planar_bem when applicable, otherwise volumetric_fem",
                    ),
                    singular_edges_param(),
                    ParamDesc::boolean(
                        "richardson",
                        "Richardson extrapolation",
                        false,
                        "in planar_bem, solve on 1->4 subdivided sheet panels and apply log-space SPD Richardson extrapolation",
                    ),
                    ParamDesc::integer(
                        "adapt_passes",
                        "Adaptive passes",
                        1,
                        1,
                        "number of goal-oriented h-adaptive mesh refinement passes (1 disables AMR)",
                    ),
                    ParamDesc::number(
                        "adapt_rel_tol",
                        "Adaptive relative tolerance",
                        "",
                        0.001,
                        "pass-to-pass relative capacitance convergence threshold",
                    )
                    .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer(
                        "adapt_min_converged_passes",
                        "Minimum converged passes",
                        1,
                        1,
                        "consecutive passes below adapt_rel_tol required to stop",
                    ),
                    ParamDesc::number(
                        "adapt_growth",
                        "Adaptive cell growth factor",
                        "",
                        1.35,
                        "target mesh complexity / cell growth factor per adaptive pass (> 1)",
                    )
                    .range(Some(1.0 + 1e-9), None),
                    ParamDesc::choice(
                        "adapt_mode",
                        "Adaptive meshing mode",
                        &["auto", "sheet_2d_z", "full_3d"],
                        "auto",
                        "auto: sheet_2d_z on 3D sheet stacks, full_3d on general 3D, 2D metric adaptation in 2D",
                    ),
                    ParamDesc::choice(
                        "adapt_estimator",
                        "Adaptive error estimator",
                        &["flux_jump_goal", "prager_synge", "hessian"],
                        "flux_jump_goal",
                        "a posteriori cell error indicator driving h-adaptation",
                    ),
                    ParamDesc::choice(
                        "flux_bounds",
                        "Complementary flux bounds",
                        &["none", "report", "midpoint"],
                        "none",
                        "Prager-Synge H(div) equilibrated-flux lower/upper capacitance bounds; midpoint sets C = 0.5 * (C^up + C^low)",
                    ),
                    freq_param(),
                ],
            },
            StudyDesc {
                kind: "axisymmetric_electrostatic".into(),
                name: "Electrostatics, axisymmetric".into(),
                doc: "Axisymmetric electrostatics in (r, z) cylindrical meridian coordinates (x = r >= 0, 2*pi*r measure): 1/r d/dr(r eps dV/dr) + d/dz(eps dV/dz) = -rho_v.".into(),
                dims: Dims::Two,
                params: vec![singular_edges_param(), freq_param()],
            },
            StudyDesc {
                kind: "conduction".into(),
                name: "Steady electrical conduction".into(),
                doc: "Steady Ohmic current flow and Joule heating: -div(sigma(T) grad V) = 0.".into(),
                dims: Dims::Both,
                params: vec![],
            },
            StudyDesc {
                kind: "axisymmetric_conduction".into(),
                name: "Steady electrical conduction, axisymmetric".into(),
                doc: "Axisymmetric steady Ohmic current flow and Joule heating in (r, z) cylindrical meridian coordinates (x = r >= 0, 2*pi*r measure).".into(),
                dims: Dims::Two,
                params: vec![],
            },
            StudyDesc {
                kind: "heat_stationary".into(),
                name: "Heat transfer, stationary".into(),
                doc: "Temperature for fixed temperatures, fluxes, convection, Pennes perfusion and sources: -div(k grad T) + w_b (T - T_blood) = Q."
                    .into(),
                dims: Dims::Both,
                params: bioheat_params(),
            },
            StudyDesc {
                kind: "axisymmetric_heat_stationary".into(),
                name: "Heat transfer, stationary axisymmetric".into(),
                doc: "Axisymmetric stationary heat transfer in (r, z) cylindrical meridian coordinates (x = r >= 0, 2*pi*r measure) with optional Pennes bioheat perfusion.".into(),
                dims: Dims::Two,
                params: bioheat_params(),
            },
            StudyDesc {
                kind: "heat_transient".into(),
                name: "Heat transfer, transient".into(),
                doc: "Temperature in time from an initial field: rho Cp dT/dt = div(k grad T) + Q + w_b (T_blood - T).".into(),
                dims: Dims::Both,
                params: {
                    let mut p = vec![
                        ParamDesc::number("t_end", "End time", "s", 1.0, "")
                            .required()
                            .range(Some(f64::MIN_POSITIVE), None),
                        ParamDesc::integer("n_out", "Output times", 10, 1, "number of stored time steps"),
                        ParamDesc::text(
                            "t0",
                            "Initial temperature",
                            "293.15",
                            "an expression in x, y, z (m), giving kelvin",
                        ),
                        ParamDesc::choice(
                            "time_stepper",
                            "Time stepper",
                            &["fixed", "adaptive"],
                            "fixed",
                            "transient integrator: fixed BDF2 (default) or adaptive variable-order BDF(1-2)",
                        ),
                    ];
                    p.extend(bioheat_params());
                    p
                },
            },
            StudyDesc {
                kind: "heat_harmonic".into(),
                name: "Heat transfer, frequency-domain harmonic".into(),
                doc: "Complex temperature phasor under time-harmonic heating e^{+j omega t}: -div(k grad T) + (w_b + j omega rho Cp) T = Q_re + j Q_im.".into(),
                dims: Dims::Both,
                params: {
                    let mut p = vec![
                        ParamDesc::number("freq", "Frequency", "Hz", 1.0e6, "modulation / excitation frequency f >= 0 Hz (omega = 2*pi*f)")
                            .required()
                            .range(Some(0.0), None),
                    ];
                    p.extend(bioheat_params());
                    p
                },
            },
            StudyDesc {
                kind: "axisymmetric_heat_harmonic".into(),
                name: "Heat transfer, harmonic axisymmetric".into(),
                doc: "Axisymmetric frequency-domain harmonic heat transfer in (r, z) cylindrical meridian coordinates (x = r >= 0, 2*pi*r measure).".into(),
                dims: Dims::Two,
                params: {
                    let mut p = vec![
                        ParamDesc::number("freq", "Frequency", "Hz", 1.0e6, "modulation / excitation frequency f >= 0 Hz (omega = 2*pi*f)")
                            .required()
                            .range(Some(0.0), None),
                    ];
                    p.extend(bioheat_params());
                    p
                },
            },
            StudyDesc {
                kind: "magnetostatic".into(),
                name: "Magnetostatics (London / inductance)".into(),
                doc: "Magnetic vector potential, London supercurrent sheets and multi-terminal inductance matrix."
                    .into(),
                dims: Dims::Both,
                params: vec![ParamDesc::choice(
                    "formulation",
                    "Formulation",
                    &["auto", "cross_section", "planar_stream", "mixed_3d"],
                    "auto",
                    "auto: cross_section in 2D, mixed_3d in 3D",
                )],
            },
            StudyDesc {
                kind: "magnetodynamic".into(),
                name: "Magnetodynamics (eddy currents / skin effect)".into(),
                doc: "Time-harmonic eddy-current and skin/proximity-effect A-V solver at frequency f >= 0 Hz, computing complex impedance Z(f), R_ac/R_dc, B, J, and Joule heating Q_joule.".into(),
                dims: Dims::Both,
                params: vec![
                    ParamDesc::number("freq", "Frequency", "Hz", 1.0e3, "excitation frequency f >= 0 Hz")
                        .required()
                        .range(Some(0.0), None),
                    ParamDesc::choice(
                        "formulation",
                        "Formulation",
                        &["auto", "cross_section", "av_3d"],
                        "auto",
                        "auto: cross_section in 2D, av_3d in 3D",
                    ),
                ],
            },
            StudyDesc {
                kind: "axisymmetric_magnetodynamic".into(),
                name: "Magnetodynamics, axisymmetric".into(),
                doc: "Axisymmetric time-harmonic eddy-current and skin-effect solver in (r, z) cylindrical meridian coordinates (A_phi, B, J_phi, Q_joule, complex Z(f)).".into(),
                dims: Dims::Two,
                params: vec![
                    ParamDesc::number("freq", "Frequency", "Hz", 1.0e3, "excitation frequency f >= 0 Hz")
                        .required()
                        .range(Some(0.0), None),
                ],
            },
        ]
    }

    fn bc_kinds(&self) -> Vec<BcDesc> {
        let b = |kind: &str, name: &str, doc: &str, params: Vec<ParamDesc>| BcDesc {
            kind: kind.into(),
            name: name.into(),
            doc: doc.into(),
            applies: Applies::Boundary,
            params,
        };
        vec![
            b(
                "potential",
                "Electric potential",
                "Fixed potential (electrostatics, steady conduction).",
                vec![ParamDesc::number("value", "Potential", "V", 1.0, "")],
            ),
            b(
                "voltage",
                "Voltage",
                "Fixed electric potential (steady conduction).",
                vec![ParamDesc::number("value", "Voltage", "V", 1.0, "")],
            ),
            b("ground", "Ground", "Zero potential (electrostatics, steady conduction, magnetostatics).", vec![]),
            b(
                "surface_charge",
                "Surface charge",
                "Surface charge density (electrostatics).",
                vec![ParamDesc::number("density", "Surface charge density", "C/m^2", 0.0, "")],
            ),
            b(
                "current_density",
                "Current density",
                "Inward normal current density -n . J (steady conduction).",
                vec![ParamDesc::number("value", "Current density", "A/m^2", 0.0, "positive into the body")],
            ),
            b(
                "terminal",
                "Terminal",
                "Named conductor terminal for capacitance matrix extraction (electrostatics).",
                vec![ParamDesc::text("name", "Terminal name", "", "unique terminal identifier").required()],
            ),
            b(
                "open",
                "Open boundary",
                "Asymptotic open-boundary Robin condition (3D spherical 1/r or 2D / axisymmetric cylindrical decay in electrostatics).",
                vec![ParamDesc::vector(
                    "origin",
                    "Far-field origin",
                    "m",
                    3,
                    "Origin r0 for spherical / cylindrical open-boundary Robin condition; defaults to mesh bounding-box centroid",
                )],
            ),
            b(
                "far_field",
                "Far-field open boundary",
                "Asymptotic open/infinite Robin and 2nd-order Bayliss-Turkel boundary condition (electrostatics, stationary heat, magnetostatics).",
                vec![
                    ParamDesc::integer(
                        "order",
                        "Asymptotic order",
                        1,
                        1,
                        "1: first-order multipole Robin condition; 2: 3D second-order symmetric Laplace-Beltrami correction",
                    )
                    .range(Some(1.0), Some(2.0)),
                    ParamDesc::number(
                        "decay_power",
                        "Decay power",
                        "",
                        1.0,
                        "asymptotic potential decay power gamma > 0 (V ~ r^-gamma; 1.0 for monopole, 2.0 for dipole)",
                    )
                    .range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::vector(
                        "center",
                        "Multipole center",
                        "m",
                        3,
                        "optional multipole expansion center [cx, cy, cz]; omit to use conductor area-weighted centroid",
                    ),
                    ParamDesc::number(
                        "t_inf",
                        "Ambient far-field temperature",
                        "K",
                        293.15,
                        "far-field ambient temperature T_inf for stationary heat transfer",
                    ),
                ],
            ),
            BcDesc {
                kind: "infinite_element".into(),
                name: "Infinite element".into(),
                doc: "Real coordinate-stretched infinite-element domain mapping [R_in, R_out) -> [R_in, inf) (rational, locking-free on Quad/Prism/Hex) or bounded exponential stretching with outer far-field Robin (electrostatics, stationary heat, magnetostatics).".into(),
                applies: Applies::Domain,
                params: vec![
                    ParamDesc::choice(
                        "coord",
                        "Coordinate system",
                        &["auto", "cartesian", "cylindrical", "spherical"],
                        "auto",
                        "coordinate topology of the infinite-element domain",
                    ),
                    ParamDesc::choice(
                        "profile",
                        "Stretching profile",
                        &["rational", "exponential"],
                        "rational",
                        "rational: maps [R_in, R_out) -> [R_in, inf); exponential: bounded real stretching chi = exp(beta) paired with outer Order-1 far_field Robin",
                    ),
                    ParamDesc::choice(
                        "x",
                        "Stretch along x",
                        &["off", "plus", "minus"],
                        "off",
                        "Cartesian stretching direction along x",
                    ),
                    ParamDesc::choice(
                        "y",
                        "Stretch along y (3D only)",
                        &["off", "plus", "minus"],
                        "off",
                        "Cartesian stretching direction along y",
                    ),
                    ParamDesc::choice(
                        "z",
                        "Stretch along z",
                        &["off", "plus", "minus"],
                        "off",
                        "Cartesian stretching direction along z",
                    ),
                    ParamDesc::vector(
                        "center",
                        "Reference center",
                        "m",
                        3,
                        "center [x0, y0, z0] for cylindrical or spherical infinite elements",
                    ),
                    ParamDesc::vector(
                        "axis",
                        "Cylinder axis",
                        "",
                        3,
                        "unit axis vector [ax, ay, az] for cylindrical infinite elements",
                    )
                    .default_vector(vec![0.0, 0.0, 1.0]),
                    ParamDesc::number(
                        "r_in",
                        "Inner radius",
                        "m",
                        0.0,
                        "inner interface radius R_in (0 auto-detects from domain vertices)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::number(
                        "thickness",
                        "Physical layer thickness",
                        "m",
                        0.0,
                        "physical thickness d of the infinite-element shell (0 auto-detects from domain extent)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::number(
                        "pole_dist",
                        "Rational pole distance",
                        "m",
                        0.0,
                        "pole distance d_pole for rational stretching (0 or null uses R_in or 0.5 * L_char)",
                    )
                    .range(Some(0.0), None),
                    ParamDesc::number(
                        "decay",
                        "Exponential stretch ratio",
                        "",
                        30.0,
                        "bounded exponential stretch ratio chi = exp(beta) >= 1 (typically 20..50)",
                    )
                    .range(Some(1.0), None),
                    ParamDesc::vector(
                        "bounds_lo",
                        "Cartesian lower bounds",
                        "m",
                        3,
                        "optional explicit lower corner [x_min, y_min, z_min] of a Cartesian IE domain",
                    ),
                    ParamDesc::vector(
                        "bounds_hi",
                        "Cartesian upper bounds",
                        "m",
                        3,
                        "optional explicit upper corner [x_max, y_max, z_max] of a Cartesian IE domain",
                    ),
                ],
            },
            b(
                "temperature",
                "Temperature",
                "Fixed temperature (heat transfer).",
                vec![ParamDesc::number("value", "Temperature", "K", 293.15, "")],
            ),
            b(
                "flux",
                "Heat flux",
                "Inward heat flux (heat transfer).",
                vec![ParamDesc::number("value", "Heat flux", "W/m^2", 0.0, "positive into the body")],
            ),
            b(
                "convection",
                "Convective cooling",
                "Newton cooling to an outside temperature (heat transfer).",
                vec![
                    ParamDesc::number("h", "Heat transfer coefficient", "W/(m^2 K)", 10.0, ""),
                    ParamDesc::number("t_ext", "Outside temperature", "K", 293.15, "ambient temperature (alias: t_ambient)"),
                    ParamDesc::number("t_ambient", "Ambient temperature", "K", 293.15, "optional alias for t_ext"),
                ],
            ),
            b(
                "radiation",
                "Thermal radiation",
                "Stefan-Boltzmann grey-body radiative heat transfer to an ambient sink: -n . q = emissivity * view_factor * sigma_SB * (T^4 - t_ambient^4) (heat transfer).",
                vec![
                    ParamDesc::number("emissivity", "Surface emissivity", "", 1.0, "grey-body emissivity in [0, 1]")
                        .range(Some(0.0), Some(1.0)),
                    ParamDesc::number("t_ambient", "Ambient temperature", "K", 293.15, "ambient radiation sink temperature (>= 0 K)")
                        .range(Some(0.0), None),
                    ParamDesc::number("view_factor", "View factor", "", 1.0, "geometric radiation view factor in [0, 1]")
                        .range(Some(0.0), Some(1.0)),
                ],
            ),
            b(
                "london_sheet",
                "London superconducting sheet",
                "Thin superconducting film with sheet kinetic inductance L_k,sq (magnetostatics).",
                vec![
                    ParamDesc::number("L_k_sq", "Sheet kinetic inductance", "H", 0.0, "direct L_k,sq in H/sq when > 0")
                        .range(Some(0.0), None),
                    ParamDesc::text(
                        "material",
                        "Superconducting material",
                        "",
                        "material name from library when L_k_sq is 0",
                    ),
                    ParamDesc::number("thickness", "Film thickness", "m", 0.0, "film thickness for BCS evaluation")
                        .range(Some(0.0), None),
                    ParamDesc::number("temperature", "Temperature", "K", 0.01, "temperature for BCS evaluation")
                        .range(Some(0.0), None),
                    ParamDesc::choice(
                        "film_model",
                        "Thin-film model",
                        &["two_sided", "kerr", "thin_limit"],
                        "two_sided",
                        "thin-film kinetic inductance formula",
                    ),
                ],
            ),
            b(
                "current_terminal",
                "Current terminal",
                "Current excitation port on a conductor or sheet (magnetostatics).",
                vec![
                    ParamDesc::text("name", "Terminal name", "", "unique terminal identifier").required(),
                    ParamDesc::number("current", "Terminal current", "A", 1.0, "excitation current"),
                    ParamDesc::vector("direction", "Current direction", "", 3, "unit direction vector of current flow")
                        .default_vector(vec![1.0, 0.0, 0.0]),
                ],
            ),
            b(
                "flux_loop",
                "Fluxoid / hole loop",
                "Superconducting loop or hole carrying trapped flux or circulatory stream excitation (magnetostatics, magnetodynamics).",
                vec![
                    ParamDesc::text("name", "Loop name", "", "unique loop identifier").required(),
                    ParamDesc::number("flux_wb", "Trapped flux", "Wb", 0.0, "fluxoid value in Webers"),
                ],
            ),
            BcDesc {
                kind: "coil".into(),
                name: "Coil excitation".into(),
                doc: "Domain-applied winding/conductor coil with net imposed current (massive skin/proximity or stranded uniform current, magnetodynamics).".into(),
                applies: Applies::Domain,
                params: vec![
                    ParamDesc::text("name", "Coil name", "", "unique coil identifier").required(),
                    ParamDesc::number("current", "Coil current", "A", 1.0, "peak current per turn in Amperes"),
                    ParamDesc::integer("turns", "Number of turns", 1, 1, "turn count N >= 1").range(Some(1.0), None),
                    ParamDesc::boolean("stranded", "Stranded uniform winding", false, "if true, imposes uniform current density J = N*I/Area; if false, solves self-consistent voltage/current with eddy currents"),
                ],
            },
            b(
                "magnetic_field",
                "Applied magnetic field",
                "Uniform tangential external magnetic field H_0 applied on outer boundaries (magnetodynamics).",
                vec![
                    ParamDesc::vector("h", "Magnetic field H_0", "A/m", 3, "applied external field vector [Hx, Hy, Hz] in A/m")
                        .default_vector(vec![0.0, 0.0, 0.0]),
                ],
            ),
        ]
    }

    fn properties(&self) -> Vec<PropDesc> {
        use PropKind::*;
        vec![
            PropDesc::new(
                "eps_r",
                "Relative permittivity",
                "",
                Tensor,
                &["electrostatic", "axisymmetric_electrostatic"],
                None,
            ),
            PropDesc::new(
                "tan_delta",
                "Dielectric loss tangent",
                "",
                Tensor,
                &["electrostatic", "axisymmetric_electrostatic"],
                Some(0.0),
            ),
            PropDesc::new(
                "sigma",
                "Electrical conductivity",
                "S/m",
                Tensor,
                &[
                    "electrostatic",
                    "axisymmetric_electrostatic",
                    "conduction",
                    "axisymmetric_conduction",
                    "magnetodynamic",
                    "axisymmetric_magnetodynamic",
                ],
                Some(0.0),
            ),
            PropDesc::new(
                "rho_v",
                "Charge density",
                "C/m^3",
                Scalar,
                &["electrostatic", "axisymmetric_electrostatic"],
                Some(0.0),
            ),
            PropDesc::new(
                "k",
                "Thermal conductivity",
                "W/(m K)",
                Tensor,
                &[
                    "heat_stationary",
                    "axisymmetric_heat_stationary",
                    "heat_transient",
                    "heat_harmonic",
                    "axisymmetric_heat_harmonic",
                ],
                None,
            ),
            PropDesc::new(
                "rho",
                "Density",
                "kg/m^3",
                Scalar,
                &["heat_transient", "heat_harmonic", "axisymmetric_heat_harmonic"],
                None,
            ),
            PropDesc::new(
                "Cp",
                "Specific heat",
                "J/(kg K)",
                Scalar,
                &["heat_transient", "heat_harmonic", "axisymmetric_heat_harmonic"],
                None,
            ),
            PropDesc::new(
                "Q",
                "Heat source",
                "W/m^3",
                Scalar,
                &[
                    "heat_stationary",
                    "axisymmetric_heat_stationary",
                    "heat_transient",
                    "heat_harmonic",
                    "axisymmetric_heat_harmonic",
                ],
                Some(0.0),
            ),
            PropDesc::new(
                "Q_im",
                "Harmonic heat source (imaginary part)",
                "W/m^3",
                Scalar,
                &["heat_harmonic", "axisymmetric_heat_harmonic"],
                Some(0.0),
            ),
            PropDesc::new(
                "w_b",
                "Blood perfusion coefficient",
                "W/(m^3 K)",
                Scalar,
                &[
                    "heat_stationary",
                    "axisymmetric_heat_stationary",
                    "heat_transient",
                    "heat_harmonic",
                    "axisymmetric_heat_harmonic",
                ],
                Some(0.0),
            ),
            PropDesc::new(
                "perfusion",
                "Blood perfusion coefficient (alias for w_b)",
                "W/(m^3 K)",
                Scalar,
                &[
                    "heat_stationary",
                    "axisymmetric_heat_stationary",
                    "heat_transient",
                    "heat_harmonic",
                    "axisymmetric_heat_harmonic",
                ],
                Some(0.0),
            ),
            PropDesc::new(
                "t_blood",
                "Blood reference temperature",
                "K",
                Scalar,
                &[
                    "heat_stationary",
                    "axisymmetric_heat_stationary",
                    "heat_transient",
                    "heat_harmonic",
                    "axisymmetric_heat_harmonic",
                ],
                Some(310.15),
            ),
            PropDesc::new(
                "mu_r",
                "Relative permeability",
                "",
                Scalar,
                &["magnetostatic", "magnetodynamic", "axisymmetric_magnetodynamic"],
                Some(1.0),
            ),
        ]
    }

    fn params(&self) -> Vec<ParamDesc> {
        vec![
            ParamDesc::choice(
                "solver",
                "Linear solver",
                &["auto", "direct", "iterative"],
                "auto",
                "auto: sparse direct for small systems, multigrid-preconditioned CG for large 3D ones; direct: Cholesky; iterative: AMG-CG",
            ),
            ParamDesc::number(
                "tol",
                "Iterative solver tolerance",
                "",
                1e-10,
                "relative residual tolerance for AMG-preconditioned conjugate gradients",
            )
            .range(Some(1e-15), Some(1e-2)),
            ParamDesc::boolean(
                "amg_line_smooth",
                "Vertical-line AMG smoother",
                true,
                "auto-detect vertical prismatic columns in 3D meshes and apply tridiagonal Thomas line smoothing",
            ),
        ]
    }

    fn fields(&self, study: &str) -> Vec<FieldDesc> {
        match study {
            "electrostatic" | "axisymmetric_electrostatic" => vec![
                FieldDesc::new("V", "V", &[], "electric potential"),
                FieldDesc::new("E", "V/m", &WAFER, "electric field (2D: x and z; axisymmetric: r and z)"),
            ],
            "conduction" | "axisymmetric_conduction" => vec![
                FieldDesc::new("V", "V", &[], "electric potential"),
                FieldDesc::new("E", "V/m", &WAFER, "electric field (2D: x and z; axisymmetric: r and z)"),
                FieldDesc::new("J", "A/m^2", &WAFER, "current density (2D: x and z; axisymmetric: r and z)"),
                FieldDesc::new("Q_joule", "W/m^3", &[], "volumetric Joule heating power density"),
            ],
            "heat_stationary" | "axisymmetric_heat_stationary" | "heat_transient" => vec![
                FieldDesc::new("T", "K", &[], "temperature"),
                FieldDesc::new("q", "W/m^2", &WAFER, "heat flux (2D: x and z; axisymmetric: r and z)"),
            ],
            "heat_harmonic" | "axisymmetric_heat_harmonic" => vec![
                FieldDesc::new("Re T", "K", &[], "real part of complex temperature phasor"),
                FieldDesc::new("Im T", "K", &[], "imaginary part of complex temperature phasor"),
                FieldDesc::new("|T|", "K", &[], "magnitude of complex temperature phasor"),
                FieldDesc::new("Re q", "W/m^2", &WAFER, "real part of complex heat flux"),
                FieldDesc::new("Im q", "W/m^2", &WAFER, "imaginary part of complex heat flux"),
            ],
            "magnetostatic" => vec![
                FieldDesc::new("A", "T m", &[], "magnetic vector potential / stream magnitude"),
                FieldDesc::new("B", "T", &WAFER, "magnetic flux density (2D: x and z)"),
            ],
            "magnetodynamic" | "axisymmetric_magnetodynamic" => vec![
                FieldDesc::new("Re A", "T m", &[], "real part of magnetic vector potential"),
                FieldDesc::new("Im A", "T m", &[], "imaginary part of magnetic vector potential"),
                FieldDesc::new("|A|", "T m", &[], "magnitude of magnetic vector potential"),
                FieldDesc::new("Re B", "T", &WAFER, "real part of magnetic flux density"),
                FieldDesc::new("Im B", "T", &WAFER, "imaginary part of magnetic flux density"),
                FieldDesc::new("|B|", "T", &[], "magnitude of magnetic flux density"),
                FieldDesc::new("Re J", "A/m^2", &WAFER, "real part of total current density"),
                FieldDesc::new("Im J", "A/m^2", &WAFER, "imaginary part of total current density"),
                FieldDesc::new("|J|", "A/m^2", &[], "magnitude of total current density"),
                FieldDesc::new("Q_joule", "W/m^3", &[], "time-averaged volumetric Joule heating power density"),
            ],
            _ => vec![],
        }
    }

    fn exports(&self) -> Vec<FieldLink> {
        vec![
            FieldLink::new("dfs.T", "temperature"),
            FieldLink::new("dfs.V", "potential"),
            FieldLink::new("dfs.E", "electric_field"),
            FieldLink::new("dfs.B", "magnetic_field"),
            FieldLink::new("dfs.Q_joule", "heat_source").with_combine(nyx_physics::CombineOp::Sum),
        ]
    }

    fn imports(&self) -> Vec<FieldLink> {
        vec![FieldLink::new("dfs.heat_source", "heat_source"), FieldLink::new("dfs.temperature", "temperature")]
    }

    fn study_exports(&self, study: &str) -> Vec<FieldLink> {
        match study {
            "electrostatic" | "axisymmetric_electrostatic" => {
                vec![FieldLink::new("dfs.V", "potential"), FieldLink::new("dfs.E", "electric_field")]
            }
            "conduction" | "axisymmetric_conduction" => vec![
                FieldLink::new("dfs.V", "potential"),
                FieldLink::new("dfs.E", "electric_field"),
                FieldLink::new("dfs.Q_joule", "heat_source").with_combine(nyx_physics::CombineOp::Sum),
            ],
            "heat_stationary" | "axisymmetric_heat_stationary" | "heat_transient" => {
                vec![FieldLink::new("dfs.T", "temperature")]
            }
            "heat_harmonic" | "axisymmetric_heat_harmonic" => vec![],
            "magnetostatic" => vec![FieldLink::new("dfs.B", "magnetic_field")],
            "magnetodynamic" | "axisymmetric_magnetodynamic" => vec![
                FieldLink::new("dfs.Q_joule", "heat_source").with_combine(nyx_physics::CombineOp::Sum),
                FieldLink::new("dfs.|B|", "magnetic_field"),
            ],
            _ => self.exports(),
        }
    }

    fn study_imports(&self, study: &str) -> Vec<FieldLink> {
        match study {
            "heat_stationary"
            | "axisymmetric_heat_stationary"
            | "heat_transient"
            | "heat_harmonic"
            | "axisymmetric_heat_harmonic" => {
                vec![FieldLink::new("dfs.heat_source", "heat_source")]
            }
            "conduction" | "axisymmetric_conduction" | "magnetodynamic" | "axisymmetric_magnetodynamic" => {
                vec![FieldLink::new("dfs.temperature", "temperature")]
            }
            _ => vec![],
        }
    }

    fn validate(&self, spec: &ProblemSpec, mesh: &Mesh) -> Result<(), Error> {
        if spec.order > 2 {
            hp_scalar::check_dfs_hp_spec(mesh.dim(), spec)?;
        } else if spec.order < 1 {
            return Err(Error::Unsupported(format!(
                "dfs supports element orders 1..={MAX_DFS_HP_ORDER}, not {}",
                spec.order
            )));
        }
        if mesh.n_cells() == 0 && spec_is_mesh_free_planar(spec) {
            validate_mesh_free_planar_spec(spec, mesh)?;
            return Ok(());
        }
        check_mesh(mesh)?;
        Ok(())
    }

    fn validate_prepared(&self, spec: &ProblemSpec, mesh: &PreparedMesh) -> Result<(), Error> {
        if spec.order > 2 {
            hp_scalar::check_dfs_hp_spec(mesh.mesh().dim(), spec)?;
        } else if spec.order < 1 {
            return Err(Error::Unsupported(format!(
                "dfs supports element orders 1..={MAX_DFS_HP_ORDER}, not {}",
                spec.order
            )));
        }
        if mesh.mesh().n_cells() == 0 && spec_is_mesh_free_planar(spec) {
            validate_mesh_free_planar_spec(spec, mesh.mesh())?;
            return Ok(());
        }
        mesh.check()?;
        Ok(())
    }

    fn sizing(&self, spec: &ProblemSpec, _library: Option<&std::sync::Arc<femcore::material::Library>>) -> Sizing {
        // diffusion has no wavelength to resolve; geometry rules size the mesh
        Sizing { order: spec.order, headroom: 1.0, wavelengths: Default::default() }
    }

    fn solve(&self, mesh: &Mesh, spec: &ProblemSpec, ctx: &mut Ctx) -> Result<SolveResult, Error> {
        self.solve_inner(mesh, None, spec, ctx)
    }

    fn solve_prepared(
        &self,
        mesh: &Arc<PreparedMesh>,
        spec: &ProblemSpec,
        ctx: &mut Ctx,
    ) -> Result<SolveResult, Error> {
        ctx.prepared_mesh = Some(Arc::clone(mesh));
        self.solve_inner(mesh.mesh(), Some(mesh), spec, ctx)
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

fn spec_formulation(spec: &ProblemSpec) -> String {
    spec.study
        .params
        .get("formulation")
        .and_then(|v| v.as_str())
        .map(|s| s.trim().to_ascii_lowercase())
        .unwrap_or_default()
}

fn spec_has_volumetric_only_flags(spec: &ProblemSpec) -> bool {
    let adapt_passes = spec.study.params.get("adapt_passes").and_then(|v| v.as_i64()).unwrap_or(1);
    let flux_bounds = spec.study.params.get("flux_bounds").and_then(|v| v.as_str()).unwrap_or("none");
    let has_vol_bc = spec.bcs.iter().any(|bc| matches!(bc.kind.as_str(), "open" | "far_field" | "infinite_element"));
    adapt_passes > 1 || flux_bounds != "none" || has_vol_bc
}

fn spec_is_mesh_free_planar(spec: &ProblemSpec) -> bool {
    let form = spec_formulation(spec);
    (spec.study.kind == "electrostatic" && form == "planar_bem")
        || (spec.study.kind == "magnetostatic" && form == "planar_stream")
}

fn validate_mesh_free_planar_spec(spec: &ProblemSpec, mesh: &Mesh) -> Result<(), Error> {
    if let Some((i, k)) = mesh.first_non_finite() {
        return Err(Error::NonFinite(format!(
            "the mesh has a non-finite coordinate (point {i}, axis {k}): NaN or infinity in the geometry"
        )));
    }
    let form_name = if spec.study.kind == "magnetostatic" { "planar_stream" } else { "planar_bem" };
    if spec.study.params.get("adapt_passes").and_then(|v| v.as_i64()).unwrap_or(1) > 1 {
        return Err(Error::Unsupported(format!(
            "{form_name} does not support volumetric multi-pass AMR ('adapt_passes > 1')"
        )));
    }
    if let Some(fb) = spec.study.params.get("flux_bounds").and_then(|v| v.as_str()) {
        if fb != "none" {
            return Err(Error::Unsupported(format!(
                "{form_name} is a 2D boundary/stream formulation and does not support 3D volumetric 'flux_bounds'"
            )));
        }
    }
    if spec.bcs.iter().any(|bc| matches!(bc.kind.as_str(), "open" | "far_field" | "infinite_element")) {
        return Err(Error::Unsupported(format!(
            "{form_name} uses a 2D planar kernel and does not support volumetric 'open', 'far_field', or 'infinite_element' conditions"
        )));
    }
    Ok(())
}

impl Dfs {
    fn solve_inner(
        &self,
        mesh: &Mesh,
        prepared_opt: Option<&PreparedMesh>,
        spec: &ProblemSpec,
        ctx: &mut Ctx,
    ) -> Result<SolveResult, Error> {
        validate_spec(self, spec)?;
        if ctx.frequency.is_none() && matches!(spec.study.kind.as_str(), "electrostatic" | "axisymmetric_electrostatic")
        {
            ctx.frequency =
                spec.study.params.get("freq").and_then(|v| v.as_f64()).filter(|&f| f > 0.0 && f.is_finite());
        }

        if let Some(pm_arc) = ctx.planar_model.as_ref().map(Arc::clone) {
            let form = spec_formulation(spec);
            let use_planar_bem = spec.study.kind == "electrostatic"
                && (form == "planar_bem"
                    || (form == "auto" && (mesh.n_cells() == 0 || !spec_has_volumetric_only_flags(spec))));
            let use_planar_stream = spec.study.kind == "magnetostatic"
                && (form == "planar_stream" || ((form == "auto" || form.is_empty()) && mesh.n_cells() == 0));

            if use_planar_bem || use_planar_stream {
                if !(1..=2).contains(&spec.order) {
                    return Err(Error::Unsupported(format!("dfs supports element order 1 and 2, not {}", spec.order)));
                }
                validate_mesh_free_planar_spec(spec, mesh)?;
                let problem = decode(spec, ctx)?;
                problem.check_finite().map_err(Error::NonFinite)?;
                if ctx.progress.is_cancelled() {
                    return Err(Error::Cancelled);
                }
                let _installed = progress::install(&ctx.progress);
                let first_line = ctx.progress.log().len();
                let mut result = {
                    let _s = progress::stage(format!(
                        "solving mesh-free {} via PlanarModel ({} sheet panels, {} wall panels)",
                        if use_planar_bem { "planar_bem" } else { "planar_stream" },
                        pm_arc.panels.len(),
                        pm_arc.wall_panels.len(),
                    ));
                    if use_planar_bem {
                        planar_bem::solve_planar_bem_with_planar_model(&pm_arc, &problem)
                    } else {
                        magneto::solve_planar_stream_from_model(&pm_arc, &problem)
                    }
                    .map_err(Error::from_kernel)?
                };
                check_result_finite(&result)?;
                if !problem.compute_cell_fields {
                    for sol in &mut result.solutions {
                        sol.cell_fields.clear();
                        sol.cell_fields.shrink_to_fit();
                    }
                }
                result.log.extend(ctx.progress.log().into_iter().skip(first_line));
                return Ok(result);
            }
        }

        let owned_prepared;
        let prepared = match prepared_opt {
            Some(p) => p,
            None => {
                owned_prepared = ctx.ensure_prepared(mesh);
                &owned_prepared
            }
        };
        self.validate_prepared(spec, prepared)?;
        let mut problem = decode(spec, ctx)?;
        apply_transferred_inputs_dfs(mesh, &mut problem, ctx)?;
        run_prepared(prepared, &problem, &ctx.progress)
    }
}

fn apply_transferred_inputs_dfs(mesh: &Mesh, problem: &mut Problem, ctx: &Ctx) -> Result<(), Error> {
    use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
    use femcore::transfer::{
        project_scalar_conservative, MassKind, SourceField, SourceMesh, TransferIndex, TransferOptions,
    };

    if ctx.transferred_inputs.is_empty() && ctx.transferred_input_lists.is_empty() {
        return Ok(());
    }
    let use_simplex_tgt = problem.order <= 2
        && mesh.is_pure_simplex()
        && !problem.has_infinite_element()
        && !problem.study.is_axisymmetric()
        && !(mesh.dim() == 2 && mesh_has_curved(mesh));
    enum HeatTarget {
        Simplex(Box<Discretisation>),
        Mixed(Box<femcore::mesh::MixedDiscretisation>),
    }
    let mut cached_tgt: Option<HeatTarget> = None;
    let project_one = |tf: &nyx_physics::TransferredField, tgt_idx: &TransferIndex| -> Result<Vec<f64>, Error> {
        let src_mixed = tf.source_mixed()?;
        let ncomp = tf.components.max(1);
        let (src_space, src_dm) = tf.infer_mixed_source_space(&src_mixed);
        let src_idx = TransferIndex::new(SourceMesh::Mixed(&src_mixed), &tf.domain_names, TransferOptions::default())
            .map_err(|e| Error::from_kernel(e.to_string()))?;
        let src_field = SourceField::MixedNodal { dofs: &src_dm, space: src_space, values: &tf.values, ncomp };
        let proj =
            project_scalar_conservative(&src_idx, &src_field, tgt_idx, problem.order.min(2), MassKind::Consistent)
                .map_err(|e| Error::from_kernel(e.to_string()))?;
        if proj.cell_values.iter().any(|v| !v.is_finite()) {
            return Err(Error::NonFinite(
                "conservatively projected 'heat_source' field contains NaN or infinity".into(),
            ));
        }
        Ok(proj.cell_values)
    };
    fn get_tgt<'c>(
        cache: &'c mut Option<HeatTarget>,
        mesh: &Mesh,
        use_simplex_tgt: bool,
    ) -> Result<&'c HeatTarget, Error> {
        if cache.is_none() {
            *cache = Some(if use_simplex_tgt {
                HeatTarget::Simplex(Box::new(discretise(mesh)?))
            } else {
                HeatTarget::Mixed(Box::new(discretise_mixed(mesh)?))
            });
        }
        Ok(cache.as_ref().unwrap())
    }
    fn build_tgt_idx<'t>(
        tgt: &'t HeatTarget,
        domain_names: &std::collections::BTreeMap<i32, String>,
    ) -> Result<TransferIndex<'t>, Error> {
        let src = match tgt {
            HeatTarget::Simplex(d) => SourceMesh::Simplex(d.as_ref()),
            HeatTarget::Mixed(m) => SourceMesh::Mixed(m.as_ref()),
        };
        TransferIndex::new(src, domain_names, TransferOptions::default()).map_err(|e| Error::from_kernel(e.to_string()))
    }

    if problem.study.is_heat() {
        if let Some(tlist) = ctx.transferred_input_lists.get("heat_source").filter(|v| !v.is_empty()) {
            let mut cross: Vec<(&nyx_physics::TransferredField, f64)> = Vec::new();
            let mut same_cell_acc: Option<Vec<f64>> = None;
            for (tf, scale) in tlist {
                if !scale.is_finite() {
                    return Err(Error::NonFinite("imported 'heat_source' scale is non-finite".into()));
                }
                if tf.is_same_mesh(mesh) {
                    if let Some(cf) =
                        tf.cell_fields.iter().find(|c| c.name == tf.field && c.name == "Q_sbs" && !c.re.is_empty())
                    {
                        match get_tgt(&mut cached_tgt, mesh, use_simplex_tgt)? {
                            HeatTarget::Simplex(tgt_disc) => {
                                let nc = tgt_disc.n_cells();
                                let nloc_p1 = tgt_disc.dim + 1;
                                let nloc_tgt = tgt_disc.nloc(problem.order);
                                let nv = tgt_disc.n_points();
                                let edges = tgt_disc.edges();
                                let slot = same_cell_acc.get_or_insert_with(|| vec![0.0_f64; nc * nloc_tgt]);
                                if cf.re.len() == nc * nloc_tgt && cf.nloc == nloc_tgt {
                                    for (dst, &val) in slot.iter_mut().zip(&cf.re) {
                                        *dst += scale * val;
                                    }
                                } else if cf.re.len() == nc * nloc_p1 && cf.nloc == nloc_p1 {
                                    let mut dofs = Vec::new();
                                    for ci in 0..nc {
                                        let cv = tgt_disc.cell(ci);
                                        tgt_disc.cell_dofs(ci, problem.order, &mut dofs);
                                        for (a, &gd) in dofs.iter().take(nloc_tgt).enumerate() {
                                            let val = if gd < nv {
                                                let Some(pos) = cv.iter().position(|&v| v as usize == gd) else {
                                                    continue;
                                                };
                                                cf.re[ci * nloc_p1 + pos]
                                            } else {
                                                let (va, vb) = edges[gd - nv];
                                                let (Some(pa), Some(pb)) = (
                                                    cv.iter().position(|&v| v == va),
                                                    cv.iter().position(|&v| v == vb),
                                                ) else {
                                                    continue;
                                                };
                                                0.5 * (cf.re[ci * nloc_p1 + pa] + cf.re[ci * nloc_p1 + pb])
                                            };
                                            slot[ci * nloc_tgt + a] += scale * val;
                                        }
                                    }
                                } else {
                                    if tf.values.iter().any(|v| !v.is_finite()) {
                                        return Err(Error::NonFinite(
                                            "imported 'heat_source' field contains NaN or infinity".into(),
                                        ));
                                    }
                                    problem.heat_source_extra.push((tf.values.clone(), *scale));
                                }
                            }
                            HeatTarget::Mixed(tgt_mixed) => {
                                let tgt_space = if problem.order <= 1 {
                                    LagrangeSpace::Order1
                                } else {
                                    LagrangeSpace::Order2Serendipity
                                };
                                let nc = tgt_mixed.n_cells();
                                let stride_p1 = tgt_mixed.max_lagrange_nloc(LagrangeSpace::Order1);
                                let stride_tgt = tgt_mixed.max_lagrange_nloc(tgt_space);
                                let nv = tgt_mixed.n_points();
                                let slot = same_cell_acc.get_or_insert_with(|| vec![0.0_f64; nc * stride_tgt]);
                                if cf.re.len() == nc * stride_tgt && cf.nloc == stride_tgt {
                                    for (dst, &val) in slot.iter_mut().zip(&cf.re) {
                                        *dst += scale * val;
                                    }
                                } else if cf.re.len() == nc * stride_p1 && cf.nloc == stride_p1 {
                                    let dm = MixedLagrangeDofMap::new(tgt_mixed, tgt_space);
                                    for ci in 0..nc {
                                        let cv = tgt_mixed.cell(ci);
                                        for (a, &gd) in dm.cell_dofs(ci).iter().enumerate() {
                                            let val = if gd < nv {
                                                let Some(pos) = cv.iter().position(|&v| v as usize == gd) else {
                                                    continue;
                                                };
                                                cf.re[ci * stride_p1 + pos]
                                            } else {
                                                let (va, vb) = tgt_mixed.edges[gd - nv];
                                                let (Some(pa), Some(pb)) = (
                                                    cv.iter().position(|&v| v == va),
                                                    cv.iter().position(|&v| v == vb),
                                                ) else {
                                                    continue;
                                                };
                                                0.5 * (cf.re[ci * stride_p1 + pa] + cf.re[ci * stride_p1 + pb])
                                            };
                                            slot[ci * stride_tgt + a] += scale * val;
                                        }
                                    }
                                } else {
                                    if tf.values.iter().any(|v| !v.is_finite()) {
                                        return Err(Error::NonFinite(
                                            "imported 'heat_source' field contains NaN or infinity".into(),
                                        ));
                                    }
                                    problem.heat_source_extra.push((tf.values.clone(), *scale));
                                }
                            }
                        }
                    } else {
                        if tf.values.iter().any(|v| !v.is_finite()) {
                            return Err(Error::NonFinite(
                                "imported 'heat_source' field contains NaN or infinity".into(),
                            ));
                        }
                        problem.heat_source_extra.push((tf.values.clone(), *scale));
                    }
                } else {
                    cross.push((tf, *scale));
                }
            }
            if !cross.is_empty() {
                let tgt = get_tgt(&mut cached_tgt, mesh, use_simplex_tgt)?;
                let tgt_idx = build_tgt_idx(tgt, &problem.domain_names)?;
                let mut acc: Option<Vec<f64>> = None;
                for (tf, scale) in cross {
                    let cv = project_one(tf, &tgt_idx)?;
                    match &mut acc {
                        None => acc = Some(cv.into_iter().map(|v| v * scale).collect()),
                        Some(sum) => {
                            for (a, &v) in sum.iter_mut().zip(&cv) {
                                *a += v * scale;
                            }
                        }
                    }
                }
                problem.heat_source_cell_nodes = acc;
            }
            if let Some(sc) = same_cell_acc {
                match problem.heat_source_cell_nodes.as_mut() {
                    Some(existing) if existing.len() == sc.len() => {
                        for (e, v) in existing.iter_mut().zip(sc) {
                            *e += v;
                        }
                    }
                    _ => problem.heat_source_cell_nodes = Some(sc),
                }
            }
        } else if let Some(tf) = ctx.transferred_inputs.get("heat_source") {
            if !tf.is_same_mesh(mesh) {
                let tgt = get_tgt(&mut cached_tgt, mesh, use_simplex_tgt)?;
                let tgt_idx = build_tgt_idx(tgt, &problem.domain_names)?;
                problem.heat_source_cell_nodes = Some(project_one(tf, &tgt_idx)?);
                // Legacy single-source call also mirrored DOF-sampled values into `ctx.inputs`: clear to avoid double-counting.
                problem.heat_source = None;
                problem.heat_source_extra.clear();
            }
        }
    } else if problem.study.is_conduction() || problem.study.is_magnetodynamic() {
        if let Some(tf) = ctx.transferred_inputs.get("temperature") {
            if !tf.is_same_mesh(mesh) {
                let sampled = if use_simplex_tgt {
                    let tgt_disc = discretise(mesh)?;
                    tf.sample_cell_nodes(&tgt_disc, &problem.domain_names, 2)?
                } else {
                    let tgt_mixed = discretise_mixed(mesh)?;
                    let space =
                        if problem.order <= 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
                    tf.sample_cell_nodes_mixed(&tgt_mixed, &problem.domain_names, space)?
                };
                let fallback = ctx.temperature.unwrap_or(293.15);
                let mut tcn = sampled.values;
                for (val, &ok) in tcn.iter_mut().zip(&sampled.found) {
                    if !ok {
                        *val = fallback;
                    }
                }
                if tcn.iter().any(|v| !v.is_finite()) {
                    return Err(Error::NonFinite(if problem.study.is_magnetodynamic() {
                        "transferred 'temperature' field for magnetodynamics contains NaN or infinity".into()
                    } else {
                        "transferred 'temperature' field for conduction contains NaN or infinity".into()
                    }));
                }
                problem.temperature_cell_nodes = Some(tcn);
            }
        }
    }
    Ok(())
}

fn mesh_has_curved(mesh: &Mesh) -> bool {
    match mesh {
        Mesh::D2(m) => !m.edge_nodes.is_empty() || !m.quad_face_nodes.is_empty(),
        Mesh::D3(m) => !m.edge_nodes.is_empty() || !m.quad_face_nodes.is_empty(),
    }
}

fn mesh_has_qp(mesh: &Mesh) -> bool {
    match mesh {
        Mesh::D2(m) => !m.qp_edges.is_empty(),
        Mesh::D3(m) => !m.qp_edges.is_empty(),
    }
}

/// Solves a typed problem: checks the numbers, runs the kernel of the study under `progress` (stage log, cancellation) and appends the
/// stage log to the result. `Physics::solve` is this after `decode`; code that already has mesh numbers calls it directly.
pub fn run(mesh: &Mesh, problem: &Problem, progress: &Arc<Progress>) -> Result<SolveResult, Error> {
    let prepared = PreparedMesh::from_mesh(mesh.clone());
    run_prepared(&prepared, problem, progress)
}

/// Cached variant of [`run`] reusing one-time validation and `MixedDiscretisation` from [`PreparedMesh`].
pub fn run_prepared(
    prepared: &PreparedMesh,
    problem: &Problem,
    progress: &Arc<Progress>,
) -> Result<SolveResult, Error> {
    let _installed = progress::install(progress);
    let first_line = progress.log().len();
    if problem.order < 1 || problem.order > MAX_DFS_HP_ORDER as usize {
        return Err(Error::invalid(format!("element order must be in 1..={MAX_DFS_HP_ORDER}")));
    }
    if progress.is_cancelled() {
        return Err(Error::Cancelled);
    }
    problem.check_finite().map_err(Error::NonFinite)?;
    let mesh = prepared.mesh();
    let mixed = prepared.check_and_mixed()?;
    if problem.order > 2 {
        hp_scalar::check_dfs_hp_problem(mesh.dim(), problem, mesh_has_qp(mesh) || mixed.has_qp())?;
        if problem.study.is_heat() && problem.perfusion < 0.0 {
            return Err(Error::invalid(format!(
                "blood perfusion parameter 'perfusion' must be >= 0 (got {})",
                problem.perfusion
            )));
        }
        let mut result = {
            let _s = progress::stage(format!(
                "solving high-order (p={}) diffusion on a 3D mesh of {} cells",
                problem.order,
                mesh.n_cells()
            ));
            match problem.study {
                Study::Electrostatic => hp_scalar::solve_electrostatics_hp(mesh, &mixed, problem),
                Study::HeatStationary => hp_scalar::solve_heat_stationary_hp(mesh, &mixed, problem),
                Study::Conduction => hp_scalar::solve_conduction_hp(mesh, &mixed, problem),
                _ => unreachable!("checked by check_dfs_hp_problem"),
            }
            .map_err(Error::from_kernel)?
        };
        nyx_physics::check_result_finite_mixed(&result, &mixed)?;
        if !problem.compute_cell_fields {
            for sol in &mut result.solutions {
                sol.cell_fields.clear();
                sol.cell_fields.shrink_to_fit();
            }
        }
        result.log.extend(progress.log().into_iter().skip(first_line));
        return Ok(result);
    }
    if problem.study.is_axisymmetric() {
        common::validate_axisymmetric_mixed(&mixed).map_err(Error::invalid)?;
    }
    if problem.study.is_heat() && problem.perfusion < 0.0 {
        return Err(Error::invalid(format!(
            "blood perfusion parameter 'perfusion' must be >= 0 (got {})",
            problem.perfusion
        )));
    }
    if (mesh_has_curved(mesh) || mixed.has_curved()) && matches!(&problem.study, Study::Magnetostatic { .. }) {
        return Err(Error::Unsupported("magnetostatics does not support curved edges (R32)".into()));
    }
    if problem.study.is_electrostatic() {
        if !(problem.adapt_rel_tol > 0.0
            && problem.adapt_passes >= 1
            && problem.adapt_min_converged_passes >= 1
            && problem.adapt_growth > 1.0
            && problem.freq >= 0.0)
        {
            return Err(Error::invalid(
                "electrostatic study parameters require adapt_passes >= 1, adapt_min_converged_passes >= 1, adapt_rel_tol > 0, adapt_growth > 1, and freq >= 0",
            ));
        }
        if !matches!(problem.flux_bounds.as_str(), "none" | "report" | "midpoint") {
            return Err(Error::invalid(format!(
                "flux_bounds must be 'none', 'report', or 'midpoint', got '{}'",
                problem.flux_bounds
            )));
        }
        let need_rt =
            problem.flux_bounds != "none" || (problem.adapt_passes > 1 && problem.adapt_estimator == "prager_synge");
        if need_rt {
            if problem.singular_edges == "quarter_point"
                || (problem.order >= 2 && (mesh_has_qp(mesh) || mixed.has_qp()))
            {
                return Err(Error::invalid(
                    "flux_bounds / prager_synge cannot be combined with singular_edges='quarter_point': contravariant Piola-mapped Raviart-Thomas fluxes have divergent L^2 energy on singular quarter-point (det J -> 0) CurvedTets",
                ));
            }
            let has_rho = problem
                .materials
                .domain_values(&mixed.cell_labels, "rho_v", Some(0.0))
                .map(|t| t.to_cell_vec(&mixed.cell_labels).iter().any(|&x| x.abs() > 0.0))
                .unwrap_or(false);
            let has_sigma_s = problem.bcs.iter().any(|bc| matches!(bc.kind, BcKind::SurfaceCharge(s) if s.abs() > 0.0));
            if has_rho || has_sigma_s {
                return Err(Error::invalid(
                    "flux_bounds / prager_synge requires source-free electrostatics (rho_v == 0 and surface_charge == 0)",
                ));
            }
        }
        if problem.formulation == "planar_bem" {
            if problem.adapt_passes > 1 {
                return Err(Error::Unsupported(
                    "planar_bem is a single-pass 2D boundary-element formulation and does not support volumetric multi-pass AMR (`adapt_passes > 1`)".into(),
                ));
            }
            if problem.bcs.iter().any(|bc| matches!(bc.kind, BcKind::FarField { .. } | BcKind::InfiniteElement(_))) {
                return Err(Error::Unsupported(
                    "planar_bem models open half-spaces via its layered Green's function and does not support volumetric 'far_field' or 'infinite_element' conditions".into(),
                ));
            }
            if problem.flux_bounds != "none" {
                return Err(Error::Unsupported(
                    "planar_bem is a 2D boundary-element formulation and does not support 3D volumetric Prager-Synge 'flux_bounds'".into(),
                ));
            }
            let d = discretise_simplex_only(mesh, "planar_bem")?;
            if planar_bem::has_thick_sheet_or_trench_geometry(&d, problem) {
                return Err(Error::Unsupported(
                    "planar_bem requires zero-thickness planar conductor sheets on a flat interface and does not support finite sheet thickness > 0 or substrate etch_depth > 0".into(),
                ));
            }
        }
    }
    let use_mixed = !mesh.is_pure_simplex()
        || problem.has_infinite_element()
        || problem.study.is_axisymmetric()
        || problem.study.is_heat_harmonic()
        || problem.study.is_magnetodynamic()
        || (mesh.dim() == 2 && (mesh_has_curved(mesh) || mixed.has_curved()));
    let mut result = {
        let _s = progress::stage(format!("solving diffusion on a {}D mesh of {} cells", mesh.dim(), mesh.n_cells()));
        if use_mixed {
            match problem.study {
                Study::Electrostatic | Study::AxisymmetricElectrostatic => solve_electrostatics_mixed(mesh, problem),
                Study::Conduction | Study::AxisymmetricConduction => solve_conduction_mixed(mesh, problem),
                Study::Magnetostatic { .. } => solve_magnetostatics_mixed(mesh, problem),
                Study::Magnetodynamic { .. } | Study::AxisymmetricMagnetodynamic { .. } => {
                    solve_magnetodynamic_mixed(mesh, problem)
                }
                Study::HeatStationary | Study::AxisymmetricHeatStationary | Study::HeatTransient { .. } => {
                    solve_heat_mixed(mesh, problem)
                }
                Study::HeatHarmonic { .. } | Study::AxisymmetricHeatHarmonic { .. } => {
                    solve_heat_harmonic_mixed(mesh, problem)
                }
            }
        } else {
            let d = discretise(mesh)?;
            match problem.study {
                Study::Electrostatic | Study::AxisymmetricElectrostatic => solve_electrostatics(&d, problem),
                Study::Conduction | Study::AxisymmetricConduction => solve_conduction(&d, problem),
                Study::Magnetostatic { .. } => solve_magnetostatics(&d, problem),
                Study::Magnetodynamic { .. } | Study::AxisymmetricMagnetodynamic { .. } => {
                    solve_magnetodynamic(&d, problem)
                }
                Study::HeatStationary | Study::AxisymmetricHeatStationary | Study::HeatTransient { .. } => {
                    solve_heat(&d, problem)
                }
                Study::HeatHarmonic { .. } | Study::AxisymmetricHeatHarmonic { .. } => solve_heat_harmonic(&d, problem),
            }
        }
        .map_err(Error::from_kernel)?
    };
    if use_mixed {
        nyx_physics::check_result_finite_mixed(&result, &mixed)?;
    } else {
        check_result_finite(&result)?;
    }
    if !problem.compute_cell_fields {
        for sol in &mut result.solutions {
            sol.cell_fields.clear();
            sol.cell_fields.shrink_to_fit();
        }
    }
    result.log.extend(progress.log().into_iter().skip(first_line));
    Ok(result)
}
