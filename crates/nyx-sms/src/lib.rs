// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx-sms: solid mechanics (`sms`, ADR 12): static and eigenfrequency studies of isotropic and anisotropic solids, in 2D (plane strain or
//! stress) and 3D, with absorbing layers (perfectly matched layers, static infinite elements, and low-reflecting boundaries) and
//! Floquet-periodic pairs, assembled natively on mixed (`Tri`/`Quad` and `Tet`/`Prism`/`Hex`) or simplex meshes.

// The kernels index several arrays with one loop variable, the form that matches the formulas (as in femcore).
#![allow(clippy::needless_range_loop, clippy::too_many_arguments, clippy::type_complexity)]

pub mod axisym;
pub mod cross_section;
mod diag;
pub mod dwr;
pub mod floquet;
pub mod hp_piezo;
pub mod hp_solid;
pub mod lrb;
pub mod piezo;
pub mod piezo_asm;
pub mod piezo_driven;
pub mod piezo_mat;
pub mod pml;
pub mod problem;
pub mod sensitivity;
pub mod solid;
pub mod waveguide;

pub use axisym::{solve_axisymmetric_static, solve_axisymmetric_static_mixed};
pub use cross_section::{
    solve_axisymmetric, solve_axisymmetric_mixed, solve_generalized_eigen, solve_generalized_eigen_mixed,
    solve_solid_axisym, solve_solid_waveguide, solve_waveguide_modes, solve_waveguide_modes_mixed, CrossModes,
};
pub use problem::{
    decode, Bc, BcKind, ConductorRole, DampingMode, IeProfile, InfiniteElement, PiezoMode, Plane, Problem, Study,
    SymmetryParity, ThermalExpansion, ThermalSource, TractionComp, DAMPING_MODE_CHOICES, DRIVEN_SOLVER_CHOICES,
    DRIVEN_SWEEP_MODE_CHOICES, EIGEN_SOLVER_CHOICES, MODES_EIGEN_SOLVER_CHOICES,
};
pub use solid::{assemble_geometric_stiffness, solve_solid, solve_solid_mixed, Setup};

use femcore::progress::{self, Progress};
use nyx_physics::Mesh;
use nyx_physics::*;
use std::sync::Arc;

fn mesh_has_qp(mesh: &Mesh) -> bool {
    match mesh {
        Mesh::D2(c) => !c.qp_edges.is_empty(),
        Mesh::D3(c) => !c.qp_edges.is_empty(),
    }
}

/// Enriches missing mechanical property errors (`"domain {d} has no value for 'E'/'nu'/'rho'"`)
/// at the `nyx-sms` boundary with the human region name from `problem.domain_names` (when known)
/// and actionable hints (`exclude_domains`, `inactive`, `u_domains`).
fn enrich_missing_mech_material_err(problem: &Problem, text: String) -> String {
    let Some(rest) = text.strip_prefix("domain ") else {
        return text;
    };
    let Some((dom_str, tail)) = rest.split_once(" has no value for '") else {
        return text;
    };
    let Some(prop) = tail.strip_suffix('\'') else {
        return text;
    };
    if !matches!(prop, "E" | "nu" | "rho") {
        return text;
    }
    let Ok(dom) = dom_str.parse::<i32>() else {
        return text;
    };
    let label = match problem.domain_names.get(&dom) {
        Some(name) if !name.is_empty() => format!("{name} (domain {dom})"),
        _ => format!("domain {dom}"),
    };
    let hint = if problem.uses_piezoelectric() {
        "assign elastic properties to this region, exclude it via `exclude_domains` / `inactive`, or restrict mechanical displacement to solid regions via `u_domains`"
    } else {
        "assign elastic properties to this region, or exclude non-solid regions (such as Air) via `exclude_domains` / `inactive` (or `u_domains` for coupled piezoelectric solves)"
    };
    format!("{label} has no value for '{prop}' ({hint})")
}

fn kernel_err(text: String) -> Error {
    if let Some(rest) = text.strip_prefix("unsupported: ") {
        Error::Unsupported(rest.to_owned())
    } else {
        Error::from_kernel(text)
    }
}

fn kernel_err_for_problem(problem: &Problem, text: String) -> Error {
    kernel_err(enrich_missing_mech_material_err(problem, text))
}

pub struct Sms;

const WAFER: [&str; 3] = ["x", "y", "z"];

fn shared_coord_params() -> Vec<ParamDesc> {
    let dir = |n: &str, l: &str| {
        ParamDesc::choice(n, l, &["off", "plus", "minus"], "off", "which side of the region stretches outward")
    };
    vec![
        ParamDesc::choice(
            "coord",
            "Coordinate topology",
            &["cartesian", "cylindrical", "spherical"],
            "cartesian",
            "coordinate system along which the layer stretches",
        ),
        dir("x", "Absorb along x"),
        dir("y", "Absorb along y (3D only)"),
        dir("z", "Absorb along z"),
        ParamDesc::vector("center", "Center", "m", 3, "center [x, y, z] for cylindrical or spherical coordinates"),
        ParamDesc::vector("axis", "Cylinder axis", "", 3, "axis vector [x, y, z] for cylindrical coordinates")
            .default_vector(vec![0.0, 0.0, 1.0]),
        ParamDesc::number("r_in", "Inner radius", "m", 0.0, "inner interface radius for cylindrical/spherical layers")
            .range(Some(0.0), None),
        ParamDesc::number(
            "thickness",
            "Radial/shell thickness",
            "m",
            0.0,
            "physical radial/spherical layer thickness (0 infers from domain mesh)",
        )
        .range(Some(0.0), None),
        ParamDesc::boolean("radial_on", "Radial stretching", true, "enable cylindrical radial stretching"),
        dir("axial", "Axial stretching (cylindrical)"),
        ParamDesc::number("z_in", "Axial inner coordinate", "m", 0.0, "inner axial interface offset along axis"),
        ParamDesc::number("z_thickness", "Axial thickness", "m", 0.0, "cylindrical endcap axial thickness")
            .range(Some(0.0), None),
        ParamDesc::numbers("bounds_lo", "Cartesian lower bounds", "m", "optional explicit [x_min, y_min, z_min]"),
        ParamDesc::numbers("bounds_hi", "Cartesian upper bounds", "m", "optional explicit [x_max, y_max, z_max]"),
    ]
}

fn axes_pml_params() -> Vec<ParamDesc> {
    let mut out = shared_coord_params();
    out.extend([
        ParamDesc::number("strength", "Strength", "", 3.0, "imaginary stretch scale psi_max")
            .range(Some(0.0), None),
        ParamDesc::number("order", "Order", "", 2.0, "polynomial stretch exponent m").range(Some(0.0), None),
        ParamDesc::number("re", "Real part", "", 1.0, "constant real stretch when kappa_max = 1"),
        ParamDesc::choice(
            "profile",
            "Stretching profile",
            &["kappa_polynomial", "rational"],
            "kappa_polynomial",
            "kappa_polynomial: bounded ABCS complex dilation (eigenfrequencies); rational: singular pole mapping",
        ),
        ParamDesc::number("kappa_max", "Max real stretch", "", 1.0, "peak real evanescent stretch kappa_max >= 1")
            .range(Some(1.0), None),
        ParamDesc::number("curvature", "Rational curvature", "", 0.9, "rational pole parameter c_rat in [0, 1)")
            .range(Some(0.0), Some(0.999_999)),
        ParamDesc::boolean("auto_scale", "Auto-calibrate scaling", false, "calibrate stretch from elastic wavelengths"),
        ParamDesc::number(
            "target_reflection",
            "Target reflection",
            "",
            1e-6,
            "target normal-incidence amplitude reflection R_0",
        )
        .range(Some(1e-15), Some(0.5)),
        ParamDesc::choice(
            "stabilization",
            "Backward-wave stabilization",
            &["auto", "off", "mpml", "adiabatic"],
            "auto",
            "auto: Christoffel pre-check enables M-PML when bulk backward waves exist; mpml: tangential damping; adiabatic: stiffness loss ramp",
        ),
        ParamDesc::number("mpml_ratio", "M-PML tangential ratio", "", 0.15, "tangential-to-normal damping ratio")
            .range(Some(0.0), Some(2.0)),
        ParamDesc::number("adiabatic_eta", "Adiabatic loss peak", "", 0.5, "peak stiffness loss factor eta_max")
            .range(Some(0.0), None),
        ParamDesc::boolean(
            "clamp_outer",
            "Clamp outer PML boundary",
            true,
            "apply u = 0 Dirichlet clamping on exterior PML termination facets",
        ),
    ]);
    out
}

fn infinite_element_params() -> Vec<ParamDesc> {
    let mut out = shared_coord_params();
    out.extend([
        ParamDesc::number(
            "pole_dist",
            "Pole distance",
            "m",
            0.0,
            "distance from inner IE interface to multipole center (0 auto-computes)",
        )
        .range(Some(0.0), None),
        ParamDesc::choice(
            "profile",
            "Infinite-element profile",
            &["rational", "exponential"],
            "rational",
            "rational: exact [R_in, R_out) -> [R_in, inf) mapping; exponential: bounded real stretch + outer 1st-order spring Robin",
        ),
        ParamDesc::number(
            "decay",
            "Exponential stretch ratio",
            "",
            30.0,
            "outer-to-inner slope ratio chi = exp(beta) for exponential profile",
        )
        .range(Some(1.0), None),
        ParamDesc::boolean(
            "clamp_outer",
            "Clamp outer boundary",
            true,
            "clamp u = 0 at infinity for rational infinite elements",
        ),
    ]);
    out
}

fn check_sms_order_and_study(order: u8, dim: usize, study_kind: &str) -> Result<(), Error> {
    if (1..=2).contains(&order) {
        return Ok(());
    }
    if dim == 3 && matches!(study_kind, "eigenfrequency" | "static") && hp_solid::is_supported_hp_order(order) {
        return Ok(());
    }
    Err(Error::Unsupported(format!(
        "sms supports element order > 2 only for 3D eigenfrequency and static studies (orders 3..={}), not order {order} on {dim}D '{study_kind}'",
        hp_solid::MAX_SMS_HP_ORDER
    )))
}

impl Physics for Sms {
    fn id(&self) -> &'static str {
        "sms"
    }

    fn name(&self) -> &'static str {
        "Solid mechanics"
    }

    fn studies(&self) -> Vec<StudyDesc> {
        let eigen_common_params = || -> [ParamDesc; 3] {
            [
                ParamDesc::choice(
                    "damping",
                    "Damping mode",
                    &DAMPING_MODE_CHOICES,
                    "auto",
                    "auto: real solve + Rayleigh cluster perturbation when weakly damped (falls back to full if Q < 100); perturbative: first-order Rayleigh perturbation; full: full complex/QEP solve; off: ignore material loss_factor/cryo_qm_floor/viscosity",
                ),
                ParamDesc::number(
                    "min_freq_hz",
                    "Minimum frequency",
                    "Hz",
                    0.0,
                    "exclude modes below this frequency threshold (helps skip 0 Hz rigid-body modes)",
                )
                .range(Some(0.0), None),
                ParamDesc::choice(
                    "solver",
                    "Eigensolver",
                    &EIGEN_SOLVER_CHOICES,
                    "auto",
                    "eigensolver backend (amg_lobpcg: low-memory AMG-preconditioned LOBPCG; mixed_fp32: fp32-factored shift-invert GMRES-IR)",
                ),
            ]
        };
        vec![
            StudyDesc {
                kind: "static".into(),
                name: "Static".into(),
                doc: "Displacement and stress under fixed constraints, loads, thermal expansion, and static infinite elements.".into(),
                dims: Dims::Both,
                params: vec![ParamDesc::boolean(
                    "rigid_body_removal",
                    "Rigid body removal",
                    false,
                    "augment floating static bodies without fixed constraints using zero-mean translation and rotation Lagrange multipliers",
                )],
            },
            StudyDesc {
                kind: "axisymmetric_static".into(),
                name: "Axisymmetric static".into(),
                doc: "Axisymmetric linear elasticity on the 2D (r, z) half plane (mesh x = r >= 0, mesh y = z) under fixed constraints, symmetry planes, boundary loads, and thermal expansion.".into(),
                dims: Dims::Two,
                params: vec![],
            },
            StudyDesc {
                kind: "eigenfrequency".into(),
                name: "Eigenfrequencies".into(),
                doc: "Vibration modes. With absorbing layers, low-reflecting boundaries, or intrinsic material loss/viscosity (under damping='auto'/'perturbative'/'full'), the frequencies are complex (signed Q = Re f / (2 Im f)).".into(),
                dims: Dims::Both,
                params: {
                    let mut p = vec![
                        ParamDesc::integer("n_modes", "Number of modes", 6, 1, ""),
                        ParamDesc::number("f_search", "Search around", "Hz", 0.0, "0 finds the lowest modes").range(Some(0.0), None),
                        ParamDesc::boolean(
                            "prestress",
                            "Prestressed modal",
                            false,
                            "include static Cauchy stress and material residual_stress via geometric stiffness K_sigma in (K + K_sigma) phi = omega^2 M phi",
                        ),
                    ];
                    p.extend(eigen_common_params());
                    p
                },
            },
            StudyDesc {
                kind: "axisymmetric_eigenfrequency".into(),
                name: "Axisymmetric eigenfrequencies".into(),
                doc: "Vibration modes of a body of revolution; the mesh is the (r, z) half plane with x = r, and the displacement goes as exp(-j m theta). With absorbing layers or material loss, the frequencies are complex: Im f > 0 and Q = Re f / (2 Im f); the scalar 'layer fraction N' tells a resonator mode from a layer mode. Every mode also carries 'f re N (Hz)' and 'f im N (Hz)' as numbers and its energy shares outside the layers: 'radial share N', 'axial share N', 'azimuthal share N' and 'share in <region> N'. At m = 0 the torsional modes (azimuthal displacement only, azimuthal share 1) are solved together with the radial and axial ones. The modes returned are the converged eigenpairs nearest f_search: their number can be smaller or larger than n_modes.".into(),
                dims: Dims::Two,
                params: {
                    let mut p = vec![
                        ParamDesc::integer("n_modes", "Number of modes", 6, 1, ""),
                        ParamDesc::number("f_search", "Search around", "Hz", 0.0, "0 finds the lowest modes").range(Some(0.0), None),
                        ParamDesc::integer("azimuthal_order", "Azimuthal order", 0, -100000, "the displacement goes as exp(-j m theta); m > 0 runs along +y")
                            .range(Some(-100000.0), Some(100000.0)),
                        ParamDesc::boolean(
                            "prestress",
                            "Prestressed modal",
                            false,
                            "include axisymmetric static Cauchy stress and material residual_stress via geometric stiffness K_sigma in (K + K_sigma) phi = omega^2 M phi",
                        ),
                    ];
                    p.extend(eigen_common_params());
                    p
                },
            },
            StudyDesc {
                kind: "modes".into(),
                name: "Waveguide modes".into(),
                doc: "Elastic waveguide modes on the 2D (x, z) cross-section; the displacement has three components (ux, uz, uy) and goes as exp(-j q y) with longitudinal wavevector q. With absorbing layers, low-reflecting boundaries, or material loss/viscosity, the frequencies are complex: Im f > 0 and Q = Re f / (2 Im f); the scalar 'layer fraction N' tells a guided mode from a layer mode. Every mode outputs the fields '|u|', 'Re ux', 'Re uz', 'Re uy', '|uy|' and the scalars 'f re N (Hz)', 'f im N (Hz)', 'QN' (with loss), 'layer fraction N', 'lateral share N', 'vertical share N', 'longitudinal share N' and 'share in <region> N'.".into(),
                dims: Dims::Two,
                params: {
                    let mut p = vec![
                        ParamDesc::integer("n_modes", "Number of modes", 6, 1, ""),
                        ParamDesc::number("f_search", "Search around", "Hz", 0.0, "0 finds the lowest modes").range(Some(0.0), None),
                        ParamDesc::number(
                            "wavevector",
                            "Longitudinal wavevector",
                            "rad/m",
                            0.0,
                            "wavevector q along +y; the displacement goes as exp(-j q y)",
                        ),
                        ParamDesc::boolean(
                            "prestress",
                            "Prestressed modal",
                            false,
                            "include static Cauchy stress and material residual_stress via geometric stiffness K_sigma in (K + K_sigma) phi = omega^2 M phi",
                        ),
                    ];
                    p.push(ParamDesc::choice(
                        "damping",
                        "Damping mode",
                        &DAMPING_MODE_CHOICES,
                        "auto",
                        "auto: real solve + Rayleigh cluster perturbation when weakly damped (falls back to full if Q < 100); perturbative: first-order Rayleigh perturbation; full: full complex/QEP solve; off: ignore material loss_factor/cryo_qm_floor/viscosity",
                    ));
                    p.push(
                        ParamDesc::number(
                            "min_freq_hz",
                            "Minimum frequency",
                            "Hz",
                            0.0,
                            "exclude modes below this frequency threshold (helps skip 0 Hz rigid-body modes)",
                        )
                        .range(Some(0.0), None),
                    );
                    p.push(ParamDesc::number(
                        "max_freq_hz",
                        "Maximum frequency",
                        "Hz",
                        0.0,
                        "optional upper frequency cutoff (Hz) defining the window [min_freq_hz, max_freq_hz]; auto-enables count_modes_in_window when set",
                    ));
                    p.push(ParamDesc::boolean(
                        "count_modes_in_window",
                        "Count modes in window",
                        false,
                        "compute Sylvester inertia (lossless) or 2-LU physical-skeleton inertia (PML/damped) mode count in [min_freq_hz, max_freq_hz]; defaults to true when max_freq_hz is set",
                    ));
                    p.push(ParamDesc::choice(
                        "solver",
                        "Eigensolver",
                        &MODES_EIGEN_SOLVER_CHOICES,
                        "krylov",
                        "eigensolver backend (krylov: shift-invert Krylov-Schur; contour: complex contour-integral filter in [min_freq_hz, max_freq_hz]; amg_lobpcg / mixed_fp32: specialized backends)",
                    ));
                    p
                },
            },
            StudyDesc {
                kind: "driven".into(),
                name: "Driven frequency sweep".into(),
                doc: "Driven piezoelectric frequency-domain multi-port admittance (Y), impedance (Z), and scattering (S) sweep on 2D or 3D meshes with electrical 'terminal' electrodes, accelerated by Hermite/Galerkin reduced-order modeling.".into(),
                dims: Dims::Both,
                params: vec![
                    ParamDesc::number("f_min", "Start frequency", "Hz", 1.0e9, "minimum sweep frequency (required unless freqs_hz is given)").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::number("f_max", "Stop frequency", "Hz", 2.0e9, "maximum sweep frequency (>= f_min, required unless freqs_hz is given)").range(Some(f64::MIN_POSITIVE), None),
                    ParamDesc::integer("n_points", "Frequency points", 201, 1, "number of uniformly spaced frequencies in [f_min, f_max]"),
                    ParamDesc::numbers("freqs_hz", "Explicit frequencies", "Hz", "optional explicit ascending frequency grid in Hz; overrides f_min, f_max, and n_points when non-empty"),
                    ParamDesc::number("prom_tol", "PROM residual tolerance", "", 1e-3, "relative residual tolerance for Hermite/Galerkin PROM fast sweep (0 or null disables PROM and solves point-by-point HDM)").range(Some(0.0), None),
                    ParamDesc::integer("max_hdm_solves", "Maximum HDM solves", 16, 1, "maximum number of greedy full-order HDM anchor factorizations during PROM sweep").range(Some(1.0), Some(64.0)),
                    ParamDesc::boolean("strict_prom_tol", "Strict PROM tolerance", false, "return an error if max_prom_residual still exceeds prom_tol after max_hdm_solves"),
                    ParamDesc::numbers("seed_freqs_hz", "Seed anchor frequencies", "Hz", "optional initial PROM anchor frequencies merged with [f_min, f_mid, f_max]"),
                    ParamDesc::choice(
                        "solver",
                        "Linear solver backend",
                        &["auto", "direct", "lblt", "blr"],
                        "auto",
                        "sparse linear solver backend for driven frequency-domain solves ('auto', 'direct', 'lblt', or 'blr')",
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
                ],
            },
        ]
    }

    fn bc_kinds(&self) -> Vec<BcDesc> {
        let comp = |n: &str| {
            ParamDesc::number(
                n,
                &format!("Displacement along {}", &n[1..]),
                "m",
                0.0,
                "constrains this component to the value; absent: free",
            )
        };
        vec![
            BcDesc {
                kind: "fixed".into(),
                name: "Fixed constraint".into(),
                doc: "Constrains the listed displacement components (wafer axes) to given values; if none are listed (empty params), clamps all active displacement components to 0.".into(),
                applies: Applies::Boundary,
                params: vec![comp("ux"), comp("uy"), comp("uz")],
            },
            BcDesc {
                kind: "load".into(),
                name: "Boundary load".into(),
                doc: "Traction (force per area) in wafer axes; components accept numbers or formula strings in (x, y, z, r).".into(),
                applies: Applies::Boundary,
                params: vec![ParamDesc::vector("traction", "Traction", "Pa", 3, "x, y, z (number or expression in x, y, z, r)")],
            },
            BcDesc {
                kind: "low_reflecting".into(),
                name: "Low-reflecting boundary".into(),
                doc: "Absorbing traction for outgoing pressure and shear waves (eigenfrequency studies).".into(),
                applies: Applies::Boundary,
                params: vec![],
            },
            BcDesc {
                kind: "symmetry".into(),
                name: "Mirror symmetry plane".into(),
                doc: "Elastic mirror symmetry on an axis-aligned boundary plane (x, y, or z normal): 'even' fixes normal displacement (u_n = 0) and 'odd' fixes tangential displacement (u_t = 0).".into(),
                applies: Applies::Boundary,
                params: vec![ParamDesc::choice(
                    "parity",
                    "Symmetry parity",
                    &["even", "odd"],
                    "even",
                    "even: u_n = 0 (symmetric displacement); odd: u_t = 0 (antisymmetric displacement)",
                )],
            },
            BcDesc {
                kind: "roller".into(),
                name: "Roller support".into(),
                doc: "Constrains normal displacement (u . n = 0) while leaving tangential motion free (supports axis-aligned and oblique boundaries).".into(),
                applies: Applies::Boundary,
                params: vec![],
            },
            BcDesc {
                kind: "pinned".into(),
                name: "Pinned (simply-supported) support".into(),
                doc: "Constrains tangential displacement (u_t = 0) on the boundary and normal displacement (u . n = 0) at the boundary centroid node, allowing rotation about the support.".into(),
                applies: Applies::Boundary,
                params: vec![],
            },
            BcDesc {
                kind: "pml".into(),
                name: "Perfectly matched layer".into(),
                doc: "Absorbing layer by curvilinear complex coordinate stretching in the region (supports eigenfrequency, axisymmetric_eigenfrequency, waveguide modes, and driven studies).".into(),
                applies: Applies::Domain,
                params: axes_pml_params(),
            },
            BcDesc {
                kind: "infinite_element".into(),
                name: "Infinite element".into(),
                doc: "Real coordinate-stretching far-field domain mapping [R_in, R_out) -> [R_in, infinity) for static elasticity.".into(),
                applies: Applies::Domain,
                params: infinite_element_params(),
            },
            BcDesc {
                kind: "periodic".into(),
                name: "Floquet-periodic pair".into(),
                doc: "The dofs on `on` are the dofs on `dest` shifted by the cell and multiplied by exp(-j phase)."
                    .into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::text("dest", "Destination boundary", "", "a boundary selector").required(),
                    ParamDesc::number("phase", "Phase advance", "rad", 0.0, "k . d over the period"),
                ],
            },
            BcDesc {
                kind: "ground".into(),
                name: "Ground".into(),
                doc: "Fixes electric potential phi = 0 V on the boundary (piezoelectric / electro-elastic coupling).".into(),
                applies: Applies::Boundary,
                params: vec![],
            },
            BcDesc {
                kind: "potential".into(),
                name: "Electric potential".into(),
                doc: "Prescribes electric potential phi = value (V) on the boundary (0 V in eigenfrequency studies).".into(),
                applies: Applies::Boundary,
                params: vec![ParamDesc::number("value", "Potential", "V", 1.0, "")],
            },
            BcDesc {
                kind: "surface_charge".into(),
                name: "Surface charge".into(),
                doc: "Prescribes surface free charge density sigma_s (C/m^2) on the boundary (static study).".into(),
                applies: Applies::Boundary,
                params: vec![ParamDesc::number("density", "Surface charge density", "C/m^2", 0.0, "")],
            },
            BcDesc {
                kind: "floating_potential".into(),
                name: "Floating potential".into(),
                doc: "Constrains all potential dofs on the boundary to a single equipotential value with prescribed net charge (0 C in eigenfrequency studies).".into(),
                applies: Applies::Boundary,
                params: vec![ParamDesc::number(
                    "charge",
                    "Total charge",
                    "C",
                    0.0,
                    "prescribed net free charge on the floating electrode",
                )],
            },
            BcDesc {
                kind: "terminal".into(),
                name: "Electrical terminal".into(),
                doc: "Multi-port driven electrical terminal boundary (applies harmonic excitation V_p = 1 V to compute multi-port admittance Y, Z, and S in the driven study).".into(),
                applies: Applies::Boundary,
                params: vec![
                    ParamDesc::text("name", "Port name", "", "unique port identifier").required(),
                    ParamDesc::number("Z_0", "Reference impedance", "Ohm", 50.0, "reference port impedance for S-parameters")
                        .range(Some(f64::MIN_POSITIVE), None),
                ],
            },
            BcDesc {
                kind: "conductor".into(),
                name: "Conductor".into(),
                doc: "Marks a domain as an equipotential metallic electrode (skipped in K_{phi phi} and K_{u phi}, with role floating, ground, fixed, or terminal).".into(),
                applies: Applies::Domain,
                params: vec![
                    ParamDesc::choice(
                        "role",
                        "Electrical role",
                        &["floating", "ground", "fixed", "terminal"],
                        "floating",
                        "floating: unknown equipotential with prescribed net charge; ground: phi = 0 V; fixed: phi = value; terminal: multi-port driven terminal",
                    ),
                    ParamDesc::number("value", "Potential", "V", 0.0, "electric potential when role = fixed"),
                    ParamDesc::number("charge", "Total charge", "C", 0.0, "net free charge when role = floating (static only)"),
                    ParamDesc::text("name", "Port name", "", "port identifier when role = terminal"),
                    ParamDesc::number("Z_0", "Reference impedance", "Ohm", 50.0, "reference port impedance when role = terminal")
                        .range(Some(f64::MIN_POSITIVE), None),
                ],
            },
        ]
    }

    fn properties(&self) -> Vec<PropDesc> {
        use PropKind::*;
        vec![
            PropDesc::new("E", "Young's modulus", "Pa", Scalar, &[], None),
            PropDesc::new("nu", "Poisson's ratio", "", Scalar, &[], None),
            PropDesc::new("rho", "Density", "kg/m^3", Scalar, &["eigenfrequency"], None),
            PropDesc::new("alpha", "Thermal expansion", "1/K", Tensor, &["static", "axisymmetric_static"], Some(0.0)),
            PropDesc::new("eps_r", "Relative permittivity (clamped)", "", Tensor, &[], Some(1.0)),
            PropDesc::new(
                "eta",
                "Mechanical viscosity",
                "Pa*s",
                Scalar,
                &["eigenfrequency", "modes", "axisymmetric_eigenfrequency"],
                Some(0.0),
            ),
            PropDesc::new(
                "residual_stress",
                "Initial / residual Cauchy stress tensor",
                "Pa",
                Tensor,
                &["eigenfrequency", "modes", "axisymmetric_eigenfrequency"],
                Some(0.0),
            ),
            PropDesc::new("piezo_e", "Piezoelectric stress-charge tensor", "C/m^2", Matrix3x6, &[], None),
        ]
    }

    fn params(&self) -> Vec<ParamDesc> {
        vec![
            ParamDesc::choice(
                "plane",
                "Plane assumption (2D)",
                &["strain", "stress", "generalized"],
                "strain",
                "wafer (x, z) cross-section with out-of-plane axis y -- strain: plane strain (eps_yy = 0); stress: plane stress (sigma_yy = 0); generalized: uniform out-of-plane eps_yy (static) or 3-displacement (ux, uz, uy) with d/dy = 0 (eigenfrequency, driven)",
            ),
            ParamDesc::number("thickness", "Thickness (2D plane stress)", "m", 1.0, "")
                .range(Some(f64::MIN_POSITIVE), None),
            ParamDesc::choice(
                "piezoelectric",
                "Piezoelectric coupling",
                &["auto", "on", "off"],
                "auto",
                "auto: enable coupled (u, phi) formulation when electrical boundary conditions are present; on: force coupled formulation; off: ignore piezoelectric coupling",
            ),
            ParamDesc::choice(
                "thermal",
                "Thermal expansion",
                &["off", "uniform", "imported"],
                "off",
                "`imported` takes the temperature exported by another physics (dfs)",
            ),
            ParamDesc::number("temperature", "Uniform temperature", "K", 293.15, "used with thermal = uniform"),
            ParamDesc::number("t_ref", "Reference temperature", "K", 293.15, "the stress-free temperature"),
            ParamDesc::choice(
                "solver",
                "Linear solver",
                &["auto", "direct", "iterative"],
                "auto",
                "auto: sparse direct for small systems, multigrid-preconditioned CG (static) or LOBPCG (lowest modes) for large ones; direct: Cholesky; iterative: multigrid",
            ),
            ParamDesc::names(
                "inactive",
                "Inactive regions",
                "regions with no stiffness or mass (for example air); the dofs only they touch are held at zero",
            ),
            ParamDesc::names(
                "u_domains",
                "Active mechanical domains",
                "optional explicit subset of solid domains carrying displacement DOFs u in coupled piezoelectric solves; regions outside u_domains carry only electric potential phi",
            ),
        ]
    }

    fn fields(&self, study: &str) -> Vec<FieldDesc> {
        match study {
            "static" => vec![
                FieldDesc::new("u", "m", &WAFER, "displacement (2D: x and z)"),
                FieldDesc::new("von Mises", "Pa", &[], "equivalent stress"),
                FieldDesc::new("phi", "V", &[], "electric potential (piezoelectric / electro-elastic)"),
                FieldDesc::new("E", "V/m", &WAFER, "electric field -grad phi (piezoelectric / electro-elastic)"),
                FieldDesc::new("D", "C/m^2", &WAFER, "electric displacement D (piezoelectric / electro-elastic)"),
            ],
            "axisymmetric_static" => vec![
                FieldDesc::new("u", "m", &WAFER, "displacement (2D axisymmetric: ur and uz)"),
                FieldDesc::new("von Mises", "Pa", &[], "equivalent stress"),
            ],
            "eigenfrequency" => vec![
                FieldDesc::new("u", "a.u.", &WAFER, "displacement of a mode (normalised)"),
                FieldDesc::new("phi", "a.u.", &[], "electric potential of a mode (piezoelectric)"),
            ],
            "driven" => vec![
                FieldDesc::new("u", "m", &WAFER, "physical displacement per 1 V port excitation"),
                FieldDesc::new("phi", "V", &[], "electric potential per 1 V port excitation (piezoelectric)"),
            ],
            "axisymmetric_eigenfrequency" => vec![
                FieldDesc::new("|u|", "a.u.", &[], "magnitude of the displacement of a mode, scaled to a maximum of 1"),
                FieldDesc::new(
                    "Re ux",
                    "a.u.",
                    &[],
                    "real part of the radial component, phase chosen so that the largest component is real",
                ),
                FieldDesc::new("Re uz", "a.u.", &[], "real part of the axial component"),
                FieldDesc::new("Re uy", "a.u.", &[], "real part of the azimuthal component"),
                FieldDesc::new("|uy|", "a.u.", &[], "magnitude of the azimuthal component"),
                FieldDesc::new(
                    "Re phi",
                    "a.u.",
                    &[],
                    "real part of the electric potential (coupled piezoelectric solves)",
                ),
                FieldDesc::new(
                    "|phi|",
                    "a.u.",
                    &[],
                    "magnitude of the electric potential (coupled piezoelectric solves)",
                ),
            ],
            "modes" => vec![
                FieldDesc::new("|u|", "a.u.", &[], "magnitude of the displacement of a mode, scaled to a maximum of 1"),
                FieldDesc::new(
                    "Re ux",
                    "a.u.",
                    &[],
                    "real part of the lateral (x) component, phase chosen so that the largest component is real",
                ),
                FieldDesc::new("Re uz", "a.u.", &[], "real part of the vertical (z) component"),
                FieldDesc::new("Re uy", "a.u.", &[], "real part of the longitudinal (y) component"),
                FieldDesc::new("|uy|", "a.u.", &[], "magnitude of the longitudinal (y) component"),
                FieldDesc::new("Re phi", "a.u.", &[], "real part of the electric potential of a mode (piezoelectric)"),
                FieldDesc::new("|phi|", "a.u.", &[], "magnitude of the electric potential of a mode (piezoelectric)"),
            ],
            _ => vec![],
        }
    }

    fn exports(&self) -> Vec<FieldLink> {
        vec![
            FieldLink::new("sms.u", "displacement"),
            FieldLink::new("sms.S", "strain"),
            FieldLink::new("sms.E", "electric_field"),
        ]
    }

    fn imports(&self) -> Vec<FieldLink> {
        vec![FieldLink::new("sms.temperature", "temperature")]
    }

    fn study_exports(&self, study: &str) -> Vec<FieldLink> {
        match study {
            "static" | "driven" => vec![
                FieldLink::new("sms.u", "displacement"),
                FieldLink::new("sms.S", "strain"),
                FieldLink::new("sms.E", "electric_field"),
            ],
            "eigenfrequency" => vec![
                FieldLink::new("sms.u", "displacement").with_default_solution(nyx_physics::DefaultSolution::First),
                FieldLink::new("sms.S", "strain").with_default_solution(nyx_physics::DefaultSolution::First),
                FieldLink::new("sms.E", "electric_field").with_default_solution(nyx_physics::DefaultSolution::First),
            ],
            "modes" | "axisymmetric_eigenfrequency" => vec![
                FieldLink::new("sms.u", "displacement").with_default_solution(nyx_physics::DefaultSolution::First),
                FieldLink::new("sms.S", "strain").with_default_solution(nyx_physics::DefaultSolution::First),
            ],
            "axisymmetric_static" => vec![FieldLink::new("sms.u", "displacement"), FieldLink::new("sms.S", "strain")],
            _ => self.exports(),
        }
    }

    fn study_imports(&self, _study: &str) -> Vec<FieldLink> {
        self.imports()
    }

    fn validate(&self, spec: &ProblemSpec, mesh: &Mesh) -> Result<(), Error> {
        problem::sanitize_spec_for_validate(spec)?;
        check_sms_order_and_study(spec.order, mesh.dim(), &spec.study.kind)?;
        check_mesh(mesh)?;
        if mesh_has_qp(mesh) {
            return Err(Error::Unsupported(
                "sms does not support Barsoum quarter-point singular edges (`qp_edges`); use smooth curved elements without quarter-point shifts"
                    .into(),
            ));
        }
        if matches!(spec.study.kind.as_str(), "axisymmetric_static" | "axisymmetric_eigenfrequency") && mesh.dim() != 2
        {
            return Err(Error::invalid(format!(
                "the study '{}' needs a 2D mesh (the (r, z) half plane), this one is {}D",
                spec.study.kind,
                mesh.dim()
            )));
        }
        if spec.study.kind == "modes" && mesh.dim() != 2 {
            return Err(Error::invalid(format!(
                "the study 'modes' needs a 2D mesh (the (x, z) cross-section), this one is {}D",
                mesh.dim()
            )));
        }
        Ok(())
    }

    fn validate_prepared(&self, spec: &ProblemSpec, mesh: &PreparedMesh) -> Result<(), Error> {
        problem::sanitize_spec_for_validate(spec)?;
        check_sms_order_and_study(spec.order, mesh.dim(), &spec.study.kind)?;
        mesh.check()?;
        if mesh_has_qp(mesh.mesh()) {
            return Err(Error::Unsupported(
                "sms does not support Barsoum quarter-point singular edges (`qp_edges`); use smooth curved elements without quarter-point shifts"
                    .into(),
            ));
        }
        if matches!(spec.study.kind.as_str(), "axisymmetric_static" | "axisymmetric_eigenfrequency") && mesh.dim() != 2
        {
            return Err(Error::invalid(format!(
                "the study '{}' needs a 2D mesh (the (r, z) half plane), this one is {}D",
                spec.study.kind,
                mesh.dim()
            )));
        }
        if spec.study.kind == "modes" && mesh.dim() != 2 {
            return Err(Error::invalid(format!(
                "the study 'modes' needs a 2D mesh (the (x, z) cross-section), this one is {}D",
                mesh.dim()
            )));
        }
        Ok(())
    }

    fn sizing(&self, spec: &ProblemSpec, library: Option<&std::sync::Arc<femcore::material::Library>>) -> Sizing {
        use femcore::material::{
            coupled::EPSILON_0, isotropic_stiffness, piezo_e_global, stiffness_global, tensor_global,
        };
        use femcore::meshing::physics_size::{elastic_wavelength, piezo_wave_speed_range};
        let headroom = if spec.study.kind == "driven" { 1.0 } else { 1.5 };
        let empty = Sizing { order: spec.order, headroom, wavelengths: Default::default() };
        let studies = self.studies();
        let Some(sd) = studies.iter().find(|s| {
            matches!(s.kind.as_str(), "eigenfrequency" | "axisymmetric_eigenfrequency" | "modes" | "driven")
                && spec.study.kind == s.kind
        }) else {
            return empty;
        };
        let sp = nyx_physics::decode::Params::new(&spec.study.params, &sd.params);
        let f = if spec.study.kind == "driven" {
            sp.optional_numbers("freqs_hz")
                .ok()
                .flatten()
                .and_then(|fs| fs.into_iter().filter(|f| f.is_finite() && *f > 0.0).reduce(f64::max))
                .or_else(|| sp.number("f_max").ok())
                .unwrap_or(0.0)
        } else {
            sp.number("f_search").unwrap_or(0.0)
        };
        if !(f > 0.0 && f.is_finite()) {
            return empty;
        }
        let Ok((names, m)) = nyx_physics::decode::materials_by_region(spec, library, None, &self.properties()) else {
            return empty;
        };
        let inactive: Vec<String> =
            nyx_physics::decode::Params::new(&spec.params, &self.params()).names("inactive").unwrap_or_default();
        let mut wavelengths = std::collections::BTreeMap::new();
        for (i, region) in names.iter().enumerate() {
            let label = i as i32 + 1;
            if inactive.iter().any(|n| n == region) {
                continue;
            }
            let Some(rho) = m.get(label, "rho").filter(|r| *r > 0.0) else { continue };
            let c = match m
                .aniso
                .get(&label)
                .and_then(|a| a.stiffness.as_ref().map(|s| stiffness_global(s, m.aniso[&label].euler_deg)))
            {
                Some(c) => c,
                None => match (m.get(label, "E"), m.get(label, "nu")) {
                    (Some(e), Some(nu)) if e > 0.0 && nu > -1.0 && nu < 0.5 => isotropic_stiffness(e, nu),
                    _ => continue,
                },
            };
            let lam = if let Some(e_tb) = m.aniso.get(&label).and_then(|a| a.piezo_e.as_ref()) {
                let euler = m.aniso[&label].euler_deg;
                let e_sol = piezo_e_global(e_tb, euler);
                let eps_rel = m
                    .aniso
                    .get(&label)
                    .and_then(|a| a.permittivity.as_ref().map(|t| tensor_global(t, euler)))
                    .unwrap_or_else(|| {
                        let er = m.get(label, "eps_r").unwrap_or(1.0).max(1e-12);
                        [[er, 0.0, 0.0], [0.0, er, 0.0], [0.0, 0.0, er]]
                    });
                let mut eps_abs = [[0.0; 3]; 3];
                for a in 0..3 {
                    for b in 0..3 {
                        eps_abs[a][b] = EPSILON_0 * eps_rel[a][b];
                    }
                }
                let (vs_min, _) = piezo_wave_speed_range(&c, &e_sol, &eps_abs, rho);
                vs_min / f
            } else {
                elastic_wavelength(&c, rho, f)
            };
            wavelengths.insert(region.clone(), lam);
        }
        Sizing { order: spec.order, headroom, wavelengths }
    }

    fn solve(&self, mesh: &Mesh, spec: &ProblemSpec, ctx: &mut Ctx) -> Result<SolveResult, Error> {
        let sanitized = problem::sanitize_spec_for_validate(spec)?;
        validate_spec(self, sanitized.as_ref())?;
        let prepared = ctx.ensure_prepared(mesh);
        self.validate_prepared(spec, &prepared)?;
        let mut problem = decode(spec, ctx)?;
        apply_transferred_inputs_sms(mesh, &mut problem, ctx)?;
        run_prepared(&prepared, &problem, &ctx.progress)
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

/// Solves a typed problem: checks the numbers, assembles natively on `MixedDiscretisation` whenever
/// non-simplex (`Quad`/`Prism`/`Hex`), curved, or static infinite-element cells are present (while
/// preserving the `SimplexMesh` fast path on straight pure-simplex meshes), and appends the stage log.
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
    if problem.order == 0 {
        return Err(Error::invalid("element order must be 1 or 2"));
    }
    if problem.order > 2 {
        let order_u8 = u8::try_from(problem.order).unwrap_or(u8::MAX);
        if prepared.dim() != 3
            || !matches!(problem.study, Study::Eigenfrequency { .. } | Study::Static)
            || !hp_solid::is_supported_hp_order(order_u8)
            || problem.plane == Plane::Generalized
        {
            return Err(Error::Unsupported(format!(
                "sms supports element order > 2 only for 3D eigenfrequency and static studies (orders 3..={}), not order {} on {}D '{}'",
                hp_solid::MAX_SMS_HP_ORDER,
                problem.order,
                prepared.dim(),
                problem.study.kind()
            )));
        }
    }
    if progress.is_cancelled() {
        return Err(Error::Cancelled);
    }
    let mesh = prepared.mesh();
    let mut owned_problem;
    let problem = if problem.temperature_cells.is_none() && problem.has_temp_curves() {
        owned_problem = problem.clone();
        resolve_cell_temperatures_from_inputs(mesh, &mut owned_problem)?;
        &owned_problem
    } else {
        problem
    };
    if mesh_has_qp(mesh) {
        return Err(Error::Unsupported(
            "sms does not support Barsoum quarter-point singular edges (`qp_edges`); use smooth curved elements without quarter-point shifts"
                .into(),
        ));
    }
    problem.check_finite().map_err(Error::NonFinite)?;
    problem.check_study_open_domains()?;
    problem.check_electrical()?;
    problem.check_static_options()?;
    let (mixed, mut result) = {
        let _s =
            progress::stage(format!("solving solid mechanics on a {}D mesh of {} cells", mesh.dim(), mesh.n_cells()));
        let mixed = prepared.check_and_mixed()?;
        problem.check_wafer(mixed.dim).map_err(Error::invalid)?;
        let use_mixed = !mixed.is_pure_simplex() || mixed.has_curved() || problem.has_infinite_elements();
        let map_err = |text: String| kernel_err_for_problem(problem, text);
        let res = if problem.order > 2 {
            if problem.uses_piezoelectric() {
                hp_piezo::solve_piezo_hp(mesh, &mixed, problem).map_err(map_err)?
            } else {
                match problem.study {
                    Study::Eigenfrequency { .. } => {
                        hp_solid::solve_solid_hp_eigenfrequency(mesh, &mixed, problem).map_err(map_err)?
                    }
                    Study::Static => hp_solid::solve_solid_hp_static(mesh, &mixed, problem).map_err(map_err)?,
                    _ => unreachable!("guarded above"),
                }
            }
        } else if matches!(problem.study, Study::AxisymmetricStatic) {
            if mixed.dim != 2 {
                return Err(Error::invalid("the axisymmetric_static study needs a 2D mesh (the (r, z) half plane)"));
            }
            problem.check_axisymmetric()?;
            if use_mixed {
                axisym::solve_axisymmetric_static_mixed(mesh, &mixed, problem).map_err(map_err)?
            } else {
                let d = discretise(mesh)?;
                axisym::solve_axisymmetric_static(&d, problem).map_err(map_err)?
            }
        } else if matches!(problem.study, Study::AxisymmetricEigenfrequency { .. }) {
            if mixed.dim != 2 {
                return Err(Error::invalid("the axisymmetric study needs a 2D mesh (the (r, z) half plane)"));
            }
            problem.check_axisymmetric()?;
            if use_mixed {
                solve_axisymmetric_mixed(mesh, &mixed, problem).map_err(map_err)?
            } else {
                let d = discretise(mesh)?;
                solve_axisymmetric(&d, problem).map_err(map_err)?
            }
        } else if matches!(problem.study, Study::Modes { .. }) {
            if mixed.dim != 2 {
                return Err(Error::invalid("the waveguide modes study needs a 2D mesh (the (x, z) cross-section)"));
            }
            problem.check_modes()?;
            if use_mixed {
                solve_waveguide_modes_mixed(mesh, &mixed, problem).map_err(map_err)?
            } else {
                let d = discretise(mesh)?;
                solve_waveguide_modes(&d, problem).map_err(map_err)?
            }
        } else if matches!(problem.study, Study::Driven { .. }) {
            if use_mixed {
                piezo_driven::solve_piezo_driven_mixed(mesh, &mixed, problem).map_err(map_err)?
            } else {
                let d = discretise(mesh)?;
                piezo_driven::solve_piezo_driven(&d, problem).map_err(map_err)?
            }
        } else if problem.plane == Plane::Generalized && matches!(problem.study, Study::Eigenfrequency { .. }) {
            if mixed.dim != 2 {
                return Err(Error::invalid(
                    "plane = 'generalized' eigenfrequency requires a 2D (x, z) cross-section mesh",
                ));
            }
            if use_mixed {
                cross_section::solve_generalized_eigen_mixed(mesh, &mixed, problem).map_err(map_err)?
            } else {
                let d = discretise(mesh)?;
                cross_section::solve_generalized_eigen(&d, problem).map_err(map_err)?
            }
        } else if problem.uses_piezoelectric() {
            if use_mixed {
                piezo::solve_piezo_mixed(mesh, &mixed, problem).map_err(map_err)?
            } else {
                let d = discretise(mesh)?;
                piezo::solve_piezo(&d, problem).map_err(map_err)?
            }
        } else if use_mixed {
            solve_solid_mixed(mesh, &mixed, problem).map_err(map_err)?
        } else {
            let d = discretise(mesh)?;
            solve_solid(&d, problem).map_err(map_err)?
        };
        (mixed, res)
    };
    check_result_finite_mixed(&result, &mixed)?;
    if !problem.compute_cell_fields {
        for sol in &mut result.solutions {
            sol.cell_fields.clear();
            sol.cell_fields.shrink_to_fit();
        }
    }
    if !problem.uses_piezoelectric()
        && problem.piezoelectric == PiezoMode::Auto
        && problem.materials.has_piezoelectric()
    {
        result.log.push(
            "piezoelectric material constants detected with no electrical boundary conditions under piezoelectric='auto'; running pure elastic solver (set piezoelectric='on' or add electrical BCs to solve coupled (u, phi))"
                .into(),
        );
    }
    result.log.extend(progress.log().into_iter().skip(first_line));
    diag::finalize_sms_result(problem, &mut result);
    nyx_physics::append_permittivity_provenance(
        &problem.permittivity_provenance,
        "sms",
        problem.study.kind(),
        &mut result,
    );
    Ok(result)
}

fn apply_transferred_inputs_sms(mesh: &Mesh, problem: &mut Problem, ctx: &Ctx) -> Result<(), Error> {
    if problem.has_temp_curves() {
        if let Some(tf) = ctx.transferred_inputs.get("temperature") {
            if !tf.is_same_mesh(mesh) {
                let mixed = discretise_mixed(mesh)?;
                let space = femcore::fem_mixed::LagrangeSpace::Order1;
                let sampled = tf.sample_cell_nodes_mixed(&mixed, &problem.domain_names, space)?;
                let stride = mixed.max_lagrange_nloc(space);
                let fallback = problem.uniform_temp_k.or(ctx.temperature).unwrap_or(293.15);
                let nc = mixed.n_cells();
                let mut cells = Vec::with_capacity(nc);
                for ci in 0..nc {
                    let nloc_c = mixed.cell(ci).len();
                    let base = ci * stride;
                    let mut sum = 0.0_f64;
                    let mut cnt = 0usize;
                    for a in 0..nloc_c {
                        if sampled.found[base + a] {
                            let val = sampled.values[base + a];
                            if !val.is_finite() {
                                return Err(Error::NonFinite(
                                    "transferred 'temperature' field for sms contains NaN or infinity".into(),
                                ));
                            }
                            sum += val;
                            cnt += 1;
                        }
                    }
                    cells.push(if cnt > 0 { sum / cnt as f64 } else { fallback });
                }
                problem.temperature_cells = Some(cells);
                return Ok(());
            } else if problem.imported_temp.is_none() {
                problem.imported_temp = Some(tf.values.clone());
            }
        }
    }
    resolve_cell_temperatures_from_inputs(mesh, problem)
}

fn resolve_cell_temperatures_from_inputs(mesh: &Mesh, problem: &mut Problem) -> Result<(), Error> {
    if problem.temperature_cells.is_some() || !problem.has_temp_curves() {
        return Ok(());
    }
    let nc = mesh.n_cells();
    let nodal = problem.imported_temp.as_deref().or(match &problem.thermal {
        Some(ThermalExpansion { source: ThermalSource::Imported(v), .. }) => Some(v.as_slice()),
        _ => None,
    });
    if let Some(vals) = nodal {
        if vals.iter().any(|t| !t.is_finite()) {
            return Err(Error::NonFinite("temperature input field contains NaN or infinity".into()));
        }
        if vals.len() == nc {
            problem.temperature_cells = Some(vals.to_vec());
            return Ok(());
        }
        let mixed = discretise_mixed(mesh)?;
        let fallback = problem.uniform_temp_k.unwrap_or(293.15);
        let mut cells = Vec::with_capacity(nc);
        for ci in 0..nc {
            let cv = mixed.cell(ci);
            let mut sum = 0.0_f64;
            let mut cnt = 0usize;
            for &v in cv {
                if let Some(&t) = vals.get(v as usize) {
                    sum += t;
                    cnt += 1;
                }
            }
            cells.push(if cnt > 0 { sum / cnt as f64 } else { fallback });
        }
        problem.temperature_cells = Some(cells);
        return Ok(());
    }
    if let Some(t_uni) = problem.uniform_temp_k {
        problem.temperature_cells = Some(vec![t_uni; nc]);
    }
    Ok(())
}
