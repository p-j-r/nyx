// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The typed problem of `sms`: what the kernels read. It is decoded from the `ProblemSpec` envelope by `decode` (names and selectors
//! resolved to mesh numbers, parameters with their defaults, the imported temperature taken from `ctx.inputs`), or built directly by
//! code that already has mesh numbers (tests, the legacy window bridge of the engine).

use crate::Sms;
use femcore::material::{Elastic, Viscoelastic};
use femcore::props::{LinearSolver, Materials, Periodic, Pml, PmlCoord, PmlDir, PmlProfile, PmlStabilization};
use nyx_physics::decode::{materials_by_label, resolve_conditions, Params};
use nyx_physics::{Ctx, Error, Physics, ProblemSpec};
use std::collections::BTreeMap;

/// Refuses curved or quarter-point `SimplexMesh` inputs on affine simplex fast paths (`R32`).
pub(crate) fn check_simplex_straight(mesh: &femcore::mesh::SimplexMesh) -> Result<(), String> {
    if mesh.has_curved() || mesh.has_qp() {
        return Err(
            "unsupported: curved or quarter-point SimplexMesh elements are ignored on the affine simplex fast path; solve through nyx_sms::run(&Mesh, ...) or Sms::solve for isoparametric mixed-element assembly"
                .into(),
        );
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Plane {
    Strain,
    Stress,
    /// 2D generalized plane strain (wafer `(x, z)` cross-section, out-of-plane axis `y`): one global out-of-plane normal strain scalar `eps_yy` (result scalar `"eps_z"`) enforcing `int sigma_yy dA = 0`.
    Generalized,
}

/// One component of a boundary traction vector: either a constant value (Pa) or a spatial formula string in `(x, y, z, r)`.
#[derive(Clone, Debug, PartialEq)]
pub enum TractionComp {
    Const(f64),
    Expr(String),
}

/// Compiled boundary traction evaluator for one component (`O4-2`).
#[derive(Clone, Debug)]
pub(crate) enum CompiledTraction {
    Const(f64),
    Tree(femcore::fieldexpr::Tree),
}

impl CompiledTraction {
    #[inline]
    pub(crate) fn is_zero(&self) -> bool {
        matches!(self, Self::Const(v) if *v == 0.0)
    }

    #[inline]
    pub(crate) fn is_expr(&self) -> bool {
        matches!(self, Self::Tree(_))
    }

    #[inline]
    pub(crate) fn eval(&self, x: f64, y: f64, z: f64, r: f64) -> Result<f64, String> {
        match self {
            Self::Const(v) => Ok(*v),
            Self::Tree(tree) => {
                use femcore::linalg::csr::C;
                let leaves = [C::new(x, 0.0), C::new(y, 0.0), C::new(z, 0.0), C::new(r, 0.0)];
                let val = tree.eval(&leaves).re;
                if !val.is_finite() {
                    return Err(format!(
                        "load traction formula evaluated to non-finite value {val} at ({x}, {y}, {z}, r={r})"
                    ));
                }
                Ok(val)
            }
        }
    }
}

struct TractionCoordNames;

impl femcore::formula::Names for TractionCoordNames {
    fn name(&mut self, name: &str) -> Result<Option<femcore::formula::Named>, String> {
        use femcore::fieldexpr::Tree;
        use femcore::formula::Named;
        Ok(match name {
            "x" => Some(Named::Scalar(Tree::Leaf(0))),
            "y" => Some(Named::Scalar(Tree::Leaf(1))),
            "z" => Some(Named::Scalar(Tree::Leaf(2))),
            "r" => Some(Named::Scalar(Tree::Leaf(3))),
            _ => None,
        })
    }

    fn material(&mut self, name: &str) -> Result<femcore::fieldexpr::Tree, String> {
        Err(format!("material('{name}') is not supported in load traction formulas"))
    }

    fn region(&mut self, name: &str) -> Result<femcore::fieldexpr::Tree, String> {
        Err(format!("region('{name}') is not supported in load traction formulas"))
    }

    fn known(&self) -> String {
        "x, y, z, r".into()
    }
}

/// Parses and validates a spatial load traction formula string in `(x, y, z, r)` (`O4-2`).
pub(crate) fn parse_traction_formula(expr: &str) -> Result<femcore::fieldexpr::Tree, String> {
    let mut names = TractionCoordNames;
    let tree = femcore::formula::parse(expr, &mut names)?;
    let real_leaves = [false; 4];
    tree.check(&real_leaves)?;
    if !tree.is_real_valued(&real_leaves) {
        return Err(format!("load traction formula '{expr}' must evaluate to a real value"));
    }
    Ok(tree)
}

/// Mirror symmetry parity across an axis-aligned plane (`x`, `y`, or `z` normal) in solid mechanics (`P8-3`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SymmetryParity {
    /// Symmetric displacement (`u_n = 0`, tangential displacement and shear free).
    Even,
    /// Antisymmetric displacement (`u_t = 0`, normal displacement free).
    Odd,
}

/// Allowed values for `damping` on eigenfrequency / axisymmetric / waveguide mode studies (`P8-5`).
pub const DAMPING_MODE_CHOICES: [&str; 4] = ["auto", "perturbative", "full", "off"];

/// Allowed values for `solver` on eigenfrequency / axisymmetric / waveguide mode studies (`P8-2`).
pub const EIGEN_SOLVER_CHOICES: [&str; 5] = ["auto", "direct", "iterative", "amg_lobpcg", "mixed_fp32"];
pub const MODES_EIGEN_SOLVER_CHOICES: [&str; 7] =
    ["krylov", "contour", "auto", "direct", "iterative", "amg_lobpcg", "mixed_fp32"];

/// Material/viscous damping treatment in `sms` eigenfrequency and mode studies.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DampingMode {
    /// Solve real $N\times N$ + first-order Rayleigh cluster perturbation when lossless/weakly damped (`max(eta_s) < 1e-2`),
    /// falling back to the full complex/QEP solve if any physical mode has `Q < 100`.
    #[default]
    Auto,
    /// Solve the undamped $N\times N$ problem and apply degenerate-cluster Rayleigh damping perturbation.
    Perturbative,
    /// Assemble and solve the full complex / $2N\times 2N$ quadratic damped eigenproblem.
    Full,
    /// Ignore material `loss_factor` / `cryo_qm_floor` / viscosity (while keeping explicit PML / LRB boundaries).
    Off,
}

/// Piezoelectric coupling activation policy in solid mechanics (`sms`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum PiezoMode {
    /// Enable coupled `(u, phi)` assembly automatically when any domain has `[piezoelectric]` data
    /// or when electrical boundary conditions (`ground`, `potential`, etc.) are present.
    #[default]
    Auto,
    /// Force coupled piezoelectric/electro-elastic assembly even with zero coupling tensor (`e = 0`).
    On,
    /// Solve pure mechanical elasticity, ignoring `[piezoelectric]` coupling tensors.
    Off,
}

/// Electrical role of a domain-level metallic `conductor` condition.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum ConductorRole {
    /// Equipotential electrode whose potential floats with net free charge `charge` (0 C in eigenfrequency/driven).
    #[default]
    Floating,
    /// Grounded electrode (`phi = 0 V`).
    Ground,
    /// Fixed-potential electrode (`phi = value`, static only when `value != 0`).
    Fixed,
    /// Multi-port frequency-domain terminal electrode (`driven` study, port voltage excitation).
    Terminal,
}

#[derive(Clone, Debug, PartialEq)]
pub enum BcKind {
    /// per-component constraint (x, y, z, in wafer axes) to the given displacement
    Fixed { fixed: [bool; 3], values: [f64; 3] },
    /// axis-aligned mirror symmetry plane (`even`: `u_n = 0`; `odd`: `u_t = 0`)
    Symmetry { parity: SymmetryParity },
    /// roller support (`u . n = 0`, tangential displacement free; supports axis-aligned and oblique boundaries)
    Roller,
    /// simply-supported / hinged support (`u_t = 0` on the boundary, `u . n = 0` at the boundary centroid node)
    Pinned,
    /// boundary load (force per area), in wafer axes
    Load([f64; 3]),
    /// spatially varying boundary load (force per area) in wafer axes; components may be constants or formulas in `(x, y, z, r)` (`O4-2`)
    LoadExpr([TractionComp; 3]),
    /// absorbing traction for outgoing pressure and shear waves (eigenfrequency/driven studies: complex frequencies, Q, damping)
    LowReflecting,
    /// Grounded electrical boundary (`phi = 0 V`)
    Ground,
    /// Fixed electric potential (`phi = value` in V)
    Potential(f64),
    /// Surface free charge density (`sigma_s` in `C/m^2`, static only when non-zero)
    SurfaceCharge(f64),
    /// Equipotential floating electrode boundary with prescribed net charge `charge` (C, 0 in eigenfrequency/driven)
    FloatingPotential { charge: f64 },
    /// Frequency-domain electrical port terminal (`driven` study)
    Terminal { name: String, z0_ohm: f64 },
    /// Domain-level equipotential metallic body (skipped in electrical `K_{phi phi}` assembly)
    Conductor { role: ConductorRole, value: f64, charge: f64, name: String, z0_ohm: f64 },
}

impl BcKind {
    pub fn name(&self) -> &'static str {
        match self {
            BcKind::Fixed { .. } => "Fixed constraint",
            BcKind::Symmetry { .. } => "Mirror symmetry plane",
            BcKind::Roller => "Roller support",
            BcKind::Pinned => "Pinned support",
            BcKind::Load(_) | BcKind::LoadExpr(_) => "Boundary load",
            BcKind::LowReflecting => "Low-reflecting boundary",
            BcKind::Ground => "Ground",
            BcKind::Potential(_) => "Electric potential",
            BcKind::SurfaceCharge(_) => "Surface charge",
            BcKind::FloatingPotential { .. } => "Floating potential",
            BcKind::Terminal { .. } => "Terminal",
            BcKind::Conductor { .. } => "Conductor",
        }
    }

    /// True if this boundary condition is a constant or spatially varying traction load.
    pub(crate) fn is_load(&self) -> bool {
        matches!(self, BcKind::Load(_) | BcKind::LoadExpr(_))
    }

    /// Compiles constant or formula-expression traction components for assembly (`O4-2`).
    pub(crate) fn compile_load(&self) -> Result<Option<[CompiledTraction; 3]>, String> {
        match self {
            BcKind::Load(t) => {
                Ok(Some([CompiledTraction::Const(t[0]), CompiledTraction::Const(t[1]), CompiledTraction::Const(t[2])]))
            }
            BcKind::LoadExpr(comps) => {
                let mut out =
                    [CompiledTraction::Const(0.0), CompiledTraction::Const(0.0), CompiledTraction::Const(0.0)];
                for (k, c) in comps.iter().enumerate() {
                    out[k] = match c {
                        TractionComp::Const(v) => {
                            if !v.is_finite() {
                                return Err(format!("boundary load traction[{k}] is non-finite ({v})"));
                            }
                            CompiledTraction::Const(*v)
                        }
                        TractionComp::Expr(s) => CompiledTraction::Tree(parse_traction_formula(s)?),
                    };
                }
                Ok(Some(out))
            }
            _ => Ok(None),
        }
    }

    /// True if this boundary condition applies to electrical potential `phi`.
    pub fn is_electrical(&self) -> bool {
        matches!(
            self,
            BcKind::Ground
                | BcKind::Potential(_)
                | BcKind::SurfaceCharge(_)
                | BcKind::FloatingPotential { .. }
                | BcKind::Terminal { .. }
                | BcKind::Conductor { .. }
        )
    }

    /// True if this condition selects volumetric domain labels rather than boundary facets.
    pub fn is_domain_condition(&self) -> bool {
        matches!(self, BcKind::Conductor { .. })
    }
}

/// A condition on boundary numbers of the mesh.
#[derive(Clone, Debug, PartialEq)]
pub struct Bc {
    pub labels: Vec<i32>,
    pub kind: BcKind,
}

/// Real coordinate-stretching profile for static Infinite Elements (`sms::static`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum IeProfile {
    /// Locking-free Astley–Bettess–Zienkiewicz rational mapping `[R_in, R_out) -> [R_in, infinity)`
    /// with clamped `u = 0` outer wall (`u(infinity) = 0`).
    #[default]
    Rational,
    /// Bounded exponential stretching `u_tilde - u_0 = d * (chi^t - 1) / ln(chi)` paired with an
    /// outer 1st-order asymptotic elastic spring Robin boundary condition.
    Exponential,
}

/// Domain configuration for a static Infinite Element (`"infinite_element"` on `sms::static`).
#[derive(Clone, Debug, PartialEq)]
pub struct InfiniteElement {
    /// Underlying coordinate topology (`Cartesian`, `Cylindrical`, `Spherical`), active axes, and bounds.
    pub pml: Pml,
    /// Optional explicit pole distance `d_pole` (m) from the inner IE interface toward the source center;
    /// `None` auto-calibrates from `r_in` or distance from origin to the inner slab interface.
    pub pole_dist: Option<f64>,
    /// Real radial/normal stretching law (`Rational` or `Exponential`).
    pub profile: IeProfile,
    /// Exponential stretch ratio `chi = exp(beta) >= 1.0` (default `30.0`, used when `profile == Exponential`).
    pub decay: f64,
    /// Whether exterior outer termination facets are clamped `u = 0` (`true` by default for `Rational`,
    /// `false` by default for `Exponential` which applies a 1st-order spring Robin boundary condition).
    pub clamp_outer: bool,
}

impl Default for InfiniteElement {
    fn default() -> Self {
        Self { pml: Pml::default(), pole_dist: None, profile: IeProfile::Rational, decay: 30.0, clamp_outer: true }
    }
}

impl InfiniteElement {
    /// True if this Infinite Element domain is active.
    pub fn is_active(&self) -> bool {
        match self.pml.coord {
            PmlCoord::Cartesian => self.pml.x != PmlDir::Off || self.pml.y != PmlDir::Off || self.pml.z != PmlDir::Off,
            // Cylindrical & Spherical IEs can also infer `(r_in, thickness)` from the mesh domain when omitted (`0.0`).
            PmlCoord::Cylindrical { radial_on, axial, .. } => radial_on || axial != PmlDir::Off,
            PmlCoord::Spherical { .. } => true,
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum ThermalSource {
    Uniform(f64),
    /// the temperature at the scalar dofs of the mesh and element order of the solve, exported by a heat-transfer study
    Imported(Vec<f64>),
}

#[derive(Clone, Debug, PartialEq)]
pub struct ThermalExpansion {
    pub source: ThermalSource,
    pub t_ref: f64,
}

/// Allowed values for `Study::Driven` `solver`.
pub const DRIVEN_SOLVER_CHOICES: [&str; 4] = ["auto", "direct", "lblt", "blr"];

/// Allowed values for `Study::Driven` `sweep_mode`.
pub const DRIVEN_SWEEP_MODE_CHOICES: [&str; 4] = ["auto", "prom", "adaptive_aaa", "uniform"];

#[derive(Clone, Debug, PartialEq)]
pub enum Study {
    Static,
    /// axisymmetric static linear elasticity on the `(r, z)` half plane (`mesh x = r >= 0`, `mesh y = z`, `O4-1`)
    AxisymmetricStatic,
    /// eigenfrequencies; `f_search` > 0 finds modes near that frequency (Hz)
    Eigenfrequency {
        n_modes: usize,
        f_search: f64,
    },
    /// vibration modes of a body of revolution on its (r, z) half plane (mesh x = r); the displacement goes as `exp(-j m theta)`
    AxisymmetricEigenfrequency {
        n_modes: usize,
        f_search: f64,
        azimuthal_order: i64,
    },
    /// elastic waveguide modes on the 2D (x, z) cross-section; the displacement goes as `exp(-j q y)`
    Modes {
        n_modes: usize,
        f_search: f64,
        wavevector: f64,
    },
    /// Driven frequency-domain piezoelectric multi-port admittance/impedance/scattering sweep.
    Driven {
        f_min: f64,
        f_max: f64,
        n_points: usize,
        freqs_hz: Option<Vec<f64>>,
        prom_tol: Option<f64>,
        max_hdm_solves: usize,
        strict_prom_tol: bool,
        seed_freqs_hz: Vec<f64>,
        solver: String,
        blr_tol: f64,
        sweep_mode: String,
        aaa_tol: f64,
    },
}

impl Study {
    /// The `study.kind` of the envelope.
    pub fn kind(&self) -> &'static str {
        match self {
            Study::Static => "static",
            Study::AxisymmetricStatic => "axisymmetric_static",
            Study::Eigenfrequency { .. } => "eigenfrequency",
            Study::AxisymmetricEigenfrequency { .. } => "axisymmetric_eigenfrequency",
            Study::Modes { .. } => "modes",
            Study::Driven { .. } => "driven",
        }
    }

    /// Whether the study finds eigenfrequencies (`Eigenfrequency`, `AxisymmetricEigenfrequency` or `Modes`).
    pub fn is_eigen(&self) -> bool {
        matches!(self, Study::Eigenfrequency { .. } | Study::AxisymmetricEigenfrequency { .. } | Study::Modes { .. })
    }

    /// Whether this study is a frequency-domain harmonic driven sweep.
    pub fn is_driven(&self) -> bool {
        matches!(self, Study::Driven { .. })
    }

    /// Reference frequency (Hz) used when evaluating frequency-dependent dielectric loss.
    pub fn reference_freq(&self) -> f64 {
        match *self {
            Study::Static | Study::AxisymmetricStatic => 0.0,
            Study::Eigenfrequency { f_search, .. }
            | Study::AxisymmetricEigenfrequency { f_search, .. }
            | Study::Modes { f_search, .. } => f_search,
            Study::Driven { f_min, f_max, ref freqs_hz, .. } => {
                if let Some(fs) = freqs_hz.as_ref().filter(|v| !v.is_empty()) {
                    0.5 * (fs[0] + fs[fs.len() - 1])
                } else {
                    0.5 * (f_min + f_max)
                }
            }
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct Problem {
    /// element order, 1 or 2
    pub order: usize,
    pub study: Study,
    pub materials: Materials,
    pub bcs: Vec<Bc>,
    pub plane: Plane,
    /// 2D out-of-plane thickness (m)
    pub thickness: f64,
    pub thermal: Option<ThermalExpansion>,
    pub solver: LinearSolver,
    /// domains that do not take part in this physics (for example air): they carry no stiffness or mass and the dofs they alone touch are
    /// held at zero
    pub inactive: Vec<i32>,
    /// optional explicit subset of solid domains carrying displacement DOFs `u` in coupled piezoelectric solves;
    /// domains outside `u_domains` (such as vacuum/air gaps) carry only electric potential `phi`
    pub u_domains: Vec<i32>,
    /// Floquet-periodic boundary pairs (eigenfrequency studies)
    pub periodic: Vec<Periodic>,
    /// Static Infinite Element domains (`sms::static` open-boundary real coordinate stretching)
    pub infinite_elements: BTreeMap<i32, InfiniteElement>,
    /// Coupled piezoelectric activation mode (`Auto`, `On`, or `Off`)
    pub piezoelectric: PiezoMode,
    /// When `true` on `Study::Eigenfrequency`, `Study::AxisymmetricEigenfrequency`, or `Study::Modes`, computes initial static Cauchy stress (from loads,
    /// thermal expansion, prescribed displacements, and `residual_stress`) and solves `(K + K_sigma) phi = omega^2 M phi`.
    pub prestress: bool,
    /// When `true` on `Study::Static`, augments equilibrium with zero-mean translation and rotation Lagrange multipliers
    /// (`int u dV = 0`, `int (x - x_c) x u dV = 0`) so floating bodies solve uniquely without artificial `fixed` clamps (`G4-1`).
    pub rigid_body_removal: bool,
    /// whether field extraction builds un-averaged per-cell `Solution::cell_fields` (`Ctx::compute_cell_fields`, default `true`)
    pub compute_cell_fields: bool,
    /// Canonical domain name per domain label, used for domain-filtered cross-mesh temperature transfer.
    pub domain_names: BTreeMap<i32, String>,
    /// Temperature-dependent elastic stiffness scaling definitions (`[elastic].c_T`) by domain label (`format = 2`),
    /// paired with Bunge Euler angles (deg) for un-double-scaled per-cell evaluation against `temperature_cells`.
    pub stiffness_curves: BTreeMap<i32, (Elastic, [f64; 3])>,
    /// Temperature-dependent viscoelastic viscosity definitions (`[viscoelastic].viscosity_T`) by domain label (`format = 2`),
    /// paired with Bunge Euler angles (deg) for per-cell evaluation against `temperature_cells`.
    pub viscosity_curves: BTreeMap<i32, (Viscoelastic, [f64; 3])>,
    /// Optional uniform temperature (K) from `thermal = "uniform"` or `ctx.temperature`.
    pub uniform_temp_k: Option<f64>,
    /// Optional imported nodal/DOF temperature vector (K) from `ctx.inputs["temperature"]`.
    pub imported_temp: Option<Vec<f64>>,
    /// Per-cell temperature field (K, length `n_cells`) populated from `temperature` inputs or `uniform_temp_k`
    /// when temperature-dependent elastic or viscous curves are active.
    pub temperature_cells: Option<Vec<f64>>,
    /// Material/viscous damping mode for eigenfrequency and mode studies (`Auto`, `Perturbative`, `Full`, `Off`).
    pub damping: DampingMode,
    /// Minimum frequency threshold (Hz) for eigenfrequency / mode filtering (e.g. skipping rigid-body modes).
    pub min_freq_hz: f64,
    /// Optional upper frequency cutoff (Hz) defining `[min_freq_hz, max_freq_hz]` for `modes` window counting / filtering.
    pub max_freq_hz: Option<f64>,
    /// Compute exact Sylvester / physical-skeleton window mode count in `[min_freq_hz, max_freq_hz]` for `modes`
    /// (auto-enabled when `max_freq_hz` is set).
    pub count_modes_in_window: bool,
    /// Eigensolver backend for eigenfrequency / mode studies (`"auto"`, `"krylov"`, `"contour"`, `"direct"`, `"iterative"`, `"amg_lobpcg"`, `"mixed_fp32"`).
    pub eigen_solver: String,
    /// Active permittivity model provenance per library-backed region (`AX-8`).
    pub permittivity_provenance: Vec<nyx_physics::PermittivityChoice>,
}

impl Problem {
    pub fn new(study: Study, order: usize) -> Problem {
        Problem {
            order,
            study,
            materials: Materials::default(),
            bcs: vec![],
            plane: Plane::Strain,
            thickness: 1.0,
            thermal: None,
            solver: LinearSolver::Auto,
            inactive: vec![],
            u_domains: vec![],
            periodic: vec![],
            infinite_elements: BTreeMap::new(),
            piezoelectric: PiezoMode::Auto,
            prestress: false,
            rigid_body_removal: false,
            compute_cell_fields: true,
            domain_names: BTreeMap::new(),
            stiffness_curves: BTreeMap::new(),
            viscosity_curves: BTreeMap::new(),
            uniform_temp_k: None,
            imported_temp: None,
            temperature_cells: None,
            damping: DampingMode::Auto,
            min_freq_hz: 0.0,
            max_freq_hz: None,
            count_modes_in_window: false,
            eigen_solver: "auto".into(),
            permittivity_provenance: Vec::new(),
        }
    }

    /// True if any domain carries a temperature-dependent elastic stiffness curve (`c_T`) or viscosity curve (`viscosity_T`).
    pub fn has_temp_curves(&self) -> bool {
        !self.stiffness_curves.is_empty()
            || !self.viscosity_curves.is_empty()
            || self.materials.aniso.values().any(|a| a.stiffness_t.is_some() || a.viscosity_t.is_some())
    }

    /// Enables or disables linearized prestressed modal analysis (`(K + K_sigma) phi = omega^2 M phi`) on `Study::Eigenfrequency`, `Study::AxisymmetricEigenfrequency`, or `Study::Modes`.
    pub fn with_prestress(mut self, prestress: bool) -> Self {
        self.prestress = prestress;
        self
    }

    /// Enables or disables zero-mean translation and rotation Lagrange-multiplier constraints (`rigid_body_removal`) on `Study::Static`.
    pub fn with_rigid_body_removal(mut self, rigid_body_removal: bool) -> Self {
        self.rigid_body_removal = rigid_body_removal;
        self
    }

    /// True if any domain (or default material) specifies a `residual_stress` tensor or non-zero scalar.
    pub fn has_residual_stress(&self) -> bool {
        self.materials.has_tensor(femcore::props::TensorKind::ResidualStress)
            || self.materials.default.get("residual_stress").is_some_and(|&v| v != 0.0)
            || self.materials.domains.values().any(|m| m.get("residual_stress").is_some_and(|&v| v != 0.0))
    }

    /// True if any domain carries an active static Infinite Element.
    pub fn has_infinite_elements(&self) -> bool {
        self.infinite_elements.values().any(InfiniteElement::is_active)
    }

    /// True if any electrical boundary/domain condition (`ground`, `potential`, `surface_charge`,
    /// `floating_potential`, `conductor`) is present.
    pub fn has_electrical_bcs(&self) -> bool {
        self.bcs.iter().any(|bc| bc.kind.is_electrical())
    }

    /// Domain labels marked as equipotential `conductor` bodies (sorted, unique).
    pub fn conductor_domains(&self) -> Vec<i32> {
        let mut out: Vec<i32> = self
            .bcs
            .iter()
            .filter_map(|bc| match bc.kind {
                BcKind::Conductor { .. } => Some(bc.labels.iter().copied()),
                _ => None,
            })
            .flatten()
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// True when the coupled `(u, phi)` piezoelectric/electro-elastic solver should handle this problem.
    pub fn uses_piezoelectric(&self) -> bool {
        match self.piezoelectric {
            PiezoMode::Off => false,
            PiezoMode::On => true,
            PiezoMode::Auto => self.has_electrical_bcs() || self.study.is_driven(),
        }
    }

    /// Every number the user can type must be finite: NaN or infinity does not stop a factorisation or a Krylov iteration, it flows into
    /// every field. The mesh is checked by `nyx_physics::check_mesh`.
    pub fn check_finite(&self) -> Result<(), String> {
        let m = &self.materials;
        for (name, v) in &m.default {
            if !v.is_finite() {
                return Err(format!(
                    "material property '{name}' (default for all domains) is {v}: it must be a finite number"
                ));
            }
        }
        for (dom, props) in &m.domains {
            for (name, v) in props {
                if !v.is_finite() {
                    return Err(format!(
                        "material property '{name}' of domain {dom} is {v}: it must be a finite number"
                    ));
                }
            }
        }
        for (i, bc) in self.bcs.iter().enumerate() {
            let vals: Vec<f64> = match &bc.kind {
                BcKind::Fixed { values, .. } => values.to_vec(),
                BcKind::Load(f) => f.to_vec(),
                BcKind::LoadExpr(comps) => {
                    let mut v = Vec::new();
                    for (k, c) in comps.iter().enumerate() {
                        match c {
                            TractionComp::Const(x) => v.push(*x),
                            TractionComp::Expr(s) => {
                                parse_traction_formula(s).map_err(|e| {
                                    format!(
                                        "boundary condition {} ({} on boundaries {:?}) traction[{k}]: {e}",
                                        i + 1,
                                        bc.kind.name(),
                                        bc.labels
                                    )
                                })?;
                            }
                        }
                    }
                    v
                }
                BcKind::LowReflecting | BcKind::Ground | BcKind::Symmetry { .. } | BcKind::Roller | BcKind::Pinned => {
                    vec![]
                }
                BcKind::Potential(v) | BcKind::SurfaceCharge(v) | BcKind::FloatingPotential { charge: v } => vec![*v],
                BcKind::Terminal { z0_ohm, .. } => vec![*z0_ohm],
                BcKind::Conductor { value, charge, z0_ohm, .. } => vec![*value, *charge, *z0_ohm],
            };
            if vals.iter().any(|v| !v.is_finite()) {
                return Err(format!(
                    "boundary condition {} ({} on boundaries {:?}) has a NaN or infinite value",
                    i + 1,
                    bc.kind.name(),
                    bc.labels
                ));
            }
        }
        if let Study::Eigenfrequency { f_search, .. }
        | Study::AxisymmetricEigenfrequency { f_search, .. }
        | Study::Modes { f_search, .. } = &self.study
        {
            if !f_search.is_finite() {
                return Err("the study's search frequency is NaN or infinite".into());
            }
        }
        if let Study::Modes { wavevector, .. } = &self.study {
            if !wavevector.is_finite() {
                return Err("the study's longitudinal wavevector is NaN or infinite".into());
            }
        }
        if let Study::Driven { f_min, f_max, freqs_hz, prom_tol, seed_freqs_hz, blr_tol, aaa_tol, .. } = &self.study {
            let bad_scalar = !f_min.is_finite()
                || !f_max.is_finite()
                || !blr_tol.is_finite()
                || !aaa_tol.is_finite()
                || prom_tol.is_some_and(|t| !t.is_finite())
                || freqs_hz.as_ref().is_some_and(|fs| fs.iter().any(|x| !x.is_finite()))
                || seed_freqs_hz.iter().any(|x| !x.is_finite());
            if bad_scalar {
                return Err("the driven study parameters contain a NaN or infinite number".into());
            }
        }
        if !self.thickness.is_finite() {
            return Err("the 2D thickness is NaN or infinite".into());
        }
        if !self.min_freq_hz.is_finite() || self.min_freq_hz < 0.0 {
            return Err("the minimum frequency threshold must be finite and >= 0".into());
        }
        if self.uniform_temp_k.is_some_and(|t| !t.is_finite()) {
            return Err("the uniform temperature is NaN or infinite".into());
        }
        if self.imported_temp.as_ref().is_some_and(|v| v.iter().any(|t| !t.is_finite())) {
            return Err("the imported temperature field contains a NaN or infinite number".into());
        }
        if self.temperature_cells.as_ref().is_some_and(|v| v.iter().any(|t| !t.is_finite())) {
            return Err("the cell temperature field contains a NaN or infinite number".into());
        }
        // everything else (tensors, PML/IE data, thermal expansion, Floquet phases): scan the printed form for the words NaN and inf
        let text =
            format!("{:?} {:?} {:?} {:?} {:?}", m.aniso, m.pml, self.infinite_elements, self.thermal, self.periodic);
        if let Some(at) = femcore::validate::non_finite_token(&text) {
            let from = text[..at].char_indices().rev().nth(70).map_or(0, |(i, _)| i);
            return Err(format!(
                "the problem description contains a NaN or infinite number, near: ...{}",
                &text[from..(at + 5).min(text.len())]
            ));
        }
        Ok(())
    }

    /// Refuses what a wafer-frame 2D problem cannot say: there is no y axis in the plane of a cross-section.
    pub fn check_wafer(&self, dim: usize) -> Result<(), String> {
        if dim == 2 {
            if let Some((d, _)) =
                self.materials.pml.iter().find(|(_, p)| matches!(p.coord, PmlCoord::Cartesian) && p.y != PmlDir::Off)
            {
                return Err(format!(
                    "the perfectly matched layer of domain {d} absorbs along y, which is out of the plane of a 2D cross-section (x-z): use z for the direction of the surface normal"
                ));
            }
            if let Some((d, _)) = self
                .infinite_elements
                .iter()
                .find(|(_, ie)| matches!(ie.pml.coord, PmlCoord::Cartesian) && ie.pml.y != PmlDir::Off)
            {
                return Err(format!(
                    "the infinite_element of domain {d} stretches along y, which is out of the plane of a 2D cross-section (x-z): use z for the direction of the surface normal"
                ));
            }
        }
        Ok(())
    }
}

impl Problem {
    /// Rejects `infinite_element` domains on dynamic eigenfrequency or driven studies.
    pub fn check_study_open_domains(&self) -> Result<(), Error> {
        if (self.study.is_eigen() || self.study.is_driven()) && !self.infinite_elements.is_empty() {
            return Err(Error::invalid(
                "an infinite_element domain is for the static study only (real coordinate stretching reflects propagating waves): use 'pml' for eigenfrequency or driven studies",
            ));
        }
        Ok(())
    }

    /// Validates electrical/piezoelectric settings and boundary/domain conflicts.
    pub fn check_electrical(&self) -> Result<(), Error> {
        if self.piezoelectric == PiezoMode::Off && (self.has_electrical_bcs() || self.study.is_driven()) {
            return Err(Error::invalid(
                "electrical boundary conditions ('ground', 'potential', 'surface_charge', 'floating_potential', 'terminal', 'conductor') and 'driven' studies cannot be used when piezoelectric = 'off'",
            ));
        }
        let eigen = self.study.is_eigen();
        let driven = self.study.is_driven();
        let dynamic = eigen || driven;
        let mut seen_conductors: BTreeMap<i32, (ConductorRole, f64, f64, String, f64)> = BTreeMap::new();
        let mut seen_terminals: Vec<String> = Vec::new();
        for bc in &self.bcs {
            match &bc.kind {
                BcKind::Potential(v) if dynamic && *v != 0.0 => {
                    return Err(Error::invalid(
                        "a dynamic (eigenfrequency or driven) study takes zero bias sources on 'potential': fixed potential must be 0 V (or use 'ground')",
                    ));
                }
                BcKind::SurfaceCharge(q) if dynamic && *q != 0.0 => {
                    return Err(Error::invalid(
                        "a non-zero surface_charge boundary condition belongs to the static study",
                    ));
                }
                BcKind::FloatingPotential { charge } if dynamic && *charge != 0.0 => {
                    return Err(Error::invalid(
                        "a floating_potential with non-zero charge belongs to the static study",
                    ));
                }
                BcKind::Terminal { name, z0_ohm } => {
                    if !driven {
                        return Err(Error::invalid(format!(
                            "terminal '{name}' belongs to the driven study, not to '{}'",
                            self.study.kind()
                        )));
                    }
                    if name.trim().is_empty() {
                        return Err(Error::invalid("terminal requires a non-empty 'name'"));
                    }
                    if !(z0_ohm.is_finite() && *z0_ohm > 0.0) {
                        return Err(Error::invalid(format!("terminal '{name}': Z_0 must be positive (got {z0_ohm})")));
                    }
                    if seen_terminals.iter().any(|t| t == name) {
                        return Err(Error::invalid(format!("duplicate terminal name '{name}'")));
                    }
                    seen_terminals.push(name.clone());
                }
                BcKind::Conductor { role, value, charge, name, z0_ohm } => {
                    if *role == ConductorRole::Terminal {
                        if !driven {
                            return Err(Error::invalid(format!(
                                "conductor role = 'terminal' ('{name}') belongs to the driven study, not to '{}'",
                                self.study.kind()
                            )));
                        }
                        if name.trim().is_empty() {
                            return Err(Error::invalid("conductor with role = 'terminal' requires a non-empty 'name'"));
                        }
                        if !(z0_ohm.is_finite() && *z0_ohm > 0.0) {
                            return Err(Error::invalid(format!(
                                "conductor terminal '{name}': Z_0 must be positive (got {z0_ohm})"
                            )));
                        }
                        if seen_terminals.iter().any(|t| t == name) {
                            return Err(Error::invalid(format!("duplicate terminal name '{name}'")));
                        }
                        seen_terminals.push(name.clone());
                    } else if dynamic {
                        match role {
                            ConductorRole::Fixed if *value != 0.0 => {
                                return Err(Error::invalid(
                                    "a dynamic (eigenfrequency or driven) study takes zero bias sources: conductor fixed potential must be 0 V",
                                ));
                            }
                            ConductorRole::Floating if *charge != 0.0 => {
                                return Err(Error::invalid(
                                    "a conductor with non-zero charge belongs to the static study",
                                ));
                            }
                            _ => {}
                        }
                    }
                    for &dom in &bc.labels {
                        if self.materials.pml.contains_key(&dom) {
                            return Err(Error::invalid(format!(
                                "domain {dom} cannot be both an equipotential 'conductor' and a 'pml'"
                            )));
                        }
                        if self.infinite_elements.contains_key(&dom) {
                            return Err(Error::invalid(format!(
                                "domain {dom} cannot be both an equipotential 'conductor' and an 'infinite_element'"
                            )));
                        }
                        if let Some((r0, v0, c0, n0, z0)) = seen_conductors.get(&dom) {
                            let same = *r0 == *role
                                && (v0 - value).abs() <= 1e-12
                                && (c0 - charge).abs() <= 1e-12
                                && n0 == name
                                && (z0 - z0_ohm).abs() <= 1e-12;
                            if !same {
                                return Err(Error::invalid(format!(
                                    "conflicting 'conductor' conditions assigned to domain {dom}"
                                )));
                            }
                        } else {
                            seen_conductors.insert(dom, (*role, *value, *charge, name.clone(), *z0_ohm));
                        }
                    }
                }
                BcKind::Load(_) | BcKind::LoadExpr(_) if driven => {
                    return Err(Error::invalid("a boundary load belongs to the static study, not to 'driven'"));
                }
                BcKind::Fixed { fixed, values } if driven && (0..3).any(|k| fixed[k] && values[k] != 0.0) => {
                    return Err(Error::invalid(
                        "the driven study takes zero mechanical constraints only: fixed displacement must be 0",
                    ));
                }
                _ => {}
            }
        }
        if driven && seen_terminals.is_empty() {
            return Err(Error::invalid(
                "driven study requires at least one 'terminal' boundary condition or 'conductor' with role = 'terminal'",
            ));
        }
        Ok(())
    }

    /// The rules of the axisymmetric studies (`axisymmetric_static` and `axisymmetric_eigenfrequency`).
    pub fn check_axisymmetric(&self) -> Result<(), Error> {
        self.check_study_open_domains()?;
        match self.study {
            Study::AxisymmetricStatic => {
                if !self.periodic.is_empty() {
                    return Err(Error::invalid(
                        "a Floquet-periodic pair has no meaning in an axisymmetric model (no translation to repeat)",
                    ));
                }
                if !self.materials.pml.is_empty() {
                    return Err(Error::invalid(
                        "a perfectly matched layer is used with eigenfrequency or driven studies, not axisymmetric_static",
                    ));
                }
                if !self.infinite_elements.is_empty() {
                    return Err(Error::Unsupported(
                        "infinite_element domains are not supported in 'axisymmetric_static'".into(),
                    ));
                }
                if self.uses_piezoelectric() {
                    return Err(Error::Unsupported(
                        "piezoelectric coupling is not supported in 'axisymmetric_static'".into(),
                    ));
                }
                for bc in &self.bcs {
                    if matches!(bc.kind, BcKind::LowReflecting) {
                        return Err(Error::invalid(
                            "a low-reflecting boundary is used with eigenfrequency or driven studies, not axisymmetric_static",
                        ));
                    }
                }
                Ok(())
            }
            Study::AxisymmetricEigenfrequency { azimuthal_order, .. } => {
                if !self.periodic.is_empty() {
                    return Err(Error::invalid(
                        "a Floquet-periodic pair has no meaning in an axisymmetric model (no translation to repeat)",
                    ));
                }
                if self.prestress && self.uses_piezoelectric() {
                    return Err(Error::Unsupported(
                        "prestressed axisymmetric_eigenfrequency with piezoelectric coupling is not supported".into(),
                    ));
                }
                for bc in &self.bcs {
                    match &bc.kind {
                        BcKind::Load(_) | BcKind::LoadExpr(_) if !self.prestress => {
                            return Err(Error::invalid("a boundary load belongs to the static study"));
                        }
                        BcKind::Fixed { fixed, values } => {
                            if !self.prestress && (0..3).any(|k| fixed[k] && values[k] != 0.0) {
                                return Err(Error::invalid(
                                    "an eigenfrequency study takes zero constraints only: a fixed displacement must be 0",
                                ));
                            }
                        }
                        BcKind::FloatingPotential { .. } | BcKind::Conductor { role: ConductorRole::Floating, .. }
                            if azimuthal_order != 0 =>
                        {
                            return Err(Error::invalid(
                                "floating equipotential electrodes are only defined for axisymmetric azimuthal order m = 0",
                            ));
                        }
                        BcKind::LowReflecting
                        | BcKind::Load(_)
                        | BcKind::LoadExpr(_)
                        | BcKind::Symmetry { .. }
                        | BcKind::Roller
                        | BcKind::Pinned
                        | BcKind::Ground
                        | BcKind::Potential(_)
                        | BcKind::SurfaceCharge(_)
                        | BcKind::FloatingPotential { .. }
                        | BcKind::Terminal { .. }
                        | BcKind::Conductor { .. } => {}
                    }
                }
                for (d, p) in &self.materials.pml {
                    match p.coord {
                        PmlCoord::Cartesian => {
                            if p.x == PmlDir::Minus {
                                return Err(Error::invalid(format!(
                                    "the perfectly matched layer of domain {d} absorbs towards the axis (x = minus): a layer cannot absorb towards the axis, use plus"
                                )));
                            }
                        }
                        PmlCoord::Spherical { center, r_in, thickness } => {
                            let scale = r_in.abs().max(thickness.abs()).max(1.0);
                            if center[0].abs() > 1e-9 * scale {
                                return Err(Error::invalid(format!(
                                    "axisymmetric spherical PML on domain {d} must have its center on the symmetry axis r = 0 (got r_center = {})",
                                    center[0]
                                )));
                            }
                        }
                        PmlCoord::Cylindrical { center, axis, r_in, r_thickness, .. } => {
                            let scale = r_in.abs().max(r_thickness.abs()).max(1.0);
                            if center[0].abs() > 1e-9 * scale {
                                return Err(Error::invalid(format!(
                                    "axisymmetric cylindrical PML on domain {d} must be centered on the symmetry axis r = 0 (got r_center = {})",
                                    center[0]
                                )));
                            }
                            let ax_xy = axis[0].hypot(axis[1]);
                            let ax_n = (ax_xy * ax_xy + axis[2] * axis[2]).sqrt();
                            if ax_n > 1e-30 && ax_xy > 1e-9 * ax_n {
                                return Err(Error::invalid(format!(
                                    "axisymmetric cylindrical PML on domain {d} must align its axis with z = [0, 0, +-1] (got {axis:?})"
                                )));
                            }
                        }
                    }
                }
                Ok(())
            }
            _ => Ok(()),
        }
    }

    /// The rules of the waveguide modes study: no boundary load unless `prestress = true`, and non-zero wavevector
    /// prestress requires `plane = 'strain'`. Periodic lateral pairs and absorbing layers in `(x, z)` are allowed.
    pub fn check_modes(&self) -> Result<(), Error> {
        self.check_study_open_domains()?;
        self.check_electrical()?;
        if let Some(fmax) = self.max_freq_hz {
            if !fmax.is_finite() || fmax <= 0.0 || fmax < self.min_freq_hz {
                return Err(Error::invalid(format!(
                    "modes: max_freq_hz must be finite, > 0, and >= min_freq_hz ({}) (got {fmax})",
                    self.min_freq_hz
                )));
            }
        }
        if self.count_modes_in_window && self.max_freq_hz.is_none() {
            return Err(Error::invalid("modes: count_modes_in_window = true requires max_freq_hz to be set"));
        }
        let Study::Modes { wavevector, f_search, .. } = self.study else {
            if self.eigen_solver == "contour" {
                return Err(Error::invalid("solver = 'contour' is only supported on sms 'modes'"));
            }
            return Ok(());
        };
        if self.eigen_solver == "contour" && self.max_freq_hz.is_none() && f_search <= 0.0 {
            return Err(Error::invalid("modes: solver = 'contour' requires max_freq_hz or positive f_search"));
        }
        if self.prestress && wavevector != 0.0 && self.plane == Plane::Stress {
            return Err(Error::invalid(
                "prestressed waveguide modes with non-zero wavevector q != 0 require plane = 'strain' (plane stress zeros out-of-plane stress sigma_yy)",
            ));
        }
        for bc in &self.bcs {
            match &bc.kind {
                BcKind::Load(_) | BcKind::LoadExpr(_) if !self.prestress => {
                    return Err(Error::invalid("a boundary load belongs to the static study"));
                }
                BcKind::LowReflecting | BcKind::Load(_) | BcKind::LoadExpr(_) => {}
                BcKind::Fixed { fixed, values } => {
                    if !self.prestress && (0..3).any(|k| fixed[k] && values[k] != 0.0) {
                        return Err(Error::invalid(
                            "an eigenfrequency study takes zero constraints only: a fixed displacement must be 0",
                        ));
                    }
                }
                BcKind::Ground
                | BcKind::Symmetry { .. }
                | BcKind::Roller
                | BcKind::Pinned
                | BcKind::Potential(_)
                | BcKind::SurfaceCharge(_)
                | BcKind::FloatingPotential { .. }
                | BcKind::Terminal { .. }
                | BcKind::Conductor { .. } => {}
            }
        }
        Ok(())
    }

    /// Validates `plane = 'generalized'` (`G5-1`, `F1-2`, `F2-1`) and `rigid_body_removal` (`G4-1`) study/option compatibility.
    pub fn check_static_options(&self) -> Result<(), Error> {
        if self.plane == Plane::Generalized {
            match self.study {
                Study::Static => {
                    if self.has_infinite_elements() {
                        return Err(Error::Unsupported(
                            "plane = 'generalized' with infinite_element domains is not supported".into(),
                        ));
                    }
                    if self.uses_piezoelectric() {
                        return Err(Error::Unsupported(
                            "plane = 'generalized' with piezoelectric coupling on the 'static' study is not supported"
                                .into(),
                        ));
                    }
                }
                Study::Eigenfrequency { .. } | Study::Driven { .. } => {}
                _ => {
                    return Err(Error::invalid(
                        "plane = 'generalized' is only supported on the 2D 'static', 'eigenfrequency', and 'driven' studies",
                    ));
                }
            }
        }
        if self.rigid_body_removal {
            if !matches!(self.study, Study::Static) {
                return Err(Error::invalid("rigid_body_removal is only supported on the 'static' study"));
            }
            if self.has_infinite_elements() {
                return Err(Error::invalid(
                    "rigid_body_removal cannot be used with infinite_element domains (unbounded domain volume)",
                ));
            }
            if self.uses_piezoelectric() {
                return Err(Error::Unsupported(
                    "rigid_body_removal with coupled piezoelectric static solves is not supported".into(),
                ));
            }
        }
        Ok(())
    }
}

fn pml_dir(s: &str) -> PmlDir {
    match s {
        "plus" => PmlDir::Plus,
        "minus" => PmlDir::Minus,
        _ => PmlDir::Off,
    }
}

fn decode_coord_and_bounds(p: &Params, what: &str) -> Result<(PmlCoord, Option<([f64; 3], [f64; 3])>), Error> {
    let blo = p.optional_numbers("bounds_lo")?;
    let bhi = p.optional_numbers("bounds_hi")?;
    let bounds = match (blo, bhi) {
        (None, None) => None,
        (Some(lo), Some(hi)) => {
            if lo.len() != 3 || hi.len() != 3 {
                return Err(Error::invalid(format!(
                    "{what}: 'bounds_lo' and 'bounds_hi' must each have 3 wafer coordinates [x, y, z]"
                )));
            }
            for k in 0..3 {
                if lo[k] > hi[k] {
                    return Err(Error::invalid(format!(
                        "{what}: bounds_lo[{k}] ({}) exceeds bounds_hi[{k}] ({})",
                        lo[k], hi[k]
                    )));
                }
            }
            Some(([lo[0], lo[1], lo[2]], [hi[0], hi[1], hi[2]]))
        }
        _ => {
            return Err(Error::invalid(format!("{what}: both 'bounds_lo' and 'bounds_hi' must be given together")));
        }
    };

    let c_vec = p.vector("center")?;
    let center = [c_vec[0], c_vec[1], c_vec[2]];
    let a_vec = p.vector("axis")?;
    let axis = [a_vec[0], a_vec[1], a_vec[2]];
    let r_in = p.number("r_in")?;
    let thickness = p.number("thickness")?;

    let coord = match p.text("coord")?.as_str() {
        "cartesian" => PmlCoord::Cartesian,
        "cylindrical" => PmlCoord::Cylindrical {
            center,
            axis,
            r_in,
            r_thickness: thickness,
            radial_on: p.boolean("radial_on")?,
            axial: pml_dir(&p.text("axial")?),
            z_in: p.number("z_in")?,
            z_thickness: p.number("z_thickness")?,
        },
        "spherical" => PmlCoord::Spherical { center, r_in, thickness },
        other => return Err(Error::invalid(format!("{what}: unsupported coordinate system '{other}'"))),
    };
    Ok((coord, bounds))
}

/// Parses `"load"` boundary condition JSON parameters into `BcKind::Load` or `BcKind::LoadExpr` (`O4-2`).
pub(crate) fn parse_load_params_json(params: &serde_json::Value) -> Result<BcKind, Error> {
    if params.is_null() {
        return Ok(BcKind::Load([0.0, 0.0, 0.0]));
    }
    let obj = params.as_object().ok_or_else(|| Error::invalid("condition 'load': parameters must be an object"))?;
    for k in obj.keys() {
        if k != "traction" {
            return Err(Error::invalid(format!("unknown parameter '{k}'")));
        }
    }
    let Some(tv) = obj.get("traction").filter(|v| !v.is_null()) else {
        return Ok(BcKind::Load([0.0, 0.0, 0.0]));
    };
    let arr = tv.as_array().ok_or_else(|| Error::invalid("parameter 'traction' must be a 3-element vector"))?;
    if arr.len() != 3 {
        return Err(Error::invalid(format!(
            "parameter 'traction' expects 3 components [fx, fy, fz], got {}",
            arr.len()
        )));
    }
    let mut comps = [TractionComp::Const(0.0), TractionComp::Const(0.0), TractionComp::Const(0.0)];
    let mut all_const = [0.0_f64; 3];
    let mut has_expr = false;
    for (i, item) in arr.iter().enumerate() {
        if let Some(val) = item.as_f64() {
            if !val.is_finite() {
                return Err(Error::invalid(format!("parameter 'traction[{i}]' must be finite (got {val})")));
            }
            comps[i] = TractionComp::Const(val);
            all_const[i] = val;
        } else if let Some(expr) = item.as_str() {
            parse_traction_formula(expr)
                .map_err(|e| Error::invalid(format!("parameter 'traction[{i}]' formula '{expr}': {e}")))?;
            comps[i] = TractionComp::Expr(expr.to_owned());
            has_expr = true;
        } else {
            return Err(Error::invalid(format!(
                "parameter 'traction[{i}]' must be a number or formula string in (x, y, z, r)"
            )));
        }
    }
    Ok(if has_expr { BcKind::LoadExpr(comps) } else { BcKind::Load(all_const) })
}

/// Resolves an optional `"z0_ohm"` alias on `"terminal"` or `"conductor"` JSON parameters (`PCBF-7`).
///
/// Validates positivity/finiteness when supplied, overrides omitted or default `50.0` `Z_0`, and
/// refuses mismatched custom `Z_0 != 50.0`.
fn resolve_z0_ohm_from_json(params: &serde_json::Value, kind: &str) -> Result<Option<f64>, Error> {
    let Some(obj) = params.as_object() else {
        return Ok(None);
    };
    let Some(z0_alias_raw) = obj.get("z0_ohm").filter(|v| !v.is_null()) else {
        return Ok(None);
    };
    let Some(z0_ohm) = z0_alias_raw.as_f64().filter(|v| v.is_finite() && *v > 0.0) else {
        return Err(Error::invalid(format!(
            "condition '{kind}': parameter 'z0_ohm' must be a positive finite number, got {z0_alias_raw}"
        )));
    };
    if let Some(z0_raw) = obj.get("Z_0").filter(|v| !v.is_null()) {
        let Some(z0) = z0_raw.as_f64().filter(|v| v.is_finite() && *v > 0.0) else {
            return Err(Error::invalid(format!(
                "condition '{kind}': parameter 'Z_0' must be a positive finite number, got {z0_raw}"
            )));
        };
        let is_default_z0 = (z0 - 50.0).abs() <= 1e-12;
        if !is_default_z0 && (z0 - z0_ohm).abs() > 1e-12 {
            return Err(Error::invalid(format!(
                "condition '{kind}': conflicting 'Z_0' ({z0}) and 'z0_ohm' ({z0_ohm}); omit one or match them"
            )));
        }
    }
    Ok(Some(z0_ohm))
}

fn decode_terminal_z0_ohm(raw_params: &serde_json::Value, p: &Params, kind: &str) -> Result<f64, Error> {
    let val = match resolve_z0_ohm_from_json(raw_params, kind)? {
        Some(v) => v,
        None => p.number("Z_0")?,
    };
    if !val.is_finite() || val <= 0.0 {
        return Err(Error::invalid(format!(
            "condition '{kind}': reference impedance must be positive and finite, got {val}"
        )));
    }
    Ok(val)
}

/// Validates `"load"` formula strings and `"z0_ohm"` impedance aliases in a `ProblemSpec`, normalizing them
/// in a cloned spec so `nyx_physics::validate_spec` checks the canonical descriptor schema (`O4-2`, `PCBF-7`).
pub(crate) fn sanitize_spec_for_validate<'a>(
    spec: &'a ProblemSpec,
) -> Result<std::borrow::Cow<'a, ProblemSpec>, Error> {
    let mut cloned: Option<ProblemSpec> = None;
    for (idx, bc) in spec.bcs.iter().enumerate() {
        if bc.kind == "load" {
            parse_load_params_json(&bc.params)?;
            if let Some(arr) = bc.params.get("traction").and_then(|v| v.as_array()) {
                if arr.iter().any(|item| item.is_string()) {
                    let s = cloned.get_or_insert_with(|| spec.clone());
                    if let Some(target_arr) = s.bcs[idx].params.get_mut("traction").and_then(|v| v.as_array_mut()) {
                        for item in target_arr.iter_mut() {
                            if item.is_string() {
                                *item = serde_json::json!(0.0);
                            }
                        }
                    }
                }
            }
        } else if matches!(bc.kind.as_str(), "terminal" | "conductor")
            && bc.params.as_object().is_some_and(|m| m.contains_key("z0_ohm"))
        {
            let z0_opt = resolve_z0_ohm_from_json(&bc.params, &bc.kind)?;
            let s = cloned.get_or_insert_with(|| spec.clone());
            if let Some(map) = s.bcs[idx].params.as_object_mut() {
                map.remove("z0_ohm");
                if let Some(z0) = z0_opt {
                    map.insert("Z_0".into(), serde_json::json!(z0));
                }
            }
        }
    }
    Ok(match cloned {
        Some(s) => std::borrow::Cow::Owned(s),
        None => std::borrow::Cow::Borrowed(spec),
    })
}

/// Reads the envelope. The structural checks against the descriptors (`validate_spec`) are the engine's job; this resolves names and
/// selectors with `ctx.resolver`, takes the imported temperature from `ctx.inputs` and refuses combinations that need the study (a
/// perfectly matched layer in a static study, or an infinite element in a dynamic study).
pub fn decode(spec: &ProblemSpec, ctx: &Ctx) -> Result<Problem, Error> {
    let sms = Sms;
    let studies = sms.studies();
    let sd = studies
        .iter()
        .find(|s| s.kind == spec.study.kind)
        .ok_or_else(|| Error::Unsupported(format!("sms has no study '{}'", spec.study.kind)))?;
    let sp = Params::new(&spec.study.params, &sd.params);
    let study = match sd.kind.as_str() {
        "static" => Study::Static,
        "axisymmetric_static" => Study::AxisymmetricStatic,
        "eigenfrequency" => {
            Study::Eigenfrequency { n_modes: sp.integer("n_modes")?.max(0) as usize, f_search: sp.number("f_search")? }
        }
        "axisymmetric_eigenfrequency" => Study::AxisymmetricEigenfrequency {
            n_modes: sp.integer("n_modes")?.max(0) as usize,
            f_search: sp.number("f_search")?,
            azimuthal_order: sp.integer("azimuthal_order")?,
        },
        "modes" => Study::Modes {
            n_modes: sp.integer("n_modes")?.max(0) as usize,
            f_search: sp.number("f_search")?,
            wavevector: sp.number("wavevector")?,
        },
        "driven" => {
            let freqs_hz = sp.optional_numbers("freqs_hz")?;
            let (f_min, f_max, n_points) = if let Some(ref fs) = freqs_hz {
                for &f in fs {
                    if !(f > 0.0 && f.is_finite()) {
                        return Err(Error::invalid(format!(
                            "driven study requires all entries of 'freqs_hz' to be positive finite numbers (got {f})"
                        )));
                    }
                }
                if fs.windows(2).any(|w| w[1] < w[0]) {
                    return Err(Error::invalid("driven study requires 'freqs_hz' to be monotonically ascending"));
                }
                (fs[0], fs[fs.len() - 1], fs.len())
            } else {
                if !sp.has("f_min") || !sp.has("f_max") {
                    return Err(Error::invalid(
                        "driven study requires either non-empty 'freqs_hz' or both 'f_min' and 'f_max'",
                    ));
                }
                let f_min = sp.number("f_min")?;
                let f_max = sp.number("f_max")?;
                if !(f_min > 0.0 && f_max >= f_min) {
                    return Err(Error::invalid(format!(
                        "driven study requires 0 < f_min <= f_max (got f_min = {f_min}, f_max = {f_max})"
                    )));
                }
                let n_points = sp.integer("n_points")?.max(1) as usize;
                (f_min, f_max, n_points)
            };
            let prom_tol = sp.optional_number("prom_tol")?.filter(|&t| t > 0.0);
            let max_hdm_raw = sp.integer("max_hdm_solves")?;
            if !(1..=64).contains(&max_hdm_raw) {
                return Err(Error::invalid(format!(
                    "driven study requires 1 <= max_hdm_solves <= 64 (got {max_hdm_raw})"
                )));
            }
            let max_hdm_solves = max_hdm_raw as usize;
            let strict_prom_tol = sp.boolean("strict_prom_tol")?;
            let seed_freqs_hz = sp.numbers("seed_freqs_hz")?;
            for &sf in &seed_freqs_hz {
                if !(sf > 0.0 && sf.is_finite()) {
                    return Err(Error::invalid(format!(
                        "driven study requires all entries of 'seed_freqs_hz' to be positive finite numbers (got {sf})"
                    )));
                }
            }
            let solver = sp.text("solver")?;
            if !DRIVEN_SOLVER_CHOICES.contains(&solver.as_str()) {
                return Err(Error::invalid(format!(
                    "driven study: unknown solver '{solver}' (expected one of {DRIVEN_SOLVER_CHOICES:?})"
                )));
            }
            let blr_tol = sp.number("blr_tol")?;
            if !blr_tol.is_finite() || blr_tol < 0.0 {
                return Err(Error::invalid(format!("driven study requires finite blr_tol >= 0 (got {blr_tol})")));
            }
            let sweep_mode = sp.text("sweep_mode")?;
            if !DRIVEN_SWEEP_MODE_CHOICES.contains(&sweep_mode.as_str()) {
                return Err(Error::invalid(format!(
                    "driven study: unknown sweep_mode '{sweep_mode}' (expected one of {DRIVEN_SWEEP_MODE_CHOICES:?})"
                )));
            }
            let aaa_tol = sp.number("aaa_tol")?;
            if !aaa_tol.is_finite() || aaa_tol <= 0.0 {
                return Err(Error::invalid(format!("driven study requires finite aaa_tol > 0 (got {aaa_tol})")));
            }
            Study::Driven {
                f_min,
                f_max,
                n_points,
                freqs_hz,
                prom_tol,
                max_hdm_solves,
                strict_prom_tol,
                seed_freqs_hz,
                solver,
                blr_tol,
                sweep_mode,
                aaa_tol,
            }
        }
        other => return Err(Error::Unsupported(format!("sms has no study '{other}'"))),
    };
    let eigen = study.is_eigen();
    let driven = study.is_driven();
    let prestress = if matches!(sd.kind.as_str(), "eigenfrequency" | "axisymmetric_eigenfrequency" | "modes") {
        sp.boolean("prestress")?
    } else {
        false
    };
    let rigid_body_removal = if sd.kind == "static" { sp.boolean("rigid_body_removal")? } else { false };
    let (damping, min_freq_hz, max_freq_hz, count_modes_in_window, eigen_solver) =
        if matches!(sd.kind.as_str(), "eigenfrequency" | "axisymmetric_eigenfrequency" | "modes") {
            let dmp = match sp.text("damping")?.as_str() {
                "auto" => DampingMode::Auto,
                "perturbative" => DampingMode::Perturbative,
                "full" => DampingMode::Full,
                "off" => DampingMode::Off,
                other => {
                    return Err(Error::invalid(format!(
                        "{}: unknown damping mode '{other}' (expected one of {DAMPING_MODE_CHOICES:?})",
                        sd.kind
                    )));
                }
            };
            let min_f = sp.number("min_freq_hz")?;
            if !min_f.is_finite() || min_f < 0.0 {
                return Err(Error::invalid(format!("{}: min_freq_hz must be finite and >= 0 (got {min_f})", sd.kind)));
            }
            let max_f = if sd.kind == "modes" && sp.has("max_freq_hz") {
                let v = sp.number("max_freq_hz")?;
                if !v.is_finite() || v <= 0.0 || v < min_f {
                    return Err(Error::invalid(format!(
                        "modes: max_freq_hz must be finite, > 0, and >= min_freq_hz ({min_f}) (got {v})"
                    )));
                }
                Some(v)
            } else {
                None
            };
            let count_win = if sd.kind == "modes" {
                if sp.has("count_modes_in_window") {
                    sp.boolean("count_modes_in_window")?
                } else {
                    max_f.is_some()
                }
            } else {
                false
            };
            let es = sp.text("solver")?;
            let allowed = if sd.kind == "modes" { &MODES_EIGEN_SOLVER_CHOICES[..] } else { &EIGEN_SOLVER_CHOICES[..] };
            if !allowed.contains(&es.as_str()) {
                return Err(Error::invalid(format!(
                    "{}: unknown solver '{es}' (expected one of {allowed:?})",
                    sd.kind
                )));
            }
            (dmp, min_f, max_f, count_win, es)
        } else {
            (DampingMode::Auto, 0.0, None, false, "auto".into())
        };
    let params = sms.params();
    let pp = Params::new(&spec.params, &params);
    let plane = match pp.text("plane")?.as_str() {
        "strain" | "" => Plane::Strain,
        "stress" => Plane::Stress,
        "generalized" => Plane::Generalized,
        other => {
            return Err(Error::invalid(format!(
                "unknown plane assumption '{other}' (expected 'strain', 'stress', or 'generalized')"
            )));
        }
    };
    let thermal = match pp.text("thermal")?.as_str() {
        "uniform" => Some(ThermalExpansion {
            source: ThermalSource::Uniform(pp.number("temperature")?),
            t_ref: pp.number("t_ref")?,
        }),
        "imported" => {
            let t = ctx.inputs.get("temperature").ok_or_else(|| {
                Error::invalid("thermal expansion 'imported' needs a temperature exported by another physics (dfs.T), none was given")
            })?;
            Some(ThermalExpansion { source: ThermalSource::Imported(t.clone()), t_ref: pp.number("t_ref")? })
        }
        _ => None,
    };
    let mut inactive = vec![];
    for region in pp.names("inactive")? {
        inactive.extend(ctx.resolver.domains(&region)?);
    }
    inactive.sort_unstable();
    inactive.dedup();
    let mut u_domains = vec![];
    for region in pp.names("u_domains")? {
        u_domains.extend(ctx.resolver.domains(&region)?);
    }
    u_domains.sort_unstable();
    u_domains.dedup();
    let f_ref = study.reference_freq();
    let mut ctx_eff = Ctx::new(ctx.resolver);
    ctx_eff.library = ctx.library.clone();
    ctx_eff.wavelength = ctx.wavelength;
    ctx_eff.frequency = ctx.frequency.or_else(|| (f_ref > 0.0 && f_ref.is_finite()).then_some(f_ref));
    ctx_eff.temperature = ctx.temperature;
    ctx_eff.inputs = ctx.inputs.clone();
    ctx_eff.progress = ctx.progress.clone();
    let mut materials = materials_by_label(spec, &ctx_eff, &sms.properties())?;
    let permittivity_provenance = nyx_physics::describe_permittivity_choices(spec, &ctx_eff, &sms.properties());
    let mut domain_names = BTreeMap::new();
    let mut stiffness_curves = BTreeMap::new();
    let mut viscosity_curves = BTreeMap::new();
    for (region, assign) in &spec.materials {
        let labels = ctx.resolver.domains(region)?;
        for &l in &labels {
            domain_names.insert(l, region.clone());
        }
        let overrides = assign.inline_overrides();
        if let (Some((name, euler)), Some(lib)) = (assign.library_ref(), ctx.library.as_ref()) {
            if let Ok(mat) = lib.require(name) {
                if !overrides.is_some_and(|o| o.contains_key("E") || o.contains_key("nu")) {
                    if let Some(ref el) = mat.elastic {
                        if el.c_t.is_some() {
                            for &l in &labels {
                                stiffness_curves.insert(l, (el.clone(), euler));
                            }
                        }
                    }
                }
                if !overrides.is_some_and(|o| o.contains_key("eta")) {
                    if let Some(ref ve) = mat.viscoelastic {
                        if ve.viscosity_t.is_some() {
                            for &l in &labels {
                                viscosity_curves.insert(l, (ve.clone(), euler));
                            }
                        }
                    }
                }
            }
        }
    }
    let uniform_temp_k = match &thermal {
        Some(ThermalExpansion { source: ThermalSource::Uniform(t), .. }) => Some(*t),
        _ => ctx.temperature,
    };
    let imported_temp = ctx.inputs.get("temperature").cloned();
    let kinds = sms.bc_kinds();
    let mut bcs = vec![];
    let mut periodic = vec![];
    let mut infinite_elements = BTreeMap::new();
    for r in resolve_conditions(&spec.bcs, &kinds, &ctx_eff)? {
        let d = kinds
            .iter()
            .find(|k| k.kind == r.kind)
            .ok_or_else(|| Error::Unsupported(format!("sms has no condition '{}'", r.kind)))?;
        let p = Params::new(&r.params, &d.params);
        let only_dynamic = |what: &str| -> Result<(), Error> {
            if eigen || driven {
                Ok(())
            } else {
                Err(Error::invalid(format!("{what} is used with eigenfrequency or driven studies, not static")))
            }
        };
        match r.kind.as_str() {
            "fixed" => {
                let mut fixed = [false; 3];
                let mut values = [0.0; 3];
                for (k, name) in ["ux", "uy", "uz"].iter().enumerate() {
                    if p.has(name) {
                        fixed[k] = true;
                        values[k] = p.number(name)?;
                    }
                }
                if !fixed.iter().any(|&f| f) {
                    fixed = [true; 3];
                }
                bcs.push(Bc { labels: r.labels, kind: BcKind::Fixed { fixed, values } });
            }
            "symmetry" => {
                let parity = match p.text("parity")?.as_str() {
                    "even" | "" => SymmetryParity::Even,
                    "odd" => SymmetryParity::Odd,
                    other => {
                        return Err(Error::invalid(format!(
                            "condition 'symmetry': unknown parity '{other}' (expected 'even' or 'odd')"
                        )));
                    }
                };
                bcs.push(Bc { labels: r.labels, kind: BcKind::Symmetry { parity } });
            }
            "roller" => {
                bcs.push(Bc { labels: r.labels, kind: BcKind::Roller });
            }
            "pinned" => {
                bcs.push(Bc { labels: r.labels, kind: BcKind::Pinned });
            }
            "load" => {
                if !(matches!(study, Study::Static | Study::AxisymmetricStatic) || prestress) {
                    return Err(Error::invalid("a boundary load belongs to the static study"));
                }
                bcs.push(Bc { labels: r.labels, kind: parse_load_params_json(&r.params)? });
            }
            "low_reflecting" => {
                only_dynamic("a low-reflecting boundary")?;
                bcs.push(Bc { labels: r.labels, kind: BcKind::LowReflecting });
            }
            "pml" => {
                only_dynamic("a perfectly matched layer")?;
                let (coord, bounds) = decode_coord_and_bounds(&p, "condition 'pml'")?;
                let profile = match p.text("profile")?.as_str() {
                    "rational" => PmlProfile::Rational { curvature: p.number("curvature")? },
                    _ => PmlProfile::KappaPolynomial { kappa_max: p.number("kappa_max")? },
                };
                let stabilization = match p.text("stabilization")?.as_str() {
                    "off" => PmlStabilization::Off,
                    "mpml" => PmlStabilization::Mpml { ratio: p.number("mpml_ratio")? },
                    "adiabatic" => PmlStabilization::Adiabatic { eta_max: p.number("adiabatic_eta")? },
                    _ => PmlStabilization::Auto,
                };
                let pml = Pml {
                    x: pml_dir(&p.text("x")?),
                    y: pml_dir(&p.text("y")?),
                    z: pml_dir(&p.text("z")?),
                    strength: p.number("strength")?,
                    order: p.number("order")?,
                    re: p.number("re")?,
                    coord,
                    bounds,
                    profile,
                    auto_scale: p.boolean("auto_scale")?,
                    target_reflection: p.number("target_reflection")?,
                    stabilization,
                    clamp_outer: p.boolean("clamp_outer")?,
                    ..Default::default()
                };
                for l in r.labels {
                    materials.pml.insert(l, pml.clone());
                }
            }
            "infinite_element" => {
                if eigen || driven {
                    return Err(Error::invalid(
                        "an infinite_element domain is for the static study only (real coordinate stretching reflects propagating waves): use 'pml' for eigenfrequency or driven studies",
                    ));
                }
                let (coord, bounds) = decode_coord_and_bounds(&p, "condition 'infinite_element'")?;
                let profile = match p.text("profile")?.as_str() {
                    "exponential" => IeProfile::Exponential,
                    _ => IeProfile::Rational,
                };
                let pole_dist = p.optional_number("pole_dist")?.filter(|&v| v > 0.0);
                let clamp_outer =
                    if p.has("clamp_outer") { p.boolean("clamp_outer")? } else { profile == IeProfile::Rational };
                let pml = Pml {
                    x: pml_dir(&p.text("x")?),
                    y: pml_dir(&p.text("y")?),
                    z: pml_dir(&p.text("z")?),
                    coord,
                    bounds,
                    clamp_outer,
                    ..Default::default()
                };
                let ie = InfiniteElement { pml, pole_dist, profile, decay: p.number("decay")?, clamp_outer };
                if !ie.is_active() {
                    return Err(Error::invalid(
                        "condition 'infinite_element' has no active stretching direction (set x/y/z for cartesian, or coord = cylindrical / spherical)",
                    ));
                }
                for l in r.labels {
                    infinite_elements.insert(l, ie.clone());
                }
            }
            "periodic" => {
                only_dynamic("a Floquet-periodic pair")?;
                let dest_name = p.text("dest")?;
                let dest = ctx_eff.resolver.boundaries(&dest_name)?;
                if dest.is_empty() {
                    return Err(Error::invalid(format!("periodic pair: destination '{dest_name}' selects nothing")));
                }
                periodic.push(Periodic { source: r.labels, dest, phase: p.number("phase")? });
            }
            "ground" => bcs.push(Bc { labels: r.labels, kind: BcKind::Ground }),
            "potential" => bcs.push(Bc { labels: r.labels, kind: BcKind::Potential(p.number("value")?) }),
            "surface_charge" => bcs.push(Bc { labels: r.labels, kind: BcKind::SurfaceCharge(p.number("density")?) }),
            "floating_potential" => {
                bcs.push(Bc { labels: r.labels, kind: BcKind::FloatingPotential { charge: p.number("charge")? } })
            }
            "terminal" => {
                bcs.push(Bc {
                    labels: r.labels,
                    kind: BcKind::Terminal {
                        name: p.text("name")?,
                        z0_ohm: decode_terminal_z0_ohm(&r.params, &p, "terminal")?,
                    },
                });
            }
            "conductor" => {
                let role = match p.text("role")?.as_str() {
                    "ground" => ConductorRole::Ground,
                    "fixed" => ConductorRole::Fixed,
                    "terminal" => ConductorRole::Terminal,
                    _ => ConductorRole::Floating,
                };
                bcs.push(Bc {
                    labels: r.labels,
                    kind: BcKind::Conductor {
                        role,
                        value: p.number("value")?,
                        charge: p.number("charge")?,
                        name: p.text("name")?,
                        z0_ohm: decode_terminal_z0_ohm(&r.params, &p, "conductor")?,
                    },
                });
            }
            other => return Err(Error::Unsupported(format!("sms has no condition '{other}'"))),
        }
    }
    let piezoelectric = match pp.text("piezoelectric")?.as_str() {
        "on" => PiezoMode::On,
        "off" => PiezoMode::Off,
        _ => PiezoMode::Auto,
    };
    let solver = match pp.text("solver")?.as_str() {
        "direct" => LinearSolver::Direct,
        "iterative" => LinearSolver::Iterative,
        _ => LinearSolver::Auto,
    };
    let problem = Problem {
        order: spec.order as usize,
        study,
        materials,
        bcs,
        plane,
        thickness: pp.number("thickness")?,
        thermal,
        solver,
        inactive,
        u_domains,
        periodic,
        infinite_elements,
        piezoelectric,
        prestress,
        rigid_body_removal,
        compute_cell_fields: ctx.compute_cell_fields,
        domain_names,
        stiffness_curves,
        viscosity_curves,
        uniform_temp_k,
        imported_temp,
        temperature_cells: None,
        damping,
        min_freq_hz,
        max_freq_hz,
        count_modes_in_window,
        eigen_solver,
        permittivity_provenance,
    };
    problem.check_study_open_domains()?;
    problem.check_electrical()?;
    problem.check_axisymmetric()?;
    problem.check_modes()?;
    problem.check_static_options()?;
    Ok(problem)
}

#[cfg(test)]
mod tests {
    use super::*;
    use nyx_physics::{validate_spec, BcSpec, LabelResolver, MaterialAssign, StudySpec};
    use serde_json::json;

    struct DummyResolver;
    impl LabelResolver for DummyResolver {
        fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
            match region {
                "piezo" => Ok(vec![1]),
                "elec" => Ok(vec![2]),
                other => Err(Error::invalid(format!("unknown domain '{other}'"))),
            }
        }
        fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error> {
            match selector {
                "port1" => Ok(vec![10]),
                other => Err(Error::invalid(format!("unknown boundary '{other}'"))),
            }
        }
    }

    fn base_driven_spec(bcs: Vec<BcSpec>) -> ProblemSpec {
        let mut mat = BTreeMap::new();
        mat.insert("E".into(), 1.0e11);
        mat.insert("nu".into(), 0.3);
        mat.insert("rho".into(), 3000.0);
        mat.insert("eps_r".into(), 10.0);
        let mut spec = ProblemSpec::new("sms", 2, "driven");
        spec.study = StudySpec { kind: "driven".into(), params: json!({ "f_min": 1.0e9, "f_max": 2.0e9 }) };
        spec.materials.insert("piezo".into(), MaterialAssign::Props(mat.clone()));
        spec.materials.insert("elec".into(), MaterialAssign::Props(mat));
        spec.bcs = bcs;
        spec
    }

    #[test]
    fn z0_ohm_alias_works_on_terminal_and_conductor_with_validate_and_decode() {
        let spec = base_driven_spec(vec![
            BcSpec { on: "port1".into(), kind: "terminal".into(), params: json!({ "name": "P1", "z0_ohm": 75.0 }) },
            BcSpec {
                on: "elec".into(),
                kind: "conductor".into(),
                params: json!({ "role": "terminal", "name": "P2", "Z_0": 50.0, "z0_ohm": 100.0 }),
            },
        ]);

        // Sanitization translates z0_ohm -> Z_0 so descriptor validate_spec succeeds.
        let sanitized = sanitize_spec_for_validate(&spec).unwrap();
        validate_spec(&Sms, &sanitized).unwrap();
        assert_eq!(sanitized.bcs[0].params["Z_0"], json!(75.0));
        assert!(sanitized.bcs[0].params.get("z0_ohm").is_none());
        assert_eq!(sanitized.bcs[1].params["Z_0"], json!(100.0));

        // Direct decode also honors z0_ohm (including overriding default Z_0 = 50.0).
        let ctx = Ctx::new(&DummyResolver);
        let prob = decode(&spec, &ctx).unwrap();
        assert!(
            matches!(prob.bcs[0].kind, BcKind::Terminal { ref name, z0_ohm } if name == "P1" && (z0_ohm - 75.0).abs() < 1e-12)
        );
        assert!(matches!(
            prob.bcs[1].kind,
            BcKind::Conductor { role: ConductorRole::Terminal, ref name, z0_ohm, .. }
                if name == "P2" && (z0_ohm - 100.0).abs() < 1e-12
        ));
    }

    #[test]
    fn z0_ohm_rejects_non_positive_and_conflicting_z0() {
        let resolver = DummyResolver;
        let ctx = Ctx::new(&resolver);

        for bad in [json!(0.0), json!(-50.0), json!("50")] {
            let spec = base_driven_spec(vec![BcSpec {
                on: "port1".into(),
                kind: "terminal".into(),
                params: json!({ "name": "P1", "z0_ohm": bad }),
            }]);
            assert!(sanitize_spec_for_validate(&spec).is_err());
            assert!(decode(&spec, &ctx).is_err());
        }

        // Conflicting customized Z_0 (!= 50.0) and z0_ohm must fail.
        let conflict = base_driven_spec(vec![BcSpec {
            on: "elec".into(),
            kind: "conductor".into(),
            params: json!({ "role": "terminal", "name": "P2", "Z_0": 75.0, "z0_ohm": 100.0 }),
        }]);
        assert!(sanitize_spec_for_validate(&conflict).is_err());
        assert!(decode(&conflict, &ctx).is_err());
    }
}
