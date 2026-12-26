// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The project: what is saved. A geometry (a `geom` feature list), the mesh settings, one problem (`ProblemSpec` envelope) per physics the
//! project loads, and which physics is active. It is plain serde data; `to_json` writes it with sorted keys so the same project is the same
//! text (and hash) in every build. The project, its feature list and each of its problems carry a `format` key (first value 1, ADR 63); a file
//! of another format, or without the key, is refused with a plain message (there is no migration code).

pub use femcore::meshing::request::PmlModeRequest;
pub use geom::model::Axis as SweepAxis;
use geom::model::FeatureList;
use nyx_physics::{canonical_json, Error, ProblemSpec, Registry};
use serde::{Deserialize, Serialize};

fn is_auto_pml_mode(m: &PmlModeRequest) -> bool {
    *m == PmlModeRequest::Auto
}
fn default_true() -> bool {
    true
}
fn is_true(b: &bool) -> bool {
    *b
}

/// One layer of a model swept along y into a 3D mesh (the 2D cross-section is extruded with `n` cells across `thickness`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SweepLayer {
    pub thickness: f64,
    pub n: usize,
    /// added to the domain numbers of this layer's cells
    #[serde(default)]
    pub domain_offset: i32,
    /// name of a region of the 2D model: every cell of this layer belongs to that region (a cladding layer above or below a patterned
    /// slab); the offset is then not used
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fill: Option<String>,
    /// optional per-layer region remap (`source_region_name -> target_region_name` in this layer)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub regions: Option<std::collections::BTreeMap<String, String>>,
}

/// How the geometry is meshed.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MeshSettings {
    /// global element size in metres
    pub h: f64,
    /// sweep the 2D cross-section or 3D model along `sweep_axis` through these layers (3D mesh)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sweep: Option<Vec<SweepLayer>>,
    /// axis along which `sweep` extrudes a 2D or 3D model (`X`, `Y`, or `Z`; absent: `Y`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sweep_axis: Option<SweepAxis>,
    /// adaptive meshing: the factor on the sizes the model asks for (smaller is finer); `None` is the simple mesher
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub adapt_scale: Option<f64>,
    /// size the mesh from the physics (points per wavelength by element order, shorter in high-index or slow-wave regions): the engine asks
    /// every physics of the project for its `Sizing` and the mesher resolves the waves (`femcore::meshing::request`, ADR 50, 54)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub physics_sizing: bool,
    /// points per shortest wavelength when `physics_sizing` is on; absent: `12 / order` (12 for order 1, 6 for order 2, 4 for order 3, 3 for order 4, 2 for order 6, 1.5 for order 8)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub points_per_wavelength: Option<f64>,
    /// how absorbing layers of the model are meshed (`"auto"` [default], `"structured"`, or `"inline"`)
    #[serde(default, skip_serializing_if = "is_auto_pml_mode")]
    pub pml_mode: PmlModeRequest,
    /// legacy boolean alias (`true` -> `Structured`, `false` -> `Inline` when `pml_mode == Auto`) kept for backward compatibility
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub structured_pml: Option<bool>,
    /// largest distance of a chord from a curved edge or face in metres; absent: h / 50
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_dev: Option<f64>,
    /// 3D: give the cells on a curved surface or fitted sheet arc rim quadratic (isoparametric) geometry (`CurvedTet`, ADR 82, AF-5)
    /// instead of a polyhedron; used by `ems`, `dfs`, and `sheet3d`
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub curved: bool,
    /// Optional high-order geometric polynomial order (`1..=8`); when `None` and `curved` is true, automatically matches the highest physics order `>= 3` on the project (otherwise keeps legacy `order <= 2` curving)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub geom_order: Option<u8>,
    /// 3D sheet stack (`sheet3d`): target minimum number of 2D triangles across narrow coplanar gaps between conductor sheets; `None` uses
    /// only `h` and explicit `add_size` rules
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_cells: Option<f64>,
    /// 3D sheet stack (`sheet3d`): progressively coarsen the 2D sheet triangulation away from the conductor plane along `z` via crack-free
    /// pure-tetrahedral transition slabs (default `false`)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub z_coarsen: bool,
    /// adaptive / AMR metric gradation slope (`> 0`); `None` uses `0.4`
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub adapt_grade: Option<f64>,
    /// adaptive / AMR cell cap (`>= 1`); `None` uses `2_000_000`
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub adapt_max_cells: Option<usize>,
    /// maximum number of cells allowed before aborting meshing; absent: disabled (or `2_000_000` for adaptive meshing)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_cells: Option<usize>,
    /// 3D sheet stack (`sheet3d`): floor on initial vertical z-slab thickness near sheet planes in metres
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dz_min: Option<f64>,
    /// 3D sheet stack (`sheet3d`): maximum total number of horizontal z-slabs across active stack layers
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_z_slabs: Option<usize>,
    /// 3D sheet stack (`sheet3d`): geometric growth ratio for z-slab thickness away from sheet planes (default `1.35`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z_growth_ratio: Option<f64>,
    /// 2D Ruppert refinement: cap on additional Steiner vertices as a multiple of initial vertices
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_steiner_multiplier: Option<usize>,
    /// fail meshing if 2D Ruppert refinement terminates early or drops unhealed collinear sliver triangles (default `true`)
    #[serde(default = "default_true", skip_serializing_if = "is_true")]
    pub strict_mesh: bool,
    /// 3D sheet stack (`sheet3d`): edge singularity enrichment (`"none"` or `"quarter_point"`); `None` uses study defaults
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub singular_edges: Option<String>,
    /// 3D sheet stack (`sheet3d`): Barsoum quarter-point mid-edge parameter `xi_QP` in `[0.25, 0.50]`; `None` uses `0.25`
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quarter_point_xi: Option<f64>,
    /// 3D sheet stack (`sheet3d`): radical Morrison-Lewis corner grading toward sharp 2D sheet corners (default `false`)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub corner_grading: bool,
    /// 2D-to-3D swept meshes: geometric edge/interface slab grading with variable-order `hp` material+halo orders for `order >= 3` `ems::cavity` solves (default `false`)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub edge_grading: bool,
    /// target discretization tolerance used to certify error bounds (e.g. Prager–Synge `flux_bounds`) when no `convergence_check` ran
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target_tol: Option<f64>,
    /// number of goal-oriented AMR passes for `ems::cavity` or `sms` studies (`None` or `1` disables outer AMR loop)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub adapt_passes: Option<usize>,
    /// relative convergence tolerance between consecutive outer AMR passes for `ems::cavity` / `sms`
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub adapt_rel_tol: Option<f64>,
    /// cell growth factor per outer AMR pass for `ems::cavity` / `sms` (`> 1.0`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub adapt_growth: Option<f64>,
    /// retain transient cellwise `ElectroAmrData` / `CellErrorIndicator` data on `SolveResult` instead of stripping them after solve
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub retain_amr_data: bool,
    /// goal functional for Dual-Weighted Residual (DWR) AMR (`auto`, `q_factor`, `eigenfrequency`, `s21`, `compliance`, `energy`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub adapt_goal: Option<String>,
    /// mesh only the regions named here (region names or `name*` patterns of the geometry, ADR 135): the cells of the other regions are
    /// dropped after meshing, the labels and names of the model are kept, so a physics can mesh its own subset (the solid regions and their
    /// absorbing layers of a solid-mechanics problem) and still exchange fields by canonical region name. `None` meshes every region
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub active_domains: Option<Vec<String>>,
    /// regions intentionally excluded from `active_domains` without raising `unintentional_inactive_hole`
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub exclude_domains: Vec<String>,
    /// opt-in to allow material assignments on regions outside `active_domains`
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub allow_inactive_materials: bool,
    /// opt-in to allow topological holes when `active_domains` excludes interior/prefix-matched regions
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub allow_inactive_holes: bool,
    /// 3D boundary-layer inflation: global number of prism layers (`>= 1`) applied to exterior boundaries
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boundary_layers: Option<usize>,
    /// 3D boundary-layer inflation: first prism layer thickness in metres (`> 0`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_layer: Option<f64>,
    /// 3D boundary-layer inflation: layer thickness geometric growth ratio (`>= 1.0`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth_ratio: Option<f64>,
}

impl Default for MeshSettings {
    fn default() -> Self {
        MeshSettings {
            h: 1e-7,
            sweep: None,
            sweep_axis: None,
            adapt_scale: None,
            physics_sizing: false,
            points_per_wavelength: None,
            pml_mode: PmlModeRequest::Auto,
            structured_pml: None,
            max_dev: None,
            curved: false,
            geom_order: None,
            gap_cells: None,
            z_coarsen: false,
            adapt_grade: None,
            adapt_max_cells: None,
            max_cells: None,
            dz_min: None,
            max_z_slabs: None,
            z_growth_ratio: None,
            max_steiner_multiplier: None,
            strict_mesh: true,
            singular_edges: None,
            quarter_point_xi: None,
            corner_grading: false,
            edge_grading: false,
            target_tol: None,
            adapt_passes: None,
            adapt_rel_tol: None,
            adapt_growth: None,
            retain_amr_data: false,
            adapt_goal: None,
            active_domains: None,
            exclude_domains: Vec::new(),
            allow_inactive_materials: false,
            allow_inactive_holes: false,
            boundary_layers: None,
            first_layer: None,
            growth_ratio: None,
        }
    }
}

impl MeshSettings {
    /// Resolves effective [`SweepAxis`], defaulting to [`SweepAxis::Y`] when `sweep_axis` is `None`.
    pub fn resolved_sweep_axis(&self) -> SweepAxis {
        self.sweep_axis.unwrap_or(SweepAxis::Y)
    }

    /// Resolves effective [`PmlModeRequest`], honoring legacy `structured_pml: Some(true | false)`
    /// when `pml_mode` was left at its default `Auto`.
    pub fn resolved_pml_mode(&self) -> PmlModeRequest {
        match (self.pml_mode, self.structured_pml) {
            (PmlModeRequest::Auto, Some(true)) => PmlModeRequest::Structured,
            (PmlModeRequest::Auto, Some(false)) => PmlModeRequest::Inline,
            (mode, _) => mode,
        }
    }
}

/// The file format of a project (ADR 63).
pub const PROJECT_FORMAT: u32 = 1;

/// The checks of mesh settings that need no mesh, in plain words.
fn check_mesh_settings(s: &MeshSettings) -> Result<(), String> {
    if !(s.h > 0.0 && s.h.is_finite()) {
        return Err("the element size must be a positive finite number".into());
    }
    if s.gap_cells.is_some_and(|gc| !(gc > 0.0 && gc.is_finite())) {
        return Err("`gap_cells` must be a positive finite number".into());
    }
    if s.max_cells.is_some_and(|mc| mc < 1) {
        return Err("`max_cells` must be an integer >= 1".into());
    }
    if s.dz_min.is_some_and(|dz| !(dz > 0.0 && dz.is_finite())) {
        return Err("`dz_min` must be a positive finite number".into());
    }
    if s.max_z_slabs.is_some_and(|ms| ms < 1) {
        return Err("`max_z_slabs` must be an integer >= 1".into());
    }
    if s.z_growth_ratio.is_some_and(|zr| !(zr > 1.0 && zr.is_finite())) {
        return Err("`z_growth_ratio` must be a finite number strictly greater than 1.0".into());
    }
    if s.boundary_layers.is_some_and(|bl| bl < 1) {
        return Err("`boundary_layers` must be an integer >= 1".into());
    }
    if s.first_layer.is_some_and(|fl| !(fl > 0.0 && fl.is_finite())) {
        return Err("`first_layer` must be a positive finite number".into());
    }
    if s.growth_ratio.is_some_and(|gr| !(gr >= 1.0 && gr.is_finite())) {
        return Err("`growth_ratio` must be a finite number >= 1.0".into());
    }
    if s.geom_order.is_some_and(|g| !(1..=8).contains(&g)) {
        return Err("`geom_order` must be an integer in 1..=8".into());
    }
    if let Some(a) = &s.active_domains {
        if a.is_empty() || a.iter().any(|n| n.trim().is_empty()) {
            return Err("`active_domains` must name at least one region, and no empty name".into());
        }
    }
    Ok(())
}

fn current_format() -> u32 {
    PROJECT_FORMAT
}

fn default_coupled_max_iters() -> usize {
    25
}
fn default_coupled_rtol() -> f64 {
    1e-6
}
fn default_anderson_m() -> usize {
    5
}
fn default_source_scale() -> f64 {
    1.0
}
fn is_one_f64(v: &f64) -> bool {
    (*v - 1.0).abs() <= f64::EPSILON
}
fn default_mode_one() -> usize {
    1
}
fn default_scattering() -> String {
    "backward".to_string()
}
fn is_backward_scattering(s: &str) -> bool {
    s.eq_ignore_ascii_case("backward")
}

/// Optional Brillouin phonon-heating coupling inside [`CoupledLoopConfig`] (`ems + sms <-> dfs`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BrillouinLoopConfig {
    /// Optical pump power $P_p$ ($\text{W}$, default `0.0`).
    #[serde(default)]
    pub pump_power_w: f64,
    /// Optical Stokes (or anti-Stokes) power $P_s$ ($\text{W}$, default `0.0`).
    #[serde(default)]
    pub stokes_power_w: f64,
    /// 1-based optical pump mode index in `ems` solutions (default `1`).
    #[serde(default = "default_mode_one")]
    pub optical_mode: usize,
    /// Optional 1-based optical Stokes mode index in `ems` solutions (defaults to `optical_mode`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stokes_mode: Option<usize>,
    /// 1-based mechanical mode index in `sms` solutions (default `1`).
    #[serde(default = "default_mode_one")]
    pub mechanical_mode: usize,
    /// Scattering propagation alignment: `"forward"` (FSBS) or `"backward"` (BSBS, default).
    #[serde(default = "default_scattering", skip_serializing_if = "is_backward_scattering")]
    pub scattering: String,
    /// Optional out-of-plane waveguide interaction length $L$ ($\text{m}$) for 2D planar depletion cap.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub length_m: Option<f64>,
    /// Optional explicit total mechanical quality factor $Q_m$ override (never silent `1000.0`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub q_mech_override: Option<f64>,
    /// Optional explicit local viscous heating fraction $f_{\text{visc}} \in [0, 1]$ override.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub f_visc_override: Option<f64>,
    /// When `true`, evaluates coherent anti-Stokes phonon annihilation (cooling), clamped by $n_{\text{mech}} \ge 0$.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub anti_stokes: bool,
    /// Track pump and mechanical eigenmode indices across thermal iterations via modal field overlap (default `true`).
    #[serde(default = "default_true", skip_serializing_if = "is_true")]
    pub track_mode: bool,
    /// Optional separate Stokes optical `ProblemSpec` solved inside the coupled loop alongside the pump `ems` problem.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stokes_problem: Option<Box<ProblemSpec>>,
    /// When `true` and `sms` runs a waveguide `modes` study, dynamically recompute `sms` `wavevector` from solved optical modes on every iteration.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub update_wavevector: bool,
    /// Optional explicit optical intensity decay linewidth $\kappa_{\text{opt}} / (2\pi)$ ($\text{Hz}$) forwarded to Brillouin heating.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub kappa_opt_hz: Option<f64>,
}

impl Default for BrillouinLoopConfig {
    fn default() -> Self {
        Self {
            pump_power_w: 0.0,
            stokes_power_w: 0.0,
            optical_mode: 1,
            stokes_mode: None,
            mechanical_mode: 1,
            scattering: default_scattering(),
            length_m: None,
            q_mech_override: None,
            f_visc_override: None,
            anti_stokes: false,
            track_mode: true,
            stokes_problem: None,
            update_wavevector: false,
            kappa_opt_hz: None,
        }
    }
}

pub(crate) fn validate_brillouin_loop_config(b: &BrillouinLoopConfig) -> Result<(), Error> {
    if !(b.pump_power_w >= 0.0 && b.pump_power_w.is_finite()) {
        return Err(Error::invalid("`coupled_loop.brillouin.pump_power_w` must be finite and >= 0"));
    }
    if !(b.stokes_power_w >= 0.0 && b.stokes_power_w.is_finite()) {
        return Err(Error::invalid("`coupled_loop.brillouin.stokes_power_w` must be finite and >= 0"));
    }
    if b.optical_mode < 1 {
        return Err(Error::invalid("`coupled_loop.brillouin.optical_mode` must be a 1-based integer >= 1"));
    }
    if b.stokes_mode.is_some_and(|m| m < 1) {
        return Err(Error::invalid("`coupled_loop.brillouin.stokes_mode` must be a 1-based integer >= 1"));
    }
    if b.mechanical_mode < 1 {
        return Err(Error::invalid("`coupled_loop.brillouin.mechanical_mode` must be a 1-based integer >= 1"));
    }
    let s = b.scattering.trim().to_ascii_lowercase();
    if !matches!(s.as_str(), "forward" | "fwd" | "fsbs" | "backward" | "bwd" | "bsbs") {
        return Err(Error::invalid(format!(
            "`coupled_loop.brillouin.scattering` must be 'forward' or 'backward' (got '{}')",
            b.scattering
        )));
    }
    if b.length_m.is_some_and(|l| !(l > 0.0 && l.is_finite())) {
        return Err(Error::invalid("`coupled_loop.brillouin.length_m` must be a positive finite number"));
    }
    if b.q_mech_override.is_some_and(|q| !(q > 0.0 && q.is_finite())) {
        return Err(Error::invalid("`coupled_loop.brillouin.q_mech_override` must be a positive finite number"));
    }
    if b.f_visc_override.is_some_and(|f| !(0.0..=1.0).contains(&f) || !f.is_finite()) {
        return Err(Error::invalid("`coupled_loop.brillouin.f_visc_override` must be in [0, 1]"));
    }
    if b.kappa_opt_hz.is_some_and(|k| !(k > 0.0 && k.is_finite())) {
        return Err(Error::invalid("`coupled_loop.brillouin.kappa_opt_hz` must be a positive finite number"));
    }
    if let Some(ref sp) = b.stokes_problem {
        if sp.physics != "ems" {
            return Err(Error::invalid(format!(
                "`coupled_loop.brillouin.stokes_problem.physics` must be \"ems\" (got '{}')",
                sp.physics
            )));
        }
    }
    Ok(())
}

pub(crate) fn validate_coupled_loop_config(registry: &Registry, cfg: &CoupledLoopConfig) -> Result<(), Error> {
    if cfg.max_iters < 1 {
        return Err(Error::invalid("`coupled_loop.max_iters` must be an integer >= 1"));
    }
    if !(cfg.rtol > 0.0 && cfg.rtol.is_finite()) {
        return Err(Error::invalid("`coupled_loop.rtol` must be a positive finite number"));
    }
    if cfg.anderson_m > 64 {
        return Err(Error::invalid("`coupled_loop.anderson_m` must be <= 64"));
    }
    if !(cfg.source_scale >= 0.0 && cfg.source_scale.is_finite()) {
        return Err(Error::invalid("`coupled_loop.source_scale` must be a non-negative finite number"));
    }
    if let Some(beta) = cfg.picard_damping {
        if !(beta > 0.0 && beta <= 1.0 && beta.is_finite()) {
            return Err(Error::invalid("`coupled_loop.picard_damping` must be a finite number in (0, 1]"));
        }
    }
    if let Some(aux) = &cfg.auxiliary {
        let p = crate::physics_for(registry, &aux.physics)?;
        nyx_physics::validate_spec(p, aux)?;
    }
    if let Some(b) = &cfg.brillouin {
        validate_brillouin_loop_config(b)?;
        if let Some(ref sp) = b.stokes_problem {
            let p = crate::physics_for(registry, &sp.physics)?;
            nyx_physics::validate_spec(p, sp)?;
        }
    }
    Ok(())
}

/// Explicit opt-in configuration for two-way Anderson-accelerated self-consistent coupled loops
/// (photothermal `ems <-> dfs`, electrothermal `dfs::conduction <-> dfs::heat_stationary`, or
/// Brillouin-thermal `{ems, sms} <-> dfs::heat_stationary`, ADR 139, ADR 156).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CoupledLoopConfig {
    /// Maximum outer Anderson/Picard iterations (`>= 1`, default `25`).
    #[serde(default = "default_coupled_max_iters")]
    pub max_iters: usize,
    /// Relative $L_\infty$ temperature convergence tolerance `||T^{k+1} - T^k||_inf / max(1, ||T^k||_inf) <= rtol` (default `1e-6`).
    #[serde(default = "default_coupled_rtol")]
    pub rtol: f64,
    /// Anderson type-II history depth `m` (`0` = plain Picard, default `5`).
    #[serde(default = "default_anderson_m")]
    pub anderson_m: usize,
    /// Optional auxiliary source problem (e.g. `dfs` `conduction` paired with `Project`'s `dfs` `heat_stationary`
    /// for intra-physics electrothermal `V <-> T` coupling within a single `Project`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub auxiliary: Option<ProblemSpec>,
    /// Optional multiplier applied to exported `"heat_source"` (`Q_opt` or `Q_joule`) before thermal assembly (default `1.0`).
    #[serde(default = "default_source_scale", skip_serializing_if = "is_one_f64")]
    pub source_scale: f64,
    /// Optional damping factor $\beta \in (0, 1]$ for automatic damped-Picard fallback when Anderson stalls (default `None` -> `0.5`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub picard_damping: Option<f64>,
    /// Optional Brillouin phonon-heating coupling configuration (`ems + sms <-> dfs`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub brillouin: Option<BrillouinLoopConfig>,
}

impl Default for CoupledLoopConfig {
    fn default() -> Self {
        Self {
            max_iters: default_coupled_max_iters(),
            rtol: default_coupled_rtol(),
            anderson_m: default_anderson_m(),
            auxiliary: None,
            source_scale: 1.0,
            picard_damping: None,
            brillouin: None,
        }
    }
}

impl CoupledLoopConfig {
    pub fn new(max_iters: usize, rtol: f64, anderson_m: usize) -> Self {
        Self { max_iters, rtol, anderson_m, auxiliary: None, source_scale: 1.0, picard_damping: None, brillouin: None }
    }
}

/// Policy controlling HDF5 field persistence into `<workspace>/workflows/<slug>/blobs/<rid>.h5`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum StoreFieldsPolicy {
    /// Write zero HDF5 files (metadata and scalars only in `runs.jsonl`).
    None,
    /// Write `blobs/<rid>.h5` at `@fields_saved = 0` without `/mesh` or field datasets.
    Scalars,
    /// Write self-contained `blobs/<rid>.h5` with mesh and fields (subject to any persistence filters).
    Fields,
}

impl StoreFieldsPolicy {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Scalars => "scalars",
            Self::Fields => "fields",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "none" => Some(Self::None),
            "scalars" => Some(Self::Scalars),
            "fields" => Some(Self::Fields),
            _ => None,
        }
    }
}

/// Action taken when workspace disk usage meets or exceeds `max_workspace_gb`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum QuotaPolicy {
    /// Downgrade persisted HDF5 output to `"scalars"`/`"none"` and emit a `quota_exceeded` warning.
    #[default]
    Downgrade,
    /// Refuse further heavy writes with a quota error.
    Error,
}

impl QuotaPolicy {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Downgrade => "downgrade",
            Self::Error => "error",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "downgrade" => Some(Self::Downgrade),
            "error" => Some(Self::Error),
            _ => None,
        }
    }

    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }
}

/// Project-level output persistence, filtering, retention, and workspace quota settings (`set_output`).
/// Omitted from project JSON when equal to `Default` for clean contract compatibility.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct ProjectOutputConfig {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub store_fields: Option<StoreFieldsPolicy>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub store_field_names: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub store_field_domains: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub exclude_pml_fields: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub keep_fields_last: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub keep_fields_best_k: Option<(String, usize)>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_workspace_gb: Option<f64>,
    #[serde(default, skip_serializing_if = "QuotaPolicy::is_default")]
    pub quota_policy: QuotaPolicy,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub verbose_log: bool,
}

impl ProjectOutputConfig {
    pub fn is_default(&self) -> bool {
        *self == Self::default()
    }

    pub fn has_persistence_mask(&self) -> bool {
        self.store_field_names.is_some() || self.store_field_domains.is_some() || self.exclude_pml_fields
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Project {
    /// the file format, `1` (ADR 63)
    #[serde(default = "current_format")]
    pub format: u32,
    pub title: String,
    pub geometry: FeatureList,
    pub mesh: MeshSettings,
    /// mesh settings of a physics that is meshed on its own (per-physics meshing, ADR 135), by physics code; a physics not listed uses
    /// `mesh`. Fields between physics on different meshes are transferred by canonical region name (`femcore::transfer`)
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub mesh_by_physics: std::collections::BTreeMap<String, MeshSettings>,
    /// one problem per physics the project loads (one to three)
    #[serde(default)]
    pub physics: Vec<ProblemSpec>,
    /// the code of the physics shown first and solved by default
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub active: Option<String>,
    /// materials the project carries, by name, as TOML text (ADR 29); a problem names these or the library's. They may `extends` a library material
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub materials: std::collections::BTreeMap<String, String>,
    /// when true, out-of-range material temperature evaluations refuse the solve instead of clamping and emitting a warning
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub strict_material_range: bool,
    /// optional explicit opt-in configuration for two-way self-consistent Anderson coupled loops (`ems <-> dfs` or `conduction <-> heat`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub coupled_loop: Option<CoupledLoopConfig>,
    /// when true, marks an in-memory scratch project that suppresses automatic workspace creation (`auto_store`)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub ephemeral: bool,
    /// content-addressed watertight CAD surface PLC assets keyed by BLAKE3 digest (`b3:...`) referenced by `Op::ImportPlc`
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub plc_assets: std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
    /// persistence, filtering, retention, and quota settings configured via `set_output`
    #[serde(default, skip_serializing_if = "ProjectOutputConfig::is_default")]
    pub output: ProjectOutputConfig,
}

impl Project {
    /// An empty project: no features, no physics.
    pub fn new(title: &str, dim: u8) -> Project {
        Project {
            format: PROJECT_FORMAT,
            title: title.into(),
            geometry: FeatureList::new(dim),
            mesh: MeshSettings::default(),
            mesh_by_physics: Default::default(),
            physics: vec![],
            active: None,
            materials: Default::default(),
            strict_material_range: false,
            coupled_loop: None,
            ephemeral: false,
            plc_assets: Default::default(),
            output: ProjectOutputConfig::default(),
        }
    }

    /// The mesh settings `physics` is meshed with: its own entry of `mesh_by_physics`, else the project's `mesh`.
    pub fn mesh_for(&self, physics: &str) -> &MeshSettings {
        self.mesh_by_physics.get(physics).unwrap_or(&self.mesh)
    }

    /// Whether `physics` is meshed with settings other than the project's `mesh`.
    pub fn has_own_mesh(&self, physics: &str) -> bool {
        self.mesh_by_physics.get(physics).is_some_and(|s| *s != self.mesh)
    }

    pub fn spec(&self, physics: &str) -> Option<&ProblemSpec> {
        self.physics.iter().find(|s| s.physics == physics)
    }

    pub fn spec_mut(&mut self, physics: &str) -> Option<&mut ProblemSpec> {
        self.physics.iter_mut().find(|s| s.physics == physics)
    }

    /// The spec of a physics the project must have, with the list of those it has in the message when it has not.
    pub fn need_spec(&mut self, physics: &str) -> Result<&mut ProblemSpec, Error> {
        let have = self.physics.iter().map(|s| s.physics.clone()).collect::<Vec<_>>().join(", ");
        self.spec_mut(physics).ok_or_else(|| {
            Error::invalid(format!(
                "the project has no physics '{physics}' (it has: {}); add it first",
                if have.is_empty() { "none" } else { &have }
            ))
        })
    }

    /// The codes to solve when none is named: the active physics, else all of them.
    pub fn default_targets(&self) -> Vec<String> {
        match &self.active {
            Some(a) => vec![a.clone()],
            None => self.physics.iter().map(|s| s.physics.clone()).collect(),
        }
    }

    /// The project as JSON text with sorted keys.
    pub fn to_json(&self) -> String {
        let v = serde_json::to_value(self).expect("a Project serialises");
        serde_json::to_string_pretty(&canonical_json(&v)).expect("a Value prints")
    }

    /// Reads a project file. The `format` key must be present (in the project, the feature list and every problem) and supported: a file of
    /// the layout before the key existed, or of a newer one, is refused (ADR 63), not converted.
    pub fn from_json(text: &str) -> Result<Project, Error> {
        let text = text.strip_prefix('\u{feff}').unwrap_or(text);
        let v: serde_json::Value =
            serde_json::from_str(text).map_err(|e| Error::invalid(format!("not a nyx project: {e}")))?;
        let need = |what: &str, x: &serde_json::Value| -> Result<(), Error> {
            if x.get("format").is_none() {
                return Err(Error::invalid(format!(
                    "not a nyx project of the current layout: {what} has no \"format\" key (this program reads format {PROJECT_FORMAT}; older files are not converted)"
                )));
            }
            Ok(())
        };
        need("the project", &v)?;
        need("its geometry", &v["geometry"])?;
        for (i, s) in v["physics"].as_array().into_iter().flatten().enumerate() {
            need(&format!("problem {}", i + 1), s)?;
        }
        if let Some(aux) = v.get("coupled_loop").and_then(|c| c.get("auxiliary")).filter(|x| !x.is_null()) {
            need("coupled_loop.auxiliary", aux)?;
        }
        let p: Project = serde_json::from_value(v).map_err(|e| Error::invalid(format!("not a nyx project: {e}")))?;
        p.check_formats()?;
        Ok(p)
    }

    /// Refuses a format this program does not read, in the project, its feature list and its problems.
    pub fn check_formats(&self) -> Result<(), Error> {
        let bad = |what: &str, f: u32, ok: u32| {
            Err(Error::invalid(format!("{what} has format {f}; this program reads format {ok}")))
        };
        if self.format != PROJECT_FORMAT {
            return bad("the project", self.format, PROJECT_FORMAT);
        }
        if self.geometry.format != geom::model::FORMAT {
            return bad("the geometry", self.geometry.format, geom::model::FORMAT);
        }
        for s in &self.physics {
            if s.format != nyx_physics::PROBLEM_FORMAT {
                return bad(&format!("the '{}' problem", s.physics), s.format, nyx_physics::PROBLEM_FORMAT);
            }
        }
        if let Some(aux) = self.coupled_loop.as_ref().and_then(|c| c.auxiliary.as_ref()) {
            if aux.format != nyx_physics::PROBLEM_FORMAT {
                return bad("the coupled_loop auxiliary problem", aux.format, nyx_physics::PROBLEM_FORMAT);
            }
        }
        Ok(())
    }

    /// Everything that can be checked without a mesh: the feature list, the element size, the physics against the registry and each problem
    /// against the descriptors of its physics. The first problem found is returned, in plain words.
    pub fn check(&self, registry: &Registry) -> Result<(), Error> {
        self.check_with_geometry_and_mesh(&self.geometry, &self.mesh, registry)
    }

    /// Like [`Project::check`], substituting `geometry` and `mesh` without cloning the project.
    pub fn check_with_geometry_and_mesh(
        &self,
        geometry: &FeatureList,
        mesh: &MeshSettings,
        registry: &Registry,
    ) -> Result<(), Error> {
        geometry.validate().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
        check_mesh_settings(mesh).map_err(Error::invalid)?;
        for (code, s) in &self.mesh_by_physics {
            if self.spec(code).is_none() {
                return Err(Error::invalid(format!(
                    "`mesh_by_physics` has settings for '{code}', which has no problem in the project"
                )));
            }
            check_mesh_settings(s).map_err(|e| Error::invalid(format!("the mesh of '{code}': {e}")))?;
        }
        for (i, s) in self.physics.iter().enumerate() {
            if self.physics[..i].iter().any(|o| o.physics == s.physics) {
                return Err(Error::invalid(format!("the project has two problems for '{}'", s.physics)));
            }
            let p = crate::physics_for(registry, &s.physics)?;
            let resolved = resolve_spec_param_exprs(geometry, s)?;
            nyx_physics::validate_spec(p, &resolved)?;
        }
        if let Some(a) = &self.active {
            if self.spec(a).is_none() {
                return Err(Error::invalid(format!("the active physics '{a}' has no problem in the project")));
            }
        }
        if let Some(cfg) = &self.coupled_loop {
            validate_coupled_loop_config(registry, cfg)?;
        }
        let has_overlay =
            self.geometry.features.iter().any(|f| !f.suppressed && matches!(f.op, geom::model::Op::Overlay { .. }));
        let evaluated = if has_overlay && !self.physics.is_empty() {
            let ev = femcore::meshing::geomdrive::evaluate_with_assets(geometry, &self.plc_assets)
                .map_err(|e| Error::invalid(format!("geometry: {e}")))?;
            let labels = ev.label_map().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
            Some((ev, labels))
        } else {
            None
        };
        for s in &self.physics {
            let p = crate::physics_for(registry, &s.physics)?;
            check_problem_selectors(s, p, self.mesh_for(&s.physics), evaluated.as_ref(), self.geometry.dim)?;
        }
        if let Some(aux) = self.coupled_loop.as_ref().and_then(|c| c.auxiliary.as_ref()) {
            let p = crate::physics_for(registry, &aux.physics)?;
            let eval_aux = if has_overlay && evaluated.is_none() {
                let ev = femcore::meshing::geomdrive::evaluate_with_assets(geometry, &self.plc_assets)
                    .map_err(|e| Error::invalid(format!("geometry: {e}")))?;
                let labels = ev.label_map().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
                Some((ev, labels))
            } else {
                None
            };
            check_problem_selectors(
                aux,
                p,
                self.mesh_for(&aux.physics),
                evaluated.as_ref().or(eval_aux.as_ref()),
                self.geometry.dim,
            )?;
        }
        Ok(())
    }
}

/// Builds a `geom::expr::Env` seeded with `geometry.params`, overridden by finite numeric entries
/// in `spec_params` and `study_params` (so `sweep_run` study sweeps override geometry defaults).
pub(crate) fn build_param_env(
    geometry: &FeatureList,
    study_params: &serde_json::Value,
    spec_params: &serde_json::Value,
) -> Result<geom::expr::Env, Error> {
    let mut env = geom::expr::Env::default();
    for p in &geometry.params {
        let v = env.eval(&p.value, &format!("parameter '{}'", p.name)).map_err(|e| Error::invalid(e.to_string()))?;
        env.vars.push((p.name.clone(), v));
    }
    let mut insert = |name: String, val: f64| {
        if let Some(slot) = env.vars.iter_mut().find(|(n, _)| *n == name) {
            slot.1 = val;
        } else {
            env.vars.push((name, val));
        }
    };
    for src in [spec_params, study_params] {
        if let Some(obj) = src.as_object() {
            for (k, v) in obj {
                if let Some(f) = v.as_f64().filter(|x| x.is_finite()) {
                    insert(k.clone(), f);
                }
            }
        }
    }
    Ok(env)
}

fn eval_expr_with_env(env: &geom::expr::Env, expr_str: &str, what: &str, allow_unbound: bool) -> Result<f64, Error> {
    match geom::expr::eval_text(expr_str, &|n| env.get(n)) {
        Ok(v) => Ok(v),
        Err(_) if allow_unbound => geom::expr::eval_text(expr_str, &|n| Some(env.get(n).unwrap_or(1.0)))
            .map_err(|e| Error::invalid(format!("{what}: {e}"))),
        Err(e) => Err(Error::invalid(format!("{what}: {e}"))),
    }
}

/// Resolves string parameter expressions inside a single [`nyx_physics::BcSpec`] (such as
/// `periodic.params.phase = "kx * a"`).
pub(crate) fn resolve_bc_param_exprs(
    env: &geom::expr::Env,
    bc: &nyx_physics::BcSpec,
    allow_unbound: bool,
) -> Result<nyx_physics::BcSpec, Error> {
    if bc.kind != "periodic" {
        return Ok(bc.clone());
    }
    let Some(obj) = bc.params.as_object() else {
        return Ok(bc.clone());
    };
    let Some(expr_str) = obj.get("phase").and_then(serde_json::Value::as_str) else {
        return Ok(bc.clone());
    };
    let v = eval_expr_with_env(env, expr_str, "condition 'periodic' phase", allow_unbound)?;
    let mut out = bc.clone();
    if let Some(m) = out.params.as_object_mut() {
        m.insert("phase".into(), serde_json::json!(v));
    }
    Ok(out)
}

/// Extracts and validates engine-level active-domain / PML flags from a `set_physics_params` or
/// `ProblemSpec.params` JSON object onto `spec` fields (`auto_pml`, `allow_orphan_pml`,
/// `allow_inactive_materials`, `allow_inactive_holes`, `exclude_domains`), returning remaining solver params.
pub(crate) fn apply_problem_meta_params(
    spec: &mut ProblemSpec,
    params: serde_json::Value,
) -> Result<serde_json::Value, Error> {
    if params.is_null() {
        spec.auto_pml = false;
        spec.allow_orphan_pml = false;
        spec.allow_inactive_materials = false;
        spec.allow_inactive_holes = false;
        spec.exclude_domains.clear();
        return Ok(serde_json::Value::Null);
    }
    let serde_json::Value::Object(mut map) = params else {
        return Ok(params);
    };
    let take_bool =
        |map: &mut serde_json::Map<String, serde_json::Value>, key: &str, slot: &mut bool| -> Result<bool, Error> {
            let Some(v) = map.remove(key) else {
                return Ok(false);
            };
            *slot = if v.is_null() {
                false
            } else {
                v.as_bool().ok_or_else(|| Error::invalid(format!("`{key}` must be true, false, or null")))?
            };
            Ok(true)
        };
    let mut touched_meta = false;
    touched_meta |= take_bool(&mut map, "auto_pml", &mut spec.auto_pml)?;
    touched_meta |= take_bool(&mut map, "allow_orphan_pml", &mut spec.allow_orphan_pml)?;
    touched_meta |= take_bool(&mut map, "allow_inactive_materials", &mut spec.allow_inactive_materials)?;
    touched_meta |= take_bool(&mut map, "allow_inactive_holes", &mut spec.allow_inactive_holes)?;
    if let Some(v) = map.remove("exclude_domains") {
        touched_meta = true;
        spec.exclude_domains = if v.is_null() {
            Vec::new()
        } else {
            let arr = v
                .as_array()
                .ok_or_else(|| Error::invalid("`exclude_domains` must be a list of region names or null"))?;
            let mut out = Vec::with_capacity(arr.len());
            for item in arr {
                let s = item
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("`exclude_domains` entries must be non-empty region strings"))?;
                out.push(s.to_string());
            }
            out
        };
    }
    if touched_meta && map.is_empty() {
        return Ok(spec.params.clone());
    }
    Ok(if map.is_empty() { serde_json::Value::Null } else { serde_json::Value::Object(map) })
}

/// Evaluates parameter expressions in `spec` (`study.params` `kx`/`ky`/`kz` and `periodic` BC `phase`)
/// into a resolved clone without mutating the symbolic expressions stored in the project.
pub(crate) fn resolve_spec_param_exprs(geometry: &FeatureList, spec: &ProblemSpec) -> Result<ProblemSpec, Error> {
    let mut env = build_param_env(geometry, &spec.study.params, &spec.params)?;
    let mut out = spec.clone();
    if out.params.is_object() {
        let taken = std::mem::take(&mut out.params);
        out.params = apply_problem_meta_params(&mut out, taken)?;
    }
    if let Some(obj) = out.study.params.as_object_mut() {
        for key in ["kx", "ky", "kz"] {
            if let Some(expr_str) = obj.get(key).and_then(serde_json::Value::as_str).map(str::to_string) {
                let v = eval_expr_with_env(&env, &expr_str, &format!("study '{}' {key}", out.study.kind), false)?;
                obj.insert(key.to_string(), serde_json::json!(v));
                if let Some(slot) = env.vars.iter_mut().find(|(n, _)| n == key) {
                    slot.1 = v;
                } else {
                    env.vars.push((key.to_string(), v));
                }
            }
        }
    }
    for bc in &mut out.bcs {
        *bc = resolve_bc_param_exprs(&env, bc, false)?;
    }
    Ok(out)
}

pub(crate) fn looks_like_bare_boundary_name(s: &str, dim: u8) -> bool {
    if s.is_empty() || s.chars().any(|c| c.is_whitespace() || matches!(c, '(' | ')' | '[' | ']' | ',' | '&' | '~')) {
        return false;
    }
    if dim == 3 {
        if let Some((_, side)) = s.split_once('.') {
            if matches!(side, "left" | "right") {
                return false;
            }
        }
    }
    true
}

fn check_problem_selectors(
    s: &ProblemSpec,
    p: &dyn nyx_physics::Physics,
    mesh_settings: &MeshSettings,
    evaluated: Option<&(geom::eval::Evaluated, geom::labels::LabelMap)>,
    dim: u8,
) -> Result<(), Error> {
    let bc_kinds = p.bc_kinds();
    for (idx, bc) in s.bcs.iter().enumerate() {
        let on_trim = bc.on.trim();
        if on_trim.is_empty() {
            return Err(Error::invalid(format!(
                "{}: condition {} ('{}') has an empty `on` selector",
                s.physics,
                idx + 1,
                bc.kind
            )));
        }
        let applies =
            bc_kinds.iter().find(|d| d.kind == bc.kind).map(|d| d.applies).unwrap_or(nyx_physics::Applies::Boundary);
        match (applies, evaluated) {
            (nyx_physics::Applies::Domain, Some((ev, labels))) => {
                let matched_pml_glob = matches!(bc.kind.as_str(), "pml" | "infinite_element")
                    && on_trim.contains('*')
                    && !crate::pml::matching_pml_regions(ev, labels, on_trim).is_empty();
                if !matched_pml_glob {
                    crate::meshing::resolve_domains(labels, on_trim).map_err(|e| {
                        Error::invalid(format!("{}: condition {} ('{}'): {e}", s.physics, idx + 1, bc.kind))
                    })?;
                }
            }
            (nyx_physics::Applies::Boundary, Some((ev, labels))) => {
                crate::meshing::check_boundary_selector(on_trim, ev, labels, mesh_settings).map_err(|e| {
                    Error::invalid(format!("{}: condition {} ('{}'): {e}", s.physics, idx + 1, bc.kind))
                })?;
                if bc.kind == "periodic" {
                    if let Some(dest) = bc.params.get("dest").and_then(serde_json::Value::as_str) {
                        if dest.trim().is_empty() {
                            return Err(Error::invalid(format!(
                                "{}: condition {} ('periodic') has an empty `dest` selector",
                                s.physics,
                                idx + 1
                            )));
                        }
                        crate::meshing::check_boundary_selector(dest, ev, labels, mesh_settings).map_err(|e| {
                            Error::invalid(format!("{}: condition {} ('periodic' dest): {e}", s.physics, idx + 1))
                        })?;
                    }
                }
            }
            (nyx_physics::Applies::Boundary, None) => {
                if crate::meshing::is_sweep_cap_name(on_trim) {
                    if mesh_settings.sweep.is_some() {
                        let ax = mesh_settings.resolved_sweep_axis();
                        let (lo, hi) = crate::meshing::sweep_end_names(ax);
                        if on_trim != lo && on_trim != hi {
                            return Err(Error::invalid(format!(
                                "{}: condition {} ('{}'): '{on_trim}' is not a swept end cap along {} (expected '{lo}' or '{hi}')",
                                s.physics,
                                idx + 1,
                                bc.kind,
                                ax.name()
                            )));
                        }
                    } else {
                        return Err(Error::invalid(format!(
                            "{}: condition {} ('{}'): '{on_trim}' names a swept end cap, which requires `sweep` layers in mesh settings",
                            s.physics,
                            idx + 1,
                            bc.kind
                        )));
                    }
                } else if !looks_like_bare_boundary_name(on_trim, dim) {
                    geom::select::Selector::parse(on_trim).map_err(|e| {
                        Error::invalid(format!(
                            "{}: condition {} ('{}'): selector '{on_trim}': {e}",
                            s.physics,
                            idx + 1,
                            bc.kind
                        ))
                    })?;
                }
            }
            (nyx_physics::Applies::Domain, None) => {}
        }
    }
    Ok(())
}
