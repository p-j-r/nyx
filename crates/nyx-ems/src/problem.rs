// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The typed problem of `ems`: what the kernels read. It is decoded from the `ProblemSpec` envelope by `decode` (region names and selectors
//! resolved to mesh numbers, parameters with their defaults), or built directly by code that already has mesh numbers (tests, the legacy
//! window bridge of the engine). The envelope carries scalar permittivity and permeability; a crystal's permittivity tensor reaches a kernel
//! through `materials.aniso` until the material files exist (phase 6).
//!
//! The study names the kernel: `Modes` (guided modes of a 2D cross-section, real or complex), `AxisymmetricModes` (a body of revolution on
//! its (r, z) half plane) or `Cavity` (3D eigenfrequencies). It is not guessed from the dimension of the mesh (ROUGH_SPOTS R10): a study
//! on a mesh of the other dimension is refused by name.

use crate::ibc::{jj_flux_scale, jj_inv_l_tot, resolve_jj_l_and_ej};
use crate::Ems;
use femcore::material::{
    bcs_surface_impedance, normal_metal_surface_impedance, FilmModel, RoughnessModel, Superconducting, TensorProp,
    EV_TO_J,
};
use femcore::props::{Materials, Periodic, Pml, PmlCoord, PmlDir, PmlProfile, TensorKind};
use nyx_physics::decode::{
    domain_names_by_label, materials_by_label, resolve_conditions, tls_interfaces_from_spec, Params,
};
use nyx_physics::lumped::{BranchModel, LumpedBranch, TouchstoneNetwork};
use nyx_physics::{
    Ctx, Discretisation, Error, MaterialAssign, MixedDiscretisation, Physics, ProblemSpec, PropValue, TlsInterfaces,
};
use std::collections::BTreeMap;

/// Allowed values for the `cavity` study `solver` parameter (`P7-1`).
pub const CAVITY_SOLVER_CHOICES: [&str; 4] = ["auto", "direct", "ams_jd", "mixed_fp32"];

/// Allowed values for the `bloch_bands` polarization parameter (`TM` / `TE`).
pub const BLOCH_BANDS_POL_CHOICES: [&str; 2] = ["tm", "te"];

/// Allowed values for the `eme` study `reconstruct_fields` parameter.
pub const EME_RECONSTRUCT_FIELDS_CHOICES: [&str; 3] = ["none", "basis", "3d"];

/// Field reconstruction mode for [`Study::Eme`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum EmeFieldMode {
    /// Emit S-parameters and unique-slice modal overlaps only (no 3D fields or generative basis).
    None,
    /// Emit compact generative [`nyx_physics::EmeFieldBasis`] for analytical on-demand 2D slices & apertures.
    #[default]
    Basis,
    /// Reconstruct full 3D volumetric fields across the 3D mesh under port 1 excitation.
    ThreeD,
}

impl EmeFieldMode {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s {
            "none" => Ok(Self::None),
            "basis" => Ok(Self::Basis),
            "3d" => Ok(Self::ThreeD),
            other => Err(format!("unknown reconstruct_fields mode '{other}' (expected 'none', 'basis', or '3d')")),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Basis => "basis",
            Self::ThreeD => "3d",
        }
    }
}

impl From<bool> for EmeFieldMode {
    fn from(b: bool) -> Self {
        if b {
            Self::ThreeD
        } else {
            Self::None
        }
    }
}

impl serde::Serialize for EmeFieldMode {
    fn serialize<S: serde::Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(self.as_str())
    }
}

impl<'de> serde::Deserialize<'de> for EmeFieldMode {
    fn deserialize<D: serde::Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct Visitor;
        impl<'de> serde::de::Visitor<'de> for Visitor {
            type Value = EmeFieldMode;
            fn expecting(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                f.write_str("'none', 'basis', '3d', or a legacy boolean")
            }
            fn visit_bool<E: serde::de::Error>(self, v: bool) -> Result<Self::Value, E> {
                Ok(EmeFieldMode::from(v))
            }
            fn visit_str<E: serde::de::Error>(self, v: &str) -> Result<Self::Value, E> {
                EmeFieldMode::parse(v).map_err(serde::de::Error::custom)
            }
        }
        deserializer.deserialize_any(Visitor)
    }
}

/// One k-point `(kx, kz)` on a 2D Brillouin-zone sweep path (`Study::BlochBands`).
#[derive(Clone, Debug, PartialEq)]
pub struct BlochKPoint {
    pub kx: f64,
    pub kz: f64,
    pub label: Option<String>,
}

/// Configuration of the 2D photonic-crystal band-structure study (`"bloch_bands"`, `P3-1` & `P5-3`).
#[derive(Clone, Debug, PartialEq)]
pub struct BlochBandsSpec {
    pub polarization: String,
    pub kx: f64,
    pub kz: f64,
    pub ky: f64,
    pub n_modes: usize,
    pub f_search: f64,
    pub k_path: Vec<BlochKPoint>,
}

/// Allowed values for the midplane `symmetry` parameter on `modes`, `cavity`, `bloch`, `bloch_bands`, and `driven`.
pub const SYMMETRY_CHOICES: [&str; 27] = [
    "none",
    "pec_x",
    "pmc_x",
    "pec_y",
    "pmc_y",
    "pec_z",
    "pmc_z",
    "pec_x_pec_y",
    "pec_x_pmc_y",
    "pmc_x_pec_y",
    "pmc_x_pmc_y",
    "pec_x_pmc_z",
    "pmc_x_pec_z",
    "pmc_x_pmc_z",
    "pec_x_pec_z",
    "pec_y_pec_z",
    "pec_y_pmc_z",
    "pmc_y_pec_z",
    "pmc_y_pmc_z",
    "pec_x_pec_y_pec_z",
    "pec_x_pec_y_pmc_z",
    "pec_x_pmc_y_pec_z",
    "pec_x_pmc_y_pmc_z",
    "pmc_x_pec_y_pec_z",
    "pmc_x_pec_y_pmc_z",
    "pmc_x_pmc_y_pec_z",
    "pmc_x_pmc_y_pmc_z",
];

/// Midplane PEC/PMC symmetry condition on exterior facets lying on `x = 0`, `y = 0`, and/or `z = 0`.
/// On a quarter mesh `x >= 0, z >= 0`, fundamental `TE0` is `PecXPmcZ` (`pec_x_pmc_z`) and `TM0` is `PmcXPecZ` (`pmc_x_pec_z`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Symmetry {
    #[default]
    None,
    PecX,
    PmcX,
    PecY,
    PmcY,
    PecZ,
    PmcZ,
    PecXPecY,
    PecXPmcY,
    PmcXPecY,
    PmcXPmcY,
    PecXPmcZ,
    PmcXPecZ,
    PmcXPmcZ,
    PecXPecZ,
    PecYPecZ,
    PecYPmcZ,
    PmcYPecZ,
    PmcYPmcZ,
    PecXPecYPecZ,
    PecXPecYPmcZ,
    PecXPmcYPecZ,
    PecXPmcYPmcZ,
    PmcXPecYPecZ,
    PmcXPecYPmcZ,
    PmcXPmcYPecZ,
    PmcXPmcYPmcZ,
}

impl Symmetry {
    /// Constructs a [`Symmetry`] variant from per-axis flags (`Some(true)` = PEC, `Some(false)` = PMC, `None` = inactive).
    pub const fn from_axes(x: Option<bool>, y: Option<bool>, z: Option<bool>) -> Self {
        match (x, y, z) {
            (None, None, None) => Self::None,
            (Some(true), None, None) => Self::PecX,
            (Some(false), None, None) => Self::PmcX,
            (None, Some(true), None) => Self::PecY,
            (None, Some(false), None) => Self::PmcY,
            (None, None, Some(true)) => Self::PecZ,
            (None, None, Some(false)) => Self::PmcZ,
            (Some(true), Some(true), None) => Self::PecXPecY,
            (Some(true), Some(false), None) => Self::PecXPmcY,
            (Some(false), Some(true), None) => Self::PmcXPecY,
            (Some(false), Some(false), None) => Self::PmcXPmcY,
            (Some(true), None, Some(false)) => Self::PecXPmcZ,
            (Some(false), None, Some(true)) => Self::PmcXPecZ,
            (Some(false), None, Some(false)) => Self::PmcXPmcZ,
            (Some(true), None, Some(true)) => Self::PecXPecZ,
            (None, Some(true), Some(true)) => Self::PecYPecZ,
            (None, Some(true), Some(false)) => Self::PecYPmcZ,
            (None, Some(false), Some(true)) => Self::PmcYPecZ,
            (None, Some(false), Some(false)) => Self::PmcYPmcZ,
            (Some(true), Some(true), Some(true)) => Self::PecXPecYPecZ,
            (Some(true), Some(true), Some(false)) => Self::PecXPecYPmcZ,
            (Some(true), Some(false), Some(true)) => Self::PecXPmcYPecZ,
            (Some(true), Some(false), Some(false)) => Self::PecXPmcYPmcZ,
            (Some(false), Some(true), Some(true)) => Self::PmcXPecYPecZ,
            (Some(false), Some(true), Some(false)) => Self::PmcXPecYPmcZ,
            (Some(false), Some(false), Some(true)) => Self::PmcXPmcYPecZ,
            (Some(false), Some(false), Some(false)) => Self::PmcXPmcYPmcZ,
        }
    }

    /// Returns `[x, y, z]` per-axis rules (`Some(true)` = PEC, `Some(false)` = PMC, `None` = inactive).
    pub const fn axes(self) -> [Option<bool>; 3] {
        match self {
            Self::None => [None, None, None],
            Self::PecX => [Some(true), None, None],
            Self::PmcX => [Some(false), None, None],
            Self::PecY => [None, Some(true), None],
            Self::PmcY => [None, Some(false), None],
            Self::PecZ => [None, None, Some(true)],
            Self::PmcZ => [None, None, Some(false)],
            Self::PecXPecY => [Some(true), Some(true), None],
            Self::PecXPmcY => [Some(true), Some(false), None],
            Self::PmcXPecY => [Some(false), Some(true), None],
            Self::PmcXPmcY => [Some(false), Some(false), None],
            Self::PecXPmcZ => [Some(true), None, Some(false)],
            Self::PmcXPecZ => [Some(false), None, Some(true)],
            Self::PmcXPmcZ => [Some(false), None, Some(false)],
            Self::PecXPecZ => [Some(true), None, Some(true)],
            Self::PecYPecZ => [None, Some(true), Some(true)],
            Self::PecYPmcZ => [None, Some(true), Some(false)],
            Self::PmcYPecZ => [None, Some(false), Some(true)],
            Self::PmcYPmcZ => [None, Some(false), Some(false)],
            Self::PecXPecYPecZ => [Some(true), Some(true), Some(true)],
            Self::PecXPecYPmcZ => [Some(true), Some(true), Some(false)],
            Self::PecXPmcYPecZ => [Some(true), Some(false), Some(true)],
            Self::PecXPmcYPmcZ => [Some(true), Some(false), Some(false)],
            Self::PmcXPecYPecZ => [Some(false), Some(true), Some(true)],
            Self::PmcXPecYPmcZ => [Some(false), Some(true), Some(false)],
            Self::PmcXPmcYPecZ => [Some(false), Some(false), Some(true)],
            Self::PmcXPmcYPmcZ => [Some(false), Some(false), Some(false)],
        }
    }

    pub fn parse(s: &str) -> Result<Self, String> {
        let trimmed = s.trim();
        let lower = trimmed.to_ascii_lowercase();
        if lower == "none" || lower.is_empty() {
            return Ok(Self::None);
        }
        let tokens: Vec<&str> = lower.split('_').collect();
        if tokens.is_empty() || !tokens.len().is_multiple_of(2) || tokens.len() > 6 {
            return Err(format!("unknown symmetry '{s}' (expected one of {SYMMETRY_CHOICES:?})"));
        }
        let mut axes: [Option<bool>; 3] = [None, None, None];
        for pair in tokens.as_chunks::<2>().0 {
            let is_pec = match pair[0] {
                "pec" | "odd" => true,
                "pmc" | "even" => false,
                _ => return Err(format!("unknown symmetry '{s}' (expected one of {SYMMETRY_CHOICES:?})")),
            };
            let axis_idx = match pair[1] {
                "x" => 0,
                "y" => 1,
                "z" => 2,
                _ => return Err(format!("unknown symmetry '{s}' (expected one of {SYMMETRY_CHOICES:?})")),
            };
            if axes[axis_idx].is_some() {
                return Err(format!("duplicate axis '{}' in symmetry '{s}'", pair[1]));
            }
            axes[axis_idx] = Some(is_pec);
        }
        Ok(Self::from_axes(axes[0], axes[1], axes[2]))
    }

    pub const fn as_str(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::PecX => "pec_x",
            Self::PmcX => "pmc_x",
            Self::PecY => "pec_y",
            Self::PmcY => "pmc_y",
            Self::PecZ => "pec_z",
            Self::PmcZ => "pmc_z",
            Self::PecXPecY => "pec_x_pec_y",
            Self::PecXPmcY => "pec_x_pmc_y",
            Self::PmcXPecY => "pmc_x_pec_y",
            Self::PmcXPmcY => "pmc_x_pmc_y",
            Self::PecXPmcZ => "pec_x_pmc_z",
            Self::PmcXPecZ => "pmc_x_pec_z",
            Self::PmcXPmcZ => "pmc_x_pmc_z",
            Self::PecXPecZ => "pec_x_pec_z",
            Self::PecYPecZ => "pec_y_pec_z",
            Self::PecYPmcZ => "pec_y_pmc_z",
            Self::PmcYPecZ => "pmc_y_pec_z",
            Self::PmcYPmcZ => "pmc_y_pmc_z",
            Self::PecXPecYPecZ => "pec_x_pec_y_pec_z",
            Self::PecXPecYPmcZ => "pec_x_pec_y_pmc_z",
            Self::PecXPmcYPecZ => "pec_x_pmc_y_pec_z",
            Self::PecXPmcYPmcZ => "pec_x_pmc_y_pmc_z",
            Self::PmcXPecYPecZ => "pmc_x_pec_y_pec_z",
            Self::PmcXPecYPmcZ => "pmc_x_pec_y_pmc_z",
            Self::PmcXPmcYPecZ => "pmc_x_pmc_y_pec_z",
            Self::PmcXPmcYPmcZ => "pmc_x_pmc_y_pmc_z",
        }
    }

    /// `Some(true)` for PEC on `x = 0`, `Some(false)` for PMC on `x = 0`, `None` otherwise.
    pub const fn x_is_pec(self) -> Option<bool> {
        self.axes()[0]
    }

    /// `Some(true)` for PEC on `y = 0`, `Some(false)` for PMC on `y = 0`, `None` otherwise.
    pub const fn y_is_pec(self) -> Option<bool> {
        self.axes()[1]
    }

    /// `Some(true)` for PEC on `z = 0`, `Some(false)` for PMC on `z = 0`, `None` otherwise.
    pub const fn z_is_pec(self) -> Option<bool> {
        self.axes()[2]
    }

    /// Number of active symmetry planes (0..=3).
    pub const fn plane_count(self) -> i32 {
        let [x, y, z] = self.axes();
        x.is_some() as i32 + y.is_some() as i32 + z.is_some() as i32
    }

    /// Domain volume / full-structure power multiplier `2^(active symmetry planes)`.
    pub fn power_factor(self) -> f64 {
        2f64.powi(self.plane_count())
    }
}

fn symmetry_flags_impl<'a>(
    nf: usize,
    dim: usize,
    lo: [f64; 3],
    hi: [f64; 3],
    symmetry: Symmetry,
    is_exterior: impl Fn(usize) -> bool,
    facet: impl Fn(usize) -> &'a [u32],
    point: impl Fn(usize) -> [f64; 3],
) -> Result<(Vec<bool>, Vec<bool>), String> {
    let mut sym_pec = vec![false; nf];
    let mut sym_pmc = vec![false; nf];
    if symmetry == Symmetry::None {
        return Ok((sym_pec, sym_pmc));
    }
    let extent = (0..dim).map(|k| hi[k] - lo[k]).fold(0.0, f64::max).max(1e-300);
    let tol = 1e-6 * extent;
    let [x_rule, y_rule, z_rule] = symmetry.axes();
    if y_rule.is_some() && dim < 3 {
        return Err(format!("symmetry '{}' includes a y = 0 mirror plane which requires a 3D mesh", symmetry.as_str()));
    }
    let z_idx = if dim == 2 { 1usize } else { 2usize };
    let rules = [(0usize, 'x', x_rule), (1usize, 'y', y_rule), (z_idx, 'z', z_rule)];
    for &(coord_idx, axis_name, rule) in &rules {
        if rule.is_some() && !(lo[coord_idx].abs() <= tol || hi[coord_idx].abs() <= tol) {
            return Err(format!(
                "symmetry '{}' requires an exterior boundary on {axis_name} = 0 (mesh {axis_name} spans [{:.3e}, {:.3e}])",
                symmetry.as_str(),
                lo[coord_idx],
                hi[coord_idx]
            ));
        }
    }
    for f in 0..nf {
        if !is_exterior(f) {
            continue;
        }
        let fv = facet(f);
        for &(coord_idx, _, rule) in &rules {
            if let Some(is_pec) = rule {
                if fv.iter().all(|&v| point(v as usize)[coord_idx].abs() <= tol) {
                    if is_pec {
                        sym_pec[f] = true;
                    } else {
                        sym_pmc[f] = true;
                    }
                }
            }
        }
    }
    Ok((sym_pec, sym_pmc))
}

/// Auto-detects exterior facets lying on `x = 0`, `y = 0`, and/or `z = 0`, returning `(sym_pec_facets, sym_pmc_facets)`.
pub fn symmetry_facet_flags(mesh: &Discretisation, symmetry: Symmetry) -> Result<(Vec<bool>, Vec<bool>), String> {
    let (lo, hi) = mesh.bbox();
    let exterior = mesh.exterior_facets();
    symmetry_flags_impl(
        mesh.n_facets(),
        mesh.dim,
        lo,
        hi,
        symmetry,
        |f| exterior[f],
        |f| mesh.facet(f),
        |v| {
            let p = mesh.point(v);
            [p[0], p[1], p.get(2).copied().unwrap_or(0.0)]
        },
    )
}

/// Auto-detects exterior facets lying on `x = 0`, `y = 0`, and/or `z = 0` on a native [`MixedDiscretisation`].
pub fn symmetry_facet_flags_mixed(
    mesh: &MixedDiscretisation,
    symmetry: Symmetry,
) -> Result<(Vec<bool>, Vec<bool>), String> {
    let (lo, hi) = mesh.bbox();
    symmetry_flags_impl(
        mesh.n_facets(),
        mesh.dim,
        lo,
        hi,
        symmetry,
        |f| mesh.exterior_facets[f],
        |f| mesh.facet(f),
        |v| {
            let p = mesh.point(v);
            [p[0], p[1], p.get(2).copied().unwrap_or(0.0)]
        },
    )
}

/// Collects PEC boundary edge indices `be` and vertex indices `bn` for a 2D mesh, honoring explicit `pec`
/// facets and midplane `symmetry` (`pec_*` / `pmc_*`), while excluding `surface_impedance` and `pmc` facets.
pub(crate) fn pec_edges_and_nodes_2d_with_symmetry(
    mesh: &Discretisation,
    pec_labels: &[i32],
    ibc_bcs: &[SurfaceImpedanceBc],
    pmc_labels: &[i32],
    symmetry: Symmetry,
) -> Result<(Vec<usize>, Vec<usize>), String> {
    let exterior = mesh.exterior_facets();
    let (sym_pec, sym_pmc) = symmetry_facet_flags(mesh, symmetry)?;
    let ibc_labels: Vec<i32> = ibc_bcs.iter().flat_map(|b| b.labels.iter().copied()).collect();
    let is_pec_facet = |f: usize| -> bool {
        let l = mesh.facet_labels[f];
        pec_labels.contains(&l)
            || sym_pec[f]
            || (exterior[f] && !ibc_labels.contains(&l) && !pmc_labels.contains(&l) && !sym_pmc[f])
    };
    let mut be: Vec<usize> = (0..mesh.n_facets())
        .filter(|&f| is_pec_facet(f))
        .map(|f| mesh.edge_index(mesh.facet(f)[0], mesh.facet(f)[1]))
        .collect();
    be.sort_unstable();
    be.dedup();
    let mut bn: Vec<usize> = (0..mesh.n_facets())
        .filter(|&f| is_pec_facet(f))
        .flat_map(|f| mesh.facet(f).iter().map(|&v| v as usize).collect::<Vec<_>>())
        .collect();
    bn.sort_unstable();
    bn.dedup();
    Ok((be, bn))
}

#[derive(Clone, Debug, PartialEq)]
pub enum Study {
    /// Guided modes at `freq` (Hz) near the effective index `n_target` (imaginary if `evanescent`). Absorbing layers, loss and a crystal
    /// tilted against the guide take the complex solver.
    Modes { freq: f64, n_target: f64, evanescent: bool, n_modes: usize },
    /// Modes of a body of revolution at azimuthal order `m` (`exp(-j m theta)`, theta along wafer y) nearest `f_search` (Hz); the mesh is
    /// the (r, z) half plane with x = r. A permittivity per domain (isotropic), absorbing layers by `materials.pml`.
    AxisymmetricModes { f_search: f64, azimuthal_order: i64, n_modes: usize },
    /// Eigenfrequencies of a 3D cavity or Floquet cell nearest `f_search` (Hz; a value of zero or less takes the fundamental of a box of
    /// the size of the mesh).
    Cavity { n_modes: usize, f_search: f64 },
    /// Fixed-frequency 3D Floquet-Bloch modes at `freq` (Hz) near the Bloch index `n_target` in Brillouin zone `brillouin_zone`.
    Bloch { freq: f64, n_target: f64, n_modes: usize, brillouin_zone: i64 },
    /// 2D photonic-crystal Bloch band structure `omega(kx, kz)` for TM (`E_y`) or TE (`H_y`) polarization (`P3-1`).
    BlochBands(BlochBandsSpec),
    /// Driven frequency-domain multi-port S/Z/Y sweep over `[f_min, f_max]` (`n_points`) or an explicit ascending
    /// frequency grid `freqs_hz`, solved with Hermite/Galerkin PROM (`prom_tol = Some(tol)`) or direct point-by-point
    /// HDM (`prom_tol = None`).
    Driven {
        f_min: f64,
        f_max: f64,
        n_points: usize,
        freqs_hz: Option<Vec<f64>>,
        prom_tol: Option<f64>,
        max_hdm_solves: usize,
        strict_prom_tol: bool,
        seed_freqs_hz: Vec<f64>,
        store_fields_at: Vec<f64>,
        solver: String,
        blr_tol: f64,
        sweep_mode: String,
        aaa_tol: f64,
    },
    /// 3D eigenmode expansion (`"eme"`, ADR 140) along `+y` over a segmented / periodic `EmeGridSpec` partition
    /// with BLAKE3 cross-section deduplication, cross-power interface scattering matrices, and Redheffer star products.
    Eme {
        freq: f64,
        n_target: f64,
        evanescent: bool,
        n_modes: usize,
        grid: crate::eme::EmeGridSpec,
        y_range: Option<[f64; 2]>,
        port_modes: usize,
        port_z0_ohm: f64,
        reconstruct_fields: EmeFieldMode,
    },
    /// 3D frequency-domain nonlinear Harmonic Balance & Coupled-Wave FEM (`"nonlinear_driven"`, ADR 143):
    /// single-tone `chi3` Kerr + TPA + FCA/FCD (with `power_ramp` and `arclength` bistability continuation)
    /// and multi-harmonic `chi2` / `chi3_xpm` (`shg`, `sfg`, `dfg`, `opa`, `depleted` or `undepleted`).
    NonlinearDriven(crate::nonlinear::NonlinearDrivenSpec),
    /// 2D cross-section fixed-power nonlinear waveguide eigenmodes (`"nonlinear_modes"`, ADR 143) computing
    /// vectorial nonlinear parameter `gamma` (`1/(W*m)`), `A_eff` (`m^2`), and power-dependent `n_eff(P)`.
    NonlinearModes(crate::nonlinear::NonlinearModesSpec),
    /// High-order curved/mixed-cell Discontinuous Galerkin Time-Domain solver (`"dgtd"`, ADR 144)
    /// with power-of-two Local Time-Stepping (LTS).
    Dgtd(crate::dgtd::DgtdConfig),
    /// 2D/3D SIMD structured subpixel FDTD (`"fdtd"`, ADR 145) on a non-uniform Yee grid with conformal
    /// dielectric/PEC averaging, Drude/Lorentz ADEs, CPML/Absorber/Bloch boundaries, FEM-seeded `ModeSource` /
    /// `ModeMonitor`, DFT/time monitors, and Prony `ResonanceFinder`.
    Fdtd(Box<crate::fdtd::FdtdStudyConfig>),
    /// 2.5D full-wave layered planar MoM solver (`"planar_ie"`, Phase 3B) via frequency-balanced A-EFIE,
    /// 2D DST/DCT Precorrected-FFT in a grounded rectangular PEC enclosure, Weinstein-Aronszajn box-pole
    /// deflation, Adaptive AAA sweeps, and right-preconditioned `GcroDr`.
    PlanarIe(PlanarIeSpec),
}

impl Study {
    /// The `study.kind` of the envelope.
    pub fn kind(&self) -> &'static str {
        match self {
            Study::Modes { .. } => "modes",
            Study::AxisymmetricModes { .. } => "axisymmetric_modes",
            Study::Cavity { .. } => "cavity",
            Study::Bloch { .. } => "bloch",
            Study::BlochBands(_) => "bloch_bands",
            Study::Driven { .. } => "driven",
            Study::Eme { .. } => "eme",
            Study::NonlinearDriven(_) => "nonlinear_driven",
            Study::NonlinearModes(_) => "nonlinear_modes",
            Study::Dgtd(_) => "dgtd",
            Study::Fdtd(..) => "fdtd",
            Study::PlanarIe(_) => "planar_ie",
        }
    }

    /// Reference frequency of the study (Hz): `freq` for `Modes`, `Bloch`, `Eme`, `NonlinearDriven`, and `NonlinearModes`, `f_search` for `AxisymmetricModes` and `Cavity`, midband for `Driven`, `Dgtd`, `Fdtd`, and `PlanarIe`.
    pub fn reference_freq(&self) -> f64 {
        match *self {
            Study::Modes { freq, .. } | Study::Bloch { freq, .. } | Study::Eme { freq, .. } => freq,
            Study::NonlinearDriven(ref s) => s.freq,
            Study::NonlinearModes(ref s) => s.freq,
            Study::AxisymmetricModes { f_search, .. } | Study::Cavity { f_search, .. } => f_search,
            Study::BlochBands(ref spec) => spec.f_search,
            Study::Driven { f_min, f_max, ref freqs_hz, .. } => {
                if let Some(fs) = freqs_hz.as_ref().filter(|v| !v.is_empty()) {
                    0.5 * (fs[0] + fs[fs.len() - 1])
                } else {
                    0.5 * (f_min + f_max)
                }
            }
            Study::Dgtd(ref cfg) => cfg.reference_freq(),
            Study::Fdtd(ref cfg) => cfg.reference_freq_hz(),
            Study::PlanarIe(ref cfg) => cfg.reference_freq(),
        }
    }
}

/// Allowed values for `surface_impedance` `ibc_mode`.
pub const IBC_MODE_CHOICES: [&str; 4] = ["direct", "perturbative", "auto", "perturbative_q"];

/// Allowed values for `Study::Driven` `solver`.
pub const DRIVEN_SOLVER_CHOICES: [&str; 6] = ["auto", "direct", "lblt", "blr", "mixed", "ams_fgmres"];

/// Allowed values for `Study::Driven` `sweep_mode`.
pub const DRIVEN_SWEEP_MODE_CHOICES: [&str; 4] = ["auto", "prom", "adaptive_aaa", "uniform"];

/// Allowed values for `Study::PlanarIe` `solver`.
pub const PLANAR_IE_SOLVER_CHOICES: [&str; 3] = ["auto", "direct", "gcrodr"];

/// Allowed values for `Study::PlanarIe` `sweep_mode`.
pub const PLANAR_IE_SWEEP_MODE_CHOICES: [&str; 3] = ["auto", "adaptive_aaa", "uniform"];

/// Configuration for the 2.5D full-wave layered planar MoM solver (`Study::PlanarIe`, `"planar_ie"`).
#[derive(Clone, Debug, PartialEq)]
pub struct PlanarIeSpec {
    pub f_min: f64,
    pub f_max: f64,
    pub n_points: usize,
    pub freqs_hz: Option<Vec<f64>>,
    pub sweep_mode: String,
    pub aaa_tol: f64,
    pub max_hdm_solves: usize,
    pub solver: String,
    pub grid_nx: usize,
    pub grid_ny: usize,
    pub pole_margin_frac: f64,
    pub enable_pole_deflation: bool,
    pub near_radius: usize,
    pub tol: f64,
    pub adapt_passes: usize,
}

impl Default for PlanarIeSpec {
    fn default() -> Self {
        Self {
            f_min: 4.0e9,
            f_max: 8.0e9,
            n_points: 201,
            freqs_hz: None,
            sweep_mode: "auto".to_string(),
            aaa_tol: 1.0e-3,
            max_hdm_solves: 24,
            solver: "auto".to_string(),
            grid_nx: 0,
            grid_ny: 0,
            pole_margin_frac: 0.20,
            enable_pole_deflation: true,
            near_radius: 2,
            tol: 1.0e-7,
            adapt_passes: 1,
        }
    }
}

impl PlanarIeSpec {
    /// Returns true if all floating-point configuration fields are finite.
    pub fn is_finite(&self) -> bool {
        self.f_min.is_finite()
            && self.f_max.is_finite()
            && self.aaa_tol.is_finite()
            && self.pole_margin_frac.is_finite()
            && self.tol.is_finite()
            && self.freqs_hz.as_ref().is_none_or(|fs| fs.iter().all(|f| f.is_finite()))
    }

    /// Reference midband frequency in Hz.
    pub fn reference_freq(&self) -> f64 {
        if let Some(fs) = self.freqs_hz.as_ref().filter(|v| !v.is_empty()) {
            0.5 * (fs[0] + fs[fs.len() - 1])
        } else {
            0.5 * (self.f_min + self.f_max)
        }
    }
}

/// Optional explicit finite-width terminal coordinates `[x, y, z]` and width for `lumped_branch`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BranchTerminalGeom {
    pub start: Option<[f64; 3]>,
    pub end: Option<[f64; 3]>,
    pub width_m: f64,
}

/// Allowed values for `Study::Fdtd` and `Study::Dgtd` `backend` (`ADR 146`).
pub const TD_BACKEND_CHOICES: [&str; 3] = ["auto", "cpu", "gpu"];

/// Allowed values for `Study::Fdtd` and `Study::Dgtd` floating-point `precision` (`ADR 146`).
pub const TD_PRECISION_CHOICES: [&str; 3] = ["auto", "f32", "f64"];

/// Execution backend selection for explicit time-domain solvers (`Study::Fdtd` and `Study::Dgtd`, `ADR 146`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TdBackend {
    /// Automatically dispatches to `wgpu` when compiled with `--features gpu`, a discrete GPU is available,
    /// the problem size meets the offload threshold, and all active physics features are GPU-supported;
    /// otherwise executes on the deterministic `f64` CPU kernel.
    #[default]
    Auto,
    /// Always executes on the deterministic `f64` CPU kernel (`0 ULP` across thread counts).
    Cpu,
    /// Explicitly requests `wgpu` GPU compute acceleration (returns an error if compiled without
    /// `--features gpu`, or falls back to CPU with a `DiagnosticWarning` if an unsupported physics
    /// feature is active).
    Gpu,
}

impl TdBackend {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim() {
            "auto" | "" => Ok(Self::Auto),
            "cpu" => Ok(Self::Cpu),
            "gpu" => Ok(Self::Gpu),
            other => Err(format!("unknown time-domain backend '{other}' (expected one of {TD_BACKEND_CHOICES:?})")),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::Cpu => "cpu",
            Self::Gpu => "gpu",
        }
    }
}

/// Floating-point arithmetic precision selection for time-domain GPU kernels (`ADR 146`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TdPrecision {
    /// Uses `f64` on GPU when nonlinear media are active and the adapter supports `SHADER_F64`;
    /// otherwise uses scaled `f32` (`E_ref` / energy normalization).
    #[default]
    Auto,
    /// Uses scaled `f32` arithmetic on GPU (`E_ref`-normalized when nonlinear media are active).
    F32,
    /// Requires native IEEE-754 `f64` GPU compute (`wgpu::Features::SHADER_F64`), falling back to
    /// CPU `f64` with a `gpu_fallback_to_cpu` warning if the adapter lacks `SHADER_F64`.
    F64,
}

impl TdPrecision {
    pub fn parse(s: &str) -> Result<Self, String> {
        match s.trim() {
            "auto" | "" => Ok(Self::Auto),
            "f32" => Ok(Self::F32),
            "f64" => Ok(Self::F64),
            other => Err(format!("unknown time-domain precision '{other}' (expected one of {TD_PRECISION_CHOICES:?})")),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Auto => "auto",
            Self::F32 => "f32",
            Self::F64 => "f64",
        }
    }
}

/// Kinetic-inductance / surface-impedance / normal-metal sheet boundary condition (`Z_s = R_s + i omega L_k_sq`).
#[derive(Clone, Debug, PartialEq)]
pub struct SurfaceImpedanceBc {
    pub labels: Vec<i32>,
    pub l_k_sq: f64,
    pub r_s: f64,
    pub material: String,
    pub thickness: f64,
    pub temperature: f64,
    pub f_ref: f64,
    pub film_model: String,
    pub lossless: bool,
    pub ibc_mode: String,
    /// Optional bulk electrical conductivity `sigma` (S/m) for normal-metal skin-effect
    /// `Z_s(omega) = (1 + i) sqrt(omega * mu_0 * mu_r / (2 * sigma))`.
    pub sigma: Option<f64>,
    /// Relative permeability `mu_r > 0` paired with bulk `sigma` (defaults to `1.0`).
    pub mu_r: f64,
    /// Surface roughness model name (`""` = infer, `"none"`, `"hammerstad"`, or `"huray"`).
    pub roughness_model: String,
    /// Hammerstad-Jensen RMS roughness height `R_q` (m).
    pub roughness_rq: f64,
    /// Huray snowball nodule sphere radius `a` (m).
    pub huray_radius: f64,
    /// Huray snowball area ratio `N * 4 pi a^2 / A_flat`.
    pub huray_ratio: f64,
    /// PCB copper foil preset flag.
    pub copper_foil: bool,
    /// Optional BCS superconducting model for self-consistent frequency/temperature evaluation.
    pub bcs: Option<Superconducting>,
    /// True when the caller explicitly fixed `f_ref > 0.0` (suppressing frequency tracking).
    pub f_ref_fixed: bool,
}

impl Default for SurfaceImpedanceBc {
    fn default() -> Self {
        Self {
            labels: Vec::new(),
            l_k_sq: 0.0,
            r_s: 0.0,
            material: String::new(),
            thickness: 0.0,
            temperature: 0.01,
            f_ref: 0.0,
            film_model: "two_sided".into(),
            lossless: false,
            ibc_mode: "direct".into(),
            sigma: None,
            mu_r: 1.0,
            roughness_model: String::new(),
            roughness_rq: 0.0,
            huray_radius: 0.0,
            huray_ratio: 0.0,
            copper_foil: false,
            bcs: None,
            f_ref_fixed: false,
        }
    }
}

impl SurfaceImpedanceBc {
    /// True when surface impedance is computed dynamically from bulk conductivity `sigma`.
    #[inline]
    pub fn is_conductivity_driven(&self) -> bool {
        self.sigma.is_some_and(|s| s > 0.0)
    }

    /// True when surface impedance is evaluated dynamically from bulk `sigma` or BCS `bcs` parameters.
    #[inline]
    pub fn is_dispersive_eval(&self) -> bool {
        self.is_conductivity_driven() || self.bcs.is_some()
    }

    /// Returns the parsed conductor surface roughness model (honoring nonzero inline roughness fields
    /// or `copper_foil` when `roughness_model` is empty, while `"none"` forces smooth `None`).
    #[inline]
    pub fn roughness(&self) -> RoughnessModel {
        let model = self.roughness_model.trim().to_ascii_lowercase();
        if model.is_empty() {
            if self.roughness_rq > 0.0 {
                return RoughnessModel::Hammerstad { rq_m: self.roughness_rq };
            }
            if self.huray_radius > 0.0 && self.huray_ratio > 0.0 {
                return RoughnessModel::Huray { radius_m: self.huray_radius, ratio: self.huray_ratio };
            }
            if self.copper_foil {
                return RoughnessModel::Hammerstad { rq_m: 1.0e-6 };
            }
            return RoughnessModel::None;
        }
        RoughnessModel::from_params(&model, self.roughness_rq, self.huray_radius, self.huray_ratio)
            .unwrap_or(RoughnessModel::None)
    }

    /// True when surface resistance dissipates electromagnetic power (`!lossless` with `R_s > 0` or dispersive model).
    #[inline]
    pub fn is_lossy(&self) -> bool {
        !self.lossless && (self.r_s > 0.0 || self.is_dispersive_eval())
    }

    /// Evaluates `(R_s, L_k_sq)` at `study_freq_hz` (Hz), honoring `self.f_ref` when `self.f_ref > 0.0`
    /// and computing normal-metal `Z_s(omega) = (1 + i) sqrt(omega * mu_0 * mu_r / (2 * sigma))` with roughness
    /// or arbitrary-purity BCS `Z_s(omega, T)` when active.
    #[inline]
    pub fn eval_zs_at(&self, study_freq_hz: f64) -> (f64, f64) {
        let f_eval = if self.f_ref > 0.0 { self.f_ref } else { study_freq_hz };
        if let Some(sigma) = self.sigma.filter(|&s| s > 0.0) {
            if f_eval > 0.0 {
                let (r_s, l_k_sq) =
                    normal_metal_surface_impedance(sigma, self.mu_r.max(1e-300), f_eval, self.roughness());
                return (if self.lossless { 0.0 } else { r_s }, l_k_sq);
            }
        }
        if let Some(ref sc) = self.bcs {
            if f_eval > 0.0 {
                let fm = FilmModel::parse(&self.film_model).unwrap_or(FilmModel::TwoSided);
                if let Ok(ev) = bcs_surface_impedance(sc, f_eval, self.temperature, self.thickness, fm) {
                    return (if self.lossless { 0.0 } else { ev.r_s }, ev.l_k_sq);
                }
            }
        }
        (if self.lossless { 0.0 } else { self.r_s }, self.l_k_sq)
    }
}

/// 2D cylindrical asymptotic outer boundary condition (`du/dn + (1/(2r)) u = 0`) for waveguide `modes` (`PCB-A-4`).
#[derive(Clone, Debug, PartialEq)]
pub struct OpenBc {
    pub labels: Vec<i32>,
    pub origin: Option<[f64; 3]>,
    pub eps_ext: f64,
}

/// Lumped Josephson junction / nonlinear port boundary condition (`cavity` and `driven` studies).
#[derive(Clone, Debug, PartialEq)]
pub struct LumpedJjBc {
    pub labels: Vec<i32>,
    pub name: String,
    pub l_j: f64,
    pub e_j_hz: f64,
    pub c_j: f64,
    pub e_l_hz: f64,
    pub phi_ext_rad: f64,
    pub n_g: f64,
    pub squid_asymmetry: Option<f64>,
    pub direction: [f64; 3],
    pub formulation: String,
}

impl LumpedJjBc {
    /// Converts this lumped Josephson junction to its unified [`BranchModel`] representation,
    /// combining `L_j` / `E_j_Hz` and parallel `E_l_Hz` consistently with linear cavity/driven assembly.
    pub fn to_branch_model(&self) -> BranchModel {
        let (l_j_res, _) = resolve_jj_l_and_ej(self.l_j, self.e_j_hz);
        let inv_l = jj_inv_l_tot(l_j_res, self.e_l_hz);
        let l_j_h = if inv_l > 0.0 { 1.0 / inv_l } else { 0.0 };
        let e_j_hz = if l_j_h > 0.0 { jj_flux_scale() / l_j_h } else { 0.0 };
        BranchModel::JosephsonJunction { l_j_h, c_j_f: self.c_j.max(0.0), r_j_ohm: 0.0, e_j_hz, squid_flux_phi0: 0.0 }
    }
}

/// Lumped sheet port boundary condition (`cavity` and `driven` studies).
#[derive(Clone, Debug, PartialEq)]
pub struct LumpedPortBc {
    pub labels: Vec<i32>,
    pub name: String,
    pub z0: f64,
    pub direction: [f64; 3],
    pub complex_damping: bool,
    pub mode: String,
}

impl LumpedPortBc {
    /// Converts this lumped sheet port to its unified [`BranchModel`] representation.
    pub fn to_branch_model(&self) -> BranchModel {
        BranchModel::TheveninPort { z0_ohm: self.z0, source_v: [0.0, 0.0] }
    }

    /// Converts this lumped sheet port with an optional [`LumpedPortSource`] to [`BranchModel`].
    pub fn to_branch_model_with_source(&self, source: Option<&LumpedPortSource>) -> BranchModel {
        match source {
            Some(s) => BranchModel::TheveninPort { z0_ohm: s.z_source.unwrap_or(self.z0), source_v: s.v_source },
            None => self.to_branch_model(),
        }
    }
}

/// 2D boundary-mode waveguide port boundary condition (`driven` study).
#[derive(Clone, Debug, PartialEq)]
pub struct WavePortBc {
    pub labels: Vec<i32>,
    pub name: String,
    pub mode: usize,
    pub n_eff_guess: Option<f64>,
    pub z0_ohm: Option<f64>,
    pub tem: bool,
    pub interior: bool,
    pub direction: Option<[f64; 3]>,
}

/// Connection topology of a lumped passive sheet element.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum LumpedElementTopology {
    #[default]
    Parallel,
    Series,
    PiNetwork,
    TabulatedSParam,
}

/// Passive lumped RLC, Pi-network, or tabulated S-parameter sheet boundary condition (`cavity` and `driven` studies).
#[derive(Clone, Debug, PartialEq)]
pub struct LumpedElementBc {
    pub labels: Vec<i32>,
    pub name: String,
    /// Resistance in Ohms (`0.0` means absent/not connected: open in parallel, short in series).
    pub r_ohm: f64,
    /// Inductance in Henries (`0.0` means absent).
    pub l_h: f64,
    /// Capacitance in Farads (`0.0` means absent).
    pub c_f: f64,
    /// Series resistance of a `PiNetwork` branch in Ohms.
    pub r_series_ohm: f64,
    /// Series inductance of a `PiNetwork` branch in Henries.
    pub l_series_h: f64,
    /// Series capacitance of a `PiNetwork` branch in Farads.
    pub c_series_f: f64,
    /// Start-terminal shunt conductance of a `PiNetwork` branch in Siemens.
    pub g_shunt_start_s: f64,
    /// Start-terminal shunt capacitance of a `PiNetwork` branch in Farads.
    pub c_shunt_start_f: f64,
    /// End-terminal shunt conductance of a `PiNetwork` branch in Siemens.
    pub g_shunt_end_s: f64,
    /// End-terminal shunt capacitance of a `PiNetwork` branch in Farads.
    pub c_shunt_end_f: f64,
    /// Parsed Touchstone S-parameter network (`TabulatedSParam` topology).
    pub touchstone: Option<TouchstoneNetwork>,
    /// Optional reference impedance override in Ohms (`0.0` keeps the Touchstone header impedance).
    pub z0_ohm: f64,
    pub topology: LumpedElementTopology,
    pub direction: [f64; 3],
    pub mode: String,
}

impl Default for LumpedElementBc {
    fn default() -> Self {
        Self {
            labels: Vec::new(),
            name: String::new(),
            r_ohm: 0.0,
            l_h: 0.0,
            c_f: 0.0,
            r_series_ohm: 0.0,
            l_series_h: 0.0,
            c_series_f: 0.0,
            g_shunt_start_s: 0.0,
            c_shunt_start_f: 0.0,
            g_shunt_end_s: 0.0,
            c_shunt_end_f: 0.0,
            touchstone: None,
            z0_ohm: 0.0,
            topology: LumpedElementTopology::Parallel,
            direction: [1.0, 0.0, 0.0],
            mode: "single".to_string(),
        }
    }
}

fn touchstone_is_lossy(net: &TouchstoneNetwork) -> bool {
    const LOSS_TOL_SQ: f64 = 1.0e-9;
    net.freqs_hz.iter().any(|&f| {
        let s = net.s_matrix_at(f);
        if net.n_ports == 1 {
            (1.0 - s[0][0].norm_sqr()).abs() > LOSS_TOL_SQ
        } else {
            // ||I - S^H S||_F^2 > tol^2 catches any dissipation in a passive 2-port matrix.
            let mut shs = [[0.0_f64; 4]; 2];
            for r in 0..2 {
                for c in 0..2 {
                    let mut re = 0.0;
                    let mut im = 0.0;
                    for k in 0..2 {
                        let a = s[k][r].conj();
                        let b = s[k][c];
                        let p = a * b;
                        re += p.re;
                        im += p.im;
                    }
                    shs[r][c * 2] = (if r == c { 1.0 } else { 0.0 }) - re;
                    shs[r][c * 2 + 1] = -im;
                }
            }
            let norm_sq: f64 = shs.iter().flatten().map(|v| v * v).sum();
            norm_sq > LOSS_TOL_SQ * LOSS_TOL_SQ
        }
    })
}

impl LumpedElementBc {
    /// Converts this passive lumped element to its unified [`BranchModel`] representation.
    pub fn to_branch_model(&self) -> BranchModel {
        match self.topology {
            LumpedElementTopology::Parallel => {
                BranchModel::Rlc { r_ohm: self.r_ohm, l_h: self.l_h, c_f: self.c_f, series: false }
            }
            LumpedElementTopology::Series => {
                BranchModel::Rlc { r_ohm: self.r_ohm, l_h: self.l_h, c_f: self.c_f, series: true }
            }
            LumpedElementTopology::PiNetwork => BranchModel::PiNetwork {
                r_series_ohm: self.r_series_ohm,
                l_series_h: self.l_series_h,
                c_series_f: self.c_series_f,
                g_shunt_start_s: self.g_shunt_start_s,
                c_shunt_start_f: self.c_shunt_start_f,
                g_shunt_end_s: self.g_shunt_end_s,
                c_shunt_end_f: self.c_shunt_end_f,
            },
            LumpedElementTopology::TabulatedSParam => {
                if let Some(ref net) = self.touchstone {
                    let z0 = if self.z0_ohm > 0.0 { self.z0_ohm } else { net.z0_ohm };
                    BranchModel::TabulatedSParam {
                        name: net.name.clone(),
                        z0_ohm: z0,
                        n_ports: net.n_ports,
                        freqs_hz: net.freqs_hz.clone(),
                        s_params: net.s_params.clone(),
                    }
                } else {
                    BranchModel::TabulatedSParam {
                        name: self.name.clone(),
                        z0_ohm: if self.z0_ohm > 0.0 { self.z0_ohm } else { 50.0 },
                        n_ports: 1,
                        freqs_hz: vec![1.0],
                        s_params: vec![vec![[0.0, 0.0]]],
                    }
                }
            }
        }
    }

    /// Returns the effective [`TouchstoneNetwork`] with `z0_ohm` override applied when `self.z0_ohm > 0.0`.
    pub fn effective_touchstone(&self) -> Option<TouchstoneNetwork> {
        self.touchstone.as_ref().map(|net| {
            let mut out = net.clone();
            if self.z0_ohm > 0.0 {
                out.z0_ohm = self.z0_ohm;
            }
            out
        })
    }

    /// True when the passive element contains resistive loss or non-unitary scattering dissipation.
    pub fn has_loss(&self) -> bool {
        match self.topology {
            LumpedElementTopology::Parallel | LumpedElementTopology::Series => self.r_ohm > 0.0,
            LumpedElementTopology::PiNetwork => {
                self.r_series_ohm > 0.0 || self.g_shunt_start_s > 0.0 || self.g_shunt_end_s > 0.0
            }
            LumpedElementTopology::TabulatedSParam => self.touchstone.as_ref().is_some_and(touchstone_is_lossy),
        }
    }
}

/// Optional Thevenin / Norton source excitation attached to a [`LumpedPortBc`] (`PCBD-8`).
#[derive(Clone, Debug, PartialEq)]
pub struct LumpedPortSource {
    /// Complex open-circuit voltage phasor `[V_re, V_im]` (Volts).
    pub v_source: [f64; 2],
    /// Optional internal source impedance in Ohms (`None` uses the port `z0`; `Some(0.0)` is an ideal voltage source).
    pub z_source: Option<f64>,
}

/// Zero-thickness 2D material sheet boundary/interface condition (`"sheet_2d"`, ADR 137).
///
/// Assembles the penetrable tangential surface conductivity jump form
/// $$a_{2\text{D}}(\mathbf{w}, \mathbf{E}) = +i\omega\mu_0 \int_{\Gamma_{2\text{D}}} \mathbf{w}_t \cdot (\boldsymbol{\sigma}_{2\text{D}}(\mathbf{x})\,\mathbf{E}_t)\,\mathrm{d}S$$
/// on deduplicated interior/exterior facets with zero auxiliary DOFs and no Dirichlet clamp on $\mathbf{E}_t$.
#[derive(Clone, Debug, PartialEq)]
pub struct Sheet2dBc {
    pub labels: Vec<i32>,
    /// Optional domain-label pairs `(domains_a, domains_b)` when `bc.on` names an interior region interface
    /// (`"a|b"` or `"interface(a, b)"`) whose interior 1D edges are not emitted into `SimplexMesh::facets` by the 2D mesher.
    pub interface_domains: Vec<(Vec<i32>, Vec<i32>)>,
    /// Underlying 2D material sheet model (loaded from `[sheet_2d]` in a library material or constructed from inline BC parameters).
    pub sheet: femcore::material::Sheet2d,
    /// Optional explicit inline principal-axis complex conductivity override `[[su_re, su_im], [sv_re, sv_im]]` in Siemens.
    pub inline_sigma_uv: Option<[[f64; 2]; 2]>,
    /// Gate oxide capacitance per unit area $C_{\text{ox}}$ in $\text{F/m}^2$ ($0$ when electrostatically ungated).
    pub c_ox: f64,
    /// Charge-neutrality-point gate potential offset $V_{\text{CNP}}$ in Volts.
    pub v_cnp: f64,
    /// Uniform gate potential bias $V_{\text{gate}}$ in Volts used when no spatially varying `"potential"` field is imported.
    pub v_gate: f64,
    /// Optional reference frequency $f_{\text{ref}}$ in $\text{Hz}$ ($0$ uses the study reference frequency).
    pub f_ref: f64,
}

impl Sheet2dBc {
    /// Whether this 2D sheet has a non-symmetric conductivity tensor ($\sigma_{uv} \neq \sigma_{vu}$, e.g. Hall bias $B_0 \neq 0$).
    pub fn is_non_symmetric(&self) -> bool {
        self.inline_sigma_uv.is_none() && self.sheet.is_non_symmetric()
    }

    /// Whether this 2D sheet's conductivity tensor varies with frequency $\omega$.
    pub fn is_frequency_dependent(&self) -> bool {
        self.inline_sigma_uv.is_none() && self.sheet.is_frequency_dependent()
    }

    /// True when the Hermitian part $\frac{1}{2}(\boldsymbol{\sigma}_{2\text{D}} + \boldsymbol{\sigma}_{2\text{D}}^H)$ is non-zero
    /// (or electrostatic gating $C_{\text{ox}} > 0$ can activate conductive loss).
    pub fn has_loss(&self, freq_hz: f64) -> bool {
        if self.c_ox > 0.0 {
            return true;
        }
        self.eval_tensor_at(freq_hz, None, None).ok().is_some_and(|s| {
            let h00 = s[0][0].re;
            let h11 = s[1][1].re;
            let h01 = femcore::linalg::csr::c(0.5, 0.0) * (s[0][1] + s[1][0].conj());
            h00.abs() > 1e-15 || h11.abs() > 1e-15 || h01.norm() > 1e-15
        })
    }

    /// Evaluates the $2 \times 2$ tangential surface conductivity tensor $\boldsymbol{\sigma}_{2\text{D}}$ in Siemens (`S`)
    /// at frequency `freq_hz` ($\text{Hz}$), optional local temperature `local_temp_k` ($\text{K}$),
    /// and optional local electrostatic potential `local_potential_v` ($\text{V}$, e.g. interpolated from `dfs.V`).
    pub fn eval_tensor_at(
        &self,
        freq_hz: f64,
        local_temp_k: Option<f64>,
        local_potential_v: Option<f64>,
    ) -> Result<[[femcore::linalg::csr::C; 2]; 2], String> {
        use femcore::linalg::csr::c;
        let f_eval = if self.f_ref > 0.0 { self.f_ref } else { freq_hz };
        let omega = 2.0 * std::f64::consts::PI * f_eval.max(1.0);

        if let Some([[su_re, su_im], [sv_re, sv_im]]) = self.inline_sigma_uv {
            let su = c(su_re, su_im);
            let sv = c(sv_re, sv_im);
            let (s, co) = self.sheet.theta_rad.sin_cos();
            let c2 = co * co;
            let s2 = s * s;
            let cs = co * s;
            let s_xx = su * c2 + sv * s2;
            let s_yy = su * s2 + sv * c2;
            let s_xy = (su - sv) * cs;
            return Ok([[s_xx, s_xy], [s_xy, s_yy]]);
        }

        let mu_c_override = if self.c_ox > 0.0 {
            let v_eff = local_potential_v.unwrap_or(self.v_gate);
            let v_f = match &self.sheet.model {
                femcore::material::Sheet2dModel::KuboGraphene { v_f, .. } => *v_f,
                _ => femcore::material::DEFAULT_GRAPHENE_VF,
            };
            let (_n_s, mu_c_j) =
                femcore::material::chemical_potential_from_gate_potential(v_eff, self.v_cnp, self.c_ox, v_f)?;
            Some(mu_c_j)
        } else {
            None
        };

        let t = self.sheet.eval_tensor(omega, local_temp_k, mu_c_override, None)?;
        Ok([
            [c(t[0][0].re, t[0][0].im), c(t[0][1].re, t[0][1].im)],
            [c(t[1][0].re, t[1][0].im), c(t[1][1].re, t[1][1].im)],
        ])
    }
}

/// Floquet diffraction port on a planar unit-cell face (`driven` study, FR-36): Rayleigh harmonics `|m| <= m_max`,
/// `|n| <= n_max` (`None` = automatic: every propagating order at `f_max` plus one evanescent ring).
#[derive(Clone, Debug, PartialEq)]
pub struct DiffractionPortBc {
    pub labels: Vec<i32>,
    pub name: String,
    pub m_max: Option<i32>,
    pub n_max: Option<i32>,
}

/// Per-domain temperature-dependent optical/microwave permittivity evaluator resolved from the material library
/// for spatially varying photothermal `temperature` imports (ADR 139, FR-38).
#[derive(Clone, Debug)]
pub struct ThermoOpticDomain {
    pub spec: std::sync::Arc<femcore::material::MaterialSpec>,
    pub euler_deg: [f64; 3],
    pub wavelength_m: Option<f64>,
    pub frequency_hz: Option<f64>,
}

impl PartialEq for ThermoOpticDomain {
    fn eq(&self, other: &Self) -> bool {
        self.spec.name == other.spec.name
            && self.euler_deg == other.euler_deg
            && self.wavelength_m == other.wavelength_m
            && self.frequency_hz == other.frequency_hz
            && self.spec.to_toml() == other.spec.to_toml()
    }
}

impl ThermoOpticDomain {
    /// Evaluates global-frame `(eps_re, eps_im_loss)` at `temp_k` (K).
    pub fn eval_at(&self, temp_k: f64) -> Result<Option<(femcore::material::M3, femcore::material::M3)>, String> {
        let tk = Some(temp_k);
        let has_em_section = self.spec.dielectric.is_some()
            || self.spec.electrical.permittivity.is_some()
            || self.spec.electrical.conductivity.is_some();
        if let (Some(_), Some(lam)) = (&self.spec.optical, self.wavelength_m.filter(|&l| l <= 3e-4 || !has_em_section))
        {
            let eps_g = self.spec.optical_permittivity(lam, tk, self.euler_deg).map_err(|e| e.to_string())?;
            let re = [
                [eps_g[0][0].re, eps_g[0][1].re, eps_g[0][2].re],
                [eps_g[1][0].re, eps_g[1][1].re, eps_g[1][2].re],
                [eps_g[2][0].re, eps_g[2][1].re, eps_g[2][2].re],
            ];
            let im = [
                [-eps_g[0][0].im, -eps_g[0][1].im, -eps_g[0][2].im],
                [-eps_g[1][0].im, -eps_g[1][1].im, -eps_g[1][2].im],
                [-eps_g[2][0].im, -eps_g[2][1].im, -eps_g[2][2].im],
            ];
            return Ok(Some((re, im)));
        }
        if let Some(pair) = self.spec.complex_microwave_permittivity(self.frequency_hz, tk, None, false, self.euler_deg)
        {
            return Ok(Some(pair));
        }
        Ok(None)
    }

    pub fn has_loss(&self) -> bool {
        let t_ref = self.spec.reference_temperature.unwrap_or(293.15);
        self.eval_at(t_ref).ok().flatten().is_some_and(|(re, im)| is_lossy_eps_pair(&re, &im))
    }
}

/// True when `eps = re - i * im` is non-Hermitian (`eps != eps^H`), i.e. has a non-zero dissipative anti-Hermitian part
/// (distinguishing true electromagnetic absorption from lossless Hermitian gyrotropy where `re` is symmetric and `im` is skew-symmetric).
#[inline]
pub fn is_lossy_eps_pair(re: &femcore::material::M3, im: &femcore::material::M3) -> bool {
    for a in 0..3 {
        for b in 0..3 {
            if (im[a][b] + im[b][a]).abs() > 1e-15 || (re[a][b] - re[b][a]).abs() > 1e-15 {
                return true;
            }
        }
    }
    false
}

/// Equality-comparable wrapper around [`nyx_physics::TransferredField`] for cross-mesh slice sampling (`ADR 135`, `ADR 140`).
#[derive(Clone, Debug)]
pub struct ImportedTransfer(pub nyx_physics::TransferredField);

impl PartialEq for ImportedTransfer {
    fn eq(&self, other: &Self) -> bool {
        self.0.physics == other.0.physics
            && self.0.field == other.0.field
            && self.0.order == other.0.order
            && self.0.components == other.0.components
            && self.0.values == other.0.values
            && self.0.domain_names == other.0.domain_names
            && femcore::transfer::same_exchange_mesh(&self.0.mesh, &other.0.mesh)
    }
}

/// Cross-section eigenmode search strategy for 3D `eme` slices (`WS-3.3`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EmeModeSelection {
    /// Solve the `n_modes` eigenmodes closest to caller `n_target` (legacy default).
    #[default]
    Nearest,
    /// Compute per-slice `n_max_domain` and solve downward from `n_max_domain + 0.05`
    /// so highest-index guided modes are captured automatically across wide-to-narrow tapers.
    HighestGuided,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Problem {
    /// element order, 1 or 2 (up to 8 for high-order 3D `cavity`)
    pub order: usize,
    /// Optional per-cell polynomial orders for variable-order `hp` 3D `cavity` (`empty` = uniform `order`).
    pub cell_orders: Vec<u8>,
    pub study: Study,
    /// `eps_r` and `mu_r` per domain (scalars, or crystal tensors in `aniso`), absorbing layers in `pml`
    pub materials: Materials,
    /// Floquet-periodic boundary pairs (cavity study)
    pub periodic: Vec<Periodic>,
    /// boundary numbers of magnetic walls (cavity study): perfect magnetic conductor, the natural condition of the curl-curl form, so
    /// the field is left free on them instead of having its tangential part set to zero. A mirror plane that keeps the modes even
    /// under the reflection (tangential E even, E normal odd) is one of these.
    pub pmc: Vec<i32>,
    /// boundary numbers of explicit PEC walls or interior 2D PEC sheets
    pub pec: Vec<i32>,
    /// superconducting / resistive surface-impedance boundary conditions
    pub surface_impedance: Vec<SurfaceImpedanceBc>,
    /// 2D cylindrical asymptotic open boundary conditions (waveguide `modes`)
    pub open: Vec<OpenBc>,
    /// lumped Josephson junction boundary conditions (cavity / driven study)
    pub lumped_jj: Vec<LumpedJjBc>,
    /// lumped port boundary conditions (cavity / driven study)
    pub lumped_ports: Vec<LumpedPortBc>,
    /// passive lumped RLC sheet elements (cavity / driven study)
    pub lumped_elements: Vec<LumpedElementBc>,
    /// optional Thevenin / Norton source excitations keyed by lumped port name
    pub lumped_port_sources: BTreeMap<String, LumpedPortSource>,
    /// first-order Silver-Müller radiation absorbing boundary face labels
    pub radiation: Vec<i32>,
    /// waveguide port boundary conditions (driven / eme study)
    pub waveports: Vec<WavePortBc>,
    /// zero-thickness 2D material sheet boundary/interface conditions
    pub sheet_2d: Vec<Sheet2dBc>,
    /// optional spatially varying electrostatic potential field V(r) (Volts) imported from `nyx-dfs` (`"potential"`)
    pub imported_potential: Option<Vec<f64>>,
    /// Floquet diffraction ports (driven study, FR-36)
    pub diffraction_ports: Vec<DiffractionPortBc>,
    /// scattered-field analytical excitations (driven study, FR-36)
    pub excitations: Vec<crate::excitation::ExcitationSpec>,
    /// optional 1-based domain label -> region name mapping from `ProblemSpec::materials`
    pub domain_names: BTreeMap<i32, String>,
    /// optional midplane PEC/PMC symmetry condition on `x = 0` and/or `z = 0`
    pub symmetry: Symmetry,
    /// global-frame real dispersive permittivity derivative `Re(d(omega * eps_r) / d(omega))` per domain label
    /// when evaluated from a material's `[optical]` dispersion model; domains absent here fall back to static `Re(eps_r)`
    pub d_omega_eps: BTreeMap<i32, [[f64; 3]; 3]>,
    /// optional `[interfaces.{ma,ms,sa}]` TLS surface-loss parameters resolved from the material library
    pub tls_interfaces: Option<TlsInterfaces>,
    /// optional spatially varying nodal or cellwise temperature field (K) imported from `dfs.T`
    pub temperature_field: Option<Vec<f64>>,
    /// optional domain-filtered per-cell temperature vector (K) populated by cross-mesh `Ctx::transferred_inputs` (`ADR 135`)
    pub cell_temperatures: Option<Vec<f64>>,
    /// optional un-resampled cross-mesh source temperature field (`ADR 135` / `ADR 140`) for exact 2D EME slice sampling
    pub transferred_temperature: Option<ImportedTransfer>,
    /// optional vertex/P2-sampled cross-mesh temperature field (`K`) for spatially varying `sheet_2d` facets (`ADR 135` / `ADR 137`)
    pub sheet2d_temperature_field: Option<Vec<f64>>,
    /// optional un-resampled cross-mesh source electrostatic potential field (`ADR 135` / `ADR 140`) for 2D EME slice `sheet_2d` gating
    pub transferred_potential: Option<ImportedTransfer>,
    /// optional uniform fallback / reference temperature (K) from `Ctx::temperature` or `ProblemSpec::params["temperature"]`
    pub fallback_temperature: Option<f64>,
    /// per-domain library thermo-optic / temperature-dependent dielectric evaluators
    pub thermo_optic_domains: BTreeMap<i32, ThermoOpticDomain>,
    /// optional spatially varying nodal DC electric field (V/m) imported from `dfs.E` or `sms.E` (`"electric_field"`)
    pub electric_field: Option<Vec<f64>>,
    /// optional domain-filtered per-cell DC electric field `[Ex, Ey, Ez]` (V/m) in wafer axes
    pub cell_electric_field: Option<Vec<[f64; 3]>>,
    /// optional un-resampled cross-mesh source DC electric field (`ADR 135` / `ADR 140` / `ADR 141`) for 2D EME slice EO sampling
    pub transferred_electric_field: Option<ImportedTransfer>,
    /// optional spatially varying nodal mechanical strain field (`m/m`, 6-component solver Voigt) imported from `sms.S` (`"strain"`)
    pub strain_field: Option<Vec<f64>>,
    /// optional domain-filtered per-cell mechanical strain `[Sxx, Syy, Szz, Sxy, Syz, Sxz]` (`m/m`, solver Voigt) in wafer axes
    pub cell_strain: Option<Vec<[f64; 6]>>,
    /// optional un-resampled cross-mesh source mechanical strain field (`ADR 135` / `ADR 140` / `ADR 141`) for 2D EME slice PE sampling
    pub transferred_strain: Option<ImportedTransfer>,
    /// opt-in split-term dispersive Maxwell + rational-PML QNM solver config (`cavity` study, `ADR 0154`)
    pub dispersive_qnm: Option<crate::qnm::DispersiveQnmConfig>,
    /// per-domain analytic dispersion models (`DrudeLorentz`, `Sellmeier`, etc.) used by dispersive QNMs (`ADR 0154`)
    pub domain_dispersions: BTreeMap<i32, crate::qnm::DomainDispersion>,
    /// optional minimum frequency cutoff (Hz) for `Study::Cavity` to filter static DC / low-frequency modes
    pub f_min: Option<f64>,
    /// whether field extraction builds un-averaged per-cell `Solution::cell_fields` (`Ctx::compute_cell_fields`, default `true`)
    pub compute_cell_fields: bool,
    /// solver backend for 3D `cavity` studies (`"auto" | "direct" | "ams_jd" | "mixed_fp32"`, `P7-1`)
    pub cavity_solver: String,
    /// whether 3D `cavity` excludes near-zero static modes (`f < 1e-6 * f_search`, `P3-2`)
    pub cavity_exclude_static: bool,
    /// whether 3D `cavity` omits imaginary damping in Stage 1/2 to solve real symmetric and computes Q perturbatively in Stage 3 (`UX-K1`)
    pub perturbative_q: bool,
    /// whether `axisymmetric_modes` returns an empty result with warning instead of an error when no mode converges (`P2-1`)
    pub axisym_allow_empty: bool,
    /// active permittivity model provenance per library-backed region (`AX-8`)
    pub permittivity_provenance: Vec<nyx_physics::PermittivityChoice>,
    /// optional cylindrical waveguide bend radius in metres along `+x` for conformal bent-mode solving (`Study::Modes`, `C1-1`)
    pub bend_radius: Option<f64>,
    /// optional domain labels filtering 2D waveguide modes by confinement fraction (`Study::Modes`, `UX-E2-1`)
    pub guided_domains: Vec<i32>,
    /// minimum electric-energy fraction in `guided_domains` when filtering 2D waveguide modes (`Study::Modes`, `UX-E2-1`)
    pub min_fraction: f64,
    /// sort 2D waveguide modes by descending `Re(n_eff)` and annotate `mode class N` (`Study::Modes`, `UX-E2-1`)
    pub sort_by_neff: bool,
    /// optional lower bound on `Re(n_eff)` for `Study::Modes` (`WS-3.1`)
    pub min_neff: Option<f64>,
    /// optional upper bound on `Re(n_eff)` for `Study::Modes` (`WS-3.1`)
    pub max_neff: Option<f64>,
    /// retain only guided modes above cladding cutoff (`cladding_n_eff_cutoff + 1e-4` when `min_neff` is `None`)
    pub guided_only: bool,
    /// optional explicit cladding domain IDs used to compute `cladding_n_eff_cutoff` (`WS-3.1`)
    pub cladding_domains: Option<Vec<i32>>,
    /// optional explicit finite-width terminal coordinates `[start, end, width_m]` from `lumped_branch` keyed by branch name
    pub branch_geoms: BTreeMap<String, BranchTerminalGeom>,
    /// cross-section mode selection strategy on `Study::Eme` slices (`"nearest"` | `"highest_guided"`, `WS-3.3`)
    pub eme_mode_selection: EmeModeSelection,
}

impl Problem {
    pub fn new(study: Study, order: usize) -> Problem {
        Problem {
            order,
            cell_orders: vec![],
            study,
            materials: Materials::default(),
            periodic: vec![],
            pmc: vec![],
            pec: vec![],
            surface_impedance: vec![],
            open: vec![],
            lumped_jj: vec![],
            lumped_ports: vec![],
            lumped_elements: vec![],
            lumped_port_sources: BTreeMap::new(),
            radiation: vec![],
            waveports: vec![],
            sheet_2d: vec![],
            imported_potential: None,
            diffraction_ports: vec![],
            excitations: vec![],
            domain_names: BTreeMap::new(),
            symmetry: Symmetry::None,
            d_omega_eps: BTreeMap::new(),
            tls_interfaces: None,
            temperature_field: None,
            cell_temperatures: None,
            transferred_temperature: None,
            sheet2d_temperature_field: None,
            transferred_potential: None,
            fallback_temperature: None,
            thermo_optic_domains: BTreeMap::new(),
            electric_field: None,
            cell_electric_field: None,
            transferred_electric_field: None,
            strain_field: None,
            cell_strain: None,
            transferred_strain: None,
            dispersive_qnm: None,
            domain_dispersions: BTreeMap::new(),
            f_min: None,
            compute_cell_fields: true,
            cavity_solver: "auto".into(),
            cavity_exclude_static: false,
            perturbative_q: false,
            axisym_allow_empty: false,
            permittivity_provenance: vec![],
            bend_radius: None,
            guided_domains: vec![],
            min_fraction: 0.0,
            sort_by_neff: false,
            min_neff: None,
            max_neff: None,
            guided_only: false,
            cladding_domains: None,
            branch_geoms: BTreeMap::new(),
            eme_mode_selection: EmeModeSelection::Nearest,
        }
    }

    /// Sets the optional minimum frequency cutoff `f_min` (Hz) for `Study::Cavity`.
    pub fn with_f_min(mut self, f_min: f64) -> Self {
        self.f_min = (f_min > 0.0).then_some(f_min);
        self
    }

    /// True when physical dielectric, surface-impedance, 2D sheet, resistive lumped-element, or radiation dissipation is active.
    pub fn has_loss(&self) -> bool {
        let f_ref = self.study.reference_freq();
        self.materials.has_complex_permittivity()
            || self.materials.has_conductive_loss()
            || self.surface_impedance.iter().any(SurfaceImpedanceBc::is_lossy)
            || self.thermo_optic_domains.values().any(ThermoOpticDomain::has_loss)
            || self.sheet_2d.iter().any(|s| s.has_loss(f_ref))
            || self.lumped_elements.iter().any(LumpedElementBc::has_loss)
            || !self.radiation.is_empty()
    }

    /// Returns a clone with bulk Ohmic conductivity `sigma` folded into imaginary permittivity
    /// `Delta eps_r_im = sigma / (2 * pi * freq_hz * eps_0)` for fixed-frequency EM solvers.
    pub fn with_conductive_loss_at(&self, freq_hz: f64) -> Self {
        let mut out = self.clone();
        out.materials = self.materials.with_conductive_loss_at(freq_hz);
        out
    }

    /// Returns a fixed-point modal frequency `f_mode` (Hz) when at least one dynamic dispersive
    /// (`sigma` or BCS `[superconducting]` with `f_ref <= 0`) `surface_impedance` BC is active and the physical
    /// eigenmode nearest `f_eval` shifted by more than `1e-4` relative to `f_eval`.
    pub fn fixed_point_ibc_freq(&self, f_eval: f64, freqs_hz: impl IntoIterator<Item = f64>) -> Option<f64> {
        if f_eval <= 0.0
            || !self.surface_impedance.iter().any(|b| b.is_dispersive_eval() && !b.f_ref_fixed && b.f_ref <= 0.0)
        {
            return None;
        }
        let best = freqs_hz
            .into_iter()
            .filter(|&f| f.is_finite() && f > 1e-6 * f_eval)
            .min_by(|a, b| (a - f_eval).abs().total_cmp(&(b - f_eval).abs()))?;
        (((best - f_eval).abs() / f_eval) > 1e-4).then_some(best)
    }

    /// True when a spatially varying imported `temperature_field` (or cross-mesh `cell_temperatures` / `transferred_temperature`) drives at least one thermo-optic domain.
    pub fn has_spatially_varying_temp(&self) -> bool {
        (self.temperature_field.is_some() || self.cell_temperatures.is_some() || self.transferred_temperature.is_some())
            && !self.thermo_optic_domains.is_empty()
    }

    /// True when an imported DC `electric_field` or mechanical `strain` perturbs at least one electro-optic (`r^S`) or photoelastic (`p`) domain.
    pub fn has_eo_or_pe_perturbation(&self) -> bool {
        let has_eo = (self.electric_field.is_some()
            || self.cell_electric_field.is_some()
            || self.transferred_electric_field.is_some())
            && self.materials.aniso.values().any(|a| a.electro_optic.is_some());
        let has_pe = (self.strain_field.is_some() || self.cell_strain.is_some() || self.transferred_strain.is_some())
            && self.materials.aniso.values().any(|a| a.photoelastic.is_some());
        has_eo || has_pe
    }

    /// True when any cell-wise permittivity perturbation (thermo-optic, electro-optic, or photoelastic) is active.
    pub fn has_cell_material_perturbation(&self) -> bool {
        self.has_spatially_varying_temp() || self.has_eo_or_pe_perturbation()
    }

    /// Pre-rotates crystal-frame electro-optic `r^S_Ik` (`6x3`) and photoelastic `p_IJ` (`6x6`) tensors
    /// into the global wafer frame (in textbook Voigt order `(xx, yy, zz, yz, xz, xy)`) per domain label.
    pub fn domain_eo_pe_global(&self) -> BTreeMap<i32, (Option<[[f64; 3]; 6]>, Option<femcore::material::M6>)> {
        let mut out = BTreeMap::new();
        for (&dom, an) in &self.materials.aniso {
            if an.electro_optic.is_some() || an.photoelastic.is_some() {
                let r_g = an
                    .electro_optic
                    .as_ref()
                    .map(|r| femcore::material::coupled::electro_optic_global(r, an.euler_deg));
                let p_g =
                    an.photoelastic.as_ref().map(|p| femcore::material::coupled::photoelastic_global(p, an.euler_deg));
                out.insert(dom, (r_g, p_g));
            }
        }
        out
    }

    /// Evaluates cell-averaged DC electric field `[Ex, Ey, Ez]` (V/m) in wafer axes across `nc` cells with vertex accessor `cell_verts`.
    pub fn eval_cell_electric_field_with<'a>(
        &self,
        nc: usize,
        nv: usize,
        dim: usize,
        mut cell_verts: impl FnMut(usize) -> &'a [u32],
    ) -> Option<Vec<[f64; 3]>> {
        if let Some(ref ce) = self.cell_electric_field {
            if ce.len() == nc {
                return Some(ce.clone());
            }
        }
        let ef = self.electric_field.as_ref()?;
        if ef.is_empty() {
            return None;
        }
        let mut out = vec![[0.0; 3]; nc];
        if ef.len() == 3 * nc {
            for ci in 0..nc {
                out[ci] = [ef[3 * ci], ef[3 * ci + 1], ef[3 * ci + 2]];
            }
            return Some(out);
        }
        if ef.len() == 2 * nc && dim == 2 {
            for ci in 0..nc {
                out[ci] = [ef[2 * ci], 0.0, ef[2 * ci + 1]];
            }
            return Some(out);
        }
        let n_nodes = if ef.len() % 3 == 0 && (dim == 3 || ef.len() / 3 >= nv && ef.len() % 2 != 0) {
            3
        } else if dim == 2 && ef.len() >= 2 * nv && ef.len() % 2 == 0 {
            2
        } else if ef.len() >= 3 * nv && ef.len() % 3 == 0 {
            3
        } else {
            return None;
        };
        for ci in 0..nc {
            let cv = cell_verts(ci);
            let inv_n = 1.0 / (cv.len().max(1) as f64);
            let mut acc = [0.0; 3];
            for &v in cv {
                let idx = v as usize;
                if n_nodes == 2 {
                    if 2 * idx + 1 < ef.len() {
                        acc[0] += ef[2 * idx];
                        acc[2] += ef[2 * idx + 1];
                    }
                } else if 3 * idx + 2 < ef.len() {
                    acc[0] += ef[3 * idx];
                    acc[1] += ef[3 * idx + 1];
                    acc[2] += ef[3 * idx + 2];
                }
            }
            out[ci] = [acc[0] * inv_n, acc[1] * inv_n, acc[2] * inv_n];
        }
        Some(out)
    }

    /// Evaluates cell-averaged mechanical strain `[Sxx, Syy, Szz, Sxy, Syz, Sxz]` (m/m, solver Voigt) in wafer axes across `nc` cells.
    pub fn eval_cell_strain_with<'a>(
        &self,
        nc: usize,
        nv: usize,
        mut cell_verts: impl FnMut(usize) -> &'a [u32],
    ) -> Option<Vec<[f64; 6]>> {
        if let Some(ref cs) = self.cell_strain {
            if cs.len() == nc {
                return Some(cs.clone());
            }
        }
        let sf = self.strain_field.as_ref()?;
        if sf.is_empty() {
            return None;
        }
        let mut out = vec![[0.0; 6]; nc];
        if sf.len() == 6 * nc {
            for ci in 0..nc {
                out[ci] = [sf[6 * ci], sf[6 * ci + 1], sf[6 * ci + 2], sf[6 * ci + 3], sf[6 * ci + 4], sf[6 * ci + 5]];
            }
            return Some(out);
        }
        if sf.len() >= 6 * nv && sf.len() % 6 == 0 {
            for ci in 0..nc {
                let cv = cell_verts(ci);
                let inv_n = 1.0 / (cv.len().max(1) as f64);
                let mut acc = [0.0; 6];
                for &v in cv {
                    let idx = v as usize;
                    if 6 * idx + 5 < sf.len() {
                        for k in 0..6 {
                            acc[k] += sf[6 * idx + k];
                        }
                    }
                }
                for k in 0..6 {
                    out[ci][k] = acc[k] * inv_n;
                }
            }
            return Some(out);
        }
        None
    }

    /// Evaluates unstretched global-frame `(eps_re, eps_im_loss)` per cell of `mesh`, applying local cell-averaged
    /// temperatures from `self.cell_temperatures` or `self.temperature_field` on any domain in `self.thermo_optic_domains`,
    /// and electro-optic / photoelastic perturbations `\Delta \boldsymbol{\varepsilon}_r = -\boldsymbol{\varepsilon}_r \Delta(\boldsymbol{\varepsilon}_r^{-1}) \boldsymbol{\varepsilon}_r`.
    pub fn cell_complex_permittivity(
        &self,
        mesh: &Discretisation,
    ) -> Result<Vec<(femcore::material::M3, femcore::material::M3)>, String> {
        let mut tens = self.materials.cell_complex_permittivity(mesh, Some(1.0))?;
        let nc = mesh.n_cells();
        let nv = mesh.n_points();
        if !self.thermo_optic_domains.is_empty() {
            if let Some(ct) = self.cell_temperatures.as_ref().filter(|v| v.len() == nc) {
                for ci in 0..nc {
                    let dom = mesh.cell_labels[ci];
                    let Some(td) = self.thermo_optic_domains.get(&dom) else { continue };
                    let tc = ct[ci];
                    if tc > 0.0 && tc.is_finite() {
                        if let Some(pair) = td.eval_at(tc)? {
                            tens[ci] = pair;
                        }
                    }
                }
            } else if let Some(tf) = self.temperature_field.as_ref().filter(|v| !v.is_empty()) {
                for ci in 0..nc {
                    let dom = mesh.cell_labels[ci];
                    let Some(td) = self.thermo_optic_domains.get(&dom) else { continue };
                    let tc = if tf.len() == nc {
                        tf[ci]
                    } else if tf.len() >= nv {
                        let cv = mesh.cell(ci);
                        cv.iter().map(|&v| tf[v as usize]).sum::<f64>() / (cv.len() as f64)
                    } else {
                        continue;
                    };
                    if tc > 0.0 && tc.is_finite() {
                        if let Some(pair) = td.eval_at(tc)? {
                            tens[ci] = pair;
                        }
                    }
                }
            }
        }
        if self.has_eo_or_pe_perturbation() {
            let eo_pe = self.domain_eo_pe_global();
            let cell_e = if let Some(ce) = self.cell_electric_field.as_ref().filter(|v| v.len() == nc) {
                Some(ce.clone())
            } else if let Some(ref ef) = self.electric_field {
                let n1 = nv;
                let n2 = mesh.n_dofs(2);
                let (ord, ncomp) = if ef.len() == 2 * n2 && mesh.dim == 2 {
                    (2, 2)
                } else if ef.len() == 3 * n2 {
                    (2, 3)
                } else if ef.len() == 2 * n1 && mesh.dim == 2 {
                    (1, 2)
                } else if ef.len() == 3 * n1 {
                    (1, 3)
                } else {
                    (0, 0)
                };
                if ord > 0 {
                    let nloc = mesh.nloc(ord);
                    let mut dofs = Vec::new();
                    let mut out = vec![[0.0; 3]; nc];
                    for ci in 0..nc {
                        mesh.cell_dofs(ci, ord, &mut dofs);
                        let mut acc = [0.0; 3];
                        for &gd in dofs.iter().take(nloc) {
                            if ncomp == 2 {
                                acc[0] += ef[2 * gd];
                                acc[2] += ef[2 * gd + 1];
                            } else {
                                acc[0] += ef[3 * gd];
                                acc[1] += ef[3 * gd + 1];
                                acc[2] += ef[3 * gd + 2];
                            }
                        }
                        let inv_n = 1.0 / (nloc as f64);
                        out[ci] = [acc[0] * inv_n, acc[1] * inv_n, acc[2] * inv_n];
                    }
                    Some(out)
                } else {
                    self.eval_cell_electric_field_with(nc, nv, mesh.dim, |ci| mesh.cell(ci))
                }
            } else {
                None
            };
            let cell_s = if let Some(cs) = self.cell_strain.as_ref().filter(|v| v.len() == nc) {
                Some(cs.clone())
            } else if let Some(ref sf) = self.strain_field {
                let n1 = nv;
                let n2 = mesh.n_dofs(2);
                let ord = if sf.len() == 6 * n2 {
                    2
                } else if sf.len() == 6 * n1 {
                    1
                } else {
                    0
                };
                if ord > 0 {
                    let nloc = mesh.nloc(ord);
                    let mut dofs = Vec::new();
                    let mut out = vec![[0.0; 6]; nc];
                    for ci in 0..nc {
                        mesh.cell_dofs(ci, ord, &mut dofs);
                        let mut acc = [0.0; 6];
                        for &gd in dofs.iter().take(nloc) {
                            for k in 0..6 {
                                acc[k] += sf[6 * gd + k];
                            }
                        }
                        let inv_n = 1.0 / (nloc as f64);
                        for k in 0..6 {
                            out[ci][k] = acc[k] * inv_n;
                        }
                    }
                    Some(out)
                } else {
                    self.eval_cell_strain_with(nc, nv, |ci| mesh.cell(ci))
                }
            } else {
                None
            };
            for ci in 0..nc {
                let dom = mesh.cell_labels[ci];
                let Some((r_g, p_g)) = eo_pe.get(&dom) else { continue };
                let e_dc = cell_e.as_ref().map(|v| &v[ci]);
                let s_dc = cell_s.as_ref().map(|v| &v[ci]);
                let d_eps =
                    femcore::material::coupled::delta_eps_eo_pe(&tens[ci].0, r_g.as_ref(), p_g.as_ref(), e_dc, s_dc);
                for a in 0..3 {
                    for b in 0..3 {
                        tens[ci].0[a][b] += d_eps[a][b];
                    }
                }
            }
        }
        Ok(tens)
    }

    /// Best-available temperature slice (`K`) for spatially varying `sheet_2d` evaluation:
    /// prefers cross-mesh vertex/P2-sampled `sheet2d_temperature_field` over `temperature_field`.
    pub fn sheet2d_temperature(&self) -> Option<&[f64]> {
        self.sheet2d_temperature_field.as_deref().or(self.temperature_field.as_deref())
    }

    /// Populates domain-aware cross-mesh `cell_temperatures` and quadratic `imported_potential` from
    /// `ctx.transferred_inputs` when the exporting physics was solved on a different mesh (`ADR 135`).
    /// When `ctx.transferred_inputs` is empty or `is_same_mesh(mesh)` is true, this is a zero-cost no-op.
    pub fn apply_transferred_inputs(&mut self, mesh: &nyx_physics::Mesh, ctx: &Ctx) -> Result<(), Error> {
        fn with_transferred_source<R>(
            tf: &nyx_physics::TransferredField,
            ncomp: usize,
            f: impl FnOnce(&femcore::transfer::TransferIndex<'_>, femcore::transfer::SourceField<'_>) -> Result<R, Error>,
        ) -> Result<R, Error> {
            if !tf.mesh.is_pure_simplex() {
                let src_mixed = tf.source_mixed()?;
                let (space, dofs) = tf.infer_mixed_source_space(&src_mixed);
                let idx = femcore::transfer::TransferIndex::new(
                    femcore::transfer::SourceMesh::Mixed(&src_mixed),
                    &tf.domain_names,
                    femcore::transfer::TransferOptions::default(),
                )
                .map_err(|e| Error::from_kernel(e.to_string()))?;
                let field =
                    femcore::transfer::SourceField::MixedNodal { dofs: &dofs, space, values: &tf.values, ncomp };
                f(&idx, field)
            } else {
                let src_disc = match &tf.discretisation {
                    Some(d) => d.clone(),
                    None => std::sync::Arc::new(nyx_physics::discretise(&tf.mesh)?),
                };
                let idx = femcore::transfer::TransferIndex::new(
                    femcore::transfer::SourceMesh::Simplex(src_disc.as_ref()),
                    &tf.domain_names,
                    femcore::transfer::TransferOptions::default(),
                )
                .map_err(|e| Error::from_kernel(e.to_string()))?;
                let field = femcore::transfer::SourceField::Nodal { values: &tf.values, ncomp, order: tf.order };
                f(&idx, field)
            }
        }

        if self.fallback_temperature.is_none() {
            self.fallback_temperature = ctx.temperature;
        }
        if ctx.transferred_inputs.is_empty() {
            return Ok(());
        }
        let mixed = nyx_physics::discretise_mixed(mesh)?;
        let use_mixed = !mixed.is_pure_simplex() || (mesh.dim() == 2 && !mixed.edge_nodes.is_empty());

        if let Some(tf) = ctx.transferred_inputs.get("temperature") {
            if !tf.is_same_mesh(mesh) {
                self.transferred_temperature = Some(ImportedTransfer(tf.clone()));
                let ncomp = tf.components.max(1);
                let fallback_t = ctx.temperature.unwrap_or(293.15);
                with_transferred_source(tf, ncomp, |src_idx, src_field| {
                    if use_mixed {
                        let nc = mixed.n_cells();
                        let dim = mixed.dim;
                        let mut ct = Vec::with_capacity(nc);
                        for ci in 0..nc {
                            let dom = mixed.cell_labels[ci];
                            let cv = mixed.cell(ci);
                            let mut xc = [0.0_f64; 3];
                            for &v in cv {
                                let p = mixed.point(v as usize);
                                for k in 0..dim {
                                    xc[k] += p[k];
                                }
                            }
                            let inv_n = 1.0 / (cv.len().max(1) as f64);
                            for xk in xc.iter_mut().take(dim) {
                                *xk *= inv_n;
                            }
                            let tc = if let Some(dname) = self.domain_names.get(&dom) {
                                let ev = src_idx
                                    .eval_at_points(&src_field, &xc[..dim], &[Some(dname.as_str())])
                                    .map_err(|e| Error::from_kernel(e.to_string()))?;
                                if ev.found.first().copied() == Some(true) {
                                    ev.values[0]
                                } else {
                                    fallback_t
                                }
                            } else {
                                fallback_t
                            };
                            ct.push(tc);
                        }
                        self.cell_temperatures = Some(ct);
                    } else {
                        let d = nyx_physics::discretise(mesh)?;
                        let nc = d.n_cells();
                        let nloc1 = d.nloc(1);
                        let sampled = src_idx
                            .sample_cell_nodes(&src_field, &d, &self.domain_names, 1)
                            .map_err(|e| Error::from_kernel(e.to_string()))?;
                        let mut ct = Vec::with_capacity(nc);
                        for ci in 0..nc {
                            let base = ci * nloc1;
                            let mut sum = 0.0;
                            let mut cnt = 0usize;
                            for a in 0..nloc1 {
                                if sampled.found[base + a] {
                                    sum += sampled.values[base + a];
                                    cnt += 1;
                                }
                            }
                            ct.push(if cnt > 0 { sum / (cnt as f64) } else { fallback_t });
                        }
                        self.cell_temperatures = Some(ct);
                    }
                    if !self.sheet_2d.is_empty() {
                        let s2d_temps = if use_mixed {
                            let nv = mixed.n_points();
                            let dim = mixed.dim;
                            let mut coords = Vec::with_capacity(nv * dim);
                            for v in 0..nv {
                                coords.extend_from_slice(&mixed.point(v)[..dim]);
                            }
                            let ev = src_idx
                                .eval_at_points(&src_field, &coords, &[])
                                .map_err(|e| Error::from_kernel(e.to_string()))?;
                            (0..nv)
                                .map(|v| if ev.found.get(v).copied() == Some(true) { ev.values[v] } else { fallback_t })
                                .collect()
                        } else {
                            let d = nyx_physics::discretise(mesh)?;
                            let coords = d.dof_coordinates(2);
                            let n2 = d.n_dofs(2);
                            let ev = src_idx
                                .eval_at_points(&src_field, &coords, &[])
                                .map_err(|e| Error::from_kernel(e.to_string()))?;
                            (0..n2)
                                .map(|i| if ev.found.get(i).copied() == Some(true) { ev.values[i] } else { fallback_t })
                                .collect()
                        };
                        self.sheet2d_temperature_field = Some(s2d_temps);
                    }
                    Ok(())
                })?;
            }
        }

        if let Some(tf) = ctx.transferred_inputs.get("potential") {
            if !tf.is_same_mesh(mesh) && !self.sheet_2d.is_empty() {
                self.transferred_potential = Some(ImportedTransfer(tf.clone()));
                let ncomp = tf.components.max(1);
                with_transferred_source(tf, ncomp, |src_idx, src_field| {
                    if use_mixed {
                        let nv = mixed.n_points();
                        let dim = mixed.dim;
                        let mut coords = Vec::with_capacity(nv * dim);
                        for v in 0..nv {
                            coords.extend_from_slice(&mixed.point(v)[..dim]);
                        }
                        let ev = src_idx
                            .eval_at_points(&src_field, &coords, &[])
                            .map_err(|e| Error::from_kernel(e.to_string()))?;
                        self.imported_potential = Some(ev.values);
                    } else {
                        let d = nyx_physics::discretise(mesh)?;
                        let coords = d.dof_coordinates(2);
                        let ev = src_idx
                            .eval_at_points(&src_field, &coords, &[])
                            .map_err(|e| Error::from_kernel(e.to_string()))?;
                        let mut sheet_verts = std::collections::BTreeSet::new();
                        let mut seen_e = std::collections::BTreeSet::new();
                        for sh in &self.sheet_2d {
                            if d.dim == 2 {
                                for (va, vb) in crate::ibc::collect_sheet2d_edges_2d_simplex(&d, sh, &mut seen_e) {
                                    sheet_verts.insert(va as usize);
                                    sheet_verts.insert(vb as usize);
                                }
                            } else {
                                for f in 0..d.n_facets() {
                                    if sh.labels.contains(&d.facet_labels[f]) {
                                        for &v in d.facet(f) {
                                            sheet_verts.insert(v as usize);
                                        }
                                    }
                                }
                            }
                        }
                        if let Some(&bad_v) = sheet_verts.iter().find(|&&v| !ev.found.get(v).copied().unwrap_or(false))
                        {
                            return Err(Error::invalid(format!(
                                "the potential imported onto 'ems' does not cover sheet_2d vertex {bad_v} (check `active_domains` of the electrostatic mesh)"
                            )));
                        }
                        self.imported_potential = Some(ev.values);
                    }
                    Ok(())
                })?;
            }
        }

        if let Some(tf) = ctx.transferred_inputs.get("electric_field") {
            if !tf.is_same_mesh(mesh) {
                self.transferred_electric_field = Some(ImportedTransfer(tf.clone()));
                let ncomp = tf.components.max(1);
                with_transferred_source(tf, ncomp, |src_idx, src_field| {
                    if use_mixed {
                        let nc = mixed.n_cells();
                        let dim = mixed.dim;
                        let mut ce = vec![[0.0; 3]; nc];
                        for ci in 0..nc {
                            let dom = mixed.cell_labels[ci];
                            if !self.materials.aniso.get(&dom).is_some_and(|a| a.electro_optic.is_some()) {
                                continue;
                            }
                            let Some(dname) = self.domain_names.get(&dom) else { continue };
                            let cv = mixed.cell(ci);
                            let mut pts = Vec::with_capacity((cv.len() + 1) * dim);
                            let mut xc = [0.0; 3];
                            for &v in cv {
                                let p = mixed.point(v as usize);
                                pts.extend_from_slice(&p[..dim]);
                                for k in 0..dim {
                                    xc[k] += p[k];
                                }
                            }
                            for xk in xc.iter_mut().take(dim) {
                                *xk /= cv.len().max(1) as f64;
                            }
                            pts.extend_from_slice(&xc[..dim]);
                            let npts = cv.len() + 1;
                            let dom_filters = vec![Some(dname.as_str()); npts];
                            let ev = src_idx
                                .eval_at_points(&src_field, &pts, &dom_filters)
                                .map_err(|e| Error::from_kernel(e.to_string()))?;
                            let mut acc = [0.0; 3];
                            let mut cnt = 0usize;
                            for p_idx in 0..npts {
                                if ev.found.get(p_idx).copied() == Some(true) {
                                    let base = p_idx * ncomp;
                                    if ncomp == 2 && dim == 2 {
                                        acc[0] += ev.values[base];
                                        acc[2] += ev.values[base + 1];
                                    } else if ncomp >= 3 {
                                        acc[0] += ev.values[base];
                                        acc[1] += ev.values[base + 1];
                                        acc[2] += ev.values[base + 2];
                                    }
                                    cnt += 1;
                                }
                            }
                            if cnt > 0 {
                                let inv = 1.0 / (cnt as f64);
                                ce[ci] = [acc[0] * inv, acc[1] * inv, acc[2] * inv];
                            }
                        }
                        self.cell_electric_field = Some(ce);
                    } else {
                        let d = nyx_physics::discretise(mesh)?;
                        let nc = d.n_cells();
                        let nloc2 = d.nloc(2);
                        let sampled = src_idx
                            .sample_cell_nodes(&src_field, &d, &self.domain_names, 2)
                            .map_err(|e| Error::from_kernel(e.to_string()))?;
                        let mut ce = vec![[0.0; 3]; nc];
                        for ci in 0..nc {
                            let base_pt = ci * nloc2;
                            let mut acc = [0.0; 3];
                            let mut cnt = 0usize;
                            for a in 0..nloc2 {
                                let pt_idx = base_pt + a;
                                if sampled.found[pt_idx] {
                                    let v_base = pt_idx * ncomp;
                                    if ncomp == 2 && d.dim == 2 {
                                        acc[0] += sampled.values[v_base];
                                        acc[2] += sampled.values[v_base + 1];
                                    } else if ncomp >= 3 {
                                        acc[0] += sampled.values[v_base];
                                        acc[1] += sampled.values[v_base + 1];
                                        acc[2] += sampled.values[v_base + 2];
                                    }
                                    cnt += 1;
                                }
                            }
                            if cnt > 0 {
                                let inv = 1.0 / (cnt as f64);
                                ce[ci] = [acc[0] * inv, acc[1] * inv, acc[2] * inv];
                            }
                        }
                        self.cell_electric_field = Some(ce);
                    }
                    Ok(())
                })?;
            }
        }

        if let Some(tf) = ctx.transferred_inputs.get("strain") {
            if !tf.is_same_mesh(mesh) {
                self.transferred_strain = Some(ImportedTransfer(tf.clone()));
                let ncomp = tf.components.max(1);
                with_transferred_source(tf, ncomp, |src_idx, src_field| {
                    if use_mixed {
                        let nc = mixed.n_cells();
                        let dim = mixed.dim;
                        let mut cs = vec![[0.0; 6]; nc];
                        for ci in 0..nc {
                            let dom = mixed.cell_labels[ci];
                            if !self.materials.aniso.get(&dom).is_some_and(|a| a.photoelastic.is_some()) {
                                continue;
                            }
                            let Some(dname) = self.domain_names.get(&dom) else { continue };
                            let cv = mixed.cell(ci);
                            let mut pts = Vec::with_capacity((cv.len() + 1) * dim);
                            let mut xc = [0.0; 3];
                            for &v in cv {
                                let p = mixed.point(v as usize);
                                pts.extend_from_slice(&p[..dim]);
                                for k in 0..dim {
                                    xc[k] += p[k];
                                }
                            }
                            for xk in xc.iter_mut().take(dim) {
                                *xk /= cv.len().max(1) as f64;
                            }
                            pts.extend_from_slice(&xc[..dim]);
                            let npts = cv.len() + 1;
                            let dom_filters = vec![Some(dname.as_str()); npts];
                            let ev = src_idx
                                .eval_at_points(&src_field, &pts, &dom_filters)
                                .map_err(|e| Error::from_kernel(e.to_string()))?;
                            let mut acc = [0.0; 6];
                            let mut cnt = 0usize;
                            for p_idx in 0..npts {
                                if ev.found.get(p_idx).copied() == Some(true) && ncomp >= 6 {
                                    let base = p_idx * ncomp;
                                    for k in 0..6 {
                                        acc[k] += ev.values[base + k];
                                    }
                                    cnt += 1;
                                }
                            }
                            if cnt > 0 {
                                let inv = 1.0 / (cnt as f64);
                                for k in 0..6 {
                                    cs[ci][k] = acc[k] * inv;
                                }
                            }
                        }
                        self.cell_strain = Some(cs);
                    } else {
                        let d = nyx_physics::discretise(mesh)?;
                        let nc = d.n_cells();
                        let nloc2 = d.nloc(2);
                        let sampled = src_idx
                            .sample_cell_nodes(&src_field, &d, &self.domain_names, 2)
                            .map_err(|e| Error::from_kernel(e.to_string()))?;
                        let mut cs = vec![[0.0; 6]; nc];
                        for ci in 0..nc {
                            let base_pt = ci * nloc2;
                            let mut acc = [0.0; 6];
                            let mut cnt = 0usize;
                            for a in 0..nloc2 {
                                let pt_idx = base_pt + a;
                                if sampled.found[pt_idx] && ncomp >= 6 {
                                    let v_base = pt_idx * ncomp;
                                    for k in 0..6 {
                                        acc[k] += sampled.values[v_base + k];
                                    }
                                    cnt += 1;
                                }
                            }
                            if cnt > 0 {
                                let inv = 1.0 / (cnt as f64);
                                for k in 0..6 {
                                    cs[ci][k] = acc[k] * inv;
                                }
                            }
                        }
                        self.cell_strain = Some(cs);
                    }
                    Ok(())
                })?;
            }
        }
        Ok(())
    }

    /// Global-frame unstretched `Re(d(omega * eps_r) / d(omega))` tensor for every cell of `mesh`,
    /// falling back to static `Re(eps_r)` on domains without an `[optical]` dispersion entry in `d_omega_eps`.
    pub fn cell_d_omega_eps(&self, mesh: &Discretisation) -> Result<Vec<[[f64; 3]; 3]>, String> {
        let static_re = self.materials.cell_tensor(mesh, TensorKind::Permittivity, Some(1.0))?;
        Ok((0..mesh.n_cells())
            .map(|ci| {
                let dom = mesh.cell_labels[ci];
                self.d_omega_eps.get(&dom).copied().unwrap_or(static_re[ci])
            })
            .collect())
    }

    /// Every number the user can type must be finite: NaN or infinity does not stop a factorisation, it flows into every field.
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
        let study_bad = match &self.study {
            Study::Modes { freq, n_target, .. } => (!freq.is_finite())
                .then_some("frequency")
                .or((!n_target.is_finite()).then_some("target effective index")),
            Study::Bloch { freq, n_target, .. } => {
                (!freq.is_finite()).then_some("frequency").or((!n_target.is_finite()).then_some("target Bloch index"))
            }
            Study::AxisymmetricModes { f_search, .. } | Study::Cavity { f_search, .. } => {
                (!f_search.is_finite()).then_some("search frequency")
            }
            Study::BlochBands(ref bb) => (!bb.kx.is_finite()
                || !bb.kz.is_finite()
                || !bb.ky.is_finite()
                || !bb.f_search.is_finite()
                || bb.k_path.iter().any(|k| !k.kx.is_finite() || !k.kz.is_finite()))
            .then_some("bloch_bands parameters"),
            Study::Driven { f_min, f_max, freqs_hz, prom_tol, seed_freqs_hz, blr_tol, aaa_tol, .. } => (!f_min
                .is_finite())
            .then_some("minimum frequency")
            .or((!f_max.is_finite()).then_some("maximum frequency"))
            .or(prom_tol.is_some_and(|t| !t.is_finite()).then_some("PROM tolerance"))
            .or((!blr_tol.is_finite()).then_some("BLR tolerance"))
            .or((!aaa_tol.is_finite()).then_some("AAA tolerance"))
            .or(freqs_hz.as_ref().is_some_and(|v| v.iter().any(|f| !f.is_finite())).then_some("freqs_hz"))
            .or(seed_freqs_hz.iter().any(|f| !f.is_finite()).then_some("seed_freqs_hz")),
            Study::Eme { freq, n_target, grid, y_range, port_z0_ohm, .. } => (!freq.is_finite())
                .then_some("frequency")
                .or((!n_target.is_finite()).then_some("target effective index"))
                .or((!port_z0_ohm.is_finite()).then_some("port reference impedance"))
                .or(y_range.is_some_and(|r| !r[0].is_finite() || !r[1].is_finite()).then_some("y_range"))
                .or((!grid.is_finite()).then_some("EME grid specification")),
            Study::NonlinearDriven(s) => (!s.is_finite()).then_some("nonlinear_driven study parameters"),
            Study::NonlinearModes(s) => (!s.is_finite()).then_some("nonlinear_modes study parameters"),
            Study::Dgtd(ref cfg) => (!cfg.is_finite()).then_some("DGTD configuration"),
            Study::Fdtd(cfg) => {
                cfg.check_finite()?;
                None
            }
            Study::PlanarIe(ref cfg) => (!cfg.is_finite()).then_some("planar_ie configuration"),
        };
        if let Some(what) = study_bad {
            return Err(format!("the study's {what} is NaN or infinite"));
        }
        if let Some(fm) = self.f_min {
            if !fm.is_finite() {
                return Err("the study's minimum frequency is NaN or infinite".into());
            }
        }
        if let Some(br) = self.bend_radius {
            if !br.is_finite() || br == 0.0 {
                return Err("modes: bend_radius must be a non-zero finite number".into());
            }
        }
        if !self.min_fraction.is_finite() {
            return Err("modes: min_fraction must be finite".into());
        }
        for ibc in &self.surface_impedance {
            for (k, v) in [
                ("L_k_sq", ibc.l_k_sq),
                ("R_s", ibc.r_s),
                ("mu_r", ibc.mu_r),
                ("thickness", ibc.thickness),
                ("temperature", ibc.temperature),
                ("f_ref", ibc.f_ref),
                ("roughness_rq", ibc.roughness_rq),
                ("huray_radius", ibc.huray_radius),
                ("huray_ratio", ibc.huray_ratio),
            ] {
                if !v.is_finite() {
                    return Err(format!("surface_impedance parameter '{k}' is {v}: it must be a finite number"));
                }
            }
            if let Some(s) = ibc.sigma {
                if !s.is_finite() {
                    return Err(format!("surface_impedance parameter 'sigma' is {s}: it must be a finite number"));
                }
            }
            if let Some(ref sc) = ibc.bcs {
                for (k, v) in [
                    ("tc", Some(sc.tc)),
                    ("gap_0", sc.gap_0),
                    ("lambda_l", sc.lambda_l),
                    ("xi_0", sc.xi_0),
                    ("mean_free_path", sc.mean_free_path),
                    ("sigma_n", sc.sigma_n),
                    ("dynes_gamma", sc.dynes_gamma),
                    ("r_res", sc.r_res),
                    ("x_qp_floor", sc.x_qp_floor),
                ] {
                    if let Some(x) = v {
                        if !x.is_finite() {
                            return Err(format!(
                                "surface_impedance BCS parameter '{k}' is {x}: it must be a finite number"
                            ));
                        }
                    }
                }
            }
        }
        for op in &self.open {
            if let Some(o) = op.origin {
                if o.iter().any(|x| !x.is_finite()) {
                    return Err("open boundary 'origin' contains NaN or infinity".into());
                }
            }
            if !op.eps_ext.is_finite() {
                return Err(format!("open boundary parameter 'eps_ext' is {}: it must be a finite number", op.eps_ext));
            }
        }
        for jj in &self.lumped_jj {
            for (k, v) in [
                ("L_j", jj.l_j),
                ("E_j_Hz", jj.e_j_hz),
                ("C_j", jj.c_j),
                ("E_l_Hz", jj.e_l_hz),
                ("phi_ext_rad", jj.phi_ext_rad),
                ("n_g", jj.n_g),
                ("direction[0]", jj.direction[0]),
                ("direction[1]", jj.direction[1]),
                ("direction[2]", jj.direction[2]),
            ] {
                if !v.is_finite() {
                    return Err(format!("lumped_jj '{}' parameter '{k}' is {v}: it must be a finite number", jj.name));
                }
            }
            if let Some(d) = jj.squid_asymmetry {
                if !d.is_finite() {
                    return Err(format!(
                        "lumped_jj '{}' parameter 'squid_asymmetry' is {d}: it must be a finite number",
                        jj.name
                    ));
                }
            }
        }
        for lp in &self.lumped_ports {
            for (k, v) in [
                ("Z_0", lp.z0),
                ("direction[0]", lp.direction[0]),
                ("direction[1]", lp.direction[1]),
                ("direction[2]", lp.direction[2]),
            ] {
                if !v.is_finite() {
                    return Err(format!(
                        "lumped_port '{}' parameter '{k}' is {v}: it must be a finite number",
                        lp.name
                    ));
                }
            }
        }
        for le in &self.lumped_elements {
            for (k, v) in [
                ("r_ohm", le.r_ohm),
                ("l_h", le.l_h),
                ("c_f", le.c_f),
                ("r_series_ohm", le.r_series_ohm),
                ("l_series_h", le.l_series_h),
                ("c_series_f", le.c_series_f),
                ("g_shunt_start_s", le.g_shunt_start_s),
                ("c_shunt_start_f", le.c_shunt_start_f),
                ("g_shunt_end_s", le.g_shunt_end_s),
                ("c_shunt_end_f", le.c_shunt_end_f),
                ("z0_ohm", le.z0_ohm),
                ("direction[0]", le.direction[0]),
                ("direction[1]", le.direction[1]),
                ("direction[2]", le.direction[2]),
            ] {
                if !v.is_finite() {
                    return Err(format!(
                        "lumped_element '{}' parameter '{k}' is {v}: it must be a finite number",
                        le.name
                    ));
                }
            }
            if let Some(ref net) = le.touchstone {
                if !net.z0_ohm.is_finite()
                    || net.freqs_hz.iter().any(|v| !v.is_finite())
                    || net.s_params.iter().flatten().flatten().any(|v| !v.is_finite())
                {
                    return Err(format!(
                        "lumped_element '{}' tabulated Touchstone data contains NaN or infinity",
                        le.name
                    ));
                }
            }
        }
        for (name, bg) in &self.branch_geoms {
            if !bg.width_m.is_finite()
                || bg.start.is_some_and(|p| p.iter().any(|v| !v.is_finite()))
                || bg.end.is_some_and(|p| p.iter().any(|v| !v.is_finite()))
            {
                return Err(format!("lumped_branch '{name}' terminal geometry contains NaN or infinity"));
            }
        }
        for wp in &self.waveports {
            if let Some(ng) = wp.n_eff_guess {
                if !ng.is_finite() {
                    return Err(format!(
                        "waveport '{}' parameter 'n_eff_guess' is {ng}: it must be a finite number",
                        wp.name
                    ));
                }
            }
            if let Some(z0) = wp.z0_ohm {
                if !z0.is_finite() {
                    return Err(format!(
                        "waveport '{}' parameter 'z0_ohm' is {z0}: it must be a finite number",
                        wp.name
                    ));
                }
            }
            if let Some(dir) = wp.direction {
                let dnorm2 = dir[0] * dir[0] + dir[1] * dir[1] + dir[2] * dir[2];
                if !dir[0].is_finite()
                    || !dir[1].is_finite()
                    || !dir[2].is_finite()
                    || !dnorm2.is_finite()
                    || dnorm2 <= 0.0
                {
                    return Err(format!(
                        "waveport '{}' parameter 'direction' must be a finite non-zero 3-vector (got {dir:?})",
                        wp.name
                    ));
                }
            } else if wp.interior {
                return Err(format!(
                    "waveport '{}' with interior=true requires a finite non-zero 'direction' propagation vector [dx, dy, dz]",
                    wp.name
                ));
            }
        }
        for sh in &self.sheet_2d {
            for (k, v) in [
                ("theta_rad", sh.sheet.theta_rad),
                ("c_ox", sh.c_ox),
                ("v_cnp", sh.v_cnp),
                ("v_gate", sh.v_gate),
                ("f_ref", sh.f_ref),
            ] {
                if !v.is_finite() {
                    return Err(format!("sheet_2d parameter '{k}' is {v}: it must be a finite number"));
                }
            }
            if let Some(uv) = &sh.inline_sigma_uv {
                if uv.iter().flatten().any(|v| !v.is_finite()) {
                    return Err("sheet_2d inline conductivity contains NaN or infinity".into());
                }
            }
            match &sh.sheet.model {
                femcore::material::Sheet2dModel::KuboGraphene { mu_c, tau, temperature, v_f, b_0, n_layers } => {
                    for (k, v) in [
                        ("mu_c", *mu_c),
                        ("tau", *tau),
                        ("temperature", *temperature),
                        ("v_f", *v_f),
                        ("b_0", *b_0),
                        ("n_layers", *n_layers),
                    ] {
                        if !v.is_finite() {
                            return Err(format!("sheet_2d parameter '{k}' is {v}: it must be a finite number"));
                        }
                    }
                }
                femcore::material::Sheet2dModel::Anisotropic {
                    sigma_uu_0,
                    sigma_vv_0,
                    sigma_xy_0,
                    poles_u,
                    poles_v,
                    ..
                } => {
                    if !sigma_uu_0[0].is_finite()
                        || !sigma_uu_0[1].is_finite()
                        || !sigma_vv_0[0].is_finite()
                        || !sigma_vv_0[1].is_finite()
                        || !sigma_xy_0[0].is_finite()
                        || !sigma_xy_0[1].is_finite()
                    {
                        return Err("sheet_2d baseline conductivity contains NaN or infinity".into());
                    }
                    for p in poles_u.iter().chain(poles_v.iter()) {
                        if !p.omega_0.is_finite() || !p.gamma.is_finite() || !p.weight.is_finite() {
                            return Err("sheet_2d pole contains NaN or infinity".into());
                        }
                    }
                }
                femcore::material::Sheet2dModel::Tabulated {
                    omega,
                    sigma_uu_re,
                    sigma_uu_im,
                    sigma_vv_re,
                    sigma_vv_im,
                    sigma_xy_re,
                    sigma_xy_im,
                    ..
                } => {
                    if omega.iter().any(|v| !v.is_finite())
                        || sigma_uu_re.iter().any(|v| !v.is_finite())
                        || sigma_uu_im.iter().any(|v| !v.is_finite())
                        || sigma_vv_re.iter().any(|v| !v.is_finite())
                        || sigma_vv_im.iter().any(|v| !v.is_finite())
                        || sigma_xy_re.iter().any(|v| !v.is_finite())
                        || sigma_xy_im.iter().any(|v| !v.is_finite())
                    {
                        return Err("sheet_2d tabulated data contains NaN or infinity".into());
                    }
                }
            }
        }
        if let Some(pot) = &self.imported_potential {
            if pot.iter().any(|v| !v.is_finite()) {
                return Err("imported potential field contains NaN or infinity".into());
            }
        }
        // tensors of anisotropic domains, layers and Floquet phases: scan the printed form, outside quoted strings, for NaN and inf
        for (&dom, mat) in &self.d_omega_eps {
            if mat.iter().flatten().any(|v| !v.is_finite()) {
                return Err(format!("dispersive permittivity derivative of domain {dom} contains NaN or infinity"));
            }
        }
        if let Some(ref tf) = self.temperature_field {
            if tf.iter().any(|v| !v.is_finite()) {
                return Err("imported temperature field contains NaN or infinity".into());
            }
        }
        if let Some(ref ct) = self.cell_temperatures {
            if ct.iter().any(|v| !v.is_finite()) {
                return Err("transferred cell temperature field contains NaN or infinity".into());
            }
        }
        if let Some(ref s2t) = self.sheet2d_temperature_field {
            if s2t.iter().any(|v| !v.is_finite()) {
                return Err("transferred sheet_2d temperature field contains NaN or infinity".into());
            }
        }
        if let Some(ref ef) = self.electric_field {
            if ef.iter().any(|v| !v.is_finite()) {
                return Err("imported electric_field contains NaN or infinity".into());
            }
        }
        if let Some(ref cef) = self.cell_electric_field {
            if cef.iter().flatten().any(|v| !v.is_finite()) {
                return Err("transferred cell electric_field contains NaN or infinity".into());
            }
        }
        if let Some(ref tef) = self.transferred_electric_field {
            if tef.0.values.iter().any(|v| !v.is_finite()) {
                return Err("transferred source electric_field contains NaN or infinity".into());
            }
        }
        if let Some(ref sf) = self.strain_field {
            if sf.iter().any(|v| !v.is_finite()) {
                return Err("imported strain field contains NaN or infinity".into());
            }
        }
        if let Some(ref cs) = self.cell_strain {
            if cs.iter().flatten().any(|v| !v.is_finite()) {
                return Err("transferred cell strain field contains NaN or infinity".into());
            }
        }
        if let Some(ref ts) = self.transferred_strain {
            if ts.0.values.iter().any(|v| !v.is_finite()) {
                return Err("transferred source strain field contains NaN or infinity".into());
            }
        }
        if let Some(ref tt) = self.transferred_temperature {
            if tt.0.values.iter().any(|v| !v.is_finite()) {
                return Err("transferred source temperature field contains NaN or infinity".into());
            }
        }
        if let Some(ref tp) = self.transferred_potential {
            if tp.0.values.iter().any(|v| !v.is_finite()) {
                return Err("transferred source potential field contains NaN or infinity".into());
            }
        }
        if let Some(ft) = self.fallback_temperature {
            if !ft.is_finite() {
                return Err("fallback temperature is NaN or infinite".into());
            }
        }
        if let Some(ref dq) = self.dispersive_qnm {
            if !dq.radius_frac.is_finite() || dq.radius_frac <= 0.0 || dq.radius_frac >= 0.95 {
                return Err(format!("dispersive QNM radius_frac must lie in (0, 0.95), got {}", dq.radius_frac));
            }
            if dq.probe.is_some_and(|p| p.iter().any(|v| !v.is_finite())) {
                return Err("dispersive QNM probe contains NaN or infinity".into());
            }
            if dq.dipole.is_some_and(|d| d.iter().any(|v| !v.is_finite())) {
                return Err("dispersive QNM dipole contains NaN or infinity".into());
            }
            if !dq.nleigs_tol.is_finite() || dq.nleigs_tol <= 0.0 {
                return Err("dispersive QNM nleigs_tol must be finite and positive".into());
            }
        }
        let text = format!(
            "{:?} {:?} {:?} {:?} {:?} {:?}",
            m.aniso, m.pml, self.periodic, self.tls_interfaces, self.excitations, self.diffraction_ports
        );
        if femcore::validate::non_finite_token(&text).is_some() {
            return Err(
                "the problem description contains a NaN or infinite number (an anisotropic material, a layer, a Floquet phase or an interface)"
                    .into(),
            );
        }
        Ok(())
    }
}

fn scalar_tensor_prop(tp: &TensorProp) -> Result<f64, String> {
    match *tp {
        TensorProp::Scalar(v) => Ok(v),
        TensorProp::Diagonal([x, y, z]) => {
            let tol = 1e-12 * x.abs().max(y.abs()).max(z.abs()).max(1.0);
            if (x - y).abs() <= tol && (x - z).abs() <= tol {
                Ok(x)
            } else {
                Err("requires isotropic conductivity".into())
            }
        }
        TensorProp::Uniaxial { perp, par } => {
            let tol = 1e-12 * perp.abs().max(par.abs()).max(1.0);
            if (perp - par).abs() <= tol {
                Ok(perp)
            } else {
                Err("requires isotropic conductivity".into())
            }
        }
        TensorProp::Symmetric(_) => Err("requires isotropic conductivity".into()),
    }
}

fn normal_conductor_from_inline_spec<'a>(
    assign: Option<&'a MaterialAssign>,
    mat_key: &str,
) -> Result<(Option<f64>, Option<f64>, Option<&'a str>), Error> {
    let Some(a) = assign else {
        return Ok((None, None, None));
    };
    let read_scalar = |v: Option<&PropValue>, prop_name: &str| -> Result<Option<f64>, Error> {
        match v {
            None => Ok(None),
            Some(&PropValue::Scalar(x)) => Ok(Some(x)),
            Some(_) => Err(Error::invalid(format!("surface_impedance ('{mat_key}'): '{prop_name}' must be a scalar"))),
        }
    };
    let read_tensor_props =
        |map: &std::collections::BTreeMap<String, PropValue>| -> Result<(Option<f64>, Option<f64>), Error> {
            let sig = read_scalar(map.get("sigma").or_else(|| map.get("sigma_dc")), "sigma")?;
            if let Some(s) = sig {
                if !s.is_finite() || s <= 0.0 {
                    return Err(Error::invalid(format!(
                        "surface_impedance ('{mat_key}'): bulk conductivity must be positive (got {s})"
                    )));
                }
            }
            let mu = read_scalar(map.get("mu_r"), "mu_r")?;
            if let Some(m) = mu {
                if !m.is_finite() || m <= 0.0 {
                    return Err(Error::invalid(format!(
                        "surface_impedance ('{mat_key}'): mu_r must be positive (got {m})"
                    )));
                }
            }
            Ok((sig, mu))
        };
    match a {
        MaterialAssign::Named(n) | MaterialAssign::Oriented { material: n, .. } => Ok((None, None, Some(n.as_str()))),
        MaterialAssign::Props(map) => {
            let sig = map.get("sigma").or_else(|| map.get("sigma_dc")).copied();
            if let Some(s) = sig {
                if !s.is_finite() || s <= 0.0 {
                    return Err(Error::invalid(format!(
                        "surface_impedance ('{mat_key}'): bulk conductivity must be positive (got {s})"
                    )));
                }
            }
            let mu = map.get("mu_r").copied();
            if let Some(m) = mu {
                if !m.is_finite() || m <= 0.0 {
                    return Err(Error::invalid(format!(
                        "surface_impedance ('{mat_key}'): mu_r must be positive (got {m})"
                    )));
                }
            }
            Ok((sig, mu, None))
        }
        MaterialAssign::PropsTensor(map) => {
            let (sig, mu) = read_tensor_props(map)?;
            Ok((sig, mu, None))
        }
        MaterialAssign::Override { material, overrides, .. } => {
            let (sig, mu) = read_tensor_props(overrides)?;
            Ok((sig, mu, Some(material.as_str())))
        }
    }
}

fn superconducting_from_inline_spec(
    assign: Option<&MaterialAssign>,
    mat_key: &str,
) -> Result<Option<Superconducting>, Error> {
    let Some(a) = assign else {
        return Ok(None);
    };
    let read_from_scalars = |get: &dyn Fn(&str) -> Option<f64>| -> Result<Option<Superconducting>, Error> {
        let tc_opt = get("tc");
        let gap_ev = get("gap_0_eV");
        let gap_j = get("gap_0");
        let lambda_l = get("lambda_l").or_else(|| get("lambda_L"));
        let xi_0 = get("xi_0");
        let ell = get("mean_free_path");
        let sigma_n = get("sigma_n");
        let dynes_ev = get("dynes_gamma_eV");
        let dynes_j = get("dynes_gamma");
        let r_res = get("r_res");
        let x_qp = get("x_qp_floor");
        let any_sc = [tc_opt, gap_ev, gap_j, lambda_l, xi_0, ell, sigma_n, dynes_ev, dynes_j, r_res, x_qp]
            .iter()
            .any(Option::is_some);
        if !any_sc {
            return Ok(None);
        }
        let tc = tc_opt.ok_or_else(|| {
            Error::invalid(format!("surface_impedance ('{mat_key}'): inline BCS material requires positive 'tc'"))
        })?;
        if !tc.is_finite() || tc <= 0.0 {
            return Err(Error::invalid(format!("surface_impedance ('{mat_key}'): tc must be positive (got {tc})")));
        }
        Ok(Some(Superconducting {
            tc,
            gap_0: gap_ev.map(|v| v * EV_TO_J).or(gap_j),
            lambda_l,
            xi_0,
            mean_free_path: ell,
            sigma_n,
            dynes_gamma: dynes_ev.map(|v| v * EV_TO_J).or(dynes_j),
            r_res,
            x_qp_floor: x_qp,
            ..Default::default()
        }))
    };
    match a {
        MaterialAssign::Named(_) | MaterialAssign::Oriented { .. } => Ok(None),
        MaterialAssign::Props(map) => read_from_scalars(&|k| map.get(k).copied()),
        MaterialAssign::PropsTensor(map) | MaterialAssign::Override { overrides: map, .. } => {
            read_from_scalars(&|k| match map.get(k) {
                Some(&PropValue::Scalar(x)) => Some(x),
                _ => None,
            })
        }
    }
}

fn pml_dir(text: &str) -> PmlDir {
    match text {
        "plus" => PmlDir::Plus,
        "minus" => PmlDir::Minus,
        _ => PmlDir::Off,
    }
}

fn decode_gap_dir_and_mode(kind: &str, name: &str, p: &Params<'_>) -> Result<([f64; 3], String), Error> {
    let dir_vec = p.vector("direction")?;
    if dir_vec.len() != 3 {
        return Err(Error::invalid(format!("{kind} '{name}': direction must have 3 components")));
    }
    let dnorm = (dir_vec[0] * dir_vec[0] + dir_vec[1] * dir_vec[1] + dir_vec[2] * dir_vec[2]).sqrt();
    if !(dnorm > 0.0 && dnorm.is_finite()) {
        return Err(Error::invalid(format!("{kind} '{name}': direction vector must be non-zero")));
    }
    let direction = [dir_vec[0] / dnorm, dir_vec[1] / dnorm, dir_vec[2] / dnorm];
    let mode = p.text("mode")?;
    if mode != "single" && mode != "cpw_even" {
        return Err(Error::invalid(format!(
            "{kind} '{name}': unknown mode '{mode}' (expected 'single' or 'cpw_even')"
        )));
    }
    Ok((direction, mode))
}

fn check_non_neg_param(kind: &str, name: &str, key: &str, val: f64) -> Result<(), Error> {
    if !(val >= 0.0 && val.is_finite()) {
        return Err(Error::invalid(format!("{kind} '{name}': {key} must be finite and >= 0 (got {val})")));
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn decode_passive_lumped_element(
    kind: &str,
    name: String,
    labels: Vec<i32>,
    study: &Study,
    topology: LumpedElementTopology,
    direction: [f64; 3],
    mode: String,
    p: &Params<'_>,
) -> Result<LumpedElementBc, Error> {
    let r_ohm = p.number("r_ohm")?;
    let l_h = p.number("l_h")?;
    let c_f = p.number("c_f")?;
    let r_series_ohm = p.number("r_series_ohm")?;
    let l_series_h = p.number("l_series_h")?;
    let c_series_f = p.number("c_series_f")?;
    let g_shunt_start_s = p.number("g_shunt_start_s")?;
    let c_shunt_start_f = p.number("c_shunt_start_f")?;
    let g_shunt_end_s = p.number("g_shunt_end_s")?;
    let c_shunt_end_f = p.number("c_shunt_end_f")?;
    let z0_ohm = p.number("z0_ohm")?;
    for (k, v) in [
        ("r_ohm", r_ohm),
        ("l_h", l_h),
        ("c_f", c_f),
        ("r_series_ohm", r_series_ohm),
        ("l_series_h", l_series_h),
        ("c_series_f", c_series_f),
        ("g_shunt_start_s", g_shunt_start_s),
        ("c_shunt_start_f", c_shunt_start_f),
        ("g_shunt_end_s", g_shunt_end_s),
        ("c_shunt_end_f", c_shunt_end_f),
        ("z0_ohm", z0_ohm),
    ] {
        check_non_neg_param(kind, &name, k, v)?;
    }
    let touchstone_text = p.text("touchstone")?;

    let mut touchstone = None;
    match topology {
        LumpedElementTopology::Parallel | LumpedElementTopology::Series => {
            if r_ohm == 0.0 && l_h == 0.0 && c_f == 0.0 {
                return Err(Error::invalid(format!("{kind} '{name}' requires at least one positive R, L, or C value")));
            }
        }
        LumpedElementTopology::PiNetwork => {
            let candidate = LumpedElementBc {
                topology,
                r_series_ohm,
                l_series_h,
                c_series_f,
                g_shunt_start_s,
                c_shunt_start_f,
                g_shunt_end_s,
                c_shunt_end_f,
                ..Default::default()
            };
            candidate.to_branch_model().validate()?;
        }
        LumpedElementTopology::TabulatedSParam => {
            if matches!(study, Study::Cavity { .. }) {
                return Err(Error::Unsupported(
                    "tabulated_sparam lumped_element requires study='driven', not 'cavity'".into(),
                ));
            }
            if !matches!(study, Study::Driven { .. } | Study::PlanarIe(_)) {
                return Err(Error::Unsupported(format!(
                    "tabulated_sparam lumped_element requires study='driven' or 'planar_ie', not '{}'",
                    study.kind()
                )));
            }
            if touchstone_text.trim().is_empty() {
                return Err(Error::invalid(format!(
                    "{kind} '{name}': topology/model 'tabulated_sparam' requires non-empty 'touchstone' text"
                )));
            }
            let mut net = TouchstoneNetwork::parse_str(&name, &touchstone_text)?;
            if z0_ohm > 0.0 {
                net.z0_ohm = z0_ohm;
            }
            if net.n_ports == 2 && mode != "cpw_even" {
                return Err(Error::invalid(format!(
                    "{kind} '{name}': 2-port tabulated_sparam requires mode='cpw_even', got mode='{mode}'"
                )));
            }
            net.to_branch_model().validate()?;
            touchstone = Some(net);
        }
    }

    Ok(LumpedElementBc {
        labels,
        name,
        r_ohm,
        l_h,
        c_f,
        r_series_ohm,
        l_series_h,
        c_series_f,
        g_shunt_start_s,
        c_shunt_start_f,
        g_shunt_end_s,
        c_shunt_end_f,
        touchstone,
        z0_ohm,
        topology,
        direction,
        mode,
    })
}

fn decode_port_z0_and_source(kind: &str, name: &str, p: &Params<'_>) -> Result<(f64, Option<LumpedPortSource>), Error> {
    let z0 = if p.has("Z_0") && p.has("z0_ohm") {
        let a = p.number("Z_0")?;
        let b = p.number("z0_ohm")?;
        if a > 0.0 && b > 0.0 && a.is_finite() && b.is_finite() {
            if (a - b).abs() > 1e-12 * a.max(b) {
                return Err(Error::invalid(format!("{kind} '{name}': Z_0 ({a}) and z0_ohm ({b}) disagree")));
            }
            a
        } else if kind == "lumped_branch" && a > 0.0 && b == 0.0 && a.is_finite() {
            a
        } else if kind == "lumped_branch" && b > 0.0 && b.is_finite() {
            b
        } else {
            return Err(Error::invalid(format!(
                "{kind} '{name}': Z_0 / z0_ohm must be positive (got Z_0={a}, z0_ohm={b})"
            )));
        }
    } else if p.has("z0_ohm") {
        let v = p.number("z0_ohm")?;
        if !(v > 0.0 && v.is_finite()) {
            return Err(Error::invalid(format!("{kind} '{name}': z0_ohm must be positive (got {v})")));
        }
        v
    } else {
        let v = p.number("Z_0")?;
        if !(v > 0.0 && v.is_finite()) {
            return Err(Error::invalid(format!("{kind} '{name}': Z_0 must be positive (got {v})")));
        }
        v
    };
    let source = if p.has("v_source") || p.has("z_source") {
        let v_amp = p.number("v_source")?;
        let phase_deg = p.number("v_source_phase_deg")?;
        if !v_amp.is_finite() || !phase_deg.is_finite() {
            return Err(Error::invalid(format!("{kind} '{name}': v_source and v_source_phase_deg must be finite")));
        }
        let phase_rad = phase_deg.to_radians();
        let z_source = if p.has("z_source") {
            let zs = p.number("z_source")?;
            if !(zs >= 0.0 && zs.is_finite()) {
                return Err(Error::invalid(format!("{kind} '{name}': z_source must be finite and >= 0 (got {zs})")));
            }
            Some(zs)
        } else {
            None
        };
        Some(LumpedPortSource { v_source: [v_amp * phase_rad.cos(), v_amp * phase_rad.sin()], z_source })
    } else {
        None
    };
    Ok((z0, source))
}

fn decode_jj_bc(
    kind: &str,
    name: String,
    labels: Vec<i32>,
    direction: [f64; 3],
    p: &Params<'_>,
) -> Result<LumpedJjBc, Error> {
    let l_j_in = p.number("L_j")?;
    let e_j_in = p.number("E_j_Hz")?;
    let c_j = p.number("C_j")?;
    let e_l_hz = p.number("E_l_Hz")?;
    let phi_ext_rad = p.number("phi_ext_rad")?;
    let n_g = p.number("n_g")?;
    let squid_asymmetry = if p.has("squid_asymmetry") { Some(p.number("squid_asymmetry")?) } else { None };
    if let Some(d) = squid_asymmetry {
        if !d.is_finite() || !(0.0..1.0).contains(&d) {
            return Err(Error::invalid(format!(
                "{kind} '{name}': squid_asymmetry must satisfy 0.0 <= d < 1.0 (got {d})"
            )));
        }
    }
    let (l_j, e_j_hz) = resolve_jj_l_and_ej(l_j_in, e_j_in);
    if l_j <= 0.0 && e_l_hz <= 0.0 && c_j <= 0.0 {
        return Err(Error::invalid(format!("{kind} '{name}' requires a positive L_j, E_j_Hz, E_l_Hz, or C_j")));
    }
    let formulation = p.text("formulation")?;
    if formulation != "rank1" && formulation != "distributed_sheet" {
        return Err(Error::invalid(format!(
            "{kind} '{name}': unknown formulation '{formulation}' (expected 'rank1' or 'distributed_sheet')"
        )));
    }
    Ok(LumpedJjBc { labels, name, l_j, e_j_hz, c_j, e_l_hz, phi_ext_rad, n_g, squid_asymmetry, direction, formulation })
}

/// Parses frequency-sweep bounds (`freqs_hz` or `f_min`/`f_max`/`n_points`) for driven / planar_ie studies.
fn decode_freq_sweep_bounds(study_name: &str, sp: &Params<'_>) -> Result<(Option<Vec<f64>>, f64, f64, usize), Error> {
    let freqs_hz = sp.optional_numbers("freqs_hz")?;
    let (f_min, f_max, n_points) = if let Some(ref fs) = freqs_hz {
        for &f in fs {
            if !(f > 0.0 && f.is_finite()) {
                return Err(Error::invalid(format!(
                    "{study_name} study requires all entries of 'freqs_hz' to be positive finite numbers (got {f})"
                )));
            }
        }
        if fs.windows(2).any(|w| w[1] < w[0]) {
            return Err(Error::invalid(format!(
                "{study_name} study requires 'freqs_hz' to be monotonically ascending"
            )));
        }
        (fs[0], fs[fs.len() - 1], fs.len())
    } else {
        if !sp.has("f_min") || !sp.has("f_max") {
            return Err(Error::invalid(format!(
                "{study_name} study requires either non-empty 'freqs_hz' or both 'f_min' and 'f_max'"
            )));
        }
        let f_min = sp.number("f_min")?;
        let f_max = sp.number("f_max")?;
        if !(f_min > 0.0 && f_max >= f_min) {
            return Err(Error::invalid(format!(
                "{study_name} study requires 0 < f_min <= f_max (got f_min = {f_min}, f_max = {f_max})"
            )));
        }
        let n_points = sp.integer("n_points")?.max(1) as usize;
        (f_min, f_max, n_points)
    };
    Ok((freqs_hz, f_min, f_max, n_points))
}

/// Reads the envelope. The structural checks against the descriptors (`validate_spec`) are the engine's job; this resolves names and
/// selectors with `ctx.resolver` and refuses combinations that need the study (a Floquet pair outside the cavity study).
pub fn decode(spec: &ProblemSpec, ctx: &Ctx) -> Result<Problem, Error> {
    let ems = Ems;
    let studies = ems.studies();
    let sd = studies
        .iter()
        .find(|s| s.kind == spec.study.kind)
        .ok_or_else(|| Error::Unsupported(format!("ems has no study '{}'", spec.study.kind)))?;
    let sp = Params::new(&spec.study.params, &sd.params);
    let study = match sd.kind.as_str() {
        "modes" => Study::Modes {
            freq: sp.number("freq")?,
            n_target: sp.number("n_target")?,
            evanescent: sp.boolean("evanescent")?,
            n_modes: sp.integer("n_modes")?.max(0) as usize,
        },
        "axisymmetric_modes" => Study::AxisymmetricModes {
            f_search: sp.number("f_search")?,
            azimuthal_order: sp.integer("azimuthal_order")?,
            n_modes: sp.integer("n_modes")?.max(0) as usize,
        },
        "cavity" => Study::Cavity { n_modes: sp.integer("n_modes")?.max(0) as usize, f_search: sp.number("f_search")? },
        "bloch" => {
            let freq = sp.number("freq")?;
            if freq <= 0.0 || !freq.is_finite() {
                return Err(Error::invalid(format!("bloch study requires freq > 0 (got {freq})")));
            }
            Study::Bloch {
                freq,
                n_target: sp.number("n_target")?,
                n_modes: sp.integer("n_modes")?.max(0) as usize,
                brillouin_zone: sp.integer("brillouin_zone")?,
            }
        }
        "bloch_bands" => {
            let pol = sp.text("polarization")?;
            if !BLOCH_BANDS_POL_CHOICES.contains(&pol.as_str()) {
                return Err(Error::invalid(format!(
                    "bloch_bands: unknown polarization '{pol}' (expected one of {BLOCH_BANDS_POL_CHOICES:?})"
                )));
            }
            let kx = sp.number("kx")?;
            let kz = sp.number("kz")?;
            let ky = sp.number("ky")?;
            let n_modes = sp.integer("n_modes")?.max(1) as usize;
            let f_search = sp.number("f_search")?;
            let k_path = crate::bloch_bands::parse_bloch_k_path(&sp.text("k_path")?).map_err(Error::invalid)?;
            Study::BlochBands(BlochBandsSpec { polarization: pol, kx, kz, ky, n_modes, f_search, k_path })
        }
        "driven" => {
            let (freqs_hz, f_min, f_max, n_points) = decode_freq_sweep_bounds("driven", &sp)?;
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
            let store_fields_at = sp.numbers("store_fields_at")?;
            for &sf in &store_fields_at {
                if !(sf > 0.0 && sf.is_finite()) {
                    return Err(Error::invalid(format!(
                        "driven study requires all entries of 'store_fields_at' to be positive finite numbers (got {sf})"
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
                store_fields_at,
                solver,
                blr_tol,
                sweep_mode,
                aaa_tol,
            }
        }
        "planar_ie" => {
            let adapt_raw = sp.integer("adapt_passes")?;
            if adapt_raw > 1 {
                return Err(Error::Unsupported(
                    "planar_ie is a fixed-panel 2.5D MoM solver and does not support 'adapt_passes > 1'".into(),
                ));
            }
            let adapt_passes = adapt_raw.max(1) as usize;
            let (freqs_hz, f_min, f_max, n_points) = decode_freq_sweep_bounds("planar_ie", &sp)?;
            let sweep_mode = sp.text("sweep_mode")?;
            if !PLANAR_IE_SWEEP_MODE_CHOICES.contains(&sweep_mode.as_str()) {
                return Err(Error::invalid(format!(
                    "planar_ie study: unknown sweep_mode '{sweep_mode}' (expected one of {PLANAR_IE_SWEEP_MODE_CHOICES:?})"
                )));
            }
            let aaa_tol = sp.number("aaa_tol")?;
            if !aaa_tol.is_finite() || aaa_tol <= 0.0 {
                return Err(Error::invalid(format!("planar_ie study requires finite aaa_tol > 0 (got {aaa_tol})")));
            }
            let max_hdm_raw = sp.integer("max_hdm_solves")?;
            if !(1..=64).contains(&max_hdm_raw) {
                return Err(Error::invalid(format!(
                    "planar_ie study requires 1 <= max_hdm_solves <= 64 (got {max_hdm_raw})"
                )));
            }
            let max_hdm_solves = max_hdm_raw as usize;
            let solver = sp.text("solver")?;
            if !PLANAR_IE_SOLVER_CHOICES.contains(&solver.as_str()) {
                return Err(Error::invalid(format!(
                    "planar_ie study: unknown solver '{solver}' (expected one of {PLANAR_IE_SOLVER_CHOICES:?})"
                )));
            }
            let grid_nx_i = sp.integer("grid_nx")?;
            let grid_ny_i = sp.integer("grid_ny")?;
            if grid_nx_i < 0 || grid_ny_i < 0 {
                return Err(Error::invalid("planar_ie: grid_nx and grid_ny must be >= 0"));
            }
            let grid_nx = grid_nx_i as usize;
            let grid_ny = grid_ny_i as usize;
            for (k, g) in [("grid_nx", grid_nx), ("grid_ny", grid_ny)] {
                if g > 0 && (!g.is_power_of_two() || g < 4) {
                    return Err(Error::invalid(format!(
                        "planar_ie: {k} must be 0 (auto) or a power of two >= 4 (got {g})"
                    )));
                }
            }
            let pole_margin_frac = sp.number("pole_margin_frac")?;
            if !pole_margin_frac.is_finite() || !(0.0..=5.0).contains(&pole_margin_frac) {
                return Err(Error::invalid(format!(
                    "planar_ie: pole_margin_frac must lie in [0, 5] (got {pole_margin_frac})"
                )));
            }
            let enable_pole_deflation = sp.boolean("enable_pole_deflation")?;
            let near_radius_i = sp.integer("near_radius")?;
            if !(1..=8).contains(&near_radius_i) {
                return Err(Error::invalid(format!("planar_ie: near_radius must lie in [1, 8] (got {near_radius_i})")));
            }
            let near_radius = near_radius_i as usize;
            let tol = sp.number("tol")?;
            if !tol.is_finite() || tol <= 0.0 {
                return Err(Error::invalid(format!("planar_ie: tol must be finite > 0 (got {tol})")));
            }
            Study::PlanarIe(PlanarIeSpec {
                f_min,
                f_max,
                n_points,
                freqs_hz,
                sweep_mode,
                aaa_tol,
                max_hdm_solves,
                solver,
                grid_nx,
                grid_ny,
                pole_margin_frac,
                enable_pole_deflation,
                near_radius,
                tol,
                adapt_passes,
            })
        }
        "eme" => {
            let freq = sp.number("freq")?;
            if !(freq > 0.0 && freq.is_finite()) {
                return Err(Error::invalid(format!("eme study requires freq > 0 (got {freq})")));
            }
            let n_target = sp.number("n_target")?;
            let evanescent = sp.boolean("evanescent")?;
            let n_modes = sp.integer("n_modes")?.max(1) as usize;
            let grid = crate::eme::decode_eme_grid(&sp)?;
            let yr = sp.numbers("y_range")?;
            let y_range = if yr.is_empty() {
                None
            } else if yr.len() == 2 {
                if !(yr[0].is_finite() && yr[1].is_finite() && yr[1] > yr[0]) {
                    return Err(Error::invalid(format!(
                        "eme study requires y_range = [y0, y1] with y0 < y1 (got [{}, {}])",
                        yr[0], yr[1]
                    )));
                }
                Some([yr[0], yr[1]])
            } else {
                return Err(Error::invalid(format!(
                    "eme study requires 'y_range' to be empty or [y0, y1] (got {} entries)",
                    yr.len()
                )));
            };
            let port_modes = sp.integer("port_modes")?.max(0) as usize;
            let port_z0_ohm = sp.number("port_z0_ohm")?;
            if !(port_z0_ohm > 0.0 && port_z0_ohm.is_finite()) {
                return Err(Error::invalid(format!(
                    "eme study requires positive finite port_z0_ohm (got {port_z0_ohm})"
                )));
            }
            let rf_str = sp.choice_or_bool("reconstruct_fields", "none", "3d")?;
            let reconstruct_fields = EmeFieldMode::parse(&rf_str).map_err(Error::invalid)?;
            Study::Eme {
                freq,
                n_target,
                evanescent,
                n_modes,
                grid,
                y_range,
                port_modes,
                port_z0_ohm,
                reconstruct_fields,
            }
        }
        "nonlinear_driven" => {
            let freq = sp.number("freq")?;
            if !(freq > 0.0 && freq.is_finite()) {
                return Err(Error::invalid(format!("nonlinear_driven study requires freq > 0 (got {freq})")));
            }
            let freq_2 = sp.number("freq_2")?;
            if !freq_2.is_finite() || freq_2 < 0.0 {
                return Err(Error::invalid(format!("nonlinear_driven study requires freq_2 >= 0 (got {freq_2})")));
            }
            let process = crate::nonlinear::NonlinearProcess::parse(&sp.text("process")?).map_err(Error::invalid)?;
            let continuation =
                crate::nonlinear::NonlinearContinuation::parse(&sp.text("continuation")?).map_err(Error::invalid)?;
            let coupling = crate::nonlinear::Chi2CouplingMode::parse(&sp.text("coupling")?).map_err(Error::invalid)?;
            let nl_solver =
                crate::nonlinear::NonlinearSolverKind::parse(&sp.text("nl_solver")?).map_err(Error::invalid)?;
            let power_w = sp.number("power_w")?;
            let powers_w = sp.numbers("powers_w")?;
            let power_min_w = sp.number("power_min_w")?;
            let power_max_w = sp.number("power_max_w")?;
            if power_w < 0.0 || power_min_w < 0.0 || power_max_w < 0.0 || powers_w.iter().any(|&p| p < 0.0) {
                return Err(Error::invalid("nonlinear_driven optical powers must be non-negative"));
            }
            let n_steps = sp.integer("n_steps")?.max(1) as usize;
            let drive_port = sp.integer("drive_port")?.max(0) as usize;
            let port_powers_w = sp.numbers("port_powers_w")?;
            if port_powers_w.iter().any(|&p| p < 0.0) {
                return Err(Error::invalid("nonlinear_driven 'port_powers_w' entries must be non-negative"));
            }
            let port_phases_rad = sp.numbers("port_phases_rad")?;
            let signal_power_w = sp.number("signal_power_w")?;
            if signal_power_w < 0.0 {
                return Err(Error::invalid("nonlinear_driven 'signal_power_w' must be non-negative"));
            }
            let signal_port = sp.integer("signal_port")?.max(0) as usize;
            let signal_phase_rad = sp.number("signal_phase_rad")?;
            let rtol = sp.number("rtol")?;
            if !(rtol > 0.0 && rtol.is_finite()) {
                return Err(Error::invalid(format!("nonlinear_driven requires positive finite rtol (got {rtol})")));
            }
            let max_it = sp.integer("max_it")?.max(1) as usize;
            let arclength_ds = sp.number("arclength_ds")?;
            if !(arclength_ds > 0.0 && arclength_ds.is_finite()) {
                return Err(Error::invalid("nonlinear_driven requires positive finite arclength_ds"));
            }
            let arclength_max_steps = sp.integer("arclength_max_steps")?.max(1) as usize;
            Study::NonlinearDriven(crate::nonlinear::NonlinearDrivenSpec {
                process,
                freq,
                freq_2,
                power_w,
                powers_w,
                power_min_w,
                power_max_w,
                n_steps,
                drive_port,
                port_powers_w,
                port_phases_rad,
                signal_power_w,
                signal_port,
                signal_phase_rad,
                continuation,
                coupling,
                nl_solver,
                rtol,
                max_it,
                arclength_ds,
                arclength_max_steps,
            })
        }
        "nonlinear_modes" => {
            let freq = sp.number("freq")?;
            if !(freq > 0.0 && freq.is_finite()) {
                return Err(Error::invalid(format!("nonlinear_modes study requires freq > 0 (got {freq})")));
            }
            let n_target = sp.number("n_target")?;
            let evanescent = sp.boolean("evanescent")?;
            let mode_index = sp.integer("mode_index")?.max(1) as usize;
            let power_w = sp.number("power_w")?;
            let powers_w = sp.numbers("powers_w")?;
            if power_w < 0.0 || powers_w.iter().any(|&p| p < 0.0) {
                return Err(Error::invalid("nonlinear_modes optical power must be non-negative"));
            }
            let rtol = sp.number("rtol")?;
            if !(rtol > 0.0 && rtol.is_finite()) {
                return Err(Error::invalid(format!("nonlinear_modes requires positive finite rtol (got {rtol})")));
            }
            let max_it = sp.integer("max_it")?.max(1) as usize;
            Study::NonlinearModes(crate::nonlinear::NonlinearModesSpec {
                freq,
                n_target,
                evanescent,
                mode_index,
                power_w,
                powers_w,
                rtol,
                max_it,
            })
        }
        "dgtd" => {
            let mut cfg = crate::dgtd::decode_dgtd(&sp, ctx)?;
            let has_port_bc =
                spec.bcs.iter().any(|b| matches!(b.kind.as_str(), "waveport" | "lumped_port" | "floquet_port"));
            let asked_freq_dft = sp.has("freqs_hz") || (sp.has("f_min") && sp.has("f_max"));
            if !sp.has("record_volume_dft")
                && ctx.compute_cell_fields
                && asked_freq_dft
                && !has_port_bc
                && cfg.flux_monitors.is_empty()
                && cfg.probes.is_empty()
            {
                cfg.record_volume_dft = true;
            }
            Study::Dgtd(cfg)
        }
        "fdtd" => {
            let cfg_txt = sp.text("config_json")?;
            let mut cfg: crate::fdtd::FdtdStudyConfig = if cfg_txt.trim().is_empty() {
                crate::fdtd::FdtdStudyConfig::default()
            } else {
                serde_json::from_str(cfg_txt.trim())
                    .map_err(|e| Error::invalid(format!("fdtd study invalid config_json: {e}")))?
            };
            let has_cfg = !cfg_txt.trim().is_empty();
            if !has_cfg || sp.has("wavelength_min") {
                cfg.grid.auto.wavelength_min_m = sp.number("wavelength_min")?;
            }
            if !has_cfg || sp.has("min_steps_per_wave") {
                cfg.grid.auto.min_steps_per_wave = sp.number("min_steps_per_wave")?;
            }
            if !has_cfg || sp.has("run_time") {
                cfg.run_time_s = sp.number("run_time")?;
            }
            if !has_cfg || sp.has("max_steps") {
                cfg.max_steps = sp.integer("max_steps")?.max(0) as usize;
            }
            if !has_cfg || sp.has("courant") {
                cfg.courant = sp.number("courant")?;
            }
            if !has_cfg || sp.has("shutoff_energy_ratio") {
                cfg.shutoff_energy_ratio = sp.number("shutoff_energy_ratio")?;
            }
            if !has_cfg || sp.has("polarization_2d") {
                cfg.polarization_2d = match sp.text("polarization_2d")?.as_str() {
                    "tm_ey" | "" => crate::fdtd::Pol2d::TmEy,
                    "te_hy" => crate::fdtd::Pol2d::TeHy,
                    "full" => crate::fdtd::Pol2d::Full,
                    other => {
                        return Err(Error::invalid(format!(
                            "fdtd study: unknown polarization_2d '{other}' (expected 'tm_ey', 'te_hy', or 'full')"
                        )))
                    }
                };
            }
            if !has_cfg || sp.has("subpixel") {
                cfg.subpixel = match sp.text("subpixel")?.as_str() {
                    "polarized" | "" => crate::fdtd::SubpixelMode::Polarized,
                    "volumetric" => crate::fdtd::SubpixelMode::Volumetric,
                    "staircased" => crate::fdtd::SubpixelMode::Staircased,
                    other => {
                        return Err(Error::invalid(format!(
                        "fdtd study: unknown subpixel '{other}' (expected 'polarized', 'volumetric', or 'staircased')"
                    )))
                    }
                };
            }
            if !has_cfg || sp.has("conformal_pec") {
                cfg.conformal_pec = sp.boolean("conformal_pec")?;
            }
            if !has_cfg || sp.has("port_z0_ohm") {
                cfg.port_z0_ohm = sp.number("port_z0_ohm")?;
            }
            if !has_cfg || sp.has("backend") {
                let b_str = if sp.has("backend") { sp.text("backend")? } else { "auto".to_string() };
                cfg.backend = TdBackend::parse(&b_str).map_err(Error::invalid)?;
            }
            if !has_cfg || sp.has("precision") {
                let p_str = if sp.has("precision") { sp.text("precision")? } else { "auto".to_string() };
                cfg.precision = TdPrecision::parse(&p_str).map_err(Error::invalid)?;
            }
            if !has_cfg || sp.has("nonlinear") {
                cfg.nonlinear = sp.boolean("nonlinear")?;
            }
            let fs = sp.numbers("freqs_hz")?;
            if !fs.is_empty() && cfg.monitors.is_empty() {
                cfg.monitors.push(crate::fdtd::FdtdMonitorSpec::FieldMonitor {
                    name: "domain_dft".into(),
                    lo: None,
                    hi: None,
                    freqs_hz: fs,
                });
            }
            if cfg.geom_feature_list.is_none() && ctx.geom_feature_list.as_ref().is_some_and(|g| !g.features.is_empty())
            {
                cfg.geom_feature_list = ctx.geom_feature_list.clone();
            }
            cfg.check_finite().map_err(Error::invalid)?;
            Study::Fdtd(Box::new(cfg))
        }
        other => return Err(Error::Unsupported(format!("ems has no study '{other}'"))),
    };
    let symmetry = if matches!(
        sd.kind.as_str(),
        "modes"
            | "cavity"
            | "bloch"
            | "bloch_bands"
            | "driven"
            | "eme"
            | "nonlinear_driven"
            | "nonlinear_modes"
            | "dgtd"
            | "fdtd"
    ) {
        Symmetry::parse(&sp.text("symmetry")?).map_err(Error::invalid)?
    } else {
        Symmetry::None
    };
    let cavity_solver = if sd.kind == "cavity" {
        let cs = sp.text("solver")?;
        if !CAVITY_SOLVER_CHOICES.contains(&cs.as_str()) {
            return Err(Error::invalid(format!(
                "cavity: unknown solver '{cs}' (expected one of {CAVITY_SOLVER_CHOICES:?})"
            )));
        }
        cs
    } else {
        "auto".into()
    };
    let cavity_exclude_static = if sd.kind == "cavity" { sp.boolean("exclude_static")? } else { false };
    let perturbative_q = if sd.kind == "cavity" {
        sp.boolean("perturbative_q")?
            || spec.params.get("perturbative_q").and_then(serde_json::Value::as_bool).unwrap_or(false)
    } else {
        false
    };
    let axisym_allow_empty = if sd.kind == "axisymmetric_modes" { sp.boolean("allow_empty")? } else { false };

    let cavity_f_min = if sd.kind == "cavity" {
        match sp.optional_number("f_min")? {
            Some(v) if !v.is_finite() || v < 0.0 => {
                return Err(Error::invalid(format!("cavity study requires finite f_min >= 0 (got {v})")));
            }
            Some(v) if v > 0.0 => Some(v),
            _ => None,
        }
    } else {
        None
    };

    let dispersive_qnm = if matches!(sd.kind.as_str(), "cavity" | "axisymmetric_modes") && sp.boolean("dispersive")? {
        let sk = &sd.kind;
        let radius_frac = sp.number("qnm_radius_frac")?;
        if !(radius_frac > 0.0 && radius_frac < 0.95 && radius_frac.is_finite()) {
            return Err(Error::invalid(format!(
                "{sk} study requires qnm_radius_frac in (0, 0.95) (got {radius_frac})"
            )));
        }
        let probe = match sp.optional_numbers("qnm_probe")? {
            Some(v) => {
                if v.len() != 3 || v.iter().any(|x| !x.is_finite()) {
                    return Err(Error::invalid(format!(
                        "{sk} study 'qnm_probe' must have 3 finite coordinates (x, y, z)"
                    )));
                }
                Some([v[0], v[1], v[2]])
            }
            None => None,
        };
        let dipole = match sp.optional_numbers("qnm_dipole")? {
            Some(v) => {
                if v.len() != 3 || v.iter().any(|x| !x.is_finite()) {
                    return Err(Error::invalid(format!(
                        "{sk} study 'qnm_dipole' must have 3 finite components (ux, uy, uz)"
                    )));
                }
                let n2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
                if n2 <= 1e-30 {
                    return Err(Error::invalid(format!("{sk} study 'qnm_dipole' vector must be non-zero")));
                }
                Some([v[0], v[1], v[2]])
            }
            None => None,
        };
        Some(crate::qnm::DispersiveQnmConfig {
            radius_frac,
            probe,
            dipole,
            ..crate::qnm::DispersiveQnmConfig::default()
        })
    } else {
        None
    };

    let eme_mode_selection = if sd.kind == "eme" {
        match sp.text("mode_selection")?.as_str() {
            "nearest" | "" => EmeModeSelection::Nearest,
            "highest_guided" => EmeModeSelection::HighestGuided,
            other => {
                return Err(Error::invalid(format!(
                    "eme: unknown mode_selection '{other}' (expected 'nearest' or 'highest_guided')"
                )));
            }
        }
    } else {
        EmeModeSelection::Nearest
    };

    let (bend_radius, guided_domains, min_fraction, sort_by_neff, min_neff, max_neff, guided_only, cladding_domains) =
        if sd.kind == "modes" {
            let br = sp.number("bend_radius")?;
            if !br.is_finite() {
                return Err(Error::invalid(format!("modes: 'bend_radius' must be finite (got {br})")));
            }
            let bend_radius = (br != 0.0).then_some(br);
            let g_sel = sp.text("guided_in")?;
            let mut g_doms = Vec::new();
            for part in g_sel.split(',').map(str::trim).filter(|s| !s.is_empty()) {
                for l in ctx.resolver.domains(part)? {
                    if !g_doms.contains(&l) {
                        g_doms.push(l);
                    }
                }
            }
            let mut mf = sp.number("min_fraction")?;
            if !mf.is_finite() || !(0.0..=1.0).contains(&mf) {
                return Err(Error::invalid(format!("modes: 'min_fraction' must lie in [0, 1] (got {mf})")));
            }
            if !g_doms.is_empty() && !sp.has("min_fraction") {
                mf = 0.2;
            }
            if g_doms.is_empty() && mf > 0.0 {
                return Err(Error::invalid("modes: 'min_fraction' > 0 requires specifying 'guided_in' region(s)"));
            }
            let min_neff = if sp.has("min_neff") {
                let v = sp.number("min_neff")?;
                if !v.is_finite() {
                    return Err(Error::invalid(format!("modes: 'min_neff' must be finite (got {v})")));
                }
                Some(v)
            } else {
                None
            };
            let max_neff = if sp.has("max_neff") {
                let v = sp.number("max_neff")?;
                if !v.is_finite() {
                    return Err(Error::invalid(format!("modes: 'max_neff' must be finite (got {v})")));
                }
                Some(v)
            } else {
                None
            };
            if let (Some(lo), Some(hi)) = (min_neff, max_neff) {
                if lo > hi {
                    return Err(Error::invalid(format!("modes: 'min_neff' ({lo}) must be <= 'max_neff' ({hi})")));
                }
            }
            let guided_only = sp.boolean("guided_only")?;
            let c_names = sp.names("cladding_domains")?;
            let mut c_doms = Vec::new();
            for part in c_names.iter().map(|s| s.trim()).filter(|s| !s.is_empty()) {
                for l in ctx.resolver.domains(part)? {
                    if !c_doms.contains(&l) {
                        c_doms.push(l);
                    }
                }
            }
            let cladding_domains = (!c_doms.is_empty()).then_some(c_doms);
            (bend_radius, g_doms, mf, sp.boolean("sort_by_neff")?, min_neff, max_neff, guided_only, cladding_domains)
        } else {
            (None, Vec::new(), 0.0, false, None, None, false, None)
        };

    let f_ref = study.reference_freq();
    let derived_lambda = (f_ref > 0.0 && f_ref.is_finite()).then(|| crate::modes::C0 / f_ref);
    let mut ctx_eff = Ctx::new(ctx.resolver);
    ctx_eff.library = ctx.library.clone();
    ctx_eff.wavelength = ctx.wavelength.or(derived_lambda);
    ctx_eff.frequency = ctx.frequency.or_else(|| (f_ref > 0.0 && f_ref.is_finite()).then_some(f_ref));
    ctx_eff.temperature = ctx.temperature;
    ctx_eff.inputs = ctx.inputs.clone();
    ctx_eff.progress = ctx.progress.clone();

    let mut materials = materials_by_label(spec, &ctx_eff, &ems.properties())?;
    let permittivity_provenance = nyx_physics::describe_permittivity_choices(spec, &ctx_eff, &ems.properties());
    let domain_names = domain_names_by_label(spec, &ctx_eff)?;
    let temp_k = ctx_eff.temperature.or_else(|| {
        spec.params.get("temperature").and_then(serde_json::Value::as_f64).filter(|&t| t > 0.0 && t.is_finite())
    });
    let mut d_omega_eps: BTreeMap<i32, [[f64; 3]; 3]> = BTreeMap::new();
    let mut thermo_optic_domains: BTreeMap<i32, ThermoOpticDomain> = BTreeMap::new();
    let mut domain_dispersions: BTreeMap<i32, crate::qnm::DomainDispersion> = BTreeMap::new();
    let prefer_free = matches!(
        spec.params
            .get("eo_state")
            .or_else(|| spec.study.params.get("eo_state"))
            .and_then(serde_json::Value::as_str),
        Some(s) if s.eq_ignore_ascii_case("free")
    );
    let prop_val_to_tp = |pv: &PropValue| -> TensorProp {
        let mut mat3 = [[0.0_f64; 3]; 3];
        match pv {
            &PropValue::Scalar(s) => {
                mat3[0][0] = s;
                mat3[1][1] = s;
                mat3[2][2] = s;
            }
            &PropValue::Diag([x, y, z]) => {
                mat3[0][0] = x;
                mat3[1][1] = y;
                mat3[2][2] = z;
            }
            &PropValue::Sym6([xx, yy, zz, xy, xz, yz]) => {
                mat3 = [[xx, xy, xz], [xy, yy, yz], [xz, yz, zz]];
            }
            &PropValue::Matrix(m) => mat3 = m,
            PropValue::Matrix3x6(_) => {}
        }
        TensorProp::Symmetric([mat3[0][0], mat3[1][1], mat3[2][2], mat3[1][2], mat3[0][2], mat3[0][1]])
    };
    let build_inline_dielec = |base: Option<&femcore::material::Dielectric>,
                               get: &dyn Fn(&str) -> Option<PropValue>|
     -> Option<femcore::material::Dielectric> {
        let scalar = |k: &str| match get(k) {
            Some(PropValue::Scalar(x)) => Some(x),
            _ => None,
        };
        let ds_opt = scalar("djordjevic_sarkar");
        let tau_opt = scalar("debye_tau");
        let de_opt = scalar("debye_delta_eps");
        let touches_disp = ds_opt.is_some()
            || tau_opt.is_some()
            || scalar("loss_ref_freq").is_some()
            || scalar("f_low").is_some()
            || scalar("f_high").is_some();
        let mut d = base.cloned().unwrap_or_default();
        if !d.is_frequency_dependent() && !touches_disp {
            return None;
        }
        if let Some(ev) = get("eps_r") {
            let tp = prop_val_to_tp(&ev);
            d.eps_r = Some(tp.clone());
            d.eps_clamped = Some(tp.clone());
            d.eps_free = Some(tp);
        } else if d.eps_r.is_none() && d.eps_clamped.is_none() && d.eps_free.is_none() {
            d.eps_r = Some(TensorProp::Scalar(1.0));
        }
        if let Some(tdv) = get("loss_tangent").or_else(|| get("tan_delta")) {
            d.loss_tangent = Some(prop_val_to_tp(&tdv));
        } else if let (None, Some(PropValue::Scalar(im_s))) = (&d.loss_tangent, get("eps_r_im")) {
            let re0 = match get("eps_r") {
                Some(PropValue::Scalar(s)) if s > 0.0 => s,
                _ => 1.0,
            };
            d.loss_tangent = Some(TensorProp::Scalar((im_s / re0).max(0.0)));
        }
        if let Some(f) = scalar("loss_ref_freq") {
            d.loss_ref_freq = Some(f);
        }
        if let Some(fl) = scalar("f_low") {
            d.f_low = Some(fl);
        }
        if let Some(fh) = scalar("f_high") {
            d.f_high = Some(fh);
        }
        if let Some(ds) = ds_opt {
            d.model = Some(if ds > 0.0 { "djordjevic_sarkar" } else { "constant" }.to_string());
        }
        if let Some(tau) = tau_opt {
            if tau > 0.0 {
                d.model = Some("debye".to_string());
                d.debye_poles = vec![[de_opt.unwrap_or(0.0), tau]];
            }
        }
        d.is_frequency_dependent().then_some(d)
    };
    for (region, assign) in &spec.materials {
        let labels = ctx_eff.resolver.domains(region)?;
        match assign {
            MaterialAssign::Props(map) => {
                if let Some(d) = build_inline_dielec(None, &|k| map.get(k).copied().map(PropValue::Scalar)) {
                    if let Some(dd) =
                        crate::qnm::DomainDispersion::from_dielectric(&d, [0.0; 3], temp_k, None, prefer_free)
                    {
                        for &l in &labels {
                            domain_dispersions.insert(l, dd.clone());
                        }
                    }
                }
            }
            MaterialAssign::PropsTensor(map) => {
                if let Some(d) = build_inline_dielec(None, &|k| map.get(k).copied()) {
                    if let Some(dd) =
                        crate::qnm::DomainDispersion::from_dielectric(&d, assign.euler_deg(), temp_k, None, prefer_free)
                    {
                        for &l in &labels {
                            domain_dispersions.insert(l, dd.clone());
                        }
                    }
                }
            }
            MaterialAssign::Named(_) | MaterialAssign::Oriented { .. } | MaterialAssign::Override { .. } => {
                let Some(lib) = ctx_eff.library.as_ref() else { continue };
                let Some((name, euler)) = assign.library_ref() else { continue };
                let overrides = assign.inline_overrides();
                let overrides_eps = overrides.is_some_and(|o| o.contains_key("eps_r"));
                let overrides_loss = overrides.is_some_and(|o| {
                    o.contains_key("eps_r_im") || o.contains_key("loss_tangent") || o.contains_key("tan_delta")
                });
                let mat = lib.require(name).map_err(|e| Error::invalid(format!("region '{region}': {e}")))?;
                let has_em_section = mat.dielectric.is_some()
                    || mat.electrical.permittivity.is_some()
                    || mat.electrical.conductivity.is_some();
                let use_optical = ctx_eff.wavelength.is_some_and(|lam| lam <= 3e-4 || !has_em_section);
                // When a caller explicitly pins Ctx::wavelength without Ctx::frequency (e.g. NonlinearDriven /
                // fixed-wavelength recipes), keep the frozen permittivity evaluated at that wavelength instead
                // of overriding Driven/QNM sweeps with broadband Sellmeier/dielectric dispersion.
                let pinned_wavelength = ctx.wavelength.is_some() && ctx.frequency.is_none();
                if !overrides_eps && !pinned_wavelength && use_optical {
                    if let Some(opt) = mat.optical.as_ref() {
                        if let Some(dd) = crate::qnm::DomainDispersion::from_optical(opt, euler) {
                            for &l in &labels {
                                domain_dispersions.insert(l, dd.clone());
                            }
                        }
                    }
                }
                if !pinned_wavelength && (!use_optical || mat.optical.is_none()) {
                    if let Some(d_eff) = match overrides {
                        Some(ov) => build_inline_dielec(mat.dielectric.as_ref(), &|k| ov.get(k).copied()),
                        None => mat.dielectric.as_ref().filter(|d| d.is_frequency_dependent()).cloned(),
                    } {
                        if let Some(dd) =
                            crate::qnm::DomainDispersion::from_dielectric(&d_eff, euler, temp_k, None, prefer_free)
                        {
                            for &l in &labels {
                                domain_dispersions.insert(l, dd.clone());
                            }
                        }
                    }
                }
                if !overrides_eps && !overrides_loss && (mat.optical.is_some() || mat.dielectric.is_some()) {
                    let td = ThermoOpticDomain {
                        spec: std::sync::Arc::new(mat.clone()),
                        euler_deg: euler,
                        wavelength_m: ctx_eff.wavelength,
                        frequency_hz: ctx_eff.frequency,
                    };
                    for &l in &labels {
                        thermo_optic_domains.insert(l, td.clone());
                    }
                }
                if !overrides_eps && use_optical {
                    if let (Some(opt), Some(lambda_m)) = (mat.optical.as_ref(), ctx_eff.wavelength) {
                        let mut diag = [0.0_f64; 3];
                        for (axis, slot) in diag.iter_mut().enumerate() {
                            let (n, k, dn_dlam, dk_dlam) = opt
                                .nk(axis, lambda_m, temp_k)
                                .map_err(|e| Error::invalid(format!("region '{region}': {e}")))?;
                            let n_tilde = femcore::linalg::csr::c(n, -k);
                            let dn_tilde = femcore::linalg::csr::c(dn_dlam, -dk_dlam);
                            let d_om = n_tilde * n_tilde - n_tilde * dn_tilde * (2.0 * lambda_m);
                            *slot = d_om.re;
                        }
                        let cryst = [[diag[0], 0.0, 0.0], [0.0, diag[1], 0.0], [0.0, 0.0, diag[2]]];
                        let glob = femcore::material::rotate_tensor(&cryst, &femcore::material::rotation(euler));
                        for &l in &labels {
                            d_omega_eps.insert(l, glob);
                        }
                    }
                }
            }
        }
    }
    let temperature_field =
        ctx_eff.inputs.get("temperature").or_else(|| ctx_eff.inputs.get("ems.temperature")).cloned();
    let electric_field =
        ctx_eff.inputs.get("electric_field").or_else(|| ctx_eff.inputs.get("ems.electric_field")).cloned();
    let strain_field = ctx_eff.inputs.get("strain").or_else(|| ctx_eff.inputs.get("ems.strain")).cloned();

    let mut periodic = vec![];
    let mut pmc: Vec<i32> = vec![];
    let mut pec: Vec<i32> = vec![];
    let mut surface_impedance: Vec<SurfaceImpedanceBc> = vec![];
    let mut open: Vec<OpenBc> = vec![];
    let mut lumped_jj: Vec<LumpedJjBc> = vec![];
    let mut lumped_ports: Vec<LumpedPortBc> = vec![];
    let mut lumped_elements: Vec<LumpedElementBc> = vec![];
    let mut lumped_port_sources: BTreeMap<String, LumpedPortSource> = BTreeMap::new();
    let mut branch_geoms: BTreeMap<String, BranchTerminalGeom> = BTreeMap::new();
    let mut radiation: Vec<i32> = vec![];
    let mut waveports: Vec<WavePortBc> = vec![];
    let mut sheet_2d: Vec<Sheet2dBc> = vec![];
    let imported_potential = ctx.inputs.get("potential").or_else(|| ctx.inputs.get("ems.potential")).cloned();
    let mut diffraction_ports: Vec<DiffractionPortBc> = vec![];
    let mut excitations: Vec<crate::excitation::ExcitationSpec> = vec![];
    let kinds = ems.bc_kinds();
    for (bc_spec, r) in spec.bcs.iter().zip(resolve_conditions(&spec.bcs, &kinds, &ctx_eff)?) {
        let d = kinds
            .iter()
            .find(|k| k.kind == r.kind)
            .ok_or_else(|| Error::Unsupported(format!("ems has no condition '{}'", r.kind)))?;
        let p = Params::new(&r.params, &d.params);
        match r.kind.as_str() {
            "pml" => {
                if matches!(study, Study::PlanarIe(_)) {
                    return Err(Error::Unsupported(
                        "planar_ie uses a layered cavity box Green's function and does not support volumetric 'pml'"
                            .into(),
                    ));
                }
                let x_dir = pml_dir(&p.text("x")?);
                let y_dir = pml_dir(&p.text("y")?);
                let z_dir = pml_dir(&p.text("z")?);
                let coord_text = p.text("coord")?;
                let resolved_coord = match coord_text.as_str() {
                    "cartesian" => "cartesian",
                    "cylindrical" => "cylindrical",
                    "spherical" => "spherical",
                    "auto" => {
                        if x_dir != PmlDir::Off || y_dir != PmlDir::Off || z_dir != PmlDir::Off {
                            "cartesian"
                        } else if p.has("r_thickness")
                            || p.has("z_thickness")
                            || p.has("axial")
                            || p.has("radial_on")
                            || p.has("axis")
                        {
                            "cylindrical"
                        } else if p.has("thickness") || p.has("r_in") || p.has("center") {
                            if matches!(study, Study::Modes { .. } | Study::NonlinearModes(_)) {
                                "cylindrical"
                            } else {
                                "spherical"
                            }
                        } else {
                            "cartesian"
                        }
                    }
                    other => {
                        return Err(Error::invalid(format!(
                            "pml: unknown coord '{other}' (expected 'auto', 'cartesian', 'cylindrical', or 'spherical')"
                        )));
                    }
                };
                let center_vec = p.vector("center")?;
                if center_vec.len() != 3 {
                    return Err(Error::invalid("pml: 'center' must have 3 components"));
                }
                let center = [center_vec[0], center_vec[1], center_vec[2]];

                let coord = match resolved_coord {
                    "cartesian" => {
                        if x_dir == PmlDir::Off && y_dir == PmlDir::Off && z_dir == PmlDir::Off {
                            return Err(Error::invalid(
                                "pml: Cartesian PML has all axes (x, y, z) set to 'off'; specify at least one \
                                 absorbing direction ('plus'/'minus'), use coord='spherical'/'cylindrical', or use add_pml_shell",
                            ));
                        }
                        PmlCoord::Cartesian
                    }
                    "cylindrical" => {
                        let axis_vec = if p.has("axis") {
                            p.vector("axis")?
                        } else if matches!(study, Study::Modes { .. } | Study::NonlinearModes(_)) {
                            vec![0.0, 1.0, 0.0]
                        } else {
                            vec![0.0, 0.0, 1.0]
                        };
                        if axis_vec.len() != 3 {
                            return Err(Error::invalid("pml: 'axis' must have 3 components"));
                        }
                        let anorm =
                            (axis_vec[0] * axis_vec[0] + axis_vec[1] * axis_vec[1] + axis_vec[2] * axis_vec[2]).sqrt();
                        if !(anorm > 0.0 && anorm.is_finite()) {
                            return Err(Error::invalid("pml: 'axis' must be a non-zero finite vector"));
                        }
                        let axis = [axis_vec[0] / anorm, axis_vec[1] / anorm, axis_vec[2] / anorm];
                        let r_in = p.number("r_in")?;
                        let r_thickness =
                            if p.has("r_thickness") { p.number("r_thickness")? } else { p.number("thickness")? };
                        let radial_on = p.boolean("radial_on")?;
                        let axial = pml_dir(&p.text("axial")?);
                        let z_in = p.number("z_in")?;
                        let z_thickness =
                            if p.has("z_thickness") { p.number("z_thickness")? } else { p.number("thickness")? };
                        if r_in < 0.0 || r_thickness < 0.0 || z_thickness < 0.0 {
                            return Err(Error::invalid("pml: cylindrical radii and thicknesses must be non-negative"));
                        }
                        PmlCoord::Cylindrical { center, axis, r_in, r_thickness, radial_on, axial, z_in, z_thickness }
                    }
                    "spherical" => {
                        let r_in = p.number("r_in")?;
                        let thickness =
                            if p.has("thickness") { p.number("thickness")? } else { p.number("r_thickness")? };
                        if r_in < 0.0 || thickness < 0.0 {
                            return Err(Error::invalid("pml: spherical r_in and thickness must be non-negative"));
                        }
                        PmlCoord::Spherical { center, r_in, thickness }
                    }
                    other => return Err(Error::invalid(format!("pml: unexpected resolved coord '{other}'"))),
                };

                let profile_text = p.text("profile")?;
                let profile = match profile_text.as_str() {
                    "kappa_polynomial" => {
                        let kappa_max = p.number("kappa_max")?;
                        if !(kappa_max >= 1.0 && kappa_max.is_finite()) {
                            return Err(Error::invalid(format!(
                                "pml: kappa_max must satisfy kappa_max >= 1.0 (got {kappa_max})"
                            )));
                        }
                        PmlProfile::KappaPolynomial { kappa_max }
                    }
                    "rational" => {
                        let curvature = p.number("curvature")?;
                        if !((0.0..1.0).contains(&curvature) && curvature.is_finite()) {
                            return Err(Error::invalid(format!(
                                "pml: curvature must satisfy 0.0 <= curvature < 1.0 (got {curvature})"
                            )));
                        }
                        PmlProfile::Rational { curvature }
                    }
                    other => {
                        return Err(Error::invalid(format!(
                            "pml: unknown profile '{other}' (expected 'kappa_polynomial' or 'rational')"
                        )));
                    }
                };

                let bounds = if p.has("bounds_lo") || p.has("bounds_hi") {
                    if !(p.has("bounds_lo") && p.has("bounds_hi")) {
                        return Err(Error::invalid(
                            "pml: both 'bounds_lo' and 'bounds_hi' must be given when explicit slab bounds are specified",
                        ));
                    }
                    let lo_v = p.vector("bounds_lo")?;
                    let hi_v = p.vector("bounds_hi")?;
                    if lo_v.len() != 3 || hi_v.len() != 3 {
                        return Err(Error::invalid("pml: 'bounds_lo' and 'bounds_hi' must have 3 components"));
                    }
                    let lo = [lo_v[0], lo_v[1], lo_v[2]];
                    let hi = [hi_v[0], hi_v[1], hi_v[2]];
                    if (0..3).any(|k| lo[k] > hi[k]) {
                        return Err(Error::invalid("pml: bounds_lo must be <= bounds_hi on every axis"));
                    }
                    Some((lo, hi))
                } else {
                    None
                };

                let auto_scale = p.boolean("auto_scale")?;
                let target_reflection = p.number("target_reflection")?;
                if !(target_reflection > 0.0 && target_reflection < 1.0 && target_reflection.is_finite()) {
                    return Err(Error::invalid(format!(
                        "pml: target_reflection must lie in (0, 1) (got {target_reflection})"
                    )));
                }

                let layer = Pml {
                    x: x_dir,
                    y: y_dir,
                    z: z_dir,
                    strength: p.number("strength")?,
                    order: p.number("order")?,
                    re: p.number("re")?,
                    coord,
                    bounds,
                    profile,
                    auto_scale,
                    target_reflection,
                    ..Default::default()
                };
                for l in r.labels {
                    materials.pml.insert(l, layer.clone());
                }
            }
            "periodic" => {
                if matches!(study, Study::PlanarIe(_)) {
                    return Err(Error::Unsupported(
                        "planar_ie uses a finite rectangular PEC box and does not support 'periodic' boundaries".into(),
                    ));
                }
                if !matches!(
                    study,
                    Study::Cavity { .. }
                        | Study::Bloch { .. }
                        | Study::BlochBands(_)
                        | Study::Driven { .. }
                        | Study::NonlinearDriven(_)
                        | Study::Dgtd(_)
                        | Study::Fdtd(..)
                ) {
                    return Err(Error::invalid(format!(
                        "a Floquet-periodic pair belongs to the cavity study, not to '{}'",
                        study.kind()
                    )));
                }
                let dest_name = p.text("dest")?;
                let dest = ctx_eff.resolver.boundaries(&dest_name)?;
                if dest.is_empty() {
                    return Err(Error::invalid(format!(
                        "the destination '{dest_name}' of a periodic pair selects nothing"
                    )));
                }
                periodic.push(Periodic { source: r.labels, dest, phase: p.number("phase")? });
            }
            "pmc" => {
                if matches!(study, Study::PlanarIe(_)) {
                    return Err(Error::Unsupported(
                        "planar_ie encloses the stack in grounded PEC walls and does not support 'pmc' boundaries"
                            .into(),
                    ));
                }
                pmc.extend(r.labels);
            }
            "pec" => {
                pec.extend(r.labels);
            }
            "open" => {
                if !matches!(study, Study::Modes { .. }) {
                    return Err(Error::Unsupported(format!(
                        "open boundary condition in ems is supported for 2D 'modes' studies, not '{}'",
                        study.kind()
                    )));
                }
                let origin = if p.has("origin") {
                    let v = p.vector("origin")?;
                    if v.len() != 3 || v.iter().any(|x| !x.is_finite()) {
                        return Err(Error::invalid("open boundary 'origin' must be 3 finite numbers [x, y, z]"));
                    }
                    Some([v[0], v[1], v[2]])
                } else {
                    None
                };
                let eps_ext = if p.has("eps_ext") { p.number("eps_ext")? } else { 1.0 };
                if !eps_ext.is_finite() || eps_ext <= 0.0 {
                    return Err(Error::invalid(format!(
                        "open boundary parameter 'eps_ext' must be finite and > 0 (got {eps_ext})"
                    )));
                }
                open.push(OpenBc { labels: r.labels, origin, eps_ext });
            }
            "symmetry" => {
                if matches!(study, Study::PlanarIe(_)) {
                    return Err(Error::Unsupported("planar_ie does not support midplane 'symmetry' boundaries".into()));
                }
                match p.text("parity")?.as_str() {
                    "even" | "" => pmc.extend(r.labels),
                    "odd" => pec.extend(r.labels),
                    other => {
                        return Err(Error::invalid(format!(
                            "symmetry: unknown parity '{other}' (expected 'even' or 'odd')"
                        )))
                    }
                }
            }
            "surface_impedance" => {
                let mut l_k_sq = p.number("L_k_sq")?;
                let mut r_s = p.number("R_s")?;
                let sigma_given = p.optional_number("sigma")?;
                if let Some(s) = sigma_given {
                    if !s.is_finite() || s < 0.0 {
                        return Err(Error::invalid(
                            "surface_impedance requires non-negative bulk conductivity 'sigma'",
                        ));
                    }
                }
                let copper_foil = p.boolean("copper_foil")?;
                let mut sigma_eff = sigma_given.filter(|&s| s > 0.0);
                if copper_foil && sigma_eff.is_none() {
                    sigma_eff = Some(5.8e7);
                }
                let has_mu_r_param = p.has("mu_r");
                let mut mu_r = p.optional_number("mu_r")?.unwrap_or(1.0);
                if !mu_r.is_finite() || mu_r <= 0.0 {
                    return Err(Error::invalid("surface_impedance requires positive relative permeability 'mu_r'"));
                }
                let roughness_model_given = p.has("roughness_model");
                let roughness_model_raw = p.text("roughness_model")?;
                let mut roughness_rq = p.number("roughness_rq")?;
                let huray_radius = p.number("huray_radius")?;
                let huray_ratio = p.number("huray_ratio")?;
                let roughness_model = if roughness_model_given {
                    let norm = roughness_model_raw.trim().to_ascii_lowercase();
                    RoughnessModel::from_params(&norm, roughness_rq, huray_radius, huray_ratio)
                        .map_err(|e| Error::invalid(format!("surface_impedance: {e}")))?;
                    if norm.is_empty() {
                        "none".to_string()
                    } else {
                        norm
                    }
                } else if p.has("huray_radius") || p.has("huray_ratio") {
                    RoughnessModel::from_params("huray", roughness_rq, huray_radius, huray_ratio)
                        .map_err(|e| Error::invalid(format!("surface_impedance: {e}")))?;
                    "huray".to_string()
                } else if p.has("roughness_rq") && roughness_rq > 0.0 {
                    RoughnessModel::from_params("hammerstad", roughness_rq, huray_radius, huray_ratio)
                        .map_err(|e| Error::invalid(format!("surface_impedance: {e}")))?;
                    "hammerstad".to_string()
                } else if copper_foil {
                    roughness_rq = 1.0e-6;
                    "hammerstad".to_string()
                } else {
                    "none".to_string()
                };
                let material = p.text("material")?;
                let mut thickness = p.number("thickness")?;
                let temperature = if p.has("temperature") { p.number("temperature")? } else { temp_k.unwrap_or(0.01) };
                let f_ref_given = p.optional_number("f_ref")?.unwrap_or(0.0);
                let f_ref = f_ref_given;
                let f_ref_fixed = f_ref_given > 0.0;
                let lossless = p.boolean("lossless")?;
                let ibc_mode_raw = p.text("ibc_mode")?;
                let ibc_mode = if ibc_mode_raw.is_empty() { "direct".to_string() } else { ibc_mode_raw };
                if !IBC_MODE_CHOICES.contains(&ibc_mode.as_str()) {
                    return Err(Error::invalid(format!(
                        "surface_impedance: unknown ibc_mode '{ibc_mode}' (expected one of {IBC_MODE_CHOICES:?})"
                    )));
                }
                let film_model = p.text("film_model")?;
                let mut fm = FilmModel::parse(&film_model).ok_or_else(|| {
                    Error::invalid(format!(
                        "surface_impedance: unknown film_model '{film_model}' (expected 'two_sided', 'kerr' or 'thin_limit')"
                    ))
                })?;
                let inline_tc = p.number("tc")?;
                let inline_gap_ev = p.number("gap_0_eV")?;
                let inline_lambda_l = p.number("lambda_l")?;
                let inline_xi_0 = p.number("xi_0")?;
                let inline_ell = p.number("mean_free_path")?;
                let inline_sigma_n = p.number("sigma_n")?;
                let inline_dynes_ev = p.number("dynes_gamma_eV")?;
                let inline_r_res = p.number("r_res")?;
                let inline_x_qp = p.number("x_qp_floor")?;
                let any_inline_bcs = p.has("tc")
                    || p.has("gap_0_eV")
                    || p.has("lambda_l")
                    || p.has("xi_0")
                    || p.has("mean_free_path")
                    || p.has("sigma_n")
                    || p.has("dynes_gamma_eV")
                    || p.has("r_res")
                    || p.has("x_qp_floor");

                let mut bcs_model: Option<Superconducting> = None;
                if !material.trim().is_empty() {
                    let mat_key = material.trim();
                    let inline_sc = superconducting_from_inline_spec(spec.materials.get(mat_key), mat_key)?;
                    if let Some(sc) = inline_sc {
                        bcs_model = Some(sc);
                    } else {
                        let (inline_sigma, inline_mu_r, lib_alias) =
                            normal_conductor_from_inline_spec(spec.materials.get(mat_key), mat_key)?;
                        if !has_mu_r_param {
                            if let Some(m) = inline_mu_r {
                                mu_r = m;
                            }
                        }
                        if let Some(s) = inline_sigma {
                            if sigma_eff.is_none() {
                                sigma_eff = Some(s);
                            }
                        } else {
                            let lib_name = lib_alias.unwrap_or(mat_key);
                            let lib = ctx.library.as_ref().ok_or_else(|| {
                                Error::Unsupported(format!(
                                    "surface_impedance: material '{lib_name}' needs a material library, and this run has none"
                                ))
                            })?;
                            let mat =
                                lib.require(lib_name).map_err(|e| Error::invalid(format!("surface_impedance: {e}")))?;
                            if let Some(sc) = mat.superconducting.as_ref() {
                                bcs_model = Some(sc.clone());
                            } else {
                                let eff_temp = if p.has("temperature") { Some(temperature) } else { temp_k };
                                let tp = mat.electrical_conductivity_at(eff_temp).ok_or_else(|| {
                                    Error::invalid(format!(
                                        "surface_impedance: material '{lib_name}' has neither [superconducting] nor [electrical].conductivity"
                                    ))
                                })?;
                                let mat_sigma = scalar_tensor_prop(&tp)
                                    .map_err(|e| Error::invalid(format!("surface_impedance ('{lib_name}'): {e}")))?;
                                if !mat_sigma.is_finite() || mat_sigma <= 0.0 {
                                    return Err(Error::invalid(format!(
                                        "surface_impedance ('{lib_name}'): bulk conductivity sigma must be positive (got {mat_sigma})"
                                    )));
                                }
                                if sigma_eff.is_none() {
                                    sigma_eff = Some(mat_sigma);
                                }
                                if !has_mu_r_param && inline_mu_r.is_none() {
                                    if let Some(m) = mat.electrical.permeability {
                                        mu_r = m;
                                    }
                                }
                            }
                        }
                    }
                }

                if any_inline_bcs {
                    let sc = if let Some(mut existing) = bcs_model {
                        if p.has("tc") {
                            if !inline_tc.is_finite() || inline_tc <= 0.0 {
                                return Err(Error::invalid("surface_impedance: 'tc' must be positive"));
                            }
                            existing.tc = inline_tc;
                        }
                        if p.has("gap_0_eV") && inline_gap_ev > 0.0 {
                            existing.gap_0 = Some(inline_gap_ev * EV_TO_J);
                        }
                        if p.has("lambda_l") && inline_lambda_l > 0.0 {
                            existing.lambda_l = Some(inline_lambda_l);
                        }
                        if p.has("xi_0") && inline_xi_0 > 0.0 {
                            existing.xi_0 = Some(inline_xi_0);
                        }
                        if p.has("mean_free_path") && inline_ell > 0.0 {
                            existing.mean_free_path = Some(inline_ell);
                        }
                        if p.has("sigma_n") && inline_sigma_n > 0.0 {
                            existing.sigma_n = Some(inline_sigma_n);
                        }
                        if p.has("dynes_gamma_eV") {
                            existing.dynes_gamma = Some(inline_dynes_ev * EV_TO_J);
                        }
                        if p.has("r_res") {
                            existing.r_res = Some(inline_r_res);
                        }
                        if p.has("x_qp_floor") {
                            existing.x_qp_floor = Some(inline_x_qp);
                        }
                        existing
                    } else {
                        if !inline_tc.is_finite() || inline_tc <= 0.0 {
                            return Err(Error::invalid(
                                "surface_impedance inline BCS parameters require positive critical temperature 'tc'",
                            ));
                        }
                        Superconducting {
                            tc: inline_tc,
                            gap_0: (p.has("gap_0_eV") && inline_gap_ev > 0.0).then_some(inline_gap_ev * EV_TO_J),
                            lambda_l: (p.has("lambda_l") && inline_lambda_l > 0.0).then_some(inline_lambda_l),
                            xi_0: (p.has("xi_0") && inline_xi_0 > 0.0).then_some(inline_xi_0),
                            mean_free_path: (p.has("mean_free_path") && inline_ell > 0.0).then_some(inline_ell),
                            sigma_n: (p.has("sigma_n") && inline_sigma_n > 0.0).then_some(inline_sigma_n),
                            dynes_gamma: p.has("dynes_gamma_eV").then_some(inline_dynes_ev * EV_TO_J),
                            r_res: p.has("r_res").then_some(inline_r_res),
                            x_qp_floor: p.has("x_qp_floor").then_some(inline_x_qp),
                            ..Default::default()
                        }
                    };
                    bcs_model = Some(sc);
                }

                if let Some(ref sc) = bcs_model {
                    if sigma_eff.is_some() {
                        return Err(Error::invalid(
                            "surface_impedance: specify either superconducting BCS parameters or bulk conductivity 'sigma'/'copper_foil', not both",
                        ));
                    }
                    if l_k_sq > 0.0 || r_s > 0.0 {
                        return Err(Error::invalid(
                            "surface_impedance: specify either superconducting BCS parameters or explicit (R_s, L_k_sq), not both",
                        ));
                    }
                    if roughness_model != "none" {
                        return Err(Error::invalid(
                            "surface_impedance: roughness correction requires bulk conductivity 'sigma', a normal-conductor material, or copper_foil = true",
                        ));
                    }
                    if thickness <= 0.0 {
                        thickness = sc.nominal_thickness.unwrap_or(0.0);
                    }
                    if !p.has("film_model") {
                        fm = sc.film_model.unwrap_or(fm);
                    }
                    let f_init = if f_ref > 0.0 { f_ref } else { study.reference_freq() };
                    if f_init <= 0.0 {
                        return Err(Error::invalid(
                            "surface_impedance with a superconducting material requires a positive f_ref or study search frequency",
                        ));
                    }
                    let mat_label = if material.trim().is_empty() { "inline_bcs" } else { material.trim() };
                    let eval = bcs_surface_impedance(sc, f_init, temperature, thickness, fm)
                        .map_err(|e| Error::invalid(format!("surface_impedance ('{mat_label}'): {e}")))?;
                    l_k_sq = eval.l_k_sq;
                    r_s = eval.r_s;
                } else if sigma_eff.is_some() {
                    if l_k_sq > 0.0 || r_s > 0.0 {
                        return Err(Error::invalid(
                            "surface_impedance: specify either bulk conductivity 'sigma' (or a normal-conductor material) or explicit (R_s, L_k_sq), not both",
                        ));
                    }
                    let f_init = if f_ref > 0.0 { f_ref } else { study.reference_freq() };
                    if f_init > 0.0 {
                        let tmp = SurfaceImpedanceBc {
                            sigma: sigma_eff,
                            mu_r,
                            f_ref,
                            film_model: fm.as_str().to_string(),
                            lossless,
                            ibc_mode: ibc_mode.clone(),
                            roughness_model: roughness_model.clone(),
                            roughness_rq,
                            huray_radius,
                            huray_ratio,
                            copper_foil,
                            ..Default::default()
                        };
                        let (rs0, lk0) = tmp.eval_zs_at(f_init);
                        r_s = rs0;
                        l_k_sq = lk0;
                    }
                } else if roughness_model != "none" {
                    return Err(Error::invalid(
                        "surface_impedance: roughness correction requires bulk conductivity 'sigma', a normal-conductor material, or copper_foil = true",
                    ));
                }
                if lossless {
                    r_s = 0.0;
                }
                if l_k_sq < 0.0 || r_s < 0.0 {
                    return Err(Error::invalid("surface_impedance requires non-negative L_k_sq and R_s"));
                }
                surface_impedance.push(SurfaceImpedanceBc {
                    labels: r.labels,
                    l_k_sq,
                    r_s,
                    material,
                    thickness,
                    temperature,
                    f_ref,
                    film_model: fm.as_str().to_string(),
                    lossless,
                    ibc_mode,
                    sigma: sigma_eff,
                    mu_r,
                    roughness_model,
                    roughness_rq,
                    huray_radius,
                    huray_ratio,
                    copper_foil,
                    bcs: bcs_model,
                    f_ref_fixed,
                });
            }
            "lumped_jj" => {
                if !matches!(study, Study::Cavity { .. } | Study::Driven { .. } | Study::Dgtd(_) | Study::PlanarIe(_)) {
                    return Err(Error::invalid(format!(
                        "a lumped_jj condition belongs to the cavity, driven, or planar_ie study, not to '{}'",
                        study.kind()
                    )));
                }
                let name = p.text("name")?;
                if name.trim().is_empty() {
                    return Err(Error::invalid("lumped_jj requires a non-empty 'name'"));
                }
                if lumped_jj.iter().any(|j| j.name == name)
                    || lumped_ports.iter().any(|lp| lp.name == name)
                    || waveports.iter().any(|wp| wp.name == name)
                    || diffraction_ports.iter().any(|dp| dp.name == name)
                {
                    return Err(Error::invalid(format!("duplicate port name '{name}'")));
                }
                let dir_vec = p.vector("direction")?;
                if dir_vec.len() != 3 {
                    return Err(Error::invalid(format!("lumped_jj '{name}': direction must have 3 components")));
                }
                let dnorm = (dir_vec[0] * dir_vec[0] + dir_vec[1] * dir_vec[1] + dir_vec[2] * dir_vec[2]).sqrt();
                if !(dnorm > 0.0 && dnorm.is_finite()) {
                    return Err(Error::invalid(format!("lumped_jj '{name}': direction vector must be non-zero")));
                }
                let direction = [dir_vec[0] / dnorm, dir_vec[1] / dnorm, dir_vec[2] / dnorm];
                lumped_jj.push(decode_jj_bc("lumped_jj", name, r.labels, direction, &p)?);
            }
            "lumped_port" => {
                if !matches!(
                    study,
                    Study::Cavity { .. }
                        | Study::Driven { .. }
                        | Study::NonlinearDriven(_)
                        | Study::Dgtd(_)
                        | Study::PlanarIe(_)
                ) {
                    return Err(Error::invalid(format!(
                        "a lumped_port condition belongs to the cavity, driven, or planar_ie study, not to '{}'",
                        study.kind()
                    )));
                }
                let name = p.text("name")?;
                if name.trim().is_empty() {
                    return Err(Error::invalid("lumped_port requires a non-empty 'name'"));
                }
                if lumped_ports.iter().any(|lp| lp.name == name)
                    || waveports.iter().any(|wp| wp.name == name)
                    || lumped_jj.iter().any(|j| j.name == name)
                    || diffraction_ports.iter().any(|dp| dp.name == name)
                {
                    return Err(Error::invalid(format!("duplicate port name '{name}'")));
                }
                let (z0, source) = decode_port_z0_and_source("lumped_port", &name, &p)?;
                if let Some(src) = source {
                    lumped_port_sources.insert(name.clone(), src);
                }
                let (direction, mode) = decode_gap_dir_and_mode("lumped_port", &name, &p)?;
                lumped_ports.push(LumpedPortBc {
                    labels: r.labels,
                    name,
                    z0,
                    direction,
                    complex_damping: p.boolean("complex_damping")?,
                    mode,
                });
            }
            "lumped_element" => {
                if !matches!(
                    study,
                    Study::Cavity { .. }
                        | Study::Driven { .. }
                        | Study::NonlinearDriven(_)
                        | Study::Dgtd(_)
                        | Study::PlanarIe(_)
                ) {
                    return Err(Error::invalid(format!(
                        "a lumped_element condition belongs to the cavity, driven, or planar_ie study, not to '{}'",
                        study.kind()
                    )));
                }
                let raw_name = p.text("name")?;
                let name = if raw_name.trim().is_empty() {
                    format!("lumped_element_{}", lumped_elements.len() + 1)
                } else {
                    raw_name
                };
                if lumped_elements.iter().any(|le| le.name == name) {
                    return Err(Error::invalid(format!("duplicate lumped_element name '{name}'")));
                }
                let topo_str = p.text("topology")?;
                let topology = match topo_str.as_str() {
                    "parallel" | "" => LumpedElementTopology::Parallel,
                    "series" => LumpedElementTopology::Series,
                    "pi_network" => LumpedElementTopology::PiNetwork,
                    "tabulated_sparam" => LumpedElementTopology::TabulatedSParam,
                    other => {
                        return Err(Error::invalid(format!(
                            "lumped_element '{name}': unknown topology '{other}' (expected 'parallel', 'series', 'pi_network', or 'tabulated_sparam')"
                        )));
                    }
                };
                let (direction, mode) = decode_gap_dir_and_mode("lumped_element", &name, &p)?;
                lumped_elements.push(decode_passive_lumped_element(
                    "lumped_element",
                    name,
                    r.labels,
                    &study,
                    topology,
                    direction,
                    mode,
                    &p,
                )?);
            }
            "lumped_branch" => {
                if !matches!(
                    study,
                    Study::Cavity { .. }
                        | Study::Driven { .. }
                        | Study::NonlinearDriven(_)
                        | Study::Dgtd(_)
                        | Study::PlanarIe(_)
                ) {
                    return Err(Error::invalid(format!(
                        "a lumped_branch condition belongs to the cavity, driven, or planar_ie study, not to '{}'",
                        study.kind()
                    )));
                }
                let model_str = p.text("model")?;
                let raw_name = p.text("name")?;
                let width_m = p.number("width_m")?;
                if !(width_m >= 0.0 && width_m.is_finite()) {
                    return Err(Error::invalid(format!(
                        "lumped_branch '{raw_name}': width_m must be finite and >= 0 (got {width_m})"
                    )));
                }
                let start_vec = p.vector("start")?;
                let end_vec = p.vector("end")?;
                if start_vec.len() != 3 || end_vec.len() != 3 {
                    return Err(Error::invalid(format!(
                        "lumped_branch '{raw_name}': start and end must have 3 components"
                    )));
                }
                for (k, v) in start_vec.iter().chain(end_vec.iter()).enumerate() {
                    if !v.is_finite() {
                        return Err(Error::invalid(format!(
                            "lumped_branch '{raw_name}': terminal coordinate component {k} is non-finite ({v})"
                        )));
                    }
                }
                let start = [start_vec[0], start_vec[1], start_vec[2]];
                let end = [end_vec[0], end_vec[1], end_vec[2]];
                let delta = [end[0] - start[0], end[1] - start[1], end[2] - start[2]];
                let delta_norm = (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
                let explicit_coords = (p.has("start") || p.has("end")) && !(start == [0.0; 3] && end == [0.0; 3]);
                let (explicit_dir, mode) = decode_gap_dir_and_mode("lumped_branch", &raw_name, &p)?;
                let direction = if !p.has("direction") && delta_norm > 1e-12 {
                    [delta[0] / delta_norm, delta[1] / delta_norm, delta[2] / delta_norm]
                } else {
                    explicit_dir
                };

                let validate_branch_geom = |bname: &str, bm: BranchModel| -> Result<(), Error> {
                    if explicit_coords || width_m > 0.0 {
                        let s = if explicit_coords { start } else { [0.0, 0.0, 0.0] };
                        let e = if explicit_coords { end } else { direction };
                        let w = if width_m > 0.0 { width_m } else { 1.0 };
                        LumpedBranch { name: bname.to_string(), start: s, end: e, width_m: w, model: bm }.validate()?;
                    } else {
                        bm.validate()?;
                    }
                    Ok(())
                };
                let geom_entry = (explicit_coords || width_m > 0.0).then_some(BranchTerminalGeom {
                    start: explicit_coords.then_some(start),
                    end: explicit_coords.then_some(end),
                    width_m,
                });

                match model_str.as_str() {
                    "rlc" | "pi_network" | "tabulated_sparam" => {
                        let name = if raw_name.trim().is_empty() {
                            format!("lumped_element_{}", lumped_elements.len() + 1)
                        } else {
                            raw_name
                        };
                        if lumped_elements.iter().any(|le| le.name == name) {
                            return Err(Error::invalid(format!("duplicate lumped_element name '{name}'")));
                        }
                        let topology = match model_str.as_str() {
                            "pi_network" => LumpedElementTopology::PiNetwork,
                            "tabulated_sparam" => LumpedElementTopology::TabulatedSParam,
                            _ => match p.text("topology")?.as_str() {
                                "parallel" | "" => LumpedElementTopology::Parallel,
                                "series" => LumpedElementTopology::Series,
                                other => {
                                    return Err(Error::invalid(format!(
                                        "lumped_branch '{name}': unknown topology '{other}' for model='rlc' (expected 'parallel' or 'series')"
                                    )));
                                }
                            },
                        };
                        let el = decode_passive_lumped_element(
                            "lumped_branch",
                            name.clone(),
                            r.labels,
                            &study,
                            topology,
                            direction,
                            mode,
                            &p,
                        )?;
                        validate_branch_geom(&name, el.to_branch_model())?;
                        if let Some(g) = geom_entry {
                            branch_geoms.insert(name.clone(), g);
                        }
                        lumped_elements.push(el);
                    }
                    "thevenin_port" => {
                        if raw_name.trim().is_empty() {
                            return Err(Error::invalid(
                                "lumped_branch model='thevenin_port' requires a non-empty 'name'",
                            ));
                        }
                        if lumped_ports.iter().any(|lp| lp.name == raw_name)
                            || waveports.iter().any(|wp| wp.name == raw_name)
                            || lumped_jj.iter().any(|j| j.name == raw_name)
                            || diffraction_ports.iter().any(|dp| dp.name == raw_name)
                        {
                            return Err(Error::invalid(format!("duplicate port name '{raw_name}'")));
                        }
                        let (z0, source) = decode_port_z0_and_source("lumped_branch", &raw_name, &p)?;
                        let lp = LumpedPortBc {
                            labels: r.labels,
                            name: raw_name.clone(),
                            z0,
                            direction,
                            complex_damping: p.boolean("complex_damping")?,
                            mode,
                        };
                        validate_branch_geom(&raw_name, lp.to_branch_model())?;
                        if let Some(g) = geom_entry {
                            branch_geoms.insert(raw_name.clone(), g);
                        }
                        if let Some(src) = source {
                            lumped_port_sources.insert(raw_name, src);
                        }
                        lumped_ports.push(lp);
                    }
                    "josephson_junction" => {
                        if matches!(study, Study::NonlinearDriven(_)) {
                            return Err(Error::invalid(format!(
                                "lumped_branch model='josephson_junction' belongs to cavity, driven, or dgtd study, not '{}'",
                                study.kind()
                            )));
                        }
                        if raw_name.trim().is_empty() {
                            return Err(Error::invalid(
                                "lumped_branch model='josephson_junction' requires a non-empty 'name'",
                            ));
                        }
                        if mode != "single" {
                            return Err(Error::invalid(
                                "lumped_branch model='josephson_junction' only supports mode='single'",
                            ));
                        }
                        if lumped_jj.iter().any(|j| j.name == raw_name)
                            || lumped_ports.iter().any(|lp| lp.name == raw_name)
                            || waveports.iter().any(|wp| wp.name == raw_name)
                            || diffraction_ports.iter().any(|dp| dp.name == raw_name)
                        {
                            return Err(Error::invalid(format!("duplicate port name '{raw_name}'")));
                        }
                        let jj = decode_jj_bc("lumped_branch", raw_name.clone(), r.labels, direction, &p)?;
                        validate_branch_geom(&raw_name, jj.to_branch_model())?;
                        if let Some(g) = geom_entry {
                            branch_geoms.insert(raw_name.clone(), g);
                        }
                        lumped_jj.push(jj);
                    }
                    other => {
                        return Err(Error::invalid(format!(
                            "lumped_branch '{raw_name}': unknown model '{other}' (expected 'rlc', 'pi_network', 'tabulated_sparam', 'thevenin_port', or 'josephson_junction')"
                        )));
                    }
                }
            }
            "radiation" => {
                if matches!(study, Study::PlanarIe(_)) {
                    return Err(Error::Unsupported(
                        "planar_ie uses a grounded rectangular PEC box and does not support volumetric 'radiation' boundaries".into(),
                    ));
                }
                if !matches!(
                    study,
                    Study::Cavity { .. } | Study::Driven { .. } | Study::NonlinearDriven(_) | Study::Dgtd(_)
                ) {
                    return Err(Error::invalid(format!(
                        "a radiation condition belongs to a 3D EM study (cavity or driven), not to '{}'",
                        study.kind()
                    )));
                }
                radiation.extend(r.labels);
            }
            "waveport" => {
                if matches!(study, Study::PlanarIe(_)) {
                    return Err(Error::Unsupported(
                        "planar_ie supports lumped ports/branches only and does not support volumetric 'waveport' conditions".into(),
                    ));
                }
                if !matches!(
                    study,
                    Study::Driven { .. }
                        | Study::Eme { .. }
                        | Study::NonlinearDriven(_)
                        | Study::Dgtd(_)
                        | Study::Fdtd(..)
                ) {
                    return Err(Error::invalid(format!(
                        "a waveport condition belongs to the driven or eme study, not to '{}'",
                        study.kind()
                    )));
                }
                let name = p.text("name")?;
                if name.trim().is_empty() {
                    return Err(Error::invalid("waveport requires a non-empty 'name'"));
                }
                if lumped_ports.iter().any(|lp| lp.name == name)
                    || waveports.iter().any(|wp| wp.name == name)
                    || lumped_jj.iter().any(|j| j.name == name)
                    || diffraction_ports.iter().any(|dp| dp.name == name)
                {
                    return Err(Error::invalid(format!("duplicate port name '{name}'")));
                }
                let mode = p.integer("mode")?.max(1) as usize;
                let n_eff_guess = if p.has("n_eff_guess") {
                    let v = p.number("n_eff_guess")?;
                    if !v.is_finite() || v < 0.0 {
                        return Err(Error::invalid(format!(
                            "waveport '{name}': n_eff_guess must be non-negative (got {v})"
                        )));
                    }
                    (v > 0.0).then_some(v)
                } else {
                    None
                };
                let parse_wp_z0 = |key: &str| -> Result<Option<f64>, Error> {
                    let v = p.number(key)?;
                    if !v.is_finite() || v < 0.0 {
                        return Err(Error::invalid(format!(
                            "waveport '{name}': {key} must be finite and >= 0 (got {v})"
                        )));
                    }
                    Ok((v > 0.0).then_some(v))
                };
                let z0_ohm = if p.has("z0_ohm") && p.has("Z_0") {
                    let a = parse_wp_z0("z0_ohm")?;
                    let b = parse_wp_z0("Z_0")?;
                    match (a, b) {
                        (Some(va), Some(vb)) if (va - vb).abs() > 1e-12 * va.max(vb) => {
                            return Err(Error::invalid(format!(
                                "waveport '{name}': z0_ohm ({va}) and Z_0 ({vb}) disagree"
                            )));
                        }
                        (Some(v), _) | (_, Some(v)) => Some(v),
                        (None, None) => None,
                    }
                } else if p.has("z0_ohm") {
                    parse_wp_z0("z0_ohm")?
                } else if p.has("Z_0") {
                    parse_wp_z0("Z_0")?
                } else {
                    None
                };
                let tem = if p.has("tem") { p.boolean("tem")? } else { false };
                let interior = if p.has("interior") { p.boolean("interior")? } else { false };
                let direction = if p.has("direction") {
                    let dir_vec = p.numbers("direction")?;
                    if dir_vec.len() != 3 {
                        return Err(Error::invalid(format!(
                            "waveport '{name}': direction must have 3 components (got {})",
                            dir_vec.len()
                        )));
                    }
                    if dir_vec.iter().any(|v| !v.is_finite()) {
                        return Err(Error::invalid(format!(
                            "waveport '{name}': direction vector components must be finite (got {dir_vec:?})"
                        )));
                    }
                    let dnorm = (dir_vec[0] * dir_vec[0] + dir_vec[1] * dir_vec[1] + dir_vec[2] * dir_vec[2]).sqrt();
                    if !(dnorm > 0.0 && dnorm.is_finite()) {
                        return Err(Error::invalid(format!(
                            "waveport '{name}': direction vector must be non-zero (got {dir_vec:?})"
                        )));
                    }
                    Some([dir_vec[0] / dnorm, dir_vec[1] / dnorm, dir_vec[2] / dnorm])
                } else if interior {
                    return Err(Error::invalid(format!(
                        "waveport '{name}': interior=true requires a non-zero 'direction' propagation vector [dx, dy, dz]"
                    )));
                } else {
                    None
                };
                waveports.push(WavePortBc {
                    labels: r.labels,
                    name,
                    mode,
                    n_eff_guess,
                    z0_ohm,
                    tem,
                    interior,
                    direction,
                });
            }
            "sheet_2d" => {
                if matches!(study, Study::PlanarIe(_)) {
                    return Err(Error::Unsupported(
                        "planar_ie does not support graphene/anisotropic 'sheet_2d' conditions".into(),
                    ));
                }
                let mat_name = p.text("material")?;
                let mat_trim = mat_name.trim();
                let mut inline_sigma_uv = None;

                let mut sheet = if !mat_trim.is_empty() {
                    let lib = ctx.library.as_ref().ok_or_else(|| {
                        Error::Unsupported(format!(
                            "sheet_2d: material '{mat_trim}' needs a material library, and this run has none"
                        ))
                    })?;
                    let mat = lib.require(mat_trim).map_err(|e| Error::invalid(format!("sheet_2d: {e}")))?;
                    let sh = mat.sheet_2d.clone().ok_or_else(|| {
                        Error::invalid(format!("sheet_2d: material '{mat_trim}' has no [sheet_2d] section"))
                    })?;
                    let mut has_unverified = mat.source.is_empty() && sh.source.is_empty();
                    for s in mat.source.iter().chain(sh.source.iter()) {
                        if s.is_unverified() {
                            has_unverified = true;
                        }
                    }
                    if has_unverified {
                        femcore::progress::note(format!(
                            "warning [unverified_material_provenance]: 2D sheet material '{}' has unverified or missing source provenance in [sheet_2d]",
                            mat.name
                        ));
                    }
                    sh
                } else {
                    let model_raw = p.text("model")?;
                    let model_kind = if model_raw.is_empty() { "kubo_graphene" } else { model_raw.as_str() };
                    match model_kind {
                        "kubo_graphene" | "kubo" => {
                            let mu_c_ev = p.number("mu_c_eV")?;
                            let tau_s = p.number("tau_s")?;
                            let temp_bc =
                                if p.has("temperature") { p.number("temperature")? } else { temp_k.unwrap_or(300.0) };
                            let v_f = p.number("v_f")?;
                            let b_0 = p.number("b_0")?;
                            femcore::material::Sheet2d::kubo_graphene(
                                mu_c_ev * femcore::material::EV_TO_J,
                                tau_s,
                                temp_bc,
                                v_f,
                                b_0,
                            )
                            .map_err(Error::invalid)?
                        }
                        "anisotropic" | "constant" => {
                            let su_re = p.number("sigma_uu_re")?;
                            let su_im = p.number("sigma_uu_im")?;
                            let sv_re = if p.has("sigma_vv_re") { p.number("sigma_vv_re")? } else { su_re };
                            let sv_im = if p.has("sigma_vv_im") { p.number("sigma_vv_im")? } else { su_im };
                            let sxy_re = p.number("sigma_xy_re")?;
                            let sxy_im = p.number("sigma_xy_im")?;
                            if su_re < 0.0 || sv_re < 0.0 {
                                return Err(Error::invalid(format!(
                                    "sheet_2d requires non-negative real sheet conductivity (got sigma_uu_re={su_re}, sigma_vv_re={sv_re})"
                                )));
                            }
                            if sxy_re == 0.0 && sxy_im == 0.0 {
                                inline_sigma_uv = Some([[su_re, su_im], [sv_re, sv_im]]);
                            }
                            femcore::material::Sheet2d {
                                model: femcore::material::Sheet2dModel::Anisotropic {
                                    sigma_uu_0: [su_re, su_im],
                                    sigma_vv_0: [sv_re, sv_im],
                                    sigma_xy_0: [sxy_re, sxy_im],
                                    poles_u: Vec::new(),
                                    poles_v: Vec::new(),
                                    frequency_unit: "rad/s".to_string(),
                                },
                                theta_rad: 0.0,
                                t_range: None,
                                source: Vec::new(),
                            }
                        }
                        other => {
                            return Err(Error::invalid(format!(
                                "sheet_2d: unknown model '{other}' (expected 'kubo_graphene', 'anisotropic', or 'constant')"
                            )));
                        }
                    }
                };

                if p.has("theta_deg") {
                    sheet.theta_rad = p.number("theta_deg")?.to_radians();
                }
                if let femcore::material::Sheet2dModel::KuboGraphene { mu_c, tau, temperature, v_f, b_0, n_layers } =
                    &mut sheet.model
                {
                    if p.has("mu_c_eV") {
                        *mu_c = p.number("mu_c_eV")? * femcore::material::EV_TO_J;
                    }
                    if p.has("tau_s") {
                        let ts = p.number("tau_s")?;
                        if ts <= 0.0 {
                            return Err(Error::invalid(format!("sheet_2d: tau_s must be positive (got {ts})")));
                        }
                        *tau = ts;
                    }
                    if p.has("temperature") {
                        let tk = p.number("temperature")?;
                        if tk < 0.0 {
                            return Err(Error::invalid(format!(
                                "sheet_2d: temperature must be non-negative (got {tk})"
                            )));
                        }
                        *temperature = tk;
                    } else if let Some(tk) = temp_k {
                        *temperature = tk;
                    }
                    if p.has("v_f") {
                        let vf = p.number("v_f")?;
                        if vf <= 0.0 {
                            return Err(Error::invalid(format!("sheet_2d: v_f must be positive (got {vf})")));
                        }
                        *v_f = vf;
                    }
                    if p.has("b_0") {
                        *b_0 = p.number("b_0")?;
                    }
                    if p.has("n_layers") {
                        let nl = p.number("n_layers")?;
                        if nl <= 0.0 {
                            return Err(Error::invalid(format!("sheet_2d: n_layers must be positive (got {nl})")));
                        }
                        *n_layers = nl;
                    }
                    let tk_val = *temperature;
                    let _ = tk_val;
                }
                if let femcore::material::Sheet2dModel::KuboGraphene { temperature: tk_val, .. } = &sheet.model {
                    if let Some(clamp) = sheet.check_temperature(*tk_val).clamp {
                        femcore::progress::note(format!(
                            "warning [material_temperature_clamped]: sheet_2d temperature {:.3} K is outside T_range [{:.3}, {:.3}] K and was clamped to {:.3} K",
                            clamp.requested_k, clamp.bounds_k[0], clamp.bounds_k[1], clamp.clamped_k
                        ));
                    }
                }
                if p.has("sigma_uu_re")
                    || p.has("sigma_uu_im")
                    || p.has("sigma_vv_re")
                    || p.has("sigma_vv_im")
                    || p.has("sigma_xy_re")
                    || p.has("sigma_xy_im")
                {
                    let su_re = p.number("sigma_uu_re")?;
                    let su_im = p.number("sigma_uu_im")?;
                    let sv_re = if p.has("sigma_vv_re") { p.number("sigma_vv_re")? } else { su_re };
                    let sv_im = if p.has("sigma_vv_im") { p.number("sigma_vv_im")? } else { su_im };
                    let sxy_re = p.number("sigma_xy_re")?;
                    let sxy_im = p.number("sigma_xy_im")?;
                    if su_re < 0.0 || sv_re < 0.0 {
                        return Err(Error::invalid(format!(
                            "sheet_2d requires non-negative real sheet conductivity (got sigma_uu_re={su_re}, sigma_vv_re={sv_re})"
                        )));
                    }
                    if sxy_re == 0.0 && sxy_im == 0.0 {
                        inline_sigma_uv = Some([[su_re, su_im], [sv_re, sv_im]]);
                    } else {
                        inline_sigma_uv = None;
                        sheet.model = femcore::material::Sheet2dModel::Anisotropic {
                            sigma_uu_0: [su_re, su_im],
                            sigma_vv_0: [sv_re, sv_im],
                            sigma_xy_0: [sxy_re, sxy_im],
                            poles_u: Vec::new(),
                            poles_v: Vec::new(),
                            frequency_unit: "rad/s".to_string(),
                        };
                    }
                }

                let mut c_ox = p.number("c_ox")?;
                let eps_ox = p.number("eps_ox")?;
                let d_ox = p.number("d_ox")?;
                if c_ox < 0.0 {
                    return Err(Error::invalid(format!("sheet_2d: c_ox must be >= 0 (got {c_ox})")));
                }
                if c_ox == 0.0 && (eps_ox > 0.0 || d_ox > 0.0) {
                    c_ox = femcore::material::gate_oxide_capacitance(eps_ox, d_ox).map_err(Error::invalid)?;
                }
                let v_cnp = p.number("v_cnp")?;
                let v_gate = p.number("v_gate")?;
                let f_ref_given = p.optional_number("f_ref")?.unwrap_or(0.0);
                if f_ref_given < 0.0 {
                    return Err(Error::invalid(format!("sheet_2d: f_ref must be >= 0 (got {f_ref_given})")));
                }
                let f_ref = if f_ref_given > 0.0 {
                    f_ref_given
                } else if matches!(study, Study::Driven { .. }) {
                    0.0
                } else {
                    study.reference_freq()
                };

                let interface_domains = parse_interface_domains(&bc_spec.on, ctx_eff.resolver);
                sheet_2d.push(Sheet2dBc {
                    labels: r.labels,
                    interface_domains,
                    sheet,
                    inline_sigma_uv,
                    c_ox,
                    v_cnp,
                    v_gate,
                    f_ref,
                });
            }
            "diffraction_port" => {
                if matches!(study, Study::PlanarIe(_)) {
                    return Err(Error::Unsupported("planar_ie does not support 'diffraction_port' conditions".into()));
                }
                if !matches!(study, Study::Driven { .. } | Study::Dgtd(_)) {
                    return Err(Error::invalid(format!(
                        "a diffraction_port condition belongs to the driven study, not to '{}'",
                        study.kind()
                    )));
                }
                let name = p.text("name")?;
                if name.trim().is_empty() {
                    return Err(Error::invalid("diffraction_port requires a non-empty 'name'"));
                }
                if lumped_ports.iter().any(|lp| lp.name == name)
                    || waveports.iter().any(|wp| wp.name == name)
                    || lumped_jj.iter().any(|j| j.name == name)
                    || diffraction_ports.iter().any(|dp| dp.name == name)
                {
                    return Err(Error::invalid(format!("duplicate port name '{name}'")));
                }
                let order = |key: &str| -> Result<Option<i32>, Error> {
                    let v = p.integer(key)?;
                    if v > 50 {
                        return Err(Error::invalid(format!(
                            "diffraction_port '{name}': {key} must be <= 50 (got {v})"
                        )));
                    }
                    Ok((v >= 0).then_some(v as i32))
                };
                let (m_max, n_max) = (order("m_max")?, order("n_max")?);
                diffraction_ports.push(DiffractionPortBc { labels: r.labels, name, m_max, n_max });
            }
            kind @ ("plane_wave" | "gaussian_beam" | "astigmatic_gaussian_beam" | "thin_lens_beam" | "dipole") => {
                if matches!(study, Study::PlanarIe(_)) {
                    return Err(Error::Unsupported(format!(
                        "planar_ie does not support free-space '{kind}' excitations"
                    )));
                }
                if !matches!(study, Study::Driven { .. } | Study::Dgtd(_)) {
                    return Err(Error::invalid(format!(
                        "a '{kind}' excitation belongs to the driven study, not to '{}'",
                        study.kind()
                    )));
                }
                let spec = decode_excitation(kind, &p, r.labels)?;
                if excitations.iter().any(|e: &crate::excitation::ExcitationSpec| e.name == spec.name) {
                    return Err(Error::invalid(format!("duplicate excitation name '{}'", spec.name)));
                }
                excitations.push(spec);
            }
            other => return Err(Error::Unsupported(format!("ems has no condition '{other}'"))),
        }
    }
    if matches!(study, Study::PlanarIe(_)) && !materials.pml.is_empty() {
        return Err(Error::Unsupported(
            "planar_ie uses a layered cavity box Green's function and does not support volumetric PML".into(),
        ));
    }
    let ifaces = tls_interfaces_from_spec(spec, &ctx_eff);
    let tls_interfaces = (!ifaces.is_empty()).then_some(ifaces);
    pmc.sort_unstable();
    pmc.dedup();
    pec.sort_unstable();
    pec.dedup();
    radiation.sort_unstable();
    radiation.dedup();
    Ok(Problem {
        order: spec.order as usize,
        cell_orders: vec![],
        study,
        materials,
        periodic,
        pmc,
        pec,
        surface_impedance,
        open,
        lumped_jj,
        lumped_ports,
        lumped_elements,
        lumped_port_sources,
        radiation,
        waveports,
        sheet_2d,
        imported_potential,
        diffraction_ports,
        excitations,
        domain_names,
        symmetry,
        d_omega_eps,
        tls_interfaces,
        temperature_field,
        cell_temperatures: None,
        transferred_temperature: None,
        sheet2d_temperature_field: None,
        transferred_potential: None,
        fallback_temperature: temp_k,
        thermo_optic_domains,
        electric_field,
        cell_electric_field: None,
        transferred_electric_field: None,
        strain_field,
        cell_strain: None,
        transferred_strain: None,
        dispersive_qnm,
        domain_dispersions,
        f_min: cavity_f_min,
        compute_cell_fields: ctx.compute_cell_fields,
        cavity_solver,
        cavity_exclude_static,
        perturbative_q,
        axisym_allow_empty,
        permittivity_provenance,
        bend_radius,
        guided_domains,
        min_fraction,
        sort_by_neff,
        min_neff,
        max_neff,
        guided_only,
        cladding_domains,
        branch_geoms,
        eme_mode_selection,
    })
}

fn parse_interface_domains(on: &str, resolver: &dyn nyx_physics::LabelResolver) -> Vec<(Vec<i32>, Vec<i32>)> {
    let mut out = Vec::new();
    let s = on.trim();
    if let Some(inner) = s.strip_prefix("interface(").and_then(|rest| rest.strip_suffix(')')) {
        if let Some((a, b)) = inner.split_once(',') {
            if let (Ok(da), Ok(db)) = (resolver.domains(a.trim()), resolver.domains(b.trim())) {
                if !da.is_empty() && !db.is_empty() {
                    out.push((da, db));
                }
            }
        }
    } else if let Some((a, b)) = s.split_once('|') {
        if !b.contains('|') {
            if let (Ok(da), Ok(db)) = (resolver.domains(a.trim()), resolver.domains(b.trim())) {
                if !da.is_empty() && !db.is_empty() {
                    out.push((da, db));
                }
            }
        }
    }
    out
}

/// Reads one scattered-field excitation condition (`plane_wave`, `gaussian_beam`, `astigmatic_gaussian_beam`, `thin_lens_beam`,
/// `dipole`); `labels` are the contrast domains of the condition.
fn decode_excitation(kind: &str, p: &Params, labels: Vec<i32>) -> Result<crate::excitation::ExcitationSpec, Error> {
    use crate::excitation::{BeamModel, Excitation, ExcitationSpec};
    use femcore::linalg::csr::c;
    let name = p.text("name")?;
    if name.trim().is_empty() {
        return Err(Error::invalid(format!("{kind} requires a non-empty 'name'")));
    }
    let v3 = |key: &str| -> Result<[f64; 3], Error> {
        let v = p.vector(key)?;
        if v.len() != 3 || v.iter().any(|x| !x.is_finite()) {
            return Err(Error::invalid(format!("{kind} '{name}': '{key}' must have 3 finite components")));
        }
        Ok([v[0], v[1], v[2]])
    };
    let cv3 = |re: &str, im: &str| -> Result<[femcore::linalg::csr::C; 3], Error> {
        let r = v3(re)?;
        let i = v3(im)?;
        Ok([c(r[0], i[0]), c(r[1], i[1]), c(r[2], i[2])])
    };
    let num = |key: &str| -> Result<f64, Error> {
        let v = p.number(key)?;
        if !v.is_finite() {
            return Err(Error::invalid(format!("{kind} '{name}': '{key}' must be finite (got {v})")));
        }
        Ok(v)
    };
    let eps_bg = c(num("eps_bg")?, num("eps_bg_im")?);
    let mu_bg = num("mu_bg")?;
    if !(eps_bg.re > 0.0 && mu_bg > 0.0) {
        return Err(Error::invalid(format!("{kind} '{name}': eps_bg and mu_bg must be positive")));
    }
    let amplitude = if kind == "dipole" { 1.0 } else { num("amplitude")? };
    let phase = if kind == "dipole" { 0.0 } else { num("phase")? };
    let excitation = match kind {
        "plane_wave" => Excitation::PlaneWave {
            k_hat: v3("direction")?,
            pol: cv3("polarization", "polarization_im")?,
            amplitude,
            phase,
            origin: v3("origin")?,
        },
        "gaussian_beam" => {
            let model = match p.text("model")?.as_str() {
                "complex_source" => BeamModel::ComplexSource,
                "paraxial" => BeamModel::Paraxial,
                other => {
                    return Err(Error::invalid(format!(
                        "gaussian_beam '{name}': unknown model '{other}' (expected 'complex_source' or 'paraxial')"
                    )))
                }
            };
            Excitation::GaussianBeam {
                focus: v3("focus")?,
                w0: num("waist")?,
                k_hat: v3("direction")?,
                pol: cv3("polarization", "polarization_im")?,
                amplitude,
                phase,
                model,
            }
        }
        "astigmatic_gaussian_beam" => Excitation::AstigmaticGaussianBeam {
            focus: v3("focus")?,
            w0_x: num("waist_x")?,
            w0_y: num("waist_y")?,
            focus_x: num("focus_x")?,
            focus_y: num("focus_y")?,
            k_hat: v3("direction")?,
            x_axis: v3("x_axis")?,
            pol: cv3("polarization", "polarization_im")?,
            amplitude,
            phase,
        },
        "thin_lens_beam" => Excitation::ThinLensBeam {
            focus: v3("focus")?,
            na: num("NA")?,
            k_hat: v3("direction")?,
            x_axis: v3("x_axis")?,
            pol: cv3("polarization", "polarization_im")?,
            amplitude,
            phase,
            filling: num("filling")?,
            n_theta: p.integer("n_theta")?.clamp(2, 512) as usize,
            n_phi: p.integer("n_phi")?.clamp(4, 1024) as usize,
        },
        _ => Excitation::Dipole {
            position: v3("position")?,
            moment: cv3("moment", "moment_im")?,
            magnetic: p.boolean("magnetic")?,
        },
    };
    let n_bg = (eps_bg * mu_bg).sqrt().re;
    excitation.validate(n_bg).map_err(|e| Error::invalid(format!("{kind} '{name}': {e}")))?;
    Ok(ExcitationSpec {
        name,
        excitation,
        domains: labels,
        eps_bg,
        mu_bg,
        keep_scattered: p.boolean("keep_scattered")?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::material::normal_metal_surface_impedance;
    use nyx_physics::{BcSpec, Ctx, Error, LabelResolver, MaterialAssign, ProblemSpec};

    struct TestResolver;
    impl LabelResolver for TestResolver {
        fn domains(&self, r: &str) -> Result<Vec<i32>, Error> {
            match r {
                "vac" => Ok(vec![1]),
                _ => Err(Error::invalid(format!("unknown region {r}"))),
            }
        }
        fn boundaries(&self, s: &str) -> Result<Vec<i32>, Error> {
            match s {
                "cond" => Ok(vec![1]),
                _ => Err(Error::invalid(format!("unknown selector {s}"))),
            }
        }
    }

    #[test]
    fn pcbf12_roughness_and_fr_k5_inline_bcs_decode_and_eval() {
        // PCBF-12: copper_foil preset defaults to Hammerstad R_q = 1 um and increases R_s vs smooth copper.
        let mut spec = ProblemSpec::new("ems", 2, "cavity");
        spec.study.params = serde_json::json!({ "f_search": 10.0e9, "n_modes": 1 });
        spec.materials.insert("vac".into(), MaterialAssign::Named("vacuum".into()));
        let lib = femcore::material::Library::load_dir(
            &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../materials"),
        )
        .expect("material library");
        spec.bcs.push(BcSpec {
            on: "cond".into(),
            kind: "surface_impedance".into(),
            params: serde_json::json!({ "copper_foil": true }),
        });
        let mut ctx = Ctx::new(&TestResolver);
        ctx.library = Some(std::sync::Arc::new(lib));
        let prob_foil = decode(&spec, &ctx).unwrap();
        let bc_foil = &prob_foil.surface_impedance[0];
        assert!(bc_foil.copper_foil);
        assert_eq!(bc_foil.roughness_model, "hammerstad");
        assert!((bc_foil.roughness_rq - 1.0e-6).abs() < 1e-18);
        let (r_foil, l_foil) = bc_foil.eval_zs_at(10.0e9);
        let (r_smooth, l_smooth) = normal_metal_surface_impedance(5.8e7, 1.0, 10.0e9, RoughnessModel::None);
        assert!(r_foil > 1.3 * r_smooth && (l_foil - l_smooth).abs() < 1e-24);

        // Explicit roughness_model = "none" overrides copper_foil default roughness.
        spec.bcs[0].params = serde_json::json!({ "copper_foil": true, "roughness_model": "none" });
        let prob_smooth = decode(&spec, &ctx).unwrap();
        let (r_cu_smooth, _) = prob_smooth.surface_impedance[0].eval_zs_at(10.0e9);
        assert!((r_cu_smooth - r_smooth).abs() < 1e-12);

        // Huray model increases resistance monotonically above smooth copper.
        spec.bcs[0].params = serde_json::json!({
            "sigma": 5.8e7,
            "roughness_model": "huray",
            "huray_radius": 0.5e-6,
            "huray_ratio": 1.5
        });
        let prob_hu = decode(&spec, &ctx).unwrap();
        let (r_hu, _) = prob_hu.surface_impedance[0].eval_zs_at(10.0e9);
        assert!(r_hu > r_smooth);

        // FR-K5: inline BCS superconductor without library material + temp_k inheritance + fixed-point f_ref.
        let mut spec_bcs = ProblemSpec::new("ems", 2, "cavity");
        spec_bcs.study.params = serde_json::json!({ "f_search": 5.0e9, "n_modes": 1 });
        spec_bcs.params = serde_json::json!({ "temperature": 1.2 });
        spec_bcs.materials.insert("vac".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
        spec_bcs.bcs.push(BcSpec {
            on: "cond".into(),
            kind: "surface_impedance".into(),
            params: serde_json::json!({
                "tc": 9.2,
                "lambda_l": 40.0e-9,
                "thickness": 100.0e-9,
                "film_model": "kerr",
                "r_res": 10.0e-9,
            }),
        });
        let ctx_nolib = Ctx::new(&TestResolver);
        let prob_bcs = decode(&spec_bcs, &ctx_nolib).unwrap();
        let bc_sc = &prob_bcs.surface_impedance[0];
        assert!(bc_sc.bcs.is_some());
        assert!((bc_sc.temperature - 1.2).abs() < 1e-12);
        assert!(!bc_sc.f_ref_fixed && bc_sc.f_ref == 0.0);
        assert!(bc_sc.l_k_sq > 0.0 && bc_sc.r_s >= 10.0e-9);
        let fp = prob_bcs.fixed_point_ibc_freq(5.0e9, [5.15e9]);
        assert_eq!(fp, Some(5.15e9));
    }

    #[test]
    fn to_branch_model_parity_for_ports_jj_and_elements() {
        use nyx_physics::lumped::{BranchModel, TouchstoneNetwork};
        let omega = 2.0 * std::f64::consts::PI * 6.0e9;

        // 1. LumpedPortBc -> TheveninPort
        let lp = LumpedPortBc {
            labels: vec![1],
            name: "p1".into(),
            z0: 50.0,
            direction: [1.0, 0.0, 0.0],
            complex_damping: false,
            mode: "single".into(),
        };
        let bm_lp = lp.to_branch_model();
        assert_eq!(bm_lp, BranchModel::TheveninPort { z0_ohm: 50.0, source_v: [0.0, 0.0] });
        let [g, b] = bm_lp.admittance_1port(omega).unwrap();
        assert!((g - 0.02).abs() < 1e-14 && b.abs() < 1e-14);
        let src = LumpedPortSource { v_source: [1.5, -0.5], z_source: Some(75.0) };
        assert_eq!(
            lp.to_branch_model_with_source(Some(&src)),
            BranchModel::TheveninPort { z0_ohm: 75.0, source_v: [1.5, -0.5] }
        );

        // 2. LumpedJjBc -> JosephsonJunction matching ibc.rs linear L_tot + C_j
        let (l_j, e_j_hz) = resolve_jj_l_and_ej(0.0, 18.0e9);
        let jj = LumpedJjBc {
            labels: vec![2],
            name: "q1".into(),
            l_j,
            e_j_hz,
            c_j: 45.0e-15,
            e_l_hz: 2.5e9,
            phi_ext_rad: 0.3,
            n_g: 0.1,
            squid_asymmetry: None,
            direction: [0.0, 1.0, 0.0],
            formulation: "rank1".into(),
        };
        let inv_l_expected = jj_inv_l_tot(l_j, jj.e_l_hz);
        let [g_jj, b_jj] = jj.to_branch_model().admittance_1port(omega).unwrap();
        assert_eq!(g_jj, 0.0);
        assert!((b_jj - (omega * jj.c_j - inv_l_expected / omega)).abs() < 1e-14 * b_jj.abs().max(1.0));

        // 3. LumpedElementBc (Parallel, Series, PiNetwork, TabulatedSParam)
        let el_par = LumpedElementBc {
            labels: vec![3],
            name: "par".into(),
            r_ohm: 100.0,
            l_h: 5.0e-9,
            c_f: 20.0e-15,
            topology: LumpedElementTopology::Parallel,
            ..Default::default()
        };
        assert!(el_par.has_loss());
        let [g_p, b_p] = el_par.to_branch_model().admittance_1port(omega).unwrap();
        assert!((g_p - 0.01).abs() < 1e-14);
        assert!((b_p - (omega * 20.0e-15 - 1.0 / (omega * 5.0e-9))).abs() < 1e-14);

        let el_ser = LumpedElementBc {
            labels: vec![3],
            name: "ser".into(),
            r_ohm: 10.0,
            l_h: 4.0e-9,
            c_f: 1.0e-12,
            topology: LumpedElementTopology::Series,
            ..Default::default()
        };
        let z_re = 10.0;
        let z_im = omega * 4.0e-9 - 1.0 / (omega * 1.0e-12);
        let denom = z_re * z_re + z_im * z_im;
        let [g_s, b_s] = el_ser.to_branch_model().admittance_1port(omega).unwrap();
        assert!((g_s - z_re / denom).abs() < 1e-14);
        assert!((b_s + z_im / denom).abs() < 1e-14);

        let el_pi = LumpedElementBc {
            labels: vec![4],
            name: "ab".into(),
            topology: LumpedElementTopology::PiNetwork,
            r_series_ohm: 0.25,
            l_series_h: 8.0e-12,
            g_shunt_start_s: 1e-4,
            c_shunt_start_f: 25.0e-15,
            g_shunt_end_s: 1e-4,
            c_shunt_end_f: 30.0e-15,
            mode: "cpw_even".into(),
            ..Default::default()
        };
        assert!(el_pi.has_loss());
        let y2 = el_pi.to_branch_model().admittance_2port(omega).unwrap();
        let ys1 = [1e-4, omega * 25.0e-15];
        let ys2 = [1e-4, omega * 30.0e-15];
        let sum00 = y2[0][0][0] + y2[0][1][0];
        let sum01 = y2[0][0][1] + y2[0][1][1];
        let sum10 = y2[1][1][0] + y2[1][0][0];
        let sum11 = y2[1][1][1] + y2[1][0][1];
        assert!((sum00 - ys1[0]).abs() < 1e-14 && (sum01 - ys1[1]).abs() < 1e-14);
        assert!((sum10 - ys2[0]).abs() < 1e-14 && (sum11 - ys2[1]).abs() < 1e-14);

        // Lossless unitary S11 (open circuit S11 = 1) vs lossy S11 = 0 (50 Ohm match) + z0 override
        let net_lossless = TouchstoneNetwork::parse_str("open", "# Hz S RI R 50\n1e9 1.0 0.0\n").unwrap();
        let el_ll = LumpedElementBc {
            topology: LumpedElementTopology::TabulatedSParam,
            touchstone: Some(net_lossless),
            z0_ohm: 75.0,
            ..Default::default()
        };
        assert!(!el_ll.has_loss());
        assert!(matches!(
            el_ll.to_branch_model(),
            BranchModel::TabulatedSParam { z0_ohm, .. } if (z0_ohm - 75.0).abs() < 1e-12
        ));

        let net_lossy = TouchstoneNetwork::parse_str("match50", "# Hz S RI R 50\n1e9 0.0 0.0\n").unwrap();
        let el_match = LumpedElementBc {
            topology: LumpedElementTopology::TabulatedSParam,
            touchstone: Some(net_lossy),
            ..Default::default()
        };
        assert!(el_match.has_loss());
        let [g_m, b_m] = el_match.to_branch_model().admittance_1port(omega).unwrap();
        assert!((g_m - 0.02).abs() < 1e-14 && b_m.abs() < 1e-14);
    }

    #[test]
    fn lumped_element_and_lumped_branch_decode_validation() {
        let mut s_cav = ProblemSpec::new("ems", 2, "cavity");
        s_cav.study.params = serde_json::json!({ "f_search": 5.0e9, "n_modes": 1 });
        s_cav.materials.insert("vac".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
        s_cav.bcs.push(BcSpec {
            on: "cond".into(),
            kind: "lumped_element".into(),
            params: serde_json::json!({
                "name": "tab_bad",
                "topology": "tabulated_sparam",
                "touchstone": "# GHz S RI R 50\n5.0 0.0 0.0\n",
                "direction": [1.0, 0.0, 0.0]
            }),
        });
        let ctx = Ctx::new(&TestResolver);
        let err = decode(&s_cav, &ctx).unwrap_err();
        assert!(matches!(err, Error::Unsupported(ref msg) if msg.contains("tabulated_sparam")), "got {err:?}");

        // Valid pi_network + coordinates-derived direction on lumped_branch in driven study
        let mut s_drv = ProblemSpec::new("ems", 2, "driven");
        s_drv.study.params = serde_json::json!({ "freqs_hz": [5.0e9] });
        s_drv.materials.insert("vac".into(), MaterialAssign::Props([("eps_r".into(), 1.0)].into()));
        s_drv.bcs.push(BcSpec {
            on: "cond".into(),
            kind: "lumped_branch".into(),
            params: serde_json::json!({
                "name": "ab_branch",
                "model": "pi_network",
                "start": [0.0, 0.0, 0.0],
                "end": [0.0, 1.0e-4, 0.0],
                "width_m": 40.0e-6,
                "l_series_h": 12.0e-12,
                "c_shunt_start_f": 25.0e-15,
                "c_shunt_end_f": 25.0e-15,
                "mode": "cpw_even"
            }),
        });
        s_drv.bcs.push(BcSpec {
            on: "cond".into(),
            kind: "lumped_branch".into(),
            params: serde_json::json!({
                "name": "p1",
                "model": "thevenin_port",
                "Z_0": 50.0,
                "v_source": 1.0,
                "v_source_phase_deg": 90.0
            }),
        });
        let prob = decode(&s_drv, &ctx).unwrap();
        assert_eq!(prob.lumped_elements.len(), 1);
        assert_eq!(prob.lumped_elements[0].topology, LumpedElementTopology::PiNetwork);
        assert!((prob.lumped_elements[0].direction[1] - 1.0).abs() < 1e-12);
        assert_eq!(prob.lumped_ports.len(), 1);
        assert!((prob.lumped_port_sources["p1"].v_source[1] - 1.0).abs() < 1e-12);

        // Non-passive Touchstone must be rejected during decode
        s_drv.bcs[0] = BcSpec {
            on: "cond".into(),
            kind: "lumped_element".into(),
            params: serde_json::json!({
                "name": "active",
                "topology": "tabulated_sparam",
                "touchstone": "# GHz S RI R 50\n5.0 1.05 0.0\n",
            }),
        };
        assert!(decode(&s_drv, &ctx).is_err());
    }
}
