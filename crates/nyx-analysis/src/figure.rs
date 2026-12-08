// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Figures of the modes of a result (ADR 99): a gallery of modes (`|u|` on the deformed section, the outline of the regions, arrows of the in-plane
//! motion) and the component view of chosen modes (`|u|`, the in-plane components, the propagation component in quadrature). Every mode is put in
//! the phase of `modeview` first. Nothing here names a physics: a vector field is found by the names of its cell fields, the title of a mode
//! comes from its label and from the scalars the study wrote for it, the outline comes from the cell labels of the mesh.

use crate::canvas::{Anchor, Canvas, Item, Rgba, INK, MUTED};
use crate::modeview::{align, AlignOptions, AlignedMode};
use crate::raster::{raster_field, text_width, ColouredTri};
use crate::section::Section;
pub use crate::view3d::{Camera3d, ClipBox, EdgeMode, PlaneSpec};
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::mesh::quality::cell_scaled_jacobian_min;
use femcore::mesh::SimplexMesh;
use femcore::meshing::{curve2, curve3, pml_geom::mixed_cell_scaled_jacobian_min};
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::model::RegionKind;
use nyx_physics::{Discretisation, Error, FieldFrame, Mesh, Scalar, SolveResult};
use std::collections::{BTreeMap, BTreeSet};

/// Colour maps of the figures. The tables are those of the window (`crates/app/src/colormap.rs`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Cmap {
    Viridis,
    Cividis,
    Inferno,
    Coolwarm,
}

impl Cmap {
    pub fn parse(s: &str) -> Option<Cmap> {
        match s.to_ascii_lowercase().as_str() {
            "viridis" => Some(Cmap::Viridis),
            "cividis" => Some(Cmap::Cividis),
            "inferno" => Some(Cmap::Inferno),
            "coolwarm" | "cool-warm" => Some(Cmap::Coolwarm),
            _ => None,
        }
    }

    pub fn at(self, t: f64) -> [f32; 3] {
        let t = if t.is_finite() { t.clamp(0.0, 1.0) as f32 } else { 0.0 };
        let table: &[[f32; 3]] = match self {
            Cmap::Viridis => &VIRIDIS,
            Cmap::Cividis => &CIVIDIS,
            Cmap::Inferno => &INFERNO,
            Cmap::Coolwarm => &COOLWARM,
        };
        let x = t * (table.len() - 1) as f32;
        let i = (x.floor() as usize).min(table.len() - 2);
        let f = x - i as f32;
        let (a, b) = (table[i], table[i + 1]);
        [a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f, a[2] + (b[2] - a[2]) * f]
    }
}

#[allow(clippy::approx_constant)]
const VIRIDIS: [[f32; 3]; 11] = [
    [0.267, 0.005, 0.329],
    [0.283, 0.141, 0.458],
    [0.254, 0.265, 0.530],
    [0.207, 0.372, 0.553],
    [0.164, 0.471, 0.558],
    [0.128, 0.567, 0.551],
    [0.135, 0.659, 0.518],
    [0.267, 0.749, 0.441],
    [0.478, 0.821, 0.318],
    [0.741, 0.873, 0.150],
    [0.993, 0.906, 0.144],
];
const INFERNO: [[f32; 3]; 11] = [
    [0.001, 0.000, 0.014],
    [0.087, 0.044, 0.224],
    [0.258, 0.039, 0.406],
    [0.416, 0.090, 0.433],
    [0.578, 0.148, 0.404],
    [0.735, 0.216, 0.330],
    [0.865, 0.317, 0.226],
    [0.954, 0.469, 0.103],
    [0.988, 0.652, 0.040],
    [0.964, 0.859, 0.264],
    [0.988, 0.998, 0.645],
];
const COOLWARM: [[f32; 3]; 5] =
    [[0.230, 0.299, 0.754], [0.552, 0.691, 0.996], [0.866, 0.866, 0.866], [0.956, 0.604, 0.486], [0.706, 0.016, 0.150]];
const CIVIDIS: [[f32; 3]; 11] = [
    [0.000000, 0.135112, 0.304751],
    [0.046205, 0.203903, 0.440196],
    [0.208926, 0.272546, 0.424809],
    [0.313287, 0.343120, 0.425120],
    [0.401418, 0.411790, 0.440708],
    [0.488697, 0.485318, 0.471008],
    [0.582087, 0.558670, 0.468118],
    [0.683950, 0.638793, 0.444251],
    [0.785965, 0.720438, 0.399613],
    [0.896818, 0.811030, 0.320982],
    [0.995737, 0.909344, 0.217772],
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    /// every chosen mode as `|u|` with the outline and arrows
    Gallery,
    /// per chosen mode a row: `|u|`, each in-plane component, the propagation component in quadrature
    Components,
    /// arbitrary or axis-aligned 2D slice through a 3D mesh with exact un-averaged P2 sub-tet evaluation
    Slice3d,
    /// 3D cutaway rendering of exterior and clipped interior faces, optional isosurfaces, and edges
    Cutaway3d,
    /// 3D translucent marching-tetrahedra isosurface shells
    Isosurface3d,
    /// 3D region-coloured exterior/cutaway mesh inspection view
    Mesh3d,
    /// 2x2 orthographic + isometric multi-view layout (Front XZ, Right YZ, Top XY, Iso)
    Quad,
}

impl Kind {
    pub fn parse(s: &str) -> Option<Kind> {
        match s {
            "gallery" => Some(Kind::Gallery),
            "components" => Some(Kind::Components),
            "slice3d" => Some(Kind::Slice3d),
            "cutaway3d" => Some(Kind::Cutaway3d),
            "isosurface3d" => Some(Kind::Isosurface3d),
            "mesh3d" => Some(Kind::Mesh3d),
            "quad" => Some(Kind::Quad),
            _ => None,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Kind::Gallery => "gallery",
            Kind::Components => "components",
            Kind::Slice3d => "slice3d",
            Kind::Cutaway3d => "cutaway3d",
            Kind::Isosurface3d => "isosurface3d",
            Kind::Mesh3d => "mesh3d",
            Kind::Quad => "quad",
        }
    }
}

/// Highlight / coloring mode for geometry and mesh inspection figures.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum OverlayKind {
    #[default]
    Regions,
    Bcs,
    Ports,
    Pml,
    Quality,
    LambdaPerH,
    CurvedJacobian,
}

impl OverlayKind {
    pub fn parse(s: &str) -> Option<OverlayKind> {
        match s.to_ascii_lowercase().as_str() {
            "regions" => Some(OverlayKind::Regions),
            "bcs" | "bc" => Some(OverlayKind::Bcs),
            "ports" | "port" => Some(OverlayKind::Ports),
            "pml" => Some(OverlayKind::Pml),
            "quality" => Some(OverlayKind::Quality),
            "lambda_per_h" | "lambda/h" => Some(OverlayKind::LambdaPerH),
            "curved_jacobian" => Some(OverlayKind::CurvedJacobian),
            _ => None,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            OverlayKind::Regions => "regions",
            OverlayKind::Bcs => "bcs",
            OverlayKind::Ports => "ports",
            OverlayKind::Pml => "pml",
            OverlayKind::Quality => "quality",
            OverlayKind::LambdaPerH => "lambda_per_h",
            OverlayKind::CurvedJacobian => "curved_jacobian",
        }
    }

    pub fn is_heatmap(self) -> bool {
        matches!(self, OverlayKind::Quality | OverlayKind::LambdaPerH | OverlayKind::CurvedJacobian)
    }
}

/// Named tag mapping domain or boundary integer labels to a semantic kind and display name.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct OverlayTag {
    pub labels: Vec<i32>,
    pub is_domain: bool,
    pub kind: String,
    pub name: String,
}

/// Optional camera/window focus target, explicit 3D bounds `[xmin, xmax, ymin, ymax, zmin, zmax]`, and annotated markers.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct FigureFocus {
    pub target: Option<String>,
    pub bounds: Option<[f64; 6]>,
    pub markers: Vec<([f64; 3], String)>,
}

#[derive(Clone, Debug)]
pub struct FigureOptions {
    pub kind: Kind,
    /// the modes (0-based solution numbers); the first `max_modes` when `None`
    pub modes: Option<Vec<usize>>,
    pub max_modes: usize,
    pub columns: usize,
    /// width of a panel in canvas units
    pub panel_width: f64,
    /// the colour map of `|u|` (default Inferno); the signed components always use Coolwarm
    pub cmap: Cmap,
    /// the largest motion of the deformed shape as a fraction of the window width (0 draws the undeformed section). Default: 0.05 for a
    /// displacement (a vector field named `u`, as `nyx-sms` names it) and 0 for any other field, which is not a motion of the material
    pub warp: Option<f64>,
    pub arrows: bool,
    /// the window (x0, x1, z0, z1) in metres; the extent of the mode when `None`
    pub window: Option<[f64; 4]>,
    /// the plane a 3D mesh is cut on (y in metres); its first plane when `None`
    pub at: Option<f64>,
    pub core: Option<Vec<i32>>,
    pub family: Option<String>,
    /// optional scalar formula evaluated per cell node in 3D views (`"re(Ex)"`, `"abs(Ey)"`, `"im(Ey)"`, `"abs2(E)"`)
    pub expr: Option<String>,
    /// slice plane for `Slice3d` (defaults to `z` midplane or `at`)
    pub plane: Option<PlaneSpec>,
    /// active cutaway bounds for `Cutaway3d` / `Isosurface3d` / `Mesh3d`
    pub clip: Option<ClipBox>,
    /// explicit isosurface levels for `Isosurface3d` or `Cutaway3d`
    pub isosurfaces: Option<Vec<f64>>,
    /// zero-copy Bloch tiling repeat count along `periodic_shift` (default 1)
    pub repeat_periodic: usize,
    /// edge overlay mode for 3D views (`None | Regions | Mesh`)
    pub show_edges: EdgeMode,
    /// orthographic 3D camera angles
    pub camera: Camera3d,
    /// lattice translation vector in metres for `repeat_periodic > 1`
    pub periodic_shift: Option<[f64; 3]>,
    /// Floquet phase advance per period in radians (`exp(-i * m * periodic_phase)`)
    pub periodic_phase: f64,
    /// semantic overlay coloring for geometry and mesh inspection views
    pub overlay: OverlayKind,
    /// optional per-domain wave wavelength in metres (required by `OverlayKind::LambdaPerH`)
    pub domain_wavelengths: BTreeMap<i32, f64>,
    /// optional anisotropic z exaggeration around z-midpoint for thin-film geometries
    pub z_scale: Option<f64>,
    /// optional focus region/bounds zoom and point markers
    pub focus: Option<FigureFocus>,
}

impl Default for FigureOptions {
    fn default() -> Self {
        FigureOptions {
            kind: Kind::Gallery,
            modes: None,
            max_modes: 12,
            columns: 4,
            panel_width: 250.0,
            cmap: Cmap::Inferno,
            warp: None,
            arrows: true,
            window: None,
            at: None,
            core: None,
            family: None,
            expr: None,
            plane: None,
            clip: None,
            isosurfaces: None,
            repeat_periodic: 1,
            show_edges: EdgeMode::Regions,
            camera: Camera3d::default(),
            periodic_shift: None,
            periodic_phase: 0.0,
            overlay: OverlayKind::Regions,
            domain_wavelengths: BTreeMap::new(),
            z_scale: None,
            focus: None,
        }
    }
}

pub(crate) const PANEL_BG: Rgba = [17, 24, 39, 255];
pub(crate) const OUTLINE: Rgba = [148, 163, 184, 230];
const ARROW: Rgba = [34, 211, 238, 235];

pub(crate) fn bytes(c: [f32; 3]) -> Rgba {
    [(c[0] * 255.0 + 0.5) as u8, (c[1] * 255.0 + 0.5) as u8, (c[2] * 255.0 + 0.5) as u8, 255]
}

/// `17.944 GHz` for 1.7944e10 with the unit Hz.
pub(crate) fn si(v: f64, unit: &str) -> String {
    let a = v.abs();
    let (s, p) = if a == 0.0 {
        (1.0, "")
    } else if a >= 1e12 {
        (1e-12, "T")
    } else if a >= 1e9 {
        (1e-9, "G")
    } else if a >= 1e6 {
        (1e-6, "M")
    } else if a >= 1e3 {
        (1e-3, "k")
    } else if a >= 1.0 {
        (1.0, "")
    } else if a >= 1e-3 {
        (1e3, "m")
    } else if a >= 1e-6 {
        (1e6, "u")
    } else {
        (1e9, "n")
    };
    format!("{:.3} {p}{unit}", v * s).replace(".000 ", " ")
}

/// The two lines under a mode's number: what the study wrote for it (its label, the frequency, Q, the shares of its energy).
pub(crate) fn mode_lines(result: &SolveResult, k: usize) -> (String, String) {
    let sol = &result.solutions[k];
    let scalar = |name: &str| {
        result
            .scalars
            .iter()
            .find(|(n, _)| n == name)
            .and_then(|(_, v)| if let Scalar::Num(x) = v { Some(*x) } else { None })
    };
    let n = k + 1;
    let mut head = format!("mode {n}");
    let hz = sol.label.contains("Hz");
    if let (Some(re), Some(im)) = (scalar(&format!("f re {n} (Hz)")), scalar(&format!("f im {n} (Hz)"))) {
        head = format!("{head}: {}", si(re, "Hz"));
        if im.abs() > 0.0 {
            head = format!("{head}, Q {:.1}", re / (2.0 * im.abs()));
        }
    } else if let (true, Some(v)) = (hz, sol.value) {
        head = format!("{head}: {}", si(v, "Hz"));
    } else if let Some(e) = sol.eigenvalue {
        let name = if result.study == "modes" { "n_eff = " } else { "" };
        head = format!(
            "{head}: {name}{:.5}{}",
            e[0],
            if e[1].abs() > 1e-9 { format!(" {:+.2e}i", e[1]) } else { String::new() }
        );
    } else {
        head = sol.label.clone();
    }
    // the shares of the energy, as the study wrote them: `<what> share N` and `share in <region> N`
    let suffix = format!(" {n}");
    let mut shares: Vec<(String, f64)> = result
        .scalars
        .iter()
        .filter_map(|(name, v)| {
            let base = name.strip_suffix(&suffix)?;
            let Scalar::Num(x) = v else { return None };
            (base.ends_with("share") || base.starts_with("share in")).then(|| (base.replace(" share", ""), *x))
        })
        .collect();
    shares.sort_by(|a, b| b.1.total_cmp(&a.1));
    let line: Vec<String> =
        shares.iter().take(3).filter(|(_, x)| *x >= 0.005).map(|(b, x)| format!("{b} {:.0}%", 100.0 * x)).collect();
    (head, line.join("   "))
}

/// Everything a panel needs of one mode.
struct Prepared {
    k: usize,
    mode: AlignedMode,
}

fn extent(section: &Section, mode: &AlignedMode, level: f64) -> Option<[f64; 4]> {
    let mag = mode.magnitude();
    let mut b = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
    for (i, p) in section.xz.iter().enumerate() {
        if mag[i] >= level {
            b = [b[0].min(p[0]), b[1].max(p[0]), b[2].min(p[1]), b[3].max(p[1])];
        }
    }
    (b[0] <= b[1] && b[2] <= b[3]).then_some(b)
}

pub(crate) struct Frame {
    pub(crate) x: f64,
    pub(crate) y: f64,
    pub(crate) w: f64,
    pub(crate) h: f64,
    pub(crate) win: [f64; 4],
}

impl Frame {
    pub(crate) fn map(&self, p: [f64; 2]) -> [f64; 2] {
        [
            self.x + (p[0] - self.win[0]) / (self.win[1] - self.win[0]) * self.w,
            self.y + (self.win[3] - p[1]) / (self.win[3] - self.win[2]) * self.h,
        ]
    }
}

/// What was done to one mode to draw it: the numbers that make the picture reproducible.
#[derive(Clone, Debug)]
pub struct ModeNote {
    /// 1-based, as the study numbers its modes
    pub mode: usize,
    /// the vector field drawn (`u`, `E`)
    pub field: String,
    /// the angle the mode was rotated by, degrees
    pub phase_deg: f64,
    pub flipped: bool,
    /// the peak of `|u|` before scaling
    pub peak: f64,
    /// the share of the propagation component's energy that is in `Re` after the phase step (near 0: in quadrature)
    pub quadrature: Option<f64>,
    /// whether the field has an imaginary part (a real field is drawn as the solver kept it)
    pub complex: bool,
}

#[derive(Clone, Debug)]
pub struct Figure {
    pub canvas: Canvas,
    pub modes: Vec<ModeNote>,
    /// the window drawn (x0, x1, z0, z1), metres
    pub window: [f64; 4],
    /// the plane of the section of a 3D mesh
    pub at: Option<f64>,
    /// names/labels of the regions or overlay tags shown in the figure legend
    pub regions_shown: Vec<String>,
    /// physical bounding box `[lo, hi]` in metres when available
    pub bbox: Option<[[f64; 3]; 2]>,
    /// true when the figure uses discrete region/BC/Port/PML colors rather than a continuous scalar colormap
    pub discrete_palette: bool,
    /// diagnostic warnings raised while rendering pre-solve overlays (e.g., curved Jacobian checks)
    pub warnings: Vec<String>,
}

/// Renders a pre-solve mesh inspection figure (2D or 3D) on a [`MixedDiscretisation`].
pub fn mesh_figure_on_mixed(
    mesh: &MixedDiscretisation,
    labels: Option<&LabelMap>,
    o: &FigureOptions,
    title: Option<&str>,
    overlay_tags: &[OverlayTag],
) -> Result<Figure, Error> {
    let _ = validate_z_scale(o.z_scale)?;
    match mesh.dim {
        2 => render_mesh_2d(mesh, labels, o, title, overlay_tags),
        3 => crate::view3d::mesh_figure_3d_on(mesh, labels, o, title, overlay_tags),
        d => Err(Error::invalid(format!("unsupported mesh dimension {d} (expected 2 or 3)"))),
    }
}

/// Renders a pre-solve CAD/B-rep geometry figure (2D or 3D) on an [`Evaluated`] model.
pub fn geometry_figure(
    ev: &Evaluated,
    labels: Option<&LabelMap>,
    o: &FigureOptions,
    title: Option<&str>,
    overlay_tags: &[OverlayTag],
) -> Result<Figure, Error> {
    let _ = validate_z_scale(o.z_scale)?;
    if o.overlay.is_heatmap() {
        return Err(Error::invalid(format!(
            "`overlay = \"{}\"` requires a mesh (`source = \"mesh\"`), not geometry",
            o.overlay.as_str()
        )));
    }
    let cx = ev.complex();
    match cx.dim {
        2 => render_geometry_2d(ev, labels, o, title, overlay_tags),
        3 => crate::view3d::geometry_figure_3d(ev, labels, o, title, overlay_tags),
        d => Err(Error::invalid(format!("unsupported geometry dimension {d} (expected 2 or 3)"))),
    }
}

/// The figure of the modes of `result`, solved on `mesh`.
pub fn mode_figure(mesh: &Mesh, result: &SolveResult, o: &FigureOptions) -> Result<Figure, Error> {
    let mixed = crate::resolve_result_mixed(mesh, result)?;
    mode_figure_on_mixed(&mixed, result, o)
}

/// The same on a [`SimplexMesh`] solver discretisation (forwarding shim until downstream callers finish moving to [`mode_figure_on_mixed`]).
pub fn mode_figure_on(disc: &Discretisation, result: &SolveResult, o: &FigureOptions) -> Result<Figure, Error> {
    let mixed = MixedDiscretisation::from_simplex_mesh(disc).map_err(Error::invalid)?;
    mode_figure_on_mixed(&mixed, result, o)
}

/// The same on a native [`MixedDiscretisation`].
pub fn mode_figure_on_mixed(
    disc: &MixedDiscretisation,
    result: &SolveResult,
    o: &FigureOptions,
) -> Result<Figure, Error> {
    if matches!(o.kind, Kind::Mesh3d | Kind::Quad) {
        if let Some(m) = &o.modes {
            if let Some(&bad) = m.iter().find(|&&k| k >= result.solutions.len()) {
                return Err(Error::invalid(format!(
                    "mode {} is not in the result, which has {}",
                    bad + 1,
                    result.solutions.len()
                )));
            }
        }
        if disc.dim == 2 {
            let title = format!("{}: 2D mesh", result.physics);
            return mesh_figure_on_mixed(disc, None, o, Some(&title), &[]);
        }
        return crate::view3d::figure_3d_on(disc, result, o);
    }
    if matches!(o.kind, Kind::Slice3d | Kind::Cutaway3d | Kind::Isosurface3d) {
        return crate::view3d::figure_3d_on(disc, result, o);
    }
    if result.solutions.is_empty() {
        return Err(Error::invalid("the result has no solutions to draw"));
    }
    let section = Section::new(disc, result.field_sample_order(), o.at).map_err(Error::invalid)?;
    let picks: Vec<usize> = match &o.modes {
        Some(m) => m.clone(),
        None => (0..result.solutions.len().min(o.max_modes.max(1))).collect(),
    };
    if let Some(&bad) = picks.iter().find(|&&k| k >= result.solutions.len()) {
        return Err(Error::invalid(format!(
            "mode {} is not in the result, which has {}",
            bad + 1,
            result.solutions.len()
        )));
    }
    const AXES: [char; 3] = ['x', 'y', 'z'];
    let frame = FieldFrame::of(result);
    let prop_char = frame.as_ref().map(|f| AXES[f.propagation]).unwrap_or('y');
    let opts = AlignOptions { family: o.family.clone(), core: o.core.clone(), propagation: prop_char };
    let mut prep = vec![];
    for &k in &picks {
        prep.push(Prepared { k, mode: align(&section, &result.solutions[k], &opts)? });
    }
    // The window comes from the data: the places where a mode is above 12 % of its peak, with a margin. Modes of similar extent share one window
    // (so that they can be compared); a mode more than twice as wide as the narrowest (a slab mode next to the guided ones) gets its own.
    let exts: Vec<Option<[f64; 4]>> = prep.iter().map(|p| extent(&section, &p.mode, 0.12)).collect();
    let narrowest = exts.iter().flatten().map(|e| e[1] - e[0]).fold(f64::INFINITY, f64::min);
    let shared = |e: &Option<[f64; 4]>| e.is_some_and(|e| e[1] - e[0] <= 2.0 * narrowest);
    let win = match o.window {
        Some(w) => w,
        None => {
            let mut b = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
            for e in exts.iter().filter(|e| shared(e)).flatten() {
                b = [b[0].min(e[0]), b[1].max(e[1]), b[2].min(e[2]), b[3].max(e[3])];
            }
            if !(b[0] < b[1] && b[2] < b[3]) {
                let xs = section.xz.iter().map(|p| p[0]);
                let zs = section.xz.iter().map(|p| p[1]);
                b = [
                    xs.clone().fold(f64::INFINITY, f64::min),
                    xs.fold(f64::NEG_INFINITY, f64::max),
                    zs.clone().fold(f64::INFINITY, f64::min),
                    zs.fold(f64::NEG_INFINITY, f64::max),
                ];
            }
            let m = 0.2 * (b[1] - b[0]).max(b[3] - b[2]).max(1e-12);
            [b[0] - m, b[1] + m, b[2] - m, b[3] + m]
        }
    };
    if !(win[1] > win[0] && win[3] > win[2]) {
        return Err(Error::invalid("the window of the figure is empty (x0 < x1 and z0 < z1 are needed)"));
    }
    let aspect = ((win[3] - win[2]) / (win[1] - win[0])).clamp(0.25, 1.6);
    let (pw, ph) = (o.panel_width, o.panel_width * aspect);
    let win = fit_aspect(win, aspect);
    // the window of mode `i`
    let window_of = |i: usize| -> [f64; 4] {
        match (&o.window, &exts[i]) {
            (None, Some(e)) if !shared(&exts[i]) => {
                let m = 0.2 * (e[1] - e[0]).max(e[3] - e[2]).max(1e-12);
                fit_aspect([e[0] - m, e[1] + m, e[2] - m, e[3] + m], aspect)
            }
            _ => win,
        }
    };
    let tris = section.linear_tris();
    let outline = section.outline();
    let columns_per_mode = match o.kind {
        Kind::Gallery => 1,
        Kind::Components => 1 + prep[0].mode.in_plane.len().min(2) + usize::from(prep[0].mode.along.is_some()),
        _ => unreachable!(),
    };
    // the spectrum of the modes goes in the next free panel of a gallery
    let freqs: Vec<Option<f64>> = prep.iter().map(|p| mode_frequency(result, p.k)).collect();
    let spectrum = o.kind == Kind::Gallery && prep.len() >= 3 && freqs.iter().all(Option::is_some);
    let n_panels = prep.len() + usize::from(spectrum);
    let (ncols, nrows) = match o.kind {
        Kind::Gallery => (o.columns.clamp(1, 8).min(n_panels), n_panels.div_ceil(o.columns.clamp(1, 8).min(n_panels))),
        Kind::Components => (columns_per_mode, prep.len()),
        _ => unreachable!(),
    };
    // layout: the tick labels take `lab` on the left of every panel
    let head_h = if o.kind == Kind::Components { 64.0 } else { 46.0 };
    let (left, lab, gap, top_title, foot) = (14.0, 40.0, 14.0, 54.0, 70.0);
    let stride = lab + pw + gap;
    let (note_a, note_b) = (key_text(&prep[0].mode.prefix, "um"), footer_text(&prep[0].mode.prefix));
    let width = (left + ncols as f64 * stride + 6.0)
        .max(left + lab + 180.0 + 12.0 + text_width(&note_a, 11.0) + 10.0)
        .max(left + lab + text_width(&note_b, 11.0) + 10.0);
    let row_h = head_h + ph + 30.0;
    let height = top_title + nrows as f64 * row_h + foot;
    let mut cv = Canvas::new(width, height);
    let place = match section.at {
        Some(y) => format!("section of the 3D mesh at y = {}", si(y, "m")),
        None => "cross-section".to_string(),
    };
    cv.bold(left, 30.0, &format!("{}: {} ({place})", result.physics, result.study), 18.0, INK, Anchor::Start);
    let (unit, uname) = length_unit(win[1] - win[0]);
    let warp_frac = o.warp.unwrap_or(if prep[0].mode.prefix == "u" { 0.07 } else { 0.0 });
    let axis_of = |m: &AlignedMode, a: char| m.axes.iter().position(|&c| c == a);
    for (idx, p) in prep.iter().enumerate() {
        let (r, c0) = match o.kind {
            Kind::Gallery => (idx / ncols, idx % ncols),
            Kind::Components => (idx, 0),
            _ => unreachable!(),
        };
        let m = &p.mode;
        let mw = window_of(idx);
        let warp_len = warp_frac * (mw[1] - mw[0]);
        let (head, sub) = mode_lines(result, p.k);
        let (ax0, ax1) = frame.as_ref().map(|f| (AXES[f.lateral], AXES[f.normal])).unwrap_or(('x', 'z'));
        let (ix, iz) = (axis_of(m, ax0), axis_of(m, ax1));
        let shift = |i: usize| -> [f64; 2] {
            let q = section.xz[i];
            match (ix, iz) {
                (Some(a), Some(b)) if warp_len > 0.0 => [q[0] + warp_len * m.re[a][i], q[1] + warp_len * m.re[b][i]],
                _ => q,
            }
        };
        let pos: Vec<[f64; 2]> = (0..section.n_nodes()).map(shift).collect();
        let mag = m.magnitude();
        struct Col {
            title: String,
            values: Vec<f64>,
            signed: Option<f64>,
            arrows: bool,
        }
        let mut cols: Vec<Col> = vec![Col {
            title: if o.kind == Kind::Components { format!("|{}|", m.prefix) } else { String::new() },
            values: mag.clone(),
            signed: None,
            arrows: o.arrows,
        }];
        if o.kind == Kind::Components {
            for &c in m.in_plane.iter().take(2) {
                let v = m.re[c].clone();
                let mx = v.iter().fold(0.0f64, |a, x| a.max(x.abs())).max(1e-12);
                cols.push(Col {
                    title: format!("Re {}{}", m.prefix, m.axes[c]),
                    values: v,
                    signed: Some(mx),
                    arrows: false,
                });
            }
            if let Some(c) = m.along {
                let (v, part) = m.quadrature_part(c);
                let v = v.to_vec();
                let mx = v.iter().fold(0.0f64, |a, x| a.max(x.abs())).max(1e-12);
                // a real field has no Re or Im: it is the amplitude the solver kept
                let title = if m.complex {
                    format!("{part} {}{}", m.prefix, m.axes[c])
                } else {
                    format!("{}{}", m.prefix, m.axes[c])
                };
                cols.push(Col { title, values: v, signed: Some(mx), arrows: false });
            }
        }
        for (ci, col) in cols.iter().enumerate() {
            let x = left + lab + (c0 + ci) as f64 * stride;
            let y = top_title + r as f64 * row_h + head_h;
            let fr = Frame { x, y, w: pw, h: ph, win: mw };
            cv.push(Item::Rect { x, y, w: pw, h: ph, fill: Some(PANEL_BG), stroke: None });
            // the field, as an image of twice the panel in pixels
            let (iw, ih) = ((pw * 2.0).ceil() as u32, (ph * 2.0).ceil() as u32);
            let to_img = |q: [f64; 2]| -> [f64; 2] {
                let f = fr.map(q);
                [(f[0] - x) * 2.0, (f[1] - y) * 2.0]
            };
            let colour = |v: f64| match col.signed {
                None => o.cmap.at(v),
                Some(mx) => Cmap::Coolwarm.at(0.5 + 0.5 * v / mx),
            };
            let img_tris: Vec<ColouredTri> = tris
                .iter()
                .map(|t| {
                    let n = [t[0] as usize, t[1] as usize, t[2] as usize];
                    (
                        [to_img(pos[n[0]]), to_img(pos[n[1]]), to_img(pos[n[2]])],
                        [colour(col.values[n[0]]), colour(col.values[n[1]]), colour(col.values[n[2]])],
                    )
                })
                .collect();
            cv.push(Item::Image { x, y, w: pw, h: ph, px: iw, py: ih, rgba: raster_field(iw, ih, &img_tris) });
            // the undeformed section: the borders of its regions, from the cell labels of the mesh
            for seg in &outline {
                if let Some(pts) = clip(
                    fr.map(section.xz[seg[0] as usize]),
                    fr.map(section.xz[seg[1] as usize]),
                    [x, y, x + pw, y + ph],
                ) {
                    cv.push(Item::Line { pts: pts.to_vec(), color: OUTLINE, width: 1.0 });
                }
            }
            if col.arrows {
                if let (Some(a), Some(b)) = (ix, iz) {
                    let extent_w = exts[idx].map_or(mw[1] - mw[0], |e| e[1] - e[0]).min(mw[1] - mw[0]);
                    // about nine arrows across the mode, never closer than 1/40 of the window
                    let spacing = (extent_w / 9.0).max((mw[1] - mw[0]) / 40.0);
                    draw_arrows(&mut cv, &fr, &section, &tris, (&m.re[a], &m.re[b]), spacing, warp_len);
                }
            }
            cv.push(Item::Rect { x, y, w: pw, h: ph, fill: None, stroke: Some(([71, 85, 105, 255], 0.8)) });
            draw_ticks(&mut cv, &fr, unit);
            if let Some(mx) = col.signed {
                cv.text(x + pw - 4.0, y + 12.0, &format!("+-{mx:.2}"), 10.5, INK, Anchor::End);
            }
            if o.kind == Kind::Components {
                cv.bold(x + pw / 2.0, y - 8.0, &col.title, 12.5, INK, Anchor::Middle);
            }
        }
        // the heading of the mode (a gallery: over its panel; components: over the row)
        let hx = left + lab + c0 as f64 * stride;
        let hy = top_title + r as f64 * row_h;
        let head_y = if o.kind == Kind::Components { hy + 10.0 } else { hy + 16.0 };
        cv.bold(hx, head_y, &head, 14.0, INK, Anchor::Start);
        let mut note = sub;
        if let Some(q) = m.quadrature {
            if q > 0.05 {
                note = format!(
                    "{note}{}Re of the propagation component {:.0}% (not in quadrature)",
                    if note.is_empty() { "" } else { "   " },
                    100.0 * q
                );
            }
        }
        if !note.is_empty() {
            cv.text(hx, head_y + 15.0, &note, 11.0, MUTED, Anchor::Start);
        }
    }
    if spectrum {
        let (r, c0) = (prep.len() / ncols, prep.len() % ncols);
        let x = left + lab + c0 as f64 * stride;
        let y = top_title + r as f64 * row_h + head_h;
        let numbers: Vec<usize> = prep.iter().map(|p| p.k + 1).collect();
        let f: Vec<f64> = freqs.iter().map(|f| f.unwrap_or(0.0)).collect();
        draw_spectrum(&mut cv, x, y, pw, ph, &numbers, &f);
        cv.bold(x, top_title + r as f64 * row_h + 16.0, "Spectrum of the modes drawn", 14.0, INK, Anchor::Start);
    }
    // the key and what was done to the modes
    let ky = top_title + nrows as f64 * row_h + 14.0;
    let kw = 180.0;
    let steps = 40;
    for i in 0..steps {
        let t = i as f64 / (steps - 1) as f64;
        cv.push(Item::Rect {
            x: left + lab + i as f64 * kw / steps as f64,
            y: ky,
            w: kw / steps as f64 + 0.6,
            h: 10.0,
            fill: Some(bytes(o.cmap.at(t))),
            stroke: None,
        });
    }
    cv.text(left + lab, ky + 24.0, "0", 10.5, MUTED, Anchor::Start);
    cv.text(left + lab + kw, ky + 24.0, "1", 10.5, MUTED, Anchor::End);
    cv.text(left + lab + kw + 12.0, ky + 9.0, &key_text(&prep[0].mode.prefix, uname), 11.0, MUTED, Anchor::Start);
    cv.text(left + lab, ky + 44.0, &footer_text(&prep[0].mode.prefix), 11.0, MUTED, Anchor::Start);
    let modes = prep
        .iter()
        .map(|p| ModeNote {
            mode: p.k + 1,
            field: p.mode.prefix.clone(),
            phase_deg: p.mode.theta.to_degrees(),
            flipped: p.mode.flipped,
            peak: p.mode.peak,
            quadrature: p.mode.quadrature,
            complex: p.mode.complex,
        })
        .collect();
    Ok(Figure {
        canvas: cv,
        modes,
        window: win,
        at: section.at,
        regions_shown: Vec::new(),
        bbox: None,
        discrete_palette: false,
        warnings: Vec::new(),
    })
}

fn key_text(prefix: &str, uname: &str) -> String {
    let deform = if prefix == "u" { " The section is deformed by Re u." } else { "" };
    format!("|{prefix}| / its peak. Grey lines: the undeformed regions (axes in {uname}).{deform}")
}

fn footer_text(prefix: &str) -> String {
    format!("Each mode is turned to the phase where its in-plane motion is largest in Re {prefix} (sign: largest component positive) and scaled to a peak of 1.")
}

/// The frequency of mode `k` in Hz when the study states one.
fn mode_frequency(result: &SolveResult, k: usize) -> Option<f64> {
    let n = k + 1;
    let sc = |name: String| {
        result
            .scalars
            .iter()
            .find(|(m, _)| *m == name)
            .and_then(|(_, v)| if let Scalar::Num(x) = v { Some(*x) } else { None })
    };
    sc(format!("f re {n} (Hz)")).or_else(|| sc(format!("f{n} (Hz)"))).or_else(|| {
        let s = &result.solutions[k];
        if s.label.contains("Hz") {
            s.value
        } else {
            None
        }
    })
}

/// A unit of length for a window `w` metres wide: the factor to metres and its name.
pub(crate) fn length_unit(w: f64) -> (f64, &'static str) {
    if w >= 1e-3 {
        (1e-3, "mm")
    } else if w >= 2e-7 {
        (1e-6, "\u{b5}m")
    } else {
        (1e-9, "nm")
    }
}

/// Round numbers (1, 2, 5 times a power of ten) inside `lo..=hi`, about `n` of them.
fn nice_ticks(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    let raw = (hi - lo) / n.max(1) as f64;
    if raw <= 0.0 || !raw.is_finite() {
        return vec![];
    }
    let mag = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].iter().map(|k| k * mag).find(|s| *s >= raw).unwrap_or(10.0 * mag);
    let first = (lo / step).ceil();
    (0..).map(|i| (first + f64::from(i)) * step).take_while(|v| *v <= hi + 1e-9 * step).collect()
}

fn tick_text(v: f64, step: f64) -> String {
    let s = if step >= 1.0 {
        format!("{v:.0}")
    } else if step >= 0.1 {
        format!("{v:.1}")
    } else if step >= 0.01 {
        format!("{v:.2}")
    } else if step >= 0.001 {
        format!("{v:.3}")
    } else {
        format!("{v:.4}")
    };
    match s.strip_prefix('-') {
        Some(rest) if rest.chars().all(|c| c == '0' || c == '.') => rest.to_string(),
        _ => s,
    }
}

/// Tick marks and numbers on the left and bottom edge of a panel, in `unit` metres.
pub(crate) fn draw_ticks(cv: &mut Canvas, fr: &Frame, unit: f64) {
    draw_ticks_phys(cv, fr.x, fr.y, fr.w, fr.h, fr.win, unit);
}

/// Tick marks and numbers on `[x, y, w, h]` using explicit physical world bounds `[u0, u1, v0, v1]` in `unit` metres.
pub(crate) fn draw_ticks_phys(cv: &mut Canvas, x: f64, y: f64, w: f64, h: f64, phys_win: [f64; 4], unit: f64) {
    let (x0, x1, z0, z1) = (phys_win[0] / unit, phys_win[1] / unit, phys_win[2] / unit, phys_win[3] / unit);
    if !(x1 > x0 && z1 > z0) {
        return;
    }
    let tick = [71, 85, 105, 255];
    let xs = nice_ticks(x0, x1, 5);
    let step_x = if xs.len() > 1 { xs[1] - xs[0] } else { 1.0 };
    for v in xs {
        let px = x + (v - x0) / (x1 - x0) * w;
        cv.push(Item::Line { pts: vec![[px, y + h], [px, y + h + 3.5]], color: tick, width: 0.8 });
        cv.text(px, y + h + 15.0, &tick_text(v, step_x), 10.0, MUTED, Anchor::Middle);
    }
    let zs = nice_ticks(z0, z1, 4);
    let step_z = if zs.len() > 1 { zs[1] - zs[0] } else { 1.0 };
    for v in zs {
        let py = y + (z1 - v) / (z1 - z0) * h;
        cv.push(Item::Line { pts: vec![[x - 3.5, py], [x, py]], color: tick, width: 0.8 });
        cv.text(x - 6.0, py + 3.5, &tick_text(v, step_z), 10.0, MUTED, Anchor::End);
    }
}

fn dot(cv: &mut Canvas, x: f64, y: f64, r: f64, c: Rgba) {
    let n = 12;
    for i in 0..n {
        let (a, b) = (
            std::f64::consts::TAU * f64::from(i) / f64::from(n),
            std::f64::consts::TAU * f64::from(i + 1) / f64::from(n),
        );
        cv.push(Item::Tri {
            pts: [[x, y], [x + r * a.cos(), y + r * a.sin()], [x + r * b.cos(), y + r * b.sin()]],
            fill: c,
        });
    }
}

/// Frequency against the number of the mode, in the panel at (x, y).
fn draw_spectrum(cv: &mut Canvas, x: f64, y: f64, w: f64, h: f64, numbers: &[usize], f: &[f64]) {
    cv.push(Item::Rect { x, y, w, h, fill: Some([248, 250, 252, 255]), stroke: Some(([71, 85, 105, 255], 0.8)) });
    let (lo, hi) = f.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(*v), b.max(*v)));
    let (scale, name) = if hi >= 1e9 {
        (1e-9, "GHz")
    } else if hi >= 1e6 {
        (1e-6, "MHz")
    } else {
        (1.0, "Hz")
    };
    let pad = 0.12 * (hi - lo).max(hi * 1e-3);
    let (a, b) = ((lo - pad) * scale, (hi + pad) * scale);
    let ticks = nice_ticks(a, b, 4);
    let step = if ticks.len() > 1 { ticks[1] - ticks[0] } else { 1.0 };
    for t in ticks {
        let py = y + (b - t) / (b - a) * h;
        cv.push(Item::Line { pts: vec![[x, py], [x + w, py]], color: [226, 232, 240, 255], width: 0.7 });
        cv.text(x - 6.0, py + 3.5, &tick_text(t, step), 10.0, MUTED, Anchor::End);
    }
    cv.text(x + 6.0, y + 12.0, name, 10.5, MUTED, Anchor::Start);
    let n = numbers.len() as f64;
    for (i, (num, v)) in numbers.iter().zip(f).enumerate() {
        let px = x + (i as f64 + 0.5) / n * w;
        let py = y + (b - v * scale) / (b - a) * h;
        dot(cv, px, py, 4.2, [234, 88, 12, 255]);
        cv.text(px, y + h + 15.0, &num.to_string(), 10.0, MUTED, Anchor::Middle);
    }
}

/// `win` grown around its centre to the shape `aspect` (height over width) of a panel, so that the scale is the same in x and z.
pub(crate) fn fit_aspect(win: [f64; 4], aspect: f64) -> [f64; 4] {
    let (w, h) = (win[1] - win[0], win[3] - win[2]);
    let (cx, cz) = (0.5 * (win[0] + win[1]), 0.5 * (win[2] + win[3]));
    if h / w < aspect {
        let h2 = w * aspect;
        [win[0], win[1], cz - 0.5 * h2, cz + 0.5 * h2]
    } else {
        let w2 = h / aspect;
        [cx - 0.5 * w2, cx + 0.5 * w2, win[2], win[3]]
    }
}

/// The part of the segment `a b` inside `rect` (x0, y0, x1, y1), or `None` when it lies outside (Liang-Barsky).
pub(crate) fn clip(a: [f64; 2], b: [f64; 2], rect: [f64; 4]) -> Option<[[f64; 2]; 2]> {
    let (dx, dy) = (b[0] - a[0], b[1] - a[1]);
    let (mut t0, mut t1) = (0.0f64, 1.0f64);
    for (p, q) in [(-dx, a[0] - rect[0]), (dx, rect[2] - a[0]), (-dy, a[1] - rect[1]), (dy, rect[3] - a[1])] {
        if p == 0.0 {
            if q < 0.0 {
                return None;
            }
        } else {
            let r = q / p;
            if p < 0.0 {
                t0 = t0.max(r);
            } else {
                t1 = t1.min(r);
            }
            if t0 > t1 {
                return None;
            }
        }
    }
    Some([[a[0] + t0 * dx, a[1] + t0 * dy], [a[0] + t1 * dx, a[1] + t1 * dy]])
}

/// Arrows of the in-plane motion Re (ux, uz) on a regular grid of `spacing` (metres) over the section: the field is read where a grid point
/// lies inside a triangle (linear between the nodes of the drawn triangles), so the arrows are evenly spaced whatever the mesh is. They are
/// centred on the grid point moved by the deformation, as long as the motion is at least 12 % of the largest one of the panel.
fn draw_arrows(
    cv: &mut Canvas,
    fr: &Frame,
    section: &Section,
    lin: &[[u32; 3]],
    u: (&[f64], &[f64]),
    spacing: f64,
    warp_len: f64,
) {
    use std::collections::BTreeMap;
    let (ux, uz) = u;
    let xz = &section.xz;
    let (ox, oz) = (fr.win[0], fr.win[2]);
    let mut samples: BTreeMap<(i64, i64), [f64; 4]> = BTreeMap::new();
    for t in lin {
        let (n0, n1, n2) = (t[0] as usize, t[1] as usize, t[2] as usize);
        let (a, b, c) = (xz[n0], xz[n1], xz[n2]);
        let area = (b[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (b[1] - a[1]);
        if area.abs() < 1e-40 {
            continue;
        }
        let (x0, x1) = (a[0].min(b[0]).min(c[0]), a[0].max(b[0]).max(c[0]));
        let (z0, z1) = (a[1].min(b[1]).min(c[1]), a[1].max(b[1]).max(c[1]));
        let (i0, i1) = (((x0 - ox) / spacing - 0.5).ceil() as i64, ((x1 - ox) / spacing - 0.5).floor() as i64);
        let (j0, j1) = (((z0 - oz) / spacing - 0.5).ceil() as i64, ((z1 - oz) / spacing - 0.5).floor() as i64);
        for j in j0..=j1 {
            for i in i0..=i1 {
                let p = [ox + (i as f64 + 0.5) * spacing, oz + (j as f64 + 0.5) * spacing];
                let w1 = ((p[0] - a[0]) * (c[1] - a[1]) - (c[0] - a[0]) * (p[1] - a[1])) / area;
                let w2 = ((b[0] - a[0]) * (p[1] - a[1]) - (p[0] - a[0]) * (b[1] - a[1])) / area;
                let w0 = 1.0 - w1 - w2;
                if w0 < -1e-9 || w1 < -1e-9 || w2 < -1e-9 {
                    continue;
                }
                samples.entry((i, j)).or_insert([
                    p[0],
                    p[1],
                    w0 * ux[n0] + w1 * ux[n1] + w2 * ux[n2],
                    w0 * uz[n0] + w1 * uz[n1] + w2 * uz[n2],
                ]);
            }
        }
    }
    let biggest = samples.values().map(|s| s[2].hypot(s[3])).fold(0.0f64, f64::max);
    if biggest <= 0.0 {
        return;
    }
    let sp_px = spacing / (fr.win[1] - fr.win[0]) * fr.w;
    for s in samples.values() {
        let m = s[2].hypot(s[3]);
        if m < 0.12 * biggest {
            continue;
        }
        let c = fr.map([s[0] + warp_len * s[2], s[1] + warp_len * s[3]]);
        if c[0] < fr.x || c[0] > fr.x + fr.w || c[1] < fr.y || c[1] > fr.y + fr.h {
            continue;
        }
        // the arrow points where Re u points; the screen y runs down
        let len = 0.85 * sp_px * m / biggest;
        let (ex, ey) = (s[2] / m, -s[3] / m);
        let (a, b) = ([c[0] - 0.5 * len * ex, c[1] - 0.5 * len * ey], [c[0] + 0.5 * len * ex, c[1] + 0.5 * len * ey]);
        cv.push(Item::Line { pts: vec![a, b], color: ARROW, width: 1.3 });
        let hl = (0.35 * len).clamp(3.0, 6.0);
        cv.push(Item::Tri {
            pts: [
                [b[0] + ex * hl * 0.7, b[1] + ey * hl * 0.7],
                [b[0] - ey * hl * 0.45, b[1] + ex * hl * 0.45],
                [b[0] + ey * hl * 0.45, b[1] - ex * hl * 0.45],
            ],
            fill: ARROW,
        });
    }
}

// ------------------------------------------------------------------------------- pre-solve geometry & mesh figures

pub(crate) const REGION_PALETTE: [[f32; 3]; 8] = [
    [0.23, 0.51, 0.96],
    [0.08, 0.72, 0.65],
    [0.96, 0.62, 0.04],
    [0.94, 0.33, 0.31],
    [0.66, 0.33, 0.97],
    [0.13, 0.77, 0.37],
    [0.93, 0.28, 0.60],
    [0.39, 0.45, 0.55],
];

const PML_PALETTE: [[f32; 3]; 4] = [[0.95, 0.35, 0.30], [0.96, 0.58, 0.12], [0.91, 0.28, 0.58], [0.75, 0.36, 0.92]];

const ACCENT_PALETTE: [[f32; 3]; 8] = [
    [0.98, 0.75, 0.14],
    [0.13, 0.83, 0.93],
    [0.96, 0.36, 0.56],
    [0.52, 0.90, 0.25],
    [0.75, 0.52, 0.99],
    [0.99, 0.55, 0.20],
    [0.20, 0.88, 0.62],
    [0.96, 0.92, 0.45],
];

pub(crate) const MUTED_REGION_COLOR: [f32; 3] = [0.34, 0.39, 0.46];
pub(crate) const SHEET_COLOR: [f32; 3] = [0.96, 0.72, 0.12];
pub(crate) const IMPRINT_COLOR: [f32; 3] = [0.22, 0.74, 0.97];

pub(crate) fn validate_z_scale(z_scale: Option<f64>) -> Result<f64, Error> {
    match z_scale {
        None => Ok(1.0),
        Some(s) if s.is_finite() && s > 0.0 => Ok(s),
        Some(s) => Err(Error::invalid(format!("`z_scale` must be positive and finite, got {s}"))),
    }
}

pub(crate) fn format_z_scale_note(z_scale: f64) -> String {
    if (z_scale - 1.0).abs() <= 1e-6 {
        String::new()
    } else if (z_scale - z_scale.round()).abs() < 1e-6 {
        format!(", z \u{00d7}{z_scale:.0}")
    } else {
        format!(", z \u{00d7}{z_scale:.2}")
    }
}

#[derive(Clone, Debug)]
pub(crate) struct LegendSwatch {
    pub(crate) label: String,
    pub(crate) color: [f32; 3],
}

pub(crate) struct OverlayStyle {
    pub(crate) domain_names: BTreeMap<i32, String>,
    pub(crate) domain_colors: BTreeMap<i32, [f32; 3]>,
    pub(crate) domain_highlighted: BTreeSet<i32>,
    pub(crate) boundary_colors: BTreeMap<i32, [f32; 3]>,
    pub(crate) legend: Vec<LegendSwatch>,
    pub(crate) regions_shown: Vec<String>,
}

impl OverlayStyle {
    pub(crate) fn build(
        overlay: OverlayKind,
        domain_ids: &[i32],
        labels: Option<&LabelMap>,
        fallback_domains: &BTreeMap<i32, (String, bool)>,
        fallback_boundary_ids: &[i32],
        overlay_tags: &[OverlayTag],
    ) -> Self {
        let mut domain_names = BTreeMap::new();
        let mut domain_is_pml = BTreeSet::new();
        for (&id, (nm, is_pml)) in fallback_domains {
            domain_names.insert(id, nm.clone());
            if *is_pml {
                domain_is_pml.insert(id);
            }
        }
        if let Some(lm) = labels {
            for d in &lm.domains {
                domain_names.insert(d.id, d.name.clone());
                if d.kind == RegionKind::Pml {
                    domain_is_pml.insert(d.id);
                }
            }
        }
        for t in overlay_tags.iter().filter(|t| t.is_domain) {
            let is_pml = t.kind.to_ascii_lowercase().contains("pml");
            for &id in &t.labels {
                if !t.name.is_empty() {
                    domain_names.entry(id).or_insert_with(|| t.name.clone());
                }
                if is_pml {
                    domain_is_pml.insert(id);
                }
            }
        }
        for &id in domain_ids {
            domain_names.entry(id).or_insert_with(|| format!("domain {id}"));
        }

        let mut domain_colors = BTreeMap::new();
        let mut domain_highlighted = BTreeSet::new();
        let mut boundary_colors = BTreeMap::new();
        let mut legend = Vec::new();
        let mut regions_shown = Vec::new();
        let mut seen_shown = BTreeSet::new();
        let mut push_shown = |legend: &mut Vec<LegendSwatch>, s: String, col: [f32; 3], track: bool| {
            legend.push(LegendSwatch { label: s.clone(), color: col });
            if track && seen_shown.insert(s.clone()) {
                regions_shown.push(s);
            }
        };

        match overlay {
            OverlayKind::Regions => {
                for (idx, &did) in domain_ids.iter().enumerate() {
                    let col = REGION_PALETTE[idx % REGION_PALETTE.len()];
                    domain_colors.insert(did, col);
                    let nm = &domain_names[&did];
                    let disp = if domain_is_pml.contains(&did) { format!("{nm} [PML]") } else { nm.clone() };
                    push_shown(&mut legend, disp, col, true);
                }
            }
            OverlayKind::Pml => {
                let mut pml_idx = 0usize;
                for &did in domain_ids {
                    if domain_is_pml.contains(&did) {
                        let col = PML_PALETTE[pml_idx % PML_PALETTE.len()];
                        pml_idx += 1;
                        domain_colors.insert(did, col);
                        domain_highlighted.insert(did);
                        let disp = format!("{} (PML)", domain_names[&did]);
                        push_shown(&mut legend, disp, col, true);
                    } else {
                        domain_colors.insert(did, MUTED_REGION_COLOR);
                    }
                }
                if domain_ids.iter().any(|id| !domain_is_pml.contains(id)) {
                    push_shown(&mut legend, "physical regions".into(), MUTED_REGION_COLOR, false);
                }
            }
            OverlayKind::Bcs | OverlayKind::Ports => {
                for &did in domain_ids {
                    domain_colors.insert(did, MUTED_REGION_COLOR);
                }
                let matched: Vec<&OverlayTag> = match overlay {
                    OverlayKind::Ports => overlay_tags
                        .iter()
                        .filter(|t| {
                            t.kind.to_ascii_lowercase().contains("port") || t.name.to_ascii_lowercase().contains("port")
                        })
                        .collect(),
                    OverlayKind::Bcs => {
                        let non_port: Vec<&OverlayTag> = overlay_tags
                            .iter()
                            .filter(|t| !t.is_domain && !t.kind.to_ascii_lowercase().contains("port"))
                            .collect();
                        if non_port.is_empty() {
                            overlay_tags.iter().filter(|t| !t.is_domain).collect()
                        } else {
                            non_port
                        }
                    }
                    _ => Vec::new(),
                };
                if !matched.is_empty() {
                    for (idx, t) in matched.iter().enumerate() {
                        let col = ACCENT_PALETTE[idx % ACCENT_PALETTE.len()];
                        if t.is_domain {
                            for &id in &t.labels {
                                domain_colors.insert(id, col);
                                domain_highlighted.insert(id);
                            }
                        } else {
                            for &id in &t.labels {
                                boundary_colors.insert(id, col);
                            }
                        }
                        let disp = if t.kind.is_empty() {
                            t.name.clone()
                        } else if t.name.is_empty() {
                            t.kind.clone()
                        } else {
                            format!("{} ({})", t.name, t.kind)
                        };
                        push_shown(&mut legend, disp, col, true);
                    }
                } else if overlay == OverlayKind::Bcs {
                    let mut idx = 0usize;
                    for &bid in fallback_boundary_ids {
                        let bname = labels.and_then(|lm| lm.name_of_boundary(bid));
                        if bname.is_some_and(|nm| nm.contains('|')) {
                            continue;
                        }
                        let col = ACCENT_PALETTE[idx % ACCENT_PALETTE.len()];
                        idx += 1;
                        boundary_colors.insert(bid, col);
                        let disp = bname.map_or_else(|| format!("boundary {bid}"), str::to_string);
                        push_shown(&mut legend, disp, col, true);
                    }
                }
                if !domain_ids.is_empty() {
                    push_shown(&mut legend, "background domains".into(), MUTED_REGION_COLOR, false);
                }
            }
            OverlayKind::Quality | OverlayKind::LambdaPerH | OverlayKind::CurvedJacobian => {}
        }

        OverlayStyle { domain_names, domain_colors, domain_highlighted, boundary_colors, legend, regions_shown }
    }

    pub(crate) fn domain_color(&self, lab: i32) -> [f32; 3] {
        self.domain_colors
            .get(&lab)
            .copied()
            .unwrap_or_else(|| REGION_PALETTE[(lab.unsigned_abs() as usize) % REGION_PALETTE.len()])
    }
}

pub(crate) const NEUTRAL_CELL_COLOR: [f32; 3] = [0.39, 0.45, 0.54];

pub(crate) struct CellHeatmap {
    pub(crate) cell_values: Vec<Option<f64>>,
    pub(crate) vmin: f64,
    pub(crate) vmax: f64,
    pub(crate) cmap: Cmap,
    pub(crate) colorbar_label: String,
    pub(crate) warnings: Vec<String>,
    pub(crate) has_active_subset: bool,
}

impl CellHeatmap {
    pub(crate) fn color_for_cell(&self, c: usize) -> Option<[f32; 3]> {
        let v = self.cell_values.get(c).copied().flatten()?;
        let span = self.vmax - self.vmin;
        let t = if span.is_finite() && span > 0.0 { ((v - self.vmin) / span).clamp(0.0, 1.0) } else { 0.5 };
        Some(self.cmap.at(t))
    }

    pub(crate) fn extra_legend(&self) -> Vec<LegendSwatch> {
        if self.has_active_subset {
            vec![LegendSwatch { label: "straight / unweighted cells".into(), color: NEUTRAL_CELL_COLOR }]
        } else {
            Vec::new()
        }
    }
}

fn max_cell_edge_len(mesh: &MixedDiscretisation, c: usize) -> f64 {
    let dim = mesh.dim;
    let dist = |a: u32, b: u32| -> f64 {
        let pa = mesh.point(a as usize);
        let pb = mesh.point(b as usize);
        (0..dim).map(|k| (pb[k] - pa[k]).powi(2)).sum::<f64>().sqrt()
    };
    let eids = mesh.cell_edge_ids(c);
    if !eids.is_empty() {
        let mut h = 0.0_f64;
        for &eid in eids {
            if let Some(&(a, b)) = mesh.edges.get(eid as usize) {
                h = h.max(dist(a, b));
            }
        }
        return h;
    }
    let vs = mesh.cell(c);
    let mut h = 0.0_f64;
    for i in 0..vs.len() {
        for j in (i + 1)..vs.len() {
            h = h.max(dist(vs[i], vs[j]));
        }
    }
    h
}

fn single_simplex_cell_curved_jacobian(mesh: &MixedDiscretisation, c: usize) -> Option<f64> {
    let vs = mesh.cell(c);
    match (mesh.dim, mesh.cell_type(c)) {
        (2, CellType::Tri) if vs.len() >= 3 => {
            let mut one = CellMesh::<2>::new();
            one.points = vs[..3]
                .iter()
                .map(|&v| {
                    let p = mesh.point(v as usize);
                    [p[0], p[1]]
                })
                .collect();
            one.push_cell(CellType::Tri, &[0, 1, 2], mesh.cell_labels[c]);
            one.push_facet(&[0, 1], 1);
            let mut en = Vec::new();
            let mut qp = Vec::new();
            for &(i, j) in &[(0usize, 1usize), (1, 2), (2, 0)] {
                if let Some(eid) = mesh.edge_index(vs[i], vs[j]) {
                    if let Some(m) = mesh.edge_node(eid) {
                        en.push(([i as u32, j as u32], [m[0], m[1]]));
                    }
                    if mesh.edge_is_qp(eid) {
                        qp.push([i as u32, j as u32]);
                    }
                }
            }
            one.set_edge_nodes(en);
            one.qp_edges = qp;
            let sm = SimplexMesh::from_cells(&one).ok()?;
            Some(if sm.cell_is_qp(0) {
                curve2::scaled_jacobian_min_interior_2d(&sm, 0)
            } else {
                curve2::scaled_jacobian_min_2d(&sm, 0)
            })
        }
        (3, CellType::Tet) if vs.len() >= 4 => {
            let mut one = CellMesh::<3>::new();
            one.points = vs[..4].iter().map(|&v| mesh.point3(v as usize)).collect();
            one.push_cell(CellType::Tet, &[0, 1, 2, 3], mesh.cell_labels[c]);
            one.push_facet(&[0, 1, 2], 1);
            let mut en = Vec::new();
            let mut qp = Vec::new();
            for &(i, j) in &[(0usize, 1usize), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)] {
                if let Some(eid) = mesh.edge_index(vs[i], vs[j]) {
                    if let Some(m) = mesh.edge_node(eid) {
                        en.push(([i as u32, j as u32], m));
                    }
                    if mesh.edge_is_qp(eid) {
                        qp.push([i as u32, j as u32]);
                    }
                }
            }
            one.set_edge_nodes(en);
            one.qp_edges = qp;
            let sm = SimplexMesh::from_cells(&one).ok()?;
            Some(if sm.cell_is_qp(0) {
                curve3::scaled_jacobian_min_interior_q8(&sm, 0)
            } else {
                curve3::scaled_jacobian_min(&sm, 0)
            })
        }
        _ => None,
    }
}

pub(crate) fn compute_cell_heatmap(
    mesh: &MixedDiscretisation,
    o: &FigureOptions,
) -> Result<Option<CellHeatmap>, Error> {
    if !o.overlay.is_heatmap() {
        return Ok(None);
    }
    let nc = mesh.n_cells();
    match o.overlay {
        OverlayKind::Quality => {
            let mut vals = Vec::with_capacity(nc);
            let mut min_raw = f64::INFINITY;
            let mut non_pos = 0usize;
            if mesh.dim == 2 {
                let cm = mesh.to_cell_mesh::<2>().map_err(Error::invalid)?;
                for c in 0..nc {
                    let q = cell_scaled_jacobian_min(&cm, c);
                    min_raw = min_raw.min(q);
                    if !q.is_finite() || q <= 0.0 {
                        non_pos += 1;
                    }
                    vals.push(Some(if q.is_finite() { q.clamp(0.0, 1.0) } else { 0.0 }));
                }
            } else {
                let cm = mesh.to_cell_mesh::<3>().map_err(Error::invalid)?;
                for c in 0..nc {
                    let q = cell_scaled_jacobian_min(&cm, c);
                    min_raw = min_raw.min(q);
                    if !q.is_finite() || q <= 0.0 {
                        non_pos += 1;
                    }
                    vals.push(Some(if q.is_finite() { q.clamp(0.0, 1.0) } else { 0.0 }));
                }
            }
            let mut warnings = Vec::new();
            if non_pos > 0 {
                warnings.push(format!("{non_pos} cell(s) have non-positive scaled Jacobian (min {min_raw:.3e})"));
            }
            let min_disp = if min_raw.is_finite() { min_raw } else { 0.0 };
            Ok(Some(CellHeatmap {
                cell_values: vals,
                vmin: 0.0,
                vmax: 1.0,
                cmap: o.cmap,
                colorbar_label: format!("element quality (scaled Jacobian, min {min_disp:.2})"),
                warnings,
                has_active_subset: false,
            }))
        }
        OverlayKind::LambdaPerH => {
            if o.domain_wavelengths.is_empty() {
                return Err(Error::invalid(
                    "`lambda_per_h` overlay requires active wave-study domain wavelengths (none found on the project)",
                ));
            }
            let mut vals = Vec::with_capacity(nc);
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            for c in 0..nc {
                let lambda =
                    o.domain_wavelengths.get(&mesh.cell_labels[c]).copied().filter(|w| w.is_finite() && *w > 0.0);
                let h = max_cell_edge_len(mesh, c);
                let v = lambda.and_then(|l| (h > 0.0 && h.is_finite()).then_some(l / h));
                if let Some(val) = v {
                    lo = lo.min(val);
                    hi = hi.max(val);
                }
                vals.push(v);
            }
            if !lo.is_finite() || !hi.is_finite() {
                return Err(Error::invalid(
                    "`lambda_per_h` overlay matched zero mesh cells with a positive domain wavelength",
                ));
            }
            let (vmin, vmax) = if hi <= lo + 1e-12 * lo.abs().max(1.0) { (0.0, hi.max(1e-12)) } else { (lo, hi) };
            let has_active_subset = vals.iter().any(Option::is_none);
            Ok(Some(CellHeatmap {
                cell_values: vals,
                vmin,
                vmax,
                cmap: o.cmap,
                colorbar_label: format!("lambda / h (cells per wavelength, min {lo:.2})"),
                warnings: Vec::new(),
                has_active_subset,
            }))
        }
        OverlayKind::CurvedJacobian => {
            if !mesh.has_curved() {
                return Ok(Some(CellHeatmap {
                    cell_values: vec![None; nc],
                    vmin: 0.0,
                    vmax: 1.0,
                    cmap: o.cmap,
                    colorbar_label: "curved P2 scaled Jacobian (no curved edges)".to_string(),
                    warnings: vec![
                        "mesh has no curved edges; curved_jacobian shows straight-cell neutral styling".to_string()
                    ],
                    has_active_subset: true,
                }));
            }
            let mut vals = vec![None; nc];
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            let mut non_pos = 0usize;
            let mut record_curved = |slot: &mut Option<f64>, q: f64| {
                if !q.is_finite() || q <= 0.0 {
                    non_pos += 1;
                }
                if q.is_finite() {
                    lo = lo.min(q);
                    hi = hi.max(q);
                    *slot = Some(q);
                } else {
                    lo = lo.min(-1.0);
                    *slot = Some(-1.0);
                }
            };
            if mesh.dim == 2 {
                let cm = mesh.to_cell_mesh::<2>().map_err(Error::invalid)?;
                let sm = mesh.is_pure_simplex().then(|| SimplexMesh::from_cells(&cm).ok()).flatten();
                for (c, slot) in vals.iter_mut().enumerate() {
                    if !mesh.cell_is_curved(c) {
                        continue;
                    }
                    let q = match mesh.cell_type(c) {
                        CellType::Tri => {
                            if let Some(s) = sm.as_ref() {
                                if mesh.cell_is_qp(c) {
                                    curve2::scaled_jacobian_min_interior_2d(s, c)
                                } else {
                                    curve2::scaled_jacobian_min_2d(s, c)
                                }
                            } else {
                                single_simplex_cell_curved_jacobian(mesh, c).unwrap_or(0.0)
                            }
                        }
                        CellType::Quad => mixed_cell_scaled_jacobian_min(&cm, mesh, c),
                        _ => 0.0,
                    };
                    record_curved(slot, q);
                }
            } else {
                let cm = mesh.to_cell_mesh::<3>().map_err(Error::invalid)?;
                let sm = mesh.is_pure_simplex().then(|| SimplexMesh::from_cells(&cm).ok()).flatten();
                for (c, slot) in vals.iter_mut().enumerate() {
                    if !mesh.cell_is_curved(c) {
                        continue;
                    }
                    let q = match mesh.cell_type(c) {
                        CellType::Tet => {
                            if let Some(s) = sm.as_ref() {
                                if mesh.cell_is_qp(c) {
                                    curve3::scaled_jacobian_min_interior_q8(s, c)
                                } else {
                                    curve3::scaled_jacobian_min(s, c)
                                }
                            } else {
                                single_simplex_cell_curved_jacobian(mesh, c).unwrap_or(0.0)
                            }
                        }
                        CellType::Prism | CellType::Hex => mixed_cell_scaled_jacobian_min(&cm, mesh, c),
                        _ => 0.0,
                    };
                    record_curved(slot, q);
                }
            }
            let mut warnings = Vec::new();
            if !lo.is_finite() {
                warnings
                    .push("mesh has no curved cells; curved_jacobian shows straight-cell neutral styling".to_string());
                lo = 0.0;
                hi = 1.0;
            } else if non_pos > 0 {
                warnings.push(format!("{non_pos} curved cell(s) have non-positive scaled Jacobian (min {lo:.3e})"));
            }
            let vmin = if lo < 0.0 { lo } else { 0.0 };
            let vmax = hi.max(1.0);
            let has_active_subset = vals.iter().any(Option::is_none);
            Ok(Some(CellHeatmap {
                cell_values: vals,
                vmin,
                vmax,
                cmap: o.cmap,
                colorbar_label: format!("curved P2 scaled Jacobian (min {lo:.2})"),
                warnings,
                has_active_subset,
            }))
        }
        OverlayKind::Regions | OverlayKind::Bcs | OverlayKind::Ports | OverlayKind::Pml => Ok(None),
    }
}

pub(crate) fn format_scalar_tick(v: f64) -> String {
    if !v.is_finite() {
        return "NaN".into();
    }
    if v == 0.0 {
        return "0".into();
    }
    let a = v.abs();
    if !(1e-3..1e4).contains(&a) {
        format!("{v:.2e}")
    } else if a >= 100.0 {
        format!("{v:.1}")
    } else {
        format!("{v:.2}")
    }
}

pub(crate) fn draw_colorbar_range(cv: &mut Canvas, x0: f64, ky: f64, cmap: Cmap, vmin: f64, vmax: f64, label: &str) {
    let kw = 180.0;
    let steps = 40;
    for i in 0..steps {
        let t = i as f64 / (steps - 1) as f64;
        cv.push(Item::Rect {
            x: x0 + i as f64 * kw / steps as f64,
            y: ky,
            w: kw / steps as f64 + 0.6,
            h: 10.0,
            fill: Some(bytes(cmap.at(t))),
            stroke: None,
        });
    }
    cv.text(x0, ky + 24.0, &format_scalar_tick(vmin), 10.5, MUTED, Anchor::Start);
    cv.text(x0 + kw, ky + 24.0, &format_scalar_tick(vmax), 10.5, MUTED, Anchor::End);
    cv.text(x0 + kw + 12.0, ky + 9.0, label, 11.0, MUTED, Anchor::Start);
}

pub(crate) fn heatmap_footer_size(hm: &CellHeatmap, max_w: f64) -> (f64, f64) {
    let extra = hm.extra_legend();
    let (_, ex_h) = layout_legend(&extra, max_w);
    let mut req_w = 180.0 + 12.0 + text_width(&hm.colorbar_label, 11.0);
    for w in &hm.warnings {
        req_w = req_w.max(text_width(&format!("warning: {w}"), 10.5));
    }
    let warn_h = if hm.warnings.is_empty() { 0.0 } else { 6.0 + 15.0 * (hm.warnings.len() as f64) };
    let extra_h = if extra.is_empty() { 0.0 } else { 6.0 + ex_h };
    (req_w, 30.0 + extra_h + warn_h)
}

pub(crate) fn draw_heatmap_footer(cv: &mut Canvas, hm: &CellHeatmap, x0: f64, y0: f64, max_w: f64) {
    draw_colorbar_range(cv, x0, y0, hm.cmap, hm.vmin, hm.vmax, &hm.colorbar_label);
    let mut cy = y0 + 34.0;
    let extra = hm.extra_legend();
    if !extra.is_empty() {
        draw_wrapped_legend(cv, &extra, x0, cy, max_w);
        let (_, ex_h) = layout_legend(&extra, max_w);
        cy += ex_h + 4.0;
    }
    for w in &hm.warnings {
        cv.text(x0, cy + 10.0, &format!("warning: {w}"), 10.5, [248, 113, 113, 255], Anchor::Start);
        cy += 15.0;
    }
}

pub(crate) fn layout_legend(swatches: &[LegendSwatch], max_w: f64) -> (Vec<(f64, f64, usize)>, f64) {
    if swatches.is_empty() {
        return (Vec::new(), 0.0);
    }
    let limit = max_w.max(120.0);
    let row_h = 18.0;
    let mut cx = 0.0;
    let mut cy = 0.0;
    let mut items = Vec::with_capacity(swatches.len());
    for (i, sw) in swatches.iter().enumerate() {
        let w = 12.0 + 5.0 + text_width(&sw.label, 10.5);
        if cx > 0.0 && cx + w > limit {
            cx = 0.0;
            cy += row_h;
        }
        items.push((cx, cy, i));
        cx += w + 14.0;
    }
    (items, cy + row_h)
}

pub(crate) fn draw_wrapped_legend(cv: &mut Canvas, swatches: &[LegendSwatch], x0: f64, y0: f64, max_w: f64) {
    let (items, _) = layout_legend(swatches, max_w);
    for (dx, dy, i) in items {
        let sw = &swatches[i];
        let x = x0 + dx;
        let y = y0 + dy;
        cv.push(Item::Rect {
            x,
            y,
            w: 12.0,
            h: 12.0,
            fill: Some(bytes(sw.color)),
            stroke: Some(([71, 85, 105, 255], 0.6)),
        });
        cv.text(x + 16.0, y + 10.0, &sw.label, 10.5, MUTED, Anchor::Start);
    }
}

pub(crate) fn draw_marker_canvas(cv: &mut Canvas, px: f64, py: f64, label: &str) {
    let r = 4.8;
    let pts = [[px, py - r], [px + r, py], [px, py + r], [px - r, py], [px, py - r]];
    cv.push(Item::Tri { pts: [pts[0], pts[1], pts[2]], fill: [250, 204, 21, 245] });
    cv.push(Item::Tri { pts: [pts[0], pts[2], pts[3]], fill: [250, 204, 21, 245] });
    cv.push(Item::Line { pts: pts.to_vec(), color: [15, 23, 42, 245], width: 1.1 });
    if !label.is_empty() {
        let tw = text_width(label, 9.5);
        cv.push(Item::Rect {
            x: px + 6.0,
            y: py - 7.0,
            w: tw + 6.0,
            h: 13.0,
            fill: Some([15, 23, 42, 215]),
            stroke: Some(([250, 204, 21, 180], 0.6)),
        });
        cv.text(px + 9.0, py + 3.0, label, 9.5, [254, 240, 138, 255], Anchor::Start);
    }
}

fn focus_bounds_2d(b: [f64; 6]) -> Option<[f64; 4]> {
    let (x0, x1) = (b[0].min(b[1]), b[0].max(b[1]));
    let use_z = b[4] < b[5] && (b[2] >= b[3] || (b[2] == 0.0 && b[3] == 0.0));
    let (v0, v1) = if use_z { (b[4].min(b[5]), b[4].max(b[5])) } else { (b[2].min(b[3]), b[2].max(b[3])) };
    (x1 > x0 && v1 > v0).then_some([x0, x1, v0, v1])
}

fn pad_win_2d(bb: [f64; 4], frac: f64) -> [f64; 4] {
    let dx = (bb[1] - bb[0]).max(1e-12);
    let dz = (bb[3] - bb[2]).max(1e-12);
    let m = frac * dx.max(dz);
    [bb[0] - m, bb[1] + m, bb[2] - m, bb[3] + m]
}

fn marker_2d_coords(m: [f64; 3], prefer_z: bool) -> [f64; 2] {
    if prefer_z {
        if m[2] != 0.0 || m[1] == 0.0 {
            [m[0], m[2]]
        } else {
            [m[0], m[1]]
        }
    } else if m[1] != 0.0 || m[2] == 0.0 {
        [m[0], m[1]]
    } else {
        [m[0], m[2]]
    }
}

fn draw_2d_panel_common(
    cv: &mut Canvas,
    fr_disp: &Frame,
    img_tris: Vec<ColouredTri>,
    segs: &[([f64; 2], [f64; 2], Rgba, f64)],
    unit: f64,
    (z_mid, z_scale): (f64, f64),
    markers: &[([f64; 2], &str)],
) {
    let (x, y, pw, ph) = (fr_disp.x, fr_disp.y, fr_disp.w, fr_disp.h);
    cv.push(Item::Rect { x, y, w: pw, h: ph, fill: Some(PANEL_BG), stroke: None });
    let (iw, ih) = ((pw * 2.0).ceil() as u32, (ph * 2.0).ceil() as u32);
    cv.push(Item::Image { x, y, w: pw, h: ph, px: iw, py: ih, rgba: raster_field(iw, ih, &img_tris) });
    for &(a, b, col, width) in segs {
        if let Some(pts) = clip(fr_disp.map(a), fr_disp.map(b), [x, y, x + pw, y + ph]) {
            cv.push(Item::Line { pts: pts.to_vec(), color: col, width });
        }
    }
    cv.push(Item::Rect { x, y, w: pw, h: ph, fill: None, stroke: Some(([71, 85, 105, 255], 0.8)) });
    let phys_win = [
        fr_disp.win[0],
        fr_disp.win[1],
        z_mid + (fr_disp.win[2] - z_mid) / z_scale,
        z_mid + (fr_disp.win[3] - z_mid) / z_scale,
    ];
    draw_ticks_phys(cv, x, y, pw, ph, phys_win, unit);
    for &(mp, label) in markers {
        let p = fr_disp.map([mp[0], z_mid + (mp[1] - z_mid) * z_scale]);
        if p[0] >= x + 3.0 && p[0] <= x + pw - 3.0 && p[1] >= y + 3.0 && p[1] <= y + ph - 3.0 {
            draw_marker_canvas(cv, p[0], p[1], label);
        }
    }
}

fn render_mesh_2d(
    mesh: &MixedDiscretisation,
    labels: Option<&LabelMap>,
    o: &FigureOptions,
    title: Option<&str>,
    overlay_tags: &[OverlayTag],
) -> Result<Figure, Error> {
    let z_scale = validate_z_scale(o.z_scale)?;
    let heatmap = compute_cell_heatmap(mesh, o)?;
    let order = if mesh.has_curved() { 2 } else { 1 };
    let section = Section::new(mesh, order, None).map_err(Error::invalid)?;
    let tris = section.linear_tris();
    let tri_labels = section.linear_labels();
    let mut linear_cells = Vec::new();
    if heatmap.is_some() {
        linear_cells.reserve(tris.len());
        let kt = if section.nt == 6 { 4 } else { 1 };
        let kq = if section.nq == 8 { 6 } else { 2 };
        let mut quad_cells = Vec::new();
        for c in 0..mesh.n_cells() {
            match mesh.cell_type(c) {
                CellType::Tri => linear_cells.extend(std::iter::repeat_n(c, kt)),
                CellType::Quad => quad_cells.push(c),
                _ => {}
            }
        }
        for c in quad_cells {
            linear_cells.extend(std::iter::repeat_n(c, kq));
        }
    }
    let doms = mesh.domain_labels();
    let boundary_ids = mesh.boundary_labels();
    let style = OverlayStyle::build(o.overlay, &doms, labels, &BTreeMap::new(), &boundary_ids, overlay_tags);

    let mut phys_bb = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
    for &p in &section.xz {
        phys_bb[0] = phys_bb[0].min(p[0]);
        phys_bb[1] = phys_bb[1].max(p[0]);
        phys_bb[2] = phys_bb[2].min(p[1]);
        phys_bb[3] = phys_bb[3].max(p[1]);
    }
    if !(phys_bb[0] <= phys_bb[1] && phys_bb[2] <= phys_bb[3]) {
        return Err(Error::invalid("the 2D mesh has no valid coordinates"));
    }

    let target_bb = o.focus.as_ref().and_then(|f| f.target.as_deref()).and_then(|target| {
        let t_low = target.to_ascii_lowercase();
        let dom_matches: BTreeSet<i32> = style
            .domain_names
            .iter()
            .filter(|(_, nm)| nm.eq_ignore_ascii_case(target) || nm.to_ascii_lowercase().contains(&t_low))
            .map(|(&id, _)| id)
            .collect();
        let mut b = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        if !dom_matches.is_empty() {
            for c in 0..mesh.n_cells() {
                if dom_matches.contains(&mesh.cell_labels[c]) {
                    for &v in mesh.cell(c) {
                        let p = mesh.point(v as usize);
                        b[0] = b[0].min(p[0]);
                        b[1] = b[1].max(p[0]);
                        b[2] = b[2].min(p[1]);
                        b[3] = b[3].max(p[1]);
                    }
                }
            }
        }
        let mut bnd_matches = BTreeSet::new();
        for t in overlay_tags {
            if !t.is_domain && (t.name.eq_ignore_ascii_case(target) || t.name.to_ascii_lowercase().contains(&t_low)) {
                bnd_matches.extend(&t.labels);
            }
        }
        if let Some(lm) = labels {
            bnd_matches.extend(lm.boundary(target));
        }
        if !bnd_matches.is_empty() {
            for f in 0..mesh.n_facets() {
                if bnd_matches.contains(&mesh.facet_labels[f]) {
                    for &v in mesh.facet(f) {
                        let p = mesh.point(v as usize);
                        b[0] = b[0].min(p[0]);
                        b[1] = b[1].max(p[0]);
                        b[2] = b[2].min(p[1]);
                        b[3] = b[3].max(p[1]);
                    }
                }
            }
        }
        (b[0] <= b[1] && b[2] <= b[3]).then(|| pad_win_2d(b, 0.2))
    });

    let win_phys = o
        .window
        .or_else(|| o.focus.as_ref().and_then(|f| f.bounds.and_then(focus_bounds_2d)).map(|b| pad_win_2d(b, 0.05)))
        .or(target_bb)
        .unwrap_or_else(|| pad_win_2d(phys_bb, 0.06));
    if !(win_phys[1] > win_phys[0] && win_phys[3] > win_phys[2]) {
        return Err(Error::invalid("the 2D mesh window is empty"));
    }

    let z_mid = 0.5 * (win_phys[2] + win_phys[3]);
    let z_disp = |z: f64| z_mid + (z - z_mid) * z_scale;
    let win_z = [win_phys[0], win_phys[1], z_disp(win_phys[2]), z_disp(win_phys[3])];
    let aspect = ((win_z[3] - win_z[2]) / (win_z[1] - win_z[0])).clamp(0.25, 1.8);
    let pw = o.panel_width.max(120.0);
    let ph = pw * aspect;
    let win_disp = fit_aspect(win_z, aspect);
    let ret_win =
        [win_disp[0], win_disp[1], z_mid + (win_disp[2] - z_mid) / z_scale, z_mid + (win_disp[3] - z_mid) / z_scale];

    let (left, lab, right_pad, top_title, head_h, foot_pad) = (14.0, 44.0, 18.0, 42.0, 14.0, 26.0);
    let z_note = format_z_scale_note(z_scale);
    let head = format!("{} ({} cells, {} domains{z_note})", title.unwrap_or("2D mesh"), mesh.n_cells(), doms.len());
    let (hm_req_w, leg_h) = if let Some(hm) = heatmap.as_ref() {
        heatmap_footer_size(hm, (pw + lab).max(320.0))
    } else {
        let (_, lh) = layout_legend(&style.legend, pw + lab);
        (0.0, lh)
    };
    let width =
        (left + lab + pw + right_pad).max(left + text_width(&head, 16.0) + 18.0).max(left + lab + hm_req_w + right_pad);
    let height = top_title + head_h + ph + foot_pad + leg_h + 16.0;
    let mut cv = Canvas::new(width, height);
    cv.bold(left, 28.0, &head, 16.0, INK, Anchor::Start);

    let (px_x, px_y) = (left + lab, top_title + head_h);
    let fr_disp = Frame { x: px_x, y: px_y, w: pw, h: ph, win: win_disp };
    let to_img = |q: [f64; 2]| -> [f64; 2] {
        let f = fr_disp.map([q[0], z_disp(q[1])]);
        [(f[0] - px_x) * 2.0, (f[1] - px_y) * 2.0]
    };

    let img_tris: Vec<ColouredTri> = tris
        .iter()
        .enumerate()
        .map(|(ti, t)| {
            let c = if let Some(hm) = heatmap.as_ref() {
                linear_cells.get(ti).and_then(|&ci| hm.color_for_cell(ci)).unwrap_or(NEUTRAL_CELL_COLOR)
            } else {
                style.domain_color(tri_labels[ti])
            };
            (
                [
                    to_img(section.xz[t[0] as usize]),
                    to_img(section.xz[t[1] as usize]),
                    to_img(section.xz[t[2] as usize]),
                ],
                [c; 3],
            )
        })
        .collect();

    let mut segs: Vec<([f64; 2], [f64; 2], Rgba, f64)> = Vec::new();
    let map_pt = |p: [f64; 2]| [p[0], z_disp(p[1])];
    if o.show_edges == EdgeMode::Mesh {
        let mut seen_edges = BTreeSet::new();
        for c in 0..mesh.n_cells() {
            let vs = mesh.cell(c);
            let pairs: &[(usize, usize)] = match mesh.cell_type(c) {
                CellType::Tri => &[(0, 1), (1, 2), (2, 0)],
                CellType::Quad => &[(0, 1), (1, 2), (2, 3), (3, 0)],
                _ => &[],
            };
            for &(ia, ib) in pairs {
                let (va, vb) = (vs[ia], vs[ib]);
                let key = (va.min(vb), va.max(vb));
                if !seen_edges.insert(key) {
                    continue;
                }
                let pa = mesh.point(va as usize);
                let pb = mesh.point(vb as usize);
                let mid = mesh.edge_index(va, vb).and_then(|eid| mesh.edge_node(eid));
                if let Some(pm) = mid {
                    segs.push((map_pt([pa[0], pa[1]]), map_pt([pm[0], pm[1]]), [15, 23, 42, 130], 0.7));
                    segs.push((map_pt([pm[0], pm[1]]), map_pt([pb[0], pb[1]]), [15, 23, 42, 130], 0.7));
                } else {
                    segs.push((map_pt([pa[0], pa[1]]), map_pt([pb[0], pb[1]]), [15, 23, 42, 130], 0.7));
                }
            }
        }
    }
    if o.show_edges != EdgeMode::None {
        for seg in section.outline() {
            segs.push((
                map_pt(section.xz[seg[0] as usize]),
                map_pt(section.xz[seg[1] as usize]),
                [226, 232, 240, 220],
                1.3,
            ));
        }
    }
    for f in 0..mesh.n_facets() {
        let flab = mesh.facet_labels[f];
        if let Some(&col) = style.boundary_colors.get(&flab) {
            let fv = mesh.facet(f);
            if fv.len() >= 2 {
                let pa = mesh.point(fv[0] as usize);
                let pb = mesh.point(fv[1] as usize);
                let rgba = bytes(col);
                if let Some(pm) = mesh.edge_index(fv[0], fv[1]).and_then(|eid| mesh.edge_node(eid)) {
                    segs.push((map_pt([pa[0], pa[1]]), map_pt([pm[0], pm[1]]), rgba, 3.0));
                    segs.push((map_pt([pm[0], pm[1]]), map_pt([pb[0], pb[1]]), rgba, 3.0));
                } else {
                    segs.push((map_pt([pa[0], pa[1]]), map_pt([pb[0], pb[1]]), rgba, 3.0));
                }
            }
        }
    }

    let (unit, uname) = length_unit(ret_win[1] - ret_win[0]);
    let markers: Vec<([f64; 2], &str)> = o
        .focus
        .as_ref()
        .map(|f| f.markers.iter().map(|(p, lbl)| (marker_2d_coords(*p, false), lbl.as_str())).collect())
        .unwrap_or_default();
    draw_2d_panel_common(&mut cv, &fr_disp, img_tris, &segs, unit, (z_mid, z_scale), &markers);
    cv.text(px_x + pw, px_y + ph + 15.0, uname, 10.0, MUTED, Anchor::End);
    let warnings = if let Some(hm) = heatmap.as_ref() {
        draw_heatmap_footer(&mut cv, hm, left + lab, px_y + ph + foot_pad, width - left - lab - right_pad);
        hm.warnings.clone()
    } else {
        draw_wrapped_legend(&mut cv, &style.legend, left + lab, px_y + ph + foot_pad, width - left - lab - right_pad);
        Vec::new()
    };

    Ok(Figure {
        canvas: cv,
        modes: Vec::new(),
        window: ret_win,
        at: None,
        regions_shown: style.regions_shown,
        bbox: Some([[phys_bb[0], 0.0, phys_bb[2]], [phys_bb[1], 0.0, phys_bb[3]]]),
        discrete_palette: heatmap.is_none(),
        warnings,
    })
}

fn render_geometry_2d(
    ev: &Evaluated,
    labels: Option<&LabelMap>,
    o: &FigureOptions,
    title: Option<&str>,
    overlay_tags: &[OverlayTag],
) -> Result<Figure, Error> {
    let z_scale = validate_z_scale(o.z_scale)?;
    let cx = ev.complex();
    let diag = ev.bounds().diagonal().max(1e-12);
    let dm = ev.tessellate(5e-4 * diag);
    let pts2: Vec<[f64; 2]> = dm
        .points
        .iter()
        .map(|&p| {
            let q = cx.iv(p);
            [q[0], q[1]]
        })
        .collect();

    let mut region_dom = Vec::with_capacity(cx.regions.len());
    let mut fallback_domains = BTreeMap::new();
    for (ri, r) in cx.regions.iter().enumerate() {
        let did = labels.and_then(|lm| lm.domains.get(ri).map(|d| d.id)).or(r.pinned_id).unwrap_or(ri as i32 + 1);
        region_dom.push(did);
        fallback_domains.insert(did, (r.name.clone(), r.kind == RegionKind::Pml));
    }
    let mut doms: Vec<i32> = region_dom.clone();
    doms.sort_unstable();
    doms.dedup();

    let mut fallback_bnds: Vec<i32> = if let Some(lm) = labels {
        (0..cx.edges.len() as u32).filter_map(|e| lm.label_of_edge(e)).collect()
    } else {
        (1..=cx.edges.len() as i32).collect()
    };
    fallback_bnds.sort_unstable();
    fallback_bnds.dedup();

    let mut style = OverlayStyle::build(o.overlay, &doms, labels, &fallback_domains, &fallback_bnds, overlay_tags);
    let has_sheets = cx.has_sheets();
    if has_sheets && o.overlay == OverlayKind::Regions {
        for sname in cx.sheet_names() {
            let disp = format!("{sname} [sheet]");
            style.legend.push(LegendSwatch { label: disp.clone(), color: SHEET_COLOR });
            style.regions_shown.push(disp);
        }
    }

    let mut phys_bb = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
    for &p in &pts2 {
        phys_bb[0] = phys_bb[0].min(p[0]);
        phys_bb[1] = phys_bb[1].max(p[0]);
        phys_bb[2] = phys_bb[2].min(p[1]);
        phys_bb[3] = phys_bb[3].max(p[1]);
    }
    if !(phys_bb[0] <= phys_bb[1] && phys_bb[2] <= phys_bb[3]) {
        return Err(Error::invalid("the 2D geometry is empty"));
    }

    let target_bb = o.focus.as_ref().and_then(|f| f.target.as_deref()).and_then(|target| {
        let t_low = target.to_ascii_lowercase();
        let reg_matches: BTreeSet<u32> = cx
            .regions
            .iter()
            .enumerate()
            .filter(|(_, r)| r.name.eq_ignore_ascii_case(target) || r.name.to_ascii_lowercase().contains(&t_low))
            .map(|(i, _)| i as u32)
            .collect();
        let mut b = [f64::INFINITY, f64::NEG_INFINITY, f64::INFINITY, f64::NEG_INFINITY];
        if !reg_matches.is_empty() {
            for (ti, t) in dm.tris.iter().enumerate() {
                if reg_matches.contains(&dm.tri_face[ti]) {
                    for &v in t {
                        let p = pts2[v as usize];
                        b[0] = b[0].min(p[0]);
                        b[1] = b[1].max(p[0]);
                        b[2] = b[2].min(p[1]);
                        b[3] = b[3].max(p[1]);
                    }
                }
            }
        }
        let mut bnd_matches = BTreeSet::new();
        for t in overlay_tags {
            if !t.is_domain && (t.name.eq_ignore_ascii_case(target) || t.name.to_ascii_lowercase().contains(&t_low)) {
                bnd_matches.extend(&t.labels);
            }
        }
        if let Some(lm) = labels {
            bnd_matches.extend(lm.boundary(target));
        }
        for (si, s) in dm.segs.iter().enumerate() {
            let ei = dm.seg_edge[si];
            let ed = &cx.edges[ei as usize];
            let matches_name = ed.name.eq_ignore_ascii_case(target) || ed.name.to_ascii_lowercase().contains(&t_low);
            let matches_lbl = labels.and_then(|lm| lm.label_of_edge(ei)).is_some_and(|l| bnd_matches.contains(&l));
            if matches_name || matches_lbl {
                for &v in s {
                    let p = pts2[v as usize];
                    b[0] = b[0].min(p[0]);
                    b[1] = b[1].max(p[0]);
                    b[2] = b[2].min(p[1]);
                    b[3] = b[3].max(p[1]);
                }
            }
        }
        (b[0] <= b[1] && b[2] <= b[3]).then(|| pad_win_2d(b, 0.2))
    });

    let win_phys = o
        .window
        .or_else(|| o.focus.as_ref().and_then(|f| f.bounds.and_then(focus_bounds_2d)).map(|b| pad_win_2d(b, 0.05)))
        .or(target_bb)
        .unwrap_or_else(|| pad_win_2d(phys_bb, 0.06));
    if !(win_phys[1] > win_phys[0] && win_phys[3] > win_phys[2]) {
        return Err(Error::invalid("the 2D geometry window is empty"));
    }

    let z_mid = 0.5 * (win_phys[2] + win_phys[3]);
    let z_disp = |z: f64| z_mid + (z - z_mid) * z_scale;
    let win_z = [win_phys[0], win_phys[1], z_disp(win_phys[2]), z_disp(win_phys[3])];
    let aspect = ((win_z[3] - win_z[2]) / (win_z[1] - win_z[0])).clamp(0.25, 1.8);
    let pw = o.panel_width.max(120.0);
    let ph = pw * aspect;
    let win_disp = fit_aspect(win_z, aspect);
    let ret_win =
        [win_disp[0], win_disp[1], z_mid + (win_disp[2] - z_mid) / z_scale, z_mid + (win_disp[3] - z_mid) / z_scale];

    let (left, lab, right_pad, top_title, head_h, foot_pad) = (14.0, 44.0, 18.0, 42.0, 14.0, 26.0);
    let z_note = format_z_scale_note(z_scale);
    let head = format!("{} ({} regions{z_note})", title.unwrap_or("2D geometry"), cx.regions.len());
    let (_, leg_h) = layout_legend(&style.legend, pw + lab);
    let width = (left + lab + pw + right_pad).max(left + text_width(&head, 16.0) + 18.0);
    let height = top_title + head_h + ph + foot_pad + leg_h + 16.0;
    let mut cv = Canvas::new(width, height);
    cv.bold(left, 28.0, &head, 16.0, INK, Anchor::Start);

    let (px_x, px_y) = (left + lab, top_title + head_h);
    let fr_disp = Frame { x: px_x, y: px_y, w: pw, h: ph, win: win_disp };
    let to_img = |q: [f64; 2]| -> [f64; 2] {
        let f = fr_disp.map([q[0], z_disp(q[1])]);
        [(f[0] - px_x) * 2.0, (f[1] - px_y) * 2.0]
    };

    let img_tris: Vec<ColouredTri> = dm
        .tris
        .iter()
        .enumerate()
        .map(|(ti, t)| {
            let ri = dm.tri_face[ti] as usize;
            let did = region_dom.get(ri).copied().unwrap_or(ri as i32 + 1);
            let c = style.domain_color(did);
            ([to_img(pts2[t[0] as usize]), to_img(pts2[t[1] as usize]), to_img(pts2[t[2] as usize])], [c; 3])
        })
        .collect();

    let mut segs: Vec<([f64; 2], [f64; 2], Rgba, f64)> = Vec::new();
    let map_pt = |p: [f64; 2]| [p[0], z_disp(p[1])];
    if o.show_edges == EdgeMode::Mesh {
        let mut seen = BTreeSet::new();
        for t in &dm.tris {
            for (ia, ib) in [(0, 1), (1, 2), (2, 0)] {
                let (va, vb) = (t[ia], t[ib]);
                if seen.insert((va.min(vb), va.max(vb))) {
                    segs.push((map_pt(pts2[va as usize]), map_pt(pts2[vb as usize]), [15, 23, 42, 110], 0.6));
                }
            }
        }
    }
    for (si, s) in dm.segs.iter().enumerate() {
        let ei = dm.seg_edge[si];
        let ed = &cx.edges[ei as usize];
        let blab = labels.and_then(|lm| lm.label_of_edge(ei)).or_else(|| labels.is_none().then_some(ei as i32 + 1));
        let pa = map_pt(pts2[s[0] as usize]);
        let pb = map_pt(pts2[s[1] as usize]);
        if let Some(&col) = blab.and_then(|l| style.boundary_colors.get(&l)) {
            segs.push((pa, pb, bytes(col), 3.0));
        } else if ed.is_sheet() {
            segs.push((pa, pb, bytes(SHEET_COLOR), 2.6));
        } else if ed.is_imprint() && ed.left == ed.right {
            segs.push((pa, pb, bytes(IMPRINT_COLOR), 2.2));
        } else if o.show_edges != EdgeMode::None && (ed.left != ed.right || ed.left.is_none() || ed.right.is_none()) {
            segs.push((pa, pb, [226, 232, 240, 220], 1.2));
        }
    }

    let (unit, uname) = length_unit(ret_win[1] - ret_win[0]);
    let markers: Vec<([f64; 2], &str)> = o
        .focus
        .as_ref()
        .map(|f| f.markers.iter().map(|(p, lbl)| (marker_2d_coords(*p, true), lbl.as_str())).collect())
        .unwrap_or_default();
    draw_2d_panel_common(&mut cv, &fr_disp, img_tris, &segs, unit, (z_mid, z_scale), &markers);
    cv.text(px_x + pw, px_y + ph + 15.0, uname, 10.0, MUTED, Anchor::End);
    draw_wrapped_legend(&mut cv, &style.legend, left + lab, px_y + ph + foot_pad, width - left - lab - right_pad);

    let b = ev.bounds();
    Ok(Figure {
        canvas: cv,
        modes: Vec::new(),
        window: ret_win,
        at: None,
        regions_shown: style.regions_shown,
        bbox: Some([b.lo, b.hi]),
        discrete_palette: true,
        warnings: Vec::new(),
    })
}
