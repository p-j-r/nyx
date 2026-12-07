// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! The serialisable feature list (the single source of truth for code and GUI), its operations, validation, and the
//! `Model` builder that only pushes `Op`s and returns `FeatureId` handles. Nothing here evaluates geometry.

use crate::error::{GeomError, GeomResult};
use crate::expr::Expr;
use crate::select::Selector;
use serde::{Deserialize, Serialize};

pub type FeatureId = u32;

fn z_axis() -> Axis {
    Axis::Z
}

fn is_z_axis(a: &Axis) -> bool {
    *a == Axis::Z
}

/// The default sweep of an `Extrude` is y, the propagation direction of the wafer frame.
fn y_axis() -> Axis {
    Axis::Y
}

fn default_simplify_tol() -> Expr {
    Expr::Num(50e-9)
}

fn default_zero_expr() -> Expr {
    Expr::Num(0.0)
}

fn is_zero_expr(e: &Expr) -> bool {
    *e == Expr::Num(0.0)
}

fn default_360_expr() -> Expr {
    Expr::Num(360.0)
}

fn is_default_360_expr(e: &Expr) -> bool {
    *e == Expr::Num(360.0)
}

fn default_auto_expr() -> Expr {
    Expr::Text("auto".to_string())
}

fn default_pml_grading() -> Expr {
    Expr::Num(2.0)
}

fn default_one_expr() -> Expr {
    Expr::Num(1.0)
}

/// Whether an absorbing layer slices inward from an oversized CAD domain around a `window` (legacy mode)
/// or extrudes outward from the physical exterior boundary (primary zero-padding mode).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum PmlGrowMode {
    /// Legacy inward CAD-slicing mode around an interior `window` feature (default when omitted in saved JSON).
    #[default]
    #[serde(alias = "inward")]
    Inward,
    /// Outward boundary-extruded absorbing layer attached to the exterior physical boundary.
    #[serde(alias = "outward")]
    Outward,
}

impl PmlGrowMode {
    pub fn is_inward(&self) -> bool {
        matches!(self, PmlGrowMode::Inward)
    }
}

/// Coordinate system topology for an absorbing layer (`Op::Pml`).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum PmlCoordKind {
    /// Infer coordinate system automatically from the window / outer host primitive.
    #[default]
    #[serde(alias = "auto")]
    Auto,
    #[serde(alias = "cartesian")]
    Cartesian,
    #[serde(alias = "cylindrical")]
    Cylindrical,
    #[serde(alias = "spherical")]
    Spherical,
}

impl PmlCoordKind {
    pub fn is_auto(&self) -> bool {
        matches!(self, PmlCoordKind::Auto)
    }
}

/// Topological role of a single absorbing-layer sub-domain.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum PmlRole {
    #[default]
    Face,
    Edge,
    Corner,
    RadialShell,
    EndCap,
    CornerAnnulus,
    SphericalShell,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Axis {
    #[serde(alias = "x")]
    X,
    #[serde(alias = "y")]
    Y,
    #[serde(alias = "z")]
    Z,
}

impl Axis {
    pub fn index(self) -> usize {
        self as usize
    }
    pub fn name(self) -> &'static str {
        ["x", "y", "z"][self as usize]
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Origin {
    Gui,
    Code,
}

/// How boundary faces (a region against the void) are named. Interfaces between two regions are always `A|B`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum NameScheme {
    /// `<feature>.<role>`: after the shape that drew the face (`box.bottom`)
    #[default]
    Feature,
    /// `<region>.<role>`: after the material / region it bounds (`BOX.bottom`)
    Region,
    /// `<region>.<n>`: the region name and a running number in a deterministic order (`BOX.3`); needs no knowledge of roles
    Numbered,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum RegionKind {
    Material,
    /// removes its cells (the old "domain 0 or negative")
    Hole,
    /// a normal region that the physics layer treats as an absorbing layer
    Pml,
    /// the implicit outside, listed explicitly (behaves like a hole)
    Void,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Param {
    pub name: String,
    pub value: Expr,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RegionDef {
    pub name: String,
    pub input: FeatureId,
    pub kind: RegionKind,
    /// keep an integer domain label from a legacy project
    pub pinned_id: Option<i32>,
}

/// Pins the integer boundary label of everything a selector resolves to (all fragments share the int).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LabelPin {
    pub sel: Selector,
    pub id: i32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum Side {
    XMin,
    XMax,
    YMin,
    YMax,
    ZMin,
    ZMax,
}

impl Side {
    pub fn axis(self) -> usize {
        self as usize / 2
    }
    pub fn sign(self) -> i8 {
        if (self as usize).is_multiple_of(2) {
            -1
        } else {
            1
        }
    }
    pub fn name(self) -> &'static str {
        ["xmin", "xmax", "ymin", "ymax", "zmin", "zmax"][self as usize]
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum TStep {
    Translate([Expr; 3]),
    /// rotation by `deg` degrees about the axis through the point `about` (2D: axis Z)
    Rotate {
        axis: Axis,
        deg: Expr,
        about: [Expr; 3],
    },
    /// reflection across the plane `axis = at`
    Mirror {
        axis: Axis,
        at: Expr,
    },
    /// uniform scale about the point `about`
    Scale {
        factor: Expr,
        about: [Expr; 3],
    },
    /// anisotropic scale `[sx, sy, sz]` about the point `about` (restricted to affine-compatible primitives and aligned axes)
    ScaleAniso {
        factors: [Expr; 3],
        about: [Expr; 3],
    },
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum PatternKind {
    Linear {
        step: [Expr; 3],
    },
    /// `total_deg` split evenly over `n` instances (360 for a full ring)
    Polar {
        axis: Axis,
        center: [Expr; 3],
        total_deg: Expr,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub enum Keep {
    /// the side the normal points to
    Above,
    Below,
}

/// One segment of a 3D parametric sweep spine ([`Op::Sweep`]).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum SpineSeg {
    /// Straight segment from `p0` to `p1`.
    Line { p0: [Expr; 3], p1: [Expr; 3] },
    /// Circular arc centered at `center`, starting at `start`, sweeping `angle_deg` degrees about `axis`.
    Arc { center: [Expr; 3], start: [Expr; 3], axis: [Expr; 3], angle_deg: Expr },
    /// Quadratic Bézier segment with control points `(p0, p1, p2)`.
    QuadBezier { p0: [Expr; 3], p1: [Expr; 3], p2: [Expr; 3] },
    /// Cubic Bézier segment with control points `(p0, p1, p2, p3)`.
    CubicBezier { p0: [Expr; 3], p1: [Expr; 3], p2: [Expr; 3], p3: [Expr; 3] },
}

impl SpineSeg {
    pub fn line(
        p0: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> Self {
        Self::Line { p0: e3(p0), p1: e3(p1) }
    }

    pub fn arc(
        center: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        start: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        axis: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        angle_deg: impl Into<Expr>,
    ) -> Self {
        Self::Arc { center: e3(center), start: e3(start), axis: e3(axis), angle_deg: angle_deg.into() }
    }

    pub fn quad(
        p0: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        p2: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> Self {
        Self::QuadBezier { p0: e3(p0), p1: e3(p1), p2: e3(p2) }
    }

    pub fn cubic(
        p0: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        p2: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        p3: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> Self {
        Self::CubicBezier { p0: e3(p0), p1: e3(p1), p2: e3(p2), p3: e3(p3) }
    }
}

/// Axial interpolation law for [`Op::Loft`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum LoftInterp {
    Linear,
    #[default]
    CatmullRom,
    CubicSplineC2,
    SmoothStepC2,
}

/// One ordered 2D cross-section station for [`Op::Loft`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LoftSection {
    pub profile: FeatureId,
    pub origin: [Expr; 3],
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub normal: Option<[Expr; 3]>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub up: Option<[Expr; 3]>,
}

impl LoftSection {
    pub fn at(profile: FeatureId, origin: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>)) -> Self {
        Self { profile, origin: e3(origin), normal: None, up: None }
    }
}

/// One parametric 2D contour segment for [`Op::Contour`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum ContourSeg {
    Line {
        p0: [Expr; 2],
        p1: [Expr; 2],
        #[serde(default, skip_serializing_if = "Option::is_none")]
        role: Option<String>,
    },
    Arc {
        p0: [Expr; 2],
        p1: [Expr; 2],
        center: [Expr; 2],
        ccw: bool,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        role: Option<String>,
    },
    QuadBezier {
        p0: [Expr; 2],
        p1: [Expr; 2],
        p2: [Expr; 2],
        #[serde(default, skip_serializing_if = "Option::is_none")]
        role: Option<String>,
    },
    CubicBezier {
        p0: [Expr; 2],
        p1: [Expr; 2],
        p2: [Expr; 2],
        p3: [Expr; 2],
        #[serde(default, skip_serializing_if = "Option::is_none")]
        role: Option<String>,
    },
}

impl ContourSeg {
    pub fn line(p0: (impl Into<Expr>, impl Into<Expr>), p1: (impl Into<Expr>, impl Into<Expr>)) -> Self {
        Self::Line { p0: e2(p0), p1: e2(p1), role: None }
    }

    pub fn line_role(
        p0: (impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>),
        role: &str,
    ) -> Self {
        Self::Line { p0: e2(p0), p1: e2(p1), role: Some(role.to_string()) }
    }

    pub fn arc(
        p0: (impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>),
        center: (impl Into<Expr>, impl Into<Expr>),
        ccw: bool,
    ) -> Self {
        Self::Arc { p0: e2(p0), p1: e2(p1), center: e2(center), ccw, role: None }
    }

    pub fn arc_role(
        p0: (impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>),
        center: (impl Into<Expr>, impl Into<Expr>),
        ccw: bool,
        role: &str,
    ) -> Self {
        Self::Arc { p0: e2(p0), p1: e2(p1), center: e2(center), ccw, role: Some(role.to_string()) }
    }

    pub fn quad(
        p0: (impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>),
        p2: (impl Into<Expr>, impl Into<Expr>),
    ) -> Self {
        Self::QuadBezier { p0: e2(p0), p1: e2(p1), p2: e2(p2), role: None }
    }

    pub fn quad_role(
        p0: (impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>),
        p2: (impl Into<Expr>, impl Into<Expr>),
        role: &str,
    ) -> Self {
        Self::QuadBezier { p0: e2(p0), p1: e2(p1), p2: e2(p2), role: Some(role.to_string()) }
    }

    pub fn cubic(
        p0: (impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>),
        p2: (impl Into<Expr>, impl Into<Expr>),
        p3: (impl Into<Expr>, impl Into<Expr>),
    ) -> Self {
        Self::CubicBezier { p0: e2(p0), p1: e2(p1), p2: e2(p2), p3: e2(p3), role: None }
    }

    pub fn cubic_role(
        p0: (impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>),
        p2: (impl Into<Expr>, impl Into<Expr>),
        p3: (impl Into<Expr>, impl Into<Expr>),
        role: &str,
    ) -> Self {
        Self::CubicBezier { p0: e2(p0), p1: e2(p1), p2: e2(p2), p3: e2(p3), role: Some(role.to_string()) }
    }

    pub fn role(&self) -> Option<&str> {
        match self {
            Self::Line { role, .. }
            | Self::Arc { role, .. }
            | Self::QuadBezier { role, .. }
            | Self::CubicBezier { role, .. } => role.as_deref(),
        }
    }
}

/// Corner join style for [`Op::Offset2d`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum OffsetJoin {
    #[serde(alias = "miter")]
    Miter,
    #[default]
    #[serde(alias = "round")]
    Round,
    #[serde(alias = "bevel")]
    Bevel,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum Op {
    Rect {
        min: [Expr; 2],
        max: [Expr; 2],
    },
    Circle {
        center: [Expr; 2],
        r: Expr,
    },
    Ellipse {
        center: [Expr; 2],
        radii: [Expr; 2],
        angle_deg: Expr,
    },
    /// counter-clockwise or clockwise; `names` gives the roles of the edges `i -> i+1` (default `e0 e1 ...`)
    Polygon {
        pts: Vec<[Expr; 2]>,
        names: Vec<String>,
    },
    /// batch of outer polygon rings and optional hole rings, with closed-ring RDP simplification, minimum hole area filtering, and optional circular-arc fitting
    Polygons {
        polygons: Vec<Vec<[Expr; 2]>>,
        #[serde(default)]
        holes: Vec<Vec<[Expr; 2]>>,
        #[serde(default = "default_simplify_tol")]
        simplify_tol: Expr,
        #[serde(default = "default_zero_expr")]
        min_hole_area: Expr,
        #[serde(default = "default_zero_expr")]
        arc_tol: Expr,
    },
    RoundedRect {
        min: [Expr; 2],
        max: [Expr; 2],
        r: Expr,
    },
    /// Closed parametric 2D contour with `Line`, circular `Arc`, `QuadBezier`, and `CubicBezier` segments.
    Contour {
        segs: Vec<ContourSeg>,
    },
    /// Inserts circular tangent arc blends of `radius` at all (`corners` empty) or selected 0-based corners of a 2D closed profile.
    Fillet2d {
        target: FeatureId,
        radius: Expr,
        #[serde(default)]
        corners: Vec<usize>,
    },
    /// Inserts linear bevels of `dist` at all (`corners` empty) or selected 0-based corners of a 2D closed profile.
    Chamfer2d {
        target: FeatureId,
        dist: Expr,
        #[serde(default)]
        corners: Vec<usize>,
    },
    /// Exact 2D offset of a closed 2D profile by signed `delta` (`> 0` outward, `< 0` inward) with `join` and self-intersection trimming.
    Offset2d {
        target: FeatureId,
        delta: Expr,
        #[serde(default)]
        join: OffsetJoin,
    },
    /// 3D: axis-aligned box (roles `xmin xmax ymin ymax zmin zmax`)
    Box {
        min: [Expr; 3],
        max: [Expr; 3],
    },
    /// 3D: cylinder from `base` along +axis (this build: axis z only); roles `side bottom top`
    Cylinder {
        base: [Expr; 3],
        #[serde(default = "z_axis")]
        axis: Axis,
        r: Expr,
        h: Expr,
    },
    /// 3D: sphere (one face `surface`; must not touch any other face)
    Sphere {
        center: [Expr; 3],
        r: Expr,
    },
    /// 3D: cone frustum along the sweep axis from `base`, radius `r0` at the bottom and `r1` at the top (either may be 0); faces `side`,
    /// `bottom`, `top`, circle edges where they meet. Must lie clear of every other face
    Cone {
        base: [Expr; 3],
        #[serde(default = "z_axis")]
        axis: Axis,
        r0: Expr,
        r1: Expr,
        h: Expr,
    },
    /// 3D: a turn (full or partial `0 < |angle_deg| <= 360`, starting at `start_deg`) of a 2D profile about the sweep axis through `center`.
    /// The profile's `(x, y)` are the radius (must be >= 0) and the height along the axis. Supports curved and straight profiles.
    Revolve {
        profile: FeatureId,
        #[serde(default = "z_axis")]
        axis: Axis,
        center: [Expr; 3],
        #[serde(default = "default_360_expr", skip_serializing_if = "is_default_360_expr")]
        angle_deg: Expr,
        #[serde(default = "default_zero_expr", skip_serializing_if = "is_zero_expr")]
        start_deg: Expr,
    },
    /// 3D: torus with axis (default z; one face `surface`; must not touch any other face). A z axis is not written, so lists saved
    /// before the axis existed round-trip key for key.
    Torus {
        center: [Expr; 3],
        #[serde(default = "z_axis", skip_serializing_if = "is_z_axis")]
        axis: Axis,
        major: Expr,
        minor: Expr,
    },
    /// 3D: a 2D profile feature swept along `axis` (default y, the propagation direction) from `from` to `to`; roles
    /// `side:<profile role>` and the caps `ymin`, `ymax` (`bottom`, `top` for a sweep along z). The profile's two coordinates are
    /// the other axes: `(x, z)` for a sweep along y, `(x, y)` for z and `(y, z)` for x.
    Extrude {
        profile: FeatureId,
        #[serde(default = "y_axis")]
        axis: Axis,
        #[serde(alias = "z0")]
        from: Expr,
        #[serde(alias = "z1")]
        to: Expr,
        /// wall angle from the sweep direction in degrees (positive narrows towards `to`); makes the solid polyhedral
        #[serde(default)]
        taper_deg: Option<Expr>,
    },
    /// 3D: sweeps a 2D `profile` along a parametric 3D `spine` using rotation-minimizing Bishop frames.
    Sweep {
        profile: FeatureId,
        spine: Vec<SpineSeg>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        up: Option<[Expr; 3]>,
        #[serde(default)]
        closed: bool,
    },
    /// 3D: smooth C1/C2 skinned surface lofting ordered 2D cross-section `sections`.
    Loft {
        sections: Vec<LoftSection>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        axis: Option<Axis>,
        #[serde(default)]
        interp: LoftInterp,
    },
    /// 3D: a 2D profile or boolean feature embedded as a conductive sheet at plane `z` (default 0.0),
    /// with optional finite metal `thickness` (`[z, z + thickness]`) and substrate `etch_depth` trench (`[z - etch_depth, z]`)
    Sheet {
        input: FeatureId,
        #[serde(default = "default_zero_expr")]
        z: Expr,
        #[serde(default = "default_zero_expr")]
        thickness: Expr,
        #[serde(default = "default_zero_expr")]
        etch_depth: Expr,
    },
    Transform {
        input: FeatureId,
        steps: Vec<TStep>,
    },
    Pattern {
        input: FeatureId,
        kind: PatternKind,
        n: Expr,
    },
    Union {
        ids: Vec<FeatureId>,
    },
    Difference {
        a: FeatureId,
        b: Vec<FeatureId>,
    },
    Intersect {
        ids: Vec<FeatureId>,
    },
    /// Non-destructive imprint of `tool` curves (2D) or faces/sheet/profile (3D) onto `target` preserving volume/area.
    Imprint {
        target: FeatureId,
        tool: FeatureId,
    },
    /// Non-destructive conformal partition of `target` along `tool`, keeping all resulting pieces separated by shared conformal interfaces.
    Split {
        target: FeatureId,
        tool: FeatureId,
    },
    /// Symmetric equal-distance planar bevel chamfer along selected planar creases of a 3D solid.
    Chamfer3d {
        target: FeatureId,
        edges: Selector,
        dist: Expr,
    },
    /// Scoped constant-radius rolling-ball fillet along selected creases of a 3D solid (`Cylinder3`, `Torus3`, `Sphere3`).
    Fillet3d {
        target: FeatureId,
        edges: Selector,
        radius: Expr,
    },
    /// Hollows a convex/analytic 3D solid inward to wall thickness `thickness`, optionally opening selected planar faces.
    Shell {
        target: FeatureId,
        thickness: Expr,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        open_faces: Option<Selector>,
    },
    /// Watertight imported 3D surface mesh resolved by content-addressed `asset_hash` in `plc_assets`.
    ImportPlc {
        asset_hash: String,
        name_prefix: String,
        #[serde(default = "default_one_expr")]
        unit_scale: Expr,
    },
    /// the root: region order is painter priority, later wins
    Overlay {
        regions: Vec<RegionDef>,
        pins: Vec<LabelPin>,
        #[serde(default)]
        naming: NameScheme,
    },
    /// absorbing layers of `thickness` around the window `window` (or outward from the physical envelope when `mode == Outward`
    /// and `window` is `None`) on `sides` (empty: all); splits or extrudes every matching region (`regions` empty: all) into
    /// the physical part and one `<region>.pml_<piece>` piece per active side / shell combination
    Pml {
        #[serde(default, skip_serializing_if = "Option::is_none")]
        window: Option<FeatureId>,
        #[serde(default)]
        sides: Vec<Side>,
        #[serde(default = "default_auto_expr")]
        thickness: Expr,
        #[serde(default = "default_auto_expr")]
        layers: Expr,
        #[serde(default = "default_pml_grading")]
        grading: Expr,
        #[serde(default)]
        regions: Vec<String>,
        #[serde(default, skip_serializing_if = "PmlGrowMode::is_inward")]
        mode: PmlGrowMode,
        #[serde(default, skip_serializing_if = "PmlCoordKind::is_auto")]
        coord: PmlCoordKind,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        center: Option<[Expr; 3]>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        axis: Option<Axis>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        layer_grading: Option<Expr>,
    },
    /// keeps one side of the plane `normal . p = offset`; the cut face is named `<feature>.cut` and tagged `symmetry`
    Cut {
        normal: [Expr; 3],
        offset: Expr,
        keep: Keep,
    },
    Periodic {
        sel_a: Selector,
        sel_b: Selector,
        translation: [Expr; 3],
    },
    Size {
        sel: Selector,
        h: Option<Expr>,
        max_deviation: Option<Expr>,
        min_layers: Option<Expr>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        boundary_layers: Option<Expr>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        first_layer: Option<Expr>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        growth_ratio: Option<Expr>,
    },
    Tag {
        sel: Selector,
        name: String,
    },
}

impl Op {
    pub fn kind(&self) -> &'static str {
        match self {
            Op::Rect { .. } => "Rect",
            Op::Circle { .. } => "Circle",
            Op::Ellipse { .. } => "Ellipse",
            Op::Polygon { .. } => "Polygon",
            Op::Polygons { .. } => "Polygons",
            Op::RoundedRect { .. } => "RoundedRect",
            Op::Contour { .. } => "Contour",
            Op::Fillet2d { .. } => "Fillet2d",
            Op::Chamfer2d { .. } => "Chamfer2d",
            Op::Offset2d { .. } => "Offset2d",
            Op::Box { .. } => "Box",
            Op::Sphere { .. } => "Sphere",
            Op::Cone { .. } => "Cone",
            Op::Revolve { .. } => "Revolve",
            Op::Torus { .. } => "Torus",
            Op::Cylinder { .. } => "Cylinder",
            Op::Extrude { .. } => "Extrude",
            Op::Sweep { .. } => "Sweep",
            Op::Loft { .. } => "Loft",
            Op::Sheet { .. } => "Sheet",
            Op::Transform { .. } => "Transform",
            Op::Pattern { .. } => "Pattern",
            Op::Union { .. } => "Union",
            Op::Difference { .. } => "Difference",
            Op::Intersect { .. } => "Intersect",
            Op::Imprint { .. } => "Imprint",
            Op::Split { .. } => "Split",
            Op::Chamfer3d { .. } => "Chamfer3d",
            Op::Fillet3d { .. } => "Fillet3d",
            Op::Shell { .. } => "Shell",
            Op::ImportPlc { .. } => "ImportPlc",
            Op::Overlay { .. } => "Overlay",
            Op::Pml { .. } => "Pml",
            Op::Cut { .. } => "Cut",
            Op::Periodic { .. } => "Periodic",
            Op::Size { .. } => "Size",
            Op::Tag { .. } => "Tag",
        }
    }

    /// Every number-or-expression field of the operation, in a fixed order.
    pub fn exprs(&self) -> Vec<&Expr> {
        match self {
            Op::Rect { min, max } => min.iter().chain(max).collect(),
            Op::RoundedRect { min, max, r } => min.iter().chain(max).chain([r]).collect(),
            Op::Contour { segs } => {
                let mut v = Vec::new();
                for seg in segs {
                    match seg {
                        ContourSeg::Line { p0, p1, .. } => {
                            v.extend(p0.iter());
                            v.extend(p1.iter());
                        }
                        ContourSeg::Arc { p0, p1, center, .. } => {
                            v.extend(p0.iter());
                            v.extend(p1.iter());
                            v.extend(center.iter());
                        }
                        ContourSeg::QuadBezier { p0, p1, p2, .. } => {
                            v.extend(p0.iter());
                            v.extend(p1.iter());
                            v.extend(p2.iter());
                        }
                        ContourSeg::CubicBezier { p0, p1, p2, p3, .. } => {
                            v.extend(p0.iter());
                            v.extend(p1.iter());
                            v.extend(p2.iter());
                            v.extend(p3.iter());
                        }
                    }
                }
                v
            }
            Op::Fillet2d { radius, .. } => vec![radius],
            Op::Chamfer2d { dist, .. } => vec![dist],
            Op::Offset2d { delta, .. } => vec![delta],
            Op::Circle { center, r } => center.iter().chain([r]).collect(),
            Op::Box { min, max } => min.iter().chain(max).collect(),
            Op::Sphere { center, r } => center.iter().chain([r]).collect(),
            Op::Cone { base, r0, r1, h, .. } => base.iter().chain([r0, r1, h]).collect(),
            Op::Revolve { center, angle_deg, start_deg, .. } => center.iter().chain([angle_deg, start_deg]).collect(),
            Op::Torus { center, major, minor, .. } => center.iter().chain([major, minor]).collect(),
            Op::Cylinder { base, r, h, .. } => base.iter().chain([r, h]).collect(),
            Op::Extrude { from: z0, to: z1, taper_deg, .. } => {
                [Some(z0), Some(z1), taper_deg.as_ref()].into_iter().flatten().collect()
            }
            Op::Sweep { spine, up, .. } => {
                let mut v = Vec::new();
                for seg in spine {
                    match seg {
                        SpineSeg::Line { p0, p1 } => {
                            v.extend(p0.iter());
                            v.extend(p1.iter());
                        }
                        SpineSeg::Arc { center, start, axis, angle_deg } => {
                            v.extend(center.iter());
                            v.extend(start.iter());
                            v.extend(axis.iter());
                            v.push(angle_deg);
                        }
                        SpineSeg::QuadBezier { p0, p1, p2 } => {
                            v.extend(p0.iter());
                            v.extend(p1.iter());
                            v.extend(p2.iter());
                        }
                        SpineSeg::CubicBezier { p0, p1, p2, p3 } => {
                            v.extend(p0.iter());
                            v.extend(p1.iter());
                            v.extend(p2.iter());
                            v.extend(p3.iter());
                        }
                    }
                }
                if let Some(u) = up {
                    v.extend(u.iter());
                }
                v
            }
            Op::Loft { sections, .. } => {
                let mut v = Vec::new();
                for s in sections {
                    v.extend(s.origin.iter());
                    if let Some(n) = &s.normal {
                        v.extend(n.iter());
                    }
                    if let Some(u) = &s.up {
                        v.extend(u.iter());
                    }
                }
                v
            }
            Op::Ellipse { center, radii, angle_deg } => center.iter().chain(radii).chain([angle_deg]).collect(),
            Op::Polygon { pts, .. } => pts.iter().flatten().collect(),
            Op::Polygons { polygons, holes, simplify_tol, min_hole_area, arc_tol } => polygons
                .iter()
                .flatten()
                .chain(holes.iter().flatten())
                .flatten()
                .chain([simplify_tol, min_hole_area, arc_tol])
                .collect(),
            Op::Sheet { z, thickness, etch_depth, .. } => vec![z, thickness, etch_depth],
            Op::Transform { steps, .. } => steps
                .iter()
                .flat_map(|s| match s {
                    TStep::Translate(v) => v.iter().collect::<Vec<_>>(),
                    TStep::Rotate { deg, about, .. } => about.iter().chain([deg]).collect(),
                    TStep::Mirror { at, .. } => vec![at],
                    TStep::Scale { factor, about } => about.iter().chain([factor]).collect(),
                    TStep::ScaleAniso { factors, about } => about.iter().chain(factors.iter()).collect(),
                })
                .collect(),
            Op::Pattern { kind, n, .. } => match kind {
                PatternKind::Linear { step } => step.iter().chain([n]).collect(),
                PatternKind::Polar { center, total_deg, .. } => center.iter().chain([total_deg, n]).collect(),
            },
            Op::Pml { thickness, layers, grading, center, layer_grading, .. } => {
                let mut v = vec![thickness, layers, grading];
                if let Some(c) = center {
                    v.extend(c.iter());
                }
                if let Some(lg) = layer_grading {
                    v.push(lg);
                }
                v
            }
            Op::Cut { normal, offset, .. } => normal.iter().chain([offset]).collect(),
            Op::Chamfer3d { dist, .. } => vec![dist],
            Op::Fillet3d { radius, .. } => vec![radius],
            Op::Shell { thickness, .. } => vec![thickness],
            Op::ImportPlc { unit_scale, .. } => vec![unit_scale],
            Op::Periodic { translation, .. } => translation.iter().collect(),
            Op::Size { h, max_deviation, min_layers, boundary_layers, first_layer, growth_ratio, .. } => {
                [h, max_deviation, min_layers, boundary_layers, first_layer, growth_ratio]
                    .into_iter()
                    .flatten()
                    .collect()
            }
            Op::Union { .. }
            | Op::Difference { .. }
            | Op::Intersect { .. }
            | Op::Imprint { .. }
            | Op::Split { .. }
            | Op::Overlay { .. }
            | Op::Tag { .. } => {
                vec![]
            }
        }
    }

    /// Features this operation refers to (all must come earlier in the list).
    pub fn inputs(&self) -> Vec<FeatureId> {
        match self {
            Op::Transform { input, .. }
            | Op::Pattern { input, .. }
            | Op::Sheet { input, .. }
            | Op::Fillet2d { target: input, .. }
            | Op::Chamfer2d { target: input, .. }
            | Op::Offset2d { target: input, .. }
            | Op::Chamfer3d { target: input, .. }
            | Op::Fillet3d { target: input, .. }
            | Op::Shell { target: input, .. } => vec![*input],
            Op::Extrude { profile, .. } | Op::Revolve { profile, .. } | Op::Sweep { profile, .. } => vec![*profile],
            Op::Loft { sections, .. } => sections.iter().map(|s| s.profile).collect(),
            Op::Union { ids } | Op::Intersect { ids } => ids.clone(),
            Op::Difference { a, b } => std::iter::once(*a).chain(b.iter().copied()).collect(),
            Op::Imprint { target, tool } | Op::Split { target, tool } => vec![*target, *tool],
            Op::Overlay { regions, .. } => regions.iter().map(|r| r.input).collect(),
            Op::Pml { window, .. } => window.iter().copied().filter(|&w| w != 0).collect(),
            _ => vec![],
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Feature {
    pub id: FeatureId,
    pub name: String,
    pub op: Op,
    #[serde(default)]
    pub suppressed: bool,
    pub origin: Origin,
    #[serde(default)]
    pub tags: Vec<String>,
}

/// The file format of a feature list (ADR 63). Written in every list; a list of another format is refused, there is no migration.
pub const FORMAT: u32 = 1;

fn current_format() -> u32 {
    FORMAT
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FeatureList {
    /// the file format, `1` (ADR 63)
    #[serde(default = "current_format")]
    pub format: u32,
    /// 2 or 3
    pub dim: u8,
    pub params: Vec<Param>,
    pub features: Vec<Feature>,
}

/// Characters that would be ambiguous in auto-names (`feature.role`, `A|B`, `a/b`) or in the selector text form.
const FORBIDDEN: &str = ".|/,()[]&!:=\"'<>*";

pub fn check_name(kind: &str, name: &str) -> GeomResult<()> {
    if name.trim().is_empty() {
        return Err(GeomError(format!("a {kind} has an empty name")));
    }
    if name != name.trim() || name.chars().any(|c| c.is_control() || FORBIDDEN.contains(c)) {
        return Err(GeomError(format!(
            "{kind} name '{name}' contains a character from {FORBIDDEN:?}, a control character or edge spaces; those are reserved for auto-names and selectors"
        )));
    }
    Ok(())
}

impl FeatureList {
    pub fn new(dim: u8) -> FeatureList {
        FeatureList { format: FORMAT, dim, params: vec![], features: vec![] }
    }

    pub fn feature(&self, id: FeatureId) -> Option<&Feature> {
        self.features.iter().find(|f| f.id == id)
    }

    pub fn feature_by_name(&self, name: &str) -> Option<&Feature> {
        self.features.iter().find(|f| f.name == name)
    }

    /// Parameter override without mutation: a copy with the listed parameters set to the given values.
    pub fn with(&self, set: &[(&str, f64)]) -> FeatureList {
        let mut l = self.clone();
        for (n, v) in set {
            match l.params.iter_mut().find(|p| p.name == *n) {
                Some(p) => p.value = Expr::Num(*v),
                None => l.params.push(Param { name: n.to_string(), value: Expr::Num(*v) }),
            }
        }
        l
    }

    /// Structural checks: unique ids and names, references to earlier features only, one overlay, valid names.
    pub fn validate(&self) -> GeomResult<()> {
        if self.format != FORMAT {
            return Err(GeomError(format!(
                "feature list format {} is not supported (this program reads format {FORMAT})",
                self.format
            )));
        }
        if self.dim != 2 && self.dim != 3 {
            return Err(GeomError(format!("dimension must be 2 or 3, not {}", self.dim)));
        }
        let mut seen: Vec<(FeatureId, &str)> = vec![];
        for p in &self.params {
            check_name("parameter", &p.name)?;
        }
        let mut overlays = 0;
        for f in &self.features {
            check_name("feature", &f.name)?;
            if seen.iter().any(|(i, _)| *i == f.id) {
                return Err(GeomError(format!("feature id {} is used twice", f.id)));
            }
            if let Some((_, n)) = seen.iter().find(|(_, n)| *n == f.name) {
                return Err(GeomError(format!("two features are named '{n}'; names must be unique")));
            }
            for i in f.op.inputs() {
                if !seen.iter().any(|(s, _)| *s == i) {
                    return Err(GeomError(format!(
                        "feature '{}' refers to feature id {i}, which does not come before it in the list",
                        f.name
                    )));
                }
            }
            for t in &f.tags {
                check_name("tag", t)?;
            }
            match &f.op {
                Op::Overlay { regions, .. } => {
                    overlays += 1;
                    for (k, r) in regions.iter().enumerate() {
                        check_name("region", &r.name)?;
                        if regions[..k].iter().any(|o| o.name == r.name) {
                            return Err(GeomError(format!("two regions are named '{}'", r.name)));
                        }
                    }
                }
                Op::Tag { name, .. } => check_name("tag", name)?,
                Op::ImportPlc { asset_hash, .. } => {
                    if asset_hash.trim().is_empty() {
                        return Err(GeomError(format!("ImportPlc '{}' needs a non-empty asset_hash", f.name)));
                    }
                }
                Op::Polygon { names, .. } => {
                    for n in names {
                        check_name("polygon edge", n)?;
                    }
                }
                Op::Contour { segs } => {
                    if segs.is_empty() {
                        return Err(GeomError(format!("Contour '{}' needs at least one segment", f.name)));
                    }
                    for s in segs {
                        if let Some(r) = s.role() {
                            check_name("contour segment", r)?;
                        }
                    }
                }
                Op::Sweep { spine, .. } if spine.is_empty() => {
                    return Err(GeomError(format!("Sweep '{}' needs at least one spine segment", f.name)));
                }
                Op::Loft { sections, .. } if sections.len() < 2 => {
                    return Err(GeomError(format!("Loft '{}' needs at least two cross-section stations", f.name)));
                }
                _ => {}
            }
            seen.push((f.id, &f.name));
        }
        if overlays > 1 {
            return Err(GeomError("a feature list may have only one Overlay".into()));
        }
        // Cut and Pml act on the regions of the Overlay: one placed before the active Overlay would be silently ignored
        if let Some(ov) = self.features.iter().position(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. })) {
            for f in self.features[..ov].iter().filter(|f| !f.suppressed) {
                match f.op {
                    Op::Cut { .. } => {
                        return Err(GeomError(format!(
                            "Cut '{}' comes before Overlay; move Cut/Pml after Overlay (they act on its regions)",
                            f.name
                        )))
                    }
                    Op::Pml { .. } => {
                        return Err(GeomError(format!(
                            "Pml '{}' comes before Overlay; move Cut/Pml after Overlay (they act on its regions)",
                            f.name
                        )))
                    }
                    _ => {}
                }
            }
        }
        Ok(())
    }

    /// Rust builder code that recreates this list (see `Model`).
    pub fn to_rust(&self) -> String {
        crate::print::to_rust(self)
    }
}

/// Builder: pushes operations and returns handles. Holds no logic beyond name checks.
#[derive(Clone, Debug)]
pub struct Model {
    pub list: FeatureList,
    next_id: FeatureId,
    origin: Origin,
}

fn e2<A: Into<Expr>, B: Into<Expr>>(p: (A, B)) -> [Expr; 2] {
    [p.0.into(), p.1.into()]
}
fn e3<A: Into<Expr>, B: Into<Expr>, C: Into<Expr>>(p: (A, B, C)) -> [Expr; 3] {
    [p.0.into(), p.1.into(), p.2.into()]
}

impl Model {
    pub fn new_2d() -> Model {
        Model { list: FeatureList::new(2), next_id: 1, origin: Origin::Code }
    }
    pub fn new_3d() -> Model {
        Model { list: FeatureList::new(3), next_id: 1, origin: Origin::Code }
    }
    pub fn from_list(list: FeatureList) -> Model {
        let next_id = list.features.iter().map(|f| f.id).max().unwrap_or(0) + 1;
        Model { list, next_id, origin: Origin::Code }
    }
    /// Features added after this call are marked as coming from the GUI.
    pub fn set_origin(&mut self, o: Origin) -> &mut Self {
        self.origin = o;
        self
    }

    pub fn param(&mut self, name: &str, value: impl Into<Expr>) -> &mut Self {
        self.list.params.push(Param { name: name.to_string(), value: value.into() });
        self
    }

    pub fn push(&mut self, name: &str, op: Op) -> FeatureId {
        let id = self.next_id;
        self.next_id += 1;
        self.list.features.push(Feature {
            id,
            name: name.to_string(),
            op,
            suppressed: false,
            origin: self.origin,
            tags: vec![],
        });
        id
    }

    /// Chooses how boundary faces are named (see `NameScheme`); applies to the model's overlay.
    pub fn set_naming(&mut self, scheme: NameScheme) -> &mut Self {
        for f in &mut self.list.features {
            if let Op::Overlay { naming, .. } = &mut f.op {
                *naming = scheme;
            }
        }
        self
    }

    pub fn tag_feature(&mut self, id: FeatureId, tag: &str) -> &mut Self {
        if let Some(f) = self.list.features.iter_mut().find(|f| f.id == id) {
            f.tags.push(tag.to_string());
        }
        self
    }
    pub fn suppress(&mut self, id: FeatureId, on: bool) -> &mut Self {
        if let Some(f) = self.list.features.iter_mut().find(|f| f.id == id) {
            f.suppressed = on;
        }
        self
    }

    pub fn rect(
        &mut self,
        name: &str,
        min: (impl Into<Expr>, impl Into<Expr>),
        max: (impl Into<Expr>, impl Into<Expr>),
    ) -> FeatureId {
        self.push(name, Op::Rect { min: e2(min), max: e2(max) })
    }
    pub fn rounded_rect(
        &mut self,
        name: &str,
        min: (impl Into<Expr>, impl Into<Expr>),
        max: (impl Into<Expr>, impl Into<Expr>),
        r: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::RoundedRect { min: e2(min), max: e2(max), r: r.into() })
    }
    pub fn contour(&mut self, name: &str, segs: Vec<ContourSeg>) -> FeatureId {
        self.push(name, Op::Contour { segs })
    }
    pub fn fillet_2d(
        &mut self,
        name: &str,
        target: FeatureId,
        radius: impl Into<Expr>,
        corners: &[usize],
    ) -> FeatureId {
        self.push(name, Op::Fillet2d { target, radius: radius.into(), corners: corners.to_vec() })
    }
    pub fn chamfer_2d(&mut self, name: &str, target: FeatureId, dist: impl Into<Expr>, corners: &[usize]) -> FeatureId {
        self.push(name, Op::Chamfer2d { target, dist: dist.into(), corners: corners.to_vec() })
    }
    pub fn offset_2d(&mut self, name: &str, target: FeatureId, delta: impl Into<Expr>, join: OffsetJoin) -> FeatureId {
        self.push(name, Op::Offset2d { target, delta: delta.into(), join })
    }
    pub fn box_(
        &mut self,
        name: &str,
        min: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        max: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> FeatureId {
        self.push(name, Op::Box { min: e3(min), max: e3(max) })
    }
    pub fn cylinder(
        &mut self,
        name: &str,
        base: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        r: impl Into<Expr>,
        h: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Cylinder { base: e3(base), axis: Axis::Z, r: r.into(), h: h.into() })
    }
    pub fn extrude_tapered(
        &mut self,
        name: &str,
        profile: FeatureId,
        y0: impl Into<Expr>,
        y1: impl Into<Expr>,
        taper_deg: impl Into<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::Extrude { profile, axis: Axis::Y, from: y0.into(), to: y1.into(), taper_deg: Some(taper_deg.into()) },
        )
    }
    /// A cylinder along any axis (`axis` x, y or z); all prismatic solids of a model must share one axis.
    pub fn cylinder_along(
        &mut self,
        name: &str,
        axis: Axis,
        base: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        r: impl Into<Expr>,
        h: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Cylinder { base: e3(base), axis, r: r.into(), h: h.into() })
    }
    /// A profile swept along any axis, from `a0` to `a1` on that axis (see `Op::Extrude`).
    pub fn extrude_along(
        &mut self,
        name: &str,
        axis: Axis,
        profile: FeatureId,
        a0: impl Into<Expr>,
        a1: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Extrude { profile, axis, from: a0.into(), to: a1.into(), taper_deg: None })
    }
    pub fn cone(
        &mut self,
        name: &str,
        base: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        r0: impl Into<Expr>,
        r1: impl Into<Expr>,
        h: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Cone { base: e3(base), axis: Axis::Z, r0: r0.into(), r1: r1.into(), h: h.into() })
    }
    pub fn cone_along(
        &mut self,
        name: &str,
        axis: Axis,
        base: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        r0: impl Into<Expr>,
        r1: impl Into<Expr>,
        h: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Cone { base: e3(base), axis, r0: r0.into(), r1: r1.into(), h: h.into() })
    }
    /// Turns a 2D profile once about the z axis through `center` (see `Op::Revolve`).
    pub fn revolve(
        &mut self,
        name: &str,
        profile: FeatureId,
        center: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> FeatureId {
        self.push(
            name,
            Op::Revolve {
                profile,
                axis: Axis::Z,
                center: e3(center),
                angle_deg: default_360_expr(),
                start_deg: default_zero_expr(),
            },
        )
    }
    pub fn revolve_along(
        &mut self,
        name: &str,
        axis: Axis,
        profile: FeatureId,
        center: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> FeatureId {
        self.push(
            name,
            Op::Revolve {
                profile,
                axis,
                center: e3(center),
                angle_deg: default_360_expr(),
                start_deg: default_zero_expr(),
            },
        )
    }
    /// Revolves a 2D profile by `angle_deg` (`0 < |angle_deg| <= 360`) starting at `0°` about `axis` through `center`.
    pub fn revolve_arc(
        &mut self,
        name: &str,
        axis: Axis,
        profile: FeatureId,
        center: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        angle_deg: impl Into<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::Revolve {
                profile,
                axis,
                center: e3(center),
                angle_deg: angle_deg.into(),
                start_deg: default_zero_expr(),
            },
        )
    }
    /// Revolves a 2D profile over `[start_deg, start_deg + angle_deg]` (`0 < |angle_deg| <= 360`) about `axis` through `center`.
    pub fn revolve_sector(
        &mut self,
        name: &str,
        axis: Axis,
        profile: FeatureId,
        center: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        start_deg: impl Into<Expr>,
        angle_deg: impl Into<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::Revolve { profile, axis, center: e3(center), angle_deg: angle_deg.into(), start_deg: start_deg.into() },
        )
    }
    pub fn sphere(
        &mut self,
        name: &str,
        center: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        r: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Sphere { center: e3(center), r: r.into() })
    }
    pub fn torus(
        &mut self,
        name: &str,
        center: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        major: impl Into<Expr>,
        minor: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Torus { center: e3(center), axis: Axis::Z, major: major.into(), minor: minor.into() })
    }
    pub fn torus_along(
        &mut self,
        name: &str,
        axis: Axis,
        center: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        major: impl Into<Expr>,
        minor: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Torus { center: e3(center), axis, major: major.into(), minor: minor.into() })
    }
    /// Sweeps an `(x, z)` profile along y from `y0` to `y1` (the wafer frame: cross-section in x-z, propagation along y).
    pub fn extrude(&mut self, name: &str, profile: FeatureId, y0: impl Into<Expr>, y1: impl Into<Expr>) -> FeatureId {
        self.push(name, Op::Extrude { profile, axis: Axis::Y, from: y0.into(), to: y1.into(), taper_deg: None })
    }
    /// Sweeps a 2D `profile` along a parametric 3D `spine` using rotation-minimizing Bishop frames.
    pub fn sweep(&mut self, name: &str, profile: FeatureId, spine: Vec<SpineSeg>) -> FeatureId {
        self.push(name, Op::Sweep { profile, spine, up: None, closed: false })
    }
    /// Sweeps a 2D `profile` along a 3D `spine` with an explicit initial cross-section `up` vector.
    pub fn sweep_with_up(
        &mut self,
        name: &str,
        profile: FeatureId,
        spine: Vec<SpineSeg>,
        up: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> FeatureId {
        self.push(name, Op::Sweep { profile, spine, up: Some(e3(up)), closed: false })
    }
    /// Sweeps a 2D `profile` along a closed 3D `spine` loop (without end caps when the loop closes).
    pub fn sweep_closed(
        &mut self,
        name: &str,
        profile: FeatureId,
        spine: Vec<SpineSeg>,
        up: Option<(impl Into<Expr>, impl Into<Expr>, impl Into<Expr>)>,
    ) -> FeatureId {
        self.push(name, Op::Sweep { profile, spine, up: up.map(e3), closed: true })
    }
    /// Smoothly lofts ordered 3D cross-section stations using `interp`.
    pub fn loft(&mut self, name: &str, sections: Vec<LoftSection>, interp: LoftInterp) -> FeatureId {
        self.push(name, Op::Loft { sections, axis: None, interp })
    }
    /// Smoothly lofts ordered 2D profiles positioned at coordinates `stations[k].1` along `axis`.
    pub fn loft_along<E: Into<Expr> + Clone>(
        &mut self,
        name: &str,
        axis: Axis,
        stations: &[(FeatureId, E)],
        interp: LoftInterp,
    ) -> FeatureId {
        let sections = stations
            .iter()
            .map(|(profile, pos)| {
                let mut origin = [Expr::Num(0.0), Expr::Num(0.0), Expr::Num(0.0)];
                origin[axis.index()] = pos.clone().into();
                LoftSection { profile: *profile, origin, normal: None, up: None }
            })
            .collect();
        self.push(name, Op::Loft { sections, axis: Some(axis), interp })
    }
    pub fn circle(&mut self, name: &str, center: (impl Into<Expr>, impl Into<Expr>), r: impl Into<Expr>) -> FeatureId {
        self.push(name, Op::Circle { center: e2(center), r: r.into() })
    }
    pub fn ellipse(
        &mut self,
        name: &str,
        center: (impl Into<Expr>, impl Into<Expr>),
        radii: (impl Into<Expr>, impl Into<Expr>),
        angle_deg: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Ellipse { center: e2(center), radii: e2(radii), angle_deg: angle_deg.into() })
    }
    pub fn polygon<A: Into<Expr> + Clone, B: Into<Expr> + Clone>(&mut self, name: &str, pts: &[(A, B)]) -> FeatureId {
        let pts = pts.iter().cloned().map(e2).collect();
        self.push(name, Op::Polygon { pts, names: vec![] })
    }
    pub fn polygon_named<A: Into<Expr> + Clone, B: Into<Expr> + Clone>(
        &mut self,
        name: &str,
        pts: &[(A, B)],
        edge_names: &[&str],
    ) -> FeatureId {
        let pts = pts.iter().cloned().map(e2).collect();
        self.push(name, Op::Polygon { pts, names: edge_names.iter().map(|s| s.to_string()).collect() })
    }
    /// Open 1D line-segment profile for a zero-thickness 2D `Op::Sheet`.
    pub fn segment(
        &mut self,
        name: &str,
        p0: (impl Into<Expr>, impl Into<Expr>),
        p1: (impl Into<Expr>, impl Into<Expr>),
    ) -> FeatureId {
        self.push(name, Op::Polygon { pts: vec![e2(p0), e2(p1)], names: vec!["s0".to_string()] })
    }
    /// Open 1D polyline profile (`pts.len() >= 2`) for a zero-thickness 2D `Op::Sheet`.
    pub fn polyline<A: Into<Expr> + Clone, B: Into<Expr> + Clone>(&mut self, name: &str, pts: &[(A, B)]) -> FeatureId {
        let names = (0..pts.len().saturating_sub(1)).map(|i| format!("s{i}")).collect();
        let pts = pts.iter().cloned().map(e2).collect();
        self.push(name, Op::Polygon { pts, names })
    }
    pub fn polygons(&mut self, name: &str, polygons: Vec<Vec<[Expr; 2]>>, holes: Vec<Vec<[Expr; 2]>>) -> FeatureId {
        self.push(
            name,
            Op::Polygons {
                polygons,
                holes,
                simplify_tol: default_simplify_tol(),
                min_hole_area: default_zero_expr(),
                arc_tol: default_zero_expr(),
            },
        )
    }
    pub fn polygons_with(
        &mut self,
        name: &str,
        polygons: Vec<Vec<[Expr; 2]>>,
        holes: Vec<Vec<[Expr; 2]>>,
        simplify_tol: impl Into<Expr>,
        min_hole_area: impl Into<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::Polygons {
                polygons,
                holes,
                simplify_tol: simplify_tol.into(),
                min_hole_area: min_hole_area.into(),
                arc_tol: default_zero_expr(),
            },
        )
    }
    pub fn polygons_with_arcs(
        &mut self,
        name: &str,
        polygons: Vec<Vec<[Expr; 2]>>,
        holes: Vec<Vec<[Expr; 2]>>,
        simplify_tol: impl Into<Expr>,
        min_hole_area: impl Into<Expr>,
        arc_tol: impl Into<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::Polygons {
                polygons,
                holes,
                simplify_tol: simplify_tol.into(),
                min_hole_area: min_hole_area.into(),
                arc_tol: arc_tol.into(),
            },
        )
    }
    pub fn sheet(&mut self, name: &str, input: FeatureId, z: impl Into<Expr>) -> FeatureId {
        self.push(
            name,
            Op::Sheet { input, z: z.into(), thickness: default_zero_expr(), etch_depth: default_zero_expr() },
        )
    }
    pub fn sheet_thick(
        &mut self,
        name: &str,
        input: FeatureId,
        z: impl Into<Expr>,
        thickness: impl Into<Expr>,
        etch_depth: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Sheet { input, z: z.into(), thickness: thickness.into(), etch_depth: etch_depth.into() })
    }
    pub fn transform(&mut self, name: &str, input: FeatureId, steps: Vec<TStep>) -> FeatureId {
        self.push(name, Op::Transform { input, steps })
    }
    pub fn translate(
        &mut self,
        name: &str,
        input: FeatureId,
        d: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> FeatureId {
        self.push(name, Op::Transform { input, steps: vec![TStep::Translate(e3(d))] })
    }
    pub fn scale_aniso(
        &mut self,
        name: &str,
        input: FeatureId,
        factors: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        about: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> FeatureId {
        self.push(
            name,
            Op::Transform { input, steps: vec![TStep::ScaleAniso { factors: e3(factors), about: e3(about) }] },
        )
    }
    pub fn linear_pattern(
        &mut self,
        name: &str,
        input: FeatureId,
        step: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
        n: impl Into<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Pattern { input, kind: PatternKind::Linear { step: e3(step) }, n: n.into() })
    }
    pub fn union(&mut self, name: &str, ids: &[FeatureId]) -> FeatureId {
        self.push(name, Op::Union { ids: ids.to_vec() })
    }
    pub fn difference(&mut self, name: &str, a: FeatureId, b: &[FeatureId]) -> FeatureId {
        self.push(name, Op::Difference { a, b: b.to_vec() })
    }
    pub fn intersect(&mut self, name: &str, ids: &[FeatureId]) -> FeatureId {
        self.push(name, Op::Intersect { ids: ids.to_vec() })
    }
    pub fn imprint(&mut self, name: &str, target: FeatureId, tool: FeatureId) -> FeatureId {
        self.push(name, Op::Imprint { target, tool })
    }
    pub fn split(&mut self, name: &str, target: FeatureId, tool: FeatureId) -> FeatureId {
        self.push(name, Op::Split { target, tool })
    }
    pub fn chamfer_3d(&mut self, name: &str, target: FeatureId, edges: Selector, dist: impl Into<Expr>) -> FeatureId {
        self.push(name, Op::Chamfer3d { target, edges, dist: dist.into() })
    }
    pub fn fillet_3d(&mut self, name: &str, target: FeatureId, edges: Selector, radius: impl Into<Expr>) -> FeatureId {
        self.push(name, Op::Fillet3d { target, edges, radius: radius.into() })
    }
    pub fn shell(
        &mut self,
        name: &str,
        target: FeatureId,
        thickness: impl Into<Expr>,
        open_faces: Option<Selector>,
    ) -> FeatureId {
        self.push(name, Op::Shell { target, thickness: thickness.into(), open_faces })
    }
    /// Material regions in painter order (later wins).
    pub fn overlay(&mut self, regions: &[(&str, FeatureId)]) -> FeatureId {
        let regions = regions
            .iter()
            .map(|(n, i)| RegionDef { name: n.to_string(), input: *i, kind: RegionKind::Material, pinned_id: None })
            .collect();
        self.push("overlay", Op::Overlay { regions, pins: vec![], naming: NameScheme::Feature })
    }
    pub fn overlay_defs(&mut self, regions: Vec<RegionDef>, pins: Vec<LabelPin>) -> FeatureId {
        self.push("overlay", Op::Overlay { regions, pins, naming: NameScheme::Feature })
    }
    /// Regions with kinds and pinned ids, and boundary pins given as `(selector text, label)`.
    pub fn overlay_full(
        &mut self,
        regions: &[(&str, FeatureId, RegionKind, Option<i32>)],
        pins: &[(&str, i32)],
    ) -> FeatureId {
        let regions = regions
            .iter()
            .map(|(n, i, k, p)| RegionDef { name: n.to_string(), input: *i, kind: *k, pinned_id: *p })
            .collect();
        let pins = pins
            .iter()
            .map(|(s, id)| LabelPin { sel: Selector::parse(s).expect("a valid selector in overlay_full"), id: *id })
            .collect();
        self.push("overlay", Op::Overlay { regions, pins, naming: NameScheme::Feature })
    }
    pub fn pml(
        &mut self,
        name: &str,
        window: FeatureId,
        sides: &[Side],
        thickness: impl Into<Expr>,
        layers: impl Into<Expr>,
        grading: impl Into<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::Pml {
                window: Some(window),
                sides: sides.to_vec(),
                thickness: thickness.into(),
                layers: layers.into(),
                grading: grading.into(),
                regions: vec![],
                mode: PmlGrowMode::Inward,
                coord: PmlCoordKind::Auto,
                center: None,
                axis: None,
                layer_grading: None,
            },
        )
    }

    /// Outward boundary-extruded absorbing layer attached to the exterior physical boundary (no dummy `window` needed).
    pub fn pml_outward(
        &mut self,
        name: &str,
        coord: PmlCoordKind,
        sides: &[Side],
        thickness: impl Into<Expr>,
        layers: impl Into<Expr>,
        layer_grading: impl Into<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::Pml {
                window: None,
                sides: sides.to_vec(),
                thickness: thickness.into(),
                layers: layers.into(),
                grading: default_pml_grading(),
                regions: vec![],
                mode: PmlGrowMode::Outward,
                coord,
                center: None,
                axis: None,
                layer_grading: Some(layer_grading.into()),
            },
        )
    }

    /// Outward boundary-extruded absorbing layer on all applicable exterior boundaries with default `layer_grading = 2.0`.
    pub fn absorbing_layer(
        &mut self,
        name: &str,
        coord: PmlCoordKind,
        thickness: impl Into<Expr>,
        layers: impl Into<Expr>,
    ) -> FeatureId {
        self.pml_outward(name, coord, &[], thickness, layers, 2.0)
    }

    /// Physics-driven outward boundary-extruded absorbing layer (`coord = Auto`, `thickness = "auto"`, `layers = "auto"`).
    pub fn absorbing_layer_auto(&mut self, name: &str) -> FeatureId {
        self.pml_outward(name, PmlCoordKind::Auto, &[], "auto", "auto", 2.0)
    }
    pub fn cut(&mut self, name: &str, normal: (f64, f64, f64), offset: impl Into<Expr>, keep: Keep) -> FeatureId {
        self.push(name, Op::Cut { normal: e3(normal), offset: offset.into(), keep })
    }
    pub fn periodic(
        &mut self,
        name: &str,
        a: Selector,
        b: Selector,
        translation: (impl Into<Expr>, impl Into<Expr>, impl Into<Expr>),
    ) -> FeatureId {
        self.push(name, Op::Periodic { sel_a: a, sel_b: b, translation: e3(translation) })
    }
    pub fn size(
        &mut self,
        name: &str,
        sel: Selector,
        h: Option<Expr>,
        max_deviation: Option<Expr>,
        min_layers: Option<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::Size {
                sel,
                h,
                max_deviation,
                min_layers,
                boundary_layers: None,
                first_layer: None,
                growth_ratio: None,
            },
        )
    }
    pub fn size_boundary_layers(
        &mut self,
        name: &str,
        sel: Selector,
        boundary_layers: Option<Expr>,
        first_layer: Option<Expr>,
        growth_ratio: Option<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::Size {
                sel,
                h: None,
                max_deviation: None,
                min_layers: None,
                boundary_layers,
                first_layer,
                growth_ratio,
            },
        )
    }
    #[allow(clippy::too_many_arguments)]
    pub fn size_with_boundary_layers(
        &mut self,
        name: &str,
        sel: Selector,
        h: Option<Expr>,
        max_deviation: Option<Expr>,
        min_layers: Option<Expr>,
        boundary_layers: Option<Expr>,
        first_layer: Option<Expr>,
        growth_ratio: Option<Expr>,
    ) -> FeatureId {
        self.push(name, Op::Size { sel, h, max_deviation, min_layers, boundary_layers, first_layer, growth_ratio })
    }
    pub fn tag(&mut self, name: &str, sel: Selector, tag: &str) -> FeatureId {
        self.push(name, Op::Tag { sel, name: tag.to_string() })
    }
    pub fn import_plc(
        &mut self,
        name: &str,
        asset_hash: &str,
        name_prefix: &str,
        unit_scale: impl Into<Expr>,
    ) -> FeatureId {
        self.push(
            name,
            Op::ImportPlc {
                asset_hash: asset_hash.to_string(),
                name_prefix: name_prefix.to_string(),
                unit_scale: unit_scale.into(),
            },
        )
    }

    /// Lowers a trapezoidal/arched airbridge spanning between inner landing edges `p0` and `p1`
    /// into two axis-aligned `Op::Box` landing pads (`[z_base, z_base + h_bridge]`, unioned into
    /// `pads` for `RegionKind::Hole`) plus a horizontal `Op::Sheet` bridge deck at
    /// `z = z_base + h_bridge`, keeping `planar::needs_planar(&self.list) == false`.
    #[allow(clippy::too_many_arguments)]
    pub fn stepped_airbridge(
        &mut self,
        name: &str,
        p0: (f64, f64),
        p1: (f64, f64),
        width: f64,
        pad_len: f64,
        z_base: f64,
        h_bridge: f64,
    ) -> SteppedAirbridge {
        let dx = (p1.0 - p0.0).abs();
        let dy = (p1.1 - p0.1).abs();
        let hw = 0.5 * width;
        let z_top = z_base + h_bridge;
        let ((b0_min, b0_max), (b1_min, b1_max), (d_min, d_max)) = if dx >= dy {
            let x_lo = p0.0.min(p1.0);
            let x_hi = p0.0.max(p1.0);
            let yc = 0.5 * (p0.1 + p1.1);
            (
                ((x_lo - pad_len, yc - hw, z_base), (x_lo, yc + hw, z_top)),
                ((x_hi, yc - hw, z_base), (x_hi + pad_len, yc + hw, z_top)),
                ((x_lo, yc - hw), (x_hi, yc + hw)),
            )
        } else {
            let y_lo = p0.1.min(p1.1);
            let y_hi = p0.1.max(p1.1);
            let xc = 0.5 * (p0.0 + p1.0);
            (
                ((xc - hw, y_lo - pad_len, z_base), (xc + hw, y_lo, z_top)),
                ((xc - hw, y_hi, z_base), (xc + hw, y_hi + pad_len, z_top)),
                ((xc - hw, y_lo), (xc + hw, y_hi)),
            )
        };

        let ov_pos = self.list.features.iter().position(|f| matches!(f.op, Op::Overlay { .. }));
        let saved_tail = ov_pos.map(|pos| self.list.features.split_off(pos));

        let pad0 = self.box_(&format!("{name}_pad0"), b0_min, b0_max);
        let pad1 = self.box_(&format!("{name}_pad1"), b1_min, b1_max);
        let pads = self.union(&format!("{name}_pads"), &[pad0, pad1]);
        let deck_profile = self.rect(&format!("{name}_deck"), d_min, d_max);
        let sheet = self.sheet(name, deck_profile, z_top);

        if let Some(mut tail) = saved_tail {
            if let Some(ov_feat) = tail.first_mut() {
                if let Op::Overlay { regions, .. } = &mut ov_feat.op {
                    let hole_name = format!("{name}_pads");
                    if !regions.iter().any(|r| r.name == hole_name || r.input == pads) {
                        regions.push(RegionDef {
                            name: hole_name,
                            input: pads,
                            kind: RegionKind::Hole,
                            pinned_id: None,
                        });
                    }
                }
            }
            self.list.features.extend(tail);
        }

        SteppedAirbridge { pad0, pad1, pads, deck_profile, sheet }
    }
}

/// Feature handles created by [`Model::stepped_airbridge`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct SteppedAirbridge {
    /// First axis-aligned landing pad (`Op::Box`).
    pub pad0: FeatureId,
    /// Second axis-aligned landing pad (`Op::Box`).
    pub pad1: FeatureId,
    /// Boolean union of both landing pads (`Op::Union`), suitable for a `RegionKind::Hole` overlay region.
    pub pads: FeatureId,
    /// 2D horizontal bridge deck profile (`Op::Rect`).
    pub deck_profile: FeatureId,
    /// 2D conductive sheet (`Op::Sheet`) at `z = z_base + h_bridge`.
    pub sheet: FeatureId,
}

impl SteppedAirbridge {
    /// Returns a `RegionDef` marking the landing pad pillars as `RegionKind::Hole` (PEC cutout).
    pub fn hole_region(&self, name: &str) -> RegionDef {
        RegionDef { name: name.to_string(), input: self.pads, kind: RegionKind::Hole, pinned_id: None }
    }
}
