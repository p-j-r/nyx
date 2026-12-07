// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Descriptors of the geom feature operations (they live here, not in `geom`, because `geom` depends on serde only: ADR 3): for every `Op` its kind, what it does, its fields with their types and defaults, and the JSON
//! Schema built from them. The MCP server generates one tool per descriptor (restructure gate G5: every tool geom offers, none hand-picked),
//! the window can build its forms from the same table, and `build_op` turns the friendly arguments of a tool call (selectors as text,
//! features by name) into the `Op` the feature list stores.
//!
//! Completeness is enforced twice: `kind_of` matches every `Op` variant, so a new variant does not compile until it is listed here, and
//! the tests check that the field names of every descriptor equal the serde field names of a sample operation of that kind.

use geom::model::{FeatureList, Op};
use geom::select::Selector;
use nyx_physics::Error;
use serde_json::{json, Map, Value};

type GeomResult<T> = Result<T, Error>;

fn inv(text: String) -> Error {
    Error::Invalid(text)
}

/// How the value of one field is written in a tool call.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ty {
    /// a number or an expression text over the model parameters (`"w/2"`)
    Expr,
    /// a fixed number of expressions (a point, a size)
    Exprs(usize),
    /// a list of points with this many expressions each
    Points(usize),
    /// a list of closed rings, each a list of points with this many expressions
    Rings(usize),
    /// `"X"`, `"Y"` or `"Z"`
    Axis,
    /// another feature: its name (or its id)
    Feature,
    /// a list of features
    Features,
    Text,
    TextList,
    /// a selector in its text form (`outer & plane(x = 0)`)
    Selector,
    /// an optional selector in text form (or `null` for none)
    OptSelector,
    /// a list of `xmin xmax ymin ymax zmin zmax`
    Sides,
    /// `"Above"` or `"Below"`
    Keep,
    /// `"Feature"`, `"Region"` or `"Numbered"`
    Naming,
    /// regions in painter order: `{ name, input (feature), kind, pinned_id }`
    Regions,
    /// label pins: `{ sel (selector text), id }`
    Pins,
    /// transformation steps in the serde form of `TStep` (`{"Translate": [dx, dy, dz]}`, `{"Rotate": {...}}`)
    Steps,
    /// the serde form of `PatternKind` (`{"Linear": {"step": [..]}}` or `{"Polar": {...}}`)
    Pattern,
    /// `"Inward"` or `"Outward"`
    PmlMode,
    /// `"Auto"`, `"Cartesian"`, `"Cylindrical"` or `"Spherical"`
    PmlCoord,
    /// boolean flag (`true` or `false`)
    Bool,
    /// ordered 3D spine segments (`SpineSeg`) for `Sweep`
    Spine,
    /// ordered 3D cross-section stations (`LoftSection`) for `Loft`
    LoftSections,
    /// axial interpolation law (`"Linear"`, `"CatmullRom"`, `"CubicSplineC2"`, `"SmoothStepC2"`) for `Loft`
    LoftInterp,
    /// ordered 2D contour segments (`ContourSeg`: `Line`, `Arc`, `EllArc`, `QuadBezier`, `CubicBezier`) for `Contour`
    ContourSegs,
    /// list of non-negative 0-based corner indices (`Vec<usize>`) for `Fillet2d`/`Chamfer2d`
    Indices,
    /// corner join style (`"Miter"`, `"Round"`, `"Bevel"`) for `Offset2d`
    OffsetJoin,
    /// axis-aligned box `[[x0, z0], [x1, z1]]` (2D) or `[[x0, y0, z0], [x1, y1, z1]]` (3D)
    Box3,
}

#[derive(Clone, Debug, PartialEq)]
pub struct FieldDesc {
    pub name: &'static str,
    pub ty: Ty,
    pub doc: &'static str,
    /// must be given; a field that is not required has `default`
    pub required: bool,
    pub default: Value,
}

/// What an operation makes, for grouping tools.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Group {
    /// a 2D or 3D primitive
    Shape,
    /// moves, copies, sweeps or combines other features
    Build,
    /// names the regions and the boundaries and sets the mesh sizes
    Labels,
    /// absorbing layers, cuts, periodicity
    Boundary,
}

impl Group {
    pub fn name(self) -> &'static str {
        match self {
            Group::Shape => "shape",
            Group::Build => "build",
            Group::Labels => "naming",
            Group::Boundary => "boundary",
        }
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct OpDesc {
    /// the `Op` variant name (`"Rect"`)
    pub kind: &'static str,
    pub title: &'static str,
    pub doc: &'static str,
    pub group: Group,
    /// the dimensions of feature list it can be added to
    pub dims: &'static [u8],
    pub fields: Vec<FieldDesc>,
}

fn req(name: &'static str, ty: Ty, doc: &'static str) -> FieldDesc {
    FieldDesc { name, ty, doc, required: true, default: Value::Null }
}

fn opt(name: &'static str, ty: Ty, doc: &'static str, default: Value) -> FieldDesc {
    FieldDesc { name, ty, doc, required: false, default }
}

const SWEEP_AXIS_DOC: &str = "the axis of the sweep";

/// Every operation, in a fixed order (shapes, builders, naming, boundary).
pub fn all() -> Vec<OpDesc> {
    use Group::{Boundary, Build, Labels, Shape};
    use Ty::{
        Axis, Bool, Box3, ContourSegs, Expr, Exprs, Feature, Features, Indices, Keep, LoftInterp, LoftSections, Naming,
        OffsetJoin, Pattern, Pins, PmlCoord, PmlMode, Points, Regions, Rings, Selector, Sides, Spine, Steps, Text,
        TextList,
    };
    let d = |kind, title, doc, group, dims, fields| OpDesc { kind, title, doc, group, dims, fields };
    vec![
        d("Rect", "Rectangle", "A rectangle in the x-z cross-section, given by its two corners.", Shape, &[2], vec![
            req("min", Exprs(2), "lower-left corner (x, z) in metres"),
            req("max", Exprs(2), "upper-right corner (x, z) in metres"),
        ]),
        d("Circle", "Circle", "A disc in the x-z cross-section.", Shape, &[2], vec![
            req("center", Exprs(2), "centre (x, z)"),
            req("r", Expr, "radius"),
        ]),
        d("Ellipse", "Ellipse", "An ellipse in the x-z cross-section, rotated by an angle.", Shape, &[2], vec![
            req("center", Exprs(2), "centre (x, z)"),
            req("radii", Exprs(2), "semi-axes along the rotated x and z"),
            opt("angle_deg", Expr, "rotation in degrees", json!(0.0)),
        ]),
        d("Polygon", "Polygon", "A closed polygon or open polyline/segment in the x-z cross-section. Use >= 3 points for a closed domain polygon, or >= 2 points as an open wire input to 2D `Sheet`. Edge i goes from point i to point i+1.", Shape, &[2], vec![
            req("pts", Points(2), "the vertices (x, z)"),
            opt("names", TextList, "role names of the edges (default e0, e1, ...), used in boundary names", json!([])),
        ]),
        d("Polygons", "Polygon batch", "A batch of outer polygon rings and optional hole rings in 2D or 3D, with Ramer-Douglas-Peucker closed-ring simplification (shared corners pinned), 1-DOF endpoint-anchored circular arc fitting, and minimum hole area filtering.", Shape, &[2, 3], vec![
            req("polygons", Rings(2), "outer polygon rings, each a list of 2D corners in metres"),
            opt("holes", Rings(2), "hole polygon rings to subtract", json!([])),
            opt("simplify_tol", Expr, "Ramer-Douglas-Peucker simplification tolerance in metres", json!(50e-9)),
            opt("min_hole_area", Expr, "drop hole rings with unsigned shoelace area below this threshold in m^2", json!(0.0)),
            opt("arc_tol", Expr, "1-DOF endpoint-anchored circular arc fitting tolerance in metres (0 disables arc fitting)", json!(0.0)),
        ]),
        d("RoundedRect", "Rounded rectangle", "A rectangle with quarter-circle corners.", Shape, &[2], vec![
            req("min", Exprs(2), "lower-left corner (x, z)"),
            req("max", Exprs(2), "upper-right corner (x, z)"),
            req("r", Expr, "corner radius"),
        ]),
        d("Contour", "Curved contour", "A closed 2D profile built from connected line, circular-arc, elliptical-arc, and Bézier segments.", Shape, &[2], vec![
            req("segs", ContourSegs, "ordered boundary segments (`Line`, `Arc`, `EllArc`, `QuadBezier`, `CubicBezier`) forming a closed loop"),
        ]),
        d("Fillet2d", "2D fillet", "Inserts circular tangent arc blends of `radius` at all (`corners` empty) or selected 0-based corners of a 2D closed profile.", Build, &[2], vec![
            req("target", Feature, "the 2D closed profile feature"),
            req("radius", Expr, "fillet arc radius in metres (> 0)"),
            opt("corners", Indices, "0-based corner indices to fillet (empty: all corners)", json!([])),
        ]),
        d("Chamfer2d", "2D chamfer", "Inserts symmetric linear bevels of `dist` at all (`corners` empty) or selected 0-based corners of a 2D closed profile.", Build, &[2], vec![
            req("target", Feature, "the 2D closed profile feature"),
            req("dist", Expr, "chamfer setback distance in metres (> 0)"),
            opt("corners", Indices, "0-based corner indices to chamfer (empty: all corners)", json!([])),
        ]),
        d("Offset2d", "2D offset", "Exact 2D offset of a closed 2D profile by signed `delta` (`> 0` outward, `< 0` inward) with `join` style and self-intersection trimming.", Build, &[2], vec![
            req("target", Feature, "the 2D closed profile feature"),
            req("delta", Expr, "signed offset distance in metres (> 0 outward, < 0 inward)"),
            opt("join", OffsetJoin, "corner join style: `Miter`, `Round` (default), or `Bevel`", json!("Round")),
        ]),
        d("Box", "Box", "An axis-aligned box (3D). Face roles: xmin xmax ymin ymax zmin zmax.", Shape, &[3], vec![
            req("min", Exprs(3), "lower corner (x, y, z)"),
            req("max", Exprs(3), "upper corner (x, y, z)"),
        ]),
        d("Cylinder", "Cylinder", "A cylinder (3D) from `base` along `axis` (default Z). Face roles: side, bottom, top (`ymin`/`ymax` when swept along Y).", Shape, &[3], vec![
            req("base", Exprs(3), "centre of the bottom face"),
            opt("axis", Axis, "cylinder axis (`X`, `Y`, or `Z`, default `Z`)", json!("Z")),
            req("r", Expr, "radius"),
            req("h", Expr, "height"),
        ]),
        d("Sphere", "Sphere", "A sphere (3D). One face, `surface`; supports 3D Booleans and transverse intersections (grazing tangency is refused).", Shape, &[3], vec![
            req("center", Exprs(3), "centre"),
            req("r", Expr, "radius"),
        ]),
        d("Cone", "Cone frustum", "A cone frustum (3D) along `axis` (default Z) from `base`; either radius may be 0. Faces side, bottom, top; supports 3D Booleans and flush/transverse intersections (grazing tangency is refused).", Shape, &[3], vec![
            req("base", Exprs(3), "centre of the bottom face"),
            opt("axis", Axis, "the axis of the cone (`X`, `Y`, or `Z`, default `Z`)", json!("Z")),
            req("r0", Expr, "radius at the bottom"),
            req("r1", Expr, "radius at the top"),
            req("h", Expr, "height"),
        ]),
        d("Revolve", "Revolve", "A full or partial turn (`0 < |angle_deg| <= 360`, starting at `start_deg`) of a straight or curved 2D profile about `axis` (default Z) through `center` (3D). The profile's (x, y) are the radius (>= 0) and height along the axis; supports 3D Booleans and flush/transverse intersections.", Build, &[3], vec![
            req("profile", Feature, "the 2D profile feature"),
            opt("axis", Axis, "the axis of revolution (`X`, `Y`, or `Z`, default `Z`)", json!("Z")),
            req("center", Exprs(3), "a point on the axis"),
            opt("angle_deg", Expr, "sweep angle in degrees (0 < |angle_deg| <= 360, default 360)", json!(360.0)),
            opt("start_deg", Expr, "starting azimuth angle in degrees (default 0)", json!(0.0)),
        ]),
        d("Torus", "Torus", "A torus along `axis` (default Z, 3D). One face, `surface`; supports 3D Booleans and transverse intersections (grazing tangency is refused).", Shape, &[3], vec![
            req("center", Exprs(3), "centre"),
            opt("axis", Axis, "symmetry axis (`X`, `Y`, or `Z`, default `Z`)", json!("Z")),
            req("major", Expr, "major radius"),
            req("minor", Expr, "minor radius"),
        ]),
        d("Extrude", "Extrude", "Sweeps a 2D profile feature along an axis (default y, the propagation direction) into a 3D solid. Roles side:<profile role> and the caps ymin, ymax.", Build, &[3], vec![
            req("profile", Feature, "the 2D profile feature"),
            opt("axis", Axis, SWEEP_AXIS_DOC, json!("Y")),
            req("from", Expr, "start coordinate along the axis"),
            req("to", Expr, "end coordinate along the axis"),
            opt("taper_deg", Expr, "wall angle in degrees (positive narrows towards `to`); makes the solid polyhedral", Value::Null),
        ]),
        d("Sweep", "Sweep", "Sweeps a 2D profile feature along a parametric 3D spine using rotation-minimizing Bishop frames.", Build, &[3], vec![
            req("profile", Feature, "the 2D profile feature"),
            req("spine", Spine, "ordered 3D spine segments (`Line`, `Arc`, `QuadBezier`, `CubicBezier`)"),
            opt("up", Exprs(3), "optional initial cross-section up vector", Value::Null),
            opt("closed", Bool, "whether the spine forms a closed loop without end caps", json!(false)),
        ]),
        d("Loft", "Loft", "Lofts ordered 2D cross-section stations into a smooth 3D solid.", Build, &[3], vec![
            req("sections", LoftSections, "ordered cross-section stations `{ profile, origin, normal?, up? }`"),
            opt("axis", Axis, "optional axis when sections are ordered along a coordinate axis", Value::Null),
            opt("interp", LoftInterp, "axial interpolation law (`Linear`, `CatmullRom`, `CubicSplineC2`, `SmoothStepC2`)", json!("CatmullRom")),
        ]),
        d("Sheet", "Zero-thickness sheet or conformal slab", "Embeds a 2D open/closed wire or profile at offset z in 2D (`dim = 2`, zero-thickness interior/boundary 1D sheet edges with `thickness = 0`, `etch_depth = 0`), or embeds a 2D profile/boolean at plane z in 3D (`dim = 3`) as a zero-thickness conductive sheet (`thickness = 0`) or a conformal finite-thickness conductor slab (`thickness > 0`) with optional substrate over-etch trench (`etch_depth > 0`).", Build, &[2, 3], vec![
            req("input", Feature, "the 2D profile, open polygon/polyline, or boolean feature"),
            opt("z", Expr, "z coordinate of the 3D sheet plane, or 2D local z shift, in metres", json!(0.0)),
            opt("thickness", Expr, "3D conformal metal film thickness above z in metres (must be 0 in 2D or for zero-thickness sheets)", json!(0.0)),
            opt("etch_depth", Expr, "3D substrate over-etch trench depth below z in metres (0 for unetched interface)", json!(0.0)),
        ]),
        d("Transform", "Transform", "Moves, rotates, mirrors or scales (uniform `Scale` or anisotropic `ScaleAniso`) a feature; the steps apply in order.", Build, &[2, 3], vec![
            req("input", Feature, "the feature to transform"),
            req("steps", Steps, "list of steps in the serde form of TStep (including Translate, Rotate, Mirror, Scale, ScaleAniso)"),
        ]),
        d("Pattern", "Pattern", "n copies of a feature, in a line or around an axis.", Build, &[2, 3], vec![
            req("input", Feature, "the feature to repeat"),
            req("kind", Pattern, "Linear { step } or Polar { axis, center, total_deg }"),
            req("n", Expr, "number of copies"),
        ]),
        d("Union", "Union", "The union of features.", Build, &[2, 3], vec![req("ids", Features, "the features to join")]),
        d("Difference", "Difference", "The feature `a` with the features `b` cut away.", Build, &[2, 3], vec![
            req("a", Feature, "the feature kept"),
            req("b", Features, "the features removed"),
        ]),
        d("Intersect", "Intersection", "The common part of features.", Build, &[2, 3], vec![req("ids", Features, "the features to intersect")]),
        d("Imprint", "Imprint", "Non-destructively imprints `tool` curves (2D) or faces/sheet/solid (3D) onto `target`, creating conformal boundary patches or internal baffles while preserving target volume/area.", Build, &[2, 3], vec![
            req("target", Feature, "the target feature to imprint onto"),
            req("tool", Feature, "the tool curve, sheet, or solid feature"),
        ]),
        d("Split", "Split", "Non-destructively partitions `target` along `tool`, keeping all resulting pieces separated by shared conformal interfaces.", Build, &[2, 3], vec![
            req("target", Feature, "the feature to partition"),
            req("tool", Feature, "the cutting curve, sheet, or solid feature"),
        ]),
        d("Chamfer3d", "3D Chamfer", "Applies symmetric equal-distance planar bevel chamfers along selected planar creases of a 3D solid.", Build, &[3], vec![
            req("target", Feature, "the 3D solid feature to chamfer"),
            req("edges", Selector, "selector of planar creases to chamfer (e.g. `creases(extreme(+z))`)"),
            req("dist", Expr, "symmetric chamfer setback distance [m] (> 0)"),
        ]),
        d("Fillet3d", "3D Fillet", "Applies constant-radius rolling-ball fillets along planar creases (`Cylinder3`), coaxial cylinder-plane rims (`Torus3`), and 3-edge convex corners (`Sphere3`).", Build, &[3], vec![
            req("target", Feature, "the 3D solid feature to fillet"),
            req("edges", Selector, "selector of creases to round (e.g. `creases(extreme(+z))`)"),
            req("radius", Expr, "fillet radius [m] (> 0)"),
        ]),
        d("Shell", "3D Shell", "Hollows a convex/analytic 3D solid inward to uniform wall `thickness`, optionally leaving selected planar faces open.", Build, &[3], vec![
            req("target", Feature, "the convex/analytic 3D solid feature to hollow"),
            req("thickness", Expr, "inward wall thickness [m] (> 0)"),
            opt("open_faces", Ty::OptSelector, "optional selector of planar faces to open (omit or null for closed hollow shell)", Value::Null),
        ]),
        d("ImportPlc", "Imported 3D PLC", "Watertight closed 3D surface mesh imported from STL/MSH/OBJ and referenced by content-addressed `asset_hash` in `project.plc_assets`.", Shape, &[3], vec![
            req("asset_hash", Text, "content-addressed BLAKE3 hash of the normalized TaggedPlc asset in `project.plc_assets`"),
            opt("name_prefix", Text, "prefix for logical imported face selector roles", json!("")),
            opt("unit_scale", Expr, "additional uniform coordinate multiplier applied to the stored asset (default 1.0)", json!(1.0)),
        ]),
        d("Overlay", "Regions (overlay)", "The root of the model: names the regions, in painter order (last wins where they overlap). A list has one overlay. Pins fix the integer label of selected boundaries.", Labels, &[2, 3], vec![
            req("regions", Regions, "regions in painter order (last wins where they overlap): { name, input (feature name), kind (Material | Hole | Pml | Void), pinned_id }"),
            opt("pins", Pins, "label pins: { sel (selector text), id }", json!([])),
            opt("naming", Naming, "how boundary faces against the void are named", json!("Feature")),
        ]),
        d("Pml", "Absorbing layers", "Absorbing layers around a window (`mode = \"Inward\"`) or extruded outward from the physical exterior (`mode = \"Outward\"`, `window` omitted); splits or extrudes matching regions into `<region>.pml_<piece>` sub-domains across Cartesian, Cylindrical, or Spherical topologies.", Boundary, &[2, 3], vec![
            opt("window", Feature, "the feature that bounds the physical window (required when mode is Inward; omitted for Outward)", Value::Null),
            opt("sides", Sides, "sides that get a layer (empty: all)", json!([])),
            opt("thickness", Expr, "layer thickness in metres (or \"auto\" / -1)", json!("auto")),
            opt("layers", Expr, "number of element layers across it (or \"auto\" / -1)", json!("auto")),
            opt("grading", Expr, "order of the polynomial profile", json!(2.0)),
            opt("regions", TextList, "regions to split or extrude (empty: all)", json!([])),
            opt("mode", PmlMode, "growth mode: Inward (around window) or Outward (exterior boundary extrusion)", json!("Inward")),
            opt("coord", PmlCoord, "coordinate topology: Auto, Cartesian, Cylindrical, or Spherical", json!("Auto")),
            opt("center", Exprs(3), "optional centre [x, y, z] for Cylindrical or Spherical shells", Value::Null),
            opt("axis", Axis, "optional axis (X, Y, or Z) for Cylindrical shells", Value::Null),
            opt("layer_grading", Expr, "geometric mesh layer grading ratio (>= 1; 1 is uniform)", Value::Null),
        ]),
        d("Cut", "Cut by a plane", "Keeps one side of the plane normal . p = offset. The cut face is named <feature>.cut and tagged `symmetry`.", Boundary, &[2, 3], vec![
            req("normal", Exprs(3), "plane normal"),
            req("offset", Expr, "plane offset along the normal"),
            req("keep", Keep, "which side to keep"),
        ]),
        d("Periodic", "Periodic pair", "Declares two boundary sets as periodic images of each other.", Boundary, &[2, 3], vec![
            req("sel_a", Selector, "first boundary set"),
            req("sel_b", Selector, "second boundary set"),
            req("translation", Exprs(3), "the translation from A to B"),
        ]),
        d("Size", "Mesh size", "Sets the element size or 3D boundary-layer prism stack near the selected boundaries or regions.", Labels, &[2, 3], vec![
            req("sel", Selector, "where the size applies (selector grammar: `outer`, `name(...)`, `region(...)`, `boundary(...)`, `interface(a, b)`, `plane(axis = v)`, `in_box(min, max)` (also volumetric refinement via `touching(...)` or `in_box`), combined with `|` union, `&` intersect, `-` diff, `!` not; in 2D use (x, z) coordinates and 3-component `in_box` vectors; see docs/ux/selectors.md)"),
            opt("h", Expr, "element size", Value::Null),
            opt("max_deviation", Expr, "largest distance of a chord from its curve", Value::Null),
            opt("min_layers", Expr, "fewest element layers across a thin region", Value::Null),
            opt("boundary_layers", Expr, "number of 3D boundary-layer prism layers (>= 1)", Value::Null),
            opt("first_layer", Expr, "first 3D boundary-layer thickness in metres (> 0)", Value::Null),
            opt("growth_ratio", Expr, "3D boundary-layer thickness growth ratio (>= 1.0)", Value::Null),
            opt("box", Box3, "optional axis-aligned box `[min, max]` scoping this size rule spatially (with graded transition outside)", Value::Null),
        ]),
        d("Tag", "Tag", "Gives a selection a name (a boundary group) to refer to later.", Labels, &[2, 3], vec![
            req("sel", Selector, "what to tag"),
            req("name", Text, "the tag"),
        ]),
    ]
}

/// The kind name of an operation. Exhaustive on purpose: a new `Op` variant does not compile until it is added here and in `all`.
pub fn kind_of(op: &Op) -> &'static str {
    match op {
        Op::Rect { .. } => "Rect",
        Op::Circle { .. } => "Circle",
        Op::Ellipse { .. } => "Ellipse",
        Op::Polygon { .. } => "Polygon",
        Op::Polygons { .. } => "Polygons",
        Op::Contour { .. } => "Contour",
        Op::RoundedRect { .. } => "RoundedRect",
        Op::Fillet2d { .. } => "Fillet2d",
        Op::Chamfer2d { .. } => "Chamfer2d",
        Op::Offset2d { .. } => "Offset2d",
        Op::Box { .. } => "Box",
        Op::Cylinder { .. } => "Cylinder",
        Op::Sphere { .. } => "Sphere",
        Op::Cone { .. } => "Cone",
        Op::Revolve { .. } => "Revolve",
        Op::Torus { .. } => "Torus",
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

pub fn find(kind: &str) -> Option<OpDesc> {
    all().into_iter().find(|d| d.kind == kind)
}

/// The tool name for an operation: `add_` and the snake_case kind (`add_rounded_rect`).
pub fn tool_name(kind: &str) -> String {
    let mut s = String::from("add_");
    for (i, c) in kind.chars().enumerate() {
        if c.is_ascii_uppercase() {
            if i > 0 {
                s.push('_');
            }
            s.push(c.to_ascii_lowercase());
        } else {
            s.push(c);
        }
    }
    s
}

// ------------------------------------------------------------------------------------------------------------- JSON Schema

fn expr_schema() -> Value {
    json!({ "oneOf": [{ "type": "number" }, { "type": "string" }], "description": "a number in metres (or the unit of the field) or an expression over the model parameters" })
}

fn ty_schema(t: Ty) -> Value {
    match t {
        Ty::Expr => expr_schema(),
        Ty::Exprs(n) => json!({ "type": "array", "items": expr_schema(), "minItems": n, "maxItems": n }),
        Ty::Points(n) => {
            json!({ "type": "array", "items": { "type": "array", "items": expr_schema(), "minItems": n, "maxItems": n }, "minItems": 2 })
        }
        Ty::Rings(n) => {
            json!({ "type": "array", "items": { "type": "array", "items": { "type": "array", "items": expr_schema(), "minItems": n, "maxItems": n }, "minItems": 3 } })
        }
        Ty::Axis => json!({ "enum": ["X", "Y", "Z"] }),
        Ty::Feature => {
            json!({ "oneOf": [{ "type": "string" }, { "type": "integer" }], "description": "the name of an earlier feature (or its id)" })
        }
        Ty::Features => json!({ "type": "array", "items": { "oneOf": [{ "type": "string" }, { "type": "integer" }] } }),
        Ty::Text => json!({ "type": "string" }),
        Ty::TextList => json!({ "type": "array", "items": { "type": "string" } }),
        Ty::Selector => json!({ "type": "string", "description": "selector text, e.g. `outer & plane(x = 0)`" }),
        Ty::OptSelector => {
            json!({ "type": ["string", "null"], "description": "optional selector text, e.g. `extreme(+z)`" })
        }
        Ty::Sides => json!({ "type": "array", "items": { "enum": ["XMin", "XMax", "YMin", "YMax", "ZMin", "ZMax"] } }),
        Ty::Keep => json!({ "enum": ["Above", "Below"] }),
        Ty::Naming => json!({ "enum": ["Feature", "Region", "Numbered"] }),
        Ty::Regions => json!({
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "name": { "type": "string" },
                    "input": { "oneOf": [{ "type": "string" }, { "type": "integer" }] },
                    "kind": { "enum": ["Material", "Hole", "Pml", "Void"], "default": "Material" },
                    "pinned_id": { "type": ["integer", "null"] }
                },
                "required": ["name", "input"],
                "additionalProperties": false
            }
        }),
        Ty::Pins => json!({
            "type": "array",
            "items": {
                "type": "object",
                "properties": { "sel": { "type": "string" }, "id": { "type": "integer" } },
                "required": ["sel", "id"],
                "additionalProperties": false
            }
        }),
        Ty::Steps => json!({
            "type": "array",
            "items": { "type": "object", "minProperties": 1, "maxProperties": 1,
                "description": "{\"Translate\": [dx, dy, dz]} | {\"Rotate\": {axis, deg, about}} | {\"Mirror\": {axis, at}} | {\"Scale\": {factor, about}} | {\"ScaleAniso\": {factors, about}}" }
        }),
        Ty::Pattern => json!({ "type": "object", "minProperties": 1, "maxProperties": 1,
            "description": "{\"Linear\": {\"step\": [dx, dy, dz]}} | {\"Polar\": {axis, center, total_deg}}" }),
        Ty::PmlMode => json!({ "enum": ["Inward", "Outward", "inward", "outward"] }),
        Ty::PmlCoord => {
            json!({ "enum": ["Auto", "Cartesian", "Cylindrical", "Spherical", "auto", "cartesian", "cylindrical", "spherical"] })
        }
        Ty::Bool => json!({ "type": "boolean" }),
        Ty::Spine => json!({
            "type": "array",
            "items": {
                "type": "object",
                "minProperties": 1,
                "maxProperties": 1,
                "description": "{\"Line\": {p0, p1}} | {\"Arc\": {center, start, axis, angle_deg}} | {\"QuadBezier\": {p0, p1, p2}} | {\"CubicBezier\": {p0, p1, p2, p3}}"
            }
        }),
        Ty::LoftSections => json!({
            "type": "array",
            "items": {
                "type": "object",
                "properties": {
                    "profile": { "oneOf": [{ "type": "string" }, { "type": "integer" }] },
                    "origin": { "type": "array", "items": expr_schema(), "minItems": 3, "maxItems": 3 },
                    "normal": { "oneOf": [{ "type": "null" }, { "type": "array", "items": expr_schema(), "minItems": 3, "maxItems": 3 }] },
                    "up": { "oneOf": [{ "type": "null" }, { "type": "array", "items": expr_schema(), "minItems": 3, "maxItems": 3 }] }
                },
                "required": ["profile", "origin"],
                "additionalProperties": false
            }
        }),
        Ty::LoftInterp => json!({ "enum": ["Linear", "CatmullRom", "CubicSplineC2", "SmoothStepC2"] }),
        Ty::ContourSegs => json!({
            "type": "array",
            "minItems": 1,
            "items": {
                "type": "object",
                "description": "{\"Line\": {p0, p1, role?}} | {\"Arc\": {center, r, a0_deg, sweep_deg, role?}} | {\"EllArc\": {center, radii, angle_deg?, a0_deg, sweep_deg, role?}} | {\"QuadBezier\": {p0, p1, p2, role?}} | {\"CubicBezier\": {p0, p1, p2, p3, role?}}"
            }
        }),
        Ty::Indices => json!({ "type": "array", "items": { "type": "integer", "minimum": 0 } }),
        Ty::OffsetJoin => json!({ "enum": ["Miter", "Round", "Bevel", "miter", "round", "bevel"] }),
        Ty::Box3 => json!({
            "type": "array",
            "minItems": 2,
            "maxItems": 2,
            "items": { "type": "array", "items": expr_schema(), "minItems": 2, "maxItems": 3 },
            "description": "two corners [min, max] in metres: [x, z] (2D) or [x, y, z] (3D)"
        }),
    }
}

/// The JSON Schema of the arguments of one operation (the `inputSchema` of its tool, without the fields every add tool shares).
pub fn schema(d: &OpDesc) -> Value {
    let mut props = Map::new();
    let mut required = vec![];
    for f in &d.fields {
        let mut s = ty_schema(f.ty);
        if let Value::Object(o) = &mut s {
            o.insert("title".into(), json!(f.doc));
            if f.name == "min_layers" {
                o.insert(
                    "description".into(),
                    json!("a dimensionless layer count (>= 1) or an expression over the model parameters"),
                );
            }
            if f.required && matches!(f.ty, Ty::Rings(_)) {
                o.insert("minItems".into(), json!(1));
            }
            if !f.required {
                o.insert("default".into(), f.default.clone());
            }
        }
        props.insert(f.name.into(), s);
        if f.required {
            required.push(json!(f.name));
        }
    }
    json!({ "type": "object", "properties": Value::Object(props), "required": required, "additionalProperties": false })
}

// ------------------------------------------------------------------------------------------------------------- building an Op

fn feature_ref(list: &FeatureList, v: &Value, what: &str) -> GeomResult<Value> {
    match v {
        Value::Number(n) if n.is_u64() => {
            let id = n.as_u64().unwrap() as u32;
            if list.feature(id).is_none() {
                return Err(inv(format!("{what}: there is no feature with id {id}")));
            }
            Ok(json!(id))
        }
        Value::String(s) => match list.feature_by_name(s) {
            Some(f) => Ok(json!(f.id)),
            None => Err(inv(format!(
                "{what}: there is no feature named '{s}' (the features are: {})",
                list.features.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(", ")
            ))),
        },
        other => Err(inv(format!("{what}: a feature is given by its name or id, not {other}"))),
    }
}

fn selector_value(v: &Value, what: &str) -> GeomResult<Value> {
    match v {
        Value::String(s) => {
            let sel = Selector::parse(s).map_err(|e| inv(format!("{what}: {e}")))?;
            serde_json::to_value(sel).map_err(|e| inv(e.to_string()))
        }
        other if other.is_object() => Ok(other.clone()),
        other => Err(inv(format!("{what}: a selector is written as text, e.g. \"outer & plane(x = 0)\", not {other}"))),
    }
}

fn convert(list: &FeatureList, f: &FieldDesc, v: &Value, kind: &str) -> GeomResult<Value> {
    let what = format!("{kind}.{}", f.name);
    let items = |v: &Value| -> GeomResult<Vec<Value>> {
        v.as_array().cloned().ok_or_else(|| inv(format!("{what} must be a list")))
    };
    Ok(match f.ty {
        Ty::Feature => feature_ref(list, v, &what)?,
        Ty::Features => Value::Array(items(v)?.iter().map(|x| feature_ref(list, x, &what)).collect::<GeomResult<_>>()?),
        Ty::Selector => selector_value(v, &what)?,
        Ty::OptSelector => {
            if v.is_null() {
                Value::Null
            } else {
                selector_value(v, &what)?
            }
        }
        Ty::Regions => {
            let mut out = vec![];
            for r in items(v)? {
                let o = r
                    .as_object()
                    .ok_or_else(|| inv(format!("{what}: each region is an object {{name, input, kind}}")))?;
                let mut o = o.clone();
                let input = o
                    .get("input")
                    .ok_or_else(|| inv(format!("{what}: a region needs `input` (the feature it is painted from)")))?;
                let id = feature_ref(list, input, &what)?;
                o.insert("input".into(), id);
                o.entry("kind").or_insert(json!("Material"));
                o.entry("pinned_id").or_insert(Value::Null);
                out.push(Value::Object(o));
            }
            Value::Array(out)
        }
        Ty::Pins => {
            let mut out = vec![];
            for p in items(v)? {
                let mut o =
                    p.as_object().cloned().ok_or_else(|| inv(format!("{what}: each pin is an object {{sel, id}}")))?;
                let sel = o.get("sel").ok_or_else(|| inv(format!("{what}: a pin needs `sel`")))?;
                let sel = selector_value(sel, &what)?;
                o.insert("sel".into(), sel);
                out.push(Value::Object(o));
            }
            Value::Array(out)
        }
        Ty::Rings(_) => {
            let arr = items(v)?;
            // Accept both a list of rings `[[[x, y], ...], ...]` and a single ring `[[x, y], ...]`.
            let is_single_ring = arr
                .first()
                .and_then(Value::as_array)
                .and_then(|pt| pt.first())
                .is_some_and(|coord| coord.is_number() || coord.is_string());
            if is_single_ring {
                Value::Array(vec![Value::Array(arr)])
            } else {
                Value::Array(arr)
            }
        }
        Ty::LoftSections => {
            let mut out = vec![];
            for sec in items(v)? {
                let mut o = sec.as_object().cloned().ok_or_else(|| {
                    inv(format!("{what}: each section is an object {{profile, origin, normal?, up?}}"))
                })?;
                let profile = o.get("profile").ok_or_else(|| inv(format!("{what}: each section needs `profile`")))?;
                let id = feature_ref(list, profile, &what)?;
                o.insert("profile".into(), id);
                out.push(Value::Object(o));
            }
            Value::Array(out)
        }
        Ty::ContourSegs => {
            let mut out = vec![];
            for seg in items(v)? {
                let o = seg.as_object().ok_or_else(|| {
                    inv(format!(
                        "{what}: each segment must be an object (`{{\"Line\": ...}}` or `{{\"kind\": \"Line\", ...}}`)"
                    ))
                })?;
                if let Some(kind_val) = o.get("kind") {
                    let kind_str =
                        kind_val.as_str().ok_or_else(|| inv(format!("{what}: segment `kind` must be a string")))?;
                    let mut body = o.clone();
                    body.remove("kind");
                    let mut wrapped = Map::new();
                    wrapped.insert(kind_str.to_string(), Value::Object(body));
                    out.push(Value::Object(wrapped));
                } else {
                    out.push(seg.clone());
                }
            }
            Value::Array(out)
        }
        Ty::Box3 => {
            let corners = items(v)?;
            if corners.len() != 2 {
                return Err(inv(format!("{what}: box must have 2 corner points [min, max]")));
            }
            let promote = |pt: &Value| -> GeomResult<Value> {
                let arr = pt.as_array().ok_or_else(|| inv(format!("{what}: box corner must be a point array")))?;
                if arr.len() == 2 && list.dim == 2 {
                    Ok(json!([arr[0], 0.0, arr[1]]))
                } else if arr.len() == 3 {
                    Ok(pt.clone())
                } else if arr.len() == 2 {
                    Ok(json!([arr[0], 0.0, arr[1]]))
                } else {
                    Err(inv(format!("{what}: box corner must have 2 (in 2D) or 3 coordinates")))
                }
            };
            json!([promote(&corners[0])?, promote(&corners[1])?])
        }
        Ty::Exprs(3) if kind == "Pml" && f.name == "center" => {
            if let Some(arr) = v.as_array() {
                if arr.len() == 2 {
                    json!([arr[0], 0.0, arr[1]])
                } else {
                    v.clone()
                }
            } else {
                v.clone()
            }
        }
        _ => v.clone(),
    })
}

/// Builds the operation `kind` from the arguments of a tool call. Features are named by name (or id), selectors are text; optional
/// fields take their defaults; unknown or missing fields are reported with the names the operation has. The result is checked by serde,
/// which is the same reader that loads a saved feature list.
pub fn build_op(list: &FeatureList, kind: &str, args: &Value) -> GeomResult<Op> {
    let d = find(kind).ok_or_else(|| {
        inv(format!(
            "there is no operation '{kind}' (they are: {})",
            all().iter().map(|d| d.kind).collect::<Vec<_>>().join(", ")
        ))
    })?;
    let empty = Map::new();
    let given = match args {
        Value::Null => &empty,
        Value::Object(m) => m,
        other => return Err(inv(format!("the arguments of {kind} must be an object, not {other}"))),
    };
    for k in given.keys() {
        if !d.fields.iter().any(|f| f.name == k) {
            return Err(inv(format!(
                "{kind} has no field '{k}' (it has: {})",
                d.fields.iter().map(|f| f.name).collect::<Vec<_>>().join(", ")
            )));
        }
    }
    let mut out = Map::new();
    for f in &d.fields {
        match given.get(f.name) {
            Some(v) if !(v.is_null() && !f.required) => {
                out.insert(f.name.into(), convert(list, f, v, kind)?);
            }
            _ if f.required => {
                return Err(inv(format!("{kind} needs `{}`: {}", f.name, f.doc)));
            }
            _ => {
                out.insert(f.name.into(), f.default.clone());
            }
        }
    }
    if kind == "Pml" {
        let has_window = out.get("window").is_some_and(|w| !w.is_null());
        let mode_given = given.get("mode").is_some_and(|m| !m.is_null());
        if !has_window && !mode_given {
            out.insert("mode".into(), json!("Outward"));
        }
        let is_inward = out.get("mode").and_then(Value::as_str).is_some_and(|m| m.eq_ignore_ascii_case("inward"));
        if is_inward && !has_window {
            return Err(inv(
                "Pml needs `window` when `mode` is \"Inward\" (or omit `window` / set `mode: \"Outward\"` for exterior absorbing layers)"
                    .into(),
            ));
        }
    }
    let mut tagged = Map::new();
    tagged.insert(kind.into(), Value::Object(out));
    serde_json::from_value::<Op>(Value::Object(tagged)).map_err(|e| inv(format!("{kind}: {e}")))
}

/// The arguments of an existing operation in the form `build_op` takes (features by name, selectors as text): what an editing tool shows
/// and what `update_feature` merges into.
pub fn args_of(list: &FeatureList, op: &Op) -> Value {
    let kind = kind_of(op);
    let d = find(kind).expect("every kind has a descriptor");
    let v = serde_json::to_value(op).expect("an Op serialises");
    let mut fields = v.get(kind).and_then(Value::as_object).cloned().unwrap_or_default();
    let name_of = |id: &Value| -> Value {
        id.as_u64().and_then(|i| list.feature(i as u32)).map(|f| json!(f.name)).unwrap_or_else(|| id.clone())
    };
    for f in &d.fields {
        let Some(val) = fields.get(f.name).cloned() else { continue };
        let nv = match f.ty {
            Ty::Feature => name_of(&val),
            Ty::Features => Value::Array(val.as_array().into_iter().flatten().map(&name_of).collect()),
            Ty::Selector | Ty::OptSelector => {
                if val.is_null() {
                    Value::Null
                } else {
                    serde_json::from_value::<Selector>(val.clone()).map(|s| json!(s.to_string())).unwrap_or(val)
                }
            }
            Ty::Regions => Value::Array(
                val.as_array()
                    .into_iter()
                    .flatten()
                    .map(|r| {
                        let mut r = r.clone();
                        if let Some(i) = r.get("input").cloned() {
                            r["input"] = name_of(&i);
                        }
                        r
                    })
                    .collect(),
            ),
            Ty::Pins => Value::Array(
                val.as_array()
                    .into_iter()
                    .flatten()
                    .map(|p| {
                        let mut p = p.clone();
                        if let Some(s) = p.get("sel").cloned().and_then(|s| serde_json::from_value::<Selector>(s).ok())
                        {
                            p["sel"] = json!(s.to_string());
                        }
                        p
                    })
                    .collect(),
            ),
            Ty::LoftSections => Value::Array(
                val.as_array()
                    .into_iter()
                    .flatten()
                    .map(|sec| {
                        let mut s = sec.clone();
                        if let Some(p) = s.get("profile").cloned() {
                            s["profile"] = name_of(&p);
                        }
                        s
                    })
                    .collect(),
            ),
            _ => val,
        };
        fields.insert(f.name.into(), nv);
    }
    Value::Object(fields)
}
