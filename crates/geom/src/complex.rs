// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The evaluated region complex of a 2D model: regions (planar faces, possibly with holes), the edges that separate them
//! (each used by exactly two region sides, one of which may be the void), vertices, and the closed boundary loops of every
//! region. Areas, lengths and the self-checks are analytic (Green's theorem on the exact curves).
//!
//! Orientation convention: an edge runs along the canonical direction of its curve; `left` is the region on the left of that
//! direction, `right` the region on the right, and the edge normal points from `left` to `right` (the first listed region to
//! the second). `None` is the void (outside, or a removed hole).

use crate::bvh::{AabbBvh3, Bbox3};
use crate::curve::Curve;
use crate::curve3::{Circle3, CreaseGeom, Ellipse3, Line3};
use crate::math::*;
use crate::model::{FeatureId, RegionKind};
use crate::surface3::{
    Cone3, CreaseId, Cylinder3, Extrude3, ExtrudeWall2d, FaceId, Plane3, Sphere3, SurfHit3, Surface3, SurfaceId,
    TaggedPlc, Torus3,
};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::Arc;

/// One origin of an edge: the feature (and pattern instance) whose boundary piece `role` produced it.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, serde::Serialize, serde::Deserialize)]
pub struct Prov {
    pub feature: FeatureId,
    pub instance: String,
    pub role: String,
}

impl Prov {
    pub fn name(&self) -> String {
        format!("{}.{}", self.instance, self.role)
    }
}

#[derive(Clone, Debug)]
pub struct Region {
    pub name: String,
    pub kind: RegionKind,
    pub feature: FeatureId,
    pub pinned_id: Option<i32>,
    /// index of the region in the scene (before empty generated regions were dropped)
    pub scene_index: usize,
    /// area
    pub measure: f64,
    pub bbox: Aabb,
    /// loops bounding this region (outer boundaries have positive area, holes negative)
    pub loops: Vec<u32>,
    pub parent: Option<u32>,
}

#[derive(Clone, Debug)]
pub struct Edge {
    pub name: String,
    pub curve: u32,
    pub t0: f64,
    pub t1: f64,
    pub v0: u32,
    pub v1: u32,
    pub left: Option<u32>,
    pub right: Option<u32>,
    pub prov: Vec<Prov>,
    /// primitives (scene indices) whose boundary pieces make up this edge
    pub owner_prims: Vec<u32>,
    pub length: f64,
    pub bbox: Aabb,
}

impl Edge {
    /// True when this 2D edge fragment comes from a zero-thickness 2D `Op::Sheet` feature.
    pub fn is_sheet(&self) -> bool {
        self.prov.iter().any(|p| p.role == "sheet")
    }

    /// True when this 2D edge fragment was created or tagged by an `Op::Imprint`.
    pub fn is_imprint(&self) -> bool {
        self.prov.iter().any(|p| p.role == "imprint" || p.role.starts_with("imprint:"))
    }
}

/// A 3D face fragment of a prismatic model.
#[derive(Clone, Debug)]
pub enum FaceGeom {
    /// a 2D overlay edge swept over `[z0, z1]`
    Lateral { edge: u32, z0: f64, z1: f64 },
    /// a cell of the overlay at height `z`
    Cap { cell: u32, z: f64 },
    /// a closed curved surface (sphere, torus) without edges, from a `Body`
    Quadric(crate::prim::Body),
    /// a cell of a plane of a polyhedral model: `plane` indexes `Complex::planar`, `cell` a region of that plane's 2D complex
    Planar { plane: u32, cell: u32 },
}

#[derive(Clone, Debug)]
pub struct Face {
    pub name: String,
    pub geom: FaceGeom,
    /// the normal points from `first` to `second` (lateral: left to right of the swept edge; caps: below to above)
    pub first: Option<u32>,
    pub second: Option<u32>,
    pub prov: Vec<Prov>,
    pub area: f64,
    pub bbox: Aabb,
}

/// A plane of a polyhedral model with the 2D complex of the cells on it (coordinates `(u, v)` from the origin `o`).
#[derive(Clone, Debug)]
pub struct PlaneData {
    pub n: V3,
    pub d: f64,
    pub o: V3,
    pub u: V3,
    pub v: V3,
    pub cx: Complex,
}

/// Where a 3D edge lies: a vertical run above an overlay vertex, or an overlay edge at a level.
#[derive(Clone, Debug)]
pub enum EdgeGeom {
    Vertical {
        vertex: u32,
        z0: f64,
        z1: f64,
    },
    Horizontal {
        edge: u32,
        z: f64,
    },
    /// a full circle in a plane perpendicular to the sweep axis (the rim of a cone), internal frame
    Circle {
        c: V3,
        r: f64,
    },
    /// a straight segment between two points (polyhedral models)
    Segment {
        a: V3,
        b: V3,
    },
}

/// A 3D edge: shared by two or more face fragments (three or more at a junction of regions).
#[derive(Clone, Debug)]
pub struct Edge3 {
    pub name: String,
    pub geom: EdgeGeom,
    pub v0: u32,
    pub v1: u32,
    /// the faces that meet along the edge, ascending
    pub faces: Vec<u32>,
    pub length: f64,
    pub bbox: Aabb,
}

impl Face {
    /// Clamps a fraction to `[0, 1]`.
    pub fn u_clamp(&self, u: f64) -> f64 {
        u.clamp(0.0, 1.0)
    }

    /// True when this face fragment comes from a 2D `Op::Sheet` feature (zero-thickness sheet or thick-sheet cap/sidewall).
    pub fn is_sheet(&self) -> bool {
        self.prov.iter().any(|p| p.role == "sheet")
    }

    /// True when this face fragment was created or tagged by an `Op::Imprint`.
    pub fn is_imprint(&self) -> bool {
        self.prov.iter().any(|p| p.role == "imprint" || p.role.starts_with("imprint:"))
    }

    /// True when this face fragment bounds the interior cavity of a finite-thickness `Op::Sheet` conductor (`[z_s, z_s + t_m]`).
    pub fn is_conductor_cavity(&self) -> bool {
        self.is_sheet() && (self.first.is_none() != self.second.is_none())
    }
}

#[derive(Clone, Debug)]
pub struct Vertex {
    pub p: V3,
    pub name: String,
    pub edges: Vec<u32>,
}

#[derive(Clone, Debug)]
pub struct Loop {
    pub region: u32,
    /// `(edge, forward)`; the region is on the left of the travel direction
    pub edges: Vec<(u32, bool)>,
    /// signed area enclosed (negative for holes)
    pub area: f64,
    /// for a hole: index of the enclosing outer loop
    pub outer: Option<u32>,
}

/// Type alias for the 2D evaluated complex (zero-friction compatibility with existing 2D callers).
pub type Complex2 = Complex;

/// A 3D volumetric region bounded by closed orientable [`Shell`]s (and optional sheet shells).
#[derive(Clone, Debug)]
pub struct Region3 {
    pub name: String,
    pub kind: RegionKind,
    pub feature: FeatureId,
    pub pinned_id: Option<i32>,
    pub scene_index: usize,
    pub volume: f64,
    pub bbox: Aabb,
    pub shells: Vec<u32>,
    pub parent: Option<u32>,
}

/// A connected boundary shell of a 3D [`Region3`]: oriented `(face_index, forward)` pairs where `forward == true`
/// means the face normal points outward from `region`.
#[derive(Clone, Debug)]
pub struct Shell {
    pub region: u32,
    pub faces: Vec<(u32, bool)>,
    pub is_outer: bool,
    pub is_sheet: bool,
}

/// A directed reference to a 3D face fragment.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct OrientedFace {
    pub face: FaceId,
    pub forward: bool,
}

/// A closed loop of 3D crease edges bounding a face fragment (`is_outer` distinguishes the exterior boundary from holes).
#[derive(Clone, Debug)]
pub struct Loop3 {
    pub face: FaceId,
    pub edges: Vec<(CreaseId, bool)>,
    pub is_outer: bool,
}

/// Pure 3D B-rep cell complex carrying analytic [`Surface3`] carriers, [`CreaseGeom`] curves,
/// shells, face edge loops, optional [`TaggedPlc`], and 3D AABB BVHs over faces and crease edges.
#[derive(Clone, Debug, Default)]
pub struct Complex3 {
    pub tol: f64,
    pub regions: Vec<Region3>,
    pub faces: Vec<Face>,
    pub edges3: Vec<Edge3>,
    pub vertices: Vec<Vertex>,
    pub surfaces: Vec<Arc<dyn Surface3>>,
    pub face_surface: Vec<Option<SurfaceId>>,
    pub creases: Vec<CreaseGeom>,
    pub shells: Vec<Shell>,
    pub loops3: Vec<Loop3>,
    pub tagged_plc: Option<TaggedPlc>,
    pub face_bvh: AabbBvh3,
    pub crease_bvh: AabbBvh3,
    pub layer_stack: Option<Box<crate::stack::LayerStack>>,
    pub axis: usize,
    pub sheet_thickness_m: BTreeMap<String, f64>,
    pub sheet_etch_depth_m: BTreeMap<String, f64>,
}

impl Complex3 {
    /// Returns the analytic [`Surface3`] attached to `face`, if any.
    pub fn surface_of(&self, face: u32) -> Option<&Arc<dyn Surface3>> {
        let sid = (*self.face_surface.get(face as usize)?)?;
        self.surfaces.get(sid.0 as usize)
    }

    /// Returns the exact 3D [`CreaseGeom`] attached to crease edge `i`, if any.
    pub fn crease(&self, i: u32) -> Option<&CreaseGeom> {
        self.creases.get(i as usize)
    }

    /// Rebuilds [`Self::face_bvh`] and [`Self::crease_bvh`] from the stored world-frame bounding boxes.
    pub fn rebuild_bvh(&mut self) {
        self.face_bvh = AabbBvh3::build(self.faces.iter().map(|f| Bbox3::from_aabb(&f.bbox)).collect());
        self.crease_bvh = AabbBvh3::build(self.edges3.iter().map(|e| Bbox3::from_aabb(&e.bbox)).collect());
    }
}

#[derive(Clone, Debug, Default)]
pub struct Complex {
    pub dim: u8,
    pub tol: f64,
    /// point about which area integrals are taken (centre of the model)
    pub origin: V2,
    pub curves: Vec<Curve>,
    pub regions: Vec<Region>,
    pub edges: Vec<Edge>,
    pub vertices: Vec<Vertex>,
    pub loops: Vec<Loop>,
    /// scene region index -> final region id (`None` for holes and for dropped empty generated regions)
    pub scene_to_region: Vec<Option<u32>>,
    /// 3D only: named face fragments, and the layer stack they were derived from
    pub faces: Vec<Face>,
    /// 3D only: crease edges between face fragments (see `topo3.rs`); `vertices` holds their end points
    pub edges3: Vec<Edge3>,
    /// polyhedral models: the planes that carry faces, each with the 2D complex of its cells
    pub planar: Vec<PlaneData>,
    /// The sweep axis (0, 1, 2) of a 3D stack model, or the out-of-plane axis (y) of a 2D model. Overlay, layers and body data are
    /// stored in the sweep frame of `scene::axis_perm` (profile plane first, sweep axis last); everything the API returns is in world coordinates
    /// (`wv` / `iv` convert). A 2D model's world frame is the wafer cross-section: `(x, 0, z)`, with the curves themselves
    /// parametrised in `(x, z)`.
    pub axis: usize,
    pub stack: Option<Box<crate::stack::LayerStack>>,
    /// Flat 2D AABB BVH over regions, loops, and edges in the 2D curve `(u, v)` frame.
    pub bvh: crate::bvh::ComplexBvh,
    /// Optional pure-3D B-rep view carrying analytic [`Surface3`] carriers, shells, crease loops,
    /// and 3D AABB BVHs (`face_bvh`, `crease_bvh`). Defaults to `None`; populate via [`Self::sync_complex3`].
    pub complex3: Option<Box<Complex3>>,
}

pub fn curve_kind(c: &Curve) -> &'static str {
    match c {
        Curve::Line { .. } => "line",
        Curve::Circle { .. } => "circle",
        Curve::Ellipse { .. } => "ellipse",
        Curve::QuadraticBezier { .. } => "quadratic_bezier",
        Curve::CubicBezier { .. } => "cubic_bezier",
    }
}

impl Complex {
    pub fn curve_of(&self, e: u32) -> (&Curve, f64, f64) {
        let ed = &self.edges[e as usize];
        (&self.curves[ed.curve as usize], ed.t0, ed.t1)
    }

    pub fn edge_point(&self, e: u32, t: f64) -> V3 {
        to3(self.curve_of(e).0.eval(t))
    }

    /// Exact closest point of edge `e` (the arc between its end points, not the whole curve) to `p`, with its parameter
    /// (unwrapped into `[t0, t1]`). Stable at periodic seams: parameters are taken relative to `t0`.
    pub fn edge_closest(&self, e: u32, p: V2) -> (f64, V2) {
        let (c, t0, t1) = self.curve_of(e);
        let (t, q) = c.closest(p);
        if c.in_range(t, t0, t1, 1e-12) {
            let u = c.param_in(t, t0).min(t1);
            return (u, if u == t { q } else { c.eval(u) });
        }
        let (a, b) = (c.eval(t0), c.eval(t1));
        if dist2(p, a) <= dist2(p, b) {
            (t0, a)
        } else {
            (t1, b)
        }
    }

    pub fn project_edge(&self, e: u32, p: V2) -> V2 {
        self.edge_closest(e, p).1
    }

    /// Unit normal at parameter `t` pointing from the left region to the right region.
    pub fn edge_normal(&self, e: u32, t: f64) -> V2 {
        let tg = self.curve_of(e).0.tangent(t);
        [tg[1], -tg[0]]
    }

    /// Outward normal for boundary edges (towards the void), the left-to-right normal for interfaces.
    pub fn outward_normal(&self, e: u32, t: f64) -> V2 {
        let n = self.edge_normal(e, t);
        match self.edges[e as usize].left {
            None => mul2(n, -1.0),
            Some(_) => n,
        }
    }

    /// Internal-frame vector to world coordinates.
    pub fn wv(&self, v: V3) -> V3 {
        let p = crate::scene::axis_perm(self.axis);
        let mut o = [0.0; 3];
        for i in 0..3 {
            o[p[i]] = v[i];
        }
        o
    }
    /// World vector to the internal frame.
    pub fn iv(&self, v: V3) -> V3 {
        let p = crate::scene::axis_perm(self.axis);
        [v[p[0]], v[p[1]], v[p[2]]]
    }
    /// True when the complex contains at least one sheet boundary (2D edge or 3D face).
    pub fn has_sheets(&self) -> bool {
        if self.dim == 2 {
            self.edges.iter().any(Edge::is_sheet)
        } else {
            self.faces.iter().any(|f| f.is_sheet())
        }
    }
    /// Sorted, deduplicated names of all sheet features present in the complex.
    pub fn sheet_names(&self) -> Vec<String> {
        let mut v: Vec<String> = if self.dim == 2 {
            self.edges.iter().filter(|e| e.is_sheet()).map(|e| e.name.clone()).collect()
        } else {
            self.faces.iter().filter(|f| f.is_sheet()).map(|f| f.name.clone()).collect()
        };
        v.sort();
        v.dedup();
        v
    }
    /// True when facet `i` (edge in 2D, face in 3D) comes from an `Op::Sheet` feature.
    pub fn facet_is_sheet(&self, i: u32) -> bool {
        if self.dim == 2 {
            self.edges.get(i as usize).is_some_and(Edge::is_sheet)
        } else {
            self.faces.get(i as usize).is_some_and(Face::is_sheet)
        }
    }
    /// 3D edge indices (`edges3`) forming the exterior 1D perimeter of `<sheet>`'s union of cap cells
    /// at its horizontal cap plane(s) (excluding internal fragment seams shared by two cap cells of the same sheet).
    pub fn sheet_perimeter_edges(&self, sheet: &str) -> Vec<u32> {
        if self.dim != 3 {
            return vec![];
        }
        if self.stack.is_none() {
            return (0..self.edges3.len() as u32)
                .filter(|&ei| {
                    let e = &self.edges3[ei as usize];
                    e.faces
                        .iter()
                        .filter(|&&fi| {
                            let f = &self.faces[fi as usize];
                            f.is_sheet() && f.name == sheet
                        })
                        .count()
                        == 1
                })
                .collect();
        }
        (0..self.edges3.len() as u32)
            .filter(|&ei| {
                let e = &self.edges3[ei as usize];
                matches!(e.geom, EdgeGeom::Horizontal { .. })
                    && e.faces
                        .iter()
                        .filter(|&&fi| {
                            let f = &self.faces[fi as usize];
                            f.is_sheet() && matches!(f.geom, FaceGeom::Cap { .. }) && f.name == sheet
                        })
                        .count()
                        == 1
            })
            .collect()
    }
    /// Physical metal film thickness `t_m` (m) of a 3D `Op::Sheet` feature by name, if present.
    pub fn sheet_thickness(&self, sheet: &str) -> Option<f64> {
        if let Some(st) = &self.stack {
            return st.sheet_thickness_m.get(sheet).copied();
        }
        self.complex3.as_ref()?.sheet_thickness_m.get(sheet).copied()
    }
    /// Substrate over-etch trench depth `t_e` (m) of a 3D `Op::Sheet` feature by name, if present.
    pub fn sheet_etch_depth(&self, sheet: &str) -> Option<f64> {
        if let Some(st) = &self.stack {
            return st.sheet_etch_depth_m.get(sheet).copied();
        }
        self.complex3.as_ref()?.sheet_etch_depth_m.get(sheet).copied()
    }
    /// Map of sheet name -> metal film thickness `t_m` (m) on a 3D complex.
    pub fn sheet_thickness_m(&self) -> std::collections::BTreeMap<String, f64> {
        if let Some(st) = &self.stack {
            return st.sheet_thickness_m.clone();
        }
        self.complex3.as_ref().map_or_else(Default::default, |c| c.sheet_thickness_m.clone())
    }
    /// Map of sheet name -> substrate over-etch trench depth `t_e` (m) on a 3D complex.
    pub fn sheet_etch_depth_m(&self) -> std::collections::BTreeMap<String, f64> {
        if let Some(st) = &self.stack {
            return st.sheet_etch_depth_m.clone();
        }
        self.complex3.as_ref().map_or_else(Default::default, |c| c.sheet_etch_depth_m.clone())
    }
    /// True when 3D facet `i` bounds an interior finite-thickness `Op::Sheet` conductor cavity (`[z_s, z_s + t_m]`).
    pub fn facet_is_conductor_cavity(&self, i: u32) -> bool {
        self.dim == 3 && self.faces.get(i as usize).is_some_and(Face::is_conductor_cavity)
    }
    /// Converts the stored boxes and points of a freshly built stack complex to world coordinates and records the axis.
    pub(crate) fn set_world_frame(&mut self, axis: usize) {
        self.axis = axis;
        let conv = |c: &Complex, b: Aabb| {
            if b.is_empty() {
                b
            } else {
                let (lo, hi) = (c.wv(b.lo), c.wv(b.hi));
                Aabb {
                    lo: [lo[0].min(hi[0]), lo[1].min(hi[1]), lo[2].min(hi[2])],
                    hi: [lo[0].max(hi[0]), lo[1].max(hi[1]), lo[2].max(hi[2])],
                }
            }
        };
        let me = self.clone();
        self.regions.iter_mut().for_each(|r| r.bbox = conv(&me, r.bbox));
        self.faces.iter_mut().for_each(|f| f.bbox = conv(&me, f.bbox));
        self.edges3.iter_mut().for_each(|e| e.bbox = conv(&me, e.bbox));
        self.edges.iter_mut().for_each(|e| e.bbox = conv(&me, e.bbox));
        self.vertices.iter_mut().for_each(|v| v.p = me.wv(v.p));
        self.rebuild_bvh();
    }

    /// Builds or rebuilds the 2D curve-frame `(u, v)` AABB BVH over `edges`, `loops`, and `regions`.
    pub fn rebuild_bvh(&mut self) {
        if self.edges.is_empty() && self.regions.is_empty() {
            self.bvh = crate::bvh::ComplexBvh::default();
            return;
        }
        let to_uv = |c: &Complex, b: Aabb| -> crate::bvh::Bbox2 {
            if b.is_empty() {
                crate::bvh::Bbox2::EMPTY
            } else {
                let (lo, hi) = (c.iv(b.lo), c.iv(b.hi));
                crate::bvh::Bbox2::new([lo[0], lo[1]], [hi[0], hi[1]])
            }
        };
        let edge_boxes: Vec<crate::bvh::Bbox2> = self.edges.iter().map(|e| to_uv(self, e.bbox)).collect();
        let mut loop_boxes: Vec<crate::bvh::Bbox2> = Vec::with_capacity(self.loops.len());
        let mut loop_edge_bvhs: Vec<Option<crate::bvh::AabbBvh2>> = Vec::with_capacity(self.loops.len());
        for l in &self.loops {
            let mut lb = crate::bvh::Bbox2::EMPTY;
            for &(e, _) in &l.edges {
                lb = lb.union(&edge_boxes[e as usize]);
            }
            loop_boxes.push(lb);
            if l.edges.len() >= 32 {
                let local_boxes: Vec<crate::bvh::Bbox2> =
                    l.edges.iter().map(|&(e, _)| edge_boxes[e as usize]).collect();
                loop_edge_bvhs.push(Some(crate::bvh::AabbBvh2::build(local_boxes)));
            } else {
                loop_edge_bvhs.push(None);
            }
        }
        let region_boxes: Vec<crate::bvh::Bbox2> = self
            .regions
            .iter()
            .map(|r| {
                if !self.loops.is_empty() {
                    let mut rb = crate::bvh::Bbox2::EMPTY;
                    for &l in &r.loops {
                        if self.loops[l as usize].area > 0.0 {
                            rb = rb.union(&loop_boxes[l as usize]);
                        }
                    }
                    if !rb.is_empty() {
                        return rb;
                    }
                }
                to_uv(self, r.bbox)
            })
            .collect();
        self.bvh = crate::bvh::ComplexBvh {
            regions: crate::bvh::AabbBvh2::build(region_boxes),
            loops: crate::bvh::AabbBvh2::build(loop_boxes),
            edges: crate::bvh::AabbBvh2::build(edge_boxes),
            loop_edge_bvhs,
        };
    }

    /// Constructs the world-frame right-handed [`Pose3`] aligned with this complex's sweep axis
    /// at internal-frame origin `origin_int`.
    fn sweep_axis_pose(&self, origin_int: V3) -> Pose3 {
        let e0 = self.wv([1.0, 0.0, 0.0]);
        let e2 = self.wv([0.0, 0.0, 1.0]);
        let e1 = cross3(e2, e0);
        Pose3 { origin: self.wv(origin_int), axes: [e0, e1, e2], scale: 1.0 }
    }

    /// Constructs the world-frame analytic [`Surface3`] carrier for 3D face `fi`, if representable.
    pub fn build_face_surface(&self, fi: usize) -> Option<Arc<dyn Surface3>> {
        if self.dim != 3 {
            return None;
        }
        let f = self.faces.get(fi)?;
        match f.geom {
            FaceGeom::Planar { plane, .. } => {
                let pd = self.planar.get(plane as usize)?;
                let o_w = self.wv(pd.o);
                let n_w = unit3(self.wv(pd.n));
                let u_w = unit3(self.wv(pd.u));
                let v_w = unit3(cross3(n_w, u_w));
                Some(Arc::new(Plane3::from_frame(o_w, u_w, v_w, n_w)))
            }
            FaceGeom::Cap { z, .. } => {
                let o_w = self.wv([self.origin[0], self.origin[1], z]);
                let n_w = self.wv([0.0, 0.0, 1.0]);
                let u_w = self.wv([1.0, 0.0, 0.0]);
                let v_w = cross3(n_w, u_w);
                Some(Arc::new(Plane3::from_frame(o_w, u_w, v_w, n_w)))
            }
            FaceGeom::Lateral { edge, z0, z1 } => {
                let ov = &self.stack.as_ref()?.overlay;
                let ed = ov.edges.get(edge as usize)?;
                let curve = ov.curves.get(ed.curve as usize)?;
                match *curve {
                    Curve::Line { o, d } => {
                        let o_w = self.wv([o[0], o[1], z0]);
                        let n_w = unit3(self.wv([d[1], -d[0], 0.0]));
                        let u_w = unit3(self.wv([d[0], d[1], 0.0]));
                        let v_w = cross3(n_w, u_w);
                        Some(Arc::new(Plane3::from_frame(o_w, u_w, v_w, n_w)))
                    }
                    Curve::Circle { c, r } => {
                        let pose = self.sweep_axis_pose([c[0], c[1], 0.0]);
                        Some(Arc::new(Cylinder3::circular(pose, r, z0, z1, false)))
                    }
                    Curve::Ellipse { c, a, b, phi } => {
                        let (sp, cp) = phi.sin_cos();
                        let e0 = unit3(self.wv([cp, sp, 0.0]));
                        let e2 = self.wv([0.0, 0.0, 1.0]);
                        let e1 = cross3(e2, e0);
                        let pose = Pose3 { origin: self.wv([c[0], c[1], 0.0]), axes: [e0, e1, e2], scale: 1.0 };
                        Some(Arc::new(Cylinder3::elliptic(pose, a, b, z0, z1, false)))
                    }
                    Curve::QuadraticBezier { p0, p1, p2 } => {
                        let pose = self.sweep_axis_pose([0.0; 3]);
                        let flip_y = crate::scene::axis_handedness(self.axis) < 0.0;
                        let map_pt = |q: V2| if flip_y { [q[0], -q[1]] } else { q };
                        let wall = ExtrudeWall2d::Quad2 { p: [map_pt(p0), map_pt(p1), map_pt(p2)] };
                        Some(Arc::new(Extrude3::new(pose, wall, z0, z1, 0.0, flip_y)))
                    }
                    Curve::CubicBezier { p0, p1, p2, p3 } => {
                        let pose = self.sweep_axis_pose([0.0; 3]);
                        let flip_y = crate::scene::axis_handedness(self.axis) < 0.0;
                        let map_pt = |q: V2| if flip_y { [q[0], -q[1]] } else { q };
                        let wall = ExtrudeWall2d::Cubic2 { p: [map_pt(p0), map_pt(p1), map_pt(p2), map_pt(p3)] };
                        Some(Arc::new(Extrude3::new(pose, wall, z0, z1, 0.0, flip_y)))
                    }
                }
            }
            FaceGeom::Quadric(b) => match b {
                crate::prim::Body::Sphere { c, r } => Some(Arc::new(Sphere3::new(self.wv(c), r, false))),
                crate::prim::Body::Torus { c, big, small } => {
                    Some(Arc::new(Torus3::new(self.sweep_axis_pose(c), big, small, false)))
                }
                crate::prim::Body::Cone { c, r0, r1, h } => {
                    Some(Arc::new(Cone3::new(self.sweep_axis_pose(c), r0, r1, h, false)))
                }
                crate::prim::Body::ConeSide { c, r0, r1, h, flip } => {
                    Some(Arc::new(Cone3::new(self.sweep_axis_pose(c), r0, r1, h, flip)))
                }
                crate::prim::Body::CylSide { c, r, h, inward } => {
                    Some(Arc::new(Cylinder3::circular(self.sweep_axis_pose(c), r, 0.0, h, inward)))
                }
                crate::prim::Body::Disk { c, up, .. } | crate::prim::Body::Annulus { c, up, .. } => {
                    let n_w = self.wv([0.0, 0.0, if up { 1.0 } else { -1.0 }]);
                    Some(Arc::new(Plane3::new(self.wv(c), n_w)))
                }
            },
        }
    }

    /// Constructs the world-frame exact 3D [`CreaseGeom`] carrier for 3D edge `ei`, if representable.
    pub fn build_edge3_crease(&self, ei: usize) -> Option<CreaseGeom> {
        if self.dim != 3 {
            return None;
        }
        let e = self.edges3.get(ei)?;
        match e.geom {
            EdgeGeom::Segment { a, b } => {
                let pa = self.wv(a);
                let pb = self.wv(b);
                let d = sub3(pb, pa);
                let len = norm3(d);
                Some(CreaseGeom::Analytic { curve: Arc::new(Line3::new(pa, d)), t0: 0.0, t1: len })
            }
            EdgeGeom::Vertical { vertex, z0, z1 } => {
                let vx = self.stack.as_ref()?.overlay.vertices.get(vertex as usize)?;
                let pa = self.wv([vx.p[0], vx.p[1], z0]);
                let pb = self.wv([vx.p[0], vx.p[1], z1]);
                let d = sub3(pb, pa);
                let len = norm3(d);
                Some(CreaseGeom::Analytic { curve: Arc::new(Line3::new(pa, d)), t0: 0.0, t1: len })
            }
            EdgeGeom::Circle { c, r } => {
                let cw = self.wv(c);
                let u = self.wv([1.0, 0.0, 0.0]);
                let v = self.wv([0.0, 1.0, 0.0]);
                Some(CreaseGeom::Analytic { curve: Arc::new(Circle3::new(cw, u, v, r)), t0: 0.0, t1: TAU })
            }
            EdgeGeom::Horizontal { edge, z } => {
                let ov = &self.stack.as_ref()?.overlay;
                let ed = ov.edges.get(edge as usize)?;
                let curve = ov.curves.get(ed.curve as usize)?;
                match *curve {
                    Curve::Line { .. } => {
                        let qa = curve.eval(ed.t0);
                        let qb = curve.eval(ed.t1);
                        let pa = self.wv([qa[0], qa[1], z]);
                        let pb = self.wv([qb[0], qb[1], z]);
                        let d = sub3(pb, pa);
                        let len = norm3(d);
                        Some(CreaseGeom::Analytic { curve: Arc::new(Line3::new(pa, d)), t0: 0.0, t1: len })
                    }
                    Curve::Circle { c, r } => {
                        let cw = self.wv([c[0], c[1], z]);
                        let u = self.wv([1.0, 0.0, 0.0]);
                        let v = self.wv([0.0, 1.0, 0.0]);
                        Some(CreaseGeom::Analytic { curve: Arc::new(Circle3::new(cw, u, v, r)), t0: ed.t0, t1: ed.t1 })
                    }
                    Curve::Ellipse { c, a, b, phi } => {
                        let (sp, cp) = phi.sin_cos();
                        let cw = self.wv([c[0], c[1], z]);
                        let u = unit3(self.wv([cp, sp, 0.0]));
                        let v = unit3(self.wv([-sp, cp, 0.0]));
                        Some(CreaseGeom::Analytic {
                            curve: Arc::new(Ellipse3 { center: cw, u, v, a, b }),
                            t0: ed.t0,
                            t1: ed.t1,
                        })
                    }
                    Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. } => {
                        let pts: Vec<V3> = (0..=64)
                            .map(|k| {
                                let t = ed.t0 + (ed.t1 - ed.t0) * (k as f64) / 64.0;
                                let q = curve.eval(t);
                                self.wv([q[0], q[1], z])
                            })
                            .collect();
                        Some(CreaseGeom::Polyline(pts))
                    }
                }
            }
        }
    }

    /// Populates world-frame [`CreaseGeom`] carriers aligned 1-to-1 with `self.edges3`.
    pub fn build_creases3(&self) -> Vec<CreaseGeom> {
        (0..self.edges3.len())
            .map(|ei| {
                self.build_edge3_crease(ei).unwrap_or_else(|| {
                    let e = &self.edges3[ei];
                    let pa = self.vertices.get(e.v0 as usize).map_or([0.0; 3], |v| v.p);
                    let pb = self.vertices.get(e.v1 as usize).map_or(pa, |v| v.p);
                    CreaseGeom::Polyline(vec![pa, pb])
                })
            })
            .collect()
    }

    /// Populates world-frame [`Surface3`] objects and `face_surface` indices for every 3D face in `self`.
    pub fn build_surfaces3(&self) -> (Vec<Arc<dyn Surface3>>, Vec<Option<SurfaceId>>) {
        let mut surfaces: Vec<Arc<dyn Surface3>> = Vec::with_capacity(self.faces.len());
        let mut face_surface: Vec<Option<SurfaceId>> = Vec::with_capacity(self.faces.len());
        for fi in 0..self.faces.len() {
            if let Some(s) = self.build_face_surface(fi) {
                let sid = SurfaceId(surfaces.len() as u32);
                surfaces.push(s);
                face_surface.push(Some(sid));
            } else {
                face_surface.push(None);
            }
        }
        (surfaces, face_surface)
    }

    /// Builds a pure 3D [`Complex3`] view from this evaluated 3D complex, including analytic [`Surface3`]
    /// carriers, oriented region [`Shell`]s, face crease [`Loop3`]s, and 3D [`AabbBvh3`] spatial indices.
    pub fn build_complex3(&self) -> Complex3 {
        let nf = self.faces.len();
        let nr = self.regions.len();
        let (surfaces, face_surface) = self.build_surfaces3();

        // Build deterministic face-to-face adjacency through shared crease edges.
        let mut face_adj: Vec<BTreeSet<u32>> = vec![BTreeSet::new(); nf];
        let mut face_edges: Vec<Vec<u32>> = vec![Vec::new(); nf];
        for (ei, e) in self.edges3.iter().enumerate() {
            for &fi in &e.faces {
                if (fi as usize) < nf {
                    face_edges[fi as usize].push(ei as u32);
                }
            }
            for (idx_a, &fa) in e.faces.iter().enumerate() {
                if (fa as usize) >= nf {
                    continue;
                }
                for &fb in &e.faces[idx_a + 1..] {
                    if (fb as usize) < nf {
                        face_adj[fa as usize].insert(fb);
                        face_adj[fb as usize].insert(fa);
                    }
                }
            }
        }

        // Extract oriented shells per region.
        let mut shells: Vec<Shell> = Vec::new();
        let mut regions3: Vec<Region3> = Vec::with_capacity(nr);
        for (ri, r) in self.regions.iter().enumerate() {
            let rid = ri as u32;
            let mut vol_faces: BTreeMap<u32, bool> = BTreeMap::new();
            let mut sheet_faces: Vec<(u32, bool)> = Vec::new();
            for (fi, f) in self.faces.iter().enumerate() {
                let fid = fi as u32;
                if f.first == Some(rid) && f.second == Some(rid) {
                    sheet_faces.push((fid, true));
                } else if f.first == Some(rid) {
                    vol_faces.insert(fid, true);
                } else if f.second == Some(rid) {
                    vol_faces.insert(fid, false);
                }
            }

            let mut visited: BTreeSet<u32> = BTreeSet::new();
            let mut comp_shells: Vec<(Vec<(u32, bool)>, f64)> = Vec::new();
            for &start_f in vol_faces.keys() {
                if !visited.insert(start_f) {
                    continue;
                }
                let mut q = VecDeque::new();
                q.push_back(start_f);
                let mut comp: Vec<(u32, bool)> = Vec::new();
                let mut comp_bb = Aabb::EMPTY;
                while let Some(u) = q.pop_front() {
                    let fwd = vol_faces[&u];
                    comp.push((u, fwd));
                    comp_bb = comp_bb.union(&self.faces[u as usize].bbox);
                    for &v in &face_adj[u as usize] {
                        if vol_faces.contains_key(&v) && visited.insert(v) {
                            q.push_back(v);
                        }
                    }
                }
                comp.sort_unstable_by_key(|x| x.0);
                comp_shells.push((comp, comp_bb.diagonal()));
            }

            let outer_idx = comp_shells
                .iter()
                .enumerate()
                .max_by(|a, b| a.1 .1.total_cmp(&b.1 .1).then_with(|| b.0.cmp(&a.0)))
                .map(|(i, _)| i);

            let mut reg_shell_ids: Vec<u32> = Vec::new();
            for (ci, (cfaces, _)) in comp_shells.into_iter().enumerate() {
                let sid = shells.len() as u32;
                shells.push(Shell { region: rid, faces: cfaces, is_outer: Some(ci) == outer_idx, is_sheet: false });
                reg_shell_ids.push(sid);
            }
            if !sheet_faces.is_empty() {
                let sid = shells.len() as u32;
                shells.push(Shell { region: rid, faces: sheet_faces, is_outer: false, is_sheet: true });
                reg_shell_ids.push(sid);
            }

            regions3.push(Region3 {
                name: r.name.clone(),
                kind: r.kind,
                feature: r.feature,
                pinned_id: r.pinned_id,
                scene_index: r.scene_index,
                volume: r.measure,
                bbox: r.bbox,
                shells: reg_shell_ids,
                parent: r.parent,
            });
        }

        // Extract closed crease-edge loops (`Loop3`) per face.
        let mut loops3: Vec<Loop3> = Vec::new();
        for (fi, inc_edges) in face_edges.iter().enumerate() {
            if inc_edges.is_empty() {
                continue;
            }
            let mut v_to_edges: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
            for &ei in inc_edges {
                let e = &self.edges3[ei as usize];
                v_to_edges.entry(e.v0).or_default().push(ei);
                if e.v1 != e.v0 {
                    v_to_edges.entry(e.v1).or_default().push(ei);
                }
            }
            let mut used: BTreeSet<u32> = BTreeSet::new();
            let mut face_loops: Vec<(Vec<(CreaseId, bool)>, f64)> = Vec::new();
            for &start_ei in inc_edges {
                if !used.insert(start_ei) {
                    continue;
                }
                let e0 = &self.edges3[start_ei as usize];
                let mut chain: Vec<(CreaseId, bool)> = vec![(CreaseId(start_ei), true)];
                let mut lbb = e0.bbox;
                if e0.v0 != e0.v1 {
                    let v_start = e0.v0;
                    let mut cur = e0.v1;
                    while cur != v_start {
                        let next_opt =
                            v_to_edges.get(&cur).and_then(|cand| cand.iter().copied().find(|ei| !used.contains(ei)));
                        let Some(next_ei) = next_opt else {
                            break;
                        };
                        used.insert(next_ei);
                        let ne = &self.edges3[next_ei as usize];
                        let fwd = ne.v0 == cur;
                        cur = if fwd { ne.v1 } else { ne.v0 };
                        chain.push((CreaseId(next_ei), fwd));
                        lbb = lbb.union(&ne.bbox);
                    }
                }
                face_loops.push((chain, lbb.diagonal()));
            }
            let outer_l = face_loops
                .iter()
                .enumerate()
                .max_by(|a, b| a.1 .1.total_cmp(&b.1 .1).then_with(|| b.0.cmp(&a.0)))
                .map(|(i, _)| i);
            for (li, (chain, _)) in face_loops.into_iter().enumerate() {
                loops3.push(Loop3 { face: FaceId(fi as u32), edges: chain, is_outer: Some(li) == outer_l });
            }
        }

        let creases = self.build_creases3();
        let face_bvh = AabbBvh3::build(self.faces.iter().map(|f| Bbox3::from_aabb(&f.bbox)).collect());
        let crease_bvh = AabbBvh3::build(self.edges3.iter().map(|e| Bbox3::from_aabb(&e.bbox)).collect());

        Complex3 {
            tol: self.tol,
            regions: regions3,
            faces: self.faces.clone(),
            edges3: self.edges3.clone(),
            vertices: self.vertices.clone(),
            surfaces,
            face_surface,
            creases,
            shells,
            loops3,
            tagged_plc: None,
            face_bvh,
            crease_bvh,
            layer_stack: self.stack.clone(),
            axis: self.axis,
            sheet_thickness_m: self.stack.as_ref().map_or_else(Default::default, |s| s.sheet_thickness_m.clone()),
            sheet_etch_depth_m: self.stack.as_ref().map_or_else(Default::default, |s| s.sheet_etch_depth_m.clone()),
        }
    }

    /// Populates or refreshes [`Self::complex3`] from this 3D complex (clears it for 2D complexes).
    pub fn sync_complex3(&mut self) {
        if self.dim == 3 {
            self.complex3 = Some(Box::new(self.build_complex3()));
        } else {
            self.complex3 = None;
        }
    }

    /// Populates [`Surface3`] carriers and 3D BVHs (`face_bvh`, `crease_bvh`) inside [`Self::complex3`],
    /// creating [`Self::complex3`] first if it is `None`.
    pub fn populate_surface3(&mut self) {
        if self.dim != 3 {
            return;
        }
        if self.complex3.is_none() {
            self.sync_complex3();
            return;
        }
        if self.complex3.as_ref().is_some_and(|c| c.tagged_plc.is_some()) {
            if let Some(cx3) = self.complex3.as_mut() {
                cx3.rebuild_bvh();
            }
            return;
        }
        let (surfaces, face_surface) = self.build_surfaces3();
        let creases = self.build_creases3();
        let face_bvh = AabbBvh3::build(self.faces.iter().map(|f| Bbox3::from_aabb(&f.bbox)).collect());
        let crease_bvh = AabbBvh3::build(self.edges3.iter().map(|e| Bbox3::from_aabb(&e.bbox)).collect());
        if let Some(cx3) = self.complex3.as_mut() {
            cx3.surfaces = surfaces;
            cx3.face_surface = face_surface;
            cx3.creases = creases;
            cx3.face_bvh = face_bvh;
            cx3.crease_bvh = crease_bvh;
        }
    }

    /// Returns the attached pure-3D [`Complex3`] view, if populated.
    pub fn complex3(&self) -> Option<&Complex3> {
        self.complex3.as_deref()
    }

    /// Returns the exact 3D [`CreaseGeom`] attached to 3D edge `e`, if [`Self::complex3`] is populated.
    pub fn edge3_crease(&self, e: u32) -> Option<&CreaseGeom> {
        self.complex3.as_deref()?.crease(e)
    }

    /// Returns the analytic [`Surface3`] attached to 3D face `i`, if [`Self::complex3`] is populated.
    pub fn facet_surface(&self, i: u32) -> Option<&Arc<dyn Surface3>> {
        self.complex3.as_deref()?.surface_of(i)
    }

    /// Projects `p` onto the analytic [`Surface3`] carrier of 3D face `i`, if attached.
    pub fn facet_surface_hit(&self, i: u32, p: V3) -> Option<SurfHit3> {
        Some(self.facet_surface(i)?.project(p))
    }

    /// Clamps an untrimmed world-frame [`Surface3::project`] hit `hit_world` to the trimmed domain
    /// of face `i` when backed by a `TaggedPlc`, layer stack, planar cell, or bounded disk/annulus.
    fn clamp_surface_projection(&self, i: u32, p_world: V3, hit_world: V3) -> V3 {
        let Some(f) = self.faces.get(i as usize) else {
            return hit_world;
        };
        if self.stack.is_none() && self.planar.is_empty() {
            if let Some(cx3) = &self.complex3 {
                if let Some(plc) = &cx3.tagged_plc {
                    return self.clamp_plc_surface_projection(cx3, plc, i, p_world, hit_world);
                }
            }
            return hit_world;
        }
        match f.geom {
            FaceGeom::Quadric(
                crate::prim::Body::Sphere { .. }
                | crate::prim::Body::Torus { .. }
                | crate::prim::Body::Cone { .. }
                | crate::prim::Body::ConeSide { .. }
                | crate::prim::Body::CylSide { .. },
            ) => hit_world,
            FaceGeom::Quadric(crate::prim::Body::Disk { c, r, .. }) => {
                let hi = self.iv(hit_world);
                let d = sub3(hi, c);
                let rho = d[0].hypot(d[1]);
                if rho <= r {
                    hit_world
                } else {
                    let k = r / rho;
                    self.wv([c[0] + d[0] * k, c[1] + d[1] * k, c[2]])
                }
            }
            FaceGeom::Quadric(crate::prim::Body::Annulus { c, r_in, r_out, .. }) => {
                let hi = self.iv(hit_world);
                let d = sub3(hi, c);
                let rho = d[0].hypot(d[1]);
                if rho >= r_in && rho <= r_out {
                    hit_world
                } else {
                    let (ux, uy) = if rho == 0.0 { (1.0, 0.0) } else { (d[0] / rho, d[1] / rho) };
                    let k = rho.clamp(r_in, r_out);
                    self.wv([c[0] + k * ux, c[1] + k * uy, c[2]])
                }
            }
            FaceGeom::Cap { cell, .. } => {
                let Some(st) = &self.stack else {
                    return hit_world;
                };
                let hi = self.iv(hit_world);
                if st.overlay.locate([hi[0], hi[1]]) == Some(cell) {
                    hit_world
                } else {
                    self.wv(self.facet_project_internal(i, self.iv(p_world)))
                }
            }
            FaceGeom::Planar { plane, cell } => {
                let Some(pd) = self.planar.get(plane as usize) else {
                    return hit_world;
                };
                let hi = self.iv(hit_world);
                let d = sub3(hi, pd.o);
                let xy = [dot3(d, pd.u), dot3(d, pd.v)];
                if pd.cx.locate(xy) == Some(cell) {
                    hit_world
                } else {
                    self.wv(self.facet_project_internal(i, self.iv(p_world)))
                }
            }
            FaceGeom::Lateral { edge, z0, z1 } => {
                let Some(st) = &self.stack else {
                    return hit_world;
                };
                let hi = self.iv(hit_world);
                let (c, t0, t1) = st.overlay.curve_of(edge);
                let (t, _) = c.closest([hi[0], hi[1]]);
                let (zlo, zhi) = (z0.min(z1), z0.max(z1));
                if c.in_range(t, t0, t1, 1e-12) && hi[2] >= zlo - 1e-12 && hi[2] <= zhi + 1e-12 {
                    hit_world
                } else {
                    self.wv(self.facet_project_internal(i, self.iv(p_world)))
                }
            }
        }
    }

    fn clamp_plc_surface_projection(&self, cx3: &Complex3, plc: &TaggedPlc, i: u32, p_world: V3, hit_world: V3) -> V3 {
        let bdy_edges: Vec<u32> =
            (0..self.edges3.len() as u32).filter(|&ei| self.edges3[ei as usize].faces.contains(&i)).collect();
        if bdy_edges.is_empty() {
            return hit_world;
        }

        let mut min_d2 = f64::INFINITY;
        let mut max_edge2 = 0.0_f64;
        let mut has_tri = false;
        for t in &plc.tris {
            if t.face_id.0 != i {
                continue;
            }
            has_tri = true;
            let a = plc.verts[t.v[0] as usize];
            let b = plc.verts[t.v[1] as usize];
            let c = plc.verts[t.v[2] as usize];
            let e0 = sub3(b, a);
            let e1 = sub3(c, b);
            let e2 = sub3(a, c);
            max_edge2 = max_edge2.max(dot3(e0, e0)).max(dot3(e1, e1)).max(dot3(e2, e2));
            let q = closest_point_on_tri3(hit_world, a, b, c);
            let diff = sub3(hit_world, q);
            let d2 = dot3(diff, diff);
            if d2 < min_d2 {
                min_d2 = d2;
            }
        }
        if !has_tri {
            return hit_world;
        }
        let d_tris = min_d2.sqrt();
        let max_edge = max_edge2.sqrt().max(1e-15);
        if d_tris <= 1e-10 * max_edge.max(1.0) {
            return hit_world;
        }

        // Closest point on the exact boundary creases of face `i` to `p_world`, and to `hit_world`.
        let mut best_bdy_p: Option<(f64, V3)> = None;
        let mut best_bdy_hit: Option<(f64, V3, V3)> = None;
        for &ei in &bdy_edges {
            if let Some(cr) = cx3.crease(ei) {
                let hp = cr.project(p_world);
                if best_bdy_p.is_none_or(|b| hp.dist < b.0) {
                    best_bdy_p = Some((hp.dist, hp.p));
                }
                let hh = cr.project(hit_world);
                if best_bdy_hit.is_none_or(|b| hh.dist < b.0) {
                    best_bdy_hit = Some((hh.dist, hh.p, hh.tangent));
                }
            } else {
                let e = &self.edges3[ei as usize];
                let pa = self.vertices[e.v0 as usize].p;
                let pb = self.vertices[e.v1 as usize].p;
                let d = sub3(pb, pa);
                let dd = dot3(d, d);
                let u_p = if dd > 0.0 { (dot3(sub3(p_world, pa), d) / dd).clamp(0.0, 1.0) } else { 0.0 };
                let qp = add3(pa, mul3(d, u_p));
                let dp = norm3(sub3(p_world, qp));
                if best_bdy_p.is_none_or(|b| dp < b.0) {
                    best_bdy_p = Some((dp, qp));
                }
                let u_h = if dd > 0.0 { (dot3(sub3(hit_world, pa), d) / dd).clamp(0.0, 1.0) } else { 0.0 };
                let qh = add3(pa, mul3(d, u_h));
                let dh = norm3(sub3(hit_world, qh));
                let tg = if dd > 0.0 { mul3(d, 1.0 / dd.sqrt()) } else { [1.0, 0.0, 0.0] };
                if best_bdy_hit.is_none_or(|b| dh < b.0) {
                    best_bdy_hit = Some((dh, qh, tg));
                }
            }
        }

        let Some((_, q_bdy)) = best_bdy_p else {
            return hit_world;
        };

        let is_plane = cx3.surface_of(i).is_some_and(|s| s.kind_name() == "plane");
        if is_plane {
            // Only keep `hit_world` if it lies inside a curved boundary arc crescent (between chord and arc).
            let any_curved_bdy =
                bdy_edges.iter().any(|&ei| cx3.crease(ei).is_some_and(|c| c.min_radius_of_curvature().is_finite()));
            if !any_curved_bdy || d_tris > 0.1 * max_edge {
                return q_bdy;
            }
        } else if d_tris > 0.15 * max_edge {
            return q_bdy;
        }

        // Near a curved patch or curved boundary crescent: test whether `hit_world` lies strictly inside
        // the boundary rim relative to the nearest interior triangle of face `i`.
        if let Some((d_rim, q_rim, tg_rim)) = best_bdy_hit {
            if d_rim > 1.5 * d_tris && !is_plane {
                return hit_world;
            }
            // Find the face `i` triangle closest to `q_rim` and orient the inward tangent vector.
            let mut nearest_centroid: Option<(f64, V3)> = None;
            for t in &plc.tris {
                if t.face_id.0 != i {
                    continue;
                }
                let a = plc.verts[t.v[0] as usize];
                let b = plc.verts[t.v[1] as usize];
                let c = plc.verts[t.v[2] as usize];
                let q = closest_point_on_tri3(q_rim, a, b, c);
                let d2 = dot3(sub3(q_rim, q), sub3(q_rim, q));
                let cen = mul3(add3(add3(a, b), c), 1.0 / 3.0);
                if nearest_centroid.is_none_or(|best| d2 < best.0) {
                    nearest_centroid = Some((d2, cen));
                }
            }
            if let Some((_, cen)) = nearest_centroid {
                let mut v_in = sub3(cen, q_rim);
                v_in = sub3(v_in, mul3(tg_rim, dot3(v_in, tg_rim)));
                if let Some(surf) = cx3.surface_of(i) {
                    let ns = surf.normal(q_rim);
                    v_in = sub3(v_in, mul3(ns, dot3(v_in, ns)));
                }
                if dot3(sub3(hit_world, q_rim), v_in) >= -1e-12 * max_edge {
                    return hit_world;
                }
            }
        }
        q_bdy
    }

    // ---- uniform "facet" access (the codimension-1 entities: edges of a 2D complex, faces of a 3D one), used by selectors ----

    pub fn facet_count(&self) -> usize {
        if self.dim == 3 {
            self.faces.len()
        } else {
            self.edges.len()
        }
    }
    pub fn facet_name(&self, i: u32) -> &str {
        if self.dim == 3 {
            &self.faces[i as usize].name
        } else {
            &self.edges[i as usize].name
        }
    }
    pub fn facet_prov(&self, i: u32) -> &[Prov] {
        if self.dim == 3 {
            &self.faces[i as usize].prov
        } else {
            &self.edges[i as usize].prov
        }
    }
    /// `(first, second)`: the facet normal points from the first region to the second.
    pub fn facet_sides(&self, i: u32) -> (Option<u32>, Option<u32>) {
        if self.dim == 3 {
            let f = &self.faces[i as usize];
            (f.first, f.second)
        } else {
            let e = &self.edges[i as usize];
            (e.left, e.right)
        }
    }
    pub fn facet_bbox(&self, i: u32) -> Aabb {
        if self.dim == 3 {
            self.faces[i as usize].bbox
        } else {
            self.edges[i as usize].bbox
        }
    }
    /// Length (2D) or area (3D).
    pub fn facet_measure(&self, i: u32) -> f64 {
        if self.dim == 3 {
            self.faces[i as usize].area
        } else {
            self.edges[i as usize].length
        }
    }
    fn overlay(&self) -> &Complex {
        &self.stack.as_ref().expect("a 3D complex has a layer stack").overlay
    }
    /// The curve a facet lies on (2D edge, or the swept overlay edge of a lateral face).
    fn facet_curve(&self, i: u32) -> Option<&Curve> {
        if self.dim == 3 {
            match self.faces[i as usize].geom {
                FaceGeom::Lateral { edge, .. } => {
                    Some(&self.overlay().curves[self.overlay().edges[edge as usize].curve as usize])
                }
                FaceGeom::Cap { .. } | FaceGeom::Quadric(_) | FaceGeom::Planar { .. } => None,
            }
        } else {
            Some(&self.curves[self.edges[i as usize].curve as usize])
        }
    }
    /// `plane`, `cylinder` (3D) or `line`, `circle`, `ellipse` (2D).
    pub fn facet_kind(&self, i: u32) -> &'static str {
        if self.dim == 3 && self.stack.is_none() {
            if let Some(surf) = self.facet_surface(i) {
                return surf.kind_name();
            }
        }
        if let (3, FaceGeom::Quadric(b)) =
            (self.dim, &self.faces.get(i as usize).map_or(FaceGeom::Cap { cell: 0, z: 0.0 }, |f| f.geom.clone()))
        {
            return b.kind();
        }
        match (self.dim, self.facet_curve(i)) {
            (3, Some(Curve::Line { .. })) | (3, None) => "plane",
            (3, Some(Curve::Circle { .. })) => "cylinder",
            (3, Some(Curve::Ellipse { .. })) => "elliptic cylinder",
            (3, Some(Curve::QuadraticBezier { .. } | Curve::CubicBezier { .. })) => "extrude",
            (_, Some(c)) => curve_kind(c),
            (_, None) => "plane",
        }
    }
    pub fn facet_radius(&self, i: u32) -> Option<f64> {
        if self.dim == 3 && self.stack.is_none() {
            if let Some(surf) = self.facet_surface(i) {
                return surf.min_radius_of_curvature();
            }
        }
        if self.dim == 3 {
            if let FaceGeom::Quadric(b) = self.faces[i as usize].geom {
                return match b {
                    crate::prim::Body::Sphere { r, .. } => Some(r),
                    crate::prim::Body::Torus { small, .. } => Some(small),
                    crate::prim::Body::CylSide { r, .. } => Some(r),
                    crate::prim::Body::ConeSide { r0, r1, h, .. } | crate::prim::Body::Cone { r0, r1, h, .. } => {
                        let r_eff = if r0 > 0.0 && r1 > 0.0 { r0.min(r1) } else { r0.max(r1) };
                        if r_eff > 0.0 && h > 0.0 {
                            Some(r_eff * h.hypot(r0 - r1) / h)
                        } else {
                            None
                        }
                    }
                    crate::prim::Body::Disk { .. } | crate::prim::Body::Annulus { .. } => None,
                };
            }
        }
        match self.facet_curve(i) {
            Some(Curve::Circle { r, .. }) => Some(*r),
            Some(Curve::Ellipse { a, b, .. }) => Some(a.min(*b).powi(2) / a.max(*b).max(1e-300)),
            _ => None,
        }
    }
    /// Outward normals (towards the void; for interfaces from first to second) sampled at the ends and the middle.
    pub fn facet_normals(&self, i: u32) -> Vec<V3> {
        if self.dim == 3 && self.stack.is_none() && self.planar.is_empty() {
            if let Some(cx3) = &self.complex3 {
                if let Some(plc) = &cx3.tagged_plc {
                    let f = &self.faces[i as usize];
                    let sign = if f.first.is_none() { -1.0 } else { 1.0 };
                    let surf = cx3.surface_of(i);
                    let mut out = Vec::new();
                    let matching: Vec<&crate::surface3::PlcTri> =
                        plc.tris.iter().filter(|t| t.face_id.0 == i).collect();
                    let step = (matching.len() / 8).max(1);
                    for t in matching.iter().step_by(step).take(8) {
                        let p0 = plc.verts[t.v[0] as usize];
                        let p1 = plc.verts[t.v[1] as usize];
                        let p2 = plc.verts[t.v[2] as usize];
                        let tri_n = unit3(cross3(sub3(p1, p0), sub3(p2, p0)));
                        let cen = mul3(add3(add3(p0, p1), p2), 1.0 / 3.0);
                        let n_f2s = if let Some(s) = surf {
                            let sn = s.normal(cen);
                            if dot3(sn, tri_n) >= 0.0 {
                                sn
                            } else {
                                mul3(sn, -1.0)
                            }
                        } else {
                            tri_n
                        };
                        out.push(mul3(n_f2s, sign));
                    }
                    if out.is_empty() {
                        if let Some(s) = surf {
                            out.push(mul3(s.normal(f.bbox.center()), sign));
                        }
                    }
                    return out;
                }
            }
        }
        self.facet_normals_internal(i).into_iter().map(|v| self.wv(v)).collect()
    }
    fn facet_normals_internal(&self, i: u32) -> Vec<V3> {
        if self.dim == 3 {
            let f = &self.faces[i as usize];
            let sign = if f.first.is_none() { -1.0 } else { 1.0 };
            return match f.geom {
                FaceGeom::Lateral { edge, .. } => {
                    let ov = self.overlay();
                    let e = &ov.edges[edge as usize];
                    [e.t0, 0.5 * (e.t0 + e.t1), e.t1]
                        .iter()
                        .map(|&t| to3(mul2(ov.edge_normal(edge, t), sign)))
                        .collect()
                }
                FaceGeom::Cap { .. } => vec![[0.0, 0.0, sign]],
                FaceGeom::Planar { plane, .. } => vec![mul3(self.planar[plane as usize].n, sign)],
                FaceGeom::Quadric(b) => [(0.25, 0.25), (0.5, 0.5), (0.75, 0.75)]
                    .iter()
                    .map(|&(u, v)| mul3(b.normal(b.point_at(u, v)), sign))
                    .collect(),
            };
        }
        let e = &self.edges[i as usize];
        [e.t0, 0.5 * (e.t0 + e.t1), e.t1].iter().map(|&t| to3(self.outward_normal(i, t))).collect()
    }
    pub fn facet_vertices(&self, i: u32) -> Vec<u32> {
        if self.dim == 3 {
            let mut v: Vec<u32> =
                self.edges3.iter().filter(|e| e.faces.contains(&i)).flat_map(|e| [e.v0, e.v1]).collect();
            v.sort_unstable();
            v.dedup();
            return v;
        }
        let e = &self.edges[i as usize];
        if e.v0 == e.v1 {
            vec![e.v0]
        } else {
            vec![e.v0, e.v1]
        }
    }
    /// The point of the facet closest to `p`.
    /// Dispatches through [`Complex3::surfaces`] whenever `self.complex3` has a [`Surface3`] attached for `i`.
    pub fn facet_project(&self, i: u32, p: V3) -> V3 {
        if self.dim == 3 {
            if let Some(cx3) = &self.complex3 {
                if let Some(surf) = cx3.surface_of(i) {
                    let hit = surf.project(p);
                    return self.clamp_surface_projection(i, p, hit.p);
                }
            }
        }
        self.wv(self.facet_project_internal(i, self.iv(p)))
    }
    pub(crate) fn facet_project_internal(&self, i: u32, p: V3) -> V3 {
        if self.dim == 2 {
            return to3(self.project_edge(i, [p[0], p[1]]));
        }
        if let FaceGeom::Planar { plane, cell } = self.faces[i as usize].geom {
            return self.planar_project(plane, cell, p);
        }
        let ov = self.overlay();
        match self.faces[i as usize].geom {
            FaceGeom::Planar { .. } => unreachable!(),
            FaceGeom::Quadric(b) => b.project(p),
            FaceGeom::Lateral { edge, z0, z1 } => {
                let q = ov.project_edge(edge, [p[0], p[1]]);
                [q[0], q[1], p[2].clamp(z0, z1)]
            }
            FaceGeom::Cap { cell, z } => {
                let xy = [p[0], p[1]];
                if ov.locate(xy) == Some(cell) {
                    return [p[0], p[1], z];
                }
                let mut best: Option<(f64, V2)> = None;
                for &l in &ov.regions[cell as usize].loops {
                    for &(e, _) in &ov.loops[l as usize].edges {
                        let q = ov.project_edge(e, xy);
                        let d = dist2(q, xy);
                        if best.is_none_or(|b| d < b.0) {
                            best = Some((d, q));
                        }
                    }
                }
                best.map_or([p[0], p[1], z], |b| [b.1[0], b.1[1], z])
            }
        }
    }
    /// Representative points of the facet (corners, edge middles, an interior point), used for congruence checks.
    pub fn facet_samples(&self, i: u32) -> Vec<V3> {
        if self.dim == 3 && self.stack.is_none() && self.planar.is_empty() {
            if let Some(cx3) = &self.complex3 {
                if let Some(plc) = &cx3.tagged_plc {
                    let surf = cx3.surface_of(i);
                    let mut v: Vec<V3> = Vec::new();
                    for &vi in &self.facet_vertices(i) {
                        v.push(self.vertices[vi as usize].p);
                        if v.len() >= 24 {
                            break;
                        }
                    }
                    for (ei, e) in self.edges3.iter().enumerate() {
                        if e.faces.contains(&i) {
                            if let Some(cr) = cx3.crease(ei as u32) {
                                v.push(cr.eval(0.5));
                            }
                            if v.len() >= 36 {
                                break;
                            }
                        }
                    }
                    let matching: Vec<&crate::surface3::PlcTri> =
                        plc.tris.iter().filter(|t| t.face_id.0 == i).collect();
                    let step = (matching.len() / 12).max(1);
                    for t in matching.iter().step_by(step).take(12) {
                        let c = mul3(
                            add3(
                                add3(plc.verts[t.v[0] as usize], plc.verts[t.v[1] as usize]),
                                plc.verts[t.v[2] as usize],
                            ),
                            1.0 / 3.0,
                        );
                        v.push(surf.map_or(c, |s| s.project(c).p));
                    }
                    return v;
                }
            }
        }
        self.facet_samples_internal(i).into_iter().map(|p| self.wv(p)).collect()
    }
    fn facet_samples_internal(&self, i: u32) -> Vec<V3> {
        if self.dim == 2 {
            let (c, t0, t1) = self.curve_of(i);
            return (0..=6).map(|k| to3(c.eval(t0 + (t1 - t0) * k as f64 / 6.0))).collect();
        }
        if let FaceGeom::Planar { plane, cell } = self.faces[i as usize].geom {
            let pd = &self.planar[plane as usize];
            let mut v: Vec<V3> = vec![];
            for &l in &pd.cx.regions[cell as usize].loops {
                for &(e, fwd) in &pd.cx.loops[l as usize].edges {
                    let ed = &pd.cx.edges[e as usize];
                    let q = pd.cx.curves[ed.curve as usize].eval(if fwd { ed.t0 } else { ed.t1 });
                    v.push(self.plane_lift(plane, q));
                }
            }
            v.truncate(48);
            if let Some(q) = crate::stack::interior_point(&pd.cx, cell) {
                v.push(self.plane_lift(plane, q));
            }
            return v;
        }
        let ov = self.overlay();
        match self.faces[i as usize].geom {
            FaceGeom::Planar { .. } => unreachable!(),
            FaceGeom::Quadric(b) => (0..4)
                .flat_map(|u| (0..=4).map(move |v| (u, v)))
                .map(|(u, v)| b.point_at(u as f64 / 4.0, v as f64 / 4.0))
                .collect(),
            FaceGeom::Lateral { edge, z0, z1 } => {
                let (c, t0, t1) = ov.curve_of(edge);
                let mut v = vec![];
                for k in 0..=4 {
                    let q = c.eval(t0 + (t1 - t0) * k as f64 / 4.0);
                    for zk in 0..=2 {
                        v.push([q[0], q[1], z0 + (z1 - z0) * zk as f64 / 2.0]);
                    }
                }
                v
            }
            FaceGeom::Cap { cell, z } => {
                let mut v: Vec<V3> = vec![];
                for &l in &ov.regions[cell as usize].loops {
                    for &(e, fwd) in &ov.loops[l as usize].edges {
                        let ed = &ov.edges[e as usize];
                        let c = &ov.curves[ed.curve as usize];
                        for t in [ed.t0, 0.5 * (ed.t0 + ed.t1)] {
                            let q = c.eval(if fwd { t } else { ed.t0 + ed.t1 - t });
                            v.push([q[0], q[1], z]);
                        }
                    }
                }
                v.truncate(48);
                if let Some(q) = crate::stack::interior_point(ov, cell) {
                    v.push([q[0], q[1], z]);
                }
                v
            }
        }
    }

    pub fn plane_lift(&self, plane: u32, q: V2) -> V3 {
        let pd = &self.planar[plane as usize];
        add3(pd.o, add3(mul3(pd.u, q[0]), mul3(pd.v, q[1])))
    }

    /// Closest point of a planar cell to `p`.
    fn planar_project(&self, plane: u32, cell: u32, p: V3) -> V3 {
        let pd = &self.planar[plane as usize];
        let d = sub3(p, pd.o);
        let xy = [dot3(d, pd.u), dot3(d, pd.v)];
        if pd.cx.locate(xy) == Some(cell) {
            return self.plane_lift(plane, xy);
        }
        let mut best: Option<(f64, V2)> = None;
        for &l in &pd.cx.regions[cell as usize].loops {
            for &(e, _) in &pd.cx.loops[l as usize].edges {
                let q = pd.cx.project_edge(e, xy);
                let dd = dist2(q, xy);
                if best.is_none_or(|b| dd < b.0) {
                    best = Some((dd, q));
                }
            }
        }
        best.map_or(p, |b| self.plane_lift(plane, b.1))
    }

    /// Fast O(V + E + F) topological self-check for 3D complexes (runs in both debug and release):
    /// non-negative region volumes, distinct sides on non-sheet faces, valid vertex/face/region/geom index bounds,
    /// non-degenerate edge lengths, no duplicate face refs on an edge, 2-manifold per-shell edge incidence count,
    /// and even vertex degree on every face's boundary edges.
    fn check_topo3(&self) -> Result<(), String> {
        let n_reg = self.regions.len();
        let n_face = self.faces.len();
        let n_vert = self.vertices.len();
        let ov = self.stack.as_ref().map(|s| &s.overlay);
        let plc_opt = if self.stack.is_none() && self.planar.is_empty() {
            self.complex3.as_ref().and_then(|c| c.tagged_plc.as_ref().map(|p| (c.as_ref(), p)))
        } else {
            None
        };

        for r in &self.regions {
            if r.measure.is_nan() || r.measure < 0.0 {
                return Err(format!("region '{}' has negative volume {}", r.name, r.measure));
            }
        }
        for (vi, v) in self.vertices.iter().enumerate() {
            if !v.p.iter().all(|x| x.is_finite()) {
                return Err(format!("vertex {vi} ('{}') has non-finite coordinates", v.name));
            }
        }
        for (fi, f) in self.faces.iter().enumerate() {
            if f.first == f.second && !(f.is_sheet() || f.is_imprint()) {
                return Err(format!("face '{}' has the same region on both sides", f.name));
            }
            if f.area.is_nan() || f.area < 0.0 {
                return Err(format!("face '{}' has invalid area {}", f.name, f.area));
            }
            if let Some(r) = f.first {
                if (r as usize) >= n_reg {
                    return Err(format!("face {fi} ('{}') references out-of-range region {r}", f.name));
                }
            }
            if let Some(r) = f.second {
                if (r as usize) >= n_reg {
                    return Err(format!("face {fi} ('{}') references out-of-range region {r}", f.name));
                }
            }
            match f.geom {
                FaceGeom::Lateral { edge, .. } => {
                    let Some(ov) = ov else {
                        return Err(format!("lateral face '{}' requires a layer stack", f.name));
                    };
                    if (edge as usize) >= ov.edges.len() {
                        return Err(format!("lateral face '{}' references out-of-range overlay edge {edge}", f.name));
                    }
                }
                FaceGeom::Cap { cell, .. } => {
                    let Some(ov) = ov else {
                        return Err(format!("cap face '{}' requires a layer stack", f.name));
                    };
                    if (cell as usize) >= ov.regions.len() {
                        return Err(format!("cap face '{}' references out-of-range overlay cell {cell}", f.name));
                    }
                }
                FaceGeom::Planar { plane, cell } => {
                    if let Some((cx3, _)) = plc_opt {
                        if cx3.surface_of(fi as u32).is_none() {
                            return Err(format!("plc3 face '{}' is missing its Surface3 carrier", f.name));
                        }
                    } else if (plane as usize) >= self.planar.len()
                        || (cell as usize) >= self.planar[plane as usize].cx.regions.len()
                    {
                        return Err(format!(
                            "planar face '{}' references out-of-range plane/cell ({plane}, {cell})",
                            f.name
                        ));
                    }
                }
                FaceGeom::Quadric(_) => {}
            }
        }

        // Per-edge incidence checks + CSR degree accumulation for per-face vertex parity.
        let mut face_deg = vec![0usize; n_face];
        let mut shells: Vec<Option<u32>> = Vec::with_capacity(8);
        let allow_sheet_rim = self.stack.is_some() || plc_opt.is_some();
        for e in &self.edges3 {
            if e.length.is_nan() || e.length <= 0.0 {
                return Err(format!("edge '{}' has invalid length {}", e.name, e.length));
            }
            if (e.v0 as usize) >= n_vert || (e.v1 as usize) >= n_vert {
                return Err(format!("edge '{}' references out-of-range vertex ({}, {})", e.name, e.v0, e.v1));
            }
            if matches!(e.geom, EdgeGeom::Circle { .. }) && e.v0 != e.v1 {
                return Err(format!("circle edge '{}' must start and end at its seam vertex", e.name));
            }
            for &fi in &e.faces {
                if (fi as usize) >= n_face {
                    return Err(format!("edge '{}' references out-of-range face {fi}", e.name));
                }
                face_deg[fi as usize] += 2;
            }
            if !e.faces.windows(2).all(|w| w[0] < w[1]) {
                let mut sorted = e.faces.clone();
                sorted.sort_unstable();
                if sorted.windows(2).any(|w| w[0] == w[1]) {
                    return Err(format!("edge '{}' lists a face more than once", e.name));
                }
            }
            if !allow_sheet_rim {
                if e.faces.len() < 2 {
                    return Err(format!("edge '{}' is used by a single face", e.name));
                }
            } else if e.faces.len() < 2
                && !(e.faces.len() == 1
                    && (self.faces[e.faces[0] as usize].is_sheet() || self.faces[e.faces[0] as usize].is_imprint()))
            {
                return Err(format!("edge '{}' is used by a single face", e.name));
            }
            // 2-manifold shell incidence count: each non-sheet shell around an edge must appear an even >= 2 number of times.
            shells.clear();
            for &fi in &e.faces {
                let f = &self.faces[fi as usize];
                if f.first == f.second {
                    continue;
                }
                shells.push(f.first);
                shells.push(f.second);
            }
            shells.sort_unstable();
            let mut k = 0;
            while k < shells.len() {
                let sh = shells[k];
                let mut cnt = 1usize;
                while k + cnt < shells.len() && shells[k + cnt] == sh {
                    cnt += 1;
                }
                if cnt < 2 || !cnt.is_multiple_of(2) {
                    let sname = sh.map_or_else(|| "void".to_string(), |r| self.regions[r as usize].name.clone());
                    return Err(format!(
                        "edge '{}' is non-manifold on shell '{sname}': {cnt} incident faces (expected even >= 2)",
                        e.name
                    ));
                }
                k += cnt;
            }
        }

        // Verify every face's boundary edges meet in closed loops (even vertex degree at every incident vertex).
        let mut face_off = Vec::with_capacity(n_face + 1);
        let mut total_inc = 0usize;
        for &d in &face_deg {
            face_off.push(total_inc);
            total_inc += d;
        }
        face_off.push(total_inc);
        let mut flat = vec![0u32; total_inc];
        let mut cursor = face_off[..n_face].to_vec();
        for e in &self.edges3 {
            for &fi in &e.faces {
                let pos = cursor[fi as usize];
                flat[pos] = e.v0;
                flat[pos + 1] = e.v1;
                cursor[fi as usize] = pos + 2;
            }
        }
        for fi in 0..n_face {
            let slice = &mut flat[face_off[fi]..face_off[fi + 1]];
            if slice.is_empty() {
                continue;
            }
            slice.sort_unstable();
            let mut k = 0;
            while k < slice.len() {
                let v = slice[k];
                let mut cnt = 1usize;
                while k + cnt < slice.len() && slice[k + cnt] == v {
                    cnt += 1;
                }
                if !cnt.is_multiple_of(2) {
                    return Err(format!(
                        "face '{}' boundary edge loop is not closed at vertex '{}' (degree {cnt})",
                        self.faces[fi].name, self.vertices[v as usize].name
                    ));
                }
                k += cnt;
            }
        }

        if let Some((_, plc)) = plc_opt {
            plc.watertight_check().map_err(|e| e.0)?;
        }
        Ok(())
    }

    /// 3D geometric self-checks: analytic divergence-theorem volume flux, outward area-vector closure,
    /// quadric area consistency, and geometric edge-face alignment (`check_topology3`).
    fn check_geom3(&self) -> Result<(), String> {
        let scale = self.regions.iter().map(|r| r.bbox.diagonal()).fold(0.0, f64::max).max(1e-300);
        if self.stack.is_none() && self.planar.is_empty() {
            if let Some(cx3) = &self.complex3 {
                if let Some(plc) = &cx3.tagged_plc {
                    plc.watertight_check().map_err(|e| e.0)?;
                    let mut flux = vec![[0.0f64; 3]; self.regions.len()];
                    let mut vol_flux = vec![0.0f64; self.regions.len()];
                    for t in &plc.tris {
                        if t.is_sheet && t.region_pos == t.region_neg {
                            continue;
                        }
                        let p0 = plc.verts[t.v[0] as usize];
                        let p1 = plc.verts[t.v[1] as usize];
                        let p2 = plc.verts[t.v[2] as usize];
                        let cr = cross3(sub3(p1, p0), sub3(p2, p0));
                        let area_vec = mul3(cr, 0.5);
                        for (r_opt, s) in [(t.region_neg, 1.0), (t.region_pos, -1.0)] {
                            if let Some(r) = r_opt {
                                if (r as usize) < self.regions.len() {
                                    let o = self.regions[r as usize].bbox.center();
                                    for k in 0..3 {
                                        flux[r as usize][k] += s * area_vec[k];
                                    }
                                    vol_flux[r as usize] +=
                                        s * dot3(sub3(p0, o), cross3(sub3(p1, o), sub3(p2, o))) / 6.0;
                                }
                            }
                        }
                    }
                    for (i, (r, fl)) in self.regions.iter().zip(&flux).enumerate() {
                        if r.measure < 0.0 {
                            return Err(format!("region '{}' has negative volume {}", r.name, r.measure));
                        }
                        if r.measure <= 0.0 {
                            continue;
                        }
                        if fl.iter().any(|x| x.abs() > 64.0 * self.tol * scale + 1e-10 * scale * scale) {
                            return Err(format!(
                                "region '{}' is not closed: its outward area vectors sum to {fl:?}",
                                r.name
                            ));
                        }
                        let dv_err = (vol_flux[i] - r.measure).abs();
                        if dv_err > 128.0 * self.tol * scale * scale + 1e-10 * r.measure.abs() {
                            return Err(format!(
                                "region '{}' volume {} disagrees with its boundary flux integral {}",
                                r.name, r.measure, vol_flux[i]
                            ));
                        }
                    }
                    let end_tol = 128.0 * self.tol + 1e-7 * scale;
                    for (ei, e) in self.edges3.iter().enumerate() {
                        let pv0 = self.vertices[e.v0 as usize].p;
                        let pv1 = self.vertices[e.v1 as usize].p;
                        if let Some(cr) = cx3.crease(ei as u32) {
                            let (ca, cb) = cr.endpoints();
                            if norm3(sub3(ca, pv0)) > end_tol || norm3(sub3(cb, pv1)) > end_tol {
                                return Err(format!(
                                    "crease {ei} ('{}') endpoints disagree with vertex coordinates",
                                    e.name
                                ));
                            }
                        }
                    }
                    return Ok(());
                }
            }
        }
        let ov = self.stack.as_ref().map(|s| &s.overlay);
        let p0 = self.regions.first().map(|r| self.iv(r.bbox.center())).unwrap_or([0.0; 3]);
        let mut flux = vec![[0.0f64; 3]; self.regions.len()];
        let mut vol_flux = vec![0.0f64; self.regions.len()];
        for f in &self.faces {
            if f.first == f.second && !(f.is_sheet() || f.is_imprint()) {
                return Err(format!("face '{}' has the same region on both sides", f.name));
            }
            let (v, dv) = match f.geom {
                FaceGeom::Planar { plane, .. } => {
                    let pd = &self.planar[plane as usize];
                    (mul3(pd.n, f.area), (pd.d - dot3(pd.n, p0)) * f.area / 3.0)
                }
                FaceGeom::Lateral { edge, z0, z1 } => {
                    let ov = ov.expect("a layer stack");
                    let e = &ov.edges[edge as usize];
                    let c = &ov.curves[e.curve as usize];
                    let (a, b) = (c.eval(e.t0), c.eval(e.t1));
                    let v = [(z1 - z0) * (b[1] - a[1]), -(z1 - z0) * (b[0] - a[0]), 0.0];
                    let dv = (z1 - z0) * c.green(e.t0, e.t1, [p0[0], p0[1]]) / 3.0;
                    (v, dv)
                }
                FaceGeom::Cap { z, .. } => ([0.0, 0.0, f.area], (z - p0[2]) * f.area / 3.0),
                FaceGeom::Quadric(b) => {
                    let ba = b.area();
                    if (f.area - ba).abs() > 64.0 * self.tol * scale + 1e-10 * scale * scale {
                        return Err(format!("quadric face '{}' has area {} but its body has {ba}", f.name, f.area));
                    }
                    (b.area_vector(), b.volume_flux(p0))
                }
            };
            for (r, s) in [(f.first, 1.0), (f.second, -1.0)] {
                if let Some(r) = r {
                    for k in 0..3 {
                        flux[r as usize][k] += s * v[k];
                    }
                    vol_flux[r as usize] += s * dv;
                }
            }
        }
        for (i, (r, fl)) in self.regions.iter().zip(&flux).enumerate() {
            if r.measure < 0.0 {
                return Err(format!("region '{}' has negative volume {}", r.name, r.measure));
            }
            if r.measure <= 0.0 {
                continue;
            }
            // vertices are snapped within `tol`, so closure holds to a few tolerances times the model size
            if fl.iter().any(|x| x.abs() > 64.0 * self.tol * scale + 1e-12 * scale * scale) {
                return Err(format!("region '{}' is not closed: its outward area vectors sum to {fl:?}", r.name));
            }
            let dv_err = (vol_flux[i] - r.measure).abs();
            if dv_err > 128.0 * self.tol * scale * scale + 1e-10 * r.measure.abs() {
                return Err(format!(
                    "region '{}' volume {} disagrees with its boundary flux integral {}",
                    r.name, r.measure, vol_flux[i]
                ));
            }
        }
        self.check_topology3()
    }

    /// Even-odd crossing of edge `e` with the ray `[p[0], +inf) x {p[1]}` (curve frame). A straight edge is tested on the
    /// positions of its end vertices, which the edges meeting there share bit for bit: `Curve::eval` at a shared end can
    /// differ in the last bits between the two edges, and a point level with that vertex was then counted as crossing on
    /// one edge but not on the other, giving the wrong region (C6: holes with corners on one horizontal line lost cells
    /// whose centroids sat exactly on that line).
    pub(crate) fn edge_crosses_ray_x(&self, e: u32, p: V2) -> bool {
        let ed = &self.edges[e as usize];
        let curve = &self.curves[ed.curve as usize];
        if matches!(curve, Curve::Line { .. }) {
            if let (Some(a), Some(b)) = (
                self.vertex_in_curve_frame(ed.v0, curve.eval(ed.t0)),
                self.vertex_in_curve_frame(ed.v1, curve.eval(ed.t1)),
            ) {
                return crate::arrange::line_winding_x(a, b, p) != 0;
            }
        }
        crate::arrange::edge_crosses_ray_x(ed, &self.curves, true, p)
    }

    /// Position of vertex `v` in the 2D curve frame, given the curve point `near` it should coincide with: vertices of a
    /// top-level 2D complex are stored in world coordinates (`iv` maps them), those of a layer-stack overlay already in
    /// the sweep frame. `None` when neither lies within a few tolerances of `near`.
    fn vertex_in_curve_frame(&self, v: u32, near: V2) -> Option<V2> {
        let vp = self.vertices.get(v as usize)?.p;
        let iv = self.iv(vp);
        let tol = 64.0 * self.tol.max(1e-15) + 1e-9 * near[0].abs().max(near[1].abs());
        if (iv[0] - near[0]).hypot(iv[1] - near[1]) <= tol {
            Some([iv[0], iv[1]])
        } else if (vp[0] - near[0]).hypot(vp[1] - near[1]) <= tol {
            Some([vp[0], vp[1]])
        } else {
            None
        }
    }

    pub(crate) fn point_in_loop_idx(&self, l_idx: usize, p: V2) -> bool {
        let l = &self.loops[l_idx];
        let pad = self.tol.max(1e-15);
        if self.bvh.loops.item_boxes.len() == self.loops.len() {
            if !self.bvh.loops.item_boxes[l_idx].contains_point(p, pad) {
                return false;
            }
            if let Some(Some(lbvh)) = self.bvh.loop_edge_bvhs.get(l_idx) {
                let mut inside = false;
                lbvh.query_ray_x(p, pad, |k| {
                    let (e, _) = l.edges[k as usize];
                    if self.edge_crosses_ray_x(e, p) {
                        inside = !inside;
                    }
                });
                return inside;
            }
            if self.bvh.edges.item_boxes.len() == self.edges.len() {
                let mut inside = false;
                for &(e, _) in &l.edges {
                    if self.bvh.edges.item_boxes[e as usize].overlaps_ray_x(p, pad) && self.edge_crosses_ray_x(e, p) {
                        inside = !inside;
                    }
                }
                return inside;
            }
        }
        l.edges.iter().filter(|&&(e, _)| self.edge_crosses_ray_x(e, p)).count() % 2 == 1
    }

    /// Region containing `p` by testing the boundary loops (chord-flattened); agrees with `Evaluated::classify` away from the boundary.
    pub fn locate(&self, p: V2) -> Option<u32> {
        let pad = self.tol.max(1e-15);
        if self.bvh.regions.item_boxes.len() == self.regions.len() && !self.bvh.regions.is_empty() {
            let mut cands = Vec::new();
            self.bvh.regions.query_point(p, pad, |r| cands.push(r));
            cands.sort_unstable();
            return cands.into_iter().find(|&r| {
                self.regions[r as usize].loops.iter().filter(|&&l| self.point_in_loop_idx(l as usize, p)).count() % 2
                    == 1
            });
        }
        (0..self.regions.len() as u32).find(|&r| {
            self.regions[r as usize].loops.iter().filter(|&&l| self.point_in_loop_idx(l as usize, p)).count() % 2 == 1
        })
    }

    pub fn region_area(&self, r: u32) -> f64 {
        self.regions[r as usize].measure
    }

    /// Total length of the interface between two regions.
    pub fn interface_length(&self, a: u32, b: u32) -> f64 {
        (0..self.facet_count() as u32)
            .filter(|&i| {
                let (l, r) = self.facet_sides(i);
                (l == Some(a) && r == Some(b)) || (l == Some(b) && r == Some(a))
            })
            .map(|i| self.facet_measure(i))
            .sum()
    }

    /// Twice-signed-area integral of one edge in its canonical direction.
    pub fn edge_green(&self, e: u32) -> f64 {
        let (c, t0, t1) = self.curve_of(e);
        c.green(t0, t1, self.origin)
    }

    /// Strictly O(V + E + F) combinatorial topological self-checks (runs unconditionally in debug and release):
    /// non-negative region measures, distinct sides (`left != right` / `first != second` unless `is_sheet()`),
    /// valid vertex/edge/face/loop/region index bounds, closed directed loops, and 2-manifold edge incidence counts.
    pub fn check_topo(&self) -> Result<(), String> {
        if self.dim == 3 {
            return self.check_topo3();
        }
        let n_reg = self.regions.len();
        let n_edge = self.edges.len();
        let n_vert = self.vertices.len();
        let n_curve = self.curves.len();
        let n_loop = self.loops.len();

        for (i, e) in self.edges.iter().enumerate() {
            if e.left == e.right && (!(e.is_sheet() || e.is_imprint()) || e.left.is_none()) {
                return Err(format!("edge {i} ('{}') has the same region on both sides", e.name));
            }
            if e.length.is_nan() || e.length <= 0.0 {
                return Err(format!("edge {i} ('{}') has no length", e.name));
            }
            if (e.curve as usize) >= n_curve {
                return Err(format!("edge {i} ('{}') references out-of-range curve {}", e.name, e.curve));
            }
            if (e.v0 as usize) >= n_vert || (e.v1 as usize) >= n_vert {
                return Err(format!("edge {i} ('{}') references out-of-range vertex ({}, {})", e.name, e.v0, e.v1));
            }
            if let Some(r) = e.left {
                if (r as usize) >= n_reg {
                    return Err(format!("edge {i} ('{}') references out-of-range left region {r}", e.name));
                }
            }
            if let Some(r) = e.right {
                if (r as usize) >= n_reg {
                    return Err(format!("edge {i} ('{}') references out-of-range right region {r}", e.name));
                }
            }
        }
        let mut used_fwd = vec![0u8; n_edge];
        let mut used_bwd = vec![0u8; n_edge];
        for (i, l) in self.loops.iter().enumerate() {
            if (l.region as usize) >= n_reg {
                return Err(format!("loop {i} references out-of-range region {}", l.region));
            }
            if l.edges.is_empty() {
                return Err(format!("loop {i} of region '{}' has no edges", self.regions[l.region as usize].name));
            }
            if let Some(o) = l.outer {
                if (o as usize) >= n_loop {
                    return Err(format!("loop {i} references out-of-range outer loop {o}"));
                }
            }
            for (k, &(e, fwd)) in l.edges.iter().enumerate() {
                let (n_e, n_f) = l.edges[(k + 1) % l.edges.len()];
                if (e as usize) >= n_edge || (n_e as usize) >= n_edge {
                    return Err(format!("loop {i} references out-of-range edge"));
                }
                let ed = &self.edges[e as usize];
                if fwd {
                    used_fwd[e as usize] = used_fwd[e as usize].saturating_add(1);
                    if used_fwd[e as usize] > 1 || ed.left != Some(l.region) {
                        return Err(format!(
                            "edge '{}' is non-manifold or misoriented on forward side of loop {i}",
                            ed.name
                        ));
                    }
                } else {
                    used_bwd[e as usize] = used_bwd[e as usize].saturating_add(1);
                    if used_bwd[e as usize] > 1 || ed.right != Some(l.region) {
                        return Err(format!(
                            "edge '{}' is non-manifold or misoriented on backward side of loop {i}",
                            ed.name
                        ));
                    }
                }
                let end = if fwd { ed.v1 } else { ed.v0 };
                let nd = &self.edges[n_e as usize];
                let start = if n_f { nd.v0 } else { nd.v1 };
                if end != start {
                    return Err(format!(
                        "loop {i} of region '{}' is not closed at edge '{}'",
                        self.regions[l.region as usize].name, ed.name
                    ));
                }
            }
        }
        for (ri, r) in self.regions.iter().enumerate() {
            if r.measure.is_nan() || r.measure < 0.0 {
                return Err(format!(
                    "region '{}' has negative area {} (check add_overlay order: later regions overwrite earlier ones)",
                    r.name, r.measure
                ));
            }
            for &l in &r.loops {
                if (l as usize) >= n_loop {
                    return Err(format!("region '{}' references out-of-range loop {l}", r.name));
                }
                if self.loops[l as usize].region != ri as u32 {
                    return Err(format!("region '{}' loop {l} belongs to another region", r.name));
                }
            }
        }
        Ok(())
    }

    /// Full analytic geometric self-checks: Green-theorem / divergence-theorem area & volume closure,
    /// endpoint coordinate consistency, and signed 2-manifold shell orientation.
    pub fn check_geom(&self) -> Result<(), String> {
        if self.dim == 3 {
            return self.check_geom3();
        }
        let scale = self.regions.iter().map(|r| r.bbox.diagonal()).fold(0.0, f64::max).max(1e-300);
        let mut total = 0.0;
        for r in &self.regions {
            let a: f64 = r.loops.iter().map(|&l| self.loops[l as usize].area).sum();
            if (a - r.measure).abs() > 1e-12 * r.measure.abs().max(1e-300) + 1e-14 * scale * scale {
                return Err(format!("region '{}' area {} disagrees with its loops {a}", r.name, r.measure));
            }
            if r.measure < 0.0 {
                return Err(format!(
                    "region '{}' has negative area {} (check add_overlay order: later regions overwrite earlier ones)",
                    r.name, r.measure
                ));
            }
            total += r.measure;
        }
        // area of the union from the edges that border the void
        let mut outer = 0.0;
        for (i, e) in self.edges.iter().enumerate() {
            let g = 0.5 * self.edge_green(i as u32);
            if e.left.is_some() && e.right.is_none() {
                outer += g;
            } else if e.left.is_none() && e.right.is_some() {
                outer -= g;
            }
        }
        if (outer - total).abs() > 1e-10 * total.abs().max(1e-300) + 1e-13 * scale * scale {
            return Err(format!("region areas sum to {total} but the outer boundary encloses {outer}"));
        }
        Ok(())
    }

    /// Full self-check: runs both [`Self::check_topo`] and [`Self::check_geom`].
    pub fn check(&self) -> Result<(), String> {
        self.check_topo()?;
        self.check_geom()
    }
}

/// Exact Voronoi-region closest point on 3D triangle `(a, b, c)` to `p`.
pub(crate) fn closest_point_on_tri3(p: V3, a: V3, b: V3, c: V3) -> V3 {
    let ab = sub3(b, a);
    let ac = sub3(c, a);
    let ap = sub3(p, a);
    let d1 = dot3(ab, ap);
    let d2 = dot3(ac, ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = sub3(p, b);
    let d3 = dot3(ab, bp);
    let d4 = dot3(ac, bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        let v = d1 / (d1 - d3);
        return add3(a, mul3(ab, v));
    }
    let cp = sub3(p, c);
    let d5 = dot3(ab, cp);
    let d6 = dot3(ac, cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        let w = d2 / (d2 - d6);
        return add3(a, mul3(ac, w));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
        let bc = sub3(c, b);
        let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return add3(b, mul3(bc, w));
    }
    let denom = 1.0 / (va + vb + vc);
    let v = vb * denom;
    let w = vc * denom;
    add3(a, add3(mul3(ab, v), mul3(ac, w)))
}

#[cfg(test)]
mod tests {
    use crate::eval::Tier;
    use crate::model::Model;
    use crate::prim::Body;

    #[test]
    fn check_topo_catches_2d_and_3d_corruptions() {
        // 2D model
        let mut m2 = Model::new_2d();
        let a = m2.rect("a", (0.0, 0.0), (2.0, 1.0));
        let b = m2.rect("b", (2.0, 0.0), (4.0, 1.0));
        m2.overlay(&[("a", a), ("b", b)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let cx2 = ev2.complex().clone();
        cx2.check_topo().unwrap();
        cx2.check_geom().unwrap();
        cx2.check().unwrap();

        let mut bad_side = cx2.clone();
        bad_side.edges[0].right = bad_side.edges[0].left;
        assert!(bad_side.check_topo().is_err());

        let mut bad_measure = cx2.clone();
        bad_measure.regions[0].measure = -1.0;
        assert!(bad_measure.check_topo().is_err());

        let mut bad_loop = cx2.clone();
        let v_other = (bad_loop.edges[0].v1 + 1) % (bad_loop.vertices.len() as u32);
        bad_loop.edges[0].v1 = v_other;
        assert!(bad_loop.check_topo().is_err());

        // 3D model
        let mut m3 = Model::new_3d();
        let bx = m3.box_("bx", (0.0, 0.0, 0.0), (2.0, 2.0, 2.0));
        m3.overlay(&[("bx", bx)]);
        let cx3 = m3.eval(Tier::Complex).unwrap().complex().clone();
        cx3.check_topo().unwrap();
        cx3.check_geom().unwrap();

        let mut bad_3d_side = cx3.clone();
        bad_3d_side.faces[0].second = bad_3d_side.faces[0].first;
        assert!(bad_3d_side.check_topo().is_err());

        let mut bad_3d_manifold = cx3.clone();
        bad_3d_manifold.edges3[0].faces.pop();
        assert!(bad_3d_manifold.check_topo().is_err());

        let mut bad_3d_loop = cx3;
        let v_alt = (0..bad_3d_loop.vertices.len() as u32)
            .find(|&v| v != bad_3d_loop.edges3[0].v0 && v != bad_3d_loop.edges3[0].v1)
            .unwrap();
        bad_3d_loop.edges3[0].v1 = v_alt;
        assert!(bad_3d_loop.check_topo().is_err());
    }

    #[test]
    fn facet_radius_handles_quadrics_and_ellipses() {
        // 2D ellipse: a = 4, b = 2 => min radius = b^2 / a = 1.0
        let mut m2 = Model::new_2d();
        let e2 = m2.ellipse("e", (0.0, 0.0), (4.0, 2.0), 0.0);
        m2.overlay(&[("e", e2)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let cx2 = ev2.complex();
        assert!(!cx2.edges.is_empty());
        for i in 0..cx2.edges.len() as u32 {
            let r = cx2.facet_radius(i).expect("2D ellipse edge must have curvature radius");
            assert!((r - 1.0).abs() < 1e-12, "got {r}");
        }

        // 3D elliptic cylinder lateral + quadrics (sphere, torus, cone frustum, revolved cylinder/disk/annulus)
        let mut m3 = Model::new_3d();
        let host = m3.box_("host", (-10.0, -10.0, -2.0), (10.0, 10.0, 8.0));
        let ell_prof = m3.ellipse("ell_p", (-6.0, 0.0), (3.0, 1.5), 0.0);
        let ell_cyl = m3.extrude_along("ell_cyl", crate::model::Axis::Z, ell_prof, 0.0, 2.0);
        let sph = m3.sphere("sph", (0.0, 0.0, 4.0), 0.7);
        let tor = m3.torus("tor", (5.0, 0.0, 4.0), 2.0, 0.4);
        let cone = m3.cone("frustum", (0.0, 5.0, 0.0), 1.5, 0.5, 2.0);
        let prof = m3.rect("tube_p", (1.2, 0.0), (2.2, 2.0));
        let rev = m3.revolve("tube", prof, (5.0, -5.0, 0.0));
        m3.overlay(&[
            ("host", host),
            ("ell_cyl", ell_cyl),
            ("sph", sph),
            ("tor", tor),
            ("frustum", cone),
            ("tube", rev),
        ]);
        let ev3 = m3.eval(Tier::Complex).unwrap();
        let cx3 = ev3.complex();

        let mut saw_ell = false;
        let mut saw_sph = false;
        let mut saw_tor = false;
        let mut saw_cone = false;
        let mut saw_cyl = false;
        let mut saw_disk_or_ann = false;
        for (fi, f) in cx3.faces.iter().enumerate() {
            let got = cx3.facet_radius(fi as u32);
            match f.geom {
                crate::complex::FaceGeom::Lateral { .. } if cx3.facet_kind(fi as u32) == "elliptic cylinder" => {
                    assert!((got.unwrap() - 0.75).abs() < 1e-12, "elliptic cylinder r={got:?}");
                    saw_ell = true;
                }
                crate::complex::FaceGeom::Quadric(Body::Sphere { r, .. }) => {
                    assert!((got.unwrap() - r).abs() < 1e-12);
                    saw_sph = true;
                }
                crate::complex::FaceGeom::Quadric(Body::Torus { small, .. }) => {
                    assert!((got.unwrap() - small).abs() < 1e-12);
                    saw_tor = true;
                }
                crate::complex::FaceGeom::Quadric(Body::ConeSide { r0, r1, h, .. }) => {
                    let want = r0.min(r1) * h.hypot(r0 - r1) / h;
                    assert!((got.unwrap() - want).abs() < 1e-12, "cone got={got:?} want={want}");
                    saw_cone = true;
                }
                crate::complex::FaceGeom::Quadric(Body::CylSide { r, .. }) => {
                    assert!((got.unwrap() - r).abs() < 1e-12);
                    saw_cyl = true;
                }
                crate::complex::FaceGeom::Quadric(Body::Disk { .. } | Body::Annulus { .. }) => {
                    assert_eq!(got, None, "flat quadric cap must have None radius");
                    saw_disk_or_ann = true;
                }
                _ => {}
            }
        }
        assert!(saw_ell && saw_sph && saw_tor && saw_cone && saw_cyl && saw_disk_or_ann);
    }

    #[test]
    fn build_complex3_populates_surfaces_shells_loops_and_bvhs() {
        // 1. Stack3D model with box, circular cylinder, elliptic cylinder, sphere, torus, cone, and revolved solid
        let mut m3 = Model::new_3d();
        let host = m3.box_("host", (-10.0, -10.0, -2.0), (10.0, 10.0, 8.0));
        let cyl = m3.cylinder("cyl", (-6.0, -5.0, 0.0), 1.0, 2.0);
        let ell_prof = m3.ellipse("ell_p", (-6.0, 5.0), (3.0, 1.5), 0.0);
        let ell_cyl = m3.extrude_along("ell_cyl", crate::model::Axis::Z, ell_prof, 0.0, 2.0);
        let sph = m3.sphere("sph", (0.0, 0.0, 4.0), 0.7);
        let tor = m3.torus("tor", (5.0, 0.0, 4.0), 2.0, 0.4);
        let cone = m3.cone("frustum", (0.0, 5.0, 0.0), 1.5, 0.5, 2.0);
        let prof = m3.rect("tube_p", (1.2, 0.0), (2.2, 2.0));
        let rev = m3.revolve("tube", prof, (5.0, -5.0, 0.0));
        m3.overlay(&[
            ("host", host),
            ("cyl", cyl),
            ("ell_cyl", ell_cyl),
            ("sph", sph),
            ("tor", tor),
            ("frustum", cone),
            ("tube", rev),
        ]);
        let ev3 = m3.eval(Tier::Complex).unwrap();
        let cx = ev3.complex();
        let cx3 = cx.build_complex3();

        assert_eq!(cx3.regions.len(), cx.regions.len());
        assert_eq!(cx3.faces.len(), cx.faces.len());
        assert_eq!(cx3.edges3.len(), cx.edges3.len());
        assert_eq!(cx3.face_surface.len(), cx.faces.len());
        assert!(!cx3.face_bvh.is_empty());
        assert!(!cx3.crease_bvh.is_empty());
        assert!(!cx3.shells.is_empty());
        assert!(!cx3.loops3.is_empty());

        // Every region has at least one outer shell
        for r in &cx3.regions {
            assert!(
                r.shells.iter().any(|&sid| cx3.shells[sid as usize].is_outer),
                "region '{}' missing outer shell",
                r.name
            );
        }

        // Every face has a Surface3 whose kind_name matches facet_kind and whose projection agrees on face samples
        let mut kinds = std::collections::BTreeSet::new();
        for fi in 0..cx.faces.len() as u32 {
            let surf = cx3.surface_of(fi).expect("every 3D face should have a Surface3");
            assert_eq!(surf.kind_name(), cx.facet_kind(fi));
            kinds.insert(surf.kind_name());
            for pt in cx.facet_samples(fi) {
                let hit = surf.project(pt);
                assert!(
                    hit.dist < 1e-8,
                    "sample {pt:?} of face '{}' ({}) not on its Surface3: dist={}",
                    cx.faces[fi as usize].name,
                    surf.kind_name(),
                    hit.dist
                );
            }
        }
        for want in ["plane", "cylinder", "elliptic cylinder", "sphere", "torus", "cone"] {
            assert!(kinds.contains(want), "missing Surface3 kind '{want}' in {kinds:?}");
        }

        // 2. Planar rotated polyhedron (planar.rs path)
        let mut mp = Model::new_3d();
        let b = mp.box_("b", (0.0, 0.0, 0.0), (2.0, 3.0, 4.0));
        let rot = mp.transform(
            "rot",
            b,
            vec![crate::model::TStep::Rotate {
                axis: crate::model::Axis::X,
                deg: crate::expr::Expr::Num(30.0),
                about: [crate::expr::Expr::Num(0.0), crate::expr::Expr::Num(0.0), crate::expr::Expr::Num(0.0)],
            }],
        );
        mp.overlay(&[("rot", rot)]);
        let evp = mp.eval(Tier::Complex).unwrap();
        let cxp = evp.complex();
        let cxp3 = cxp.build_complex3();
        assert_eq!(cxp3.faces.len(), 6);
        assert_eq!(cxp3.shells.len(), 1);
        assert_eq!(cxp3.loops3.len(), 6);
        for fi in 0..6u32 {
            let surf = cxp3.surface_of(fi).unwrap();
            assert_eq!(surf.kind_name(), "plane");
            for pt in cxp.facet_samples(fi) {
                assert!(surf.project(pt).dist < 1e-10);
            }
        }

        // 3. Sweep axis Y (left-handed wafer frame) surface alignment check
        let mut my = Model::new_3d();
        let circ = my.circle("c", (1.0, 2.0), 0.75);
        let ext = my.extrude_along("ext", crate::model::Axis::Y, circ, -1.0, 3.0);
        my.overlay(&[("ext", ext)]);
        let evy = my.eval(Tier::Complex).unwrap();
        let cxy = evy.complex();
        let cxy3 = cxy.build_complex3();
        for fi in 0..cxy.faces.len() as u32 {
            let surf = cxy3.surface_of(fi).unwrap();
            for pt in cxy.facet_samples(fi) {
                let hit = surf.project(pt);
                assert!(hit.dist < 1e-10, "axis-Y sample {pt:?} dist={}", hit.dist);
            }
        }
    }

    #[test]
    fn sync_complex3_and_facet_project_dispatch_and_bezier_curve_kind() {
        use crate::curve::Curve;
        use crate::math::{norm3, sub3};
        use crate::surface3::{Sphere3, SurfaceId};
        use std::sync::Arc;

        // curve_kind covers QuadraticBezier & CubicBezier
        assert_eq!(
            crate::complex::curve_kind(&Curve::QuadraticBezier { p0: [0.0, 0.0], p1: [1.0, 1.0], p2: [2.0, 0.0] }),
            "quadratic_bezier"
        );
        assert_eq!(
            crate::complex::curve_kind(&Curve::CubicBezier {
                p0: [0.0, 0.0],
                p1: [0.5, 1.0],
                p2: [1.5, -1.0],
                p3: [2.0, 0.0],
            }),
            "cubic_bezier"
        );

        // sync_complex3 / populate_surface3 preserves exact trimmed facet_project across all faces
        let mut m3 = Model::new_3d();
        let bx = m3.box_("bx", (0.0, 0.0, 0.0), (4.0, 4.0, 4.0));
        let sph = m3.sphere("sph", (2.0, 2.0, 2.0), 0.75);
        m3.overlay(&[("bx", bx), ("sph", sph)]);
        let ev3 = m3.eval(Tier::Complex).unwrap();
        let cx_before = ev3.complex().clone();
        let mut cx_after = cx_before.clone();
        cx_after.populate_surface3();
        assert!(cx_after.complex3().is_some());
        for fi in 0..cx_before.faces.len() as u32 {
            assert!(cx_after.facet_surface(fi).is_some());
            for probe in [[2.0, 2.0, 5.0], [-1.0, 2.0, 2.0], [2.5, 2.5, 2.5], [10.0, -3.0, 2.0]] {
                let q0 = cx_before.facet_project(fi, probe);
                let q1 = cx_after.facet_project(fi, probe);
                assert!(
                    norm3(sub3(q0, q1)) < 1e-10,
                    "facet_project mismatch on face {} at {probe:?}: before={q0:?} after={q1:?}",
                    cx_before.faces[fi as usize].name
                );
            }
        }

        // Direct Surface3 dispatch when a standalone Complex3 carries a custom Surface3
        let mut standalone = crate::complex::Complex { dim: 3, ..Default::default() };
        let custom = Arc::new(Sphere3::new([1.0, 2.0, 3.0], 2.0, false));
        let mut c3 = crate::complex::Complex3::default();
        c3.surfaces.push(custom);
        c3.face_surface.push(Some(SurfaceId(0)));
        standalone.complex3 = Some(Box::new(c3));
        let hit = standalone.facet_project(0, [1.0, 2.0, 10.0]);
        assert!(norm3(sub3(hit, [1.0, 2.0, 5.0])) < 1e-12, "got {hit:?}");
    }
}
