// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Clean-room pure-Rust ISO 10303-21 (STEP AP214 / AP242) analytic B-rep exporter
//! and independent Part-21 topological/geometric self-check validator.
//!
//! Supported 3D geometry:
//! - Analytic planes (`PLANE`), circular cylinders (`CYLINDRICAL_SURFACE`), cones & frustums
//!   (`CONICAL_SURFACE`), spheres (`SPHERICAL_SURFACE`), tori (`TOROIDAL_SURFACE`), elliptic/Bezier
//!   extrusions (`SURFACE_OF_LINEAR_EXTRUSION`), and curved revolutions (`SURFACE_OF_REVOLUTION`).
//! - Exact edge curves (`LINE`, `CIRCLE`, `ELLIPSE`, clamped `B_SPLINE_CURVE_WITH_KNOTS` via
//!   exact de Casteljau Bezier subdivision or centripetal C2 cubic B-spline interpolation).
//! - Automatic periodic seam insertion (`Cylinder3`, `Cone3`, `Sphere3` 2-lunes & belts,
//!   `Torus3` 2x2 patches & belts, closed `Extrude3`, closed `RevolvedCurve3`) and smooth-circle
//!   merging so every `EDGE_LOOP` closes cleanly and every shared `EDGE_CURVE` inside each
//!   `CLOSED_SHELL` pairs with opposite `.T.` / `.F.` orientation.
//! - Watertight faceted `PLANE` fallback with explicit warnings for freeform `Sweep3` / `Loft3`
//!   or imported `TaggedPlc` regions lacking analytic quadric carriers.

use crate::complex::{Complex, EdgeGeom, FaceGeom};
use crate::curve::Curve;
use crate::curve3::{Circle3, CreaseGeom, Curve3, Ellipse3, Line3};
use crate::error::{GeomError, GeomResult};
use crate::eval::Evaluated;
use crate::math::*;
use crate::model::{FeatureId, Op, RegionKind};
use crate::prim::Body;
use crate::surface3::{
    Cone3, Cylinder3, Extrude3, ExtrudeWall2d, Plane3, RevolvedCurve3, Sphere3, Surface3, TaggedPlc, Torus3,
};
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::f64::consts::{FRAC_PI_2, PI};
use std::fmt::Write as _;

// ============================================================================
// Public API Types
// ============================================================================

/// ISO 10303-21 application protocol schema for STEP export.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub enum StepSchema {
    /// AP214 (`AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }`).
    #[default]
    Ap214,
    /// AP242 (`AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }`).
    Ap242,
}

/// Configuration options for STEP export.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct StepExportOptions {
    pub schema: StepSchema,
    pub product_name: String,
    pub author: String,
    pub organization: String,
    pub validate: bool,
}

impl Default for StepExportOptions {
    fn default() -> Self {
        Self {
            schema: StepSchema::Ap214,
            product_name: "nyx_model".to_string(),
            author: "nyx".to_string(),
            organization: "p-j-r".to_string(),
            validate: true,
        }
    }
}

/// Independent Part-21 verification report produced on every STEP export.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct StepSelfCheck {
    pub entity_count: usize,
    pub solid_count: usize,
    pub analytic_faces: usize,
    pub faceted_faces: usize,
    pub open_loops: usize,
    pub non_opposite_shared_edges: usize,
    pub euler_chars: BTreeMap<String, i64>,
}

/// Result of exporting an [`Evaluated`] 3D model to ISO 10303-21 STEP.
#[derive(Clone, Debug, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct StepExportOutput {
    pub step_bytes: Vec<u8>,
    pub warnings: Vec<String>,
    pub report: StepSelfCheck,
}

/// Exports a 3D [`Evaluated`] model (`Tier::Complex` or `Tier::Display`) to ISO 10303-21 ASCII STEP.
pub fn export_evaluated_to_step(ev: &Evaluated, opts: &StepExportOptions) -> GeomResult<StepExportOutput> {
    let Some(cx) = ev.complex.as_ref() else {
        return Err(GeomError("STEP export requires an Evaluated model at Tier::Complex or Tier::Display".into()));
    };
    if cx.dim != 3 {
        return Err(GeomError(
            "STEP export only supports 3D models (found 2D); use export_gds for 2D layouts or extrude the 2D profile to 3D first"
                .into(),
        ));
    }
    if cx.regions.is_empty() {
        return Err(GeomError("STEP export: evaluated 3D model has no solid regions".into()));
    }

    let mut builder = StepBrepBuilder::new(ev, cx);
    let assembly = builder.build_all()?;

    let step_str = emit_step_ascii(&builder, &assembly, opts)?;
    let step_bytes = step_str.into_bytes();

    let mut report = if opts.validate {
        validate_step_bytes(&step_bytes)?
    } else {
        StepSelfCheck {
            entity_count: 0,
            solid_count: assembly.solids.len(),
            analytic_faces: assembly.analytic_faces,
            faceted_faces: assembly.faceted_faces,
            open_loops: 0,
            non_opposite_shared_edges: 0,
            euler_chars: BTreeMap::new(),
        }
    };

    if opts.validate {
        let total_parsed_faces = report.analytic_faces + report.faceted_faces;
        let expected_faces = assembly.analytic_faces + assembly.faceted_faces;
        if total_parsed_faces != expected_faces {
            return Err(GeomError(format!(
                "STEP self-check failed: emitted {expected_faces} ADVANCED_FACEs, parsed {total_parsed_faces}"
            )));
        }
        report.analytic_faces = assembly.analytic_faces;
        report.faceted_faces = assembly.faceted_faces;
        if report.open_loops > 0 || report.non_opposite_shared_edges > 0 {
            return Err(GeomError(format!(
                "STEP self-check failed: open_loops={}, non_opposite_shared_edges={}",
                report.open_loops, report.non_opposite_shared_edges
            )));
        }
    }

    Ok(StepExportOutput { step_bytes, warnings: builder.warnings, report })
}

/// Convenience helper returning UTF-8 ASCII STEP text directly.
pub fn export_evaluated_to_step_string(ev: &Evaluated, opts: &StepExportOptions) -> GeomResult<String> {
    let out = export_evaluated_to_step(ev, opts)?;
    String::from_utf8(out.step_bytes).map_err(|e| GeomError(format!("STEP output is not valid UTF-8: {e}")))
}

// ============================================================================
// Internal B-Rep IR
// ============================================================================

#[derive(Clone, Debug)]
enum StepCurve {
    Line { p0: V3, dir: V3 },
    Circle { center: V3, u: V3, v: V3, r: f64 },
    Ellipse { center: V3, u: V3, v: V3, a: f64, b: f64 },
    BSpline { degree: usize, ctrl: Vec<V3>, knots: Vec<f64>, mults: Vec<usize> },
}

#[derive(Clone, Debug)]
enum StepSurface {
    Plane { origin: V3, u: V3, n: V3 },
    Cylinder { origin: V3, x: V3, z: V3, r: f64 },
    Cone { origin: V3, x: V3, z: V3, r: f64, semi_angle: f64 },
    Sphere { center: V3, x: V3, z: V3, r: f64 },
    Torus { origin: V3, x: V3, z: V3, major: f64, minor: f64 },
    Extrusion { profile: StepCurve, dir: V3 },
    Revolution { meridian: StepCurve, origin: V3, axis: V3 },
}

#[derive(Clone, Copy, Debug)]
struct StepEdge {
    v0: usize,
    v1: usize,
    curve: usize,
    same_sense: bool,
}

#[derive(Clone, Debug)]
struct StepLoop {
    edges: Vec<(usize, bool)>,
    is_outer: bool,
}

#[derive(Clone, Debug)]
struct StepFace {
    name: String,
    surface: usize,
    same_sense: bool,
    loops: Vec<StepLoop>,
    faceted: bool,
}

#[derive(Clone, Debug)]
struct StepShell {
    faces: Vec<StepFace>,
    signed_volume: f64,
    bbox: Aabb,
}

#[derive(Clone, Debug)]
struct StepBody {
    name: String,
    outer_shell: StepShell,
    void_shells: Vec<StepShell>,
}

struct StepAssembly {
    solids: Vec<StepBody>,
    analytic_faces: usize,
    faceted_faces: usize,
}

#[derive(Clone, Copy, Debug)]
enum LoopEdgeRef {
    Edge(usize, bool),
    Crease { ei: usize, fwd: bool },
    MergedCircle { gid: usize, dir: bool },
}

#[derive(Clone, Debug)]
struct SeamMerge {
    loop_b: Box<PendingLoop>,
    va: usize,
    vb: usize,
    seam_eid: usize,
}

#[derive(Clone, Debug)]
struct PendingLoop {
    items: Vec<LoopEdgeRef>,
    /// Representative ordered 3D boundary loop points for geometric checks & winding.
    pts: Vec<V3>,
    is_outer: bool,
    seam_merge: Option<SeamMerge>,
}

impl PendingLoop {
    fn new(items: Vec<LoopEdgeRef>, pts: Vec<V3>, is_outer: bool) -> Self {
        Self { items, pts, is_outer, seam_merge: None }
    }
}

#[derive(Clone, Debug)]
struct PendingFace {
    name: String,
    surface: usize,
    same_sense: bool,
    loops: Vec<PendingLoop>,
    faceted: bool,
}

#[derive(Clone, Debug)]
struct ClosedCircleGroup {
    curve: StepCurve,
    is_circle: bool,
    center: V3,
    u: V3,
    v: V3,
    normal: V3,
    r0: f64,
    r1: f64,
    seam_vert: Option<usize>,
    edge_id: Option<usize>,
}

struct StepBrepBuilder<'a> {
    cx: &'a Complex,
    diag: f64,
    tol: f64,
    v_tol: f64,
    verts: Vec<V3>,
    vert_grid: BTreeMap<(i64, i64, i64), Vec<usize>>,
    curves: Vec<StepCurve>,
    surfaces: Vec<StepSurface>,
    edges: Vec<StepEdge>,
    warnings: Vec<String>,
    import_plc_features: BTreeSet<FeatureId>,
}

impl<'a> StepBrepBuilder<'a> {
    fn new(ev: &'a Evaluated, cx: &'a Complex) -> Self {
        let diag = ev.bounds().diagonal().max(1e-12);
        let tol = cx.tol.max(1e-12 * diag);
        let v_tol = (1e-9 * diag).max(1e-14);
        let import_plc_features = collect_import_plc_features(&ev.list);
        Self {
            cx,
            diag,
            tol,
            v_tol,
            verts: Vec::new(),
            vert_grid: BTreeMap::new(),
            curves: Vec::new(),
            surfaces: Vec::new(),
            edges: Vec::new(),
            warnings: Vec::new(),
            import_plc_features,
        }
    }

    fn grid_key(&self, p: V3) -> (i64, i64, i64) {
        let cell = (8.0 * self.v_tol).max(1e-15);
        ((p[0] / cell).floor() as i64, (p[1] / cell).floor() as i64, (p[2] / cell).floor() as i64)
    }

    fn alloc_vertex_exact(&mut self, p: V3) -> usize {
        let id = self.verts.len();
        let k = self.grid_key(p);
        self.verts.push(p);
        self.vert_grid.entry(k).or_default().push(id);
        id
    }

    fn find_or_alloc_vertex(&mut self, p: V3) -> usize {
        let cell = (8.0 * self.v_tol).max(1e-15);
        let k0 = ((p[0] - self.v_tol) / cell).floor() as i64;
        let k1 = ((p[0] + self.v_tol) / cell).floor() as i64;
        let l0 = ((p[1] - self.v_tol) / cell).floor() as i64;
        let l1 = ((p[1] + self.v_tol) / cell).floor() as i64;
        let m0 = ((p[2] - self.v_tol) / cell).floor() as i64;
        let m1 = ((p[2] + self.v_tol) / cell).floor() as i64;
        let tol2 = self.v_tol * self.v_tol;
        let mut best: Option<(f64, usize)> = None;
        for kx in k0..=k1 {
            for ky in l0..=l1 {
                for kz in m0..=m1 {
                    if let Some(bucket) = self.vert_grid.get(&(kx, ky, kz)) {
                        for &vid in bucket {
                            let d = sub3(self.verts[vid], p);
                            let d2 = dot3(d, d);
                            if d2 <= tol2 && best.is_none_or(|b| d2 < b.0 || (d2 == b.0 && vid < b.1)) {
                                best = Some((d2, vid));
                            }
                        }
                    }
                }
            }
        }
        if let Some((_, id)) = best {
            id
        } else {
            self.alloc_vertex_exact(p)
        }
    }

    fn add_curve(&mut self, c: StepCurve) -> usize {
        let id = self.curves.len();
        self.curves.push(c);
        id
    }

    fn add_surface(&mut self, s: StepSurface) -> usize {
        let id = self.surfaces.len();
        self.surfaces.push(s);
        id
    }

    fn add_edge(&mut self, v0: usize, v1: usize, curve: usize, same_sense: bool) -> usize {
        let id = self.edges.len();
        self.edges.push(StepEdge { v0, v1, curve, same_sense });
        id
    }

    fn add_line_edge(&mut self, v0: usize, v1: usize) -> usize {
        let p0 = self.verts[v0];
        let p1 = self.verts[v1];
        let d = sub3(p1, p0);
        let len = norm3(d);
        let dir = if len > 0.0 { mul3(d, 1.0 / len) } else { [1.0, 0.0, 0.0] };
        let cid = self.add_curve(StepCurve::Line { p0, dir });
        self.add_edge(v0, v1, cid, true)
    }

    fn build_all(&mut self) -> GeomResult<StepAssembly> {
        let mut region_map: BTreeMap<(String, usize), u32> = BTreeMap::new();
        for (ri, r) in self.cx.regions.iter().enumerate() {
            if matches!(r.kind, RegionKind::Void | RegionKind::Hole) {
                continue;
            }
            if r.measure <= 0.0 {
                self.warnings.push(format!("region '{}' is empty and was skipped from STEP export", r.name));
                continue;
            }
            region_map.insert((r.name.clone(), ri), ri as u32);
        }
        if region_map.is_empty() {
            return Err(GeomError("STEP export: no non-empty non-void 3D solid regions to export".into()));
        }

        let is_plc3 = self.cx.stack.is_none()
            && self.cx.planar.is_empty()
            && self.cx.complex3().is_some_and(|c3| c3.tagged_plc.is_some());

        let bodies = if is_plc3 {
            self.build_from_plc3(&region_map)?
        } else if self.cx.stack.is_some() {
            self.build_from_layer_stack(&region_map)?
        } else if !self.cx.planar.is_empty() {
            self.build_from_planar(&region_map)?
        } else {
            return Err(GeomError("STEP export: unsupported 3D complex representation".into()));
        };

        let mut analytic_faces = 0usize;
        let mut faceted_faces = 0usize;
        for b in &bodies {
            for sh in std::iter::once(&b.outer_shell).chain(b.void_shells.iter()) {
                for f in &sh.faces {
                    if f.faceted {
                        faceted_faces += 1;
                    } else {
                        analytic_faces += 1;
                    }
                }
            }
        }

        Ok(StepAssembly { solids: bodies, analytic_faces, faceted_faces })
    }

    // ------------------------------------------------------------------------
    // Path A: TaggedPlc / Complex3 Extraction
    // ------------------------------------------------------------------------

    fn build_from_plc3(&mut self, region_map: &BTreeMap<(String, usize), u32>) -> GeomResult<Vec<StepBody>> {
        let cx3 = self.cx.complex3().expect("complex3");
        let plc = cx3.tagged_plc.as_ref().expect("tagged_plc");

        let nf = self.cx.faces.len();
        let ne = self.cx.edges3.len();

        // Map complex vertices to builder vertex IDs (exact coordinates).
        let mut cx_v_to_b: Vec<usize> = Vec::with_capacity(self.cx.vertices.len());
        for v in &self.cx.vertices {
            cx_v_to_b.push(self.find_or_alloc_vertex(v.p));
        }

        // Map plc vertices to builder vertex IDs lazily when needed by faceted/subdivided edges.
        let mut plc_v_to_b: Vec<Option<usize>> = vec![None; plc.verts.len()];
        for (vi, v) in self.cx.vertices.iter().enumerate() {
            let bvid = cx_v_to_b[vi];
            for c in &plc.corners {
                if norm3(sub3(plc.verts[c.v as usize], v.p)) <= 4.0 * self.v_tol {
                    plc_v_to_b[c.v as usize] = Some(bvid);
                }
            }
        }
        let get_plc_v = |builder: &mut Self, pv: u32, plc_v_to_b: &mut Vec<Option<usize>>| -> usize {
            if let Some(id) = plc_v_to_b[pv as usize] {
                return id;
            }
            let id = builder.find_or_alloc_vertex(plc.verts[pv as usize]);
            plc_v_to_b[pv as usize] = Some(id);
            id
        };

        // Classify each face: analytic vs freeform triangle-faceted vs ImportPlc planar.
        let mut face_needs_tri_facet = vec![false; nf];
        let mut face_is_import_plc = vec![false; nf];
        let mut face_tris: Vec<Vec<usize>> = vec![Vec::new(); nf];
        for (ti, t) in plc.tris.iter().enumerate() {
            if (t.face_id.0 as usize) < nf {
                face_tris[t.face_id.0 as usize].push(ti);
            }
        }

        for fi in 0..nf {
            let f = &self.cx.faces[fi];
            if f.first == f.second {
                continue;
            }
            let from_import_plc =
                !f.prov.is_empty() && f.prov.iter().all(|p| self.import_plc_features.contains(&p.feature));
            let surf_opt = cx3.surface_of(fi as u32);
            let is_freeform = match surf_opt {
                None => true,
                Some(s) => !surface3_is_analytic_exportable(s.as_ref()),
            };
            if is_freeform {
                face_needs_tri_facet[fi] = true;
            } else if from_import_plc {
                face_is_import_plc[fi] = true;
                // Check if all edges of this ImportPlc face are Line3; if any is non-linear Polyline, facet to triangles.
                let has_nonline_crease = self.cx.edges3.iter().enumerate().any(|(ei, e)| {
                    e.faces.contains(&(fi as u32))
                        && !matches!(cx3.crease(ei as u32), Some(CreaseGeom::Analytic { curve, .. }) if curve.as_any().is::<Line3>())
                });
                if has_nonline_crease {
                    face_needs_tri_facet[fi] = true;
                }
            }
        }

        // Any edge incident to a triangle-faceted face must use individual PLC triangle segment edges
        // so both sides of the boundary match 1-to-1.
        let mut crease_use_plc_segs = vec![false; ne];
        for (ei, e) in self.cx.edges3.iter().enumerate() {
            if e.faces.iter().any(|&fi| (fi as usize) < nf && face_needs_tri_facet[fi as usize]) {
                crease_use_plc_segs[ei] = true;
            }
        }

        // Build lookup from ordered PLC vertex pair -> (CreaseId, forward: bool).
        let mut plc_seg_to_crease: BTreeMap<(u32, u32), (usize, bool)> = BTreeMap::new();
        let mut crease_plc_segs: Vec<Vec<(u32, u32)>> = vec![Vec::new(); ne];
        for ce in &plc.creases {
            let eid = ce.crease_id.0 as usize;
            if eid < ne {
                crease_plc_segs[eid].push((ce.v[0], ce.v[1]));
                plc_seg_to_crease.insert((ce.v[0], ce.v[1]), (eid, true));
                plc_seg_to_crease.insert((ce.v[1], ce.v[0]), (eid, false));
            }
        }

        // Identify smooth 2-piece closed Circle3 / Ellipse3 pairs to merge cleanly into single closed edges.
        let mut vert_inc_edges: Vec<Vec<usize>> = vec![Vec::new(); self.cx.vertices.len()];
        for (ei, e) in self.cx.edges3.iter().enumerate() {
            if (e.v0 as usize) < vert_inc_edges.len() {
                vert_inc_edges[e.v0 as usize].push(ei);
            }
            if e.v1 != e.v0 && (e.v1 as usize) < vert_inc_edges.len() {
                vert_inc_edges[e.v1 as usize].push(ei);
            }
        }

        let mut crease_merged_group: Vec<Option<usize>> = vec![None; ne];
        let mut circle_groups: Vec<ClosedCircleGroup> = Vec::new();
        for c0 in 0..ne {
            if crease_use_plc_segs[c0] || crease_merged_group[c0].is_some() {
                continue;
            }
            let e0 = &self.cx.edges3[c0];
            if e0.v0 == e0.v1 {
                continue;
            }
            let (va, vb) = (e0.v0 as usize, e0.v1 as usize);
            if vert_inc_edges[va].len() != 2 || vert_inc_edges[vb].len() != 2 {
                continue;
            }
            let Some(&c1) = vert_inc_edges[va].iter().find(|&&x| x != c0) else {
                continue;
            };
            if c1 <= c0 || crease_use_plc_segs[c1] || crease_merged_group[c1].is_some() {
                continue;
            }
            let e1 = &self.cx.edges3[c1];
            if !((e1.v0 as usize == va && e1.v1 as usize == vb) || (e1.v0 as usize == vb && e1.v1 as usize == va)) {
                continue;
            }
            if e0.faces != e1.faces {
                continue;
            }
            if let Some(group) = self.try_merge_closed_conic_pair(c0, c1, cx3.crease(c0 as u32), cx3.crease(c1 as u32))
            {
                let gid = circle_groups.len();
                crease_merged_group[c0] = Some(gid);
                crease_merged_group[c1] = Some(gid);
                circle_groups.push(group);
            }
        }

        // Pre-allocate LINE edges for subdivided PLC segments (keyed canonically by min/max plc vertex ID).
        let mut plc_seg_edge_map: BTreeMap<(u32, u32), usize> = BTreeMap::new();
        let mut get_plc_seg_edge =
            |builder: &mut Self, a: u32, b: u32, plc_v_to_b: &mut Vec<Option<usize>>| -> (usize, bool) {
                let (lo, hi, fwd) = if a < b { (a, b, true) } else { (b, a, false) };
                if let Some(&eid) = plc_seg_edge_map.get(&(lo, hi)) {
                    return (eid, fwd);
                }
                let va = get_plc_v(builder, lo, plc_v_to_b);
                let vb = get_plc_v(builder, hi, plc_v_to_b);
                let eid = builder.add_line_edge(va, vb);
                plc_seg_edge_map.insert((lo, hi), eid);
                (eid, fwd)
            };

        // Track curve splits on unmerged CreaseIds (when a periodic seam splits a non-circle edge).
        let mut crease_splits: Vec<Vec<(f64, usize)>> = vec![Vec::new(); ne];

        // Build per-region solids deterministically in BTreeMap order.
        let mut bodies: Vec<StepBody> = Vec::with_capacity(region_map.len());
        let mut warned_freeform: BTreeSet<String> = BTreeSet::new();
        let mut warned_import: BTreeSet<String> = BTreeSet::new();

        // To share edges across regions when two material regions share an interface face,
        // store concrete edges per unsplit CreaseId once created (deferred until after seam splits!).
        // First collect all PendingFaces per region so all seam splits & circle vertex locks are gathered globally!
        struct RegionRaw {
            name: String,
            shells: Vec<(Vec<PendingFace>, f64, Aabb)>,
        }
        let mut region_raws: Vec<RegionRaw> = Vec::with_capacity(region_map.len());

        for ((rname, _), &rid) in region_map {
            // Find volumetric faces bordering region `rid` and group into connected shells.
            let mut reg_faces: BTreeMap<usize, bool> = BTreeMap::new(); // fi -> outward_matches_first
            for (fi, f) in self.cx.faces.iter().enumerate() {
                if f.first == f.second {
                    continue;
                }
                if f.first == Some(rid) {
                    reg_faces.insert(fi, true);
                } else if f.second == Some(rid) {
                    reg_faces.insert(fi, false);
                }
            }
            if reg_faces.is_empty() {
                continue;
            }

            // Connected components of `reg_faces` via shared creases or shared face_tris vertices/edges.
            let comps = connected_face_components_plc3(self.cx, plc, &reg_faces);
            let mut reg_shells = Vec::with_capacity(comps.len());

            let mut used_freeform_warn = false;
            let mut used_import_warn = false;

            for comp in comps {
                let mut shell_faces: Vec<PendingFace> = Vec::new();
                let mut shell_vol6 = 0.0_f64;
                let mut shell_bb = Aabb::EMPTY;

                let origin_ref = {
                    let mut bb = Aabb::EMPTY;
                    for &fi in &comp {
                        bb = bb.union(&self.cx.faces[fi].bbox);
                    }
                    bb.center()
                };

                for &fi in &comp {
                    let f = &self.cx.faces[fi];
                    let outward_is_first = reg_faces[&fi];
                    let t_indices = &face_tris[fi];

                    for &ti in t_indices {
                        let t = &plc.tris[ti];
                        let [i0, i1, i2] = if outward_is_first { t.v } else { [t.v[0], t.v[2], t.v[1]] };
                        let p0 = plc.verts[i0 as usize];
                        let p1 = plc.verts[i1 as usize];
                        let p2 = plc.verts[i2 as usize];
                        shell_vol6 += dot3(sub3(p0, origin_ref), cross3(sub3(p1, origin_ref), sub3(p2, origin_ref)));
                        shell_bb.grow(p0);
                        shell_bb.grow(p1);
                        shell_bb.grow(p2);
                    }

                    if face_needs_tri_facet[fi] {
                        used_freeform_warn = true;
                        for (local_k, &ti) in t_indices.iter().enumerate() {
                            let t = &plc.tris[ti];
                            let [a, b, c] = if outward_is_first { t.v } else { [t.v[0], t.v[2], t.v[1]] };
                            let pa = plc.verts[a as usize];
                            let pb = plc.verts[b as usize];
                            let pc = plc.verts[c as usize];
                            let n = unit3(cross3(sub3(pb, pa), sub3(pc, pa)));
                            if norm3(n) <= 1e-12 {
                                continue;
                            }
                            let sid = self.add_surface_plane(pa, n);
                            let (e0, f0) = get_plc_seg_edge(self, a, b, &mut plc_v_to_b);
                            let (e1, f1) = get_plc_seg_edge(self, b, c, &mut plc_v_to_b);
                            let (e2, f2) = get_plc_seg_edge(self, c, a, &mut plc_v_to_b);
                            shell_faces.push(PendingFace {
                                name: format!("{}_tri{local_k}", f.name),
                                surface: sid,
                                same_sense: true,
                                loops: vec![PendingLoop::new(
                                    vec![
                                        LoopEdgeRef::Edge(e0, f0),
                                        LoopEdgeRef::Edge(e1, f1),
                                        LoopEdgeRef::Edge(e2, f2),
                                    ],
                                    vec![pa, pb, pc],
                                    true,
                                )],
                                faceted: true,
                            });
                        }
                        continue;
                    }

                    if face_is_import_plc[fi] {
                        used_import_warn = true;
                    }
                    let is_faceted_face = face_is_import_plc[fi];
                    let surf = cx3
                        .surface_of(fi as u32)
                        .ok_or_else(|| GeomError(format!("STEP export: missing Surface3 on face '{}'", f.name)))?;

                    // Collect boundary half-edges of this face from `t_indices` (oriented CCW wrt outward normal).
                    let bdy_cycles =
                        extract_plc_face_boundary_cycles(t_indices, plc, outward_is_first, surf.as_ref(), self.diag);

                    if bdy_cycles.is_empty() {
                        // Closed surface with 0 boundary loops: full Sphere3, full Torus3, or closed RevolvedCurve3!
                        let expanded =
                            self.expand_closed_surface_face(&f.name, surf.as_ref(), outward_is_first, is_faceted_face)?;
                        shell_faces.extend(expanded);
                        continue;
                    }

                    // Convert each PLC vertex cycle into collapsed LoopEdgeRefs.
                    let mut pending_loops: Vec<PendingLoop> = Vec::with_capacity(bdy_cycles.len());
                    for cycle in bdy_cycles {
                        let collapsed = collapse_cycle_to_refs(
                            &cycle,
                            &plc_seg_to_crease,
                            &crease_use_plc_segs,
                            &crease_merged_group,
                            &circle_groups,
                            &plc.verts,
                            &mut |a, b| get_plc_seg_edge(self, a, b, &mut plc_v_to_b),
                        )?;
                        let pts: Vec<V3> = cycle.iter().map(|&vi| plc.verts[vi as usize]).collect();
                        pending_loops.push(PendingLoop::new(collapsed, pts, false));
                    }

                    // Handle periodic seam edges if needed (Cylinder3, Cone3, Sphere3 zone, Torus3 belt, etc.)
                    // and classify outer vs inner hole bounds.
                    let sample_n = compute_face_outward_sample(t_indices, plc, outward_is_first, surf.as_ref());
                    let step_surf_id = self.add_surface_from_surface3(surf.as_ref(), sample_n)?;
                    let same_sense = self.compute_same_sense(step_surf_id, sample_n);

                    self.resolve_periodic_seams_and_outer(
                        &f.name,
                        surf.as_ref(),
                        outward_is_first,
                        t_indices,
                        plc,
                        &mut pending_loops,
                        &mut circle_groups,
                        &mut crease_splits,
                        &cx_v_to_b,
                    )?;

                    shell_faces.push(PendingFace {
                        name: f.name.clone(),
                        surface: step_surf_id,
                        same_sense,
                        loops: pending_loops,
                        faceted: is_faceted_face,
                    });
                }

                reg_shells.push((shell_faces, shell_vol6 / 6.0, shell_bb));
            }

            if used_freeform_warn && warned_freeform.insert(rname.clone()) {
                self.warnings.push(format!(
                    "region '{rname}' uses freeform Sweep3/Loft3 surfaces and was exported with a watertight faceted approximation"
                ));
            }
            if used_import_warn && warned_import.insert(rname.clone()) {
                self.warnings.push(format!(
                    "region '{rname}' originates from an imported TaggedPlc mesh without quadric exactness and was exported with watertight faceted PLANE faces"
                ));
            }

            region_raws.push(RegionRaw { name: rname.clone(), shells: reg_shells });
        }

        // Finalize all ClosedCircleGroups (choosing canonical vertex for unlocked groups).
        for g in &mut circle_groups {
            let v_id = match g.seam_vert {
                Some(v) => v,
                None => {
                    let p0 = add3(g.center, mul3(g.u, g.r0));
                    let v = self.find_or_alloc_vertex(p0);
                    g.seam_vert = Some(v);
                    v
                }
            };
            let p_seam = self.verts[v_id];
            let d_u = sub3(p_seam, g.center);
            let (u_fin, v_fin) = if g.is_circle {
                let u_ax = if norm3(d_u) > 1e-15 { unit3(d_u) } else { g.u };
                let v_ax = unit3(cross3(g.normal, u_ax));
                (u_ax, v_ax)
            } else {
                (g.u, g.v)
            };
            let curve = if g.is_circle {
                StepCurve::Circle { center: g.center, u: u_fin, v: v_fin, r: g.r0 }
            } else {
                StepCurve::Ellipse { center: g.center, u: u_fin, v: v_fin, a: g.r0, b: g.r1 }
            };
            let cid = self.add_curve(curve);
            let eid = self.add_edge(v_id, v_id, cid, true);
            g.edge_id = Some(eid);
        }

        // Build concrete sub-edges for all unmerged CreaseIds (honoring any `crease_splits`).
        let mut crease_concrete_edges: Vec<Vec<usize>> = vec![Vec::new(); ne];
        for ei in 0..ne {
            if crease_use_plc_segs[ei] || crease_merged_group[ei].is_some() {
                continue;
            }
            let e = &self.cx.edges3[ei];
            let v0 = cx_v_to_b[e.v0 as usize];
            let v1 = cx_v_to_b[e.v1 as usize];
            let cr = cx3
                .crease(ei as u32)
                .ok_or_else(|| GeomError(format!("STEP export: missing CreaseGeom for edge '{}'", e.name)))?;
            let splits = &crease_splits[ei];
            let sub_edges = self.build_crease_sub_edges(cr, v0, v1, splits)?;
            crease_concrete_edges[ei] = sub_edges;
        }

        // Materialize all PendingFaces into concrete StepBodies.
        fn expand_loop_items(
            pl: &PendingLoop,
            edges: &[StepEdge],
            circle_groups: &[ClosedCircleGroup],
            crease_concrete_edges: &[Vec<usize>],
        ) -> Vec<(usize, bool)> {
            let mut concrete: Vec<(usize, bool)> = Vec::new();
            for &item in &pl.items {
                match item {
                    LoopEdgeRef::Edge(eid, fwd) => concrete.push((eid, fwd)),
                    LoopEdgeRef::MergedCircle { gid, dir } => {
                        let eid = circle_groups[gid].edge_id.expect("finalized circle group");
                        concrete.push((eid, dir));
                    }
                    LoopEdgeRef::Crease { ei, fwd } => {
                        let subs = &crease_concrete_edges[ei];
                        if fwd {
                            for &sub_eid in subs {
                                concrete.push((sub_eid, true));
                            }
                        } else {
                            for &sub_eid in subs.iter().rev() {
                                concrete.push((sub_eid, false));
                            }
                        }
                    }
                }
            }
            if let Some(sm) = &pl.seam_merge {
                let mut edges_b = expand_loop_items(&sm.loop_b, edges, circle_groups, crease_concrete_edges);
                let edge_start = |eid: usize, fwd: bool| if fwd { edges[eid].v0 } else { edges[eid].v1 };
                if let Some(pos_a) = concrete.iter().position(|&(eid, fwd)| edge_start(eid, fwd) == sm.va) {
                    concrete.rotate_left(pos_a);
                }
                if let Some(pos_b) = edges_b.iter().position(|&(eid, fwd)| edge_start(eid, fwd) == sm.vb) {
                    edges_b.rotate_left(pos_b);
                }
                concrete.push((sm.seam_eid, true));
                concrete.extend(edges_b);
                concrete.push((sm.seam_eid, false));
            }
            concrete
        }

        for raw in region_raws {
            let mut shells: Vec<StepShell> = Vec::with_capacity(raw.shells.len());
            for (pfaces, signed_vol, bb) in raw.shells {
                let mut faces = Vec::with_capacity(pfaces.len());
                for pf in pfaces {
                    let mut loops = Vec::with_capacity(pf.loops.len());
                    for pl in pf.loops {
                        let concrete_edges =
                            expand_loop_items(&pl, &self.edges, &circle_groups, &crease_concrete_edges);
                        if !concrete_edges.is_empty() {
                            loops.push(StepLoop { edges: concrete_edges, is_outer: pl.is_outer });
                        }
                    }
                    faces.push(StepFace {
                        name: pf.name,
                        surface: pf.surface,
                        same_sense: pf.same_sense,
                        loops,
                        faceted: pf.faceted,
                    });
                }
                shells.push(StepShell { faces, signed_volume: signed_vol, bbox: bb });
            }
            bodies.extend(assemble_region_bodies(&raw.name, shells));
        }

        Ok(bodies)
    }

    // ------------------------------------------------------------------------
    // Path B: LayerStack Extraction
    // ------------------------------------------------------------------------

    fn build_from_layer_stack(&mut self, region_map: &BTreeMap<(String, usize), u32>) -> GeomResult<Vec<StepBody>> {
        let st = self.cx.stack.as_ref().expect("LayerStack");
        let ov = &st.overlay;
        let nf = self.cx.faces.len();
        let ne = self.cx.edges3.len();

        // Map complex vertices to builder vertices.
        let cx_v_to_b: Vec<usize> = self.cx.vertices.iter().map(|v| self.find_or_alloc_vertex(v.p)).collect();

        // Build one canonical StepEdge per `Edge3` in `cx.edges3`.
        let mut edge3_to_step: Vec<usize> = Vec::with_capacity(ne);
        for (ei, e) in self.cx.edges3.iter().enumerate() {
            let v0 = cx_v_to_b[e.v0 as usize];
            let v1 = cx_v_to_b[e.v1 as usize];
            let eid = match e.geom {
                EdgeGeom::Vertical { .. } | EdgeGeom::Segment { .. } => self.add_line_edge(v0, v1),
                EdgeGeom::Circle { c, r } => {
                    let cw = self.cx.wv(c);
                    let u = unit3(self.cx.wv([1.0, 0.0, 0.0]));
                    let v = unit3(self.cx.wv([0.0, 1.0, 0.0]));
                    let cid = self.add_curve(StepCurve::Circle { center: cw, u, v, r });
                    self.add_edge(v0, v1, cid, true)
                }
                EdgeGeom::Horizontal { edge, z } => {
                    let ed = &ov.edges[edge as usize];
                    let curve = &ov.curves[ed.curve as usize];
                    match *curve {
                        Curve::Line { .. } => self.add_line_edge(v0, v1),
                        Curve::Circle { c, r } => {
                            let cw = self.cx.wv([c[0], c[1], z]);
                            let u = unit3(self.cx.wv([1.0, 0.0, 0.0]));
                            let v = unit3(self.cx.wv([0.0, 1.0, 0.0]));
                            let cid = self.add_curve(StepCurve::Circle { center: cw, u, v, r });
                            self.add_edge(v0, v1, cid, true)
                        }
                        Curve::Ellipse { c, a, b, phi } => {
                            let (sp, cp) = phi.sin_cos();
                            let cw = self.cx.wv([c[0], c[1], z]);
                            let u0 = unit3(self.cx.wv([cp, sp, 0.0]));
                            let v0_ax = unit3(self.cx.wv([-sp, cp, 0.0]));
                            let (u, v, sa, sb) = if a >= b { (u0, v0_ax, a, b) } else { (v0_ax, mul3(u0, -1.0), b, a) };
                            let cid = self.add_curve(StepCurve::Ellipse { center: cw, u, v, a: sa, b: sb });
                            self.add_edge(v0, v1, cid, true)
                        }
                        Curve::QuadraticBezier { p0, p1, p2 } => {
                            let sub = trim_quad_bezier_2d([p0, p1, p2], ed.t0, ed.t1);
                            let mut ctrl: Vec<V3> = sub.into_iter().map(|q| self.cx.wv([q[0], q[1], z])).collect();
                            ctrl[0] = self.verts[v0];
                            *ctrl.last_mut().unwrap() = self.verts[v1];
                            let cid = self.add_curve(StepCurve::BSpline {
                                degree: 2,
                                ctrl,
                                knots: vec![0.0, 1.0],
                                mults: vec![3, 3],
                            });
                            self.add_edge(v0, v1, cid, true)
                        }
                        Curve::CubicBezier { p0, p1, p2, p3 } => {
                            let sub = trim_cubic_bezier_2d([p0, p1, p2, p3], ed.t0, ed.t1);
                            let mut ctrl: Vec<V3> = sub.into_iter().map(|q| self.cx.wv([q[0], q[1], z])).collect();
                            ctrl[0] = self.verts[v0];
                            *ctrl.last_mut().unwrap() = self.verts[v1];
                            let cid = self.add_curve(StepCurve::BSpline {
                                degree: 3,
                                ctrl,
                                knots: vec![0.0, 1.0],
                                mults: vec![4, 4],
                            });
                            self.add_edge(v0, v1, cid, true)
                        }
                    }
                }
            };
            let _ = ei;
            edge3_to_step.push(eid);
        }

        // Index edges per face.
        let mut face_edges3: Vec<Vec<usize>> = vec![Vec::new(); nf];
        for (ei, e) in self.cx.edges3.iter().enumerate() {
            for &fi in &e.faces {
                if (fi as usize) < nf {
                    face_edges3[fi as usize].push(ei);
                }
            }
        }

        // Map (overlay_edge, z_rounded) -> edge3 index for fast Cap/Lateral lookup.
        let mut horiz_lookup: BTreeMap<(u32, i64), usize> = BTreeMap::new();
        let mut horiz_by_edge: BTreeMap<u32, Vec<(f64, usize)>> = BTreeMap::new();
        let mut vert_by_ov_v: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
        let tol_z = self.tol.max(1e-12);
        let z_key = move |z: f64| -> i64 { (z / tol_z).round() as i64 };
        for (ei, e) in self.cx.edges3.iter().enumerate() {
            match e.geom {
                EdgeGeom::Horizontal { edge, z } => {
                    horiz_lookup.insert((edge, z_key(z)), ei);
                    horiz_by_edge.entry(edge).or_default().push((z, ei));
                }
                EdgeGeom::Vertical { vertex, .. } => {
                    vert_by_ov_v.entry(vertex).or_default().push(ei);
                }
                _ => {}
            }
        }
        let z_match_tol = 32.0 * self.tol;
        let find_horiz = |ov_e: u32, z: f64| -> Option<usize> {
            let k = z_key(z);
            for dk in -2..=2 {
                if let Some(&ei) = horiz_lookup.get(&(ov_e, k + dk)) {
                    return Some(ei);
                }
            }
            horiz_by_edge
                .get(&ov_e)
                .and_then(|list| list.iter().find(|&&(ez, _)| (ez - z).abs() <= z_match_tol).map(|&(_, ei)| ei))
        };

        // Pre-create seam edges for closed Lateral walls and Quadric CylSide / ConeSide faces
        // so adjacent faces/solids share them deterministically.
        let mut closed_lat_seam: BTreeMap<usize, usize> = BTreeMap::new();
        let mut quadric_seam: BTreeMap<usize, (usize, Option<usize>)> = BTreeMap::new();

        for (fi, f) in self.cx.faces.iter().enumerate() {
            if f.first == f.second {
                continue;
            }
            match f.geom {
                FaceGeom::Lateral { edge, z0, z1 } => {
                    let ov_e = &ov.edges[edge as usize];
                    if ov_e.v0 == ov_e.v1 {
                        let (zlo, zhi) = (z0.min(z1), z0.max(z1));
                        let eb = find_horiz(edge, zlo).ok_or_else(|| {
                            GeomError(format!("STEP export: missing bottom edge on closed lateral '{}'", f.name))
                        })?;
                        let et = find_horiz(edge, zhi).ok_or_else(|| {
                            GeomError(format!("STEP export: missing top edge on closed lateral '{}'", f.name))
                        })?;
                        let vb = self.edges[edge3_to_step[eb]].v0;
                        let vt = self.edges[edge3_to_step[et]].v0;
                        let seam = self.add_line_edge(vb, vt);
                        closed_lat_seam.insert(fi, seam);
                    }
                }
                FaceGeom::Quadric(Body::CylSide { c, r, h, .. }) => {
                    let inc = &face_edges3[fi];
                    let e_bot = inc
                        .iter()
                        .copied()
                        .find(|&ei| matches!(self.cx.edges3[ei].geom, EdgeGeom::Circle { c: ec, .. } if (ec[2] - c[2]).abs() <= 64.0 * self.tol))
                        .ok_or_else(|| GeomError(format!("STEP export: missing bottom circle on CylSide '{}'", f.name)))?;
                    let e_top = inc
                        .iter()
                        .copied()
                        .find(|&ei| matches!(self.cx.edges3[ei].geom, EdgeGeom::Circle { c: ec, .. } if (ec[2] - (c[2] + h)).abs() <= 64.0 * self.tol))
                        .ok_or_else(|| GeomError(format!("STEP export: missing top circle on CylSide '{}'", f.name)))?;
                    let _ = r;
                    let vb = self.edges[edge3_to_step[e_bot]].v0;
                    let vt = self.edges[edge3_to_step[e_top]].v0;
                    let seam = self.add_line_edge(vb, vt);
                    quadric_seam.insert(fi, (seam, None));
                }
                FaceGeom::Quadric(Body::ConeSide { c, r0, r1, h, .. }) => {
                    let inc = &face_edges3[fi];
                    if r0 > 0.0 && r1 > 0.0 {
                        let e_bot = inc
                            .iter()
                            .copied()
                            .find(|&ei| matches!(self.cx.edges3[ei].geom, EdgeGeom::Circle { c: ec, .. } if (ec[2] - c[2]).abs() <= 64.0 * self.tol))
                            .ok_or_else(|| GeomError(format!("STEP export: missing bottom circle on ConeSide '{}'", f.name)))?;
                        let e_top = inc
                            .iter()
                            .copied()
                            .find(|&ei| matches!(self.cx.edges3[ei].geom, EdgeGeom::Circle { c: ec, .. } if (ec[2] - (c[2] + h)).abs() <= 64.0 * self.tol))
                            .ok_or_else(|| GeomError(format!("STEP export: missing top circle on ConeSide '{}'", f.name)))?;
                        let vb = self.edges[edge3_to_step[e_bot]].v0;
                        let vt = self.edges[edge3_to_step[e_top]].v0;
                        let seam = self.add_line_edge(vb, vt);
                        quadric_seam.insert(fi, (seam, None));
                    } else if r0 > 0.0 {
                        let e_bot = inc[0];
                        let vb = self.edges[edge3_to_step[e_bot]].v0;
                        let v_apex = self.find_or_alloc_vertex(self.cx.wv([c[0], c[1], c[2] + h]));
                        let seam = self.add_line_edge(vb, v_apex);
                        quadric_seam.insert(fi, (seam, Some(v_apex)));
                    } else if r1 > 0.0 {
                        let e_top = inc[0];
                        let vt = self.edges[edge3_to_step[e_top]].v0;
                        let v_apex = self.find_or_alloc_vertex(self.cx.wv(c));
                        let seam = self.add_line_edge(v_apex, vt);
                        quadric_seam.insert(fi, (seam, Some(v_apex)));
                    }
                }
                _ => {}
            }
        }

        let mut bodies: Vec<StepBody> = Vec::with_capacity(region_map.len());
        let p0_ref = self.cx.regions.first().map(|r| self.cx.iv(r.bbox.center())).unwrap_or([0.0; 3]);

        for ((rname, _), &rid) in region_map {
            let mut reg_faces: BTreeMap<usize, bool> = BTreeMap::new();
            for (fi, f) in self.cx.faces.iter().enumerate() {
                if f.first == f.second {
                    continue;
                }
                if f.first == Some(rid) {
                    reg_faces.insert(fi, true);
                } else if f.second == Some(rid) {
                    reg_faces.insert(fi, false);
                }
            }
            if reg_faces.is_empty() {
                continue;
            }

            let comps = connected_face_components_edges3(self.cx, &reg_faces);
            let mut shells: Vec<StepShell> = Vec::with_capacity(comps.len());

            for comp in comps {
                let mut step_faces: Vec<StepFace> = Vec::new();
                let mut vol_flux = 0.0_f64;
                let mut bb = Aabb::EMPTY;

                for &fi in &comp {
                    let f = &self.cx.faces[fi];
                    let outward_is_first = reg_faces[&fi];
                    let sign = if outward_is_first { 1.0 } else { -1.0 };
                    bb = bb.union(&f.bbox);

                    // Divergence-theorem signed volume contribution (same exact formula as check_geom3).
                    let dv = match f.geom {
                        FaceGeom::Lateral { edge, z0, z1 } => {
                            let e = &ov.edges[edge as usize];
                            let c = &ov.curves[e.curve as usize];
                            (z1 - z0) * c.green(e.t0, e.t1, [p0_ref[0], p0_ref[1]]) / 3.0
                        }
                        FaceGeom::Cap { z, .. } => (z - p0_ref[2]) * f.area / 3.0,
                        FaceGeom::Quadric(b) => b.volume_flux(p0_ref),
                        FaceGeom::Planar { .. } => 0.0,
                    };
                    let hand = crate::scene::axis_handedness(self.cx.axis);
                    vol_flux += sign * dv * hand.abs();
                    // Wait: for axis_handedness == -1 (Axis::Y), volume is still positive for outward faces
                    // because `dv` is computed in internal `(u, v, z)` frame with internal `first`/`second`!

                    match f.geom {
                        FaceGeom::Quadric(Body::Sphere { c, r }) => {
                            let cw = self.cx.wv(c);
                            let surf = Sphere3::new(cw, r, !outward_is_first);
                            let expanded = self.expand_closed_surface_face(&f.name, &surf, true, false)?;
                            for pf in expanded {
                                step_faces.push(self.materialize_pending_face_simple(pf));
                            }
                        }
                        FaceGeom::Quadric(Body::Torus { c, big, small }) => {
                            let pose = self.sweep_axis_pose(c);
                            let surf = Torus3::new(pose, big, small, !outward_is_first);
                            let expanded = self.expand_closed_surface_face(&f.name, &surf, true, false)?;
                            for pf in expanded {
                                step_faces.push(self.materialize_pending_face_simple(pf));
                            }
                        }
                        FaceGeom::Quadric(Body::Disk { c, up, .. }) => {
                            let n_int = [0.0, 0.0, if up { 1.0 } else { -1.0 }];
                            let n_w = mul3(unit3(self.cx.wv(n_int)), sign);
                            let origin_w = self.cx.wv(c);
                            let sid = self.add_surface_plane(origin_w, n_w);
                            let ei = face_edges3[fi][0];
                            let circ_n = unit3(cross3(self.cx.wv([1.0, 0.0, 0.0]), self.cx.wv([0.0, 1.0, 0.0])));
                            let fwd = dot3(circ_n, n_w) > 0.0;
                            step_faces.push(StepFace {
                                name: f.name.clone(),
                                surface: sid,
                                same_sense: true,
                                loops: vec![StepLoop { edges: vec![(edge3_to_step[ei], fwd)], is_outer: true }],
                                faceted: false,
                            });
                        }
                        FaceGeom::Quadric(Body::Annulus { c, r_in, r_out, up }) => {
                            let n_int = [0.0, 0.0, if up { 1.0 } else { -1.0 }];
                            let n_w = mul3(unit3(self.cx.wv(n_int)), sign);
                            let origin_w = self.cx.wv(c);
                            let sid = self.add_surface_plane(origin_w, n_w);
                            let circ_n = unit3(cross3(self.cx.wv([1.0, 0.0, 0.0]), self.cx.wv([0.0, 1.0, 0.0])));
                            let outer_fwd = dot3(circ_n, n_w) > 0.0;
                            let mut e_out = None;
                            let mut e_in = None;
                            for &ei in &face_edges3[fi] {
                                if let EdgeGeom::Circle { r, .. } = self.cx.edges3[ei].geom {
                                    if (r - r_out).abs() <= (r - r_in).abs() {
                                        e_out = Some(ei);
                                    } else {
                                        e_in = Some(ei);
                                    }
                                }
                            }
                            let mut loops = Vec::new();
                            if let Some(eo) = e_out {
                                loops.push(StepLoop { edges: vec![(edge3_to_step[eo], outer_fwd)], is_outer: true });
                            }
                            if let Some(ei) = e_in {
                                loops.push(StepLoop { edges: vec![(edge3_to_step[ei], !outer_fwd)], is_outer: false });
                            }
                            step_faces.push(StepFace {
                                name: f.name.clone(),
                                surface: sid,
                                same_sense: true,
                                loops,
                                faceted: false,
                            });
                        }
                        FaceGeom::Quadric(Body::CylSide { c, r, h, inward }) => {
                            let pose = self.sweep_axis_pose(c);
                            let surf = Cylinder3::circular(pose, r, 0.0, h, inward);
                            let p_mid = surf.eval([0.5, 0.5 * h]);
                            let n_out = mul3(surf.normal(p_mid), sign);
                            let sid = self.add_surface_from_surface3(&surf, Some((p_mid, n_out)))?;
                            let same_sense = self.compute_same_sense(sid, Some((p_mid, n_out)));
                            let inc = &face_edges3[fi];
                            let e_bot = inc
                                .iter()
                                .copied()
                                .find(|&ei| matches!(self.cx.edges3[ei].geom, EdgeGeom::Circle { c: ec, .. } if (ec[2] - c[2]).abs() <= 64.0 * self.tol))
                                .unwrap();
                            let e_top = inc
                                .iter()
                                .copied()
                                .find(|&ei| matches!(self.cx.edges3[ei].geom, EdgeGeom::Circle { c: ec, .. } if (ec[2] - (c[2] + h)).abs() <= 64.0 * self.tol))
                                .unwrap();
                            let seam = quadric_seam[&fi].0;
                            let tan_bot = unit3(self.cx.wv([0.0, 1.0, 0.0]));
                            let up_w = unit3(self.cx.wv([0.0, 0.0, 1.0]));
                            let n_at_0 = mul3(unit3(self.cx.wv([1.0, 0.0, 0.0])), if inward { -sign } else { sign });
                            let bot_fwd = dot3(cross3(tan_bot, up_w), n_at_0) > 0.0;
                            let edges = vec![
                                (edge3_to_step[e_bot], bot_fwd),
                                (seam, true),
                                (edge3_to_step[e_top], !bot_fwd),
                                (seam, false),
                            ];
                            step_faces.push(StepFace {
                                name: f.name.clone(),
                                surface: sid,
                                same_sense,
                                loops: vec![StepLoop { edges, is_outer: true }],
                                faceted: false,
                            });
                        }
                        FaceGeom::Quadric(Body::ConeSide { c, r0, r1, h, flip }) => {
                            let pose = self.sweep_axis_pose(c);
                            let surf = Cone3::new(pose, r0, r1, h, flip);
                            let p_mid = surf.eval([0.0, 0.5]);
                            let n_out = mul3(surf.normal(p_mid), sign);
                            let sid = self.add_surface_from_surface3(&surf, Some((p_mid, n_out)))?;
                            let same_sense = self.compute_same_sense(sid, Some((p_mid, n_out)));
                            let inc = &face_edges3[fi];
                            let (seam, _) = quadric_seam[&fi];
                            let tan_0 = unit3(self.cx.wv([0.0, 1.0, 0.0]));
                            let s_dir = unit3(self.cx.wv([r1 - r0, 0.0, h]));
                            let n_at_0 = mul3(unit3(self.cx.wv([h, 0.0, r0 - r1])), if flip { -sign } else { sign });
                            let bot_fwd = dot3(cross3(tan_0, s_dir), n_at_0) > 0.0;
                            let edges = if r0 > 0.0 && r1 > 0.0 {
                                let e_bot = inc
                                    .iter()
                                    .copied()
                                    .find(|&ei| matches!(self.cx.edges3[ei].geom, EdgeGeom::Circle { c: ec, .. } if (ec[2] - c[2]).abs() <= 64.0 * self.tol))
                                    .unwrap();
                                let e_top = inc
                                    .iter()
                                    .copied()
                                    .find(|&ei| matches!(self.cx.edges3[ei].geom, EdgeGeom::Circle { c: ec, .. } if (ec[2] - (c[2] + h)).abs() <= 64.0 * self.tol))
                                    .unwrap();
                                vec![
                                    (edge3_to_step[e_bot], bot_fwd),
                                    (seam, true),
                                    (edge3_to_step[e_top], !bot_fwd),
                                    (seam, false),
                                ]
                            } else if r0 > 0.0 {
                                let e_bot = inc[0];
                                vec![(edge3_to_step[e_bot], bot_fwd), (seam, true), (seam, false)]
                            } else {
                                let e_top = inc[0];
                                vec![(seam, true), (edge3_to_step[e_top], !bot_fwd), (seam, false)]
                            };
                            step_faces.push(StepFace {
                                name: f.name.clone(),
                                surface: sid,
                                same_sense,
                                loops: vec![StepLoop { edges, is_outer: true }],
                                faceted: false,
                            });
                        }
                        FaceGeom::Cap { cell, z } => {
                            let n_w = mul3(unit3(self.cx.wv([0.0, 0.0, 1.0])), sign);
                            let origin_w = self.cx.wv([self.cx.origin[0], self.cx.origin[1], z]);
                            let sid = self.add_surface_plane(origin_w, n_w);
                            let loop_base_n = unit3(cross3(self.cx.wv([1.0, 0.0, 0.0]), self.cx.wv([0.0, 1.0, 0.0])));
                            let flip_loop = dot3(loop_base_n, n_w) < 0.0;

                            // Group loops by outer parent (in case cell has disjoint outer islands).
                            let cell_loops = &ov.regions[cell as usize].loops;
                            let mut outer_groups: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
                            let mut standalone_outers: Vec<u32> = Vec::new();
                            for &li in cell_loops {
                                let lp = &ov.loops[li as usize];
                                if lp.area >= 0.0 {
                                    standalone_outers.push(li);
                                    outer_groups.entry(li).or_default();
                                }
                            }
                            for &li in cell_loops {
                                let lp = &ov.loops[li as usize];
                                if lp.area < 0.0 {
                                    let parent = lp.outer.unwrap_or_else(|| standalone_outers[0]);
                                    outer_groups.entry(parent).or_default().push(li);
                                }
                            }
                            for (o_idx, (outer_li, hole_lis)) in outer_groups.into_iter().enumerate() {
                                let mut face_loops = Vec::with_capacity(1 + hole_lis.len());
                                let build_cap_loop = |li: u32, is_outer: bool| -> GeomResult<StepLoop> {
                                    let ov_edges = &ov.loops[li as usize].edges;
                                    let mut out = Vec::with_capacity(ov_edges.len());
                                    if !flip_loop {
                                        for &(e2, fwd2) in ov_edges {
                                            let ei = find_horiz(e2, z).ok_or_else(|| {
                                                GeomError(format!(
                                                    "STEP export: missing horizontal edge {e2} at z={z} on '{}'",
                                                    f.name
                                                ))
                                            })?;
                                            out.push((edge3_to_step[ei], fwd2));
                                        }
                                    } else {
                                        for &(e2, fwd2) in ov_edges.iter().rev() {
                                            let ei = find_horiz(e2, z).ok_or_else(|| {
                                                GeomError(format!(
                                                    "STEP export: missing horizontal edge {e2} at z={z} on '{}'",
                                                    f.name
                                                ))
                                            })?;
                                            out.push((edge3_to_step[ei], !fwd2));
                                        }
                                    }
                                    Ok(StepLoop { edges: out, is_outer })
                                };
                                face_loops.push(build_cap_loop(outer_li, true)?);
                                for hli in hole_lis {
                                    face_loops.push(build_cap_loop(hli, false)?);
                                }
                                let fname = if o_idx == 0 { f.name.clone() } else { format!("{}_{o_idx}", f.name) };
                                step_faces.push(StepFace {
                                    name: fname,
                                    surface: sid,
                                    same_sense: true,
                                    loops: face_loops,
                                    faceted: false,
                                });
                            }
                        }
                        FaceGeom::Lateral { edge, z0, z1 } => {
                            let (zlo, zhi) = (z0.min(z1), z0.max(z1));
                            let ed = &ov.edges[edge as usize];
                            let c = &ov.curves[ed.curve as usize];
                            let tm = 0.5 * (ed.t0 + ed.t1);
                            let qm = c.eval(tm);
                            let pm_w = self.cx.wv([qm[0], qm[1], 0.5 * (zlo + zhi)]);
                            let n2 = ov.edge_normal(edge, tm);
                            let n_w = mul3(unit3(self.cx.wv([n2[0], n2[1], 0.0])), sign);

                            // Build exact STEP surface directly from the world curve + sweep axis.
                            let sid = self.add_lateral_surface(c, ed.t0, ed.t1, zlo, n_w)?;
                            let same_sense = self.compute_same_sense(sid, Some((pm_w, n_w)));

                            let d2 = c.deriv(tm);
                            let tan_w = unit3(self.cx.wv([d2[0], d2[1], 0.0]));
                            let up_w = unit3(self.cx.wv([0.0, 0.0, 1.0]));
                            let bot_fwd = dot3(cross3(tan_w, up_w), n_w) > 0.0;

                            let e_bot = find_horiz(edge, zlo).ok_or_else(|| {
                                GeomError(format!("STEP export: missing bottom edge on lateral '{}'", f.name))
                            })?;
                            let e_top = find_horiz(edge, zhi).ok_or_else(|| {
                                GeomError(format!("STEP export: missing top edge on lateral '{}'", f.name))
                            })?;

                            let loop_edges = if ed.v0 == ed.v1 {
                                let seam = closed_lat_seam[&fi];
                                vec![
                                    (edge3_to_step[e_bot], bot_fwd),
                                    (seam, true),
                                    (edge3_to_step[e_top], !bot_fwd),
                                    (seam, false),
                                ]
                            } else {
                                let collect_vert_chain = |ov_v: u32, ascending: bool| -> Vec<(usize, bool)> {
                                    let mut vs: Vec<(f64, usize)> = vert_by_ov_v
                                        .get(&ov_v)
                                        .into_iter()
                                        .flatten()
                                        .filter_map(|&ei| {
                                            if let EdgeGeom::Vertical { z0: vz0, z1: vz1, .. } = self.cx.edges3[ei].geom
                                            {
                                                let (lo, hi) = (vz0.min(vz1), vz0.max(vz1));
                                                if lo >= zlo - 16.0 * self.tol && hi <= zhi + 16.0 * self.tol {
                                                    return Some((lo, ei));
                                                }
                                            }
                                            None
                                        })
                                        .collect();
                                    vs.sort_by(|a, b| a.0.total_cmp(&b.0));
                                    if !ascending {
                                        vs.reverse();
                                    }
                                    vs.into_iter()
                                        .map(|(_, ei)| {
                                            let e3 = &self.cx.edges3[ei];
                                            let up = match e3.geom {
                                                EdgeGeom::Vertical { z0: vz0, z1: vz1, .. } => vz1 >= vz0,
                                                _ => true,
                                            };
                                            (edge3_to_step[ei], if ascending { up } else { !up })
                                        })
                                        .collect()
                                };

                                let mut edges = Vec::new();
                                if bot_fwd {
                                    edges.push((edge3_to_step[e_bot], true));
                                    edges.extend(collect_vert_chain(ed.v1, true));
                                    edges.push((edge3_to_step[e_top], false));
                                    edges.extend(collect_vert_chain(ed.v0, false));
                                } else {
                                    edges.push((edge3_to_step[e_bot], false));
                                    edges.extend(collect_vert_chain(ed.v0, true));
                                    edges.push((edge3_to_step[e_top], true));
                                    edges.extend(collect_vert_chain(ed.v1, false));
                                }
                                edges
                            };

                            step_faces.push(StepFace {
                                name: f.name.clone(),
                                surface: sid,
                                same_sense,
                                loops: vec![StepLoop { edges: loop_edges, is_outer: true }],
                                faceted: false,
                            });
                        }
                        FaceGeom::Quadric(Body::Cone { .. }) | FaceGeom::Planar { .. } => {
                            return Err(GeomError("unexpected Planar or Quadric(Cone) in LayerStack".into()));
                        }
                    }
                }
                shells.push(StepShell { faces: step_faces, signed_volume: vol_flux, bbox: bb });
            }
            bodies.extend(assemble_region_bodies(rname, shells));
        }

        Ok(bodies)
    }

    fn add_lateral_surface(&mut self, c: &Curve, t0: f64, t1: f64, z0: f64, outward_n_mid: V3) -> GeomResult<usize> {
        match *c {
            Curve::Line { o, d } => {
                let ow = self.cx.wv([o[0], o[1], z0]);
                let _ = d;
                Ok(self.add_surface_plane(ow, outward_n_mid))
            }
            Curve::Circle { c: cc, r } => {
                let pose = self.sweep_axis_pose([cc[0], cc[1], 0.0]);
                Ok(self.add_surface(StepSurface::Cylinder { origin: pose.origin, x: pose.axes[0], z: pose.axes[2], r }))
            }
            Curve::Ellipse { c: cc, a, b, phi } => {
                let (sp, cp) = phi.sin_cos();
                let cw = self.cx.wv([cc[0], cc[1], z0]);
                let u0 = unit3(self.cx.wv([cp, sp, 0.0]));
                let v0 = unit3(self.cx.wv([-sp, cp, 0.0]));
                let (u, v, sa, sb) = if a >= b { (u0, v0, a, b) } else { (v0, mul3(u0, -1.0), b, a) };
                let dir = unit3(self.cx.wv([0.0, 0.0, 1.0]));
                Ok(self.add_surface(StepSurface::Extrusion {
                    profile: StepCurve::Ellipse { center: cw, u, v, a: sa, b: sb },
                    dir,
                }))
            }
            Curve::QuadraticBezier { p0, p1, p2 } => {
                let sub = trim_quad_bezier_2d([p0, p1, p2], t0, t1);
                let ctrl: Vec<V3> = sub.into_iter().map(|q| self.cx.wv([q[0], q[1], z0])).collect();
                let dir = unit3(self.cx.wv([0.0, 0.0, 1.0]));
                Ok(self.add_surface(StepSurface::Extrusion {
                    profile: StepCurve::BSpline { degree: 2, ctrl, knots: vec![0.0, 1.0], mults: vec![3, 3] },
                    dir,
                }))
            }
            Curve::CubicBezier { p0, p1, p2, p3 } => {
                let sub = trim_cubic_bezier_2d([p0, p1, p2, p3], t0, t1);
                let ctrl: Vec<V3> = sub.into_iter().map(|q| self.cx.wv([q[0], q[1], z0])).collect();
                let dir = unit3(self.cx.wv([0.0, 0.0, 1.0]));
                Ok(self.add_surface(StepSurface::Extrusion {
                    profile: StepCurve::BSpline { degree: 3, ctrl, knots: vec![0.0, 1.0], mults: vec![4, 4] },
                    dir,
                }))
            }
        }
    }

    // ------------------------------------------------------------------------
    // Path C: Pure Polyhedral Planar Extraction (`planar.rs`)
    // ------------------------------------------------------------------------

    fn build_from_planar(&mut self, region_map: &BTreeMap<(String, usize), u32>) -> GeomResult<Vec<StepBody>> {
        let nf = self.cx.faces.len();
        let ne = self.cx.edges3.len();

        let cx_v_to_b: Vec<usize> = self.cx.vertices.iter().map(|v| self.find_or_alloc_vertex(v.p)).collect();
        let mut edge3_to_step: Vec<usize> = Vec::with_capacity(ne);
        for e in &self.cx.edges3 {
            let v0 = cx_v_to_b[e.v0 as usize];
            let v1 = cx_v_to_b[e.v1 as usize];
            edge3_to_step.push(self.add_line_edge(v0, v1));
        }

        let mut face_edges3: Vec<Vec<usize>> = vec![Vec::new(); nf];
        for (ei, e) in self.cx.edges3.iter().enumerate() {
            for &fi in &e.faces {
                if (fi as usize) < nf {
                    face_edges3[fi as usize].push(ei);
                }
            }
        }

        let mut bodies: Vec<StepBody> = Vec::with_capacity(region_map.len());
        let p0_ref = self.cx.regions.first().map(|r| self.cx.iv(r.bbox.center())).unwrap_or([0.0; 3]);

        for ((rname, _), &rid) in region_map {
            let mut reg_faces: BTreeMap<usize, bool> = BTreeMap::new();
            for (fi, f) in self.cx.faces.iter().enumerate() {
                if f.first == f.second {
                    continue;
                }
                if f.first == Some(rid) {
                    reg_faces.insert(fi, true);
                } else if f.second == Some(rid) {
                    reg_faces.insert(fi, false);
                }
            }
            if reg_faces.is_empty() {
                continue;
            }

            let comps = connected_face_components_edges3(self.cx, &reg_faces);
            let mut shells: Vec<StepShell> = Vec::with_capacity(comps.len());

            for comp in comps {
                let mut step_faces: Vec<StepFace> = Vec::new();
                let mut vol_flux = 0.0_f64;
                let mut bb = Aabb::EMPTY;

                for &fi in &comp {
                    let f = &self.cx.faces[fi];
                    let outward_is_first = reg_faces[&fi];
                    let sign = if outward_is_first { 1.0 } else { -1.0 };
                    bb = bb.union(&f.bbox);

                    let FaceGeom::Planar { plane, cell } = f.geom else {
                        return Err(GeomError(format!("STEP export: non-planar face '{}' in planar complex", f.name)));
                    };
                    let pd = &self.cx.planar[plane as usize];
                    vol_flux += sign * ((pd.d - dot3(pd.n, p0_ref)) * f.area / 3.0);

                    let n_w = mul3(unit3(self.cx.wv(pd.n)), sign);
                    let o_w = self.cx.wv(pd.o);
                    let sid = self.add_surface_plane(o_w, n_w);

                    // Match each incident Edge3 segment onto `pd.cx` cell loops so outer vs hole loops
                    // and edge order are preserved even at pinched vertices.
                    let loops = build_planar_face_loops(
                        self.cx,
                        pd,
                        cell,
                        &face_edges3[fi],
                        &edge3_to_step,
                        outward_is_first,
                        self.tol,
                    )?;
                    step_faces.push(StepFace {
                        name: f.name.clone(),
                        surface: sid,
                        same_sense: true,
                        loops,
                        faceted: false,
                    });
                }
                shells.push(StepShell { faces: step_faces, signed_volume: vol_flux, bbox: bb });
            }
            bodies.extend(assemble_region_bodies(rname, shells));
        }

        Ok(bodies)
    }

    // ------------------------------------------------------------------------
    // Shared Surface, Curve & Periodic Decomposition Helpers
    // ------------------------------------------------------------------------

    fn sweep_axis_pose(&self, origin_int: V3) -> Pose3 {
        let e0 = unit3(self.cx.wv([1.0, 0.0, 0.0]));
        let e2 = unit3(self.cx.wv([0.0, 0.0, 1.0]));
        let e1 = unit3(cross3(e2, e0));
        Pose3 { origin: self.cx.wv(origin_int), axes: [e0, e1, e2], scale: 1.0 }
    }

    fn add_surface_plane(&mut self, origin: V3, normal: V3) -> usize {
        let nu = unit3(normal);
        let (u, _v) = ortho_basis_plane(nu);
        self.add_surface(StepSurface::Plane { origin, u, n: nu })
    }

    fn add_surface_from_surface3(&mut self, surf: &dyn Surface3, sample: Option<(V3, V3)>) -> GeomResult<usize> {
        let any = surf.as_any();
        if let Some(p) = any.downcast_ref::<Plane3>() {
            let n = if let Some((_, out_n)) = sample {
                if dot3(p.n, out_n) >= 0.0 {
                    p.n
                } else {
                    mul3(p.n, -1.0)
                }
            } else {
                p.n
            };
            return Ok(self.add_surface_plane(p.origin, n));
        }
        if let Some(c) = any.downcast_ref::<Cylinder3>() {
            if c.is_circular() {
                let r = c.rx * c.pose.scale;
                return Ok(self.add_surface(StepSurface::Cylinder {
                    origin: c.pose.origin,
                    x: unit3(c.pose.axes[0]),
                    z: unit3(c.pose.axes[2]),
                    r,
                }));
            }
            let a = c.rx * c.pose.scale;
            let b = c.ry * c.pose.scale;
            let (u, v, sa, sb) = if a >= b {
                (unit3(c.pose.axes[0]), unit3(c.pose.axes[1]), a, b)
            } else {
                (unit3(c.pose.axes[1]), mul3(unit3(c.pose.axes[0]), -1.0), b, a)
            };
            let dir = unit3(c.pose.axes[2]);
            return Ok(self.add_surface(StepSurface::Extrusion {
                profile: StepCurve::Ellipse { center: c.pose.origin, u, v, a: sa, b: sb },
                dir,
            }));
        }
        if let Some(k) = any.downcast_ref::<Cone3>() {
            let r0_w = k.r0 * k.pose.scale;
            let r1_w = k.r1 * k.pose.scale;
            let h_w = k.h * k.pose.scale;
            let dr = (r1_w - r0_w).abs();
            if dr <= 1e-12 * h_w.abs().max(r0_w).max(r1_w).max(1e-30) {
                return Ok(self.add_surface(StepSurface::Cylinder {
                    origin: k.pose.origin,
                    x: unit3(k.pose.axes[0]),
                    z: unit3(k.pose.axes[2]),
                    r: 0.5 * (r0_w + r1_w),
                }));
            }
            let x = unit3(k.pose.axes[0]);
            let (origin, z_widen, r_small) = if r1_w >= r0_w {
                let z = if k.h >= 0.0 { k.pose.axes[2] } else { mul3(k.pose.axes[2], -1.0) };
                (k.pose.apply([0.0, 0.0, 0.0]), unit3(z), r0_w)
            } else {
                let z = if k.h >= 0.0 { mul3(k.pose.axes[2], -1.0) } else { k.pose.axes[2] };
                (k.pose.apply([0.0, 0.0, k.h]), unit3(z), r1_w)
            };
            let semi_angle = dr.atan2(h_w.abs());
            return Ok(self.add_surface(StepSurface::Cone { origin, x, z: z_widen, r: r_small.max(0.0), semi_angle }));
        }
        if let Some(s) = any.downcast_ref::<Sphere3>() {
            return Ok(self.add_surface(StepSurface::Sphere {
                center: s.center,
                x: [1.0, 0.0, 0.0],
                z: [0.0, 0.0, 1.0],
                r: s.r,
            }));
        }
        if let Some(t) = any.downcast_ref::<Torus3>() {
            return Ok(self.add_surface(StepSurface::Torus {
                origin: t.pose.origin,
                x: unit3(t.pose.axes[0]),
                z: unit3(t.pose.axes[2]),
                major: t.major * t.pose.scale,
                minor: t.minor * t.pose.scale,
            }));
        }
        if let Some(ex) = any.downcast_ref::<Extrude3>() {
            let z0 = ex.z0;
            let dir = unit3(ex.pose.axes[2]);
            let prof = match ex.seg {
                ExtrudeWall2d::Line2 { p0, p1 } => {
                    if ex.taper_rad == 0.0 {
                        let ow = ex.pose.apply([p0[0], p0[1], z0]);
                        let d = sub2(p1, p0);
                        let n = unit3(ex.pose.apply_dir([d[1], -d[0], 0.0]));
                        let n_out = sample.map_or(n, |(_, on)| if dot3(n, on) >= 0.0 { n } else { mul3(n, -1.0) });
                        return Ok(self.add_surface_plane(ow, n_out));
                    }
                    let pw = ex.pose.apply([p0[0], p0[1], z0]);
                    let n_out = sample.map_or(ex.normal(pw), |(_, on)| on);
                    return Ok(self.add_surface_plane(pw, n_out));
                }
                ExtrudeWall2d::Arc2 { c, r, .. } => {
                    if ex.taper_rad == 0.0 {
                        return Ok(self.add_surface(StepSurface::Cylinder {
                            origin: ex.pose.apply([c[0], c[1], 0.0]),
                            x: unit3(ex.pose.axes[0]),
                            z: dir,
                            r: r * ex.pose.scale,
                        }));
                    }
                    let off = (ex.z1 - ex.z0) * ex.taper_rad.tan();
                    let cone = Cone3::new(
                        Pose3 { origin: ex.pose.apply([c[0], c[1], z0]), ..ex.pose },
                        r,
                        (r - off).max(0.0),
                        ex.z1 - ex.z0,
                        ex.inward,
                    );
                    return self.add_surface_from_surface3(&cone, sample);
                }
                ExtrudeWall2d::Ell2 { c, a, b, phi } | ExtrudeWall2d::EllArc2 { c, a, b, phi, .. }
                    if ex.taper_rad.abs() <= 1e-12 =>
                {
                    let (sp, cp) = phi.sin_cos();
                    let u0 = unit3(ex.pose.apply_dir([cp, sp, 0.0]));
                    let v0 = unit3(ex.pose.apply_dir([-sp, cp, 0.0]));
                    let sa = a * ex.pose.scale;
                    let sb = b * ex.pose.scale;
                    let (u, v, r1, r2) = if sa >= sb { (u0, v0, sa, sb) } else { (v0, mul3(u0, -1.0), sb, sa) };
                    StepCurve::Ellipse { center: ex.pose.apply([c[0], c[1], z0]), u, v, a: r1, b: r2 }
                }
                ExtrudeWall2d::Quad2 { p } if ex.taper_rad.abs() <= 1e-12 => {
                    let ctrl = p.iter().map(|q| ex.pose.apply([q[0], q[1], z0])).collect();
                    StepCurve::BSpline { degree: 2, ctrl, knots: vec![0.0, 1.0], mults: vec![3, 3] }
                }
                ExtrudeWall2d::Cubic2 { p } if ex.taper_rad.abs() <= 1e-12 => {
                    let ctrl = p.iter().map(|q| ex.pose.apply([q[0], q[1], z0])).collect();
                    StepCurve::BSpline { degree: 3, ctrl, knots: vec![0.0, 1.0], mults: vec![4, 4] }
                }
                _ => {
                    return Err(GeomError(
                        "STEP export: tapered non-circular Extrude3 requires faceted fallback".into(),
                    ));
                }
            };
            return Ok(self.add_surface(StepSurface::Extrusion { profile: prof, dir }));
        }
        if let Some(rv) = any.downcast_ref::<RevolvedCurve3>() {
            let meridian = extrude_wall_to_meridian_curve(&rv.pose, &rv.seg)?;
            return Ok(self.add_surface(StepSurface::Revolution {
                meridian,
                origin: rv.pose.origin,
                axis: unit3(rv.pose.axes[2]),
            }));
        }
        Err(GeomError(format!("STEP export: unsupported analytic surface kind '{}'", surf.kind_name())))
    }

    fn compute_same_sense(&self, sid: usize, sample: Option<(V3, V3)>) -> bool {
        let Some((p, outward_n)) = sample else {
            return true;
        };
        let nat_n = self.step_surface_natural_normal(sid, p);
        if norm3(nat_n) <= 1e-12 {
            return true;
        }
        dot3(nat_n, outward_n) >= 0.0
    }

    fn step_surface_natural_normal(&self, sid: usize, p: V3) -> V3 {
        match &self.surfaces[sid] {
            StepSurface::Plane { n, .. } => *n,
            StepSurface::Cylinder { origin, z, .. } => {
                let d = sub3(p, *origin);
                let rad = sub3(d, mul3(*z, dot3(d, *z)));
                unit3(rad)
            }
            StepSurface::Cone { origin, z, semi_angle, .. } => {
                let d = sub3(p, *origin);
                let z_proj = dot3(d, *z);
                let rad = sub3(d, mul3(*z, z_proj));
                let rho = norm3(rad);
                let r_hat = if rho > 1e-15 { mul3(rad, 1.0 / rho) } else { [1.0, 0.0, 0.0] };
                let (sa, ca) = semi_angle.sin_cos();
                unit3(sub3(mul3(r_hat, ca), mul3(*z, sa)))
            }
            StepSurface::Sphere { center, .. } => unit3(sub3(p, *center)),
            StepSurface::Torus { origin, z, major, .. } => {
                let d = sub3(p, *origin);
                let z_comp = dot3(d, *z);
                let rad = sub3(d, mul3(*z, z_comp));
                let rho = norm3(rad);
                let r_hat = if rho > 1e-15 { mul3(rad, 1.0 / rho) } else { [1.0, 0.0, 0.0] };
                let ring_pt = add3(*origin, mul3(r_hat, *major));
                unit3(sub3(p, ring_pt))
            }
            StepSurface::Extrusion { profile, dir } => {
                let tg = closest_tangent_on_curve(profile, p);
                unit3(cross3(tg, *dir))
            }
            StepSurface::Revolution { meridian, origin, axis } => {
                // dS/du = axis x (p - origin); rotate p into the meridian plane and evaluate dM/dt.
                let dp = sub3(p, *origin);
                let du = cross3(*axis, dp);
                let m_rad = norm3(sub3(dp, mul3(*axis, dot3(dp, *axis))));
                let m_z = dot3(dp, *axis);
                // Rotate p into meridian's plane (where meridian lies):
                let x_mer = meridian_plane_x(meridian, *origin, *axis);
                let p_mer = add3(*origin, add3(mul3(x_mer, m_rad), mul3(*axis, m_z)));
                let tg_mer = closest_tangent_on_curve(meridian, p_mer);
                let rho_hat = if m_rad > 1e-15 { unit3(sub3(dp, mul3(*axis, m_z))) } else { x_mer };
                let t_rho = dot3(tg_mer, x_mer);
                let t_z = dot3(tg_mer, *axis);
                let dv = add3(mul3(rho_hat, t_rho), mul3(*axis, t_z));
                unit3(cross3(du, dv))
            }
        }
    }

    fn expand_closed_surface_face(
        &mut self,
        face_name: &str,
        surf: &dyn Surface3,
        outward_is_first: bool,
        faceted: bool,
    ) -> GeomResult<Vec<PendingFace>> {
        let any = surf.as_any();
        if let Some(sp) = any.downcast_ref::<Sphere3>() {
            let sid = self.add_surface_from_surface3(surf, None)?;
            let same_sense = outward_is_first ^ sp.inward;
            let vs = self.find_or_alloc_vertex(add3(sp.center, [0.0, 0.0, -sp.r]));
            let vn = self.find_or_alloc_vertex(add3(sp.center, [0.0, 0.0, sp.r]));
            // Meridian 0 (in XZ plane, +X bulge, from V_S -> V_N): u_ax = [0, 0, -1], v_ax = [+1, 0, 0], n = u x v = [0, -1, 0]
            let c0 = self.add_curve(StepCurve::Circle {
                center: sp.center,
                u: [0.0, 0.0, -1.0],
                v: [1.0, 0.0, 0.0],
                r: sp.r,
            });
            let e0 = self.add_edge(vs, vn, c0, true);
            // Meridian pi (in XZ plane, -X bulge, from V_S -> V_N): u_ax = [0, 0, -1], v_ax = [-1, 0, 0], n = u x v = [0, +1, 0]
            let c1 = self.add_curve(StepCurve::Circle {
                center: sp.center,
                u: [0.0, 0.0, -1.0],
                v: [-1.0, 0.0, 0.0],
                r: sp.r,
            });
            let e1 = self.add_edge(vs, vn, c1, true);

            let (l0_edges, l1_edges) = if same_sense {
                (
                    vec![LoopEdgeRef::Edge(e0, false), LoopEdgeRef::Edge(e1, true)],
                    vec![LoopEdgeRef::Edge(e1, false), LoopEdgeRef::Edge(e0, true)],
                )
            } else {
                (
                    vec![LoopEdgeRef::Edge(e1, false), LoopEdgeRef::Edge(e0, true)],
                    vec![LoopEdgeRef::Edge(e0, false), LoopEdgeRef::Edge(e1, true)],
                )
            };
            let p_s = self.verts[vs];
            let p_n = self.verts[vn];
            return Ok(vec![
                PendingFace {
                    name: format!("{face_name}_e"),
                    surface: sid,
                    same_sense,
                    loops: vec![PendingLoop::new(l0_edges, vec![p_n, p_s], true)],
                    faceted,
                },
                PendingFace {
                    name: format!("{face_name}_w"),
                    surface: sid,
                    same_sense,
                    loops: vec![PendingLoop::new(l1_edges, vec![p_n, p_s], true)],
                    faceted,
                },
            ]);
        }

        if let Some(tor) = any.downcast_ref::<Torus3>() {
            let sid = self.add_surface_from_surface3(surf, None)?;
            let same_sense = outward_is_first ^ tor.inward;
            let maj = tor.major * tor.pose.scale;
            let min = tor.minor * tor.pose.scale;
            let e0 = unit3(tor.pose.axes[0]);
            let e1 = unit3(tor.pose.axes[1]);
            let e2 = unit3(tor.pose.axes[2]);
            let orig = tor.pose.origin;

            // 2x2 grid of vertices: u in {0, pi}, v in {0, pi}
            let v00 = self.find_or_alloc_vertex(tor.eval([0.0, 0.0]));
            let v10 = self.find_or_alloc_vertex(tor.eval([PI, 0.0]));
            let v01 = self.find_or_alloc_vertex(tor.eval([0.0, PI]));
            let v11 = self.find_or_alloc_vertex(tor.eval([PI, PI]));
            let vgrid = [[v00, v01], [v10, v11]];

            // Major circles at v=0 (r = maj + min) and v=pi (r = maj - min):
            let cu0 = self.add_curve(StepCurve::Circle { center: orig, u: e0, v: e1, r: maj + min });
            let cu1 = self.add_curve(StepCurve::Circle { center: orig, u: e0, v: e1, r: (maj - min).abs() });
            let u_edges = [
                [self.add_edge(v00, v10, cu0, true), self.add_edge(v10, v00, cu0, true)],
                [self.add_edge(v01, v11, cu1, true), self.add_edge(v11, v01, cu1, true)],
            ];

            // Minor circles at u=0 (center = orig + maj*e0, u_ax = e0, v_ax = e2)
            // and u=pi (center = orig - maj*e0, u_ax = -e0, v_ax = e2):
            let cw0 = self.add_curve(StepCurve::Circle { center: add3(orig, mul3(e0, maj)), u: e0, v: e2, r: min });
            let cw1 = self.add_curve(StepCurve::Circle {
                center: sub3(orig, mul3(e0, maj)),
                u: mul3(e0, -1.0),
                v: e2,
                r: min,
            });
            let w_edges = [
                [self.add_edge(v00, v01, cw0, true), self.add_edge(v01, v00, cw0, true)],
                [self.add_edge(v10, v11, cw1, true), self.add_edge(v11, v10, cw1, true)],
            ];

            let mut out = Vec::with_capacity(4);
            for iu in 0..2 {
                let iun = 1 - iu;
                for iv in 0..2 {
                    let ivn = 1 - iv;
                    let mut loop_edges = vec![
                        LoopEdgeRef::Edge(u_edges[iv][iu], true),
                        LoopEdgeRef::Edge(w_edges[iun][iv], true),
                        LoopEdgeRef::Edge(u_edges[ivn][iu], false),
                        LoopEdgeRef::Edge(w_edges[iu][iv], false),
                    ];
                    if !same_sense {
                        loop_edges.reverse();
                        for item in &mut loop_edges {
                            if let LoopEdgeRef::Edge(_, fwd) = item {
                                *fwd = !*fwd;
                            }
                        }
                    }
                    let pts = vec![
                        self.verts[vgrid[iu][iv]],
                        self.verts[vgrid[iun][iv]],
                        self.verts[vgrid[iun][ivn]],
                        self.verts[vgrid[iu][ivn]],
                    ];
                    out.push(PendingFace {
                        name: format!("{face_name}_p{iu}{iv}"),
                        surface: sid,
                        same_sense,
                        loops: vec![PendingLoop::new(loop_edges, pts, true)],
                        faceted,
                    });
                }
            }
            return Ok(out);
        }

        if let Some(rv) = any.downcast_ref::<RevolvedCurve3>() {
            let sid = self.add_surface_from_surface3(surf, None)?;
            let same_sense = outward_is_first ^ rv.inward;
            let (t0, t1) = (rv.t_range[0], rv.t_range[1]);
            let tm = 0.5 * (t0 + t1);
            let e0 = unit3(rv.pose.axes[0]);
            let e1 = unit3(rv.pose.axes[1]);
            let e2 = unit3(rv.pose.axes[2]);
            let v00 = self.find_or_alloc_vertex(rv.eval([0.0, t0]));
            let v10 = self.find_or_alloc_vertex(rv.eval([PI, t0]));
            let v01 = self.find_or_alloc_vertex(rv.eval([0.0, tm]));
            let v11 = self.find_or_alloc_vertex(rv.eval([PI, tm]));

            let q0 = rv.seg.eval(t0);
            let q1 = rv.seg.eval(tm);
            let cu0 = self.add_curve(StepCurve::Circle {
                center: add3(rv.pose.origin, mul3(e2, q0[1] * rv.pose.scale)),
                u: e0,
                v: e1,
                r: q0[0] * rv.pose.scale,
            });
            let cu1 = self.add_curve(StepCurve::Circle {
                center: add3(rv.pose.origin, mul3(e2, q1[1] * rv.pose.scale)),
                u: e0,
                v: e1,
                r: q1[0] * rv.pose.scale,
            });
            let u_edges = [
                [self.add_edge(v00, v10, cu0, true), self.add_edge(v10, v00, cu0, true)],
                [self.add_edge(v01, v11, cu1, true), self.add_edge(v11, v01, cu1, true)],
            ];
            let c_mer_0a = self.build_revolve_meridian_curve(&rv.pose, &rv.seg, t0, tm, 0.0)?;
            let c_mer_0b = self.build_revolve_meridian_curve(&rv.pose, &rv.seg, tm, t1, 0.0)?;
            let c_mer_1a = self.build_revolve_meridian_curve(&rv.pose, &rv.seg, t0, tm, PI)?;
            let c_mer_1b = self.build_revolve_meridian_curve(&rv.pose, &rv.seg, tm, t1, PI)?;
            let w_edges = [
                [self.add_edge(v00, v01, c_mer_0a, true), self.add_edge(v01, v00, c_mer_0b, true)],
                [self.add_edge(v10, v11, c_mer_1a, true), self.add_edge(v11, v10, c_mer_1b, true)],
            ];

            let mut out = Vec::with_capacity(4);
            for iu in 0..2 {
                let iun = 1 - iu;
                for iv in 0..2 {
                    let ivn = 1 - iv;
                    let mut loop_edges = vec![
                        LoopEdgeRef::Edge(u_edges[iv][iu], true),
                        LoopEdgeRef::Edge(w_edges[iun][iv], true),
                        LoopEdgeRef::Edge(u_edges[ivn][iu], false),
                        LoopEdgeRef::Edge(w_edges[iu][iv], false),
                    ];
                    if !same_sense {
                        loop_edges.reverse();
                        for item in &mut loop_edges {
                            if let LoopEdgeRef::Edge(_, fwd) = item {
                                *fwd = !*fwd;
                            }
                        }
                    }
                    out.push(PendingFace {
                        name: format!("{face_name}_p{iu}{iv}"),
                        surface: sid,
                        same_sense,
                        loops: vec![PendingLoop::new(loop_edges, Vec::new(), true)],
                        faceted,
                    });
                }
            }
            return Ok(out);
        }

        Err(GeomError(format!(
            "STEP export: closed 0-boundary face '{face_name}' of kind '{}' is unsupported",
            surf.kind_name()
        )))
    }

    fn materialize_pending_face_simple(&self, pf: PendingFace) -> StepFace {
        let loops = pf
            .loops
            .into_iter()
            .map(|pl| {
                let edges = pl
                    .items
                    .into_iter()
                    .filter_map(|it| match it {
                        LoopEdgeRef::Edge(id, fwd) => Some((id, fwd)),
                        _ => None,
                    })
                    .collect();
                StepLoop { edges, is_outer: pl.is_outer }
            })
            .collect();
        StepFace { name: pf.name, surface: pf.surface, same_sense: pf.same_sense, loops, faceted: pf.faceted }
    }

    fn try_merge_closed_conic_pair(
        &self,
        _c0: usize,
        _c1: usize,
        g0: Option<&CreaseGeom>,
        g1: Option<&CreaseGeom>,
    ) -> Option<ClosedCircleGroup> {
        let (
            CreaseGeom::Analytic { curve: cr0, t0: t0a, t1: t1a },
            CreaseGeom::Analytic { curve: cr1, t0: t0b, t1: t1b },
        ) = (g0?, g1?)
        else {
            return None;
        };
        let span = (t1a - t0a).abs() + (t1b - t0b).abs();
        if (span - TAU).abs() > 1e-3 {
            return None;
        }
        if let (Some(a), Some(b)) = (cr0.as_any().downcast_ref::<Circle3>(), cr1.as_any().downcast_ref::<Circle3>()) {
            if norm3(sub3(a.center, b.center)) > 1e-7 * self.diag || (a.r - b.r).abs() > 1e-7 * self.diag {
                return None;
            }
            let na = unit3(cross3(a.u, a.v));
            let nb = unit3(cross3(b.u, b.v));
            if dot3(na, nb).abs() < 1.0 - 1e-7 {
                return None;
            }
            // Canonicalize `u` deterministically in the circle plane.
            let (u_can, v_can) = ortho_basis_plane(na);
            return Some(ClosedCircleGroup {
                curve: StepCurve::Circle { center: a.center, u: u_can, v: v_can, r: a.r },
                is_circle: true,
                center: a.center,
                u: u_can,
                v: v_can,
                normal: na,
                r0: a.r,
                r1: a.r,
                seam_vert: None,
                edge_id: None,
            });
        }
        if let (Some(a), Some(b)) = (cr0.as_any().downcast_ref::<Ellipse3>(), cr1.as_any().downcast_ref::<Ellipse3>()) {
            if norm3(sub3(a.center, b.center)) > 1e-7 * self.diag {
                return None;
            }
            let na = unit3(cross3(a.u, a.v));
            let nb = unit3(cross3(b.u, b.v));
            if dot3(na, nb).abs() < 1.0 - 1e-7 {
                return None;
            }
            let (ua, va, ra, rb) = if a.a >= a.b { (a.u, a.v, a.a, a.b) } else { (a.v, mul3(a.u, -1.0), a.b, a.a) };
            let (ub_a, ub_b) = (b.a.max(b.b), b.a.min(b.b));
            if (ra - ub_a).abs() > 1e-7 * self.diag || (rb - ub_b).abs() > 1e-7 * self.diag {
                return None;
            }
            return Some(ClosedCircleGroup {
                curve: StepCurve::Ellipse { center: a.center, u: ua, v: va, a: ra, b: rb },
                is_circle: false,
                center: a.center,
                u: ua,
                v: va,
                normal: unit3(cross3(ua, va)),
                r0: ra,
                r1: rb,
                seam_vert: None,
                edge_id: None,
            });
        }
        None
    }

    fn build_crease_sub_edges(
        &mut self,
        cr: &CreaseGeom,
        v0: usize,
        v1: usize,
        splits: &[(f64, usize)],
    ) -> GeomResult<Vec<usize>> {
        let mut pts_sorted: Vec<(f64, usize)> = splits.to_vec();
        pts_sorted.sort_by(|a, b| a.0.total_cmp(&b.0));

        match cr {
            CreaseGeom::Analytic { curve, t0, t1 } => {
                let lo = t0.min(*t1);
                let hi = t0.max(*t1);
                let span = (hi - lo).max(1e-12);
                let mut params: Vec<(f64, usize)> = Vec::with_capacity(pts_sorted.len() + 2);
                params.push((*t0, v0));
                if *t0 > *t1 {
                    pts_sorted.reverse();
                }
                for &(ts, vid) in &pts_sorted {
                    if ts > lo + 1e-12 * span && ts < hi - 1e-12 * span {
                        let prev = *params.last().unwrap();
                        if vid != prev.1 && (ts - prev.0).abs() > 1e-12 * span {
                            params.push((ts, vid));
                        }
                    }
                }
                params.push((*t1, v1));

                let mut out = Vec::with_capacity(params.len() - 1);
                for w in params.windows(2) {
                    let (ta, va) = w[0];
                    let (tb, vb) = w[1];
                    let eid = self.build_analytic_curve_edge(curve.as_ref(), ta, tb, va, vb)?;
                    out.push(eid);
                }
                Ok(out)
            }
            CreaseGeom::TransversePair { .. } | CreaseGeom::Polyline(_) => {
                let mut fracs: Vec<(f64, usize)> = Vec::with_capacity(pts_sorted.len() + 2);
                fracs.push((0.0, v0));
                for &(u, vid) in &pts_sorted {
                    if u > 1e-9 && u < 1.0 - 1e-9 {
                        let prev = *fracs.last().unwrap();
                        if vid != prev.1 && (u - prev.0).abs() > 1e-9 {
                            fracs.push((u, vid));
                        }
                    }
                }
                fracs.push((1.0, v1));

                let mut out = Vec::with_capacity(fracs.len() - 1);
                let dev = (1e-4 * cr.length()).max(1e-12 * self.diag);
                let all_samples = cr.discretize(dev, f64::INFINITY);
                for w in fracs.windows(2) {
                    let (ua, va) = w[0];
                    let (ub, vb) = w[1];
                    let mut pts = Vec::new();
                    pts.push(self.verts[va]);
                    for &(u, p) in &all_samples {
                        if u > ua + 1e-6 && u < ub - 1e-6 {
                            pts.push(p);
                        }
                    }
                    pts.push(self.verts[vb]);
                    let eid = self.build_polyline_or_bspline_edge(&pts, va, vb, matches!(cr, CreaseGeom::Polyline(_)));
                    out.push(eid);
                }
                Ok(out)
            }
        }
    }

    fn build_analytic_curve_edge(
        &mut self,
        curve: &dyn Curve3,
        ta: f64,
        tb: f64,
        va: usize,
        vb: usize,
    ) -> GeomResult<usize> {
        let any = curve.as_any();
        if any.is::<Line3>() {
            return Ok(self.add_line_edge(va, vb));
        }
        if let Some(c) = any.downcast_ref::<Circle3>() {
            let cid = self.add_curve(StepCurve::Circle { center: c.center, u: c.u, v: c.v, r: c.r });
            return Ok(self.add_edge(va, vb, cid, true));
        }
        if let Some(e) = any.downcast_ref::<Ellipse3>() {
            let (u, v, sa, sb) = if e.a >= e.b { (e.u, e.v, e.a, e.b) } else { (e.v, mul3(e.u, -1.0), e.b, e.a) };
            let cid = self.add_curve(StepCurve::Ellipse { center: e.center, u, v, a: sa, b: sb });
            return Ok(self.add_edge(va, vb, cid, true));
        }
        // Parabola3, Hyperbola3, QuadricCurve3 -> clamped C2 cubic B-spline interpolation.
        let len = curve.length((ta, tb));
        let n = ((len / (0.05 * self.diag).max(1e-12)).ceil() as usize).clamp(16, 48);
        let mut pts = Vec::with_capacity(n + 1);
        pts.push(self.verts[va]);
        for i in 1..n {
            let t = ta + (tb - ta) * (i as f64) / (n as f64);
            pts.push(curve.eval(t));
        }
        pts.push(self.verts[vb]);
        Ok(self.build_polyline_or_bspline_edge(&pts, va, vb, false))
    }

    fn build_polyline_or_bspline_edge(
        &mut self,
        raw_pts: &[V3],
        va: usize,
        vb: usize,
        prefer_linear_if_sharp: bool,
    ) -> usize {
        if raw_pts.len() <= 2 {
            return self.add_line_edge(va, vb);
        }
        // Deduplicate near-identical interior points while preserving endpoints exactly.
        let mut pts: Vec<V3> = Vec::with_capacity(raw_pts.len());
        pts.push(self.verts[va]);
        for &p in &raw_pts[1..raw_pts.len() - 1] {
            if norm3(sub3(p, *pts.last().unwrap())) > 1e-10 * self.diag
                && norm3(sub3(p, self.verts[vb])) > 1e-10 * self.diag
            {
                pts.push(p);
            }
        }
        pts.push(self.verts[vb]);
        if pts.len() <= 2 {
            return self.add_line_edge(va, vb);
        }

        // Check collinearity -> emit LINE directly!
        let d_end = sub3(self.verts[vb], self.verts[va]);
        let l_end = norm3(d_end);
        if l_end > 1e-12 * self.diag {
            let u_end = mul3(d_end, 1.0 / l_end);
            let collinear = pts[1..pts.len() - 1].iter().all(|&p| {
                let rel = sub3(p, self.verts[va]);
                norm3(sub3(rel, mul3(u_end, dot3(rel, u_end)))) <= 1e-8 * self.diag
            });
            if collinear {
                return self.add_line_edge(va, vb);
            }
        }

        let has_sharp_kink = prefer_linear_if_sharp
            && pts.windows(3).any(|w| {
                let d0 = unit3(sub3(w[1], w[0]));
                let d1 = unit3(sub3(w[2], w[1]));
                dot3(d0, d1) < 0.92
            });

        if has_sharp_kink {
            let (knots, mults) = clamped_linear_knots(pts.len());
            let cid = self.add_curve(StepCurve::BSpline { degree: 1, ctrl: pts, knots, mults });
            return self.add_edge(va, vb, cid, true);
        }

        if pts.len() == 3 {
            let p1 = sub3(mul3(pts[1], 2.0), mul3(add3(pts[0], pts[2]), 0.5));
            let cid = self.add_curve(StepCurve::BSpline {
                degree: 2,
                ctrl: vec![pts[0], p1, pts[2]],
                knots: vec![0.0, 1.0],
                mults: vec![3, 3],
            });
            return self.add_edge(va, vb, cid, true);
        }

        // Downsample smoothly if > 64 points for compact STEP emission.
        if pts.len() > 64 {
            let step = (pts.len() - 1) as f64 / 63.0;
            let mut sub = Vec::with_capacity(64);
            sub.push(pts[0]);
            for i in 1..63 {
                let idx = ((i as f64) * step).round() as usize;
                sub.push(pts[idx.clamp(1, pts.len() - 2)]);
            }
            sub.push(*pts.last().unwrap());
            pts = sub;
        }

        let (ctrl, knots, mults) = interpolate_clamped_cubic_bspline(&pts);
        let cid = self.add_curve(StepCurve::BSpline { degree: 3, ctrl, knots, mults });
        self.add_edge(va, vb, cid, true)
    }

    fn build_revolve_meridian_curve(
        &mut self,
        pose: &Pose3,
        seg: &ExtrudeWall2d,
        ta: f64,
        tb: f64,
        phi: f64,
    ) -> GeomResult<usize> {
        let (sp, cp) = phi.sin_cos();
        let rad_dir = add3(mul3(unit3(pose.axes[0]), cp), mul3(unit3(pose.axes[1]), sp));
        let z_dir = unit3(pose.axes[2]);
        let lift = |q2: V2| -> V3 {
            add3(pose.origin, add3(mul3(rad_dir, q2[0] * pose.scale), mul3(z_dir, q2[1] * pose.scale)))
        };
        let curve = match *seg {
            ExtrudeWall2d::Line2 { p0, p1 } => {
                let qa = [p0[0] + ta * (p1[0] - p0[0]), p0[1] + ta * (p1[1] - p0[1])];
                let qb = [p0[0] + tb * (p1[0] - p0[0]), p0[1] + tb * (p1[1] - p0[1])];
                let pa = lift(qa);
                let pb = lift(qb);
                StepCurve::Line { p0: pa, dir: unit3(sub3(pb, pa)) }
            }
            ExtrudeWall2d::Arc2 { c, r, .. } => {
                StepCurve::Circle { center: lift(c), u: rad_dir, v: z_dir, r: r * pose.scale }
            }
            ExtrudeWall2d::Ell2 { c, a, b, phi: ephi } | ExtrudeWall2d::EllArc2 { c, a, b, phi: ephi, .. } => {
                let (sep, cep) = ephi.sin_cos();
                let u0 = unit3(add3(mul3(rad_dir, cep), mul3(z_dir, sep)));
                let v0 = unit3(add3(mul3(rad_dir, -sep), mul3(z_dir, cep)));
                let sa = a * pose.scale;
                let sb = b * pose.scale;
                let (u, v, r1, r2) = if sa >= sb { (u0, v0, sa, sb) } else { (v0, mul3(u0, -1.0), sb, sa) };
                StepCurve::Ellipse { center: lift(c), u, v, a: r1, b: r2 }
            }
            ExtrudeWall2d::Quad2 { p } => {
                let sub = trim_quad_bezier_2d(p, ta, tb);
                let ctrl = sub.into_iter().map(lift).collect();
                StepCurve::BSpline { degree: 2, ctrl, knots: vec![0.0, 1.0], mults: vec![3, 3] }
            }
            ExtrudeWall2d::Cubic2 { p } => {
                let sub = trim_cubic_bezier_2d(p, ta, tb);
                let ctrl = sub.into_iter().map(lift).collect();
                StepCurve::BSpline { degree: 3, ctrl, knots: vec![0.0, 1.0], mults: vec![4, 4] }
            }
        };
        Ok(self.add_curve(curve))
    }

    #[allow(clippy::too_many_arguments)]
    fn resolve_periodic_seams_and_outer(
        &mut self,
        face_name: &str,
        surf: &dyn Surface3,
        _outward_is_first: bool,
        tri_indices: &[usize],
        plc: &TaggedPlc,
        loops: &mut Vec<PendingLoop>,
        circle_groups: &mut [ClosedCircleGroup],
        crease_splits: &mut [Vec<(f64, usize)>],
        cx_v_to_b: &[usize],
    ) -> GeomResult<()> {
        if loops.is_empty() {
            return Ok(());
        }
        let any = surf.as_any();

        // 1. Check for sharp apex Cone3 (`r0 == 0` or `r1 == 0`) with 1 wrapping loop.
        if let Some(cone) = any.downcast_ref::<Cone3>() {
            let r0_w = cone.r0 * cone.pose.scale;
            let r1_w = cone.r1 * cone.pose.scale;
            let is_sharp = r0_w <= 1e-12 * self.diag || r1_w <= 1e-12 * self.diag;
            if is_sharp {
                let winds: Vec<f64> = loops.iter().map(|lp| periodic_angle_winding(&lp.pts, &cone.pose)).collect();
                if let Some((wi, _)) = winds.iter().enumerate().find(|(_, &w)| (w.abs() - TAU).abs() < 0.2) {
                    let z_apex = if r0_w <= r1_w { 0.0 } else { cone.h };
                    let p_apex = cone.pose.apply([0.0, 0.0, z_apex]);
                    let v_apex = self.find_or_alloc_vertex(p_apex);

                    let lp = &mut loops[wi];
                    let v_base = self.loop_anchor_vertex(lp, circle_groups, cx_v_to_b);
                    let seam_eid = self.add_line_edge(v_base, v_apex);
                    lp.items.push(LoopEdgeRef::Edge(seam_eid, true));
                    lp.items.push(LoopEdgeRef::Edge(seam_eid, false));
                    lp.is_outer = true;
                    for (idx, o) in loops.iter_mut().enumerate() {
                        if idx != wi {
                            o.is_outer = false;
                        }
                    }
                    return Ok(());
                }
            }
        }

        // 2. Check for periodic wrapping pairs (`Cylinder3`, `Cone3`, `Sphere3` zone, `Torus3`, `Extrude3`, `RevolvedCurve3`).
        let wrap_kind = classify_periodic_surface(any);
        if let Some(pk) = wrap_kind {
            if loops.len() >= 2 {
                let (winds_u, winds_v): (Vec<f64>, Vec<f64>) = match pk {
                    PeriodicKind::Torus(tor) => (
                        loops.iter().map(|lp| periodic_angle_winding(&lp.pts, &tor.pose)).collect(),
                        loops.iter().map(|lp| torus_minor_winding(&lp.pts, tor)).collect(),
                    ),
                    PeriodicKind::Pose(pose) => (
                        loops.iter().map(|lp| periodic_angle_winding(&lp.pts, &pose)).collect(),
                        vec![0.0; loops.len()],
                    ),
                };

                let find_pair = |winds: &[f64]| -> Option<(usize, usize)> {
                    let pos = winds.iter().position(|&w| (w - TAU).abs() < 0.2)?;
                    let neg = winds.iter().position(|&w| (w + TAU).abs() < 0.2)?;
                    Some((pos, neg))
                };

                let (pair_opt, wrap_in_v) = if let Some(p) = find_pair(&winds_u) {
                    (Some(p), false)
                } else if let Some(p) = find_pair(&winds_v) {
                    (Some(p), true)
                } else {
                    (None, false)
                };

                if let Some((idx_a, idx_b)) = pair_opt {
                    let hole_pts: Vec<&[V3]> = loops
                        .iter()
                        .enumerate()
                        .filter(|&(i, _)| i != idx_a && i != idx_b)
                        .map(|(_, lp)| lp.pts.as_slice())
                        .collect();

                    let seam_ang = self.pick_clear_periodic_seam_angle(
                        surf,
                        wrap_in_v,
                        &loops[idx_a],
                        &loops[idx_b],
                        &hole_pts,
                        tri_indices,
                        plc,
                        circle_groups,
                        cx_v_to_b,
                    );

                    let va = self.ensure_vertex_at_periodic_angle(
                        &mut loops[idx_a],
                        surf,
                        wrap_in_v,
                        seam_ang,
                        circle_groups,
                        crease_splits,
                        cx_v_to_b,
                    )?;
                    let vb = self.ensure_vertex_at_periodic_angle(
                        &mut loops[idx_b],
                        surf,
                        wrap_in_v,
                        seam_ang,
                        circle_groups,
                        crease_splits,
                        cx_v_to_b,
                    )?;

                    let seam_eid = self.build_periodic_seam_edge(surf, wrap_in_v, seam_ang, va, vb)?;

                    let mut lp_a = loops[idx_a].clone();
                    let lp_b = loops[idx_b].clone();
                    let mut pts_merged = lp_a.pts.clone();
                    pts_merged.extend_from_slice(&lp_b.pts);
                    lp_a.pts = pts_merged;
                    lp_a.is_outer = true;
                    lp_a.seam_merge = Some(SeamMerge { loop_b: Box::new(lp_b), va, vb, seam_eid });

                    let mut remaining = Vec::with_capacity(loops.len() - 1);
                    remaining.push(lp_a);
                    for (i, mut lp) in loops.drain(..).enumerate() {
                        if i != idx_a && i != idx_b {
                            lp.is_outer = false;
                            remaining.push(lp);
                        }
                    }
                    *loops = remaining;
                    return Ok(());
                }
            }
        }

        // 3. Non-wrapping (or single-loop) face: identify outer loop vs inner hole loops.
        if loops.len() == 1 {
            loops[0].is_outer = true;
            return Ok(());
        }

        // Multiple loops on a non-wrapping patch (e.g., Plane3 with holes, partial Cylinder3 with hole):
        // The outer loop encloses all inner holes and has the largest bounding-box diagonal / parameter area.
        let mut best_idx = 0usize;
        let mut best_score = -1.0_f64;
        if let Some(pl) = any.downcast_ref::<Plane3>() {
            for (li, lp) in loops.iter().enumerate() {
                let pts2: Vec<V2> = lp
                    .pts
                    .iter()
                    .map(|&p| {
                        let d = sub3(p, pl.origin);
                        [dot3(d, pl.u), dot3(d, pl.v)]
                    })
                    .collect();
                let area = signed_area_2d(&pts2).abs();
                if area > best_score {
                    best_score = area;
                    best_idx = li;
                }
            }
        } else {
            for (li, lp) in loops.iter().enumerate() {
                let mut bb = Aabb::EMPTY;
                for &p in &lp.pts {
                    bb.grow(p);
                }
                let diag = bb.diagonal();
                if diag > best_score {
                    best_score = diag;
                    best_idx = li;
                }
            }
        }
        for (li, lp) in loops.iter_mut().enumerate() {
            lp.is_outer = li == best_idx;
        }
        let _ = face_name;
        Ok(())
    }

    fn loop_anchor_vertex(
        &mut self,
        lp: &mut PendingLoop,
        circle_groups: &mut [ClosedCircleGroup],
        cx_v_to_b: &[usize],
    ) -> usize {
        if lp.items.len() == 1 {
            if let LoopEdgeRef::MergedCircle { gid, .. } = lp.items[0] {
                let g = &mut circle_groups[gid];
                if let Some(v) = g.seam_vert {
                    return v;
                }
                let p0 = add3(g.center, mul3(g.u, g.r0));
                let v = self.find_or_alloc_vertex(p0);
                g.seam_vert = Some(v);
                return v;
            }
        }
        match lp.items[0] {
            LoopEdgeRef::Edge(eid, fwd) => {
                if fwd {
                    self.edges[eid].v0
                } else {
                    self.edges[eid].v1
                }
            }
            LoopEdgeRef::Crease { ei, fwd } => {
                let e = &self.cx.edges3[ei];
                let cx_v = if fwd { e.v0 } else { e.v1 };
                cx_v_to_b[cx_v as usize]
            }
            LoopEdgeRef::MergedCircle { gid, .. } => {
                let g = &mut circle_groups[gid];
                if let Some(v) = g.seam_vert {
                    v
                } else {
                    let p0 = add3(g.center, mul3(g.u, g.r0));
                    let v = self.find_or_alloc_vertex(p0);
                    g.seam_vert = Some(v);
                    v
                }
            }
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn pick_clear_periodic_seam_angle(
        &self,
        surf: &dyn Surface3,
        wrap_in_v: bool,
        lp_a: &PendingLoop,
        lp_b: &PendingLoop,
        hole_pts: &[&[V3]],
        tri_indices: &[usize],
        plc: &TaggedPlc,
        circle_groups: &[ClosedCircleGroup],
        cx_v_to_b: &[usize],
    ) -> f64 {
        let mut cands: Vec<f64> = Vec::new();
        let mut collect_from_loop = |lp: &PendingLoop| {
            let is_free_circle = lp.items.len() == 1
                && matches!(lp.items[0], LoopEdgeRef::MergedCircle { gid, .. } if circle_groups[gid].seam_vert.is_none());
            if is_free_circle {
                return;
            }
            for item in &lp.items {
                match *item {
                    LoopEdgeRef::MergedCircle { gid, .. } => {
                        if let Some(vid) = circle_groups[gid].seam_vert {
                            cands.push(self.periodic_angle_of_point(surf, wrap_in_v, self.verts[vid]));
                        }
                    }
                    LoopEdgeRef::Crease { ei, fwd } => {
                        let e = &self.cx.edges3[ei];
                        let vid = cx_v_to_b[if fwd { e.v0 } else { e.v1 } as usize];
                        cands.push(self.periodic_angle_of_point(surf, wrap_in_v, self.verts[vid]));
                    }
                    LoopEdgeRef::Edge(eid, fwd) => {
                        let vid = if fwd { self.edges[eid].v0 } else { self.edges[eid].v1 };
                        cands.push(self.periodic_angle_of_point(surf, wrap_in_v, self.verts[vid]));
                    }
                }
            }
        };
        collect_from_loop(lp_a);
        collect_from_loop(lp_b);
        for k in 0..16 {
            cands.push(TAU * (k as f64) / 16.0);
        }

        if hole_pts.is_empty() && !cands.is_empty() {
            // Check if both loops share a free MergedCircle or identical candidate vertex first.
            return cands[0];
        }

        // Score each candidate angle by how cleanly an isoparametric seam stays on `tri_indices` away from holes.
        let mut best_ang = cands[0];
        let mut best_score = f64::NEG_INFINITY;
        let va_base = self.periodic_v_of_loop(surf, wrap_in_v, &lp_a.pts);
        let vb_base = self.periodic_v_of_loop(surf, wrap_in_v, &lp_b.pts);

        for &ang in &cands {
            let mut max_tri_dist = 0.0_f64;
            let mut min_hole_dist = f64::INFINITY;
            for k in 1..12 {
                let f = (k as f64) / 12.0;
                let v_param = va_base + f * (vb_base - va_base);
                let q = if wrap_in_v { surf.eval([v_param, ang]) } else { surf.eval([ang, v_param]) };
                let mut d_tri = f64::INFINITY;
                for &ti in tri_indices {
                    let t = &plc.tris[ti];
                    let cp = crate::complex::closest_point_on_tri3(
                        q,
                        plc.verts[t.v[0] as usize],
                        plc.verts[t.v[1] as usize],
                        plc.verts[t.v[2] as usize],
                    );
                    d_tri = d_tri.min(norm3(sub3(q, cp)));
                }
                max_tri_dist = max_tri_dist.max(d_tri);
                for hp in hole_pts {
                    for &p in *hp {
                        min_hole_dist = min_hole_dist.min(norm3(sub3(q, p)));
                    }
                }
            }
            let score = min_hole_dist - 10.0 * max_tri_dist;
            if score > best_score {
                best_score = score;
                best_ang = ang;
            }
        }
        best_ang
    }

    fn periodic_angle_of_point(&self, surf: &dyn Surface3, wrap_in_v: bool, p: V3) -> f64 {
        let any = surf.as_any();
        if let Some(t) = any.downcast_ref::<Torus3>() {
            let q = t.pose.inv_apply(p);
            if wrap_in_v {
                let rho = q[0].hypot(q[1]);
                return q[2].atan2(rho - t.major).rem_euclid(TAU);
            }
            return q[1].atan2(q[0]).rem_euclid(TAU);
        }
        surf.project(p).uv[0].rem_euclid(TAU)
    }

    fn periodic_v_of_loop(&self, surf: &dyn Surface3, wrap_in_v: bool, pts: &[V3]) -> f64 {
        if pts.is_empty() {
            return 0.0;
        }
        let p = pts[0];
        let any = surf.as_any();
        if let Some(t) = any.downcast_ref::<Torus3>() {
            let q = t.pose.inv_apply(p);
            if wrap_in_v {
                return q[1].atan2(q[0]).rem_euclid(TAU);
            }
            let rho = q[0].hypot(q[1]);
            return q[2].atan2(rho - t.major).rem_euclid(TAU);
        }
        surf.project(p).uv[1]
    }

    #[allow(clippy::too_many_arguments)]
    fn ensure_vertex_at_periodic_angle(
        &mut self,
        lp: &mut PendingLoop,
        surf: &dyn Surface3,
        wrap_in_v: bool,
        ang: f64,
        circle_groups: &mut [ClosedCircleGroup],
        crease_splits: &mut [Vec<(f64, usize)>],
        cx_v_to_b: &[usize],
    ) -> GeomResult<usize> {
        let ang_tol = 1e-6;
        let angle_match = |a: f64, b: f64| -> bool {
            let d = (a - b).rem_euclid(TAU);
            d < ang_tol || (TAU - d) < ang_tol
        };

        // 1. Single merged circle/ellipse loop: lock or reuse its seam vertex!
        if lp.items.len() == 1 {
            if let LoopEdgeRef::MergedCircle { gid, .. } = lp.items[0] {
                let g = &mut circle_groups[gid];
                if let Some(v) = g.seam_vert {
                    let cur_ang = self.periodic_angle_of_point(surf, wrap_in_v, self.verts[v]);
                    if angle_match(cur_ang, ang) {
                        return Ok(v);
                    }
                    // Already locked at a different angle -> split this circle into 2 arcs!
                    let p_new = project_angle_onto_conic_group(g, surf, wrap_in_v, ang);
                    let v_new = self.find_or_alloc_vertex(p_new);
                    // Wait: if already locked, splitting is handled cleanly via two arcs of the same circle!
                    let curve_id = self.add_curve(g.curve.clone());
                    let e_a = self.add_edge(v, v_new, curve_id, true);
                    let e_b = self.add_edge(v_new, v, curve_id, true);
                    let dir = matches!(lp.items[0], LoopEdgeRef::MergedCircle { dir: true, .. });
                    lp.items = if dir {
                        vec![LoopEdgeRef::Edge(e_b, true), LoopEdgeRef::Edge(e_a, true)]
                    } else {
                        vec![LoopEdgeRef::Edge(e_a, false), LoopEdgeRef::Edge(e_b, false)]
                    };
                    return Ok(v_new);
                }
                let p_target = project_angle_onto_conic_group(g, surf, wrap_in_v, ang);
                let v = self.find_or_alloc_vertex(p_target);
                g.seam_vert = Some(v);
                return Ok(v);
            }
        }

        // 2. Check if an existing loop vertex already sits at `ang` -> rotate `lp.items` to start there!
        let cx3 = self.cx.complex3();
        for pos in 0..lp.items.len() {
            let vid_opt = match lp.items[pos] {
                LoopEdgeRef::Edge(eid, fwd) => Some(if fwd { self.edges[eid].v0 } else { self.edges[eid].v1 }),
                LoopEdgeRef::Crease { ei, fwd } => {
                    let e = &self.cx.edges3[ei];
                    Some(cx_v_to_b[if fwd { e.v0 } else { e.v1 } as usize])
                }
                LoopEdgeRef::MergedCircle { gid, .. } => circle_groups[gid].seam_vert,
            };
            if let Some(vid) = vid_opt {
                let p = self.verts[vid];
                if angle_match(self.periodic_angle_of_point(surf, wrap_in_v, p), ang) {
                    lp.items.rotate_left(pos);
                    return Ok(vid);
                }
            }
        }

        // 3. Otherwise find the edge crossing `ang` and split it cleanly via `crease_splits`!
        let ang_diff = |a: f64| -> f64 { ((ang - a) + PI).rem_euclid(TAU) - PI };
        for &item in &lp.items {
            if let LoopEdgeRef::Crease { ei, .. } = item {
                let Some(cr) = cx3.and_then(|c| c.crease(ei as u32)) else {
                    continue;
                };
                let n_seg = 64usize;
                let mut samples_u = Vec::with_capacity(n_seg + 1);
                let mut samples_d = Vec::with_capacity(n_seg + 1);
                for k in 0..=n_seg {
                    let u = (k as f64) / (n_seg as f64);
                    let p = cr.eval(u);
                    samples_u.push(u);
                    samples_d.push(ang_diff(self.periodic_angle_of_point(surf, wrap_in_v, p)));
                }
                let mut bracket: Option<(f64, f64, f64)> = None;
                for k in 0..n_seg {
                    let d0 = samples_d[k];
                    let d1 = samples_d[k + 1];
                    if (d0 <= 0.0 && d1 >= 0.0 || d0 >= 0.0 && d1 <= 0.0) && (d0 - d1).abs() < PI {
                        bracket = Some((samples_u[k], samples_u[k + 1], d0));
                        break;
                    }
                }
                let u_split_opt = if let Some((mut lo, mut hi, mut d_lo)) = bracket {
                    for _ in 0..32 {
                        let mid = 0.5 * (lo + hi);
                        let d_mid = ang_diff(self.periodic_angle_of_point(surf, wrap_in_v, cr.eval(mid)));
                        if (d_lo < 0.0) == (d_mid < 0.0) {
                            lo = mid;
                            d_lo = d_mid;
                        } else {
                            hi = mid;
                        }
                    }
                    Some(0.5 * (lo + hi))
                } else {
                    // Closest interior/endpoint sample fallback within 0.25 rad.
                    let (mut best_u, mut best_err) = (0.5, f64::INFINITY);
                    for k in 0..=n_seg {
                        let err = samples_d[k].abs();
                        if err < best_err {
                            best_err = err;
                            best_u = samples_u[k];
                        }
                    }
                    (best_err < 0.25).then_some(best_u)
                };

                if let Some(u_split) = u_split_opt {
                    let e = &self.cx.edges3[ei];
                    if u_split <= 1e-6 {
                        return Ok(cx_v_to_b[e.v0 as usize]);
                    }
                    if u_split >= 1.0 - 1e-6 {
                        return Ok(cx_v_to_b[e.v1 as usize]);
                    }
                    let (t_split, p_split) = match cr {
                        CreaseGeom::Analytic { curve, t0, t1 } => {
                            let ts = t0 + u_split * (t1 - t0);
                            (ts, curve.eval(ts))
                        }
                        _ => (u_split, cr.eval(u_split)),
                    };
                    let v_split = self.find_or_alloc_vertex(p_split);
                    crease_splits[ei].push((t_split, v_split));
                    return Ok(v_split);
                }
            }
        }

        // Fallback: anchor to first vertex of loop.
        Ok(self.loop_anchor_vertex(lp, circle_groups, cx_v_to_b))
    }

    fn build_periodic_seam_edge(
        &mut self,
        surf: &dyn Surface3,
        wrap_in_v: bool,
        seam_ang: f64,
        va: usize,
        vb: usize,
    ) -> GeomResult<usize> {
        let any = surf.as_any();
        if any.is::<Cylinder3>() || any.is::<Cone3>() {
            return Ok(self.add_line_edge(va, vb));
        }
        if let Some(ex) = any.downcast_ref::<Extrude3>() {
            if ex.taper_rad.abs() <= 1e-12 || matches!(ex.seg, ExtrudeWall2d::Line2 { .. } | ExtrudeWall2d::Arc2 { .. })
            {
                return Ok(self.add_line_edge(va, vb));
            }
        }
        if let Some(sp) = any.downcast_ref::<Sphere3>() {
            let pa = sub3(self.verts[va], sp.center);
            let pb = sub3(self.verts[vb], sp.center);
            let u = unit3(pa);
            let n = unit3(cross3(pa, pb));
            let v = if norm3(n) > 1e-12 {
                unit3(cross3(n, u))
            } else {
                let (sa, ca) = seam_ang.sin_cos();
                unit3(cross3([-sa, ca, 0.0], u))
            };
            let cid = self.add_curve(StepCurve::Circle { center: sp.center, u, v, r: sp.r });
            return Ok(self.add_edge(va, vb, cid, true));
        }
        if let Some(tor) = any.downcast_ref::<Torus3>() {
            let maj = tor.major * tor.pose.scale;
            let min = tor.minor * tor.pose.scale;
            let e0 = unit3(tor.pose.axes[0]);
            let e1 = unit3(tor.pose.axes[1]);
            let e2 = unit3(tor.pose.axes[2]);
            let (s, c) = seam_ang.sin_cos();
            if wrap_in_v {
                // Major circle at constant v = seam_ang.
                let r_eff = maj + min * c;
                let center = add3(tor.pose.origin, mul3(e2, min * s));
                let pa_rel = sub3(self.verts[va], center);
                let pb_rel = sub3(self.verts[vb], center);
                let u = unit3(pa_rel);
                let n_raw = cross3(pa_rel, pb_rel);
                let n = if norm3(n_raw) > 1e-12 { unit3(n_raw) } else { e2 };
                let v = unit3(cross3(n, u));
                let cid = self.add_curve(StepCurve::Circle { center, u, v, r: r_eff });
                return Ok(self.add_edge(va, vb, cid, true));
            } else {
                // Minor circle at constant u = seam_ang.
                let rad_dir = add3(mul3(e0, c), mul3(e1, s));
                let center = add3(tor.pose.origin, mul3(rad_dir, maj));
                let pa_rel = sub3(self.verts[va], center);
                let pb_rel = sub3(self.verts[vb], center);
                let u = unit3(pa_rel);
                let n_raw = cross3(pa_rel, pb_rel);
                let n = if norm3(n_raw) > 1e-12 { unit3(n_raw) } else { cross3(rad_dir, e2) };
                let v = unit3(cross3(n, u));
                let cid = self.add_curve(StepCurve::Circle { center, u, v, r: min });
                return Ok(self.add_edge(va, vb, cid, true));
            }
        }
        if let Some(rv) = any.downcast_ref::<RevolvedCurve3>() {
            let ta = rv.project(self.verts[va]).uv[1];
            let tb = rv.project(self.verts[vb]).uv[1];
            let cid = self.build_revolve_meridian_curve(&rv.pose, &rv.seg, ta, tb, seam_ang)?;
            return Ok(self.add_edge(va, vb, cid, true));
        }
        Ok(self.add_line_edge(va, vb))
    }
}

// ============================================================================
// Topology & Geometry Utilities
// ============================================================================

enum PeriodicKind<'a> {
    Pose(Pose3),
    Torus(&'a Torus3),
}

fn classify_periodic_surface(any: &dyn std::any::Any) -> Option<PeriodicKind<'_>> {
    if let Some(c) = any.downcast_ref::<Cylinder3>() {
        return Some(PeriodicKind::Pose(c.pose));
    }
    if let Some(k) = any.downcast_ref::<Cone3>() {
        return Some(PeriodicKind::Pose(k.pose));
    }
    if let Some(s) = any.downcast_ref::<Sphere3>() {
        return Some(PeriodicKind::Pose(Pose3 { origin: s.center, ..Pose3::ID }));
    }
    if let Some(t) = any.downcast_ref::<Torus3>() {
        return Some(PeriodicKind::Torus(t));
    }
    if let Some(r) = any.downcast_ref::<RevolvedCurve3>() {
        return Some(PeriodicKind::Pose(r.pose));
    }
    if let Some(ex) = any.downcast_ref::<Extrude3>() {
        if let ExtrudeWall2d::Ell2 { c, .. } | ExtrudeWall2d::EllArc2 { c, .. } = ex.seg {
            return Some(PeriodicKind::Pose(Pose3 { origin: ex.pose.apply([c[0], c[1], 0.0]), ..ex.pose }));
        }
    }
    None
}

fn periodic_angle_winding(pts: &[V3], pose: &Pose3) -> f64 {
    if pts.len() < 3 {
        return 0.0;
    }
    let ang = |p: V3| -> f64 {
        let q = pose.inv_apply(p);
        q[1].atan2(q[0])
    };
    let mut sum = 0.0_f64;
    let mut prev = ang(pts[0]);
    for &p in &pts[1..] {
        let cur = ang(p);
        sum += ((cur - prev) + PI).rem_euclid(TAU) - PI;
        prev = cur;
    }
    let first = ang(pts[0]);
    sum += ((first - prev) + PI).rem_euclid(TAU) - PI;
    sum
}

fn torus_minor_winding(pts: &[V3], tor: &Torus3) -> f64 {
    if pts.len() < 3 {
        return 0.0;
    }
    let ang = |p: V3| -> f64 {
        let q = tor.pose.inv_apply(p);
        let rho = q[0].hypot(q[1]);
        q[2].atan2(rho - tor.major)
    };
    let mut sum = 0.0_f64;
    let mut prev = ang(pts[0]);
    for &p in &pts[1..] {
        let cur = ang(p);
        sum += ((cur - prev) + PI).rem_euclid(TAU) - PI;
        prev = cur;
    }
    let first = ang(pts[0]);
    sum += ((first - prev) + PI).rem_euclid(TAU) - PI;
    sum
}

fn project_angle_onto_conic_group(g: &ClosedCircleGroup, surf: &dyn Surface3, wrap_in_v: bool, ang: f64) -> V3 {
    let any = surf.as_any();
    if let Some(c) = any.downcast_ref::<Cylinder3>() {
        let z_loc = c.pose.inv_apply(g.center)[2];
        return c.eval([ang, z_loc]);
    }
    if let Some(k) = any.downcast_ref::<Cone3>() {
        let v_loc = k.project(g.center).uv[1];
        return k.eval([ang, v_loc]);
    }
    if let Some(t) = any.downcast_ref::<Torus3>() {
        if wrap_in_v {
            let u_loc = t.pose.inv_apply(g.center)[0];
            let _ = u_loc;
        } else {
            let z_loc = t.pose.inv_apply(g.center)[2];
            let v_loc = (z_loc / t.minor).clamp(-1.0, 1.0).asin();
            return t.eval([ang, v_loc]);
        }
    }
    if let Some(s) = any.downcast_ref::<Sphere3>() {
        let v_loc = s.project(g.center).uv[1];
        return s.eval([ang, v_loc]);
    }
    // Fallback: project sample point from surface onto circle/ellipse plane.
    let mut best_p = add3(g.center, mul3(g.u, g.r0));
    let mut best_d = f64::INFINITY;
    for k in 0..32 {
        let t = TAU * (k as f64) / 32.0;
        let (st, ct) = t.sin_cos();
        let p = add3(g.center, add3(mul3(g.u, g.r0 * ct), mul3(g.v, g.r1 * st)));
        let pa = surf.project(p).uv[0];
        let err = ((pa - ang) + PI).rem_euclid(TAU) - PI;
        if err.abs() < best_d {
            best_d = err.abs();
            best_p = p;
        }
    }
    best_p
}

fn surface3_is_analytic_exportable(s: &dyn Surface3) -> bool {
    let any = s.as_any();
    if any.is::<Plane3>()
        || any.is::<Cylinder3>()
        || any.is::<Cone3>()
        || any.is::<Sphere3>()
        || any.is::<Torus3>()
        || any.is::<RevolvedCurve3>()
    {
        return true;
    }
    if let Some(ex) = any.downcast_ref::<Extrude3>() {
        return ex.taper_rad.abs() <= 1e-12
            || matches!(ex.seg, ExtrudeWall2d::Line2 { .. } | ExtrudeWall2d::Arc2 { .. });
    }
    false
}

fn collect_import_plc_features(list: &crate::model::FeatureList) -> BTreeSet<FeatureId> {
    let mut out = BTreeSet::new();
    for f in &list.features {
        if !f.suppressed && matches!(f.op, Op::ImportPlc { .. }) {
            out.insert(f.id);
        }
    }
    out
}

fn connected_face_components_plc3(cx: &Complex, plc: &TaggedPlc, reg_faces: &BTreeMap<usize, bool>) -> Vec<Vec<usize>> {
    let mut adj: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for &fi in reg_faces.keys() {
        adj.insert(fi, BTreeSet::new());
    }
    // Group via shared Edge3 first.
    for e in &cx.edges3 {
        let inc: Vec<usize> = e.faces.iter().map(|&f| f as usize).filter(|f| reg_faces.contains_key(f)).collect();
        for i in 0..inc.len() {
            for j in (i + 1)..inc.len() {
                adj.get_mut(&inc[i]).unwrap().insert(inc[j]);
                adj.get_mut(&inc[j]).unwrap().insert(inc[i]);
            }
        }
    }
    // Also link via shared PLC mesh edges (covers any zero-crease shared edges if present).
    let mut edge_to_faces: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for t in &plc.tris {
        let fi = t.face_id.0 as usize;
        if !reg_faces.contains_key(&fi) {
            continue;
        }
        for (a, b) in [(t.v[0], t.v[1]), (t.v[1], t.v[2]), (t.v[2], t.v[0])] {
            let key = if a < b { (a, b) } else { (b, a) };
            edge_to_faces.entry(key).or_default().push(fi);
        }
    }
    for fs in edge_to_faces.values() {
        if fs.len() >= 2 {
            let f0 = fs[0];
            for &fk in &fs[1..] {
                if fk != f0 {
                    adj.get_mut(&f0).unwrap().insert(fk);
                    adj.get_mut(&fk).unwrap().insert(f0);
                }
            }
        }
    }

    let mut visited: BTreeSet<usize> = BTreeSet::new();
    let mut comps = Vec::new();
    for &start in reg_faces.keys() {
        if !visited.insert(start) {
            continue;
        }
        let mut q = VecDeque::new();
        q.push_back(start);
        let mut comp = Vec::new();
        while let Some(u) = q.pop_front() {
            comp.push(u);
            for &v in &adj[&u] {
                if visited.insert(v) {
                    q.push_back(v);
                }
            }
        }
        comp.sort_unstable();
        comps.push(comp);
    }
    comps
}

fn connected_face_components_edges3(cx: &Complex, reg_faces: &BTreeMap<usize, bool>) -> Vec<Vec<usize>> {
    let mut adj: BTreeMap<usize, BTreeSet<usize>> = BTreeMap::new();
    for &fi in reg_faces.keys() {
        adj.insert(fi, BTreeSet::new());
    }
    for e in &cx.edges3 {
        let inc: Vec<usize> = e.faces.iter().map(|&f| f as usize).filter(|f| reg_faces.contains_key(f)).collect();
        for i in 0..inc.len() {
            for j in (i + 1)..inc.len() {
                adj.get_mut(&inc[i]).unwrap().insert(inc[j]);
                adj.get_mut(&inc[j]).unwrap().insert(inc[i]);
            }
        }
    }
    let mut visited: BTreeSet<usize> = BTreeSet::new();
    let mut comps = Vec::new();
    for &start in reg_faces.keys() {
        if !visited.insert(start) {
            continue;
        }
        let mut q = VecDeque::new();
        q.push_back(start);
        let mut comp = Vec::new();
        while let Some(u) = q.pop_front() {
            comp.push(u);
            for &v in &adj[&u] {
                if visited.insert(v) {
                    q.push_back(v);
                }
            }
        }
        comp.sort_unstable();
        comps.push(comp);
    }
    comps
}

fn assemble_region_bodies(name: &str, shells: Vec<StepShell>) -> Vec<StepBody> {
    let mut outers: Vec<StepShell> = Vec::new();
    let mut voids: Vec<StepShell> = Vec::new();
    for sh in shells {
        if sh.signed_volume >= 0.0 {
            outers.push(sh);
        } else {
            voids.push(sh);
        }
    }
    if outers.is_empty() && !voids.is_empty() {
        outers.push(voids.remove(0));
    }
    let mut assigned_voids: Vec<Vec<StepShell>> = vec![Vec::new(); outers.len()];
    for vsh in voids {
        let vc = vsh.bbox.center();
        let best_outer = outers
            .iter()
            .enumerate()
            .filter(|(_, o)| o.bbox.contains(vc))
            .min_by(|(_, a), (_, b)| a.bbox.diagonal().total_cmp(&b.bbox.diagonal()))
            .map(|(i, _)| i)
            .unwrap_or(0);
        assigned_voids[best_outer].push(vsh);
    }
    let multi = outers.len() > 1;
    outers
        .into_iter()
        .zip(assigned_voids)
        .enumerate()
        .map(|(idx, (outer_shell, void_shells))| StepBody {
            name: if multi { format!("{name}_{}", idx + 1) } else { name.to_string() },
            outer_shell,
            void_shells,
        })
        .collect()
}

fn extract_plc_face_boundary_cycles(
    t_indices: &[usize],
    plc: &TaggedPlc,
    outward_is_first: bool,
    surf: &dyn Surface3,
    diag: f64,
) -> Vec<Vec<u32>> {
    let mut half_edges: BTreeSet<(u32, u32)> = BTreeSet::new();
    for &ti in t_indices {
        let t = &plc.tris[ti];
        let [a, b, c] = if outward_is_first { t.v } else { [t.v[0], t.v[2], t.v[1]] };
        for (u, v) in [(a, b), (b, c), (c, a)] {
            if !half_edges.remove(&(v, u)) {
                half_edges.insert((u, v));
            }
        }
    }
    if half_edges.is_empty() {
        return Vec::new();
    }
    let mut out_adj: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    for &(u, v) in &half_edges {
        out_adj.entry(u).or_default().push(v);
    }
    let sign = if outward_is_first { 1.0 } else { -1.0 };
    let mut visited: BTreeSet<(u32, u32)> = BTreeSet::new();
    let mut cycles: Vec<Vec<u32>> = Vec::new();

    for &(u0, v0) in &half_edges {
        if visited.contains(&(u0, v0)) {
            continue;
        }
        let mut cyc = vec![u0];
        let mut cur_u = u0;
        let mut cur_v = v0;
        loop {
            visited.insert((cur_u, cur_v));
            cyc.push(cur_v);
            if cur_v == u0 {
                break;
            }
            let cands = out_adj.get(&cur_v).cloned().unwrap_or_default();
            let avail: Vec<u32> = cands.into_iter().filter(|&nx| !visited.contains(&(cur_v, nx))).collect();
            let next_v = if avail.len() <= 1 {
                avail.into_iter().next()
            } else {
                // At degree > 2 pinch vertex, pick outgoing edge with largest CCW turn (encloses interior to LEFT).
                let p_cur = plc.verts[cur_v as usize];
                let n_out = mul3(surf.normal(p_cur), sign);
                let dir_in = unit3(sub3(p_cur, plc.verts[cur_u as usize]));
                let t_in = unit3(sub3(dir_in, mul3(n_out, dot3(dir_in, n_out))));
                avail.into_iter().max_by(|&a, &b| {
                    let da = unit3(sub3(plc.verts[a as usize], p_cur));
                    let db = unit3(sub3(plc.verts[b as usize], p_cur));
                    let ta = unit3(sub3(da, mul3(n_out, dot3(da, n_out))));
                    let tb = unit3(sub3(db, mul3(n_out, dot3(db, n_out))));
                    let ang_a = dot3(cross3(t_in, ta), n_out).atan2(dot3(t_in, ta));
                    let ang_b = dot3(cross3(t_in, tb), n_out).atan2(dot3(t_in, tb));
                    ang_a.total_cmp(&ang_b)
                })
            };
            let Some(nx) = next_v else {
                break;
            };
            cur_u = cur_v;
            cur_v = nx;
        }
        if cyc.len() >= 4 && cyc.first() == cyc.last() {
            cyc.pop();
            cycles.push(cyc);
        }
    }
    let _ = diag;
    cycles
}

#[allow(clippy::too_many_arguments)]
fn collapse_cycle_to_refs<F>(
    cycle: &[u32],
    plc_seg_to_crease: &BTreeMap<(u32, u32), (usize, bool)>,
    crease_use_plc_segs: &[bool],
    crease_merged_group: &[Option<usize>],
    circle_groups: &[ClosedCircleGroup],
    plc_verts: &[V3],
    get_seg_edge: &mut F,
) -> GeomResult<Vec<LoopEdgeRef>>
where
    F: FnMut(u32, u32) -> (usize, bool),
{
    let n = cycle.len();
    #[derive(Clone, Copy, PartialEq, Eq)]
    enum SegToken {
        SplitSeg(usize, bool),
        Crease(usize, bool),
        CircleGroup(usize, bool),
    }

    let mut tokens: Vec<SegToken> = Vec::with_capacity(n);
    for i in 0..n {
        let a = cycle[i];
        let b = cycle[(i + 1) % n];
        if let Some(&(ei, fwd)) = plc_seg_to_crease.get(&(a, b)) {
            if crease_use_plc_segs[ei] {
                let (eid, efwd) = get_seg_edge(a, b);
                tokens.push(SegToken::SplitSeg(eid, efwd));
            } else if let Some(gid) = crease_merged_group[ei] {
                let g = &circle_groups[gid];
                let pa = plc_verts[a as usize];
                let pb = plc_verts[b as usize];
                let dir_ccw = dot3(cross3(sub3(pa, g.center), sub3(pb, pa)), g.normal) >= 0.0;
                tokens.push(SegToken::CircleGroup(gid, dir_ccw));
            } else {
                tokens.push(SegToken::Crease(ei, fwd));
            }
        } else {
            let (eid, efwd) = get_seg_edge(a, b);
            tokens.push(SegToken::SplitSeg(eid, efwd));
        }
    }

    // Rotate so index 0 sits at a token transition (avoids splitting a single Crease or CircleGroup across wrap).
    if let Some(rot) = (0..tokens.len()).find(|&i| {
        let prev = tokens[(i + tokens.len() - 1) % tokens.len()];
        let cur = tokens[i];
        match (prev, cur) {
            (SegToken::Crease(e0, f0), SegToken::Crease(e1, f1)) => (e0, f0) != (e1, f1),
            (SegToken::CircleGroup(g0, d0), SegToken::CircleGroup(g1, d1)) => (g0, d0) != (g1, d1),
            _ => true,
        }
    }) {
        tokens.rotate_left(rot);
    }

    let mut refs: Vec<LoopEdgeRef> = Vec::new();
    for tok in tokens {
        match tok {
            SegToken::SplitSeg(eid, fwd) => refs.push(LoopEdgeRef::Edge(eid, fwd)),
            SegToken::Crease(ei, fwd) => {
                if !matches!(refs.last(), Some(LoopEdgeRef::Crease { ei: pe, fwd: pf }) if *pe == ei && *pf == fwd) {
                    refs.push(LoopEdgeRef::Crease { ei, fwd });
                }
            }
            SegToken::CircleGroup(gid, dir) => {
                if !matches!(refs.last(), Some(LoopEdgeRef::MergedCircle { gid: pg, dir: pd }) if *pg == gid && *pd == dir)
                {
                    refs.push(LoopEdgeRef::MergedCircle { gid, dir });
                }
            }
        }
    }
    Ok(refs)
}

fn compute_face_outward_sample(
    t_indices: &[usize],
    plc: &TaggedPlc,
    outward_is_first: bool,
    surf: &dyn Surface3,
) -> Option<(V3, V3)> {
    let mut best_area = 0.0_f64;
    let mut best = None;
    let sign = if outward_is_first { 1.0 } else { -1.0 };
    for &ti in t_indices {
        let t = &plc.tris[ti];
        let [a, b, c] = if outward_is_first { t.v } else { [t.v[0], t.v[2], t.v[1]] };
        let pa = plc.verts[a as usize];
        let pb = plc.verts[b as usize];
        let pc = plc.verts[c as usize];
        let cr = cross3(sub3(pb, pa), sub3(pc, pa));
        let area2 = norm3(cr);
        if area2 > best_area {
            best_area = area2;
            let cen = mul3(add3(add3(pa, pb), pc), 1.0 / 3.0);
            let p_surf = surf.project(cen).p;
            let n_surf = surf.normal(p_surf);
            let tri_n = mul3(cr, 1.0 / area2);
            let n_out = if dot3(n_surf, tri_n) >= 0.0 { n_surf } else { mul3(n_surf, -1.0) };
            let _ = sign;
            best = Some((p_surf, n_out));
        }
    }
    best
}

fn build_planar_face_loops(
    cx: &Complex,
    pd: &crate::complex::PlaneData,
    cell: u32,
    inc_edges: &[usize],
    edge3_to_step: &[usize],
    outward_is_first: bool,
    tol: f64,
) -> GeomResult<Vec<StepLoop>> {
    let mut segs: Vec<(usize, V3, V3, V3, f64)> = Vec::new();
    let lift = |q: V2| cx.wv(add3(pd.o, add3(mul3(pd.u, q[0]), mul3(pd.v, q[1]))));
    let tol_s = (64.0 * tol).max(1e-10);

    let cell_loops = &pd.cx.regions[cell as usize].loops;
    let mut out_loops: Vec<StepLoop> = Vec::new();

    for &li in cell_loops {
        let lp = &pd.cx.loops[li as usize];
        let is_outer = lp.area >= 0.0;
        let mut loop_edges: Vec<(usize, bool)> = Vec::new();

        for &(e2, fwd2) in &lp.edges {
            let ed = &pd.cx.edges[e2 as usize];
            let c = &pd.cx.curves[ed.curve as usize];
            let (q0, q1) = if fwd2 { (c.eval(ed.t0), c.eval(ed.t1)) } else { (c.eval(ed.t1), c.eval(ed.t0)) };
            let (p0, p1) = (lift(q0), lift(q1));
            let d = sub3(p1, p0);
            let len = norm3(d);
            if len <= 1e-15 {
                continue;
            }
            let dir2 = mul3(d, 1.0 / len);

            // Find all Edge3 segments lying collinearly along (p0 -> p1), ordered by parameter along `dir2`.
            let mut matched: Vec<(f64, usize, bool)> = Vec::new();
            for &ei in inc_edges {
                let EdgeGeom::Segment { a, b } = cx.edges3[ei].geom else {
                    continue;
                };
                let (pa, pb) = (cx.wv(a), cx.wv(b));
                let de = unit3(sub3(pb, pa));
                let mid = mul3(add3(pa, pb), 0.5);
                let rel = sub3(mid, p0);
                let t = dot3(rel, dir2);
                if t < -tol_s || t > len + tol_s {
                    continue;
                }
                let perp = norm3(sub3(rel, mul3(dir2, t)));
                let par = dot3(de, dir2);
                if perp <= tol_s && par.abs() > 1.0 - 1e-5 {
                    matched.push((t, edge3_to_step[ei], par > 0.0));
                }
            }
            matched.sort_by(|x, y| x.0.total_cmp(&y.0));
            for (_, step_eid, fwd) in matched {
                loop_edges.push((step_eid, fwd));
            }
        }

        if !outward_is_first {
            loop_edges.reverse();
            for (_, fwd) in &mut loop_edges {
                *fwd = !*fwd;
            }
        }
        if !loop_edges.is_empty() {
            out_loops.push(StepLoop { edges: loop_edges, is_outer });
        }
    }
    let _ = &mut segs;
    Ok(out_loops)
}

fn ortho_basis_plane(n: V3) -> (V3, V3) {
    let nu = unit3(n);
    let ref_v = if nu[0].abs() < 0.9 { [1.0, 0.0, 0.0] } else { [0.0, 1.0, 0.0] };
    let u = unit3(cross3(nu, ref_v));
    let v = unit3(cross3(nu, u));
    (u, v)
}

fn signed_area_2d(pts: &[V2]) -> f64 {
    let n = pts.len();
    if n < 3 {
        return 0.0;
    }
    let mut s = 0.0;
    for i in 0..n {
        let a = pts[i];
        let b = pts[(i + 1) % n];
        s += a[0] * b[1] - a[1] * b[0];
    }
    0.5 * s
}

fn trim_quad_bezier_2d(p: [V2; 3], t0: f64, t1: f64) -> [V2; 3] {
    let lerp2 = |a: V2, b: V2, t: f64| [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
    let split_quad = |q: [V2; 3], t: f64| -> ([V2; 3], [V2; 3]) {
        let q0 = lerp2(q[0], q[1], t);
        let q1 = lerp2(q[1], q[2], t);
        let m = lerp2(q0, q1, t);
        ([q[0], q0, m], [m, q1, q[2]])
    };
    if t0 <= 0.0 && t1 >= 1.0 {
        return p;
    }
    if t0 <= 0.0 {
        return split_quad(p, t1).0;
    }
    let (_, right) = split_quad(p, t0);
    if t1 >= 1.0 {
        return right;
    }
    let u = ((t1 - t0) / (1.0 - t0)).clamp(0.0, 1.0);
    split_quad(right, u).0
}

fn trim_cubic_bezier_2d(p: [V2; 4], t0: f64, t1: f64) -> [V2; 4] {
    let lerp2 = |a: V2, b: V2, t: f64| [a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])];
    let split_cubic = |q: [V2; 4], t: f64| -> ([V2; 4], [V2; 4]) {
        let a0 = lerp2(q[0], q[1], t);
        let a1 = lerp2(q[1], q[2], t);
        let a2 = lerp2(q[2], q[3], t);
        let b0 = lerp2(a0, a1, t);
        let b1 = lerp2(a1, a2, t);
        let m = lerp2(b0, b1, t);
        ([q[0], a0, b0, m], [m, b1, a2, q[3]])
    };
    if t0 <= 0.0 && t1 >= 1.0 {
        return p;
    }
    if t0 <= 0.0 {
        return split_cubic(p, t1).0;
    }
    let (_, right) = split_cubic(p, t0);
    if t1 >= 1.0 {
        return right;
    }
    let u = ((t1 - t0) / (1.0 - t0)).clamp(0.0, 1.0);
    split_cubic(right, u).0
}

fn extrude_wall_to_meridian_curve(pose: &Pose3, seg: &ExtrudeWall2d) -> GeomResult<StepCurve> {
    let lift = |q: V2| -> V3 { pose.apply([q[0], 0.0, q[1]]) };
    let e0 = unit3(pose.axes[0]);
    let e2 = unit3(pose.axes[2]);
    match *seg {
        ExtrudeWall2d::Line2 { p0, p1 } => {
            let pa = lift(p0);
            let pb = lift(p1);
            Ok(StepCurve::Line { p0: pa, dir: unit3(sub3(pb, pa)) })
        }
        ExtrudeWall2d::Arc2 { c, r, .. } => Ok(StepCurve::Circle { center: lift(c), u: e0, v: e2, r: r * pose.scale }),
        ExtrudeWall2d::Ell2 { c, a, b, phi } | ExtrudeWall2d::EllArc2 { c, a, b, phi, .. } => {
            let (sp, cp) = phi.sin_cos();
            let u0 = unit3(add3(mul3(e0, cp), mul3(e2, sp)));
            let v0 = unit3(add3(mul3(e0, -sp), mul3(e2, cp)));
            let sa = a * pose.scale;
            let sb = b * pose.scale;
            let (u, v, r1, r2) = if sa >= sb { (u0, v0, sa, sb) } else { (v0, mul3(u0, -1.0), sb, sa) };
            Ok(StepCurve::Ellipse { center: lift(c), u, v, a: r1, b: r2 })
        }
        ExtrudeWall2d::Quad2 { p } => Ok(StepCurve::BSpline {
            degree: 2,
            ctrl: p.iter().copied().map(lift).collect(),
            knots: vec![0.0, 1.0],
            mults: vec![3, 3],
        }),
        ExtrudeWall2d::Cubic2 { p } => Ok(StepCurve::BSpline {
            degree: 3,
            ctrl: p.iter().copied().map(lift).collect(),
            knots: vec![0.0, 1.0],
            mults: vec![4, 4],
        }),
    }
}

fn closest_tangent_on_curve(c: &StepCurve, p: V3) -> V3 {
    match c {
        StepCurve::Line { dir, .. } => *dir,
        StepCurve::Circle { center, u, v, .. } => {
            let d = sub3(p, *center);
            let qx = dot3(d, *u);
            let qy = dot3(d, *v);
            let theta = qy.atan2(qx);
            let (s, co) = theta.sin_cos();
            unit3(add3(mul3(*u, -s), mul3(*v, co)))
        }
        StepCurve::Ellipse { center, u, v, a, b } => {
            let d = sub3(p, *center);
            let qx = dot3(d, *u) / a.max(1e-30);
            let qy = dot3(d, *v) / b.max(1e-30);
            let theta = qy.atan2(qx);
            let (s, co) = theta.sin_cos();
            unit3(add3(mul3(*u, -a * s), mul3(*v, b * co)))
        }
        StepCurve::BSpline { degree, ctrl, knots, mults } => {
            let expanded = expand_knots(knots, mults);
            let mut best_u = expanded[0];
            let mut best_d2 = f64::INFINITY;
            for i in 0..=64 {
                let u = expanded[0] + (expanded.last().unwrap() - expanded[0]) * (i as f64) / 64.0;
                let q = eval_bspline(*degree, ctrl, &expanded, u);
                let d = sub3(q, p);
                let d2 = dot3(d, d);
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_u = u;
                }
            }
            let eps = 1e-6 * (expanded.last().unwrap() - expanded[0]).max(1e-12);
            let ua = (best_u - eps).max(expanded[0]);
            let ub = (best_u + eps).min(*expanded.last().unwrap());
            let qa = eval_bspline(*degree, ctrl, &expanded, ua);
            let qb = eval_bspline(*degree, ctrl, &expanded, ub);
            unit3(sub3(qb, qa))
        }
    }
}

fn meridian_plane_x(meridian: &StepCurve, origin: V3, axis: V3) -> V3 {
    let cand = match meridian {
        StepCurve::Line { p0, dir } => {
            let d = sub3(*p0, origin);
            let rad = sub3(d, mul3(axis, dot3(d, axis)));
            if norm3(rad) > 1e-12 {
                rad
            } else {
                sub3(*dir, mul3(axis, dot3(*dir, axis)))
            }
        }
        StepCurve::Circle { center, u, v, .. } | StepCurve::Ellipse { center, u, v, .. } => {
            let d = sub3(*center, origin);
            let rad = sub3(d, mul3(axis, dot3(d, axis)));
            if norm3(rad) > 1e-12 {
                rad
            } else {
                let ru = sub3(*u, mul3(axis, dot3(*u, axis)));
                if norm3(ru) > 1e-12 {
                    ru
                } else {
                    *v
                }
            }
        }
        StepCurve::BSpline { ctrl, .. } => {
            let mut best = [1.0, 0.0, 0.0];
            let mut best_n = 0.0;
            for &pt in ctrl {
                let d = sub3(pt, origin);
                let rad = sub3(d, mul3(axis, dot3(d, axis)));
                let n = norm3(rad);
                if n > best_n {
                    best_n = n;
                    best = rad;
                }
            }
            best
        }
    };
    let orth = sub3(cand, mul3(axis, dot3(cand, axis)));
    if norm3(orth) > 1e-15 {
        unit3(orth)
    } else {
        ortho_basis_plane(axis).0
    }
}

fn clamped_linear_knots(n: usize) -> (Vec<f64>, Vec<usize>) {
    let mut knots = Vec::with_capacity(n);
    let mut mults = Vec::with_capacity(n);
    for i in 0..n {
        knots.push((i as f64) / ((n - 1) as f64));
        mults.push(if i == 0 || i + 1 == n { 2 } else { 1 });
    }
    (knots, mults)
}

/// Centripetal clamped degree-3 C2 cubic B-spline interpolation (Piegl & Tiller A9.1).
fn interpolate_clamped_cubic_bspline(pts: &[V3]) -> (Vec<V3>, Vec<f64>, Vec<usize>) {
    let n = pts.len();
    debug_assert!(n >= 4);

    // Centripetal parameterization.
    let mut t = Vec::with_capacity(n);
    t.push(0.0);
    let mut total = 0.0_f64;
    for w in pts.windows(2) {
        total += norm3(sub3(w[1], w[0])).sqrt();
        t.push(total);
    }
    if total > 0.0 {
        for x in &mut t {
            *x /= total;
        }
        t[0] = 0.0;
        t[n - 1] = 1.0;
    } else {
        for (i, x) in t.iter_mut().enumerate() {
            *x = (i as f64) / ((n - 1) as f64);
        }
    }

    // Interior knots via averaging: u_{j+3} = (t_j + t_{j+1} + t_{j+2}) / 3 for j = 1..=n-4.
    let mut knots = Vec::with_capacity(n - 2);
    let mut mults = Vec::with_capacity(n - 2);
    knots.push(0.0);
    mults.push(4);
    for j in 1..=(n - 4) {
        let u = (t[j] + t[j + 1] + t[j + 2]) / 3.0;
        if (u - *knots.last().unwrap()).abs() <= 1e-13 {
            *mults.last_mut().unwrap() += 1;
        } else {
            knots.push(u);
            mults.push(1);
        }
    }
    knots.push(1.0);
    mults.push(4);

    let full_knots = expand_knots(&knots, &mults);
    let p = 3usize;

    // Assemble N x N collocation matrix A_{i,j} = N_{j,3}(t_i).
    let mut mat = vec![vec![0.0_f64; n]; n];
    for (i, &ti) in t.iter().enumerate() {
        let span = find_knot_span(n, p, ti, &full_knots);
        let basis = bspline_basis_funs(span, ti, p, &full_knots);
        for k in 0..=p {
            mat[i][span - p + k] = basis[k];
        }
    }

    // Solve dense/banded system via partial-pivoted Gaussian elimination for x, y, z simultaneously.
    let mut rhs: Vec<V3> = pts.to_vec();
    for col in 0..n {
        let mut piv = col;
        let mut best = mat[col][col].abs();
        for (row, rdata) in mat.iter().enumerate().skip(col + 1) {
            let v = rdata[col].abs();
            if v > best {
                best = v;
                piv = row;
            }
        }
        if piv != col {
            mat.swap(col, piv);
            rhs.swap(col, piv);
        }
        let inv = if mat[col][col].abs() > 1e-30 { 1.0 / mat[col][col] } else { 0.0 };
        for r in (col + 1)..n {
            let f = mat[r][col] * inv;
            if f != 0.0 {
                let (top_m, bot_m) = mat.split_at_mut(r);
                for (dst, &src) in bot_m[0][col..n].iter_mut().zip(&top_m[col][col..n]) {
                    *dst -= f * src;
                }
                let (top_r, bot_r) = rhs.split_at_mut(r);
                for (dst, &src) in bot_r[0].iter_mut().zip(&top_r[col]) {
                    *dst -= f * src;
                }
            }
        }
    }
    let mut ctrl = vec![[0.0; 3]; n];
    for i in (0..n).rev() {
        let mut s = rhs[i];
        for j in (i + 1)..n {
            let a = mat[i][j];
            for d in 0..3 {
                s[d] -= a * ctrl[j][d];
            }
        }
        let inv = if mat[i][i].abs() > 1e-30 { 1.0 / mat[i][i] } else { 0.0 };
        for d in 0..3 {
            ctrl[i][d] = s[d] * inv;
        }
    }
    ctrl[0] = pts[0];
    ctrl[n - 1] = pts[n - 1];
    (ctrl, knots, mults)
}

fn expand_knots(knots: &[f64], mults: &[usize]) -> Vec<f64> {
    let total: usize = mults.iter().sum();
    let mut out = Vec::with_capacity(total);
    for (&k, &m) in knots.iter().zip(mults.iter()) {
        for _ in 0..m {
            out.push(k);
        }
    }
    out
}

fn find_knot_span(n_ctrl: usize, p: usize, u: f64, full_knots: &[f64]) -> usize {
    if u >= full_knots[n_ctrl] {
        return n_ctrl - 1;
    }
    if u <= full_knots[p] {
        return p;
    }
    let mut lo = p;
    let mut hi = n_ctrl;
    let mut mid = (lo + hi) / 2;
    while u < full_knots[mid] || u >= full_knots[mid + 1] {
        if u < full_knots[mid] {
            hi = mid;
        } else {
            lo = mid;
        }
        mid = (lo + hi) / 2;
    }
    mid
}

fn bspline_basis_funs(span: usize, u: f64, p: usize, full_knots: &[f64]) -> Vec<f64> {
    let mut n = vec![0.0_f64; p + 1];
    let mut left = vec![0.0_f64; p + 1];
    let mut right = vec![0.0_f64; p + 1];
    n[0] = 1.0;
    for j in 1..=p {
        left[j] = u - full_knots[span + 1 - j];
        right[j] = full_knots[span + j] - u;
        let mut saved = 0.0_f64;
        for r in 0..j {
            let denom = right[r + 1] + left[j - r];
            let temp = if denom.abs() > 1e-30 { n[r] / denom } else { 0.0 };
            n[r] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        n[j] = saved;
    }
    n
}

fn eval_bspline(p: usize, ctrl: &[V3], full_knots: &[f64], u: f64) -> V3 {
    let span = find_knot_span(ctrl.len(), p, u, full_knots);
    let basis = bspline_basis_funs(span, u, p, full_knots);
    let mut q = [0.0; 3];
    for k in 0..=p {
        let w = basis[k];
        let pt = ctrl[span - p + k];
        q[0] += w * pt[0];
        q[1] += w * pt[1];
        q[2] += w * pt[2];
    }
    q
}

// ============================================================================
// ISO 10303-21 Part-21 ASCII Emitter
// ============================================================================

struct StepEmitter {
    next_id: usize,
    buf: String,
    entity_count: usize,
}

impl StepEmitter {
    fn new() -> Self {
        Self { next_id: 10, buf: String::with_capacity(16 * 1024), entity_count: 0 }
    }

    fn alloc(&mut self) -> usize {
        let id = self.next_id;
        self.next_id += 1;
        self.entity_count += 1;
        id
    }

    fn emit(&mut self, body: &str) -> usize {
        let id = self.alloc();
        let _ = writeln!(self.buf, "#{id}={body};");
        id
    }

    fn point(&mut self, p: V3) -> GeomResult<usize> {
        Ok(self.emit(&format!("CARTESIAN_POINT('',({},{},{}))", fmt_f64(p[0])?, fmt_f64(p[1])?, fmt_f64(p[2])?)))
    }

    fn direction(&mut self, d: V3) -> GeomResult<usize> {
        let u = unit3(d);
        if norm3(u) <= 1e-15 {
            return Err(GeomError(format!("STEP export: zero DIRECTION vector {d:?}")));
        }
        Ok(self.emit(&format!("DIRECTION('',({},{},{}))", fmt_f64(u[0])?, fmt_f64(u[1])?, fmt_f64(u[2])?)))
    }

    fn axis1(&mut self, origin: V3, axis: V3) -> GeomResult<usize> {
        let p = self.point(origin)?;
        let d = self.direction(axis)?;
        Ok(self.emit(&format!("AXIS1_PLACEMENT('',#{p},#{d})")))
    }

    fn axis2(&mut self, origin: V3, z_dir: V3, x_dir: V3) -> GeomResult<usize> {
        let z = unit3(z_dir);
        let x_orth = sub3(x_dir, mul3(z, dot3(x_dir, z)));
        let x = if norm3(x_orth) > 1e-12 { unit3(x_orth) } else { ortho_basis_plane(z).0 };
        let p = self.point(origin)?;
        let dz = self.direction(z)?;
        let dx = self.direction(x)?;
        Ok(self.emit(&format!("AXIS2_PLACEMENT_3D('',#{p},#{dz},#{dx})")))
    }

    fn curve(&mut self, c: &StepCurve) -> GeomResult<usize> {
        match c {
            StepCurve::Line { p0, dir } => {
                let pid = self.point(*p0)?;
                let did = self.direction(*dir)?;
                let vid = self.emit(&format!("VECTOR('',#{did},1.)"));
                Ok(self.emit(&format!("LINE('',#{pid},#{vid})")))
            }
            StepCurve::Circle { center, u, v, r } => {
                let z = unit3(cross3(*u, *v));
                let ax = self.axis2(*center, z, *u)?;
                Ok(self.emit(&format!("CIRCLE('',#{ax},{})", fmt_f64(*r)?)))
            }
            StepCurve::Ellipse { center, u, v, a, b } => {
                let z = unit3(cross3(*u, *v));
                let ax = self.axis2(*center, z, *u)?;
                Ok(self.emit(&format!("ELLIPSE('',#{ax},{},{})", fmt_f64(*a)?, fmt_f64(*b)?)))
            }
            StepCurve::BSpline { degree, ctrl, knots, mults } => {
                let mut cp_ids = Vec::with_capacity(ctrl.len());
                for &pt in ctrl {
                    cp_ids.push(format!("#{}", self.point(pt)?));
                }
                let mult_strs: Vec<String> = mults.iter().map(|m| m.to_string()).collect();
                let mut knot_strs = Vec::with_capacity(knots.len());
                for &k in knots {
                    knot_strs.push(fmt_f64(k)?);
                }
                let form = if *degree == 1 { ".POLYLINE_FORM." } else { ".UNSPECIFIED." };
                Ok(self.emit(&format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',{degree},({}),{form},.F.,.F.,({}),({}),.UNSPECIFIED.)",
                    cp_ids.join(","),
                    mult_strs.join(","),
                    knot_strs.join(",")
                )))
            }
        }
    }

    fn surface(&mut self, s: &StepSurface) -> GeomResult<usize> {
        match s {
            StepSurface::Plane { origin, u, n, .. } => {
                let ax = self.axis2(*origin, *n, *u)?;
                Ok(self.emit(&format!("PLANE('',#{ax})")))
            }
            StepSurface::Cylinder { origin, x, z, r } => {
                let ax = self.axis2(*origin, *z, *x)?;
                Ok(self.emit(&format!("CYLINDRICAL_SURFACE('',#{ax},{})", fmt_f64(*r)?)))
            }
            StepSurface::Cone { origin, x, z, r, semi_angle } => {
                let ax = self.axis2(*origin, *z, *x)?;
                Ok(self.emit(&format!("CONICAL_SURFACE('',#{ax},{},{})", fmt_f64(*r)?, fmt_f64(*semi_angle)?)))
            }
            StepSurface::Sphere { center, x, z, r } => {
                let ax = self.axis2(*center, *z, *x)?;
                Ok(self.emit(&format!("SPHERICAL_SURFACE('',#{ax},{})", fmt_f64(*r)?)))
            }
            StepSurface::Torus { origin, x, z, major, minor } => {
                let ax = self.axis2(*origin, *z, *x)?;
                Ok(self.emit(&format!("TOROIDAL_SURFACE('',#{ax},{},{})", fmt_f64(*major)?, fmt_f64(*minor)?)))
            }
            StepSurface::Extrusion { profile, dir } => {
                let cid = self.curve(profile)?;
                let did = self.direction(*dir)?;
                let vid = self.emit(&format!("VECTOR('',#{did},1.)"));
                Ok(self.emit(&format!("SURFACE_OF_LINEAR_EXTRUSION('',#{cid},#{vid})")))
            }
            StepSurface::Revolution { meridian, origin, axis } => {
                let cid = self.curve(meridian)?;
                let ax1 = self.axis1(*origin, *axis)?;
                Ok(self.emit(&format!("SURFACE_OF_REVOLUTION('',#{cid},#{ax1})")))
            }
        }
    }
}

fn emit_step_ascii(
    builder: &StepBrepBuilder<'_>,
    assembly: &StepAssembly,
    opts: &StepExportOptions,
) -> GeomResult<String> {
    let mut em = StepEmitter::new();

    // Schema & Context scaffolding.
    let (schema_str, app_ctx_desc, app_proto_name, app_proto_year) = match opts.schema {
        StepSchema::Ap214 => (
            "AUTOMOTIVE_DESIGN { 1 0 10303 214 1 1 1 1 }",
            "core data for automotive mechanical design processes",
            "automotive_design",
            2000,
        ),
        StepSchema::Ap242 => (
            "AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }",
            "managed model based 3d engineering",
            "ap242_managed_model_based_3d_engineering",
            2014,
        ),
    };

    let app_ctx = em.emit(&format!("APPLICATION_CONTEXT('{}')", step_str(app_ctx_desc)));
    let _app_proto = em.emit(&format!(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','{app_proto_name}',{app_proto_year},#{app_ctx})"
    ));
    let prod_ctx =
        em.emit(&format!("PRODUCT_CONTEXT('',#app,{})", "'mechanical'").replace("#app", &format!("#{app_ctx}")));
    let prod_def_ctx = em.emit(&format!("PRODUCT_DEFINITION_CONTEXT('part definition',#{app_ctx},'design')"));

    let u_len = em.emit("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT($,.METRE.))");
    let u_ang = em.emit("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    let u_sol = em.emit("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT())");
    let unc = em.emit(&format!(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-7),#{u_len},'distance_accuracy_value','confusion accuracy')"
    ));
    let geom_ctx = em.emit(&format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unc}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{u_len},#{u_ang},#{u_sol}))REPRESENTATION_CONTEXT('Context3D','3D Context in meters'))"
    ));
    let world_ax2 = em.axis2([0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [1.0, 0.0, 0.0])?;

    // Emit shared VERTEX_POINTs, Curves, EDGE_CURVEs, and Surfaces.
    let mut vert_ids = Vec::with_capacity(builder.verts.len());
    for &p in &builder.verts {
        let pid = em.point(p)?;
        vert_ids.push(em.emit(&format!("VERTEX_POINT('',#{pid})")));
    }

    let mut curve_ids = Vec::with_capacity(builder.curves.len());
    for c in &builder.curves {
        curve_ids.push(em.curve(c)?);
    }

    let mut edge_ids = Vec::with_capacity(builder.edges.len());
    for e in &builder.edges {
        let v0 = vert_ids[e.v0];
        let v1 = vert_ids[e.v1];
        let cid = curve_ids[e.curve];
        let ss = if e.same_sense { ".T." } else { ".F." };
        edge_ids.push(em.emit(&format!("EDGE_CURVE('',#{v0},#{v1},#{cid},{ss})")));
    }

    let mut surf_ids = Vec::with_capacity(builder.surfaces.len());
    for s in &builder.surfaces {
        surf_ids.push(em.surface(s)?);
    }

    // Emit solids and their Product / ShapeRepresentation trees.
    fn emit_shell(em: &mut StepEmitter, sh: &StepShell, edge_ids: &[usize], surf_ids: &[usize]) -> usize {
        let mut face_refs = Vec::with_capacity(sh.faces.len());
        for f in &sh.faces {
            let mut bound_refs = Vec::with_capacity(f.loops.len());
            for lp in &f.loops {
                let mut oe_refs = Vec::with_capacity(lp.edges.len());
                for &(eid, fwd) in &lp.edges {
                    let ec = edge_ids[eid];
                    let dir_str = if fwd { ".T." } else { ".F." };
                    let oe = em.emit(&format!("ORIENTED_EDGE('',*,*,#{ec},{dir_str})"));
                    oe_refs.push(format!("#{oe}"));
                }
                let el = em.emit(&format!("EDGE_LOOP('',({}))", oe_refs.join(",")));
                let fb = if lp.is_outer {
                    em.emit(&format!("FACE_OUTER_BOUND('',#{el},.T.)"))
                } else {
                    em.emit(&format!("FACE_BOUND('',#{el},.T.)"))
                };
                bound_refs.push(format!("#{fb}"));
            }
            let sid = surf_ids[f.surface];
            let ss = if f.same_sense { ".T." } else { ".F." };
            let af = em.emit(&format!("ADVANCED_FACE('{}',({}),#{sid},{ss})", step_str(&f.name), bound_refs.join(",")));
            face_refs.push(format!("#{af}"));
        }
        em.emit(&format!("CLOSED_SHELL('',({}))", face_refs.join(",")))
    }

    let mut child_parts: Vec<(String, usize, usize)> = Vec::with_capacity(assembly.solids.len());
    for body in &assembly.solids {
        let outer_shell_id = emit_shell(&mut em, &body.outer_shell, &edge_ids, &surf_ids);
        let solid_id = if body.void_shells.is_empty() {
            em.emit(&format!("MANIFOLD_SOLID_BREP('{}',#{outer_shell_id})", step_str(&body.name)))
        } else {
            let mut void_refs = Vec::with_capacity(body.void_shells.len());
            for vsh in &body.void_shells {
                let vid = emit_shell(&mut em, vsh, &edge_ids, &surf_ids);
                void_refs.push(format!("#{vid}"));
            }
            em.emit(&format!("BREP_WITH_VOIDS('{}',#{outer_shell_id},({}))", step_str(&body.name), void_refs.join(",")))
        };

        let nm = step_str(&body.name);
        let shape_rep =
            em.emit(&format!("ADVANCED_BREP_SHAPE_REPRESENTATION('{nm}',(#{solid_id},#{world_ax2}),#{geom_ctx})"));
        let prod = em.emit(&format!("PRODUCT('{nm}','{nm}','',(#{prod_ctx}))"));
        let pdf = em.emit(&format!("PRODUCT_DEFINITION_FORMATION('','',#{prod})"));
        let pd = em.emit(&format!("PRODUCT_DEFINITION('design','',#{pdf},#{prod_def_ctx})"));
        let pds = em.emit(&format!("PRODUCT_DEFINITION_SHAPE('','',#{pd})"));
        let _sdr = em.emit(&format!("SHAPE_DEFINITION_REPRESENTATION(#{pds},#{shape_rep})"));
        let _cat = em.emit(&format!("PRODUCT_RELATED_PRODUCT_CATEGORY('part',$,(#{prod}))"));
        child_parts.push((body.name.clone(), pd, shape_rep));
    }

    if child_parts.len() > 1 {
        let asm_name = step_str(&opts.product_name);
        let asm_rep = em.emit(&format!("SHAPE_REPRESENTATION('{asm_name}',(#{world_ax2}),#{geom_ctx})"));
        let asm_prod = em.emit(&format!("PRODUCT('{asm_name}','{asm_name}','',(#{prod_ctx}))"));
        let asm_pdf = em.emit(&format!("PRODUCT_DEFINITION_FORMATION('','',#{asm_prod})"));
        let asm_pd = em.emit(&format!("PRODUCT_DEFINITION('design','',#{asm_pdf},#{prod_def_ctx})"));
        let asm_pds = em.emit(&format!("PRODUCT_DEFINITION_SHAPE('','',#{asm_pd})"));
        let _asm_sdr = em.emit(&format!("SHAPE_DEFINITION_REPRESENTATION(#{asm_pds},#{asm_rep})"));
        let _asm_cat = em.emit(&format!("PRODUCT_RELATED_PRODUCT_CATEGORY('assembly',$,(#{asm_prod}))"));

        for (cname, child_pd, child_rep) in child_parts {
            let cn = step_str(&cname);
            let nauo = em.emit(&format!("NEXT_ASSEMBLY_USAGE_OCCURRENCE('{cn}','{cn}','',#{asm_pd},#{child_pd},$)"));
            let cd_pds = em.emit(&format!("PRODUCT_DEFINITION_SHAPE('','',#{nauo})"));
            let idt = em.emit(&format!("ITEM_DEFINED_TRANSFORMATION('','',#{world_ax2},#{world_ax2})"));
            let rr = em.emit(&format!(
                "(REPRESENTATION_RELATIONSHIP('','',#{child_rep},#{asm_rep})REPRESENTATION_RELATIONSHIP_WITH_TRANSFORMATION(#{idt})SHAPE_REPRESENTATION_RELATIONSHIP())"
            ));
            let _cdsr = em.emit(&format!("CONTEXT_DEPENDENT_SHAPE_REPRESENTATION(#{rr},#{cd_pds})"));
        }
    }

    let mut out = String::with_capacity(em.buf.len() + 512);
    let _ = writeln!(out, "ISO-10303-21;");
    let _ = writeln!(out, "HEADER;");
    let _ = writeln!(out, "FILE_DESCRIPTION(('nyx STEP export'),'2;1');");
    let _ = writeln!(
        out,
        "FILE_NAME('{}','2026-01-01T00:00:00',('{}'),('{}'),'nyx geom step_export','nyx','');",
        step_str(&opts.product_name),
        step_str(&opts.author),
        step_str(&opts.organization),
    );
    let _ = writeln!(out, "FILE_SCHEMA(('{schema_str}'));");
    let _ = writeln!(out, "ENDSEC;");
    let _ = writeln!(out, "DATA;");
    out.push_str(&em.buf);
    let _ = writeln!(out, "ENDSEC;");
    let _ = writeln!(out, "END-ISO-10303-21;");
    Ok(out)
}

fn step_str(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        if ch == '\'' {
            out.push_str("''");
        } else if ch.is_ascii() && !ch.is_ascii_control() {
            out.push(ch);
        } else {
            out.push('_');
        }
    }
    out
}

fn fmt_f64(v: f64) -> GeomResult<String> {
    if !v.is_finite() {
        return Err(GeomError(format!("STEP export: non-finite float {v}")));
    }
    let x = if v == 0.0 { 0.0 } else { v };
    if x == 0.0 {
        return Ok("0.".to_string());
    }
    let abs = x.abs();
    if (1e-4..1e9).contains(&abs) {
        let mut s = format!("{x:.15}");
        while s.ends_with('0') {
            s.pop();
        }
        if !s.contains('.') {
            s.push('.');
        }
        Ok(s)
    } else {
        Ok(format!("{x:.15E}"))
    }
}

// ============================================================================
// Independent Part-21 Validator (`validate_step_bytes`)
// ============================================================================

#[derive(Clone, Debug)]
enum P21Val {
    Ref(usize),
    Str(String),
    Enum(String),
    Real(f64),
    Int(i64),
    List(Vec<P21Val>),
    Typed(Vec<P21Val>),
    Star,
    Dollar,
}

#[derive(Clone, Debug)]
struct P21Entity {
    kind: String,
    args: Vec<P21Val>,
}

/// Independently parses and validates ISO 10303-21 ASCII STEP bytes, verifying Part-21 syntax,
/// ID uniqueness/referential integrity, loop closure, opposite shared-edge pairing, per-body Euler
/// characteristics, and geometric vertex-on-curve / vertex-on-surface consistency.
pub fn validate_step_bytes(bytes: &[u8]) -> GeomResult<StepSelfCheck> {
    let text = std::str::from_utf8(bytes).map_err(|e| GeomError(format!("STEP validation: invalid UTF-8: {e}")))?;
    let trimmed = text.trim();
    if !trimmed.starts_with("ISO-10303-21;") || !trimmed.ends_with("END-ISO-10303-21;") {
        return Err(GeomError("STEP validation: missing ISO-10303-21; ... END-ISO-10303-21; envelope".into()));
    }
    let header_pos = trimmed.find("HEADER;").ok_or_else(|| GeomError("STEP validation: missing HEADER;".into()))?;
    let data_pos = trimmed.find("DATA;").ok_or_else(|| GeomError("STEP validation: missing DATA;".into()))?;
    if header_pos > data_pos {
        return Err(GeomError("STEP validation: HEADER; must precede DATA;".into()));
    }
    let header_sec = &trimmed[header_pos..data_pos];
    for req in ["FILE_DESCRIPTION", "FILE_NAME", "FILE_SCHEMA", "ENDSEC;"] {
        if !header_sec.contains(req) {
            return Err(GeomError(format!("STEP validation: HEADER missing {req}")));
        }
    }
    let data_body = &trimmed[data_pos + "DATA;".len()..];
    let endsec_rel = find_outside_quotes(data_body, "ENDSEC;")
        .ok_or_else(|| GeomError("STEP validation: DATA missing ENDSEC;".into()))?;
    let data_sec = &data_body[..endsec_rel];

    // Parse all `#id = ...;` statements cleanly outside quotes.
    let stmts = split_p21_statements(data_sec)?;
    let mut entities: BTreeMap<usize, P21Entity> = BTreeMap::new();
    let mut all_refs: Vec<(usize, usize)> = Vec::new();

    for stmt in stmts {
        let s = stmt.trim();
        if s.is_empty() {
            continue;
        }
        if !s.starts_with('#') {
            return Err(GeomError(format!("STEP validation: statement must start with #<id>: '{s}'")));
        }
        let eq_pos = s.find('=').ok_or_else(|| GeomError(format!("STEP validation: missing '=' in '{s}'")))?;
        let id_str = s[1..eq_pos].trim();
        let id: usize =
            id_str.parse().map_err(|_| GeomError(format!("STEP validation: invalid entity id '#{id_str}'")))?;
        if entities.contains_key(&id) {
            return Err(GeomError(format!("STEP validation: duplicate entity id #{id}")));
        }
        let rhs = s[eq_pos + 1..].trim();
        let ent = parse_p21_rhs(rhs)?;
        collect_refs_in_vals(&ent.args, id, &mut all_refs);
        entities.insert(id, ent);
    }

    for (owner, target) in all_refs {
        if !entities.contains_key(&target) {
            return Err(GeomError(format!("STEP validation: dangling reference #{target} inside entity #{owner}")));
        }
    }

    // Validate geometric primitives (`CARTESIAN_POINT`, `DIRECTION`, `CIRCLE`, `ELLIPSE`, `CONICAL_SURFACE`, etc.).
    let mut pts_by_id: BTreeMap<usize, V3> = BTreeMap::new();
    let mut dirs_by_id: BTreeMap<usize, V3> = BTreeMap::new();
    let mut scale = 0.0_f64;

    for (&id, ent) in &entities {
        if ent.kind == "CARTESIAN_POINT" {
            let p = extract_point(ent, id)?;
            scale = scale.max(norm3(p));
            pts_by_id.insert(id, p);
        } else if ent.kind == "DIRECTION" {
            let d = extract_point(ent, id)?;
            let l = norm3(d);
            if !l.is_finite() || l < 1e-12 {
                return Err(GeomError(format!("STEP validation: zero DIRECTION in #{id}")));
            }
            dirs_by_id.insert(id, mul3(d, 1.0 / l));
        }
    }
    scale = scale.max(1.0);
    let geom_tol = 1e-5 * scale;

    // Validate VERTEX_POINTs, Curves, EDGE_CURVEs, and Surfaces.
    let mut vert_pts: BTreeMap<usize, V3> = BTreeMap::new();
    for (&id, ent) in &entities {
        if ent.kind == "VERTEX_POINT" {
            let pid = expect_ref(&ent.args, 1, id, "VERTEX_POINT")?;
            let p = *pts_by_id
                .get(&pid)
                .ok_or_else(|| GeomError(format!("STEP validation: VERTEX_POINT #{id} references non-point #{pid}")))?;
            vert_pts.insert(id, p);
        }
    }

    for (&id, ent) in &entities {
        match ent.kind.as_str() {
            "CIRCLE" => {
                let r = expect_real(&ent.args, 2, id, "CIRCLE")?;
                if !r.is_finite() || r <= 0.0 {
                    return Err(GeomError(format!("STEP validation: CIRCLE #{id} invalid radius {r}")));
                }
            }
            "ELLIPSE" => {
                let a = expect_real(&ent.args, 2, id, "ELLIPSE")?;
                let b = expect_real(&ent.args, 3, id, "ELLIPSE")?;
                if !a.is_finite() || !b.is_finite() || b <= 0.0 || a < b {
                    return Err(GeomError(format!("STEP validation: ELLIPSE #{id} invalid semi-axes ({a}, {b})")));
                }
            }
            "CYLINDRICAL_SURFACE" | "SPHERICAL_SURFACE" => {
                let r = expect_real(&ent.args, 2, id, &ent.kind)?;
                if !r.is_finite() || r <= 0.0 {
                    return Err(GeomError(format!("STEP validation: {} #{id} invalid radius {r}", ent.kind)));
                }
            }
            "CONICAL_SURFACE" => {
                let r = expect_real(&ent.args, 2, id, "CONICAL_SURFACE")?;
                let ang = expect_real(&ent.args, 3, id, "CONICAL_SURFACE")?;
                if !r.is_finite() || r < 0.0 || !ang.is_finite() || ang <= 0.0 || ang >= FRAC_PI_2 {
                    return Err(GeomError(format!(
                        "STEP validation: CONICAL_SURFACE #{id} invalid (r={r}, semi_angle={ang})"
                    )));
                }
            }
            "TOROIDAL_SURFACE" => {
                let maj = expect_real(&ent.args, 2, id, "TOROIDAL_SURFACE")?;
                let min = expect_real(&ent.args, 3, id, "TOROIDAL_SURFACE")?;
                if !maj.is_finite() || !min.is_finite() || maj <= 0.0 || min <= 0.0 {
                    return Err(GeomError(format!("STEP validation: TOROIDAL_SURFACE #{id} invalid ({maj}, {min})")));
                }
            }
            "B_SPLINE_CURVE_WITH_KNOTS" => {
                let deg = expect_int(&ent.args, 1, id, "B_SPLINE_CURVE_WITH_KNOTS")? as usize;
                let ctrl = expect_ref_list(&ent.args, 2, id, "B_SPLINE_CURVE_WITH_KNOTS")?;
                let mults = expect_int_list(&ent.args, 6, id, "B_SPLINE_CURVE_WITH_KNOTS")?;
                let knots = expect_real_list(&ent.args, 7, id, "B_SPLINE_CURVE_WITH_KNOTS")?;
                if deg == 0 || mults.len() != knots.len() {
                    return Err(GeomError(format!(
                        "STEP validation: B_SPLINE_CURVE_WITH_KNOTS #{id} invalid degree/knots"
                    )));
                }
                let mult_sum: usize = mults.iter().map(|&m| m.max(0) as usize).sum();
                if mult_sum != ctrl.len() + deg + 1 {
                    return Err(GeomError(format!(
                        "STEP validation: B_SPLINE_CURVE_WITH_KNOTS #{id} sum(mults)={mult_sum} != ctrl+deg+1={}",
                        ctrl.len() + deg + 1
                    )));
                }
                if !knots.windows(2).all(|w| w[0] < w[1]) {
                    return Err(GeomError(format!(
                        "STEP validation: B_SPLINE_CURVE_WITH_KNOTS #{id} knots not strictly increasing"
                    )));
                }
            }
            _ => {}
        }
    }

    // Validate EDGE_CURVE endpoints lie on their underlying curves.
    for (&id, ent) in &entities {
        if ent.kind == "EDGE_CURVE" {
            let v0_id = expect_ref(&ent.args, 1, id, "EDGE_CURVE")?;
            let v1_id = expect_ref(&ent.args, 2, id, "EDGE_CURVE")?;
            let c_id = expect_ref(&ent.args, 3, id, "EDGE_CURVE")?;
            let p0 = vert_pts[&v0_id];
            let p1 = vert_pts[&v1_id];
            let curve = &entities[&c_id];
            for (label, vp) in [("v0", p0), ("v1", p1)] {
                let d = p21_dist_point_to_curve(vp, curve, &entities, &pts_by_id, &dirs_by_id);
                if d > geom_tol {
                    return Err(GeomError(format!(
                        "STEP validation: EDGE_CURVE #{id} {label} off {} #{c_id} by {d:.3e}",
                        curve.kind
                    )));
                }
            }
            if curve.kind == "B_SPLINE_CURVE_WITH_KNOTS" {
                let ctrl = expect_ref_list(&curve.args, 2, c_id, "B_SPLINE_CURVE_WITH_KNOTS")?;
                let c0 = pts_by_id[&ctrl[0]];
                let c1 = pts_by_id[ctrl.last().unwrap()];
                let ss = expect_bool(&ent.args, 4, id, "EDGE_CURVE")?;
                let (e0, e1) = if ss { (c0, c1) } else { (c1, c0) };
                if norm3(sub3(p0, e0)) > geom_tol || norm3(sub3(p1, e1)) > geom_tol {
                    return Err(GeomError(format!(
                        "STEP validation: EDGE_CURVE #{id} endpoints do not match clamped B-spline #{c_id}"
                    )));
                }
            }
        }
    }

    // Topological check over all MANIFOLD_SOLID_BREP / BREP_WITH_VOIDS.
    let mut solid_count = 0usize;
    let mut open_loops = 0usize;
    let mut non_opposite_shared_edges = 0usize;
    let mut euler_chars: BTreeMap<String, i64> = BTreeMap::new();
    let mut plane_faces = 0usize;
    let mut non_plane_faces = 0usize;

    for (&id, ent) in &entities {
        if ent.kind != "MANIFOLD_SOLID_BREP" && ent.kind != "BREP_WITH_VOIDS" {
            continue;
        }
        solid_count += 1;
        let name = expect_str(&ent.args, 0, id, &ent.kind)?;
        let outer_sh = expect_ref(&ent.args, 1, id, &ent.kind)?;
        let mut shell_ids = vec![outer_sh];
        if ent.kind == "BREP_WITH_VOIDS" {
            shell_ids.extend(expect_ref_list(&ent.args, 2, id, "BREP_WITH_VOIDS")?);
        }

        let mut body_verts: BTreeSet<usize> = BTreeSet::new();
        let mut body_edges: BTreeSet<usize> = BTreeSet::new();
        let mut body_faces = 0usize;
        let mut body_loops = 0usize;

        for sh_id in shell_ids {
            let sh = &entities[&sh_id];
            let face_ids = expect_ref_list(&sh.args, 1, sh_id, "CLOSED_SHELL")?;
            let mut shell_edge_uses: BTreeMap<usize, (usize, usize)> = BTreeMap::new(); // ec_id -> (t_count, f_count)

            for af_id in face_ids {
                body_faces += 1;
                let af = &entities[&af_id];
                let bound_ids = expect_ref_list(&af.args, 1, af_id, "ADVANCED_FACE")?;
                let surf_id = expect_ref(&af.args, 2, af_id, "ADVANCED_FACE")?;
                let surf = &entities[&surf_id];
                if surf.kind == "PLANE" {
                    plane_faces += 1;
                } else {
                    non_plane_faces += 1;
                }

                for b_id in bound_ids {
                    body_loops += 1;
                    let fb = &entities[&b_id];
                    let loop_id = expect_ref(&fb.args, 1, b_id, &fb.kind)?;
                    let bound_orient = expect_bool(&fb.args, 2, b_id, &fb.kind)?;
                    let el = &entities[&loop_id];
                    let oe_ids = expect_ref_list(&el.args, 1, loop_id, "EDGE_LOOP")?;
                    if oe_ids.is_empty() {
                        open_loops += 1;
                        continue;
                    }

                    let mut loop_spans: Vec<(usize, usize)> = Vec::with_capacity(oe_ids.len());
                    for oe_id in oe_ids {
                        let oe = &entities[&oe_id];
                        let (ec_id, oe_orient) = if oe.kind == "ORIENTED_EDGE" {
                            (
                                expect_ref(&oe.args, 3, oe_id, "ORIENTED_EDGE")?,
                                expect_bool(&oe.args, 4, oe_id, "ORIENTED_EDGE")?,
                            )
                        } else {
                            (oe_id, true)
                        };
                        let eff_orient = oe_orient == bound_orient;
                        let ec = &entities[&ec_id];
                        let v0 = expect_ref(&ec.args, 1, ec_id, "EDGE_CURVE")?;
                        let v1 = expect_ref(&ec.args, 2, ec_id, "EDGE_CURVE")?;
                        body_verts.insert(v0);
                        body_verts.insert(v1);
                        body_edges.insert(ec_id);

                        // Check vertices lie on face's surface.
                        for vid in [v0, v1] {
                            let d_surf =
                                p21_dist_point_to_surface(vert_pts[&vid], surf, &entities, &pts_by_id, &dirs_by_id);
                            if d_surf > geom_tol {
                                return Err(GeomError(format!(
                                    "STEP validation: vertex #{vid} on face #{af_id} off {} #{surf_id} by {d_surf:.3e}",
                                    surf.kind
                                )));
                            }
                        }

                        let (head, tail) = if eff_orient { (v0, v1) } else { (v1, v0) };
                        loop_spans.push((head, tail));

                        let entry = shell_edge_uses.entry(ec_id).or_insert((0, 0));
                        if eff_orient {
                            entry.0 += 1;
                        } else {
                            entry.1 += 1;
                        }
                    }

                    let cycle_ok =
                        (0..loop_spans.len()).all(|i| loop_spans[i].1 == loop_spans[(i + 1) % loop_spans.len()].0);
                    if !cycle_ok {
                        open_loops += 1;
                    }
                }
            }

            for (_ec_id, (tc, fc)) in shell_edge_uses {
                if tc != 1 || fc != 1 {
                    non_opposite_shared_edges += 1;
                }
            }
        }

        let v_cnt = body_verts.len() as i64;
        let e_cnt = body_edges.len() as i64;
        let f_cnt = body_faces as i64;
        let l_cnt = body_loops as i64;
        let r_cnt = l_cnt - f_cnt;
        let chi = v_cnt - e_cnt + f_cnt - r_cnt;
        euler_chars.insert(name, chi);
    }

    Ok(StepSelfCheck {
        entity_count: entities.len(),
        solid_count,
        analytic_faces: non_plane_faces + plane_faces,
        faceted_faces: 0,
        open_loops,
        non_opposite_shared_edges,
        euler_chars,
    })
}

// ---- Part-21 Tokenizer / Parser Helpers -------------------------------------------------------------------

fn find_outside_quotes(s: &str, needle: &str) -> Option<usize> {
    let bytes = s.as_bytes();
    let nbytes = needle.as_bytes();
    let mut in_str = false;
    let mut i = 0;
    while i + nbytes.len() <= bytes.len() {
        if bytes[i] == b'\'' {
            if in_str && i + 1 < bytes.len() && bytes[i + 1] == b'\'' {
                i += 2;
                continue;
            }
            in_str = !in_str;
            i += 1;
            continue;
        }
        if !in_str && &bytes[i..i + nbytes.len()] == nbytes {
            return Some(i);
        }
        i += 1;
    }
    None
}

fn split_p21_statements(data: &str) -> GeomResult<Vec<String>> {
    let mut stmts = Vec::new();
    let mut cur = String::new();
    let mut in_str = false;
    let mut depth = 0usize;
    let chars: Vec<char> = data.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        let ch = chars[i];
        if ch == '\'' {
            cur.push(ch);
            if in_str && i + 1 < chars.len() && chars[i + 1] == '\'' {
                cur.push('\'');
                i += 2;
                continue;
            }
            in_str = !in_str;
        } else if !in_str {
            if ch == '(' {
                depth += 1;
                cur.push(ch);
            } else if ch == ')' {
                if depth == 0 {
                    return Err(GeomError("STEP validation: unmatched ')' in DATA section".into()));
                }
                depth -= 1;
                cur.push(ch);
            } else if ch == ';' && depth == 0 {
                stmts.push(std::mem::take(&mut cur));
            } else {
                cur.push(ch);
            }
        } else {
            cur.push(ch);
        }
        i += 1;
    }
    if in_str {
        return Err(GeomError("STEP validation: unterminated string literal".into()));
    }
    if depth != 0 {
        return Err(GeomError("STEP validation: unmatched '(' in DATA section".into()));
    }
    if !cur.trim().is_empty() {
        return Err(GeomError(format!("STEP validation: trailing statement without ';': '{}'", cur.trim())));
    }
    Ok(stmts)
}

fn parse_p21_rhs(rhs: &str) -> GeomResult<P21Entity> {
    if rhs.starts_with('(') {
        if !rhs.ends_with(')') {
            return Err(GeomError(format!("STEP validation: malformed complex entity '{rhs}'")));
        }
        let inner = &rhs[1..rhs.len() - 1];
        // Still parse all `#refs` inside the complex entity so dangling references are caught.
        let mut refs = Vec::new();
        let mut i = 0;
        let bytes = inner.as_bytes();
        let mut in_str = false;
        while i < bytes.len() {
            if bytes[i] == b'\'' {
                if in_str && i + 1 < bytes.len() && bytes[i + 1] == b'\'' {
                    i += 2;
                    continue;
                }
                in_str = !in_str;
                i += 1;
                continue;
            }
            if !in_str && bytes[i] == b'#' {
                let start = i + 1;
                let mut end = start;
                while end < bytes.len() && bytes[end].is_ascii_digit() {
                    end += 1;
                }
                if end > start {
                    let id: usize = inner[start..end].parse().unwrap();
                    refs.push(P21Val::Ref(id));
                }
                i = end;
                continue;
            }
            i += 1;
        }
        return Ok(P21Entity { kind: "COMPLEX".to_string(), args: refs });
    }
    let open = rhs.find('(').ok_or_else(|| GeomError(format!("STEP validation: missing '(' in '{rhs}'")))?;
    if !rhs.ends_with(')') {
        return Err(GeomError(format!("STEP validation: missing ')' in '{rhs}'")));
    }
    let kind = rhs[..open].trim().to_string();
    let args_str = &rhs[open + 1..rhs.len() - 1];
    let args = parse_p21_arg_list(args_str)?;
    Ok(P21Entity { kind, args })
}

fn parse_p21_arg_list(s: &str) -> GeomResult<Vec<P21Val>> {
    let mut vals = Vec::new();
    let trimmed = s.trim();
    if trimmed.is_empty() {
        return Ok(vals);
    }
    let mut depth = 0usize;
    let mut in_str = false;
    let mut start = 0usize;
    let bytes = trimmed.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        let b = bytes[i];
        if b == b'\'' {
            if in_str && i + 1 < bytes.len() && bytes[i + 1] == b'\'' {
                i += 2;
                continue;
            }
            in_str = !in_str;
        } else if !in_str {
            if b == b'(' {
                depth += 1;
            } else if b == b')' {
                if depth == 0 {
                    return Err(GeomError(format!("STEP validation: unmatched ')' in '{trimmed}'")));
                }
                depth -= 1;
            } else if b == b',' && depth == 0 {
                vals.push(parse_p21_val(&trimmed[start..i])?);
                start = i + 1;
            }
        }
        i += 1;
    }
    vals.push(parse_p21_val(&trimmed[start..])?);
    Ok(vals)
}

fn parse_p21_val(tok: &str) -> GeomResult<P21Val> {
    let t = tok.trim();
    if t == "*" {
        return Ok(P21Val::Star);
    }
    if t == "$" {
        return Ok(P21Val::Dollar);
    }
    if let Some(rest) = t.strip_prefix('#') {
        let id: usize = rest.parse().map_err(|_| GeomError(format!("STEP validation: invalid ref '{t}'")))?;
        return Ok(P21Val::Ref(id));
    }
    if t.starts_with('\'') && t.ends_with('\'') && t.len() >= 2 {
        let inner = &t[1..t.len() - 1];
        return Ok(P21Val::Str(inner.replace("''", "'")));
    }
    if t.starts_with('.') && t.ends_with('.') && t.len() >= 2 {
        return Ok(P21Val::Enum(t[1..t.len() - 1].to_string()));
    }
    if t.starts_with('(') && t.ends_with(')') {
        return Ok(P21Val::List(parse_p21_arg_list(&t[1..t.len() - 1])?));
    }
    if t.ends_with(')') {
        if let Some(open) = t.find('(') {
            let head = t[..open].trim();
            if !head.is_empty() && head.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
                let inner = parse_p21_arg_list(&t[open + 1..t.len() - 1])?;
                return Ok(P21Val::Typed(inner));
            }
        }
    }
    if t.contains('.') || t.contains('E') || t.contains('e') {
        let v: f64 = t.parse().map_err(|_| GeomError(format!("STEP validation: invalid real '{t}'")))?;
        return Ok(P21Val::Real(v));
    }
    let v: i64 = t.parse().map_err(|_| GeomError(format!("STEP validation: invalid value '{t}'")))?;
    Ok(P21Val::Int(v))
}

fn collect_refs_in_vals(vals: &[P21Val], owner: usize, out: &mut Vec<(usize, usize)>) {
    for v in vals {
        match v {
            P21Val::Ref(t) => out.push((owner, *t)),
            P21Val::List(inner) | P21Val::Typed(inner) => collect_refs_in_vals(inner, owner, out),
            _ => {}
        }
    }
}

fn expect_ref(args: &[P21Val], idx: usize, id: usize, kind: &str) -> GeomResult<usize> {
    match args.get(idx) {
        Some(P21Val::Ref(r)) => Ok(*r),
        _ => Err(GeomError(format!("STEP validation: {kind} #{id} missing ref at arg {idx}"))),
    }
}

fn expect_ref_list(args: &[P21Val], idx: usize, id: usize, kind: &str) -> GeomResult<Vec<usize>> {
    let Some(P21Val::List(vs)) = args.get(idx) else {
        return Err(GeomError(format!("STEP validation: {kind} #{id} missing ref list at arg {idx}")));
    };
    let mut out = Vec::with_capacity(vs.len());
    for v in vs {
        let P21Val::Ref(r) = v else {
            return Err(GeomError(format!("STEP validation: {kind} #{id} non-ref inside list arg {idx}")));
        };
        out.push(*r);
    }
    Ok(out)
}

fn expect_real(args: &[P21Val], idx: usize, id: usize, kind: &str) -> GeomResult<f64> {
    match args.get(idx) {
        Some(P21Val::Real(v)) => Ok(*v),
        Some(P21Val::Int(v)) => Ok(*v as f64),
        _ => Err(GeomError(format!("STEP validation: {kind} #{id} missing real at arg {idx}"))),
    }
}

fn expect_int(args: &[P21Val], idx: usize, id: usize, kind: &str) -> GeomResult<i64> {
    match args.get(idx) {
        Some(P21Val::Int(v)) => Ok(*v),
        _ => Err(GeomError(format!("STEP validation: {kind} #{id} missing int at arg {idx}"))),
    }
}

fn expect_int_list(args: &[P21Val], idx: usize, id: usize, kind: &str) -> GeomResult<Vec<i64>> {
    let Some(P21Val::List(vs)) = args.get(idx) else {
        return Err(GeomError(format!("STEP validation: {kind} #{id} missing int list at arg {idx}")));
    };
    let mut out = Vec::with_capacity(vs.len());
    for v in vs {
        let P21Val::Int(i) = v else {
            return Err(GeomError(format!("STEP validation: {kind} #{id} non-int inside list")));
        };
        out.push(*i);
    }
    Ok(out)
}

fn expect_real_list(args: &[P21Val], idx: usize, id: usize, kind: &str) -> GeomResult<Vec<f64>> {
    let Some(P21Val::List(vs)) = args.get(idx) else {
        return Err(GeomError(format!("STEP validation: {kind} #{id} missing real list at arg {idx}")));
    };
    let mut out = Vec::with_capacity(vs.len());
    for v in vs {
        match v {
            P21Val::Real(r) => out.push(*r),
            P21Val::Int(i) => out.push(*i as f64),
            _ => return Err(GeomError(format!("STEP validation: {kind} #{id} non-real inside list"))),
        }
    }
    Ok(out)
}

fn expect_bool(args: &[P21Val], idx: usize, id: usize, kind: &str) -> GeomResult<bool> {
    match args.get(idx) {
        Some(P21Val::Enum(s)) if s == "T" => Ok(true),
        Some(P21Val::Enum(s)) if s == "F" => Ok(false),
        _ => Err(GeomError(format!("STEP validation: {kind} #{id} missing .T./.F. at arg {idx}"))),
    }
}

fn expect_str(args: &[P21Val], idx: usize, id: usize, kind: &str) -> GeomResult<String> {
    match args.get(idx) {
        Some(P21Val::Str(s)) => Ok(s.clone()),
        _ => Err(GeomError(format!("STEP validation: {kind} #{id} missing string at arg {idx}"))),
    }
}

fn extract_point(ent: &P21Entity, id: usize) -> GeomResult<V3> {
    let coords = expect_real_list(&ent.args, 1, id, &ent.kind)?;
    if coords.len() != 3 || !coords.iter().all(|x| x.is_finite()) {
        return Err(GeomError(format!("STEP validation: {} #{id} must have 3 finite coordinates", ent.kind)));
    }
    Ok([coords[0], coords[1], coords[2]])
}

fn extract_axis2(
    ax_id: usize,
    entities: &BTreeMap<usize, P21Entity>,
    pts: &BTreeMap<usize, V3>,
    dirs: &BTreeMap<usize, V3>,
) -> (V3, V3, V3, V3) {
    let ax = &entities[&ax_id];
    let P21Val::Ref(pid) = ax.args[1] else {
        return ([0.0; 3], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
    };
    let origin = pts[&pid];
    let z = if let Some(P21Val::Ref(dz)) = ax.args.get(2) { dirs[dz] } else { [0.0, 0.0, 1.0] };
    let x_raw = if let Some(P21Val::Ref(dx)) = ax.args.get(3) { dirs[dx] } else { ortho_basis_plane(z).0 };
    let x = unit3(sub3(x_raw, mul3(z, dot3(x_raw, z))));
    let y = unit3(cross3(z, x));
    (origin, x, y, z)
}

fn p21_dist_point_to_curve(
    p: V3,
    curve: &P21Entity,
    entities: &BTreeMap<usize, P21Entity>,
    pts: &BTreeMap<usize, V3>,
    dirs: &BTreeMap<usize, V3>,
) -> f64 {
    match curve.kind.as_str() {
        "LINE" => {
            let (P21Val::Ref(pid), P21Val::Ref(vid)) = (&curve.args[1], &curve.args[2]) else {
                return 0.0;
            };
            let p0 = pts[pid];
            let vec = &entities[vid];
            let P21Val::Ref(did) = vec.args[1] else {
                return 0.0;
            };
            let d = dirs[&did];
            let rel = sub3(p, p0);
            norm3(sub3(rel, mul3(d, dot3(rel, d))))
        }
        "CIRCLE" => {
            let (P21Val::Ref(ax_id), r) = (&curve.args[1], expect_real(&curve.args, 2, 0, "").unwrap_or(0.0)) else {
                return 0.0;
            };
            let (c, _, _, z) = extract_axis2(*ax_id, entities, pts, dirs);
            let d = sub3(p, c);
            let dz = dot3(d, z);
            let rho = norm3(sub3(d, mul3(z, dz)));
            dz.hypot(rho - r)
        }
        "ELLIPSE" => {
            let P21Val::Ref(ax_id) = curve.args[1] else {
                return 0.0;
            };
            let a = expect_real(&curve.args, 2, 0, "").unwrap_or(1.0);
            let b = expect_real(&curve.args, 3, 0, "").unwrap_or(1.0);
            let (c, x, y, z) = extract_axis2(ax_id, entities, pts, dirs);
            let d = sub3(p, c);
            let dz = dot3(d, z);
            let qx = dot3(d, x);
            let qy = dot3(d, y);
            let val = (qx / a).powi(2) + (qy / b).powi(2) - 1.0;
            dz.abs().max(val.abs() * b * 0.5)
        }
        _ => 0.0,
    }
}

fn p21_dist_point_to_surface(
    p: V3,
    surf: &P21Entity,
    entities: &BTreeMap<usize, P21Entity>,
    pts: &BTreeMap<usize, V3>,
    dirs: &BTreeMap<usize, V3>,
) -> f64 {
    match surf.kind.as_str() {
        "PLANE" => {
            let P21Val::Ref(ax_id) = surf.args[1] else {
                return 0.0;
            };
            let (o, _, _, z) = extract_axis2(ax_id, entities, pts, dirs);
            dot3(sub3(p, o), z).abs()
        }
        "CYLINDRICAL_SURFACE" => {
            let P21Val::Ref(ax_id) = surf.args[1] else {
                return 0.0;
            };
            let r = expect_real(&surf.args, 2, 0, "").unwrap_or(0.0);
            let (o, _, _, z) = extract_axis2(ax_id, entities, pts, dirs);
            let d = sub3(p, o);
            let rad = sub3(d, mul3(z, dot3(d, z)));
            (norm3(rad) - r).abs()
        }
        "CONICAL_SURFACE" => {
            let P21Val::Ref(ax_id) = surf.args[1] else {
                return 0.0;
            };
            let r = expect_real(&surf.args, 2, 0, "").unwrap_or(0.0);
            let ang = expect_real(&surf.args, 3, 0, "").unwrap_or(0.0);
            let (o, _, _, z) = extract_axis2(ax_id, entities, pts, dirs);
            let d = sub3(p, o);
            let zv = dot3(d, z);
            let rho = norm3(sub3(d, mul3(z, zv)));
            let expected_rho = r + zv * ang.tan();
            ((rho - expected_rho) * ang.cos()).abs()
        }
        "SPHERICAL_SURFACE" => {
            let P21Val::Ref(ax_id) = surf.args[1] else {
                return 0.0;
            };
            let r = expect_real(&surf.args, 2, 0, "").unwrap_or(0.0);
            let (c, _, _, _) = extract_axis2(ax_id, entities, pts, dirs);
            (norm3(sub3(p, c)) - r).abs()
        }
        "TOROIDAL_SURFACE" => {
            let P21Val::Ref(ax_id) = surf.args[1] else {
                return 0.0;
            };
            let maj = expect_real(&surf.args, 2, 0, "").unwrap_or(0.0);
            let min = expect_real(&surf.args, 3, 0, "").unwrap_or(0.0);
            let (o, _, _, z) = extract_axis2(ax_id, entities, pts, dirs);
            let d = sub3(p, o);
            let dz = dot3(d, z);
            let rho = norm3(sub3(d, mul3(z, dz)));
            ((rho - maj).hypot(dz) - min).abs()
        }
        _ => 0.0,
    }
}

// ============================================================================
// Unit Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::eval::Tier;
    use crate::model::{Axis, ContourSeg, LoftInterp, Model, SpineSeg, TStep};
    use crate::select::Selector;

    #[test]
    fn rejects_2d_model_and_non_complex_tier() {
        let mut m2 = Model::new_2d();
        let r = m2.rect("r", (0.0, 0.0), (1.0, 1.0));
        m2.overlay(&[("r", r)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let err2 = export_evaluated_to_step(&ev2, &StepExportOptions::default()).unwrap_err();
        assert!(err2.0.contains("3D") && err2.0.contains("export_gds"), "got: {}", err2.0);

        let mut m3 = Model::new_3d();
        let b = m3.box_("b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        m3.overlay(&[("b", b)]);
        let ev_cls = m3.eval(Tier::Classify).unwrap();
        assert!(export_evaluated_to_step(&ev_cls, &StepExportOptions::default()).is_err());
    }

    #[test]
    fn exports_box_cylinder_cone_sphere_torus_and_ap242() {
        let mut m = Model::new_3d();
        let bx = m.box_("bx", (-6.0, -1.0, 0.0), (-4.0, 1.0, 2.0));
        let cyl = m.cylinder("cyl", (-2.0, 0.0, 0.0), 0.75, 2.0);
        let cone = m.cone("cone", (1.0, 0.0, 0.0), 0.8, 0.3, 2.0);
        let sharp_cone = m.cone("sharp", (4.0, 0.0, 0.0), 0.7, 0.0, 2.0);
        let sph = m.sphere("sph", (7.0, 0.0, 1.0), 0.9);
        let tor = m.torus("tor", (11.0, 0.0, 1.0), 1.5, 0.4);
        m.overlay(&[
            ("box_body", bx),
            ("cyl_body", cyl),
            ("cone_body", cone),
            ("sharp_body", sharp_cone),
            ("sphere_body", sph),
            ("torus_body", tor),
        ]);
        let ev = m.eval(Tier::Complex).unwrap();

        for schema in [StepSchema::Ap214, StepSchema::Ap242] {
            let opts = StepExportOptions { schema, product_name: "primitives_asm".into(), ..Default::default() };
            let out = export_evaluated_to_step(&ev, &opts).unwrap();
            let text = std::str::from_utf8(&out.step_bytes).unwrap();
            assert_eq!(out.report.solid_count, 6);
            assert_eq!(out.report.open_loops, 0);
            assert_eq!(out.report.non_opposite_shared_edges, 0);
            assert_eq!(out.report.faceted_faces, 0);
            assert!(out.warnings.is_empty(), "unexpected warnings: {:?}", out.warnings);
            assert_eq!(out.report.euler_chars["box_body"], 2);
            assert_eq!(out.report.euler_chars["cyl_body"], 2);
            assert_eq!(out.report.euler_chars["cone_body"], 2);
            assert_eq!(out.report.euler_chars["sharp_body"], 2);
            assert_eq!(out.report.euler_chars["sphere_body"], 2);
            assert_eq!(out.report.euler_chars["torus_body"], 0);

            for tok in [
                "PLANE(",
                "CYLINDRICAL_SURFACE(",
                "CONICAL_SURFACE(",
                "SPHERICAL_SURFACE(",
                "TOROIDAL_SURFACE(",
                "SI_UNIT($,.METRE.)",
                "NEXT_ASSEMBLY_USAGE_OCCURRENCE(",
            ] {
                assert!(text.contains(tok), "missing {tok}");
            }
            if schema == StepSchema::Ap242 {
                assert!(text.contains("AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"));
            } else {
                assert!(text.contains("AUTOMOTIVE_DESIGN"));
            }
        }
    }

    #[test]
    fn exports_booleans_plc3_curved_and_cad3_features() {
        // 1. Box minus through-cylinder (genus 1 -> Euler 0)
        let mut m1 = Model::new_3d();
        let bx = m1.box_("bx", (-1.0, -1.0, 0.0), (1.0, 1.0, 1.0));
        let hole = m1.cylinder("hole", (0.0, 0.0, -0.5), 0.4, 2.0);
        let plate = m1.difference("plate", bx, &[hole]);
        m1.overlay(&[("plate", plate)]);
        let ev1 = m1.eval(Tier::Complex).unwrap();
        let out1 = export_evaluated_to_step(&ev1, &StepExportOptions::default()).unwrap();
        assert_eq!(out1.report.euler_chars["plate"], 0);
        assert_eq!(out1.report.open_loops, 0);
        assert_eq!(out1.report.non_opposite_shared_edges, 0);

        // 2. Transverse Box minus X-aligned Cylinder (plc3 path, genus 1 -> Euler 0)
        let mut m2 = Model::new_3d();
        let bx2 = m2.box_("bx2", (-1.0, -1.0, -1.0), (1.0, 1.0, 1.0));
        let cyl_x = m2.cylinder_along("cyl_x", Axis::X, (-2.0, 0.0, 0.0), 0.35, 4.0);
        let blk = m2.difference("blk", bx2, &[cyl_x]);
        m2.overlay(&[("blk", blk)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        let out2 = export_evaluated_to_step(&ev2, &StepExportOptions::default()).unwrap();
        assert_eq!(out2.report.euler_chars["blk"], 0);
        assert_eq!(out2.report.open_loops, 0);
        assert_eq!(out2.report.non_opposite_shared_edges, 0);

        // 3. Multi-body assembly: Box + Fillet3d + Chamfer3d + open-top Shell
        let mut m3 = Model::new_3d();
        let b0 = m3.box_("b0", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        let b_fil_src = m3.box_("b_fil_src", (2.0, 0.0, 0.0), (3.0, 1.0, 1.0));
        let b_fil = m3.fillet_3d("b_fil", b_fil_src, Selector::parse("creases(extreme(+z))").unwrap(), 0.15);
        let b_ch_src = m3.box_("b_ch_src", (4.0, 0.0, 0.0), (5.0, 1.0, 1.0));
        let b_ch = m3.chamfer_3d("b_ch", b_ch_src, Selector::parse("creases(extreme(+z))").unwrap(), 0.15);
        let b_sh_src = m3.box_("b_sh_src", (6.0, 0.0, 0.0), (7.0, 1.0, 1.0));
        let b_sh = m3.shell("b_sh", b_sh_src, 0.1, Some(Selector::parse("extreme(+z)").unwrap()));
        m3.overlay(&[("plain", b0), ("filleted", b_fil), ("chamfered", b_ch), ("shelled", b_sh)]);
        let ev3 = m3.eval(Tier::Complex).unwrap();
        let out3 = export_evaluated_to_step(&ev3, &StepExportOptions::default()).unwrap();
        assert_eq!(out3.report.solid_count, 4);
        assert_eq!(out3.report.open_loops, 0);
        assert_eq!(out3.report.non_opposite_shared_edges, 0);
        assert_eq!(out3.report.euler_chars["plain"], 2);
        assert_eq!(out3.report.euler_chars["filleted"], 2);
        assert_eq!(out3.report.euler_chars["chamfered"], 2);
        assert_eq!(out3.report.euler_chars["shelled"], 2);

        // 4. Coaxial tube Shell / Revolved washer (genus 1 -> Euler 0)
        let mut m4 = Model::new_3d();
        let prof = m4.rect("tube_p", (0.5, 0.0), (1.0, 2.0));
        let tube = m4.revolve("tube", prof, (0.0, 0.0, 0.0));
        m4.overlay(&[("tube", tube)]);
        let ev4 = m4.eval(Tier::Complex).unwrap();
        let out4 = export_evaluated_to_step(&ev4, &StepExportOptions::default()).unwrap();
        assert_eq!(out4.report.euler_chars["tube"], 0);
        assert_eq!(out4.report.open_loops, 0);
        assert_eq!(out4.report.non_opposite_shared_edges, 0);
    }

    #[test]
    fn exports_sweep_loft_faceted_with_warning_and_rotated_planar_and_bezier() {
        // 1. Curved Sweep3 -> watertight faceted fallback + warning
        let mut m_sw = Model::new_3d();
        let c_prof = m_sw.circle("prof", (0.0, 0.0), 0.25);
        let sw = m_sw.sweep(
            "sw",
            c_prof,
            vec![SpineSeg::Arc {
                center: [1.0.into(), 0.0.into(), 0.0.into()],
                start: [0.0.into(), 0.0.into(), 0.0.into()],
                axis: [0.0.into(), 0.0.into(), 1.0.into()],
                angle_deg: 90.0.into(),
            }],
        );
        m_sw.overlay(&[("pipe", sw)]);
        let ev_sw = m_sw.eval(Tier::Complex).unwrap();
        let out_sw = export_evaluated_to_step(&ev_sw, &StepExportOptions::default()).unwrap();
        assert_eq!(out_sw.report.open_loops, 0);
        assert_eq!(out_sw.report.non_opposite_shared_edges, 0);
        assert!(out_sw.report.faceted_faces > 0);
        assert_eq!(out_sw.report.euler_chars["pipe"], 2);
        assert!(out_sw.warnings.iter().any(|w| w.contains("Sweep3/Loft3") && w.contains("pipe")));

        // 2. Loft3 -> watertight faceted fallback + warning
        let mut m_lf = Model::new_3d();
        let s1 = m_lf.rect("s1", (-0.5, -0.5), (0.5, 0.5));
        let s2 = m_lf.circle("s2", (0.0, 0.0), 0.4);
        let lf = m_lf.loft_along("lf", Axis::Z, &[(s1, 0.0), (s2, 1.5)], LoftInterp::Linear);
        m_lf.overlay(&[("adapter", lf)]);
        let ev_lf = m_lf.eval(Tier::Complex).unwrap();
        let out_lf = export_evaluated_to_step(&ev_lf, &StepExportOptions::default()).unwrap();
        assert_eq!(out_lf.report.open_loops, 0);
        assert_eq!(out_lf.report.non_opposite_shared_edges, 0);
        assert!(out_lf.report.faceted_faces > 0);
        assert_eq!(out_lf.report.euler_chars["adapter"], 2);
        assert!(out_lf.warnings.iter().any(|w| w.contains("Sweep3/Loft3") && w.contains("adapter")));

        // 3. Rotated planar box (planar.rs path)
        let mut m_pl = Model::new_3d();
        let bx = m_pl.box_("bx", (0.0, 0.0, 0.0), (1.0, 2.0, 3.0));
        let rot = m_pl.transform(
            "rot",
            bx,
            vec![TStep::Rotate { axis: Axis::X, deg: 25.0.into(), about: [0.0.into(), 0.0.into(), 0.0.into()] }],
        );
        m_pl.overlay(&[("tilted", rot)]);
        let ev_pl = m_pl.eval(Tier::Complex).unwrap();
        let out_pl = export_evaluated_to_step(&ev_pl, &StepExportOptions::default()).unwrap();
        assert_eq!(out_pl.report.euler_chars["tilted"], 2);
        assert_eq!(out_pl.report.analytic_faces, 6);
        assert_eq!(out_pl.report.open_loops, 0);
        assert_eq!(out_pl.report.non_opposite_shared_edges, 0);

        // 4. Bezier Contour Extrude along Axis::Y (tests left-handed Axis::Y + SURFACE_OF_LINEAR_EXTRUSION + B_SPLINE)
        let mut m_bz = Model::new_3d();
        let prof_bz = m_bz.contour(
            "d_prof",
            vec![
                ContourSeg::line((0.0, 0.0), (2.0, 0.0)),
                ContourSeg::cubic((2.0, 0.0), (2.5, 0.5), (2.5, 1.5), (2.0, 2.0)),
                ContourSeg::line((2.0, 2.0), (0.0, 2.0)),
                ContourSeg::line((0.0, 2.0), (0.0, 0.0)),
            ],
        );
        let ex_y = m_bz.extrude_along("ex_y", Axis::Y, prof_bz, 0.0, 1.5);
        m_bz.overlay(&[("bezier_y", ex_y)]);
        let ev_bz = m_bz.eval(Tier::Complex).unwrap();
        let out_bz = export_evaluated_to_step(&ev_bz, &StepExportOptions::default()).unwrap();
        let text_bz = std::str::from_utf8(&out_bz.step_bytes).unwrap();
        assert_eq!(out_bz.report.euler_chars["bezier_y"], 2);
        assert_eq!(out_bz.report.open_loops, 0);
        assert_eq!(out_bz.report.non_opposite_shared_edges, 0);
        assert!(text_bz.contains("SURFACE_OF_LINEAR_EXTRUSION("));
        assert!(text_bz.contains("B_SPLINE_CURVE_WITH_KNOTS("));
    }

    #[test]
    fn validator_catches_dangling_ref_open_loop_and_unpaired_edge() {
        let mut m = Model::new_3d();
        let b = m.box_("b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        m.overlay(&[("b", b)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let s = export_evaluated_to_step_string(&ev, &StepExportOptions::default()).unwrap();

        // Corrupt 1: dangling reference
        let bad_ref = s.replacen("CLOSED_SHELL('',(#", "CLOSED_SHELL('',(#999999,#", 1);
        assert!(validate_step_bytes(bad_ref.as_bytes()).is_err());

        // Corrupt 2: break EDGE_LOOP closure / edge pairing by flipping one ORIENTED_EDGE direction
        if let Some(pos) = s.find("ORIENTED_EDGE(") {
            let mut mutated = s.clone();
            if let Some(rel) = mutated[pos..].find(".T.)") {
                mutated.replace_range(pos + rel..pos + rel + 4, ".F.)");
            } else if let Some(rel) = mutated[pos..].find(".F.)") {
                mutated.replace_range(pos + rel..pos + rel + 4, ".T.)");
            }
            let rep = validate_step_bytes(mutated.as_bytes()).unwrap();
            assert!(rep.open_loops > 0 || rep.non_opposite_shared_edges > 0);
        }
    }
}
