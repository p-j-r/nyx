//! Adaptive meshing of a 3D `geom` model (ADR 51): the metric adaptation of `adapt::drive3` driven by the exact faces of the model.
//!
//! The 2D adaptive mesher starts from the simple mesh, builds a metric from what the model asks for (region sizes, curvature) and what the
//! physics asks for (wavelengths), and adapts. This is the same in 3D with the tetrahedral lattice mesh as the start mesh and `adapt3` as
//! the engine. Three things are specific to 3D and live here:
//!
//! * **The oracle** (`GeomOracle3`): a vertex that slides over a boundary or interface patch is projected onto the *exact* geom face
//!   (`Complex::facet_project`: plane, sphere, torus, cylinder wall) instead of the triangles of the start mesh, so refining a sphere
//!   converges to the sphere. Creases and corners keep the polylines of the start mesh (`FacetGeometry`): straight creases are exact,
//!   curved ones are as good as the start mesh, like the lattice mesher itself (ADR 40).
//! * **Interface facets.** `Work3::to_mesh` returns the facets of the outer boundary only. The mesher of ADR 40 also writes the faces
//!   between regions as labelled facets, so they are written back here, labelled by the nearest geom face between exactly those two
//!   regions (the rule of `GeomDomain3::boundary_label`).
//! * **Sizes.** `vertex_sizes3` is the 3D counterpart of the 2D `vertex_sizes`: the size of the region of every cell, the sizes at which a
//!   chord of a curved face stays within `max_dev`; `geometry_floor3` is the part the geometry insists on whatever a solution does.

use crate::adapt::drive::AdaptReport;
use crate::adapt::drive3::{adapt3_with, adapt3_with_tagged};
use crate::adapt::field3::BackgroundMetric3;
use crate::adapt::geom3::{FacetGeometry, Geometry3};
use crate::adapt::metric::{isotropic, Sym};
use crate::adapt::ops3::AdaptOptions3;
use crate::adapt::topo::Sig;
use crate::adapt::topo3::{TaggedTopo3, TopoOptions3, Work3};
use crate::adapt::work::{simplex_to_adapt, SimplexMesh as WorkMesh};
use crate::mesh::SimplexMesh;
use crate::meshing::bvh3::{Aabb3, Bvh3};
use crate::meshing::geomdrive::{GeomMeshOpts, MeshedGeom};
pub use crate::meshing::geomdrive3::{crease_of_edge, face_id_for_label, face_ids_for_label};
use crate::meshing::geomdrive3::{
    edge3_radius, project_crease_from_complex, project_crease_newton, GeomDomain3,
};
use crate::meshing::Adaptive;
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::select::EntityKind;
use std::collections::{BTreeMap, HashMap, HashSet};

/// The faces of a model as the adaptation needs them: the domain numbers on their two sides, their boundary number and their box.
pub struct FaceTable<'a> {
    ev: &'a Evaluated,
    /// domain numbers of the regions on the two sides of every face (`i32::MIN`: nothing)
    sides: Vec<(i32, i32)>,
    label: Vec<i32>,
    boxes: Vec<geom::math::Aabb>,
    is_sheet: Vec<bool>,
    /// flat 3D BVH over all faces (`F0.2`)
    face_bvh: Bvh3,
    /// flat 3D BVH over `Complex::edges3` (`F0.2`)
    edge3_bvh: Bvh3,
}

impl<'a> FaceTable<'a> {
    pub fn new(ev: &'a Evaluated, labels: &LabelMap) -> Result<Self, String> {
        let cx = ev.complex();
        let nf = cx.facet_count();
        let dom = |r: Option<u32>| r.map_or(i32::MIN, |r| labels.domains[r as usize].id);
        let sides = (0..nf as u32)
            .map(|i| {
                let (a, b) = cx.facet_sides(i);
                (dom(a), dom(b))
            })
            .collect();
        let boxes: Vec<geom::math::Aabb> = (0..nf as u32).map(|i| cx.facet_bbox(i)).collect();
        let face_bvh = Bvh3::build(boxes.iter().map(Aabb3::from_geom).collect());
        let edge3_bvh = Bvh3::build(
            cx.edges3
                .iter()
                .map(|e| Aabb3::from_geom(&e.bbox))
                .collect(),
        );
        let is_sheet = (0..nf)
            .map(|i| {
                cx.faces
                    .get(i)
                    .is_some_and(|f| f.is_sheet() || (f.is_imprint() && f.first == f.second))
            })
            .collect();
        let label = (0..nf as u32)
            .map(|i| {
                labels
                    .label_of_edge(i)
                    .ok_or_else(|| format!("face '{}' has no boundary label", cx.facet_name(i)))
            })
            .collect::<Result<Vec<i32>, String>>()?;
        Ok(FaceTable {
            ev,
            sides,
            label,
            boxes,
            is_sheet,
            face_bvh,
            edge3_bvh,
        })
    }

    /// Sorted, deduplicated 1-based boundary labels of all 2D `Op::Sheet` faces in the model.
    pub fn sheet_labels(&self) -> Vec<i32> {
        let mut out: Vec<i32> = (0..self.label.len())
            .filter(|&i| self.is_sheet[i])
            .map(|i| self.label[i])
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Distance from `p` to face `i` and the closest point; the box of the face gives a lower bound that skips the projection.
    fn distance(&self, i: usize, p: [f64; 3], cap: f64) -> (f64, Option<[f64; 3]>) {
        let b = &self.boxes[i];
        let d = (0..3)
            .map(|k| (b.lo[k] - p[k]).max(p[k] - b.hi[k]).max(0.0).powi(2))
            .sum::<f64>()
            .sqrt();
        if d > cap {
            return (d, None);
        }
        let q = self.ev.complex().facet_project(i as u32, p);
        (
            ((q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2)).sqrt(),
            Some(q),
        )
    }

    fn closest_of(&self, p: [f64; 3], cands: impl Iterator<Item = usize>) -> Option<[f64; 3]> {
        let mut best = (f64::INFINITY, None);
        for i in cands {
            let (d, q) = self.distance(i, p, best.0);
            if let (true, Some(q)) = (d < best.0, q) {
                best = (d, Some(q));
            }
        }
        best.1
    }

    /// The boundary number of the nearest of the faces `cands` to `p`.
    pub fn nearest_of(&self, p: [f64; 3], cands: impl Iterator<Item = usize>) -> Option<i32> {
        let mut best = (f64::INFINITY, None);
        for i in cands {
            let (d, _) = self.distance(i, p, best.0);
            if d < best.0 {
                best = (d, Some(self.label[i]));
            }
        }
        best.1
    }

    /// Faces a boundary or sheet patch of label `l` may lie on.
    fn faces_of_label(&self, l: i32) -> Vec<usize> {
        (0..self.label.len())
            .filter(|&i| self.label[i] == l)
            .collect()
    }

    /// Non-sheet faces between exactly the domains `a` and `b`.
    fn faces_between(&self, a: i32, b: i32) -> Vec<usize> {
        (0..self.sides.len())
            .filter(|&i| !self.is_sheet[i] && (self.sides[i] == (a, b) || self.sides[i] == (b, a)))
            .collect()
    }

    /// The boundary number of the non-sheet face a facet with centroid `p` between the domains `a` and `b` lies on:
    /// the nearest non-sheet face between exactly those two domains, else the nearest non-sheet face of all (`Bvh3`, `F0.2`).
    pub fn interface_label(&self, p: [f64; 3], a: i32, b: i32) -> i32 {
        for pass in 0..2 {
            let hit = self.face_bvh.nearest_point(p, f64::INFINITY, |id, cap| {
                let i = id as usize;
                if self.is_sheet[i] {
                    return None;
                }
                let s = self.sides[i];
                if pass == 0 && !(s == (a, b) || s == (b, a)) {
                    return None;
                }
                let (d, q) = self.distance(i, p, cap);
                (q.is_some() && d <= cap).then_some((d, self.label[i]))
            });
            if let Some((_, _, lab)) = hit {
                return lab;
            }
        }
        1
    }
}

/// The exact geometry as the oracle of the 3D adaptation.
pub struct GeomOracle3<'a> {
    table: &'a FaceTable<'a>,
    /// candidate faces of every patch of the working mesh
    cands: Vec<Vec<usize>>,
    /// optional per-patch BVH when a patch has >8 candidate faces (`F0.2`)
    patch_bvhs: Vec<Option<Bvh3>>,
    /// candidate 3D edges (`Complex::edges3`) of every crease curve (`F0.3`, enabled for all 3D models)
    curve_cands: Vec<Vec<u32>>,
    /// fallback coupled 2-surface face pairs `(fi_a, fi_b)` for curved creases without an `edges3` entry (`F0.4`)
    curve_face_pairs: Vec<Option<(u32, u32)>>,
    /// characteristic length scale of the model for Newton tolerances
    scale: f64,
    base: FacetGeometry,
}

impl<'a> GeomOracle3<'a> {
    pub fn from_work(table: &'a FaceTable<'a>, w: &Work3) -> Self {
        let cands: Vec<Vec<usize>> = w
            .patches
            .iter()
            .map(|p| match p.sig {
                Sig::Bnd(l) | Sig::Sheet(l) => table.faces_of_label(l),
                Sig::Iface(a, b) => table.faces_between(a, b),
            })
            .collect();
        let patch_bvhs: Vec<Option<Bvh3>> = cands
            .iter()
            .map(|cs| {
                if cs.len() > 8 {
                    let boxes: Vec<Aabb3> = cs
                        .iter()
                        .map(|&fi| Aabb3::from_geom(&table.boxes[fi]))
                        .collect();
                    Some(Bvh3::build(boxes))
                } else {
                    None
                }
            })
            .collect();

        let cx = table.ev.complex();
        let mut bb_lo = [f64::INFINITY; 3];
        let mut bb_hi = [f64::NEG_INFINITY; 3];
        for p in &w.pts {
            for k in 0..3 {
                bb_lo[k] = bb_lo[k].min(p[k]);
                bb_hi[k] = bb_hi[k].max(p[k]);
            }
        }
        let diag = ((bb_hi[0] - bb_lo[0]).powi(2)
            + (bb_hi[1] - bb_lo[1]).powi(2)
            + (bb_hi[2] - bb_lo[2]).powi(2))
        .sqrt()
        .max(1e-30);
        let end_tol = 1e-5 * diag;

        let mut curve_segs: Vec<Vec<([f64; 3], [f64; 3])>> = vec![Vec::new(); w.curves.len()];
        let mut es: Vec<_> = w.curve_of.iter().collect();
        es.sort_unstable();
        for (e, &cid) in es {
            curve_segs[cid as usize].push((w.pts[e[0] as usize], w.pts[e[1] as usize]));
        }
        let dist3 = |a: [f64; 3], b: [f64; 3]| -> f64 {
            ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
        };

        // F0.3: build `curve_cands` for ALL 3D models (not gated on `has_sheets`), using `edge3_bvh` (`F0.2`).
        let curve_cands: Vec<Vec<u32>> = if cx.edges3.is_empty() {
            vec![Vec::new(); w.curves.len()]
        } else {
            let mut bvh_hits = Vec::new();
            (0..w.curves.len())
                .map(|ci| {
                    let sigs = &w.curves[ci].sigs;
                    let sheet_labs: Vec<i32> = sigs
                        .iter()
                        .filter_map(|s| match *s {
                            Sig::Sheet(l) => Some(l),
                            _ => None,
                        })
                        .collect();
                    let segs = &curve_segs[ci];
                    if segs.is_empty() {
                        return Vec::new();
                    }
                    let mut cbox = Aabb3::EMPTY;
                    for &(pa, pb) in segs {
                        cbox.grow(pa);
                        cbox.grow(pb);
                    }
                    bvh_hits.clear();
                    table
                        .edge3_bvh
                        .query_aabb(&cbox.pad(end_tol), &mut bvh_hits);
                    let mut out = Vec::new();
                    for &ei in &bvh_hits {
                        let e3 = &cx.edges3[ei as usize];
                        let topo_match = if !sheet_labs.is_empty() {
                            sheet_labs.iter().all(|&sl| {
                                e3.faces.iter().any(|&fi| {
                                    table.is_sheet[fi as usize] && table.label[fi as usize] == sl
                                })
                            })
                        } else {
                            sigs.iter().all(|sg| match *sg {
                                Sig::Bnd(l) => {
                                    e3.faces.iter().any(|&fi| table.label[fi as usize] == l)
                                }
                                Sig::Iface(a, b) => e3.faces.iter().any(|&fi| {
                                    let s = table.sides[fi as usize];
                                    s == (a, b) || s == (b, a)
                                }),
                                Sig::Sheet(_) => false,
                            })
                        };
                        if !topo_match {
                            continue;
                        }
                        let geom_match = segs.iter().any(|&(pa, pb)| {
                            dist3(cx.edge3_closest(ei, pa).0, pa) <= end_tol
                                && dist3(cx.edge3_closest(ei, pb).0, pb) <= end_tol
                        });
                        if geom_match {
                            out.push(ei);
                        }
                    }
                    out
                })
                .collect()
        };

        // F0.4: for curved crease curves not covered by `cx.edges3`, record the best pair of incident faces
        // `(fi_a, fi_b)` so `project_crease` can run coupled 2-surface Newton projection.
        let curve_face_pairs: Vec<Option<(u32, u32)>> = (0..w.curves.len())
            .map(|ci| {
                if !curve_cands[ci].is_empty() || curve_segs[ci].is_empty() {
                    return None;
                }
                let sigs = &w.curves[ci].sigs;
                if sigs.len() < 2 {
                    return None;
                }
                let (pa, pb) = curve_segs[ci][curve_segs[ci].len() / 2];
                let mid = [
                    0.5 * (pa[0] + pb[0]),
                    0.5 * (pa[1] + pb[1]),
                    0.5 * (pa[2] + pb[2]),
                ];
                let mut picked: Vec<u32> = Vec::new();
                for sg in sigs {
                    let fcands = match *sg {
                        Sig::Bnd(l) | Sig::Sheet(l) => table.faces_of_label(l),
                        Sig::Iface(a, b) => table.faces_between(a, b),
                    };
                    let mut best_f: Option<(f64, u32)> = None;
                    for fi in fcands {
                        let (d, _) = table.distance(fi, mid, best_f.map_or(f64::INFINITY, |x| x.0));
                        if best_f.is_none_or(|(bd, _)| d < bd) {
                            best_f = Some((d, fi as u32));
                        }
                    }
                    if let Some((_, fi)) = best_f {
                        if !picked.contains(&fi) {
                            picked.push(fi);
                        }
                    }
                }
                if picked.len() >= 2 && picked.iter().any(|&fi| cx.facet_kind(fi) != "plane") {
                    Some((picked[0], picked[1]))
                } else {
                    None
                }
            })
            .collect();

        GeomOracle3 {
            table,
            cands,
            patch_bvhs,
            curve_cands,
            curve_face_pairs,
            scale: diag,
            base: FacetGeometry::from_work(w),
        }
    }
}

impl Geometry3 for GeomOracle3<'_> {
    fn project_surface(&self, p: [f64; 3], patch: u32) -> [f64; 3] {
        let idx = patch as usize;
        let c = &self.cands[idx];
        if c.is_empty() || std::env::var_os("NYX_NO_ORACLE").is_some() {
            return self.base.project_surface(p, patch);
        }
        if let Some(bvh) = &self.patch_bvhs[idx] {
            if let Some((_, _, q)) = bvh.nearest_point(p, f64::INFINITY, |local_id, cap| {
                let fi = c[local_id as usize];
                let (d, q) = self.table.distance(fi, p, cap);
                q.filter(|_| d <= cap).map(|q| (d, q))
            }) {
                return q;
            }
        }
        self.table.closest_of(p, c.iter().copied()).unwrap_or(p)
    }
    fn project_crease(&self, p: [f64; 3], curve: u32) -> [f64; 3] {
        if std::env::var_os("NYX_NO_ORACLE").is_some() {
            return self.base.project_crease(p, curve);
        }
        let ci = curve as usize;
        let c = &self.curve_cands[ci];
        let cx = self.table.ev.complex();
        if !c.is_empty() {
            let mut best = (f64::INFINITY, p);
            for &ei in c {
                let b = &cx.edges3[ei as usize].bbox;
                let db = (0..3)
                    .map(|k| (b.lo[k] - p[k]).max(p[k] - b.hi[k]).max(0.0).powi(2))
                    .sum::<f64>()
                    .sqrt();
                if db >= best.0 {
                    continue;
                }
                let (q, _) = cx.edge3_closest(ei, p);
                let d =
                    ((q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2)).sqrt();
                if d < best.0 {
                    best = (d, q);
                }
            }
            return best.1;
        }
        if let Some((fi_a, fi_b)) = self.curve_face_pairs[ci] {
            if let Some(q) = project_crease_from_complex(cx, fi_a, fi_b, p, self.scale) {
                let d =
                    ((q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2)).sqrt();
                if d < 0.25 * self.scale {
                    return q;
                }
            }
        }
        self.base.project_crease(p, curve)
    }
}

/// Analytic 3D geometry oracle backed directly by `geom::complex::Complex3` (`F2.2`/`F2.3`).
///
/// Uses `Complex3::surface_of(face_id)` (`SurfHit3::{p, n, k1, k2}`) and `Complex3::face_bvh` for
/// exact surface projection, analytic normals, maximum principal curvature `|k1|.max(|k2|)`, and
/// chord deviation queries, and `Complex3::crease(crease_id)` (`CreaseGeom::project`) plus
/// coupled 2-surface Newton (`project_crease_newton`) for exact crease projection.
pub struct Complex3Oracle<'a> {
    c3: &'a geom::complex::Complex3,
    /// Per-patch candidate 0-based `FaceId`s in `Complex3`.
    patch_faces: Vec<Vec<u32>>,
    /// Per-curve candidate 0-based `CreaseId`s in `Complex3`.
    curve_creases: Vec<Vec<u32>>,
    /// Fallback coupled 2-surface face pairs `(fi_a, fi_b)` when no explicit `CreaseGeom` applies.
    curve_face_pairs: Vec<Option<(u32, u32)>>,
    scale: f64,
    base: FacetGeometry,
}

impl<'a> Complex3Oracle<'a> {
    pub fn from_work(c3: &'a geom::complex::Complex3, labels: &LabelMap, w: &Work3) -> Self {
        let dom_of = |r: Option<u32>| {
            r.map_or(i32::MIN, |ri| {
                labels
                    .domains
                    .get(ri as usize)
                    .map_or(ri as i32 + 1, |d| d.id)
            })
        };
        let face_sides: Vec<(i32, i32)> = c3
            .faces
            .iter()
            .map(|f| (dom_of(f.first), dom_of(f.second)))
            .collect();

        let patch_faces: Vec<Vec<u32>> = w
            .patches
            .iter()
            .map(|p| {
                let mut ids: Vec<u32> = if let Some(lab) = p.face_id.filter(|&l| l != i32::MIN) {
                    face_ids_for_label(labels, lab)
                        .into_iter()
                        .map(|f| f.0)
                        .collect()
                } else {
                    Vec::new()
                };
                if ids.is_empty() {
                    ids = match p.sig {
                        Sig::Bnd(l) | Sig::Sheet(l) => face_ids_for_label(labels, l)
                            .into_iter()
                            .map(|f| f.0)
                            .collect(),
                        Sig::Iface(a, b) => (0..c3.faces.len() as u32)
                            .filter(|&fi| {
                                let fc = &c3.faces[fi as usize];
                                !(fc.is_sheet() || (fc.is_imprint() && fc.first == fc.second))
                                    && (face_sides[fi as usize] == (a, b)
                                        || face_sides[fi as usize] == (b, a))
                            })
                            .collect(),
                    };
                }
                ids.retain(|&fi| (fi as usize) < c3.faces.len());
                ids.sort_unstable();
                ids.dedup();
                ids
            })
            .collect();

        let mut bb_lo = [f64::INFINITY; 3];
        let mut bb_hi = [f64::NEG_INFINITY; 3];
        for p in &w.pts {
            for k in 0..3 {
                bb_lo[k] = bb_lo[k].min(p[k]);
                bb_hi[k] = bb_hi[k].max(p[k]);
            }
        }
        let diag = ((bb_hi[0] - bb_lo[0]).powi(2)
            + (bb_hi[1] - bb_lo[1]).powi(2)
            + (bb_hi[2] - bb_lo[2]).powi(2))
        .sqrt()
        .max(1e-30);
        let end_tol = (1e-4 * diag).max(c3.tol * 8.0).max(1e-12);

        let mut curve_segs: Vec<Vec<([f64; 3], [f64; 3])>> = vec![Vec::new(); w.curves.len()];
        let mut es: Vec<_> = w.curve_of.iter().collect();
        es.sort_unstable();
        for (e, &cid) in es {
            curve_segs[cid as usize].push((w.pts[e[0] as usize], w.pts[e[1] as usize]));
        }

        let curve_creases: Vec<Vec<u32>> = w
            .curves
            .iter()
            .enumerate()
            .map(|(ci, cv)| {
                if let Some(cid) = cv.crease_id {
                    if c3.crease(cid).is_some() {
                        return vec![cid];
                    }
                }
                let mut found: Vec<u32> = Vec::new();
                for &(pa, pb) in &curve_segs[ci] {
                    if let Some(cid) = crease_of_edge(c3, pa, pb, end_tol) {
                        if !found.contains(&cid.0) {
                            found.push(cid.0);
                        }
                    }
                }
                found.sort_unstable();
                found
            })
            .collect();

        let curve_face_pairs: Vec<Option<(u32, u32)>> = w
            .curves
            .iter()
            .enumerate()
            .map(|(ci, cv)| {
                if !curve_creases[ci].is_empty() || curve_segs[ci].is_empty() || cv.sigs.len() < 2 {
                    return None;
                }
                let (pa, pb) = curve_segs[ci][curve_segs[ci].len() / 2];
                let mid = [
                    0.5 * (pa[0] + pb[0]),
                    0.5 * (pa[1] + pb[1]),
                    0.5 * (pa[2] + pb[2]),
                ];
                let mut picked: Vec<u32> = Vec::new();
                for sg in &cv.sigs {
                    let fcands: Vec<u32> = match *sg {
                        Sig::Bnd(l) | Sig::Sheet(l) => face_ids_for_label(labels, l)
                            .into_iter()
                            .map(|f| f.0)
                            .collect(),
                        Sig::Iface(a, b) => (0..c3.faces.len() as u32)
                            .filter(|&fi| {
                                let fc = &c3.faces[fi as usize];
                                !(fc.is_sheet() || (fc.is_imprint() && fc.first == fc.second))
                                    && (face_sides[fi as usize] == (a, b)
                                        || face_sides[fi as usize] == (b, a))
                            })
                            .collect(),
                    };
                    let mut best_f: Option<(f64, u32)> = None;
                    for fi in fcands {
                        let Some(surf) = c3.surface_of(fi) else {
                            continue;
                        };
                        let hit = surf.project(mid);
                        if best_f.is_none_or(|(bd, _)| hit.dist < bd) {
                            best_f = Some((hit.dist, fi));
                        }
                    }
                    if let Some((_, fi)) = best_f {
                        if !picked.contains(&fi) {
                            picked.push(fi);
                        }
                    }
                }
                if picked.len() >= 2 {
                    Some((picked[0], picked[1]))
                } else {
                    None
                }
            })
            .collect();

        Complex3Oracle {
            c3,
            patch_faces,
            curve_creases,
            curve_face_pairs,
            scale: diag,
            base: FacetGeometry::from_work(w),
        }
    }

    fn best_surface_hit(
        &self,
        patch: usize,
        p: [f64; 3],
    ) -> Option<(u32, geom::surface3::SurfHit3)> {
        let cands = self.patch_faces.get(patch)?;
        if cands.len() == 1 {
            let fi = cands[0];
            let surf = self.c3.surface_of(fi)?;
            return Some((fi, surf.project(p)));
        }
        let mut best: Option<(f64, u32, geom::surface3::SurfHit3)> = None;
        for &fi in cands {
            let bb = &self.c3.faces[fi as usize].bbox;
            let d_box = (0..3)
                .map(|k| (bb.lo[k] - p[k]).max(p[k] - bb.hi[k]).max(0.0).powi(2))
                .sum::<f64>()
                .sqrt();
            if best.is_some_and(|(bs, _, _)| d_box >= bs) {
                continue;
            }
            let Some(surf) = self.c3.surface_of(fi) else {
                continue;
            };
            let hit = surf.project(p);
            let score = hit.dist.max(d_box);
            if best.is_none_or(|(bs, bi, _)| score < bs || (score == bs && fi < bi)) {
                best = Some((score, fi, hit));
            }
        }
        if let Some((_, fi, hit)) = best {
            return Some((fi, hit));
        }
        // Fallback via `Complex3::face_bvh` when `patch_faces` had no surface-backed candidates.
        if !self.c3.face_bvh.is_empty() {
            let mut bvh_cands = Vec::new();
            self.c3
                .face_bvh
                .query_point(p, 0.05 * self.scale, |fi| bvh_cands.push(fi));
            bvh_cands.sort_unstable();
            bvh_cands.dedup();
            for fi in bvh_cands {
                let Some(surf) = self.c3.surface_of(fi) else {
                    continue;
                };
                let hit = surf.project(p);
                if best.is_none_or(|(bs, bi, _)| hit.dist < bs || (hit.dist == bs && fi < bi)) {
                    best = Some((hit.dist, fi, hit));
                }
            }
            if let Some((_, fi, hit)) = best {
                return Some((fi, hit));
            }
        }
        None
    }

    /// Direct analytic surface query by 0-based `FaceId` (`F2.3`).
    pub fn project_face(
        &self,
        face: geom::surface3::FaceId,
        p: [f64; 3],
    ) -> Option<geom::surface3::SurfHit3> {
        self.c3.surface_of(face.0).map(|s| s.project(p))
    }

    /// Direct analytic crease query by 0-based `CreaseId` (`F2.3`).
    pub fn project_crease_id(
        &self,
        crease: geom::surface3::CreaseId,
        p: [f64; 3],
    ) -> Option<geom::surface3::CurveHit3> {
        self.c3.crease(crease.0).map(|c| c.project(p))
    }
}

impl Geometry3 for Complex3Oracle<'_> {
    fn project_surface(&self, p: [f64; 3], patch: u32) -> [f64; 3] {
        if std::env::var_os("NYX_NO_ORACLE").is_some() {
            return self.base.project_surface(p, patch);
        }
        if let Some((_, hit)) = self.best_surface_hit(patch as usize, p) {
            if hit.p.iter().all(|x| x.is_finite()) {
                return hit.p;
            }
        }
        self.base.project_surface(p, patch)
    }

    fn project_crease(&self, p: [f64; 3], curve: u32) -> [f64; 3] {
        if std::env::var_os("NYX_NO_ORACLE").is_some() {
            return self.base.project_crease(p, curve);
        }
        let ci = curve as usize;
        if let Some(cids) = self.curve_creases.get(ci) {
            if !cids.is_empty() {
                let mut best: Option<(f64, [f64; 3])> = None;
                for &cid in cids {
                    if let Some(cr) = self.c3.crease(cid) {
                        let hit = cr.project(p);
                        if hit.p.iter().all(|x| x.is_finite())
                            && best.is_none_or(|(bd, _)| hit.dist < bd)
                        {
                            best = Some((hit.dist, hit.p));
                        }
                    }
                }
                if let Some((_, q)) = best {
                    return q;
                }
            }
        }
        if let Some(Some((fi_a, fi_b))) = self.curve_face_pairs.get(ci) {
            if let (Some(sa), Some(sb)) = (self.c3.surface_of(*fi_a), self.c3.surface_of(*fi_b)) {
                if let Some(q) = project_crease_newton(
                    p,
                    p,
                    self.scale,
                    |x| {
                        let h = sa.project(x);
                        (h.p, h.n)
                    },
                    |x| {
                        let h = sb.project(x);
                        (h.p, h.n)
                    },
                ) {
                    let d = ((q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2))
                        .sqrt();
                    if d < 0.25 * self.scale {
                        return q;
                    }
                }
            }
        }
        self.base.project_crease(p, curve)
    }

    fn surface_normal(&self, surf: usize, p: [f64; 3]) -> Option<[f64; 3]> {
        let (_, hit) = self.best_surface_hit(surf, p)?;
        let len = (hit.n[0] * hit.n[0] + hit.n[1] * hit.n[1] + hit.n[2] * hit.n[2]).sqrt();
        if len > 1e-15 && len.is_finite() {
            Some([hit.n[0] / len, hit.n[1] / len, hit.n[2] / len])
        } else {
            None
        }
    }

    fn surface_curvature(&self, surf: usize, p: [f64; 3]) -> Option<f64> {
        let (_, hit) = self.best_surface_hit(surf, p)?;
        let k = hit.k1.abs().max(hit.k2.abs());
        k.is_finite().then_some(k)
    }

    fn max_chord_distance(&self, surf: usize, a: [f64; 3], b: [f64; 3]) -> Option<f64> {
        let mut worst = 0.0f64;
        let mut any = false;
        for t in [0.25_f64, 0.5_f64, 0.75_f64] {
            let q = [
                a[0] + t * (b[0] - a[0]),
                a[1] + t * (b[1] - a[1]),
                a[2] + t * (b[2] - a[2]),
            ];
            if let Some((_, hit)) = self.best_surface_hit(surf, q) {
                if hit.dist.is_finite() {
                    worst = worst.max(hit.dist);
                    any = true;
                }
            }
        }
        any.then_some(worst)
    }
}

/// Faces between cells of different domains, labelled, oriented out of the lower-numbered domain.
pub fn interface_facets(
    point: &dyn Fn(u32) -> [f64; 3],
    cells: &[u32],
    cell_label: &[i32],
    table: &FaceTable,
) -> (Vec<[u32; 3]>, Vec<i32>) {
    interface_facets_full(
        point,
        cells,
        cell_label,
        table,
        &HashSet::new(),
        &BTreeMap::new(),
    )
}

/// Like [`interface_facets`], while also emitting surviving physical interior facets recorded in `preserved`
/// (such as `Op::Sheet` airbridges where `la == lb`, keeping their exact vertex orientation and `LabelMap` boundary id).
pub fn interface_facets_with_preserved(
    point: &dyn Fn(u32) -> [f64; 3],
    cells: &[u32],
    cell_label: &[i32],
    table: &FaceTable,
    preserved: &BTreeMap<[u32; 3], ([u32; 3], i32)>,
) -> (Vec<[u32; 3]>, Vec<i32>) {
    interface_facets_full(point, cells, cell_label, table, &HashSet::new(), preserved)
}

/// Like [`interface_facets`], skipping any sorted vertex triple already present in `skip`
/// (such as interior `Sig::Sheet` facets already emitted by `Work3::to_mesh`).
pub fn interface_facets_skipping(
    point: &dyn Fn(u32) -> [f64; 3],
    cells: &[u32],
    cell_label: &[i32],
    table: &FaceTable,
    skip: &HashSet<[u32; 3]>,
) -> (Vec<[u32; 3]>, Vec<i32>) {
    interface_facets_full(point, cells, cell_label, table, skip, &BTreeMap::new())
}

fn interface_facets_full(
    point: &dyn Fn(u32) -> [f64; 3],
    cells: &[u32],
    cell_label: &[i32],
    table: &FaceTable,
    skip: &HashSet<[u32; 3]>,
    preserved: &BTreeMap<[u32; 3], ([u32; 3], i32)>,
) -> (Vec<[u32; 3]>, Vec<i32>) {
    let mut faces: BTreeMap<[u32; 3], Vec<(usize, u32)>> = BTreeMap::new();
    for c in 0..cell_label.len() {
        let v = &cells[4 * c..4 * c + 4];
        for s in 0..4 {
            let f: Vec<u32> = (0..4).filter(|&i| i != s).map(|i| v[i]).collect();
            let mut k = [f[0], f[1], f[2]];
            k.sort_unstable();
            faces.entry(k).or_default().push((c, v[s]));
        }
    }
    let (mut out, mut labels) = (vec![], vec![]);
    for (k, cs) in faces {
        if cs.len() != 2 || skip.contains(&k) {
            continue;
        }
        if let Some(&(tri, lab)) = preserved.get(&k) {
            out.push(tri);
            labels.push(lab);
            continue;
        }
        let (la, lb) = (cell_label[cs[0].0], cell_label[cs[1].0]);
        if la == lb {
            continue;
        }
        let (owner, opp) = if la < lb { cs[0] } else { cs[1] };
        let _ = owner;
        let p = point;
        let (a, b, c) = (p(k[0]), p(k[1]), p(k[2]));
        let centroid = [
            (a[0] + b[0] + c[0]) / 3.0,
            (a[1] + b[1] + c[1]) / 3.0,
            (a[2] + b[2] + c[2]) / 3.0,
        ];
        let (u, v) = (
            [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
            [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
        );
        let n = [
            u[1] * v[2] - u[2] * v[1],
            u[2] * v[0] - u[0] * v[2],
            u[0] * v[1] - u[1] * v[0],
        ];
        let o = p(opp);
        let mut tri = k;
        if n[0] * (o[0] - a[0]) + n[1] * (o[1] - a[1]) + n[2] * (o[2] - a[2]) > 0.0 {
            tri.swap(1, 2);
        }
        out.push(tri);
        labels.push(table.interface_label(centroid, la, lb));
    }
    (out, labels)
}

/// Adapts a meshed 3D model to a metric given at every vertex of its mesh: graded, the faces of the model as the oracle, the labels of
/// cells and of boundary, sheet, and interface facets carried through.
pub fn adapt_to_metrics3(
    g: MeshedGeom,
    metrics: &[Sym<3>],
    a: &Adaptive,
) -> Result<(MeshedGeom, AdaptReport), String> {
    if g.mesh.dim != 3 {
        return Err("3D adaptation works on tetrahedral meshes".into());
    }
    if metrics.len() != g.mesh.n_points() {
        return Err(format!(
            "{} metrics for {} vertices",
            metrics.len(),
            g.mesh.n_points()
        ));
    }
    let table = FaceTable::new(&g.eval, &g.labels)?;
    let sheet_labels = table.sheet_labels();
    let mut old = simplex_to_adapt::<3>(&g.mesh)?;
    // Keep outer boundary facets and any two-sided interior sheets; non-sheet dielectric interfaces are written back afterwards.
    keep_boundary_and_sheet_facets(&mut old, &sheet_labels);
    let field = BackgroundMetric3::new_graded(&old, metrics, a.grade);
    // Against a curved surface the last splits and collapses never cancel out (the surface cannot conform exactly), so the default of 30
    // iterations to a 0.5 % change rate is spent on churn: stop at 2 %, after at most 12 iterations
    let opt = AdaptOptions3 {
        max_cells: a.max_cells,
        max_iter: 12,
        converge_frac: 0.02,
        sweep_frac: 0.003,
        ..AdaptOptions3::default()
    };
    // F0.3: preserve exact CAD corners on ALL 3D models (not gated on `sheet_labels`), alongside interior sheets when present.
    let fixed_vertices = geometry_vertices3(&g.eval, &old);
    // The geometry is known exactly, so on curved models the dihedral angle of a coarse facetted sphere
    // or cylinder is no reason to call interior chord edges creases (they would pin vertices to chords).
    // On purely planar 3D models (boxes, extrusions), keep `40.0` so sharp 90-degree edges between faces
    // of a shared signature/interface are preserved as creases during adaptation.
    let cx = g.eval.complex();
    let has_curved_faces = (0..cx.facet_count() as u32).any(|fi| cx.facet_kind(fi) != "plane");
    let topo = TopoOptions3 {
        crease_angle_deg: if has_curved_faces { 120.0 } else { 40.0 },
        corner_angle_deg: if sheet_labels.is_empty() { 40.0 } else { 75.0 },
        frozen_labels: crate::meshing::periodic_labels(&g),
        fixed_vertices,
        interior_sheet_labels: sheet_labels,
    };
    let result = adapt3_with(&old, &field, &topo, &opt, |w| {
        GeomOracle3::from_work(&table, w)
    })?;
    let wm = &result.mesh;
    let mut emitted: HashSet<[u32; 3]> = HashSet::with_capacity(wm.n_facets());
    for f in 0..wm.n_facets() {
        let fv = wm.facet(f);
        let mut k = [fv[0], fv[1], fv[2]];
        k.sort_unstable();
        emitted.insert(k);
    }
    let (extra, extra_labels) = interface_facets_skipping(
        &|v| wm.points[v as usize],
        &wm.cells,
        &wm.cell_label,
        &table,
        &emitted,
    );
    let mut facets = wm.facets.clone();
    let mut facet_labels = wm.facet_label.clone();
    for (t, l) in extra.iter().zip(&extra_labels) {
        facets.extend_from_slice(t);
        facet_labels.push(*l);
    }
    let points = wm.points.iter().flat_map(|p| p.iter().copied()).collect();
    let mesh = SimplexMesh::new(
        3,
        points,
        wm.cells.clone(),
        wm.cell_label.clone(),
        facets,
        facet_labels,
    );
    let cells = crate::mesh::Mesh::from_solver_mesh(&mesh)?;
    Ok((
        MeshedGeom {
            mesh,
            cells: Some(cells),
            labels: g.labels,
            eval: g.eval,
            warnings: g.warnings,
        },
        result.report,
    ))
}

/// Adapts a tagged 3D mesh (`Work3::from_tagged_mesh` -> `adapt3_with_tagged` -> `to_mesh_tagged`),
/// using [`Complex3Oracle`] whenever `g.eval.complex3()` is populated and falling back cleanly to
/// [`GeomOracle3`] otherwise (`F2.2`/`F2.3`).
pub fn adapt_tagged_to_metrics3(
    g: MeshedGeom,
    tags: &TaggedTopo3,
    metrics: &[Sym<3>],
    a: &Adaptive,
) -> Result<(MeshedGeom, TaggedTopo3, AdaptReport), String> {
    if g.mesh.dim != 3 {
        return Err("3D adaptation works on tetrahedral meshes".into());
    }
    if metrics.len() != g.mesh.n_points() {
        return Err(format!(
            "{} metrics for {} vertices",
            metrics.len(),
            g.mesh.n_points()
        ));
    }
    let table = FaceTable::new(&g.eval, &g.labels)?;
    let mut sheet_labels = table.sheet_labels();
    sheet_labels.extend(tags.sheet_labels());
    sheet_labels.sort_unstable();
    sheet_labels.dedup();

    let mut old = simplex_to_adapt::<3>(&g.mesh)?;
    keep_boundary_and_sheet_facets(&mut old, &sheet_labels);
    let field = BackgroundMetric3::new_graded(&old, metrics, a.grade);
    let opt = AdaptOptions3 {
        max_cells: a.max_cells,
        max_iter: 12,
        converge_frac: 0.02,
        sweep_frac: 0.003,
        ..AdaptOptions3::default()
    };
    let fixed_vertices = geometry_vertices3(&g.eval, &old);
    let topo = TopoOptions3 {
        crease_angle_deg: 120.0,
        corner_angle_deg: if sheet_labels.is_empty() { 40.0 } else { 75.0 },
        frozen_labels: crate::meshing::periodic_labels(&g),
        fixed_vertices,
        interior_sheet_labels: sheet_labels,
    };

    let (result, out_tags) = if let Some(c3) = g.eval.complex3() {
        adapt3_with_tagged(&old, &field, tags, &topo, &opt, |w| {
            Complex3Oracle::from_work(c3, &g.labels, w)
        })?
    } else {
        adapt3_with_tagged(&old, &field, tags, &topo, &opt, |w| {
            GeomOracle3::from_work(&table, w)
        })?
    };

    let wm = &result.mesh;
    // Emit all labelled outer boundary, interior interface, and interior sheet facets losslessly from `out_tags`.
    let mut facets: Vec<u32> = Vec::with_capacity(out_tags.face_tags.len() * 3);
    let mut facet_labels: Vec<i32> = Vec::with_capacity(out_tags.face_tags.len());
    let mut emitted: HashSet<[u32; 3]> = HashSet::with_capacity(out_tags.face_tags.len());
    for (tri, lab, _is_sheet) in out_tags.all_labelled_facets() {
        let mut k = tri;
        k.sort_unstable();
        if emitted.insert(k) {
            facets.extend_from_slice(&tri);
            facet_labels.push(lab);
        }
    }
    // Safety net: emit any untagged multi-domain interface via `FaceTable`.
    let (extra, extra_labels) = interface_facets_skipping(
        &|v| wm.points[v as usize],
        &wm.cells,
        &wm.cell_label,
        &table,
        &emitted,
    );
    for (t, l) in extra.iter().zip(&extra_labels) {
        facets.extend_from_slice(t);
        facet_labels.push(*l);
    }

    let points = wm.points.iter().flat_map(|p| p.iter().copied()).collect();
    let mesh = SimplexMesh::new(
        3,
        points,
        wm.cells.clone(),
        wm.cell_label.clone(),
        facets,
        facet_labels,
    );
    mesh.check()?;
    let cells = crate::mesh::Mesh::from_solver_mesh(&mesh)?;
    Ok((
        MeshedGeom {
            mesh,
            cells: Some(cells),
            labels: g.labels,
            eval: g.eval,
            warnings: g.warnings,
        },
        out_tags,
        result.report,
    ))
}

/// The element size every vertex of a meshed 3D model is asked for by the model itself: the size of the regions it belongs to (the
/// global size lowered by `Size` rules on regions and by the layers of an absorbing piece), and on a curved face the size at which a
/// chord stays within `max_dev` of the face. All times `a.scale`. With `geometry_only` a region that asks for no more than the global
/// size contributes the global size, which makes the result a floor for an estimator metric.
pub fn vertex_sizes3(
    g: &MeshedGeom,
    opts: &GeomMeshOpts,
    a: &Adaptive,
    geometry_only: bool,
) -> Result<Vec<f64>, String> {
    if !(a.scale > 0.0 && a.scale.is_finite()) {
        return Err("the adaptation scale must be positive".into());
    }
    let m = &g.mesh;
    let dom = GeomDomain3::new(&g.eval, &g.labels, opts.h)?;
    let region_of: HashMap<i32, usize> = g
        .labels
        .domains
        .iter()
        .map(|d| (d.id, d.region as usize))
        .collect();
    let mut vh = vec![f64::INFINITY; m.n_points()];
    for c in 0..m.n_cells() {
        let mut h = region_of
            .get(&m.cell_labels[c])
            .map_or(opts.h, |&r| dom.region_sizes()[r]);
        if geometry_only && h >= opts.h * 0.999 {
            h = opts.h;
        }
        for &v in m.cell(c) {
            vh[v as usize] = vh[v as usize].min(h);
        }
    }
    // vertices on a boundary or an interface facet: indexed by `Bvh3` (`F0.2`)
    let mut on_facet = vec![false; m.n_points()];
    for f in 0..m.n_facets() {
        for &v in m.facet(f) {
            on_facet[v as usize] = true;
        }
    }
    let (lo, hi) = m.bbox();
    let diag = (0..3).map(|k| (hi[k] - lo[k]).powi(2)).sum::<f64>().sqrt();
    let tol = 1e-6 * diag.max(opts.h * 1e-3);
    let max_dev = opts.max_dev.unwrap_or(opts.h / 50.0);
    let cx = g.eval.complex();

    // Collect explicit 3D `Size` rules for Faces, Edges, and Vertices (`F0.5`) alongside global curvature limits.
    let curved_45deg = crate::meshing::geomdrive::is_curved_ho(opts);
    let mut face_h = vec![f64::INFINITY; cx.facet_count()];
    for i in 0..cx.facet_count() {
        if let Some(r) = cx.facet_radius(i as u32) {
            if !curved_45deg || opts.max_dev.is_some() {
                face_h[i] = face_h[i].min(2.0 * (2.0 * r * max_dev).sqrt());
            }
            if curved_45deg {
                face_h[i] = face_h[i].min(crate::meshing::geomdrive::curved_ho_chord_cap(r));
            }
        }
    }
    let mut edge3_h = vec![f64::INFINITY; cx.edges3.len()];
    if curved_45deg {
        for i in 0..cx.edges3.len() {
            if let Some(r) = edge3_radius(cx, i) {
                edge3_h[i] = edge3_h[i].min(crate::meshing::geomdrive::curved_ho_chord_cap(r));
            }
        }
    }
    let mut vert_h = vec![f64::INFINITY; g.eval.vertices().len()];
    let mut box_rules: Vec<([f64; 3], [f64; 3], f64)> = Vec::new();
    for rule in g.eval.size_rules() {
        if let Some([b_lo, b_hi]) = rule.region_box {
            if let Some(rh) = rule.h {
                let lo = [
                    b_lo[0].min(b_hi[0]),
                    b_lo[1].min(b_hi[1]),
                    b_lo[2].min(b_hi[2]),
                ];
                let hi = [
                    b_lo[0].max(b_hi[0]),
                    b_lo[1].max(b_hi[1]),
                    b_lo[2].max(b_hi[2]),
                ];
                box_rules.push((lo, hi, rh));
            }
            continue;
        }
        match rule.entities.kind {
            EntityKind::Faces => {
                for &i in &rule.entities.ids {
                    let i = i as usize;
                    if i >= face_h.len() {
                        continue;
                    }
                    if let Some(rh) = rule.h {
                        face_h[i] = face_h[i].min(rh);
                    }
                    if let (Some(md), Some(r)) = (rule.max_dev, cx.facet_radius(i as u32)) {
                        face_h[i] = face_h[i].min(2.0 * (2.0 * r * md).sqrt());
                    }
                }
            }
            EntityKind::Edges => {
                for &i in &rule.entities.ids {
                    let i = i as usize;
                    if i >= edge3_h.len() {
                        continue;
                    }
                    if let Some(rh) = rule.h {
                        edge3_h[i] = edge3_h[i].min(rh);
                    }
                    if let (Some(md), Some(r)) = (rule.max_dev, edge3_radius(cx, i)) {
                        edge3_h[i] = edge3_h[i].min(2.0 * (2.0 * r * md).sqrt());
                    }
                }
            }
            EntityKind::Vertices => {
                if let Some(rh) = rule.h {
                    for &i in &rule.entities.ids {
                        if let Some(slot) = vert_h.get_mut(i as usize) {
                            *slot = slot.min(rh);
                        }
                    }
                }
            }
            EntityKind::Regions => {}
        }
    }

    let facet_verts: Vec<usize> = (0..m.n_points()).filter(|&v| on_facet[v]).collect();
    let facet_vtx_bvh = Bvh3::build(
        facet_verts
            .iter()
            .map(|&v| {
                Aabb3::from_point([m.points[3 * v], m.points[3 * v + 1], m.points[3 * v + 2]])
            })
            .collect(),
    );
    let mut hits: Vec<u32> = Vec::new();
    for (i, &h_face) in face_h.iter().enumerate() {
        if !h_face.is_finite() {
            continue;
        }
        let qbox = Aabb3::from_geom(&cx.facet_bbox(i as u32)).pad(tol);
        hits.clear();
        facet_vtx_bvh.query_aabb(&qbox, &mut hits);
        for &local_idx in &hits {
            let v = facet_verts[local_idx as usize];
            let p = [m.points[3 * v], m.points[3 * v + 1], m.points[3 * v + 2]];
            let q = cx.facet_project(i as u32, p);
            if ((q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2)).sqrt() <= tol
            {
                vh[v] = vh[v].min(h_face);
            }
        }
    }

    let has_edge_or_vert_rules =
        edge3_h.iter().any(|h| h.is_finite()) || vert_h.iter().any(|h| h.is_finite());
    if has_edge_or_vert_rules {
        let all_vtx_bvh = Bvh3::build(
            (0..m.n_points())
                .map(|v| {
                    Aabb3::from_point([m.points[3 * v], m.points[3 * v + 1], m.points[3 * v + 2]])
                })
                .collect(),
        );
        let grade = a.grade.max(0.3);
        let h_ceiling = opts.h.max(dom.coarsest_meshed_size());
        for (ei, &he) in edge3_h.iter().enumerate() {
            if !he.is_finite() {
                continue;
            }
            let cap = ((h_ceiling - he).max(0.0) / grade).max(tol);
            let qbox = Aabb3::from_geom(&cx.edges3[ei].bbox).pad(cap);
            hits.clear();
            all_vtx_bvh.query_aabb(&qbox, &mut hits);
            for &vi in &hits {
                let v = vi as usize;
                let p = [m.points[3 * v], m.points[3 * v + 1], m.points[3 * v + 2]];
                let (q, _) = cx.edge3_closest(ei as u32, p);
                let d =
                    ((q[0] - p[0]).powi(2) + (q[1] - p[1]).powi(2) + (q[2] - p[2]).powi(2)).sqrt();
                if d <= tol {
                    vh[v] = vh[v].min(he);
                } else if d < cap {
                    vh[v] = vh[v].min(he + grade * d);
                }
            }
        }
        for (vi_g, &hv) in vert_h.iter().enumerate() {
            if !hv.is_finite() {
                continue;
            }
            let vp = g.eval.vertices()[vi_g].p;
            let cap = ((h_ceiling - hv).max(0.0) / grade).max(tol);
            let qbox = Aabb3::from_point(vp).pad(cap);
            hits.clear();
            all_vtx_bvh.query_aabb(&qbox, &mut hits);
            for &vi in &hits {
                let v = vi as usize;
                let p = [m.points[3 * v], m.points[3 * v + 1], m.points[3 * v + 2]];
                let d = ((vp[0] - p[0]).powi(2) + (vp[1] - p[1]).powi(2) + (vp[2] - p[2]).powi(2))
                    .sqrt();
                if d <= tol {
                    vh[v] = vh[v].min(hv);
                } else if d < cap {
                    vh[v] = vh[v].min(hv + grade * d);
                }
            }
        }
    }
    if !box_rules.is_empty() {
        let grade = a.grade.max(0.3);
        for v in 0..m.n_points() {
            let p = [m.points[3 * v], m.points[3 * v + 1], m.points[3 * v + 2]];
            for &(blo, bhi, bh) in &box_rules {
                let dx = (blo[0] - p[0]).max(p[0] - bhi[0]).max(0.0);
                let dy = (blo[1] - p[1]).max(p[1] - bhi[1]).max(0.0);
                let dz = (blo[2] - p[2]).max(p[2] - bhi[2]).max(0.0);
                let d = (dx * dx + dy * dy + dz * dz).sqrt();
                vh[v] = vh[v].min(bh + grade * d);
            }
        }
    }
    Ok(vh.iter().map(|&h| h * a.scale).collect())
}

/// The isotropic metric the model itself asks for at every vertex (see [`vertex_sizes3`]).
pub fn a_priori_metrics3(
    g: &MeshedGeom,
    opts: &GeomMeshOpts,
    a: &Adaptive,
) -> Result<Vec<Sym<3>>, String> {
    Ok(vertex_sizes3(g, opts, a, false)?
        .iter()
        .map(|&h| isotropic::<3>(h.max(1e-300)))
        .collect())
}

/// The sizes the geometry insists on whatever the solution does, as metrics: the floor of an estimator metric.
pub fn geometry_floor3(
    g: &MeshedGeom,
    opts: &GeomMeshOpts,
    a: &Adaptive,
) -> Result<Vec<Sym<3>>, String> {
    Ok(vertex_sizes3(g, opts, a, true)?
        .iter()
        .map(|&h| isotropic::<3>(h.max(1e-300)))
        .collect())
}

/// Indices of the 3D working-mesh vertices that sit on an exact vertex of `ev`.
pub fn geometry_vertices3(ev: &Evaluated, m: &WorkMesh<3>) -> Vec<u32> {
    if m.points.is_empty() {
        return Vec::new();
    }
    let bb = m.bbox();
    let diag = ((bb[0][1] - bb[0][0]).powi(2)
        + (bb[1][1] - bb[1][0]).powi(2)
        + (bb[2][1] - bb[2][0]).powi(2))
    .sqrt()
    .max(1e-300);
    let tol = 1e-6 * diag;
    let vtx_bvh = Bvh3::build(m.points.iter().map(|&p| Aabb3::from_point(p)).collect());
    let mut out = Vec::new();
    for gv in ev.vertices() {
        let q = gv.p;
        if let Some((id, d, _)) = vtx_bvh.nearest_point(q, tol, |id, _| {
            let p = m.points[id as usize];
            let dist =
                ((p[0] - q[0]).powi(2) + (p[1] - q[1]).powi(2) + (p[2] - q[2]).powi(2)).sqrt();
            Some((dist, ()))
        }) {
            if d.total_cmp(&tol) != std::cmp::Ordering::Greater {
                out.push(id);
            }
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

/// Keeps outer boundary facets (`count == 1`) and two-sided interior sheet facets (`count == 2` with
/// label in `sheet_labels`), dropping non-sheet interior dielectric interface facets.
pub fn keep_boundary_and_sheet_facets(m: &mut WorkMesh<3>, sheet_labels: &[i32]) {
    let mut count: HashMap<[u32; 3], u32> = HashMap::new();
    for c in 0..m.n_cells() {
        let v = m.cell(c);
        for skip in 0..4 {
            let f: Vec<u32> = (0..4).filter(|&i| i != skip).map(|i| v[i]).collect();
            let mut k = [f[0], f[1], f[2]];
            k.sort_unstable();
            *count.entry(k).or_default() += 1;
        }
    }
    let mut seen: HashSet<[u32; 3]> = HashSet::new();
    let (mut facets, mut labels) = (vec![], vec![]);
    for f in 0..m.facet_label.len() {
        let mut k = [m.facets[3 * f], m.facets[3 * f + 1], m.facets[3 * f + 2]];
        k.sort_unstable();
        let lab = m.facet_label[f];
        let keep = match count.get(&k).copied().unwrap_or(0) {
            1 => true,
            2 => sheet_labels.contains(&lab),
            _ => false,
        };
        if keep && seen.insert(k) {
            facets.extend_from_slice(&m.facets[3 * f..3 * f + 3]);
            labels.push(lab);
        }
    }
    m.facets = facets;
    m.facet_label = labels;
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::meshing::geomdrive::{evaluate, GeomMeshOpts};
    use crate::meshing::geomdrive3::{mesh_geom_3d_with, Sizes3};

    #[test]
    fn vertex_sizes3_and_adapt3d_honor_edge_and_vertex_size_rules() {
        let mut m = geom::model::Model::new_3d();
        let bx = m.box_("box", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        m.overlay(&[("box", bx)]);
        let ev0 = evaluate(&m.list).expect("eval base box");
        let corner_name = ev0
            .vertices()
            .iter()
            .find(|v| {
                (v.p[0] - 1.0).abs() < 1e-9
                    && (v.p[1] - 1.0).abs() < 1e-9
                    && (v.p[2] - 1.0).abs() < 1e-9
            })
            .expect("corner (1, 1, 1)")
            .name
            .clone();

        m.size(
            "edge_rule",
            geom::select::Selector::parse(
                "creases(boundary(region(box))) & in_box([-0.1, -0.1, -0.1], [0.1, 1.1, 0.1])",
            )
            .unwrap(),
            Some(0.12.into()),
            None,
            None,
        );
        m.size(
            "vertex_rule",
            geom::select::Selector::Name(corner_name),
            Some(0.10.into()),
            None,
            None,
        );
        let ev = evaluate(&m.list).expect("eval box with edge & vertex rules");
        let opts = GeomMeshOpts::new(0.4);
        let (start, _) = mesh_geom_3d_with(ev, &opts, &Sizes3::default()).expect("initial mesh");
        let a = Adaptive {
            scale: 1.0,
            grade: 0.4,
            max_cells: Some(100_000),
        };
        let vh = vertex_sizes3(&start, &opts, &a, false).expect("vertex_sizes3");

        // Verify vertices near targeted edge (x=0, z=0) and corner (1,1,1) get refined sizes
        let mut min_on_edge = f64::INFINITY;
        let mut min_on_corner = f64::INFINITY;
        let mut max_interior = 0.0f64;
        for v in 0..start.mesh.n_points() {
            let p = [
                start.mesh.points[3 * v],
                start.mesh.points[3 * v + 1],
                start.mesh.points[3 * v + 2],
            ];
            if p[0].hypot(p[2]) < 1e-6 {
                min_on_edge = min_on_edge.min(vh[v]);
            }
            if ((p[0] - 1.0).powi(2) + (p[1] - 1.0).powi(2) + (p[2] - 1.0).powi(2)).sqrt() < 1e-6 {
                min_on_corner = min_on_corner.min(vh[v]);
            }
            max_interior = max_interior.max(vh[v]);
        }
        assert!(
            min_on_edge <= 0.12 + 1e-9,
            "edge vertex size was {min_on_edge}"
        );
        assert!(
            min_on_corner <= 0.10 + 1e-9,
            "corner vertex size was {min_on_corner}"
        );
        assert!(
            max_interior > 0.25,
            "far vertices should remain coarse: {max_interior}"
        );

        let metrics: Vec<Sym<3>> = vh.iter().map(|&h| isotropic::<3>(h.max(1e-300))).collect();
        let (adapted, _rep) = adapt_to_metrics3(start, &metrics, &a).expect("adapt_to_metrics3");
        adapted.mesh.check().expect("adapted mesh must be valid");

        // Verify local refinement: edges incident to the targeted corner (1,1,1) are significantly finer than far interior edges.
        let mut near_corner_min = f64::INFINITY;
        let mut far_corner_min = f64::INFINITY;
        for &(u, v) in adapted.mesh.edges() {
            let pu = [
                adapted.mesh.points[3 * u as usize],
                adapted.mesh.points[3 * u as usize + 1],
                adapted.mesh.points[3 * u as usize + 2],
            ];
            let pv = [
                adapted.mesh.points[3 * v as usize],
                adapted.mesh.points[3 * v as usize + 1],
                adapted.mesh.points[3 * v as usize + 2],
            ];
            let elen =
                ((pu[0] - pv[0]).powi(2) + (pu[1] - pv[1]).powi(2) + (pu[2] - pv[2]).powi(2))
                    .sqrt();
            let mid = [
                0.5 * (pu[0] + pv[0]),
                0.5 * (pu[1] + pv[1]),
                0.5 * (pu[2] + pv[2]),
            ];
            let d_target =
                ((mid[0] - 1.0).powi(2) + (mid[1] - 1.0).powi(2) + (mid[2] - 1.0).powi(2)).sqrt();
            let d_far = (mid[0].powi(2) + (mid[1] - 1.0).powi(2) + (mid[2] - 1.0).powi(2)).sqrt();
            if d_target < 0.15 {
                near_corner_min = near_corner_min.min(elen);
            }
            if d_far < 0.25 {
                far_corner_min = far_corner_min.min(elen);
            }
        }
        assert!(
            near_corner_min < 0.16 && near_corner_min < far_corner_min,
            "expected local refinement at targeted corner: near={near_corner_min}, far={far_corner_min}"
        );
    }

    #[test]
    fn seam_a2_complex3_oracle_analytic_normal_curvature_and_crease() {
        use crate::adapt::field::UniformSize;
        use crate::meshing::cdt3d::{
            plc_input_from_tagged_filtered, tetrahedralize_plc, Cdt3dOptions,
        };
        use geom::eval::Tier;
        use geom::model::{Axis, Model};

        // Mixed-axis cylinders (`r = 0.5`) produce a `Complex3` with exact cylinder surfaces (k = 1/0.5 = 2.0),
        // planar end caps (k = 0.0), and circular crease curves.
        let r = 0.5_f64;
        let mut m = Model::new_3d();
        let cx = m.cylinder_along("cx", Axis::X, (-1.0, 0.0, 0.0), r, 2.0);
        let cz = m.cylinder_along("cz", Axis::Z, (0.0, 2.0, -1.0), r, 2.0);
        m.overlay(&[("cx", cx), ("cz", cz)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let labels = ev.label_map().unwrap();
        let c3 = ev
            .complex3()
            .expect("mixed-axis cylinders must populate Complex3");
        let plc = ev
            .tagged_plc()
            .expect("mixed-axis cylinders must populate TaggedPlc");

        let region_h = vec![0.4; labels.domains.len()];
        let face_h = BTreeMap::new();
        let skip = vec![false; labels.domains.len()];
        let plc_in = plc_input_from_tagged_filtered(plc, &ev, &labels, &region_h, &face_h, &skip);
        let cdt = tetrahedralize_plc(&plc_in, &Cdt3dOptions::default()).unwrap();
        let (work_mesh, tags) = cdt.to_tagged_adapt_mesh(&labels).unwrap();

        let field = UniformSize(0.4);
        let w = Work3::from_tagged_mesh(&work_mesh, &field, &tags).unwrap();
        let oracle = Complex3Oracle::from_work(c3, &labels, &w);

        // Locate a cylindrical patch on `cx` (radius 0.5 around the X axis at y=0, z=0) and verify
        // analytic projection, normal, curvature (`|k| = 1/r = 2.0`), and positive chord distance.
        let mut checked_cyl = false;
        let mut checked_plane = false;
        for pi in 0..w.patches.len() {
            if let Some(lab) = w.patches[pi].face_id {
                assert!(face_id_for_label(&labels, lab).is_some());
            }
            let Some(&fi) = oracle.patch_faces[pi].first() else {
                continue;
            };
            let Some(surf) = c3.surface_of(fi) else {
                continue;
            };
            if surf.kind_name() == "cylinder" && !checked_cyl {
                // Probe slightly off the lateral wall of cylinder `cx` (or `cz`).
                let bb = &c3.faces[fi as usize].bbox;
                let probe = [
                    0.5 * (bb.lo[0] + bb.hi[0]),
                    bb.hi[1] + 0.05,
                    0.5 * (bb.lo[2] + bb.hi[2]),
                ];
                let q = oracle.project_surface(probe, pi as u32);
                let n = oracle.surface_normal(pi, q).expect("cylinder normal");
                let nlen = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                assert!((nlen - 1.0).abs() < 1e-12, "unit normal length {nlen}");
                let k = oracle.surface_curvature(pi, q).expect("cylinder curvature");
                assert!(
                    (k - (1.0 / r)).abs() < 1e-9,
                    "expected cylinder curvature {}, got {k}",
                    1.0 / r
                );
                checked_cyl = true;
            } else if surf.kind_name() == "plane" && !checked_plane {
                let bb = &c3.faces[fi as usize].bbox;
                let probe = [
                    0.5 * (bb.lo[0] + bb.hi[0]),
                    0.5 * (bb.lo[1] + bb.hi[1]),
                    0.5 * (bb.lo[2] + bb.hi[2]),
                ];
                let k = oracle
                    .surface_curvature(pi, probe)
                    .expect("plane curvature");
                assert!(k.abs() < 1e-12, "plane curvature must be 0, got {k}");
                let chord = oracle.max_chord_distance(pi, bb.lo, bb.hi).unwrap_or(0.0);
                assert!(chord.is_finite());
                checked_plane = true;
            }
        }
        assert!(
            checked_cyl,
            "expected at least one cylindrical patch in Complex3Oracle"
        );
        assert!(
            checked_plane,
            "expected at least one planar cap patch in Complex3Oracle"
        );

        // Verify crease projection snaps perturbed rim point back onto the exact circle of radius `r`.
        let mut checked_crease = false;
        for (ci, cids) in oracle.curve_creases.iter().enumerate() {
            if let Some(&cid) = cids.first() {
                if let Some(cr) = c3.crease(cid) {
                    let p0 = cr.eval(0.25);
                    let pert = [p0[0] + 0.02, p0[1] - 0.02, p0[2] + 0.01];
                    let q = oracle.project_crease(pert, ci as u32);
                    let err = cr.project(q).dist;
                    assert!(err < 1e-10, "crease projection drifted by {err:e}");
                    checked_crease = true;
                    break;
                }
            }
        }
        assert!(
            checked_crease,
            "expected at least one analytic crease in Complex3Oracle"
        );
    }

    #[test]
    fn d1_1_adaptive_mmi_preserves_core_volume() {
        use crate::meshing::request::{mesh_request_native, MeshRequest, MesherRequest};
        use geom::expr::Expr;
        use geom::model::Model;
        use geom::select::Selector;

        for (stepped, expected_vol) in [(false, 4.8e-18_f64), (true, 3.6e-18_f64)] {
            let mut m = Model::new_3d();
            let clad = m.box_("clad", (-8.0e-6, 0.0, -3.0e-6), (8.0e-6, 2.0e-6, 3.0e-6));
            let core_in = m.box_(
                "core_in",
                (-4.0e-6, 0.0, -0.15e-6),
                (4.0e-6, 1.0e-6, 0.15e-6),
            );
            let core = if stepped {
                let core_out = m.box_(
                    "core_out",
                    (-2.0e-6, 1.0e-6, -0.15e-6),
                    (2.0e-6, 2.0e-6, 0.15e-6),
                );
                m.union("core", &[core_in, core_out])
            } else {
                m.box_("core", (-4.0e-6, 0.0, -0.15e-6), (4.0e-6, 2.0e-6, 0.15e-6))
            };
            m.overlay(&[("Clad", clad), ("Core", core)]);
            m.size(
                "core_h",
                Selector::Region("Core".into()),
                Some(Expr::Num(0.25e-6)),
                None,
                None,
            );

            let req = MeshRequest {
                h: 1.5e-6,
                mesher: MesherRequest::Adaptive {
                    scale: 1.0,
                    grade: 0.4,
                    max_cells: Some(2_000_000),
                },
                ..MeshRequest::default()
            };
            let (ex_mesh, _labels, _ev, _adapt, report, _w) =
                mesh_request_native(&m.list, &req).expect("adaptive MMI mesh");
            let core_vol: f64 = match &ex_mesh {
                crate::mesh::Mesh::D3(cm) => (0..cm.n_cells())
                    .filter(|&c| cm.label[c] == 2)
                    .map(|c| cm.measure(c))
                    .sum(),
                crate::mesh::Mesh::D2(_) => panic!("expected 3D mesh"),
            };
            let rel_err = (core_vol - expected_vol).abs() / expected_vol;
            assert!(
                rel_err < 0.01,
                "stepped={stepped}: adaptive Core volume {core_vol:.6e} differs from CAD {expected_vol:.6e} by {:.2}%",
                100.0 * rel_err
            );
            assert!(
                report.warnings.is_empty(),
                "stepped={stepped}: unexpected warnings {:?}",
                report.warnings
            );
        }
    }
}
