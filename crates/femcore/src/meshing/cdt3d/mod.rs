// SPDX-License-Identifier: (AGPL-3.0-only OR LicenseRef-nyx-Commercial) AND BSD-2-Clause
// Copyright (C) 2026 p-j-r
//! Clean-room pure-Rust 3D Constrained Delaunay Tetrahedralizer (`cdt3d`, `F2.1`).
//!
//! Architecture (strictly from published mathematical algorithms: Shewchuk 1997 adaptive exact
//! predicates, Edelsbrunner–Mücke Simulation of Simplicity, Bowyer–Watson 3D Delaunay insertion,
//! Hang Si's encroached-subsegment / subface Steiner recovery, multi-region BFS flood-fill with
//! zero-thickness `is_sheet` preservation, constrained interior Delaunay refinement, and
//! Klingner–Shewchuk sliver elimination):
//!
//! 1. **Exact Predicates** ([`predicates`]): Re-exported from `geom::predicates` (`orient3d`,
//!    `insphere`, `tet_orient`, `in_circumsphere_sos`).
//! 2. **Incremental Delaunay** (`delaunay`): Morton-ordered Bowyer–Watson with walking point
//!    location, star-shaped cavity enforcement, and incrementally maintained half-face + vertex-tet
//!    adjacency (`0 ULP` deterministic across thread counts).
//! 3. **Boundary Recovery & Region Classification** (`recovery`): Encroached-subsegment Steiner
//!    splitting (with concentric-shell acute protection), `O(1)` 3-2 flips & Hang Si cavity
//!    re-triangulation preserving exact `face_id`, `surface_id`, `crease_id`, `corner_id`, and
//!    `is_sheet` tags, followed by multi-region BFS flood-fill.
//! 4. **Refinement & Sliver Elimination** (`refine`, `sliver`): Constrained interior Delaunay
//!    refinement honoring target sizing and radius-edge quality bounds, followed by Klingner–Shewchuk
//!    multi-face flips (`2-3`, `3-2`, `4-4`, `5-6`..`7-10` Klincsek DP), nonsmooth min-dihedral
//!    interior vertex smoothing, and safe sliver-targeted splitting.

mod delaunay;
mod periodic;
pub mod predicates;
mod recovery;
mod refine;
mod sliver;

pub use predicates::{
    in_circumsphere_sos, insphere, insphere_exact, orient3d, orient3d_exact, tet_orient,
};

use crate::mesh::cells::{CellMesh, CellType};
use crate::mesh::SimplexMesh;
use delaunay::Delaunay3;
use predicates::{
    cross3, dist3, dot3, sorted_edge, sorted_face, sub3, tet_det6_f64, tet_mean_ratio, NONE,
    OUTWARD_FACE, UNSET_TAG, VOID_TAG,
};
use recovery::{
    classify_feature_edges, classify_regions, collect_leaf_subsegments, recover_facets,
    recover_segments, subdivide_plc_long_edges,
};
use refine::refine_interior;
use sliver::eliminate_slivers;
use std::collections::{BTreeMap, BTreeSet};

// ============================================================================
// Public PLC Input, Options, Output, and Report Structs
// ============================================================================

/// One tagged PLC surface triangle (1-to-1 mirror of `geom::surface3::PlcTri`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PlcTri3 {
    pub v: [u32; 3],
    pub face_id: u32,
    pub surface_id: u32,
    /// Region on the `+n` side of `(v1 - v0) × (v2 - v0)` (`None` = void).
    pub region_pos: Option<u32>,
    /// Region on the `-n` side (`None` = void; interior sheets satisfy `region_pos == region_neg`).
    pub region_neg: Option<u32>,
    /// True for zero-thickness interior sheets preserved conformally on both sides.
    pub is_sheet: bool,
}

/// One tagged PLC crease edge (1-to-1 mirror of `geom::surface3::PlcCreaseEdge`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct PlcCrease3 {
    pub v: [u32; 2],
    pub crease_id: u32,
    pub is_periodic_twin: Option<u32>,
}

/// One tagged PLC corner vertex (1-to-1 mirror of `geom::surface3::PlcCorner`).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PlcCorner3 {
    pub v: u32,
    pub corner_id: u32,
    pub p_exact: [f64; 3],
}

/// Optional explicit interior point seed assigning a volumetric region ID during flood-fill.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RegionSeed3 {
    pub p: [f64; 3],
    pub region_id: u32,
}

/// Periodic translation pairing between two sets of PLC logical faces (`b = a + translation`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PeriodicFacePair3 {
    /// Source logical `face_id`s (`PlcTri3::face_id`).
    pub faces_a: Vec<u32>,
    /// Destination logical `face_id`s (`faces_a` shifted by `translation`).
    pub faces_b: Vec<u32>,
    /// Exact Euclidean translation vector mapping `faces_a` onto `faces_b`.
    pub translation: [f64; 3],
}

/// Box-scoped target edge length rule: `(lo, hi, optional region_ids, h)`.
pub type BoxSizeRule3 = ([f64; 3], [f64; 3], Option<Vec<u32>>, f64);

/// Self-contained 3D Piecewise Linear Complex input for [`tetrahedralize_plc`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct PlcInput3 {
    pub verts: Vec<[f64; 3]>,
    pub tris: Vec<PlcTri3>,
    pub creases: Vec<PlcCrease3>,
    pub corners: Vec<PlcCorner3>,
    /// Optional target maximum edge length per region (`region_id -> h`).
    pub region_sizes: BTreeMap<u32, f64>,
    /// Optional target maximum edge length per face (`face_id -> h`).
    pub face_sizes: BTreeMap<u32, f64>,
    /// Optional explicit region seeds supplementing `PlcTri3::{region_pos, region_neg}`.
    pub region_seeds: Vec<RegionSeed3>,
    /// Optional periodic translation face pairs (`b = a + translation`) enforced synchronously
    /// across surface partitioning, segment recovery, facet recovery, and boundary locking.
    pub periodic_pairs: Vec<PeriodicFacePair3>,
    /// Optional box-scoped target edge lengths: `(lo, hi, optional region_ids, h)` (`O2-1`).
    pub box_sizes: Vec<BoxSizeRule3>,
}

impl From<&geom::surface3::TaggedPlc> for PlcInput3 {
    fn from(plc: &geom::surface3::TaggedPlc) -> Self {
        PlcInput3 {
            verts: plc.verts.clone(),
            tris: plc
                .tris
                .iter()
                .map(|t| PlcTri3 {
                    v: t.v,
                    face_id: t.face_id.0,
                    surface_id: t.surface_id.0,
                    region_pos: t.region_pos,
                    region_neg: t.region_neg,
                    is_sheet: t.is_sheet,
                })
                .collect(),
            creases: plc
                .creases
                .iter()
                .map(|c| PlcCrease3 {
                    v: c.v,
                    crease_id: c.crease_id.0,
                    is_periodic_twin: c.is_periodic_twin,
                })
                .collect(),
            corners: plc
                .corners
                .iter()
                .map(|c| PlcCorner3 {
                    v: c.v,
                    corner_id: c.corner_id.0,
                    p_exact: c.p_exact,
                })
                .collect(),
            region_sizes: BTreeMap::new(),
            face_sizes: BTreeMap::new(),
            region_seeds: Vec::new(),
            periodic_pairs: Vec::new(),
            box_sizes: Vec::new(),
        }
    }
}

/// Converts a `geom::surface3::TaggedPlc` into a compacted [`PlcInput3`] honoring region skips
/// (e.g. structured PML outer shells, `RegionKind::Hole`, `RegionKind::Void`) and per-region /
/// per-face target edge lengths.
///
/// `PlcTri::{region_pos, region_neg}` are 0-based indices into `labels.domains` / `skip`. Any
/// skipped/hole/void region is mapped to `None` (exterior); triangles with `None` on both sides
/// are dropped, and unused vertices/creases/corners are compacted deterministically.
pub fn plc_input_from_tagged_filtered(
    plc: &geom::surface3::TaggedPlc,
    ev: &geom::eval::Evaluated,
    labels: &geom::labels::LabelMap,
    region_h: &[f64],
    face_h: &BTreeMap<u32, f64>,
    skip: &[bool],
) -> PlcInput3 {
    let nr = labels.domains.len().min(ev.regions().len());
    let is_kept = |r: u32| -> bool {
        let idx = r as usize;
        idx < nr
            && !skip.get(idx).copied().unwrap_or(false)
            && !matches!(
                labels.domains[idx].kind,
                geom::model::RegionKind::Hole | geom::model::RegionKind::Void
            )
    };

    let mut kept_tris: Vec<PlcTri3> = Vec::with_capacity(plc.tris.len());
    let mut used = vec![false; plc.verts.len()];
    for t in &plc.tris {
        let rp = t.region_pos.filter(|&r| is_kept(r));
        let rn = t.region_neg.filter(|&r| is_kept(r));
        if rp.is_none() && rn.is_none() {
            continue;
        }
        let eff_is_sheet = t.is_sheet && rp.is_some() && rn.is_some();
        for &vi in &t.v {
            if let Some(slot) = used.get_mut(vi as usize) {
                *slot = true;
            }
        }
        kept_tris.push(PlcTri3 {
            v: t.v,
            face_id: t.face_id.0,
            surface_id: t.surface_id.0,
            region_pos: rp,
            region_neg: rn,
            is_sheet: eff_is_sheet,
        });
    }

    let mut old_to_new = vec![u32::MAX; plc.verts.len()];
    let mut verts = Vec::with_capacity(plc.verts.len());
    for (old_i, &p) in plc.verts.iter().enumerate() {
        if used[old_i] {
            old_to_new[old_i] = verts.len() as u32;
            verts.push(p);
        }
    }
    let mut kept_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
    for t in &mut kept_tris {
        t.v = [
            old_to_new[t.v[0] as usize],
            old_to_new[t.v[1] as usize],
            old_to_new[t.v[2] as usize],
        ];
        kept_edges.insert(sorted_edge(t.v[0], t.v[1]));
        kept_edges.insert(sorted_edge(t.v[1], t.v[2]));
        kept_edges.insert(sorted_edge(t.v[2], t.v[0]));
    }
    let mut creases = Vec::with_capacity(plc.creases.len());
    for c in &plc.creases {
        let a = old_to_new.get(c.v[0] as usize).copied().unwrap_or(u32::MAX);
        let b = old_to_new.get(c.v[1] as usize).copied().unwrap_or(u32::MAX);
        if a != u32::MAX && b != u32::MAX && a != b && kept_edges.contains(&sorted_edge(a, b)) {
            creases.push(PlcCrease3 {
                v: [a, b],
                crease_id: c.crease_id.0,
                is_periodic_twin: c.is_periodic_twin,
            });
        }
    }
    let mut corners = Vec::with_capacity(plc.corners.len());
    for c in &plc.corners {
        let nv = old_to_new.get(c.v as usize).copied().unwrap_or(u32::MAX);
        if nv != u32::MAX {
            corners.push(PlcCorner3 {
                v: nv,
                corner_id: c.corner_id.0,
                p_exact: c.p_exact,
            });
        }
    }

    let mut region_sizes = BTreeMap::new();
    for (r, &h) in region_h.iter().enumerate() {
        if is_kept(r as u32) && h.is_finite() && h > 0.0 {
            region_sizes.insert(r as u32, h);
        }
    }
    let mut face_sizes = BTreeMap::new();
    for (&fid, &h) in face_h {
        if h.is_finite() && h > 0.0 {
            face_sizes.insert(fid, h);
        }
    }

    let kept_faces: BTreeSet<u32> = kept_tris.iter().map(|t| t.face_id).collect();
    let mut periodic_pairs = Vec::new();
    for pp in ev.periodic_pairs() {
        if pp.a.kind == geom::select::EntityKind::Faces
            && pp.b.kind == geom::select::EntityKind::Faces
        {
            let t_len = dot3(pp.translation, pp.translation).sqrt();
            if !(t_len > 0.0 && t_len.is_finite()) {
                continue;
            }
            let mut faces_a: Vec<u32> =
                pp.a.ids
                    .iter()
                    .copied()
                    .filter(|fid| kept_faces.contains(fid))
                    .collect();
            let mut faces_b: Vec<u32> =
                pp.b.ids
                    .iter()
                    .copied()
                    .filter(|fid| kept_faces.contains(fid))
                    .collect();
            faces_a.sort_unstable();
            faces_a.dedup();
            faces_b.sort_unstable();
            faces_b.dedup();
            if !faces_a.is_empty() && !faces_b.is_empty() {
                periodic_pairs.push(PeriodicFacePair3 {
                    faces_a,
                    faces_b,
                    translation: pp.translation,
                });
            }
        }
    }

    PlcInput3 {
        verts,
        tris: kept_tris,
        creases,
        corners,
        region_sizes,
        face_sizes,
        region_seeds: Vec::new(),
        periodic_pairs,
        box_sizes: Vec::new(),
    }
}

/// Options controlling 3D CDT boundary recovery and interior Delaunay refinement.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Cdt3dOptions {
    /// Global maximum interior edge length (`None`: no global size refinement beyond PLC recovery).
    pub max_edge_len: Option<f64>,
    /// Maximum circumradius-to-shortest-edge ratio `B` for interior Delaunay refinement (default `2.0`).
    pub max_radius_edge_ratio: f64,
    /// Upper bound on total Steiner points inserted across recovery + refinement (default `250_000`).
    pub max_steiner_points: usize,
    /// Upper bound on interior refinement points (default `50_000`).
    pub max_refine_points: usize,
}

impl Default for Cdt3dOptions {
    fn default() -> Self {
        Self {
            max_edge_len: None,
            max_radius_edge_ratio: 2.0,
            max_steiner_points: 250_000,
            max_refine_points: 50_000,
        }
    }
}

/// One conforming boundary, interface, or interior sheet triangle emitted by [`tetrahedralize_plc`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaggedFacet3 {
    pub v: [u32; 3],
    pub face_id: u32,
    pub surface_id: u32,
    /// 1-based boundary label (`face_id as i32 + 1`).
    pub label: i32,
    pub is_sheet: bool,
    pub region_pos: Option<u32>,
    pub region_neg: Option<u32>,
}

/// One conforming sub-edge of a tagged crease emitted by [`tetrahedralize_plc`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaggedCreaseEdge3 {
    pub v: [u32; 2],
    pub crease_id: u32,
}

/// One tagged corner vertex emitted by [`tetrahedralize_plc`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaggedCorner3 {
    pub v: u32,
    pub corner_id: u32,
}

/// Diagnostic summary of a [`tetrahedralize_plc`] run.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Cdt3dReport {
    pub input_vertices: usize,
    pub input_tris: usize,
    pub steiner_segment_points: usize,
    pub steiner_facet_points: usize,
    pub steiner_interior_points: usize,
    pub output_vertices: usize,
    pub output_tets: usize,
    pub output_facets: usize,
    pub regions: usize,
    pub refine_capped: bool,
}

/// Complete output of [`tetrahedralize_plc`] carrying exact tetrahedral connectivity, 1-based domain
/// labels, and tagged boundary/sheet/crease/corner metadata for downstream `adapt::topo3` (`F1.1`)
/// and solver ingestion.
#[derive(Clone, Debug)]
pub struct Cdt3dOutput {
    pub verts: Vec<[f64; 3]>,
    pub tets: Vec<[u32; 4]>,
    /// 1-based domain ID per tetrahedron (`region_id + 1`).
    pub domain_ids: Vec<i32>,
    pub facets: Vec<TaggedFacet3>,
    pub crease_edges: Vec<TaggedCreaseEdge3>,
    pub corners: Vec<TaggedCorner3>,
    pub report: Cdt3dReport,
}

impl Cdt3dOutput {
    /// Converts the CDT output into a native 3D [`CellMesh<3>`].
    pub fn to_cell_mesh(&self) -> CellMesh<3> {
        let mut cm = CellMesh::<3>::new();
        cm.points = self.verts.clone();
        for (t, &dom) in self.tets.iter().zip(&self.domain_ids) {
            cm.push_cell(CellType::Tet, t, dom);
        }
        for f in &self.facets {
            cm.push_facet(&f.v, f.label);
        }
        cm
    }

    /// Converts the CDT output into a checked 3D [`SimplexMesh`].
    pub fn to_simplex_mesh(&self) -> Result<SimplexMesh, String> {
        let points: Vec<f64> = self.verts.iter().flat_map(|p| p.iter().copied()).collect();
        let cells: Vec<u32> = self.tets.iter().flat_map(|t| t.iter().copied()).collect();
        let facets: Vec<u32> = self
            .facets
            .iter()
            .flat_map(|f| f.v.iter().copied())
            .collect();
        let facet_labels: Vec<i32> = self.facets.iter().map(|f| f.label).collect();
        let sm = SimplexMesh::new(
            3,
            points,
            cells,
            self.domain_ids.clone(),
            facets,
            facet_labels,
        );
        sm.check()?;
        Ok(sm)
    }

    /// Converts the CDT output into a checked solver [`SimplexMesh`] using `labels` to map
    /// 0-based region indices to 1-based `LabelMap::domains[r].id` and 0-based `face_id` to
    /// `labels.label_of_edge(face_id)`.
    pub fn to_solver_mesh_with_labels(
        &self,
        labels: &geom::labels::LabelMap,
    ) -> Result<SimplexMesh, String> {
        let points: Vec<f64> = self.verts.iter().flat_map(|p| p.iter().copied()).collect();
        let cells: Vec<u32> = self.tets.iter().flat_map(|t| t.iter().copied()).collect();
        let cell_labels: Vec<i32> = self
            .domain_ids
            .iter()
            .map(|&d| {
                if d >= 1 {
                    labels.domains.get((d - 1) as usize).map_or(d, |dom| dom.id)
                } else {
                    d
                }
            })
            .collect();
        let facets: Vec<u32> = self
            .facets
            .iter()
            .flat_map(|f| f.v.iter().copied())
            .collect();
        let facet_labels: Vec<i32> = self
            .facets
            .iter()
            .map(|f| labels.label_of_edge(f.face_id).unwrap_or(f.label))
            .collect();
        let sm = SimplexMesh::new(3, points, cells, cell_labels, facets, facet_labels);
        sm.check()?;
        Ok(sm)
    }

    /// Converts the CDT output directly into `(adapt::work::SimplexMesh<3>, TaggedTopo3)` using
    /// `labels` for domain and boundary/interface/sheet ID translation so it can be ingested
    /// losslessly by `Work3::from_tagged_mesh` / `adapt3_with_tagged`.
    pub fn to_tagged_adapt_mesh(
        &self,
        labels: &geom::labels::LabelMap,
    ) -> Result<
        (
            crate::adapt::work::SimplexMesh<3>,
            crate::adapt::topo3::TaggedTopo3,
        ),
        String,
    > {
        let mut work = crate::adapt::work::SimplexMesh::<3> {
            points: self.verts.clone(),
            ..Default::default()
        };
        let mut cell_dom_ids: Vec<i32> = Vec::with_capacity(self.tets.len());
        let mut face_owners: BTreeMap<[u32; 3], Vec<usize>> = BTreeMap::new();
        for (ci, (t, &d)) in self.tets.iter().zip(&self.domain_ids).enumerate() {
            let dom_id = if d >= 1 {
                labels.domains.get((d - 1) as usize).map_or(d, |dom| dom.id)
            } else {
                d
            };
            work.push_cell(t, dom_id);
            cell_dom_ids.push(dom_id);
            for k in 0..4 {
                let f = OUTWARD_FACE[k];
                face_owners
                    .entry(sorted_face(t[f[0]], t[f[1]], t[f[2]]))
                    .or_default()
                    .push(ci);
            }
        }

        let mut tags = crate::adapt::topo3::TaggedTopo3::default();
        let mut surf_edges: BTreeSet<[u32; 2]> = BTreeSet::new();
        for f in &self.facets {
            let fk = sorted_face(f.v[0], f.v[1], f.v[2]);
            let Some(owners) = face_owners.get(&fk) else {
                continue;
            };
            let bnd_lab = labels.label_of_edge(f.face_id).unwrap_or(f.label);
            match owners.len() {
                1 => {
                    work.push_facet(&f.v, bnd_lab);
                    tags.insert_face(f.v, bnd_lab, false);
                    surf_edges.insert(sorted_edge(f.v[0], f.v[1]));
                    surf_edges.insert(sorted_edge(f.v[1], f.v[2]));
                    surf_edges.insert(sorted_edge(f.v[2], f.v[0]));
                }
                2 => {
                    let (l0, l1) = (cell_dom_ids[owners[0]], cell_dom_ids[owners[1]]);
                    if f.is_sheet {
                        work.push_facet(&f.v, bnd_lab);
                        tags.insert_face(f.v, bnd_lab, true);
                        surf_edges.insert(sorted_edge(f.v[0], f.v[1]));
                        surf_edges.insert(sorted_edge(f.v[1], f.v[2]));
                        surf_edges.insert(sorted_edge(f.v[2], f.v[0]));
                    } else if l0 != l1 {
                        tags.insert_face(f.v, bnd_lab, false);
                        surf_edges.insert(sorted_edge(f.v[0], f.v[1]));
                        surf_edges.insert(sorted_edge(f.v[1], f.v[2]));
                        surf_edges.insert(sorted_edge(f.v[2], f.v[0]));
                    }
                }
                _ => {}
            }
        }
        for cr in &self.crease_edges {
            let ek = sorted_edge(cr.v[0], cr.v[1]);
            if surf_edges.contains(&ek) {
                tags.insert_crease(ek[0], ek[1], cr.crease_id);
            }
        }
        for cn in &self.corners {
            if (cn.v as usize) < self.verts.len() {
                tags.insert_corner(cn.v);
            }
        }
        work.check_with_sheets(&tags.sheet_labels())?;
        Ok((work, tags))
    }
}

// ============================================================================
// Main Entry Point: `tetrahedralize_plc`
// ============================================================================

/// Tetrahedralizes a 3D Piecewise Linear Complex [`PlcInput3`] using exact-predicate Bowyer–Watson,
/// constrained segment & facet recovery, multi-region BFS flood-fill (preserving zero-thickness
/// `is_sheet` facets), constrained interior Delaunay refinement, and Klingner–Shewchuk sliver
/// elimination (`F2.1`).
pub fn tetrahedralize_plc(plc: &PlcInput3, opts: &Cdt3dOptions) -> Result<Cdt3dOutput, String> {
    if plc.verts.len() < 4 || plc.tris.is_empty() {
        return Err("cdt3d: PLC requires at least 4 vertices and 1 surface triangle".into());
    }
    if !(opts.max_radius_edge_ratio >= 1.0 && opts.max_radius_edge_ratio.is_finite()) {
        return Err("cdt3d: max_radius_edge_ratio must be finite and >= 1.0".into());
    }
    if let Some(h) = opts.max_edge_len {
        if !(h > 0.0 && h.is_finite()) {
            return Err("cdt3d: max_edge_len must be finite and positive".into());
        }
    }

    let orig_n_in = plc.verts.len();
    let mut input_pts = plc.verts.clone();
    for (i, p) in input_pts.iter().enumerate() {
        if !p.iter().all(|x| x.is_finite()) {
            return Err(format!("cdt3d: non-finite coordinate at vertex {i}"));
        }
    }
    for c in &plc.corners {
        if (c.v as usize) >= orig_n_in {
            return Err(format!(
                "cdt3d: corner vertex {} out of bounds ({orig_n_in})",
                c.v
            ));
        }
        if c.p_exact.iter().all(|x| x.is_finite()) {
            input_pts[c.v as usize] = c.p_exact;
        }
    }
    for (ti, t) in plc.tris.iter().enumerate() {
        if t.v.iter().any(|&v| (v as usize) >= orig_n_in) {
            return Err(format!(
                "cdt3d: triangle {ti} vertex out of bounds ({orig_n_in})"
            ));
        }
        if t.v[0] == t.v[1] || t.v[1] == t.v[2] || t.v[2] == t.v[0] {
            return Err(format!(
                "cdt3d: triangle {ti} has duplicate vertex {:?}",
                t.v
            ));
        }
    }
    for (ci, cr) in plc.creases.iter().enumerate() {
        if (cr.v[0] as usize) >= orig_n_in || (cr.v[1] as usize) >= orig_n_in || cr.v[0] == cr.v[1]
        {
            return Err(format!("cdt3d: invalid crease edge {ci}: {:?}", cr.v));
        }
    }

    let mut work_tris = plc.tris.clone();
    let mut work_creases = plc.creases.clone();
    let mut orbits = periodic::pre_stage_sync_periodic(
        &mut input_pts,
        &mut work_tris,
        &mut work_creases,
        &plc.periodic_pairs,
    );
    subdivide_plc_long_edges(
        &mut input_pts,
        &mut work_tris,
        &mut work_creases,
        plc,
        opts,
        &mut orbits,
    );
    let n_in = input_pts.len();

    let mut lo = [f64::INFINITY; 3];
    let mut hi = [f64::NEG_INFINITY; 3];
    for p in &input_pts {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    let diag = dist3(lo, hi);
    if !(diag > 0.0 && diag.is_finite()) {
        return Err("cdt3d: degenerate zero-extent PLC bounding box".into());
    }
    let inv_span = [
        if hi[0] > lo[0] {
            1.0 / (hi[0] - lo[0])
        } else {
            0.0
        },
        if hi[1] > lo[1] {
            1.0 / (hi[1] - lo[1])
        } else {
            0.0
        },
        if hi[2] > lo[2] {
            1.0 / (hi[2] - lo[2])
        } else {
            0.0
        },
    ];

    // Stage 1: Deterministic Morton-ordered Bowyer–Watson over all input PLC vertices.
    let mut dt = Delaunay3::new(lo, hi);
    for &p in &input_pts {
        dt.push_point(p);
    }
    let vids: Vec<u32> = (0..n_in).map(|i| (4 + i) as u32).collect();
    dt.insert_vertices_morton_parallel(&vids, lo, inv_span)?;
    dt.compact();

    let active_tris_in: Vec<PlcTri3> = work_tris
        .iter()
        .map(|t| PlcTri3 {
            v: [t.v[0] + 4, t.v[1] + 4, t.v[2] + 4],
            ..*t
        })
        .collect();
    let shifted_creases: Vec<PlcCrease3> = work_creases
        .iter()
        .map(|c| PlcCrease3 {
            v: [c.v[0] + 4, c.v[1] + 4],
            ..*c
        })
        .collect();
    orbits.shift_vertices(4);

    let initial_feature_edges = classify_feature_edges(&dt.pts, &active_tris_in, &shifted_creases);
    let mut seg_set: BTreeSet<[u32; 2]> = initial_feature_edges.clone();

    // Identify acute vertices (vertices where two constrained segments meet at < 60 deg).
    let mut acute_verts: BTreeSet<u32> = BTreeSet::new();
    {
        let mut inc: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
        for &[a, b] in &seg_set {
            inc.entry(a).or_default().push(b);
            inc.entry(b).or_default().push(a);
        }
        for (v, nbs) in inc {
            let pv = dt.pts[v as usize];
            'outer: for i in 0..nbs.len() {
                let da = sub3(dt.pts[nbs[i] as usize], pv);
                let la = dot3(da, da).sqrt();
                if la <= 0.0 {
                    continue;
                }
                for j in (i + 1)..nbs.len() {
                    let db = sub3(dt.pts[nbs[j] as usize], pv);
                    let lb = dot3(db, db).sqrt();
                    if lb <= 0.0 {
                        continue;
                    }
                    if dot3(da, db) > 0.5 * la * lb {
                        acute_verts.insert(v);
                        break 'outer;
                    }
                }
            }
        }
    }
    orbits.close_vertex_set(&mut acute_verts);

    let mut seg_children: BTreeMap<[u32; 2], u32> = BTreeMap::new();
    let mut steiner_seg = 0usize;
    let mut steiner_fac = 0usize;

    // Stage 2: Constrained segment recovery.
    recover_segments(
        &mut dt,
        &mut seg_set,
        &acute_verts,
        &mut seg_children,
        &mut steiner_seg,
        steiner_fac,
        opts,
        diag,
        &mut orbits,
    )?;

    // Stage 3: Constrained facet recovery.
    let active_tris = recover_facets(
        &mut dt,
        &active_tris_in,
        &initial_feature_edges,
        &seg_children,
        steiner_seg,
        &mut steiner_fac,
        opts,
        diag,
        &mut orbits,
    )?;

    // Stage 4: Multi-region BFS flood-fill.
    let (mut plc_face_map, mut tet_tag) = classify_regions(&dt, plc, &active_tris)?;

    // Stage 5: Constrained interior Delaunay refinement.
    dt.compact_with_tags(&mut tet_tag);
    let blocked_faces: BTreeSet<[u32; 3]> = plc_face_map.keys().copied().collect();
    let (mut steiner_int, refine_capped) = refine_interior(
        &mut dt,
        &mut tet_tag,
        &blocked_faces,
        plc,
        opts,
        steiner_seg,
        steiner_fac,
        diag,
    )?;

    // Stage 5b: Klingner–Shewchuk sliver elimination.
    eliminate_slivers(
        &mut dt,
        &mut tet_tag,
        &mut plc_face_map,
        &shifted_creases,
        &orbits.periodic_face_ids,
        n_in,
        opts,
        steiner_seg,
        &mut steiner_fac,
        &mut steiner_int,
        diag,
    )?;

    // Peel ultra-flat boundary sliver tets (e.g. `q < 1e-8` from ULP non-planarity across curved sweep caps)
    // whose exposed outer faces belong to the same exterior boundary surface and whose inner faces stay inside
    // the same region, promoting those inner faces to carry the peeled boundary label.
    loop {
        let mut peeled_any = false;
        for ti in 0..dt.tets.len() {
            let t = dt.tets[ti];
            if !t.alive || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
                continue;
            }
            let reg = tet_tag[ti];
            if reg == VOID_TAG || reg == UNSET_TAG {
                continue;
            }
            if tet_mean_ratio(&dt.pts, t.v) >= 1e-8 {
                continue;
            }
            let mut ext_template: Option<PlcTri3> = None;
            let mut n_ext = 0usize;
            let mut int_fks: Vec<([u32; 3], [u32; 3])> = Vec::with_capacity(2);
            let mut safe = true;
            for k in 0..4 {
                let f = OUTWARD_FACE[k];
                let raw = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                let fk = sorted_face(raw[0], raw[1], raw[2]);
                let nb = t.nb[k];
                let is_ext = nb == NONE
                    || !dt.tets[nb as usize].alive
                    || tet_tag[nb as usize] == VOID_TAG
                    || tet_tag[nb as usize] == UNSET_TAG;
                if is_ext {
                    n_ext += 1;
                    if let Some(&pm) = plc_face_map.get(&fk) {
                        if pm.is_sheet || orbits.periodic_face_ids.contains(&pm.face_id) {
                            safe = false;
                            break;
                        }
                        if ext_template.is_none() {
                            ext_template = Some(pm);
                        }
                    }
                } else {
                    if tet_tag[nb as usize] != reg || plc_face_map.contains_key(&fk) {
                        safe = false;
                        break;
                    }
                    int_fks.push((fk, raw));
                }
            }
            if !safe || n_ext < 2 || int_fks.is_empty() {
                continue;
            }
            if let Some(tmpl) = ext_template {
                for (fk, raw) in int_fks {
                    plc_face_map.insert(
                        fk,
                        PlcTri3 {
                            v: raw,
                            region_pos: Some(reg),
                            region_neg: None,
                            is_sheet: false,
                            ..tmpl
                        },
                    );
                }
            }
            tet_tag[ti] = VOID_TAG;
            peeled_any = true;
        }
        if !peeled_any {
            break;
        }
    }

    // Stage 6: Compact output vertices, tets, domain IDs, and tagged boundary/sheet/crease/corner metadata.
    let mut kept_tets: Vec<([u32; 4], u32)> = Vec::new();
    let mut used_v = vec![false; dt.pts.len()];
    for (ti, t) in dt.tets.iter().enumerate() {
        if !t.alive {
            continue;
        }
        let tag = tet_tag[ti];
        if tag == VOID_TAG || tag == UNSET_TAG || t.v.iter().any(|&v| Delaunay3::is_super(v)) {
            continue;
        }
        for &v in &t.v {
            used_v[v as usize] = true;
        }
        kept_tets.push((t.v, tag));
    }
    if kept_tets.is_empty() {
        return Err("cdt3d: no interior tetrahedra survived multi-region classification".into());
    }

    let mut remap = vec![NONE; dt.pts.len()];
    let mut out_verts: Vec<[f64; 3]> = Vec::new();
    for v in 4..dt.pts.len() {
        if used_v[v] {
            remap[v] = out_verts.len() as u32;
            out_verts.push(dt.pts[v]);
        }
    }

    let mut out_tets: Vec<[u32; 4]> = Vec::with_capacity(kept_tets.len());
    let mut domain_ids: Vec<i32> = Vec::with_capacity(kept_tets.len());
    let mut region_set: BTreeSet<u32> = BTreeSet::new();
    let mut kept_face_owners: BTreeMap<[u32; 3], Vec<(usize, u32)>> = BTreeMap::new();

    for (raw_v, reg) in kept_tets {
        let mut tv = raw_v.map(|v| remap[v as usize]);
        if tet_orient(
            out_verts[tv[0] as usize],
            out_verts[tv[1] as usize],
            out_verts[tv[2] as usize],
            out_verts[tv[3] as usize],
        ) < 0.0
        {
            tv.swap(1, 2);
        }
        let ci = out_tets.len();
        out_tets.push(tv);
        domain_ids.push(reg as i32 + 1);
        region_set.insert(reg);
        for k in 0..4 {
            let f = OUTWARD_FACE[k];
            let fk = sorted_face(tv[f[0]], tv[f[1]], tv[f[2]]);
            kept_face_owners.entry(fk).or_default().push((ci, tv[k]));
        }
    }

    let mut remapped_plc: BTreeMap<[u32; 3], PlcTri3> = BTreeMap::new();
    for tri in plc_face_map.values() {
        let rv = tri.v.map(|v| remap[v as usize]);
        if rv.contains(&NONE) {
            continue;
        }
        remapped_plc.insert(sorted_face(rv[0], rv[1], rv[2]), PlcTri3 { v: rv, ..*tri });
    }

    let mut out_facets: Vec<TaggedFacet3> = Vec::new();
    for (fk, owners) in &kept_face_owners {
        let plc_meta = remapped_plc.get(fk).copied();
        let emit = match owners.len() {
            1 => true,
            2 => {
                let d0 = domain_ids[owners[0].0];
                let d1 = domain_ids[owners[1].0];
                d0 != d1 || plc_meta.is_some_and(|m| m.is_sheet)
            }
            _ => false,
        };
        if !emit {
            continue;
        }
        let (owner_opp, reg_pos, reg_neg, is_sheet, face_id, surface_id) =
            match (owners.len(), plc_meta) {
                (1, Some(m)) => (
                    owners[0].1,
                    Some((domain_ids[owners[0].0] - 1) as u32),
                    None,
                    m.is_sheet,
                    m.face_id,
                    m.surface_id,
                ),
                (1, None) => {
                    let fk0 = out_verts[fk[0] as usize];
                    let fk1 = out_verts[fk[1] as usize];
                    let fk2 = out_verts[fk[2] as usize];
                    let cen = [
                        (fk0[0] + fk1[0] + fk2[0]) / 3.0,
                        (fk0[1] + fk1[1] + fk2[1]) / 3.0,
                        (fk0[2] + fk1[2] + fk2[2]) / 3.0,
                    ];
                    let fk_diam = dist3(fk0, fk1)
                        .max(dist3(fk1, fk2))
                        .max(dist3(fk2, fk0))
                        .max(1e-30);
                    let fn_raw = cross3(sub3(fk1, fk0), sub3(fk2, fk0));
                    let fn_len = dot3(fn_raw, fn_raw).sqrt();
                    let fn_unit = (fn_len > 1e-300 && fn_len.is_finite())
                        .then(|| [fn_raw[0] / fn_len, fn_raw[1] / fn_len, fn_raw[2] / fn_len]);

                    #[derive(Clone, Copy)]
                    struct FallbackCand {
                        shared_coplanar: bool,
                        shared_smooth: bool,
                        shared: usize,
                        dot_abs: f64,
                        d2: f64,
                        rk: [u32; 3],
                        face_id: u32,
                        surface_id: u32,
                    }

                    let mut best: Option<FallbackCand> = None;
                    for (&rk, rm) in &remapped_plc {
                        if rm.is_sheet {
                            continue;
                        }
                        let shared = rk.iter().filter(|v| fk.contains(v)).count();
                        let rp0 = out_verts[rk[0] as usize];
                        let rp1 = out_verts[rk[1] as usize];
                        let rp2 = out_verts[rk[2] as usize];
                        let rcen = [
                            (rp0[0] + rp1[0] + rp2[0]) / 3.0,
                            (rp0[1] + rp1[1] + rp2[1]) / 3.0,
                            (rp0[2] + rp1[2] + rp2[2]) / 3.0,
                        ];
                        let d = sub3(cen, rcen);
                        let d2 = dot3(d, d);
                        let rn_raw = cross3(sub3(rp1, rp0), sub3(rp2, rp0));
                        let rn_len = dot3(rn_raw, rn_raw).sqrt();
                        let (dot_abs, plane_flat) = match (
                            fn_unit,
                            (rn_len > 1e-300 && rn_len.is_finite()).then(|| {
                                [rn_raw[0] / rn_len, rn_raw[1] / rn_len, rn_raw[2] / rn_len]
                            }),
                        ) {
                            (Some(fu), Some(ru)) => {
                                let da = dot3(fu, ru).abs();
                                let v_err = dot3(sub3(fk0, rp0), ru)
                                    .abs()
                                    .max(dot3(sub3(fk1, rp0), ru).abs())
                                    .max(dot3(sub3(fk2, rp0), ru).abs());
                                (da, da >= 0.99 && v_err <= 1e-4 * fk_diam)
                            }
                            _ => (0.0, false),
                        };
                        let cand = FallbackCand {
                            shared_coplanar: shared >= 1 && plane_flat,
                            shared_smooth: shared >= 1 && dot_abs >= 0.85,
                            shared,
                            dot_abs,
                            d2,
                            rk,
                            face_id: rm.face_id,
                            surface_id: rm.surface_id,
                        };
                        let better = match best {
                            None => true,
                            Some(b) => {
                                (cand.shared_coplanar, cand.shared_smooth, cand.shared)
                                    > (b.shared_coplanar, b.shared_smooth, b.shared)
                                    || ((cand.shared_coplanar, cand.shared_smooth, cand.shared)
                                        == (b.shared_coplanar, b.shared_smooth, b.shared)
                                        && (cand.d2 < b.d2
                                            || (cand.d2 == b.d2
                                                && (cand.dot_abs > b.dot_abs
                                                    || (cand.dot_abs == b.dot_abs
                                                        && cand.rk < b.rk)))))
                            }
                        };
                        if better {
                            best = Some(cand);
                        }
                    }
                    let (fid, sid) = best.map_or((0, 0), |b| (b.face_id, b.surface_id));
                    (
                        owners[0].1,
                        Some((domain_ids[owners[0].0] - 1) as u32),
                        None,
                        false,
                        fid,
                        sid,
                    )
                }
                (2, Some(m)) => {
                    let (d0, d1) = (domain_ids[owners[0].0], domain_ids[owners[1].0]);
                    let (opp, rp, rn) = if d0 <= d1 {
                        (owners[0].1, Some((d0 - 1) as u32), Some((d1 - 1) as u32))
                    } else {
                        (owners[1].1, Some((d1 - 1) as u32), Some((d0 - 1) as u32))
                    };
                    (opp, rp, rn, m.is_sheet, m.face_id, m.surface_id)
                }
                (2, None) => {
                    let (d0, d1) = (domain_ids[owners[0].0], domain_ids[owners[1].0]);
                    let (opp, rp, rn) = if d0 <= d1 {
                        (owners[0].1, Some((d0 - 1) as u32), Some((d1 - 1) as u32))
                    } else {
                        (owners[1].1, Some((d1 - 1) as u32), Some((d0 - 1) as u32))
                    };
                    (opp, rp, rn, false, 0, 0)
                }
                _ => continue,
            };
        let mut tri_v = *fk;
        if tet_orient(
            out_verts[tri_v[0] as usize],
            out_verts[tri_v[1] as usize],
            out_verts[tri_v[2] as usize],
            out_verts[owner_opp as usize],
        ) > 0.0
        {
            tri_v.swap(1, 2);
        }
        out_facets.push(TaggedFacet3 {
            v: tri_v,
            face_id,
            surface_id,
            label: face_id as i32 + 1,
            is_sheet,
            region_pos: reg_pos,
            region_neg: reg_neg,
        });
    }

    let mut out_creases: Vec<TaggedCreaseEdge3> = Vec::new();
    let mut seen_crease: BTreeSet<([u32; 2], u32)> = BTreeSet::new();
    for cr in &shifted_creases {
        let mut leaves = Vec::new();
        collect_leaf_subsegments(cr.v[0], cr.v[1], &seg_children, &mut leaves);
        for [u, v] in leaves {
            let (ru, rv) = (remap[u as usize], remap[v as usize]);
            if ru != NONE && rv != NONE {
                let ek = sorted_edge(ru, rv);
                if seen_crease.insert((ek, cr.crease_id)) {
                    out_creases.push(TaggedCreaseEdge3 {
                        v: ek,
                        crease_id: cr.crease_id,
                    });
                }
            }
        }
    }

    let mut out_corners: Vec<TaggedCorner3> = Vec::new();
    for c in &plc.corners {
        let rv = remap[(c.v + 4) as usize];
        if rv != NONE {
            out_corners.push(TaggedCorner3 {
                v: rv,
                corner_id: c.corner_id,
            });
        }
    }

    let report = Cdt3dReport {
        input_vertices: plc.verts.len(),
        input_tris: plc.tris.len(),
        steiner_segment_points: steiner_seg,
        steiner_facet_points: steiner_fac,
        steiner_interior_points: steiner_int,
        output_vertices: out_verts.len(),
        output_tets: out_tets.len(),
        output_facets: out_facets.len(),
        regions: region_set.len(),
        refine_capped,
    };

    let _ = tet_det6_f64;
    Ok(Cdt3dOutput {
        verts: out_verts,
        tets: out_tets,
        domain_ids,
        facets: out_facets,
        crease_edges: out_creases,
        corners: out_corners,
        report,
    })
}

#[cfg(test)]
mod tests {
    use super::predicates::{cross3, tet_dihedral_stats};
    use super::*;

    fn tet_vol(verts: &[[f64; 3]], t: [u32; 4]) -> f64 {
        let a = sub3(verts[t[1] as usize], verts[t[0] as usize]);
        let b = sub3(verts[t[2] as usize], verts[t[0] as usize]);
        let c = sub3(verts[t[3] as usize], verts[t[0] as usize]);
        dot3(a, cross3(b, c)) / 6.0
    }

    fn add_box_plc(
        plc: &mut PlcInput3,
        lo: [f64; 3],
        hi: [f64; 3],
        face_base: u32,
        region_in: Option<u32>,
        region_out: Option<u32>,
    ) {
        let base = plc.verts.len() as u32;
        plc.verts.extend_from_slice(&[
            [lo[0], lo[1], lo[2]],
            [hi[0], lo[1], lo[2]],
            [hi[0], hi[1], lo[2]],
            [lo[0], hi[1], lo[2]],
            [lo[0], lo[1], hi[2]],
            [hi[0], lo[1], hi[2]],
            [hi[0], hi[1], hi[2]],
            [lo[0], hi[1], hi[2]],
        ]);
        let quads = [
            ([0, 3, 2, 1], 0u32),
            ([4, 5, 6, 7], 1u32),
            ([0, 1, 5, 4], 2u32),
            ([3, 7, 6, 2], 3u32),
            ([0, 4, 7, 3], 4u32),
            ([1, 2, 6, 5], 5u32),
        ];
        for (q, fi) in quads {
            let fid = face_base + fi;
            plc.tris.push(PlcTri3 {
                v: [base + q[0], base + q[1], base + q[2]],
                face_id: fid,
                surface_id: fid,
                region_pos: region_out,
                region_neg: region_in,
                is_sheet: false,
            });
            plc.tris.push(PlcTri3 {
                v: [base + q[0], base + q[2], base + q[3]],
                face_id: fid,
                surface_id: fid,
                region_pos: region_out,
                region_neg: region_in,
                is_sheet: false,
            });
        }
        let edges = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ];
        for (ci, (u, v)) in edges.into_iter().enumerate() {
            plc.creases.push(PlcCrease3 {
                v: [base + u, base + v],
                crease_id: face_base * 2 + ci as u32,
                is_periodic_twin: None,
            });
        }
        for k in 0..8u32 {
            plc.corners.push(PlcCorner3 {
                v: base + k,
                corner_id: base + k,
                p_exact: plc.verts[(base + k) as usize],
            });
        }
    }

    #[test]
    fn shewchuk_exact_predicates_handle_near_degenerate_orient3d_and_insphere() {
        let s = 1.0e7_f64;
        let a = [s, s, 0.0];
        let b = [s + 1.0, s, 0.0];
        let c = [s, s + 1.0, 0.0];
        let d_on = [s + 0.5, s + 0.5, 0.0];
        let d_up = [s + 0.5, s + 0.5, 1e-15];
        let d_dn = [s + 0.5, s + 0.5, -1e-15];

        assert_eq!(orient3d(a, b, c, d_on), 0.0);
        assert!(
            orient3d(a, b, c, d_up) < 0.0,
            "above CCW plane must give orient3d < 0"
        );
        assert!(
            orient3d(a, b, c, d_dn) > 0.0,
            "below CCW plane must give orient3d > 0"
        );
        assert!(tet_orient(a, b, c, d_up) > 0.0);
        assert!(tet_orient(a, b, c, d_dn) < 0.0);

        let p0 = [1.0, 0.0, 0.0];
        let p1 = [0.0, 1.0, 0.0];
        let p2 = [-1.0, 0.0, 0.0];
        let p3 = [0.0, 0.0, 1.0];
        assert!(tet_orient(p0, p1, p2, p3) > 0.0);
        assert_eq!(insphere(p0, p1, p2, p3, [0.0, -1.0, 0.0]), 0.0);
        assert!(
            insphere(p0, p1, p2, p3, [0.0, -1.0 + 1e-14, 0.0]) < 0.0,
            "strictly inside sphere"
        );
        assert!(
            insphere(p0, p1, p2, p3, [0.0, -1.0 - 1e-14, 0.0]) > 0.0,
            "strictly outside sphere"
        );

        let pts = [p0, p1, p2, p3, [0.0, -1.0, 0.0]];
        let s1 = in_circumsphere_sos(&pts, [0, 1, 2, 3], 4);
        let s2 = in_circumsphere_sos(&pts, [1, 2, 0, 3], 4);
        assert_eq!(s1, s2);
    }

    #[test]
    fn cdt3d_unit_cube_plc_with_refinement_and_determinism() {
        let mut plc = PlcInput3::default();
        add_box_plc(&mut plc, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], 0, Some(0), None);
        let opts = Cdt3dOptions {
            max_edge_len: Some(0.55),
            max_radius_edge_ratio: 2.0,
            ..Default::default()
        };
        let out1 = tetrahedralize_plc(&plc, &opts).expect("unit cube CDT");
        let out2 = tetrahedralize_plc(&plc, &opts).expect("unit cube CDT repeat");
        assert_eq!(
            out1.verts, out2.verts,
            "CDT vertices must be 0-ULP deterministic"
        );
        assert_eq!(out1.tets, out2.tets, "CDT tets must be 0-ULP deterministic");
        assert_eq!(out1.domain_ids, out2.domain_ids);

        let sm = out1.to_simplex_mesh().expect("valid SimplexMesh");
        assert!(sm.n_cells() >= 5);
        assert_eq!(out1.report.regions, 1);
        assert_eq!(out1.corners.len(), 8);
        assert!(!out1.crease_edges.is_empty());

        let vol: f64 = out1.tets.iter().map(|&t| tet_vol(&out1.verts, t)).sum();
        assert!(
            (vol - 1.0).abs() < 1e-10,
            "unit cube volume mismatch: {vol}"
        );
    }

    #[test]
    fn cdt3d_two_region_nested_box_in_box() {
        let mut plc = PlcInput3::default();
        add_box_plc(&mut plc, [0.0, 0.0, 0.0], [2.0, 2.0, 2.0], 0, Some(0), None);
        add_box_plc(
            &mut plc,
            [0.5, 0.5, 0.5],
            [1.5, 1.5, 1.5],
            6,
            Some(1),
            Some(0),
        );

        let out =
            tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("nested box-in-box CDT");
        let _sm = out
            .to_simplex_mesh()
            .expect("nested box-in-box SimplexMesh check");
        assert_eq!(out.report.regions, 2);

        let mut v0 = 0.0;
        let mut v1 = 0.0;
        for (t, &d) in out.tets.iter().zip(&out.domain_ids) {
            let v = tet_vol(&out.verts, *t);
            if d == 1 {
                v0 += v;
            } else if d == 2 {
                v1 += v;
            }
        }
        assert!(
            (v0 - 7.0).abs() < 1e-9,
            "outer shell volume should be 7.0, got {v0}"
        );
        assert!(
            (v1 - 1.0).abs() < 1e-9,
            "inner core volume should be 1.0, got {v1}"
        );
    }

    #[test]
    fn cdt3d_preserves_internal_zero_thickness_sheet_plane() {
        let mut plc = PlcInput3::default();
        add_box_plc(&mut plc, [0.0, 0.0, 0.0], [1.0, 1.0, 1.0], 0, Some(0), None);
        let sb = plc.verts.len() as u32;
        plc.verts.extend_from_slice(&[
            [0.25, 0.25, 0.5],
            [0.75, 0.25, 0.5],
            [0.75, 0.75, 0.5],
            [0.25, 0.75, 0.5],
        ]);
        for tri in [[sb, sb + 1, sb + 2], [sb, sb + 2, sb + 3]] {
            plc.tris.push(PlcTri3 {
                v: tri,
                face_id: 10,
                surface_id: 10,
                region_pos: Some(0),
                region_neg: Some(0),
                is_sheet: true,
            });
        }
        let out = tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("sheet-in-box CDT");
        let _sm = out
            .to_simplex_mesh()
            .expect("sheet-in-box SimplexMesh check");
        assert_eq!(out.report.regions, 1);

        let sheet_facets: Vec<&TaggedFacet3> = out.facets.iter().filter(|f| f.is_sheet).collect();
        assert!(
            !sheet_facets.is_empty(),
            "interior zero-thickness sheet facets must be preserved"
        );
        let mut sheet_area = 0.0;
        for f in &sheet_facets {
            assert_eq!(f.face_id, 10);
            let a = sub3(out.verts[f.v[1] as usize], out.verts[f.v[0] as usize]);
            let b = sub3(out.verts[f.v[2] as usize], out.verts[f.v[0] as usize]);
            let c = cross3(a, b);
            sheet_area += 0.5 * dot3(c, c).sqrt();
        }
        assert!(
            (sheet_area - 0.25).abs() < 1e-9,
            "sheet area must be 0.25, got {sheet_area}"
        );
        let vol: f64 = out.tets.iter().map(|&t| tet_vol(&out.verts, t)).sum();
        assert!(
            (vol - 1.0).abs() < 1e-9,
            "box volume with sheet must remain 1.0, got {vol}"
        );
    }

    #[test]
    fn cdt3d_non_convex_l_shape_excludes_concave_notch() {
        let mut plc = PlcInput3::default();
        let poly = [
            [0.0, 0.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
            [1.0, 2.0],
            [0.0, 2.0],
        ];
        for p in &poly {
            plc.verts.push([p[0], p[1], 0.0]);
        }
        for p in &poly {
            plc.verts.push([p[0], p[1], 1.0]);
        }
        let bot_tris = [[0, 2, 1], [0, 3, 2], [0, 4, 3], [0, 5, 4]];
        for t in bot_tris {
            plc.tris.push(PlcTri3 {
                v: t,
                face_id: 0,
                surface_id: 0,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            });
        }
        let top_tris = [[6, 7, 8], [6, 8, 9], [6, 9, 10], [6, 10, 11]];
        for t in top_tris {
            plc.tris.push(PlcTri3 {
                v: t,
                face_id: 1,
                surface_id: 1,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            });
        }
        for i in 0..6u32 {
            let j = (i + 1) % 6;
            let fid = 2 + i;
            for tri in [[i, j, j + 6], [i, j + 6, i + 6]] {
                plc.tris.push(PlcTri3 {
                    v: tri,
                    face_id: fid,
                    surface_id: fid,
                    region_pos: None,
                    region_neg: Some(0),
                    is_sheet: false,
                });
            }
        }
        let out = tetrahedralize_plc(&plc, &Cdt3dOptions::default()).expect("L-shape CDT");
        let _sm = out.to_simplex_mesh().expect("L-shape SimplexMesh check");
        let vol: f64 = out.tets.iter().map(|&t| tet_vol(&out.verts, t)).sum();
        assert!(
            (vol - 3.0).abs() < 1e-9,
            "L-shape volume must be 3.0 (notch excluded), got {vol}"
        );
        for &t in &out.tets {
            let cx = 0.25 * (0..4).map(|k| out.verts[t[k] as usize][0]).sum::<f64>();
            let cy = 0.25 * (0..4).map(|k| out.verts[t[k] as usize][1]).sum::<f64>();
            assert!(
                !(cx > 1.0 + 1e-9 && cy > 1.0 + 1e-9),
                "tet leaked into concave notch: ({cx}, {cy})"
            );
        }
    }

    #[test]
    fn seam_a2_from_tagged_plc_filtered_and_work3_ingestion() {
        use crate::adapt::field::UniformSize;
        use crate::adapt::topo3::Work3;
        use geom::eval::Tier;
        use geom::model::Model;
        use geom::surface3::{
            CornerId, CreaseId, FaceId, PlcCorner, PlcCreaseEdge, PlcTri, SurfaceId, TaggedPlc,
        };

        let tpl = TaggedPlc {
            verts: vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
            tris: vec![PlcTri {
                v: [0, 1, 2],
                face_id: FaceId(7),
                surface_id: SurfaceId(3),
                region_pos: Some(0),
                region_neg: Some(1),
                is_sheet: true,
            }],
            creases: vec![PlcCreaseEdge {
                v: [0, 1],
                crease_id: CreaseId(11),
                is_periodic_twin: Some(2),
            }],
            corners: vec![PlcCorner {
                v: 0,
                corner_id: CornerId(5),
                p_exact: [0.0, 0.0, 0.0],
            }],
        };
        let input = PlcInput3::from(&tpl);
        assert_eq!(input.verts.len(), 4);
        assert_eq!(input.tris[0].face_id, 7);
        assert_eq!(input.tris[0].surface_id, 3);
        assert_eq!(input.tris[0].region_pos, Some(0));
        assert_eq!(input.tris[0].region_neg, Some(1));
        assert!(input.tris[0].is_sheet);
        assert_eq!(input.creases[0].crease_id, 11);
        assert_eq!(input.creases[0].is_periodic_twin, Some(2));
        assert_eq!(input.corners[0].corner_id, 5);

        let mut m = Model::new_3d();
        let cx = m.cylinder_along("cx", geom::model::Axis::X, (-1.0, 0.0, 0.0), 0.4, 2.0);
        let cz = m.cylinder_along("cz", geom::model::Axis::Z, (0.0, 2.0, -1.0), 0.4, 2.0);
        m.overlay(&[("cx", cx), ("cz", cz)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let labels = ev.label_map().unwrap();
        let plc = ev
            .tagged_plc()
            .expect("mixed-axis cylinders model must produce TaggedPlc");
        plc.watertight_check().unwrap();

        let region_h = vec![1.0; labels.domains.len()];
        let face_h = BTreeMap::new();
        let skip = vec![false; labels.domains.len()];
        let plc_in = plc_input_from_tagged_filtered(plc, &ev, &labels, &region_h, &face_h, &skip);
        assert!(!plc_in.tris.is_empty());
        assert_eq!(plc_in.region_sizes.len(), labels.domains.len());

        let out = tetrahedralize_plc(&plc_in, &Cdt3dOptions::default()).unwrap();
        let (work_mesh, tags) = out.to_tagged_adapt_mesh(&labels).unwrap();
        let field = UniformSize(1.0);
        let w = Work3::from_tagged_mesh(&work_mesh, &field, &tags).unwrap();
        w.check().unwrap();

        let mut skip_one = vec![false; labels.domains.len()];
        skip_one[0] = true;
        let plc_filtered =
            plc_input_from_tagged_filtered(plc, &ev, &labels, &region_h, &face_h, &skip_one);
        assert!(plc_filtered.tris.len() < plc_in.tris.len());
        assert_eq!(plc_filtered.region_sizes.len(), labels.domains.len() - 1);
    }

    #[test]
    fn incremental_adjacency_stays_exact_across_all_cdt_stages() {
        let mut plc = PlcInput3::default();
        add_box_plc(&mut plc, [0.0, 0.0, 0.0], [2.0, 2.0, 2.0], 0, Some(0), None);
        add_box_plc(
            &mut plc,
            [0.5, 0.5, 0.5],
            [1.5, 1.5, 1.5],
            6,
            Some(1),
            Some(0),
        );
        let opts = Cdt3dOptions {
            max_edge_len: Some(0.75),
            ..Default::default()
        };
        let mut work_tris = plc.tris.clone();
        let mut work_creases = plc.creases.clone();
        let mut input_pts = plc.verts.clone();
        let mut orbits = periodic::PeriodicOrbits3::default();
        subdivide_plc_long_edges(
            &mut input_pts,
            &mut work_tris,
            &mut work_creases,
            &plc,
            &opts,
            &mut orbits,
        );
        let n_in = input_pts.len();
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in &input_pts {
            for k in 0..3 {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let diag = dist3(lo, hi);
        let inv_span = [
            1.0 / (hi[0] - lo[0]),
            1.0 / (hi[1] - lo[1]),
            1.0 / (hi[2] - lo[2]),
        ];

        let mut dt = Delaunay3::new(lo, hi);
        for &p in &input_pts {
            dt.push_point(p);
        }
        let mut order: Vec<(u32, usize)> = (0..n_in)
            .map(|i| (predicates::morton3(input_pts[i], lo, inv_span), i))
            .collect();
        order.sort_unstable();
        for &(_, i) in &order {
            dt.insert_vertex((4 + i) as u32, None, None);
        }
        dt.debug_verify_adjacency().expect("post-stage1 adjacency");
        dt.compact();
        dt.debug_verify_adjacency()
            .expect("post-compact1 adjacency");

        let active_in: Vec<PlcTri3> = work_tris
            .iter()
            .map(|t| PlcTri3 {
                v: [t.v[0] + 4, t.v[1] + 4, t.v[2] + 4],
                ..*t
            })
            .collect();
        let creases: Vec<PlcCrease3> = work_creases
            .iter()
            .map(|c| PlcCrease3 {
                v: [c.v[0] + 4, c.v[1] + 4],
                ..*c
            })
            .collect();
        let feat = classify_feature_edges(&dt.pts, &active_in, &creases);
        let mut seg_set = feat.clone();
        let mut seg_children = BTreeMap::new();
        let mut steiner_seg = 0;
        let mut steiner_fac = 0;
        recover_segments(
            &mut dt,
            &mut seg_set,
            &BTreeSet::new(),
            &mut seg_children,
            &mut steiner_seg,
            steiner_fac,
            &opts,
            diag,
            &mut orbits,
        )
        .unwrap();
        dt.debug_verify_adjacency().expect("post-stage2 adjacency");

        let active = recover_facets(
            &mut dt,
            &active_in,
            &feat,
            &seg_children,
            steiner_seg,
            &mut steiner_fac,
            &opts,
            diag,
            &mut orbits,
        )
        .unwrap();
        dt.debug_verify_adjacency().expect("post-stage3 adjacency");

        let (mut plc_face_map, mut tet_tag) = classify_regions(&dt, &plc, &active).unwrap();
        dt.compact_with_tags(&mut tet_tag);
        dt.debug_verify_adjacency().expect("post-stage4 adjacency");

        let blocked_faces: BTreeSet<[u32; 3]> = plc_face_map.keys().copied().collect();
        let (mut steiner_int, _) = refine_interior(
            &mut dt,
            &mut tet_tag,
            &blocked_faces,
            &plc,
            &opts,
            steiner_seg,
            steiner_fac,
            diag,
        )
        .unwrap();
        dt.debug_verify_adjacency().expect("post-stage5 adjacency");

        eliminate_slivers(
            &mut dt,
            &mut tet_tag,
            &mut plc_face_map,
            &creases,
            &orbits.periodic_face_ids,
            n_in,
            &opts,
            steiner_seg,
            &mut steiner_fac,
            &mut steiner_int,
            diag,
        )
        .unwrap();
        dt.debug_verify_adjacency().expect("post-stage5b adjacency");
    }

    #[test]
    fn klincsek_dp_56_flip_and_nonsmooth_min_dihedral_smoothing_eliminate_slivers() {
        // Construct a 5-tet star around interior edge (4, 5) displaced close to hull edge (6, 7),
        // creating an almost-flat ~4.6 deg / ~171 deg wall sliver tet [4, 5, 6, 7].
        // A pure 5-6 Klincsek DP flip removes edge (4, 5) into 6 well-shaped tets with zero Steiner points.
        let mut dt = Delaunay3::new([-5.0, -5.0, -5.0], [5.0, 5.0, 5.0]);
        let pts_raw = [
            [0.62, 0.45, -0.5],  // 4 (a)
            [0.62, 0.45, 0.5],   // 5 (b)
            [1.0, 0.0, 0.0],     // 6
            [0.31, 0.95, 0.0],   // 7
            [-0.81, 0.59, 0.0],  // 8
            [-0.81, -0.59, 0.0], // 9
            [0.31, -0.95, 0.0],  // 10
        ];
        for p in pts_raw {
            let vid = dt.push_point(p);
            dt.insert_vertex(vid, None, None);
        }
        dt.compact();
        let mut tet_tag = vec![VOID_TAG; dt.tets.len()];
        for (ti, t) in dt.tets.iter().enumerate() {
            if t.alive && t.v.iter().all(|&v| !Delaunay3::is_super(v)) {
                tet_tag[ti] = 0;
            }
        }
        let min_ang_before = dt
            .tets
            .iter()
            .enumerate()
            .filter(|&(i, t)| t.alive && tet_tag[i] == 0)
            .filter_map(|(_, t)| tet_dihedral_stats(&dt.pts, t.v).map(|s| s.0))
            .fold(f64::INFINITY, f64::min);
        let vol_before: f64 = dt
            .tets
            .iter()
            .enumerate()
            .filter(|&(i, t)| t.alive && tet_tag[i] == 0)
            .map(|(_, t)| tet_vol(&dt.pts, t.v))
            .sum();

        // Lock outer hull faces of the 5-tet bipyramid so only edge (4, 5) / interior faces can flip.
        let mut plc_face_map: BTreeMap<[u32; 3], PlcTri3> = BTreeMap::new();
        for (ti, t) in dt.tets.iter().enumerate() {
            if !t.alive || tet_tag[ti] != 0 {
                continue;
            }
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || tet_tag[nb as usize] != 0 {
                    let f = OUTWARD_FACE[k];
                    let fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                    plc_face_map.insert(
                        sorted_face(fv[0], fv[1], fv[2]),
                        PlcTri3 {
                            v: fv,
                            face_id: 0,
                            surface_id: 0,
                            region_pos: None,
                            region_neg: Some(0),
                            is_sheet: false,
                        },
                    );
                }
            }
        }
        let mut steiner_fac = 0;
        let mut steiner_int = 0;
        eliminate_slivers(
            &mut dt,
            &mut tet_tag,
            &mut plc_face_map,
            &[],
            &BTreeSet::new(),
            7,
            &Cdt3dOptions::default(),
            0,
            &mut steiner_fac,
            &mut steiner_int,
            10.0,
        )
        .unwrap();

        let min_ang_after = dt
            .tets
            .iter()
            .enumerate()
            .filter(|&(i, t)| t.alive && tet_tag[i] == 0)
            .filter_map(|(_, t)| tet_dihedral_stats(&dt.pts, t.v).map(|s| s.0))
            .fold(f64::INFINITY, f64::min);
        let vol_after: f64 = dt
            .tets
            .iter()
            .enumerate()
            .filter(|&(i, t)| t.alive && tet_tag[i] == 0)
            .map(|(_, t)| tet_vol(&dt.pts, t.v))
            .sum();
        assert!(
            min_ang_after > min_ang_before * 1.1 && steiner_int == 0,
            "Klincsek 5-6 flip should raise min dihedral without Steiner points: before={:.3} deg, after={:.3} deg, steiner_int={steiner_int}",
            min_ang_before.to_degrees(),
            min_ang_after.to_degrees()
        );
        assert!((vol_after - vol_before).abs() < 1e-12);
        for (ti, t) in dt.tets.iter().enumerate() {
            if t.alive && tet_tag[ti] == 0 {
                assert!(
                    tet_orient(
                        dt.pts[t.v[0] as usize],
                        dt.pts[t.v[1] as usize],
                        dt.pts[t.v[2] as usize],
                        dt.pts[t.v[3] as usize],
                    ) > 0.0
                );
            }
        }

        // Now verify nonsmooth min-dihedral smoothing moves a perturbed interior center vertex of an
        // octahedron away from a nearly flat cap toward higher minimum dihedral angle.
        let mut dt2 = Delaunay3::new([-5.0, -5.0, -5.0], [5.0, 5.0, 5.0]);
        let oct_outer = [
            [1.0, 0.0, 0.0],  // 4
            [0.0, 1.0, 0.0],  // 5
            [-1.0, 0.0, 0.0], // 6
            [0.0, -1.0, 0.0], // 7
            [0.0, 0.0, 1.0],  // 8
            [0.0, 0.0, -1.0], // 9
        ];
        for p in oct_outer {
            let vid = dt2.push_point(p);
            dt2.insert_vertex(vid, None, None);
        }
        // Push an interior vertex strictly inside the octahedron near the top vertex (`|x|+|y|+|z| = 0.90 < 1.0`)
        let center_vid = dt2.push_point([0.05, -0.03, 0.82]);
        assert!(dt2.insert_vertex(center_vid, None, None));
        dt2.compact();
        let mut tag2 = vec![VOID_TAG; dt2.tets.len()];
        let mut faces2: BTreeMap<[u32; 3], PlcTri3> = BTreeMap::new();
        for (ti, t) in dt2.tets.iter().enumerate() {
            if t.alive && t.v.iter().all(|&v| !Delaunay3::is_super(v)) {
                tag2[ti] = 0;
            }
        }
        for (ti, t) in dt2.tets.iter().enumerate() {
            if !t.alive || tag2[ti] != 0 {
                continue;
            }
            for k in 0..4 {
                let nb = t.nb[k];
                if nb == NONE || tag2[nb as usize] != 0 {
                    let f = OUTWARD_FACE[k];
                    let fv = [t.v[f[0]], t.v[f[1]], t.v[f[2]]];
                    faces2.insert(
                        sorted_face(fv[0], fv[1], fv[2]),
                        PlcTri3 {
                            v: fv,
                            face_id: 0,
                            surface_id: 0,
                            region_pos: None,
                            region_neg: Some(0),
                            is_sheet: false,
                        },
                    );
                }
            }
        }
        let min_ang_s0 = dt2
            .tets
            .iter()
            .enumerate()
            .filter(|&(i, t)| t.alive && tag2[i] == 0)
            .filter_map(|(_, t)| tet_dihedral_stats(&dt2.pts, t.v).map(|s| s.0))
            .fold(f64::INFINITY, f64::min);
        let mut sf2 = 0;
        let mut si2 = 0;
        // n_in = 6 locks the 6 octahedron boundary vertices while allowing vertex 10 (center_vid) to smooth
        eliminate_slivers(
            &mut dt2,
            &mut tag2,
            &mut faces2,
            &[],
            &BTreeSet::new(),
            6,
            &Cdt3dOptions::default(),
            0,
            &mut sf2,
            &mut si2,
            10.0,
        )
        .unwrap();
        let min_ang_s1 = dt2
            .tets
            .iter()
            .enumerate()
            .filter(|&(i, t)| t.alive && tag2[i] == 0)
            .filter_map(|(_, t)| tet_dihedral_stats(&dt2.pts, t.v).map(|s| s.0))
            .fold(f64::INFINITY, f64::min);
        assert!(
            min_ang_s1 > min_ang_s0 * 1.5 && si2 == 0,
            "nonsmooth smoothing should raise min dihedral without Steiner points: before={:.3} deg, after={:.3} deg, si2={si2}",
            min_ang_s0.to_degrees(),
            min_ang_s1.to_degrees()
        );
    }

    #[test]
    fn cdt3d_medium_plc_runtime_and_dihedral_quality_benchmark() {
        use geom::eval::Tier;
        use geom::model::Model;

        let mut m = Model::new_3d();
        let air = m.box_("air", (-2.0, -2.0, -2.0), (2.0, 2.0, 2.0));
        let cx = m.cylinder_along("cx", geom::model::Axis::X, (-1.2, -0.55, 0.0), 0.35, 2.4);
        let cz = m.cylinder_along("cz", geom::model::Axis::Z, (0.0, 0.55, -1.2), 0.35, 2.4);
        m.overlay(&[("air", air), ("cx", cx), ("cz", cz)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let labels = ev.label_map().unwrap();
        let plc = ev.tagged_plc().unwrap();
        let region_h = vec![0.45; labels.domains.len()];
        let face_h = BTreeMap::new();
        let skip = vec![false; labels.domains.len()];
        let plc_in = plc_input_from_tagged_filtered(plc, &ev, &labels, &region_h, &face_h, &skip);

        let t0 = std::time::Instant::now();
        let out = tetrahedralize_plc(
            &plc_in,
            &Cdt3dOptions {
                max_edge_len: Some(0.45),
                ..Default::default()
            },
        )
        .expect("medium cylinder union PLC CDT");
        let elapsed = t0.elapsed();

        let _sm = out.to_simplex_mesh().expect("valid SimplexMesh");
        let mut min_deg = f64::INFINITY;
        let mut max_deg = 0.0f64;
        for &tv in &out.tets {
            assert!(
                tet_orient(
                    out.verts[tv[0] as usize],
                    out.verts[tv[1] as usize],
                    out.verts[tv[2] as usize],
                    out.verts[tv[3] as usize],
                ) > 0.0
            );
            let (a0, a1, _) = tet_dihedral_stats(&out.verts, tv).unwrap();
            min_deg = min_deg.min(a0.to_degrees());
            max_deg = max_deg.max(a1.to_degrees());
        }
        eprintln!(
            "cdt3d_medium_plc_bench: input_tris={}, out_tets={}, elapsed_ms={:.2}, min_dih={min_deg:.4}deg, max_dih={max_deg:.4}deg",
            plc_in.tris.len(),
            out.tets.len(),
            elapsed.as_secs_f64() * 1000.0,
        );
        // Allow modest headroom for shared CI runner CPU contention during full `--lib` runs
        // (~0.5-1.0s standalone, ~2s full `--lib` locally) while still catching O(N^2) regressions.
        assert!(
            elapsed.as_secs_f64() < 25.0,
            "benchmark too slow: {:?}",
            elapsed
        );
        assert!(
            min_deg > 0.5,
            "expected min dihedral > 0.5 deg, got {min_deg}"
        );
        assert!(
            max_deg < 179.0,
            "expected max dihedral < 179 deg, got {max_deg}"
        );
    }

    fn verify_periodic_cdt3d_face_congruence(
        out: &Cdt3dOutput,
        faces_a: &[u32],
        faces_b: &[u32],
        translation: [f64; 3],
    ) {
        let mut pts_a: BTreeMap<[i64; 3], usize> = BTreeMap::new();
        let mut verts_a: BTreeSet<u32> = BTreeSet::new();
        let mut verts_b: BTreeSet<u32> = BTreeSet::new();
        let mut tris_a: BTreeSet<[u32; 3]> = BTreeSet::new();
        let mut tris_b: BTreeSet<[u32; 3]> = BTreeSet::new();
        for f in &out.facets {
            let fk = sorted_face(f.v[0], f.v[1], f.v[2]);
            if faces_a.contains(&f.face_id) {
                tris_a.insert(fk);
                verts_a.extend(f.v.iter().copied());
            }
            if faces_b.contains(&f.face_id) {
                tris_b.insert(fk);
                verts_b.extend(f.v.iter().copied());
            }
        }
        assert!(!tris_a.is_empty() && !tris_b.is_empty());
        assert_eq!(
            verts_a.len(),
            verts_b.len(),
            "periodic vertex count mismatch"
        );
        assert_eq!(
            tris_a.len(),
            tris_b.len(),
            "periodic triangle count mismatch"
        );
        let _ = &mut pts_a;
        let mut v_map: BTreeMap<u32, u32> = BTreeMap::new();
        for &va in &verts_a {
            let pa = out.verts[va as usize];
            let target = [
                pa[0] + translation[0],
                pa[1] + translation[1],
                pa[2] + translation[2],
            ];
            let mut best: Option<(f64, u32)> = None;
            for &vb in &verts_b {
                let d = dist3(out.verts[vb as usize], target);
                if best.is_none_or(|(bd, _)| d < bd) {
                    best = Some((d, vb));
                }
            }
            let (d, vb) = best.unwrap();
            assert!(d < 1e-11, "periodic vertex drift {d:.3e} >= 1e-11");
            v_map.insert(va, vb);
        }
        for fk in &tris_a {
            let mapped = sorted_face(v_map[&fk[0]], v_map[&fk[1]], v_map[&fk[2]]);
            assert!(
                tris_b.contains(&mapped),
                "periodic triangle {fk:?} -> {mapped:?} missing on destination face"
            );
        }
    }

    #[test]
    fn cdt3d_periodic_orbits_1d_2d_oblique_and_3d_bravais_congruent() {
        // 1. Oblique parallelogram prism (2D oblique Bravais lattice with 4-way corner orbits),
        //    plus deliberately mismatched diagonals AND an asymmetrical split vertex on one periodic face edge!
        let sx = 0.35;
        let sy = 0.90;
        let lx = 1.0;
        let lz = 0.8;
        let mut verts = vec![
            [0.0, 0.0, 0.0],           // 0
            [lx, 0.0, 0.0],            // 1
            [lx + sx, sy, 0.0],        // 2
            [sx, sy, 0.0],             // 3
            [0.0, 0.0, lz],            // 4
            [lx, 0.0, lz],             // 5
            [lx + sx, sy, lz],         // 6
            [sx, sy, lz],              // 7
            [0.5 * sx, 0.5 * sy, 0.0], // 8: asymmetric split ONLY on face 0 (Y-tilt left) bottom edge!
        ];
        // Face IDs: 0=left(Y-tilt), 1=right(Y-tilt + lx), 2=front(Y=0), 3=back(Y=sy), 4=Z0, 5=Z1
        let tris = vec![
            // Left face (fid=0) uses split vertex 8 AND diagonal 8-4 / 8-7
            PlcTri3 {
                v: [0, 8, 4],
                face_id: 0,
                surface_id: 0,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            PlcTri3 {
                v: [8, 3, 7],
                face_id: 0,
                surface_id: 0,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            PlcTri3 {
                v: [8, 7, 4],
                face_id: 0,
                surface_id: 0,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            // Right face (fid=1) WITHOUT vertex 8 AND opposite diagonal (1-6)
            PlcTri3 {
                v: [1, 2, 6],
                face_id: 1,
                surface_id: 1,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            PlcTri3 {
                v: [1, 6, 5],
                face_id: 1,
                surface_id: 1,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            // Front face (fid=2) diagonal 0-5
            PlcTri3 {
                v: [0, 1, 5],
                face_id: 2,
                surface_id: 2,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            PlcTri3 {
                v: [0, 5, 4],
                face_id: 2,
                surface_id: 2,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            // Back face (fid=3) OPPOSITE diagonal (3-6)
            PlcTri3 {
                v: [3, 6, 2],
                face_id: 3,
                surface_id: 3,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            PlcTri3 {
                v: [3, 7, 6],
                face_id: 3,
                surface_id: 3,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            // Bottom Z=0 (fid=4) honoring split vertex 8
            PlcTri3 {
                v: [0, 3, 8],
                face_id: 4,
                surface_id: 4,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            PlcTri3 {
                v: [0, 8, 1],
                face_id: 4,
                surface_id: 4,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            PlcTri3 {
                v: [1, 8, 2],
                face_id: 4,
                surface_id: 4,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            PlcTri3 {
                v: [8, 3, 2],
                face_id: 4,
                surface_id: 4,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            // Top Z=lz (fid=5)
            PlcTri3 {
                v: [4, 5, 6],
                face_id: 5,
                surface_id: 5,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
            PlcTri3 {
                v: [4, 6, 7],
                face_id: 5,
                surface_id: 5,
                region_pos: None,
                region_neg: Some(0),
                is_sheet: false,
            },
        ];
        // Clean bottom tris to non-overlapping partition: [0, 8, 1], [8, 2, 1], [8, 3, 2]
        let mut tris = tris;
        tris.retain(|t| !(t.face_id == 4 && t.v == [0, 3, 8]));
        tris.push(PlcTri3 {
            v: [8, 2, 1],
            face_id: 4,
            surface_id: 4,
            region_pos: None,
            region_neg: Some(0),
            is_sheet: false,
        });
        tris.retain(|t| !(t.face_id == 4 && t.v == [1, 8, 2]));
        let _ = &mut verts;
        let plc_obl = PlcInput3 {
            verts,
            tris,
            creases: Vec::new(),
            corners: Vec::new(),
            region_sizes: BTreeMap::new(),
            face_sizes: BTreeMap::new(),
            region_seeds: Vec::new(),
            periodic_pairs: vec![
                PeriodicFacePair3 {
                    faces_a: vec![0],
                    faces_b: vec![1],
                    translation: [lx, 0.0, 0.0],
                },
                PeriodicFacePair3 {
                    faces_a: vec![2],
                    faces_b: vec![3],
                    translation: [sx, sy, 0.0],
                },
            ],
            box_sizes: Vec::new(),
        };
        let out_obl = tetrahedralize_plc(
            &plc_obl,
            &Cdt3dOptions {
                max_edge_len: Some(0.35),
                ..Default::default()
            },
        )
        .expect("oblique 2D periodic PLC CDT");
        let _ = out_obl.to_simplex_mesh().expect("valid SimplexMesh");
        verify_periodic_cdt3d_face_congruence(&out_obl, &[0], &[1], [lx, 0.0, 0.0]);
        verify_periodic_cdt3d_face_congruence(&out_obl, &[2], &[3], [sx, sy, 0.0]);

        // 2. 3D Bravais cube (8-way corner orbits) with deliberately flipped diagonals on ALL 3 pairs
        let mut plc_3d = PlcInput3::default();
        add_box_plc(
            &mut plc_3d,
            [0.0, 0.0, 0.0],
            [1.0, 1.0, 1.0],
            0,
            Some(0),
            None,
        );
        // Flip diagonal on +Z (face_id 1), +Y (face_id 3), +X (face_id 5) relative to base add_box_plc
        for pair_idx in [1u32, 3, 5] {
            let idxs: Vec<usize> = plc_3d
                .tris
                .iter()
                .enumerate()
                .filter_map(|(i, t)| (t.face_id == pair_idx).then_some(i))
                .collect();
            let a = plc_3d.tris[idxs[0]].v;
            let b = plc_3d.tris[idxs[1]].v;
            plc_3d.tris[idxs[0]].v = [a[1], a[2], b[2]];
            plc_3d.tris[idxs[1]].v = [a[0], a[1], b[2]];
        }
        plc_3d.periodic_pairs = vec![
            PeriodicFacePair3 {
                faces_a: vec![4],
                faces_b: vec![5],
                translation: [1.0, 0.0, 0.0],
            },
            PeriodicFacePair3 {
                faces_a: vec![2],
                faces_b: vec![3],
                translation: [0.0, 1.0, 0.0],
            },
            PeriodicFacePair3 {
                faces_a: vec![0],
                faces_b: vec![1],
                translation: [0.0, 0.0, 1.0],
            },
        ];
        let out_3d = tetrahedralize_plc(
            &plc_3d,
            &Cdt3dOptions {
                max_edge_len: Some(0.32),
                ..Default::default()
            },
        )
        .expect("3D Bravais periodic PLC CDT");
        let _ = out_3d.to_simplex_mesh().expect("valid SimplexMesh");
        verify_periodic_cdt3d_face_congruence(&out_3d, &[4], &[5], [1.0, 0.0, 0.0]);
        verify_periodic_cdt3d_face_congruence(&out_3d, &[2], &[3], [0.0, 1.0, 0.0]);
        verify_periodic_cdt3d_face_congruence(&out_3d, &[0], &[1], [0.0, 0.0, 1.0]);
    }
}
