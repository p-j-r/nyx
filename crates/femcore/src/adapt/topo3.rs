//! Working mesh for 3D adaptation: tetrahedra, per-vertex metrics, and the classification of vertices that tells the operators what must
//! be preserved (the 3D counterpart of `topo`).
//!
//! *Surface faces* are the faces of one tetrahedron (the boundary) and the faces between tetrahedra of different labels (material
//! interfaces). Their *signature* (`Sig`) is the label of the boundary facet, or the pair of cell labels. Surface faces of one signature
//! that are connected through edges where the surface does not fold form a *patch*. A surface edge is a *crease* when the surface folds
//! there (the outward normals of its two faces differ by more than `crease_angle_deg`), when the two faces have different signatures, or
//! when the edge does not have exactly two surface faces (three materials meeting). Connected runs of creases of one signature form
//! *curves*. A vertex is
//!
//! * `Interior`: no surface face;
//! * `Surface(p)`: on patch `p` with no crease edge, free to slide over it;
//! * `Crease(c)`: exactly two crease edges of the same signature that are nearly collinear (deflection below `corner_angle_deg`), free to
//!   slide along curve `c`;
//! * `Corner`: anything else; it never moves and is never removed.
//!
//! Everything comes from the labels and the shape of the input mesh, so boundaries, interfaces, creases and corners are preserved
//! without any geometry beyond the mesh itself; `geom3` adds exact projectors for smooth surfaces.

use super::field::MetricField;
use super::metric::Sym;
use super::ops3::LocalTopo3;
use super::topo::{ekey, Edge, FxMap, Sig};
use crate::adapt::work::SimplexMesh;
use std::collections::{BTreeMap, BTreeSet, HashMap};

impl PartialOrd for Sig {
    #[inline]
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Sig {
    #[inline]
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        #[inline]
        fn rank(s: &Sig) -> (u8, i32, i32) {
            match *s {
                Sig::Bnd(l) => (0, l, 0),
                Sig::Iface(a, b) => (1, a, b),
                Sig::Sheet(l) => (2, l, 0),
            }
        }
        rank(self).cmp(&rank(other))
    }
}

/// Sorted vertex triple.
pub type Face = [u32; 3];

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum VClass3 {
    Interior,
    Surface(u32),
    Crease(u32),
    Corner,
}

/// A connected piece of surface of one signature.
#[derive(Clone, Copy, Debug)]
pub struct PatchInfo {
    pub sig: Sig,
    pub frozen: bool,
    /// Reference normal for two-sided `Sig::Sheet` patches so orientation is preserved in `to_mesh`.
    pub normal: Option<[f64; 3]>,
    /// Logical CAD/PLC face ID preserved across `Work3` edits when ingested via [`Work3::from_tagged_mesh`].
    pub face_id: Option<i32>,
}

/// A connected run of crease edges.
#[derive(Clone, Debug)]
pub struct CurveInfo {
    /// signatures of the surface faces along the curve, sorted
    pub sigs: Vec<Sig>,
    pub frozen: bool,
    /// Logical CAD/PLC crease ID preserved across `Work3` edits when ingested via [`Work3::from_tagged_mesh`].
    pub crease_id: Option<u32>,
}

/// Tag metadata for a surface triangle (outer boundary, material interface, or two-sided interior sheet).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TaggedFace3 {
    /// Logical CAD face / boundary / interface / sheet label ID.
    pub face_id: i32,
    /// True when this triangle is a two-sided interior conductive/thin sheet (`Sig::Sheet`).
    pub is_sheet: bool,
    /// Optional oriented vertex triple `[v0, v1, v2]` defining the reference normal `(v1 - v0) x (v2 - v0)`.
    pub oriented_verts: Option<[u32; 3]>,
}

/// Explicit topological tags for direct, heuristic-free ingestion and lossless extraction on [`Work3`] (`F1.1`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct TaggedTopo3 {
    /// Map from sorted face key [`fkey`] to its logical face ID, sheet flag, and optional vertex orientation.
    pub face_tags: BTreeMap<Face, TaggedFace3>,
    /// Map from sorted edge key [`ekey`] to its logical crease curve ID.
    pub crease_edges: BTreeMap<Edge, u32>,
    /// Sorted vertex indices pinned as topological corners (`VClass3::Corner`).
    pub corner_verts: Vec<u32>,
    /// Logical face IDs whose patches (and bounding curves) are frozen during adaptation.
    pub frozen_face_ids: Vec<i32>,
}

impl TaggedTopo3 {
    /// Registers a tagged surface triangle with oriented vertices `verts`.
    pub fn insert_face(&mut self, verts: [u32; 3], face_id: i32, is_sheet: bool) {
        self.face_tags.insert(
            fkey(verts[0], verts[1], verts[2]),
            TaggedFace3 {
                face_id,
                is_sheet,
                oriented_verts: Some(verts),
            },
        );
    }

    /// Registers a tagged crease edge `(a, b)` with logical `crease_id`.
    pub fn insert_crease(&mut self, a: u32, b: u32, crease_id: u32) {
        self.crease_edges.insert(ekey(a, b), crease_id);
    }

    /// Marks vertex `v` as a pinned topological corner (`VClass3::Corner`).
    pub fn insert_corner(&mut self, v: u32) {
        if let Err(pos) = self.corner_verts.binary_search(&v) {
            self.corner_verts.insert(pos, v);
        }
    }

    /// Sorted, deduplicated `face_id`s of all two-sided interior sheet faces (`is_sheet == true`).
    pub fn sheet_labels(&self) -> Vec<i32> {
        let mut out: Vec<i32> = self
            .face_tags
            .values()
            .filter(|t| t.is_sheet && t.face_id != i32::MIN)
            .map(|t| t.face_id)
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Returns all labelled facets `(oriented_verts, face_id, is_sheet)` in deterministic sorted-face order.
    pub fn all_labelled_facets(&self) -> Vec<([u32; 3], i32, bool)> {
        self.face_tags
            .iter()
            .filter(|(_, t)| t.face_id != i32::MIN)
            .map(|(k, t)| (t.oriented_verts.unwrap_or(*k), t.face_id, t.is_sheet))
            .collect()
    }
}

/// Options for building the classification.
#[derive(Clone, Debug)]
pub struct TopoOptions3 {
    /// A surface edge whose two faces turn by more than this many degrees is a crease.
    pub crease_angle_deg: f64,
    /// A vertex whose two crease edges turn by more than this many degrees is a corner.
    pub corner_angle_deg: f64,
    /// Boundary-facet labels whose patches (and the curves around them) are frozen.
    pub frozen_labels: Vec<i32>,
    /// Vertices that are corners whatever their neighbours look like.
    pub fixed_vertices: Vec<u32>,
    /// Facet labels of two-sided interior conductive sheets (`Sig::Sheet`) preserved across adaptation.
    pub interior_sheet_labels: Vec<i32>,
}

impl Default for TopoOptions3 {
    fn default() -> Self {
        TopoOptions3 {
            crease_angle_deg: 40.0,
            corner_angle_deg: 40.0,
            frozen_labels: Vec::new(),
            fixed_vertices: Vec::new(),
            interior_sheet_labels: Vec::new(),
        }
    }
}

#[derive(Clone, Debug)]
pub struct Work3 {
    pub pts: Vec<[f64; 3]>,
    pub met: Vec<Sym<3>>,
    pub vclass: Vec<VClass3>,
    pub tets: Vec<[u32; 4]>,
    pub tlabel: Vec<i32>,
    pub talive: Vec<bool>,
    pub patches: Vec<PatchInfo>,
    pub curves: Vec<CurveInfo>,
    /// Surface face to its patch.
    pub patch_of: FxMap<Face, u32>,
    /// Crease edge to its curve.
    pub curve_of: FxMap<Edge, u32>,
    /// Optional incrementally maintained local vertex/edge incidence (`F1.4`).
    pub(crate) topo_cache: Option<LocalTopo3>,
}

pub fn fkey(a: u32, b: u32, c: u32) -> Face {
    let mut f = [a, b, c];
    f.sort_unstable();
    f
}

pub fn tet_volume(p: &[[f64; 3]], t: &[u32; 4]) -> f64 {
    let (a, b, c, d) = (
        p[t[0] as usize],
        p[t[1] as usize],
        p[t[2] as usize],
        p[t[3] as usize],
    );
    let (u, v, w) = (
        [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
        [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
        [d[0] - a[0], d[1] - a[1], d[2] - a[2]],
    );
    (u[0] * (v[1] * w[2] - v[2] * w[1]) - u[1] * (v[0] * w[2] - v[2] * w[0])
        + u[2] * (v[0] * w[1] - v[1] * w[0]))
        / 6.0
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn unit(a: [f64; 3]) -> [f64; 3] {
    let n = dot(a, a).sqrt();
    if n > 1e-300 {
        [a[0] / n, a[1] / n, a[2] / n]
    } else {
        [0.0, 0.0, 1.0]
    }
}

/// The four faces of a tetrahedron, each with the opposite vertex.
pub fn tet_faces(t: &[u32; 4]) -> [(Face, u32); 4] {
    [
        (fkey(t[1], t[2], t[3]), t[0]),
        (fkey(t[0], t[2], t[3]), t[1]),
        (fkey(t[0], t[1], t[3]), t[2]),
        (fkey(t[0], t[1], t[2]), t[3]),
    ]
}

/// One surface face found while classifying: its vertices, signature and unit normal pointing out of the lower-labelled side (out of
/// the domain on a boundary).
struct SFace {
    key: Face,
    sig: Sig,
    face_id: i32,
    n: [f64; 3],
}

fn find_root(p: &mut [usize], mut x: usize) -> usize {
    while p[x] != x {
        p[x] = p[p[x]];
        x = p[x];
    }
    x
}

impl Work3 {
    /// Build from a mesh; the vertex metrics are `field` evaluated at the vertices.
    pub fn from_mesh(
        mesh: &SimplexMesh<3>,
        field: &dyn MetricField<3>,
        opt: &TopoOptions3,
    ) -> Result<Work3, String> {
        mesh.check_with_sheets(&opt.interior_sheet_labels)
            .map_err(|e| format!("input mesh invalid: {e}"))?;
        let tets: Vec<[u32; 4]> = (0..mesh.n_cells())
            .map(|c| {
                [
                    mesh.cell(c)[0],
                    mesh.cell(c)[1],
                    mesh.cell(c)[2],
                    mesh.cell(c)[3],
                ]
            })
            .collect();
        let mut w = Work3 {
            pts: mesh.points.clone(),
            met: mesh.points.iter().map(|p| field.at(p)).collect(),
            vclass: vec![VClass3::Interior; mesh.n_points()],
            talive: vec![true; tets.len()],
            tlabel: mesh.cell_label.clone(),
            tets,
            patches: vec![],
            curves: vec![],
            patch_of: FxMap::default(),
            curve_of: FxMap::default(),
            topo_cache: None,
        };
        // faces with the tetrahedra on them
        let mut on_face: HashMap<Face, Vec<(usize, u32)>> = HashMap::new();
        for (t, tt) in w.tets.iter().enumerate() {
            for (f, opp) in tet_faces(tt) {
                on_face.entry(f).or_default().push((t, opp));
            }
        }
        let mut facet_info: HashMap<Face, (i32, [f64; 3])> = HashMap::new();
        for f in 0..mesh.n_facets() {
            let v = mesh.facet(f);
            let k = fkey(v[0], v[1], v[2]);
            let (pa, pb, pc) = (
                w.pts[v[0] as usize],
                w.pts[v[1] as usize],
                w.pts[v[2] as usize],
            );
            let n_oriented = unit(cross(sub(pb, pa), sub(pc, pa)));
            facet_info.insert(k, (mesh.facet_label[f], n_oriented));
        }
        // surface faces: signature and outward/sheet normal
        let mut sfaces: Vec<SFace> = vec![];
        let mut keys: Vec<&Face> = on_face.keys().collect();
        keys.sort_unstable();
        for k in keys {
            let ts = &on_face[k];
            let (sig, face_id, n) = match ts.len() {
                1 => {
                    let lab = facet_info.get(k).map_or(i32::MIN, |x| x.0);
                    let (a, b, c) = (
                        w.pts[k[0] as usize],
                        w.pts[k[1] as usize],
                        w.pts[k[2] as usize],
                    );
                    let mut n = unit(cross(sub(b, a), sub(c, a)));
                    if dot(n, sub(w.pts[ts[0].1 as usize], a)) > 0.0 {
                        n = [-n[0], -n[1], -n[2]];
                    }
                    (Sig::Bnd(lab), lab, n)
                }
                2 => {
                    if let Some(&(lab, n_sheet)) = facet_info
                        .get(k)
                        .filter(|&&(l, _)| opt.interior_sheet_labels.contains(&l))
                    {
                        (Sig::Sheet(lab), lab, n_sheet)
                    } else {
                        let (l0, l1) = (w.tlabel[ts[0].0], w.tlabel[ts[1].0]);
                        if l0 == l1 {
                            continue;
                        }
                        // the normal points out of the lower-labelled side
                        let owner_opp = if l0 < l1 { ts[0].1 } else { ts[1].1 };
                        let (a, b, c) = (
                            w.pts[k[0] as usize],
                            w.pts[k[1] as usize],
                            w.pts[k[2] as usize],
                        );
                        let mut n = unit(cross(sub(b, a), sub(c, a)));
                        if dot(n, sub(w.pts[owner_opp as usize], a)) > 0.0 {
                            n = [-n[0], -n[1], -n[2]];
                        }
                        (Sig::Iface(l0.min(l1), l0.max(l1)), i32::MIN, n)
                    }
                }
                _ => return Err(format!("face {k:?} shared by {} tetrahedra", ts.len())),
            };
            sfaces.push(SFace {
                key: *k,
                sig,
                face_id,
                n,
            });
        }
        // surface edges and the faces on them
        let mut on_edge: HashMap<Edge, Vec<usize>> = HashMap::new();
        for (i, f) in sfaces.iter().enumerate() {
            for (a, b) in [
                (f.key[0], f.key[1]),
                (f.key[0], f.key[2]),
                (f.key[1], f.key[2]),
            ] {
                on_edge.entry(ekey(a, b)).or_default().push(i);
            }
        }
        let cos_crease = opt.crease_angle_deg.to_radians().cos();
        let mut crease_sigs: HashMap<Edge, Vec<Sig>> = HashMap::new();
        let mut eks: Vec<&Edge> = on_edge.keys().collect();
        eks.sort_unstable();
        for e in &eks {
            let fs = &on_edge[*e];
            let fold = fs.len() != 2
                || sfaces[fs[0]].sig != sfaces[fs[1]].sig
                || dot(sfaces[fs[0]].n, sfaces[fs[1]].n) < cos_crease;
            if fold {
                let mut sg: Vec<Sig> = fs.iter().map(|&i| sfaces[i].sig).collect();
                sg.sort_unstable();
                sg.dedup();
                crease_sigs.insert(**e, sg);
            }
        }
        // patches: union of the faces of one signature through non-crease edges
        let mut parent: Vec<usize> = (0..sfaces.len()).collect();
        for e in &eks {
            if !crease_sigs.contains_key(*e) {
                let fs = &on_edge[*e];
                let (a, b) = (find_root(&mut parent, fs[0]), find_root(&mut parent, fs[1]));
                if a != b {
                    parent[a.max(b)] = a.min(b);
                }
            }
        }
        let mut patch_id: HashMap<usize, u32> = HashMap::new();
        for i in 0..sfaces.len() {
            let r = find_root(&mut parent, i);
            let id = *patch_id.entry(r).or_insert_with(|| {
                let sig = sfaces[r].sig;
                let frozen =
                    matches!(sig, Sig::Bnd(l) | Sig::Sheet(l) if opt.frozen_labels.contains(&l));
                let normal = matches!(sig, Sig::Sheet(_)).then_some(sfaces[r].n);
                let face_id = (sfaces[r].face_id != i32::MIN).then_some(sfaces[r].face_id);
                w.patches.push(PatchInfo {
                    sig,
                    frozen,
                    normal,
                    face_id,
                });
                (w.patches.len() - 1) as u32
            });
            w.patch_of.insert(sfaces[i].key, id);
        }
        // vertex classification
        let mut vfaces: Vec<Vec<usize>> = vec![vec![]; w.pts.len()];
        for (i, f) in sfaces.iter().enumerate() {
            for &v in &f.key {
                vfaces[v as usize].push(i);
            }
        }
        let mut vcrease: Vec<Vec<Edge>> = vec![vec![]; w.pts.len()];
        let mut ces: Vec<&Edge> = crease_sigs.keys().collect();
        ces.sort_unstable();
        for e in ces {
            vcrease[e[0] as usize].push(*e);
            vcrease[e[1] as usize].push(*e);
        }
        let cos_corner = opt.corner_angle_deg.to_radians().cos();
        let mut fixed = vec![false; w.pts.len()];
        for &v in &opt.fixed_vertices {
            if let Some(f) = fixed.get_mut(v as usize) {
                *f = true;
            }
        }
        for v in 0..w.pts.len() {
            let es = &vcrease[v];
            w.vclass[v] = if vfaces[v].is_empty() {
                VClass3::Interior
            } else if fixed[v] {
                VClass3::Corner
            } else if es.is_empty() {
                let p0 = w.patch_of[&sfaces[vfaces[v][0]].key];
                if vfaces[v]
                    .iter()
                    .all(|&fi| w.patch_of[&sfaces[fi].key] == p0)
                {
                    VClass3::Surface(p0)
                } else {
                    VClass3::Corner
                }
            } else if es.len() == 2 && crease_sigs[&es[0]] == crease_sigs[&es[1]] {
                let other = |e: &Edge| if e[0] as usize == v { e[1] } else { e[0] } as usize;
                let (a, b) = (other(&es[0]), other(&es[1]));
                let (d1, d2) = (unit(sub(w.pts[v], w.pts[a])), unit(sub(w.pts[b], w.pts[v])));
                if dot(d1, d2) >= cos_corner {
                    VClass3::Crease(0)
                } else {
                    VClass3::Corner
                }
            } else {
                VClass3::Corner
            };
        }
        // curves: connected runs of crease edges through Crease vertices
        let mut cons: Vec<Edge> = crease_sigs.keys().copied().collect();
        cons.sort_unstable();
        for &e in &cons {
            if w.curve_of.contains_key(&e) {
                continue;
            }
            let id = w.curves.len() as u32;
            let sigs = crease_sigs[&e].clone();
            let frozen = sigs
                .iter()
                .any(|s| matches!(s, Sig::Bnd(l) | Sig::Sheet(l) if opt.frozen_labels.contains(l)));
            w.curves.push(CurveInfo {
                sigs,
                frozen,
                crease_id: None,
            });
            let mut stack = vec![e];
            w.curve_of.insert(e, id);
            while let Some(cur) = stack.pop() {
                for &end in &cur {
                    if matches!(w.vclass[end as usize], VClass3::Crease(_)) {
                        w.vclass[end as usize] = VClass3::Crease(id);
                        for &n in &vcrease[end as usize] {
                            if let std::collections::hash_map::Entry::Vacant(x) =
                                w.curve_of.entry(n)
                            {
                                x.insert(id);
                                stack.push(n);
                            }
                        }
                    }
                }
            }
        }
        Ok(w)
    }

    /// Build directly from explicit CAD/PLC face, crease, and corner tags (`F1.1`), bypassing dihedral-angle heuristics and preserving
    /// boundary, interface, and interior sheet face IDs across local adaptation edits.
    pub fn from_tagged_mesh(
        mesh: &SimplexMesh<3>,
        field: &dyn MetricField<3>,
        tags: &TaggedTopo3,
    ) -> Result<Work3, String> {
        let np = mesh.n_points() as u32;
        if mesh.cells.len() != mesh.n_cells() * 4 {
            return Err("cell array length does not match labels".into());
        }
        if mesh.facets.len() != mesh.n_facets() * 3 {
            return Err("facet array length does not match labels".into());
        }
        for (i, p) in mesh.points.iter().enumerate() {
            if !p.iter().all(|x| x.is_finite()) {
                return Err(format!("point {i} has non-finite coordinate"));
            }
        }
        let mut tets = Vec::with_capacity(mesh.n_cells());
        for c in 0..mesh.n_cells() {
            let vs = mesh.cell(c);
            for (i, &v) in vs.iter().enumerate() {
                if v >= np {
                    return Err(format!("cell {c}: vertex {v} out of range"));
                }
                if vs[..i].contains(&v) {
                    return Err(format!("cell {c}: repeated vertex {v}"));
                }
            }
            let tt = [vs[0], vs[1], vs[2], vs[3]];
            if !(tet_volume(&mesh.points, &tt) > 0.0) {
                return Err(format!("cell {c}: non-positive measure"));
            }
            tets.push(tt);
        }
        let mut w = Work3 {
            pts: mesh.points.clone(),
            met: mesh.points.iter().map(|p| field.at(p)).collect(),
            vclass: vec![VClass3::Interior; mesh.n_points()],
            talive: vec![true; tets.len()],
            tlabel: mesh.cell_label.clone(),
            tets,
            patches: Vec::new(),
            curves: Vec::new(),
            patch_of: FxMap::default(),
            curve_of: FxMap::default(),
            topo_cache: None,
        };
        let mut on_face: BTreeMap<Face, Vec<(usize, u32)>> = BTreeMap::new();
        for (t, tt) in w.tets.iter().enumerate() {
            for (f, opp) in tet_faces(tt) {
                on_face.entry(f).or_default().push((t, opp));
            }
        }
        let mut facet_info: BTreeMap<Face, (i32, [f64; 3])> = BTreeMap::new();
        for f in 0..mesh.n_facets() {
            let v = mesh.facet(f);
            for (i, &u) in v.iter().enumerate() {
                if u >= np {
                    return Err(format!("facet {f}: vertex {u} out of range"));
                }
                if v[..i].contains(&u) {
                    return Err(format!("facet {f}: repeated vertex {u}"));
                }
            }
            let k = fkey(v[0], v[1], v[2]);
            if !on_face.contains_key(&k) {
                return Err(format!("labelled facet {f} not in any cell"));
            }
            let n_oriented = unit(cross(
                sub(w.pts[v[1] as usize], w.pts[v[0] as usize]),
                sub(w.pts[v[2] as usize], w.pts[v[0] as usize]),
            ));
            facet_info.insert(k, (mesh.facet_label[f], n_oriented));
        }
        for f in tags.face_tags.keys() {
            if !on_face.contains_key(f) {
                return Err(format!("tagged face {f:?} not in any cell"));
            }
        }
        for &v in &tags.corner_verts {
            if v >= np {
                return Err(format!("corner vertex {v} out of range"));
            }
        }
        let mut sfaces: Vec<SFace> = Vec::new();
        for (k, ts) in &on_face {
            let (sig, face_id, n) = match ts.len() {
                1 => {
                    if tags.face_tags.get(k).is_some_and(|tf| tf.is_sheet) {
                        return Err(format!(
                            "sheet face {k:?} lies on outer boundary (shared by 1 tet)"
                        ));
                    }
                    let lab = tags
                        .face_tags
                        .get(k)
                        .map(|t| t.face_id)
                        .or_else(|| facet_info.get(k).map(|x| x.0))
                        .unwrap_or(i32::MIN);
                    let (a, b, c) = (
                        w.pts[k[0] as usize],
                        w.pts[k[1] as usize],
                        w.pts[k[2] as usize],
                    );
                    let mut n = unit(cross(sub(b, a), sub(c, a)));
                    if dot(n, sub(w.pts[ts[0].1 as usize], a)) > 0.0 {
                        n = [-n[0], -n[1], -n[2]];
                    }
                    (Sig::Bnd(lab), lab, n)
                }
                2 => {
                    let s0 = tet_volume(&w.pts, &[k[0], k[1], k[2], ts[0].1]);
                    let s1 = tet_volume(&w.pts, &[k[0], k[1], k[2], ts[1].1]);
                    if s0 == 0.0 || s1 == 0.0 || (s0 > 0.0) == (s1 > 0.0) {
                        return Err(format!(
                            "tetrahedra {} and {} overlap across face {k:?}",
                            ts[0].0, ts[1].0
                        ));
                    }
                    if let Some(tf) = tags.face_tags.get(k).filter(|t| t.is_sheet) {
                        let n_sheet = if let Some(ov) = tf.oriented_verts {
                            if fkey(ov[0], ov[1], ov[2]) != *k {
                                return Err(format!(
                                    "sheet face {k:?} oriented_verts {ov:?} mismatch"
                                ));
                            }
                            unit(cross(
                                sub(w.pts[ov[1] as usize], w.pts[ov[0] as usize]),
                                sub(w.pts[ov[2] as usize], w.pts[ov[0] as usize]),
                            ))
                        } else if let Some(&(_, nf)) = facet_info.get(k) {
                            nf
                        } else {
                            let (a, b, c) = (
                                w.pts[k[0] as usize],
                                w.pts[k[1] as usize],
                                w.pts[k[2] as usize],
                            );
                            let mut n = unit(cross(sub(b, a), sub(c, a)));
                            if dot(n, sub(w.pts[ts[0].1 as usize], a)) > 0.0 {
                                n = [-n[0], -n[1], -n[2]];
                            }
                            n
                        };
                        (Sig::Sheet(tf.face_id), tf.face_id, n_sheet)
                    } else {
                        let (l0, l1) = (w.tlabel[ts[0].0], w.tlabel[ts[1].0]);
                        if l0 == l1 {
                            if tags.face_tags.contains_key(k) {
                                return Err(format!("non-sheet tagged face {k:?} separates identical cell labels {l0}"));
                            }
                            continue;
                        }
                        let lab = tags
                            .face_tags
                            .get(k)
                            .map(|t| t.face_id)
                            .or_else(|| facet_info.get(k).map(|x| x.0))
                            .unwrap_or(i32::MIN);
                        let owner_opp = if l0 < l1 { ts[0].1 } else { ts[1].1 };
                        let (a, b, c) = (
                            w.pts[k[0] as usize],
                            w.pts[k[1] as usize],
                            w.pts[k[2] as usize],
                        );
                        let mut n = unit(cross(sub(b, a), sub(c, a)));
                        if dot(n, sub(w.pts[owner_opp as usize], a)) > 0.0 {
                            n = [-n[0], -n[1], -n[2]];
                        }
                        (Sig::Iface(l0.min(l1), l0.max(l1)), lab, n)
                    }
                }
                _ => return Err(format!("face {k:?} shared by {} tetrahedra", ts.len())),
            };
            sfaces.push(SFace {
                key: *k,
                sig,
                face_id,
                n,
            });
        }

        let mut on_edge: BTreeMap<Edge, Vec<usize>> = BTreeMap::new();
        for (i, f) in sfaces.iter().enumerate() {
            for (a, b) in [
                (f.key[0], f.key[1]),
                (f.key[0], f.key[2]),
                (f.key[1], f.key[2]),
            ] {
                on_edge.entry(ekey(a, b)).or_default().push(i);
            }
        }
        for e in tags.crease_edges.keys() {
            if !on_edge.contains_key(e) {
                return Err(format!(
                    "tagged crease edge {e:?} does not lie on any surface face"
                ));
            }
        }
        type CreaseMeta = (Vec<Sig>, Vec<(Sig, i32)>);
        let mut crease_meta: BTreeMap<Edge, CreaseMeta> = BTreeMap::new();
        for (e, fs) in &on_edge {
            let sheet_flip = fs.len() == 2
                && matches!(sfaces[fs[0]].sig, Sig::Sheet(_))
                && dot(sfaces[fs[0]].n, sfaces[fs[1]].n) <= 0.0;
            let is_crease = tags.crease_edges.contains_key(e)
                || fs.len() != 2
                || sfaces[fs[0]].sig != sfaces[fs[1]].sig
                || sfaces[fs[0]].face_id != sfaces[fs[1]].face_id
                || sheet_flip;
            if is_crease {
                let mut sg: Vec<Sig> = fs.iter().map(|&i| sfaces[i].sig).collect();
                sg.sort_unstable();
                sg.dedup();
                let mut fp: Vec<(Sig, i32)> = fs
                    .iter()
                    .map(|&i| (sfaces[i].sig, sfaces[i].face_id))
                    .collect();
                fp.sort_unstable();
                fp.dedup();
                crease_meta.insert(*e, (sg, fp));
            }
        }

        let mut parent: Vec<usize> = (0..sfaces.len()).collect();
        for (e, fs) in &on_edge {
            if !crease_meta.contains_key(e) {
                let (a, b) = (find_root(&mut parent, fs[0]), find_root(&mut parent, fs[1]));
                if a != b {
                    parent[a.max(b)] = a.min(b);
                }
            }
        }
        let mut patch_id: BTreeMap<usize, u32> = BTreeMap::new();
        for i in 0..sfaces.len() {
            let r = find_root(&mut parent, i);
            let id = *patch_id.entry(r).or_insert_with(|| {
                let sig = sfaces[r].sig;
                let fid = sfaces[r].face_id;
                let frozen = fid != i32::MIN && tags.frozen_face_ids.contains(&fid);
                let normal = matches!(sig, Sig::Sheet(_)).then_some(sfaces[r].n);
                let face_id = (fid != i32::MIN).then_some(fid);
                w.patches.push(PatchInfo {
                    sig,
                    frozen,
                    normal,
                    face_id,
                });
                (w.patches.len() - 1) as u32
            });
            w.patch_of.insert(sfaces[i].key, id);
        }

        let mut vfaces: Vec<Vec<usize>> = vec![Vec::new(); w.pts.len()];
        for (i, f) in sfaces.iter().enumerate() {
            for &v in &f.key {
                vfaces[v as usize].push(i);
            }
        }
        let mut vcrease: Vec<Vec<Edge>> = vec![Vec::new(); w.pts.len()];
        for &e in crease_meta.keys() {
            vcrease[e[0] as usize].push(e);
            vcrease[e[1] as usize].push(e);
        }
        let mut fixed = vec![false; w.pts.len()];
        for &v in &tags.corner_verts {
            fixed[v as usize] = true;
        }
        for v in 0..w.pts.len() {
            let es = &vcrease[v];
            w.vclass[v] = if vfaces[v].is_empty() {
                VClass3::Interior
            } else if fixed[v] {
                VClass3::Corner
            } else if es.is_empty() {
                let p0 = w.patch_of[&sfaces[vfaces[v][0]].key];
                if vfaces[v]
                    .iter()
                    .all(|&fi| w.patch_of[&sfaces[fi].key] == p0)
                {
                    VClass3::Surface(p0)
                } else {
                    VClass3::Corner
                }
            } else if es.len() == 2 {
                let (c0, c1) = (
                    tags.crease_edges.get(&es[0]).copied(),
                    tags.crease_edges.get(&es[1]).copied(),
                );
                let same_curve = match (c0, c1) {
                    (Some(id0), Some(id1)) => id0 == id1,
                    (None, None) => crease_meta[&es[0]].1 == crease_meta[&es[1]].1,
                    _ => false,
                };
                if same_curve {
                    VClass3::Crease(0)
                } else {
                    VClass3::Corner
                }
            } else {
                VClass3::Corner
            };
        }

        for (&e, (sigs, fp)) in &crease_meta {
            if w.curve_of.contains_key(&e) {
                continue;
            }
            let id = w.curves.len() as u32;
            let explicit_cid = tags.crease_edges.get(&e).copied();
            let frozen = fp
                .iter()
                .any(|&(_, fid)| fid != i32::MIN && tags.frozen_face_ids.contains(&fid));
            w.curves.push(CurveInfo {
                sigs: sigs.clone(),
                frozen,
                crease_id: explicit_cid,
            });
            let mut stack = vec![e];
            w.curve_of.insert(e, id);
            while let Some(cur) = stack.pop() {
                for &end in &cur {
                    if matches!(w.vclass[end as usize], VClass3::Crease(_)) {
                        w.vclass[end as usize] = VClass3::Crease(id);
                        for &n in &vcrease[end as usize] {
                            let n_cid = tags.crease_edges.get(&n).copied();
                            let compat = match (explicit_cid, n_cid) {
                                (Some(a), Some(b)) => a == b,
                                (None, None) => &crease_meta[&n].1 == fp,
                                _ => false,
                            };
                            if !compat {
                                continue;
                            }
                            if let std::collections::hash_map::Entry::Vacant(x) =
                                w.curve_of.entry(n)
                            {
                                x.insert(id);
                                stack.push(n);
                            }
                        }
                    }
                }
            }
        }
        w.check()?;
        Ok(w)
    }

    /// Drops the dead tetrahedra from the arrays. Operators append the tetrahedra they make and only mark the old ones dead, so without
    /// this every pass would walk an array several times the size of the mesh. Only the order of the surviving tetrahedra is kept, which is
    /// all the passes depend on.
    pub fn compact_tets(&mut self) {
        if self.talive.iter().all(|&a| a) {
            return;
        }
        let mut remap = if self.topo_cache.is_some() {
            vec![u32::MAX; self.tets.len()]
        } else {
            Vec::new()
        };
        let mut k = 0;
        for t in 0..self.tets.len() {
            if self.talive[t] {
                if !remap.is_empty() {
                    remap[t] = k as u32;
                }
                self.tets[k] = self.tets[t];
                self.tlabel[k] = self.tlabel[t];
                k += 1;
            }
        }
        self.tets.truncate(k);
        self.tlabel.truncate(k);
        self.talive.clear();
        self.talive.resize(k, true);
        if let Some(topo) = &mut self.topo_cache {
            topo.remap_compacted(&remap, k);
        }
    }

    pub fn n_alive(&self) -> usize {
        self.talive.iter().filter(|&&a| a).count()
    }

    /// Internal consistency: positive volumes, manifold faces, every surface face registered in a patch and vice versa, vertex classes
    /// agree with their crease edges.
    pub fn check(&self) -> Result<(), String> {
        let mut on_face: HashMap<Face, Vec<usize>> = HashMap::new();
        for (t, tt) in self.tets.iter().enumerate() {
            if !self.talive[t] {
                continue;
            }
            if !(tet_volume(&self.pts, tt) > 0.0) {
                return Err(format!("tetrahedron {t} has non-positive volume"));
            }
            for (f, _) in tet_faces(tt) {
                on_face.entry(f).or_default().push(t);
            }
        }
        let mut v_face_count = vec![0u32; self.pts.len()];
        for (f, ts) in &on_face {
            for &u in f {
                v_face_count[u as usize] += 1;
            }
            if ts.len() > 2 {
                return Err(format!("face {f:?} shared by {} tetrahedra", ts.len()));
            }
            // the two tetrahedra of an interior face lie on opposite sides of it (otherwise they overlap)
            if ts.len() == 2 {
                let opp = |t: usize| *self.tets[t].iter().find(|x| !f.contains(x)).unwrap();
                let side = |t: usize| tet_volume(&self.pts, &[f[0], f[1], f[2], opp(t)]);
                let (s0, s1) = (side(ts[0]), side(ts[1]));
                if s0 == 0.0 || s1 == 0.0 || (s0 > 0.0) == (s1 > 0.0) {
                    return Err(format!(
                        "tetrahedra {} and {} overlap across face {f:?}",
                        ts[0], ts[1]
                    ));
                }
            }
            let must_be_surface = ts.len() == 1 || self.tlabel[ts[0]] != self.tlabel[ts[1]];
            match self.patch_of.get(f) {
                Some(&p) => {
                    let sig = self.patches[p as usize].sig;
                    let ok = match sig {
                        Sig::Bnd(_) => ts.len() == 1,
                        Sig::Iface(_, _) => {
                            ts.len() == 2 && self.tlabel[ts[0]] != self.tlabel[ts[1]]
                        }
                        Sig::Sheet(_) => ts.len() == 2,
                    };
                    if !ok {
                        return Err(format!(
                            "face {f:?}: patch sig {sig:?} inconsistent with {} tets",
                            ts.len()
                        ));
                    }
                }
                None if must_be_surface => {
                    return Err(format!("face {f:?}: surface=true but patch entry false"));
                }
                None => {}
            }
        }
        for f in self.patch_of.keys() {
            if !on_face.contains_key(f) {
                return Err(format!("patch entry for missing face {f:?}"));
            }
        }
        let mut n_crease = vec![0usize; self.pts.len()];
        for e in self.curve_of.keys() {
            n_crease[e[0] as usize] += 1;
            n_crease[e[1] as usize] += 1;
        }
        let mut on_surface = vec![false; self.pts.len()];
        for f in self.patch_of.keys() {
            for &v in f {
                on_surface[v as usize] = true;
            }
        }
        for (v, c) in self.vclass.iter().enumerate() {
            let ok = match c {
                VClass3::Interior => !on_surface[v] && n_crease[v] == 0,
                VClass3::Surface(_) => on_surface[v] && n_crease[v] == 0,
                VClass3::Crease(_) => n_crease[v] == 2,
                VClass3::Corner => on_surface[v],
            };
            if !ok && v_face_count[v] > 0 {
                return Err(format!(
                    "vertex {v}: class {c:?} but {} crease edges, on surface {}",
                    n_crease[v], on_surface[v]
                ));
            }
        }
        Ok(())
    }

    /// Compact into a simplex mesh (alive tetrahedra, used vertices in index order). Boundary and `Sig::Sheet` facets carry the patch's
    /// facet label (each emitted once); unlabelled boundary faces produce no facet. Returns the vertex metrics in the new numbering as well.
    pub fn to_mesh(&self) -> (SimplexMesh<3>, Vec<Sym<3>>) {
        let (m, mets, _) = self.to_mesh_internal(false);
        (m, mets)
    }

    /// Compact into a simplex mesh, per-vertex metrics, and a lossless [`TaggedTopo3`] (`F1.1`) preserving boundary, interface, and
    /// interior sheet face IDs, `is_sheet` flags, oriented facet vertices, crease edge IDs, and corner vertices in the compacted numbering.
    pub fn to_mesh_tagged(&self) -> (SimplexMesh<3>, Vec<Sym<3>>, TaggedTopo3) {
        let (m, mets, tags) = self.to_mesh_internal(true);
        (m, mets, tags.unwrap_or_default())
    }

    fn to_mesh_internal(
        &self,
        build_tags: bool,
    ) -> (SimplexMesh<3>, Vec<Sym<3>>, Option<TaggedTopo3>) {
        let mut used = vec![false; self.pts.len()];
        // Track up to two incident (tet_label, opposite_vertex) pairs per face in deterministic cell order.
        let mut face_owners: FxMap<Face, [(i32, u32); 2]> = FxMap::default();
        let mut face_counts: FxMap<Face, u8> = FxMap::default();
        for (t, tt) in self.tets.iter().enumerate() {
            if self.talive[t] {
                let lab = self.tlabel[t];
                for &v in tt {
                    used[v as usize] = true;
                }
                for (k, opp) in tet_faces(tt) {
                    let cnt = face_counts.entry(k).or_insert(0);
                    if *cnt == 0 {
                        face_owners.insert(k, [(lab, opp), (i32::MIN, u32::MAX)]);
                        *cnt = 1;
                    } else if *cnt == 1 {
                        if let Some(arr) = face_owners.get_mut(&k) {
                            arr[1] = (lab, opp);
                        }
                        *cnt = 2;
                    }
                }
            }
        }
        let mut new_id = vec![u32::MAX; self.pts.len()];
        let mut m = SimplexMesh::<3>::default();
        let mut mets = Vec::new();
        for v in 0..self.pts.len() {
            if used[v] {
                new_id[v] = m.points.len() as u32;
                m.points.push(self.pts[v]);
                mets.push(self.met[v]);
            }
        }
        for (t, tt) in self.tets.iter().enumerate() {
            if self.talive[t] {
                m.push_cell(
                    &[
                        new_id[tt[0] as usize],
                        new_id[tt[1] as usize],
                        new_id[tt[2] as usize],
                        new_id[tt[3] as usize],
                    ],
                    self.tlabel[t],
                );
            }
        }
        let mut faces: Vec<(&Face, &u32)> = self.patch_of.iter().collect();
        faces.sort_unstable();
        let mut seen = BTreeSet::new();
        let mut tags = build_tags.then(TaggedTopo3::default);
        for (f, &p) in faces {
            if !seen.insert(*f) {
                continue;
            }
            let Some(&owners) = face_owners.get(f) else {
                continue;
            };
            let cnt = face_counts.get(f).copied().unwrap_or(0);
            let p_info = &self.patches[p as usize];
            let mut v = [
                new_id[f[0] as usize],
                new_id[f[1] as usize],
                new_id[f[2] as usize],
            ];
            let (a, b, c) = (
                self.pts[f[0] as usize],
                self.pts[f[1] as usize],
                self.pts[f[2] as usize],
            );
            let cr = cross(sub(b, a), sub(c, a));
            match p_info.sig {
                Sig::Bnd(l) => {
                    let opp = owners[0].1;
                    if dot(cr, sub(self.pts[opp as usize], a)) > 0.0 {
                        v.swap(1, 2);
                    }
                    let fid = p_info.face_id.unwrap_or(l);
                    if l != i32::MIN {
                        m.push_facet(&v, l);
                    }
                    if let Some(tg) = &mut tags {
                        tg.face_tags.insert(
                            fkey(v[0], v[1], v[2]),
                            TaggedFace3 {
                                face_id: fid,
                                is_sheet: false,
                                oriented_verts: Some(v),
                            },
                        );
                    }
                }
                Sig::Sheet(l) => {
                    let opp = owners[0].1;
                    if let Some(n_ref) = p_info.normal {
                        if dot(cr, n_ref) < 0.0 {
                            v.swap(1, 2);
                        }
                    } else if dot(cr, sub(self.pts[opp as usize], a)) > 0.0 {
                        v.swap(1, 2);
                    }
                    let fid = p_info.face_id.unwrap_or(l);
                    if l != i32::MIN {
                        m.push_facet(&v, l);
                    }
                    if let Some(tg) = &mut tags {
                        tg.face_tags.insert(
                            fkey(v[0], v[1], v[2]),
                            TaggedFace3 {
                                face_id: fid,
                                is_sheet: true,
                                oriented_verts: Some(v),
                            },
                        );
                    }
                }
                Sig::Iface(_, _) => {
                    if let Some(tg) = &mut tags {
                        let opp = if cnt >= 2 && owners[1].0 < owners[0].0 {
                            owners[1].1
                        } else {
                            owners[0].1
                        };
                        if dot(cr, sub(self.pts[opp as usize], a)) > 0.0 {
                            v.swap(1, 2);
                        }
                        let fid = p_info.face_id.unwrap_or(i32::MIN);
                        tg.face_tags.insert(
                            fkey(v[0], v[1], v[2]),
                            TaggedFace3 {
                                face_id: fid,
                                is_sheet: false,
                                oriented_verts: Some(v),
                            },
                        );
                    }
                }
            }
        }
        if let Some(tg) = &mut tags {
            let mut next_auto = self
                .curves
                .iter()
                .filter_map(|c| c.crease_id)
                .max()
                .map_or(0, |mx| mx.saturating_add(1));
            let curve_ids: Vec<u32> = self
                .curves
                .iter()
                .map(|c| {
                    c.crease_id.unwrap_or_else(|| {
                        let id = next_auto;
                        next_auto = next_auto.saturating_add(1);
                        id
                    })
                })
                .collect();
            let mut edges: Vec<(&Edge, &u32)> = self.curve_of.iter().collect();
            edges.sort_unstable();
            for (&e, &cid) in edges {
                if used[e[0] as usize] && used[e[1] as usize] {
                    tg.crease_edges.insert(
                        ekey(new_id[e[0] as usize], new_id[e[1] as usize]),
                        curve_ids[cid as usize],
                    );
                }
            }
            for v in 0..self.pts.len() {
                if used[v] && self.vclass[v] == VClass3::Corner {
                    tg.corner_verts.push(new_id[v]);
                }
            }
            let mut frozen: Vec<i32> = self
                .patches
                .iter()
                .filter(|p| p.frozen)
                .filter_map(|p| p.face_id)
                .filter(|&fid| fid != i32::MIN)
                .collect();
            frozen.sort_unstable();
            frozen.dedup();
            tg.frozen_face_ids = frozen;
        }
        (m, mets, tags)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::adapt::field::UniformSize;
    use crate::mesh::fixtures::box_tet;

    fn count(w: &Work3) -> (usize, usize, usize, usize) {
        let mut c = (0, 0, 0, 0);
        for v in &w.vclass {
            match v {
                VClass3::Interior => c.0 += 1,
                VClass3::Surface(_) => c.1 += 1,
                VClass3::Crease(_) => c.2 += 1,
                VClass3::Corner => c.3 += 1,
            }
        }
        c
    }

    #[test]
    fn a_box_has_corners_creases_faces_and_an_interior() {
        let n = 4;
        let m = box_tet([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], [n, n, n]);
        let w = Work3::from_mesh(&m, &UniformSize(0.25), &TopoOptions3::default()).unwrap();
        w.check().unwrap();
        // 8 corners, 12 edges of n - 1 free vertices, 6 faces of (n - 1)^2, (n - 1)^3 inside
        assert_eq!(
            count(&w),
            ((n - 1).pow(3), 6 * (n - 1).pow(2), 12 * (n - 1), 8)
        );
        assert_eq!(w.patches.len(), 6);
        assert_eq!(w.curves.len(), 12);
    }

    #[test]
    fn an_interface_inside_the_box_is_a_patch_of_its_own() {
        let mut m = box_tet([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], [4, 4, 4]);
        for c in 0..m.n_cells() {
            let z: f64 = m
                .cell(c)
                .iter()
                .map(|&v| m.points[v as usize][2])
                .sum::<f64>()
                / 4.0;
            if z > 0.5 {
                m.cell_label[c] = 2;
            }
        }
        let w = Work3::from_mesh(&m, &UniformSize(0.25), &TopoOptions3::default()).unwrap();
        w.check().unwrap();
        // the plane z = 0.5 meets the four side faces in creases of a different signature than the box edges: 4 sides split in two
        let iface: Vec<_> = w
            .patches
            .iter()
            .filter(|p| matches!(p.sig, Sig::Iface(1, 2)))
            .collect();
        assert_eq!(iface.len(), 1);
        // 5 vertices per side line on the interface plane, minus the 4 corners of the square, are crease vertices
        let creases_on_plane = (0..w.pts.len())
            .filter(|&v| {
                matches!(w.vclass[v], VClass3::Crease(_)) && (w.pts[v][2] - 0.5).abs() < 1e-12
            })
            .count();
        assert_eq!(creases_on_plane, (4 * 3));
        let corners_on_plane = (0..w.pts.len())
            .filter(|&v| {
                matches!(w.vclass[v], VClass3::Corner) && (w.pts[v][2] - 0.5).abs() < 1e-12
            })
            .count();
        assert_eq!(corners_on_plane, 4);
    }

    #[test]
    fn round_trip_keeps_cells_and_labelled_facets() {
        let m = box_tet([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], [3, 3, 3]);
        let w = Work3::from_mesh(&m, &UniformSize(0.3), &TopoOptions3::default()).unwrap();
        let (back, mets) = w.to_mesh();
        back.check().unwrap();
        assert_eq!(back.n_cells(), m.n_cells());
        assert_eq!(back.n_facets(), m.n_facets());
        assert_eq!(mets.len(), back.n_points());
        assert!((back.total_measure() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn sig_ord_is_total_and_numeric() {
        let mut sigs = vec![
            Sig::Sheet(10),
            Sig::Iface(2, 10),
            Sig::Bnd(10),
            Sig::Bnd(2),
            Sig::Bnd(i32::MIN),
            Sig::Iface(1, 3),
            Sig::Iface(1, 2),
            Sig::Sheet(2),
        ];
        sigs.sort();
        assert_eq!(
            sigs,
            vec![
                Sig::Bnd(i32::MIN),
                Sig::Bnd(2),
                Sig::Bnd(10),
                Sig::Iface(1, 2),
                Sig::Iface(1, 3),
                Sig::Iface(2, 10),
                Sig::Sheet(2),
                Sig::Sheet(10),
            ]
        );
    }

    #[test]
    fn tagged_mesh_round_trip_preserves_boundary_interface_sheet_creases_and_corners() {
        use crate::adapt::geom3::FacetGeometry;
        use crate::adapt::ops3::{
            collapse_pass, flip_pass, smooth_pass, split_pass, surface_flip_pass, AdaptOptions3,
        };

        let mut m = box_tet([[0.0, 1.0], [0.0, 1.0], [0.0, 1.0]], [4, 4, 4]);
        for c in 0..m.n_cells() {
            let z: f64 = m
                .cell(c)
                .iter()
                .map(|&v| m.points[v as usize][2])
                .sum::<f64>()
                / 4.0;
            if z > 0.5 {
                m.cell_label[c] = 2;
            }
        }
        let mut tags = TaggedTopo3::default();
        for f in 0..m.n_facets() {
            let fv = m.facet(f);
            tags.insert_face([fv[0], fv[1], fv[2]], m.facet_label[f], false);
        }
        // Tag z = 0.5 dielectric interface into two distinct CAD faces (10 for x < 0.5, 11 for x > 0.5),
        // and tag an interior conductive sheet on z = 0.25 (x <= 0.5, y <= 0.5) inside region 1 as face_id = 25.
        let fc = m.facet_cells();
        for (fk, cs) in &fc {
            if cs.len() != 2 {
                continue;
            }
            let tri = [fk[0], fk[1], fk[2]];
            let (pa, pb, pc) = (
                m.points[tri[0] as usize],
                m.points[tri[1] as usize],
                m.points[tri[2] as usize],
            );
            if (pa[2] - 0.5).abs() < 1e-12
                && (pb[2] - 0.5).abs() < 1e-12
                && (pc[2] - 0.5).abs() < 1e-12
            {
                let cx = (pa[0] + pb[0] + pc[0]) / 3.0;
                let fid = if cx < 0.5 { 10 } else { 11 };
                tags.insert_face(tri, fid, false);
                for (u, v) in [(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                    if (m.points[u as usize][0] - 0.5).abs() < 1e-12
                        && (m.points[v as usize][0] - 0.5).abs() < 1e-12
                    {
                        tags.insert_crease(u, v, 77);
                    }
                }
            } else if (pa[2] - 0.25).abs() < 1e-12
                && (pb[2] - 0.25).abs() < 1e-12
                && (pc[2] - 0.25).abs() < 1e-12
                && [pa, pb, pc]
                    .iter()
                    .all(|p| p[0] <= 0.5 + 1e-12 && p[1] <= 0.5 + 1e-12)
            {
                let mut ov = tri;
                if cross(sub(pb, pa), sub(pc, pa))[2] < 0.0 {
                    ov.swap(1, 2);
                }
                tags.insert_face(ov, 25, true);
            }
        }
        // Pin box corners and sheet corners explicitly.
        for (i, p) in m.points.iter().enumerate() {
            let box_corner = p
                .iter()
                .all(|&x| x.abs() < 1e-12 || (x - 1.0).abs() < 1e-12);
            let seam_end = (p[0] - 0.5).abs() < 1e-12
                && (p[2] - 0.5).abs() < 1e-12
                && (p[1].abs() < 1e-12 || (p[1] - 1.0).abs() < 1e-12);
            if box_corner || seam_end {
                tags.insert_corner(i as u32);
            }
        }

        let field = UniformSize(0.18);
        let mut w = Work3::from_tagged_mesh(&m, &field, &tags).unwrap();
        w.check().unwrap();
        let geom = FacetGeometry::from_work(&w);
        let opt = AdaptOptions3::default();
        assert!(split_pass(&mut w, &field, &geom, &opt, false) > 0);
        w.check().unwrap();
        let _ = flip_pass(&mut w);
        let _ = collapse_pass(&mut w, &opt);
        let _ = surface_flip_pass(&mut w);
        let _ = smooth_pass(&mut w, &field, &geom, &opt);
        w.compact_tets();
        w.check().unwrap();

        let (m2, mets2, tags2) = w.to_mesh_tagged();
        m2.check_with_sheets(&tags2.sheet_labels()).unwrap();
        assert_eq!(mets2.len(), m2.n_points());
        assert_eq!(tags2.sheet_labels(), vec![25]);

        // Both interface face IDs (10 and 11), the interior sheet (25), and custom crease ID 77 survive edits.
        let mut has_10 = false;
        let mut has_11 = false;
        let mut sheet_area = 0.0;
        for tf in tags2.face_tags.values() {
            if tf.face_id == 10 {
                assert!(!tf.is_sheet);
                has_10 = true;
            } else if tf.face_id == 11 {
                assert!(!tf.is_sheet);
                has_11 = true;
            } else if tf.face_id == 25 {
                assert!(tf.is_sheet);
                let ov = tf.oriented_verts.unwrap();
                let cr = cross(
                    sub(m2.points[ov[1] as usize], m2.points[ov[0] as usize]),
                    sub(m2.points[ov[2] as usize], m2.points[ov[0] as usize]),
                );
                assert!(cr[2] > 0.0, "sheet orientation flipped: {cr:?}");
                sheet_area += 0.5 * dot(cr, cr).sqrt();
            }
        }
        assert!(has_10 && has_11);
        assert!((sheet_area - 0.25).abs() < 1e-12, "sheet area {sheet_area}");
        assert!(tags2.crease_edges.values().any(|&cid| cid == 77));
        for c in 0..8 {
            let p = [(c & 1) as f64, ((c >> 1) & 1) as f64, ((c >> 2) & 1) as f64];
            let idx = m2
                .points
                .iter()
                .position(|&q| q == p)
                .expect("box corner preserved");
            assert!(tags2.corner_verts.binary_search(&(idx as u32)).is_ok());
        }

        // Second round-trip through Work3::from_tagged_mesh -> to_mesh_tagged is lossless.
        let w2 = Work3::from_tagged_mesh(&m2, &field, &tags2).unwrap();
        w2.check().unwrap();
        let (m3, _, tags3) = w2.to_mesh_tagged();
        assert_eq!(m3.points, m2.points);
        assert_eq!(m3.cells, m2.cells);
        assert_eq!(m3.cell_label, m2.cell_label);
        assert_eq!(tags3, tags2);
    }
}
