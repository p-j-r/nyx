// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Native mixed-cell solver discretisation (`MixedDiscretisation`) built directly from `CellMesh<D>`
//! without splitting `Quad`, `Prism`, or `Hex` cells into simplices.
//!
//! Preserves exact cell and boundary-facet CSR arrays alongside deterministic sorted unique edges,
//! triangular faces (`D_3` permutations), quadrilateral faces (`D_4` dihedral symmetries), curved
//! mid-edge and quad-face center geometry nodes in both 2D and 3D, and conformity verification.

use crate::mesh::cells::{canonical_quad_face, CellMesh, CellType, HighOrderGeom};
use crate::mesh::SimplexMesh;
use std::collections::{BTreeMap, BTreeSet, HashMap};

/// Boundary or interior sheet facet shapes supported in mixed meshes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum FacetType {
    /// 2-node line segment (boundary or interior interface in 2D).
    Edge2,
    /// 3-node triangle facet (boundary or interior sheet in 3D).
    Tri3,
    /// 4-node quadrilateral facet in cyclic order (boundary or interior sheet in 3D).
    Quad4,
}

impl FacetType {
    /// Number of corner vertices of the facet.
    pub fn nv(self) -> usize {
        match self {
            FacetType::Edge2 => 2,
            FacetType::Tri3 => 3,
            FacetType::Quad4 => 4,
        }
    }

    /// Ambient mesh dimension in which this facet serves as a codimension-1 facet (`2` or `3`).
    pub fn mesh_dim(self) -> usize {
        match self {
            FacetType::Edge2 => 2,
            FacetType::Tri3 | FacetType::Quad4 => 3,
        }
    }
}

/// Canonical local edges of `CellType::Tri` (matches `SimplexMesh` / `fem.rs` / `edge.rs`).
pub const TRI_EDGES: [(usize, usize); 3] = [(0, 1), (0, 2), (1, 2)];

/// Canonical local edges of `CellType::Quad` in counter-clockwise boundary order.
pub const QUAD_EDGES: [(usize, usize); 4] = [(0, 1), (1, 2), (2, 3), (3, 0)];

/// Canonical local edges of `CellType::Tet` (matches `fem::TET_EDGES` and `nyx_ems::cavity`).
pub const TET_EDGES: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];

/// Canonical local edges of `CellType::Prism`: 3 base-tri edges, 3 top-tri edges, 3 vertical edges.
pub const PRISM_EDGES: [(usize, usize); 9] = [
    (0, 1),
    (0, 2),
    (1, 2),
    (3, 4),
    (3, 5),
    (4, 5),
    (0, 3),
    (1, 4),
    (2, 5),
];

/// Canonical local edges of `CellType::Hex`: 4 bottom-quad edges, 4 top-quad edges, 4 vertical edges.
pub const HEX_EDGES: [(usize, usize); 12] = [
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

/// Canonical local triangular faces of `CellType::Tet` (matches `fem::TET_FACES` and `cavity::FACES`).
pub const TET_TRI_FACES: [[usize; 3]; 4] = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];

/// Canonical local triangular faces of `CellType::Prism` (base `z=-1`, top `z=+1`).
pub const PRISM_TRI_FACES: [[usize; 3]; 2] = [[0, 1, 2], [3, 4, 5]];

/// Canonical local quadrilateral faces of `CellType::Prism` in outward cyclic order (`cells.rs`).
pub const PRISM_QUAD_FACES: [[usize; 4]; 3] = [[0, 1, 4, 3], [1, 2, 5, 4], [2, 0, 3, 5]];

/// Canonical local quadrilateral faces of `CellType::Hex` in outward cyclic order (`cells.rs`).
pub const HEX_QUAD_FACES: [[usize; 4]; 6] = [
    [0, 3, 2, 1],
    [4, 5, 6, 7],
    [0, 1, 5, 4],
    [1, 2, 6, 5],
    [2, 3, 7, 6],
    [3, 0, 4, 7],
];

/// All 6 permutations of `[0, 1, 2]` (symmetric group `D_3` / `S_3`).
pub const D3_PERMS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

/// Local edge endpoint table for any [`CellType`].
#[inline]
pub fn cell_local_edges(t: CellType) -> &'static [(usize, usize)] {
    match t {
        CellType::Tri => &TRI_EDGES,
        CellType::Quad => &QUAD_EDGES,
        CellType::Tet => &TET_EDGES,
        CellType::Prism => &PRISM_EDGES,
        CellType::Hex => &HEX_EDGES,
    }
}

/// Local triangular faces for a 3D [`CellType`] (empty in 2D and for `Hex`).
#[inline]
pub fn cell_local_tri_faces(t: CellType) -> &'static [[usize; 3]] {
    match t {
        CellType::Tet => &TET_TRI_FACES,
        CellType::Prism => &PRISM_TRI_FACES,
        _ => &[],
    }
}

/// Local quadrilateral faces for a 3D [`CellType`] (empty in 2D and for `Tet`).
#[inline]
pub fn cell_local_quad_faces(t: CellType) -> &'static [[usize; 4]] {
    match t {
        CellType::Prism => &PRISM_QUAD_FACES,
        CellType::Hex => &HEX_QUAD_FACES,
        _ => &[],
    }
}

/// Sorted vertex triple `[a, b, c]` (`a <= b <= c`).
#[inline]
pub fn sorted_tri_face(mut f: [u32; 3]) -> [u32; 3] {
    if f[0] > f[1] {
        f.swap(0, 1);
    }
    if f[1] > f[2] {
        f.swap(1, 2);
    }
    if f[0] > f[1] {
        f.swap(0, 1);
    }
    f
}

/// Index `p` in `0..6` into [`D3_PERMS`] such that `keys[perm[0]] <= keys[perm[1]] <= keys[perm[2]]`.
#[inline]
pub fn d3_perm_for_keys<K: Ord + Copy>(keys: [K; 3]) -> u8 {
    for (idx, p) in D3_PERMS.iter().enumerate() {
        if keys[p[0]] <= keys[p[1]] && keys[p[1]] <= keys[p[2]] {
            return idx as u8;
        }
    }
    0
}

/// Applies `D_3` permutation `perm` (`0..6`) to a 3-element array.
#[inline]
pub fn d3_apply<T: Copy>(perm: u8, vals: [T; 3]) -> [T; 3] {
    let p = D3_PERMS[perm as usize];
    [vals[p[0]], vals[p[1]], vals[p[2]]]
}

/// Computes the `D_4` dihedral symmetry index `d` in `0..8` (`rot = d & 3`, `flip = (d & 4) != 0`)
/// that maps cyclic quad keys `keys` to canonical cyclic order (starting at minimum key, stepping
/// toward the smaller of its two cyclic neighbors).
#[inline]
pub fn d4_dihedral_for_keys<K: Ord + Copy>(keys: [K; 4]) -> u8 {
    let rot = (0..4).min_by_key(|&i| keys[i]).unwrap();
    let next = keys[(rot + 1) % 4];
    let prev = keys[(rot + 3) % 4];
    let flip = prev < next;
    (rot as u8) | ((flip as u8) << 2)
}

/// Applies `D_4` dihedral index `d` (`0..8`) to cyclic quad values `cyc`.
#[inline]
pub fn d4_apply<T: Copy>(d: u8, cyc: [T; 4]) -> [T; 4] {
    let rot = (d & 3) as usize;
    let flip = (d & 4) != 0;
    if !flip {
        [
            cyc[rot],
            cyc[(rot + 1) % 4],
            cyc[(rot + 2) % 4],
            cyc[(rot + 3) % 4],
        ]
    } else {
        [
            cyc[rot],
            cyc[(rot + 3) % 4],
            cyc[(rot + 2) % 4],
            cyc[(rot + 1) % 4],
        ]
    }
}

/// Canonical cyclic quad `[a, b, c, d]` ordered by `keys`.
#[inline]
pub fn canonical_quad_by_keys<K: Ord + Copy, T: Copy>(keys: [K; 4], vals: [T; 4]) -> (u8, [T; 4]) {
    let d = d4_dihedral_for_keys(keys);
    (d, d4_apply(d, vals))
}

/// Entity-indexed arbitrary-order (`p > 2`) curved geometry nodes on a [`MixedDiscretisation`].
///
/// All vectors are sorted and deduplicated by entity ID (`ADR 11`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct MixedHighOrderGeom {
    pub max_order: u8,
    /// `(edge_id, order, interior_nodes)` in canonical global edge direction (`a -> b`, `a < b`).
    pub edge_nodes: Vec<(u32, u8, Vec<[f64; 3]>)>,
    /// `(id, order, interior_nodes)` where `id` is `tri_face_id` in 3D or `Tri` `cell_id` in 2D.
    pub tri_face_nodes: Vec<(u32, u8, Vec<[f64; 3]>)>,
    /// `(id, order, interior_nodes)` where `id` is `quad_face_id` in 3D or `Quad` `cell_id` in 2D.
    pub quad_face_nodes: Vec<(u32, u8, Vec<[f64; 3]>)>,
    /// `(cell_id, order, interior_nodes)` in `cell_interior_ref_nodes` local cell order.
    pub cell_nodes: Vec<(u32, u8, Vec<[f64; 3]>)>,
}

impl MixedHighOrderGeom {
    /// Returns `true` when no high-order entity nodes are present.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.edge_nodes.is_empty()
            && self.tri_face_nodes.is_empty()
            && self.quad_face_nodes.is_empty()
            && self.cell_nodes.is_empty()
    }

    /// Recomputes `max_order` across all stored entries (`0` if empty).
    pub fn recompute_max_order(&mut self) {
        let mut m = 0u8;
        for (_, o, _) in &self.edge_nodes {
            m = m.max(*o);
        }
        for (_, o, _) in &self.tri_face_nodes {
            m = m.max(*o);
        }
        for (_, o, _) in &self.quad_face_nodes {
            m = m.max(*o);
        }
        for (_, o, _) in &self.cell_nodes {
            m = m.max(*o);
        }
        self.max_order = m;
    }

    /// Looks up `(order, interior_nodes)` for global edge `eid`.
    #[inline]
    pub fn edge_node(&self, eid: usize) -> Option<(u8, &[[f64; 3]])> {
        self.edge_nodes
            .binary_search_by_key(&(eid as u32), |x| x.0)
            .ok()
            .map(|i| (self.edge_nodes[i].1, self.edge_nodes[i].2.as_slice()))
    }

    /// Looks up `(order, interior_nodes)` for `tri_face_id` (3D) or `Tri` `cell_id` (2D).
    #[inline]
    pub fn tri_face_node(&self, id: usize) -> Option<(u8, &[[f64; 3]])> {
        self.tri_face_nodes
            .binary_search_by_key(&(id as u32), |x| x.0)
            .ok()
            .map(|i| {
                (
                    self.tri_face_nodes[i].1,
                    self.tri_face_nodes[i].2.as_slice(),
                )
            })
    }

    /// Looks up `(order, interior_nodes)` for `quad_face_id` (3D) or `Quad` `cell_id` (2D).
    #[inline]
    pub fn quad_face_node(&self, id: usize) -> Option<(u8, &[[f64; 3]])> {
        self.quad_face_nodes
            .binary_search_by_key(&(id as u32), |x| x.0)
            .ok()
            .map(|i| {
                (
                    self.quad_face_nodes[i].1,
                    self.quad_face_nodes[i].2.as_slice(),
                )
            })
    }

    /// Looks up `(order, interior_nodes)` for cell `cid`.
    #[inline]
    pub fn cell_node(&self, cid: usize) -> Option<(u8, &[[f64; 3]])> {
        self.cell_nodes
            .binary_search_by_key(&(cid as u32), |x| x.0)
            .ok()
            .map(|i| (self.cell_nodes[i].1, self.cell_nodes[i].2.as_slice()))
    }
}

/// Native mixed-cell discretisation for 2D (`Tri` + `Quad`) and 3D (`Tet` + `Prism` + `Hex`) FEM assembly.
#[derive(Clone, Debug)]
pub struct MixedDiscretisation {
    /// Spatial dimension (`2` or `3`).
    pub dim: usize,
    /// Flat vertex coordinates (`dim` values per vertex).
    pub points: Vec<f64>,
    /// Cell shape per cell (`len = n_cells`).
    pub cell_types: Vec<CellType>,
    /// CSR offsets into `cell_conn` (`len = n_cells + 1`).
    pub cell_offsets: Vec<u32>,
    /// Flat cell vertex connectivity.
    pub cell_conn: Vec<u32>,
    /// 1-based domain label per cell (`len = n_cells`).
    pub cell_labels: Vec<i32>,
    /// Facet shape per labelled boundary/sheet facet (`len = n_facets`).
    pub facet_types: Vec<FacetType>,
    /// CSR offsets into `facet_conn` (`len = n_facets + 1`).
    pub facet_offsets: Vec<u32>,
    /// Flat facet vertex connectivity.
    pub facet_conn: Vec<u32>,
    /// 1-based boundary label per facet (`len = n_facets`).
    pub facet_labels: Vec<i32>,
    /// Whether facet `f` lies on the exterior boundary of the mesh (belongs to exactly 1 cell).
    pub exterior_facets: Vec<bool>,
    /// Deterministic lexicographically sorted unique edges `(a, b)` with `a < b`.
    pub edges: Vec<(u32, u32)>,
    /// CSR offsets into `cell_edges` and `cell_edge_signs` (`len = n_cells + 1`).
    pub cell_edge_offsets: Vec<u32>,
    /// Global edge ID for each local edge of cell `c` (in [`cell_local_edges`] order).
    pub cell_edges: Vec<u32>,
    /// Default orientation sign (`+1` if `v[la] < v[lb]`, `-1` otherwise) for each local edge of cell `c`.
    pub cell_edge_signs: Vec<i8>,
    /// Deterministic lexicographically sorted unique 3D triangular faces `[a, b, c]` (`a < b < c`).
    pub tri_faces: Vec<[u32; 3]>,
    /// CSR offsets into `cell_tri_faces` and `cell_tri_perms` (`len = n_cells + 1`).
    pub cell_tri_offsets: Vec<u32>,
    /// Global tri-face ID for each local tri face of cell `c` (in [`cell_local_tri_faces`] order).
    pub cell_tri_faces: Vec<u32>,
    /// `D_3` permutation index (`0..6` into [`D3_PERMS`]) sorting each local tri face by vertex ID.
    pub cell_tri_perms: Vec<u8>,
    /// Deterministic lexicographically sorted unique 3D quadrilateral faces in [`canonical_quad_face`] order.
    pub quad_faces: Vec<[u32; 4]>,
    /// CSR offsets into `cell_quad_faces` and `cell_quad_dihedrals` (`len = n_cells + 1`).
    pub cell_quad_offsets: Vec<u32>,
    /// Global quad-face ID for each local quad face of cell `c` (in [`cell_local_quad_faces`] order).
    pub cell_quad_faces: Vec<u32>,
    /// `D_4` dihedral index (`0..8`, see [`d4_apply`]) canonicalising each local quad face by vertex ID.
    pub cell_quad_dihedrals: Vec<u8>,
    /// Curved mid-edge geometry nodes `(edge_id, [x, y, z])` sorted by `edge_id` (in 2D, 3rd entry is `0.0`).
    pub edge_nodes: Vec<(u32, [f64; 3])>,
    /// Curved quad-face center nodes `(id, [x, y, z])` sorted by `id` (`quad_face_id` in 3D, `cell_id` in 2D).
    pub quad_face_nodes: Vec<(u32, [f64; 3])>,
    /// Sorted global edge IDs carrying Barsoum quarter-point singularity shifts.
    pub qp_edges: Vec<u32>,
    /// Optional arbitrary-order (`p > 2`) curved geometry nodes (`None` for straight and quadratic meshes).
    pub ho_geom: Option<MixedHighOrderGeom>,
}

impl MixedDiscretisation {
    /// Creates an empty [`MixedDiscretisation`] with dimension `dim` (0 points, 0 cells).
    pub fn empty(dim: usize) -> Self {
        Self {
            dim,
            points: Vec::new(),
            cell_types: Vec::new(),
            cell_offsets: vec![0],
            cell_conn: Vec::new(),
            cell_labels: Vec::new(),
            facet_types: Vec::new(),
            facet_offsets: vec![0],
            facet_conn: Vec::new(),
            facet_labels: Vec::new(),
            exterior_facets: Vec::new(),
            edges: Vec::new(),
            cell_edge_offsets: vec![0],
            cell_edges: Vec::new(),
            cell_edge_signs: Vec::new(),
            tri_faces: Vec::new(),
            cell_tri_offsets: vec![0],
            cell_tri_faces: Vec::new(),
            cell_tri_perms: Vec::new(),
            quad_faces: Vec::new(),
            cell_quad_offsets: vec![0],
            cell_quad_faces: Vec::new(),
            cell_quad_dihedrals: Vec::new(),
            edge_nodes: Vec::new(),
            quad_face_nodes: Vec::new(),
            qp_edges: Vec::new(),
            ho_geom: None,
        }
    }

    /// Builds a [`MixedDiscretisation`] directly from a [`CellMesh<D>`] without splitting any cells.
    pub fn from_cell_mesh<const D: usize>(cm: &CellMesh<D>) -> Result<Self, String> {
        if D != 2 && D != 3 {
            return Err(format!("mesh dimension {D} is not supported"));
        }
        let nc = cm.n_cells();
        let np = cm.n_points();
        let nf = cm.n_facets();
        if nc == 0 {
            return Err("the mesh has no cells".into());
        }

        let mut points = Vec::with_capacity(np * D);
        for p in &cm.points {
            points.extend_from_slice(p);
        }

        let cell_types = cm.types.clone();
        let cell_offsets = if cm.offsets.is_empty() {
            vec![0]
        } else {
            cm.offsets.clone()
        };
        let cell_conn = cm.conn.clone();
        let cell_labels = cm.label.clone();

        for c in 0..nc {
            let t = cell_types[c];
            if t.dim() != D {
                return Err(format!(
                    "cell {c}: shape {t:?} has dimension {}, expected {D}",
                    t.dim()
                ));
            }
            let vs = &cell_conn[cell_offsets[c] as usize..cell_offsets[c + 1] as usize];
            if vs.len() != t.nv() {
                return Err(format!(
                    "cell {c}: expected {} vertices for {t:?}, got {}",
                    t.nv(),
                    vs.len()
                ));
            }
            for &v in vs {
                if v as usize >= np {
                    return Err(format!(
                        "cell {c}: vertex {v} out of range (n_points = {np})"
                    ));
                }
            }
        }

        let mut facet_types = Vec::with_capacity(nf);
        let facet_offsets = if cm.facet_offsets.is_empty() {
            vec![0]
        } else {
            cm.facet_offsets.clone()
        };
        let facet_conn = cm.facet_conn.clone();
        let facet_labels = cm.facet_label.clone();

        for f in 0..nf {
            let vs = &facet_conn[facet_offsets[f] as usize..facet_offsets[f + 1] as usize];
            let ft = match (D, vs.len()) {
                (2, 2) => FacetType::Edge2,
                (3, 3) => FacetType::Tri3,
                (3, 4) => FacetType::Quad4,
                _ => {
                    return Err(format!(
                        "facet {f}: unsupported vertex count {} in {D}D mesh",
                        vs.len()
                    ));
                }
            };
            for &v in vs {
                if v as usize >= np {
                    return Err(format!(
                        "facet {f}: vertex {v} out of range (n_points = {np})"
                    ));
                }
            }
            facet_types.push(ft);
        }

        // 1. Collect & deduplicate edges deterministically.
        let mut raw_edges: Vec<(u32, u32)> = Vec::with_capacity(nc * 6);
        let mut cell_edge_offsets = Vec::with_capacity(nc + 1);
        cell_edge_offsets.push(0);
        for c in 0..nc {
            let vs = &cell_conn[cell_offsets[c] as usize..cell_offsets[c + 1] as usize];
            let le = cell_local_edges(cell_types[c]);
            for &(i, j) in le {
                let (a, b) = (vs[i], vs[j]);
                if a == b {
                    return Err(format!(
                        "cell {c}: degenerate zero-length edge on repeated vertex {a}"
                    ));
                }
                raw_edges.push((a.min(b), a.max(b)));
            }
            cell_edge_offsets.push(raw_edges.len() as u32);
        }
        raw_edges.sort_unstable();
        raw_edges.dedup();
        let edges = raw_edges;

        let total_cell_edges = *cell_edge_offsets.last().unwrap() as usize;
        let mut cell_edges = Vec::with_capacity(total_cell_edges);
        let mut cell_edge_signs = Vec::with_capacity(total_cell_edges);
        let mut edge_cell_count = if D == 2 {
            vec![0u32; edges.len()]
        } else {
            Vec::new()
        };
        for c in 0..nc {
            let vs = &cell_conn[cell_offsets[c] as usize..cell_offsets[c + 1] as usize];
            for &(i, j) in cell_local_edges(cell_types[c]) {
                let (va, vb) = (vs[i], vs[j]);
                let key = (va.min(vb), va.max(vb));
                let eid = edges.binary_search(&key).expect("edge must exist") as u32;
                cell_edges.push(eid);
                cell_edge_signs.push(if va < vb { 1 } else { -1 });
                if D == 2 {
                    edge_cell_count[eid as usize] += 1;
                }
            }
        }

        // 2. Collect & deduplicate 3D tri_faces and quad_faces deterministically.
        let mut tri_faces: Vec<[u32; 3]> = Vec::new();
        let mut cell_tri_offsets = Vec::with_capacity(nc + 1);
        cell_tri_offsets.push(0);
        let mut cell_tri_faces: Vec<u32> = Vec::new();
        let mut cell_tri_perms: Vec<u8> = Vec::new();

        let mut quad_faces: Vec<[u32; 4]> = Vec::new();
        let mut cell_quad_offsets = Vec::with_capacity(nc + 1);
        cell_quad_offsets.push(0);
        let mut cell_quad_faces: Vec<u32> = Vec::new();
        let mut cell_quad_dihedrals: Vec<u8> = Vec::new();

        let mut tri_cell_count: Vec<u32> = Vec::new();
        let mut quad_cell_count: Vec<u32> = Vec::new();

        if D == 3 {
            let mut raw_tris: Vec<[u32; 3]> = Vec::with_capacity(nc * 2);
            let mut raw_quads: Vec<[u32; 4]> = Vec::with_capacity(nc * 3);
            for c in 0..nc {
                let vs = &cell_conn[cell_offsets[c] as usize..cell_offsets[c + 1] as usize];
                let tfs = cell_local_tri_faces(cell_types[c]);
                for lf in tfs {
                    raw_tris.push(sorted_tri_face([vs[lf[0]], vs[lf[1]], vs[lf[2]]]));
                }
                cell_tri_offsets.push((cell_tri_offsets[c] as usize + tfs.len()) as u32);

                let qfs = cell_local_quad_faces(cell_types[c]);
                for lq in qfs {
                    raw_quads.push(canonical_quad_face([
                        vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]],
                    ]));
                }
                cell_quad_offsets.push((cell_quad_offsets[c] as usize + qfs.len()) as u32);
            }
            raw_tris.sort_unstable();
            raw_tris.dedup();
            tri_faces = raw_tris;

            raw_quads.sort_unstable();
            raw_quads.dedup();
            quad_faces = raw_quads;

            tri_cell_count = vec![0u32; tri_faces.len()];
            quad_cell_count = vec![0u32; quad_faces.len()];

            let total_tris = *cell_tri_offsets.last().unwrap() as usize;
            let total_quads = *cell_quad_offsets.last().unwrap() as usize;
            cell_tri_faces.reserve(total_tris);
            cell_tri_perms.reserve(total_tris);
            cell_quad_faces.reserve(total_quads);
            cell_quad_dihedrals.reserve(total_quads);

            for c in 0..nc {
                let vs = &cell_conn[cell_offsets[c] as usize..cell_offsets[c + 1] as usize];
                for lf in cell_local_tri_faces(cell_types[c]) {
                    let f = [vs[lf[0]], vs[lf[1]], vs[lf[2]]];
                    let perm = d3_perm_for_keys(f);
                    let key = d3_apply(perm, f);
                    let tf_id = tri_faces.binary_search(&key).expect("tri face must exist") as u32;
                    cell_tri_faces.push(tf_id);
                    cell_tri_perms.push(perm);
                    tri_cell_count[tf_id as usize] += 1;
                }
                for lq in cell_local_quad_faces(cell_types[c]) {
                    let q = [vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]]];
                    let (dih, key) = canonical_quad_by_keys(q, q);
                    let qf_id = quad_faces
                        .binary_search(&key)
                        .expect("quad face must exist") as u32;
                    cell_quad_faces.push(qf_id);
                    cell_quad_dihedrals.push(dih);
                    quad_cell_count[qf_id as usize] += 1;
                }
            }
        } else {
            cell_tri_offsets.resize(nc + 1, 0);
            cell_quad_offsets.resize(nc + 1, 0);
        }

        // 3. Exterior facet flags.
        let mut exterior_facets = Vec::with_capacity(nf);
        for f in 0..nf {
            let vs = &facet_conn[facet_offsets[f] as usize..facet_offsets[f + 1] as usize];
            let is_ext = match facet_types[f] {
                FacetType::Edge2 => {
                    let key = (vs[0].min(vs[1]), vs[0].max(vs[1]));
                    edges
                        .binary_search(&key)
                        .ok()
                        .is_some_and(|eid| edge_cell_count[eid] == 1)
                }
                FacetType::Tri3 => {
                    let key = sorted_tri_face([vs[0], vs[1], vs[2]]);
                    tri_faces
                        .binary_search(&key)
                        .ok()
                        .is_some_and(|tf| tri_cell_count[tf] == 1)
                }
                FacetType::Quad4 => {
                    let key = canonical_quad_face([vs[0], vs[1], vs[2], vs[3]]);
                    quad_faces
                        .binary_search(&key)
                        .ok()
                        .is_some_and(|qf| quad_cell_count[qf] == 1)
                }
            };
            exterior_facets.push(is_ext);
        }

        // 4. Curved mid-edge nodes (both 2D and 3D), quad-face center nodes, and quarter-point edges.
        let mut edge_nodes: Vec<(u32, [f64; 3])> = cm
            .edge_nodes
            .iter()
            .filter_map(|&([a, b], pos)| {
                let key = (a.min(b), a.max(b));
                let eid = edges.binary_search(&key).ok()? as u32;
                let mut p3 = [0.0; 3];
                p3[..D].copy_from_slice(&pos);
                Some((eid, p3))
            })
            .collect();
        edge_nodes.sort_by_key(|e| e.0);
        edge_nodes.dedup_by_key(|e| e.0);

        let mut qp_edges: Vec<u32> = cm
            .qp_edges
            .iter()
            .filter_map(|&[a, b]| {
                let key = (a.min(b), a.max(b));
                let eid = edges.binary_search(&key).ok()? as u32;
                edge_nodes
                    .binary_search_by_key(&eid, |x| x.0)
                    .ok()
                    .map(|_| eid)
            })
            .collect();
        qp_edges.sort_unstable();
        qp_edges.dedup();

        let mut quad_face_nodes: Vec<(u32, [f64; 3])> = Vec::new();
        if !cm.quad_face_nodes.is_empty() {
            if D == 3 {
                for &(q, pos) in &cm.quad_face_nodes {
                    let key = canonical_quad_face(q);
                    if let Ok(qf_id) = quad_faces.binary_search(&key) {
                        quad_face_nodes.push((qf_id as u32, [pos[0], pos[1], pos[2]]));
                    }
                }
            } else {
                // In 2D, map canonical 4-vertex quad keys to the owning `CellType::Quad` cell index.
                let mut quad_cell_map: HashMap<[u32; 4], u32> = HashMap::new();
                for c in 0..nc {
                    if cell_types[c] == CellType::Quad {
                        let vs = &cell_conn[cell_offsets[c] as usize..cell_offsets[c + 1] as usize];
                        quad_cell_map
                            .insert(canonical_quad_face([vs[0], vs[1], vs[2], vs[3]]), c as u32);
                    }
                }
                for &(q, pos) in &cm.quad_face_nodes {
                    let key = canonical_quad_face(q);
                    if let Some(&cid) = quad_cell_map.get(&key) {
                        quad_face_nodes.push((cid, [pos[0], pos[1], 0.0]));
                    }
                }
            }
            quad_face_nodes.sort_by_key(|x| x.0);
            quad_face_nodes.dedup_by_key(|x| x.0);
        }

        let ho_geom = cm
            .ho_geom
            .as_ref()
            .filter(|h| !h.is_empty())
            .and_then(|src| {
                let pad3 = |pts: &[[f64; D]]| -> Vec<[f64; 3]> {
                    pts.iter()
                        .map(|p| {
                            let mut p3 = [0.0; 3];
                            p3[..D].copy_from_slice(p);
                            p3
                        })
                        .collect()
                };

                let mut ho_edges: Vec<(u32, u8, Vec<[f64; 3]>)> = src
                    .edge_nodes
                    .iter()
                    .filter_map(|([a, b], ord, pts)| {
                        let eid = edges.binary_search(&(*a.min(b), *a.max(b))).ok()? as u32;
                        Some((eid, *ord, pad3(pts)))
                    })
                    .collect();
                ho_edges.sort_by_key(|x| x.0);
                ho_edges.dedup_by_key(|x| x.0);

                let mut ho_tris: Vec<(u32, u8, Vec<[f64; 3]>)> = Vec::new();
                if !src.tri_face_nodes.is_empty() {
                    if D == 3 {
                        for (t, ord, pts) in &src.tri_face_nodes {
                            if let Ok(tf_id) = tri_faces.binary_search(&sorted_tri_face(*t)) {
                                ho_tris.push((tf_id as u32, *ord, pad3(pts)));
                            }
                        }
                    } else {
                        let mut tri_cell_map: BTreeMap<[u32; 3], u32> = BTreeMap::new();
                        for c in 0..nc {
                            if cell_types[c] == CellType::Tri {
                                let vs = &cell_conn
                                    [cell_offsets[c] as usize..cell_offsets[c + 1] as usize];
                                tri_cell_map
                                    .insert(sorted_tri_face([vs[0], vs[1], vs[2]]), c as u32);
                            }
                        }
                        for (t, ord, pts) in &src.tri_face_nodes {
                            if let Some(&cid) = tri_cell_map.get(&sorted_tri_face(*t)) {
                                ho_tris.push((cid, *ord, pad3(pts)));
                            }
                        }
                    }
                    ho_tris.sort_by_key(|x| x.0);
                    ho_tris.dedup_by_key(|x| x.0);
                }

                let mut ho_quads: Vec<(u32, u8, Vec<[f64; 3]>)> = Vec::new();
                if !src.quad_face_nodes.is_empty() {
                    if D == 3 {
                        for (q, ord, pts) in &src.quad_face_nodes {
                            if let Ok(qf_id) = quad_faces.binary_search(&canonical_quad_face(*q)) {
                                ho_quads.push((qf_id as u32, *ord, pad3(pts)));
                            }
                        }
                    } else {
                        let mut quad_cell_map: BTreeMap<[u32; 4], u32> = BTreeMap::new();
                        for c in 0..nc {
                            if cell_types[c] == CellType::Quad {
                                let vs = &cell_conn
                                    [cell_offsets[c] as usize..cell_offsets[c + 1] as usize];
                                quad_cell_map.insert(
                                    canonical_quad_face([vs[0], vs[1], vs[2], vs[3]]),
                                    c as u32,
                                );
                            }
                        }
                        for (q, ord, pts) in &src.quad_face_nodes {
                            if let Some(&cid) = quad_cell_map.get(&canonical_quad_face(*q)) {
                                ho_quads.push((cid, *ord, pad3(pts)));
                            }
                        }
                    }
                    ho_quads.sort_by_key(|x| x.0);
                    ho_quads.dedup_by_key(|x| x.0);
                }

                let mut ho_cells: Vec<(u32, u8, Vec<[f64; 3]>)> = src
                    .cell_nodes
                    .iter()
                    .filter(|(cid, _, _)| (*cid as usize) < nc)
                    .map(|(cid, ord, pts)| (*cid, *ord, pad3(pts)))
                    .collect();
                ho_cells.sort_by_key(|x| x.0);
                ho_cells.dedup_by_key(|x| x.0);

                let mut ho = MixedHighOrderGeom {
                    max_order: 0,
                    edge_nodes: ho_edges,
                    tri_face_nodes: ho_tris,
                    quad_face_nodes: ho_quads,
                    cell_nodes: ho_cells,
                };
                ho.recompute_max_order();
                (!ho.is_empty()).then_some(ho)
            });

        Ok(MixedDiscretisation {
            dim: D,
            points,
            cell_types,
            cell_offsets,
            cell_conn,
            cell_labels,
            facet_types,
            facet_offsets,
            facet_conn,
            facet_labels,
            exterior_facets,
            edges,
            cell_edge_offsets,
            cell_edges,
            cell_edge_signs,
            tri_faces,
            cell_tri_offsets,
            cell_tri_faces,
            cell_tri_perms,
            quad_faces,
            cell_quad_offsets,
            cell_quad_faces,
            cell_quad_dihedrals,
            edge_nodes,
            quad_face_nodes,
            qp_edges,
            ho_geom,
        })
    }

    /// Builds a [`MixedDiscretisation`] from a [`SimplexMesh`].
    pub fn from_simplex_mesh(sm: &SimplexMesh) -> Result<Self, String> {
        crate::mesh::Mesh::from_solver_mesh(sm)?.discretise_mixed()
    }

    /// Number of vertices.
    #[inline]
    pub fn n_points(&self) -> usize {
        self.points.len() / self.dim
    }

    /// Number of cells.
    #[inline]
    pub fn n_cells(&self) -> usize {
        self.cell_types.len()
    }

    /// Number of labelled facets.
    #[inline]
    pub fn n_facets(&self) -> usize {
        self.facet_types.len()
    }

    /// Number of unique edges.
    #[inline]
    pub fn n_edges(&self) -> usize {
        self.edges.len()
    }

    /// Number of unique 3D triangular faces (`0` in 2D).
    #[inline]
    pub fn n_tri_faces(&self) -> usize {
        self.tri_faces.len()
    }

    /// Number of unique 3D quadrilateral faces (`0` in 2D).
    #[inline]
    pub fn n_quad_faces(&self) -> usize {
        self.quad_faces.len()
    }

    /// Coordinates of vertex `v` (`len = dim`).
    #[inline]
    pub fn point(&self, v: usize) -> &[f64] {
        &self.points[v * self.dim..(v + 1) * self.dim]
    }

    /// 3D-padded coordinates of vertex `v` (`[x, z, 0.0]` in 2D, `[x, y, z]` in 3D).
    #[inline]
    pub fn point3(&self, v: usize) -> [f64; 3] {
        let p = self.point(v);
        if self.dim == 2 {
            [p[0], p[1], 0.0]
        } else {
            [p[0], p[1], p[2]]
        }
    }

    /// Vertex IDs of cell `c`.
    #[inline]
    pub fn cell(&self, c: usize) -> &[u32] {
        &self.cell_conn[self.cell_offsets[c] as usize..self.cell_offsets[c + 1] as usize]
    }

    /// [`CellType`] of cell `c`.
    #[inline]
    pub fn cell_type(&self, c: usize) -> CellType {
        self.cell_types[c]
    }

    /// Vertex IDs of facet `f`.
    #[inline]
    pub fn facet(&self, f: usize) -> &[u32] {
        &self.facet_conn[self.facet_offsets[f] as usize..self.facet_offsets[f + 1] as usize]
    }

    /// [`FacetType`] of facet `f`.
    #[inline]
    pub fn facet_type(&self, f: usize) -> FacetType {
        self.facet_types[f]
    }

    /// Whether each boundary/interface facet lies on the exterior (`true` when owned by one cell).
    pub fn exterior_facets(&self) -> Vec<bool> {
        let face_key = |vs: &[u32]| -> [u32; 4] {
            let mut key = [u32::MAX; 4];
            let k = vs.len().min(4);
            key[..k].copy_from_slice(&vs[..k]);
            key[..k].sort_unstable();
            key
        };
        let mut count: std::collections::HashMap<[u32; 4], u32> =
            std::collections::HashMap::with_capacity(self.n_cells().saturating_mul(3));
        for c in 0..self.n_cells() {
            let cell = self.cell(c);
            for f in self.cell_type(c).faces() {
                let mut vs = [0u32; 4];
                for (k, &idx) in f.iter().enumerate() {
                    vs[k] = cell[idx as usize];
                }
                *count.entry(face_key(&vs[..f.len()])).or_insert(0) += 1;
            }
        }
        (0..self.n_facets())
            .map(|f| count.get(&face_key(self.facet(f))).copied().unwrap_or(0) == 1)
            .collect()
    }

    /// Global edge IDs of cell `c` in [`cell_local_edges`] order.
    #[inline]
    pub fn cell_edge_ids(&self, c: usize) -> &[u32] {
        &self.cell_edges[self.cell_edge_offsets[c] as usize..self.cell_edge_offsets[c + 1] as usize]
    }

    /// Default orientation signs (`+1` / `-1`) of cell `c`'s local edges.
    #[inline]
    pub fn cell_edge_signs(&self, c: usize) -> &[i8] {
        &self.cell_edge_signs
            [self.cell_edge_offsets[c] as usize..self.cell_edge_offsets[c + 1] as usize]
    }

    /// Global tri-face IDs of cell `c` in [`cell_local_tri_faces`] order.
    #[inline]
    pub fn cell_tri_face_ids(&self, c: usize) -> &[u32] {
        &self.cell_tri_faces
            [self.cell_tri_offsets[c] as usize..self.cell_tri_offsets[c + 1] as usize]
    }

    /// `D_3` permutation indices (`0..6`) of cell `c`'s local tri faces.
    #[inline]
    pub fn cell_tri_perms(&self, c: usize) -> &[u8] {
        &self.cell_tri_perms
            [self.cell_tri_offsets[c] as usize..self.cell_tri_offsets[c + 1] as usize]
    }

    /// Global quad-face IDs of cell `c` in [`cell_local_quad_faces`] order.
    #[inline]
    pub fn cell_quad_face_ids(&self, c: usize) -> &[u32] {
        &self.cell_quad_faces
            [self.cell_quad_offsets[c] as usize..self.cell_quad_offsets[c + 1] as usize]
    }

    /// `D_4` dihedral indices (`0..8`) of cell `c`'s local quad faces.
    #[inline]
    pub fn cell_quad_dihedrals(&self, c: usize) -> &[u8] {
        &self.cell_quad_dihedrals
            [self.cell_quad_offsets[c] as usize..self.cell_quad_offsets[c + 1] as usize]
    }

    /// Global index of edge `(a, b)`, if present.
    #[inline]
    pub fn edge_index(&self, a: u32, b: u32) -> Option<usize> {
        self.edges.binary_search(&(a.min(b), a.max(b))).ok()
    }

    /// Global index of 3D triangular face `f`, if present.
    #[inline]
    pub fn tri_face_index(&self, f: [u32; 3]) -> Option<usize> {
        self.tri_faces.binary_search(&sorted_tri_face(f)).ok()
    }

    /// Global index of 3D quadrilateral face `cyc` (in cyclic order), if present.
    #[inline]
    pub fn quad_face_index(&self, cyc: [u32; 4]) -> Option<usize> {
        self.quad_faces
            .binary_search(&canonical_quad_face(cyc))
            .ok()
    }

    /// Curved mid-edge position of global edge `e`, if curved.
    #[inline]
    pub fn edge_node(&self, e: usize) -> Option<[f64; 3]> {
        self.edge_nodes
            .binary_search_by_key(&(e as u32), |x| x.0)
            .ok()
            .map(|i| self.edge_nodes[i].1)
    }

    /// Curved quad-face center node (by `quad_face_id` in 3D, or `cell_id` in 2D), if curved.
    #[inline]
    pub fn quad_face_node(&self, id: usize) -> Option<[f64; 3]> {
        self.quad_face_nodes
            .binary_search_by_key(&(id as u32), |x| x.0)
            .ok()
            .map(|i| self.quad_face_nodes[i].1)
    }

    /// Curved edges as `(sorted vertex pair, node position)`, sorted by vertex pair.
    pub fn edge_node_list(&self) -> Vec<([u32; 2], [f64; 3])> {
        let mut v: Vec<([u32; 2], [f64; 3])> = self
            .edge_nodes
            .iter()
            .filter_map(|&(e, p)| self.edges.get(e as usize).map(|&(a, b)| ([a, b], p)))
            .collect();
        v.sort_by_key(|e| e.0);
        v
    }

    /// Quarter-point edges as sorted vertex pairs, sorted lexicographically.
    pub fn qp_edge_list(&self) -> Vec<[u32; 2]> {
        let mut v: Vec<[u32; 2]> = self
            .qp_edges
            .iter()
            .filter_map(|&e| self.edges.get(e as usize).map(|&(a, b)| [a, b]))
            .collect();
        v.sort_unstable();
        v
    }

    /// Curved quad-face center nodes as `(canonical cyclic quad vertices, node position)`, sorted by vertices.
    pub fn quad_face_node_list(&self) -> Vec<([u32; 4], [f64; 3])> {
        let mut v: Vec<([u32; 4], [f64; 3])> = self
            .quad_face_nodes
            .iter()
            .filter_map(|&(id, p)| {
                if self.dim == 3 {
                    self.quad_faces.get(id as usize).map(|&q| (q, p))
                } else {
                    let vs = self.cell(id as usize);
                    (vs.len() == 4).then(|| (canonical_quad_face([vs[0], vs[1], vs[2], vs[3]]), p))
                }
            })
            .collect();
        v.sort_by_key(|q| q.0);
        v
    }

    /// Scalar Lagrange DOF count at `order` (`Order1` when `order <= 1`, else `Order2Serendipity`).
    pub fn n_dofs_lagrange(&self, order: usize) -> usize {
        if order <= 1 {
            self.n_points()
        } else {
            crate::fem_mixed::MixedLagrangeDofMap::new(
                self,
                crate::fem_mixed::LagrangeSpace::Order2Serendipity,
            )
            .n_dofs
        }
    }

    /// Flattened Lagrange DOF coordinates at `order` (`n_dofs * dim`).
    pub fn dof_coordinates_lagrange(&self, order: usize) -> Vec<f64> {
        let space = if order <= 1 {
            crate::fem_mixed::LagrangeSpace::Order1
        } else {
            crate::fem_mixed::LagrangeSpace::Order2Serendipity
        };
        crate::fem_mixed::MixedLagrangeDofMap::new(self, space).dof_coordinates(self)
    }

    /// Whether any edge, face, or cell in the mesh carries curved geometry nodes.
    #[inline]
    pub fn has_curved(&self) -> bool {
        !self.edge_nodes.is_empty()
            || !self.quad_face_nodes.is_empty()
            || self.ho_geom.as_ref().is_some_and(|h| !h.is_empty())
    }

    /// Geometric polynomial order of cell `c` (`1` straight, `2` legacy quadratic, or max order
    /// across any `ho_geom` entities incident on cell `c`).
    pub fn cell_geom_order(&self, c: usize) -> u8 {
        if !self.has_curved() {
            return 1;
        }
        let mut ord = 1u8;
        if self
            .cell_edge_ids(c)
            .iter()
            .any(|&e| self.edge_node(e as usize).is_some())
        {
            ord = 2;
        }
        if !self.quad_face_nodes.is_empty() {
            if self.dim == 2 {
                if self.cell_types[c] == CellType::Quad && self.quad_face_node(c).is_some() {
                    ord = 2;
                }
            } else if self
                .cell_quad_face_ids(c)
                .iter()
                .any(|&qf| self.quad_face_node(qf as usize).is_some())
            {
                ord = 2;
            }
        }
        if let Some(ref ho) = self.ho_geom {
            for &e in self.cell_edge_ids(c) {
                if let Some((eo, _)) = ho.edge_node(e as usize) {
                    ord = ord.max(eo);
                }
            }
            if self.dim == 3 {
                for &tf in self.cell_tri_face_ids(c) {
                    if let Some((to, _)) = ho.tri_face_node(tf as usize) {
                        ord = ord.max(to);
                    }
                }
                for &qf in self.cell_quad_face_ids(c) {
                    if let Some((qo, _)) = ho.quad_face_node(qf as usize) {
                        ord = ord.max(qo);
                    }
                }
            } else {
                match self.cell_types[c] {
                    CellType::Tri => {
                        if let Some((to, _)) = ho.tri_face_node(c) {
                            ord = ord.max(to);
                        }
                    }
                    CellType::Quad => {
                        if let Some((qo, _)) = ho.quad_face_node(c) {
                            ord = ord.max(qo);
                        }
                    }
                    _ => {}
                }
            }
            if let Some((co, _)) = ho.cell_node(c) {
                ord = ord.max(co);
            }
        }
        ord
    }

    /// Whether cell `c` has at least one curved edge, curved face, or high-order geometry entity.
    pub fn cell_is_curved(&self, c: usize) -> bool {
        self.cell_geom_order(c) >= 2
    }

    /// Whether edge `e` carries a Barsoum quarter-point singularity node.
    #[inline]
    pub fn edge_is_qp(&self, e: usize) -> bool {
        self.qp_edges.binary_search(&(e as u32)).is_ok()
    }

    /// Whether the mesh carries any quarter-point edge.
    #[inline]
    pub fn has_qp(&self) -> bool {
        !self.qp_edges.is_empty()
    }

    /// Whether cell `c` touches at least one quarter-point edge.
    pub fn cell_is_qp(&self, c: usize) -> bool {
        !self.qp_edges.is_empty()
            && self
                .cell_edge_ids(c)
                .iter()
                .any(|&e| self.edge_is_qp(e as usize))
    }

    /// Whether every cell is a simplex (`Tri` in 2D, `Tet` in 3D) and every facet is a simplex (`Edge2` / `Tri3`).
    pub fn is_pure_simplex(&self) -> bool {
        let want_cell = if self.dim == 2 {
            CellType::Tri
        } else {
            CellType::Tet
        };
        let want_facet = if self.dim == 2 {
            FacetType::Edge2
        } else {
            FacetType::Tri3
        };
        self.cell_types.iter().all(|&t| t == want_cell)
            && self.facet_types.iter().all(|&f| f == want_facet)
    }

    /// Maximum local scalar DOF count across all cells in this mesh under `space` (`0` if empty).
    pub fn max_lagrange_nloc(&self, space: crate::fem_mixed::LagrangeSpace) -> usize {
        self.cell_types
            .iter()
            .map(|&ct| crate::fem_mixed::lagrange_nloc(ct, space))
            .max()
            .unwrap_or(0)
    }

    /// Reconstructs the typed [`CellMesh<D>`] from this mixed discretisation without splitting cells.
    pub fn to_cell_mesh<const D: usize>(&self) -> Result<CellMesh<D>, String> {
        if self.dim != D {
            return Err(format!(
                "MixedDiscretisation::to_cell_mesh<{D}> called on {}D mesh",
                self.dim
            ));
        }
        let points = self.points.as_chunks::<D>().0.to_vec();
        let mut cm = CellMesh::<D> {
            points,
            types: self.cell_types.clone(),
            offsets: self.cell_offsets.clone(),
            conn: self.cell_conn.clone(),
            label: self.cell_labels.clone(),
            facet_offsets: self.facet_offsets.clone(),
            facet_conn: self.facet_conn.clone(),
            facet_label: self.facet_labels.clone(),
            ..Default::default()
        };
        if !self.edge_nodes.is_empty() {
            cm.set_edge_nodes(self.edge_nodes.iter().filter_map(|&(eid, p3)| {
                self.edges.get(eid as usize).map(|&(a, b)| {
                    let mut p = [0.0; D];
                    p.copy_from_slice(&p3[..D]);
                    ([a, b], p)
                })
            }));
        }
        if !self.quad_face_nodes.is_empty() {
            cm.set_quad_face_nodes(self.quad_face_nodes.iter().filter_map(|&(id, p3)| {
                let mut p = [0.0; D];
                p.copy_from_slice(&p3[..D]);
                if D == 3 {
                    self.quad_faces.get(id as usize).map(|&q| (q, p))
                } else {
                    let vs = self.cell(id as usize);
                    (vs.len() == 4).then(|| ([vs[0], vs[1], vs[2], vs[3]], p))
                }
            }));
        }
        if !self.qp_edges.is_empty() {
            let mut qp: Vec<[u32; 2]> = self
                .qp_edges
                .iter()
                .filter_map(|&eid| self.edges.get(eid as usize).map(|&(a, b)| [a, b]))
                .collect();
            qp.sort_unstable();
            qp.dedup();
            cm.qp_edges = qp;
        }
        if let Some(ref src) = self.ho_geom {
            if !src.is_empty() {
                let trunc = |pts: &[[f64; 3]]| -> Vec<[f64; D]> {
                    pts.iter()
                        .map(|p3| {
                            let mut p = [0.0; D];
                            p.copy_from_slice(&p3[..D]);
                            p
                        })
                        .collect()
                };
                let ho = HighOrderGeom::<D> {
                    edge_nodes: src
                        .edge_nodes
                        .iter()
                        .filter_map(|(eid, ord, pts)| {
                            self.edges
                                .get(*eid as usize)
                                .map(|&(a, b)| ([a, b], *ord, trunc(pts)))
                        })
                        .collect(),
                    tri_face_nodes: src
                        .tri_face_nodes
                        .iter()
                        .filter_map(|(id, ord, pts)| {
                            if D == 3 {
                                self.tri_faces
                                    .get(*id as usize)
                                    .map(|&t| (t, *ord, trunc(pts)))
                            } else {
                                let vs = self.cell(*id as usize);
                                (vs.len() == 3).then(|| {
                                    (sorted_tri_face([vs[0], vs[1], vs[2]]), *ord, trunc(pts))
                                })
                            }
                        })
                        .collect(),
                    quad_face_nodes: src
                        .quad_face_nodes
                        .iter()
                        .filter_map(|(id, ord, pts)| {
                            if D == 3 {
                                self.quad_faces
                                    .get(*id as usize)
                                    .map(|&q| (q, *ord, trunc(pts)))
                            } else {
                                let vs = self.cell(*id as usize);
                                (vs.len() == 4).then(|| {
                                    (
                                        canonical_quad_face([vs[0], vs[1], vs[2], vs[3]]),
                                        *ord,
                                        trunc(pts),
                                    )
                                })
                            }
                        })
                        .collect(),
                    cell_nodes: src
                        .cell_nodes
                        .iter()
                        .filter(|(cid, _, _)| (*cid as usize) < self.n_cells())
                        .map(|(cid, ord, pts)| (*cid, *ord, trunc(pts)))
                        .collect(),
                    ..Default::default()
                };
                cm.set_ho_geom(ho);
            }
        }
        Ok(cm)
    }

    /// Reconstructs the untyped [`crate::mesh::Mesh`] exchange wrapper from this mixed discretisation.
    pub fn to_mesh(&self) -> Result<crate::mesh::Mesh, String> {
        match self.dim {
            2 => Ok(crate::mesh::Mesh::D2(self.to_cell_mesh::<2>()?)),
            3 => Ok(crate::mesh::Mesh::D3(self.to_cell_mesh::<3>()?)),
            d => Err(format!("mesh dimension {d} is not supported")),
        }
    }

    /// Sorted unique domain labels present in `cell_labels`.
    pub fn domain_labels(&self) -> Vec<i32> {
        self.cell_labels
            .iter()
            .copied()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect()
    }

    /// Sorted unique boundary labels present in `facet_labels`.
    pub fn boundary_labels(&self) -> Vec<i32> {
        self.facet_labels
            .iter()
            .copied()
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect()
    }

    /// Axis-aligned bounding box `(lo, hi)` (3rd coordinate `0.0` in 2D).
    pub fn bbox(&self) -> ([f64; 3], [f64; 3]) {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        for p in self.points.chunks(self.dim) {
            for k in 0..self.dim {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        for k in self.dim..3 {
            lo[k] = 0.0;
            hi[k] = 0.0;
        }
        (lo, hi)
    }

    /// Verifies that the mixed mesh is 100% conforming with zero transition pyramids and zero
    /// mismatched `Tri`-to-`Quad` or hanging-diagonal contacts:
    /// - every cell has distinct in-range vertices and dimension matching `self.dim`,
    /// - every interior facet (`Edge` in 2D; `Tri` across `Tet`/`Prism` and `Quad` across `Prism`/`Hex` in 3D)
    ///   is shared by at most 2 cells with identical canonical face vertex sets (no figure-8 twisted quads),
    /// - zero `Tri`-to-`Quad` contacts: no 3-vertex subset of any `Quad` face is a `Tri` face, and no
    ///   diagonal of any 2D `Quad` cell or 3D `Quad` face appears in `self.edges`,
    /// - every labelled facet in `facet_conn` matches a valid topological facet of the mesh.
    pub fn validate_conforming(&self) -> Result<(), String> {
        if self.dim != 2 && self.dim != 3 {
            return Err(format!("unsupported dimension {}", self.dim));
        }
        let np = self.n_points();
        let nc = self.n_cells();
        if self.cell_offsets.len() != nc + 1 || self.cell_labels.len() != nc {
            return Err("cell CSR length mismatch".into());
        }

        for c in 0..nc {
            let t = self.cell_types[c];
            if t.dim() != self.dim {
                return Err(format!("cell {c} ({t:?}): dimension mismatch"));
            }
            let vs = self.cell(c);
            if vs.len() != t.nv() {
                return Err(format!("cell {c} ({t:?}): wrong vertex count {}", vs.len()));
            }
            for (i, &v) in vs.iter().enumerate() {
                if v as usize >= np {
                    return Err(format!("cell {c}: vertex {v} out of range"));
                }
                if vs[..i].contains(&v) {
                    return Err(format!("cell {c}: repeated vertex {v}"));
                }
            }
        }

        if self.dim == 2 {
            let mut edge_counts = vec![0u32; self.edges.len()];
            for c in 0..nc {
                for &eid in self.cell_edge_ids(c) {
                    edge_counts[eid as usize] += 1;
                }
                if self.cell_types[c] == CellType::Quad {
                    let vs = self.cell(c);
                    for (a, b) in [(vs[0], vs[2]), (vs[1], vs[3])] {
                        if self.edge_index(a, b).is_some() {
                            return Err(format!(
                                "cell {c} (Quad): diagonal ({a}, {b}) exists as an edge in the mesh (non-conforming Tri-to-Quad split)"
                            ));
                        }
                    }
                }
            }
            for (eid, &cnt) in edge_counts.iter().enumerate() {
                if cnt == 0 || cnt > 2 {
                    return Err(format!(
                        "2D edge {:?} has invalid cell incidence {cnt} (expected 1 or 2)",
                        self.edges[eid]
                    ));
                }
            }
            for f in 0..self.n_facets() {
                if self.facet_types[f] != FacetType::Edge2 {
                    return Err(format!(
                        "2D facet {f}: invalid facet type {:?}",
                        self.facet_types[f]
                    ));
                }
                let fv = self.facet(f);
                if self.edge_index(fv[0], fv[1]).is_none() {
                    return Err(format!("2D facet {f} ({fv:?}) does not belong to any cell"));
                }
            }
        } else {
            let mut tri_counts = vec![0u32; self.tri_faces.len()];
            let mut quad_counts = vec![0u32; self.quad_faces.len()];
            for c in 0..nc {
                for &tf in self.cell_tri_face_ids(c) {
                    tri_counts[tf as usize] += 1;
                }
                for &qf in self.cell_quad_face_ids(c) {
                    quad_counts[qf as usize] += 1;
                }
            }
            for (tf, &cnt) in tri_counts.iter().enumerate() {
                if cnt == 0 || cnt > 2 {
                    return Err(format!(
                        "3D tri face {:?} has invalid cell incidence {cnt} (expected 1 or 2)",
                        self.tri_faces[tf]
                    ));
                }
            }
            for (qf, &cnt) in quad_counts.iter().enumerate() {
                if cnt == 0 || cnt > 2 {
                    return Err(format!(
                        "3D quad face {:?} has invalid cell incidence {cnt} (expected 1 or 2)",
                        self.quad_faces[qf]
                    ));
                }
            }

            // Detect twisted quad sharing (same 4 vertices in incompatible cyclic order) and Tri-to-Quad contact.
            let mut sorted_quad_sets: HashMap<[u32; 4], [u32; 4]> =
                HashMap::with_capacity(self.quad_faces.len());
            for &qf in &self.quad_faces {
                let mut set4 = qf;
                set4.sort_unstable();
                if let Some(&prev_cyc) = sorted_quad_sets.get(&set4) {
                    return Err(format!(
                        "twisted quad face sharing: vertex set {set4:?} appears with conflicting cyclic orders {prev_cyc:?} and {qf:?}"
                    ));
                }
                sorted_quad_sets.insert(set4, qf);

                // Check none of the 4 3-vertex subsets of `qf` is a triangular face in `tri_faces`.
                for sub in [
                    [qf[0], qf[1], qf[2]],
                    [qf[0], qf[1], qf[3]],
                    [qf[0], qf[2], qf[3]],
                    [qf[1], qf[2], qf[3]],
                ] {
                    if self.tri_face_index(sub).is_some() {
                        return Err(format!(
                            "non-conforming Tri-to-Quad contact: triangle {:?} lies on quad face {qf:?}",
                            sorted_tri_face(sub)
                        ));
                    }
                }
                // Check neither diagonal `(qf[0], qf[2])` nor `(qf[1], qf[3])` appears as a mesh edge.
                for (a, b) in [(qf[0], qf[2]), (qf[1], qf[3])] {
                    if self.edge_index(a, b).is_some() {
                        return Err(format!(
                            "non-conforming diagonal edge ({a}, {b}) cuts across quad face {qf:?}"
                        ));
                    }
                }
            }

            for f in 0..self.n_facets() {
                let fv = self.facet(f);
                match self.facet_types[f] {
                    FacetType::Edge2 => {
                        return Err(format!("3D facet {f} cannot be Edge2"));
                    }
                    FacetType::Tri3 => {
                        if self.tri_face_index([fv[0], fv[1], fv[2]]).is_none() {
                            return Err(format!(
                                "3D Tri3 facet {f} ({fv:?}) does not belong to any cell"
                            ));
                        }
                    }
                    FacetType::Quad4 => {
                        if self.quad_face_index([fv[0], fv[1], fv[2], fv[3]]).is_none() {
                            return Err(format!(
                                "3D Quad4 facet {f} ({fv:?}) does not belong to any cell"
                            ));
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// Structural, conformity, coordinate-finiteness, positive-measure, and curved/non-simplex
    /// Jacobian integrity check (native mixed equivalent of `SimplexMesh::check()`).
    pub fn check(&self) -> Result<(), String> {
        if self.dim != 2 && self.dim != 3 {
            return Err(format!("unsupported mesh dimension {}", self.dim));
        }
        if self.points.is_empty() || !self.points.len().is_multiple_of(self.dim) {
            return Err("mesh points are empty or have invalid length".into());
        }
        if self.n_cells() == 0 {
            return Err("mesh has no cells".into());
        }
        if let Some((idx, &val)) = self.points.iter().enumerate().find(|(_, v)| !v.is_finite()) {
            return Err(format!(
                "non-finite point coordinate at scalar index {idx}: {val}"
            ));
        }
        for &(eid, pos) in &self.edge_nodes {
            if pos.iter().any(|v| !v.is_finite()) {
                return Err(format!("non-finite curved edge node on edge {eid}"));
            }
        }
        for &(qid, pos) in &self.quad_face_nodes {
            if pos.iter().any(|v| !v.is_finite()) {
                return Err(format!("non-finite curved quad-face node on id {qid}"));
            }
        }
        if let Some(ref ho) = self.ho_geom {
            for (id, _, pts) in &ho.edge_nodes {
                if pts.iter().flatten().any(|v| !v.is_finite()) {
                    return Err(format!("non-finite high-order edge node on edge {id}"));
                }
            }
            for (id, _, pts) in &ho.tri_face_nodes {
                if pts.iter().flatten().any(|v| !v.is_finite()) {
                    return Err(format!("non-finite high-order tri-face node on id {id}"));
                }
            }
            for (id, _, pts) in &ho.quad_face_nodes {
                if pts.iter().flatten().any(|v| !v.is_finite()) {
                    return Err(format!("non-finite high-order quad-face node on id {id}"));
                }
            }
            for (id, _, pts) in &ho.cell_nodes {
                if pts.iter().flatten().any(|v| !v.is_finite()) {
                    return Err(format!("non-finite high-order cell node on cell {id}"));
                }
            }
        }
        self.validate_conforming()?;
        if self.dim == 2 {
            let cm = self.to_cell_mesh::<2>()?;
            check_mixed_cells_geometry(&cm, self)?;
        } else {
            let cm = self.to_cell_mesh::<3>()?;
            check_mixed_cells_geometry(&cm, self)?;
        }
        Ok(())
    }
}

fn check_mixed_cells_geometry<const D: usize>(
    cm: &CellMesh<D>,
    mixed: &MixedDiscretisation,
) -> Result<(), String> {
    for c in 0..cm.n_cells() {
        let m = cm.measure(c);
        if !(m.is_finite() && m > 0.0) {
            return Err(format!(
                "cell {c} ({:?}): non-positive measure {m:e}",
                cm.types[c]
            ));
        }
        if !mixed.cell_is_qp(c)
            && (mixed.cell_is_curved(c) || !matches!(cm.types[c], CellType::Tri | CellType::Tet))
        {
            let sj = crate::meshing::pml_geom::mixed_cell_scaled_jacobian_min(cm, mixed, c);
            if !(sj.is_finite() && sj > 0.0) {
                return Err(format!(
                    "cell {c} ({:?}): inverted (min scaled Jacobian {sj:e})",
                    cm.types[c]
                ));
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mixed_2d_tri_and_quad_conforming_and_curved_edges() {
        // Left cell: Tri (0, 1, 2); Right cell: Quad (1, 3, 4, 2) sharing edge (1, 2).
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [2.0, 0.0], [2.0, 1.0]];
        cm.push_cell(CellType::Tri, &[0, 1, 2], 1);
        cm.push_cell(CellType::Quad, &[1, 3, 4, 2], 2);
        cm.push_facet(&[0, 1], 1);
        cm.push_facet(&[1, 3], 1);
        cm.push_facet(&[3, 4], 2);
        cm.push_facet(&[4, 2], 3);
        cm.push_facet(&[2, 0], 4);
        // Interior interface facet (shared by 2 cells -> not exterior)
        cm.push_facet(&[1, 2], 5);
        cm.set_edge_nodes([([1, 2], [1.05, 0.5])]);
        cm.set_quad_face_nodes([([1, 3, 4, 2], [1.52, 0.5])]);

        assert!(!cm.is_pure_simplex());
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        assert!(!md.is_pure_simplex());
        assert_eq!(md.n_cells(), 2);
        assert_eq!(md.n_edges(), 6);
        assert_eq!(
            md.exterior_facets,
            vec![true, true, true, true, true, false]
        );

        let e_shared = md.edge_index(1, 2).unwrap();
        assert_eq!(md.edge_node(e_shared), Some([1.05, 0.5, 0.0]));
        assert_eq!(md.quad_face_node(1), Some([1.52, 0.5, 0.0]));
        assert!(md.cell_is_curved(0));
        assert!(md.cell_is_curved(1));
    }

    #[test]
    fn mixed_3d_tet_prism_hex_d3_and_d4_orientations_and_conformity() {
        // Build a conforming Tet <-> Prism <-> Hex chain:
        // Hex on [0,1]x[0,1]x[0,1] (vertices 0..8),
        // Prism sharing x=1 quad face (1, 2, 6, 5) with triangle base (1, 8, 2) and top (5, 9, 6),
        // Tet sharing top tri face (5, 9, 6) with apex 10 at (1.3, 0.3, 2.0).
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0], // 0
            [1.0, 0.0, 0.0], // 1
            [1.0, 1.0, 0.0], // 2
            [0.0, 1.0, 0.0], // 3
            [0.0, 0.0, 1.0], // 4
            [1.0, 0.0, 1.0], // 5
            [1.0, 1.0, 1.0], // 6
            [0.0, 1.0, 1.0], // 7
            [2.0, 0.0, 0.0], // 8
            [2.0, 0.0, 1.0], // 9
            [1.3, 0.3, 2.0], // 10
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
        cm.push_cell(CellType::Tet, &[5, 9, 6, 10], 3);
        cm.push_facet(&[0, 3, 2, 1], 1);
        cm.push_facet(&[5, 9, 10], 2);
        // Shared interior quad face as sheet facet -> exterior_facets == false
        cm.push_facet(&[1, 2, 6, 5], 9);

        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        assert_eq!(md.n_cells(), 3);
        assert_eq!(md.exterior_facets, vec![true, true, false]);

        // Verify Hex and Prism agree on the shared Quad face ID and canonical cyclic vertices!
        let hex_qf_pos = HEX_QUAD_FACES
            .iter()
            .position(|f| *f == [1, 2, 6, 5])
            .unwrap();
        let prism_qf_pos = PRISM_QUAD_FACES
            .iter()
            .position(|f| *f == [2, 0, 3, 5])
            .unwrap();
        let qf_hex = md.cell_quad_face_ids(0)[hex_qf_pos];
        let qf_prism = md.cell_quad_face_ids(1)[prism_qf_pos];
        assert_eq!(qf_hex, qf_prism);

        let hex_vs = md.cell(0);
        let prism_vs = md.cell(1);
        let hex_local_q = HEX_QUAD_FACES[hex_qf_pos].map(|i| hex_vs[i]);
        let prism_local_q = PRISM_QUAD_FACES[prism_qf_pos].map(|i| prism_vs[i]);
        let canon_from_hex = d4_apply(md.cell_quad_dihedrals(0)[hex_qf_pos], hex_local_q);
        let canon_from_prism = d4_apply(md.cell_quad_dihedrals(1)[prism_qf_pos], prism_local_q);
        assert_eq!(canon_from_hex, canon_from_prism);
        assert_eq!(canon_from_hex, md.quad_faces[qf_hex as usize]);

        // Verify Prism and Tet agree on the shared Tri face ID and canonical D3 vertices!
        let prism_tf = md.cell_tri_face_ids(1)[1]; // top tri [3, 4, 5] -> [5, 9, 6]
        let tet_tf_pos = TET_TRI_FACES.iter().position(|f| *f == [0, 1, 2]).unwrap();
        let tet_tf = md.cell_tri_face_ids(2)[tet_tf_pos];
        assert_eq!(prism_tf, tet_tf);
        let prism_local_t = PRISM_TRI_FACES[1].map(|i| prism_vs[i]);
        let tet_vs = md.cell(2);
        let tet_local_t = TET_TRI_FACES[tet_tf_pos].map(|i| tet_vs[i]);
        assert_eq!(
            d3_apply(md.cell_tri_perms(1)[1], prism_local_t),
            d3_apply(md.cell_tri_perms(2)[tet_tf_pos], tet_local_t)
        );
    }

    #[test]
    fn validate_conforming_rejects_tri_to_quad_contact() {
        // Non-conforming mesh: a Hex sharing half of its x=1 Quad face (1, 2, 6, 5) with a Tet!
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [2.0, 0.5, 0.5],
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(CellType::Tet, &[1, 2, 6, 8], 2);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let err = md.validate_conforming().unwrap_err();
        assert!(err.contains("Tri-to-Quad"), "unexpected error: {err}");
    }

    #[test]
    fn mixed_discretisation_round_trips_cell_mesh_2d_and_3d_losslessly() {
        // 2D Tri + Quad with curved edge & curved quad center & qp_edge
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![
            [0.0, 0.0],
            [1.0, 0.0],
            [0.0, 1.0],
            [2.0, 0.0],
            [2.0, 1.0],
            [1.0, 1.0],
        ];
        cm2.push_cell(CellType::Tri, &[0, 1, 2], 1);
        cm2.push_cell(CellType::Quad, &[1, 3, 4, 5], 2);
        cm2.push_facet(&[0, 1], 10);
        cm2.push_facet(&[1, 3], 11);
        cm2.set_edge_nodes([([0, 1], [0.5, 0.01]), ([1, 3], [1.5, 0.02])]);
        cm2.set_quad_face_nodes([([1, 3, 4, 5], [1.51, 0.51])]);
        cm2.qp_edges = vec![[0, 1]];
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let back2 = md2.to_cell_mesh::<2>().unwrap();
        assert_eq!(back2, cm2);

        // 3D Hex + Prism + Tet with curved quad center, curved edge, and qp_edge
        let mut cm3 = CellMesh::<3>::new();
        cm3.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [2.0, 0.0, 0.0],
            [2.0, 0.0, 1.0],
            [1.3, 0.3, 2.0],
        ];
        cm3.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm3.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
        cm3.push_cell(CellType::Tet, &[5, 9, 6, 10], 3);
        cm3.push_facet(&[0, 3, 2, 1], 1);
        cm3.push_facet(&[5, 9, 10], 2);
        cm3.set_edge_nodes([([0, 1], [0.5, -0.02, 0.0]), ([5, 9], [1.5, 0.01, 1.0])]);
        cm3.set_quad_face_nodes([([0, 1, 2, 3], [0.5, 0.5, -0.01])]);
        cm3.qp_edges = vec![[5, 9]];
        let md3 = MixedDiscretisation::from_cell_mesh(&cm3).unwrap();
        assert_eq!(
            md3.max_lagrange_nloc(crate::fem_mixed::LagrangeSpace::Order2Serendipity),
            20
        );
        let back3 = md3.to_cell_mesh::<3>().unwrap();
        assert_eq!(back3, cm3);
        md2.check().unwrap();
        md3.check().unwrap();
        assert_eq!(md3.edge_node_list().len(), 2);
        assert_eq!(md3.qp_edge_list(), vec![[5, 9]]);
        assert_eq!(md3.quad_face_node_list().len(), 1);
        assert_eq!(md3.n_dofs_lagrange(1), md3.n_points());
        assert_eq!(
            md3.dof_coordinates_lagrange(2).len(),
            md3.n_dofs_lagrange(2) * 3
        );
        let mut bad = md3.clone();
        bad.points[0] = f64::NAN;
        assert!(bad.check().is_err());

        assert_eq!(md3.exterior_facets(), vec![true, true]);
        cm3.push_facet(&[5, 9, 6], 3);
        let md3_int = MixedDiscretisation::from_cell_mesh(&cm3).unwrap();
        assert_eq!(md3_int.exterior_facets(), vec![true, true, false]);
    }

    #[test]
    fn mixed_ho_geom_round_trips_2d_and_3d_and_mixed_order_isoparametric_cell() {
        use crate::fem_mixed::IsoparametricCell;
        use crate::hp::geom::{
            edge_interior_nodes_01, quad_face_interior_nodes_01, tri_face_interior_bary,
        };

        // 2D Tri + Quad with p = 4 high-order geometry on the shared edge and face interiors.
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [2.0, 0.0], [2.0, 1.0]];
        cm2.push_cell(CellType::Tri, &[0, 1, 2], 1);
        cm2.push_cell(CellType::Quad, &[1, 3, 4, 2], 2);
        let te = edge_interior_nodes_01(4);
        let tb = tri_face_interior_bary(4);
        let quv = quad_face_interior_nodes_01(4);
        let mut ho2 = HighOrderGeom::<2>::default();
        ho2.edge_nodes.push((
            [1, 2],
            4,
            te.iter()
                .map(|&t| [1.0 + 0.04 * (std::f64::consts::PI * t).sin(), t])
                .collect(),
        ));
        ho2.tri_face_nodes.push((
            [0, 1, 2],
            4,
            tb.iter()
                .map(|&l| [l[1] + l[2], l[2] + 0.01 * l[0]])
                .collect(),
        ));
        ho2.quad_face_nodes.push((
            [1, 3, 4, 2],
            4,
            quv.iter()
                .map(|&[u, v]| [1.0 + u, v + 0.02 * u * (1.0 - u) * v * (1.0 - v)])
                .collect(),
        ));
        cm2.set_ho_geom(ho2);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        assert_eq!(md2.cell_geom_order(0), 4);
        assert_eq!(md2.cell_geom_order(1), 4);
        assert!(md2.cell_is_curved(0) && md2.cell_is_curved(1));
        assert_eq!(md2.to_cell_mesh::<2>().unwrap(), cm2);

        // 3D mixed-order Hex (legacy order-2 edge + ho_geom order-4 edge + order-4 quad face).
        let mut cm3 = CellMesh::<3>::new();
        cm3.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        cm3.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm3.set_edge_nodes([([2, 3], [0.5, 1.03, 0.0])]);
        let mut ho3 = HighOrderGeom::<3>::default();
        ho3.edge_nodes.push((
            [0, 1],
            4,
            te.iter()
                .map(|&t| [t, -0.04 * t * (1.0 - t) * (1.0 + t), 0.0])
                .collect(),
        ));
        cm3.set_ho_geom(ho3);
        let md3 = MixedDiscretisation::from_cell_mesh(&cm3).unwrap();
        assert_eq!(md3.cell_geom_order(0), 4);
        assert_eq!(md3.to_cell_mesh::<3>().unwrap(), cm3);
        let iso = IsoparametricCell::from_mesh(&md3, 0);
        assert_eq!(iso.geom_order(), 4);
        assert!(iso.ho.is_some());
        // Verify legacy order-2 edge midpoint is reproduced to machine precision alongside order-4 edge.
        let mid23 = iso.eval(&[0.0, 1.0, -1.0]).x;
        assert!((mid23[1] - 1.03).abs() < 1e-13);
        // Verify order-4 edge node at t = te[0] is reproduced to machine precision.
        let pt01 = iso.eval(&[2.0 * te[0] - 1.0, -1.0, -1.0]).x;
        let exp01 = -0.04 * te[0] * (1.0 - te[0]) * (1.0 + te[0]);
        assert!((pt01[1] - exp01).abs() < 1e-13);
        assert!(iso.measure() > 0.9 && iso.measure() < 1.1);
    }
}
