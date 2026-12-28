// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order oriented hierarchical `hp` finite-element core (`H¹` and `H(curl)`) on
//! `MixedDiscretisation` (`Tri`, `Quad`, `Tet`, `Prism`, `Hex`) up to [`MAX_HP_ORDER`] = 8.
//!
//! Follows the oriented hierarchical shape-function construction of Fuentes, Keith, Demkowicz,
//! and Nagaraj (`arXiv:1504.03025`) so shared entities agree across edge orientations, `D_3`
//! triangular face permutations, and `D_4` quadrilateral face dihedral symmetries, while
//! preserving the exact de Rham sequence `\nabla H¹_p \subset H(\text{curl})_p`.
//!
//! Built completely alongside existing order-1/2 element modules (`fem`, `fem_mixed`, `edge_mixed`)
//! so order 1 and 2 behavior remains untouched until explicitly promoted in later phases.

use crate::mesh::cells::CellType;
use crate::mesh::mixed::{
    cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, d3_perm_for_keys,
    d4_dihedral_for_keys, MixedDiscretisation,
};

pub mod assemble;
pub mod condense;
pub mod dofmap;
pub mod geom;
pub mod h1;
pub mod hcurl;
pub mod pmg;
pub mod poly;
pub mod quad;

/// Maximum polynomial order supported by `femcore::hp` (`1..=8`).
pub const MAX_HP_ORDER: usize = 8;

/// Finite-element space family supported by `femcore::hp`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum HpSpace {
    H1,
    HCurl,
}

/// Polynomial orders assigned to the topological entities of a single cell.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CellOrders {
    pub edges: [u8; 12],
    pub tri_faces: [u8; 4],
    pub quad_faces: [u8; 6],
    pub cell: u8,
}

impl CellOrders {
    /// Assigns uniform polynomial order `order` (`1..=MAX_HP_ORDER`) to every entity of a cell.
    pub fn uniform(order: u8) -> Self {
        assert!(
            order >= 1 && (order as usize) <= MAX_HP_ORDER,
            "hp order {order} out of supported range 1..={MAX_HP_ORDER}"
        );
        Self {
            edges: [order; 12],
            tri_faces: [order; 4],
            quad_faces: [order; 6],
            cell: order,
        }
    }
}

/// Orientation of the boundary entities of one cell relative to canonical global vertex keys.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CellOrientation {
    /// `+1` if local edge `(la, lb)` satisfies `key(la) < key(lb)`, else `-1`.
    pub edge_signs: [i8; 12],
    /// `D_3` permutation index (`0..6`) sorting local tri face `(v0, v1, v2)` by key.
    pub tri_perms: [u8; 4],
    /// `D_4` dihedral index (`0..8`) canonicalising cyclic quad face `(v0, v1, v2, v3)` by key.
    pub quad_dihedrals: [u8; 6],
}

impl CellOrientation {
    /// Reference (trivial) entity orientations matching canonical local vertex order.
    pub const fn identity() -> Self {
        Self {
            edge_signs: [1; 12],
            tri_perms: [0; 4],
            quad_dihedrals: [0; 6],
        }
    }

    /// Computes canonical entity orientations for a cell from its raw vertex IDs (`vkey[v] = v`).
    pub fn from_cell_vertices(ct: CellType, vs: &[u32]) -> Self {
        let mut edge_signs = [1i8; 12];
        for (idx, &(la, lb)) in cell_local_edges(ct).iter().enumerate() {
            edge_signs[idx] = if vs[la] < vs[lb] { 1 } else { -1 };
        }

        let mut tri_perms = [0u8; 4];
        for (idx, lf) in cell_local_tri_faces(ct).iter().enumerate() {
            tri_perms[idx] = d3_perm_for_keys([vs[lf[0]], vs[lf[1]], vs[lf[2]]]);
        }

        let mut quad_dihedrals = [0u8; 6];
        for (idx, lq) in cell_local_quad_faces(ct).iter().enumerate() {
            quad_dihedrals[idx] =
                d4_dihedral_for_keys([vs[lq[0]], vs[lq[1]], vs[lq[2]], vs[lq[3]]]);
        }

        Self {
            edge_signs,
            tri_perms,
            quad_dihedrals,
        }
    }

    /// Computes canonical entity orientations for cell `c` using deterministic composite vertex keys `(vkey[v], v)`.
    pub fn from_mesh(mesh: &MixedDiscretisation, c: usize, vkey: &[u32]) -> Self {
        let ct = mesh.cell_type(c);
        let vs = mesh.cell(c);
        let key_of = |v: u32| -> (u32, u32) { (vkey[v as usize], v) };

        let mut edge_signs = [1i8; 12];
        for (idx, &(la, lb)) in cell_local_edges(ct).iter().enumerate() {
            edge_signs[idx] = if key_of(vs[la]) < key_of(vs[lb]) {
                1
            } else {
                -1
            };
        }

        let mut tri_perms = [0u8; 4];
        for (idx, lf) in cell_local_tri_faces(ct).iter().enumerate() {
            tri_perms[idx] =
                d3_perm_for_keys([key_of(vs[lf[0]]), key_of(vs[lf[1]]), key_of(vs[lf[2]])]);
        }

        let mut quad_dihedrals = [0u8; 6];
        for (idx, lq) in cell_local_quad_faces(ct).iter().enumerate() {
            quad_dihedrals[idx] = d4_dihedral_for_keys([
                key_of(vs[lq[0]]),
                key_of(vs[lq[1]]),
                key_of(vs[lq[2]]),
                key_of(vs[lq[3]]),
            ]);
        }

        Self {
            edge_signs,
            tri_perms,
            quad_dihedrals,
        }
    }
}

/// Global polynomial-order specification across all entities of a [`MixedDiscretisation`],
/// enforcing the minimum rule on shared edges and faces for exact `p`-conformity.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HpOrderSpec {
    pub edge_orders: Vec<u8>,
    pub tri_face_orders: Vec<u8>,
    pub quad_face_orders: Vec<u8>,
    pub cell_orders: Vec<u8>,
}

impl HpOrderSpec {
    /// Assigns uniform polynomial order `order` (`1..=MAX_HP_ORDER`) everywhere on `mesh`.
    pub fn uniform(mesh: &MixedDiscretisation, order: u8) -> Self {
        assert!(
            order >= 1 && (order as usize) <= MAX_HP_ORDER,
            "hp order {order} out of supported range 1..={MAX_HP_ORDER}"
        );
        Self {
            edge_orders: vec![order; mesh.n_edges()],
            tri_face_orders: vec![order; mesh.n_tri_faces()],
            quad_face_orders: vec![order; mesh.n_quad_faces()],
            cell_orders: vec![order; mesh.n_cells()],
        }
    }

    /// Builds a conforming variable-order specification from per-cell orders using the minimum rule
    /// (`entity_order = min` over all incident cells).
    pub fn from_cell_orders(mesh: &MixedDiscretisation, cell_orders: Vec<u8>) -> Self {
        assert_eq!(cell_orders.len(), mesh.n_cells());
        for &p in &cell_orders {
            assert!(
                p >= 1 && (p as usize) <= MAX_HP_ORDER,
                "hp order {p} out of supported range 1..={MAX_HP_ORDER}"
            );
        }
        let mut edge_orders = vec![u8::MAX; mesh.n_edges()];
        let mut tri_face_orders = vec![u8::MAX; mesh.n_tri_faces()];
        let mut quad_face_orders = vec![u8::MAX; mesh.n_quad_faces()];
        for (c, &pc) in cell_orders.iter().enumerate() {
            for &eid in mesh.cell_edge_ids(c) {
                let slot = &mut edge_orders[eid as usize];
                if pc < *slot {
                    *slot = pc;
                }
            }
            if mesh.dim == 3 {
                for &tf in mesh.cell_tri_face_ids(c) {
                    let slot = &mut tri_face_orders[tf as usize];
                    if pc < *slot {
                        *slot = pc;
                    }
                }
                for &qf in mesh.cell_quad_face_ids(c) {
                    let slot = &mut quad_face_orders[qf as usize];
                    if pc < *slot {
                        *slot = pc;
                    }
                }
            }
        }
        for v in &mut edge_orders {
            if *v == u8::MAX {
                *v = 1;
            }
        }
        for v in &mut tri_face_orders {
            if *v == u8::MAX {
                *v = 1;
            }
        }
        for v in &mut quad_face_orders {
            if *v == u8::MAX {
                *v = 1;
            }
        }
        Self {
            edge_orders,
            tri_face_orders,
            quad_face_orders,
            cell_orders,
        }
    }

    /// Extracts local [`CellOrders`] for cell `c`.
    pub fn cell_orders(&self, mesh: &MixedDiscretisation, c: usize) -> CellOrders {
        let mut out = CellOrders::uniform(self.cell_orders[c]);
        for (i, &eid) in mesh.cell_edge_ids(c).iter().enumerate() {
            out.edges[i] = self.edge_orders[eid as usize];
        }
        if mesh.dim == 3 {
            for (i, &tf) in mesh.cell_tri_face_ids(c).iter().enumerate() {
                out.tri_faces[i] = self.tri_face_orders[tf as usize];
            }
            for (i, &qf) in mesh.cell_quad_face_ids(c).iter().enumerate() {
                out.quad_faces[i] = self.quad_face_orders[qf as usize];
            }
        }
        out
    }
}

/// Computes conforming per-cell polynomial orders for edge- and material-graded `hp` meshes.
///
/// - **High-weight contrast (`w_max / w_min >= 1.35`, `max_order >= 3`):** every high-weight cell
///   (`w_c >= 0.75 * w_max`) and its 1-ring vertex-adjacent interface halo (cells sharing at least
///   one vertex with a high-weight cell) receives `max_order`, preventing `min(p_left, p_right)`
///   order drops on sharp material edges and corners. Outer low-weight bulk cells
///   (`w_max / w_c.max(1e-12) >= 1.35`) receive `(max_order - 1).max(2)`.
/// - **Uniform weights (`w_max / w_min < 1.35`, `max_order >= 3`):** smooth bulk cells receive
///   `max_order`, while tiny corner-adjacent cells (`diameter < 0.35 * median_diameter`) receive
///   `(max_order - 1).max(2)`.
/// - For `max_order <= 2`, returns uniform `max_order` across all cells.
pub fn compute_hp_edge_graded_orders(
    mesh: &MixedDiscretisation,
    max_order: u8,
    cell_index_weights: &[f64],
) -> Vec<u8> {
    assert!(
        max_order >= 1 && (max_order as usize) <= MAX_HP_ORDER,
        "hp order {max_order} out of supported range 1..={MAX_HP_ORDER}"
    );
    let nc = mesh.n_cells();
    assert_eq!(
        cell_index_weights.len(),
        nc,
        "cell_index_weights length must match mesh.n_cells()"
    );
    if nc == 0 {
        return Vec::new();
    }
    if max_order <= 2 {
        return vec![max_order; nc];
    }

    let p_low = (max_order - 1).max(2);
    let w_max = cell_index_weights
        .iter()
        .copied()
        .filter(|w| w.is_finite() && *w >= 0.0)
        .fold(0.0_f64, f64::max);
    let w_min = cell_index_weights
        .iter()
        .copied()
        .filter(|w| w.is_finite() && *w >= 0.0)
        .fold(f64::INFINITY, f64::min);

    if w_max > 0.0 && (w_max / w_min.max(1e-12)) >= 1.35 {
        let thresh = 0.75 * w_max;
        let np = mesh.n_points();
        let mut in_high_vert = vec![false; np];
        for (c, &wc) in cell_index_weights.iter().enumerate() {
            if wc >= thresh {
                for &v in mesh.cell(c) {
                    in_high_vert[v as usize] = true;
                }
            }
        }
        return (0..nc)
            .map(|c| {
                let wc = cell_index_weights[c];
                let in_core_or_halo =
                    wc >= thresh || mesh.cell(c).iter().any(|&v| in_high_vert[v as usize]);
                if in_core_or_halo {
                    max_order
                } else if w_max / wc.max(1e-12) >= 1.35 {
                    p_low
                } else {
                    max_order
                }
            })
            .collect();
    }

    // Uniform-weight case: lower order on tiny corner-adjacent cells (< 0.35 * median diameter).
    let dim = mesh.dim;
    let mut diams = Vec::with_capacity(nc);
    for c in 0..nc {
        let ct = mesh.cell_type(c);
        let vs = mesh.cell(c);
        let mut d_max = 0.0_f64;
        for &(a, b) in cell_local_edges(ct) {
            let va = vs[a] as usize * dim;
            let vb = vs[b] as usize * dim;
            let mut s = 0.0_f64;
            for k in 0..dim {
                let dk = mesh.points[va + k] - mesh.points[vb + k];
                s += dk * dk;
            }
            d_max = d_max.max(s.sqrt());
        }
        diams.push(d_max);
    }
    let mut sorted = diams.clone();
    sorted.sort_by(f64::total_cmp);
    let median = if nc % 2 == 1 {
        sorted[nc / 2]
    } else {
        0.5 * (sorted[nc / 2 - 1] + sorted[nc / 2])
    };
    let cutoff = 0.35 * median;
    diams
        .into_iter()
        .map(|d| if d < cutoff { p_low } else { max_order })
        .collect()
}

/// Quadrature rule on a reference cell (`Tri`, `Quad`, `Tet`, `Prism`, `Hex`) of arbitrary polynomial degree.
#[derive(Clone, Debug)]
pub struct HpQuadRule {
    pub cell_type: CellType,
    pub pts: Vec<[f64; 3]>,
    pub w: Vec<f64>,
}

/// Reference `H¹` basis values `\hat{\phi}_a` and reference gradients `\hat{\nabla}\hat{\phi}_a` at one point.
#[derive(Clone, Debug)]
pub struct HpH1Eval {
    pub val: Vec<f64>,
    pub grad: Vec<[f64; 3]>,
}

/// Reference `H(curl)` basis values `\hat{\mathbf{w}}_a` and reference curls `\hat{\nabla}\times\hat{\mathbf{w}}_a` at one point.
#[derive(Clone, Debug)]
pub struct HpCurlEval {
    pub val: Vec<[f64; 3]>,
    pub curl: Vec<[f64; 3]>,
}

/// Per-entity local DOF counts for a single cell under either `H¹` or `H(curl)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EntityCounts {
    pub n_vertices: usize,
    pub edge_counts: [usize; 12],
    pub n_edge_dofs: usize,
    pub tri_face_counts: [usize; 4],
    pub n_tri_face_dofs: usize,
    pub quad_face_counts: [usize; 6],
    pub n_quad_face_dofs: usize,
    pub n_cell_dofs: usize,
    pub total: usize,
}

#[inline]
fn tri_face_h1_count(p: usize) -> usize {
    if p >= 3 {
        (p - 1) * (p - 2) / 2
    } else {
        0
    }
}

#[inline]
fn quad_face_h1_count(p: usize) -> usize {
    if p >= 2 {
        (p - 1) * (p - 1)
    } else {
        0
    }
}

#[inline]
fn tri_face_hcurl_count(p: usize) -> usize {
    if p >= 2 {
        p * (p - 1)
    } else {
        0
    }
}

#[inline]
fn quad_face_hcurl_count(p: usize) -> usize {
    if p >= 2 {
        2 * p * (p - 1)
    } else {
        0
    }
}

/// Returns per-entity and total local DOF counts for `H¹` on `ct` with `ord`.
pub fn h1_entity_counts(ct: CellType, ord: &CellOrders) -> EntityCounts {
    let nv = ct.nv();
    let ne = cell_local_edges(ct).len();
    let ntf = cell_local_tri_faces(ct).len();
    let nqf = cell_local_quad_faces(ct).len();
    let pc = ord.cell as usize;

    let mut edge_counts = [0usize; 12];
    let mut n_edge_dofs = 0;
    for i in 0..ne {
        let c = (ord.edges[i] as usize).saturating_sub(1);
        edge_counts[i] = c;
        n_edge_dofs += c;
    }
    let mut tri_face_counts = [0usize; 4];
    let mut n_tri_face_dofs = 0;
    for i in 0..ntf {
        let c = tri_face_h1_count(ord.tri_faces[i] as usize);
        tri_face_counts[i] = c;
        n_tri_face_dofs += c;
    }
    let mut quad_face_counts = [0usize; 6];
    let mut n_quad_face_dofs = 0;
    for i in 0..nqf {
        let c = quad_face_h1_count(ord.quad_faces[i] as usize);
        quad_face_counts[i] = c;
        n_quad_face_dofs += c;
    }
    let n_cell_dofs = match ct {
        CellType::Tri => tri_face_h1_count(pc),
        CellType::Quad => quad_face_h1_count(pc),
        CellType::Tet => {
            if pc >= 4 {
                (pc - 1) * (pc - 2) * (pc - 3) / 6
            } else {
                0
            }
        }
        CellType::Prism => tri_face_h1_count(pc) * pc.saturating_sub(1),
        CellType::Hex => pc.saturating_sub(1).pow(3),
    };
    let total = nv + n_edge_dofs + n_tri_face_dofs + n_quad_face_dofs + n_cell_dofs;
    EntityCounts {
        n_vertices: nv,
        edge_counts,
        n_edge_dofs,
        tri_face_counts,
        n_tri_face_dofs,
        quad_face_counts,
        n_quad_face_dofs,
        n_cell_dofs,
        total,
    }
}

/// Returns per-entity and total local DOF counts for `H(curl)` on `ct` with `ord`.
pub fn hcurl_entity_counts(ct: CellType, ord: &CellOrders) -> EntityCounts {
    let ne = cell_local_edges(ct).len();
    let ntf = cell_local_tri_faces(ct).len();
    let nqf = cell_local_quad_faces(ct).len();
    let pc = ord.cell as usize;

    let mut edge_counts = [0usize; 12];
    let mut n_edge_dofs = 0;
    for i in 0..ne {
        let c = ord.edges[i] as usize;
        edge_counts[i] = c;
        n_edge_dofs += c;
    }
    let mut tri_face_counts = [0usize; 4];
    let mut n_tri_face_dofs = 0;
    for i in 0..ntf {
        let c = tri_face_hcurl_count(ord.tri_faces[i] as usize);
        tri_face_counts[i] = c;
        n_tri_face_dofs += c;
    }
    let mut quad_face_counts = [0usize; 6];
    let mut n_quad_face_dofs = 0;
    for i in 0..nqf {
        let c = quad_face_hcurl_count(ord.quad_faces[i] as usize);
        quad_face_counts[i] = c;
        n_quad_face_dofs += c;
    }
    let n_cell_dofs = match ct {
        CellType::Tri => tri_face_hcurl_count(pc),
        CellType::Quad => quad_face_hcurl_count(pc),
        CellType::Tet => {
            if pc >= 3 {
                pc * (pc - 1) * (pc - 2) / 2
            } else {
                0
            }
        }
        CellType::Prism => {
            let pm1 = pc.saturating_sub(1);
            let tri_part = if pc >= 3 { pc * pm1 * (pc - 2) / 2 } else { 0 };
            tri_part + pc * pm1 * pm1
        }
        CellType::Hex => 3 * pc * pc.saturating_sub(1) * pc.saturating_sub(1),
    };
    let total = n_edge_dofs + n_tri_face_dofs + n_quad_face_dofs + n_cell_dofs;
    EntityCounts {
        n_vertices: 0,
        edge_counts,
        n_edge_dofs,
        tri_face_counts,
        n_tri_face_dofs,
        quad_face_counts,
        n_quad_face_dofs,
        n_cell_dofs,
        total,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn entity_counts_match_fuentes_and_high_order_plan_tables() {
        // PLAN_HIGH_ORDER_3D.md Tet H¹ scalar counts -> ×3 mechanics DOFs
        for (p, h1_tet, hc_tet) in [
            (1u8, 4usize, 6usize),
            (2, 10, 20),
            (3, 20, 45),
            (4, 35, 84),
            (6, 84, 216),
            (8, 165, 440),
        ] {
            let o = CellOrders::uniform(p);
            assert_eq!(h1_entity_counts(CellType::Tet, &o).total, h1_tet);
            assert_eq!(hcurl_entity_counts(CellType::Tet, &o).total, hc_tet);
        }
        assert_eq!(
            h1_entity_counts(CellType::Prism, &CellOrders::uniform(2)).total,
            18
        );
        assert_eq!(
            h1_entity_counts(CellType::Hex, &CellOrders::uniform(2)).total,
            27
        );
        assert_eq!(
            hcurl_entity_counts(CellType::Prism, &CellOrders::uniform(2)).total,
            36
        );
        assert_eq!(
            hcurl_entity_counts(CellType::Hex, &CellOrders::uniform(2)).total,
            54
        );
    }

    fn csr_inf_norm(m: &crate::linalg::csr::RCsr) -> f64 {
        (0..m.nrows())
            .map(|r| m.row(r).1.iter().map(|v| v.abs()).sum::<f64>())
            .fold(0.0, f64::max)
    }

    fn build_graded_3x3x3_test_mesh(use_prism: bool) -> MixedDiscretisation {
        use crate::mesh::cells::CellMesh;
        // 5-interval symmetric grid around [-0.5, 0.5] dielectric core inside [-1, 1]^3.
        let b = [-1.0, -0.575, -0.5, 0.5, 0.575, 1.0];
        let n = b.len() - 1;
        let idx =
            |i: usize, j: usize, k: usize| -> u32 { ((k * (n + 1) + j) * (n + 1) + i) as u32 };
        let mut cm = CellMesh::<3>::new();
        for &z in &b {
            for &y in &b {
                for &x in &b {
                    cm.points.push([x, y, z]);
                }
            }
        }
        for k in 0..n {
            let zc = 0.5 * (b[k] + b[k + 1]);
            for j in 0..n {
                let yc = 0.5 * (b[j] + b[j + 1]);
                for i in 0..n {
                    let xc = 0.5 * (b[i] + b[i + 1]);
                    let lbl = if xc.abs() < 0.5 && yc.abs() < 0.5 && zc.abs() < 0.5 {
                        2
                    } else {
                        1
                    };
                    if use_prism {
                        let (a0, b0, c0, d0) = (
                            idx(i, j, k),
                            idx(i + 1, j, k),
                            idx(i + 1, j + 1, k),
                            idx(i, j + 1, k),
                        );
                        let (a1, b1, c1, d1) = (
                            idx(i, j, k + 1),
                            idx(i + 1, j, k + 1),
                            idx(i + 1, j + 1, k + 1),
                            idx(i, j + 1, k + 1),
                        );
                        cm.push_cell(CellType::Prism, &[a0, b0, c0, a1, b1, c1], lbl);
                        cm.push_cell(CellType::Prism, &[a0, c0, d0, a1, c1, d1], lbl);
                    } else {
                        cm.push_cell(
                            CellType::Hex,
                            &[
                                idx(i, j, k),
                                idx(i + 1, j, k),
                                idx(i + 1, j + 1, k),
                                idx(i, j + 1, k),
                                idx(i, j, k + 1),
                                idx(i + 1, j, k + 1),
                                idx(i + 1, j + 1, k + 1),
                                idx(i, j + 1, k + 1),
                            ],
                            lbl,
                        );
                    }
                }
            }
        }
        MixedDiscretisation::from_cell_mesh(&cm).unwrap()
    }

    #[test]
    fn edge_graded_orders_exact_sequence_hex_and_prism() {
        for use_prism in [false, true] {
            let md = build_graded_3x3x3_test_mesh(use_prism);
            let weights: Vec<f64> = md
                .cell_labels
                .iter()
                .map(|&l| if l == 2 { 12.1_f64.sqrt() } else { 1.0 })
                .collect();
            for p_max in [3u8, 4] {
                let orders = compute_hp_edge_graded_orders(&md, p_max, &weights);
                let p_low = p_max - 1;
                if !use_prism {
                    // 1-ring halo around central 1x1x1 dielectric cell = 3^3 = 27 Hex cells at p_max;
                    // outer 125 - 27 = 98 air cells at p_max - 1.
                    assert_eq!(orders.iter().filter(|&&p| p == p_max).count(), 27);
                    assert_eq!(orders.iter().filter(|&&p| p == p_low).count(), 98);
                } else {
                    assert!(orders.contains(&p_max) && orders.contains(&p_low));
                }
                let spec = HpOrderSpec::from_cell_orders(&md, orders);
                let h1 = dofmap::HpDofMap::new(&md, HpSpace::H1, spec.clone());
                let hc = dofmap::HpDofMap::new(&md, HpSpace::HCurl, spec);
                let eps: Vec<f64> = md
                    .cell_labels
                    .iter()
                    .map(|&l| if l == 2 { 12.1 } else { 1.0 })
                    .collect();
                let inv_mu = vec![1.0; md.n_cells()];
                let (s, _) = assemble::assemble_hcurl_3d(&md, &hc, &inv_mu, &eps);
                let g = dofmap::hp_gradient_matrix(&md, &h1, &hc).unwrap();
                let sg = csr_inf_norm(&s.matmul(&g));
                let s_sc = csr_inf_norm(&s).max(1.0);
                assert!(
                    sg < 1e-12 * s_sc,
                    "prism={use_prism} p={p_max} ||S*G||/||S|| = {:e}",
                    sg / s_sc
                );
            }
            // Uniform weights branch lowers order on tiny corner-adjacent cells only.
            let uni_w = vec![1.0; md.n_cells()];
            let uni_ord = compute_hp_edge_graded_orders(&md, 4, &uni_w);
            assert!(uni_ord.iter().all(|&p| p == 3 || p == 4));
            assert!(uni_ord.contains(&4));
        }
    }
}
