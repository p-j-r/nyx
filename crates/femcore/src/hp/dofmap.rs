// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Global `HpDofMap`, variable-order `p`-conformity, boundary DOF extraction, Floquet-periodic
//! entity pairing, and deduplicated global discrete-gradient assembly for `femcore::hp`.
//!
//! Global DOF numbering is contiguous by entity kind:
//! `[vertices (H¹ only) | edges | tri_faces | quad_faces | cell_interiors]`,
//! so every entity owns a contiguous `std::ops::Range<usize>` of global DOFs and every cell's
//! local DOF list matches [`h1_entity_counts`] / [`hcurl_entity_counts`] order.

use crate::edge_mixed::ned_periodic_vkey;
use crate::hp::{
    h1_entity_counts, hcurl_entity_counts, CellOrders, CellOrientation, HpOrderSpec, HpSpace,
    MAX_HP_ORDER,
};
use crate::linalg::csr::{Coo, Csr, C};
use crate::mesh::cells::CellType;
use crate::mesh::mixed::{
    d3_perm_for_keys, d4_dihedral_for_keys, FacetType, MixedDiscretisation, QUAD_EDGES, TRI_EDGES,
};
use crate::periodic::phase_factor;
use std::collections::{BTreeSet, HashMap};
use std::ops::Range;

#[inline]
fn assert_order(p: u8) {
    assert!(
        p >= 1 && (p as usize) <= MAX_HP_ORDER,
        "hp order {p} out of supported range 1..={MAX_HP_ORDER}"
    );
}

#[inline]
fn entity_edge_count(space: HpSpace, p: u8) -> usize {
    match space {
        HpSpace::H1 => (p as usize) - 1,
        HpSpace::HCurl => p as usize,
    }
}

#[inline]
fn entity_tri_face_count(space: HpSpace, p: u8) -> usize {
    let ord = CellOrders::uniform(p);
    match space {
        HpSpace::H1 => h1_entity_counts(CellType::Tri, &ord).n_cell_dofs,
        HpSpace::HCurl => hcurl_entity_counts(CellType::Tri, &ord).n_cell_dofs,
    }
}

#[inline]
fn entity_quad_face_count(space: HpSpace, p: u8) -> usize {
    let ord = CellOrders::uniform(p);
    match space {
        HpSpace::H1 => h1_entity_counts(CellType::Quad, &ord).n_cell_dofs,
        HpSpace::HCurl => hcurl_entity_counts(CellType::Quad, &ord).n_cell_dofs,
    }
}

#[inline]
fn entity_cell_interior_count(space: HpSpace, ct: CellType, p: u8) -> usize {
    let ord = CellOrders::uniform(p);
    match space {
        HpSpace::H1 => h1_entity_counts(ct, &ord).n_cell_dofs,
        HpSpace::HCurl => hcurl_entity_counts(ct, &ord).n_cell_dofs,
    }
}

/// Global conforming variable-order DOF numbering for `H¹` or `H(curl)` on a
/// [`MixedDiscretisation`] (`Tri`, `Quad`, `Tet`, `Prism`, `Hex`), up to [`MAX_HP_ORDER`] = 8.
///
/// Global DOFs are laid out contiguously as:
/// `[vertices (H¹ only) | edges | tri_faces | quad_faces | cell_interiors]`.
/// Shared entity orientations are determined canonically from composite vertex keys `(vkey[v], v)`
/// matching [`CellOrientation::from_mesh`].
#[derive(Clone, Debug)]
pub struct HpDofMap {
    /// Finite-element space family (`H1` or `HCurl`).
    pub space: HpSpace,
    /// Spatial dimension (`2` or `3`).
    pub dim: usize,
    /// Number of mesh vertices (`n_points`).
    pub n_vertices: usize,
    /// Number of unique mesh edges.
    pub n_edges: usize,
    /// Number of unique 3D triangular faces (`0` in 2D).
    pub n_tri_faces: usize,
    /// Number of unique 3D quadrilateral faces (`0` in 2D).
    pub n_quad_faces: usize,
    /// Total number of global DOFs.
    pub n_dofs: usize,
    /// Per-entity polynomial order specification (enforcing `p`-conformity via the minimum rule).
    pub spec: HpOrderSpec,
    /// Canonical ordering key per vertex (`vkey[v] == v` by default; periodic pairs share class roots).
    pub vkey: Vec<u32>,
    /// Precomputed canonical entity orientations per cell (`len = n_cells`).
    pub cell_orientations: Vec<CellOrientation>,
    /// CSR offsets into `cell_dofs_flat` (`len = n_cells + 1`).
    pub cell_dof_offsets: Vec<usize>,
    /// Flat global DOFs of every cell in canonical local entity order.
    pub cell_dofs_flat: Vec<usize>,
    /// Contiguous global DOF offsets per edge (`len = n_edges + 1`).
    pub edge_dof_offsets: Vec<usize>,
    /// Contiguous global DOF offsets per 3D triangular face (`len = n_tri_faces + 1`).
    pub tri_face_dof_offsets: Vec<usize>,
    /// Contiguous global DOF offsets per 3D quadrilateral face (`len = n_quad_faces + 1`).
    pub quad_face_dof_offsets: Vec<usize>,
    /// Contiguous global DOF offsets per cell interior block (`len = n_cells + 1`).
    pub cell_interior_offsets: Vec<usize>,
}

impl HpDofMap {
    /// Builds an [`HpDofMap`] with default identity vertex keys `vkey[v] = v`.
    pub fn new(mesh: &MixedDiscretisation, space: HpSpace, spec: HpOrderSpec) -> Self {
        let vkey: Vec<u32> = (0..mesh.n_points() as u32).collect();
        Self::with_vkey(mesh, space, spec, vkey)
    }

    /// Builds an [`HpDofMap`] with explicit vertex ordering keys `vkey` (e.g. from [`hp_periodic_vkey`]).
    pub fn with_vkey(
        mesh: &MixedDiscretisation,
        space: HpSpace,
        spec: HpOrderSpec,
        vkey: Vec<u32>,
    ) -> Self {
        let nv = mesh.n_points();
        let ne = mesh.n_edges();
        let ntf = mesh.n_tri_faces();
        let nqf = mesh.n_quad_faces();
        let nc = mesh.n_cells();

        assert_eq!(vkey.len(), nv, "vkey length must match mesh.n_points()");
        assert_eq!(
            spec.edge_orders.len(),
            ne,
            "spec.edge_orders length must match mesh.n_edges()"
        );
        assert_eq!(
            spec.tri_face_orders.len(),
            ntf,
            "spec.tri_face_orders length must match mesh.n_tri_faces()"
        );
        assert_eq!(
            spec.quad_face_orders.len(),
            nqf,
            "spec.quad_face_orders length must match mesh.n_quad_faces()"
        );
        assert_eq!(
            spec.cell_orders.len(),
            nc,
            "spec.cell_orders length must match mesh.n_cells()"
        );

        let mut cur = match space {
            HpSpace::H1 => nv,
            HpSpace::HCurl => 0,
        };

        let mut edge_dof_offsets = Vec::with_capacity(ne + 1);
        edge_dof_offsets.push(cur);
        for &p in &spec.edge_orders {
            assert_order(p);
            cur += entity_edge_count(space, p);
            edge_dof_offsets.push(cur);
        }

        let mut tri_face_dof_offsets = Vec::with_capacity(ntf + 1);
        tri_face_dof_offsets.push(cur);
        for &p in &spec.tri_face_orders {
            assert_order(p);
            cur += entity_tri_face_count(space, p);
            tri_face_dof_offsets.push(cur);
        }

        let mut quad_face_dof_offsets = Vec::with_capacity(nqf + 1);
        quad_face_dof_offsets.push(cur);
        for &p in &spec.quad_face_orders {
            assert_order(p);
            cur += entity_quad_face_count(space, p);
            quad_face_dof_offsets.push(cur);
        }

        let mut cell_interior_offsets = Vec::with_capacity(nc + 1);
        cell_interior_offsets.push(cur);
        for (c, &p) in spec.cell_orders.iter().enumerate() {
            assert_order(p);
            cur += entity_cell_interior_count(space, mesh.cell_type(c), p);
            cell_interior_offsets.push(cur);
        }
        let n_dofs = cur;

        let mut cell_orientations = Vec::with_capacity(nc);
        let mut cell_dof_offsets = Vec::with_capacity(nc + 1);
        cell_dof_offsets.push(0);
        let mut cell_dofs_flat = Vec::with_capacity(nc * 16);

        for c in 0..nc {
            let ct = mesh.cell_type(c);
            cell_orientations.push(CellOrientation::from_mesh(mesh, c, &vkey));

            if space == HpSpace::H1 {
                for &v in mesh.cell(c) {
                    cell_dofs_flat.push(v as usize);
                }
            }
            for &eid in mesh.cell_edge_ids(c) {
                let eu = eid as usize;
                cell_dofs_flat.extend(edge_dof_offsets[eu]..edge_dof_offsets[eu + 1]);
            }
            if mesh.dim == 3 {
                for &tf in mesh.cell_tri_face_ids(c) {
                    let tfu = tf as usize;
                    cell_dofs_flat.extend(tri_face_dof_offsets[tfu]..tri_face_dof_offsets[tfu + 1]);
                }
                for &qf in mesh.cell_quad_face_ids(c) {
                    let qfu = qf as usize;
                    cell_dofs_flat
                        .extend(quad_face_dof_offsets[qfu]..quad_face_dof_offsets[qfu + 1]);
                }
            }
            cell_dofs_flat.extend(cell_interior_offsets[c]..cell_interior_offsets[c + 1]);

            debug_assert_eq!(
                cell_dofs_flat.len() - *cell_dof_offsets.last().unwrap(),
                match space {
                    HpSpace::H1 => h1_entity_counts(ct, &spec.cell_orders(mesh, c)).total,
                    HpSpace::HCurl => hcurl_entity_counts(ct, &spec.cell_orders(mesh, c)).total,
                }
            );
            cell_dof_offsets.push(cell_dofs_flat.len());
        }

        Self {
            space,
            dim: mesh.dim,
            n_vertices: nv,
            n_edges: ne,
            n_tri_faces: ntf,
            n_quad_faces: nqf,
            n_dofs,
            spec,
            vkey,
            cell_orientations,
            cell_dof_offsets,
            cell_dofs_flat,
            edge_dof_offsets,
            tri_face_dof_offsets,
            quad_face_dof_offsets,
            cell_interior_offsets,
        }
    }

    /// Convenience constructor for uniform polynomial order `order` (`1..=MAX_HP_ORDER`) with identity `vkey`.
    pub fn uniform(mesh: &MixedDiscretisation, space: HpSpace, order: u8) -> Self {
        Self::new(mesh, space, HpOrderSpec::uniform(mesh, order))
    }

    /// Global DOFs of cell `c` in canonical local entity order.
    #[inline]
    pub fn cell_dofs(&self, c: usize) -> &[usize] {
        &self.cell_dofs_flat[self.cell_dof_offsets[c]..self.cell_dof_offsets[c + 1]]
    }

    /// Local [`CellOrders`] assigned to cell `c`.
    #[inline]
    pub fn cell_orders(&self, mesh: &MixedDiscretisation, c: usize) -> CellOrders {
        self.spec.cell_orders(mesh, c)
    }

    /// Precomputed canonical [`CellOrientation`] of cell `c`.
    #[inline]
    pub fn cell_orientation(&self, c: usize) -> &CellOrientation {
        &self.cell_orientations[c]
    }

    /// Composite vertex key `(vkey[v], v)` matching [`CellOrientation::from_mesh`].
    #[inline]
    pub fn key_of(&self, v: u32) -> (u32, u32) {
        (self.vkey[v as usize], v)
    }

    /// Contiguous global DOF range owned by edge `eid`.
    #[inline]
    pub fn edge_dofs(&self, eid: usize) -> Range<usize> {
        self.edge_dof_offsets[eid]..self.edge_dof_offsets[eid + 1]
    }

    /// Contiguous global DOF range owned by 3D triangular face `tf`.
    #[inline]
    pub fn tri_face_dofs(&self, tf: usize) -> Range<usize> {
        self.tri_face_dof_offsets[tf]..self.tri_face_dof_offsets[tf + 1]
    }

    /// Contiguous global DOF range owned by 3D quadrilateral face `qf`.
    #[inline]
    pub fn quad_face_dofs(&self, qf: usize) -> Range<usize> {
        self.quad_face_dof_offsets[qf]..self.quad_face_dof_offsets[qf + 1]
    }

    /// Contiguous global DOF range owned by the interior of cell `c`.
    #[inline]
    pub fn cell_interior_dofs(&self, c: usize) -> Range<usize> {
        self.cell_interior_offsets[c]..self.cell_interior_offsets[c + 1]
    }

    /// Global trace DOFs belonging to boundary or sheet facet `f`.
    ///
    /// - For [`HpSpace::H1`]: vertices, edge bubbles, and face bubbles (in canonical facet entity order).
    /// - For [`HpSpace::HCurl`]: tangential edge DOFs and face bubbles (in canonical facet entity order).
    pub fn facet_dofs(&self, mesh: &MixedDiscretisation, f: usize) -> Vec<usize> {
        let fv = mesh.facet(f);
        let ft = mesh.facet_type(f);
        let mut out = Vec::new();
        if self.space == HpSpace::H1 {
            for &v in fv {
                out.push(v as usize);
            }
        }
        let le: &[(usize, usize)] = match ft {
            FacetType::Edge2 => &[(0, 1)],
            FacetType::Tri3 => &TRI_EDGES,
            FacetType::Quad4 => &QUAD_EDGES,
        };
        for &(i, j) in le {
            let eid = mesh.edge_index(fv[i], fv[j]).expect("facet edge in mesh");
            out.extend(self.edge_dofs(eid));
        }
        match ft {
            FacetType::Edge2 => {}
            FacetType::Tri3 => {
                let tf = mesh
                    .tri_face_index([fv[0], fv[1], fv[2]])
                    .expect("facet tri face in mesh");
                out.extend(self.tri_face_dofs(tf));
            }
            FacetType::Quad4 => {
                let qf = mesh
                    .quad_face_index([fv[0], fv[1], fv[2], fv[3]])
                    .expect("facet quad face in mesh");
                out.extend(self.quad_face_dofs(qf));
            }
        }
        out
    }

    /// Sorted, deduplicated global trace DOFs on all facets carrying any label in `labels`.
    pub fn boundary_dofs(&self, mesh: &MixedDiscretisation, labels: &[i32]) -> Vec<usize> {
        let mut set = BTreeSet::new();
        for f in 0..mesh.n_facets() {
            if labels.contains(&mesh.facet_labels[f]) {
                set.extend(self.facet_dofs(mesh, f));
            }
        }
        set.into_iter().collect()
    }

    /// Sorted, deduplicated global trace DOFs on all exterior boundary facets (`mesh.exterior_facets[f]`).
    pub fn exterior_boundary_dofs(&self, mesh: &MixedDiscretisation) -> Vec<usize> {
        let mut set = BTreeSet::new();
        for f in 0..mesh.n_facets() {
            if mesh.exterior_facets[f] {
                set.extend(self.facet_dofs(mesh, f));
            }
        }
        set.into_iter().collect()
    }

    /// Returns the sorted ascending unique scalar DOF indices belonging to the hierarchical
    /// `H¹` subspace of order `<= target_p`.
    ///
    /// Matches the exact basis-function loop order of `hp::h1::eval_h1_into` so that
    /// extracting `K_p.submatrix(&sub, &sub)` reproduces the stiffness and mass matrices
    /// assembled directly on the `target_p` mesh (up to rounding).
    pub fn h1_subspace_scalar_dofs(&self, mesh: &MixedDiscretisation, target_p: u8) -> Vec<usize> {
        assert_eq!(
            self.space,
            HpSpace::H1,
            "h1_subspace_scalar_dofs requires HpSpace::H1 dofmap"
        );
        assert!(
            (1..=MAX_HP_ORDER as u8).contains(&target_p),
            "target_p {target_p} out of supported range 1..={MAX_HP_ORDER}"
        );
        assert_eq!(
            self.spec.edge_orders.len(),
            mesh.n_edges(),
            "dofmap edge count must match mesh.n_edges()"
        );
        assert_eq!(
            self.spec.tri_face_orders.len(),
            mesh.n_tri_faces(),
            "dofmap tri-face count must match mesh.n_tri_faces()"
        );
        assert_eq!(
            self.spec.quad_face_orders.len(),
            mesh.n_quad_faces(),
            "dofmap quad-face count must match mesh.n_quad_faces()"
        );
        assert_eq!(
            self.spec.cell_orders.len(),
            mesh.n_cells(),
            "dofmap cell count must match mesh.n_cells()"
        );
        if target_p == 1 {
            return (0..self.n_vertices).collect();
        }
        let tp = target_p as usize;
        let mut out = Vec::with_capacity(self.n_dofs);

        // 1. Vertices (always included).
        out.extend(0..self.n_vertices);

        // 2. Edges: take the first min(pe, target_p).saturating_sub(1) bubbles per edge.
        for e in 0..self.n_edges {
            let pe = self.spec.edge_orders[e];
            let take = pe.min(target_p).saturating_sub(1) as usize;
            let start = self.edge_dof_offsets[e];
            debug_assert_eq!(
                self.edge_dof_offsets[e + 1] - start,
                pe.saturating_sub(1) as usize
            );
            out.extend(start..start + take);
        }

        // 3. Triangular faces: exact loop order of `H1Sink::tri_bubbles`.
        for tf in 0..self.n_tri_faces {
            let pf = self.spec.tri_face_orders[tf] as usize;
            let mut cur = self.tri_face_dof_offsets[tf];
            if pf >= 3 {
                for i in 2..pf {
                    for j in 1..=(pf - i) {
                        if i + j <= tp {
                            out.push(cur);
                        }
                        cur += 1;
                    }
                }
            }
            debug_assert_eq!(cur, self.tri_face_dof_offsets[tf + 1]);
        }

        // 4. Quadrilateral faces: exact loop order of `H1Sink::quad_bubbles`.
        for qf in 0..self.n_quad_faces {
            let pf = self.spec.quad_face_orders[qf] as usize;
            let mut cur = self.quad_face_dof_offsets[qf];
            if pf >= 2 {
                for i in 2..=pf {
                    for j in 2..=pf {
                        if i <= tp && j <= tp {
                            out.push(cur);
                        }
                        cur += 1;
                    }
                }
            }
            debug_assert_eq!(cur, self.quad_face_dof_offsets[qf + 1]);
        }

        // 5. Cell interiors: exact loop order of `eval_h1_into` per cell shape.
        for c in 0..mesh.n_cells() {
            let pc = self.spec.cell_orders[c] as usize;
            let ct = mesh.cell_type(c);
            let mut cur = self.cell_interior_offsets[c];
            match ct {
                CellType::Tri => {
                    if pc >= 3 {
                        for i in 2..pc {
                            for j in 1..=(pc - i) {
                                if i + j <= tp {
                                    out.push(cur);
                                }
                                cur += 1;
                            }
                        }
                    }
                }
                CellType::Quad => {
                    if pc >= 2 {
                        for i in 2..=pc {
                            for j in 2..=pc {
                                if i <= tp && j <= tp {
                                    out.push(cur);
                                }
                                cur += 1;
                            }
                        }
                    }
                }
                CellType::Tet => {
                    if pc >= 4 {
                        for i in 2..(pc - 1) {
                            for j in 1..=(pc - 1 - i) {
                                for k in 1..=(pc - i - j) {
                                    if i + j + k <= tp {
                                        out.push(cur);
                                    }
                                    cur += 1;
                                }
                            }
                        }
                    }
                }
                CellType::Prism => {
                    if pc >= 3 {
                        for i in 2..pc {
                            for j in 1..=(pc - i) {
                                for k in 2..=pc {
                                    if i + j <= tp && k <= tp {
                                        out.push(cur);
                                    }
                                    cur += 1;
                                }
                            }
                        }
                    }
                }
                CellType::Hex => {
                    if pc >= 2 {
                        for i in 2..=pc {
                            for j in 2..=pc {
                                for k in 2..=pc {
                                    if i <= tp && j <= tp && k <= tp {
                                        out.push(cur);
                                    }
                                    cur += 1;
                                }
                            }
                        }
                    }
                }
            }
            debug_assert_eq!(cur, self.cell_interior_offsets[c + 1]);
        }

        debug_assert!(out.windows(2).all(|w| w[0] < w[1]));
        out
    }

    /// Returns the hierarchical polynomial degree (`1..=p`) of each global DOF `0..self.n_dofs`
    /// in exact [`HpDofMap`] layout order:
    /// `[vertices (H¹ only) | edges | tri_faces | quad_faces | cell_interiors]`.
    ///
    /// For [`HpSpace::H1`], `{ d | dof_orders[d] <= target_p }` matches
    /// [`Self::h1_subspace_scalar_dofs`] exactly. For [`HpSpace::HCurl`], lowest-order Whitney
    /// edge functions have degree `1`, higher-order edge/face/cell gradients inherit their `H¹`
    /// polynomial order, and rotational bubbles carry their exact-sequence `N_p` order (`2..=p`
    /// on faces, `2..=p` / `3..=p` on cell interiors matching [`eval_hcurl_into`]).
    pub fn dof_orders(&self, mesh: &MixedDiscretisation) -> Vec<u8> {
        assert_eq!(
            self.spec.edge_orders.len(),
            mesh.n_edges(),
            "dofmap edge count must match mesh.n_edges()"
        );
        assert_eq!(
            self.spec.tri_face_orders.len(),
            mesh.n_tri_faces(),
            "dofmap tri-face count must match mesh.n_tri_faces()"
        );
        assert_eq!(
            self.spec.quad_face_orders.len(),
            mesh.n_quad_faces(),
            "dofmap quad-face count must match mesh.n_quad_faces()"
        );
        assert_eq!(
            self.spec.cell_orders.len(),
            mesh.n_cells(),
            "dofmap cell count must match mesh.n_cells()"
        );

        let push_tri_rot = |orders: &mut [u8], cur: &mut usize, pf: usize, k_floor: usize| {
            if pf >= 2 {
                for m in 0..=(pf - 2) {
                    for j in 1..=(pf - 1 - m) {
                        orders[*cur] = (m + j + 1).max(k_floor) as u8;
                        *cur += 1;
                    }
                }
                for m in 0..=(pf - 2) {
                    orders[*cur] = (m + 2).max(k_floor) as u8;
                    *cur += 1;
                }
            }
        };

        let mut orders = vec![1u8; self.n_dofs];

        // 1. Vertices (H1 only): already initialized to 1.

        // 2. Edges.
        for e in 0..self.n_edges {
            let pe = self.spec.edge_orders[e] as usize;
            let mut cur = self.edge_dof_offsets[e];
            match self.space {
                HpSpace::H1 => {
                    for i in 2..=pe {
                        orders[cur] = i as u8;
                        cur += 1;
                    }
                }
                HpSpace::HCurl => {
                    for k in 1..=pe {
                        orders[cur] = k as u8;
                        cur += 1;
                    }
                }
            }
            debug_assert_eq!(cur, self.edge_dof_offsets[e + 1]);
        }

        // 3. Triangular faces.
        for tf in 0..self.n_tri_faces {
            let pf = self.spec.tri_face_orders[tf] as usize;
            let mut cur = self.tri_face_dof_offsets[tf];
            if pf >= 3 {
                for i in 2..pf {
                    for j in 1..=(pf - i) {
                        orders[cur] = (i + j) as u8;
                        cur += 1;
                    }
                }
            }
            if self.space == HpSpace::HCurl {
                push_tri_rot(&mut orders, &mut cur, pf, 0);
            }
            debug_assert_eq!(cur, self.tri_face_dof_offsets[tf + 1]);
        }

        // 4. Quadrilateral faces.
        for qf in 0..self.n_quad_faces {
            let pf = self.spec.quad_face_orders[qf] as usize;
            let mut cur = self.quad_face_dof_offsets[qf];
            if pf >= 2 {
                match self.space {
                    HpSpace::H1 => {
                        for i in 2..=pf {
                            for j in 2..=pf {
                                orders[cur] = i.max(j) as u8;
                                cur += 1;
                            }
                        }
                    }
                    HpSpace::HCurl => {
                        // Family 0: exact gradients of H1 quad bubbles.
                        for i in 2..=pf {
                            for j in 2..=pf {
                                orders[cur] = i.max(j) as u8;
                                cur += 1;
                            }
                        }
                        // Family 1: u-direction Whitney * L_j(v).
                        for j in 2..=pf {
                            orders[cur] = j as u8;
                            cur += 1;
                        }
                        // Family 2: v-direction Whitney * L_i(u).
                        for i in 2..=pf {
                            orders[cur] = i as u8;
                            cur += 1;
                        }
                        // Family 3: rotational skew pairs.
                        for i in 2..=pf {
                            for j in 2..=pf {
                                orders[cur] = i.max(j) as u8;
                                cur += 1;
                            }
                        }
                    }
                }
            }
            debug_assert_eq!(cur, self.quad_face_dof_offsets[qf + 1]);
        }

        // 5. Cell interiors.
        for c in 0..mesh.n_cells() {
            let pc = self.spec.cell_orders[c] as usize;
            let ct = mesh.cell_type(c);
            let mut cur = self.cell_interior_offsets[c];
            match (self.space, ct) {
                (HpSpace::H1, CellType::Tri) => {
                    if pc >= 3 {
                        for i in 2..pc {
                            for j in 1..=(pc - i) {
                                orders[cur] = (i + j) as u8;
                                cur += 1;
                            }
                        }
                    }
                }
                (HpSpace::H1, CellType::Quad) => {
                    if pc >= 2 {
                        for i in 2..=pc {
                            for j in 2..=pc {
                                orders[cur] = i.max(j) as u8;
                                cur += 1;
                            }
                        }
                    }
                }
                (HpSpace::H1, CellType::Tet) => {
                    if pc >= 4 {
                        for i in 2..(pc - 1) {
                            for j in 1..=(pc - 1 - i) {
                                for k in 1..=(pc - i - j) {
                                    orders[cur] = (i + j + k) as u8;
                                    cur += 1;
                                }
                            }
                        }
                    }
                }
                (HpSpace::H1, CellType::Prism) => {
                    if pc >= 3 {
                        for i in 2..pc {
                            for j in 1..=(pc - i) {
                                for k in 2..=pc {
                                    orders[cur] = (i + j).max(k) as u8;
                                    cur += 1;
                                }
                            }
                        }
                    }
                }
                (HpSpace::H1, CellType::Hex) => {
                    if pc >= 2 {
                        for i in 2..=pc {
                            for j in 2..=pc {
                                for k in 2..=pc {
                                    orders[cur] = i.max(j).max(k) as u8;
                                    cur += 1;
                                }
                            }
                        }
                    }
                }
                (HpSpace::HCurl, CellType::Tri) => {
                    if pc >= 3 {
                        for i in 2..pc {
                            for j in 1..=(pc - i) {
                                orders[cur] = (i + j) as u8;
                                cur += 1;
                            }
                        }
                    }
                    push_tri_rot(&mut orders, &mut cur, pc, 0);
                }
                (HpSpace::HCurl, CellType::Quad) => {
                    if pc >= 2 {
                        for i in 2..=pc {
                            for j in 2..=pc {
                                orders[cur] = i.max(j) as u8;
                                cur += 1;
                            }
                        }
                        for j in 2..=pc {
                            orders[cur] = j as u8;
                            cur += 1;
                        }
                        for i in 2..=pc {
                            orders[cur] = i as u8;
                            cur += 1;
                        }
                        for i in 2..=pc {
                            for j in 2..=pc {
                                orders[cur] = i.max(j) as u8;
                                cur += 1;
                            }
                        }
                    }
                }
                (HpSpace::HCurl, CellType::Tet) => {
                    if pc >= 3 {
                        // Family 0: exact gradients of H1 Tet interior bubbles.
                        if pc >= 4 {
                            for i in 2..(pc - 1) {
                                for j in 1..=(pc - 1 - i) {
                                    for k in 1..=(pc - i - j) {
                                        orders[cur] = (i + j + k) as u8;
                                        cur += 1;
                                    }
                                }
                            }
                        }
                        // Family 1: P_{pc-3}(l2, l3) * l2 * l3 * E_{01}.
                        let d_max = pc - 3;
                        for j in 0..=d_max {
                            for k in 0..=(d_max - j) {
                                orders[cur] = (j + k + 3) as u8;
                                cur += 1;
                            }
                        }
                        // Families 2 & 3: tet_dubiner_vec.
                        for _ in 0..2 {
                            for a in 0..=d_max {
                                let b_max = d_max - a;
                                for b in 0..=b_max {
                                    let c_max = b_max - b;
                                    for c_idx in 0..=c_max {
                                        orders[cur] = (a + b + c_idx + 3) as u8;
                                        cur += 1;
                                    }
                                }
                            }
                        }
                    }
                }
                (HpSpace::HCurl, CellType::Prism) => {
                    if pc >= 2 {
                        if pc >= 3 {
                            // Family 0: exact gradients of H1 Prism interior bubbles.
                            for i in 2..pc {
                                for j in 1..=(pc - i) {
                                    for k in 2..=pc {
                                        orders[cur] = (i + j).max(k) as u8;
                                        cur += 1;
                                    }
                                }
                            }
                            // Family 1: rotational skew companions.
                            for i in 2..pc {
                                for j in 1..=(pc - i) {
                                    for k in 2..=pc {
                                        orders[cur] = (i + j).max(k) as u8;
                                        cur += 1;
                                    }
                                }
                            }
                        }
                        // Family 2: L_k(mu_z) * tri_rot_bubbles(pc).
                        for k in 2..=pc {
                            push_tri_rot(&mut orders, &mut cur, pc, k);
                        }
                        // Family 3: vertical lowest-order dz bubbles.
                        if pc >= 3 {
                            for i in 2..pc {
                                for j in 1..=(pc - i) {
                                    orders[cur] = (i + j) as u8;
                                    cur += 1;
                                }
                            }
                        }
                    }
                }
                (HpSpace::HCurl, CellType::Hex) => {
                    if pc >= 2 {
                        // Family 0: exact gradients of H1 Hex interior bubbles.
                        for i in 2..=pc {
                            for j in 2..=pc {
                                for k in 2..=pc {
                                    orders[cur] = i.max(j).max(k) as u8;
                                    cur += 1;
                                }
                            }
                        }
                        // Family 1: two rotational companions per (i, j, k).
                        for i in 2..=pc {
                            for j in 2..=pc {
                                for k in 2..=pc {
                                    let deg = i.max(j).max(k) as u8;
                                    orders[cur] = deg;
                                    orders[cur + 1] = deg;
                                    cur += 2;
                                }
                            }
                        }
                        // Family 2: P_0-along-axis bubbles.
                        for j in 2..=pc {
                            for k in 2..=pc {
                                orders[cur] = j.max(k) as u8;
                                cur += 1;
                            }
                        }
                        for i in 2..=pc {
                            for k in 2..=pc {
                                orders[cur] = i.max(k) as u8;
                                cur += 1;
                            }
                        }
                        for i in 2..=pc {
                            for j in 2..=pc {
                                orders[cur] = i.max(j) as u8;
                                cur += 1;
                            }
                        }
                    }
                }
            }
            debug_assert_eq!(cur, self.cell_interior_offsets[c + 1]);
        }

        orders
    }
}

/// Builds a deterministic periodic vertex-key array (`vkey[v] = min_class_vertex_id`) from one or more
/// `source -> dest` vertex maps by reusing [`ned_periodic_vkey`].
///
/// Passing this array to [`HpDofMap::with_vkey`] aligns canonical orientations across periodic edges,
/// `Tri3` faces (`D_3`), and `Quad4` faces (`D_4`).
#[inline]
pub fn hp_periodic_vkey(n_points: usize, vmaps: &[&HashMap<u32, u32>]) -> Vec<u32> {
    ned_periodic_vkey(n_points, vmaps)
}

/// Generates Floquet-periodic DOF constraint relations `(dst_dof, src_dof, sign * exp(-i phase))`
/// enforcing `u_dst = exp(-i phase) * u_src` across `src_facets` under vertex map `vmap`.
///
/// Behavior by entity kind:
/// - **Vertices (`H1` only):** `dst_v = exp(-i phase) * src_v`.
/// - **Edges (`H1` and `HCurl`):** when `dofmap` uses [`hp_periodic_vkey`], canonical directions
///   agree and every edge DOF maps with `+1.0 * exp(-i phase)`. When an edge is reversed under a
///   non-periodic `vkey`:
///   - `H1` edge bubble `k = 0..p_e - 1` (homogenized degree `deg = k + 2`) multiplies by `(-1)^{k+2}`.
///   - `HCurl` edge function `k = 0..p_e` (`k = 0` Whitney 1-form, `k >= 1` gradient of `L_{k+1}`)
///     multiplies by `(-1)^{k+1}`.
/// - **`Tri3` / `Quad4` faces (3D):** verifies matching entity DOF counts and canonical `D_3` / `D_4`
///   orientations (`d3_perm_for_keys` / `d4_dihedral_for_keys`) whenever the face carries bubbles;
///   if a face orientation differs, returns a clear `Err` directing the caller to build
///   [`HpDofMap::with_vkey`] with [`hp_periodic_vkey`].
pub fn hp_periodic_relations(
    mesh: &MixedDiscretisation,
    dofmap: &HpDofMap,
    src_facets: &[usize],
    vmap: &HashMap<u32, u32>,
    phase: f64,
) -> Result<Vec<(usize, usize, C)>, String> {
    if dofmap.dim != mesh.dim
        || dofmap.n_vertices != mesh.n_points()
        || dofmap.n_edges != mesh.n_edges()
        || dofmap.n_tri_faces != mesh.n_tri_faces()
        || dofmap.n_quad_faces != mesh.n_quad_faces()
    {
        return Err("HpDofMap topology dimensions do not match MixedDiscretisation".into());
    }

    let f = phase_factor(phase);
    let mut out = Vec::new();
    let mut done_verts = BTreeSet::new();
    let mut done_edges = BTreeSet::new();
    let mut done_tris = BTreeSet::new();
    let mut done_quads = BTreeSet::new();

    let lookup_dst = |v: u32| -> Result<u32, String> {
        let &vd = vmap
            .get(&v)
            .ok_or_else(|| format!("source vertex {v} missing from periodic map"))?;
        if (vd as usize) >= mesh.n_points() {
            return Err(format!(
                "destination vertex {vd} out of range (n_points = {})",
                mesh.n_points()
            ));
        }
        Ok(vd)
    };

    for &fc in src_facets {
        if fc >= mesh.n_facets() {
            return Err(format!(
                "source facet index {fc} out of range (n_facets = {})",
                mesh.n_facets()
            ));
        }
        let fv = mesh.facet(fc);
        let ft = mesh.facet_type(fc);

        if dofmap.space == HpSpace::H1 {
            for &vs in fv {
                if done_verts.insert(vs) {
                    let vd = lookup_dst(vs)?;
                    out.push((vd as usize, vs as usize, f));
                }
            }
        }

        let le: &[(usize, usize)] = match ft {
            FacetType::Edge2 => &[(0, 1)],
            FacetType::Tri3 => &TRI_EDGES,
            FacetType::Quad4 => &QUAD_EDGES,
        };
        for &(i, j) in le {
            let (asrc, bsrc) = (fv[i], fv[j]);
            let key = (asrc.min(bsrc), asrc.max(bsrc));
            if !done_edges.insert(key) {
                continue;
            }
            let es = mesh
                .edge_index(asrc, bsrc)
                .ok_or_else(|| format!("source facet {fc} edge ({asrc}, {bsrc}) not in mesh"))?;
            let adst = lookup_dst(asrc)?;
            let bdst = lookup_dst(bsrc)?;
            let et = mesh.edge_index(adst, bdst).ok_or_else(|| {
                "an edge of the source periodic boundary has no counterpart on the destination boundary (periodic meshing requires mesh size h <= period / 2)".to_string()
            })?;
            let r_src = dofmap.edge_dofs(es);
            let r_dst = dofmap.edge_dofs(et);
            if r_src.len() != r_dst.len() {
                return Err(format!(
                    "periodic edge {es} -> {et} order mismatch ({} vs {} DOFs); symmetrize HpOrderSpec across periodic pairs",
                    r_src.len(),
                    r_dst.len()
                ));
            }
            let src_fwd = dofmap.key_of(asrc) < dofmap.key_of(bsrc);
            let dst_fwd = dofmap.key_of(adst) < dofmap.key_of(bdst);
            let flipped = src_fwd != dst_fwd;
            for (k, (ds, dd)) in r_src.zip(r_dst).enumerate() {
                let deg = match dofmap.space {
                    HpSpace::H1 => k + 2,
                    HpSpace::HCurl => k + 1,
                };
                let sgn = if flipped && !deg.is_multiple_of(2) {
                    -1.0
                } else {
                    1.0
                };
                out.push((dd, ds, f * sgn));
            }
        }

        match ft {
            FacetType::Edge2 => {}
            FacetType::Tri3 => {
                let sv = [fv[0], fv[1], fv[2]];
                let tfs = mesh
                    .tri_face_index(sv)
                    .ok_or_else(|| format!("source facet {fc} Tri3 {sv:?} not in mesh"))?;
                if !done_tris.insert(tfs) {
                    continue;
                }
                let dv = [lookup_dst(sv[0])?, lookup_dst(sv[1])?, lookup_dst(sv[2])?];
                let tft = mesh.tri_face_index(dv).ok_or_else(|| {
                    format!(
                        "periodic source Tri3 face {sv:?} has no destination counterpart {dv:?}"
                    )
                })?;
                let r_src = dofmap.tri_face_dofs(tfs);
                let r_dst = dofmap.tri_face_dofs(tft);
                if r_src.len() != r_dst.len() {
                    return Err(format!(
                        "periodic Tri3 face {tfs} -> {tft} order mismatch ({} vs {} DOFs); symmetrize HpOrderSpec across periodic pairs",
                        r_src.len(),
                        r_dst.len()
                    ));
                }
                if !r_src.is_empty() {
                    let src_keys = [
                        dofmap.key_of(sv[0]),
                        dofmap.key_of(sv[1]),
                        dofmap.key_of(sv[2]),
                    ];
                    let dst_keys = [
                        dofmap.key_of(dv[0]),
                        dofmap.key_of(dv[1]),
                        dofmap.key_of(dv[2]),
                    ];
                    let perm_s = d3_perm_for_keys(src_keys);
                    let perm_d = d3_perm_for_keys(dst_keys);
                    if perm_s != perm_d {
                        return Err(format!(
                            "periodic Tri3 face {tfs} -> {tft} has mismatched canonical D_3 permutation ({perm_s} vs {perm_d}); construct HpDofMap::with_vkey using hp_periodic_vkey"
                        ));
                    }
                    for (ds, dd) in r_src.zip(r_dst) {
                        out.push((dd, ds, f));
                    }
                }
            }
            FacetType::Quad4 => {
                let sv = [fv[0], fv[1], fv[2], fv[3]];
                let qfs = mesh
                    .quad_face_index(sv)
                    .ok_or_else(|| format!("source facet {fc} Quad4 {sv:?} not in mesh"))?;
                if !done_quads.insert(qfs) {
                    continue;
                }
                let dv = [
                    lookup_dst(sv[0])?,
                    lookup_dst(sv[1])?,
                    lookup_dst(sv[2])?,
                    lookup_dst(sv[3])?,
                ];
                let qft = mesh.quad_face_index(dv).ok_or_else(|| {
                    format!(
                        "periodic source Quad4 face {sv:?} has no destination counterpart {dv:?}"
                    )
                })?;
                let r_src = dofmap.quad_face_dofs(qfs);
                let r_dst = dofmap.quad_face_dofs(qft);
                if r_src.len() != r_dst.len() {
                    return Err(format!(
                        "periodic Quad4 face {qfs} -> {qft} order mismatch ({} vs {} DOFs); symmetrize HpOrderSpec across periodic pairs",
                        r_src.len(),
                        r_dst.len()
                    ));
                }
                if !r_src.is_empty() {
                    let src_keys = [
                        dofmap.key_of(sv[0]),
                        dofmap.key_of(sv[1]),
                        dofmap.key_of(sv[2]),
                        dofmap.key_of(sv[3]),
                    ];
                    let dst_keys = [
                        dofmap.key_of(dv[0]),
                        dofmap.key_of(dv[1]),
                        dofmap.key_of(dv[2]),
                        dofmap.key_of(dv[3]),
                    ];
                    let dih_s = d4_dihedral_for_keys(src_keys);
                    let dih_d = d4_dihedral_for_keys(dst_keys);
                    if dih_s != dih_d {
                        return Err(format!(
                            "periodic Quad4 face {qfs} -> {qft} has mismatched canonical D_4 dihedral orientation ({dih_s} vs {dih_d}); construct HpDofMap::with_vkey using hp_periodic_vkey"
                        ));
                    }
                    for (ds, dd) in r_src.zip(r_dst) {
                        out.push((dd, ds, f));
                    }
                }
            }
        }
    }
    Ok(out)
}

/// Assembles the global discrete gradient matrix `G` of shape `(hcurl.n_dofs, h1.n_dofs)` from a
/// per-cell local triplet callback `local_triplets(cell_type, &cell_orders, &cell_orientation)`.
///
/// Each triplet `(b, a, coeff)` returned by `local_triplets` indexes local `H(curl)` row `b` and
/// local `H¹` column `a`, mapping to global entry `(hcurl.cell_dofs(c)[b], h1.cell_dofs(c)[a], coeff)`.
/// Duplicate entries emitted by neighboring cells sharing an edge or face are **deduplicated**
/// rather than summed, and validated to agree within `1e-12` (scaled by `max(1, |v0|, |v1|)`).
/// Returns a deterministically sorted [`Csr<f64>`].
pub fn assemble_gradient_from_local<F>(
    mesh: &MixedDiscretisation,
    h1: &HpDofMap,
    hcurl: &HpDofMap,
    mut local_triplets: F,
) -> Result<Csr<f64>, String>
where
    F: FnMut(CellType, &CellOrders, &CellOrientation) -> Vec<(usize, usize, f64)>,
{
    if h1.space != HpSpace::H1 {
        return Err("assemble_gradient_from_local: h1 dofmap must have space HpSpace::H1".into());
    }
    if hcurl.space != HpSpace::HCurl {
        return Err(
            "assemble_gradient_from_local: hcurl dofmap must have space HpSpace::HCurl".into(),
        );
    }
    let nc = mesh.n_cells();
    if h1.dim != mesh.dim
        || hcurl.dim != mesh.dim
        || h1.n_vertices != mesh.n_points()
        || h1.n_edges != mesh.n_edges()
        || hcurl.n_edges != mesh.n_edges()
        || h1.cell_orientations.len() != nc
        || hcurl.cell_orientations.len() != nc
    {
        return Err("assemble_gradient_from_local: dofmaps do not match mesh dimensions".into());
    }
    if h1.vkey != hcurl.vkey {
        return Err(
            "assemble_gradient_from_local: h1 and hcurl dofmaps must share identical vkey".into(),
        );
    }
    if h1.spec != hcurl.spec {
        return Err(
            "assemble_gradient_from_local: h1 and hcurl dofmaps must share identical HpOrderSpec"
                .into(),
        );
    }

    let mut raw: Vec<(usize, usize, f64)> = Vec::new();
    for c in 0..nc {
        let ct = mesh.cell_type(c);
        let ord = h1.cell_orders(mesh, c);
        let orient = h1.cell_orientation(c);
        let h1_dofs = h1.cell_dofs(c);
        let hc_dofs = hcurl.cell_dofs(c);
        for (b, a, coeff) in local_triplets(ct, &ord, orient) {
            if b >= hc_dofs.len() {
                return Err(format!(
                    "cell {c} ({ct:?}): local HCurl index {b} out of range (len = {})",
                    hc_dofs.len()
                ));
            }
            if a >= h1_dofs.len() {
                return Err(format!(
                    "cell {c} ({ct:?}): local H1 index {a} out of range (len = {})",
                    h1_dofs.len()
                ));
            }
            if !coeff.is_finite() {
                return Err(format!(
                    "cell {c} ({ct:?}): non-finite gradient coefficient {coeff} at ({b}, {a})"
                ));
            }
            raw.push((hc_dofs[b], h1_dofs[a], coeff));
        }
    }

    // Stable sort by (row, col) preserves cell traversal order for deterministic deduplication.
    raw.sort_by_key(|&(r, col, _)| (r, col));

    let mut coo = Coo::with_capacity(hcurl.n_dofs, h1.n_dofs, raw.len());
    let mut iter = raw.into_iter();
    if let Some((mut prev_r, mut prev_c, mut prev_v)) = iter.next() {
        for (r, col, v) in iter {
            if r == prev_r && col == prev_c {
                let tol = 1e-12 * prev_v.abs().max(v.abs()).max(1.0);
                if (prev_v - v).abs() > tol {
                    return Err(format!(
                        "conflicting shared gradient entry at ({r}, {col}): {prev_v:.16e} vs {v:.16e}"
                    ));
                }
            } else {
                if prev_v != 0.0 {
                    coo.push(prev_r, prev_c, prev_v);
                }
                prev_r = r;
                prev_c = col;
                prev_v = v;
            }
        }
        if prev_v != 0.0 {
            coo.push(prev_r, prev_c, prev_v);
        }
    }

    Ok(coo.to_csr())
}

/// Assembles the global discrete gradient matrix `G` of shape `(hcurl.n_dofs, h1.n_dofs)` using
/// [`crate::hp::hcurl::local_gradient_triplets`], so `\nabla H¹ \subset H(curl)` globally with
/// exact shared-entity deduplication.
pub fn hp_gradient_matrix(
    mesh: &MixedDiscretisation,
    h1: &HpDofMap,
    hcurl: &HpDofMap,
) -> Result<Csr<f64>, String> {
    assemble_gradient_from_local(mesh, h1, hcurl, crate::hp::hcurl::local_gradient_triplets)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hp::h1::eval_h1;
    use crate::linalg::csr::c;
    use crate::mesh::cells::CellMesh;
    use crate::mesh::mixed::{cell_local_edges, HEX_QUAD_FACES, PRISM_QUAD_FACES};
    use crate::periodic::Reduction;

    fn mixed_2d_tri_quad() -> MixedDiscretisation {
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [2.0, 0.0], [2.0, 1.0]];
        cm.push_cell(CellType::Tri, &[0, 1, 2], 1);
        cm.push_cell(CellType::Quad, &[1, 3, 4, 2], 2);
        cm.push_facet(&[0, 1], 1);
        cm.push_facet(&[1, 3], 1);
        cm.push_facet(&[3, 4], 2);
        cm.push_facet(&[4, 2], 3);
        cm.push_facet(&[2, 0], 4);
        // Interior shared edge facet.
        cm.push_facet(&[1, 2], 5);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        md
    }

    fn mixed_3d_hex_prism_tet() -> MixedDiscretisation {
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
        // Interior shared quad face between Hex and Prism.
        cm.push_facet(&[1, 2, 6, 5], 9);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        md
    }

    fn single_hex_cube() -> MixedDiscretisation {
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
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        for (idx, qf) in HEX_QUAD_FACES.iter().enumerate() {
            cm.push_facet(&qf.map(|v| v as u32), (idx + 1) as i32);
        }
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        md
    }

    fn single_prism_mesh() -> MixedDiscretisation {
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
        ];
        cm.push_cell(CellType::Prism, &[0, 1, 2, 3, 4, 5], 1);
        cm.push_facet(&[0, 2, 1], 1);
        cm.push_facet(&[3, 4, 5], 2);
        for (idx, qf) in PRISM_QUAD_FACES.iter().enumerate() {
            cm.push_facet(&qf.map(|v| v as u32), (3 + idx) as i32);
        }
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        md
    }

    fn check_global_coverage_and_uniqueness(md: &MixedDiscretisation, dm: &HpDofMap) {
        let mut seen = vec![false; dm.n_dofs];
        for c in 0..md.n_cells() {
            let cd = dm.cell_dofs(c);
            let ord = dm.cell_orders(md, c);
            let expected = match dm.space {
                HpSpace::H1 => h1_entity_counts(md.cell_type(c), &ord).total,
                HpSpace::HCurl => hcurl_entity_counts(md.cell_type(c), &ord).total,
            };
            assert_eq!(cd.len(), expected);
            let mut local_set = BTreeSet::new();
            for &g in cd {
                assert!(g < dm.n_dofs);
                assert!(local_set.insert(g), "duplicate local DOF {g} on cell {c}");
                seen[g] = true;
            }
        }
        assert!(seen.iter().all(|&b| b), "unreferenced global DOF found");
    }

    #[test]
    fn dofmap_counts_and_entity_ranges_2d_and_3d() {
        let md2 = mixed_2d_tri_quad();
        let md3 = mixed_3d_hex_prism_tet();

        for p in [1u8, 2, 3, 4, 6, 8] {
            let pu = p as usize;
            let tri_h1 = if pu >= 3 { (pu - 1) * (pu - 2) / 2 } else { 0 };
            let quad_h1 = (pu - 1) * (pu - 1);
            let tet_h1 = if pu >= 4 {
                (pu - 1) * (pu - 2) * (pu - 3) / 6
            } else {
                0
            };
            let prism_h1 = tri_h1 * (pu - 1);
            let hex_h1 = (pu - 1).pow(3);

            let tri_hc = pu * (pu - 1);
            let quad_hc = 2 * pu * (pu - 1);
            let tet_hc = if pu >= 3 {
                pu * (pu - 1) * (pu - 2) / 2
            } else {
                0
            };
            let prism_hc = (if pu >= 3 {
                pu * (pu - 1) * (pu - 2) / 2
            } else {
                0
            }) + pu * (pu - 1) * (pu - 1);
            let hex_hc = 3 * pu * (pu - 1) * (pu - 1);

            // 2D Tri + Quad
            let h1_2d = HpDofMap::uniform(&md2, HpSpace::H1, p);
            let hc_2d = HpDofMap::uniform(&md2, HpSpace::HCurl, p);
            assert_eq!(
                h1_2d.n_dofs,
                md2.n_points() + md2.n_edges() * (pu - 1) + tri_h1 + quad_h1
            );
            assert_eq!(hc_2d.n_dofs, md2.n_edges() * pu + tri_hc + quad_hc);
            check_global_coverage_and_uniqueness(&md2, &h1_2d);
            check_global_coverage_and_uniqueness(&md2, &hc_2d);

            // Verify shared edge (1, 2) DOF ranges match across Tri and Quad.
            let e_shared = md2.edge_index(1, 2).unwrap();
            for dm in [&h1_2d, &hc_2d] {
                let er: Vec<usize> = dm.edge_dofs(e_shared).collect();
                let tri_pos = md2
                    .cell_edge_ids(0)
                    .iter()
                    .position(|&e| e as usize == e_shared)
                    .unwrap();
                let quad_pos = md2
                    .cell_edge_ids(1)
                    .iter()
                    .position(|&e| e as usize == e_shared)
                    .unwrap();
                let off_v = if dm.space == HpSpace::H1 {
                    md2.cell_type(0).nv()
                } else {
                    0
                };
                let off_vq = if dm.space == HpSpace::H1 {
                    md2.cell_type(1).nv()
                } else {
                    0
                };
                let ec = er.len();
                let c0 = &dm.cell_dofs(0)[off_v + tri_pos * ec..off_v + (tri_pos + 1) * ec];
                let c1 = &dm.cell_dofs(1)[off_vq + quad_pos * ec..off_vq + (quad_pos + 1) * ec];
                assert_eq!(c0, er.as_slice());
                assert_eq!(c1, er.as_slice());
            }

            // 3D Hex + Prism + Tet
            let h1_3d = HpDofMap::uniform(&md3, HpSpace::H1, p);
            let hc_3d = HpDofMap::uniform(&md3, HpSpace::HCurl, p);
            assert_eq!(
                h1_3d.n_dofs,
                md3.n_points()
                    + md3.n_edges() * (pu - 1)
                    + md3.n_tri_faces() * tri_h1
                    + md3.n_quad_faces() * quad_h1
                    + hex_h1
                    + prism_h1
                    + tet_h1
            );
            assert_eq!(
                hc_3d.n_dofs,
                md3.n_edges() * pu
                    + md3.n_tri_faces() * tri_hc
                    + md3.n_quad_faces() * quad_hc
                    + hex_hc
                    + prism_hc
                    + tet_hc
            );
            check_global_coverage_and_uniqueness(&md3, &h1_3d);
            check_global_coverage_and_uniqueness(&md3, &hc_3d);

            // Verify shared quad face (Hex-Prism) and shared tri face (Prism-Tet) DOF slices match.
            let qf_shared = md3.quad_face_index([1, 2, 6, 5]).unwrap();
            let tf_shared = md3.tri_face_index([5, 9, 6]).unwrap();
            for dm in [&h1_3d, &hc_3d] {
                let q_expect: Vec<usize> = dm.quad_face_dofs(qf_shared).collect();
                let t_expect: Vec<usize> = dm.tri_face_dofs(tf_shared).collect();
                assert!(q_expect.iter().all(|g| dm.cell_dofs(0).contains(g)));
                assert!(q_expect.iter().all(|g| dm.cell_dofs(1).contains(g)));
                assert!(t_expect.iter().all(|g| dm.cell_dofs(1).contains(g)));
                assert!(t_expect.iter().all(|g| dm.cell_dofs(2).contains(g)));
            }
        }
    }

    #[test]
    fn variable_order_minimum_rule_conformity_hex_tet_and_hex_prism_tet() {
        // 1. Conforming Hex + Tet sharing edge (1, 5) with cell orders [4, 2].
        let mut cm_ht = CellMesh::<3>::new();
        cm_ht.points = vec![
            [0.0, 0.0, 0.0],  // 0
            [1.0, 0.0, 0.0],  // 1
            [1.0, 1.0, 0.0],  // 2
            [0.0, 1.0, 0.0],  // 3
            [0.0, 0.0, 1.0],  // 4
            [1.0, 0.0, 1.0],  // 5
            [1.0, 1.0, 1.0],  // 6
            [0.0, 1.0, 1.0],  // 7
            [2.0, -0.5, 0.2], // 8
            [2.0, -0.1, 0.9], // 9
        ];
        cm_ht.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm_ht.push_cell(CellType::Tet, &[1, 5, 8, 9], 2);
        let md_ht = MixedDiscretisation::from_cell_mesh(&cm_ht).unwrap();
        md_ht.validate_conforming().unwrap();

        let spec_ht = HpOrderSpec::from_cell_orders(&md_ht, vec![4, 2]);
        let shared_e = md_ht.edge_index(1, 5).unwrap();
        assert_eq!(spec_ht.edge_orders[shared_e], 2);
        for (e, &pe) in spec_ht.edge_orders.iter().enumerate() {
            if e != shared_e {
                let on_hex = md_ht.cell_edge_ids(0).contains(&(e as u32));
                assert_eq!(pe, if on_hex { 4 } else { 2 });
            }
        }
        assert!(spec_ht.quad_face_orders.iter().all(|&p| p == 4));
        assert!(spec_ht.tri_face_orders.iter().all(|&p| p == 2));

        for space in [HpSpace::H1, HpSpace::HCurl] {
            let dm = HpDofMap::new(&md_ht, space, spec_ht.clone());
            check_global_coverage_and_uniqueness(&md_ht, &dm);
            assert_eq!(
                dm.edge_dofs(shared_e).len(),
                if space == HpSpace::H1 { 1 } else { 2 }
            );
            assert_eq!(
                dm.cell_interior_dofs(0).len(),
                if space == HpSpace::H1 { 27 } else { 108 }
            );
            assert_eq!(dm.cell_interior_dofs(1).len(), 0);
            for g in dm.edge_dofs(shared_e) {
                assert!(dm.cell_dofs(0).contains(&g));
                assert!(dm.cell_dofs(1).contains(&g));
            }
        }

        // 2. Conforming Hex + Prism sharing Quad face [1, 2, 6, 5] with cell orders [4, 2],
        //    plus Tet sharing Tri face [5, 9, 6] with order 3.
        let md3 = mixed_3d_hex_prism_tet();
        let spec3 = HpOrderSpec::from_cell_orders(&md3, vec![4, 2, 3]);
        let shared_qf = md3.quad_face_index([1, 2, 6, 5]).unwrap();
        let shared_tf = md3.tri_face_index([5, 9, 6]).unwrap();
        assert_eq!(spec3.quad_face_orders[shared_qf], 2);
        assert_eq!(spec3.tri_face_orders[shared_tf], 2);
        for &(a, b) in &[(1u32, 2u32), (2, 6), (6, 5), (5, 1)] {
            assert_eq!(spec3.edge_orders[md3.edge_index(a, b).unwrap()], 2);
        }
        for &(a, b) in &[(5u32, 9u32), (9, 6), (6, 5)] {
            assert_eq!(spec3.edge_orders[md3.edge_index(a, b).unwrap()], 2);
        }
        // Unshared Hex edge (0, 3) keeps order 4; unshared Tet edge (5, 10) keeps order 3.
        assert_eq!(spec3.edge_orders[md3.edge_index(0, 3).unwrap()], 4);
        assert_eq!(spec3.edge_orders[md3.edge_index(5, 10).unwrap()], 3);

        for space in [HpSpace::H1, HpSpace::HCurl] {
            let dm = HpDofMap::new(&md3, space, spec3.clone());
            check_global_coverage_and_uniqueness(&md3, &dm);
            // Shared quad face has order 2 counts; cell interiors retain orders [4, 2, 3].
            assert_eq!(
                dm.quad_face_dofs(shared_qf).len(),
                if space == HpSpace::H1 { 1 } else { 4 }
            );
            assert_eq!(
                dm.tri_face_dofs(shared_tf).len(),
                if space == HpSpace::H1 { 0 } else { 2 }
            );
            assert_eq!(
                dm.cell_interior_dofs(0).len(),
                if space == HpSpace::H1 { 27 } else { 108 }
            );
            assert_eq!(
                dm.cell_interior_dofs(1).len(),
                if space == HpSpace::H1 { 0 } else { 2 }
            );
            assert_eq!(
                dm.cell_interior_dofs(2).len(),
                if space == HpSpace::H1 { 0 } else { 3 }
            );
            // Every shared entity DOF is seen consistently by both incident cells.
            for g in dm.quad_face_dofs(shared_qf) {
                assert!(dm.cell_dofs(0).contains(&g) && dm.cell_dofs(1).contains(&g));
            }
            for g in dm.tri_face_dofs(shared_tf) {
                assert!(dm.cell_dofs(1).contains(&g) && dm.cell_dofs(2).contains(&g));
            }
        }
    }

    #[test]
    fn boundary_and_exterior_dofs_exact_counts_2d_and_3d() {
        let md2 = mixed_2d_tri_quad();
        let hex = single_hex_cube();
        let prism = single_prism_mesh();

        for p in [1u8, 2, 4] {
            let pu = p as usize;
            // 2D exterior excludes interior interface facet (label 5) and cell bubbles.
            for space in [HpSpace::H1, HpSpace::HCurl] {
                let dm = HpDofMap::uniform(&md2, space, p);
                let ext = dm.exterior_boundary_dofs(&md2);
                assert!(ext.windows(2).all(|w| w[0] < w[1]));
                let int_f = dm.boundary_dofs(&md2, &[5]);
                let e_int = md2.edge_index(1, 2).unwrap();
                let mut expect_int: Vec<usize> = dm.edge_dofs(e_int).collect();
                if space == HpSpace::H1 {
                    expect_int.push(1);
                    expect_int.push(2);
                    expect_int.sort_unstable();
                }
                assert_eq!(int_f, expect_int);
                // Exterior facets cover all 5 vertices and all 5 exterior edges.
                let expect_ext_len = if space == HpSpace::H1 {
                    5 + 5 * (pu - 1)
                } else {
                    5 * pu
                };
                assert_eq!(ext.len(), expect_ext_len);
                for g in dm.edge_dofs(e_int) {
                    assert!(!ext.contains(&g));
                }
            }

            // 3D Hex cube: exterior = all DOFs except cell interior; single Quad4 face counts exact.
            for space in [HpSpace::H1, HpSpace::HCurl] {
                let dm = HpDofMap::uniform(&hex, space, p);
                let ext = dm.exterior_boundary_dofs(&hex);
                assert!(ext.windows(2).all(|w| w[0] < w[1]));
                assert_eq!(ext.len(), dm.n_dofs - dm.cell_interior_dofs(0).len());
                let f1 = dm.boundary_dofs(&hex, &[1]);
                let expect_f1 = match space {
                    HpSpace::H1 => (pu + 1) * (pu + 1),
                    HpSpace::HCurl => 2 * pu * (pu + 1),
                };
                assert_eq!(f1.len(), expect_f1);
            }

            // 3D Prism: single Tri3 face counts exact.
            for space in [HpSpace::H1, HpSpace::HCurl] {
                let dm = HpDofMap::uniform(&prism, space, p);
                let ext = dm.exterior_boundary_dofs(&prism);
                assert_eq!(ext.len(), dm.n_dofs - dm.cell_interior_dofs(0).len());
                let f1 = dm.boundary_dofs(&prism, &[1]);
                let expect_f1 = match space {
                    HpSpace::H1 => (pu + 1) * (pu + 2) / 2,
                    HpSpace::HCurl => pu * (pu + 2),
                };
                assert_eq!(f1.len(), expect_f1);
            }
        }
    }

    #[test]
    fn hp_periodic_relations_hex_prism_tet_and_h1_continuity() {
        let phase = 0.73_f64;
        let fac = phase_factor(phase);

        // 1. Hex periodic pair across ALL 8 D_4 dihedral destination vertex orderings (orders 1..=6).
        let d4_orders: [[u32; 4]; 8] = [
            [4, 5, 6, 7],
            [5, 6, 7, 4],
            [6, 7, 4, 5],
            [7, 4, 5, 6],
            [4, 7, 6, 5],
            [7, 6, 5, 4],
            [6, 5, 4, 7],
            [5, 4, 7, 6],
        ];
        let yz = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        for (case_idx, &dst_ids) in d4_orders.iter().enumerate() {
            let mut cm = CellMesh::<3>::new();
            cm.points = vec![[0.0; 3]; 16];
            for i in 0..4 {
                cm.points[i] = [0.0, yz[i][0], yz[i][1]];
                cm.points[8 + i] = [1.0, yz[i][0], yz[i][1]];
                cm.points[12 + i] = [2.0, yz[i][0], yz[i][1]];
                cm.points[dst_ids[i] as usize] = [3.0, yz[i][0], yz[i][1]];
            }
            cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 8, 9, 10, 11], 1);
            cm.push_cell(
                CellType::Hex,
                &[
                    12, 13, 14, 15, dst_ids[0], dst_ids[1], dst_ids[2], dst_ids[3],
                ],
                1,
            );
            cm.push_facet(&[0, 3, 2, 1], 1);
            cm.push_facet(&dst_ids, 2);
            let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
            let mut vmap = HashMap::new();
            for i in 0..4 {
                vmap.insert(i as u32, dst_ids[i]);
            }
            let vkey = hp_periodic_vkey(md.n_points(), &[&vmap]);

            for p in 1u8..=6 {
                for space in [HpSpace::H1, HpSpace::HCurl] {
                    let dm =
                        HpDofMap::with_vkey(&md, space, HpOrderSpec::uniform(&md, p), vkey.clone());
                    let rels = hp_periodic_relations(&md, &dm, &[0], &vmap, phase).unwrap();
                    let mapped_dst = dm.facet_dofs(&md, 1).len();
                    assert_eq!(rels.len(), mapped_dst);
                    let red = Reduction::try_build(dm.n_dofs, &rels, &[]).unwrap();
                    assert_eq!(red.n_reduced(), dm.n_dofs - mapped_dst);
                    for &(dd, _, ratio) in &rels {
                        assert!((ratio - fac).norm() < 1e-14);
                        assert!((red.ratio[dd] - fac).norm() < 1e-14);
                    }

                    // Verify exact pointwise H¹ Floquet continuity u(x_dst) = exp(-i phase) u(x_src)!
                    if space == HpSpace::H1 {
                        let xr: Vec<C> = (0..red.n_reduced())
                            .map(|k| {
                                c(((k + 1) as f64 * 0.31).sin(), ((k + 2) as f64 * 0.17).cos())
                            })
                            .collect();
                        let x_full = red.expand(&xr);
                        let o0 = dm.cell_orders(&md, 0);
                        let o1 = dm.cell_orders(&md, 1);
                        for &(u, v) in &[(0.23, 0.41), (0.71, 0.19), (0.5, 0.5)] {
                            // Map (u, v) on yz square to Cell 0 x=0 face (z_ref = -1) and Cell 1 x=3 face (z_ref = +1).
                            let xi0 = [-1.0 + 2.0 * u, -1.0 + 2.0 * v, -1.0];
                            // On Cell 1, corners 4..8 carry `dst_ids` which correspond to yz[0..4].
                            let xi1 = [-1.0 + 2.0 * u, -1.0 + 2.0 * v, 1.0];
                            let ev0 = eval_h1(CellType::Hex, &o0, dm.cell_orientation(0), xi0);
                            let ev1 = eval_h1(CellType::Hex, &o1, dm.cell_orientation(1), xi1);
                            let u0: C = dm
                                .cell_dofs(0)
                                .iter()
                                .zip(&ev0.val)
                                .fold(c(0.0, 0.0), |acc, (&gd, &phi)| acc + x_full[gd] * phi);
                            let u1: C = dm
                                .cell_dofs(1)
                                .iter()
                                .zip(&ev1.val)
                                .fold(c(0.0, 0.0), |acc, (&gd, &phi)| acc + x_full[gd] * phi);
                            assert!(
                                (u1 - fac * u0).norm() < 1e-12,
                                "Hex D4 case {case_idx} p={p}: u1={u1}, fac*u0={}",
                                fac * u0
                            );
                        }
                    }
                }
            }

            // Under raw identity vkey, non-matching D_4 face orientation at p=2 must return Err.
            if case_idx != 0 {
                for space in [HpSpace::H1, HpSpace::HCurl] {
                    let dm_raw = HpDofMap::uniform(&md, space, 2);
                    assert!(
                        hp_periodic_relations(&md, &dm_raw, &[0], &vmap, phase).is_err(),
                        "expected Err for mismatched D_4 case {case_idx} under raw vkey"
                    );
                }
            }
        }

        // 2. Prism periodic pair across ALL 6 D_3 permutations (orders 1..=6).
        let d3_orders: [[u32; 3]; 6] = [
            [3, 4, 5],
            [3, 5, 4],
            [4, 3, 5],
            [4, 5, 3],
            [5, 3, 4],
            [5, 4, 3],
        ];
        let tri_pts = [[0.0, 0.0], [1.0, 0.1], [0.2, 0.9]];
        for (case_idx, &dst_tri) in d3_orders.iter().enumerate() {
            let mut cm = CellMesh::<3>::new();
            cm.points = vec![[0.0; 3]; 12];
            for i in 0..3 {
                cm.points[i] = [tri_pts[i][0], tri_pts[i][1], 0.0];
                cm.points[6 + i] = [tri_pts[i][0], tri_pts[i][1], 1.0];
                cm.points[9 + i] = [tri_pts[i][0], tri_pts[i][1], 2.0];
                cm.points[dst_tri[i] as usize] = [tri_pts[i][0], tri_pts[i][1], 3.0];
            }
            cm.push_cell(CellType::Prism, &[0, 1, 2, 6, 7, 8], 1);
            cm.push_cell(
                CellType::Prism,
                &[9, 10, 11, dst_tri[0], dst_tri[1], dst_tri[2]],
                1,
            );
            cm.push_facet(&[0, 2, 1], 1);
            cm.push_facet(&dst_tri, 2);
            let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
            let mut vmap = HashMap::new();
            for i in 0..3 {
                vmap.insert(i as u32, dst_tri[i]);
            }
            let vkey = hp_periodic_vkey(md.n_points(), &[&vmap]);

            for p in 1u8..=6 {
                for space in [HpSpace::H1, HpSpace::HCurl] {
                    let dm =
                        HpDofMap::with_vkey(&md, space, HpOrderSpec::uniform(&md, p), vkey.clone());
                    let rels = hp_periodic_relations(&md, &dm, &[0], &vmap, phase).unwrap();
                    let mapped_dst = dm.facet_dofs(&md, 1).len();
                    assert_eq!(rels.len(), mapped_dst);
                    let red = Reduction::try_build(dm.n_dofs, &rels, &[]).unwrap();
                    assert_eq!(red.n_reduced(), dm.n_dofs - mapped_dst);

                    if space == HpSpace::H1 {
                        let xr: Vec<C> = (0..red.n_reduced())
                            .map(|k| {
                                c(((k + 1) as f64 * 0.43).cos(), ((k + 3) as f64 * 0.21).sin())
                            })
                            .collect();
                        let x_full = red.expand(&xr);
                        let o0 = dm.cell_orders(&md, 0);
                        let o1 = dm.cell_orders(&md, 1);
                        for &(u, v) in &[(0.19, 0.37), (0.52, 0.21), (0.12, 0.71)] {
                            let ev0 =
                                eval_h1(CellType::Prism, &o0, dm.cell_orientation(0), [u, v, -1.0]);
                            let ev1 =
                                eval_h1(CellType::Prism, &o1, dm.cell_orientation(1), [u, v, 1.0]);
                            let u0: C = dm
                                .cell_dofs(0)
                                .iter()
                                .zip(&ev0.val)
                                .fold(c(0.0, 0.0), |acc, (&gd, &phi)| acc + x_full[gd] * phi);
                            let u1: C = dm
                                .cell_dofs(1)
                                .iter()
                                .zip(&ev1.val)
                                .fold(c(0.0, 0.0), |acc, (&gd, &phi)| acc + x_full[gd] * phi);
                            assert!(
                                (u1 - fac * u0).norm() < 1e-12,
                                "Prism D3 case {case_idx} p={p}: u1={u1}, fac*u0={}",
                                fac * u0
                            );
                        }
                    }
                }
            }

            if case_idx != 0 {
                let dm_raw_h1 = HpDofMap::uniform(&md, HpSpace::H1, 3);
                assert!(hp_periodic_relations(&md, &dm_raw_h1, &[0], &vmap, phase).is_err());
                let dm_raw_hc = HpDofMap::uniform(&md, HpSpace::HCurl, 2);
                assert!(hp_periodic_relations(&md, &dm_raw_hc, &[0], &vmap, phase).is_err());
            }
        }

        // 3. Translated Tet periodic pair (orders 1..=6) on Tri3 facets.
        let mut cm_tet = CellMesh::<3>::new();
        cm_tet.points = vec![
            [0.0, 0.0, 0.0], // 0
            [1.0, 0.0, 0.0], // 1
            [0.0, 1.0, 0.0], // 2
            [0.2, 0.2, 1.0], // 3
            [0.2, 0.2, 2.0], // 4
            [0.0, 0.0, 3.0], // 5
            [1.0, 0.0, 3.0], // 6
            [0.0, 1.0, 3.0], // 7
        ];
        cm_tet.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
        cm_tet.push_cell(CellType::Tet, &[4, 5, 6, 7], 1);
        cm_tet.push_facet(&[0, 2, 1], 1);
        cm_tet.push_facet(&[5, 6, 7], 2);
        let md_tet = MixedDiscretisation::from_cell_mesh(&cm_tet).unwrap();
        let mut vmap_tet = HashMap::new();
        vmap_tet.insert(0, 5);
        vmap_tet.insert(1, 6);
        vmap_tet.insert(2, 7);
        let vkey_tet = hp_periodic_vkey(md_tet.n_points(), &[&vmap_tet]);
        for p in 1u8..=6 {
            for space in [HpSpace::H1, HpSpace::HCurl] {
                let dm = HpDofMap::with_vkey(
                    &md_tet,
                    space,
                    HpOrderSpec::uniform(&md_tet, p),
                    vkey_tet.clone(),
                );
                let rels = hp_periodic_relations(&md_tet, &dm, &[0], &vmap_tet, phase).unwrap();
                let mapped_dst = dm.facet_dofs(&md_tet, 1).len();
                assert_eq!(rels.len(), mapped_dst);
                let red = Reduction::try_build(dm.n_dofs, &rels, &[]).unwrap();
                assert_eq!(red.n_reduced(), dm.n_dofs - mapped_dst);
            }
        }

        // 4. Reversed-edge parity check under raw non-periodic vkey in 2D (orders 1..=6).
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![
            [0.0, 0.0], // 0
            [0.0, 1.0], // 1
            [1.0, 0.0], // 2
            [1.0, 1.0], // 3
            [2.0, 0.0], // 4
            [2.0, 1.0], // 5
            [3.0, 1.0], // 6 (reversed order relative to 0 -> 1!)
            [3.0, 0.0], // 7
        ];
        cm2.push_cell(CellType::Quad, &[0, 2, 3, 1], 1);
        cm2.push_cell(CellType::Quad, &[4, 7, 6, 5], 1);
        cm2.push_facet(&[0, 1], 1);
        cm2.push_facet(&[7, 6], 2);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let mut vmap2 = HashMap::new();
        vmap2.insert(0, 7);
        vmap2.insert(1, 6);
        let e_src = md2.edge_index(0, 1).unwrap();
        let e_dst = md2.edge_index(7, 6).unwrap();

        for p in 1u8..=6 {
            let dm_h1 = HpDofMap::uniform(&md2, HpSpace::H1, p);
            let rels_h1 = hp_periodic_relations(&md2, &dm_h1, &[0], &vmap2, phase).unwrap();
            for (k, (ds, dd)) in dm_h1
                .edge_dofs(e_src)
                .zip(dm_h1.edge_dofs(e_dst))
                .enumerate()
            {
                let sgn = if (k + 2) % 2 == 0 { 1.0 } else { -1.0 };
                let found = rels_h1
                    .iter()
                    .find(|&&(d, s, _)| d == dd && s == ds)
                    .unwrap();
                assert!((found.2 - fac * sgn).norm() < 1e-14);
            }

            // Also verify pointwise H¹ continuity on the reversed edge!
            let red = Reduction::try_build(dm_h1.n_dofs, &rels_h1, &[]).unwrap();
            let xr: Vec<C> = (0..red.n_reduced())
                .map(|k| c(((k + 1) as f64 * 0.27).sin(), ((k + 2) as f64 * 0.13).cos()))
                .collect();
            let x_full = red.expand(&xr);
            let o0 = dm_h1.cell_orders(&md2, 0);
            let o1 = dm_h1.cell_orders(&md2, 1);
            for &t in &[-0.63, -0.11, 0.29, 0.77] {
                let ev0 = eval_h1(
                    CellType::Quad,
                    &o0,
                    dm_h1.cell_orientation(0),
                    [-1.0, t, 0.0],
                );
                let ev1 = eval_h1(
                    CellType::Quad,
                    &o1,
                    dm_h1.cell_orientation(1),
                    [1.0, t, 0.0],
                );
                let u0: C = dm_h1
                    .cell_dofs(0)
                    .iter()
                    .zip(&ev0.val)
                    .fold(c(0.0, 0.0), |acc, (&gd, &phi)| acc + x_full[gd] * phi);
                let u1: C = dm_h1
                    .cell_dofs(1)
                    .iter()
                    .zip(&ev1.val)
                    .fold(c(0.0, 0.0), |acc, (&gd, &phi)| acc + x_full[gd] * phi);
                assert!(
                    (u1 - fac * u0).norm() < 1e-12,
                    "2D reversed-edge H1 continuity failed p={p} t={t}: u1={u1}, fac*u0={}",
                    fac * u0
                );
            }

            let dm_hc = HpDofMap::uniform(&md2, HpSpace::HCurl, p);
            let rels_hc = hp_periodic_relations(&md2, &dm_hc, &[0], &vmap2, phase).unwrap();
            for (k, (ds, dd)) in dm_hc
                .edge_dofs(e_src)
                .zip(dm_hc.edge_dofs(e_dst))
                .enumerate()
            {
                let sgn = if (k + 1) % 2 == 0 { 1.0 } else { -1.0 };
                let found = rels_hc
                    .iter()
                    .find(|&&(d, s, _)| d == dd && s == ds)
                    .unwrap();
                assert!((found.2 - fac * sgn).norm() < 1e-14);
            }
        }
    }

    #[test]
    fn assemble_gradient_from_local_deduplicates_and_rejects_conflicts() {
        let md = mixed_3d_hex_prism_tet();
        let spec = HpOrderSpec::from_cell_orders(&md, vec![4, 2, 3]);
        let h1 = HpDofMap::new(&md, HpSpace::H1, spec.clone());
        let hc = HpDofMap::new(&md, HpSpace::HCurl, spec);

        // Emit exact Whitney vertex->edge gradient entries (-1 at lo, +1 at hi) plus
        // identity mapping on edge bubbles (p_e - 1 entries per edge) from every cell.
        let g = assemble_gradient_from_local(&md, &h1, &hc, |ct, ord, orient| {
            let mut trips = Vec::new();
            let h1_cnt = h1_entity_counts(ct, ord);
            let hc_cnt = hcurl_entity_counts(ct, ord);
            let mut h1_e_off = h1_cnt.n_vertices;
            let mut hc_e_off = 0usize;
            for (e, &(la, lb)) in cell_local_edges(ct).iter().enumerate() {
                let (lo, hi) = if orient.edge_signs[e] > 0 {
                    (la, lb)
                } else {
                    (lb, la)
                };
                trips.push((hc_e_off, lo, -1.0));
                trips.push((hc_e_off, hi, 1.0));
                for k in 0..h1_cnt.edge_counts[e] {
                    trips.push((hc_e_off + 1 + k, h1_e_off + k, 1.0));
                }
                h1_e_off += h1_cnt.edge_counts[e];
                hc_e_off += hc_cnt.edge_counts[e];
            }
            trips
        })
        .unwrap();

        assert_eq!(g.nrows(), hc.n_dofs);
        assert_eq!(g.ncols(), h1.n_dofs);

        // Every shared edge MUST have exact entries -1.0 / +1.0 (never -2.0 / +2.0 or -3.0 / +3.0!).
        let mut expected_nnz = 0usize;
        for (eid, &(a, b)) in md.edges.iter().enumerate() {
            let (lo, hi) = if h1.key_of(a) < h1.key_of(b) {
                (a as usize, b as usize)
            } else {
                (b as usize, a as usize)
            };
            let er_hc = hc.edge_dofs(eid);
            let er_h1 = h1.edge_dofs(eid);
            let (cols0, vals0) = g.row(er_hc.start);
            assert!(cols0.windows(2).all(|w| w[0] < w[1]));
            let mut pairs: Vec<(usize, f64)> = cols0
                .iter()
                .zip(vals0)
                .map(|(&c, &v)| (c as usize, v))
                .collect();
            pairs.sort_by_key(|p| p.0);
            let mut exp = vec![(lo, -1.0), (hi, 1.0)];
            exp.sort_by_key(|p| p.0);
            assert_eq!(pairs, exp);
            expected_nnz += 2;

            for (k, h1_col) in er_h1.enumerate() {
                let (cols_k, vals_k) = g.row(er_hc.start + 1 + k);
                assert_eq!(cols_k, &[h1_col as u32]);
                assert_eq!(vals_k, &[1.0]);
                expected_nnz += 1;
            }
        }
        assert_eq!(g.nnz(), expected_nnz);

        // Conflicting shared entry must produce Err.
        let mut call_idx = 0usize;
        let shared_e = md.edge_index(1, 5).unwrap();
        let err = assemble_gradient_from_local(&md, &h1, &hc, |ct, ord, _| {
            let c = call_idx;
            call_idx += 1;
            let hc_cnt = hcurl_entity_counts(ct, ord);
            let local_v1 = md.cell(c).iter().position(|&v| v == 1).unwrap_or(0);
            let mut e_off = 0usize;
            for e in 0..cell_local_edges(ct).len() {
                if md.cell_edge_ids(c)[e] as usize == shared_e {
                    return vec![(e_off, local_v1, if c == 0 { 1.0 } else { 1.5 })];
                }
                e_off += hc_cnt.edge_counts[e];
            }
            vec![]
        })
        .unwrap_err();
        assert!(
            err.contains("conflicting shared gradient entry"),
            "unexpected err: {err}"
        );
    }

    struct PeriodicMeshFixture {
        md: MixedDiscretisation,
        vmap: HashMap<u32, u32>,
        src_cell: usize,
        dst_cell: usize,
        src_vs: Vec<u32>,
        dst_vs: Vec<u32>,
        shift: [f64; 3],
        tangents: [[f64; 3]; 2],
    }

    fn connected_periodic_hex_mesh() -> PeriodicMeshFixture {
        let yz = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        // Non-trivial D_4 cyclic rotation on destination face.
        let dst_ids = [9u32, 10, 11, 8];
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![[0.0; 3]; 12];
        for i in 0..4 {
            cm.points[i] = [0.0, yz[i][0], yz[i][1]];
            cm.points[4 + i] = [1.0, yz[i][0], yz[i][1]];
            cm.points[dst_ids[i] as usize] = [2.0, yz[i][0], yz[i][1]];
        }
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(
            CellType::Hex,
            &[4, 5, 6, 7, dst_ids[0], dst_ids[1], dst_ids[2], dst_ids[3]],
            1,
        );
        cm.push_facet(&[0, 3, 2, 1], 1);
        cm.push_facet(&dst_ids, 2);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        let mut vmap = HashMap::new();
        for i in 0..4 {
            vmap.insert(i as u32, dst_ids[i]);
        }
        PeriodicMeshFixture {
            md,
            vmap,
            src_cell: 0,
            dst_cell: 1,
            src_vs: vec![0, 1, 2, 3],
            dst_vs: dst_ids.to_vec(),
            shift: [2.0, 0.0, 0.0],
            tangents: [[0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
        }
    }

    fn connected_periodic_prism_mesh() -> PeriodicMeshFixture {
        let tri_pts = [[0.0, 0.0], [1.0, 0.1], [0.2, 0.9]];
        // Non-trivial D_3 cyclic permutation on destination face.
        let dst_tri = [7u32, 8, 6];
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![[0.0; 3]; 9];
        for i in 0..3 {
            cm.points[i] = [tri_pts[i][0], tri_pts[i][1], 0.0];
            cm.points[3 + i] = [tri_pts[i][0], tri_pts[i][1], 1.0];
            cm.points[dst_tri[i] as usize] = [tri_pts[i][0], tri_pts[i][1], 2.0];
        }
        cm.push_cell(CellType::Prism, &[0, 1, 2, 3, 4, 5], 1);
        cm.push_cell(
            CellType::Prism,
            &[3, 4, 5, dst_tri[0], dst_tri[1], dst_tri[2]],
            1,
        );
        cm.push_facet(&[0, 2, 1], 1);
        cm.push_facet(&dst_tri, 2);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        let mut vmap = HashMap::new();
        for i in 0..3 {
            vmap.insert(i as u32, dst_tri[i]);
        }
        PeriodicMeshFixture {
            md,
            vmap,
            src_cell: 0,
            dst_cell: 1,
            src_vs: vec![0, 1, 2],
            dst_vs: dst_tri.to_vec(),
            shift: [0.0, 0.0, 2.0],
            tangents: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        }
    }

    fn connected_periodic_tet_mesh() -> PeriodicMeshFixture {
        let tri_pts = [[0.0, 0.0], [1.0, 0.0], [0.0, 1.0]];
        // Non-trivial D_3 cyclic permutation on destination face.
        let dst_tri = [7u32, 8, 6];
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![[0.0; 3]; 9];
        for i in 0..3 {
            cm.points[i] = [tri_pts[i][0], tri_pts[i][1], 0.0];
            cm.points[3 + i] = [tri_pts[i][0], tri_pts[i][1], 1.0];
            cm.points[dst_tri[i] as usize] = [tri_pts[i][0], tri_pts[i][1], 2.0];
        }
        // Bottom prism [0,1,2,3,4,5] -> 3 conforming tets (bottom face [0,1,2], top face [3,4,5]).
        cm.push_cell(CellType::Tet, &[0, 1, 2, 5], 1);
        cm.push_cell(CellType::Tet, &[0, 1, 5, 4], 1);
        cm.push_cell(CellType::Tet, &[0, 4, 5, 3], 1);
        // Top prism [3,4,5, dst_tri[0], dst_tri[1], dst_tri[2]] -> 3 conforming tets.
        let (d0, d1, d2) = (dst_tri[0], dst_tri[1], dst_tri[2]);
        cm.push_cell(CellType::Tet, &[3, 4, 5, d2], 1);
        cm.push_cell(CellType::Tet, &[3, 4, d2, d1], 1);
        cm.push_cell(CellType::Tet, &[3, d1, d2, d0], 1);
        cm.push_facet(&[0, 2, 1], 1);
        cm.push_facet(&dst_tri, 2);
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        md.validate_conforming().unwrap();
        let mut vmap = HashMap::new();
        for i in 0..3 {
            vmap.insert(i as u32, dst_tri[i]);
        }
        PeriodicMeshFixture {
            md,
            vmap,
            src_cell: 0,
            dst_cell: 5,
            src_vs: vec![0, 1, 2],
            dst_vs: dst_tri.to_vec(),
            shift: [0.0, 0.0, 2.0],
            tangents: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]],
        }
    }

    fn ccsr_inf_norm(m: &crate::linalg::csr::CCsr) -> f64 {
        (0..m.nrows())
            .map(|r| m.row(r).1.iter().map(|v| v.norm()).sum::<f64>())
            .fold(0.0, f64::max)
    }

    fn scale_rows_ccsr(m: &crate::linalg::csr::CCsr, scales: &[f64]) -> crate::linalg::csr::CCsr {
        assert_eq!(m.nrows(), scales.len());
        let mut indptr = Vec::with_capacity(m.nrows() + 1);
        let mut indices = Vec::with_capacity(m.nnz());
        let mut values = Vec::with_capacity(m.nnz());
        indptr.push(0);
        for (r, &s) in scales.iter().enumerate() {
            let (cols, vals) = m.row(r);
            for (&col, &v) in cols.iter().zip(vals) {
                indices.push(col as usize);
                values.push(v * s);
            }
            indptr.push(indices.len());
        }
        crate::linalg::csr::CCsr::from_raw(m.nrows(), m.ncols(), indptr, indices, values)
    }

    #[test]
    fn hp_periodic_hcurl_exact_sequence_and_nullspace_zero() {
        use crate::fem_mixed::{facet_vertices_to_cell_ref, IsoparametricCell};
        use crate::hp::assemble::assemble_hcurl_3d;
        use crate::hp::hcurl::eval_hcurl_into;
        use crate::linalg::scalar::Scalar;
        use crate::periodic::ccsr_adjoint;

        let cases = [
            ("Tet", connected_periodic_tet_mesh()),
            ("Prism", connected_periodic_prism_mesh()),
            ("Hex", connected_periodic_hex_mesh()),
        ];

        for (name, fx) in &cases {
            let md = &fx.md;
            let vmap = &fx.vmap;
            let src_cell = fx.src_cell;
            let dst_cell = fx.dst_cell;
            let src_vs = &fx.src_vs;
            let dst_vs = &fx.dst_vs;
            let shift = &fx.shift;
            let tangents = &fx.tangents;
            let vkey = hp_periodic_vkey(md.n_points(), &[vmap]);
            let nc = md.n_cells();
            // Spatially non-uniform positive permeability inverse and permittivity.
            let inv_mu: Vec<f64> = (0..nc).map(|ci| 0.9 + 0.25 * (ci % 3) as f64).collect();
            let eps: Vec<f64> = (0..nc).map(|ci| 1.8 + 0.45 * (ci % 2) as f64).collect();
            let iso_src = IsoparametricCell::from_mesh(md, src_cell);
            let iso_dst = IsoparametricCell::from_mesh(md, dst_cell);
            let probes: &[[f64; 2]] = if src_vs.len() == 3 {
                &[[0.19, 0.27], [0.43, 0.31], [0.11, 0.62]]
            } else {
                &[[-0.41, 0.23], [0.37, -0.51], [0.13, 0.67]]
            };

            for p in [2u8, 3, 4] {
                let spec = HpOrderSpec::uniform(md, p);
                let h1 = HpDofMap::with_vkey(md, HpSpace::H1, spec.clone(), vkey.clone());
                let hc = HpDofMap::with_vkey(md, HpSpace::HCurl, spec, vkey.clone());
                let g = hp_gradient_matrix(md, &h1, &hc).unwrap();
                let g_c = g.to_complex();
                let (k, m) = assemble_hcurl_3d(md, &hc, &inv_mu, &eps);
                let k_c = k.to_complex();
                let m_c = m.to_complex();

                for &phase in &[0.0_f64, 0.7, std::f64::consts::PI] {
                    let fac = phase_factor(phase);
                    let rels_h1 = hp_periodic_relations(md, &h1, &[0], vmap, phase).unwrap();
                    let rels_hc = hp_periodic_relations(md, &hc, &[0], vmap, phase).unwrap();
                    let red_h1 = Reduction::try_build(h1.n_dofs, &rels_h1, &[]).unwrap();
                    let red_hc = Reduction::try_build(hc.n_dofs, &rels_hc, &[]).unwrap();

                    let p_h1 = red_h1.prolong();
                    let p_hc = red_hc.prolong();
                    let p_hc_h = ccsr_adjoint(&p_hc);

                    // Compute exact reduced gradient `G_red = (P_hc^H P_hc)^{-1} P_hc^H G P_h1`
                    // so `P_hc G_red = G P_h1` (matching root-row extraction of `G P_h1`).
                    // Without the diagonal multiplicity inverse `D^{-1}`, periodic-face rows would
                    // carry multiplicity `|class| = 2` while interior rows carry `1`.
                    let mut class_mult = vec![0.0_f64; red_hc.n_reduced()];
                    for (i, &r) in red_hc.index_of.iter().enumerate() {
                        if r != usize::MAX {
                            class_mult[r] += red_hc.ratio[i].modulus_sq();
                        }
                    }
                    let inv_mult: Vec<f64> = class_mult.iter().map(|&c0| 1.0 / c0).collect();
                    let g_raw = p_hc_h.matmul(&g_c).matmul(&p_h1);
                    let g_red = scale_rows_ccsr(&g_raw, &inv_mult);

                    // Verify commuting diagram `P_hc G_red = G P_h1`.
                    let lhs_cd = p_hc.matmul(&g_red);
                    let rhs_cd = g_c.matmul(&p_h1);
                    let cd_err = ccsr_inf_norm(&lhs_cd.add_scaled(&rhs_cd, c(-1.0, 0.0)));
                    assert!(
                        cd_err < 1e-13 * ccsr_inf_norm(&rhs_cd).max(1.0),
                        "{name} p={p} phase={phase}: commuting diagram err = {cd_err:e}"
                    );

                    // Verify exact nullspace `K_red G_red = 0`.
                    let k_red = red_hc.congruence_fast(&k_c);
                    let m_red = red_hc.congruence_fast(&m_c);
                    let kg = k_red.matmul(&g_red);
                    let kg_norm = ccsr_inf_norm(&kg);
                    let k_norm = ccsr_inf_norm(&k_red).max(1.0);
                    assert!(
                        kg_norm < 1e-11 * k_norm,
                        "{name} p={p} phase={phase}: ||K_red G_red|| = {kg_norm:e}, ||K_red|| = {k_norm:e}"
                    );

                    // Verify `M_red G_red` is non-singular on interior/non-constant H1 modes
                    // by checking eigenvalues of Hermitian SPD `L = G_red^H M_red G_red`.
                    let mg = m_red.matmul(&g_red);
                    let l_csr = ccsr_adjoint(&g_red).matmul(&mg);
                    let nh = red_h1.n_reduced();
                    let l_dense = l_csr.to_dense();
                    let mut l_mat = faer::Mat::<faer::c64>::zeros(nh, nh);
                    for r in 0..nh {
                        for col in 0..nh {
                            let v = l_dense[r * nh + col];
                            l_mat[(r, col)] = faer::c64::new(v.re, v.im);
                        }
                    }
                    let eig = l_mat
                        .self_adjoint_eigen(faer::Side::Lower)
                        .expect("Hermitian eigen must succeed");
                    let evals = eig.S().column_vector();
                    let lam_max = evals[nh - 1].re.max(1.0);
                    if phase.abs() < 1e-12 {
                        assert!(
                            evals[0].re.abs() < 1e-11 * lam_max,
                            "{name} p={p} phase=0: expected constant mode zero, got {:e}",
                            evals[0].re
                        );
                        assert!(
                            evals[1].re > 1e-8 * lam_max,
                            "{name} p={p} phase=0: non-constant H1 mode singular, lam_1={:e}",
                            evals[1].re
                        );
                    } else {
                        assert!(
                            evals[0].re > 1e-8 * lam_max,
                            "{name} p={p} phase={phase}: G_red^H M_red G_red singular, lam_0={:e}",
                            evals[0].re
                        );
                    }

                    // Verify pointwise tangential Bloch periodicity `t · w(dst) = exp(-i phase) t · w(src)`.
                    let xr: Vec<C> = (0..red_hc.n_reduced())
                        .map(|idx| {
                            c(
                                ((idx + 1) as f64 * 0.37).sin(),
                                ((idx + 2) as f64 * 0.19).cos(),
                            )
                        })
                        .collect();
                    let x_full = red_hc.expand(&xr);
                    let os = hc.cell_orders(md, src_cell);
                    let od = hc.cell_orders(md, dst_cell);
                    let ds = hc.cell_dofs(src_cell);
                    let dd = hc.cell_dofs(dst_cell);
                    let mut val_s = vec![[0.0; 3]; ds.len()];
                    let mut curl_s = vec![[0.0; 3]; ds.len()];
                    let mut val_d = vec![[0.0; 3]; dd.len()];
                    let mut curl_d = vec![[0.0; 3]; dd.len()];
                    let mut sn = Vec::new();
                    let mut sdn = Vec::new();

                    for &uv in probes {
                        let xi_s = facet_vertices_to_cell_ref(md, src_cell, src_vs, uv).unwrap();
                        let xi_d = facet_vertices_to_cell_ref(md, dst_cell, dst_vs, uv).unwrap();
                        let jac_s = iso_src.eval_into(&xi_s, &mut sn, &mut sdn);
                        let jac_d = iso_dst.eval_into(&xi_d, &mut sn, &mut sdn);
                        for ax in 0..3 {
                            assert!(
                                (jac_d.x[ax] - (jac_s.x[ax] + shift[ax])).abs() < 1e-13,
                                "{name} probe coordinate mismatch axis {ax}: {:?} vs {:?}",
                                jac_d.x,
                                jac_s.x
                            );
                        }
                        eval_hcurl_into(
                            md.cell_type(src_cell),
                            &os,
                            hc.cell_orientation(src_cell),
                            xi_s,
                            &mut val_s,
                            &mut curl_s,
                        );
                        eval_hcurl_into(
                            md.cell_type(dst_cell),
                            &od,
                            hc.cell_orientation(dst_cell),
                            xi_d,
                            &mut val_d,
                            &mut curl_d,
                        );
                        let mut w_s = [c(0.0, 0.0); 3];
                        let mut w_d = [c(0.0, 0.0); 3];
                        for (&gd, &vr) in ds.iter().zip(&val_s) {
                            let wp = jac_s.covariant_piola(vr);
                            let coef = x_full[gd];
                            for ax in 0..3 {
                                w_s[ax] += coef * wp[ax];
                            }
                        }
                        for (&gd, &vr) in dd.iter().zip(&val_d) {
                            let wp = jac_d.covariant_piola(vr);
                            let coef = x_full[gd];
                            for ax in 0..3 {
                                w_d[ax] += coef * wp[ax];
                            }
                        }
                        for t in tangents {
                            let ts = w_s[0] * t[0] + w_s[1] * t[1] + w_s[2] * t[2];
                            let td = w_d[0] * t[0] + w_d[1] * t[1] + w_d[2] * t[2];
                            let scale = ts.norm().max(1.0);
                            assert!(
                                (td - fac * ts).norm() < 1e-12 * scale,
                                "{name} p={p} phase={phase} t={t:?}: td={td}, fac*ts={}",
                                fac * ts
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn h1_subspace_scalar_dofs_matches_direct_p2_and_elastic() {
        use crate::hp::assemble::{assemble_h1_elastic_3d, assemble_h1_scalar};
        use crate::material::isotropic_stiffness;

        let max_rel_diff = |a: &Csr<f64>, b: &Csr<f64>| -> f64 {
            assert_eq!(a.nrows(), b.nrows());
            assert_eq!(a.ncols(), b.ncols());
            let scale = a
                .values()
                .iter()
                .chain(b.values().iter())
                .fold(0.0_f64, |m, &v| m.max(v.abs()))
                .max(1.0);
            let diff = a.add_scaled(b, -1.0);
            let max_err = diff.values().iter().fold(0.0_f64, |m, &v| m.max(v.abs()));
            max_err / scale
        };

        // 3D mixed Hex + Prism + Tet mesh: extract p=2 (and p=1, p=3) from p=4 and p=6.
        let md3 = mixed_3d_hex_prism_tet();
        let nc3 = md3.n_cells();
        let k_coeff3 = vec![1.7; nc3];
        let m_coeff3 = vec![2.3; nc3];
        let c_iso = isotropic_stiffness(70e9, 0.31);
        let c_voigt = vec![c_iso; nc3];
        let rho = vec![2700.0; nc3];

        for p_hi in [4u8, 6u8] {
            let dm_hi = HpDofMap::uniform(&md3, HpSpace::H1, p_hi);
            let (k_hi, m_hi) = assemble_h1_scalar(&md3, &dm_hi, &k_coeff3, &m_coeff3);
            let (ke_hi, me_hi) = assemble_h1_elastic_3d(&md3, &dm_hi, &c_voigt, &rho);

            for target_p in [1u8, 2u8, 3u8] {
                let dm_lo = HpDofMap::uniform(&md3, HpSpace::H1, target_p);
                let sub = dm_hi.h1_subspace_scalar_dofs(&md3, target_p);
                assert_eq!(sub.len(), dm_lo.n_dofs);
                assert!(sub.windows(2).all(|w| w[0] < w[1]));

                let (k_lo, m_lo) = assemble_h1_scalar(&md3, &dm_lo, &k_coeff3, &m_coeff3);
                let k_sub = k_hi.submatrix(&sub, &sub);
                let m_sub = m_hi.submatrix(&sub, &sub);
                let ek = max_rel_diff(&k_sub, &k_lo);
                let em = max_rel_diff(&m_sub, &m_lo);
                assert!(
                    ek < 1e-13 && em < 1e-13,
                    "3D scalar p={p_hi}->{target_p}: ek={ek:.3e}, em={em:.3e}"
                );

                let mut sub_v3 = Vec::with_capacity(3 * sub.len());
                for &d in &sub {
                    sub_v3.push(3 * d);
                    sub_v3.push(3 * d + 1);
                    sub_v3.push(3 * d + 2);
                }
                let (ke_lo, me_lo) = assemble_h1_elastic_3d(&md3, &dm_lo, &c_voigt, &rho);
                let ke_sub = ke_hi.submatrix(&sub_v3, &sub_v3);
                let me_sub = me_hi.submatrix(&sub_v3, &sub_v3);
                let eke = max_rel_diff(&ke_sub, &ke_lo);
                let eme = max_rel_diff(&me_sub, &me_lo);
                assert!(
                    eke < 1e-13 && eme < 1e-13,
                    "3D elastic p={p_hi}->{target_p}: eke={eke:.3e}, eme={eme:.3e}"
                );
            }
        }

        // 2D mixed Tri + Quad mesh: exercise Tri/Quad interior branches.
        let md2 = mixed_2d_tri_quad();
        let nc2 = md2.n_cells();
        let k_coeff2 = vec![1.5; nc2];
        let m_coeff2 = vec![0.9; nc2];
        let dm2_hi = HpDofMap::uniform(&md2, HpSpace::H1, 4);
        let (k2_hi, m2_hi) = assemble_h1_scalar(&md2, &dm2_hi, &k_coeff2, &m_coeff2);
        for target_p in [1u8, 2u8, 3u8] {
            let dm2_lo = HpDofMap::uniform(&md2, HpSpace::H1, target_p);
            let sub2 = dm2_hi.h1_subspace_scalar_dofs(&md2, target_p);
            assert_eq!(sub2.len(), dm2_lo.n_dofs);
            let (k2_lo, m2_lo) = assemble_h1_scalar(&md2, &dm2_lo, &k_coeff2, &m_coeff2);
            let ek = max_rel_diff(&k2_hi.submatrix(&sub2, &sub2), &k2_lo);
            let em = max_rel_diff(&m2_hi.submatrix(&sub2, &sub2), &m2_lo);
            assert!(
                ek < 1e-13 && em < 1e-13,
                "2D scalar p=4->{target_p}: ek={ek:.3e}, em={em:.3e}"
            );
        }
    }

    #[test]
    fn dof_orders_matches_entity_degrees_and_subspaces_uniform_and_variable() {
        let md3 = mixed_3d_hex_prism_tet();
        let md2 = mixed_2d_tri_quad();

        // Uniform 3D and 2D checks for both H1 and HCurl.
        for p in 1..=6u8 {
            let h1_3 = HpDofMap::uniform(&md3, HpSpace::H1, p);
            let ord_h1_3 = h1_3.dof_orders(&md3);
            assert_eq!(ord_h1_3.len(), h1_3.n_dofs);
            assert!(ord_h1_3[..h1_3.n_vertices].iter().all(|&d| d == 1));
            assert_eq!(ord_h1_3.iter().copied().max().unwrap(), p);
            for tp in 1..=p {
                let from_ord: Vec<usize> = ord_h1_3
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &d)| (d <= tp).then_some(i))
                    .collect();
                assert_eq!(from_ord, h1_3.h1_subspace_scalar_dofs(&md3, tp));
            }

            let hc_3 = HpDofMap::uniform(&md3, HpSpace::HCurl, p);
            let ord_hc_3 = hc_3.dof_orders(&md3);
            assert_eq!(ord_hc_3.len(), hc_3.n_dofs);
            assert_eq!(ord_hc_3.iter().copied().min().unwrap(), 1);
            assert_eq!(ord_hc_3.iter().copied().max().unwrap(), p);
            for e in 0..md3.n_edges() {
                let r = hc_3.edge_dofs(e);
                let expected: Vec<u8> = (1..=p).collect();
                assert_eq!(&ord_hc_3[r], expected.as_slice());
            }

            let h1_2 = HpDofMap::uniform(&md2, HpSpace::H1, p);
            let ord_h1_2 = h1_2.dof_orders(&md2);
            assert_eq!(ord_h1_2.len(), h1_2.n_dofs);
            assert_eq!(ord_h1_2.iter().copied().max().unwrap(), p);
            for tp in 1..=p {
                let from_ord: Vec<usize> = ord_h1_2
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &d)| (d <= tp).then_some(i))
                    .collect();
                assert_eq!(from_ord, h1_2.h1_subspace_scalar_dofs(&md2, tp));
            }

            let hc_2 = HpDofMap::uniform(&md2, HpSpace::HCurl, p);
            let ord_hc_2 = hc_2.dof_orders(&md2);
            assert_eq!(ord_hc_2.len(), hc_2.n_dofs);
            assert_eq!(ord_hc_2.iter().copied().max().unwrap(), p);
        }

        // Variable-order 3D mesh (Tet=3, Prism=4, Hex=5 or cycling 3..=5).
        let cell_orders: Vec<u8> = (0..md3.n_cells()).map(|c| 3 + (c % 3) as u8).collect();
        let spec3 = HpOrderSpec::from_cell_orders(&md3, cell_orders.clone());
        for space in [HpSpace::H1, HpSpace::HCurl] {
            let dm = HpDofMap::new(&md3, space, spec3.clone());
            let ord = dm.dof_orders(&md3);
            assert_eq!(ord.len(), dm.n_dofs);
            assert_eq!(
                ord.iter().copied().max().unwrap(),
                *cell_orders.iter().max().unwrap()
            );
            for e in 0..md3.n_edges() {
                let pe = spec3.edge_orders[e];
                for &d in &ord[dm.edge_dofs(e)] {
                    assert!((1..=pe).contains(&d));
                }
                if !dm.edge_dofs(e).is_empty() {
                    assert_eq!(*ord[dm.edge_dofs(e)].iter().max().unwrap(), pe);
                }
            }
            for tf in 0..md3.n_tri_faces() {
                let pf = spec3.tri_face_orders[tf];
                if !dm.tri_face_dofs(tf).is_empty() {
                    assert_eq!(*ord[dm.tri_face_dofs(tf)].iter().max().unwrap(), pf);
                }
            }
            for qf in 0..md3.n_quad_faces() {
                let pf = spec3.quad_face_orders[qf];
                if !dm.quad_face_dofs(qf).is_empty() {
                    assert_eq!(*ord[dm.quad_face_dofs(qf)].iter().max().unwrap(), pf);
                }
            }
            for (c, &pc) in cell_orders.iter().enumerate() {
                let cr = dm.cell_interior_dofs(c);
                if !cr.is_empty() {
                    assert_eq!(*ord[cr].iter().max().unwrap(), pc);
                }
            }
        }
    }
}
