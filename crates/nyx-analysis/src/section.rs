// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The cross-section of a result as a mesh of triangles and quadrilaterals with the nodes the cell fields live on: the whole mesh for a 2D
//! result, the faces of 3D cells lying on a plane of constant propagation coordinate for a 3D periodic slab (a mode of a Bloch study along y).
//! Plain functions of [`MixedDiscretisation`] and the order of the result; no physics is named.
//!
//! Node order follows nyx (`cell_order` of a results file):
//! * Triangle: P1 `v0 v1 v2`, P2 `v0 v1 v2 e01 e02 e12`.
//! * Quad: Q1 `v0 v1 v2 v3`, Q2 serendipity `v0 v1 v2 v3 e01 e12 e23 e30`.

use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
use femcore::mesh::cells::CellType;
use femcore::mesh::mixed::{cell_local_edges, cell_local_quad_faces, cell_local_tri_faces, MixedDiscretisation};

fn local_edge_dof(ct: CellType, a: usize, b: usize) -> usize {
    let edges = cell_local_edges(ct);
    let pos = edges
        .iter()
        .position(|&(ea, eb)| (ea == a && eb == b) || (ea == b && eb == a))
        .expect("face edge must exist on parent cell");
    ct.nv() + pos
}

/// What the section elements say of one edge: the label of the first, how many hold it, whether two labels met on it, its midpoint node.
type EdgeUse = (i32, u32, bool, Option<u32>);

#[derive(Clone, Debug)]
pub struct Section {
    /// 1 or 2: the order the cell fields were solved with
    pub order: usize,
    /// nodes per triangle: 3 (P1) or 6 (P2)
    pub nt: usize,
    /// nodes per quadrilateral: 4 (Q1) or 8 (Q2 serendipity)
    pub nq: usize,
    /// node coordinates (lateral x, normal z) in the wafer frame
    pub xz: Vec<[f64; 2]>,
    /// the nodes of every triangle, `nt` per triangle, in the cell node order above
    pub tris: Vec<u32>,
    /// the cell label (domain number) of every triangle
    pub labels: Vec<i32>,
    /// for every triangle node, where the cell fields keep its value: `cell * stride + local position`
    pub src: Vec<u32>,
    /// the nodes of every quadrilateral, `nq` per quad: `[v0..v3, e01, e12, e23, e30]`
    pub quads: Vec<u32>,
    /// the cell label (domain number) of every quadrilateral
    pub quad_labels: Vec<i32>,
    /// for every quad node, where the cell fields keep its value: `cell * stride + local position`
    pub quad_src: Vec<u32>,
    /// the plane the section lies on (`None` for a 2D mesh)
    pub at: Option<f64>,
}

impl Section {
    pub fn n_tris(&self) -> usize {
        self.labels.len()
    }

    pub fn n_quads(&self) -> usize {
        self.quad_labels.len()
    }

    pub fn n_nodes(&self) -> usize {
        self.xz.len()
    }

    /// The nodes of triangle `t`.
    pub fn tri(&self, t: usize) -> &[u32] {
        &self.tris[t * self.nt..(t + 1) * self.nt]
    }

    /// The nodes of quadrilateral `q`.
    pub fn quad(&self, q: usize) -> &[u32] {
        &self.quads[q * self.nq..(q + 1) * self.nq]
    }

    /// The section of `mesh` for a result of `order`. A 3D mesh is cut on the plane y = `at` (default: its smallest y); the cells that have a
    /// `Tri3` or `Quad4` face on that plane contribute their faces natively without splitting quads.
    pub fn new(mesh: &MixedDiscretisation, order: usize, at: Option<f64>) -> Result<Section, String> {
        let order = if order == 2 { 2 } else { 1 };
        let dim = mesh.dim;
        if dim != 2 && dim != 3 {
            return Err(format!("a section needs a 2D or 3D mesh, this one is {dim}D"));
        }
        let space = if order == 2 { LagrangeSpace::Order2Serendipity } else { LagrangeSpace::Order1 };
        let dm = MixedLagrangeDofMap::new(mesh, space);
        let stride = mesh.max_lagrange_nloc(space);
        let coords = dm.dof_coordinates(mesh);
        let (nt, nq) = if order == 2 { (6, 8) } else { (3, 4) };
        let mut node_of = vec![u32::MAX; dm.n_dofs];
        let mut sec = Section {
            order,
            nt,
            nq,
            xz: vec![],
            tris: vec![],
            labels: vec![],
            src: vec![],
            quads: vec![],
            quad_labels: vec![],
            quad_src: vec![],
            at: None,
        };
        let mut alloc_node = |xz: &mut Vec<[f64; 2]>, d: usize| -> u32 {
            if node_of[d] == u32::MAX {
                node_of[d] = xz.len() as u32;
                let c = &coords[d * dim..(d + 1) * dim];
                xz.push(if dim == 2 { [c[0], c[1]] } else { [c[0], c[2]] });
            }
            node_of[d]
        };
        let mut push_poly = |xz: &mut Vec<[f64; 2]>,
                             conn: &mut Vec<u32>,
                             lbls: &mut Vec<i32>,
                             src: &mut Vec<u32>,
                             cell: usize,
                             dofs: &[usize],
                             pos: &[usize]| {
            for &p in pos {
                conn.push(alloc_node(xz, dofs[p]));
                src.push((cell * stride + p) as u32);
            }
            lbls.push(mesh.cell_labels[cell]);
        };
        if dim == 2 {
            for c in 0..mesh.n_cells() {
                let dofs = dm.cell_dofs(c);
                match mesh.cell_type(c) {
                    CellType::Tri => {
                        let pos: Vec<usize> = (0..nt).collect();
                        push_poly(&mut sec.xz, &mut sec.tris, &mut sec.labels, &mut sec.src, c, dofs, &pos);
                    }
                    CellType::Quad => {
                        let pos: Vec<usize> = (0..nq).collect();
                        push_poly(&mut sec.xz, &mut sec.quads, &mut sec.quad_labels, &mut sec.quad_src, c, dofs, &pos);
                    }
                    other => return Err(format!("unexpected 3D cell {other:?} in 2D mesh")),
                }
            }
        } else {
            let ys = (0..mesh.n_points()).map(|v| mesh.points[v * 3 + 1]);
            let (ymin, ymax) = ys.fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), y| (a.min(y), b.max(y)));
            let y0 = at.unwrap_or(ymin);
            let tol = 1e-9 * (ymax - ymin).max(f64::MIN_POSITIVE) + 1e-18;
            sec.at = Some(y0);
            for c in 0..mesh.n_cells() {
                let ct = mesh.cell_type(c);
                let verts = mesh.cell(c);
                let dofs = dm.cell_dofs(c);
                let on_plane = |li: usize| (mesh.points[verts[li] as usize * 3 + 1] - y0).abs() <= tol;
                for &tf in cell_local_tri_faces(ct) {
                    if tf.iter().all(|&i| on_plane(i)) {
                        let (i, j, k) = (tf[0], tf[1], tf[2]);
                        let pos_all =
                            [i, j, k, local_edge_dof(ct, i, j), local_edge_dof(ct, i, k), local_edge_dof(ct, j, k)];
                        push_poly(&mut sec.xz, &mut sec.tris, &mut sec.labels, &mut sec.src, c, dofs, &pos_all[..nt]);
                    }
                }
                for &qf in cell_local_quad_faces(ct) {
                    if qf.iter().all(|&i| on_plane(i)) {
                        let (i, j, k, l) = (qf[0], qf[1], qf[2], qf[3]);
                        let pos_all = [
                            i,
                            j,
                            k,
                            l,
                            local_edge_dof(ct, i, j),
                            local_edge_dof(ct, j, k),
                            local_edge_dof(ct, k, l),
                            local_edge_dof(ct, l, i),
                        ];
                        push_poly(
                            &mut sec.xz,
                            &mut sec.quads,
                            &mut sec.quad_labels,
                            &mut sec.quad_src,
                            c,
                            dofs,
                            &pos_all[..nq],
                        );
                    }
                }
            }
            if sec.n_tris() == 0 && sec.n_quads() == 0 {
                return Err(format!("no cell has a face on the plane y = {y0}; give `at` as the y of a mesh plane"));
            }
        }
        Ok(sec)
    }

    /// The triangles to draw: every P2 triangle split in four linear ones, P1 triangles as-is, and quads
    /// triangulated only at draw time (`2` linear tris for `Q1`, `6` around the 8 boundary DOFs for `Q2` serendipity).
    pub fn linear_tris(&self) -> Vec<[u32; 3]> {
        let kt = if self.nt == 6 { 4 } else { 1 };
        let kq = if self.nq == 8 { 6 } else { 2 };
        let mut out = Vec::with_capacity(self.n_tris() * kt + self.n_quads() * kq);
        for t in 0..self.n_tris() {
            let n = self.tri(t);
            if self.nt == 6 {
                out.push([n[0], n[3], n[4]]);
                out.push([n[3], n[1], n[5]]);
                out.push([n[4], n[5], n[2]]);
                out.push([n[3], n[5], n[4]]);
            } else {
                out.push([n[0], n[1], n[2]]);
            }
        }
        for q in 0..self.n_quads() {
            let n = self.quad(q);
            if self.nq == 8 {
                out.push([n[0], n[4], n[7]]);
                out.push([n[1], n[5], n[4]]);
                out.push([n[2], n[6], n[5]]);
                out.push([n[3], n[7], n[6]]);
                out.push([n[4], n[5], n[6]]);
                out.push([n[4], n[6], n[7]]);
            } else {
                out.push([n[0], n[1], n[2]]);
                out.push([n[0], n[2], n[3]]);
            }
        }
        out
    }

    /// The label of every linear triangle of `linear_tris`.
    pub fn linear_labels(&self) -> Vec<i32> {
        let kt = if self.nt == 6 { 4 } else { 1 };
        let kq = if self.nq == 8 { 6 } else { 2 };
        self.labels
            .iter()
            .flat_map(|&l| std::iter::repeat_n(l, kt))
            .chain(self.quad_labels.iter().flat_map(|&l| std::iter::repeat_n(l, kq)))
            .collect()
    }

    /// The outline of the regions: the edges (as segments of two nodes, through edge midpoints at order 2)
    /// lying on the section border or between distinct cell labels (never interior quad diagonals).
    pub fn outline(&self) -> Vec<[u32; 2]> {
        use std::collections::HashMap;
        let mut edges: HashMap<(u32, u32), EdgeUse> = HashMap::new();
        let mut record = |a_u: u32, b_u: u32, m: Option<u32>, l: i32| {
            let key = (a_u.min(b_u), a_u.max(b_u));
            let ent = edges.entry(key).or_insert((l, 0, false, m));
            ent.1 += 1;
            if ent.0 != l {
                ent.2 = true;
            }
        };
        for t in 0..self.n_tris() {
            let n = self.tri(t);
            let l = self.labels[t];
            let mid = |a: usize| if self.nt == 6 { Some(n[a]) } else { None };
            for (a, b, m) in [(0usize, 1usize, mid(3)), (0, 2, mid(4)), (1, 2, mid(5))] {
                record(n[a], n[b], m, l);
            }
        }
        for q in 0..self.n_quads() {
            let n = self.quad(q);
            let l = self.quad_labels[q];
            let mid = |a: usize| if self.nq == 8 { Some(n[a]) } else { None };
            for (a, b, m) in [(0usize, 1usize, mid(4)), (1, 2, mid(5)), (2, 3, mid(6)), (3, 0, mid(7))] {
                record(n[a], n[b], m, l);
            }
        }
        let mut keys: Vec<_> = edges.into_iter().filter(|(_, v)| v.1 == 1 || v.2).collect();
        keys.sort_by_key(|(k, _)| *k);
        let mut out = vec![];
        for ((a, b), v) in keys {
            match v.3 {
                Some(m) => {
                    out.push([a, m]);
                    out.push([m, b]);
                }
                None => out.push([a, b]),
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::cells::CellMesh;
    use femcore::mesh::SimplexMesh;

    /// A unit square cut in two triangles.
    fn square() -> MixedDiscretisation {
        let sm = SimplexMesh::new(
            2,
            vec![0.0, 0.0, 1.0, 0.0, 1.0, 1.0, 0.0, 1.0],
            vec![0, 1, 2, 0, 2, 3],
            vec![1, 2],
            vec![],
            vec![],
        );
        MixedDiscretisation::from_simplex_mesh(&sm).unwrap()
    }

    #[test]
    fn a_2d_mesh_is_its_own_section_and_the_outline_separates_labels() {
        let s = Section::new(&square(), 2, None).unwrap();
        assert_eq!((s.n_tris(), s.nt, s.n_nodes()), (2, 6, 9));
        assert_eq!(s.linear_tris().len(), 8);
        assert_eq!(s.outline().len(), 10);
        let t = s.tri(0);
        let (a, b, m) = (s.xz[t[0] as usize], s.xz[t[1] as usize], s.xz[t[3] as usize]);
        assert!((m[0] - 0.5 * (a[0] + b[0])).abs() < 1e-15 && (m[1] - 0.5 * (a[1] + b[1])).abs() < 1e-15);
    }

    #[test]
    fn a_3d_slab_is_cut_on_its_first_plane() {
        let pts = vec![0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0];
        let sm = SimplexMesh::new(3, pts, vec![0, 1, 2, 3], vec![1], vec![], vec![]);
        let m = MixedDiscretisation::from_simplex_mesh(&sm).unwrap();
        let s = Section::new(&m, 2, None).unwrap();
        assert_eq!((s.n_tris(), s.n_nodes()), (1, 6));
        assert_eq!(s.at, Some(0.0));
        let xs = &s.xz;
        assert!(xs.contains(&[0.5, 0.0]) && xs.contains(&[0.0, 0.5]) && xs.contains(&[0.5, 0.5]));
    }

    #[test]
    fn mixed_2d_and_3d_sections_preserve_quads_outlines_and_padded_src_strides() {
        let mut cm2 = CellMesh::<2>::new();
        cm2.points = vec![[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [2.0, 0.0], [2.0, 1.0], [1.0, 1.0]];
        cm2.push_cell(CellType::Tri, &[0, 1, 2], 1);
        cm2.push_cell(CellType::Quad, &[1, 3, 4, 5], 2);
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let s2 = Section::new(&md2, 2, None).unwrap();
        assert_eq!((s2.n_tris(), s2.n_quads()), (1, 1));
        assert_eq!(s2.linear_tris().len(), 4 + 6);
        assert_eq!(s2.linear_labels(), vec![1, 1, 1, 1, 2, 2, 2, 2, 2, 2]);
        // All src entries for cell 1 (Quad) must start at offset 1 * stride (= 8)
        let q_stride = md2.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        assert_eq!(q_stride, 8);
        assert!(s2.quad_src.iter().all(|&i| (i as usize) >= q_stride && (i as usize) < 2 * q_stride));
        // Tri (3 edges) + Quad (4 edges) share edge (1,5)/(1,2? no, vertices 1-2 is Tri edge (1,2), Quad edge is (5,1)), wait they share only vertex 1 and 2? No, Tri has 0,1,2 and Quad has 1,3,4,5: 7 distinct edges -> 14 half-segments
        assert_eq!(s2.outline().len(), 14);

        // 3D Hex + Prism with y = 0 face on Hex [0,1,5,4] and Prism [1,8,9,5]? Let's place Hex + Prism with y=0 faces!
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
        ];
        // Hex bottom/front quad [0,1,5,4] on y = 0; Prism edge on y = 0? Let Prism share quad [1, 8, 9, 5] on y = 0? Wait: Prism has verts 1(y=0), 8(y=0), 2(y=1), 5(y=0), 9(y=0), 6(y=1) => quad face [1, 8, 9, 5] IS on y = 0!
        cm3.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm3.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
        let md3 = MixedDiscretisation::from_cell_mesh(&cm3).unwrap();
        let s3 = Section::new(&md3, 2, Some(0.0)).unwrap();
        assert_eq!((s3.n_tris(), s3.n_quads()), (0, 2));
        let stride3 = md3.max_lagrange_nloc(LagrangeSpace::Order2Serendipity);
        assert_eq!(stride3, 20);
        // Second quad comes from Prism cell 1 -> quad_src[8..16] in 20..35
        assert!(s3.quad_src[8..16].iter().all(|&i| (i as usize) >= 20 && (i as usize) < 35));
        assert_eq!(s3.linear_tris().len(), 12);
    }
}
