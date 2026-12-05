//! Draw-only mesh for display: works for simplex meshes and for meshes the solvers cannot use
//! (quadrilaterals, hexahedra, prisms...), of which only the surface is kept.

use crate::mesh::cells::CellType;
use crate::mesh::mixed::{FacetType, MixedDiscretisation};
use crate::mesh::SimplexMesh;

#[derive(Clone, Debug, Default)]
pub struct ViewMesh {
    pub dim: usize,
    pub points: Vec<[f32; 3]>,
    /// surface triangles: the cells in 2D, the boundary facets in 3D
    pub tris: Vec<[u32; 3]>,
    /// domain (2D) or boundary (3D) number of each surface triangle
    pub tri_label: Vec<i32>,
    /// boundary segments (2D only) with their boundary numbers
    pub segs: Vec<[u32; 2]>,
    pub seg_label: Vec<i32>,
    pub domain_labels: Vec<i32>,
    pub boundary_labels: Vec<i32>,
    pub n_cells: usize,
    pub bbox: ([f32; 3], [f32; 3]),
    /// element type names present in the source mesh
    pub types: Vec<String>,
    /// why the solvers cannot use this mesh (None for a simplex mesh)
    pub view_only: Option<String>,
}

fn finish(mut v: ViewMesh) -> ViewMesh {
    let mut lo = [f32::INFINITY; 3];
    let mut hi = [f32::NEG_INFINITY; 3];
    for p in &v.points {
        for k in 0..3 {
            lo[k] = lo[k].min(p[k]);
            hi[k] = hi[k].max(p[k]);
        }
    }
    if v.points.is_empty() {
        lo = [0.0; 3];
        hi = [1.0; 3];
    }
    v.bbox = (lo, hi);
    v
}

impl ViewMesh {
    pub fn from_simplex(m: &SimplexMesh) -> ViewMesh {
        let d = m.dim;
        let points: Vec<[f32; 3]> = m
            .points
            .chunks(d)
            .map(|p| {
                let mut q = [0f32; 3];
                for k in 0..d {
                    q[k] = p[k] as f32;
                }
                q
            })
            .collect();
        let (tris, tri_label, segs, seg_label) = if d == 2 {
            (
                m.cells.chunks(3).map(|c| [c[0], c[1], c[2]]).collect(),
                m.cell_labels.clone(),
                m.facets.chunks(2).map(|c| [c[0], c[1]]).collect(),
                m.facet_labels.clone(),
            )
        } else {
            (
                m.facets.chunks(3).map(|c| [c[0], c[1], c[2]]).collect(),
                m.facet_labels.clone(),
                vec![],
                vec![],
            )
        };
        finish(ViewMesh {
            dim: d,
            points,
            tris,
            tri_label,
            segs,
            seg_label,
            domain_labels: m.domain_labels(),
            boundary_labels: m.boundary_labels(),
            n_cells: m.n_cells(),
            bbox: ([0.0; 3], [0.0; 3]),
            types: vec![if d == 2 { "tri".into() } else { "tet".into() }],
            view_only: None,
        })
    }

    /// Draw-only surface view built directly from a [`MixedDiscretisation`] without splitting cells
    /// in the underlying solver discretisation (triangulating quad faces only for display).
    pub fn from_mixed(m: &MixedDiscretisation) -> ViewMesh {
        let d = m.dim;
        let points: Vec<[f32; 3]> = m
            .points
            .chunks(d)
            .map(|p| {
                let mut q = [0f32; 3];
                for k in 0..d {
                    q[k] = p[k] as f32;
                }
                q
            })
            .collect();
        let mut tris = Vec::new();
        let mut tri_label = Vec::new();
        let mut segs = Vec::new();
        let mut seg_label = Vec::new();
        if d == 2 {
            for c in 0..m.n_cells() {
                let v = m.cell(c);
                let lbl = m.cell_labels[c];
                match m.cell_type(c) {
                    CellType::Tri => {
                        tris.push([v[0], v[1], v[2]]);
                        tri_label.push(lbl);
                    }
                    CellType::Quad => {
                        tris.push([v[0], v[1], v[2]]);
                        tri_label.push(lbl);
                        tris.push([v[0], v[2], v[3]]);
                        tri_label.push(lbl);
                    }
                    _ => {}
                }
            }
            for f in 0..m.n_facets() {
                if m.facet_type(f) == FacetType::Edge2 {
                    let v = m.facet(f);
                    segs.push([v[0], v[1]]);
                    seg_label.push(m.facet_labels[f]);
                }
            }
        } else {
            for f in 0..m.n_facets() {
                let v = m.facet(f);
                let lbl = m.facet_labels[f];
                match m.facet_type(f) {
                    FacetType::Tri3 => {
                        tris.push([v[0], v[1], v[2]]);
                        tri_label.push(lbl);
                    }
                    FacetType::Quad4 => {
                        tris.push([v[0], v[1], v[2]]);
                        tri_label.push(lbl);
                        tris.push([v[0], v[2], v[3]]);
                        tri_label.push(lbl);
                    }
                    FacetType::Edge2 => {}
                }
            }
        }
        let mut present = [false; 5];
        for &ct in &m.cell_types {
            present[ct.code() as usize] = true;
        }
        let names = ["tri", "quad", "tet", "prism", "hex"];
        let types = present
            .iter()
            .zip(names)
            .filter(|&(&p, _)| p)
            .map(|(_, name)| name.to_string())
            .collect();
        finish(ViewMesh {
            dim: d,
            points,
            tris,
            tri_label,
            segs,
            seg_label,
            domain_labels: m.domain_labels(),
            boundary_labels: m.boundary_labels(),
            n_cells: m.n_cells(),
            bbox: ([0.0; 3], [0.0; 3]),
            types,
            view_only: None,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::cells::CellMesh;

    #[test]
    fn from_mixed_preserves_2d_and_3d_surfaces_and_types() {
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
        let md2 = MixedDiscretisation::from_cell_mesh(&cm2).unwrap();
        let vm2 = ViewMesh::from_mixed(&md2);
        assert_eq!(vm2.dim, 2);
        assert_eq!(vm2.tris.len(), 3);
        assert_eq!(vm2.tri_label, vec![1, 2, 2]);
        assert_eq!(vm2.segs.len(), 2);
        assert_eq!(vm2.seg_label, vec![10, 11]);
        assert_eq!(vm2.n_cells, 2);
        assert_eq!(vm2.types, vec!["tri", "quad"]);
        assert!(vm2.view_only.is_none());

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
        cm3.push_facet(&[0, 3, 2, 1], 10);
        cm3.push_facet(&[5, 9, 10], 11);
        let md3 = MixedDiscretisation::from_cell_mesh(&cm3).unwrap();
        let vm3 = ViewMesh::from_mixed(&md3);
        assert_eq!(vm3.dim, 3);
        assert_eq!(vm3.tris.len(), 3);
        assert_eq!(vm3.tri_label, vec![10, 10, 11]);
        assert_eq!(vm3.n_cells, 3);
        assert_eq!(vm3.types, vec!["tet", "prism", "hex"]);
        assert!(vm3.bbox.0.iter().chain(&vm3.bbox.1).all(|x| x.is_finite()));
        assert!(vm3.view_only.is_none());
    }
}
