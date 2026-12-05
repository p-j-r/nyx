// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! BVH spatial cell locator for point probes and line cuts on native mixed meshes.

use super::{invalid, INSIDE};
use femcore::fem_mixed::IsoparametricCell;
use femcore::mesh::cells::CellType;
use femcore::mesh::MixedDiscretisation;
use femcore::transfer::{SourceMesh, TransferIndex, TransferOptions};
use nyx_physics::Error;
use serde_json::{json, Value};
use std::collections::BTreeMap;
use std::sync::OnceLock;

/// Spatial cell locator backed by `TransferIndex`'s per-cell BVH over `MixedDiscretisation`.
pub(super) struct Locator<'a> {
    mesh: &'a MixedDiscretisation,
    index: TransferIndex<'a>,
    cell_boxes: OnceLock<Vec<([f64; 3], [f64; 3])>>,
}

impl<'a> Locator<'a> {
    pub(super) fn new(mesh: &'a MixedDiscretisation) -> Locator<'a> {
        let empty = BTreeMap::new();
        let opts = TransferOptions { inside_tol: INSIDE, snap_rel: 0.0, parallel: false, ..Default::default() };
        Locator {
            mesh,
            index: TransferIndex::new(SourceMesh::Mixed(mesh), &empty, opts)
                .expect("mixed mesh TransferIndex locator construction succeeds"),
            cell_boxes: OnceLock::new(),
        }
    }

    /// Finds every cell in `self.mesh` whose bounding box and reference domain contain `p` within tolerance.
    pub(super) fn locate_all(&self, p: &[f64]) -> Vec<Located> {
        let Some(first) = locate(self, p) else {
            return Vec::new();
        };
        let dim = self.mesh.dim;
        let mut p3 = [0.0; 3];
        for (k, &v) in p.iter().take(3).enumerate() {
            p3[k] = v;
        }
        let pad = 1e-12 * self.index.diagonal();
        let boxes = self.cell_boxes.get_or_init(|| compute_cell_boxes(self.mesh));
        let mut out = Vec::new();
        for (c, &(lo, hi)) in boxes.iter().enumerate() {
            if !(0..3).all(|k| p3[k] >= lo[k] - pad && p3[k] <= hi[k] + pad) {
                continue;
            }
            if let Some(xi) = cell_coords_of(self.mesh, c, &p3, dim) {
                if ref_margin(self.mesh.cell_type(c), &xi) >= -INSIDE {
                    out.push(Located { cell: c, xi });
                }
            }
        }
        if out.is_empty() {
            out.push(first);
        }
        out
    }
}

fn compute_cell_boxes(mesh: &MixedDiscretisation) -> Vec<([f64; 3], [f64; 3])> {
    let nc = mesh.n_cells();
    let mut boxes = Vec::with_capacity(nc);
    for c in 0..nc {
        let mut lo = [f64::INFINITY; 3];
        let mut hi = [f64::NEG_INFINITY; 3];
        let iso = IsoparametricCell::from_mesh(mesh, c);
        for q in &iso.nodes {
            for k in 0..3 {
                lo[k] = lo[k].min(q[k]);
                hi[k] = hi[k].max(q[k]);
            }
        }
        boxes.push((lo, hi));
    }
    boxes
}

fn cell_coords_of(mesh: &MixedDiscretisation, c: usize, p: &[f64; 3], dim: usize) -> Option<[f64; 3]> {
    let ct = mesh.cell_type(c);
    let curved = mesh.cell_is_curved(c);
    if !curved && ct == CellType::Tri && dim == 2 {
        let vs = mesh.cell(c);
        let x0 = mesh.point3(vs[0] as usize);
        let x1 = mesh.point3(vs[1] as usize);
        let x2 = mesh.point3(vs[2] as usize);
        let e1 = [x1[0] - x0[0], x1[1] - x0[1]];
        let e2 = [x2[0] - x0[0], x2[1] - x0[1]];
        let r = [p[0] - x0[0], p[1] - x0[1]];
        let det = e1[0] * e2[1] - e1[1] * e2[0];
        if !(det.is_finite() && det.abs() > 1e-300) {
            return None;
        }
        return Some([(r[0] * e2[1] - r[1] * e2[0]) / det, (e1[0] * r[1] - e1[1] * r[0]) / det, 0.0]);
    }
    if !curved && ct == CellType::Tet && dim == 3 {
        let vs = mesh.cell(c);
        let x0 = mesh.point3(vs[0] as usize);
        let x1 = mesh.point3(vs[1] as usize);
        let x2 = mesh.point3(vs[2] as usize);
        let x3 = mesh.point3(vs[3] as usize);
        let j = [
            [x1[0] - x0[0], x2[0] - x0[0], x3[0] - x0[0]],
            [x1[1] - x0[1], x2[1] - x0[1], x3[1] - x0[1]],
            [x1[2] - x0[2], x2[2] - x0[2], x3[2] - x0[2]],
        ];
        let r = [p[0] - x0[0], p[1] - x0[1], p[2] - x0[2]];
        return solve_small_3x3(&j, &r, 3);
    }
    let iso = IsoparametricCell::from_mesh(mesh, c);
    let coord_scale = iso.nodes.iter().map(|q| q[0].abs().max(q[1].abs()).max(q[2].abs())).fold(1.0_f64, f64::max);
    let cell_h = iso
        .nodes
        .iter()
        .skip(1)
        .map(|q| {
            let d = [q[0] - iso.nodes[0][0], q[1] - iso.nodes[0][1], q[2] - iso.nodes[0][2]];
            (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt()
        })
        .fold(0.0_f64, f64::max)
        .max(1e-300);
    let eff_tol = 1e-12_f64.max((32.0 * f64::EPSILON * (coord_scale / cell_h)).min(1e-10));
    let mut xi = match ct {
        CellType::Tri | CellType::Prism => [1.0 / 3.0, 1.0 / 3.0, 0.0],
        CellType::Tet => [0.25, 0.25, 0.25],
        CellType::Quad | CellType::Hex => [0.0, 0.0, 0.0],
    };
    let (mut n, mut dn) = (Vec::with_capacity(27), Vec::with_capacity(27));
    for _ in 0..24 {
        let e = iso.eval_into(&xi[..], &mut n, &mut dn);
        let r = [e.x[0] - p[0], e.x[1] - p[1], e.x[2] - p[2]];
        let d = solve_small_3x3(&e.j, &r, dim)?;
        for k in 0..dim {
            xi[k] -= d[k];
        }
        if !xi.iter().all(|x| x.is_finite() && x.abs() < 1e3) {
            return None;
        }
        if d.iter().map(|x| x.abs()).fold(0.0, f64::max) <= eff_tol {
            return Some(xi);
        }
    }
    None
}

fn solve_small_3x3(j: &[[f64; 3]; 3], r: &[f64; 3], dim: usize) -> Option<[f64; 3]> {
    if dim == 2 {
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if !(det.is_finite() && det.abs() > 1e-300) {
            return None;
        }
        return Some([(r[0] * j[1][1] - j[0][1] * r[1]) / det, (j[0][0] * r[1] - r[0] * j[1][0]) / det, 0.0]);
    }
    let cross = |a: [f64; 3], b: [f64; 3]| -> [f64; 3] {
        [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
    };
    let dot = |a: [f64; 3], b: [f64; 3]| -> f64 { a[0] * b[0] + a[1] * b[1] + a[2] * b[2] };
    let c0 = [j[0][0], j[1][0], j[2][0]];
    let c1 = [j[0][1], j[1][1], j[2][1]];
    let c2 = [j[0][2], j[1][2], j[2][2]];
    let det = dot(c0, cross(c1, c2));
    if !(det.is_finite() && det.abs() > 1e-300) {
        return None;
    }
    Some([dot(*r, cross(c1, c2)) / det, dot(c0, cross(*r, c2)) / det, dot(c0, cross(c1, *r)) / det])
}

fn ref_margin(t: CellType, xi: &[f64; 3]) -> f64 {
    match t {
        CellType::Tri => xi[0].min(xi[1]).min(1.0 - xi[0] - xi[1]),
        CellType::Quad => 0.5 * (1.0 - xi[0].abs()).min(1.0 - xi[1].abs()),
        CellType::Tet => xi[0].min(xi[1]).min(xi[2]).min(1.0 - xi[0] - xi[1] - xi[2]),
        CellType::Prism => xi[0].min(xi[1]).min(1.0 - xi[0] - xi[1]).min(0.5 * (1.0 - xi[2].abs())),
        CellType::Hex => 0.5 * (1.0 - xi[0].abs()).min(1.0 - xi[1].abs()).min(1.0 - xi[2].abs()),
    }
}

pub(super) struct Located {
    pub(super) cell: usize,
    pub(super) xi: [f64; 3],
}

pub(super) fn locate(loc: &Locator<'_>, p: &[f64]) -> Option<Located> {
    loc.index.locate(p, None).map(|h| Located { cell: h.cell, xi: [h.coords[0], h.coords[1], h.coords[2]] })
}

pub(super) fn number_array(v: &Value, key: &str, dim: usize) -> Result<Vec<f64>, Error> {
    let a = v.as_array().ok_or_else(|| Error::invalid(format!("`{key}` is a list of {dim} numbers")))?;
    if a.len() != dim {
        return invalid(format!("`{key}` has {} numbers; this is a {dim}D mesh (x then z; 3D: x, y, z)", a.len()));
    }
    a.iter()
        .map(|x| {
            x.as_f64()
                .filter(|f| f.is_finite())
                .ok_or_else(|| Error::invalid(format!("`{key}` holds a number that is not finite")))
        })
        .collect()
}

pub(super) fn pair(re: f64, im: f64) -> Value {
    json!([re, im])
}
