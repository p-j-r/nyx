// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Uniform bounding-box spatial cell locator for point probes and line cuts.

use super::{invalid, INSIDE};
use femcore::mesh::SimplexMesh;
use nyx_physics::Error;
use serde_json::{json, Value};

/// A uniform grid of the cells' bounding boxes, to find the cell that holds a point.
pub(super) struct Locator {
    pub(super) dim: usize,
    pub(super) lo: [f64; 3],
    pub(super) h: [f64; 3],
    pub(super) n: [usize; 3],
    pub(super) start: Vec<u32>,
    pub(super) items: Vec<u32>,
}

impl Locator {
    pub(super) fn new(mesh: &SimplexMesh) -> Locator {
        let dim = mesh.dim;
        let (mut lo, mut hi) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
        for p in mesh.points.chunks(dim) {
            for k in 0..dim {
                lo[k] = lo[k].min(p[k]);
                hi[k] = hi[k].max(p[k]);
            }
        }
        let nc = mesh.n_cells();
        let per_axis =
            (((nc as f64) / 2.0).powf(1.0 / dim as f64).ceil() as usize).clamp(1, if dim == 3 { 160 } else { 2048 });
        let mut n = [1usize; 3];
        let mut h = [1.0f64; 3];
        for k in 0..dim {
            n[k] = per_axis;
            let ext = hi[k] - lo[k];
            h[k] = if ext > 0.0 { ext / per_axis as f64 } else { 1.0 };
        }
        let total: usize = n.iter().product();
        let range = |c: usize| -> ([usize; 3], [usize; 3]) {
            let (mut a, mut b) = ([0usize; 3], [0usize; 3]);
            let (mut cl, mut ch) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
            for &v in mesh.cell(c) {
                let p = mesh.point(v as usize);
                for k in 0..dim {
                    cl[k] = cl[k].min(p[k]);
                    ch[k] = ch[k].max(p[k]);
                }
            }
            for k in 0..dim {
                a[k] = (((cl[k] - lo[k]) / h[k]).floor().max(0.0) as usize).min(n[k] - 1);
                b[k] = (((ch[k] - lo[k]) / h[k]).floor().max(0.0) as usize).min(n[k] - 1);
            }
            (a, b)
        };
        let bins_of = |a: [usize; 3], b: [usize; 3], f: &mut dyn FnMut(usize)| {
            for i in a[0]..=b[0] {
                for j in a[1]..=b[1] {
                    for l in a[2]..=b[2] {
                        f((i * n[1] + j) * n[2] + l);
                    }
                }
            }
        };
        let mut count = vec![0u32; total + 1];
        for c in 0..nc {
            let (a, b) = range(c);
            bins_of(a, b, &mut |bin| count[bin + 1] += 1);
        }
        for i in 0..total {
            count[i + 1] += count[i];
        }
        let mut cursor = count.clone();
        let mut items = vec![0u32; count[total] as usize];
        for c in 0..nc {
            let (a, b) = range(c);
            bins_of(a, b, &mut |bin| {
                items[cursor[bin] as usize] = c as u32;
                cursor[bin] += 1;
            });
        }
        Locator { dim, lo, h, n, start: count, items }
    }

    /// The cells whose boxes touch the bin of `p` (ascending), empty when `p` is outside the grid.
    pub(super) fn candidates(&self, p: &[f64]) -> &[u32] {
        let mut idx = [0usize; 3];
        for k in 0..self.dim {
            let t = (p[k] - self.lo[k]) / self.h[k];
            let top = self.n[k] as f64;
            if t < -1e-9 || t > top + 1e-9 {
                return &[];
            }
            idx[k] = (t.floor().max(0.0) as usize).min(self.n[k] - 1);
        }
        let bin = (idx[0] * self.n[1] + idx[1]) * self.n[2] + idx[2];
        &self.items[self.start[bin] as usize..self.start[bin + 1] as usize]
    }
}

/// Barycentric coordinates of `p` in cell `c`.
pub(super) fn barycentric(mesh: &SimplexMesh, c: usize, p: &[f64]) -> Option<[f64; 4]> {
    let dim = mesh.dim;
    let v = mesh.cell(c);
    let p0 = mesh.point(v[0] as usize);
    let mut t = [[0.0f64; 3]; 3];
    for j in 0..dim {
        let pj = mesh.point(v[j + 1] as usize);
        for k in 0..dim {
            t[k][j] = pj[k] - p0[k];
        }
    }
    let mut d = [0.0f64; 3];
    for k in 0..dim {
        d[k] = p[k] - p0[k];
    }
    let l = if dim == 2 {
        let det = t[0][0] * t[1][1] - t[0][1] * t[1][0];
        if det == 0.0 {
            return None;
        }
        [(t[1][1] * d[0] - t[0][1] * d[1]) / det, (t[0][0] * d[1] - t[1][0] * d[0]) / det, 0.0]
    } else {
        let det3 = |m: &[[f64; 3]; 3]| {
            m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
                + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
        };
        let det = det3(&t);
        if det == 0.0 {
            return None;
        }
        let mut out = [0.0; 3];
        for j in 0..3 {
            let mut m = t;
            for k in 0..3 {
                m[k][j] = d[k];
            }
            out[j] = det3(&m) / det;
        }
        out
    };
    let mut lam = [0.0; 4];
    lam[0] = 1.0 - l[..dim].iter().sum::<f64>();
    lam[1..=dim].copy_from_slice(&l[..dim]);
    Some(lam)
}

pub(super) struct Located {
    pub(super) cell: usize,
    pub(super) lam: Vec<f64>,
}

pub(super) fn locate(mesh: &SimplexMesh, loc: &Locator, p: &[f64]) -> Option<Located> {
    for &c in loc.candidates(p) {
        if let Some(l) = barycentric(mesh, c as usize, p) {
            if l[..=mesh.dim].iter().all(|x| *x >= -INSIDE) {
                return Some(Located { cell: c as usize, lam: l[..=mesh.dim].to_vec() });
            }
        }
    }
    None
}

// ------------------------------------------------------------------------------------------------------------- the commands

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
