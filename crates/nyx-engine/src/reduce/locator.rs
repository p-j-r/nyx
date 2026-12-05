// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! BVH spatial cell locator for point probes and line cuts on native mixed meshes.

use super::{invalid, INSIDE};
use femcore::mesh::MixedDiscretisation;
use femcore::transfer::{SourceMesh, TransferIndex, TransferOptions};
use nyx_physics::Error;
use serde_json::{json, Value};
use std::collections::BTreeMap;

/// Spatial cell locator backed by `TransferIndex`'s per-cell BVH over `MixedDiscretisation`.
pub(super) struct Locator<'a> {
    index: TransferIndex<'a>,
}

impl<'a> Locator<'a> {
    pub(super) fn new(mesh: &'a MixedDiscretisation) -> Locator<'a> {
        let empty = BTreeMap::new();
        let opts = TransferOptions { inside_tol: INSIDE, snap_rel: 0.0, parallel: false, ..Default::default() };
        Locator {
            index: TransferIndex::new(SourceMesh::Mixed(mesh), &empty, opts)
                .expect("mixed mesh TransferIndex locator construction succeeds"),
        }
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
