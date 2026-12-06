// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Shared deterministic key helpers and Teixeira-Chew / Collino-Monk ray-invariance validation
//! across structured PML mesh builders (`pml_box`, `pml_cyl`, `pml_sphere`, `pml_geom`, `pml_geom3`).

pub use crate::adapt::work::{facet_key, FacetKey};
pub use crate::mesh::cells::canonical_quad_face;
use geom::eval::Evaluated;

/// Converts `D` coordinates into canonical IEEE bit patterns (`-0.0 == +0.0`) for `BTreeMap` vertex lookup.
#[inline]
pub fn key_bits<const D: usize>(p: &[f64; D]) -> [u64; D] {
    std::array::from_fn(|a| (p[a] + 0.0).to_bits())
}

/// Validates Teixeira-Chew / Collino-Monk analytic-continuation ray invariance (`d_u eps == 0`)
/// across all curvilinear absorbing-layer boundaries (`Spherical` and `Cylindrical`).
pub fn validate_pml_ray_invariance(ev: &Evaluated) -> Result<(), String> {
    ev.validate_pml_ray_invariance().map_err(|e| e.to_string())
}
