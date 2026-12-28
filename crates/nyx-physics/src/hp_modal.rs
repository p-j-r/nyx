// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Arbitrary-order `hp` modal coefficient payloads stored on [`crate::extensions::SolveExtensions::hp_modes`].
//!
//! Keeps full `p = 3..=8` modal vectors alongside the P1/P2 sampled nodal and cell fields carried on
//! [`crate::result::SolveResult::solutions`], together with the order specification and optional
//! periodic vertex keys required to deterministically reconstruct the matching [`HpDofMap`].

use crate::result::SolveResult;
use femcore::hp::dofmap::HpDofMap;
use femcore::hp::{HpOrderSpec, HpSpace};
use femcore::mesh::mixed::MixedDiscretisation;
use serde::{Deserialize, Serialize};

/// Finite-element space family of a stored arbitrary-order `hp` modal vector.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HpFieldSpace {
    H1,
    HCurl,
}

/// One arbitrary-order `hp` eigenmode vector in canonical [`HpDofMap`] order.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HpModalSolution {
    /// Component names (e.g. `["ux", "uy", "uz"]` or `["Ex", "Ey", "Ez"]`).
    pub names: Vec<String>,
    /// Physical unit of the stored modal components.
    pub unit: String,
    /// Real part of length `n_comp * n_dofs`, interleaved `[n_comp * d + comp]` matching
    /// `femcore::hp::assemble_h1_elastic_3d`.
    pub re: Vec<f64>,
    /// Imaginary part (empty for real modes; length `n_comp * n_dofs` for complex modes).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub im: Vec<f64>,
}

/// Arbitrary-order `hp` modal storage payload attached to [`crate::extensions::SolveExtensions::hp_modes`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct HpModalData {
    /// Finite-element space family (`H1` or `HCurl`).
    pub space: HpFieldSpace,
    /// Uniform polynomial order (or nominal order when `cell_orders` is populated).
    pub order: u8,
    /// Number of interleaved components per global DOF.
    pub n_comp: usize,
    /// Per-cell polynomial orders for variable-order [`HpOrderSpec`]; empty when uniform `order`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cell_orders: Vec<u8>,
    /// Canonical vertex keys for periodic vertex alignment; empty for default identity `0..n_points`.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub vkey: Vec<u32>,
    /// Stored modal vectors aligned with [`SolveResult::solutions`].
    pub solutions: Vec<HpModalSolution>,
}

impl HpModalData {
    /// Returns the stored [`HpModalData`] payload on `result`, if present.
    pub fn of(result: &SolveResult) -> Option<&Self> {
        result.extensions.as_ref().and_then(|ext| ext.hp_modes.as_ref())
    }

    /// Deterministically reconstructs the matching [`HpDofMap`] on `mesh`.
    pub fn reconstruct_dof_map(&self, mesh: &MixedDiscretisation) -> HpDofMap {
        let space = match self.space {
            HpFieldSpace::H1 => HpSpace::H1,
            HpFieldSpace::HCurl => HpSpace::HCurl,
        };
        let spec = if self.cell_orders.is_empty() {
            HpOrderSpec::uniform(mesh, self.order)
        } else {
            HpOrderSpec::from_cell_orders(mesh, self.cell_orders.clone())
        };
        if self.vkey.is_empty() {
            HpDofMap::new(mesh, space, spec)
        } else {
            HpDofMap::with_vkey(mesh, space, spec, self.vkey.clone())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::extensions::SolveExtensions;
    use femcore::mesh::cells::{CellMesh, CellType};

    fn two_tet_mesh() -> MixedDiscretisation {
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [1.0, 1.0, 1.0]];
        cm.push_cell(CellType::Tet, &[0, 1, 2, 3], 1);
        cm.push_cell(CellType::Tet, &[1, 2, 4, 3], 1);
        crate::Mesh::D3(cm).discretise_mixed().unwrap()
    }

    #[test]
    fn json_round_trip_and_dof_map_reconstruction() {
        let mesh = two_tet_mesh();
        let expected_h1 = HpDofMap::new(&mesh, HpSpace::H1, HpOrderSpec::uniform(&mesh, 4));
        let hp = HpModalData {
            space: HpFieldSpace::H1,
            order: 4,
            n_comp: 3,
            cell_orders: Vec::new(),
            vkey: Vec::new(),
            solutions: vec![
                HpModalSolution {
                    names: vec!["ux".into(), "uy".into(), "uz".into()],
                    unit: "m".into(),
                    re: (0..3 * expected_h1.n_dofs).map(|i| (i as f64) * 0.25 - 1.0).collect(),
                    im: Vec::new(),
                },
                HpModalSolution {
                    names: vec!["ux".into(), "uy".into(), "uz".into()],
                    unit: "m".into(),
                    re: vec![0.5; 3 * expected_h1.n_dofs],
                    im: vec![-0.25; 3 * expected_h1.n_dofs],
                },
            ],
        };
        let ext = SolveExtensions { hp_modes: Some(hp.clone()), ..Default::default() };
        assert!(!ext.is_empty());
        let result = SolveResult {
            physics: "sms".into(),
            study: "modes".into(),
            order: 4,
            dim: 3,
            dofs: 3 * expected_h1.n_dofs,
            extensions: Some(ext),
            ..Default::default()
        };
        assert_eq!(HpModalData::of(&SolveResult::default()), None);
        assert_eq!(HpModalData::of(&result), Some(&hp));

        let json_val = serde_json::to_value(&result).unwrap();
        let hp_json = &json_val["extensions"]["hp_modes"];
        assert_eq!(hp_json["space"], "h1");
        assert!(hp_json.get("cell_orders").is_none());
        assert!(hp_json.get("vkey").is_none());
        assert!(hp_json["solutions"][0].get("im").is_none());
        assert!(hp_json["solutions"][1].get("im").is_some());

        let round: SolveResult = serde_json::from_value(json_val).unwrap();
        assert_eq!(round, result);
        let rt_hp = HpModalData::of(&round).unwrap();
        let dm = rt_hp.reconstruct_dof_map(&mesh);
        assert_eq!(dm.space, expected_h1.space);
        assert_eq!(dm.n_dofs, expected_h1.n_dofs);
        assert_eq!(dm.spec, expected_h1.spec);
        assert_eq!(dm.vkey, expected_h1.vkey);
        assert_eq!(dm.cell_dof_offsets, expected_h1.cell_dof_offsets);
        assert_eq!(dm.cell_dofs_flat, expected_h1.cell_dofs_flat);

        // Variable cell orders + non-identity periodic vkey on HCurl.
        let cell_orders = vec![3u8, 5u8];
        let vkey = vec![4u32, 3, 2, 1, 0];
        let expected_hc = HpDofMap::with_vkey(
            &mesh,
            HpSpace::HCurl,
            HpOrderSpec::from_cell_orders(&mesh, cell_orders.clone()),
            vkey.clone(),
        );
        let hp_var =
            HpModalData { space: HpFieldSpace::HCurl, order: 5, n_comp: 1, cell_orders, vkey, solutions: Vec::new() };
        let encoded = serde_json::to_value(&hp_var).unwrap();
        assert_eq!(encoded["space"], "h_curl");
        let dm_var = hp_var.reconstruct_dof_map(&mesh);
        assert_eq!(dm_var.space, expected_hc.space);
        assert_eq!(dm_var.n_dofs, expected_hc.n_dofs);
        assert_eq!(dm_var.spec, expected_hc.spec);
        assert_eq!(dm_var.vkey, expected_hc.vkey);
        assert_eq!(dm_var.cell_orientations, expected_hc.cell_orientations);
        assert_eq!(dm_var.cell_dofs_flat, expected_hc.cell_dofs_flat);
    }
}
