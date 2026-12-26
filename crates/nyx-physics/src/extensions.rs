// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Pure POD typed solver extensions stored on [`crate::SolveResult::extensions`] (`solve_result` `v2.3`).
//!
//! Moves structured EME cascade caches (`EmeData`) and DGTD time-domain caches (`DgtdData`) out of
//! `SolveResult::scalars` (`Scalar::Text` JSON smuggling) while maintaining backward-compatible fallback
//! reading from legacy `scalars` entries.

use crate::result::{Scalar, SolveResult};
use serde::{Deserialize, Serialize};

/// Legacy scalar key carrying serialized [`EmeData`] on `ems` `eme` results (`ADR 140`).
pub const EME_DATA_KEY: &str = "eme cascade data";

/// Legacy scalar key carrying serialized [`DgtdData`] on `ems` `dgtd` results (`ADR 144`).
pub const DGTD_DATA_KEY: &str = "dgtd time-domain data";

/// Extracted resonance mode from `ResonanceFinder` (SVD Matrix-Pencil / Prony harmonic inversion).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PronyResonance {
    pub freq_hz: f64,
    pub q_factor: f64,
    pub decay_rate_rad_s: f64,
    pub amplitude: f64,
    pub phase_rad: f64,
    pub rel_error: f64,
}

/// Cached summary of one deduplicated 2D cross-section slice inside [`EmeData`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EmeUniqueSliceSummary {
    /// Hex-encoded BLAKE3 digest of the canonical slice geometry, boundary conditions, bend radius, and local material/temperature state.
    pub blake3_hash: String,
    pub sample_y_m: f64,
    pub n_modes: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bend_radius_m: Option<f64>,
    /// Forward (`+y`) effective indices `[re, im]`.
    pub neff_fwd: Vec<[f64; 2]>,
    /// Backward (`-y`) effective indices `[re, im]` (negated convention so passive decay is `Im <= 0`).
    pub neff_bwd: Vec<[f64; 2]>,
    /// Forward (`+y`) propagation constants `beta_fwd` (`rad/m`, passive `Im <= 0` guaranteed).
    pub beta_fwd: Vec<[f64; 2]>,
    /// Backward (`-y`) effective propagation constants `beta_bwd` (`rad/m`, passive `Im <= 0` guaranteed so `exp(-j beta_bwd L_c)` decays).
    pub beta_bwd: Vec<[f64; 2]>,
    /// Intra-slice biorthogonal self-pairings `D_{mm} = int (e_tilde_m^* x h_m) . y_hat dS`.
    pub d_self: Vec<[f64; 2]>,
    /// Dual intra-slice pairings `D_tilde_{mm} = int (e_m x h_tilde_m^*) . y_hat dS`.
    pub d_self_tilde: Vec<[f64; 2]>,
}

/// Cached cross-power and biorthogonal interface overlap matrices between ordered slice pair `(left_id, right_id)`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EmeInterfaceOverlap {
    pub left_id: usize,
    pub right_id: usize,
    pub n_left: usize,
    pub n_right: usize,
    pub d_left: Vec<[f64; 2]>,
    pub d_right_tilde: Vec<[f64; 2]>,
    /// `n_left x n_right` matrix `V_{LR}(m, n) = int (e_tilde_m^(L)* x h_n^(R)) . y_hat dS`.
    pub v_lr: Vec<Vec<[f64; 2]>>,
    /// `n_left x n_right` matrix `W_{LR}(m, n) = int (e_m^(L) x h_tilde_n^(R)*) . y_hat dS`.
    pub w_lr: Vec<Vec<[f64; 2]>>,
    /// Symmetric cross-power overlap `O_{c,c+1}(m, n) = 0.5 int (E_m^(c) x H_n^(c+1)* + E_n^(c+1)* x H_m^(c)) . y_hat dS`.
    pub cross_power_overlap: Vec<Vec<[f64; 2]>>,
    /// Full `(n_left + n_right) x (n_left + n_right)` interface scattering matrix `S_if`.
    pub s_interface: Vec<Vec<[f64; 2]>>,
}

/// Recursive cascade tree stored in [`EmeData`] preserving both flat segment indices and periodic subgrids.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum EmeCascadeNode {
    Segment {
        segment_index: usize,
        unique_slice: usize,
        length_m: f64,
        n_modes: usize,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        bend_radius_m: Option<f64>,
    },
    Composite {
        children: Vec<EmeCascadeNode>,
    },
    Periodic {
        subgrid_index: usize,
        unit_cell: Box<EmeCascadeNode>,
        num_reps: usize,
    },
}

/// Complete serializable EME cascade cache stored in [`SolveExtensions::eme`].
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EmeData {
    pub freq_hz: f64,
    pub y_range_m: [f64; 2],
    pub total_segments: usize,
    pub total_periodic_subgrids: usize,
    pub unique_slices: Vec<EmeUniqueSliceSummary>,
    pub tree: EmeCascadeNode,
    pub interfaces: Vec<EmeInterfaceOverlap>,
    /// Optional explicit input waveport-to-slice-0 overlap (`left_id = usize::MAX - 1`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub input_port_overlap: Option<EmeInterfaceOverlap>,
    /// Optional explicit slice-(C-1)-to-output waveport overlap (`right_id = usize::MAX`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub output_port_overlap: Option<EmeInterfaceOverlap>,
    /// Mapping from output port index `0..P` to `(is_output_side, channel_index_on_side)`.
    pub port_channels: Vec<(bool, usize)>,
    pub ports: Vec<String>,
    pub port_z0_ohm: Vec<f64>,
}

impl EmeData {
    /// Returns the nominal segment propagation lengths `L_c` (`0..self.total_segments`) stored in `self.tree`.
    pub fn segment_lengths(&self) -> Vec<f64> {
        let mut out = vec![0.0; self.total_segments];
        fn visit(node: &EmeCascadeNode, out: &mut [f64]) {
            match node {
                EmeCascadeNode::Segment { segment_index, length_m, .. } => {
                    if let Some(slot) = out.get_mut(*segment_index) {
                        *slot = *length_m;
                    }
                }
                EmeCascadeNode::Composite { children } => {
                    for ch in children {
                        visit(ch, out);
                    }
                }
                EmeCascadeNode::Periodic { unit_cell, .. } => visit(unit_cell, out),
            }
        }
        visit(&self.tree, &mut out);
        out
    }

    /// Reads [`EmeData`] from `result.extensions.eme`, falling back to legacy `result.scalars[EME_DATA_KEY]`.
    pub fn of(result: &SolveResult) -> Option<Self> {
        if let Some(eme) = result.extensions.as_ref().and_then(|ext| ext.eme.as_ref()) {
            return Some(eme.clone());
        }
        result.scalars.iter().find(|(k, _)| k == EME_DATA_KEY).and_then(|(_, v)| match v {
            Scalar::Text(t) => serde_json::from_str(t).ok(),
            Scalar::Num(_) => None,
        })
    }

    /// Legacy encoder returning a `(String, Scalar)` pair for `SolveResult::scalars`.
    pub fn scalar(&self) -> Result<(String, Scalar), String> {
        let txt = serde_json::to_string(self).map_err(|e| format!("failed to serialize EmeData: {e}"))?;
        Ok((EME_DATA_KEY.to_string(), Scalar::Text(txt)))
    }
}

/// Spectral flux summary recorded by one `Dgtd` frequency-domain `FluxMonitor`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DgtdFluxSpectrum {
    pub name: String,
    pub freqs_hz: Vec<f64>,
    /// Unnormalized Parseval spectral energy flux `0.5 Re int (E_hat x H_hat^*) . n dS` (`W * s^2`).
    #[serde(default)]
    pub raw_flux_w_s2: Vec<f64>,
    /// Time-averaged real Poynting flux normalized by incident pulse spectrum `|s_hat(w)|^2` (`W`).
    pub flux_w: Vec<f64>,
    /// Complex tangential electric and magnetic field overlap integrals `[re, im]` normalized by `s_hat(w)`.
    pub e_avg: Vec<[f64; 2]>,
    pub h_avg: Vec<[f64; 2]>,
}

/// Time-series probe waveform recorded by `FieldTimeMonitor`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DgtdTimeSeries {
    pub position: [f64; 3],
    pub cell_index: usize,
    pub e_t: Vec<[f64; 3]>,
    pub h_t: Vec<[f64; 3]>,
    /// Extracted cavity resonances `(f_0, Q)` when FDM analysis is requested.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub resonances: Vec<PronyResonance>,
}

/// Serialized time-domain diagnostics, LTS work statistics, energy history, and monitor outputs of `Study::Dgtd`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DgtdData {
    pub basis_order: usize,
    pub n_cells: usize,
    pub total_dofs: usize,
    pub dt_min_s: f64,
    pub dt_max_s: f64,
    pub h_min_m: f64,
    pub h_max_m: f64,
    pub n_lts_tiers: usize,
    pub cells_per_tier: Vec<usize>,
    pub n_macro_steps: usize,
    pub n_finest_steps: usize,
    /// Total element-stage RHS evaluations performed during `solve_dgtd`.
    pub total_element_updates: u64,
    /// Equivalent element-stage RHS evaluations that uniform global `dt_0` stepping would require.
    pub equivalent_uniform_updates: u64,
    /// Theoretical and measured LTS work speedup factor `equivalent_uniform_updates / total_element_updates`.
    pub lts_work_speedup: f64,
    pub solve_time_s: f64,
    pub times_s: Vec<f64>,
    pub energy_j: Vec<f64>,
    pub pulse_spectrum: Vec<[f64; 2]>,
    pub time_monitors: Vec<DgtdTimeSeries>,
    pub flux_monitors: Vec<DgtdFluxSpectrum>,
}

impl DgtdData {
    /// Reads [`DgtdData`] from `result.extensions.dgtd`, falling back to legacy `result.scalars[DGTD_DATA_KEY]`.
    pub fn of(result: &SolveResult) -> Option<Self> {
        if let Some(dgtd) = result.extensions.as_ref().and_then(|ext| ext.dgtd.as_ref()) {
            return Some(dgtd.clone());
        }
        result.scalars.iter().find(|(n, _)| n == DGTD_DATA_KEY).and_then(|(_, v)| match v {
            Scalar::Text(t) => serde_json::from_str(t).ok(),
            Scalar::Num(_) => None,
        })
    }

    /// Legacy encoder returning a `(String, Scalar)` pair for `SolveResult::scalars`.
    pub fn scalar(&self) -> (String, Scalar) {
        let text = serde_json::to_string(self).unwrap_or_default();
        (DGTD_DATA_KEY.to_string(), Scalar::Text(text))
    }
}

/// Typed solver-specific extensions carried on [`SolveResult::extensions`] (`v2.3+`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SolveExtensions {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eme: Option<EmeData>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eme_basis: Option<crate::eme_basis::EmeFieldBasis>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dgtd: Option<DgtdData>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hp_modes: Option<crate::hp_modal::HpModalData>,
}

impl SolveExtensions {
    /// Returns `true` when no extension payload is populated.
    pub fn is_empty(&self) -> bool {
        self.eme.is_none() && self.eme_basis.is_none() && self.dgtd.is_none() && self.hp_modes.is_none()
    }
}
