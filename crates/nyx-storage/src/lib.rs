// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Pure-Rust HDF5 storage engine types, read-budget guards, and layout configuration for `nyx`.

pub mod budget_core;
pub mod reader;
pub mod sweep;
pub mod writer;
pub mod xdmf;

use anyhow::{bail, Result};
use serde::{Deserialize, Serialize};

pub use reader::{
    fuzz_walk_untrusted, read_results_v4, read_results_v4_summary, read_results_v5, read_results_v5_summary, NyxReader,
    NyxSolutionData, NyxV3Summary,
};
pub use sweep::{atomic_rename, atomic_write_bytes, SkippedSweepPoint, SweepCheckpoint, SweepPoint};
pub use writer::{
    append_solved_mode_in_place, init_nyx_packed_streaming, write_nyx_packed, write_nyx_v3, write_results_v4,
    write_results_v4_view, write_results_v5, write_results_v5_view,
};
pub use xdmf::{
    generate_direct_xdmf, generate_results_xdmf, generate_results_xdmf_mixed, viz_link_name, write_direct_xdmf,
    write_results_xdmf, write_results_xdmf_mixed, XdmfFieldRef, XdmfPhysicsGrid, XdmfSolutionGrid, XdmfTarget,
};

/// Dataset storage layout for FEM cell and nodal fields.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum FieldStorageLayout {
    /// Packed 5D `[M, C, N_c, N_v, R]` or nodal 4D `[M, C, 2, N_dof]` chunked per mode
    /// with `Shuffle (id=2) + LZF (id=32000)`. Fast sweep/scratch layout.
    L2ShuffleLzfPacked,
    /// Maximum-speed scratch/hot-loop layout: Packed contiguous uncompressed.
    /// Enables single-positional-`pread` single-mode slicing.
    L3ContiguousPacked,
    /// Default Clean-Slate v5 layout: Packed `[M, C, N_c, N_v, R]` or nodal 4D `[M, C, 2, N_dof]`
    /// chunked per mode with `Shuffle (id=2) + Deflate(level=3)` via pure-Rust SIMD `zlib-rs`.
    #[default]
    L4ShuffleDeflatePacked,
}

impl FieldStorageLayout {
    /// Stable string identifier stored in HDF5 `/results/<physics>` `@field_layout` attributes.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::L2ShuffleLzfPacked => "L2ShuffleLzfPacked",
            Self::L3ContiguousPacked => "L3ContiguousPacked",
            Self::L4ShuffleDeflatePacked => "L4ShuffleDeflatePacked",
        }
    }

    /// Parses a `@field_layout` attribute string back into [`FieldStorageLayout`].
    pub fn parse(s: &str) -> Option<Self> {
        match s {
            "L2ShuffleLzfPacked" => Some(Self::L2ShuffleLzfPacked),
            "L3ContiguousPacked" => Some(Self::L3ContiguousPacked),
            "L4ShuffleDeflatePacked" => Some(Self::L4ShuffleDeflatePacked),
            _ => None,
        }
    }
}

/// Security & memory bounds enforced when opening untrusted or external `.h5` files (Gate EC-11).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ReadBudgetConfig {
    /// Maximum allowed bytes for a single whole-dataset read call (default: 512 MiB).
    /// Prevents corrupted v1 dataspace dimensions from triggering multi-TB allocations.
    pub max_dataset_bytes: u64,
    /// Maximum cumulative bytes across all datasets when materializing a full result file in memory
    /// (default: 8 GiB, overridable via `NYX_H5_MAX_BYTES`).
    pub max_total_result_bytes: u64,
    /// Maximum group traversal recursion depth (default: 24).
    pub max_group_depth: usize,
    /// Maximum number of solutions/modes accepted from an untrusted `n_solutions` attribute (default: 100_000).
    pub max_solutions: usize,
}

impl Default for ReadBudgetConfig {
    fn default() -> Self {
        Self {
            max_dataset_bytes: 512 * 1024 * 1024,
            max_total_result_bytes: 8 * 1024 * 1024 * 1024,
            max_group_depth: 24,
            max_solutions: 100_000,
        }
    }
}

impl ReadBudgetConfig {
    /// Returns [`ReadBudgetConfig::default()`], overriding `max_total_result_bytes` when the
    /// `NYX_H5_MAX_BYTES` environment variable is set to a positive integer byte count
    /// (and clamping `max_dataset_bytes` to `max_total_result_bytes` when `max_dataset_bytes > max_total_result_bytes`).
    pub fn from_env() -> Self {
        let mut cfg = Self::default();
        if let Some(limit) =
            std::env::var("NYX_H5_MAX_BYTES").ok().and_then(|s| s.trim().parse::<u64>().ok()).filter(|&n| n > 0)
        {
            cfg.max_total_result_bytes = limit;
            if cfg.max_dataset_bytes > limit {
                cfg.max_dataset_bytes = limit;
            }
        }
        cfg
    }
}

/// XDMF topology code for a linear 3-node triangle.
pub const CELL_TYPE_TRI: u8 = 4;
/// XDMF topology code for a linear 4-node quadrilateral.
pub const CELL_TYPE_QUAD: u8 = 5;
/// XDMF topology code for a linear 4-node tetrahedron.
pub const CELL_TYPE_TET: u8 = 6;
/// XDMF topology code for a linear 6-node triangular prism (wedge).
pub const CELL_TYPE_PRISM: u8 = 8;
/// XDMF topology code for a linear 8-node hexahedron.
pub const CELL_TYPE_HEX: u8 = 9;

/// Returns the number of corner vertices for an XDMF cell topology code, or `None` if unknown.
#[inline]
pub fn cell_type_n_verts(code: u8) -> Option<usize> {
    match code {
        CELL_TYPE_TRI => Some(3),
        CELL_TYPE_QUAD => Some(4),
        CELL_TYPE_TET => Some(4),
        CELL_TYPE_PRISM => Some(6),
        CELL_TYPE_HEX => Some(8),
        _ => None,
    }
}

/// Complete mesh topology, connectivity, coordinates, and optional curved-edge geometry.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct MeshData {
    pub cell_topology: String,
    pub element_family: String,
    pub element_degree: i64,
    pub space_dimension: i64,
    pub cell_labels: Vec<i32>,
    pub cells_shape: [usize; 2],
    pub cells: Vec<u32>,
    pub facet_labels: Vec<i32>,
    pub facets_shape: [usize; 2],
    pub facets: Vec<u32>,
    pub points_shape: [usize; 2],
    pub points: Vec<f64>,
    #[serde(default)]
    pub edge_node_pairs: Vec<[u32; 2]>,
    #[serde(default)]
    pub edge_node_points: Vec<[f64; 3]>,
    #[serde(default)]
    pub qp_edge_pairs: Vec<[u32; 2]>,
    /// XDMF cell type codes (`CELL_TYPE_*`), non-empty only for native mixed-cell meshes.
    #[serde(default)]
    pub cell_types: Vec<u8>,
    /// CSR offsets (`len = n_cells + 1`) into `cells` when [`Self::is_mixed`] is true.
    #[serde(default)]
    pub cell_offsets: Vec<u32>,
    /// CSR offsets (`len = n_facets + 1`) into `facets` when [`Self::is_mixed`] is true.
    #[serde(default)]
    pub facet_offsets: Vec<u32>,
    /// Curved quad-face center node keys (`canonical_quad_face`) for native mixed meshes.
    #[serde(default)]
    pub quad_face_node_keys: Vec<[u32; 4]>,
    /// Curved quad-face center coordinates paired 1:1 with `quad_face_node_keys`.
    #[serde(default)]
    pub quad_face_node_points: Vec<[f64; 3]>,
    /// Optional JSON-encoded arbitrary-order (`p > 2`) curved geometry, omitted when `None`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub ho_geom_json: Option<String>,
}

impl MeshData {
    /// True when the mesh stores variable-shape native mixed cells (`cell_types` populated).
    #[inline]
    pub fn is_mixed(&self) -> bool {
        !self.cell_types.is_empty()
    }

    /// Number of cells in either pure-simplex or native mixed representation.
    #[inline]
    pub fn n_cells(&self) -> usize {
        if self.is_mixed() {
            self.cell_types.len()
        } else {
            self.cells_shape[0]
        }
    }
}

/// Name usable as an HDF5 link: `/` is the path separator; empty or `"."` is prefixed with `_`.
pub fn link_name(name: &str) -> String {
    let n: String = name.chars().map(|c| if c == '/' { '_' } else { c }).collect();
    if n.is_empty() || n == "." {
        format!("_{n}")
    } else {
        n
    }
}

/// Text of the `cell_order` attribute describing node ordering for cell fields and `cells`.
pub fn cell_order_text(dim: usize, order: usize) -> &'static str {
    match (dim, order) {
        (2, 1) => "v0 v1 v2",
        (3, 1) => "v0 v1 v2 v3",
        (2, _) => "v0 v1 v2 e01 e02 e12",
        _ => "v0 v1 v2 v3 e01 e02 e03 e12 e13 e23",
    }
}

/// Scalar output value stored in `/results/<physics>/scalars`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum ScalarRecord {
    Num(f64),
    Text(String),
}

/// Deterministic run provenance and serialized check/material metadata stored on root & `/provenance`.
#[derive(Clone, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
pub struct ProvenanceRecord {
    pub writer: String,
    pub processes: i64,
    pub nyx_version: String,
    pub git_commit: String,
    pub rustc_version: String,
    pub nyx_threads: i64,
    pub nyx_factor_threads: i64,
    pub validated_json: Vec<u8>,
    pub materials_json: Vec<u8>,
}

/// Nodal field payload in `nyx-results` v4 (`fields/<idx>_<name>`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FieldRecord {
    pub name: String,
    pub unit: String,
    pub components: Vec<String>,
    pub values: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_order: Option<u8>,
}

impl FieldRecord {
    pub fn new(name: String, unit: String, components: Vec<String>, values: Vec<f64>) -> Self {
        Self { name, unit, components, values, sample_order: None }
    }

    pub fn with_sample_order(mut self, sample_order: Option<u8>) -> Self {
        self.sample_order = sample_order;
        self
    }
}

/// Per-cell field component payload (`cell_fields_packed` in L2/L3 or `cell_fields/<idx>_<name>` in L1).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CellFieldRecord {
    pub name: String,
    pub unit: String,
    pub nloc: usize,
    pub re: Vec<f64>,
    pub im: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_order: Option<u8>,
}

impl CellFieldRecord {
    pub fn new(name: String, unit: String, nloc: usize, re: Vec<f64>, im: Vec<f64>) -> Self {
        Self { name, unit, nloc, re, im, sample_order: None }
    }

    pub fn with_sample_order(mut self, sample_order: Option<u8>) -> Self {
        self.sample_order = sample_order;
        self
    }
}

/// Descriptor for a derived nodal visualization field omitted on disk and reconstructed lazily on read.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct OmittedDerivedField {
    pub name: String,
    pub unit: String,
    pub kind: String,
    pub scale: f64,
    pub orig_index: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_order: Option<u8>,
}

/// Scalar gauge metadata persisted as HDF5 attributes (`@rot_re`, `@rot_im`, `@y_is_quadrature`, `@viz_omitted_json`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SolutionVizGauge {
    pub rot_re: f64,
    pub rot_im: f64,
    pub y_is_quadrature: bool,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub omitted: Vec<OmittedDerivedField>,
}

/// Serialized 2D unique-slice modal basis payload stored under `/results/<physics>/eme_basis/slice_<s>`.
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
pub struct EmeBasisSliceRecord {
    pub order: usize,
    pub n_modes: usize,
    pub n_edge_dofs: usize,
    pub n_scalar_dofs: usize,
    pub points: Vec<f64>,
    pub cells: Vec<u32>,
    pub cell_labels: Vec<i32>,
    pub neff_fwd: Vec<[f64; 2]>,
    pub neff_bwd: Vec<[f64; 2]>,
    pub beta_fwd: Vec<[f64; 2]>,
    pub beta_bwd: Vec<[f64; 2]>,
    pub et: Vec<f64>,
    pub phi: Vec<f64>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mui_wafer: Vec<f64>,
}

/// Serialized propagation segment modal amplitude entry stored under `/results/<physics>/eme_basis/segments`.
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
pub struct EmeBasisSegmentRecord {
    pub y_mesh_lo: f64,
    pub y_mesh_hi: f64,
    pub length_m: f64,
    pub unique_slice: usize,
    pub n_modes: usize,
    pub a_seg: Vec<[f64; 2]>,
    pub b_seg: Vec<[f64; 2]>,
}

/// Generative EME modal field basis stored natively under `/results/<physics>/eme_basis`.
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
pub struct EmeBasisRecord {
    pub freq_hz: f64,
    pub order: usize,
    pub slices: Vec<EmeBasisSliceRecord>,
    pub segments: Vec<EmeBasisSegmentRecord>,
}

/// Single solution entry inside a solved physics group (`solution_<k>`).
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
pub struct SolutionRecord {
    pub label: String,
    pub value: Option<f64>,
    pub eigenvalue: Option<[f64; 2]>,
    pub fields: Vec<FieldRecord>,
    pub cell_fields: Vec<CellFieldRecord>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub viz_gauge: Option<SolutionVizGauge>,
}

/// All datasets and metadata for one solved physics (`/results/<physics>`).
#[derive(Clone, Debug, PartialEq, Default, Serialize, Deserialize)]
pub struct PhysicsResultRecord {
    pub physics: String,
    pub study: String,
    pub order: u8,
    pub dim: u8,
    pub dofs: usize,
    pub seconds: f64,
    pub scalars: Vec<(String, ScalarRecord)>,
    pub log: Vec<String>,
    pub diagnostics_json: Option<Vec<u8>>,
    pub error_budget_json: Option<Vec<u8>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mode_scalars_json: Option<Vec<u8>>,
    /// Polynomial order used to sample `/results/<physics>/{points,dof_cells}` (`None` falls back to `order`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub field_sample_order: Option<u8>,
    /// Flattened `[dofs, dim]` coordinates for `/results/<physics>/points` (empty when omitted).
    pub dof_points: Vec<f64>,
    /// Flattened `[n_cells, cell_nloc]` connectivity (`u32::MAX` padded) for `/results/<physics>/dof_cells`.
    pub dof_cells: Vec<u32>,
    /// Number of local DOFs per cell for `dof_cells`.
    pub cell_nloc: usize,
    /// Optional per-physics mesh stored under `/results/<physics>/mesh` (`mesh_by_physics`, ADR 135 / SEC-08).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh: Option<MeshData>,
    /// Optional serialized [`nyx_physics::SolveExtensions`] payload stored at `/results/<physics>/extensions_json`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extensions_json: Option<Vec<u8>>,
    /// Optional generative EME modal field basis stored natively at `/results/<physics>/eme_basis`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub eme_basis: Option<EmeBasisRecord>,
    pub solutions: Vec<SolutionRecord>,
}

/// Borrowed scalar view used by [`write_results_v4_view`] for zero-copy HDF5 serialization.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ScalarView<'a> {
    Num(f64),
    Text(&'a str),
}

/// Borrowed mesh view used by [`write_results_v4_view`] without cloning point/cell buffers.
#[derive(Clone, Copy, Debug)]
pub struct MeshView<'a> {
    pub cell_topology: &'a str,
    pub element_family: &'a str,
    pub element_degree: i64,
    pub space_dimension: i64,
    pub cell_labels: &'a [i32],
    pub cells_shape: [usize; 2],
    pub cells: &'a [u32],
    pub facet_labels: &'a [i32],
    pub facets_shape: [usize; 2],
    pub facets: &'a [u32],
    pub points_shape: [usize; 2],
    pub points: &'a [f64],
    pub edge_node_pairs: &'a [[u32; 2]],
    pub edge_node_points: &'a [[f64; 3]],
    pub qp_edge_pairs: &'a [[u32; 2]],
    pub cell_types: &'a [u8],
    pub cell_offsets: &'a [u32],
    pub facet_offsets: &'a [u32],
    pub quad_face_node_keys: &'a [[u32; 4]],
    pub quad_face_node_points: &'a [[f64; 3]],
    pub ho_geom_json: Option<&'a str>,
}

impl MeshView<'_> {
    /// True when the borrowed mesh carries native mixed cell types/offsets.
    #[inline]
    pub fn is_mixed(&self) -> bool {
        !self.cell_types.is_empty()
    }

    /// Number of cells in either pure-simplex or native mixed representation.
    #[inline]
    pub fn n_cells(&self) -> usize {
        if self.is_mixed() {
            self.cell_types.len()
        } else {
            self.cells_shape[0]
        }
    }
}

/// Borrowed provenance metadata view used by [`write_results_v4_view`].
#[derive(Clone, Copy, Debug)]
pub struct ProvenanceView<'a> {
    pub writer: &'a str,
    pub processes: i64,
    pub nyx_version: &'a str,
    pub git_commit: &'a str,
    pub rustc_version: &'a str,
    pub nyx_threads: i64,
    pub nyx_factor_threads: i64,
    pub validated_json: &'a [u8],
    pub materials_json: &'a [u8],
}

/// Borrowed nodal field view used by [`write_results_v4_view`].
#[derive(Clone, Copy, Debug)]
pub struct FieldView<'a> {
    pub name: &'a str,
    pub unit: &'a str,
    pub components: &'a [String],
    pub values: &'a [f64],
    pub sample_order: Option<u8>,
}

/// Borrowed cell-field component view used by [`write_results_v4_view`].
#[derive(Clone, Copy, Debug)]
pub struct CellFieldView<'a> {
    pub name: &'a str,
    pub unit: &'a str,
    pub nloc: usize,
    pub re: &'a [f64],
    pub im: &'a [f64],
    pub sample_order: Option<u8>,
}

/// Borrowed single-solution view used by [`write_results_v5_view`].
#[derive(Clone, Debug)]
pub struct SolutionView<'a> {
    pub label: &'a str,
    pub value: Option<f64>,
    pub eigenvalue: Option<[f64; 2]>,
    pub fields: Vec<FieldView<'a>>,
    pub cell_fields: Vec<CellFieldView<'a>>,
    pub viz_gauge: Option<&'a SolutionVizGauge>,
}

/// Borrowed per-physics result view used by [`write_results_v5_view`].
#[derive(Clone, Debug)]
pub struct PhysicsResultView<'a> {
    pub physics: &'a str,
    pub study: &'a str,
    pub order: u8,
    pub dim: u8,
    pub dofs: usize,
    pub seconds: f64,
    pub scalars: Vec<(&'a str, ScalarView<'a>)>,
    pub log: &'a [String],
    pub diagnostics_json: Option<&'a [u8]>,
    pub error_budget_json: Option<&'a [u8]>,
    pub mode_scalars_json: Option<&'a [u8]>,
    pub extensions_json: Option<&'a [u8]>,
    pub field_sample_order: Option<u8>,
    pub dof_points: &'a [f64],
    pub dof_cells: &'a [u32],
    pub cell_nloc: usize,
    pub mesh: Option<MeshView<'a>>,
    pub eme_basis: Option<&'a EmeBasisRecord>,
    pub solutions: Vec<SolutionView<'a>>,
}

/// Borrowed `nyx-results` v4 payload written by [`write_results_v4_view`].
#[derive(Clone, Debug)]
pub struct ResultsFileView<'a> {
    pub project_json: &'a str,
    pub mesh: MeshView<'a>,
    pub mesh_dim: usize,
    pub mesh_points_count: usize,
    pub mesh_cells_count: usize,
    pub fields_saved: bool,
    pub provenance: ProvenanceView<'a>,
    pub results: Vec<(&'a str, PhysicsResultView<'a>)>,
}

impl MeshData {
    pub fn as_view(&self) -> MeshView<'_> {
        MeshView {
            cell_topology: &self.cell_topology,
            element_family: &self.element_family,
            element_degree: self.element_degree,
            space_dimension: self.space_dimension,
            cell_labels: &self.cell_labels,
            cells_shape: self.cells_shape,
            cells: &self.cells,
            facet_labels: &self.facet_labels,
            facets_shape: self.facets_shape,
            facets: &self.facets,
            points_shape: self.points_shape,
            points: &self.points,
            edge_node_pairs: &self.edge_node_pairs,
            edge_node_points: &self.edge_node_points,
            qp_edge_pairs: &self.qp_edge_pairs,
            cell_types: &self.cell_types,
            cell_offsets: &self.cell_offsets,
            facet_offsets: &self.facet_offsets,
            quad_face_node_keys: &self.quad_face_node_keys,
            quad_face_node_points: &self.quad_face_node_points,
            ho_geom_json: self.ho_geom_json.as_deref(),
        }
    }
}

impl ProvenanceRecord {
    pub fn as_view(&self) -> ProvenanceView<'_> {
        ProvenanceView {
            writer: &self.writer,
            processes: self.processes,
            nyx_version: &self.nyx_version,
            git_commit: &self.git_commit,
            rustc_version: &self.rustc_version,
            nyx_threads: self.nyx_threads,
            nyx_factor_threads: self.nyx_factor_threads,
            validated_json: &self.validated_json,
            materials_json: &self.materials_json,
        }
    }
}

impl FieldRecord {
    pub fn as_view(&self) -> FieldView<'_> {
        FieldView {
            name: &self.name,
            unit: &self.unit,
            components: &self.components,
            values: &self.values,
            sample_order: self.sample_order,
        }
    }
}

impl CellFieldRecord {
    pub fn as_view(&self) -> CellFieldView<'_> {
        CellFieldView {
            name: &self.name,
            unit: &self.unit,
            nloc: self.nloc,
            re: &self.re,
            im: &self.im,
            sample_order: self.sample_order,
        }
    }
}

impl SolutionRecord {
    pub fn as_view(&self) -> SolutionView<'_> {
        SolutionView {
            label: &self.label,
            value: self.value,
            eigenvalue: self.eigenvalue,
            fields: self.fields.iter().map(FieldRecord::as_view).collect(),
            cell_fields: self.cell_fields.iter().map(CellFieldRecord::as_view).collect(),
            viz_gauge: self.viz_gauge.as_ref(),
        }
    }
}

impl PhysicsResultRecord {
    pub fn as_view(&self) -> PhysicsResultView<'_> {
        PhysicsResultView {
            physics: &self.physics,
            study: &self.study,
            order: self.order,
            dim: self.dim,
            dofs: self.dofs,
            seconds: self.seconds,
            scalars: self
                .scalars
                .iter()
                .map(|(k, v)| {
                    (
                        k.as_str(),
                        match v {
                            ScalarRecord::Num(x) => ScalarView::Num(*x),
                            ScalarRecord::Text(t) => ScalarView::Text(t.as_str()),
                        },
                    )
                })
                .collect(),
            log: &self.log,
            diagnostics_json: self.diagnostics_json.as_deref(),
            error_budget_json: self.error_budget_json.as_deref(),
            mode_scalars_json: self.mode_scalars_json.as_deref(),
            extensions_json: self.extensions_json.as_deref(),
            field_sample_order: self.field_sample_order,
            dof_points: &self.dof_points,
            dof_cells: &self.dof_cells,
            cell_nloc: self.cell_nloc,
            mesh: self.mesh.as_ref().map(MeshData::as_view),
            eme_basis: self.eme_basis.as_ref(),
            solutions: self.solutions.iter().map(SolutionRecord::as_view).collect(),
        }
    }
}

impl ResultsFileRecord {
    pub fn as_view(&self) -> ResultsFileView<'_> {
        ResultsFileView {
            project_json: &self.project_json,
            mesh: self.mesh.as_view(),
            mesh_dim: self.mesh_dim,
            mesh_points_count: self.mesh_points_count,
            mesh_cells_count: self.mesh_cells_count,
            fields_saved: self.fields_saved,
            provenance: self.provenance.as_view(),
            results: self.results.iter().map(|(c, r)| (c.as_str(), r.as_view())).collect(),
        }
    }
}

/// Complete `nyx-results` v4 file payload transferred across crate boundaries without solver/mesh types.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ResultsFileRecord {
    pub project_json: String,
    pub mesh: MeshData,
    pub mesh_dim: usize,
    pub mesh_points_count: usize,
    pub mesh_cells_count: usize,
    pub fields_saved: bool,
    pub provenance: ProvenanceRecord,
    pub results: Vec<(String, PhysicsResultRecord)>,
}

/// Lightweight per-physics summary read without loading heavy mesh or field datasets.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PhysicsSummaryRecord {
    pub physics: String,
    pub study: String,
    pub order: u8,
    pub dim: u8,
    pub dofs: usize,
    pub seconds: f64,
    pub solutions: usize,
    pub scalars: Vec<(String, ScalarRecord)>,
    pub diagnostics_json: Option<Vec<u8>>,
    pub error_budget_json: Option<Vec<u8>>,
}

/// Lightweight metadata summary of a `nyx-results` v3/v4 file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ResultsSummaryRecord {
    pub project: String,
    pub dim: usize,
    pub points: usize,
    pub cells: usize,
    pub results: Vec<(String, PhysicsSummaryRecord)>,
    pub materials_json: Option<Vec<u8>>,
}

/// Eigenvalue and label summary for a single mode or solution.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ModeHeader {
    pub mode_index: usize,
    pub eig_re: f64,
    pub eig_im: f64,
    pub label: String,
}

/// Metadata for a single packed cell-field component stored in `/results/<physics>/cell_fields_meta`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PackedComponentMeta {
    pub name: String,
    pub unit: String,
    pub nloc: usize,
    pub has_im: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_order: Option<u8>,
}

/// Metadata for a single continuous nodal component stored in `/results/<physics>/nodal_fields_meta`.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct PackedNodalMeta {
    pub name: String,
    pub unit: String,
    pub has_im: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_order: Option<u8>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cell_field_order: Option<usize>,
}

/// Exact 0-ULP (`to_bits()`) comparison of two `f64` slices.
pub fn assert_f64_bits_eq(context: &str, actual: &[f64], expected: &[f64]) -> Result<()> {
    if actual.len() != expected.len() {
        bail!("{}: length mismatch (actual {}, expected {})", context, actual.len(), expected.len());
    }
    for (i, (&a, &e)) in actual.iter().zip(expected.iter()).enumerate() {
        if a.to_bits() != e.to_bits() {
            bail!(
                "{}[{}]: 0-ULP mismatch: actual={} (0x{:016x}) vs expected={} (0x{:016x})",
                context,
                i,
                a,
                a.to_bits(),
                e,
                e.to_bits()
            );
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn layout_string_round_trip() {
        for l in [
            FieldStorageLayout::L2ShuffleLzfPacked,
            FieldStorageLayout::L3ContiguousPacked,
            FieldStorageLayout::L4ShuffleDeflatePacked,
        ] {
            assert_eq!(FieldStorageLayout::parse(l.as_str()), Some(l));
        }
        assert_eq!(FieldStorageLayout::default(), FieldStorageLayout::L4ShuffleDeflatePacked);
        assert_eq!(FieldStorageLayout::parse("unknown"), None);
    }

    #[test]
    fn f64_bits_eq_distinguishes_signed_zero_and_nan_payloads() {
        assert!(assert_f64_bits_eq("pos_zero", &[0.0], &[0.0]).is_ok());
        assert!(assert_f64_bits_eq("sign_zero", &[0.0], &[-0.0]).is_err());
        let nan1 = f64::from_bits(0x7ff8_0000_0000_1234);
        let nan2 = f64::from_bits(0x7ff8_0000_0000_5678);
        assert!(assert_f64_bits_eq("same_nan", &[nan1], &[nan1]).is_ok());
        assert!(assert_f64_bits_eq("diff_nan", &[nan1], &[nan2]).is_err());
    }

    #[test]
    fn viz_link_sanitization() {
        assert_eq!(viz_link_name("00_|E|"), "_E_");
        assert_eq!(viz_link_name("03_Re Ex"), "Re_Ex");
        assert_eq!(viz_link_name("plain_name"), "plain_name");
    }

    #[test]
    fn read_budget_config_defaults_and_env() {
        let def = ReadBudgetConfig::default();
        assert_eq!(def.max_dataset_bytes, 512 * 1024 * 1024);
        assert_eq!(def.max_total_result_bytes, 8 * 1024 * 1024 * 1024);
        assert_eq!(def.max_group_depth, 24);
        assert_eq!(def.max_solutions, 100_000);
        let env_cfg = ReadBudgetConfig::from_env();
        assert!(env_cfg.max_total_result_bytes > 0);
    }
}
