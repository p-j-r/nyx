// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Bounded-memory streaming HDF5 reader (`File::open_streaming`), mode slicer, and untrusted fuzz walker.

use crate::{
    assert_f64_bits_eq, cell_type_n_verts, CellFieldRecord, EmeBasisRecord, EmeBasisSegmentRecord, EmeBasisSliceRecord,
    FieldRecord, MeshData, ModeHeader, OmittedDerivedField, PackedComponentMeta, PackedNodalMeta, PhysicsResultRecord,
    PhysicsSummaryRecord, ProvenanceRecord, ReadBudgetConfig, ResultsFileRecord, ResultsSummaryRecord, ScalarRecord,
    SolutionRecord, SolutionVizGauge,
};
use anyhow::{anyhow, bail, Result};
use hdf5_pure::{AttrValue, Dataset, File, Group};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::path::Path;

/// Maximum total HDF5 group visits/OIDs allowed during [`fuzz_walk_untrusted`] before aborting
/// cyclic or exponential hardlink DAGs (`SEC-23`).
#[cfg(not(miri))]
pub const MAX_VISITED_GROUPS: usize = 10_000;
/// Reduced traversal limit under Miri so diamond-DAG rejection completes quickly.
#[cfg(miri)]
pub const MAX_VISITED_GROUPS: usize = 64;

/// Extracts a UTF-8 string attribute, handling both scalar strings (`as_str()`) and 1-element string arrays (`as_strings()`).
pub fn attr_str(attrs: &HashMap<String, AttrValue>, key: &str) -> Result<String> {
    let v = attrs.get(key).ok_or_else(|| anyhow!("missing string attr '{}'", key))?;
    if let Some(s) = v.as_str() {
        return Ok(s.to_string());
    }
    if let Some(arr) = v.as_strings() {
        if let Some(first) = arr.first() {
            return Ok(first.clone());
        }
    }
    bail!("attr '{}' is not a string: {:?}", key, v)
}

/// Extracts an integer attribute as `i64` (accepting `I8`/`I16`/`I32`/`I64`/`U8`/`U16`/`U32`/`U64`).
pub fn attr_i64(attrs: &HashMap<String, AttrValue>, key: &str) -> Result<i64> {
    let v = attrs.get(key).ok_or_else(|| anyhow!("missing int attr '{}'", key))?;
    v.as_i64()
        .or_else(|| v.as_u64().map(|u| u as i64))
        .ok_or_else(|| anyhow!("attr '{}' is not an integer: {:?}", key, v))
}

/// Extracts a scalar `f64` attribute.
pub fn attr_f64(attrs: &HashMap<String, AttrValue>, key: &str) -> Result<f64> {
    let v = attrs.get(key).ok_or_else(|| anyhow!("missing f64 attr '{}'", key))?;
    v.as_f64().ok_or_else(|| anyhow!("attr '{}' is not an f64: {:?}", key, v))
}

/// Tuple `(name, unit, nloc, re, im)` for one legacy v3 cell-field component.
pub type LegacyCellFieldEntry = (String, String, i64, Vec<f64>, Vec<f64>);

/// Tuple `(name, unit, components_json, data)` for one legacy v3 nodal field.
pub type LegacyNodalFieldEntry = (String, String, String, Vec<f64>);

/// Per-solution data in a legacy `nyx-results` v3 file.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NyxSolutionData {
    pub eig_re: f64,
    pub eig_im: f64,
    pub label: String,
    /// Map of component group name (e.g. `"00_Ex"`) -> `(name, unit, nloc, re, im)`.
    pub cell_fields: BTreeMap<String, LegacyCellFieldEntry>,
    pub fields_order_json: String,
    /// Map of field dataset name (e.g. `"00_|E|"`) -> `(name, unit, components, data)`.
    pub fields: BTreeMap<String, LegacyNodalFieldEntry>,
    /// Map of `/viz/<phys>/sol_<k>/<name>` dataset -> data.
    pub viz_fields: BTreeMap<String, Vec<f64>>,
}

/// Complete representation of a `nyx-results` v3 file for Gate 2 (`EC-01`) & Gate 3 (`EC-02`) 0-ULP verification.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct NyxV3Summary {
    pub format: String,
    pub version: i64,
    pub writer: String,
    pub processes: i64,
    pub project_bytes: Vec<u8>,
    pub mesh_cell_labels: Vec<i32>,
    pub mesh_cells_shape: [usize; 2],
    pub mesh_cells: Vec<u32>,
    pub mesh_facet_labels: Vec<i32>,
    pub mesh_facets_shape: [usize; 2],
    pub mesh_facets: Vec<u32>,
    pub mesh_points_shape: [usize; 2],
    pub mesh_points: Vec<f64>,
    pub physics: String,
    pub study: String,
    pub dim: i64,
    pub dofs: i64,
    pub n_solutions: i64,
    pub order: i64,
    pub seconds: f64,
    pub log_bytes: Vec<u8>,
    pub scalars_bytes: Vec<u8>,
    pub viz_topology: String,
    pub viz_cells_shape: [usize; 2],
    pub viz_cells: Vec<u32>,
    pub viz_points_shape: [usize; 2],
    pub viz_points: Vec<f64>,
    pub solutions: Vec<NyxSolutionData>,
}

impl NyxV3Summary {
    /// Verifies exact 0-ULP (`to_bits()`) bitwise equality against another [`NyxV3Summary`].
    pub fn verify_0_ulp(&self, expected: &Self, check_viz_links: bool) -> Result<()> {
        if self.format != expected.format
            || self.version != expected.version
            || self.writer != expected.writer
            || self.processes != expected.processes
        {
            bail!(
                "root attrs mismatch: actual=({},{},{},{}) vs expected=({},{},{},{})",
                self.format,
                self.version,
                self.writer,
                self.processes,
                expected.format,
                expected.version,
                expected.writer,
                expected.processes
            );
        }
        if self.project_bytes != expected.project_bytes {
            bail!("project bytes mismatch");
        }
        if self.mesh_cell_labels != expected.mesh_cell_labels {
            bail!("mesh/cell_labels mismatch");
        }
        if self.mesh_cells_shape != expected.mesh_cells_shape || self.mesh_cells != expected.mesh_cells {
            bail!("mesh/cells mismatch");
        }
        if self.mesh_facet_labels != expected.mesh_facet_labels {
            bail!("mesh/facet_labels mismatch");
        }
        if self.mesh_facets_shape != expected.mesh_facets_shape || self.mesh_facets != expected.mesh_facets {
            bail!("mesh/facets mismatch");
        }
        if self.mesh_points_shape != expected.mesh_points_shape {
            bail!("mesh/points shape mismatch");
        }
        assert_f64_bits_eq("mesh/points", &self.mesh_points, &expected.mesh_points)?;

        if self.physics != expected.physics
            || self.study != expected.study
            || self.dim != expected.dim
            || self.dofs != expected.dofs
            || self.n_solutions != expected.n_solutions
            || self.order != expected.order
            || self.seconds.to_bits() != expected.seconds.to_bits()
        {
            bail!("results/{} attributes mismatch", self.physics);
        }
        if self.log_bytes != expected.log_bytes || self.scalars_bytes != expected.scalars_bytes {
            bail!("results/{} log or scalars bytes mismatch", self.physics);
        }
        if self.viz_topology != expected.viz_topology
            || self.viz_cells_shape != expected.viz_cells_shape
            || self.viz_cells != expected.viz_cells
            || self.viz_points_shape != expected.viz_points_shape
        {
            bail!("viz/{} topology or cells mismatch", self.physics);
        }
        assert_f64_bits_eq("viz/points", &self.viz_points, &expected.viz_points)?;

        if self.solutions.len() != expected.solutions.len() {
            bail!("solutions count mismatch: {} vs {}", self.solutions.len(), expected.solutions.len());
        }
        for (k, (a_sol, e_sol)) in self.solutions.iter().zip(expected.solutions.iter()).enumerate() {
            if a_sol.eig_re.to_bits() != e_sol.eig_re.to_bits()
                || a_sol.eig_im.to_bits() != e_sol.eig_im.to_bits()
                || a_sol.label != e_sol.label
            {
                bail!("solution_{} attrs mismatch", k);
            }
            if a_sol.cell_fields.len() != e_sol.cell_fields.len() {
                bail!("solution_{} cell_fields count mismatch", k);
            }
            for (cf_key, (a_name, a_unit, a_nloc, a_re, a_im)) in &a_sol.cell_fields {
                let (e_name, e_unit, e_nloc, e_re, e_im) =
                    e_sol.cell_fields.get(cf_key).ok_or_else(|| anyhow!("missing cell_field {}", cf_key))?;
                if a_name != e_name || a_unit != e_unit || a_nloc != e_nloc {
                    bail!("solution_{}/cell_fields/{} attrs mismatch", k, cf_key);
                }
                assert_f64_bits_eq(&format!("solution_{}/cell_fields/{}/re", k, cf_key), a_re, e_re)?;
                assert_f64_bits_eq(&format!("solution_{}/cell_fields/{}/im", k, cf_key), a_im, e_im)?;
            }
            if a_sol.fields_order_json != e_sol.fields_order_json || a_sol.fields.len() != e_sol.fields.len() {
                bail!("solution_{}/fields metadata mismatch", k);
            }
            for (f_key, (a_name, a_unit, a_comp, a_data)) in &a_sol.fields {
                let (e_name, e_unit, e_comp, e_data) =
                    e_sol.fields.get(f_key).ok_or_else(|| anyhow!("missing field {}", f_key))?;
                if a_name != e_name || a_unit != e_unit || a_comp != e_comp {
                    bail!("solution_{}/fields/{} attrs mismatch", k, f_key);
                }
                assert_f64_bits_eq(&format!("solution_{}/fields/{}", k, f_key), a_data, e_data)?;
            }
            if check_viz_links {
                if a_sol.viz_fields.len() != e_sol.viz_fields.len() {
                    bail!("viz/sol_{} field count mismatch", k);
                }
                for (v_key, a_data) in &a_sol.viz_fields {
                    let e_data = e_sol.viz_fields.get(v_key).ok_or_else(|| anyhow!("missing viz field {}", v_key))?;
                    assert_f64_bits_eq(&format!("viz/sol_{}/{}", k, v_key), a_data, e_data)?;
                }
            }
        }
        Ok(())
    }
}

/// Bounded-memory streaming HDF5 reader for `nyx-results` files (Layouts L1, L2, and L3).
pub struct NyxReader {
    file: File,
    budget: ReadBudgetConfig,
    file_bytes: u64,
}

impl NyxReader {
    /// Opens an `.h5` file in streaming (`pread`) mode without buffering datasets into RAM.
    pub fn open(path: &Path, budget: ReadBudgetConfig) -> Result<Self> {
        let file_bytes = std::fs::metadata(path)?.len();
        let file = File::open_streaming(path)?;
        Ok(Self { file, budget, file_bytes })
    }

    /// Opens an in-memory `.h5` image with [`ReadBudgetConfig`] protection (used by untrusted fuzzing).
    pub fn from_bytes(bytes: Vec<u8>, budget: ReadBudgetConfig) -> Result<Self> {
        let file_bytes = bytes.len() as u64;
        let file = File::from_bytes(bytes)?;
        Ok(Self { file, budget, file_bytes })
    }

    /// Configured read budget for dataset and group traversal operations.
    pub fn budget(&self) -> ReadBudgetConfig {
        self.budget
    }

    /// Underlying `hdf5-pure` [`File`] handle.
    pub fn file(&self) -> &File {
        &self.file
    }

    fn account_bytes(&self, total_bytes: &mut u64, add_bytes: u64, context: &str) -> Result<()> {
        account_budget_bytes(total_bytes, add_bytes, self.budget.max_total_result_bytes, context)
    }

    /// Enforces [`ReadBudgetConfig::max_dataset_bytes`] using checked multiplication across `ds.shape()`.
    pub fn check_dataset_budget(&self, ds: &Dataset, elem_bytes: u64) -> Result<u64> {
        let shape = ds.shape()?;
        check_shape_budget(&shape, elem_bytes, self.budget.max_dataset_bytes)
    }

    fn check_dataset_budget_tracked(
        &self,
        ds: &Dataset,
        elem_bytes: u64,
        total_bytes: &mut u64,
        context: &str,
    ) -> Result<u64> {
        let elems = self.check_dataset_budget(ds, elem_bytes)?;
        let bytes = elems.checked_mul(elem_bytes).ok_or_else(|| anyhow!("dataset byte size overflow at {context}"))?;
        self.account_bytes(total_bytes, bytes, context)?;
        Ok(elems)
    }

    fn validate_n_solutions(&self, raw_n: i64, min_bytes_per_solution: u64, context: &str) -> Result<usize> {
        validate_solution_count(raw_n, min_bytes_per_solution, self.budget.max_solutions, self.file_bytes, context)
    }

    fn capped_solution_capacity(&self, n_solutions: usize) -> usize {
        capped_solution_capacity_for(n_solutions, self.budget.max_solutions, self.file_bytes)
    }

    /// Reads raw dataset bytes only after checking datatype size and dataspace dimensions against [`ReadBudgetConfig`].
    pub fn read_raw_checked(&self, ds: &Dataset) -> Result<Vec<u8>> {
        let mut total_bytes = 0u64;
        self.read_raw_checked_with_budget(ds, &mut total_bytes, "raw_dataset")
    }

    /// Reads raw dataset bytes while charging `total_bytes` against [`ReadBudgetConfig`].
    pub fn read_raw_checked_with_budget(&self, ds: &Dataset, total_bytes: &mut u64, context: &str) -> Result<Vec<u8>> {
        let elem_bytes = u64::from(ds.datatype()?.type_size()).max(1);
        self.check_dataset_budget_tracked(ds, elem_bytes, total_bytes, context)?;
        Ok(ds.read_raw()?)
    }

    /// Fast O(1) metadata scan of eigenmode headers for `physics` (`"ems"`, `"sms"`, etc.).
    /// Supports both packed `eigenvalues` (`[M, 2]` or streaming `[2 * M]`) and legacy per-solution
    /// attributes (`eig_re` / `eig_im` with mechanical `value` fallback and `eig_im = 0.0`).
    pub fn scan_mode_headers(&self, physics: &str) -> Result<Vec<ModeHeader>> {
        let mut total_bytes = 0u64;
        self.scan_mode_headers_with_budget(physics, &mut total_bytes)
    }

    /// Same as [`Self::scan_mode_headers`] while charging cumulative bytes against `total_bytes`.
    pub fn scan_mode_headers_with_budget(&self, physics: &str, total_bytes: &mut u64) -> Result<Vec<ModeHeader>> {
        let phys_path = format!("results/{physics}");
        let phys_grp = self.file.group(&phys_path)?;
        let phys_attrs = phys_grp.attrs()?;
        let raw_n = attr_i64(&phys_attrs, "n_solutions")?;

        let packed_eig_path = format!("{phys_path}/eigenvalues");
        if let Ok(ds_eig) = self.file.dataset(&packed_eig_path) {
            let n_solutions = self.validate_n_solutions(raw_n, 0, &phys_path)?;
            self.check_dataset_budget_tracked(&ds_eig, 8, total_bytes, &packed_eig_path)?;
            let raw = ds_eig.read_f64()?;
            let need =
                n_solutions.checked_mul(2).ok_or_else(|| anyhow!("n_solutions * 2 overflow at {}", packed_eig_path))?;
            if raw.len() < need {
                bail!("{} length {} < n_solutions * 2 ({})", packed_eig_path, raw.len(), need);
            }
            let labels_opt: Option<Vec<String>> =
                attr_str(&phys_attrs, "mode_labels_json").ok().and_then(|j| serde_json::from_str(&j).ok());
            let mut headers = Vec::with_capacity(self.capped_solution_capacity(n_solutions));
            for k in 0..n_solutions {
                let label = labels_opt
                    .as_ref()
                    .and_then(|v| v.get(k).cloned())
                    .or_else(|| {
                        self.file
                            .group(&format!("{phys_path}/solution_{k}"))
                            .ok()
                            .and_then(|g| g.attrs().ok())
                            .and_then(|a| attr_str(&a, "label").ok())
                    })
                    .unwrap_or_else(|| format!("mode_{k}"));
                let hdr_bytes = (std::mem::size_of::<ModeHeader>() as u64).saturating_add(label.len() as u64);
                self.account_bytes(total_bytes, hdr_bytes, &packed_eig_path)?;
                headers.push(ModeHeader { mode_index: k, eig_re: raw[k * 2], eig_im: raw[k * 2 + 1], label });
            }
            return Ok(headers);
        }

        let n_solutions = self.validate_n_solutions(raw_n, 8, &phys_path)?;
        let mut headers = Vec::with_capacity(self.capped_solution_capacity(n_solutions));
        for k in 0..n_solutions {
            let sol_path = format!("{phys_path}/solution_{k}");
            let sol_grp = self.file.group(&sol_path)?;
            let sattrs = sol_grp.attrs()?;
            let eig_re = attr_f64(&sattrs, "eig_re").or_else(|_| attr_f64(&sattrs, "value"))?;
            let eig_im = attr_f64(&sattrs, "eig_im").unwrap_or(0.0);
            let label = attr_str(&sattrs, "label").unwrap_or_default();
            let hdr_bytes = (std::mem::size_of::<ModeHeader>() as u64).saturating_add(label.len() as u64);
            self.account_bytes(total_bytes, hdr_bytes, &sol_path)?;
            headers.push(ModeHeader { mode_index: k, eig_re, eig_im, label });
        }
        Ok(headers)
    }

    /// Reads `/mesh` topology, connectivity, coordinates, and optional curved-edge geometry (`edge_node_pairs`, `edge_node_points`).
    /// Transparently handles both explicit `/mesh` attributes and legacy `nyx-results` v3/v4 files without `/mesh` attributes.
    pub fn read_mesh(&self) -> Result<MeshData> {
        let mut total_bytes = 0u64;
        self.read_mesh_with_budget(&mut total_bytes)
    }

    fn read_mesh_with_budget(&self, total_bytes: &mut u64) -> Result<MeshData> {
        let mesh_grp = self.file.group("mesh")?;
        let mattrs = mesh_grp.attrs()?;

        let ds_cl = self.file.dataset("mesh/cell_labels")?;
        self.check_dataset_budget_tracked(&ds_cl, 4, total_bytes, "mesh/cell_labels")?;
        let cell_labels = ds_cl.read_i32()?;

        let ds_c = self.file.dataset("mesh/cells")?;
        self.check_dataset_budget_tracked(&ds_c, 4, total_bytes, "mesh/cells")?;
        let cs = ds_c.shape()?;
        let cells_shape = shape_2d(&cs, "mesh/cells")?;
        let cells = ds_c.read_u32()?;

        let ds_fl = self.file.dataset("mesh/facet_labels")?;
        self.check_dataset_budget_tracked(&ds_fl, 4, total_bytes, "mesh/facet_labels")?;
        let facet_labels = ds_fl.read_i32()?;

        let ds_f = self.file.dataset("mesh/facets")?;
        self.check_dataset_budget_tracked(&ds_f, 4, total_bytes, "mesh/facets")?;
        let fs = ds_f.shape()?;
        let facets_shape = shape_2d(&fs, "mesh/facets")?;
        let facets = ds_f.read_u32()?;

        let ds_p = self.file.dataset("mesh/points")?;
        self.check_dataset_budget_tracked(&ds_p, 8, total_bytes, "mesh/points")?;
        let ps = ds_p.shape()?;
        let points_shape = shape_2d(&ps, "mesh/points")?;
        let points = ds_p.read_f64()?;

        let mut edge_node_pairs = Vec::new();
        if let Ok(ds_ep) = self.file.dataset("mesh/edge_node_pairs") {
            self.check_dataset_budget_tracked(&ds_ep, 4, total_bytes, "mesh/edge_node_pairs")?;
            let raw_pairs = ds_ep.read_u32()?;
            let (chunks, rem) = raw_pairs.as_chunks::<2>();
            if !rem.is_empty() {
                bail!("mesh/edge_node_pairs length {} is not a multiple of 2", raw_pairs.len());
            }
            edge_node_pairs.extend_from_slice(chunks);
        }

        let mut edge_node_points = Vec::new();
        if let Ok(ds_ept) = self.file.dataset("mesh/edge_node_points") {
            self.check_dataset_budget_tracked(&ds_ept, 8, total_bytes, "mesh/edge_node_points")?;
            let raw_pts = ds_ept.read_f64()?;
            let (chunks, rem) = raw_pts.as_chunks::<3>();
            if !rem.is_empty() {
                bail!("mesh/edge_node_points length {} is not a multiple of 3", raw_pts.len());
            }
            edge_node_points.extend_from_slice(chunks);
        }

        if edge_node_pairs.len() != edge_node_points.len() {
            bail!(
                "mesh curved edge count mismatch: {} pairs vs {} points",
                edge_node_pairs.len(),
                edge_node_points.len()
            );
        }

        let mut qp_edge_pairs = Vec::new();
        if let Ok(ds_qp) = self.file.dataset("mesh/qp_edge_pairs") {
            self.check_dataset_budget_tracked(&ds_qp, 4, total_bytes, "mesh/qp_edge_pairs")?;
            let raw_qp = ds_qp.read_u32()?;
            let (chunks, rem) = raw_qp.as_chunks::<2>();
            if !rem.is_empty() {
                bail!("mesh/qp_edge_pairs length {} is not a multiple of 2", raw_qp.len());
            }
            qp_edge_pairs.extend_from_slice(chunks);
        }

        let mut ho_geom_json = None;
        if let Ok(ds_ho) = self.file.dataset("mesh/ho_geom_json") {
            self.check_dataset_budget_tracked(&ds_ho, 1, total_bytes, "mesh/ho_geom_json")?;
            let bytes = ds_ho.read_u8()?;
            let text = String::from_utf8(bytes).map_err(|x| anyhow!("mesh/ho_geom_json is not valid UTF-8: {x}"))?;
            if !text.is_empty() {
                ho_geom_json = Some(text);
            }
        }

        let space_dimension = attr_i64(&mattrs, "space_dimension").unwrap_or(points_shape[1] as i64);
        let element_family = attr_str(&mattrs, "element_family").unwrap_or_else(|_| "Lagrange".to_string());
        let element_degree = attr_i64(&mattrs, "element_degree").unwrap_or_else(|_| {
            if (space_dimension == 2 && cells_shape[1] == 6) || (space_dimension == 3 && cells_shape[1] == 10) {
                2
            } else {
                1
            }
        });
        let cell_topology = attr_str(&mattrs, "cell_topology").unwrap_or_else(|_| {
            match (space_dimension, cells_shape[1], element_degree) {
                (2, 6, _) | (2, _, 2) => "Triangle_6".to_string(),
                (2, 3, _) => "Triangle".to_string(),
                (3, 10, _) | (3, _, 2) => "Tetrahedron_10".to_string(),
                (3, 4, _) => "Tetrahedron".to_string(),
                (d, nv, _) => format!("Simplex_{d}_{nv}"),
            }
        });

        Ok(MeshData {
            cell_topology,
            element_family,
            element_degree,
            space_dimension,
            cell_labels,
            cells_shape,
            cells,
            facet_labels,
            facets_shape,
            facets,
            points_shape,
            points,
            edge_node_pairs,
            edge_node_points,
            qp_edge_pairs,
            ho_geom_json,
            ..Default::default()
        })
    }

    /// Reads `/results/<physics>/cell_fields_meta` component descriptors if present.
    pub fn read_packed_components_meta(&self, physics: &str) -> Result<Option<Vec<PackedComponentMeta>>> {
        let mut total_bytes = 0u64;
        self.read_packed_components_meta_with_budget(physics, &mut total_bytes)
    }

    /// Reads `/results/<physics>/cell_fields_meta` while charging cumulative bytes against `total_bytes`.
    pub fn read_packed_components_meta_with_budget(
        &self,
        physics: &str,
        total_bytes: &mut u64,
    ) -> Result<Option<Vec<PackedComponentMeta>>> {
        let meta_path = format!("results/{physics}/cell_fields_meta");
        let Ok(ds) = self.file.dataset(&meta_path) else {
            return Ok(None);
        };
        self.check_dataset_budget_tracked(&ds, 1, total_bytes, &meta_path)?;
        let bytes = ds.read_u8()?;
        let parsed: Vec<PackedComponentMeta> = serde_json::from_slice(&bytes)?;
        Ok(Some(parsed))
    }

    /// Returns the logical 5D shape `[M, C, N_c, N_v, 2]` of `/results/<physics>/cell_fields_packed`
    /// (for both whole-file 5D datasets and rank-1 streaming datasets), or `Ok(None)` for legacy L1 v3 files.
    pub fn packed_logical_shape(&self, physics: &str) -> Result<Option<[usize; 5]>> {
        let packed_path = format!("results/{physics}/cell_fields_packed");
        let Ok(ds) = self.file.dataset(&packed_path) else {
            return Ok(None);
        };
        let shape = ds.shape()?;
        if shape.len() == 5 {
            return Ok(Some(shape_5d(&shape)?));
        }
        if shape.len() == 1 {
            let attrs = ds.attrs()?;
            let tail = attrs
                .get("logical_shape_tail")
                .and_then(AttrValue::to_i64s)
                .ok_or_else(|| anyhow!("rank-1 cell_fields_packed missing logical_shape_tail attribute"))?;
            let (partial, needs_nsol) = packed_shape_from_tail(shape[0], &tail)?;
            if needs_nsol {
                let phys_path = format!("results/{physics}");
                let pattrs = self.file.group(&phys_path)?.attrs()?;
                let m = self.validate_n_solutions(attr_i64(&pattrs, "n_solutions")?, 0, &phys_path)?;
                return Ok(Some([m, partial[1], partial[2], partial[3], partial[4]]));
            }
            return Ok(Some(partial));
        }
        bail!("unexpected rank {} for {}", shape.len(), packed_path)
    }

    /// Bounded-memory single-mode slice reader (Gate 4 `EC-09` & `BM-2`).
    /// Dispatches to `ds.read_f64_rows` on `L2`/`L3`/`L1-packed` datasets (decompressing only chunk `mode_idx`),
    /// or reconstructs `[C, N_c, N_v, 2]` (`[re, im]` interleaved) from legacy `/results/<phys>/solution_<k>/cell_fields`.
    pub fn read_mode_cell_fields(&self, physics: &str, mode_idx: usize) -> Result<Vec<f64>> {
        let mut total_bytes = 0u64;
        self.read_mode_cell_fields_with_budget(physics, mode_idx, &mut total_bytes)
    }

    /// Same as [`Self::read_mode_cell_fields`] while charging cumulative bytes against `total_bytes`.
    pub fn read_mode_cell_fields_with_budget(
        &self,
        physics: &str,
        mode_idx: usize,
        total_bytes: &mut u64,
    ) -> Result<Vec<f64>> {
        let packed_path = format!("results/{physics}/cell_fields_packed");
        if let Ok(ds) = self.file.dataset(&packed_path) {
            let shape = ds.shape()?;
            if shape.len() == 5 {
                let (row_elems, row_bytes) = packed_5d_slice_bytes(&shape, mode_idx, self.budget.max_dataset_bytes)?;
                self.account_bytes(total_bytes, row_bytes, &packed_path)?;
                if row_elems == 0 {
                    return Ok(Vec::new());
                }
                return Ok(ds.read_f64_rows(mode_idx as u64, 1)?);
            }
            if shape.len() == 1 {
                let attrs = ds.attrs()?;
                let tail = attrs
                    .get("logical_shape_tail")
                    .and_then(AttrValue::to_i64s)
                    .ok_or_else(|| anyhow!("rank-1 cell_fields_packed missing logical_shape_tail attribute"))?;
                let (mode_elems, mode_bytes, start) =
                    packed_1d_slice_range(shape[0], &tail, mode_idx, self.budget.max_dataset_bytes)?;
                self.account_bytes(total_bytes, mode_bytes, &packed_path)?;
                if mode_elems == 0 {
                    let phys_path = format!("results/{physics}");
                    let pattrs = self.file.group(&phys_path)?.attrs()?;
                    let n_sol = self.validate_n_solutions(attr_i64(&pattrs, "n_solutions")?, 0, &phys_path)?;
                    if mode_idx >= n_sol {
                        bail!("mode_idx {} out of bounds for n_solutions={}", mode_idx, n_sol);
                    }
                    return Ok(Vec::new());
                }
                return Ok(ds.read_f64_rows(start, mode_elems)?);
            }
            bail!("unsupported cell_fields_packed rank {} (shape {:?})", shape.len(), shape);
        }

        // Legacy L1/v3/v4 fallback: read `/results/<phys>/solution_<k>/cell_fields/<comp>/{re,im}`
        let cf_path = format!("results/{physics}/solution_{mode_idx}/cell_fields");
        let cf_grp = self.file.group(&cf_path)?;
        let mut comp_names = cf_grp.groups()?;
        comp_names.sort();
        let mut out = Vec::new();
        for cname in comp_names {
            let re_path = format!("{cf_path}/{cname}/re");
            let ds_re = self.file.dataset(&re_path)?;
            self.check_dataset_budget_tracked(&ds_re, 8, total_bytes, &re_path)?;
            let re = ds_re.read_f64()?;

            let im_path = format!("{cf_path}/{cname}/im");
            let im = if let Ok(ds_im) = self.file.dataset(&im_path) {
                self.check_dataset_budget_tracked(&ds_im, 8, total_bytes, &im_path)?;
                ds_im.read_f64()?
            } else {
                let im_bytes =
                    (re.len() as u64).checked_mul(8).ok_or_else(|| anyhow!("{}: im byte size overflow", im_path))?;
                self.account_bytes(total_bytes, im_bytes, &im_path)?;
                vec![0.0; re.len()]
            };
            if re.len() != im.len() {
                bail!("{}/{}: re.len() {} != im.len() {}", cf_path, cname, re.len(), im.len());
            }
            let inter_elems =
                re.len().checked_mul(2).ok_or_else(|| anyhow!("{}/{}: interleaved length overflow", cf_path, cname))?;
            out.try_reserve(inter_elems)
                .map_err(|e| anyhow!("{}/{}: allocation failed for {} elements: {}", cf_path, cname, inter_elems, e))?;
            for (&r, &i) in re.iter().zip(im.iter()) {
                out.push(r);
                out.push(i);
            }
        }
        Ok(out)
    }

    /// Reads the complete `nyx-results` v3 structure for the first alphabetically sorted physics group under `/results`.
    pub fn read_nyx_v3_summary(&self, read_viz_links: bool) -> Result<NyxV3Summary> {
        let res_root = self.file.group("results")?;
        let mut phys_groups = res_root.groups()?;
        phys_groups.sort();
        let physics = phys_groups.first().ok_or_else(|| anyhow!("no physics group under /results"))?.clone();
        self.read_nyx_v3_summary_for_physics(&physics, read_viz_links)
    }

    /// Reads the complete `nyx-results` v3 structure for a specific `physics` group under `/results`.
    pub fn read_nyx_v3_summary_for_physics(&self, physics: &str, read_viz_links: bool) -> Result<NyxV3Summary> {
        let mut total_bytes = 0u64;
        self.read_nyx_v3_summary_for_physics_with_budget(physics, read_viz_links, &mut total_bytes)
    }

    /// Same as [`Self::read_nyx_v3_summary_for_physics`] while charging cumulative bytes against `total_bytes`.
    pub fn read_nyx_v3_summary_for_physics_with_budget(
        &self,
        physics: &str,
        read_viz_links: bool,
        total_bytes: &mut u64,
    ) -> Result<NyxV3Summary> {
        let root_attrs = self.file.root().attrs()?;
        let format = attr_str(&root_attrs, "format")?;
        let version = attr_i64(&root_attrs, "version")?;
        let writer = attr_str(&root_attrs, "writer")?;
        let processes = attr_i64(&root_attrs, "processes")?;

        let ds_proj = self.file.dataset("project")?;
        self.check_dataset_budget_tracked(&ds_proj, 1, total_bytes, "project")?;
        let project_bytes = ds_proj.read_u8()?;

        let ds_cell_labels = self.file.dataset("mesh/cell_labels")?;
        self.check_dataset_budget_tracked(&ds_cell_labels, 4, total_bytes, "mesh/cell_labels")?;
        let mesh_cell_labels = ds_cell_labels.read_i32()?;

        let ds_cells = self.file.dataset("mesh/cells")?;
        self.check_dataset_budget_tracked(&ds_cells, 4, total_bytes, "mesh/cells")?;
        let mesh_cells_shape = shape_2d(&ds_cells.shape()?, "mesh/cells")?;
        let mesh_cells = ds_cells.read_u32()?;

        let ds_facet_labels = self.file.dataset("mesh/facet_labels")?;
        self.check_dataset_budget_tracked(&ds_facet_labels, 4, total_bytes, "mesh/facet_labels")?;
        let mesh_facet_labels = ds_facet_labels.read_i32()?;

        let ds_facets = self.file.dataset("mesh/facets")?;
        self.check_dataset_budget_tracked(&ds_facets, 4, total_bytes, "mesh/facets")?;
        let mesh_facets_shape = shape_2d(&ds_facets.shape()?, "mesh/facets")?;
        let mesh_facets = ds_facets.read_u32()?;

        let ds_points = self.file.dataset("mesh/points")?;
        self.check_dataset_budget_tracked(&ds_points, 8, total_bytes, "mesh/points")?;
        let mesh_points_shape = shape_2d(&ds_points.shape()?, "mesh/points")?;
        let mesh_points = ds_points.read_f64()?;

        let phys_path = format!("results/{physics}");
        let phys_grp = self.file.group(&phys_path)?;
        let phys_attrs = phys_grp.attrs()?;
        let study = attr_str(&phys_attrs, "study")?;
        let dim = attr_i64(&phys_attrs, "dim")?;
        let dofs = attr_i64(&phys_attrs, "dofs")?;
        let n_solutions = attr_i64(&phys_attrs, "n_solutions")?;
        let order = attr_i64(&phys_attrs, "order")?;
        let seconds = attr_f64(&phys_attrs, "seconds")?;

        let ds_log = phys_grp.dataset("log")?;
        self.check_dataset_budget_tracked(&ds_log, 1, total_bytes, &format!("{phys_path}/log"))?;
        let log_bytes = ds_log.read_u8()?;

        let ds_scalars = phys_grp.dataset("scalars")?;
        self.check_dataset_budget_tracked(&ds_scalars, 1, total_bytes, &format!("{phys_path}/scalars"))?;
        let scalars_bytes = ds_scalars.read_u8()?;

        let viz_phys = self.file.group(&format!("viz/{physics}"))?;
        let viz_attrs = viz_phys.attrs()?;
        let viz_topology = attr_str(&viz_attrs, "topology")?;

        let ds_vcells = viz_phys.dataset("cells")?;
        self.check_dataset_budget_tracked(&ds_vcells, 4, total_bytes, &format!("viz/{physics}/cells"))?;
        let viz_cells_shape = shape_2d(&ds_vcells.shape()?, "viz/cells")?;
        let viz_cells = ds_vcells.read_u32()?;

        let ds_vpoints = viz_phys.dataset("points")?;
        self.check_dataset_budget_tracked(&ds_vpoints, 8, total_bytes, &format!("viz/{physics}/points"))?;
        let viz_points_shape = shape_2d(&ds_vpoints.shape()?, "viz/points")?;
        let viz_points = ds_vpoints.read_f64()?;

        let n_sol = self.validate_n_solutions(n_solutions, 8, &phys_path)?;
        let mut solutions = Vec::with_capacity(self.capped_solution_capacity(n_sol));
        for k in 0..n_sol {
            let sol_grp = phys_grp.group(&format!("solution_{k}"))?;
            let sol_attrs = sol_grp.attrs()?;
            let eig_re = attr_f64(&sol_attrs, "eig_re").or_else(|_| attr_f64(&sol_attrs, "value")).unwrap_or(0.0);
            let eig_im = attr_f64(&sol_attrs, "eig_im").unwrap_or(0.0);
            let label = attr_str(&sol_attrs, "label")?;

            let cf_grp = sol_grp.group("cell_fields")?;
            let mut cf_names = cf_grp.groups()?;
            cf_names.sort();
            let mut cell_fields = BTreeMap::new();
            for cf_key in cf_names {
                let comp_grp = cf_grp.group(&cf_key)?;
                let comp_attrs = comp_grp.attrs()?;
                let c_name = attr_str(&comp_attrs, "name")?;
                let c_unit = attr_str(&comp_attrs, "unit")?;
                let c_nloc = attr_i64(&comp_attrs, "nloc")?;

                let re_ctx = format!("{phys_path}/solution_{k}/cell_fields/{cf_key}/re");
                let ds_re = comp_grp.dataset("re")?;
                self.check_dataset_budget_tracked(&ds_re, 8, total_bytes, &re_ctx)?;
                let re = ds_re.read_f64()?;

                let im_ctx = format!("{phys_path}/solution_{k}/cell_fields/{cf_key}/im");
                let im = if let Ok(ds_im) = comp_grp.dataset("im") {
                    self.check_dataset_budget_tracked(&ds_im, 8, total_bytes, &im_ctx)?;
                    ds_im.read_f64()?
                } else {
                    let im_bytes =
                        (re.len() as u64).checked_mul(8).ok_or_else(|| anyhow!("{}: im byte size overflow", im_ctx))?;
                    self.account_bytes(total_bytes, im_bytes, &im_ctx)?;
                    vec![0.0; re.len()]
                };
                if re.len() != im.len() {
                    bail!(
                        "{phys_path}/solution_{k}/cell_fields/{cf_key}: re.len() {} != im.len() {}",
                        re.len(),
                        im.len()
                    );
                }
                cell_fields.insert(cf_key, (c_name, c_unit, c_nloc, re, im));
            }

            let f_grp = sol_grp.group("fields")?;
            let f_attrs = f_grp.attrs()?;
            let fields_order_json = attr_str(&f_attrs, "order")?;
            let mut f_names = f_grp.datasets()?;
            f_names.sort();
            let mut fields = BTreeMap::new();
            for f_key in f_names {
                let ds = f_grp.dataset(&f_key)?;
                self.check_dataset_budget_tracked(
                    &ds,
                    8,
                    total_bytes,
                    &format!("{phys_path}/solution_{k}/fields/{f_key}"),
                )?;
                let ds_attrs = ds.attrs()?;
                let f_name = attr_str(&ds_attrs, "name")?;
                let f_unit = attr_str(&ds_attrs, "unit")?;
                let f_comp = attr_str(&ds_attrs, "components")?;
                let data = ds.read_f64()?;
                fields.insert(f_key, (f_name, f_unit, f_comp, data));
            }

            let mut viz_fields = BTreeMap::new();
            if read_viz_links {
                let vsol_grp = viz_phys.group(&format!("sol_{k}"))?;
                let mut v_names = vsol_grp.datasets()?;
                v_names.sort();
                for v_key in v_names {
                    let v_ds = vsol_grp.dataset(&v_key)?;
                    self.check_dataset_budget_tracked(
                        &v_ds,
                        8,
                        total_bytes,
                        &format!("viz/{physics}/sol_{k}/{v_key}"),
                    )?;
                    let v_data = v_ds.read_f64()?;
                    viz_fields.insert(v_key, v_data);
                }
            }

            solutions.push(NyxSolutionData {
                eig_re,
                eig_im,
                label,
                cell_fields,
                fields_order_json,
                fields,
                viz_fields,
            });
        }

        Ok(NyxV3Summary {
            format,
            version,
            writer,
            processes,
            project_bytes,
            mesh_cell_labels,
            mesh_cells_shape,
            mesh_cells,
            mesh_facet_labels,
            mesh_facets_shape,
            mesh_facets,
            mesh_points_shape,
            mesh_points,
            physics: physics.to_string(),
            study,
            dim,
            dofs,
            n_solutions,
            order,
            seconds,
            log_bytes,
            scalars_bytes,
            viz_topology,
            viz_cells_shape,
            viz_cells,
            viz_points_shape,
            viz_points,
            solutions,
        })
    }
}

pub(crate) fn check_shape_budget(shape: &[u64], elem_bytes: u64, max_dataset_bytes: u64) -> Result<u64> {
    crate::budget_core::check_shape_budget_core(shape, elem_bytes, max_dataset_bytes).map_err(|e| match e {
        crate::budget_core::BudgetErr::Overflow => anyhow!("dataset shape/byte size overflow: {:?}", shape),
        crate::budget_core::BudgetErr::ExceedsBudget => {
            let elems = shape.iter().try_fold(1u64, |acc, &d| acc.checked_mul(d)).unwrap_or(u64::MAX);
            let bytes = elems.saturating_mul(elem_bytes);
            anyhow!("dataset size {} B exceeds configured read budget {} B", bytes, max_dataset_bytes)
        }
        _ => anyhow!("invalid dataset shape budget: {:?}", shape),
    })
}

pub(crate) fn account_budget_bytes(
    total_bytes: &mut u64,
    add_bytes: u64,
    max_total_result_bytes: u64,
    context: &str,
) -> Result<()> {
    let next = crate::budget_core::account_budget_bytes_core(*total_bytes, add_bytes, max_total_result_bytes).map_err(
        |e| match e {
            crate::budget_core::BudgetErr::Overflow => anyhow!("cumulative result byte count overflow at {context}"),
            crate::budget_core::BudgetErr::ExceedsBudget => {
                let over = total_bytes.saturating_add(add_bytes);
                anyhow!(
                    "cumulative result size {} B exceeds configured total read budget {} B at {context}",
                    over,
                    max_total_result_bytes
                )
            }
            _ => anyhow!("cumulative result budget error at {context}"),
        },
    )?;
    *total_bytes = next;
    Ok(())
}

fn validate_solution_count(
    raw_n: i64,
    min_bytes_per_solution: u64,
    max_solutions: usize,
    file_bytes: u64,
    context: &str,
) -> Result<usize> {
    let n_u64 = crate::budget_core::validate_solution_count_core(
        raw_n,
        min_bytes_per_solution,
        max_solutions as u64,
        file_bytes,
    )
    .map_err(|e| match e {
        crate::budget_core::BudgetErr::NegativeDimension => anyhow!("negative n_solutions {} at {}", raw_n, context),
        crate::budget_core::BudgetErr::ExceedsBudget => {
            let n = raw_n.max(0) as u64;
            if n > max_solutions as u64 {
                anyhow!("n_solutions {} exceeds configured max_solutions budget {} at {}", n, max_solutions, context)
            } else {
                let min_needed = n.saturating_mul(min_bytes_per_solution);
                anyhow!(
                    "declared n_solutions {} requires at least {} B, exceeding file size {} B at {}",
                    n,
                    min_needed,
                    file_bytes,
                    context
                )
            }
        }
        _ => anyhow!("invalid n_solutions {} at {}", raw_n, context),
    })?;
    usize::try_from(n_u64).map_err(|_| anyhow!("n_solutions {} overflows usize at {}", raw_n, context))
}

fn capped_solution_capacity_for(n_solutions: usize, max_solutions: usize, file_bytes: u64) -> usize {
    crate::budget_core::capped_solution_capacity_core(n_solutions as u64, max_solutions as u64, file_bytes) as usize
}

fn shape_2d(shape: &[u64], label: &str) -> Result<[usize; 2]> {
    match shape {
        [r, c] => Ok([
            usize::try_from(*r).map_err(|_| anyhow!("2D shape row {} overflows usize for {}", r, label))?,
            usize::try_from(*c).map_err(|_| anyhow!("2D shape col {} overflows usize for {}", c, label))?,
        ]),
        [0] => Ok([0, 0]),
        _ => bail!("expected 2D shape for {}, got {:?}", label, shape),
    }
}

fn shape_5d(shape: &[u64]) -> Result<[usize; 5]> {
    if shape.len() != 5 {
        bail!("expected 5D shape, got {:?}", shape);
    }
    Ok([
        usize::try_from(shape[0]).map_err(|_| anyhow!("5D dim 0 overflows usize"))?,
        usize::try_from(shape[1]).map_err(|_| anyhow!("5D dim 1 overflows usize"))?,
        usize::try_from(shape[2]).map_err(|_| anyhow!("5D dim 2 overflows usize"))?,
        usize::try_from(shape[3]).map_err(|_| anyhow!("5D dim 3 overflows usize"))?,
        usize::try_from(shape[4]).map_err(|_| anyhow!("5D dim 4 overflows usize"))?,
    ])
}

fn packed_shape_from_tail(flat_len: u64, tail: &[i64]) -> Result<([usize; 5], bool)> {
    let tail4: [i64; 4] =
        tail.try_into().map_err(|_| anyhow!("invalid logical_shape_tail length {}: expected 4", tail.len()))?;
    let _ = usize::try_from(flat_len).map_err(|_| anyhow!("packed flat_len overflows usize"))?;
    let (dims, needs_nsol) = crate::budget_core::packed_shape_from_tail_core(flat_len, tail4).map_err(|e| match e {
        crate::budget_core::BudgetErr::NegativeDimension => {
            anyhow!("negative logical_shape_tail dimension: {:?}", tail)
        }
        crate::budget_core::BudgetErr::Overflow => anyhow!("logical_shape_tail overflow"),
        _ => anyhow!("invalid logical_shape_tail: {:?}", tail),
    })?;
    Ok((
        [
            usize::try_from(dims[0]).map_err(|_| anyhow!("packed mode count overflows usize"))?,
            usize::try_from(dims[1]).map_err(|_| anyhow!("logical_shape_tail[0] overflows usize"))?,
            usize::try_from(dims[2]).map_err(|_| anyhow!("logical_shape_tail[1] overflows usize"))?,
            usize::try_from(dims[3]).map_err(|_| anyhow!("logical_shape_tail[2] overflows usize"))?,
            usize::try_from(dims[4]).map_err(|_| anyhow!("logical_shape_tail[3] overflows usize"))?,
        ],
        needs_nsol,
    ))
}

fn packed_5d_slice_bytes(shape: &[u64], mode_idx: usize, max_dataset_bytes: u64) -> Result<(u64, u64)> {
    let shape5: [u64; 5] = shape.try_into().map_err(|_| anyhow!("expected 5D shape, got {:?}", shape))?;
    let mode_u64 = u64::try_from(mode_idx).map_err(|_| anyhow!("mode_idx overflows u64"))?;
    crate::budget_core::packed_5d_slice_bytes_core(shape5, mode_u64, max_dataset_bytes).map_err(|e| match e {
        crate::budget_core::BudgetErr::ModeOutOfBounds => {
            anyhow!("mode_idx {} out of bounds for shape {:?}", mode_idx, shape)
        }
        crate::budget_core::BudgetErr::Overflow => anyhow!("row shape/byte size overflow: {:?}", shape),
        crate::budget_core::BudgetErr::ExceedsBudget => {
            let row_bytes = shape5[1..]
                .iter()
                .try_fold(1u64, |acc, &d| acc.checked_mul(d))
                .and_then(|n| n.checked_mul(8))
                .unwrap_or(u64::MAX);
            anyhow!("single mode slice ({} B) exceeds read budget {} B", row_bytes, max_dataset_bytes)
        }
        _ => anyhow!("invalid 5D slice shape {:?}", shape),
    })
}

fn packed_1d_slice_range(
    flat_len: u64,
    tail: &[i64],
    mode_idx: usize,
    max_dataset_bytes: u64,
) -> Result<(u64, u64, u64)> {
    let tail4: [i64; 4] =
        tail.try_into().map_err(|_| anyhow!("invalid logical_shape_tail length {}: expected 4", tail.len()))?;
    let mode_u64 = u64::try_from(mode_idx).map_err(|_| anyhow!("mode_idx overflows u64"))?;
    crate::budget_core::packed_1d_slice_range_core(flat_len, tail4, mode_u64, max_dataset_bytes).map_err(|e| match e {
        crate::budget_core::BudgetErr::NegativeDimension => {
            anyhow!("negative logical_shape_tail dimension: {:?}", tail)
        }
        crate::budget_core::BudgetErr::Overflow => anyhow!("mode slice offset/size overflow"),
        crate::budget_core::BudgetErr::ExceedsBudget => {
            anyhow!("single mode slice exceeds read budget {} B", max_dataset_bytes)
        }
        crate::budget_core::BudgetErr::ModeOutOfBounds => {
            anyhow!("mode_idx {} out of bounds for len {}", mode_idx, flat_len)
        }
        _ => anyhow!("invalid 1D slice range"),
    })
}

fn attr_approx_bytes(attrs: &HashMap<String, AttrValue>) -> u64 {
    attrs
        .iter()
        .map(|(k, v)| {
            let v_bytes = if let Some(s) = v.as_str() {
                s.len() as u64
            } else if let Some(a) = v.as_strings() {
                a.iter().map(|s| s.len() as u64 + 8).sum()
            } else if let Some(a) = v.to_i64s() {
                (a.len() as u64).saturating_mul(8)
            } else {
                16
            };
            (k.len() as u64).saturating_add(v_bytes)
        })
        .sum()
}

fn read_uint_le(bytes: &[u8], width: usize) -> Option<u64> {
    if !matches!(width, 1 | 2 | 4 | 8) || bytes.len() < width {
        return None;
    }
    let mut buf = [0u8; 8];
    buf[..width].copy_from_slice(&bytes[..width]);
    Some(u64::from_le_bytes(buf))
}

fn is_undefined_offset(raw: u64, offset_width: usize) -> bool {
    match offset_width {
        2 => raw == 0xFFFF,
        4 => raw == 0xFFFF_FFFF,
        8 => raw == u64::MAX,
        _ => true,
    }
}

fn file_effective_base(file: &File) -> Option<u64> {
    if file.as_bytes().is_empty() {
        return None;
    }
    let sb = file.superblock();
    let root_phys = file.resolve_address(sb.root_group_address).ok()?.get();
    root_phys.checked_sub(sb.root_group_address.get())
}

fn root_group_oid(file: &File) -> Option<u64> {
    if file.as_bytes().is_empty() {
        return None;
    }
    file.resolve_address(file.superblock().root_group_address).ok().map(|p| p.get())
}

fn v2_ohdr_hardlink_oids(file: &File, ohdr_phys_addr: u64) -> HashMap<String, u64> {
    let mut out = HashMap::new();
    let bytes = file.as_bytes();
    let Some(base_addr) = file_effective_base(file) else {
        return out;
    };
    let Ok(addr) = usize::try_from(ohdr_phys_addr) else {
        return out;
    };
    let Some(hdr) = bytes.get(addr..addr + 6) else {
        return out;
    };
    if &hdr[..4] != b"OHDR" || hdr[4] != 2 {
        return out;
    }
    let flags = hdr[5];
    let mut pos = addr + 6;
    if flags & 0x20 != 0 {
        let Some(next) = pos.checked_add(16) else { return out };
        pos = next;
    }
    if flags & 0x10 != 0 {
        let Some(next) = pos.checked_add(4) else { return out };
        pos = next;
    }
    let chunk0_width = 1usize << (flags & 0x03);
    let Some(chunk0_size_u64) = bytes.get(pos..).and_then(|s| read_uint_le(s, chunk0_width)) else {
        return out;
    };
    let Ok(chunk0_size) = usize::try_from(chunk0_size_u64) else {
        return out;
    };
    pos += chunk0_width;
    let Some(chunk0_end) = pos.checked_add(chunk0_size) else {
        return out;
    };
    let msg_prefix_len = if flags & 0x04 != 0 { 6usize } else { 4usize };
    let offset_width = usize::from(file.superblock().offset_size.get());
    let length_width = usize::from(file.superblock().length_size.get());

    let mut chunks = vec![(pos, chunk0_end.min(bytes.len()))];
    let mut seen_conts: HashSet<u64> = HashSet::new();
    let mut idx = 0usize;
    while idx < chunks.len() && idx < 256 {
        let (start, end) = chunks[idx];
        idx += 1;
        let Some(chunk) = bytes.get(start..end) else {
            continue;
        };
        let mut c = 0usize;
        while c + msg_prefix_len <= chunk.len() {
            let msg_type = chunk[c];
            let msg_size = u16::from_le_bytes([chunk[c + 1], chunk[c + 2]]) as usize;
            let body_start = c + msg_prefix_len;
            let Some(body_end) = body_start.checked_add(msg_size) else {
                break;
            };
            if body_end > chunk.len() {
                break;
            }
            let body = &chunk[body_start..body_end];
            if msg_type == 0x06 && body.len() >= 2 && body[0] == 1 {
                let lflags = body[1];
                let name_width = 1usize << (lflags & 0x03);
                let mut lp = 2usize;
                let link_type = if lflags & 0x08 != 0 {
                    let Some(&t) = body.get(lp) else {
                        c = body_end;
                        continue;
                    };
                    lp += 1;
                    t
                } else {
                    0
                };
                if lflags & 0x04 != 0 {
                    lp = lp.saturating_add(8);
                }
                if lflags & 0x10 != 0 {
                    lp = lp.saturating_add(1);
                }
                if let Some(name_len_u64) = body.get(lp..).and_then(|s| read_uint_le(s, name_width)) {
                    lp += name_width;
                    if let Ok(name_len) = usize::try_from(name_len_u64) {
                        if let Some(name_bytes) = lp.checked_add(name_len).and_then(|e| body.get(lp..e)) {
                            let target_pos = lp + name_len;
                            if link_type == 0 {
                                if let Some(target_raw) =
                                    body.get(target_pos..).and_then(|s| read_uint_le(s, offset_width))
                                {
                                    if !is_undefined_offset(target_raw, offset_width) {
                                        if let Some(phys) = base_addr.checked_add(target_raw) {
                                            if let Ok(name) = std::str::from_utf8(name_bytes) {
                                                out.insert(name.to_string(), phys);
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            } else if msg_type == 0x10 {
                if let (Some(cont_raw), Some(cont_len_u64)) = (
                    read_uint_le(body, offset_width),
                    body.get(offset_width..).and_then(|s| read_uint_le(s, length_width)),
                ) {
                    if !is_undefined_offset(cont_raw, offset_width) {
                        if let Some(phys) = base_addr.checked_add(cont_raw) {
                            if seen_conts.insert(phys) {
                                if let (Ok(cstart), Ok(clen)) = (usize::try_from(phys), usize::try_from(cont_len_u64)) {
                                    if clen >= 8 {
                                        if let Some(cend) = cstart.checked_add(clen - 4) {
                                            if bytes.get(cstart..cstart + 4) == Some(b"OCHK") {
                                                chunks.push((cstart + 4, cend.min(bytes.len())));
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
            c = body_end;
        }
    }
    out
}

#[derive(Default)]
struct GroupWalkState {
    active_oids: HashSet<u64>,
    visited_oids: HashSet<u64>,
    visited_count: usize,
}

fn walk_group_checked(
    reader: &NyxReader,
    grp: &Group,
    grp_oid: Option<u64>,
    depth: usize,
    total_bytes: &mut u64,
    state: &mut GroupWalkState,
) -> Result<usize> {
    if depth > reader.budget.max_group_depth {
        bail!("group recursion depth {} exceeds configured limit {}", depth, reader.budget.max_group_depth);
    }
    state.visited_count = state.visited_count.saturating_add(1);
    if state.visited_count > MAX_VISITED_GROUPS {
        bail!("visited HDF5 group count {} exceeds configured limit {}", state.visited_count, MAX_VISITED_GROUPS);
    }
    if let Some(oid) = grp_oid {
        if !state.active_oids.insert(oid) {
            bail!("cyclic HDF5 hardlink cycle detected at object header 0x{:x}", oid);
        }
        state.visited_oids.insert(oid);
        if state.visited_oids.len() > MAX_VISITED_GROUPS {
            state.active_oids.remove(&oid);
            bail!(
                "unique visited HDF5 group OIDs {} exceeds configured limit {}",
                state.visited_oids.len(),
                MAX_VISITED_GROUPS
            );
        }
    }

    let walk_result = (|| -> Result<usize> {
        let mut local_bytes = 0usize;
        let gattrs = grp.attrs()?;
        reader.account_bytes(total_bytes, attr_approx_bytes(&gattrs), "group_attrs")?;
        for ds_name in grp.datasets()? {
            let ds = grp.dataset(&ds_name)?;
            let dattrs = ds.attrs()?;
            reader.account_bytes(total_bytes, attr_approx_bytes(&dattrs), &ds_name)?;
            let elem_bytes = u64::from(ds.datatype()?.type_size()).max(1);
            reader.check_dataset_budget_tracked(&ds, elem_bytes, total_bytes, &ds_name)?;
            let raw = ds.read_raw()?;
            local_bytes = local_bytes.saturating_add(raw.len());
        }
        let child_oids = grp_oid.map(|oid| v2_ohdr_hardlink_oids(reader.file(), oid)).unwrap_or_default();
        for sub_name in grp.groups()? {
            let child_oid = child_oids.get(&sub_name).copied();
            let sub = grp.group(&sub_name)?;
            local_bytes =
                local_bytes.saturating_add(walk_group_checked(reader, &sub, child_oid, depth + 1, total_bytes, state)?);
        }
        Ok(local_bytes)
    })();

    if let Some(oid) = grp_oid {
        state.active_oids.remove(&oid);
    }
    walk_result
}

/// Walks an untrusted HDF5 byte buffer enforcing [`ReadBudgetConfig`] (`checked_mul` byte ceiling,
/// recursion depth limit, cyclic hardlink detection, and `MAX_VISITED_GROUPS = 10_000`) without
/// panicking or OOM-aborting (`Gate 5 / EC-11 / SEC-23`).
pub fn fuzz_walk_untrusted(bytes: &[u8], budget: ReadBudgetConfig) -> Result<usize> {
    let reader = NyxReader::from_bytes(bytes.to_vec(), budget)?;
    let root = reader.file().root();
    let root_oid = root_group_oid(reader.file());
    let mut total_bytes = 0u64;
    let mut state = GroupWalkState::default();
    walk_group_checked(&reader, &root, root_oid, 0, &mut total_bytes, &mut state)
}

fn opt_attr_str(attrs: &HashMap<String, AttrValue>, name: &str) -> Option<String> {
    attr_str(attrs, name).ok()
}

fn opt_attr_i64(attrs: &HashMap<String, AttrValue>, name: &str) -> usize {
    attr_i64(attrs, name).unwrap_or(0).max(0) as usize
}

fn opt_attr_bool(attrs: &HashMap<String, AttrValue>, name: &str) -> Option<bool> {
    let v = attrs.get(name)?;
    if let Some(i) = v.as_i64().or_else(|| v.as_u64().map(|u| u as i64)) {
        return Some(i != 0);
    }
    if let Some(s) = v.as_str() {
        return match s.trim().to_ascii_lowercase().as_str() {
            "false" | "0" | "no" => Some(false),
            "true" | "1" | "yes" => Some(true),
            _ => None,
        };
    }
    None
}

fn attr_nonneg_usize(attrs: &HashMap<String, AttrValue>, name: &str) -> Result<usize> {
    let Some(v) = attrs.get(name) else {
        return Ok(0);
    };
    if let Some(i) = v.as_i64() {
        if i < 0 {
            bail!("HDF5 {name}: negative integer {i}");
        }
        return usize::try_from(i).map_err(|_| anyhow!("HDF5 {name}: value {i} overflows usize"));
    }
    if let Some(u) = v.as_u64() {
        return usize::try_from(u).map_err(|_| anyhow!("HDF5 {name}: value {u} overflows usize"));
    }
    Ok(0)
}

fn check_v4_budget(ds: &Dataset, elem_bytes: u64, budget: &ReadBudgetConfig, name: &str) -> Result<Vec<u64>> {
    let shape = ds.shape().map_err(|x| anyhow!("HDF5 {name}: {x}"))?;
    let elems = shape
        .iter()
        .try_fold(1u64, |acc, &d| acc.checked_mul(d))
        .ok_or_else(|| anyhow!("HDF5 {name}: dataset shape overflow ({shape:?})"))?;
    let bytes =
        elems.checked_mul(elem_bytes).ok_or_else(|| anyhow!("HDF5 {name}: dataset byte size overflow ({shape:?})"))?;
    if bytes > budget.max_dataset_bytes {
        bail!("HDF5 {name}: dataset size {bytes} B exceeds read budget {} B", budget.max_dataset_bytes);
    }
    if bytes > budget.max_total_result_bytes {
        bail!("HDF5 {name}: dataset size {bytes} B exceeds read budget {} B", budget.max_total_result_bytes);
    }
    Ok(shape)
}

fn check_v4_packed_budget(ds: &Dataset, elem_bytes: u64, budget: &ReadBudgetConfig, name: &str) -> Result<Vec<u64>> {
    let shape = ds.shape().map_err(|x| anyhow!("HDF5 {name}: {x}"))?;
    if shape.is_empty() {
        bail!("HDF5 {name}: empty dataset shape");
    }
    let slice_bytes = shape[1..]
        .iter()
        .try_fold(elem_bytes, |acc, &d| acc.checked_mul(d))
        .ok_or_else(|| anyhow!("HDF5 {name}: per-mode slice byte size overflow ({shape:?})"))?;
    if slice_bytes > budget.max_dataset_bytes {
        bail!("HDF5 {name}: per-mode slice size {slice_bytes} B exceeds read budget {} B", budget.max_dataset_bytes);
    }
    let total_bytes = shape
        .iter()
        .try_fold(elem_bytes, |acc, &d| acc.checked_mul(d))
        .ok_or_else(|| anyhow!("HDF5 {name}: dataset byte size overflow ({shape:?})"))?;
    if total_bytes > budget.max_total_result_bytes {
        bail!(
            "HDF5 {name}: total dataset size {total_bytes} B exceeds read budget {} B",
            budget.max_total_result_bytes
        );
    }
    Ok(shape)
}

fn add_v4_total_bytes(total: &mut u64, bytes: u64, budget: &ReadBudgetConfig, name: &str) -> Result<()> {
    *total = total.checked_add(bytes).ok_or_else(|| anyhow!("HDF5 {name}: cumulative read byte count overflow"))?;
    if *total > budget.max_total_result_bytes {
        bail!(
            "HDF5 {name}: cumulative result size {} B exceeds read budget {} B",
            *total,
            budget.max_total_result_bytes
        );
    }
    Ok(())
}

fn read_v4_text(g: &Group, name: &str, budget: &ReadBudgetConfig, total: &mut u64) -> Result<String> {
    let ds = g.dataset(name).map_err(|x| anyhow!("HDF5 {name}: {x}"))?;
    check_v4_budget(&ds, 1, budget, name)?;
    let bytes = ds.read_u8().map_err(|x| anyhow!("HDF5 {name}: {x}"))?;
    add_v4_total_bytes(total, bytes.len() as u64, budget, name)?;
    String::from_utf8(bytes).map_err(|x| anyhow!("HDF5 {name}: {x}"))
}

fn read_v4_optional_bytes(
    g: &Group,
    name: &str,
    budget: &ReadBudgetConfig,
    total: &mut u64,
) -> Result<Option<Vec<u8>>> {
    let Ok(ds) = g.dataset(name) else {
        return Ok(None);
    };
    check_v4_budget(&ds, 1, budget, name)?;
    let bytes = ds.read_u8().map_err(|x| anyhow!("HDF5 {name}: {x}"))?;
    add_v4_total_bytes(total, bytes.len() as u64, budget, name)?;
    Ok(Some(bytes))
}

fn check_nyx_v3_or_v4_header(file: &File) -> Result<()> {
    let root_attrs = file.root().attrs().map_err(|x| anyhow!("HDF5 root attributes: {x}"))?;
    if opt_attr_str(&root_attrs, "format").as_deref() != Some("nyx-results") {
        bail!("this HDF5 file was not written by nyx (no format attribute)");
    }
    if !matches!(opt_attr_i64(&root_attrs, "version"), 3..=5) {
        bail!("this results file has another version than this nyx reads (3, 4, and 5)");
    }
    Ok(())
}

fn project_dim_from_json(project_json: &str) -> usize {
    serde_json::from_str::<serde_json::Value>(project_json)
        .ok()
        .and_then(|v| v.get("geometry")?.get("dim")?.as_u64())
        .filter(|&d| d == 2 || d == 3)
        .unwrap_or(3) as usize
}

fn parse_scalar_records(text: &str) -> Vec<(String, ScalarRecord)> {
    let mut out = Vec::new();
    if let Ok(serde_json::Value::Array(items)) = serde_json::from_str::<serde_json::Value>(text) {
        for it in items {
            if let (Some(n), Some(v)) = (it.get(0).and_then(|x| x.as_str()), it.get(1)) {
                out.push((
                    n.to_string(),
                    match v.as_f64() {
                        Some(x) => ScalarRecord::Num(x),
                        None => ScalarRecord::Text(v.as_str().unwrap_or("").to_string()),
                    },
                ));
            }
        }
    }
    out
}

/// Reads the lightweight metadata summary of a `nyx-results` v3/v4/v5 file without loading mesh or field arrays.
pub fn read_results_v5_summary(path: &Path, budget: ReadBudgetConfig) -> Result<ResultsSummaryRecord> {
    let mut total_bytes = 0u64;
    let file = File::open_streaming(path).map_err(|x| anyhow!("HDF5 open file: {x}"))?;
    check_nyx_v3_or_v4_header(&file)?;
    let root_grp = file.root();
    let root_attrs = root_grp.attrs().map_err(|x| anyhow!("HDF5 root attributes: {x}"))?;
    let fields_saved = opt_attr_bool(&root_attrs, "fields_saved").unwrap_or(true);
    let mesh_saved = opt_attr_bool(&root_attrs, "mesh_saved").unwrap_or(fields_saved);
    let project = read_v4_text(&root_grp, "project", &budget, &mut total_bytes)?;

    let (dim, points, cells) = if mesh_saved {
        let m = file.group("mesh").map_err(|x| anyhow!("HDF5 mesh group: {x}"))?;
        let pts_shape = m.dataset("points")?.shape()?;
        let cells = if let Ok(ds_cells) = m.dataset("cells") {
            ds_cells.shape()?.first().copied().unwrap_or(0) as usize
        } else {
            m.dataset("cell_types")
                .map_err(|x| anyhow!("HDF5 mesh cells/cell_types: {x}"))?
                .shape()?
                .first()
                .copied()
                .unwrap_or(0) as usize
        };
        let dim = pts_shape.get(1).copied().ok_or_else(|| anyhow!("bad points shape"))? as usize;
        let points = pts_shape.first().copied().unwrap_or(0) as usize;
        (dim, points, cells)
    } else {
        let d = match opt_attr_i64(&root_attrs, "mesh_dim") {
            2 | 3 => opt_attr_i64(&root_attrs, "mesh_dim"),
            _ => project_dim_from_json(&project),
        };
        (d, opt_attr_i64(&root_attrs, "mesh_points"), opt_attr_i64(&root_attrs, "mesh_cells"))
    };

    let res_root = file.group("results").map_err(|x| anyhow!("HDF5 results group: {x}"))?;
    let mut codes = res_root.groups().map_err(|x| anyhow!("HDF5 results: {x}"))?;
    codes.sort();
    let mut results = Vec::with_capacity(codes.len());
    for name in codes {
        let g = res_root.group(&name).map_err(|x| anyhow!("HDF5 physics group: {x}"))?;
        let g_attrs = g.attrs().map_err(|x| anyhow!("HDF5 physics attributes: {x}"))?;
        let scalars = parse_scalar_records(&read_v4_text(&g, "scalars", &budget, &mut total_bytes)?);
        let diagnostics_json = read_v4_optional_bytes(&g, "diagnostics_json", &budget, &mut total_bytes)?;
        let error_budget_json = read_v4_optional_bytes(&g, "error_budget_json", &budget, &mut total_bytes)?;
        let n_solutions = attr_nonneg_usize(&g_attrs, "n_solutions")?;
        if n_solutions > budget.max_solutions {
            bail!("HDF5 {name}: n_solutions {n_solutions} exceeds read budget {}", budget.max_solutions);
        }
        let summary = PhysicsSummaryRecord {
            physics: opt_attr_str(&g_attrs, "physics").unwrap_or_else(|| name.clone()),
            study: opt_attr_str(&g_attrs, "study").unwrap_or_default(),
            order: opt_attr_i64(&g_attrs, "order") as u8,
            dim: opt_attr_i64(&g_attrs, "dim") as u8,
            dofs: opt_attr_i64(&g_attrs, "dofs"),
            seconds: attr_f64(&g_attrs, "seconds").unwrap_or(0.0),
            solutions: n_solutions,
            scalars,
            diagnostics_json,
            error_budget_json,
        };
        results.push((name, summary));
    }
    let materials_json = if let Ok(pg) = file.group("provenance") {
        read_v4_optional_bytes(&pg, "materials_json", &budget, &mut total_bytes)?
    } else {
        None
    };
    Ok(ResultsSummaryRecord { project, dim, points, cells, results, materials_json })
}

/// Legacy alias for [`read_results_v5_summary`].
pub fn read_results_v4_summary(path: &Path, budget: ReadBudgetConfig) -> Result<ResultsSummaryRecord> {
    read_results_v5_summary(path, budget)
}

type CurvedEdges = (Vec<[u32; 2]>, Vec<[f64; 3]>, Vec<[u32; 2]>, Vec<[u32; 4]>, Vec<[f64; 3]>);

fn read_optional_curved_edges(m: &Group, budget: &ReadBudgetConfig, total_read_bytes: &mut u64) -> Result<CurvedEdges> {
    let mut edge_node_pairs = Vec::new();
    let mut edge_node_points = Vec::new();
    if let (Ok(p), Ok(q)) = (m.dataset("edge_node_pairs"), m.dataset("edge_node_points")) {
        check_v4_budget(&p, 4, budget, "edge node pairs")?;
        check_v4_budget(&q, 8, budget, "edge node points")?;
        let pairs = p.read_u32().map_err(|x| anyhow!("HDF5 edge node pairs: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (pairs.len() as u64) * 4, budget, "edge node pairs")?;
        let pos = q.read_f64().map_err(|x| anyhow!("HDF5 edge node points: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (pos.len() as u64) * 8, budget, "edge node points")?;
        if !pairs.len().is_multiple_of(2) || !pos.len().is_multiple_of(3) || pairs.len() / 2 != pos.len() / 3 {
            bail!("HDF5 edge_node_pairs/edge_node_points length mismatch");
        }
        edge_node_pairs = pairs.as_chunks::<2>().0.to_vec();
        edge_node_points = pos.as_chunks::<3>().0.to_vec();
    }
    let mut qp_edge_pairs = Vec::new();
    if let Ok(qp_ds) = m.dataset("qp_edge_pairs") {
        check_v4_budget(&qp_ds, 4, budget, "qp edge pairs")?;
        let qp_raw = qp_ds.read_u32().map_err(|x| anyhow!("HDF5 qp edge pairs: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (qp_raw.len() as u64) * 4, budget, "qp edge pairs")?;
        if !qp_raw.len().is_multiple_of(2) {
            bail!("HDF5 qp_edge_pairs odd length {}", qp_raw.len());
        }
        qp_edge_pairs = qp_raw.as_chunks::<2>().0.to_vec();
    }
    let mut quad_face_node_keys = Vec::new();
    let mut quad_face_node_points = Vec::new();
    if let (Ok(k), Ok(p)) = (m.dataset("quad_face_node_keys"), m.dataset("quad_face_node_points")) {
        check_v4_budget(&k, 4, budget, "quad face node keys")?;
        check_v4_budget(&p, 8, budget, "quad face node points")?;
        let keys = k.read_u32().map_err(|x| anyhow!("HDF5 quad face node keys: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (keys.len() as u64) * 4, budget, "quad face node keys")?;
        let pos = p.read_f64().map_err(|x| anyhow!("HDF5 quad face node points: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (pos.len() as u64) * 8, budget, "quad face node points")?;
        if !keys.len().is_multiple_of(4) || !pos.len().is_multiple_of(3) || keys.len() / 4 != pos.len() / 3 {
            bail!("HDF5 quad_face_node_keys/quad_face_node_points length mismatch");
        }
        quad_face_node_keys = keys.as_chunks::<4>().0.to_vec();
        quad_face_node_points = pos.as_chunks::<3>().0.to_vec();
    }
    Ok((edge_node_pairs, edge_node_points, qp_edge_pairs, quad_face_node_keys, quad_face_node_points))
}

fn read_v4_mesh_group(
    m: &Group,
    budget: &ReadBudgetConfig,
    total_read_bytes: &mut u64,
) -> Result<(MeshData, usize, usize, usize)> {
    let pts = m.dataset("points").map_err(|x| anyhow!("HDF5 points: {x}"))?;
    let pts_shape = check_v4_budget(&pts, 8, budget, "points")?;
    let dim = pts_shape.get(1).copied().ok_or_else(|| anyhow!("bad points shape"))? as usize;
    let points_shape = shape_2d(&pts_shape, "points")?;
    let n_pts = points_shape[0];

    if let Ok(ds_ct) = m.dataset("cell_types") {
        check_v4_budget(&ds_ct, 1, budget, "cell types")?;
        let ds_co = m.dataset("cell_offsets").map_err(|x| anyhow!("HDF5 cell_offsets: {x}"))?;
        check_v4_budget(&ds_co, 4, budget, "cell_offsets")?;
        let ds_cv = m.dataset("cell_vertices").map_err(|x| anyhow!("HDF5 cell_vertices: {x}"))?;
        check_v4_budget(&ds_cv, 4, budget, "cell_vertices")?;
        let ds_cl = m.dataset("cell_labels").map_err(|x| anyhow!("HDF5 cell_labels: {x}"))?;
        check_v4_budget(&ds_cl, 4, budget, "cell_labels")?;
        let ds_fo = m.dataset("facet_offsets").map_err(|x| anyhow!("HDF5 facet_offsets: {x}"))?;
        check_v4_budget(&ds_fo, 4, budget, "facet_offsets")?;
        let ds_fv = m.dataset("facet_vertices").map_err(|x| anyhow!("HDF5 facet_vertices: {x}"))?;
        check_v4_budget(&ds_fv, 4, budget, "facet_vertices")?;
        let ds_fl = m.dataset("facet_labels").map_err(|x| anyhow!("HDF5 facet_labels: {x}"))?;
        check_v4_budget(&ds_fl, 4, budget, "facet_labels")?;

        let points = pts.read_f64().map_err(|x| anyhow!("HDF5 points: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (points.len() as u64) * 8, budget, "points")?;
        let cell_types = ds_ct.read_u8().map_err(|x| anyhow!("HDF5 cell_types: {x}"))?;
        add_v4_total_bytes(total_read_bytes, cell_types.len() as u64, budget, "cell_types")?;
        let cell_offsets = ds_co.read_u32().map_err(|x| anyhow!("HDF5 cell_offsets: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (cell_offsets.len() as u64) * 4, budget, "cell_offsets")?;
        let cell_vertices = ds_cv.read_u32().map_err(|x| anyhow!("HDF5 cell_vertices: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (cell_vertices.len() as u64) * 4, budget, "cell_vertices")?;
        let cell_labels = ds_cl.read_i32().map_err(|x| anyhow!("HDF5 cell_labels: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (cell_labels.len() as u64) * 4, budget, "cell_labels")?;
        let facet_offsets = ds_fo.read_u32().map_err(|x| anyhow!("HDF5 facet_offsets: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (facet_offsets.len() as u64) * 4, budget, "facet_offsets")?;
        let facet_vertices = ds_fv.read_u32().map_err(|x| anyhow!("HDF5 facet_vertices: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (facet_vertices.len() as u64) * 4, budget, "facet_vertices")?;
        let facet_labels = ds_fl.read_i32().map_err(|x| anyhow!("HDF5 facet_labels: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (facet_labels.len() as u64) * 4, budget, "facet_labels")?;

        let n_c = cell_types.len();
        if cell_labels.len() != n_c || cell_offsets.len() != n_c + 1 {
            bail!(
                "HDF5 mixed mesh: cell array length mismatch ({n_c} types, {} labels, {} offsets)",
                cell_labels.len(),
                cell_offsets.len()
            );
        }
        if cell_offsets.first().copied() != Some(0) || cell_offsets[n_c] as usize != cell_vertices.len() {
            bail!("HDF5 mixed mesh: invalid cell_offsets endpoints");
        }
        for c in 0..n_c {
            let ct = cell_types[c];
            let nv = cell_type_n_verts(ct)
                .ok_or_else(|| anyhow!("HDF5 mixed mesh: unknown cell type code {ct} at cell {c}"))?;
            let a = cell_offsets[c];
            let b = cell_offsets[c + 1];
            if b < a || (b - a) as usize != nv {
                bail!("HDF5 mixed mesh: cell {c} span {a}..{b} does not match cell_type {ct} ({nv} vertices)");
            }
        }
        if cell_vertices.iter().any(|&v| v as usize >= n_pts) {
            bail!("HDF5 mixed mesh: cell vertex index out of bounds (>= {n_pts})");
        }
        let n_f = facet_labels.len();
        if facet_offsets.len() != n_f + 1
            || facet_offsets.first().copied() != Some(0)
            || facet_offsets[n_f] as usize != facet_vertices.len()
        {
            bail!("HDF5 mixed mesh: invalid facet_offsets");
        }
        for f in 0..n_f {
            if facet_offsets[f + 1] < facet_offsets[f] {
                bail!("HDF5 mixed mesh: non-monotonic facet_offsets at {f}");
            }
        }
        if facet_vertices.iter().any(|&v| v as usize >= n_pts) {
            bail!("HDF5 mixed mesh: facet vertex index out of bounds (>= {n_pts})");
        }
        let (edge_node_pairs, edge_node_points, qp_edge_pairs, quad_face_node_keys, quad_face_node_points) =
            read_optional_curved_edges(m, budget, total_read_bytes)?;
        let ho_geom_json = read_v4_optional_bytes(m, "ho_geom_json", budget, total_read_bytes)?
            .map(|bytes| String::from_utf8(bytes).map_err(|x| anyhow!("HDF5 ho_geom_json: {x}")))
            .transpose()?
            .filter(|s| !s.is_empty());
        let mesh = MeshData {
            cell_topology: "Mixed".into(),
            element_family: "Lagrange".into(),
            element_degree: 1,
            space_dimension: dim as i64,
            cell_labels,
            cells_shape: [n_c, 0],
            cells: cell_vertices,
            facet_labels,
            facets_shape: [n_f, 0],
            facets: facet_vertices,
            points_shape,
            points,
            edge_node_pairs,
            edge_node_points,
            qp_edge_pairs,
            cell_types,
            cell_offsets,
            facet_offsets,
            quad_face_node_keys,
            quad_face_node_points,
            ho_geom_json,
        };
        return Ok((mesh, dim, n_pts, n_c));
    }

    let ds_cells = m.dataset("cells").map_err(|x| anyhow!("HDF5 cells: {x}"))?;
    let c_shape = check_v4_budget(&ds_cells, 4, budget, "cells")?;
    let ds_cl = m.dataset("cell_labels").map_err(|x| anyhow!("HDF5 cell labels: {x}"))?;
    check_v4_budget(&ds_cl, 4, budget, "cell labels")?;
    let ds_facets = m.dataset("facets").map_err(|x| anyhow!("HDF5 facets: {x}"))?;
    let f_shape = check_v4_budget(&ds_facets, 4, budget, "facets")?;
    let ds_fl = m.dataset("facet_labels").map_err(|x| anyhow!("HDF5 facet labels: {x}"))?;
    check_v4_budget(&ds_fl, 4, budget, "facet labels")?;

    let points = pts.read_f64().map_err(|x| anyhow!("HDF5 points: {x}"))?;
    add_v4_total_bytes(total_read_bytes, (points.len() as u64) * 8, budget, "points")?;
    let cells = ds_cells.read_u32().map_err(|x| anyhow!("HDF5 cells: {x}"))?;
    add_v4_total_bytes(total_read_bytes, (cells.len() as u64) * 4, budget, "cells")?;
    let cell_labels = ds_cl.read_i32().map_err(|x| anyhow!("HDF5 cell labels: {x}"))?;
    add_v4_total_bytes(total_read_bytes, (cell_labels.len() as u64) * 4, budget, "cell labels")?;
    let facets = ds_facets.read_u32().map_err(|x| anyhow!("HDF5 facets: {x}"))?;
    add_v4_total_bytes(total_read_bytes, (facets.len() as u64) * 4, budget, "facets")?;
    let facet_labels = ds_fl.read_i32().map_err(|x| anyhow!("HDF5 facet labels: {x}"))?;
    add_v4_total_bytes(total_read_bytes, (facet_labels.len() as u64) * 4, budget, "facet labels")?;

    let (edge_node_pairs, edge_node_points, qp_edge_pairs, quad_face_node_keys, quad_face_node_points) =
        read_optional_curved_edges(m, budget, total_read_bytes)?;
    let ho_geom_json = read_v4_optional_bytes(m, "ho_geom_json", budget, total_read_bytes)?
        .map(|bytes| String::from_utf8(bytes).map_err(|x| anyhow!("HDF5 ho_geom_json: {x}")))
        .transpose()?
        .filter(|s| !s.is_empty());
    let cells_shape = shape_2d(&c_shape, "cells")?;
    let facets_shape = shape_2d(&f_shape, "facets")?;
    let n_c = cells_shape[0];
    let mesh = MeshData {
        cell_topology: if dim == 2 { "Triangle".into() } else { "Tetrahedron".into() },
        element_family: "Lagrange".into(),
        element_degree: 1,
        space_dimension: dim as i64,
        cell_labels,
        cells_shape,
        cells,
        facet_labels,
        facets_shape,
        facets,
        points_shape,
        points,
        edge_node_pairs,
        edge_node_points,
        qp_edge_pairs,
        quad_face_node_keys,
        quad_face_node_points,
        ho_geom_json,
        ..Default::default()
    };
    Ok((mesh, dim, n_pts, n_c))
}

#[derive(Deserialize)]
struct EmeBasisSegMetaJsonReader {
    y_mesh_lo: f64,
    y_mesh_hi: f64,
    length_m: f64,
    unique_slice: usize,
    n_modes: usize,
}

fn pairs_from_flat_checked(flat: &[f64], expected_pairs: usize, name: &str) -> Result<Vec<[f64; 2]>> {
    let expected = expected_pairs.checked_mul(2).ok_or_else(|| anyhow!("HDF5 {name}: length overflow"))?;
    if flat.len() != expected {
        bail!("HDF5 {name}: length {} != expected {expected}", flat.len());
    }
    Ok(flat.as_chunks::<2>().0.to_vec())
}

fn read_eme_basis_group(bg: &Group, budget: &ReadBudgetConfig, total_read_bytes: &mut u64) -> Result<EmeBasisRecord> {
    let attrs = bg.attrs().map_err(|x| anyhow!("HDF5 eme_basis attrs: {x}"))?;
    let freq_hz = attr_f64(&attrs, "freq_hz")?;
    let order = attr_nonneg_usize(&attrs, "order")?;
    let n_slices = attr_nonneg_usize(&attrs, "n_slices")?;
    let n_segments = attr_nonneg_usize(&attrs, "n_segments")?;
    if n_slices > budget.max_solutions.max(4096) {
        bail!("HDF5 eme_basis: n_slices {n_slices} exceeds budget");
    }
    if n_segments > budget.max_solutions.max(100_000) {
        bail!("HDF5 eme_basis: n_segments {n_segments} exceeds budget");
    }

    let read_f64_checked = |grp: &Group, name: &str, total: &mut u64| -> Result<(Vec<u64>, Vec<f64>)> {
        let ds = grp.dataset(name).map_err(|x| anyhow!("HDF5 eme_basis/{name}: {x}"))?;
        let sh = check_v4_budget(&ds, 8, budget, name)?;
        let vals = ds.read_f64().map_err(|x| anyhow!("HDF5 eme_basis/{name}: {x}"))?;
        add_v4_total_bytes(total, (vals.len() as u64).saturating_mul(8), budget, name)?;
        Ok((sh, vals))
    };

    let mut slices = Vec::with_capacity(n_slices.min(1024));
    for idx in 0..n_slices {
        let sg = bg.group(&format!("slice_{idx}")).map_err(|x| anyhow!("HDF5 eme_basis/slice_{idx}: {x}"))?;
        let sg_attrs = sg.attrs().map_err(|x| anyhow!("HDF5 eme_basis/slice_{idx} attrs: {x}"))?;
        let s_order = attr_nonneg_usize(&sg_attrs, "order")?;
        let n_modes = attr_nonneg_usize(&sg_attrs, "n_modes")?;
        let n_edge_dofs = attr_nonneg_usize(&sg_attrs, "n_edge_dofs")?;
        let n_scalar_dofs = attr_nonneg_usize(&sg_attrs, "n_scalar_dofs")?;
        if n_modes > budget.max_solutions {
            bail!("HDF5 eme_basis/slice_{idx}: n_modes {n_modes} exceeds read budget {}", budget.max_solutions);
        }

        let (_, points) = read_f64_checked(&sg, "points", total_read_bytes)?;
        let n_pts = points.len() / 2;

        let ds_cells = sg.dataset("cells").map_err(|x| anyhow!("HDF5 eme_basis cells: {x}"))?;
        check_v4_budget(&ds_cells, 4, budget, "eme_basis/cells")?;
        let cells = ds_cells.read_u32().map_err(|x| anyhow!("HDF5 eme_basis cells: {x}"))?;
        add_v4_total_bytes(total_read_bytes, (cells.len() as u64).saturating_mul(4), budget, "eme_basis/cells")?;
        if cells.iter().any(|&vi| vi as usize >= n_pts) {
            bail!("HDF5 eme_basis/slice_{idx}: vertex index out of bounds (n_pts = {n_pts})");
        }

        let ds_labels = sg.dataset("cell_labels").map_err(|x| anyhow!("HDF5 eme_basis cell_labels: {x}"))?;
        check_v4_budget(&ds_labels, 4, budget, "eme_basis/cell_labels")?;
        let cell_labels = ds_labels.read_i32().map_err(|x| anyhow!("HDF5 eme_basis cell_labels: {x}"))?;
        add_v4_total_bytes(
            total_read_bytes,
            (cell_labels.len() as u64).saturating_mul(4),
            budget,
            "eme_basis/cell_labels",
        )?;

        let (_, nf_f) = read_f64_checked(&sg, "neff_fwd", total_read_bytes)?;
        let (_, nf_b) = read_f64_checked(&sg, "neff_bwd", total_read_bytes)?;
        let (_, bf_f) = read_f64_checked(&sg, "beta_fwd", total_read_bytes)?;
        let (_, bf_b) = read_f64_checked(&sg, "beta_bwd", total_read_bytes)?;
        let (_, et) = read_f64_checked(&sg, "et", total_read_bytes)?;
        let (_, phi) = read_f64_checked(&sg, "phi", total_read_bytes)?;
        let mui_wafer = if sg.dataset("mui_wafer").is_ok() {
            read_f64_checked(&sg, "mui_wafer", total_read_bytes)?.1
        } else {
            Vec::new()
        };

        let expected_et = n_modes
            .checked_mul(n_edge_dofs)
            .and_then(|v| v.checked_mul(2))
            .ok_or_else(|| anyhow!("HDF5 eme_basis et overflow"))?;
        if et.len() != expected_et {
            bail!("HDF5 eme_basis/slice_{idx}/et len {} != expected {expected_et}", et.len());
        }
        let expected_phi = n_modes
            .checked_mul(n_scalar_dofs)
            .and_then(|v| v.checked_mul(2))
            .ok_or_else(|| anyhow!("HDF5 eme_basis phi overflow"))?;
        if phi.len() != expected_phi {
            bail!("HDF5 eme_basis/slice_{idx}/phi len {} != expected {expected_phi}", phi.len());
        }

        slices.push(EmeBasisSliceRecord {
            order: s_order,
            n_modes,
            n_edge_dofs,
            n_scalar_dofs,
            points,
            cells,
            cell_labels,
            neff_fwd: pairs_from_flat_checked(&nf_f, n_modes, "neff_fwd")?,
            neff_bwd: pairs_from_flat_checked(&nf_b, n_modes, "neff_bwd")?,
            beta_fwd: pairs_from_flat_checked(&bf_f, n_modes, "beta_fwd")?,
            beta_bwd: pairs_from_flat_checked(&bf_b, n_modes, "beta_bwd")?,
            et,
            phi,
            mui_wafer,
        });
    }

    let seg_grp = bg.group("segments").map_err(|x| anyhow!("HDF5 eme_basis/segments: {x}"))?;
    let seg_meta_json = read_v4_text(&seg_grp, "meta_json", budget, total_read_bytes)?;
    let seg_metas: Vec<EmeBasisSegMetaJsonReader> =
        serde_json::from_str(&seg_meta_json).map_err(|x| anyhow!("HDF5 eme_basis segments meta_json: {x}"))?;
    if seg_metas.len() != n_segments {
        bail!("HDF5 eme_basis segments len {} != attr {n_segments}", seg_metas.len());
    }
    let (_, a_flat) = read_f64_checked(&seg_grp, "a_seg", total_read_bytes)?;
    let (_, b_flat) = read_f64_checked(&seg_grp, "b_seg", total_read_bytes)?;
    let mut offset = 0usize;
    let mut segments = Vec::with_capacity(n_segments.min(1024));
    for sm in seg_metas {
        if sm.unique_slice >= n_slices {
            bail!("HDF5 eme_basis segment unique_slice {} >= n_slices {n_slices}", sm.unique_slice);
        }
        let end = offset
            .checked_add(sm.n_modes.checked_mul(2).ok_or_else(|| anyhow!("HDF5 eme_basis segment overflow"))?)
            .ok_or_else(|| anyhow!("HDF5 eme_basis segment offset overflow"))?;
        if end > a_flat.len() || end > b_flat.len() {
            bail!("HDF5 eme_basis segment amplitude slice {offset}..{end} out of bounds");
        }
        segments.push(EmeBasisSegmentRecord {
            y_mesh_lo: sm.y_mesh_lo,
            y_mesh_hi: sm.y_mesh_hi,
            length_m: sm.length_m,
            unique_slice: sm.unique_slice,
            n_modes: sm.n_modes,
            a_seg: pairs_from_flat_checked(&a_flat[offset..end], sm.n_modes, "a_seg")?,
            b_seg: pairs_from_flat_checked(&b_flat[offset..end], sm.n_modes, "b_seg")?,
        });
        offset = end;
    }

    Ok(EmeBasisRecord { freq_hz, order, slices, segments })
}

/// Reads a `nyx-results` v3/v4/v5 file back in streaming mode with [`ReadBudgetConfig`] bounds.
pub fn read_results_v5(path: &Path, budget: ReadBudgetConfig) -> Result<ResultsFileRecord> {
    let file_size = std::fs::metadata(path).map(|m| m.len()).unwrap_or(0);
    let file = File::open_streaming(path).map_err(|x| anyhow!("HDF5 open file: {x}"))?;
    check_nyx_v3_or_v4_header(&file)?;
    let root_grp = file.root();
    let root_attrs = root_grp.attrs().map_err(|x| anyhow!("HDF5 root attributes: {x}"))?;
    let fields_saved = opt_attr_bool(&root_attrs, "fields_saved").unwrap_or(true);
    let mesh_saved = opt_attr_bool(&root_attrs, "mesh_saved").unwrap_or(fields_saved);
    let mut total_read_bytes = 0u64;
    let project_json = read_v4_text(&root_grp, "project", &budget, &mut total_read_bytes)?;

    let (mesh, mesh_dim, mesh_points_count, mesh_cells_count) = if mesh_saved {
        let m = file.group("mesh").map_err(|x| anyhow!("HDF5 mesh group: {x}"))?;
        read_v4_mesh_group(&m, &budget, &mut total_read_bytes)?
    } else {
        let d = match opt_attr_i64(&root_attrs, "mesh_dim") {
            2 | 3 => opt_attr_i64(&root_attrs, "mesh_dim"),
            _ => project_dim_from_json(&project_json),
        };
        let n_pts = opt_attr_i64(&root_attrs, "mesh_points");
        let n_c = opt_attr_i64(&root_attrs, "mesh_cells");
        let mesh = MeshData {
            cell_topology: if d == 2 { "Triangle".into() } else { "Tetrahedron".into() },
            element_family: "Lagrange".into(),
            element_degree: 1,
            space_dimension: d as i64,
            cell_labels: Vec::new(),
            cells_shape: [0, d + 1],
            cells: Vec::new(),
            facet_labels: Vec::new(),
            facets_shape: [0, d],
            facets: Vec::new(),
            points_shape: [0, d],
            points: Vec::new(),
            edge_node_pairs: Vec::new(),
            edge_node_points: Vec::new(),
            qp_edge_pairs: Vec::new(),
            ..Default::default()
        };
        (mesh, d, n_pts, n_c)
    };

    let root = file.group("results").map_err(|x| anyhow!("HDF5 results group: {x}"))?;
    let mut codes = root.groups().map_err(|x| anyhow!("HDF5 results: {x}"))?;
    codes.sort();
    let mut results = Vec::with_capacity(codes.len());
    for name in codes {
        let g = root.group(&name).map_err(|x| anyhow!("HDF5 physics group: {x}"))?;
        let g_attrs = g.attrs().map_err(|x| anyhow!("HDF5 physics attributes: {x}"))?;
        let g_fields_saved = opt_attr_bool(&g_attrs, "fields_saved").unwrap_or(fields_saved);
        let n_solutions = attr_nonneg_usize(&g_attrs, "n_solutions")?;
        if n_solutions > budget.max_solutions {
            bail!("HDF5 {name}: n_solutions {n_solutions} exceeds read budget {}", budget.max_solutions);
        }
        let sol_cap = n_solutions.min((file_size / 64) as usize).min(4096);
        let scalars = parse_scalar_records(&read_v4_text(&g, "scalars", &budget, &mut total_read_bytes)?);
        let log: Vec<String> =
            serde_json::from_str(&read_v4_text(&g, "log", &budget, &mut total_read_bytes)?).unwrap_or_default();
        let diagnostics_json = read_v4_optional_bytes(&g, "diagnostics_json", &budget, &mut total_read_bytes)?;
        let error_budget_json = read_v4_optional_bytes(&g, "error_budget_json", &budget, &mut total_read_bytes)?;
        let mode_scalars_json = read_v4_optional_bytes(&g, "mode_scalars_json", &budget, &mut total_read_bytes)?;
        let extensions_json = read_v4_optional_bytes(&g, "extensions_json", &budget, &mut total_read_bytes)?;
        let mut r = PhysicsResultRecord {
            physics: opt_attr_str(&g_attrs, "physics").unwrap_or_else(|| name.clone()),
            study: opt_attr_str(&g_attrs, "study").unwrap_or_default(),
            order: opt_attr_i64(&g_attrs, "order") as u8,
            dim: opt_attr_i64(&g_attrs, "dim") as u8,
            dofs: opt_attr_i64(&g_attrs, "dofs"),
            seconds: attr_f64(&g_attrs, "seconds").unwrap_or(0.0),
            scalars,
            log,
            diagnostics_json,
            error_budget_json,
            mode_scalars_json,
            extensions_json,
            field_sample_order: None,
            dof_points: Vec::new(),
            dof_cells: Vec::new(),
            cell_nloc: 0,
            mesh: None,
            eme_basis: None,
            solutions: Vec::with_capacity(sol_cap),
        };
        if g_fields_saved {
            if let Ok(pm_grp) = g.group("mesh") {
                r.mesh = Some(read_v4_mesh_group(&pm_grp, &budget, &mut total_read_bytes)?.0);
            }
            if let Ok(ds_pts) = g.dataset("points") {
                check_v4_budget(&ds_pts, 8, &budget, "dof_points")?;
                let pts = ds_pts.read_f64().map_err(|x| anyhow!("HDF5 dof_points: {x}"))?;
                add_v4_total_bytes(&mut total_read_bytes, (pts.len() as u64).saturating_mul(8), &budget, "dof_points")?;
                r.dof_points = pts;
            }
            if let Some(ds_dc) = g.dataset("dof_cells").ok().or_else(|| g.dataset("cells").ok()) {
                let dc_shape = check_v4_budget(&ds_dc, 4, &budget, "dof_cells")?;
                let (dc_rows, dc_cols) = if dc_shape.len() == 2 {
                    (dc_shape[0] as usize, dc_shape[1] as usize)
                } else if dc_shape == [0] {
                    (0, 0)
                } else {
                    bail!("HDF5 dof_cells: bad shape {dc_shape:?}");
                };
                let dc = ds_dc.read_u32().map_err(|x| anyhow!("HDF5 dof_cells: {x}"))?;
                add_v4_total_bytes(&mut total_read_bytes, (dc.len() as u64).saturating_mul(4), &budget, "dof_cells")?;
                let expected_dc = dc_rows.checked_mul(dc_cols).ok_or_else(|| anyhow!("HDF5 dof_cells overflow"))?;
                if dc.len() != expected_dc {
                    bail!("HDF5 dof_cells length {} != shape {}x{}", dc.len(), dc_rows, dc_cols);
                }
                r.dof_cells = dc;
                r.cell_nloc = dc_cols;
            }
            if let Ok(bg) = g.group("eme_basis") {
                r.eme_basis = Some(read_eme_basis_group(&bg, &budget, &mut total_read_bytes)?);
            }
        }

        let packed_nodal = if g_fields_saved {
            if let Ok(ds_nodal) = g.dataset("nodal_fields_packed") {
                let n_shape = check_v4_packed_budget(&ds_nodal, 8, &budget, "nodal_fields_packed")?;
                if n_shape.len() != 4 || n_shape[0] as usize != n_solutions || n_shape[2] != 2 {
                    bail!("HDF5 nodal_fields_packed: bad shape {n_shape:?} for {n_solutions} solutions");
                }
                if n_solutions > 0 {
                    crate::budget_core::packed_4d_slice_bytes_core(
                        [n_shape[0], n_shape[1], n_shape[2], n_shape[3]],
                        0,
                        budget.max_dataset_bytes,
                    )
                    .map_err(|e| anyhow!("HDF5 nodal_fields_packed slice budget: {e:?}"))?;
                }
                let nodal_total = n_shape
                    .iter()
                    .try_fold(8u64, |acc, &d| acc.checked_mul(d))
                    .ok_or_else(|| anyhow!("HDF5 nodal_fields_packed: byte size overflow"))?;
                add_v4_total_bytes(&mut total_read_bytes, nodal_total, &budget, "nodal_fields_packed")?;
                let c_nodal = n_shape[1] as usize;
                let n_dof = n_shape[3] as usize;
                let meta_json = read_v4_text(&g, "nodal_fields_meta", &budget, &mut total_read_bytes)?;
                let n_meta: Vec<PackedNodalMeta> =
                    serde_json::from_str(&meta_json).map_err(|x| anyhow!("HDF5 nodal_fields_meta: {x}"))?;
                if n_meta.len() != c_nodal {
                    bail!("HDF5 nodal_fields_meta: {} components, packed shape has {c_nodal}", n_meta.len());
                }
                if r.cell_nloc == 0 || r.dof_cells.is_empty() || !r.dof_cells.len().is_multiple_of(r.cell_nloc) {
                    bail!("HDF5 nodal_fields_packed requires valid dof_cells connectivity");
                }
                for &d in &r.dof_cells {
                    if d != u32::MAX && (d as usize) >= n_dof {
                        bail!("HDF5 dof_cells index {d} >= nodal N_dof {n_dof}");
                    }
                }
                let mode_elems = c_nodal
                    .checked_mul(2)
                    .and_then(|v| v.checked_mul(n_dof))
                    .ok_or_else(|| anyhow!("HDF5 nodal_fields_packed mode_elems overflow"))?;
                Some((ds_nodal, n_meta, n_dof, mode_elems))
            } else {
                None
            }
        } else {
            None
        };

        let packed_cf = if g_fields_saved {
            if let Ok(ds_packed) = g.dataset("cell_fields_packed") {
                let p_shape = check_v4_packed_budget(&ds_packed, 8, &budget, "cell_fields_packed")?;
                let (c_comp, n_cells_cf, nloc_cf, ri, packed_is_1d, mode_elems) = if p_shape.len() == 5 {
                    if (p_shape[4] != 1 && p_shape[4] != 2) || p_shape[0] as usize != n_solutions {
                        bail!("HDF5 cell_fields_packed: bad shape {p_shape:?} for {n_solutions} solutions");
                    }
                    let packed_total = p_shape
                        .iter()
                        .try_fold(8u64, |acc, &d| acc.checked_mul(d))
                        .ok_or_else(|| anyhow!("HDF5 cell_fields_packed: byte size overflow"))?;
                    add_v4_total_bytes(&mut total_read_bytes, packed_total, &budget, "cell_fields_packed")?;
                    let mode_elems = p_shape[1]
                        .checked_mul(p_shape[2])
                        .and_then(|v| v.checked_mul(p_shape[3]))
                        .and_then(|v| v.checked_mul(p_shape[4]))
                        .ok_or_else(|| anyhow!("HDF5 cell_fields_packed: mode elements overflow"))?;
                    (
                        p_shape[1] as usize,
                        p_shape[2] as usize,
                        p_shape[3] as usize,
                        p_shape[4] as usize,
                        false,
                        mode_elems,
                    )
                } else if p_shape.len() == 1 {
                    let attrs = ds_packed.attrs().map_err(|x| anyhow!("HDF5 cell_fields_packed attrs: {x}"))?;
                    let tail = attrs
                        .get("logical_shape_tail")
                        .and_then(AttrValue::to_i64s)
                        .ok_or_else(|| anyhow!("HDF5 cell_fields_packed: rank-1 missing logical_shape_tail"))?;
                    let (logical, _) = packed_shape_from_tail(p_shape[0], &tail)?;
                    if (logical[4] != 1 && logical[4] != 2)
                        || (n_solutions > 0
                            && logical[1] > 0
                            && logical[2] > 0
                            && logical[3] > 0
                            && logical[0] != n_solutions)
                    {
                        bail!(
                            "HDF5 cell_fields_packed: bad rank-1 logical shape {logical:?} for {n_solutions} solutions"
                        );
                    }
                    let mode_elems = (logical[1] as u64)
                        .checked_mul(logical[2] as u64)
                        .and_then(|v| v.checked_mul(logical[3] as u64))
                        .and_then(|v| v.checked_mul(logical[4] as u64))
                        .ok_or_else(|| anyhow!("HDF5 cell_fields_packed: mode elements overflow"))?;
                    let mode_bytes = mode_elems
                        .checked_mul(8)
                        .ok_or_else(|| anyhow!("HDF5 cell_fields_packed: byte size overflow"))?;
                    if mode_bytes > budget.max_dataset_bytes {
                        bail!(
                            "HDF5 cell_fields_packed: per-mode slice size {mode_bytes} B exceeds read budget {} B",
                            budget.max_dataset_bytes
                        );
                    }
                    let total_bytes = (n_solutions as u64)
                        .checked_mul(mode_bytes)
                        .ok_or_else(|| anyhow!("HDF5 cell_fields_packed: total byte size overflow"))?;
                    add_v4_total_bytes(&mut total_read_bytes, total_bytes, &budget, "cell_fields_packed")?;
                    if n_solutions > 0 && mode_elems > 0 {
                        let _ = packed_1d_slice_range(p_shape[0], &tail, n_solutions - 1, budget.max_dataset_bytes)?;
                    }
                    (logical[1], logical[2], logical[3], logical[4], true, mode_elems)
                } else {
                    bail!("HDF5 cell_fields_packed: bad rank {} shape {p_shape:?}", p_shape.len());
                };
                let meta_json = read_v4_text(&g, "cell_fields_meta", &budget, &mut total_read_bytes)?;
                let meta: Vec<PackedComponentMeta> =
                    serde_json::from_str(&meta_json).map_err(|x| anyhow!("HDF5 cell_fields_meta: {x}"))?;
                if meta.len() != c_comp {
                    bail!("HDF5 cell_fields_meta: {} components, packed shape has {c_comp}", meta.len());
                }
                if ri == 1 && meta.iter().any(|m| m.has_im) {
                    bail!("HDF5 cell_fields_packed: shape has R=1 (real-only) but metadata marks has_im=true");
                }
                let field_len = n_cells_cf
                    .checked_mul(nloc_cf)
                    .ok_or_else(|| anyhow!("HDF5 cell_fields_packed: field length overflow"))?;
                Some((ds_packed, meta, field_len, ri, packed_is_1d, mode_elems))
            } else {
                None
            }
        } else {
            None
        };

        for k in 0..n_solutions {
            let sg = g.group(&format!("solution_{k}")).map_err(|x| anyhow!("HDF5 solution: {x}"))?;
            let sg_attrs = sg.attrs().map_err(|x| anyhow!("HDF5 solution attributes: {x}"))?;
            let viz_gauge = match (attr_f64(&sg_attrs, "rot_re"), attr_f64(&sg_attrs, "rot_im")) {
                (Ok(rot_re), Ok(rot_im)) => {
                    let y_is_quadrature = opt_attr_bool(&sg_attrs, "y_is_quadrature").unwrap_or(false);
                    let omitted: Vec<OmittedDerivedField> = opt_attr_str(&sg_attrs, "viz_omitted_json")
                        .and_then(|t| serde_json::from_str(&t).ok())
                        .unwrap_or_default();
                    Some(SolutionVizGauge { rot_re, rot_im, y_is_quadrature, omitted })
                }
                _ => None,
            };
            let mut s = SolutionRecord {
                label: opt_attr_str(&sg_attrs, "label").unwrap_or_default(),
                value: attr_f64(&sg_attrs, "value").ok(),
                eigenvalue: None,
                fields: Vec::new(),
                cell_fields: Vec::new(),
                viz_gauge,
            };
            if let (Ok(re), Ok(im)) = (attr_f64(&sg_attrs, "eig_re"), attr_f64(&sg_attrs, "eig_im")) {
                s.eigenvalue = Some([re, im]);
            }
            add_v4_total_bytes(
                &mut total_read_bytes,
                (std::mem::size_of::<SolutionRecord>() + s.label.len()) as u64,
                &budget,
                "solution metadata",
            )?;

            if g_fields_saved {
                let fg = sg.group("fields").map_err(|x| anyhow!("HDF5 fields: {x}"))?;
                let mut names = fg.datasets().map_err(|x| anyhow!("HDF5 fields: {x}"))?;
                names.sort();
                for n in names {
                    let ds = fg.dataset(&n).map_err(|x| anyhow!("HDF5 {n}: {x}"))?;
                    check_v4_budget(&ds, 8, &budget, &n)?;
                    let ds_attrs = ds.attrs().map_err(|x| anyhow!("HDF5 {n}: {x}"))?;
                    let values = ds.read_f64().map_err(|x| anyhow!("HDF5 {n}: {x}"))?;
                    add_v4_total_bytes(&mut total_read_bytes, (values.len() as u64) * 8, &budget, &n)?;
                    let sample_order =
                        ds_attrs.get("sample_order").and_then(|v| v.as_i64()).filter(|&o| o > 0).map(|o| o as u8);
                    s.fields.push(FieldRecord {
                        name: opt_attr_str(&ds_attrs, "name").unwrap_or_else(|| n.clone()),
                        unit: opt_attr_str(&ds_attrs, "unit").unwrap_or_default(),
                        components: opt_attr_str(&ds_attrs, "components")
                            .and_then(|t| serde_json::from_str(&t).ok())
                            .unwrap_or_default(),
                        values,
                        sample_order,
                    });
                }

                let mut nodal_cfs: Vec<(Option<usize>, CellFieldRecord)> = Vec::new();
                if let Some((ref ds_nodal, ref n_meta, n_dof, mode_elems)) = packed_nodal {
                    let row = if mode_elems == 0 {
                        Vec::new()
                    } else {
                        ds_nodal.read_f64_rows(k as u64, 1).map_err(|x| anyhow!("HDF5 nodal_fields_packed: {x}"))?
                    };
                    if row.len() != mode_elems {
                        bail!("HDF5 nodal_fields_packed row {k} len {} != expected {mode_elems}", row.len());
                    }
                    let slot_len = r.dof_cells.len();
                    for (c_idx, nm) in n_meta.iter().enumerate() {
                        let base = c_idx * 2 * n_dof;
                        let re_dof = &row[base..base + n_dof];
                        let im_dof = &row[base + n_dof..base + 2 * n_dof];
                        let mut re = Vec::with_capacity(slot_len);
                        let mut im = if nm.has_im { Vec::with_capacity(slot_len) } else { Vec::new() };
                        for &d_raw in &r.dof_cells {
                            if d_raw == u32::MAX {
                                re.push(0.0);
                                if nm.has_im {
                                    im.push(0.0);
                                }
                            } else {
                                let d = d_raw as usize;
                                re.push(re_dof[d]);
                                if nm.has_im {
                                    im.push(im_dof[d]);
                                }
                            }
                        }
                        nodal_cfs.push((
                            nm.cell_field_order,
                            CellFieldRecord {
                                name: nm.name.clone(),
                                unit: nm.unit.clone(),
                                nloc: r.cell_nloc,
                                re,
                                im,
                                sample_order: nm.sample_order,
                            },
                        ));
                    }
                }

                let mut cell_cfs: Vec<CellFieldRecord> = Vec::new();
                if let Some((ref ds_packed, ref meta, field_len, ri, packed_is_1d, mode_elems)) = packed_cf {
                    let row = if packed_is_1d {
                        if mode_elems == 0 {
                            Vec::new()
                        } else {
                            ds_packed
                                .read_f64_rows((k as u64) * mode_elems, mode_elems)
                                .map_err(|x| anyhow!("HDF5 cell_fields_packed: {x}"))?
                        }
                    } else {
                        ds_packed.read_f64_rows(k as u64, 1).map_err(|x| anyhow!("HDF5 cell_fields_packed: {x}"))?
                    };
                    for (c_idx, cm) in meta.iter().enumerate() {
                        let (re, im) = if ri == 1 {
                            let comp = &row[c_idx * field_len..(c_idx + 1) * field_len];
                            (comp.to_vec(), Vec::new())
                        } else {
                            let comp = &row[c_idx * field_len * 2..(c_idx + 1) * field_len * 2];
                            let mut re = Vec::with_capacity(field_len);
                            let mut im = if cm.has_im { Vec::with_capacity(field_len) } else { Vec::new() };
                            if cm.has_im {
                                for &[re_v, im_v] in comp.as_chunks::<2>().0 {
                                    re.push(re_v);
                                    im.push(im_v);
                                }
                            } else {
                                for &[re_v, _] in comp.as_chunks::<2>().0 {
                                    re.push(re_v);
                                }
                            }
                            (re, im)
                        };
                        cell_cfs.push(CellFieldRecord {
                            name: cm.name.clone(),
                            unit: cm.unit.clone(),
                            nloc: cm.nloc,
                            re,
                            im,
                            sample_order: cm.sample_order,
                        });
                    }
                } else if let Ok(cg) = sg.group("cell_fields") {
                    let mut names = cg.groups().map_err(|x| anyhow!("HDF5 cell fields: {x}"))?;
                    names.sort();
                    for n in names {
                        let fgp = cg.group(&n).map_err(|x| anyhow!("HDF5 {n}: {x}"))?;
                        let fgp_attrs = fgp.attrs().map_err(|x| anyhow!("HDF5 {n}: {x}"))?;
                        let ds_re = fgp.dataset("re").map_err(|x| anyhow!("HDF5 re: {x}"))?;
                        check_v4_budget(&ds_re, 8, &budget, "re")?;
                        let re = ds_re.read_f64().map_err(|x| anyhow!("HDF5 re: {x}"))?;
                        add_v4_total_bytes(&mut total_read_bytes, (re.len() as u64) * 8, &budget, "re")?;
                        let im = match fgp.dataset("im") {
                            Ok(ds_im) => {
                                check_v4_budget(&ds_im, 8, &budget, "im")?;
                                let im_v = ds_im.read_f64().map_err(|x| anyhow!("HDF5 im: {x}"))?;
                                add_v4_total_bytes(&mut total_read_bytes, (im_v.len() as u64) * 8, &budget, "im")?;
                                im_v
                            }
                            Err(_) => Vec::new(),
                        };
                        let sample_order =
                            fgp_attrs.get("sample_order").and_then(|v| v.as_i64()).filter(|&o| o > 0).map(|o| o as u8);
                        cell_cfs.push(CellFieldRecord {
                            name: opt_attr_str(&fgp_attrs, "name").unwrap_or_else(|| n.clone()),
                            unit: opt_attr_str(&fgp_attrs, "unit").unwrap_or_default(),
                            nloc: opt_attr_i64(&fgp_attrs, "nloc"),
                            re,
                            im,
                            sample_order,
                        });
                    }
                }

                let total_cf = nodal_cfs.len() + cell_cfs.len();
                let mut slots: Vec<Option<CellFieldRecord>> = vec![None; total_cf];
                let mut deferred_nodal = Vec::new();
                for (ord, cf) in nodal_cfs {
                    if let Some(pos) = ord.filter(|&p| p < total_cf && slots[p].is_none()) {
                        slots[pos] = Some(cf);
                    } else {
                        deferred_nodal.push(cf);
                    }
                }
                let mut cell_iter = deferred_nodal.into_iter().chain(cell_cfs);
                for slot in &mut slots {
                    if slot.is_none() {
                        *slot = cell_iter.next();
                    }
                }
                s.cell_fields = slots.into_iter().flatten().collect();
            }
            r.solutions.push(s);
        }
        results.push((name, r));
    }

    let (validated_json, materials_json) = if let Ok(pg) = file.group("provenance") {
        let v = read_v4_optional_bytes(&pg, "validated_json", &budget, &mut total_read_bytes)?.unwrap_or_default();
        let m = read_v4_optional_bytes(&pg, "materials_json", &budget, &mut total_read_bytes)?.unwrap_or_default();
        (v, m)
    } else {
        (Vec::new(), Vec::new())
    };
    let provenance = ProvenanceRecord {
        writer: opt_attr_str(&root_attrs, "writer").unwrap_or_default(),
        processes: attr_i64(&root_attrs, "processes").unwrap_or(1),
        nyx_version: opt_attr_str(&root_attrs, "nyx_version").unwrap_or_default(),
        git_commit: opt_attr_str(&root_attrs, "git_commit").unwrap_or_default(),
        rustc_version: opt_attr_str(&root_attrs, "rustc_version").unwrap_or_default(),
        nyx_threads: attr_i64(&root_attrs, "nyx_threads").unwrap_or(0),
        nyx_factor_threads: attr_i64(&root_attrs, "nyx_factor_threads").unwrap_or(0),
        validated_json,
        materials_json,
    };

    Ok(ResultsFileRecord {
        project_json,
        mesh,
        mesh_dim,
        mesh_points_count,
        mesh_cells_count,
        fields_saved,
        provenance,
        results,
    })
}

/// Legacy alias for [`read_results_v5`].
pub fn read_results_v4(path: &Path, budget: ReadBudgetConfig) -> Result<ResultsFileRecord> {
    read_results_v5(path, budget)
}

#[cfg(test)]
mod tests {
    use super::*;
    use hdf5_pure::FileBuilder;

    fn build_packed_bytes(n_sol_attr: i64, eig_pairs: usize) -> Result<Vec<u8>> {
        let mut fb = FileBuilder::new();
        let mut res = fb.create_group("results");
        let mut ems = res.create_group("ems");
        ems.set_attr("n_solutions", AttrValue::I64(n_sol_attr));
        let eigs: Vec<f64> = (0..eig_pairs * 2).map(|i| i as f64).collect();
        ems.create_dataset("eigenvalues").with_f64_data(&eigs).with_shape(&[eig_pairs as u64, 2]);
        res.add_group(ems.finish());
        fb.add_group(res.finish());
        Ok(fb.finish()?)
    }

    fn build_legacy_v3_bytes(
        n_sol_attr: i64,
        actual_sols: usize,
        n_comp: usize,
        n_vals: usize,
        with_im: bool,
    ) -> Result<Vec<u8>> {
        let mut fb = FileBuilder::new();
        fb.set_attr("format", AttrValue::VarLenString("nyx-results".into()));
        fb.set_attr("version", AttrValue::I64(3));
        fb.set_attr("writer", AttrValue::VarLenString("nyx".into()));
        fb.set_attr("processes", AttrValue::I64(1));
        fb.create_dataset("project").with_u8_data(b"{}");

        let mut mg = fb.create_group("mesh");
        mg.create_dataset("cell_labels").with_i32_data(&[1]);
        mg.create_dataset("cells").with_u32_data(&[0, 1, 2]).with_shape(&[1, 3]);
        mg.create_dataset("facet_labels").with_i32_data(&[1]);
        mg.create_dataset("facets").with_u32_data(&[0, 1]).with_shape(&[1, 2]);
        mg.create_dataset("points").with_f64_data(&[0.0, 0.0, 1.0, 0.0, 0.0, 1.0]).with_shape(&[3, 2]);
        fb.add_group(mg.finish());

        let mut res = fb.create_group("results");
        let mut ems = res.create_group("ems");
        ems.set_attr("physics", AttrValue::VarLenString("ems".into()));
        ems.set_attr("study", AttrValue::VarLenString("modes".into()));
        ems.set_attr("dim", AttrValue::I64(2));
        ems.set_attr("dofs", AttrValue::I64(3));
        ems.set_attr("n_solutions", AttrValue::I64(n_sol_attr));
        ems.set_attr("order", AttrValue::I64(1));
        ems.set_attr("seconds", AttrValue::F64(0.1));
        ems.create_dataset("log").with_u8_data(b"ok");
        ems.create_dataset("scalars").with_u8_data(b"{}");

        let mut viz = fb.create_group("viz");
        let mut vems = viz.create_group("ems");
        vems.set_attr("topology", AttrValue::VarLenString("Triangle".into()));
        vems.create_dataset("cells").with_u32_data(&[0, 1, 2]).with_shape(&[1, 3]);
        vems.create_dataset("points").with_f64_data(&[0.0, 0.0, 1.0, 0.0, 0.0, 1.0]).with_shape(&[3, 2]);

        let vals = vec![1.0f64; n_vals];
        for k in 0..actual_sols {
            let mut sg = ems.create_group(&format!("solution_{k}"));
            sg.set_attr("eig_re", AttrValue::F64(2.5));
            sg.set_attr("eig_im", AttrValue::F64(0.0));
            sg.set_attr("label", AttrValue::VarLenString(format!("mode_{k}")));

            let mut cf = sg.create_group("cell_fields");
            for c in 0..n_comp {
                let mut cg = cf.create_group(&format!("{c:02}_E"));
                cg.set_attr("name", AttrValue::VarLenString(format!("E{c}")));
                cg.set_attr("unit", AttrValue::VarLenString("V/m".into()));
                cg.set_attr("nloc", AttrValue::I64(3));
                cg.create_dataset("re").with_f64_data(&vals);
                if with_im {
                    cg.create_dataset("im").with_f64_data(&vals);
                }
                cf.add_group(cg.finish());
            }
            sg.add_group(cf.finish());

            let mut fg = sg.create_group("fields");
            fg.set_attr("order", AttrValue::VarLenString("[\"E\"]".into()));
            fg.create_dataset("00_E")
                .with_f64_data(&vals)
                .set_attr("name", AttrValue::VarLenString("E".into()))
                .set_attr("unit", AttrValue::VarLenString("V/m".into()))
                .set_attr("components", AttrValue::VarLenString("[\"x\"]".into()));
            sg.add_group(fg.finish());
            ems.add_group(sg.finish());

            let mut vsg = vems.create_group(&format!("sol_{k}"));
            vsg.create_dataset("E").with_f64_data(&vals);
            vems.add_group(vsg.finish());
        }
        res.add_group(ems.finish());
        fb.add_group(res.finish());
        viz.add_group(vems.finish());
        fb.add_group(viz.finish());
        Ok(fb.finish()?)
    }

    #[test]
    fn oversized_n_solutions_fails_cleanly_without_oom() -> Result<()> {
        let bomb_packed = build_packed_bytes(i64::MAX, 1)?;
        let r = NyxReader::from_bytes(bomb_packed, ReadBudgetConfig::default())?;
        let err = r.scan_mode_headers("ems").err().ok_or_else(|| anyhow!("expected error"))?.to_string();
        assert!(err.contains("max_solutions"), "unexpected packed bomb error: {err}");

        let over_custom = build_packed_bytes(50, 50)?;
        let r_cap =
            NyxReader::from_bytes(over_custom, ReadBudgetConfig { max_solutions: 16, ..ReadBudgetConfig::default() })?;
        let err_cap = r_cap.scan_mode_headers("ems").err().ok_or_else(|| anyhow!("expected error"))?.to_string();
        assert!(err_cap.contains("max_solutions"), "unexpected custom max_solutions error: {err_cap}");

        // Legacy layout with forged n_solutions exceeding file size / max_solutions fails before looping
        let bomb_legacy = build_legacy_v3_bytes(50_000, 1, 1, 3, true)?;
        let r_leg = NyxReader::from_bytes(bomb_legacy, ReadBudgetConfig::default())?;
        let err_leg_hdr = r_leg.scan_mode_headers("ems").err().ok_or_else(|| anyhow!("expected error"))?.to_string();
        assert!(err_leg_hdr.contains("exceeding file size"), "unexpected legacy header error: {err_leg_hdr}");
        let err_leg_sum = r_leg
            .read_nyx_v3_summary_for_physics("ems", true)
            .err()
            .ok_or_else(|| anyhow!("expected error"))?
            .to_string();
        assert!(err_leg_sum.contains("exceeding file size"), "unexpected legacy summary error: {err_leg_sum}");
        Ok(())
    }

    #[test]
    fn scan_mode_headers_enforces_cumulative_byte_budget() -> Result<()> {
        let packed = build_packed_bytes(10, 10)?;
        // 10 * 2 * 8 = 160 B for eigenvalues alone, plus ModeHeader accounting
        let budget =
            ReadBudgetConfig { max_dataset_bytes: 1024, max_total_result_bytes: 120, ..ReadBudgetConfig::default() };
        let r = NyxReader::from_bytes(packed, budget)?;
        let err = r.scan_mode_headers("ems").err().ok_or_else(|| anyhow!("expected error"))?.to_string();
        assert!(err.contains("cumulative result size"), "unexpected header budget error: {err}");
        Ok(())
    }

    #[test]
    fn read_mode_cell_fields_and_v3_summary_enforce_cumulative_byte_budget() -> Result<()> {
        // 4 components * (64 re + 64 im) * 8 bytes = 4096 B total; each individual dataset is 512 B.
        let bytes_with_im = build_legacy_v3_bytes(2, 2, 4, 64, true)?;
        let budget =
            ReadBudgetConfig { max_dataset_bytes: 1024, max_total_result_bytes: 2048, ..ReadBudgetConfig::default() };
        let r = NyxReader::from_bytes(bytes_with_im, budget)?;
        let err_cf = r.read_mode_cell_fields("ems", 0).err().ok_or_else(|| anyhow!("expected error"))?.to_string();
        assert!(err_cf.contains("cumulative result size"), "unexpected cell_fields budget error: {err_cf}");

        let err_sum =
            r.read_nyx_v3_summary_for_physics("ems", true).err().ok_or_else(|| anyhow!("expected error"))?.to_string();
        assert!(err_sum.contains("cumulative result size"), "unexpected summary budget error: {err_sum}");

        // Without `im` dataset: synthetic zero-im still counts toward cumulative `re.len() * 2 * 8` budget.
        let bytes_no_im = build_legacy_v3_bytes(1, 1, 4, 64, false)?;
        let r_no_im = NyxReader::from_bytes(bytes_no_im, budget)?;
        let err_no_im =
            r_no_im.read_mode_cell_fields("ems", 0).err().ok_or_else(|| anyhow!("expected error"))?.to_string();
        assert!(err_no_im.contains("cumulative result size"), "unexpected no-im budget error: {err_no_im}");
        Ok(())
    }

    fn jenkins_lookup3(data: &[u8]) -> u32 {
        let mut a = 0xdead_beefu32.wrapping_add(data.len() as u32);
        let mut b = a;
        let mut c = a;
        let mut i = 0usize;
        while data.len() - i > 12 {
            a = a.wrapping_add(u32::from_le_bytes(data[i..i + 4].try_into().unwrap()));
            b = b.wrapping_add(u32::from_le_bytes(data[i + 4..i + 8].try_into().unwrap()));
            c = c.wrapping_add(u32::from_le_bytes(data[i + 8..i + 12].try_into().unwrap()));
            a = a.wrapping_sub(c);
            a ^= c.rotate_left(4);
            c = c.wrapping_add(b);
            b = b.wrapping_sub(a);
            b ^= a.rotate_left(6);
            a = a.wrapping_add(c);
            c = c.wrapping_sub(b);
            c ^= b.rotate_left(8);
            b = b.wrapping_add(a);
            a = a.wrapping_sub(c);
            a ^= c.rotate_left(16);
            c = c.wrapping_add(b);
            b = b.wrapping_sub(a);
            b ^= a.rotate_left(19);
            a = a.wrapping_add(c);
            c = c.wrapping_sub(b);
            c ^= b.rotate_left(4);
            b = b.wrapping_add(a);
            i += 12;
        }
        let rem = &data[i..];
        if !rem.is_empty() {
            let mut tail = [0u8; 12];
            tail[..rem.len()].copy_from_slice(rem);
            a = a.wrapping_add(u32::from_le_bytes(tail[0..4].try_into().unwrap()));
            b = b.wrapping_add(u32::from_le_bytes(tail[4..8].try_into().unwrap()));
            c = c.wrapping_add(u32::from_le_bytes(tail[8..12].try_into().unwrap()));
            c ^= b;
            c = c.wrapping_sub(b.rotate_left(14));
            a ^= c;
            a = a.wrapping_sub(c.rotate_left(11));
            b ^= a;
            b = b.wrapping_sub(a.rotate_left(25));
            c ^= b;
            c = c.wrapping_sub(b.rotate_left(16));
            a ^= c;
            a = a.wrapping_sub(c.rotate_left(4));
            b ^= a;
            b = b.wrapping_sub(a.rotate_left(14));
            c ^= b;
            c = c.wrapping_sub(b.rotate_left(24));
        }
        c
    }

    fn patch_v2_ohdr_hardlink(bytes: &mut [u8], ohdr_addr: u64, offset_width: usize, link_name: &str, new_target: u64) {
        let addr = usize::try_from(ohdr_addr).unwrap();
        assert_eq!(&bytes[addr..addr + 4], b"OHDR");
        let flags = bytes[addr + 5];
        let mut pos = addr + 6;
        if flags & 0x20 != 0 {
            pos += 16;
        }
        if flags & 0x10 != 0 {
            pos += 4;
        }
        let chunk0_width = 1usize << (flags & 0x03);
        let chunk0_size = usize::try_from(read_uint_le(&bytes[pos..], chunk0_width).unwrap()).unwrap();
        pos += chunk0_width;
        let msg_prefix_len = if flags & 0x04 != 0 { 6usize } else { 4usize };
        let chunk_end = pos + chunk0_size;

        let mut c = pos;
        let mut patched = false;
        while c + msg_prefix_len <= chunk_end {
            let msg_type = bytes[c];
            let msg_size = u16::from_le_bytes([bytes[c + 1], bytes[c + 2]]) as usize;
            let body_start = c + msg_prefix_len;
            let body_end = body_start + msg_size;
            if msg_type == 0x06 {
                let lflags = bytes[body_start + 1];
                let name_width = 1usize << (lflags & 0x03);
                let mut lp = body_start + 2;
                if lflags & 0x08 != 0 {
                    lp += 1;
                }
                if lflags & 0x04 != 0 {
                    lp += 8;
                }
                if lflags & 0x10 != 0 {
                    lp += 1;
                }
                let nlen = usize::try_from(read_uint_le(&bytes[lp..], name_width).unwrap()).unwrap();
                lp += name_width;
                if std::str::from_utf8(&bytes[lp..lp + nlen]) == Ok(link_name) {
                    let target_pos = lp + nlen;
                    let enc = new_target.to_le_bytes();
                    bytes[target_pos..target_pos + offset_width].copy_from_slice(&enc[..offset_width]);
                    patched = true;
                }
            }
            c = body_end;
        }
        assert!(patched, "link '{link_name}' not found in OHDR at 0x{ohdr_addr:x}");
        let csum = jenkins_lookup3(&bytes[addr..chunk_end]);
        bytes[chunk_end..chunk_end + 4].copy_from_slice(&csum.to_le_bytes());
    }

    #[test]
    fn fuzz_walk_untrusted_rejects_cyclic_hardlink_group() -> Result<()> {
        let mut fb = FileBuilder::new();
        let mut a = fb.create_group("a");
        let b = a.create_group("loop");
        a.add_group(b.finish());
        fb.add_group(a.finish());
        let mut bytes = fb.finish()?;

        let file = File::from_bytes(bytes.clone())?;
        let root_oid = root_group_oid(&file).unwrap();
        let a_oid = *v2_ohdr_hardlink_oids(&file, root_oid).get("a").unwrap();
        let offset_width = usize::from(file.superblock().offset_size.get());
        let rel_root = file.superblock().root_group_address.get();
        drop(file);

        // Point `/a/loop` directly back to root OHDR, creating a cyclic hardlink graph.
        patch_v2_ohdr_hardlink(&mut bytes, a_oid, offset_width, "loop", rel_root);

        // Use high max_group_depth so cycle detection (not depth limit) must stop the walk.
        let budget = ReadBudgetConfig { max_group_depth: 512, ..ReadBudgetConfig::default() };
        let err = fuzz_walk_untrusted(&bytes, budget).unwrap_err().to_string();
        assert!(err.contains("cyclic HDF5 hardlink"), "expected cyclic error, got: {err}");
        Ok(())
    }

    #[test]
    fn fuzz_walk_untrusted_rejects_diamond_dag_past_max_visited_groups() -> Result<()> {
        // Build `max_depth` levels of branching (`<= max_group_depth 24`), where both `left` and
        // `right` hardlink to the same child level => 2^max_depth paths > MAX_VISITED_GROUPS.
        let max_depth = if cfg!(miri) { 7 } else { 15 };
        fn make_level(depth: usize, max_depth: usize) -> hdf5_pure::GroupBuilder {
            let mut g = FileBuilder::new().create_group(&format!("n{depth}"));
            if depth < max_depth {
                g.add_group(make_level(depth + 1, max_depth).finish());
                let dummy = FileBuilder::new().create_group("alias").finish();
                g.add_group(dummy);
            }
            g
        }
        let mut fb = FileBuilder::new();
        let top = make_level(0, max_depth);
        fb.add_group(top.finish());
        let mut bytes = fb.finish()?;

        let file = File::from_bytes(bytes.clone())?;
        let offset_width = usize::from(file.superblock().offset_size.get());
        let base_addr = file.superblock().base_address.get();
        let root_oid = root_group_oid(&file).unwrap();
        let mut cur_oid = *v2_ohdr_hardlink_oids(&file, root_oid).get("n0").unwrap();
        let mut patches = Vec::new();
        for d in 1..=max_depth {
            let map = v2_ohdr_hardlink_oids(&file, cur_oid);
            let next_oid = *map.get(&format!("n{d}")).unwrap();
            assert!(map.contains_key("alias"));
            patches.push((cur_oid, next_oid - base_addr));
            cur_oid = next_oid;
        }
        drop(file);

        for (ohdr_oid, rel_target) in patches {
            patch_v2_ohdr_hardlink(&mut bytes, ohdr_oid, offset_width, "alias", rel_target);
        }

        let err = fuzz_walk_untrusted(&bytes, ReadBudgetConfig::default()).unwrap_err().to_string();
        assert!(err.contains("visited HDF5 group"), "expected MAX_VISITED_GROUPS error, got: {err}");
        Ok(())
    }
}

#[cfg(kani)]
mod kani_proofs {
    use crate::budget_core::{
        account_budget_bytes_core, capped_solution_capacity_core, check_shape_budget_core, packed_1d_slice_range_core,
        packed_5d_slice_bytes_core, packed_shape_from_tail_core, validate_solution_count_core,
    };

    #[kani::proof]
    #[kani::unwind(4)]
    fn verify_read_budget_no_overflow() {
        let max_tot: u64 = kani::any();
        let max_sol: usize = kani::any();
        let max_sol_u64 = max_sol as u64;

        // 1. Cumulative byte accounting (`account_budget_bytes_core`).
        let mut total: u64 = kani::any();
        let add: u64 = kani::any();
        if let Ok(next) = account_budget_bytes_core(total, add, max_tot) {
            total = next;
            assert!(total <= max_tot);
        }

        // 2. Solution count and capacity capping.
        let raw_n: i64 = kani::any();
        let min_per_sol: u64 = kani::any();
        let file_bytes: u64 = kani::any();
        if let Ok(n_sol) = validate_solution_count_core(raw_n, min_per_sol, max_sol_u64, file_bytes) {
            assert!(n_sol <= max_sol_u64);
            let cap = capped_solution_capacity_core(n_sol, max_sol_u64, file_bytes);
            assert!(cap <= max_sol_u64 && cap <= 4096);
        }

        // 3. `shape_2d` `[r, c]` / `[0]` conversion check.
        let s2: [u64; 3] = kani::any();
        let s2_len: usize = kani::any();
        kani::assume(s2_len <= 3);
        let s2_ok = match &s2[..s2_len] {
            [r, c] => usize::try_from(*r).ok().zip(usize::try_from(*c).ok()).map(|(rr, cc)| [rr, cc]),
            [0] => Some([0, 0]),
            _ => None,
        };
        if let Some([rr, cc]) = s2_ok {
            if s2_len == 1 {
                assert!(rr == 0 && cc == 0);
            } else {
                assert!(rr as u64 == s2[0] && cc as u64 == s2[1]);
            }
        }
    }

    #[inline(always)]
    fn check_shape_budget_invariants(dims: &[u64], elem_bytes: u64, max_ds: u64) {
        if let Ok(elems) = check_shape_budget_core(dims, elem_bytes, max_ds) {
            if let Some(bytes) = elems.checked_mul(elem_bytes) {
                assert!(bytes <= max_ds);
            }
        }
    }

    #[kani::proof]
    #[kani::unwind(6)]
    fn verify_check_shape_budget_core() {
        let rank: usize = kani::any();
        kani::assume(rank <= 4);
        let max_ds: u64 = kani::any();
        let dims = [
            (kani::any::<u8>() & 15) as u64,
            (kani::any::<u8>() & 15) as u64,
            (kani::any::<u8>() & 15) as u64,
            (kani::any::<u8>() & 15) as u64,
        ];
        let elem_bytes = (kani::any::<u8>() & 15) as u64;
        check_shape_budget_invariants(&dims[..rank], elem_bytes, max_ds);
    }

    #[kani::proof]
    #[kani::unwind(6)]
    fn verify_check_shape_budget_overflow() {
        let rank: usize = kani::any();
        kani::assume(rank <= 4);
        let max_ds: u64 = kani::any();
        let high_elem: bool = kani::any();
        if high_elem {
            let dims = [
                u64::MAX - (kani::any::<u8>() as u64 & 7),
                (kani::any::<u8>() & 3) as u64,
                (kani::any::<u8>() & 3) as u64,
                (kani::any::<u8>() & 3) as u64,
            ];
            let elem_bytes = u64::MAX - (kani::any::<u8>() as u64 & 7);
            check_shape_budget_invariants(&dims[..rank], elem_bytes, max_ds);
        } else {
            let dims = [
                ((1u64 << 21) - 2) + (kani::any::<u8>() as u64 & 3),
                ((1u64 << 21) - 2) + (kani::any::<u8>() as u64 & 3),
                ((1u64 << 21) - 2) + (kani::any::<u8>() as u64 & 3),
                ((1u64 << 21) - 2) + (kani::any::<u8>() as u64 & 3),
            ];
            check_shape_budget_invariants(&dims[..rank], 8, max_ds);
        }
    }

    #[inline(always)]
    fn check_packed_shape_invariants(flat_len: u64, tail: [i64; 4]) {
        if let Ok(([m, c, n_c, n_v, ri], _needs_nsol)) = packed_shape_from_tail_core(flat_len, tail) {
            let per_mode = c.checked_mul(n_c).and_then(|x| x.checked_mul(n_v)).and_then(|x| x.checked_mul(ri));
            assert!(per_mode.is_some());
            if let Some(pm) = per_mode {
                if pm > 0 {
                    assert!(m.checked_mul(pm).is_some());
                }
            }
        }
    }

    #[kani::proof]
    fn verify_packed_shape_from_tail_core() {
        let regime: u8 = kani::any();
        kani::assume(regime < 3);
        match regime {
            0 => {
                let flat_len = kani::any::<u16>() as u64;
                let tail = [
                    kani::any::<i8>() as i64,
                    kani::any::<i8>() as i64,
                    kani::any::<i8>() as i64,
                    kani::any::<i8>() as i64,
                ];
                check_packed_shape_invariants(flat_len, tail);
            }
            1 => {
                let flat_len = u64::MAX - (kani::any::<u8>() as u64 & 7);
                let tail = [
                    ((1i64 << 21) - 2) + (kani::any::<u8>() as i64 & 3),
                    ((1i64 << 21) - 2) + (kani::any::<u8>() as i64 & 3),
                    ((1i64 << 21) - 2) + (kani::any::<u8>() as i64 & 3),
                    ((1i64 << 21) - 2) + (kani::any::<u8>() as i64 & 3),
                ];
                check_packed_shape_invariants(flat_len, tail);
            }
            _ => {
                let flat_len = u64::MAX - (kani::any::<u8>() as u64 & 7);
                let tail = [
                    i64::MAX - (kani::any::<u8>() as i64 & 7),
                    (kani::any::<u8>() & 3) as i64,
                    (kani::any::<u8>() & 3) as i64,
                    (kani::any::<u8>() & 3) as i64,
                ];
                check_packed_shape_invariants(flat_len, tail);
            }
        }
    }

    #[kani::proof]
    fn verify_packed_5d_slice_bytes_core() {
        let dims: [u64; 5] = kani::any();
        let mode_idx: usize = kani::any();
        let max_ds: u64 = kani::any();
        if let Ok((_re, rb)) = packed_5d_slice_bytes_core(dims, mode_idx as u64, max_ds) {
            assert!(rb <= max_ds);
            assert!((mode_idx as u64) < dims[0]);
        }
    }

    #[kani::proof]
    fn verify_packed_1d_slice_range_core() {
        let flat_len: u64 = kani::any();
        let tail: [i64; 4] = kani::any();
        let mode_idx: usize = kani::any();
        let max_ds: u64 = kani::any();
        if let Ok((mode_elems, mode_bytes, start)) = packed_1d_slice_range_core(flat_len, tail, mode_idx as u64, max_ds)
        {
            assert!(mode_bytes <= max_ds);
            if mode_elems > 0 {
                let end = start.checked_add(mode_elems);
                assert!(end.is_some());
                assert!(end.unwrap() <= flat_len);
            }
        }
    }
}
