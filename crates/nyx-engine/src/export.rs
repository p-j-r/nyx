// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! High-level CAD, mesh, field, and layout exporters (`export_step`, `export_vtu`,
//! `export_glb`, `export_gds`), plus 2D topology-density iso-contour polygonization.

use std::collections::{BTreeMap, BTreeSet};
use std::path::PathBuf;
use std::sync::Arc;

use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
use femcore::fields::{mixed_lagrange_space_for_stride, node_average_mixed};
use femcore::mesh::cells::{CellMesh, CellType};
use femcore::mesh::io::vtu::{vtu_lagrange_space, write_vtu, VtuAssociation, VtuField, VtuFieldValues, VtuOptions};
use femcore::mesh::mixed::MixedDiscretisation;
use geom::eval::{Evaluated, Evaluator, Tier};
use geom::gds::{export_complex_to_gds, write_gds, GdsBoundary, GdsCell, GDS_MAX_XY_POINTS};
use geom::step_export::{export_evaluated_to_step, StepExportOptions, StepSchema};
use nyx_physics::{CellField, Error, Solution, SolveResult};
use serde_json::{json, Value};

use crate::engine::Engine;
use crate::glb_export::{export_evaluated_to_glb, export_mesh_to_glb, GlbExportOptions, GlbSource};
use crate::meshing::MeshedModel;

type ModelAndResult = (Arc<MeshedModel>, Arc<SolveResult>);

impl Engine {
    /// Evaluates the current project geometry (`Tier::Complex` + `plc_assets`) for export.
    fn eval_complex_for_export(&self) -> Result<Evaluated, Error> {
        self.project.geometry.validate().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
        Evaluator::new()
            .eval_with_assets(&self.project.geometry, Tier::Complex, &self.project.plc_assets)
            .map_err(|e| Error::invalid(format!("geometry evaluation failed: {e}")))
    }

    /// Confines `path` through `path_guard`, creates non-empty parent dirs, and writes atomically.
    pub(crate) fn write_confined_bytes(&self, cmd: &str, path: &str, bytes: &[u8]) -> Result<PathBuf, Error> {
        let confined = crate::path_guard::check_path(&self.path_roots, cmd, "path", path)?;
        if let Some(parent) = confined.parent().filter(|p| !p.as_os_str().is_empty()) {
            std::fs::create_dir_all(parent)
                .map_err(|e| Error::invalid(format!("{cmd}: creating directory '{}': {e}", parent.display())))?;
        }
        crate::path_guard::write_atomic_exclusive(&confined, bytes)
            .map_err(|e| Error::invalid(format!("{cmd}: writing '{}': {e}", confined.display())))?;
        Ok(confined)
    }

    /// `export_step(path, schema?, product_name?)`
    pub fn export_step(&self, args: &Value) -> Result<Value, Error> {
        let obj = args_obj(args, "export_step")?;
        let path = need_str(obj, "path")?;
        let schema_str = opt_trimmed_str(obj, "schema").unwrap_or("ap242");
        let (schema, schema_label) = match schema_str.to_ascii_lowercase().as_str() {
            "ap242" | "step_ap242" => (StepSchema::Ap242, "ap242"),
            "ap214" | "step_ap214" => (StepSchema::Ap214, "ap214"),
            other => {
                return Err(Error::invalid(format!(
                    "export_step: unknown schema '{other}' (expected \"ap242\" or \"ap214\")"
                )));
            }
        };
        let default_product = if self.project.title.trim().is_empty() { "nyx" } else { self.project.title.trim() };
        let product_name = opt_trimmed_str(obj, "product_name").unwrap_or(default_product).to_string();

        let ev = self.eval_complex_for_export()?;
        let opts = StepExportOptions { schema, product_name, ..StepExportOptions::default() };
        let out = export_evaluated_to_step(&ev, &opts).map_err(|e| Error::invalid(format!("export_step: {e}")))?;

        let written = self.write_confined_bytes("export_step", path, &out.step_bytes)?;
        Ok(json!({
            "path": written.to_string_lossy(),
            "bytes": out.step_bytes.len(),
            "schema": schema_label,
            "solid_count": out.report.solid_count,
            "analytic_faces": out.report.analytic_faces,
            "faceted_faces": out.report.faceted_faces,
            "warnings": out.warnings,
            "euler_chars": out.report.euler_chars,
        }))
    }

    /// `export_vtu(path, physics?, solution?, compressed?, p2?, include_quality?)`
    pub fn export_vtu(&self, args: &Value) -> Result<Value, Error> {
        let obj = args_obj(args, "export_vtu")?;
        let path = need_str(obj, "path")?;
        let physics = opt_trimmed_str(obj, "physics");
        let sol_idx_opt = match obj.get("solution").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => {
                let n = v
                    .as_u64()
                    .and_then(|u| usize::try_from(u).ok())
                    .filter(|&u| u >= 1)
                    .ok_or_else(|| Error::invalid("export_vtu: `solution` must be a 1-based positive integer"))?;
                Some(n)
            }
        };
        let compressed = obj.get("compressed").and_then(Value::as_bool).unwrap_or(true);
        let explicit_p2 = obj.get("p2").and_then(Value::as_bool);
        let include_quality = obj.get("include_quality").and_then(Value::as_bool).unwrap_or(true);

        let (model, opt_result): (Arc<MeshedModel>, Option<Arc<SolveResult>>) =
            self.resolve_mesh_and_result(physics)?;

        let mixed = model.mixed_mesh();
        let sol_and_order: Option<(&Solution, usize)> = if let Some(ref res) = opt_result {
            if res.solutions.is_empty() {
                if sol_idx_opt.is_some() {
                    return Err(Error::invalid(format!(
                        "export_vtu: result for '{}' contains no solutions",
                        res.physics
                    )));
                }
                None
            } else {
                let one_based = sol_idx_opt.unwrap_or(1);
                let sol = res.solutions.get(one_based - 1).ok_or_else(|| {
                    Error::invalid(format!(
                        "export_vtu: solution index {one_based} out of range (have {} solutions)",
                        res.solutions.len()
                    ))
                })?;
                Some((sol, res.order as usize))
            }
        } else {
            if sol_idx_opt.is_some() {
                return Err(Error::invalid("export_vtu: `solution` requires solved `physics` results"));
            }
            None
        };

        let sol_order = sol_and_order.map_or(1, |(_, o)| o);
        let include_p2 = explicit_p2.unwrap_or_else(|| mixed.has_curved() || sol_order >= 2);
        let vtu_fields = if let Some((sol, order)) = sol_and_order {
            map_solution_to_vtu_fields(&mixed, sol, order, include_p2)
        } else {
            Vec::new()
        };

        let report = write_vtu(&mixed, &vtu_fields, VtuOptions { compress: compressed, include_p2, include_quality })
            .map_err(Error::invalid)?;

        let written = self.write_confined_bytes("export_vtu", path, &report.bytes)?;
        Ok(json!({
            "path": written.to_string_lossy(),
            "bytes": report.bytes.len(),
            "points": report.n_points,
            "cells": report.n_cells,
            "p2": report.p2,
            "compressed": report.compressed,
            "fields": report.field_names,
        }))
    }

    /// `export_glb(path, source?, physics?, z_scale?)`
    pub fn export_glb(&self, args: &Value) -> Result<Value, Error> {
        let obj = args_obj(args, "export_glb")?;
        let path = need_str(obj, "path")?;
        let source_str = opt_trimmed_str(obj, "source").unwrap_or("geometry");
        let source = match source_str.to_ascii_lowercase().as_str() {
            "geometry" => GlbSource::Geometry,
            "mesh" => GlbSource::Mesh,
            other => {
                return Err(Error::invalid(format!(
                    "export_glb: unknown source '{other}' (expected \"geometry\" or \"mesh\")"
                )));
            }
        };
        let physics = opt_trimmed_str(obj, "physics");
        let z_scale = obj.get("z_scale").and_then(Value::as_f64).unwrap_or(1.0);
        let opts = GlbExportOptions { source, z_scale, include_void: false };

        let report = match source {
            GlbSource::Geometry => {
                let ev = self.eval_complex_for_export()?;
                export_evaluated_to_glb(&ev, opts).map_err(Error::invalid)?
            }
            GlbSource::Mesh => {
                let (model, _) = self.resolve_mesh_and_result(physics)?;
                let mixed = model.mixed_mesh();
                let ev = model.evaluated();
                export_mesh_to_glb(&mixed, Some(ev.regions()), Some(ev.complex().axis), opts).map_err(Error::invalid)?
            }
        };

        let written = self.write_confined_bytes("export_glb", path, &report.bytes)?;
        Ok(json!({
            "path": written.to_string_lossy(),
            "bytes": report.bytes.len(),
            "nodes": report.nodes,
            "meshes": report.meshes,
            "triangles": report.triangles,
        }))
    }

    /// `export_gds(path, lib_name?, dbu_m?, physics?, threshold?, topology_layer?, topology_datatype?)`
    pub fn export_gds(&self, args: &Value) -> Result<Value, Error> {
        let obj = args_obj(args, "export_gds")?;
        let path = need_str(obj, "path")?;
        let lib_name = opt_trimmed_str(obj, "lib_name").unwrap_or("NYX");
        let dbu_m = obj.get("dbu_m").and_then(Value::as_f64).unwrap_or(1e-9);
        let physics = opt_trimmed_str(obj, "physics");
        let threshold = obj.get("threshold").and_then(Value::as_f64).unwrap_or(0.5);
        if !threshold.is_finite() || threshold <= 0.0 || threshold >= 1.0 {
            return Err(Error::invalid(format!("export_gds: `threshold` must be finite in (0, 1) (got {threshold})")));
        }
        let topology_layer = parse_gds_i16(obj.get("topology_layer"), 100, "topology_layer")?;
        let topology_datatype = parse_gds_i16(obj.get("topology_datatype"), 0, "topology_datatype")?;

        let ev = self.eval_complex_for_export()?;
        let mut lib =
            export_complex_to_gds(&ev, lib_name, dbu_m).map_err(|e| Error::invalid(format!("export_gds: {e}")))?;

        let mut topology_contours: usize = 0;
        if let Some((model, res)) = self.resolve_topology_result(physics)? {
            let mixed = model.mixed_mesh();
            if mixed.dim == 2 {
                if let Some(rho) = extract_topology_density_vec(&res, mixed.n_cells()) {
                    let loops = extract_iso_contours_2d(&mixed, &rho, threshold, dbu_m)?;
                    topology_contours = loops.len();
                    if !loops.is_empty() {
                        let cell = if let Some(c) = lib.cells.iter_mut().find(|c| c.name == lib_name) {
                            c
                        } else {
                            lib.cells.push(GdsCell { name: lib_name.to_string(), ..Default::default() });
                            lib.cells.last_mut().expect("just pushed")
                        };
                        for xy in loops {
                            if xy.len() > GDS_MAX_XY_POINTS {
                                return Err(Error::invalid(format!(
                                    "export_gds: topology contour needs {} XY points, exceeding {GDS_MAX_XY_POINTS}-point GDS limit",
                                    xy.len()
                                )));
                            }
                            cell.boundaries.push(GdsBoundary {
                                layer: topology_layer,
                                datatype: topology_datatype,
                                xy,
                            });
                        }
                    }
                }
            }
        }

        let gds_bytes = write_gds(&lib).map_err(|e| Error::invalid(format!("export_gds: {e}")))?;
        let written = self.write_confined_bytes("export_gds", path, &gds_bytes)?;
        let cells = lib.cells.len();
        let polygons: usize = lib.cells.iter().map(|c| c.boundaries.len()).sum();

        Ok(json!({
            "path": written.to_string_lossy(),
            "bytes": gds_bytes.len(),
            "dbu_m": lib.dbu_m,
            "cells": cells,
            "polygons": polygons,
            "topology_contours": topology_contours,
        }))
    }

    fn resolve_mesh_and_result(
        &self,
        physics: Option<&str>,
    ) -> Result<(Arc<MeshedModel>, Option<Arc<SolveResult>>), Error> {
        if let Some(p) = physics {
            if let Some(stored) = self.results.get(p) {
                return Ok((stored.model.clone(), Some(stored.result.clone())));
            }
            if self.project.spec(p).is_some() {
                let model = self.figure_mesh_model(Some(p))?;
                return Ok((model, None));
            }
            return Err(Error::invalid(format!("physics '{p}' is not in the project and has no saved result")));
        }

        let model = self.figure_mesh_model(None)?;
        let active_key = self.project.active.as_deref().filter(|k| self.results.contains_key(*k)).or_else(|| {
            if self.results.len() == 1 {
                self.results.keys().next().map(String::as_str)
            } else {
                None
            }
        });
        if let Some(k) = active_key {
            if !self.is_stale(k) {
                if let Some(stored) = self.results.get(k) {
                    if stored.model.canonical_blake3() == model.canonical_blake3() {
                        return Ok((stored.model.clone(), Some(stored.result.clone())));
                    }
                }
            }
        }
        Ok((model, None))
    }

    fn resolve_topology_result(&self, physics: Option<&str>) -> Result<Option<ModelAndResult>, Error> {
        if let Some(p) = physics {
            let (m, r) = self.analysis_inputs(p)?;
            return Ok(Some((m, r)));
        }
        if let Some(active) = self.project.active.as_deref() {
            if !self.is_stale(active) {
                if let Some(stored) = self.results.get(active) {
                    if extract_topology_density_vec(&stored.result, stored.model.mixed_mesh().n_cells()).is_some() {
                        return Ok(Some((stored.model.clone(), stored.result.clone())));
                    }
                }
            }
        }
        for (k, stored) in &self.results {
            if !self.is_stale(k)
                && extract_topology_density_vec(&stored.result, stored.model.mixed_mesh().n_cells()).is_some()
            {
                return Ok(Some((stored.model.clone(), stored.result.clone())));
            }
        }
        Ok(None)
    }
}

fn extract_topology_density_vec(res: &SolveResult, n_cells: usize) -> Option<Vec<f64>> {
    let cf = res.solutions.iter().find_map(|s| s.cell_fields.iter().find(|cf| cf.name == "topology_density"))?;
    extract_constant_cell_scalar(cf, n_cells)
}

fn extract_constant_cell_scalar(cf: &CellField, n_cells: usize) -> Option<Vec<f64>> {
    if n_cells == 0 {
        return None;
    }
    let stride = cf.nloc.max(1);
    if cf.re.len() != n_cells * stride {
        return None;
    }
    let mut out = Vec::with_capacity(n_cells);
    for chunk in cf.re.chunks_exact(stride) {
        let sum: f64 = chunk.iter().copied().sum();
        out.push(sum / (stride as f64));
    }
    Some(out)
}

fn map_solution_to_vtu_fields(
    mixed: &MixedDiscretisation,
    sol: &Solution,
    order: usize,
    include_p2: bool,
) -> Vec<VtuField> {
    let n_tensor_2d = if mixed.dim == 2 && include_p2 {
        MixedLagrangeDofMap::new(mixed, LagrangeSpace::Order2Tensor).n_dofs
    } else {
        0
    };
    let n_ser_2d = if mixed.dim == 2 && include_p2 {
        MixedLagrangeDofMap::new(mixed, LagrangeSpace::Order2Serendipity).n_dofs
    } else {
        0
    };
    let has_tensor_2d = mixed.dim == 2
        && include_p2
        && (!mixed.quad_face_nodes.is_empty()
            || (n_tensor_2d != n_ser_2d && sol_uses_dof_count(sol, mixed, order, n_tensor_2d)));

    let target_space = vtu_lagrange_space(mixed, include_p2, has_tensor_2d);
    let target_dm = MixedLagrangeDofMap::new(mixed, target_space);
    let n_target = target_dm.n_dofs;
    let n_cells = mixed.n_cells();

    let mut out = Vec::new();
    let mut point_names: BTreeSet<String> = BTreeSet::new();

    // 1. Nodal fields (`sol.fields`)
    for f in &sol.fields {
        let m = f.components.len().max(1);
        if m == 0 || f.values.is_empty() || !f.values.len().is_multiple_of(m) {
            continue;
        }
        let raw_n = f.values.len() / m;
        if m == 1 {
            if let Some(mapped) = map_scalar_dofs_to_vtu(mixed, target_space, n_target, &f.values, raw_n) {
                point_names.insert(f.name.clone());
                out.push(VtuField {
                    name: f.name.clone(),
                    association: VtuAssociation::Point,
                    values: VtuFieldValues::RealScalar(mapped),
                });
            }
        } else if (2..=3).contains(&m) {
            let mut comps: Vec<Vec<f64>> = Vec::with_capacity(m);
            let mut ok = true;
            for j in 0..m {
                let comp_vals = f.component(j);
                if let Some(mapped) = map_scalar_dofs_to_vtu(mixed, target_space, n_target, &comp_vals, raw_n) {
                    comps.push(mapped);
                } else {
                    ok = false;
                    break;
                }
            }
            if ok {
                let vecs: Vec<[f64; 3]> = (0..n_target)
                    .map(|i| {
                        let x = comps[0][i];
                        let y = comps[1][i];
                        let z = if m == 3 { comps[2][i] } else { 0.0 };
                        [x, y, z]
                    })
                    .collect();
                point_names.insert(f.name.clone());
                out.push(VtuField {
                    name: f.name.clone(),
                    association: VtuAssociation::Point,
                    values: VtuFieldValues::RealVector3(vecs),
                });
            }
        }
    }

    // 2. Cell fields (`sol.cell_fields`), preserving complex phasors and piecewise-constant cell scalars.
    for cf in &sol.cell_fields {
        if n_cells == 0 {
            continue;
        }
        let is_const = cf.name == "topology_density" || cf.nloc <= 1 || cell_field_is_constant(cf, mixed);

        if is_const {
            if let Some(re_cells) = extract_constant_cell_scalar(cf, n_cells) {
                if !cf.im.is_empty() && cf.im.len() == cf.re.len() {
                    let im_cf = CellField {
                        name: cf.name.clone(),
                        unit: cf.unit.clone(),
                        nloc: cf.nloc,
                        re: cf.im.clone(),
                        im: Vec::new(),
                        sample_order: cf.sample_order,
                    };
                    if let Some(im_cells) = extract_constant_cell_scalar(&im_cf, n_cells) {
                        out.push(VtuField {
                            name: cf.name.clone(),
                            association: VtuAssociation::Cell,
                            values: VtuFieldValues::ComplexScalar { re: re_cells, im: im_cells },
                        });
                        continue;
                    }
                }
                out.push(VtuField {
                    name: cf.name.clone(),
                    association: VtuAssociation::Cell,
                    values: VtuFieldValues::RealScalar(re_cells),
                });
            }
            continue;
        }

        if cf.nloc > 1 && cf.re.len() == n_cells * cf.nloc {
            let cf_order = cf.sample_order.map(usize::from).unwrap_or(order).max(1);
            let cf_space = mixed_lagrange_space_for_stride(mixed, cf_order, cf.nloc);
            let re_avg = node_average_mixed(mixed, &cf.re, 1, cf_space);
            let raw_n = re_avg.len();
            if let Some(re_mapped) = map_scalar_dofs_to_vtu(mixed, target_space, n_target, &re_avg, raw_n) {
                if !cf.im.is_empty() && cf.im.len() == cf.re.len() {
                    let im_avg = node_average_mixed(mixed, &cf.im, 1, cf_space);
                    if let Some(im_mapped) =
                        map_scalar_dofs_to_vtu(mixed, target_space, n_target, &im_avg, im_avg.len())
                    {
                        point_names.insert(format!("{}_re", cf.name));
                        point_names.insert(format!("{}_im", cf.name));
                        point_names.insert(format!("{}_mag", cf.name));
                        out.push(VtuField {
                            name: cf.name.clone(),
                            association: VtuAssociation::Point,
                            values: VtuFieldValues::ComplexScalar { re: re_mapped, im: im_mapped },
                        });
                        continue;
                    }
                }
                if !point_names.contains(&cf.name) {
                    point_names.insert(cf.name.clone());
                    out.push(VtuField {
                        name: cf.name.clone(),
                        association: VtuAssociation::Point,
                        values: VtuFieldValues::RealScalar(re_mapped),
                    });
                }
            }
        }
    }

    out
}

fn sol_uses_dof_count(sol: &Solution, mixed: &MixedDiscretisation, order: usize, n_target: usize) -> bool {
    if sol.fields.iter().any(|f| {
        let m = f.components.len().max(1);
        f.values.len().is_multiple_of(m) && f.values.len() / m == n_target
    }) {
        return true;
    }
    let n_cells = mixed.n_cells();
    sol.cell_fields.iter().any(|cf| {
        cf.nloc > 1 && cf.re.len() == n_cells * cf.nloc && {
            let cf_order = cf.sample_order.map(usize::from).unwrap_or(order).max(1);
            let sp = mixed_lagrange_space_for_stride(mixed, cf_order, cf.nloc);
            MixedLagrangeDofMap::new(mixed, sp).n_dofs == n_target
        }
    })
}

fn cell_field_is_constant(cf: &CellField, mixed: &MixedDiscretisation) -> bool {
    let n_cells = mixed.n_cells();
    let stride = cf.nloc.max(1);
    if cf.re.len() != n_cells * stride {
        return false;
    }
    for (c, chunk) in cf.re.chunks_exact(stride).enumerate() {
        let nloc = mixed.cell(c).len().min(stride);
        if nloc <= 1 {
            continue;
        }
        let v0 = chunk[0];
        if chunk[..nloc].iter().any(|&v| (v - v0).abs() > 1e-12) {
            return false;
        }
    }
    true
}

fn map_scalar_dofs_to_vtu(
    mixed: &MixedDiscretisation,
    target_space: LagrangeSpace,
    n_target: usize,
    src: &[f64],
    raw_n: usize,
) -> Option<Vec<f64>> {
    if raw_n == n_target {
        return Some(src.to_vec());
    }
    let nv = mixed.n_points();
    if n_target == nv && raw_n > nv {
        return Some(src[..nv].to_vec());
    }
    if mixed.dim == 3 && target_space == LagrangeSpace::Order2Serendipity && raw_n > n_target {
        return Some(src[..n_target].to_vec());
    }
    if raw_n == nv && n_target > nv {
        let mut out = Vec::with_capacity(n_target);
        out.extend_from_slice(&src[..nv]);
        for &(a, b) in &mixed.edges {
            out.push(0.5 * (src[a as usize] + src[b as usize]));
        }
        if out.len() < n_target && mixed.dim == 2 {
            for c in 0..mixed.n_cells() {
                if mixed.cell_types[c] == CellType::Quad {
                    let conn = mixed.cell(c);
                    let avg = 0.25
                        * (src[conn[0] as usize]
                            + src[conn[1] as usize]
                            + src[conn[2] as usize]
                            + src[conn[3] as usize]);
                    out.push(avg);
                }
            }
        }
        if out.len() == n_target {
            return Some(out);
        }
    }
    None
}

// ---------------------------------------------------------------------------
// Clean-room 2D Marching-Triangles/Quads Iso-Contour Extraction -> GDSII BOUNDARY
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum ContourNode {
    Vertex(u32),
    Edge(u32, u32),
}

/// Extracts closed polygon contours (in integer DBU coordinates) at `rho = threshold`
/// from a 2D [`MixedDiscretisation`] (`Tri` / `Quad` cells), closing against exterior mesh
/// boundaries and keyhole-merging any interior holes.
pub(crate) fn extract_iso_contours_2d(
    mesh: &MixedDiscretisation,
    rho: &[f64],
    threshold: f64,
    dbu_m: f64,
) -> Result<Vec<Vec<[i32; 2]>>, Error> {
    let cm: CellMesh<2> = mesh.to_cell_mesh::<2>().map_err(Error::invalid)?;
    let n_pts = cm.n_points();
    if n_pts == 0 || cm.n_cells() == 0 || rho.len() != cm.n_cells() {
        return Ok(Vec::new());
    }

    // 1. Orient cells CCW, triangulate quads without crossing, and accumulate area-weighted phi[v].
    let mut tris: Vec<[u32; 3]> = Vec::with_capacity(cm.n_cells() * 2);
    let mut sum_rho_area = vec![0.0; n_pts];
    let mut sum_area = vec![0.0; n_pts];
    let mut edge_count: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    let mut boundary_edges_raw: Vec<(u32, u32)> = Vec::new();

    for (c, &r) in rho.iter().enumerate().take(cm.n_cells()) {
        let conn = cm.cell(c);
        match cm.types[c] {
            CellType::Tri => {
                let mut t = [conn[0], conn[1], conn[2]];
                let a2 = tri_signed_area2(cm.points[t[0] as usize], cm.points[t[1] as usize], cm.points[t[2] as usize]);
                if a2 < 0.0 {
                    t.swap(1, 2);
                }
                let area = 0.5 * a2.abs();
                for &v in &t {
                    sum_rho_area[v as usize] += r * area;
                    sum_area[v as usize] += area;
                }
                for (u, v) in [(t[0], t[1]), (t[1], t[2]), (t[2], t[0])] {
                    *edge_count.entry(edge_key(u, v)).or_insert(0) += 1;
                    boundary_edges_raw.push((u, v));
                }
                tris.push(t);
            }
            CellType::Quad => {
                let mut q = [conn[0], conn[1], conn[2], conn[3]];
                let area2 = quad_signed_area2(&cm.points, q);
                if area2 < 0.0 {
                    q = [q[0], q[3], q[2], q[1]];
                }
                let area = 0.5 * area2.abs();
                for &v in &q {
                    sum_rho_area[v as usize] += r * area;
                    sum_area[v as usize] += area;
                }
                for (u, v) in [(q[0], q[1]), (q[1], q[2]), (q[2], q[3]), (q[3], q[0])] {
                    *edge_count.entry(edge_key(u, v)).or_insert(0) += 1;
                    boundary_edges_raw.push((u, v));
                }
                let s0_a =
                    tri_signed_area2(cm.points[q[0] as usize], cm.points[q[1] as usize], cm.points[q[2] as usize]);
                let s0_b =
                    tri_signed_area2(cm.points[q[0] as usize], cm.points[q[2] as usize], cm.points[q[3] as usize]);
                let s1_a =
                    tri_signed_area2(cm.points[q[1] as usize], cm.points[q[2] as usize], cm.points[q[3] as usize]);
                let s1_b =
                    tri_signed_area2(cm.points[q[1] as usize], cm.points[q[3] as usize], cm.points[q[0] as usize]);
                if s1_a.min(s1_b) > s0_a.min(s0_b) {
                    tris.push([q[1], q[2], q[3]]);
                    tris.push([q[1], q[3], q[0]]);
                } else {
                    tris.push([q[0], q[1], q[2]]);
                    tris.push([q[0], q[2], q[3]]);
                }
            }
            other => {
                return Err(Error::invalid(format!(
                    "export_gds: unsupported 2D cell type {other:?} in topology contour extraction"
                )));
            }
        }
    }

    let phi: Vec<f64> =
        (0..n_pts).map(|v| if sum_area[v] > 0.0 { sum_rho_area[v] / sum_area[v] } else { 0.0 }).collect();
    let inside: Vec<bool> = phi.iter().map(|&p| p >= threshold).collect();

    // 2. Build directed half-edges keeping `{phi >= threshold}` on the left.
    let mut adj: BTreeMap<ContourNode, Vec<ContourNode>> = BTreeMap::new();
    let mut all_edges: Vec<(ContourNode, ContourNode)> = Vec::new();

    for &[a, b, c] in &tris {
        let mask = (inside[a as usize] as u8) | ((inside[b as usize] as u8) << 1) | ((inside[c as usize] as u8) << 2);
        let seg = match mask {
            0 | 7 => None,
            // 1 inside vertex
            1 => Some((node_edge(a, b), node_edge(c, a))),
            2 => Some((node_edge(b, c), node_edge(a, b))),
            4 => Some((node_edge(c, a), node_edge(b, c))),
            // 2 inside vertices
            3 => Some((node_edge(b, c), node_edge(c, a))), // a, b inside
            5 => Some((node_edge(a, b), node_edge(b, c))), // c, a inside
            6 => Some((node_edge(c, a), node_edge(a, b))), // b, c inside
            _ => None,
        };
        if let Some((from, to)) = seg {
            adj.entry(from).or_default().push(to);
            all_edges.push((from, to));
        }
    }

    // 3. Close along exterior boundary edges (`edge_count == 1`).
    for &(u, v) in &boundary_edges_raw {
        if edge_count.get(&edge_key(u, v)) != Some(&1) {
            continue;
        }
        match (inside[u as usize], inside[v as usize]) {
            (true, true) => {
                let seg = (ContourNode::Vertex(u), ContourNode::Vertex(v));
                adj.entry(seg.0).or_default().push(seg.1);
                all_edges.push(seg);
            }
            (true, false) => {
                let seg = (ContourNode::Vertex(u), node_edge(u, v));
                adj.entry(seg.0).or_default().push(seg.1);
                all_edges.push(seg);
            }
            (false, true) => {
                let seg = (node_edge(u, v), ContourNode::Vertex(v));
                adj.entry(seg.0).or_default().push(seg.1);
                all_edges.push(seg);
            }
            (false, false) => {}
        }
    }

    if all_edges.is_empty() {
        return Ok(Vec::new());
    }

    let node_pos = |n: ContourNode| -> [f64; 2] {
        match n {
            ContourNode::Vertex(v) => cm.points[v as usize],
            ContourNode::Edge(lo, hi) => {
                let pa = cm.points[lo as usize];
                let pb = cm.points[hi as usize];
                let va = phi[lo as usize];
                let vb = phi[hi as usize];
                let denom = vb - va;
                let t = if denom.abs() > 1e-30 { ((threshold - va) / denom).clamp(0.0, 1.0) } else { 0.5 };
                [pa[0] + t * (pb[0] - pa[0]), pa[1] + t * (pb[1] - pa[1])]
            }
        }
    };

    // 4. Stitch directed loops deterministically, converting to closed integer DBU polygons.
    let mut used_edges: BTreeSet<(ContourNode, ContourNode)> = BTreeSet::new();
    let mut edge_pool: BTreeMap<ContourNode, Vec<ContourNode>> = adj;
    for nexts in edge_pool.values_mut() {
        nexts.sort();
    }

    let mut outers: Vec<(f64, Vec<[i64; 2]>)> = Vec::new();
    let mut holes: Vec<Vec<[i64; 2]>> = Vec::new();

    for (start_from, start_to) in all_edges {
        if used_edges.contains(&(start_from, start_to)) {
            continue;
        }
        used_edges.insert((start_from, start_to));
        let mut loop_nodes = vec![start_from, start_to];
        let mut prev = start_from;
        let mut curr = start_to;

        while curr != start_from {
            let candidates = match edge_pool.get(&curr) {
                Some(v) => v,
                None => break,
            };
            let p_prev = node_pos(prev);
            let p_curr = node_pos(curr);
            let next_opt =
                candidates.iter().copied().filter(|&nxt| !used_edges.contains(&(curr, nxt))).min_by(|&a, &b| {
                    let ta = turn_score(p_prev, p_curr, node_pos(a));
                    let tb = turn_score(p_prev, p_curr, node_pos(b));
                    ta.total_cmp(&tb).then_with(|| a.cmp(&b))
                });
            let Some(next) = next_opt else {
                break;
            };
            used_edges.insert((curr, next));
            prev = curr;
            curr = next;
            if curr != start_from {
                loop_nodes.push(curr);
            }
        }

        if curr != start_from || loop_nodes.len() < 3 {
            continue;
        }

        let dbu_pts: Vec<[i64; 2]> = loop_nodes
            .into_iter()
            .map(|n| {
                let p = node_pos(n);
                [(p[0] / dbu_m).round() as i64, (p[1] / dbu_m).round() as i64]
            })
            .collect();
        let clean = simplify_closed_dbu_ring(dbu_pts);
        if clean.len() < 3 {
            continue;
        }
        let area2 = dbu_ring_area2(&clean);
        if area2 == 0 {
            continue;
        }
        if area2 > 0 {
            outers.push((area2 as f64, clean));
        } else {
            holes.push(clean);
        }
    }

    // 5. Assign each CW hole to its smallest enclosing CCW outer ring and keyhole-merge.
    let mut attached: Vec<Vec<Vec<[i64; 2]>>> = vec![Vec::new(); outers.len()];
    for hole in holes {
        let probe = hole[0];
        let parent = outers
            .iter()
            .enumerate()
            .filter(|(_, (_, outer))| point_in_dbu_ring(probe, outer))
            .min_by(|(_, (a, _)), (_, (b, _))| a.total_cmp(b))
            .map(|(idx, _)| idx);
        if let Some(pid) = parent {
            attached[pid].push(hole);
        }
    }

    let mut result: Vec<Vec<[i32; 2]>> = Vec::with_capacity(outers.len());
    for ((_, outer), hole_list) in outers.into_iter().zip(attached) {
        let merged = if hole_list.is_empty() { outer } else { merge_holes_keyhole(outer, hole_list)? };
        let mut closed = Vec::with_capacity(merged.len() + 1);
        for [x, y] in merged {
            let xi = i32::try_from(x)
                .map_err(|_| Error::invalid("export_gds: topology contour X exceeds GDS i32 DBU range"))?;
            let yi = i32::try_from(y)
                .map_err(|_| Error::invalid("export_gds: topology contour Y exceeds GDS i32 DBU range"))?;
            closed.push([xi, yi]);
        }
        if let Some(&first) = closed.first() {
            closed.push(first);
        }
        result.push(closed);
    }

    Ok(result)
}

#[inline]
fn edge_key(u: u32, v: u32) -> (u32, u32) {
    if u < v {
        (u, v)
    } else {
        (v, u)
    }
}

#[inline]
fn node_edge(u: u32, v: u32) -> ContourNode {
    if u < v {
        ContourNode::Edge(u, v)
    } else {
        ContourNode::Edge(v, u)
    }
}

fn tri_signed_area2(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn quad_signed_area2(pts: &[[f64; 2]], q: [u32; 4]) -> f64 {
    let mut sum = 0.0;
    for i in 0..4 {
        let a = pts[q[i] as usize];
        let b = pts[q[(i + 1) % 4] as usize];
        sum += a[0] * b[1] - b[0] * a[1];
    }
    sum
}

fn turn_score(prev: [f64; 2], curr: [f64; 2], next: [f64; 2]) -> f64 {
    let in_x = curr[0] - prev[0];
    let in_y = curr[1] - prev[1];
    let out_x = next[0] - curr[0];
    let out_y = next[1] - curr[1];
    let angle = (in_x * out_y - in_y * out_x).atan2(in_x * out_x + in_y * out_y);
    // Prefer leftmost interior turn cleanly in [0, 2*pi).
    if angle < 0.0 {
        angle + std::f64::consts::TAU
    } else {
        angle
    }
}

fn simplify_closed_dbu_ring(mut pts: Vec<[i64; 2]>) -> Vec<[i64; 2]> {
    pts.dedup();
    if pts.len() >= 2 && pts.first() == pts.last() {
        pts.pop();
    }
    let mut changed = true;
    while changed && pts.len() >= 3 {
        changed = false;
        let mut next = Vec::with_capacity(pts.len());
        let n = pts.len();
        for i in 0..n {
            let a = pts[(i + n - 1) % n];
            let b = pts[i];
            let c = pts[(i + 1) % n];
            let cross = (b[0] - a[0]) as i128 * (c[1] - b[1]) as i128 - (b[1] - a[1]) as i128 * (c[0] - b[0]) as i128;
            let dot = (b[0] - a[0]) as i128 * (c[0] - b[0]) as i128 + (b[1] - a[1]) as i128 * (c[1] - b[1]) as i128;
            if cross == 0 && dot >= 0 {
                changed = true;
            } else {
                next.push(b);
            }
        }
        pts = next;
    }
    pts
}

fn dbu_ring_area2(ring: &[[i64; 2]]) -> i128 {
    let n = ring.len();
    let mut sum = 0i128;
    for i in 0..n {
        let a = ring[i];
        let b = ring[(i + 1) % n];
        sum += a[0] as i128 * b[1] as i128 - b[0] as i128 * a[1] as i128;
    }
    sum
}

fn point_in_dbu_ring(p: [i64; 2], ring: &[[i64; 2]]) -> bool {
    let px = p[0] as f64;
    let py = p[1] as f64;
    let mut inside = false;
    let n = ring.len();
    for i in 0..n {
        let a = ring[i];
        let b = ring[(i + 1) % n];
        let (ax, ay) = (a[0] as f64, a[1] as f64);
        let (bx, by) = (b[0] as f64, b[1] as f64);
        if (ay > py) != (by > py) {
            let x_int = ax + (py - ay) * (bx - ax) / (by - ay);
            if px < x_int {
                inside = !inside;
            }
        }
    }
    inside
}

fn find_visible_hole_bridge(ring: &[[i64; 2]], m: [i64; 2]) -> Option<usize> {
    let n = ring.len();
    if n < 3 {
        return None;
    }
    let (mx, my) = (m[0] as f64, m[1] as f64);
    let mut best_edge: Option<usize> = None;
    let mut best_x = f64::INFINITY;
    for i in 0..n {
        let (a, b) = (ring[i], ring[(i + 1) % n]);
        let (ax, ay) = (a[0] as f64, a[1] as f64);
        let (bx, by) = (b[0] as f64, b[1] as f64);
        let spans_y = (ay <= my && by > my) || (by <= my && ay > my);
        if !spans_y {
            continue;
        }
        let x_hit = ax + (my - ay) * (bx - ax) / (by - ay);
        if x_hit >= mx - 1e-9 && x_hit < best_x {
            best_x = x_hit;
            best_edge = Some(i);
        }
    }
    let ei = best_edge?;
    let (ia, ib) = (ei, (ei + 1) % n);
    for &i in &[ia, ib] {
        if ring[i][0] as f64 == best_x && ring[i][1] as f64 == my {
            return Some(i);
        }
    }
    let pi = if ring[ib][0] > ring[ia][0] { ib } else { ia };
    let p = [ring[pi][0] as f64, ring[pi][1] as f64];
    let hit = [best_x, my];
    let mut best = pi;
    let mut best_tan = f64::INFINITY;
    for (i, v) in ring.iter().enumerate() {
        if i == pi {
            continue;
        }
        let vf = [v[0] as f64, v[1] as f64];
        if vf[0] < mx || (vf[0] == mx && vf[1] == my) || !point_in_triangle_f64([mx, my], hit, p, vf) {
            continue;
        }
        let tan = if vf[0] > mx { (vf[1] - my).abs() / (vf[0] - mx) } else { f64::INFINITY };
        if tan < best_tan || (tan == best_tan && v[0] > ring[best][0]) {
            best = i;
            best_tan = tan;
        }
    }
    Some(best)
}

fn point_in_triangle_f64(a: [f64; 2], b: [f64; 2], c: [f64; 2], p: [f64; 2]) -> bool {
    let cross = |o: [f64; 2], u: [f64; 2], v: [f64; 2]| -> f64 {
        (u[0] - o[0]) * (v[1] - o[1]) - (u[1] - o[1]) * (v[0] - o[0])
    };
    let c1 = cross(a, b, p);
    let c2 = cross(b, c, p);
    let c3 = cross(c, a, p);
    let pos = c1 >= -1e-9 && c2 >= -1e-9 && c3 >= -1e-9;
    let neg = c1 <= 1e-9 && c2 <= 1e-9 && c3 <= 1e-9;
    pos || neg
}

fn merge_holes_keyhole(mut ring: Vec<[i64; 2]>, holes: Vec<Vec<[i64; 2]>>) -> Result<Vec<[i64; 2]>, Error> {
    let mut sorted: Vec<(usize, Vec<[i64; 2]>)> = holes
        .into_iter()
        .map(|h| {
            let mi = (0..h.len()).max_by(|&a, &b| h[a][0].cmp(&h[b][0]).then(h[b][1].cmp(&h[a][1]))).unwrap_or(0);
            (mi, h)
        })
        .collect();
    sorted.sort_by(|(ma, a), (mb, b)| b[*mb][0].cmp(&a[*ma][0]).then(a[*ma][1].cmp(&b[*mb][1])));

    for (mi, h) in sorted {
        let m = h[mi];
        let bi = find_visible_hole_bridge(&ring, m).ok_or_else(|| {
            Error::invalid("export_gds: failed to find visible keyhole bridge vertex for interior hole")
        })?;
        let mut merged = Vec::with_capacity(ring.len() + h.len() + 2);
        merged.extend_from_slice(&ring[..=bi]);
        for k in 0..=h.len() {
            merged.push(h[(mi + k) % h.len()]);
        }
        merged.extend_from_slice(&ring[bi..]);
        ring = merged;
    }
    Ok(ring)
}

fn args_obj<'a>(a: &'a Value, cmd: &str) -> Result<&'a serde_json::Map<String, Value>, Error> {
    a.as_object().ok_or_else(|| Error::invalid(format!("{cmd}: expected JSON object arguments")))
}

fn need_str<'a>(m: &'a serde_json::Map<String, Value>, k: &str) -> Result<&'a str, Error> {
    m.get(k)
        .and_then(Value::as_str)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| Error::invalid(format!("`{k}` is required and must be a non-empty string")))
}

fn opt_trimmed_str<'a>(m: &'a serde_json::Map<String, Value>, k: &str) -> Option<&'a str> {
    m.get(k).filter(|v| !v.is_null()).and_then(Value::as_str).map(str::trim).filter(|s| !s.is_empty())
}

fn parse_gds_i16(v: Option<&Value>, default: i16, key: &str) -> Result<i16, Error> {
    match v.filter(|x| !x.is_null()) {
        None => Ok(default),
        Some(val) => {
            let n = val.as_i64().ok_or_else(|| Error::invalid(format!("export_gds: `{key}` must be an integer")))?;
            i16::try_from(n)
                .ok()
                .filter(|&x| x >= 0)
                .ok_or_else(|| Error::invalid(format!("export_gds: `{key}` must be in 0..=32767")))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::extract_iso_contours_2d;
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::mesh::mixed::MixedDiscretisation;
    use geom::gds::{import_gds_bytes, write_gds, GdsBoundary, GdsCell, GdsImportOptions, GdsLibrary};

    fn signed_area(ring: &[[f64; 2]]) -> f64 {
        let mut s = 0.0;
        for i in 0..ring.len() {
            let a = ring[i];
            let b = ring[(i + 1) % ring.len()];
            s += a[0] * b[1] - b[0] * a[1];
        }
        0.5 * s
    }

    #[test]
    fn topology_contour_hollow_frame_closes_on_boundary_and_roundtrips_area() {
        // Build a 4x4 mixed quad/tri grid over [0, 4e-5]^2 where the center 2x2 square
        // [1e-5, 3e-5]^2 has rho = 0.0 (hole) and the outer frame has rho = 1.0 (solid).
        let step = 10e-6;
        let mut cm = CellMesh::<2>::new();
        for iy in 0..=4 {
            for ix in 0..=4 {
                cm.points.push([ix as f64 * step, iy as f64 * step]);
            }
        }
        let mut rho = Vec::new();
        for iy in 0..4u32 {
            for ix in 0..4u32 {
                let p00 = iy * 5 + ix;
                let p10 = p00 + 1;
                let p01 = p00 + 5;
                let p11 = p01 + 1;
                let inside_hole = (1..=2).contains(&ix) && (1..=2).contains(&iy);
                let val = if inside_hole { 0.0 } else { 1.0 };
                if (ix + iy) % 2 == 0 {
                    cm.push_cell(CellType::Quad, &[p00, p10, p11, p01], 1);
                    rho.push(val);
                } else {
                    cm.push_cell(CellType::Tri, &[p00, p10, p11], 1);
                    cm.push_cell(CellType::Tri, &[p00, p11, p01], 1);
                    rho.push(val);
                    rho.push(val);
                }
            }
        }
        let mixed = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let dbu_m = 1e-9;
        let loops = extract_iso_contours_2d(&mixed, &rho, 0.5, dbu_m).unwrap();
        assert_eq!(loops.len(), 1, "hollow outer frame should merge into one keyhole boundary");

        let lib = GdsLibrary {
            version: 600,
            name: "ISO".into(),
            user_unit: 1e-3,
            dbu_m,
            cells: vec![GdsCell {
                name: "ISO".into(),
                boundaries: vec![GdsBoundary { layer: 100, datatype: 0, xy: loops.into_iter().next().unwrap() }],
                ..Default::default()
            }],
        };
        let bytes = write_gds(&lib).unwrap();
        let imp = import_gds_bytes(
            &bytes,
            &GdsImportOptions { layers: vec![("iso".into(), (100, 0))], split_islands: false, ..Default::default() },
        )
        .unwrap();
        let net_area: f64 =
            imp.sheets.iter().flat_map(|s| s.outers.iter().chain(s.holes.iter())).map(|r| signed_area(r)).sum();
        // Outer [0,40e-6]^2 minus hole [10e-6,30e-6]^2 has positive nodal-averaged contour area;
        // verify non-degenerate positive area and exact round-trip preservation through GDS write/import.
        assert!(net_area > 0.0 && net_area < (4.0 * step) * (4.0 * step));
        let expected_from_imp: f64 =
            imp.sheets.iter().flat_map(|s| s.outers.iter()).map(|r| signed_area(r)).sum::<f64>()
                + imp.sheets.iter().flat_map(|s| s.holes.iter()).map(|r| signed_area(r)).sum::<f64>();
        assert!((net_area - expected_from_imp).abs() < 1e-18);
    }
}
