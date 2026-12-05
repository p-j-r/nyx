// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Thin translator between `nyx-engine` / `nyx-physics` types and `nyx-storage` POD DTOs (ADR 62, 102).
use crate::project::Project;
use crate::provenance::{resolved_nyx_factor_threads, resolved_nyx_threads, MaterialProvenance};
use crate::validated::Check;
use femcore::mesh::SimplexMesh;
use nyx_physics::{CellField, Field, NumericalErrorBudget, Scalar, Solution, SolveResult, SolverDiagnostics};
use nyx_storage::*;
pub use nyx_storage::{cell_order_text, link_name, FieldStorageLayout, PackedComponentMeta, ReadBudgetConfig};
use std::collections::BTreeMap;
use std::path::Path;

type Checks = BTreeMap<String, Check>;
type Mats = BTreeMap<String, MaterialProvenance>;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum H5Mode {
    Serial,
    Parallel,
}
pub fn mode_available(m: H5Mode) -> bool {
    m == H5Mode::Serial
}
const NO_PARALLEL: &str = "parallel HDF5 (MPI-IO) is not available in this build: pure-Rust `hdf5-pure` has no MPI-IO driver (`phdf5` is a zero-C stub without MPI); use the serial output";
pub fn start_runtime(m: H5Mode) -> Result<(usize, usize), String> {
    if m == H5Mode::Serial {
        Ok((0, 1))
    } else {
        Err(NO_PARALLEL.into())
    }
}

#[derive(Clone, Debug, PartialEq)]
pub struct PhysicsSummary {
    pub physics: String,
    pub study: String,
    pub order: u8,
    pub dim: u8,
    pub dofs: usize,
    pub seconds: f64,
    pub solutions: usize,
    pub scalars: Vec<(String, Scalar)>,
    pub diagnostics: Option<SolverDiagnostics>,
    pub error_budget: Option<NumericalErrorBudget>,
}
#[derive(Clone, Debug, PartialEq)]
pub struct ResultsFileInfo {
    pub project: String,
    pub dim: usize,
    pub points: usize,
    pub cells: usize,
    pub results: Vec<(String, PhysicsSummary)>,
    pub materials: Mats,
}
pub struct Stored {
    pub mesh: SimplexMesh,
    pub meshes: BTreeMap<String, SimplexMesh>,
    pub project: String,
    pub results: Vec<(String, SolveResult)>,
    pub fields_saved: bool,
    pub validated_checks: Checks,
    pub materials: Mats,
}

fn s_err<E: std::fmt::Display>(e: E) -> String {
    e.to_string()
}
fn opt_json<T: serde::de::DeserializeOwned>(b: &Option<Vec<u8>>) -> Result<Option<T>, String> {
    b.as_ref().map(|x| serde_json::from_slice::<Option<T>>(x).map_err(s_err)).transpose().map(Option::flatten)
}
fn json_map<T: serde::de::DeserializeOwned>(b: &[u8]) -> Result<BTreeMap<String, T>, String> {
    if b.is_empty() {
        Ok(BTreeMap::new())
    } else {
        serde_json::from_slice(b).map_err(s_err)
    }
}
fn sc_to((k, v): &(String, Scalar)) -> (String, ScalarRecord) {
    (
        k.clone(),
        match v {
            Scalar::Num(x) => ScalarRecord::Num(*x),
            Scalar::Text(t) => ScalarRecord::Text(t.clone()),
        },
    )
}
fn sc_from((k, v): (String, ScalarRecord)) -> (String, Scalar) {
    (
        k,
        match v {
            ScalarRecord::Num(x) => Scalar::Num(x),
            ScalarRecord::Text(t) => Scalar::Text(t),
        },
    )
}

fn mesh_to_pod(m: &SimplexMesh, save: bool) -> MeshData {
    if !save {
        return MeshData { space_dimension: m.dim as i64, element_degree: 1, ..Default::default() };
    }
    let c = m.edge_node_list();
    let (ep, ept) = (c.iter().map(|e| e.0).collect(), c.iter().map(|e| e.1).collect());
    MeshData {
        cell_topology: if m.dim == 2 { "Triangle" } else { "Tetrahedron" }.into(),
        element_family: "Lagrange".into(),
        element_degree: 1,
        space_dimension: m.dim as i64,
        cell_labels: m.cell_labels.clone(),
        cells_shape: [m.n_cells(), m.dim + 1],
        cells: m.cells.clone(),
        facet_labels: m.facet_labels.clone(),
        facets_shape: [m.facets.len() / m.dim.max(1), m.dim],
        facets: m.facets.clone(),
        points_shape: [m.n_points(), m.dim],
        points: m.points.clone(),
        edge_node_pairs: ep,
        edge_node_points: ept,
        qp_edge_pairs: m.qp_edge_list().to_vec(),
    }
}

fn pod_to_simplex_mesh(d: &MeshData) -> SimplexMesh {
    let mut mesh = SimplexMesh::new(
        d.space_dimension as usize,
        d.points.clone(),
        d.cells.clone(),
        d.cell_labels.clone(),
        d.facets.clone(),
        d.facet_labels.clone(),
    );
    if !d.edge_node_pairs.is_empty() {
        mesh.set_edge_nodes(
            &d.edge_node_pairs.iter().copied().zip(d.edge_node_points.iter().copied()).collect::<Vec<_>>(),
        );
    }
    if !d.qp_edge_pairs.is_empty() {
        mesh.set_qp_edges(&d.qp_edge_pairs);
    }
    mesh
}

pub fn write_results(p: &Path, pr: &Project, m: &SimplexMesh, r: &[(String, &SolveResult)]) -> Result<(), String> {
    write_results_with_full_provenance(p, pr, m, r, FieldStorageLayout::L2ShuffleLzfPacked, true, None, None)
}
pub fn write_results_mode(
    p: &Path,
    md: H5Mode,
    pr: &Project,
    m: &SimplexMesh,
    r: &[(String, &SolveResult)],
) -> Result<bool, String> {
    write_results_mode_with_full_provenance(p, md, pr, m, r, None, None)
}
pub fn write_results_mode_with_provenance(
    p: &Path,
    md: H5Mode,
    pr: &Project,
    m: &SimplexMesh,
    r: &[(String, &SolveResult)],
    ch: Option<&Checks>,
) -> Result<bool, String> {
    write_results_mode_with_full_provenance(p, md, pr, m, r, ch, None)
}
pub fn write_results_mode_with_full_provenance(
    p: &Path,
    md: H5Mode,
    pr: &Project,
    m: &SimplexMesh,
    r: &[(String, &SolveResult)],
    ch: Option<&Checks>,
    mt: Option<&Mats>,
) -> Result<bool, String> {
    let empty = BTreeMap::new();
    write_results_mode_with_physics_meshes(p, md, pr, m, &empty, r, ch, mt)
}
#[allow(clippy::too_many_arguments)]
pub fn write_results_mode_with_physics_meshes(
    p: &Path,
    md: H5Mode,
    pr: &Project,
    m: &SimplexMesh,
    own_meshes: &BTreeMap<String, &SimplexMesh>,
    r: &[(String, &SolveResult)],
    ch: Option<&Checks>,
    mt: Option<&Mats>,
) -> Result<bool, String> {
    if md == H5Mode::Parallel {
        return Err(NO_PARALLEL.into());
    }
    write_results_with_physics_meshes(p, pr, m, own_meshes, r, FieldStorageLayout::L2ShuffleLzfPacked, true, ch, mt)
        .map(|()| true)
}
pub fn write_results_with_layout(
    p: &Path,
    pr: &Project,
    m: &SimplexMesh,
    r: &[(String, &SolveResult)],
    l: FieldStorageLayout,
) -> Result<(), String> {
    write_results_with_full_provenance(p, pr, m, r, l, true, None, None)
}
pub fn write_results_with_options(
    p: &Path,
    pr: &Project,
    m: &SimplexMesh,
    r: &[(String, &SolveResult)],
    l: FieldStorageLayout,
    sf: bool,
) -> Result<(), String> {
    write_results_with_full_provenance(p, pr, m, r, l, sf, None, None)
}
pub fn write_results_with_provenance(
    p: &Path,
    pr: &Project,
    m: &SimplexMesh,
    r: &[(String, &SolveResult)],
    l: FieldStorageLayout,
    sf: bool,
    ch: Option<&Checks>,
) -> Result<(), String> {
    write_results_with_full_provenance(p, pr, m, r, l, sf, ch, None)
}

#[allow(clippy::too_many_arguments)]
pub fn write_results_with_full_provenance(
    path: &Path,
    project: &Project,
    mesh: &SimplexMesh,
    results: &[(String, &SolveResult)],
    layout: FieldStorageLayout,
    save_fields: bool,
    checks: Option<&Checks>,
    materials: Option<&Mats>,
) -> Result<(), String> {
    let empty = BTreeMap::new();
    write_results_with_physics_meshes(path, project, mesh, &empty, results, layout, save_fields, checks, materials)
}

#[allow(clippy::too_many_arguments)]
pub fn write_results_with_physics_meshes(
    path: &Path,
    project: &Project,
    mesh: &SimplexMesh,
    own_meshes: &BTreeMap<String, &SimplexMesh>,
    results: &[(String, &SolveResult)],
    layout: FieldStorageLayout,
    save_fields: bool,
    checks: Option<&Checks>,
    materials: Option<&Mats>,
) -> Result<(), String> {
    let owned;
    let mats = match materials {
        Some(m) => m,
        None => {
            owned = crate::provenance::resolve_materials_for_project(project, None);
            &owned
        }
    };
    let rec_results = results
        .iter()
        .map(|(code, r)| {
            let phys_mesh = own_meshes.get(code).copied().unwrap_or(mesh);
            let pnc = phys_mesh.n_cells();
            let ord = r.field_sample_order();
            let (dof_points, dof_cells, cell_nloc) = if !save_fields {
                (Vec::new(), Vec::new(), 0)
            } else {
                let (nloc, mut conn, mut dofs) =
                    (phys_mesh.nloc(ord), Vec::with_capacity(pnc * phys_mesh.nloc(ord)), Vec::new());
                for c in 0..pnc {
                    phys_mesh.cell_dofs(c, ord, &mut dofs);
                    conn.extend(dofs.iter().take(nloc).map(|&i| i as u32));
                }
                (phys_mesh.dof_coordinates(ord), conn, nloc)
            };
            let solutions = r
                .solutions
                .iter()
                .map(|s| {
                    let fields = s
                        .fields
                        .iter()
                        .map(|f| {
                            FieldRecord::new(f.name.clone(), f.unit.clone(), f.components.clone(), f.values.clone())
                                .with_sample_order(f.sample_order)
                        })
                        .collect();
                    let cell_fields = s
                        .cell_fields
                        .iter()
                        .map(|f| {
                            CellFieldRecord::new(f.name.clone(), f.unit.clone(), f.nloc, f.re.clone(), f.im.clone())
                                .with_sample_order(f.sample_order)
                        })
                        .collect();
                    SolutionRecord {
                        label: s.label.clone(),
                        value: s.value,
                        eigenvalue: s.eigenvalue,
                        fields,
                        cell_fields,
                    }
                })
                .collect();
            let (scalars, diag, eb) = (
                r.scalars.iter().map(sc_to).collect(),
                serde_json::to_vec(&r.diagnostics).map_err(s_err)?,
                serde_json::to_vec(&r.error_budget).map_err(s_err)?,
            );
            let ms_json =
                (!r.mode_scalars.is_empty()).then(|| serde_json::to_vec(&r.mode_scalars).map_err(s_err)).transpose()?;
            Ok((
                code.clone(),
                PhysicsResultRecord {
                    physics: r.physics.clone(),
                    study: r.study.clone(),
                    order: r.order,
                    dim: r.dim,
                    dofs: r.dofs,
                    seconds: r.seconds,
                    scalars,
                    log: r.log.clone(),
                    diagnostics_json: Some(diag),
                    error_budget_json: Some(eb),
                    mode_scalars_json: ms_json,
                    field_sample_order: Some(ord as u8),
                    dof_points,
                    dof_cells,
                    cell_nloc,
                    mesh: save_fields.then(|| own_meshes.get(code).map(|pm| mesh_to_pod(pm, true))).flatten(),
                    solutions,
                },
            ))
        })
        .collect::<Result<Vec<_>, String>>()?;
    let provenance = ProvenanceRecord {
        writer: "serial".into(),
        processes: 1,
        nyx_version: env!("CARGO_PKG_VERSION").into(),
        git_commit: env!("NYX_BUILD_GIT_COMMIT").into(),
        rustc_version: env!("NYX_BUILD_RUSTC_VERSION").into(),
        nyx_threads: resolved_nyx_threads() as i64,
        nyx_factor_threads: resolved_nyx_factor_threads() as i64,
        validated_json: serde_json::to_vec(checks.unwrap_or(&BTreeMap::new())).map_err(s_err)?,
        materials_json: serde_json::to_vec(mats).map_err(s_err)?,
    };
    let rec = ResultsFileRecord {
        project_json: project.to_json(),
        mesh: mesh_to_pod(mesh, save_fields),
        mesh_dim: mesh.dim,
        mesh_points_count: mesh.n_points(),
        mesh_cells_count: mesh.n_cells(),
        fields_saved: save_fields,
        provenance,
        results: rec_results,
    };
    nyx_storage::write_results_v4(path, &rec, layout).map_err(s_err)
}

pub fn read_results_summary(path: &Path) -> Result<ResultsFileInfo, String> {
    let s = nyx_storage::read_results_v4_summary(path, ReadBudgetConfig::from_env()).map_err(s_err)?;
    let results = s
        .results
        .into_iter()
        .map(|(k, p)| {
            Ok((
                k,
                PhysicsSummary {
                    physics: p.physics,
                    study: p.study,
                    order: p.order,
                    dim: p.dim,
                    dofs: p.dofs,
                    seconds: p.seconds,
                    solutions: p.solutions,
                    scalars: p.scalars.into_iter().map(sc_from).collect(),
                    diagnostics: opt_json(&p.diagnostics_json)?,
                    error_budget: opt_json(&p.error_budget_json)?,
                },
            ))
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(ResultsFileInfo {
        project: s.project,
        dim: s.dim,
        points: s.points,
        cells: s.cells,
        results,
        materials: opt_json(&s.materials_json)?.unwrap_or_default(),
    })
}

pub fn read_results(path: &Path) -> Result<Stored, String> {
    read_results_with_budget(path, ReadBudgetConfig::from_env())
}
pub fn read_results_with_budget(path: &Path, budget: ReadBudgetConfig) -> Result<Stored, String> {
    let rec = nyx_storage::read_results_v4(path, budget).map_err(s_err)?;
    let mesh = pod_to_simplex_mesh(&rec.mesh);
    let mut meshes = BTreeMap::new();
    let results = rec
        .results
        .into_iter()
        .map(|(k, r)| {
            if let Some(pm) = &r.mesh {
                meshes.insert(k.clone(), pod_to_simplex_mesh(pm));
            }
            let solutions = r
                .solutions
                .into_iter()
                .map(|s| {
                    let fields = s
                        .fields
                        .into_iter()
                        .map(|f| Field {
                            name: f.name,
                            unit: f.unit,
                            components: f.components,
                            values: f.values,
                            sample_order: f.sample_order,
                        })
                        .collect();
                    let cell_fields = s
                        .cell_fields
                        .into_iter()
                        .map(|f| CellField {
                            name: f.name,
                            unit: f.unit,
                            nloc: f.nloc,
                            re: f.re,
                            im: f.im,
                            sample_order: f.sample_order,
                        })
                        .collect();
                    Solution { label: s.label, value: s.value, eigenvalue: s.eigenvalue, fields, cell_fields }
                })
                .collect();
            let mode_scalars = r
                .mode_scalars_json
                .as_deref()
                .filter(|b| !b.is_empty())
                .map(|b| serde_json::from_slice(b).map_err(s_err))
                .transpose()?
                .unwrap_or_default();
            Ok((
                k,
                SolveResult {
                    physics: r.physics,
                    study: r.study,
                    order: r.order,
                    dim: r.dim,
                    dofs: r.dofs,
                    seconds: r.seconds,
                    scalars: r.scalars.into_iter().map(sc_from).collect(),
                    log: r.log,
                    diagnostics: opt_json(&r.diagnostics_json)?,
                    error_budget: opt_json(&r.error_budget_json)?,
                    mode_scalars,
                    solutions,
                },
            ))
        })
        .collect::<Result<Vec<_>, String>>()?;
    Ok(Stored {
        mesh,
        meshes,
        project: rec.project_json,
        results,
        fields_saved: rec.fields_saved,
        validated_checks: json_map(&rec.provenance.validated_json)?,
        materials: json_map(&rec.provenance.materials_json)?,
    })
}

fn validate_xdmf_ref_part(label: &str, value: &str) -> Result<(), String> {
    if value.is_empty() {
        return Err(format!("xdmf: {label} cannot be empty"));
    }
    if value.bytes().any(|b| matches!(b, b':' | b'\n' | b'\r' | 0)) {
        return Err(format!("xdmf: {label} contains forbidden character (':', newline, or NUL)"));
    }
    Ok(())
}

pub fn write_xdmf(
    h5_path: &Path,
    mesh: &SimplexMesh,
    results: &[(String, &SolveResult)],
) -> Result<std::path::PathBuf, String> {
    write_xdmf_confined(h5_path, mesh, results, &[])
}

/// Like [`write_xdmf`], validating the derived `.xdmf` sidecar against `path_roots` when non-empty and delegating to `nyx-storage`.
pub(crate) fn write_xdmf_confined(
    h5_path: &Path,
    mesh: &SimplexMesh,
    results: &[(String, &SolveResult)],
    path_roots: &[std::path::PathBuf],
) -> Result<std::path::PathBuf, String> {
    let out_raw = h5_path.with_extension("xdmf");
    let out = if !path_roots.is_empty() {
        let out_str = out_raw.to_str().ok_or_else(|| "derived XDMF path is not valid UTF-8".to_string())?;
        crate::path_guard::check_path(path_roots, "write_xdmf", "path", out_str).map_err(|e| e.to_string())?
    } else {
        if let Ok(meta) = std::fs::symlink_metadata(&out_raw) {
            if crate::path_guard::is_reparse_or_symlink(&meta) {
                return Err(format!("{}: refusing to write XDMF through a symbolic link", out_raw.display()));
            }
        }
        out_raw
    };
    let h5name = h5_path.file_name().and_then(|n| n.to_str()).ok_or("bad file name")?.to_string();
    validate_xdmf_ref_part("h5_filename", &h5name)?;
    for (code, r) in results {
        validate_xdmf_ref_part("physics", code)?;
        for s in &r.solutions {
            for f in &s.fields {
                validate_xdmf_ref_part("field", &f.name)?;
            }
        }
    }
    let checked_h5 = out.with_file_name(&h5name);
    let grids: Vec<XdmfPhysicsGrid> = results
        .iter()
        .map(|(code, r)| {
            let ord = r.field_sample_order();
            let solutions = r
                .solutions
                .iter()
                .map(|s| {
                    let fields = s
                        .fields
                        .iter()
                        .map(|f| XdmfFieldRef { name: f.name.clone(), components: f.components.clone() })
                        .collect();
                    XdmfSolutionGrid { value: s.value, fields }
                })
                .collect();
            XdmfPhysicsGrid {
                code: code.clone(),
                study: r.study.clone(),
                dim: mesh.dim,
                order: ord,
                n_cells: mesh.n_cells(),
                n_dofs: mesh.n_dofs(ord),
                cell_nloc: mesh.nloc(ord),
                solutions,
            }
        })
        .collect();
    nyx_storage::write_results_xdmf(
        &checked_h5,
        mesh.has_curved(),
        mesh.n_points(),
        mesh.n_cells(),
        mesh.dim,
        &grids,
        XdmfTarget::NyxOnly,
    )
    .map_err(s_err)
}
pub fn file_bytes(path: &Path) -> u64 {
    std::fs::metadata(path).map(|m| m.len()).unwrap_or(0)
}
