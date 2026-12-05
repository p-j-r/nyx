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
fn sc_to_view((k, v): &(String, Scalar)) -> (&str, ScalarView<'_>) {
    (
        k.as_str(),
        match v {
            Scalar::Num(x) => ScalarView::Num(*x),
            Scalar::Text(t) => ScalarView::Text(t.as_str()),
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

struct CurvedEdges {
    pairs: Vec<[u32; 2]>,
    points: Vec<[f64; 3]>,
    qp_pairs: Vec<[u32; 2]>,
}

fn curved_edges_for_mesh(m: &SimplexMesh, save: bool) -> CurvedEdges {
    if !save {
        return CurvedEdges { pairs: Vec::new(), points: Vec::new(), qp_pairs: Vec::new() };
    }
    let (pairs, points) = if m.has_curved() {
        let c = m.edge_node_list();
        (c.iter().map(|e| e.0).collect(), c.iter().map(|e| e.1).collect())
    } else {
        (Vec::new(), Vec::new())
    };
    CurvedEdges { pairs, points, qp_pairs: m.qp_edge_list() }
}

fn mesh_to_view<'a>(m: &'a SimplexMesh, save: bool, curved: &'a CurvedEdges) -> MeshView<'a> {
    if !save {
        return MeshView {
            cell_topology: "",
            element_family: "",
            element_degree: 1,
            space_dimension: m.dim as i64,
            cell_labels: &[],
            cells_shape: [0, 0],
            cells: &[],
            facet_labels: &[],
            facets_shape: [0, 0],
            facets: &[],
            points_shape: [0, 0],
            points: &[],
            edge_node_pairs: &[],
            edge_node_points: &[],
            qp_edge_pairs: &[],
        };
    }
    MeshView {
        cell_topology: if m.dim == 2 { "Triangle" } else { "Tetrahedron" },
        element_family: "Lagrange",
        element_degree: 1,
        space_dimension: m.dim as i64,
        cell_labels: &m.cell_labels,
        cells_shape: [m.n_cells(), m.dim + 1],
        cells: &m.cells,
        facet_labels: &m.facet_labels,
        facets_shape: [m.facets.len() / m.dim.max(1), m.dim],
        facets: &m.facets,
        points_shape: [m.n_points(), m.dim],
        points: &m.points,
        edge_node_pairs: &curved.pairs,
        edge_node_points: &curved.points,
        qp_edge_pairs: &curved.qp_pairs,
    }
}

fn pod_to_simplex_mesh(d: MeshData) -> SimplexMesh {
    let mut mesh =
        SimplexMesh::new(d.space_dimension as usize, d.points, d.cells, d.cell_labels, d.facets, d.facet_labels);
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
    struct PreparedOwnedMesh<'a> {
        mesh: &'a SimplexMesh,
        curved: CurvedEdges,
    }
    struct PreparedPhysicsRef<'a> {
        diag: Vec<u8>,
        eb: Vec<u8>,
        ms_json: Option<Vec<u8>>,
        ext_json: Option<Vec<u8>>,
        ord: usize,
        dof_points: Vec<f64>,
        dof_cells: Vec<u32>,
        cell_nloc: usize,
        own: Option<PreparedOwnedMesh<'a>>,
    }
    let prepared: Vec<PreparedPhysicsRef<'_>> = results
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
            let diag = serde_json::to_vec(&r.diagnostics).map_err(s_err)?;
            let eb = serde_json::to_vec(&r.error_budget).map_err(s_err)?;
            let ms_json =
                (!r.mode_scalars.is_empty()).then(|| serde_json::to_vec(&r.mode_scalars).map_err(s_err)).transpose()?;
            let ext_json = r
                .extensions
                .as_ref()
                .filter(|ext| !ext.is_empty())
                .map(|ext| serde_json::to_vec(ext).map_err(s_err))
                .transpose()?;
            let own = if save_fields {
                own_meshes
                    .get(code)
                    .copied()
                    .map(|pm| PreparedOwnedMesh { mesh: pm, curved: curved_edges_for_mesh(pm, true) })
            } else {
                None
            };
            Ok(PreparedPhysicsRef { diag, eb, ms_json, ext_json, ord, dof_points, dof_cells, cell_nloc, own })
        })
        .collect::<Result<Vec<_>, String>>()?;

    let rec_results: Vec<(&str, PhysicsResultView<'_>)> = results
        .iter()
        .zip(&prepared)
        .map(|((code, r), prep)| {
            let solutions = r
                .solutions
                .iter()
                .map(|s| {
                    let fields = s
                        .fields
                        .iter()
                        .map(|f| FieldView {
                            name: &f.name,
                            unit: &f.unit,
                            components: &f.components,
                            values: &f.values,
                            sample_order: f.sample_order,
                        })
                        .collect();
                    let cell_fields = s
                        .cell_fields
                        .iter()
                        .map(|f| CellFieldView {
                            name: &f.name,
                            unit: &f.unit,
                            nloc: f.nloc,
                            re: &f.re,
                            im: &f.im,
                            sample_order: f.sample_order,
                        })
                        .collect();
                    SolutionView { label: &s.label, value: s.value, eigenvalue: s.eigenvalue, fields, cell_fields }
                })
                .collect();
            let scalars = r.scalars.iter().map(sc_to_view).collect();
            (
                code.as_str(),
                PhysicsResultView {
                    physics: &r.physics,
                    study: &r.study,
                    order: r.order,
                    dim: r.dim,
                    dofs: r.dofs,
                    seconds: r.seconds,
                    scalars,
                    log: &r.log,
                    diagnostics_json: Some(&prep.diag),
                    error_budget_json: Some(&prep.eb),
                    mode_scalars_json: prep.ms_json.as_deref(),
                    extensions_json: prep.ext_json.as_deref(),
                    field_sample_order: Some(prep.ord as u8),
                    dof_points: &prep.dof_points,
                    dof_cells: &prep.dof_cells,
                    cell_nloc: prep.cell_nloc,
                    mesh: prep.own.as_ref().map(|om| mesh_to_view(om.mesh, true, &om.curved)),
                    solutions,
                },
            )
        })
        .collect();

    let validated_json = serde_json::to_vec(checks.unwrap_or(&BTreeMap::new())).map_err(s_err)?;
    let materials_json = serde_json::to_vec(mats).map_err(s_err)?;
    let nyx_threads = resolved_nyx_threads() as i64;
    let nyx_factor_threads = resolved_nyx_factor_threads() as i64;
    let provenance = ProvenanceView {
        writer: "serial",
        processes: 1,
        nyx_version: env!("CARGO_PKG_VERSION"),
        git_commit: env!("NYX_BUILD_GIT_COMMIT"),
        rustc_version: env!("NYX_BUILD_RUSTC_VERSION"),
        nyx_threads,
        nyx_factor_threads,
        validated_json: &validated_json,
        materials_json: &materials_json,
    };
    let project_json = project.to_json();
    let mesh_curved = curved_edges_for_mesh(mesh, save_fields);
    let rec = ResultsFileView {
        project_json: &project_json,
        mesh: mesh_to_view(mesh, save_fields, &mesh_curved),
        mesh_dim: mesh.dim,
        mesh_points_count: mesh.n_points(),
        mesh_cells_count: mesh.n_cells(),
        fields_saved: save_fields,
        provenance,
        results: rec_results,
    };
    nyx_storage::write_results_v4_view(path, &rec, layout).map_err(s_err)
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
    let mesh = pod_to_simplex_mesh(rec.mesh);
    let mut meshes = BTreeMap::new();
    let results = rec
        .results
        .into_iter()
        .map(|(k, r)| {
            if let Some(pm) = r.mesh {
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
            let extensions = opt_json(&r.extensions_json)?;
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
                    extensions,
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
