// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Thin translator between `nyx-engine` / `nyx-physics` types and `nyx-storage` POD DTOs (ADR 62, 102).
use crate::project::Project;
use crate::provenance::{resolved_nyx_factor_threads, resolved_nyx_threads, MaterialProvenance};
use crate::validated::Check;
use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
use femcore::mesh::cells::{canonical_quad_face, CellMesh, CellType};
use femcore::mesh::{MixedDiscretisation, SimplexMesh};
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
    pub mixed_mesh: Option<MixedDiscretisation>,
    pub mixed_meshes: BTreeMap<String, MixedDiscretisation>,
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

fn empty_mesh_view(dim: usize) -> MeshView<'static> {
    MeshView {
        cell_topology: "",
        element_family: "",
        element_degree: 1,
        space_dimension: dim as i64,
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
        cell_types: &[],
        cell_offsets: &[],
        facet_offsets: &[],
        quad_face_node_keys: &[],
        quad_face_node_points: &[],
    }
}

fn mesh_to_view<'a>(m: &'a SimplexMesh, save: bool, curved: &'a CurvedEdges) -> MeshView<'a> {
    if !save {
        return empty_mesh_view(m.dim);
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
        cell_types: &[],
        cell_offsets: &[],
        facet_offsets: &[],
        quad_face_node_keys: &[],
        quad_face_node_points: &[],
    }
}

/// Converts a [`MixedDiscretisation`] into a transportable [`MeshData`] record, preserving
/// native `Quad`, `Prism`, and `Hex` cells without splitting into simplices.
pub fn mesh_data_from_mixed(m: &MixedDiscretisation) -> MeshData {
    let mut edge_node_pairs = Vec::with_capacity(m.edge_nodes.len());
    let mut edge_node_points = Vec::with_capacity(m.edge_nodes.len());
    for &(eid, p3) in &m.edge_nodes {
        if let Some(&(a, b)) = m.edges.get(eid as usize) {
            edge_node_pairs.push([a, b]);
            edge_node_points.push(p3);
        }
    }
    let qp_edge_pairs: Vec<[u32; 2]> =
        m.qp_edges.iter().filter_map(|&eid| m.edges.get(eid as usize).map(|&(a, b)| [a, b])).collect();
    let mut quad_face_node_keys = Vec::with_capacity(m.quad_face_nodes.len());
    let mut quad_face_node_points = Vec::with_capacity(m.quad_face_nodes.len());
    for &(id, p3) in &m.quad_face_nodes {
        if m.dim == 3 {
            if let Some(&q) = m.quad_faces.get(id as usize) {
                quad_face_node_keys.push(q);
                quad_face_node_points.push(p3);
            }
        } else {
            let vs = m.cell(id as usize);
            if vs.len() == 4 {
                quad_face_node_keys.push(canonical_quad_face([vs[0], vs[1], vs[2], vs[3]]));
                quad_face_node_points.push(p3);
            }
        }
    }

    let n_c = m.n_cells();
    let n_f = m.n_facets();
    let pure_simplex = m.is_pure_simplex() && quad_face_node_keys.is_empty();
    let cell_types = if pure_simplex {
        Vec::new()
    } else {
        m.cell_types
            .iter()
            .map(|ct| match ct {
                CellType::Tri => CELL_TYPE_TRI,
                CellType::Quad => CELL_TYPE_QUAD,
                CellType::Tet => CELL_TYPE_TET,
                CellType::Prism => CELL_TYPE_PRISM,
                CellType::Hex => CELL_TYPE_HEX,
            })
            .collect()
    };

    MeshData {
        cell_topology: if pure_simplex {
            if m.dim == 2 {
                "Triangle".into()
            } else {
                "Tetrahedron".into()
            }
        } else {
            "Mixed".into()
        },
        element_family: "Lagrange".into(),
        element_degree: 1,
        space_dimension: m.dim as i64,
        cell_labels: m.cell_labels.clone(),
        cells_shape: [n_c, if pure_simplex { m.dim + 1 } else { 0 }],
        cells: m.cell_conn.clone(),
        facet_labels: m.facet_labels.clone(),
        facets_shape: [n_f, if pure_simplex { m.dim } else { 0 }],
        facets: m.facet_conn.clone(),
        points_shape: [m.n_points(), m.dim],
        points: m.points.clone(),
        edge_node_pairs,
        edge_node_points,
        qp_edge_pairs,
        cell_types,
        cell_offsets: if pure_simplex { Vec::new() } else { m.cell_offsets.clone() },
        facet_offsets: if pure_simplex { Vec::new() } else { m.facet_offsets.clone() },
        quad_face_node_keys,
        quad_face_node_points,
    }
}

fn build_mixed_cell_mesh<const D: usize>(d: &MeshData) -> Result<CellMesh<D>, String> {
    let n_pts = d.points_shape[0];
    if d.points.len() != n_pts * D {
        return Err(format!("mixed MeshData points length {} != {} * {D}", d.points.len(), n_pts));
    }
    let points: Vec<[f64; D]> = d.points.as_chunks::<D>().0.to_vec();
    let types: Vec<CellType> = d
        .cell_types
        .iter()
        .enumerate()
        .map(|(i, &code)| match code {
            CELL_TYPE_TRI => Ok(CellType::Tri),
            CELL_TYPE_QUAD => Ok(CellType::Quad),
            CELL_TYPE_TET => Ok(CellType::Tet),
            CELL_TYPE_PRISM => Ok(CellType::Prism),
            CELL_TYPE_HEX => Ok(CellType::Hex),
            other => Err(format!("mixed MeshData unknown cell type code {other} at cell {i}")),
        })
        .collect::<Result<Vec<_>, _>>()?;
    let mut cm = CellMesh::<D> {
        points,
        types,
        offsets: d.cell_offsets.clone(),
        conn: d.cells.clone(),
        label: d.cell_labels.clone(),
        facet_offsets: d.facet_offsets.clone(),
        facet_conn: d.facets.clone(),
        facet_label: d.facet_labels.clone(),
        ..Default::default()
    };
    if !d.edge_node_pairs.is_empty() {
        cm.set_edge_nodes(d.edge_node_pairs.iter().zip(&d.edge_node_points).map(|(&pair, &p3)| {
            let mut q = [0.0; D];
            q.copy_from_slice(&p3[..D]);
            (pair, q)
        }));
    }
    if !d.quad_face_node_keys.is_empty() {
        cm.set_quad_face_nodes(d.quad_face_node_keys.iter().zip(&d.quad_face_node_points).map(|(&key, &p3)| {
            let mut q = [0.0; D];
            q.copy_from_slice(&p3[..D]);
            (key, q)
        }));
    }
    if !d.qp_edge_pairs.is_empty() {
        let mut qp = d.qp_edge_pairs.clone();
        for pr in &mut qp {
            if pr[0] > pr[1] {
                pr.swap(0, 1);
            }
        }
        qp.sort_unstable();
        qp.dedup();
        cm.qp_edges = qp;
    }
    Ok(cm)
}

/// Reconstructs a [`MixedDiscretisation`] from either a native mixed or legacy pure-simplex [`MeshData`].
pub fn mixed_mesh_from_data(d: &MeshData) -> Result<MixedDiscretisation, String> {
    if !d.is_mixed() {
        return MixedDiscretisation::from_simplex_mesh(&pod_to_simplex_mesh(d.clone()));
    }
    match d.space_dimension {
        2 => MixedDiscretisation::from_cell_mesh(&build_mixed_cell_mesh::<2>(d)?),
        3 => MixedDiscretisation::from_cell_mesh(&build_mixed_cell_mesh::<3>(d)?),
        dim => Err(format!("unsupported mixed MeshData dimension {dim}")),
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
pub fn write_results_mode_mixed(
    p: &Path,
    md: H5Mode,
    pr: &Project,
    m: &MixedDiscretisation,
    own_meshes: &BTreeMap<String, &MixedDiscretisation>,
    r: &[(String, &SolveResult)],
    ch: Option<&Checks>,
    mt: Option<&Mats>,
) -> Result<bool, String> {
    if md == H5Mode::Parallel {
        return Err(NO_PARALLEL.into());
    }
    write_results_mixed(p, pr, m, own_meshes, r, FieldStorageLayout::L2ShuffleLzfPacked, true, ch, mt).map(|()| true)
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

struct PreparedPhysicsMeta {
    diag: Vec<u8>,
    eb: Vec<u8>,
    ms_json: Option<Vec<u8>>,
    ext_json: Option<Vec<u8>>,
    ord: usize,
    dof_points: Vec<f64>,
    dof_cells: Vec<u32>,
    cell_nloc: usize,
}

impl PreparedPhysicsMeta {
    fn new(r: &SolveResult, dof_points: Vec<f64>, dof_cells: Vec<u32>, cell_nloc: usize) -> Result<Self, String> {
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
        Ok(Self { diag, eb, ms_json, ext_json, ord: r.field_sample_order(), dof_points, dof_cells, cell_nloc })
    }
}

#[allow(clippy::too_many_arguments)]
fn write_v4_with_prepared<'a>(
    path: &Path,
    project: &Project,
    mesh_view: MeshView<'a>,
    mesh_dim: usize,
    mesh_points_count: usize,
    mesh_cells_count: usize,
    results: &'a [(String, &'a SolveResult)],
    prepared: &'a [PreparedPhysicsMeta],
    own_meshes: Vec<Option<MeshView<'a>>>,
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
    let rec_results: Vec<(&str, PhysicsResultView<'_>)> = results
        .iter()
        .zip(prepared)
        .zip(own_meshes)
        .map(|(((code, r), prep), own_mesh)| {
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
                    mesh: own_mesh,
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
    let rec = ResultsFileView {
        project_json: &project_json,
        mesh: mesh_view,
        mesh_dim,
        mesh_points_count,
        mesh_cells_count,
        fields_saved: save_fields,
        provenance,
        results: rec_results,
    };
    nyx_storage::write_results_v4_view(path, &rec, layout).map_err(s_err)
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
    let mut prepared = Vec::with_capacity(results.len());
    let mut own_curved = Vec::with_capacity(results.len());
    for (code, r) in results {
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
        prepared.push(PreparedPhysicsMeta::new(r, dof_points, dof_cells, cell_nloc)?);
        own_curved.push(if save_fields {
            own_meshes.get(code).copied().map(|pm| (pm, curved_edges_for_mesh(pm, true)))
        } else {
            None
        });
    }
    let own_views = own_curved.iter().map(|o| o.as_ref().map(|(pm, c)| mesh_to_view(pm, true, c))).collect();
    let mesh_curved = curved_edges_for_mesh(mesh, save_fields);
    write_v4_with_prepared(
        path,
        project,
        mesh_to_view(mesh, save_fields, &mesh_curved),
        mesh.dim,
        mesh.n_points(),
        mesh.n_cells(),
        results,
        &prepared,
        own_views,
        layout,
        save_fields,
        checks,
        materials,
    )
}

/// Writes a v4 results HDF5 file natively from [`MixedDiscretisation`] without simplex splitting.
#[allow(clippy::too_many_arguments)]
pub fn write_results_mixed(
    path: &Path,
    project: &Project,
    mesh: &MixedDiscretisation,
    own_meshes: &BTreeMap<String, &MixedDiscretisation>,
    results: &[(String, &SolveResult)],
    layout: FieldStorageLayout,
    save_fields: bool,
    checks: Option<&Checks>,
    materials: Option<&Mats>,
) -> Result<(), String> {
    let mut prepared = Vec::with_capacity(results.len());
    let mut own_pods = Vec::with_capacity(results.len());
    for (code, r) in results {
        let phys_mesh = own_meshes.get(code).copied().unwrap_or(mesh);
        let ord = r.field_sample_order();
        let space = if ord <= 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
        let (dof_points, dof_cells, cell_nloc) = if !save_fields {
            (Vec::new(), Vec::new(), 0)
        } else {
            let dm = MixedLagrangeDofMap::new(phys_mesh, space);
            let pts = dm.dof_coordinates(phys_mesh);
            if phys_mesh.is_pure_simplex() {
                let nloc = phys_mesh.max_lagrange_nloc(space);
                let mut conn = Vec::with_capacity(phys_mesh.n_cells() * nloc);
                for c in 0..phys_mesh.n_cells() {
                    conn.extend(dm.cell_dofs(c).iter().take(nloc).map(|&i| i as u32));
                }
                (pts, conn, nloc)
            } else {
                (pts, Vec::new(), 0)
            }
        };
        prepared.push(PreparedPhysicsMeta::new(r, dof_points, dof_cells, cell_nloc)?);
        own_pods.push(save_fields.then(|| own_meshes.get(code).copied().map(mesh_data_from_mixed)).flatten());
    }
    let own_views = own_pods.iter().map(|o| o.as_ref().map(MeshData::as_view)).collect();
    let mesh_pod = save_fields.then(|| mesh_data_from_mixed(mesh));
    let mesh_view = mesh_pod.as_ref().map_or_else(|| empty_mesh_view(mesh.dim), MeshData::as_view);
    write_v4_with_prepared(
        path,
        project,
        mesh_view,
        mesh.dim,
        mesh.n_points(),
        mesh.n_cells(),
        results,
        &prepared,
        own_views,
        layout,
        save_fields,
        checks,
        materials,
    )
}

fn domain_pattern_matches(domain_name: &str, pattern: &str) -> bool {
    let pat = pattern.trim();
    if pat.is_empty() {
        return false;
    }
    if let Some(base) = pat.strip_suffix('*') {
        if base.ends_with('.') {
            domain_name.starts_with(base)
        } else {
            domain_name == base || domain_name.strip_prefix(base).is_some_and(|rest| rest.starts_with('.'))
        }
    } else {
        domain_name == pat
    }
}

/// Matches physical field/component filter tokens (e.g. `"E"` matches `"Ex"`, `"Re Ex"`, `"|E|"`;
/// exact `"Ex"` matches only `"Ex"`).
pub(crate) fn persistence_field_name_matches(candidate: &str, filter: &str) -> bool {
    let f = filter.trim();
    if f.is_empty() {
        return false;
    }
    if candidate == f {
        return true;
    }
    let no_ri = candidate.strip_prefix("Re ").or_else(|| candidate.strip_prefix("Im ")).unwrap_or(candidate);
    if no_ri == f {
        return true;
    }
    let mag_inner = no_ri.strip_prefix('|').and_then(|s| s.strip_suffix('|')).unwrap_or(no_ri);
    if mag_inner == f {
        return true;
    }
    if f == "E" {
        return matches!(mag_inner, "Ex" | "Ey" | "Ez" | "Er" | "Ephi" | "Exz" | "E");
    }
    if f == "H" {
        return matches!(mag_inner, "Hx" | "Hy" | "Hz" | "Hr" | "Hphi" | "Hxz" | "H");
    }
    if f == "u" {
        return matches!(mag_inner, "ux" | "uy" | "uz" | "ur" | "uphi" | "u");
    }
    if f == "S" {
        return matches!(mag_inner, "Sxx" | "Syy" | "Szz" | "Sxy" | "Syz" | "Sxz" | "S");
    }
    if f == "J" {
        return matches!(mag_inner, "Jx" | "Jy" | "Jz" | "Jr" | "Jphi" | "J");
    }
    if f == "D" {
        return matches!(mag_inner, "Dx" | "Dy" | "Dz" | "Dr" | "Dphi" | "D");
    }
    if f == "B" {
        return matches!(mag_inner, "Bx" | "By" | "Bz" | "Br" | "Bphi" | "B");
    }
    if let Some(rest) = no_ri.strip_prefix(f) {
        return rest.starts_with('_');
    }
    false
}

/// Returns non-mutating clones of `results` with persistence-only filters
/// (`store_field_names`, `store_field_domains`, `exclude_pml_fields`) applied.
/// Returns `None` when no filter is active so normal writes stay zero-copy.
pub(crate) fn filter_results_for_persistence(
    results: &[(String, &SolveResult)],
    project: &Project,
    model: Option<&crate::meshing::MeshedModel>,
    own_models: &BTreeMap<String, &crate::meshing::MeshedModel>,
    mesh: &MixedDiscretisation,
    own_meshes: &BTreeMap<String, &MixedDiscretisation>,
    output: &crate::project::ProjectOutputConfig,
) -> Option<Vec<(String, SolveResult)>> {
    if !output.has_persistence_mask() {
        return None;
    }
    let labels_fallback = model
        .is_none()
        .then(|| {
            geom::eval::Evaluator::new().eval(&project.geometry, geom::eval::Tier::Classify).ok().and_then(|ev| {
                let lm = geom::labels::compile(&ev).ok()?;
                Some((lm, ev))
            })
        })
        .flatten();
    let mut out = Vec::with_capacity(results.len());
    for (code, res) in results {
        let mut cloned = (*res).clone();
        if let Some(ref wanted_names) = output.store_field_names {
            for sol in &mut cloned.solutions {
                sol.fields.retain(|f| wanted_names.iter().any(|w| persistence_field_name_matches(&f.name, w)));
                sol.cell_fields.retain(|f| wanted_names.iter().any(|w| persistence_field_name_matches(&f.name, w)));
            }
        }
        if output.exclude_pml_fields || output.store_field_domains.is_some() {
            let phys_mesh = own_meshes.get(code).copied().unwrap_or(mesh);
            let phys_model = own_models.get(code).copied().or(model);
            let mut label_names: BTreeMap<i32, String> = BTreeMap::new();
            let mut pml_ids: std::collections::HashSet<i32> = std::collections::HashSet::new();
            let populate_from = |lm: &geom::labels::LabelMap,
                                 ev: &geom::eval::Evaluated,
                                 names: &mut BTreeMap<i32, String>,
                                 pmls: &mut std::collections::HashSet<i32>| {
                let pml_regions: std::collections::HashSet<u32> = ev.pml_regions().iter().map(|p| p.region).collect();
                for d in &lm.domains {
                    names.insert(d.id, d.name.clone());
                    if d.kind == geom::model::RegionKind::Pml || pml_regions.contains(&d.region) {
                        pmls.insert(d.id);
                    }
                }
            };
            if let Some(m) = phys_model {
                populate_from(m.labels(), m.evaluated(), &mut label_names, &mut pml_ids);
            } else if let Some((ref lm, ref ev)) = labels_fallback {
                populate_from(lm, ev, &mut label_names, &mut pml_ids);
            }
            let n_cells = phys_mesh.n_cells();
            let mut kept_cell = vec![true; n_cells];
            for (c, keep) in kept_cell.iter_mut().enumerate().take(n_cells) {
                let cid = phys_mesh.cell_labels.get(c).copied().unwrap_or(-1);
                let dname = label_names.get(&cid).map(String::as_str).unwrap_or("");
                let is_pml = pml_ids.contains(&cid) || dname.contains(".pml_") || dname.starts_with("pml_");
                if output.exclude_pml_fields && is_pml {
                    *keep = false;
                    continue;
                }
                if let Some(ref allowed) = output.store_field_domains {
                    if !allowed.iter().any(|pat| domain_pattern_matches(dname, pat)) {
                        *keep = false;
                    }
                }
            }
            let any_excluded = kept_cell.iter().any(|&k| !k);
            if any_excluded {
                let build_kept_dof = |space: LagrangeSpace| -> Vec<bool> {
                    let dm = MixedLagrangeDofMap::new(phys_mesh, space);
                    let mut kept = vec![false; dm.n_dofs];
                    for (c, &is_kept) in kept_cell.iter().enumerate() {
                        if is_kept {
                            for &dof in dm.cell_dofs(c) {
                                if let Some(slot) = kept.get_mut(dof) {
                                    *slot = true;
                                }
                            }
                        }
                    }
                    kept
                };
                let mut kept_ord1: Option<Vec<bool>> = None;
                let mut kept_ord2: Option<Vec<bool>> = None;
                for sol in &mut cloned.solutions {
                    for cf in &mut sol.cell_fields {
                        if cf.nloc == 0 {
                            continue;
                        }
                        for (c, &is_kept) in kept_cell.iter().enumerate() {
                            if !is_kept {
                                let lo = c * cf.nloc;
                                let hi = lo + cf.nloc;
                                if hi <= cf.re.len() {
                                    cf.re[lo..hi].fill(0.0);
                                }
                                if hi <= cf.im.len() {
                                    cf.im[lo..hi].fill(0.0);
                                }
                            }
                        }
                    }
                    for f in &mut sol.fields {
                        let n_comp = f.components.len().max(1);
                        let n_vals = f.values.len() / n_comp;
                        let ord = f.sample_order.unwrap_or(res.order.max(1));
                        let k_ord1 = kept_ord1.get_or_insert_with(|| build_kept_dof(LagrangeSpace::Order1));
                        let kept_dofs: &[bool] = if n_vals == k_ord1.len() {
                            k_ord1.as_slice()
                        } else {
                            let k_ord2 =
                                kept_ord2.get_or_insert_with(|| build_kept_dof(LagrangeSpace::Order2Serendipity));
                            if n_vals == k_ord2.len() || ord >= 2 {
                                k_ord2.as_slice()
                            } else {
                                k_ord1.as_slice()
                            }
                        };
                        if kept_dofs.len() == n_vals {
                            for (dof, &is_kept) in kept_dofs.iter().enumerate() {
                                if !is_kept {
                                    let lo = dof * n_comp;
                                    f.values[lo..lo + n_comp].fill(0.0);
                                }
                            }
                        }
                    }
                }
            }
        }
        out.push((code.clone(), cloned));
    }
    Some(out)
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
    let (mesh, mixed_mesh) = if rec.mesh.is_mixed() {
        let md = mixed_mesh_from_data(&rec.mesh)?;
        let sm = SimplexMesh::new(md.dim, Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new());
        (sm, Some(md))
    } else {
        let sm = pod_to_simplex_mesh(rec.mesh);
        let md = if sm.n_cells() > 0 { Some(MixedDiscretisation::from_simplex_mesh(&sm)?) } else { None };
        (sm, md)
    };
    let mut meshes = BTreeMap::new();
    let mut mixed_meshes = BTreeMap::new();
    let results = rec
        .results
        .into_iter()
        .map(|(k, r)| {
            if let Some(pm) = r.mesh {
                if pm.is_mixed() {
                    let pmd = mixed_mesh_from_data(&pm)?;
                    meshes.insert(
                        k.clone(),
                        SimplexMesh::new(pmd.dim, Vec::new(), Vec::new(), Vec::new(), Vec::new(), Vec::new()),
                    );
                    mixed_meshes.insert(k.clone(), pmd);
                } else {
                    let sm = pod_to_simplex_mesh(pm);
                    if sm.n_cells() > 0 {
                        mixed_meshes.insert(k.clone(), MixedDiscretisation::from_simplex_mesh(&sm)?);
                    }
                    meshes.insert(k.clone(), sm);
                }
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
        mixed_mesh,
        mixed_meshes,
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

/// Writes an XDMF 3.0 companion index for a [`MixedDiscretisation`] results file.
pub fn write_xdmf_mixed(
    h5_path: &Path,
    mesh: &MixedDiscretisation,
    results: &[(String, &SolveResult)],
) -> Result<std::path::PathBuf, String> {
    write_xdmf_mixed_confined(h5_path, mesh, results, &[])
}

fn prepare_xdmf_paths_and_validate(
    h5_path: &Path,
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
    Ok(out.with_file_name(&h5name))
}

/// Like [`write_xdmf`], validating the derived `.xdmf` sidecar against `path_roots` when non-empty and delegating to `nyx-storage`.
pub(crate) fn write_xdmf_confined(
    h5_path: &Path,
    mesh: &SimplexMesh,
    results: &[(String, &SolveResult)],
    path_roots: &[std::path::PathBuf],
) -> Result<std::path::PathBuf, String> {
    let checked_h5 = prepare_xdmf_paths_and_validate(h5_path, results, path_roots)?;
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

/// Like [`write_xdmf_mixed`], validating the derived `.xdmf` sidecar against `path_roots` when non-empty.
pub(crate) fn write_xdmf_mixed_confined(
    h5_path: &Path,
    mesh: &MixedDiscretisation,
    results: &[(String, &SolveResult)],
    path_roots: &[std::path::PathBuf],
) -> Result<std::path::PathBuf, String> {
    let checked_h5 = prepare_xdmf_paths_and_validate(h5_path, results, path_roots)?;
    let pure_simplex = mesh.is_pure_simplex() && mesh.quad_face_nodes.is_empty();
    let grids: Vec<XdmfPhysicsGrid> = results
        .iter()
        .map(|(code, r)| {
            let ord = r.field_sample_order();
            let space = if ord <= 1 { LagrangeSpace::Order1 } else { LagrangeSpace::Order2Serendipity };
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
                n_dofs: mesh.n_dofs_lagrange(ord),
                cell_nloc: mesh.max_lagrange_nloc(space),
                solutions,
            }
        })
        .collect();
    let (target, mixed_topo_len) = if pure_simplex {
        (XdmfTarget::NyxOnly, None)
    } else {
        (XdmfTarget::ParaViewStraight, Some(mesh.cell_types.len() + mesh.cell_conn.len()))
    };
    nyx_storage::write_results_xdmf_mixed(
        &checked_h5,
        mesh.has_curved(),
        mesh.n_points(),
        mesh.n_cells(),
        mesh.dim,
        &grids,
        target,
        mixed_topo_len,
    )
    .map_err(s_err)
}
pub fn file_bytes(path: &Path) -> u64 {
    std::fs::metadata(path).map(|m| m.len()).unwrap_or(0)
}

/// Losslessly rewrites an existing HDF5 results file through pure-Rust packed compression.
/// Hook point for `PR A2`'s v5 `L4ShuffleDeflatePacked` repack upgrade.
pub fn repack_h5_lossless(path: &Path) -> Result<(u64, u64), String> {
    let before = file_bytes(path);
    let stored = read_results(path)?;
    let project = Project::from_json(&stored.project).map_err(s_err)?;
    let empty_sm = SimplexMesh::new(
        project.geometry.dim.max(2) as usize,
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
        Vec::new(),
    );
    let empty_md = MixedDiscretisation::from_simplex_mesh(&empty_sm)?;
    let primary_mixed = stored.mixed_mesh.as_ref().unwrap_or(&empty_md);
    let own_mixed_refs: BTreeMap<String, &MixedDiscretisation> =
        stored.mixed_meshes.iter().map(|(k, v)| (k.clone(), v)).collect();
    let res_refs: Vec<(String, &SolveResult)> = stored.results.iter().map(|(k, r)| (k.clone(), r)).collect();
    let checks = (!stored.validated_checks.is_empty()).then_some(&stored.validated_checks);
    let materials = (!stored.materials.is_empty()).then_some(&stored.materials);
    let tmp = path.with_extension("h5.repack");
    let _ = std::fs::remove_file(&tmp);
    let res = write_results_mixed(
        &tmp,
        &project,
        primary_mixed,
        &own_mixed_refs,
        &res_refs,
        FieldStorageLayout::L2ShuffleLzfPacked,
        stored.fields_saved,
        checks,
        materials,
    );
    if let Err(e) = res {
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    let after = file_bytes(&tmp);
    if let Err(e) = std::fs::rename(&tmp, path) {
        let _ = std::fs::remove_file(&tmp);
        return Err(format!("{}: {e}", path.display()));
    }
    Ok((before, after))
}
