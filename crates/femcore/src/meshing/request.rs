// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! A mesh asked for and reported in data (ADR 54): the serialisable request that the engine, the MCP tools and the window can build, run
//! with [`mesh_request`] or zero-eager-split [`mesh_request_native`], and the report that comes back, with JSON Schemas for both
//! (draft 2020-12).

use crate::adapt::drive::AdaptReport;
use crate::mesh::cells::{CellMesh, CellType};
use crate::mesh::mixed::MixedDiscretisation;
pub use crate::mesh::quality::{
    mesh_angle_stats_2d, mesh_dihedral_stats, AngleStats2d, DihedralStats,
};
use crate::mesh::Mesh;
use crate::meshing::geomdrive::{GeomMeshOpts, MeshedGeom};
use crate::meshing::physics_size::PhysicsSizing;
use crate::meshing::pml_geom::{mixed_cell_scaled_jacobian_min, PmlMode, PmlReport};
use crate::meshing::{Adaptive, MeshPlan, Mesher, NativeMeshTuple, Sizing};
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::model::{FeatureList, PmlGrowMode};
use serde::{Deserialize, Serialize};
use serde_json::{json, Value};
use std::collections::BTreeMap;

/// Which mesher makes the cells.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum MesherRequest {
    /// the lattice (3D) or constrained-Delaunay (2D) mesher at the global size
    Simple,
    /// the metric adaptation towards the sizes of the model and of the waves
    Adaptive {
        /// factor on every size (1 keeps them, 0.5 makes the mesh about 4 times (2D) or 8 times (3D) as fine)
        #[serde(default = "one")]
        scale: f64,
        /// largest growth of the element size per unit distance
        #[serde(default = "grade")]
        grade: f64,
        #[serde(default)]
        max_cells: Option<usize>,
    },
}

/// How absorbing layers are meshed in a [`MeshRequest`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PmlModeRequest {
    /// Physics-controlled default: builds structured native `Quad`/`Prism`/`Hex` layers whenever
    /// `!ev.pml_regions().is_empty()`, and does nothing otherwise.
    #[default]
    Auto,
    /// Structured mapped/swept absorbing layers (`Quad` in 2D; `Prism` + `Hex` in 3D).
    Structured,
    /// Legacy unstructured inline simplices inside CAD-sliced absorbing domains.
    Inline,
}

fn one() -> f64 {
    1.0
}
fn grade() -> f64 {
    0.4
}
fn relax() -> f64 {
    1.5
}
fn headroom() -> f64 {
    1.5
}
fn default_true() -> bool {
    true
}
fn is_true(b: &bool) -> bool {
    *b
}
fn is_zero_usize(n: &usize) -> bool {
    *n == 0
}

/// The waves of a study, as the physics reports them (`Sizing`) and how finely they are resolved.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct WavesRequest {
    pub sizing: Sizing,
    /// points per shortest wavelength; absent: `12 / order` (12 for p=1, 6 for p=2, 4 for p=3, 3 for p=4, 2 for p=6, 1.5 for p=8)
    #[serde(default)]
    pub points_per_wavelength: Option<f64>,
    /// factor on the element size inside inline absorbing layers (at least 1; ignored when structured PML is active)
    #[serde(default = "relax")]
    pub pml_relax: f64,
    /// factor on the search frequency of an eigenfrequency study
    #[serde(default = "headroom")]
    pub eigen_headroom: f64,
}

/// A mesh asked for.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MeshRequest {
    /// global element size (m)
    pub h: f64,
    /// largest distance of a chord from a curved edge or face (m); absent: h / 50
    #[serde(default)]
    pub max_dev: Option<f64>,
    pub mesher: MesherRequest,
    /// how absorbing layers are meshed (`"auto"` [default], `"structured"`, or `"inline"`)
    #[serde(default)]
    pub pml_mode: PmlModeRequest,
    /// legacy boolean alias (`true` -> `Structured`, `false` -> `Inline` when `pml_mode == Auto`) kept for backward compatibility
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub structured_pml: Option<bool>,
    /// the waves of the study the mesh is for
    #[serde(default)]
    pub waves: Option<WavesRequest>,
    /// 3D / curvilinear shells: quadratic (isoparametric) geometry for the cells on a curved surface (ADR 82)
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub curved: bool,
    /// Optional high-order geometric polynomial order (`p >= 3` up to `MAX_HP_ORDER = 8`); absent uses quadratic `p = 2` when `curved = true`
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub geom_order: Option<u8>,
    /// 3D sheet mesher: target number of cells across narrow coplanar gaps; absent: disabled
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gap_cells: Option<f64>,
    /// 3D sheet mesher: conforming pure-tetrahedral vertical coarsening away from sheet planes
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub z_coarsen: bool,
    /// maximum number of cells allowed before aborting meshing; absent: disabled (or `Adaptive::max_cells`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_cells: Option<usize>,
    /// 3D sheet mesher: floor on initial vertical z-slab thickness near sheet planes (m)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dz_min: Option<f64>,
    /// 3D sheet mesher: maximum total number of horizontal z-slabs across active stack layers
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_z_slabs: Option<usize>,
    /// 3D sheet mesher: geometric growth ratio for z-slab thickness away from sheet planes (default 1.35)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub z_growth_ratio: Option<f64>,
    /// 2D Ruppert refinement: cap on additional Steiner vertices as a multiple of initial vertices
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_steiner_multiplier: Option<usize>,
    /// fail meshing if 2D Ruppert refinement terminates early or drops unhealed collinear sliver triangles
    #[serde(default = "default_true", skip_serializing_if = "is_true")]
    pub strict_mesh: bool,
    /// 3D sheet mesher: edge singularity enrichment (`"none"` or `"quarter_point"`); absent: disabled
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub singular_edges: Option<String>,
    /// 3D sheet mesher: Barsoum quarter-point mid-edge parameter `xi_QP` in `[0.25, 0.50]`; absent: `0.25`
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quarter_point_xi: Option<f64>,
    /// 3D sheet mesher: radical corner grading toward sharp 2D sheet corners
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub corner_grading: bool,
    /// 3D boundary-layer prism inflation: number of prism layers (>= 1) on exterior walls; absent: disabled unless `Op::Size` specifies boundary layers
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boundary_layers: Option<usize>,
    /// 3D boundary-layer prism inflation: thickness of the first prism layer in metres (> 0)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_layer: Option<f64>,
    /// 3D boundary-layer prism inflation: geometric growth ratio (>= 1.0) between consecutive layers (default `1.2`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth_ratio: Option<f64>,
}

impl Default for MeshRequest {
    fn default() -> Self {
        MeshRequest {
            h: 0.1,
            max_dev: None,
            mesher: MesherRequest::Simple,
            pml_mode: PmlModeRequest::Auto,
            structured_pml: None,
            waves: None,
            curved: false,
            geom_order: None,
            gap_cells: None,
            z_coarsen: false,
            max_cells: None,
            dz_min: None,
            max_z_slabs: None,
            z_growth_ratio: None,
            max_steiner_multiplier: None,
            strict_mesh: true,
            singular_edges: None,
            quarter_point_xi: None,
            corner_grading: false,
            boundary_layers: None,
            first_layer: None,
            growth_ratio: None,
        }
    }
}

impl MeshRequest {
    /// Resolves effective [`PmlModeRequest`], honoring legacy `structured_pml: Some(true | false)` when
    /// `pml_mode` was left at its default `Auto`.
    pub fn resolved_pml_mode(&self) -> PmlModeRequest {
        match (self.pml_mode, self.structured_pml) {
            (PmlModeRequest::Auto, Some(true)) => PmlModeRequest::Structured,
            (PmlModeRequest::Auto, Some(false)) => PmlModeRequest::Inline,
            (mode, _) => mode,
        }
    }

    /// The plan this request names.
    pub fn plan(&self) -> MeshPlan {
        let mut opts = GeomMeshOpts::new(self.h);
        opts.max_dev = self.max_dev;
        opts.curved = self.curved;
        opts.geom_order = self.geom_order;
        opts.gap_cells = self.gap_cells;
        opts.z_coarsen = self.z_coarsen;
        opts.max_cells = self.max_cells;
        opts.dz_min = self.dz_min;
        opts.max_z_slabs = self.max_z_slabs;
        opts.z_growth_ratio = self.z_growth_ratio;
        opts.max_steiner_multiplier = self.max_steiner_multiplier;
        opts.strict_mesh = self.strict_mesh;
        opts.singular_edges = self.singular_edges.clone();
        opts.quarter_point_xi = self.quarter_point_xi;
        opts.corner_grading = self.corner_grading;
        opts.boundary_layers = self.boundary_layers;
        opts.first_layer = self.first_layer;
        opts.growth_ratio = self.growth_ratio;
        MeshPlan {
            opts,
            mesher: match self.mesher {
                MesherRequest::Simple => Mesher::Simple,
                MesherRequest::Adaptive {
                    scale,
                    grade,
                    max_cells,
                } => Mesher::Adaptive(Adaptive {
                    scale,
                    grade,
                    max_cells,
                }),
            },
            pml: match self.resolved_pml_mode() {
                PmlModeRequest::Auto => PmlMode::Auto,
                PmlModeRequest::Structured => PmlMode::Structured,
                PmlModeRequest::Inline => PmlMode::Inline,
            },
        }
    }
}

/// One domain of the meshed model.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DomainReport {
    pub id: i32,
    pub name: String,
    pub cells: usize,
    /// the element size the waves asked for in this domain (m); absent where no wave was given
    #[serde(default)]
    pub wave_size: Option<f64>,
}

/// What the adaptation did.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AdaptSummary {
    pub iterations: usize,
    pub converged: bool,
    pub capped: bool,
    /// worst element quality at the end (0 to 1)
    pub q_min: f64,
    pub cells_start: usize,
    pub cells_end: usize,
}

/// A mesh reported.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MeshReport {
    pub dim: usize,
    pub vertices: usize,
    pub cells: usize,
    /// labelled boundary facets (3D: also the faces between regions)
    pub facets: usize,
    /// uncut element counts by shape (`"tri"`, `"quad"`, `"tet"`, `"prism"`, `"hex"`)
    #[serde(default)]
    pub element_counts: BTreeMap<String, usize>,
    pub domains: Vec<DomainReport>,
    #[serde(default)]
    pub adaptation: Option<AdaptSummary>,
    /// layers per side of the structured absorbing layers, `[axis][side]` (x, z in 2D; x, y, z in 3D); absent for inline layers
    #[serde(default)]
    pub structured_layers: Option<Vec<[usize; 2]>>,
    /// minimum normalized scaled Jacobian across all generated PML cells (curved and straight); absent when no structured PML cells exist
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_pml_scaled_jacobian: Option<f64>,
    /// absorbing-layer quality and resolution warnings (e.g. `< 5` layers); absent when none
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pml_warnings: Vec<String>,
    /// the curved edges of a 3D mesh made with `curved` (ADR 82); absent for a straight-sided mesh
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub curved: Option<CurvedSummary>,
    /// 3D dihedral angle quality summary (`Tet`/`Prism`/`Hex`, sliver threshold `< 5` or `> 175` deg); absent on 2D meshes
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dihedrals: Option<DihedralStats>,
    /// 3D anisotropic metric-space dihedral quality summary across mixed/BL meshes (`Tet`/`Prism`/`Hex`); absent when no prisms or BL metrics exist
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub metric_dihedrals: Option<DihedralStats>,
    /// fraction of boundary-layer surface vertices whose total stack height was clamped by medial clearance (`<= 0.35 * d_medial`); absent when BL inflation did not run
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub bl_clamped_fraction: Option<f64>,
    /// 2D interior angle quality summary (`Tri`/`Quad`, poor threshold `< 10` or `> 165` deg, `[x, 0, z]` wafer coords); absent on 3D meshes
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub angles_2d: Option<AngleStats2d>,
    /// primary mesher requested by the plan and geometry (`"cdt3d"`, `"sheet3d"`, `"lattice"`, `"cdt2d"`, `"adapt2d"`, `"sweep3d"`, `"sweep2d"`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesher_requested: Option<String>,
    /// mesher that actually produced the mesh
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesher_used: Option<String>,
    /// reason the primary mesher fell back to a secondary mesher; absent when no fallback occurred
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fallback_reason: Option<String>,
    /// largest chord-to-surface sagitta/deviation estimate (m) across boundary/curved facets when geometry surfaces are present
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub max_surface_deviation: Option<f64>,
    /// things the request asked for that the mesher could not do (a size rule on an edge of a 3D model, say); absent when none
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
}

/// The curved geometry of a 2D or 3D mesh (ADR 82, extended for high-order `p >= 3`).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CurvedSummary {
    /// edges that carry a geometry node
    pub edges: usize,
    /// cells with at least one such edge
    pub cells: usize,
    /// smallest ratio of the Jacobian determinant to the straight cell's over those cells
    pub min_scaled_jacobian: f64,
    /// maximum high-order geometric polynomial order (`p >= 3`); absent for legacy quadratic meshes
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub geom_order: Option<u8>,
    /// cells whose curved geometry order had to be lowered or straightened; absent when 0
    #[serde(default, skip_serializing_if = "is_zero_usize")]
    pub downgraded_cells: usize,
    /// cells conformally split to improve high-order curved Jacobian quality; absent when 0
    #[serde(default, skip_serializing_if = "is_zero_usize")]
    pub refined_cells: usize,
    /// curved cells remaining with non-positive scaled Jacobian (`<= 0`); absent when 0
    #[serde(default, skip_serializing_if = "is_zero_usize")]
    pub inverted_cells: usize,
}

impl CurvedSummary {
    /// Summarizes the curved and/or quarter-point geometry of a 2D or 3D mesh, evaluating 3D
    /// quarter-point cells (`m.cell_is_qp(c)`) on `quad_rule_collapsed(8)`, regular 3D curved
    /// cells on the ten Lagrange nodes plus `quad_rule_collapsed(6)`, and 2D curved triangles via
    /// the exact 6-coefficient triangular Bernstein bound (`curve2::scaled_jacobian_min_2d`).
    pub fn from_mesh(m: &crate::mesh::SimplexMesh) -> Option<Self> {
        ((m.dim == 2 || m.dim == 3) && m.has_curved()).then(|| {
            let cells: Vec<usize> = (0..m.n_cells()).filter(|&c| m.cell_is_curved(c)).collect();
            let min_sj = cells
                .iter()
                .map(|&c| {
                    if m.dim == 2 {
                        if m.cell_is_qp(c) {
                            crate::meshing::curve2::scaled_jacobian_min_interior_2d(m, c)
                        } else {
                            crate::meshing::curve2::scaled_jacobian_min_2d(m, c)
                        }
                    } else if m.cell_is_qp(c) {
                        crate::meshing::curve3::scaled_jacobian_min_interior_q8(m, c)
                    } else {
                        crate::meshing::curve3::scaled_jacobian_min(m, c)
                    }
                })
                .fold(f64::INFINITY, f64::min);
            CurvedSummary {
                edges: m.edge_node_list().len(),
                cells: cells.len(),
                min_scaled_jacobian: if min_sj.is_finite() { min_sj } else { 1.0 },
                geom_order: None,
                downgraded_cells: 0,
                refined_cells: 0,
                inverted_cells: 0,
            }
        })
    }

    /// Summarizes curved/quarter-point geometry on a native [`MixedDiscretisation`]
    /// (`Tri`/`Quad` in 2D, `Tet`/`Prism`/`Hex` in 3D) using exact Bernstein certificates on
    /// simplices and isoparametric scaled-Jacobian sampling on `Quad`, `Prism`, and `Hex` cells.
    pub fn from_mixed_mesh(md: &MixedDiscretisation) -> Option<Self> {
        Self::from_mixed_mesh_with_qp(md, !md.qp_edges.is_empty())
    }

    /// Like [`CurvedSummary::from_mixed_mesh`], allowing explicit quarter-point interior sampling.
    pub fn from_mixed_mesh_with_qp(md: &MixedDiscretisation, want_qp: bool) -> Option<Self> {
        if !md.has_curved() {
            return None;
        }
        match md.dim {
            2 => {
                let cm = md.to_cell_mesh::<2>().ok()?;
                curved_summary_from_cell_mesh_2d(&cm, md)
            }
            3 => {
                let cm = md.to_cell_mesh::<3>().ok()?;
                curved_summary_from_cell_mesh_3d(&cm, md, want_qp)
            }
            _ => None,
        }
    }

    /// Summarizes curved/quarter-point geometry directly on an uncut exchange [`Mesh`].
    pub fn from_exchange_mesh(mesh: &Mesh, want_qp: bool) -> Option<Self> {
        match mesh {
            Mesh::D3(cm)
                if !cm.edge_nodes.is_empty()
                    || !cm.quad_face_nodes.is_empty()
                    || cm.has_high_order_geom() =>
            {
                let md = MixedDiscretisation::from_cell_mesh(cm).ok()?;
                curved_summary_from_cell_mesh_3d(cm, &md, want_qp)
            }
            Mesh::D2(cm)
                if !cm.edge_nodes.is_empty()
                    || !cm.quad_face_nodes.is_empty()
                    || cm.has_high_order_geom() =>
            {
                let md = MixedDiscretisation::from_cell_mesh(cm).ok()?;
                curved_summary_from_cell_mesh_2d(cm, &md)
            }
            _ => None,
        }
    }
}

fn curved_edge_count(md: &MixedDiscretisation) -> usize {
    if let Some(ref ho) = md.ho_geom {
        if md.edge_nodes.is_empty() {
            return ho.edge_nodes.len();
        }
        let mut ids: std::collections::BTreeSet<u32> =
            md.edge_nodes.iter().map(|&(e, _)| e).collect();
        for &(e, _, _) in &ho.edge_nodes {
            ids.insert(e);
        }
        ids.len()
    } else {
        md.edge_nodes.len()
    }
}

fn curved_summary_from_cell_mesh_3d(
    cm: &CellMesh<3>,
    md: &MixedDiscretisation,
    want_qp: bool,
) -> Option<CurvedSummary> {
    let curved_cells: Vec<usize> = (0..cm.n_cells())
        .filter(|&c| md.cell_is_curved(c))
        .collect();
    if curved_cells.is_empty() {
        return None;
    }
    let has_ho = cm.has_high_order_geom();
    let mut inverted_cells = 0usize;
    let mut tmp_tet_mesh: Option<(crate::mesh::SimplexMesh, Vec<Option<usize>>)> = None;
    let min_sj = curved_cells
        .iter()
        .map(|&c| {
            let sj = if md.cell_geom_order(c) >= 3 {
                crate::meshing::curve_ho::ho_cell_scaled_jacobian_min(cm, md, c)
            } else if cm.types[c] == CellType::Tet && (want_qp || md.cell_is_qp(c)) {
                let (sm, tet_idx_of) = tmp_tet_mesh.get_or_insert_with(|| {
                    let pts: Vec<f64> = cm.points.iter().flatten().copied().collect();
                    let mut tet_cells = Vec::new();
                    let mut tet_labels = Vec::new();
                    let mut tet_idx_of = vec![None; cm.n_cells()];
                    for (ci, slot) in tet_idx_of.iter_mut().enumerate() {
                        if cm.types[ci] == CellType::Tet {
                            *slot = Some(tet_labels.len());
                            tet_cells.extend_from_slice(cm.cell(ci));
                            tet_labels.push(cm.label[ci]);
                        }
                    }
                    let mut s = crate::mesh::SimplexMesh::new(
                        3,
                        pts,
                        tet_cells,
                        tet_labels,
                        Vec::new(),
                        Vec::new(),
                    );
                    s.set_edge_nodes(&cm.edge_nodes);
                    if !cm.qp_edges.is_empty() {
                        s.set_qp_edges(&cm.qp_edges);
                    }
                    (s, tet_idx_of)
                });
                if let Some(ti) = tet_idx_of[c] {
                    if sm.cell_is_qp(ti) || !sm.has_qp() {
                        crate::meshing::curve3::scaled_jacobian_min_interior_q8(sm, ti)
                    } else {
                        mixed_cell_scaled_jacobian_min(cm, md, c)
                    }
                } else {
                    mixed_cell_scaled_jacobian_min(cm, md, c)
                }
            } else if cm.types[c] == CellType::Tet {
                // Exact parity with `curve3::scaled_jacobian_min_tet` (Bernstein certificate)
                let vs = cm.cell(c);
                let v = [
                    cm.points[vs[0] as usize],
                    cm.points[vs[1] as usize],
                    cm.points[vs[2] as usize],
                    cm.points[vs[3] as usize],
                ];
                let mut x = crate::fem::CurvedTet::straight(v).x;
                const TET_E: [(usize, usize); 6] = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
                for (k, &(i, j)) in TET_E.iter().enumerate() {
                    if let Some(q) = cm.edge_node(vs[i], vs[j]) {
                        x[4 + k] = q;
                    }
                }
                let ct = crate::fem::CurvedTet::new(x);
                crate::meshing::curve3::scaled_jacobian_min_tet(&ct)
            } else {
                mixed_cell_scaled_jacobian_min(cm, md, c)
            };
            if has_ho && (!sj.is_finite() || sj <= 0.0) {
                inverted_cells += 1;
            }
            sj
        })
        .fold(f64::INFINITY, f64::min);
    Some(CurvedSummary {
        edges: curved_edge_count(md),
        cells: curved_cells.len(),
        min_scaled_jacobian: if min_sj.is_finite() { min_sj } else { 1.0 },
        geom_order: has_ho.then(|| cm.geom_order()),
        downgraded_cells: 0,
        refined_cells: 0,
        inverted_cells: if has_ho { inverted_cells } else { 0 },
    })
}

fn curved_summary_from_cell_mesh_2d(
    cm: &CellMesh<2>,
    md: &MixedDiscretisation,
) -> Option<CurvedSummary> {
    let curved_cells: Vec<usize> = (0..cm.n_cells())
        .filter(|&c| md.cell_is_curved(c))
        .collect();
    if curved_cells.is_empty() {
        return None;
    }
    let has_ho = cm.has_high_order_geom();
    let mut inverted_cells = 0usize;
    let min_sj = curved_cells
        .iter()
        .map(|&c| {
            let sj = if md.cell_geom_order(c) >= 3 {
                crate::meshing::curve_ho::ho_cell_scaled_jacobian_min(cm, md, c)
            } else if cm.types[c] == CellType::Tri {
                let vs = cm.cell(c);
                let v = [
                    cm.points[vs[0] as usize],
                    cm.points[vs[1] as usize],
                    cm.points[vs[2] as usize],
                ];
                let mid = |i: usize, j: usize| -> [f64; 2] {
                    cm.edge_node(vs[i], vs[j])
                        .unwrap_or_else(|| [0.5 * (v[i][0] + v[j][0]), 0.5 * (v[i][1] + v[j][1])])
                };
                let m = [mid(0, 1), mid(1, 2), mid(2, 0)];
                if md.cell_is_qp(c) {
                    crate::meshing::curve2::scaled_jacobian_min_interior_2d_tri(&v, &m)
                } else {
                    crate::meshing::curve2::certify_curved_tri_bernstein(
                        &v,
                        &m,
                        crate::meshing::curve3::MIN_SCALED_JACOBIAN,
                    )
                    .1
                }
            } else {
                mixed_cell_scaled_jacobian_min(cm, md, c)
            };
            if has_ho && (!sj.is_finite() || sj <= 0.0) {
                inverted_cells += 1;
            }
            sj
        })
        .fold(f64::INFINITY, f64::min);
    Some(CurvedSummary {
        edges: curved_edge_count(md),
        cells: curved_cells.len(),
        min_scaled_jacobian: if min_sj.is_finite() { min_sj } else { 1.0 },
        geom_order: has_ho.then(|| cm.geom_order()),
        downgraded_cells: 0,
        refined_cells: 0,
        inverted_cells: if has_ho { inverted_cells } else { 0 },
    })
}

fn cell_type_key(t: CellType) -> &'static str {
    match t {
        CellType::Tri => "tri",
        CellType::Quad => "quad",
        CellType::Tet => "tet",
        CellType::Prism => "prism",
        CellType::Hex => "hex",
    }
}

fn collect_pml_warnings(ev: &Evaluated) -> Vec<String> {
    let mut min_layers: Option<usize> = None;
    for p in ev.pml_regions() {
        let n = (p.layers.round() as usize).max(1);
        if n < 5 {
            min_layers = Some(min_layers.map_or(n, |cur| cur.min(n)));
        }
    }
    let mut out = Vec::new();
    if let Some(n) = min_layers {
        out.push(format!(
            "absorbing layer uses {n} (< 5) layer(s); at least 5-6 layers are recommended to suppress discretization reflection"
        ));
    }
    out
}

#[inline]
fn dist3_pts(a: [f64; 3], b: [f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}

#[inline]
fn dist2_pts(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

#[inline]
fn quad_edge_pt<const D: usize>(
    pa: [f64; D],
    pm: [f64; D],
    pb: [f64; D],
    w_a: f64,
    w_m: f64,
    w_b: f64,
) -> [f64; D] {
    let mut out = [0.0; D];
    for k in 0..D {
        out[k] = w_a * pa[k] + w_m * pm[k] + w_b * pb[k];
    }
    out
}

/// Estimates the largest chord/quadratic-to-surface sagitta/deviation (in metres) across boundary
/// facets when `eval` carries geometry surfaces/edges.
pub fn mesh_max_surface_deviation(mesh: &Mesh, labels: &LabelMap, eval: &Evaluated) -> Option<f64> {
    let has_outward_pml = eval
        .pml_regions()
        .iter()
        .any(|p| p.mode == PmlGrowMode::Outward);
    let mut edges_by_label: BTreeMap<i32, Vec<u32>> = BTreeMap::new();

    match mesh {
        Mesh::D3(cm) => {
            let cx = eval.complex();
            if cx.faces.is_empty() || cm.n_facets() == 0 {
                return None;
            }
            let project_face = |fid: u32, p: [f64; 3]| -> [f64; 3] {
                cx.facet_surface_hit(fid, p)
                    .map(|h| h.p)
                    .unwrap_or_else(|| cx.facet_project(fid, p))
            };
            let mut max_dev = 0.0_f64;
            let mut checked_any = false;
            for f in 0..cm.n_facets() {
                let fv = cm.facet(f);
                if fv.len() < 3 {
                    continue;
                }
                let flab = cm.facet_label[f];
                let fids = edges_by_label
                    .entry(flab)
                    .or_insert_with(|| labels.edges_of_label(flab));
                if fids.is_empty() {
                    continue;
                }
                let nfv = fv.len();
                let mut max_edge = 0.0_f64;
                for k in 0..nfv {
                    let pa = cm.points[fv[k] as usize];
                    let pb = cm.points[fv[(k + 1) % nfv] as usize];
                    max_edge = max_edge.max(dist3_pts(pa, pb));
                }
                let mut best_fid = None;
                let mut best_v_dist = f64::INFINITY;
                for &fid in fids.iter() {
                    let mut vd = 0.0_f64;
                    for &vi in fv {
                        let pt = cm.points[vi as usize];
                        let q = project_face(fid, pt);
                        vd = vd.max(dist3_pts(pt, q));
                    }
                    if vd < best_v_dist {
                        best_v_dist = vd;
                        best_fid = Some(fid);
                    }
                }
                let Some(fid) = best_fid else {
                    continue;
                };
                if has_outward_pml && max_edge > 0.0 && best_v_dist > 0.25 * max_edge {
                    // Skip extruded outward-PML outer wall facets whose label came from an inner box face.
                    continue;
                }
                checked_any = true;
                max_dev = max_dev.max(best_v_dist);

                let mut mids: [[f64; 3]; 4] = [[0.0; 3]; 4];
                let mut any_curved = false;
                for k in 0..nfv {
                    let va = fv[k];
                    let vb = fv[(k + 1) % nfv];
                    let pa = cm.points[va as usize];
                    let pb = cm.points[vb as usize];
                    if let Some(pm) = cm.edge_node(va, vb) {
                        any_curved = true;
                        if k < 4 {
                            mids[k] = pm;
                        }
                        for sample in [
                            pm,
                            quad_edge_pt(pa, pm, pb, 0.375, 0.75, -0.125),
                            quad_edge_pt(pa, pm, pb, -0.125, 0.75, 0.375),
                        ] {
                            let q = project_face(fid, sample);
                            max_dev = max_dev.max(dist3_pts(sample, q));
                        }
                    } else {
                        let mid = [
                            0.5 * (pa[0] + pb[0]),
                            0.5 * (pa[1] + pb[1]),
                            0.5 * (pa[2] + pb[2]),
                        ];
                        if k < 4 {
                            mids[k] = mid;
                        }
                        let q = project_face(fid, mid);
                        max_dev = max_dev.max(dist3_pts(mid, q));
                    }
                }
                if nfv == 3 {
                    let (p0, p1, p2) = (
                        cm.points[fv[0] as usize],
                        cm.points[fv[1] as usize],
                        cm.points[fv[2] as usize],
                    );
                    let cen = if any_curved {
                        let mut c = [0.0; 3];
                        for k in 0..3 {
                            c[k] = (4.0 / 9.0) * (mids[0][k] + mids[1][k] + mids[2][k])
                                - (1.0 / 9.0) * (p0[k] + p1[k] + p2[k]);
                        }
                        c
                    } else {
                        [
                            (p0[0] + p1[0] + p2[0]) / 3.0,
                            (p0[1] + p1[1] + p2[1]) / 3.0,
                            (p0[2] + p1[2] + p2[2]) / 3.0,
                        ]
                    };
                    let q = project_face(fid, cen);
                    max_dev = max_dev.max(dist3_pts(cen, q));
                } else if nfv == 4 {
                    let qn = [fv[0], fv[1], fv[2], fv[3]];
                    let cen = cm.quad_face_node(qn).unwrap_or_else(|| {
                        let mut c = [0.0; 3];
                        for &vi in fv {
                            let p = cm.points[vi as usize];
                            c[0] += 0.25 * p[0];
                            c[1] += 0.25 * p[1];
                            c[2] += 0.25 * p[2];
                        }
                        c
                    });
                    let q = project_face(fid, cen);
                    max_dev = max_dev.max(dist3_pts(cen, q));
                }
            }
            (checked_any && max_dev.is_finite()).then_some(max_dev)
        }
        Mesh::D2(cm) => {
            if eval.edges().is_empty() || cm.n_facets() == 0 {
                return None;
            }
            let closest_edge = |eid: u32, p: [f64; 2]| -> [f64; 2] {
                let (q, _) = eval.edge_closest(eid, [p[0], 0.0, p[1]]);
                [q[0], q[2]]
            };
            let mut max_dev = 0.0_f64;
            let mut checked_any = false;
            for f in 0..cm.n_facets() {
                let fv = cm.facet(f);
                if fv.len() < 2 {
                    continue;
                }
                let flab = cm.facet_label[f];
                let eids = edges_by_label
                    .entry(flab)
                    .or_insert_with(|| labels.edges_of_label(flab));
                if eids.is_empty() {
                    continue;
                }
                let (va, vb) = (fv[0], fv[1]);
                let pa = cm.points[va as usize];
                let pb = cm.points[vb as usize];
                let edge_len = dist2_pts(pa, pb);
                let mut best_eid = None;
                let mut best_v_dist = f64::INFINITY;
                for &eid in eids.iter() {
                    let da = dist2_pts(pa, closest_edge(eid, pa));
                    let db = dist2_pts(pb, closest_edge(eid, pb));
                    let vd = da.max(db);
                    if vd < best_v_dist {
                        best_v_dist = vd;
                        best_eid = Some(eid);
                    }
                }
                let Some(eid) = best_eid else {
                    continue;
                };
                if has_outward_pml && edge_len > 0.0 && best_v_dist > 0.25 * edge_len {
                    continue;
                }
                checked_any = true;
                max_dev = max_dev.max(best_v_dist);
                if let Some(pm) = cm.edge_node(va, vb) {
                    for sample in [
                        pm,
                        quad_edge_pt(pa, pm, pb, 0.375, 0.75, -0.125),
                        quad_edge_pt(pa, pm, pb, -0.125, 0.75, 0.375),
                    ] {
                        let q = closest_edge(eid, sample);
                        max_dev = max_dev.max(dist2_pts(sample, q));
                    }
                } else {
                    let mid = [0.5 * (pa[0] + pb[0]), 0.5 * (pa[1] + pb[1])];
                    let q = closest_edge(eid, mid);
                    max_dev = max_dev.max(dist2_pts(mid, q));
                }
            }
            (checked_any && max_dev.is_finite()).then_some(max_dev)
        }
    }
}

fn infer_mesher_provenance(
    eval: &Evaluated,
    labels: &LabelMap,
    plan: &MeshPlan,
    active_domains: Option<&[String]>,
    warnings: &[String],
) -> (String, String, Option<String>) {
    if eval.list.dim == 2 {
        let name = match plan.mesher {
            Mesher::Simple => "cdt2d",
            Mesher::Adaptive(_) => "adapt2d",
        };
        return (name.to_string(), name.to_string(), None);
    }

    let use_structured = plan.pml.is_structured(!eval.pml_regions().is_empty());
    if crate::meshing::uses_prismatic_stack_mesher_with_active(
        eval,
        plan,
        use_structured,
        active_domains,
    ) {
        return ("sheet3d".to_string(), "sheet3d".to_string(), None);
    }

    let mut fallback_reason = warnings.iter().find_map(|w| {
        w.strip_prefix("cdt3d fallback to lattice mesher: ")
            .map(str::to_string)
    });

    if let Some(plc) = eval.tagged_plc() {
        if !plc.tris.is_empty() {
            if let Some(reason) = fallback_reason.take() {
                return ("cdt3d".to_string(), "lattice".to_string(), Some(reason));
            }
            if let Err(wt_err) = plc.watertight_check() {
                return (
                    "cdt3d".to_string(),
                    "lattice".to_string(),
                    Some(format!("watertight_check failed: {wt_err}")),
                );
            }
            return ("cdt3d".to_string(), "cdt3d".to_string(), None);
        }
    }
    let _ = labels;
    ("lattice".to_string(), "lattice".to_string(), None)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn summarise_native_mesh(
    mesh: &Mesh,
    labels: &LabelMap,
    eval: &Evaluated,
    plan: &MeshPlan,
    adapt: Option<&AdaptReport>,
    pml_rep: Option<&PmlReport>,
    sizes: &[Option<f64>],
    base_warnings: &[String],
) -> MeshReport {
    summarise_native_mesh_with_bl(
        mesh,
        labels,
        eval,
        plan,
        adapt,
        pml_rep,
        None,
        sizes,
        base_warnings,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn summarise_native_mesh_with_bl(
    mesh: &Mesh,
    labels: &LabelMap,
    eval: &Evaluated,
    plan: &MeshPlan,
    adapt: Option<&AdaptReport>,
    pml_rep: Option<&PmlReport>,
    bl_rep: Option<&crate::meshing::bl3d::BlReport>,
    sizes: &[Option<f64>],
    base_warnings: &[String],
    active_domains: Option<&[String]>,
) -> MeshReport {
    let (dim, vertices, cells, facets, cell_labels, element_counts) = match mesh {
        Mesh::D2(cm) => {
            let mut counts = BTreeMap::new();
            for (ct, cnt) in cm.counts() {
                if cnt > 0 {
                    counts.insert(cell_type_key(ct).to_string(), cnt);
                }
            }
            (
                2,
                cm.n_points(),
                cm.n_cells(),
                cm.n_facets(),
                &cm.label,
                counts,
            )
        }
        Mesh::D3(cm) => {
            let mut counts = BTreeMap::new();
            for (ct, cnt) in cm.counts() {
                if cnt > 0 {
                    counts.insert(cell_type_key(ct).to_string(), cnt);
                }
            }
            (
                3,
                cm.n_points(),
                cm.n_cells(),
                cm.n_facets(),
                &cm.label,
                counts,
            )
        }
    };

    let domains = labels
        .domains
        .iter()
        .map(|d| DomainReport {
            id: d.id,
            name: d.name.clone(),
            cells: cell_labels.iter().filter(|&&l| l == d.id).count(),
            wave_size: sizes.get(d.region as usize).copied().flatten(),
        })
        .filter(|d| d.cells > 0 || d.wave_size.is_some())
        .collect();

    let adaptation = adapt.and_then(|r| {
        let (first, last) = (r.iters.first()?, r.iters.last()?);
        Some(AdaptSummary {
            iterations: r.iters.len(),
            converged: r.converged,
            capped: r.capped,
            q_min: last.q_min,
            cells_start: first.n_triangles,
            cells_end: last.n_triangles,
        })
    });

    let use_structured = plan.pml.is_structured(!eval.pml_regions().is_empty());
    let structured_layers = if use_structured {
        if let Some(pr) = pml_rep {
            if dim == 2 {
                Some(pr.layers.to_vec())
            } else {
                Some(pr.layers3.to_vec())
            }
        } else {
            let mut layers = vec![[0usize; 2]; dim];
            for p in eval.pml_regions() {
                let nz: Vec<usize> = (0..3).filter(|&a| p.sides[a] != 0).collect();
                if nz.len() == 1 {
                    let axis = if dim == 2 {
                        [0usize, 2].iter().position(|&a| a == nz[0])
                    } else {
                        Some(nz[0])
                    };
                    if let Some(a) = axis {
                        layers[a][(p.sides[nz[0]] > 0) as usize] =
                            (p.layers.round() as usize).max(1);
                    }
                }
            }
            Some(layers)
        }
    } else {
        None
    };

    let min_pml_scaled_jacobian = pml_rep.and_then(|pr| pr.min_pml_scaled_jacobian);
    let pml_warnings = collect_pml_warnings(eval);

    let mut warnings = base_warnings.to_vec();
    if dim == 2 {
        for rule in eval.size_rules() {
            let name = eval
                .list
                .features
                .iter()
                .find(|f| f.id == rule.feature)
                .map_or(String::new(), |f| f.name.clone());
            if rule.boundary_layers.is_some()
                || rule.first_layer.is_some()
                || rule.growth_ratio.is_some()
            {
                warnings.push(format!(
                    "size rule '{name}': boundary_layers/first_layer/growth_ratio apply to 3D surfaces and are ignored in 2D"
                ));
            }
            if rule.min_layers.is_some() && rule.entities.kind != geom::select::EntityKind::Regions
            {
                warnings.push(format!(
                    "size rule '{name}': min_layers in 2D applies only to `region(...)` selections and is ignored on edges/vertices"
                ));
            }
        }
    } else if dim == 3 {
        let use_structured = plan.pml.is_structured(!eval.pml_regions().is_empty());
        let honors_min_layers =
            crate::meshing::uses_prismatic_stack_mesher(eval, plan, use_structured);
        for rule in eval.size_rules() {
            let name = eval
                .list
                .features
                .iter()
                .find(|f| f.id == rule.feature)
                .map_or(String::new(), |f| f.name.clone());
            if rule.min_layers.is_some()
                && (!honors_min_layers || rule.entities.kind != geom::select::EntityKind::Regions)
            {
                warnings.push(format!(
                    "size rule '{name}': min_layers has no effect in the 3D lattice mesher and is ignored"
                ));
            } else if matches!(
                rule.entities.kind,
                geom::select::EntityKind::Regions | geom::select::EntityKind::Vertices
            ) && rule.max_dev.is_some()
            {
                warnings.push(format!(
                    "size rule '{name}': max_deviation applies to curved faces or edges, not to regions or vertices, and is ignored here"
                ));
            }
            if matches!(
                rule.entities.kind,
                geom::select::EntityKind::Edges | geom::select::EntityKind::Vertices
            ) && (rule.boundary_layers.is_some()
                || rule.first_layer.is_some()
                || rule.growth_ratio.is_some())
            {
                warnings.push(format!(
                    "size rule '{name}': boundary-layer extrusion applies to 3D faces or regions, not to edges or vertices, and is ignored here"
                ));
            }
        }
        if let Mesh::D3(cm) = mesh {
            for w in
                crate::meshing::geomdrive3::collect_3d_mesh_audit_warnings(cm, eval, labels, &[])
            {
                if !warnings.contains(&w) {
                    warnings.push(w);
                }
            }
        }
    }

    let want_qp = match mesh {
        Mesh::D3(cm) => !cm.qp_edges.is_empty(),
        Mesh::D2(cm) => !cm.qp_edges.is_empty(),
    } || plan.opts.singular_edges.as_deref() == Some("quarter_point");
    let curved = CurvedSummary::from_exchange_mesh(mesh, want_qp);

    let (dihedrals, metric_dihedrals, angles_2d) = match mesh {
        Mesh::D3(cm) => (
            mesh_dihedral_stats(cm),
            crate::mesh::quality::mesh_metric_dihedral_stats(
                cm,
                bl_rep.map(|r| r.cell_metrics.as_slice()),
            ),
            None,
        ),
        Mesh::D2(cm) => (None, None, mesh_angle_stats_2d(cm)),
    };
    let bl_clamped_fraction = bl_rep
        .filter(|r| r.total_bl_verts > 0)
        .map(|r| r.bl_clamped_fraction);
    let (mesher_requested, mesher_used, fallback_reason) =
        infer_mesher_provenance(eval, labels, plan, active_domains, &warnings);
    let max_surface_deviation = mesh_max_surface_deviation(mesh, labels, eval);

    MeshReport {
        dim,
        vertices,
        cells,
        facets,
        element_counts,
        domains,
        adaptation,
        structured_layers,
        min_pml_scaled_jacobian,
        pml_warnings,
        curved,
        dihedrals,
        metric_dihedrals,
        bl_clamped_fraction,
        angles_2d,
        mesher_requested: Some(mesher_requested),
        mesher_used: Some(mesher_used),
        fallback_reason,
        max_surface_deviation,
        warnings,
    }
}

/// Builds a [`MeshReport`] (including 2D/3D curved-element diagnostics) for a swept or extruded
/// [`Mesh`].
pub fn summarise_swept_mesh(
    mesh: &Mesh,
    labels: &LabelMap,
    eval: &Evaluated,
    curved: bool,
    base_warnings: &[String],
) -> MeshReport {
    let mut plan = MeshPlan::simple(1.0);
    plan.opts.curved = curved;
    let mut rep = summarise_native_mesh(mesh, labels, eval, &plan, None, None, &[], base_warnings);
    let sweep_tag = if eval.list.dim == 2 && rep.dim == 3 {
        "sweep2d"
    } else {
        "sweep3d"
    };
    rep.mesher_requested = Some(sweep_tag.to_string());
    rep.mesher_used = Some(sweep_tag.to_string());
    rep.fallback_reason = None;
    rep
}

/// Meshes `list` as `req` asks (any dimension) and reports what came out.
pub fn mesh_request(
    list: &FeatureList,
    req: &MeshRequest,
) -> Result<(MeshedGeom, MeshReport), String> {
    let empty = BTreeMap::new();
    mesh_request_with_assets(list, req, &empty)
}

/// Like [`mesh_request`], resolving `Op::ImportPlc` assets from `plc_assets`.
pub fn mesh_request_with_assets(
    list: &FeatureList,
    req: &MeshRequest,
    plc_assets: &BTreeMap<String, geom::surface3::TaggedPlc>,
) -> Result<(MeshedGeom, MeshReport), String> {
    let plan = req.plan();
    let (g, adapt, pml_rep, bl_rep) = match &req.waves {
        Some(w) => {
            let pml_relax = if req.resolved_pml_mode() == PmlModeRequest::Inline {
                w.pml_relax
            } else {
                1.0
            };
            let sz = PhysicsSizing {
                points_per_wavelength: w.points_per_wavelength,
                pml_relax,
                eigen_headroom: w.eigen_headroom,
            };
            crate::meshing::mesh_for_sizing_with_reports_and_assets(
                list, &plan, &w.sizing, &sz, plc_assets,
            )?
        }
        None => {
            let ev = crate::meshing::geomdrive::evaluate_with_assets(list, plc_assets)?;
            crate::meshing::mesh_evaluated_with_reports(ev, &plan)?
        }
    };
    let sizes: Vec<Option<f64>> = match &req.waves {
        Some(w) => {
            let use_structured = plan.pml.is_structured(!g.eval.pml_regions().is_empty());
            let sz = PhysicsSizing {
                points_per_wavelength: w.points_per_wavelength,
                pml_relax: if use_structured { 1.0 } else { w.pml_relax },
                eigen_headroom: w.eigen_headroom,
            };
            crate::meshing::wave_sizes_by_region(&g.eval, &g.labels, &w.sizing, &sz)?
                .into_iter()
                .map(|h| h.is_finite().then_some(h))
                .collect()
        }
        None => vec![],
    };
    let ex = g.into_exchange_mesh()?;
    let report = summarise_native_mesh_with_bl(
        &ex,
        &g.labels,
        &g.eval,
        &plan,
        adapt.as_ref(),
        pml_rep.as_ref(),
        bl_rep.as_ref(),
        &sizes,
        &g.warnings,
        None,
    );
    Ok((g, report))
}

/// Meshes `list` as `req` asks directly into an uncut mixed-cell [`Mesh`] (`Quad`, `Prism`, and `Hex`
/// preserved with zero eager simplex splitting).
pub fn mesh_request_native(
    list: &FeatureList,
    req: &MeshRequest,
) -> Result<NativeMeshTuple, String> {
    mesh_request_native_active(list, req, None)
}

/// Like [`mesh_request_native`], pre-filtering 3D meshing to `active_domains` when `Some`.
pub fn mesh_request_native_active(
    list: &FeatureList,
    req: &MeshRequest,
    active_domains: Option<&[String]>,
) -> Result<NativeMeshTuple, String> {
    let empty = BTreeMap::new();
    mesh_request_native_active_with_assets(list, req, active_domains, &empty)
}

/// Like [`mesh_request_native_active`], resolving `Op::ImportPlc` assets from `plc_assets`.
pub fn mesh_request_native_active_with_assets(
    list: &FeatureList,
    req: &MeshRequest,
    active_domains: Option<&[String]>,
    plc_assets: &BTreeMap<String, geom::surface3::TaggedPlc>,
) -> Result<NativeMeshTuple, String> {
    let plan = req.plan();
    match &req.waves {
        Some(w) => {
            let pml_relax = if req.resolved_pml_mode() == PmlModeRequest::Inline {
                w.pml_relax
            } else {
                1.0
            };
            let sz = PhysicsSizing {
                points_per_wavelength: w.points_per_wavelength,
                pml_relax,
                eigen_headroom: w.eigen_headroom,
            };
            crate::meshing::mesh_for_sizing_native_with_assets_and_active(
                list,
                &plan,
                &w.sizing,
                &sz,
                active_domains,
                plc_assets,
            )
        }
        None => {
            let ev = crate::meshing::geomdrive::evaluate_with_assets(list, plc_assets)?;
            crate::meshing::mesh_evaluated_native_report_with_active(ev, &plan, active_domains)
        }
    }
}

/// JSON Schema of [`MeshRequest`].
pub fn request_schema() -> Value {
    let mesher_schema = json!({
        "oneOf": [
            { "type": "object", "required": ["kind"], "additionalProperties": false, "properties": { "kind": { "const": "simple" } } },
            { "type": "object", "required": ["kind"], "additionalProperties": false, "properties": {
                "kind": { "const": "adaptive" },
                "scale": { "type": "number", "exclusiveMinimum": 0, "default": 1.0 },
                "grade": { "type": "number", "exclusiveMinimum": 0, "default": 0.4 },
                "max_cells": { "type": ["integer", "null"], "minimum": 1 }
            } }
        ]
    });
    let waves_schema = json!({
        "type": ["object", "null"],
        "required": ["sizing"],
        "additionalProperties": false,
        "properties": {
            "sizing": {
                "type": "object",
                "required": ["order", "headroom", "wavelengths"],
                "additionalProperties": false,
                "properties": {
                    "order": { "type": "integer", "minimum": 1 },
                    "headroom": { "type": "number", "exclusiveMinimum": 0 },
                    "wavelengths": { "type": "object", "additionalProperties": { "type": "number", "exclusiveMinimum": 0 } }
                }
            },
            "points_per_wavelength": { "type": ["number", "null"], "exclusiveMinimum": 0 },
            "pml_relax": { "type": "number", "minimum": 1, "default": 1.5 },
            "eigen_headroom": { "type": "number", "exclusiveMinimum": 0, "default": 1.5 }
        }
    });
    let mut props = serde_json::Map::new();
    props.insert("h".into(), json!({ "type": "number", "exclusiveMinimum": 0, "description": "global element size (m)" }));
    props.insert("max_dev".into(), json!({ "type": ["number", "null"], "exclusiveMinimum": 0, "description": "largest distance of a chord from a curved edge or face (m); default h / 50" }));
    props.insert("mesher".into(), mesher_schema);
    props.insert(
        "pml_mode".into(),
        json!({
            "type": "string",
            "enum": ["auto", "structured", "inline"],
            "default": "auto",
            "description": "how absorbing layers are meshed ('auto' [default], 'structured', or 'inline')"
        }),
    );
    props.insert(
        "structured_pml".into(),
        json!({
            "type": ["boolean", "null"],
            "description": "legacy alias for pml_mode (true -> 'structured', false -> 'inline')"
        }),
    );
    props.insert("curved".into(), json!({ "type": "boolean", "default": false, "description": "3D / curvilinear shells: quadratic (isoparametric) geometry for the cells on a curved surface" }));
    props.insert("geom_order".into(), json!({ "type": ["integer", "null"], "minimum": 1, "maximum": 8, "description": "optional high-order curved geometry polynomial order (1..=8; absent uses quadratic p = 2 when curved = true)" }));
    props.insert("gap_cells".into(), json!({ "type": ["number", "null"], "exclusiveMinimum": 0, "description": "3D sheet mesher: target number of cells across narrow coplanar gaps (multiplies 3D DOF/cell count by active z-slabs; pair with z_coarsen=true and/or max_z_slabs/dz_min to control memory)" }));
    props.insert("z_coarsen".into(), json!({ "type": "boolean", "default": false, "description": "3D sheet mesher: conforming pure-tetrahedral vertical coarsening away from sheet planes (recommended when using gap_cells)" }));
    props.insert("max_cells".into(), json!({ "type": ["integer", "null"], "minimum": 1, "description": "maximum number of cells allowed before aborting meshing" }));
    props.insert("dz_min".into(), json!({ "type": ["number", "null"], "exclusiveMinimum": 0, "description": "3D sheet mesher: floor on initial vertical z-slab thickness near sheet planes (m); controls vertical slab count alongside max_z_slabs" }));
    props.insert("max_z_slabs".into(), json!({ "type": ["integer", "null"], "minimum": 1, "description": "3D sheet mesher: maximum total number of horizontal z-slabs across active stack layers (bounds gap_cells * n_slabs cell multiplication)" }));
    props.insert("z_growth_ratio".into(), json!({ "type": ["number", "null"], "exclusiveMinimum": 1.0, "description": "3D sheet mesher: geometric growth ratio for z-slab thickness away from sheet planes (default 1.35)" }));
    props.insert("max_steiner_multiplier".into(), json!({ "type": ["integer", "null"], "minimum": 0, "description": "2D Ruppert refinement: cap on additional Steiner vertices as a multiple of initial vertices" }));
    props.insert("strict_mesh".into(), json!({ "type": "boolean", "default": true, "description": "fail meshing if 2D Ruppert refinement terminates early or drops unhealed collinear sliver triangles" }));
    props.insert("singular_edges".into(), json!({ "type": ["string", "null"], "enum": ["none", "quarter_point", null], "description": "3D sheet mesher: edge singularity enrichment ('none' or 'quarter_point')" }));
    props.insert("quarter_point_xi".into(), json!({ "type": ["number", "null"], "minimum": 0.25, "maximum": 0.5, "description": "3D sheet mesher: Barsoum quarter-point mid-edge parameter in [0.25, 0.50] (default 0.25)" }));
    props.insert("corner_grading".into(), json!({ "type": "boolean", "default": false, "description": "3D sheet mesher: radical corner grading toward sharp 2D sheet corners" }));
    props.insert("boundary_layers".into(), json!({ "type": ["integer", "null"], "minimum": 1, "description": "3D boundary-layer prism inflation: number of prism layers (>= 1) on exterior walls" }));
    props.insert("first_layer".into(), json!({ "type": ["number", "null"], "exclusiveMinimum": 0, "description": "3D boundary-layer prism inflation: thickness of the first prism layer in metres (> 0)" }));
    props.insert("growth_ratio".into(), json!({ "type": ["number", "null"], "minimum": 1.0, "description": "3D boundary-layer prism inflation: geometric growth ratio (>= 1.0) between consecutive layers (default 1.2)" }));
    props.insert("waves".into(), waves_schema);
    json!({
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": "nyx:mesh_request.v1",
        "title": "MeshRequest",
        "type": "object",
        "required": ["h", "mesher"],
        "additionalProperties": false,
        "properties": Value::Object(props)
    })
}

/// JSON Schema of [`MeshReport`].
pub fn report_schema() -> Value {
    json!({
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "$id": "nyx:mesh_report.v1",
        "title": "MeshReport",
        "type": "object",
        "required": ["dim", "vertices", "cells", "facets", "domains"],
        "additionalProperties": false,
        "properties": {
            "dim": { "enum": [2, 3] },
            "vertices": { "type": "integer", "minimum": 0 },
            "cells": { "type": "integer", "minimum": 0 },
            "facets": { "type": "integer", "minimum": 0 },
            "element_counts": {
                "type": "object",
                "additionalProperties": { "type": "integer", "minimum": 0 }
            },
            "domains": { "type": "array", "items": {
                "type": "object", "required": ["id", "name", "cells"], "additionalProperties": false,
                "properties": {
                    "id": { "type": "integer", "minimum": 1 },
                    "name": { "type": "string" },
                    "cells": { "type": "integer", "minimum": 0 },
                    "wave_size": { "type": ["number", "null"] }
                } } },
            "adaptation": { "type": ["object", "null"], "required": ["iterations", "converged", "capped", "q_min", "cells_start", "cells_end"], "additionalProperties": false,
                "properties": {
                    "iterations": { "type": "integer", "minimum": 0 },
                    "converged": { "type": "boolean" },
                    "capped": { "type": "boolean" },
                    "q_min": { "type": "number" },
                    "cells_start": { "type": "integer", "minimum": 0 },
                    "cells_end": { "type": "integer", "minimum": 0 }
                } },
            "structured_layers": { "type": ["array", "null"], "items": { "type": "array", "items": { "type": "integer", "minimum": 0 }, "minItems": 2, "maxItems": 2 } },
            "min_pml_scaled_jacobian": { "type": ["number", "null"] },
            "pml_warnings": { "type": "array", "items": { "type": "string" } },
            "curved": { "type": ["object", "null"], "required": ["edges", "cells", "min_scaled_jacobian"], "additionalProperties": false,
                "description": "the curved edges of a 3D mesh made with `curved`; absent for a straight-sided mesh",
                "properties": {
                    "edges": { "type": "integer", "minimum": 0 },
                    "cells": { "type": "integer", "minimum": 0 },
                    "min_scaled_jacobian": { "type": "number" },
                    "geom_order": { "type": ["integer", "null"], "minimum": 1, "maximum": 8 },
                    "downgraded_cells": { "type": "integer", "minimum": 0 },
                    "refined_cells": { "type": "integer", "minimum": 0 },
                    "inverted_cells": { "type": "integer", "minimum": 0 }
                } },
            "dihedrals": { "type": ["object", "null"], "required": ["min_deg", "max_deg", "sliver_count", "worst_cell_xyz"], "additionalProperties": false,
                "description": "3D dihedral angle quality summary across Tet/Prism/Hex cells (sliver threshold: min < 5 deg or max > 175 deg); absent on 2D meshes",
                "properties": {
                    "min_deg": { "type": "number" },
                    "max_deg": { "type": "number" },
                    "sliver_count": { "type": "integer", "minimum": 0 },
                    "worst_cell_xyz": { "type": "array", "items": { "type": "number" }, "minItems": 3, "maxItems": 3 }
                } },
            "metric_dihedrals": { "type": ["object", "null"], "required": ["min_deg", "max_deg", "sliver_count", "worst_cell_xyz"], "additionalProperties": false,
                "description": "3D anisotropic metric-space dihedral quality summary across mixed/BL meshes (Tet/Prism/Hex); absent when no prisms or BL metrics exist",
                "properties": {
                    "min_deg": { "type": "number" },
                    "max_deg": { "type": "number" },
                    "sliver_count": { "type": "integer", "minimum": 0 },
                    "worst_cell_xyz": { "type": "array", "items": { "type": "number" }, "minItems": 3, "maxItems": 3 }
                } },
            "bl_clamped_fraction": { "type": ["number", "null"], "minimum": 0, "maximum": 1, "description": "fraction of boundary-layer surface vertices whose stack height was clamped by medial clearance (<= 0.35 * d_medial); absent when BL inflation did not run" },
            "angles_2d": { "type": ["object", "null"], "required": ["min_deg", "max_deg", "poor_count", "worst_cell_xyz"], "additionalProperties": false,
                "description": "2D interior corner angle quality summary across Tri/Quad cells (poor threshold: angle < 10 deg or > 165 deg), with worst_cell_xyz in [x, 0, z] wafer coordinates; absent on 3D meshes",
                "properties": {
                    "min_deg": { "type": "number" },
                    "max_deg": { "type": "number" },
                    "poor_count": { "type": "integer", "minimum": 0 },
                    "worst_cell_xyz": { "type": "array", "items": { "type": "number" }, "minItems": 3, "maxItems": 3 }
                } },
            "mesher_requested": { "type": ["string", "null"] },
            "mesher_used": { "type": ["string", "null"] },
            "fallback_reason": { "type": ["string", "null"] },
            "max_surface_deviation": { "type": ["number", "null"], "minimum": 0 },
            "warnings": { "type": "array", "items": { "type": "string" }, "description": "requests the mesher could not honour; absent when none" }
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mesh::cells::{CellMesh, CellType};

    #[test]
    fn curved_summary_maps_tet_index_when_prisms_precede_tets() {
        // Cell 0 is a prism before Cell 1 (a curved QP tet): previously indexed `sm` by mixed cell index `c = 1` OOB.
        let cm = CellMesh::<3> {
            points: vec![
                [0.0, 0.0, -1.0],
                [1.0, 0.0, -1.0],
                [0.0, 1.0, -1.0],
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
            ],
            types: vec![CellType::Prism, CellType::Tet],
            offsets: vec![0, 6, 10],
            conn: vec![0, 1, 2, 3, 4, 5, 3, 4, 5, 6],
            label: vec![1, 1],
            facet_offsets: vec![0],
            facet_conn: Vec::new(),
            facet_label: Vec::new(),
            edge_nodes: vec![([3, 6], [0.02, 0.02, 0.25])],
            quad_face_nodes: Vec::new(),
            qp_edges: vec![[3, 6]],
            ho_geom: None,
        };
        let mut m = geom::model::Model::new_3d();
        let b = m.box_("dom", (-1.0, -1.0, -1.0), (1.0, 1.0, 1.0));
        m.overlay(&[("dom", b)]);
        let g = crate::meshing::mesh_model(&m.list, &MeshPlan::simple(2.0)).unwrap();
        let rep = summarise_native_mesh(
            &Mesh::D3(cm),
            &g.labels,
            &g.eval,
            &MeshPlan::simple(1.0),
            None,
            None,
            &[],
            &[],
        );
        let curved = rep.curved.expect("CurvedSummary present on QP tet");
        assert_eq!(curved.cells, 1);
        assert!(curved.min_scaled_jacobian > 0.0 && curved.min_scaled_jacobian <= 1.0);
    }

    #[test]
    fn curved_summary_from_mixed_mesh_handles_curved_tet_and_prism() {
        let cm = CellMesh::<3> {
            points: vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
                [0.25, 0.25, 2.0],
            ],
            types: vec![CellType::Prism, CellType::Tet],
            offsets: vec![0, 6, 10],
            conn: vec![0, 1, 2, 3, 4, 5, 3, 4, 5, 6],
            label: vec![1, 1],
            facet_offsets: vec![0],
            facet_conn: Vec::new(),
            facet_label: Vec::new(),
            edge_nodes: vec![([0, 1], [0.5, -0.05, 0.0]), ([3, 4], [0.5, -0.05, 1.0])],
            quad_face_nodes: Vec::new(),
            qp_edges: Vec::new(),
            ho_geom: None,
        };
        let md = MixedDiscretisation::from_cell_mesh(&cm).unwrap();
        let cs = CurvedSummary::from_mixed_mesh(&md).expect("CurvedSummary on curved Tet+Prism");
        assert_eq!(cs.edges, 2);
        assert_eq!(cs.cells, 2);
        assert!(cs.min_scaled_jacobian > 0.0 && cs.min_scaled_jacobian <= 1.0);
    }
}
