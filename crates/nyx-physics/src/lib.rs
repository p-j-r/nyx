// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx-physics: the interface between nyx and a physics (ADR 25). A physics crate (`nyx-dfs`, `nyx-sms`, `nyx-ems`, ...) implements
//! `Physics`; the engine finds it in a `Registry`; the window, the MCP server and the mesher read only its descriptors.
//!
//! * `physics`: the `Physics` trait, `Ctx` (progress, cancel, imported fields; `TransferredField` for a field solved on another mesh, ADR 135)
//!   and `LabelResolver` (names to mesh labels)
//! * `spec`: the problem envelope (`ProblemSpec`, `StudySpec`, `BcSpec`, `MaterialAssign`) and `canonical_json` for exemplar files
//! * `desc`: descriptors of studies, conditions, properties, fields, couplings and the sizing hint
//! * `result`: `SolveResult`, `Solution`, `Field`, plain serialisable data
//! * `frame`: the frame (lateral, normal, propagation axes, absorbing domains) a result states for the analyses of its vector fields
//! * `cqed`: cross-crate result payloads (`CapacitanceMatrixData`, `InductanceMatrixData`, `CircuitRom`, `TlsMeta`, `DrivenPortData`)
//! * `validate`, `schema`: structural validation against the descriptors and JSON Schemas generated from them
//! * `decode`: typed parameters with the descriptor defaults, names and selectors resolved to mesh numbers (what every physics does first)
//! * `registry`: the physics a build contains; solve order of a one-way chain
//! * `error`: the error type, with `Cancelled`
//! * `contract`: helpers for the contract tests of every physics crate
//!
//! It depends on `femcore` for the mesh type and the progress handle, and on nothing else of nyx.

pub mod circuit;
pub mod contract;
pub mod cqed;
pub mod decode;
pub mod desc;
pub mod diag;
pub mod eme_basis;
pub mod error;
pub mod extensions;
pub mod frame;
pub mod hp_modal;
pub mod lumped;
pub mod physics;
pub mod prepared;
pub mod registry;
pub mod result;
pub mod schema;
pub mod sensitivity;
pub mod spec;
pub mod testkit;
pub mod validate;

pub use circuit::{
    validate_circuit_spec, CircuitBasisConfig, CircuitBranch, CircuitBranchKind, CircuitSpec, EigensolverKind,
    ExtendedBasis, FluxGrouping, GyratorCoupling, MutualInductance, SingularPolicy, SubsystemTree,
};
pub use cqed::{
    AdaptPassRecord, CapacitanceMatrixData, CellErrorIndicator, CircuitRom, DrivenPortData, ElectroAmrData,
    InductanceMatrixData, ModeEnergyRow, RomPort, TlsInterfaceSpec, TlsInterfaces, TlsMeta, CAPACITANCE_KEY,
    CELL_ERROR_KEY, CIRCUIT_ROM_KEY, DRIVEN_PORT_KEY, ELECTRO_AMR_KEY, INDUCTANCE_KEY, TLS_META_KEY,
};
pub use decode::{
    append_permittivity_provenance, audit_active_materials, describe_permittivity_choices, materials_by_label_checked,
    tls_interface_from_material_name, tls_interfaces_from_spec, MaterialAudit, MaterialClampEvent, PermittivityChoice,
};
pub use desc::*;
pub use diag::DiagBuilder;
pub use eme_basis::{EmeBasisSegment, EmeBasisSlice, EmeFieldBasis, EmeFieldEvaluator};
pub use error::Error;
pub use extensions::{
    DgtdData, DgtdFluxSpectrum, DgtdTimeSeries, EmeCascadeNode, EmeData, EmeInterfaceOverlap, EmeUniqueSliceSummary,
    PronyResonance, SolveExtensions, DGTD_DATA_KEY, EME_DATA_KEY,
};
/// Native mixed-cell discretisation (`Tri`+`Quad` in 2D, `Tet`+`Prism`+`Hex` in 3D) without splitting structured cells.
pub use femcore::mesh::mixed::{FacetType, MixedDiscretisation};
/// The mesh a physics is given: the one native cell mesh, 2D or 3D (restructure phase 4, ADR 32 and 41; it was `SimplexMesh`).
pub use femcore::mesh::Mesh;
pub use frame::{FieldFrame, FRAME_KEY};
pub use hp_modal::{HpFieldSpace, HpModalData, HpModalSolution};
pub use lumped::{
    branch_divergence_column, calibrate_airbridge_pi_network, compute_pad_weights, s_to_y_1port, s_to_y_2port,
    verify_branch_stamp_passive, y_to_s_1port, y_to_s_2port, AirbridgeCalibrationParams, BranchModel, LumpedBranch,
    PadProjection, TouchstoneNetwork,
};
/// The numbering of unknowns (edges, P2 dofs) a kernel assembles on. Each solve builds its own from the `Mesh` with `discretise`. The type
/// is still the solver mesh of femcore, which the window uses until phase 7. Kernels name only `Mesh` and `Discretisation`.
pub type Discretisation = femcore::mesh::SimplexMesh;

/// The pure-simplex [`Discretisation`] (`Tri` in 2D, `Tet` in 3D) built from `mesh`; fails on meshes with `Quad`, `Prism`, or `Hex` cells.
pub fn discretise(mesh: &Mesh) -> Result<Discretisation, Error> {
    mesh.discretise().map_err(Error::invalid)
}

/// Pure-simplex [`Discretisation`] helper for strictly simplex-only algorithms, returning
/// [`Error::Unsupported`] naming `feature` when `mesh` contains `Quad`, `Prism`, or `Hex` cells.
pub fn discretise_simplex_only(mesh: &Mesh, feature: &str) -> Result<Discretisation, Error> {
    if !mesh.is_pure_simplex() {
        return Err(Error::unsupported(format!(
            "{feature} requires a pure-simplex mesh without Quad, Prism, or Hex cells"
        )));
    }
    mesh.discretise().map_err(Error::invalid)
}

/// Native mixed-cell discretisation made directly from `mesh` without splitting `Quad`, `Prism`, or `Hex` cells.
pub fn discretise_mixed(mesh: &Mesh) -> Result<MixedDiscretisation, Error> {
    mesh.discretise_mixed().map_err(Error::invalid)
}

#[derive(Clone, Copy, Default)]
struct FaceIncidence {
    count: u8,
    cells: [(usize, i32); 2],
}

impl FaceIncidence {
    #[inline]
    fn push(&mut self, cell: usize, label: i32) {
        if (self.count as usize) < 2 {
            self.cells[self.count as usize] = (cell, label);
            self.count += 1;
        }
    }

    #[inline]
    fn as_slice(&self) -> &[(usize, i32)] {
        &self.cells[..self.count as usize]
    }
}

fn check_mixed_cell_mesh<const D: usize>(
    cm: &femcore::mesh::cells::CellMesh<D>,
    mixed: &MixedDiscretisation,
) -> Result<(), Error> {
    let mut seen_edge_nodes = std::collections::HashSet::with_capacity(cm.edge_nodes.len());
    for &(edge, pos) in &cm.edge_nodes {
        if let Some(axis) = pos.iter().position(|v| !v.is_finite()) {
            return Err(Error::NonFinite(format!(
                "the mesh has a non-finite curved edge midpoint on edge {:?}, axis {axis}",
                edge
            )));
        }
        if edge[0] == edge[1] || mixed.edge_index(edge[0], edge[1]).is_none() {
            return Err(Error::invalid(format!("curved edge {:?} does not belong to any cell in the mesh", edge)));
        }
        let key = [edge[0].min(edge[1]), edge[0].max(edge[1])];
        if !seen_edge_nodes.insert(key) {
            return Err(Error::invalid(format!("duplicate curved edge {:?}", edge)));
        }
    }
    let mut seen_qp = std::collections::HashSet::with_capacity(cm.qp_edges.len());
    for &qp in &cm.qp_edges {
        let Some(eid) = mixed.edge_index(qp[0], qp[1]) else {
            return Err(Error::invalid(format!("quarter-point edge {:?} does not belong to any cell in the mesh", qp)));
        };
        if mixed.edge_node(eid).is_none() {
            return Err(Error::invalid(format!("quarter-point edge {:?} has no matching curved edge_nodes entry", qp)));
        }
        let key = [qp[0].min(qp[1]), qp[0].max(qp[1])];
        if !seen_qp.insert(key) {
            return Err(Error::invalid(format!("duplicate quarter-point edge {:?}", qp)));
        }
    }
    for &(quad, pos) in &cm.quad_face_nodes {
        if let Some(axis) = pos.iter().position(|v| !v.is_finite()) {
            return Err(Error::NonFinite(format!(
                "the mesh has a non-finite curved quad-face node on {:?}, axis {axis}",
                quad
            )));
        }
        if D == 3 && mixed.quad_face_index(quad).is_none() {
            return Err(Error::invalid(format!("curved quad face {:?} does not belong to any cell in the mesh", quad)));
        }
    }
    for c in 0..cm.n_cells() {
        let m = cm.measure(c);
        if !(m.is_finite() && m > 0.0) {
            return Err(Error::invalid(format!("cell {c} ({:?}): non-positive measure {m:e}", cm.types[c])));
        }
        if !mixed.cell_is_qp(c)
            && (mixed.cell_is_curved(c)
                || !matches!(cm.types[c], femcore::mesh::cells::CellType::Tri | femcore::mesh::cells::CellType::Tet))
        {
            let sj = femcore::meshing::pml_geom::mixed_cell_scaled_jacobian_min(cm, mixed, c);
            if !(sj.is_finite() && sj > 0.0) {
                return Err(Error::invalid(format!(
                    "cell {c} ({:?}): inverted (min scaled Jacobian {sj:e})",
                    cm.types[c]
                )));
            }
        }
    }
    let mut seen_facets = std::collections::HashMap::with_capacity(cm.n_facets());
    let mut tag_roles: std::collections::HashMap<i32, (bool, bool)> = std::collections::HashMap::new();
    if D == 2 {
        let mut edge_inc = vec![FaceIncidence::default(); mixed.edges.len()];
        for (c, &lab) in cm.label.iter().enumerate().take(cm.n_cells()) {
            for &eid in mixed.cell_edge_ids(c) {
                edge_inc[eid as usize].push(c, lab);
            }
        }
        for f in 0..cm.n_facets() {
            let fv = cm.facet(f);
            let key = femcore::mesh::cells::facet_key(fv);
            let lab = cm.facet_label[f];
            if let Some(prev) = seen_facets.insert(key, lab) {
                return Err(Error::invalid(format!(
                    "duplicate labelled facet {f} ({:?}) with labels {prev} and {lab}",
                    fv
                )));
            }
            if let Some(eid) = mixed.edge_index(fv[0], fv[1]) {
                let cs = edge_inc[eid].as_slice();
                let role = tag_roles.entry(lab).or_insert((false, false));
                if cs.len() == 2 && cs[0].1 == cs[1].1 {
                    role.0 = true;
                } else {
                    role.1 = true;
                }
                if role.0 && role.1 {
                    return Err(Error::invalid(format!(
                        "inconsistent facet label {lab}: label {lab} mixes interior same-domain sheet and non-sheet facets"
                    )));
                }
            }
        }
    } else {
        let mut tri_inc = vec![FaceIncidence::default(); mixed.tri_faces.len()];
        let mut quad_inc = vec![FaceIncidence::default(); mixed.quad_faces.len()];
        for (c, &lab) in cm.label.iter().enumerate().take(cm.n_cells()) {
            for &tf in mixed.cell_tri_face_ids(c) {
                tri_inc[tf as usize].push(c, lab);
            }
            for &qf in mixed.cell_quad_face_ids(c) {
                quad_inc[qf as usize].push(c, lab);
            }
        }
        for f in 0..cm.n_facets() {
            let fv = cm.facet(f);
            let key = femcore::mesh::cells::facet_key(fv);
            let lab = cm.facet_label[f];
            if let Some(prev) = seen_facets.insert(key, lab) {
                return Err(Error::invalid(format!(
                    "duplicate labelled facet {f} ({:?}) with labels {prev} and {lab}",
                    fv
                )));
            }
            let cs = if fv.len() == 3 {
                mixed.tri_face_index([fv[0], fv[1], fv[2]]).map(|i| tri_inc[i].as_slice())
            } else {
                mixed.quad_face_index([fv[0], fv[1], fv[2], fv[3]]).map(|i| quad_inc[i].as_slice())
            };
            if let Some(cs) = cs {
                let role = tag_roles.entry(lab).or_insert((false, false));
                if cs.len() == 2 && cs[0].1 == cs[1].1 {
                    role.0 = true;
                } else {
                    role.1 = true;
                }
                if role.0 && role.1 {
                    return Err(Error::invalid(format!(
                        "inconsistent facet label {lab}: label {lab} mixes interior same-domain sheet and non-sheet facets"
                    )));
                }
            }
        }
    }
    Ok(())
}

/// Validates `mesh` reusing an already constructed [`MixedDiscretisation`].
pub(crate) fn check_mesh_with_mixed(mesh: &Mesh, mixed: &MixedDiscretisation) -> Result<(), Error> {
    if let Some((i, k)) = mesh.first_non_finite() {
        return Err(Error::NonFinite(format!(
            "the mesh has a non-finite coordinate (point {i}, axis {k}): NaN or infinity in the geometry"
        )));
    }
    mixed.validate_conforming().map_err(Error::invalid)?;
    match mesh {
        Mesh::D2(cm) => check_mixed_cell_mesh(cm, mixed)?,
        Mesh::D3(cm) => check_mixed_cell_mesh(cm, mixed)?,
    }
    Ok(())
}

/// Refuses a mesh with a NaN or infinite coordinate, naming the vertex and the axis, or an invalid
/// topology, orientation, facet incidence, or curved/quarter-point edge definition.
pub fn check_mesh(mesh: &Mesh) -> Result<(), Error> {
    if let Some((i, k)) = mesh.first_non_finite() {
        return Err(Error::NonFinite(format!(
            "the mesh has a non-finite coordinate (point {i}, axis {k}): NaN or infinity in the geometry"
        )));
    }
    let mixed = mesh.discretise_mixed().map_err(Error::invalid)?;
    check_mesh_with_mixed(mesh, &mixed)
}
pub use physics::{Ctx, LabelResolver, Physics, TransferredField};
pub use prepared::PreparedMesh;
pub use registry::Registry;
pub use result::{
    cell_fields_back, cell_fields_of, cell_fields_of_with_order, push_mode_scalar, CellField, DiagnosticSeverity,
    DiagnosticWarning, Field, ModeScalarMeta, NumericalErrorBudget, Scalar, Solution, SolveResult, SolverDiagnostics,
    SpatialErrorEstimate,
};
pub use sensitivity::{
    ConstraintSpec, ContinuationStage, DesignParam, EvaluatedTopologyParam, OptimizeSense, OptimizeSpec,
    SensitivityObjective, SensitivityReport, SensitivityRequest, TrackedModeBasis,
};
pub use spec::{canonical_json, BcSpec, MaterialAssign, ProblemSpec, PropValue, StudySpec, FORMAT as PROBLEM_FORMAT};
pub use validate::{check_params, check_result_finite, check_result_finite_mixed, validate_spec};

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::mesh::cells::{CellMesh, CellType};

    #[test]
    fn check_mesh_validates_native_mixed_cells_without_simplex_splitting() {
        // Valid 3D Hex + Prism sharing an interior labelled quad interface
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [1.0, 1.0, 1.0],
            [0.0, 1.0, 1.0],
            [2.0, 0.0, 0.0],
            [2.0, 0.0, 1.0],
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
        cm.push_facet(&[1, 2, 6, 5], 10); // interior interface quad facet
        cm.push_facet(&[0, 3, 7, 4], 1);
        check_mesh(&Mesh::D3(cm.clone())).expect("valid conforming Hex+Prism mesh must pass check_mesh");

        // Non-conforming Tet touching half of the Hex's x=1 quad face must fail
        let mut non_conf = CellMesh::<3>::new();
        non_conf.points = cm.points.clone();
        non_conf.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        non_conf.push_cell(CellType::Tet, &[1, 8, 2, 5], 2);
        assert!(check_mesh(&Mesh::D3(non_conf)).is_err(), "non-conforming Tri-to-Quad contact must fail");

        // Inverted 2D Quad must fail
        let mut inv2 = CellMesh::<2>::new();
        inv2.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        inv2.push_cell(CellType::Quad, &[0, 3, 2, 1], 1);
        assert!(check_mesh(&Mesh::D2(inv2)).is_err(), "inverted Quad must fail");

        // Inconsistent facet label mixing same-domain interior sheet and exterior boundary must fail
        let mut bad_tag = CellMesh::<2>::new();
        bad_tag.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        bad_tag.push_cell(CellType::Tri, &[0, 1, 2], 1);
        bad_tag.push_cell(CellType::Tri, &[0, 2, 3], 1);
        bad_tag.push_facet(&[0, 2], 7); // same-domain interior sheet
        bad_tag.push_facet(&[0, 1], 7); // exterior boundary with same label 7
        assert!(check_mesh(&Mesh::D2(bad_tag)).is_err(), "mixed sheet and boundary facet tag must fail");
    }

    #[test]
    fn prepared_mesh_reuses_mixed_discretisation_and_skips_it_in_geometry_only_mode() {
        let mut cm = CellMesh::<2>::new();
        cm.points = vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]];
        cm.push_cell(CellType::Tri, &[0, 1, 2], 1);
        cm.push_cell(CellType::Tri, &[0, 2, 3], 1);
        let mesh = Mesh::D2(cm);

        let pm_geom = PreparedMesh::from_mesh(mesh.clone());
        pm_geom.check_geometry_only().unwrap();
        assert_eq!(pm_geom.mixed_build_count(), 0);
        assert!(!pm_geom.is_validated());

        let pm = PreparedMesh::from_mesh(mesh);
        let pinned = pm.check_and_mixed().unwrap();
        assert_eq!(pm.mixed_build_count(), 1);
        assert!(pm.is_validated());
        pm.check().unwrap();
        let again = pm.check_and_mixed().unwrap();
        assert_eq!(pm.mixed_build_count(), 1);
        assert!(std::sync::Arc::ptr_eq(&pinned, &again));
    }
}
