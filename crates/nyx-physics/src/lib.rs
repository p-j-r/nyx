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
pub mod error;
pub mod frame;
pub mod physics;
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
    audit_active_materials, materials_by_label_checked, tls_interface_from_material_name, tls_interfaces_from_spec,
    MaterialAudit, MaterialClampEvent,
};
pub use desc::*;
pub use diag::DiagBuilder;
pub use error::Error;
/// Native mixed-cell discretisation (`Tri`+`Quad` in 2D, `Tet`+`Prism`+`Hex` in 3D) without splitting structured cells.
pub use femcore::mesh::mixed::{FacetType, MixedDiscretisation};
/// The mesh a physics is given: the one native cell mesh, 2D or 3D (restructure phase 4, ADR 32 and 41; it was `SimplexMesh`).
pub use femcore::mesh::Mesh;
pub use frame::{FieldFrame, FRAME_KEY};
/// The numbering of unknowns (edges, P2 dofs) a kernel assembles on. Each solve builds its own from the `Mesh` with `discretise`. The type
/// is still the solver mesh of femcore, which the window uses until phase 7. Kernels name only `Mesh` and `Discretisation`.
pub type Discretisation = femcore::mesh::SimplexMesh;

/// The `Discretisation` a physics assembles on, made from the `Mesh` it was given (non-simplex cells are cut into simplices).
pub fn discretise(mesh: &Mesh) -> Result<Discretisation, Error> {
    mesh.discretise().map_err(Error::invalid)
}

/// Native mixed-cell discretisation made directly from `mesh` without splitting `Quad`, `Prism`, or `Hex` cells.
pub fn discretise_mixed(mesh: &Mesh) -> Result<MixedDiscretisation, Error> {
    mesh.discretise_mixed().map_err(Error::invalid)
}

/// Refuses a mesh with a NaN or infinite coordinate, naming the vertex and the axis, or an invalid
/// topology, orientation, facet incidence, or curved/quarter-point edge definition.
pub fn check_mesh(mesh: &Mesh) -> Result<(), Error> {
    if let Some((i, k)) = mesh.first_non_finite() {
        return Err(Error::NonFinite(format!(
            "the mesh has a non-finite coordinate (point {i}, axis {k}): NaN or infinity in the geometry"
        )));
    }
    let simplex = mesh.discretise().map_err(Error::invalid)?;
    simplex.check().map_err(|e| Error::invalid(e.to_string()))?;
    Ok(())
}
pub use physics::{Ctx, LabelResolver, Physics, TransferredField};
pub use registry::Registry;
pub use result::{
    cell_fields_back, cell_fields_of, cell_fields_of_with_order, push_mode_scalar, CellField, DiagnosticSeverity,
    DiagnosticWarning, Field, MixedToSimplexProjector, ModeScalarMeta, NumericalErrorBudget, Scalar, Solution,
    SolveResult, SolverDiagnostics, SpatialErrorEstimate,
};
pub use sensitivity::{
    ConstraintSpec, ContinuationStage, DesignParam, EvaluatedTopologyParam, OptimizeSense, OptimizeSpec,
    SensitivityObjective, SensitivityReport, SensitivityRequest, TrackedModeBasis,
};
pub use spec::{canonical_json, BcSpec, MaterialAssign, ProblemSpec, PropValue, StudySpec, FORMAT as PROBLEM_FORMAT};
pub use validate::{check_params, check_result_finite, validate_spec};
