// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The `Physics` trait: everything the rest of nyx may ask of a physics (restructure plan, section 2; ADR 25).
//!
//! Only plain data crosses the trait: descriptors and specs are serde values, meshes and fields are flat arrays. That keeps a
//! separate-process plug-in possible later without changing the interface. The assemble, solve and fields stages of a kernel
//! stay inside the physics crate (ADR 9) and are public API of that crate; the trait is the uniform entry the engine uses.

use crate::desc::{BcDesc, FieldDesc, FieldLink, ParamDesc, PropDesc, Sizing, StudyDesc};
use crate::error::Error;
use crate::result::SolveResult;
use crate::sensitivity::{SensitivityReport, SensitivityRequest};
use crate::spec::ProblemSpec;
use crate::Mesh;
use femcore::progress::Progress;
use std::collections::BTreeMap;
use std::sync::Arc;

/// Turns the names of a problem (`geom` region names and boundary selectors) into the integer labels of the mesh being solved.
/// Domains and boundaries are numbered from 1 (restructure phase 2). The engine implements it over the meshed geometry; a test
/// implements it over a table.
pub trait LabelResolver {
    /// The domain labels of a region name or a pattern of names (`sapphire*`).
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error>;
    /// The boundary labels a selector picks (`outer & plane(x = 0)`).
    fn boundaries(&self, selector: &str) -> Result<Vec<i32>, Error>;
    /// Optional 1-based boundary label -> physical metal film thickness `t_m` (m) for finite-thickness `Op::Sheet` facets.
    fn sheet_thickness_m(&self) -> BTreeMap<i32, f64> {
        BTreeMap::new()
    }
    /// Optional 1-based boundary label -> substrate over-etch trench depth `t_e` (m) for etched `Op::Sheet` facets.
    fn sheet_etch_depth_m(&self) -> BTreeMap<i32, f64> {
        BTreeMap::new()
    }
}

/// A field another physics exported, kept on the mesh it was solved on (per-physics meshing, ADR 135). The engine fills
/// `Ctx::transferred_inputs` with one per imported role whenever the exporting physics was solved on a different mesh, and still puts the
/// field sampled at the dofs of the importing mesh into `Ctx::inputs`, so a kernel that only reads `inputs` keeps working unchanged. A kernel
/// that wants the exact source (to sample it at its own quadrature points, or per cell across an interface) reads this.
#[derive(Clone, Debug)]
pub struct TransferredField {
    /// the physics that exported it and the field name (`dfs`, `T`)
    pub physics: String,
    pub field: String,
    /// the mesh the field was solved on
    pub mesh: Arc<Mesh>,
    /// the simplex discretisation of `mesh` the values number (until Stage 3C removal)
    pub discretisation: Option<Arc<crate::Discretisation>>,
    /// native mixed discretisation of `mesh` (`None` builds/resolves on demand)
    pub mixed_discretisation: Option<Arc<crate::MixedDiscretisation>>,
    /// canonical domain and boundary names of `mesh` (the `geom` names of `LabelMap`), by label
    pub domain_names: BTreeMap<i32, String>,
    pub boundary_names: BTreeMap<i32, String>,
    /// the element order of the values (1 or 2)
    pub order: usize,
    /// components per dof (1 for a scalar)
    pub components: usize,
    /// one value per dof of `mesh` at `order`, `components` interleaved per dof
    pub values: Vec<f64>,
    /// the un-averaged per-cell fields of the same solution, when it has them
    pub cell_fields: Vec<crate::result::CellField>,
}

impl TransferredField {
    /// Whether `mesh` is the mesh the field lives on (same vertices, cells and labels): the zero-cost path where no transfer is needed.
    pub fn is_same_mesh(&self, mesh: &Mesh) -> bool {
        femcore::transfer::same_exchange_mesh(&self.mesh, mesh)
    }

    fn source(&self) -> Result<Arc<crate::Discretisation>, Error> {
        match &self.discretisation {
            Some(d) => Ok(d.clone()),
            None => Ok(Arc::new(crate::discretise(&self.mesh)?)),
        }
    }

    pub fn infer_mixed_source_space(
        &self,
        src: &crate::MixedDiscretisation,
    ) -> (femcore::fem_mixed::LagrangeSpace, femcore::fem_mixed::MixedLagrangeDofMap) {
        use femcore::fem_mixed::{LagrangeSpace, MixedLagrangeDofMap};
        if self.order <= 1 {
            let dm = MixedLagrangeDofMap::new(src, LagrangeSpace::Order1);
            return (LagrangeSpace::Order1, dm);
        }
        let ncomp = self.components.max(1);
        let dm_ser = MixedLagrangeDofMap::new(src, LagrangeSpace::Order2Serendipity);
        if self.values.len() == dm_ser.n_dofs * ncomp {
            return (LagrangeSpace::Order2Serendipity, dm_ser);
        }
        let dm_ten = MixedLagrangeDofMap::new(src, LagrangeSpace::Order2Tensor);
        if self.values.len() == dm_ten.n_dofs * ncomp {
            return (LagrangeSpace::Order2Tensor, dm_ten);
        }
        (LagrangeSpace::Order2Serendipity, dm_ser)
    }

    /// Returns the source [`crate::MixedDiscretisation`], reusing `self.mixed_discretisation` when provided or
    /// discretising `self.mesh` natively.
    pub fn source_mixed(&self) -> Result<Arc<crate::MixedDiscretisation>, Error> {
        if let Some(m) = &self.mixed_discretisation {
            return Ok(m.clone());
        }
        crate::discretise_mixed(&self.mesh).map(Arc::new)
    }

    /// The field at the local nodes of every cell of `target` (`nloc(order)` per cell, `components` interleaved), each node read only in
    /// source cells of the same canonical domain as its target cell (`target_domains`). `found` marks the nodes a source cell was found for.
    pub fn sample_cell_nodes(
        &self,
        target: &crate::Discretisation,
        target_domains: &BTreeMap<i32, String>,
        order: usize,
    ) -> Result<femcore::transfer::Sampled, Error> {
        use femcore::transfer::{SourceField, SourceMesh, TransferIndex, TransferOptions};
        let src = self.source()?;
        let index = TransferIndex::new(SourceMesh::Simplex(&src), &self.domain_names, TransferOptions::default())
            .map_err(|e| Error::invalid(e.to_string()))?;
        let field = SourceField::Nodal { values: &self.values, ncomp: self.components.max(1), order: self.order };
        index.sample_cell_nodes(&field, target, target_domains, order).map_err(|e| Error::invalid(e.to_string()))
    }

    /// The field at the dofs of `target` (`order`, `components` interleaved per dof): per-cell domain-filtered samples averaged at each dof.
    pub fn sample_dofs(
        &self,
        target: &crate::Discretisation,
        target_domains: &BTreeMap<i32, String>,
        order: usize,
    ) -> Result<femcore::transfer::Sampled, Error> {
        use femcore::transfer::{SourceField, SourceMesh, TransferIndex, TransferOptions};
        let src = self.source()?;
        let index = TransferIndex::new(SourceMesh::Simplex(&src), &self.domain_names, TransferOptions::default())
            .map_err(|e| Error::invalid(e.to_string()))?;
        let field = SourceField::Nodal { values: &self.values, ncomp: self.components.max(1), order: self.order };
        index.sample_dofs(&field, target, target_domains, order).map_err(|e| Error::invalid(e.to_string()))
    }

    /// The field at the padded local Lagrange nodes of every cell of native [`crate::MixedDiscretisation`] `target`,
    /// filtered by canonical domain.
    pub fn sample_cell_nodes_mixed(
        &self,
        target: &crate::MixedDiscretisation,
        target_domains: &BTreeMap<i32, String>,
        space: femcore::fem_mixed::LagrangeSpace,
    ) -> Result<femcore::transfer::Sampled, Error> {
        use femcore::transfer::{SourceField, SourceMesh, TransferIndex, TransferOptions};
        let src = self.source_mixed()?;
        let (src_space, src_dm) = self.infer_mixed_source_space(&src);
        let index = TransferIndex::new(SourceMesh::Mixed(&src), &self.domain_names, TransferOptions::default())
            .map_err(|e| Error::invalid(e.to_string()))?;
        let field = SourceField::MixedNodal {
            dofs: &src_dm,
            space: src_space,
            values: &self.values,
            ncomp: self.components.max(1),
        };
        index.sample_cell_nodes_mixed(&field, target, target_domains, space).map_err(|e| Error::invalid(e.to_string()))
    }

    /// The field at the Lagrange DOFs of native [`crate::MixedDiscretisation`] `target`, filtered by canonical domain.
    pub fn sample_dofs_mixed(
        &self,
        target: &crate::MixedDiscretisation,
        target_domains: &BTreeMap<i32, String>,
        space: femcore::fem_mixed::LagrangeSpace,
    ) -> Result<femcore::transfer::Sampled, Error> {
        use femcore::transfer::{SourceField, SourceMesh, TransferIndex, TransferOptions};
        let src = self.source_mixed()?;
        let (src_space, src_dm) = self.infer_mixed_source_space(&src);
        let index = TransferIndex::new(SourceMesh::Mixed(&src), &self.domain_names, TransferOptions::default())
            .map_err(|e| Error::invalid(e.to_string()))?;
        let field = SourceField::MixedNodal {
            dofs: &src_dm,
            space: src_space,
            values: &self.values,
            ncomp: self.components.max(1),
        };
        index.sample_dofs_mixed(&field, target, target_domains, space).map_err(|e| Error::invalid(e.to_string()))
    }

    /// The field at degree-`degree` mixed quadrature points of every cell of native [`crate::MixedDiscretisation`] `target`,
    /// filtered by canonical domain.
    pub fn sample_quadrature_mixed(
        &self,
        target: &crate::MixedDiscretisation,
        target_domains: &BTreeMap<i32, String>,
        degree: usize,
    ) -> Result<femcore::transfer::MixedQuadratureSampled, Error> {
        use femcore::transfer::{SourceField, SourceMesh, TransferIndex, TransferOptions};
        let src = self.source_mixed()?;
        let (src_space, src_dm) = self.infer_mixed_source_space(&src);
        let index = TransferIndex::new(SourceMesh::Mixed(&src), &self.domain_names, TransferOptions::default())
            .map_err(|e| Error::invalid(e.to_string()))?;
        let field = SourceField::MixedNodal {
            dofs: &src_dm,
            space: src_space,
            values: &self.values,
            ncomp: self.components.max(1),
        };
        index.sample_quadrature_mixed(&field, target, target_domains, degree).map_err(|e| Error::invalid(e.to_string()))
    }
}

/// What a solve may use besides the mesh and the problem: the label resolver, progress and cancellation, and the fields that other
/// physics exported earlier in a one-way chain.
pub struct Ctx<'a> {
    pub resolver: &'a dyn LabelResolver,
    pub progress: Arc<Progress>,
    /// the material files a problem can name (`MaterialAssign::Named`); `None` where there are none (a unit test)
    pub library: Option<Arc<femcore::material::Library>>,
    /// the free-space wavelength (m) of the study, for materials given as optical models (the engine derives it from the frequency of the study)
    pub wavelength: Option<f64>,
    /// the reference frequency (Hz) of the study, for microwave/RF dielectric and superconducting models
    pub frequency: Option<f64>,
    /// the reference temperature (K) of the study, for temperature-dependent thermal, dielectric and thermo-optic models
    pub temperature: Option<f64>,
    /// imported fields by role (`temperature`), values per dof, from physics that ran before this one
    pub inputs: BTreeMap<String, Vec<f64>>,
    /// imported fields by role that were solved on another mesh (per-physics meshing, ADR 135), with that mesh; empty when every physics of
    /// the chain shares one mesh. `inputs` still holds the same roles sampled on this solve's mesh
    pub transferred_inputs: BTreeMap<String, TransferredField>,
    /// optional immutable prepared mesh handle sharing one-time validation & cached `MixedDiscretisation`
    pub prepared_mesh: Option<Arc<crate::PreparedMesh>>,
    /// whether the caller needs un-averaged per-cell `Solution::cell_fields` (`false` skips building them on `save_fields: false` / sweeps without cell-field consumers)
    pub compute_cell_fields: bool,
    /// all imported fields per role with exporter scale factors (used by multi-source `CombineOp::Sum` importers such as `heat_source`)
    pub input_lists: BTreeMap<String, Vec<(Vec<f64>, f64)>>,
    /// all cross-mesh imported fields per role with exporter scale factors (multi-source `CombineOp::Sum`, ADR 135)
    pub transferred_input_lists: BTreeMap<String, Vec<(TransferredField, f64)>>,
    /// optional raw CAD feature list for conformal FDTD subpixel discretization without tessellation (`PCBC-11`)
    pub geom_feature_list: Option<femcore::geom::model::FeatureList>,
    /// optional mesh-free M-layer planar model bundle (`Phase 1` planar MoM/BEM without 3D tetrahedra)
    pub planar_model: Option<Arc<femcore::planar::PlanarModel>>,
}

impl<'a> Ctx<'a> {
    pub fn new(resolver: &'a dyn LabelResolver) -> Ctx<'a> {
        Ctx {
            resolver,
            progress: Progress::new(),
            library: None,
            wavelength: None,
            frequency: None,
            temperature: None,
            inputs: BTreeMap::new(),
            transferred_inputs: BTreeMap::new(),
            prepared_mesh: None,
            compute_cell_fields: true,
            input_lists: BTreeMap::new(),
            transferred_input_lists: BTreeMap::new(),
            geom_feature_list: None,
            planar_model: None,
        }
    }

    /// Returns a matching [`PreparedMesh`] from `self.prepared_mesh` or wraps and caches `mesh`.
    pub fn ensure_prepared(&mut self, mesh: &Mesh) -> Arc<crate::PreparedMesh> {
        if let Some(existing) = &self.prepared_mesh {
            if std::ptr::eq(Arc::as_ptr(existing.mesh()), mesh as *const Mesh)
                || femcore::transfer::same_exchange_mesh(existing.mesh(), mesh)
            {
                return existing.clone();
            }
        }
        let prepared = Arc::new(crate::PreparedMesh::from_mesh(mesh.clone()));
        self.prepared_mesh = Some(prepared.clone());
        prepared
    }

    /// `Err(Cancelled)` when the run was cancelled; kernels call it between stages.
    pub fn check(&self) -> Result<(), Error> {
        if self.progress.is_cancelled() {
            Err(Error::Cancelled)
        } else {
            Ok(())
        }
    }
}

pub trait Physics: Send + Sync {
    /// The three-letter code (ADR 12): `dfs`, `sms`, `ems`.
    fn id(&self) -> &'static str;
    fn name(&self) -> &'static str;

    /// The kinds of study, with their parameters and the dimensions they run in.
    fn studies(&self) -> Vec<StudyDesc>;
    /// The boundary and domain conditions, with their parameters.
    fn bc_kinds(&self) -> Vec<BcDesc>;
    /// The material properties the physics reads (name, unit, form, which study needs it).
    fn properties(&self) -> Vec<PropDesc>;
    /// Physics-level options shared by its studies (`ProblemSpec::params`), for example the plane assumption of a 2D solid.
    fn params(&self) -> Vec<ParamDesc>;
    /// The fields a study produces, with their components in wafer axes.
    fn fields(&self, study: &str) -> Vec<FieldDesc>;
    /// Fields other physics may import (one-way chains only in version 1).
    fn exports(&self) -> Vec<FieldLink>;
    /// Fields this physics takes from other physics (for example `sms` takes a temperature).
    fn imports(&self) -> Vec<FieldLink>;
    /// Exports produced when running a specific `study` (defaults to [`Self::exports`]).
    fn study_exports(&self, _study: &str) -> Vec<FieldLink> {
        self.exports()
    }
    /// Imports consumed when running a specific `study` (defaults to [`Self::imports`]).
    fn study_imports(&self, _study: &str) -> Vec<FieldLink> {
        self.imports()
    }
    /// Exports produced for a concrete problem envelope and material library (defaults to [`Self::study_exports`]).
    fn spec_exports(&self, spec: &ProblemSpec, _library: Option<&Arc<femcore::material::Library>>) -> Vec<FieldLink> {
        self.study_exports(&spec.study.kind)
    }

    /// Checks the physics-specific part of a problem against `mesh`; the structural checks against the descriptors are `validate_spec`.
    fn validate(&self, spec: &ProblemSpec, mesh: &Mesh) -> Result<(), Error>;
    /// Cached variant of [`Physics::validate`] taking an immutable [`PreparedMesh`].
    fn validate_prepared(&self, spec: &ProblemSpec, mesh: &crate::PreparedMesh) -> Result<(), Error> {
        self.validate(spec, mesh.mesh())
    }
    /// What the mesher needs to size the elements before any solution exists.
    fn sizing(&self, spec: &ProblemSpec, library: Option<&Arc<femcore::material::Library>>) -> Sizing;
    /// Solves the problem on `mesh`.
    fn solve(&self, mesh: &Mesh, spec: &ProblemSpec, ctx: &mut Ctx) -> Result<SolveResult, Error>;
    /// Cached variant of [`Physics::solve`] taking an immutable [`PreparedMesh`].
    fn solve_prepared(
        &self,
        mesh: &Arc<crate::PreparedMesh>,
        spec: &ProblemSpec,
        ctx: &mut Ctx,
    ) -> Result<SolveResult, Error> {
        ctx.prepared_mesh = Some(mesh.clone());
        self.solve(mesh.mesh(), spec, ctx)
    }

    /// Evaluates a scalar design objective and its exact discrete adjoint / eigenvalue gradients
    /// on `mesh` with respect to [`SensitivityRequest::params`] (ADR 142).
    fn sensitivity(
        &self,
        _mesh: &Mesh,
        _spec: &ProblemSpec,
        _ctx: &mut Ctx,
        _req: &SensitivityRequest,
    ) -> Result<SensitivityReport, Error> {
        Err(Error::Unsupported(format!("physics '{}' does not implement adjoint sensitivities", self.id())))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use femcore::fem_mixed::{cell_measure_mixed, quad_rule_mixed, LagrangeSpace};
    use femcore::mesh::cells::{CellMesh, CellType};
    use femcore::mesh::MixedDiscretisation;

    fn mixed_3d_block_cm() -> CellMesh<3> {
        let mut cm = CellMesh::<3>::new();
        cm.points = vec![
            [0.0, 0.0, 0.0],  // 0
            [1.0, 0.0, 0.0],  // 1
            [1.0, 1.0, 0.0],  // 2
            [0.0, 1.0, 0.0],  // 3
            [0.0, 0.0, 1.0],  // 4
            [1.0, 0.0, 1.0],  // 5
            [1.0, 1.0, 1.0],  // 6
            [0.0, 1.0, 1.0],  // 7
            [2.0, 0.0, 0.0],  // 8
            [2.0, 0.0, 1.0],  // 9
            [-1.0, 0.0, 0.0], // 10
            [-1.0, 1.0, 0.0], // 11
        ];
        cm.push_cell(CellType::Hex, &[0, 1, 2, 3, 4, 5, 6, 7], 1);
        cm.push_cell(CellType::Prism, &[1, 8, 2, 5, 9, 6], 2);
        cm.push_cell(CellType::Tet, &[0, 11, 10, 4], 1);
        cm.push_facet(&[0, 3, 2, 1], 10);
        cm.push_facet(&[4, 5, 6, 7], 11);
        cm
    }

    #[test]
    fn transferred_field_mixed_sampling_and_legacy_fallback() {
        let f_lin = |x: f64, y: f64, z: f64| 2.0 * x - 3.0 * y + 4.0 * z + 1.5;

        let src_cm = mixed_3d_block_cm();
        let src_md = MixedDiscretisation::from_cell_mesh(&src_cm).unwrap();
        let src_coords = src_md.dof_coordinates_lagrange(1);
        let values: Vec<f64> = (0..src_md.n_dofs_lagrange(1))
            .map(|i| f_lin(src_coords[3 * i], src_coords[3 * i + 1], src_coords[3 * i + 2]))
            .collect();
        let mut src_domains = BTreeMap::new();
        src_domains.insert(1, "si".into());
        src_domains.insert(2, "ox".into());

        let tf = TransferredField {
            physics: "dfs".into(),
            field: "T".into(),
            mesh: Arc::new(Mesh::D3(src_cm)),
            discretisation: None,
            mixed_discretisation: Some(Arc::new(src_md.clone())),
            domain_names: src_domains,
            boundary_names: BTreeMap::new(),
            order: 1,
            components: 1,
            values,
            cell_fields: vec![],
        };

        // Target mesh with finer subdivided Hex + Prism + Tet on matching domain names (shifted labels)
        let tgt_cm = mixed_3d_block_cm();
        let tgt_md = MixedDiscretisation::from_cell_mesh(&tgt_cm).unwrap();
        let mut tgt_domains = BTreeMap::new();
        tgt_domains.insert(1, "si".into());
        tgt_domains.insert(2, "ox".into());

        let dof_samp = tf.sample_dofs_mixed(&tgt_md, &tgt_domains, LagrangeSpace::Order1).unwrap();
        assert_eq!(dof_samp.missing, 0);
        assert!(dof_samp.found.iter().all(|&b| b));
        let tgt_coords = tgt_md.dof_coordinates_lagrange(1);
        for i in 0..tgt_md.n_dofs_lagrange(1) {
            let want = f_lin(tgt_coords[3 * i], tgt_coords[3 * i + 1], tgt_coords[3 * i + 2]);
            assert!((dof_samp.values[i] - want).abs() < 1e-11, "dof {i}: {} vs {want}", dof_samp.values[i]);
        }

        let cn_samp = tf.sample_cell_nodes_mixed(&tgt_md, &tgt_domains, LagrangeSpace::Order1).unwrap();
        assert_eq!(cn_samp.missing, 0);
        let nloc = tgt_md.max_lagrange_nloc(LagrangeSpace::Order1);
        for c in 0..tgt_md.n_cells() {
            let cell = tgt_md.cell(c);
            for (a, &v) in cell.iter().enumerate() {
                let slot = c * nloc + a;
                assert!(cn_samp.found[slot]);
                let p = &tgt_cm.points[v as usize];
                let want = f_lin(p[0], p[1], p[2]);
                assert!((cn_samp.values[slot] - want).abs() < 1e-11);
            }
        }

        // Quadrature integral of f_lin over region 1 (Hex volume 1 + Tet volume 1/6)
        // Hex [0,1]^3: integral(2x - 3y + 4z + 1.5) = 1 - 1.5 + 2 + 1.5 = 3.0
        // Tet [0:(0,0,0), 11:(-1,1,0), 10:(-1,0,0), 4:(0,0,1)], vol=1/6, centroid=(-0.5, 0.25, 0.25):
        //   f(centroid) = -1 - 0.75 + 1 + 1.5 = 0.75, integral = 0.75 / 6 = 0.125
        let q_samp = tf.sample_quadrature_mixed(&tgt_md, &tgt_domains, 4).unwrap();
        assert_eq!(q_samp.sampled.missing, 0);
        assert!(q_samp.sampled.found.iter().all(|&b| b));
        let mut int_dom1 = 0.0_f64;
        for c in 0..tgt_md.n_cells() {
            if tgt_md.cell_labels[c] != 1 {
                continue;
            }
            let rule = quad_rule_mixed(tgt_md.cell_type(c), 4);
            let vol = cell_measure_mixed(&tgt_md, c);
            let ref_vol: f64 = rule.w.iter().sum();
            let scale = vol / ref_vol;
            let start = q_samp.cell_offsets[c];
            for (q, &wq) in rule.w.iter().enumerate() {
                int_dom1 += scale * wq * q_samp.sampled.values[start + q];
            }
        }
        assert!((int_dom1 - 3.125).abs() < 1e-11, "int_dom1 = {int_dom1}");

        // Pre-3B-2c fallback: pure simplex Mesh with only discretisation populated
        let simp_mesh = femcore::meshing::geomdrive::block(1.0, 1.0, 1.0, 1.0, 2).unwrap().mesh;
        let mut simp_cm = CellMesh::<3>::new();
        simp_cm.points = (0..simp_mesh.n_points())
            .map(|i| {
                let p = simp_mesh.point(i);
                [p[0], p[1], p[2]]
            })
            .collect();
        for c in 0..simp_mesh.n_cells() {
            let v = simp_mesh.cell(c);
            simp_cm.push_cell(CellType::Tet, v, simp_mesh.cell_labels[c]);
        }
        for f in 0..simp_mesh.n_facets() {
            let fv = simp_mesh.facet(f);
            simp_cm.push_facet(fv, simp_mesh.facet_labels[f]);
        }
        let sc = simp_mesh.dof_coordinates(1);
        let svals: Vec<f64> =
            (0..simp_mesh.n_dofs(1)).map(|i| f_lin(sc[3 * i], sc[3 * i + 1], sc[3 * i + 2])).collect();
        let s_doms: BTreeMap<i32, String> = simp_mesh.domain_labels().into_iter().map(|l| (l, "blk".into())).collect();
        let tf_legacy = TransferredField {
            physics: "dfs".into(),
            field: "T".into(),
            mesh: Arc::new(Mesh::D3(simp_cm.clone())),
            discretisation: Some(Arc::new(simp_mesh)),
            mixed_discretisation: None,
            domain_names: s_doms.clone(),
            boundary_names: BTreeMap::new(),
            order: 1,
            components: 1,
            values: svals,
            cell_fields: vec![],
        };
        let simp_md = MixedDiscretisation::from_cell_mesh(&simp_cm).unwrap();
        let back = tf_legacy.sample_dofs_mixed(&simp_md, &s_doms, LagrangeSpace::Order1).unwrap();
        assert_eq!(back.missing, 0);
        let sdc = simp_md.dof_coordinates_lagrange(1);
        for i in 0..simp_md.n_dofs_lagrange(1) {
            let want = f_lin(sdc[3 * i], sdc[3 * i + 1], sdc[3 * i + 2]);
            assert!((back.values[i] - want).abs() < 1e-11);
        }
    }

    #[test]
    fn ctx_planar_model_defaults_to_none_and_accepts_arc_bundle() {
        struct DummyRes;
        impl LabelResolver for DummyRes {
            fn domains(&self, _: &str) -> Result<Vec<i32>, Error> {
                Ok(Vec::new())
            }
            fn boundaries(&self, _: &str) -> Result<Vec<i32>, Error> {
                Ok(Vec::new())
            }
        }
        let mut ctx = Ctx::new(&DummyRes);
        assert!(ctx.planar_model.is_none());

        let rect = femcore::testkit::rect(100.0e-6, 100.0e-6, 2, 2);
        let model = femcore::planar::PlanarModel::from_mesh_2d(
            &rect,
            &std::collections::BTreeSet::new(),
            femcore::planar::LayeredStack::three_layer(1.0, 11.45, 1.0, 500.0e-6, true),
            false,
            &femcore::planar::PlanarModelOptions::default(),
        )
        .unwrap();
        ctx.planar_model = Some(Arc::new(model));
        assert!(ctx.planar_model.as_ref().is_some_and(|m| m.n_panels() == rect.n_cells()));
    }
}
