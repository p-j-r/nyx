// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Writing and reading the results file as engine commands. The HDF5 writer lives in `h5io` (cargo feature `hdf5`); a build without the
//! feature answers these commands with a plain refusal, so a host can tell.

use crate::engine::Engine;
use nyx_physics::Error;
#[allow(unused_imports)]
use serde_json::{json, Value};

/// What a results file is written from: the project, the mesh and the latest result of every physics, as they were when the write was asked for.
/// Owned and `Send`, so the write can run on a job while the engine goes on.
pub struct Snapshot {
    pub project: crate::project::Project,
    pub model: std::sync::Arc<crate::meshing::MeshedModel>,
    pub own_models: std::collections::BTreeMap<String, std::sync::Arc<crate::meshing::MeshedModel>>,
    pub results: Vec<(String, std::sync::Arc<nyx_physics::SolveResult>)>,
    pub checks: std::collections::BTreeMap<String, crate::validated::Check>,
    pub materials: std::collections::BTreeMap<String, crate::provenance::MaterialProvenance>,
}

/// Writes `snapshot` into the HDF5 file `path` (without automatic `.xdmf` creation). With `atomic` the file is written under a randomized exclusive
/// temp name and renamed when complete, so an interrupted or failed write never leaves a file that looks finished.
pub fn write_snapshot(snapshot: &Snapshot, path: &str, parallel: bool, atomic: bool) -> Result<Value, Error> {
    write_snapshot_confined(snapshot, path, parallel, atomic, false, &[])
}

/// Like [`write_snapshot`], additionally validating `path` (and its derived `.xdmf` sidecar when `write_xdmf` is true) against `path_roots` when non-empty.
pub(crate) fn write_snapshot_confined(
    snapshot: &Snapshot,
    path: &str,
    parallel: bool,
    atomic: bool,
    write_xdmf: bool,
    path_roots: &[std::path::PathBuf],
) -> Result<Value, Error> {
    #[cfg(feature = "hdf5")]
    {
        let confined = crate::path_guard::check_path(path_roots, "export_results", "path", path)?;
        if write_xdmf && !path_roots.is_empty() {
            let xdmf_cand = confined.with_extension("xdmf");
            let xdmf_str = xdmf_cand
                .to_str()
                .ok_or_else(|| Error::invalid("export_results: derived XDMF path is not valid UTF-8"))?;
            crate::path_guard::check_path(path_roots, "export_results", "path", xdmf_str)?;
        }
        let path_str = confined.to_string_lossy().into_owned();
        let refs: Vec<(String, &nyx_physics::SolveResult)> =
            snapshot.results.iter().map(|(c, r)| (c.clone(), r.as_ref())).collect();
        let p = confined.as_path();
        if path_roots.is_empty() {
            if let Ok(meta) = std::fs::symlink_metadata(p) {
                if crate::path_guard::is_reparse_or_symlink(&meta) {
                    return Err(Error::invalid(format!(
                        "{path_str}: refusing to write results through a symbolic link"
                    )));
                }
            }
        }
        let physics = snapshot.results.iter().map(|(c, _)| c.clone()).collect::<Vec<_>>();
        let mode = if parallel { crate::h5io::H5Mode::Parallel } else { crate::h5io::H5Mode::Serial };
        let _ = atomic;
        if snapshot.model.mesh().n_cells() == 0 && snapshot.own_models.values().all(|m| m.mesh().n_cells() == 0) {
            let empty = femcore::mesh::SimplexMesh::new(
                snapshot.model.mesh().dim(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
                Vec::new(),
            );
            let own_empty = std::collections::BTreeMap::new();
            let root = crate::h5io::write_results_mode_with_physics_meshes_options(
                p,
                mode,
                &snapshot.project,
                &empty,
                &own_empty,
                &refs,
                !write_xdmf,
                Some(&snapshot.checks),
                Some(&snapshot.materials),
            )
            .map_err(Error::invalid)?;
            if !root {
                return Ok(
                    json!({ "path": path_str, "writer": "parallel", "written_by_this_process": false, "physics": physics }),
                );
            }
            let mut reply = json!({ "path": path_str, "bytes": crate::h5io::file_bytes(p), "physics": physics, "writer": if parallel { "parallel" } else { "serial" } });
            if write_xdmf {
                let xdmf = crate::h5io::write_xdmf_confined(p, &empty, &refs, path_roots).map_err(Error::invalid)?;
                reply["xdmf"] = json!(xdmf);
            }
            return Ok(reply);
        }
        let (mesh, own_mixed_meshes) =
            crate::meshing::snapshot_mixed_mesh(&snapshot.model, &refs, &snapshot.own_models);
        let own_mesh_refs: std::collections::BTreeMap<String, &femcore::mesh::MixedDiscretisation> =
            own_mixed_meshes.iter().map(|(c, m)| (c.clone(), m.as_ref())).collect();
        let root = crate::h5io::write_results_mode_mixed_with_options(
            p,
            mode,
            &snapshot.project,
            &mesh,
            &own_mesh_refs,
            &refs,
            !write_xdmf,
            Some(&snapshot.checks),
            Some(&snapshot.materials),
        )
        .map_err(Error::invalid)?;
        if !root {
            // another process of an MPI run writes the XDMF file and reports
            return Ok(
                json!({ "path": path_str, "writer": "parallel", "written_by_this_process": false, "physics": physics }),
            );
        }
        let mut reply = json!({ "path": path_str, "bytes": crate::h5io::file_bytes(p), "physics": physics, "writer": if parallel { "parallel" } else { "serial" } });
        if write_xdmf {
            let xdmf = crate::h5io::write_xdmf_mixed_confined(p, &mesh, &refs, path_roots).map_err(Error::invalid)?;
            reply["xdmf"] = json!(xdmf);
        }
        Ok(reply)
    }
    #[cfg(not(feature = "hdf5"))]
    {
        let _ = (snapshot, path, parallel, atomic, write_xdmf, path_roots);
        Err(Error::Unsupported(
            "this build of nyx was made without HDF5 support (rebuild nyx-engine with the `hdf5` feature)".into(),
        ))
    }
}

/// Reads the results file `path`, meshes its project again on the calling thread (under `progress`) and checks that the mesh is the stored one.
/// Touches no engine: the outcome is applied by `Engine::poll` (`Opened`).
pub(crate) fn read_and_mesh(
    registry: &nyx_physics::Registry,
    mesher: &std::sync::Arc<dyn crate::meshing::Mesher>,
    library: &std::sync::Arc<femcore::material::Library>,
    path: &str,
    progress: &std::sync::Arc<femcore::progress::Progress>,
) -> Result<crate::jobs::Opened, Error> {
    #[cfg(feature = "hdf5")]
    {
        let stored = {
            let _stage = femcore::progress::stage("reading the results file");
            crate::h5io::read_results(std::path::Path::new(path)).map_err(Error::invalid)?
        };
        let project = crate::project::Project::from_json(&stored.project)?;
        project.check(registry)?;
        project.geometry.validate().map_err(|e| Error::invalid(format!("geometry: {e}")))?;
        if progress.is_cancelled() {
            return Err(Error::Cancelled);
        }
        let mut scratch = Engine::with(registry.clone(), mesher.clone());
        scratch.set_base_library_arc(library.clone());
        scratch.set_project(project.clone());
        let local_lib = scratch.library().unwrap_or_else(|_| library.clone());
        let drift_warnings = crate::provenance::check_material_drift(&stored.materials, &project, &local_lib);
        if !drift_warnings.is_empty() {
            let _installed = femcore::progress::install(progress);
            for msg in &drift_warnings {
                eprintln!("warning: {msg}");
                femcore::progress::note(format!("warning: {msg}"));
            }
        }
        let sizing = scratch.sizing();
        let model = {
            let _installed = femcore::progress::install(progress);
            let _stage = femcore::progress::stage("meshing the project of the file again");
            std::sync::Arc::new(crate::meshing::mesh_project(
                mesher.as_ref(),
                &project,
                &project.mesh,
                sizing.as_ref(),
            )?)
        };
        let has_volumetric = stored
            .results
            .iter()
            .any(|(_, r)| r.solutions.iter().any(|s| !s.fields.is_empty() || !s.cell_fields.is_empty()));
        let all_volumetric_own = stored.results.iter().all(|(code, r)| {
            stored.mixed_meshes.contains_key(code)
                || r.solutions.iter().all(|s| s.fields.is_empty() && s.cell_fields.is_empty())
        });
        let model = if !stored.fields_saved || (stored.mixed_mesh.is_none() && (!has_volumetric || all_volumetric_own))
        {
            model
        } else {
            let made = model.mixed_mesh();
            let s = stored.mixed_mesh.ok_or_else(|| {
                Error::invalid(format!("{path}: results file is missing a stored mesh despite fields_saved=true"))
            })?;
            let matches_native = crate::worker::same_mixed_mesh(&s, &made);
            if !matches_native {
                if s.n_cells() > 0 && crate::amr::project_has_amr(&project) && made.dim == s.dim {
                    std::sync::Arc::new(
                        crate::meshing::MeshedModel::from_mixed_swept(
                            s,
                            model.evaluated().clone(),
                            model.labels().clone(),
                            project.mesh.sweep.as_ref().map(|_| project.mesh.resolved_sweep_axis()),
                        )?
                        .with_amr_adapted(),
                    )
                } else {
                    return Err(Error::invalid(format!(
                        "{path}: the project of this file meshes to something else than the mesh stored in it ({} cells made, {} stored); it was written by another version of nyx, so its results cannot be shown on the geometry",
                        made.n_cells(),
                        s.n_cells()
                    )));
                }
            } else {
                model
            }
        };
        let mut results = stored.results;
        if !drift_warnings.is_empty() {
            for (code, res) in &mut results {
                let diag = res.diagnostics.get_or_insert_with(|| nyx_physics::SolverDiagnostics {
                    solver_kind: format!("{code}.{}", res.study),
                    converged: true,
                    ..Default::default()
                });
                for msg in &drift_warnings {
                    res.log.push(format!("warning: {msg}"));
                    if !diag.warnings.iter().any(|w| w.code == "material_drift" && w.message == *msg) {
                        diag.warnings.push(nyx_physics::DiagnosticWarning {
                            code: "material_drift".into(),
                            severity: nyx_physics::DiagnosticSeverity::Warning,
                            message: msg.clone(),
                        });
                    }
                }
            }
        }
        Ok(crate::jobs::Opened { project, model, results, path: path.to_string(), checks: stored.validated_checks })
    }
    #[cfg(not(feature = "hdf5"))]
    {
        let _ = (registry, mesher, library, path, progress);
        Err(Error::Unsupported(
            "this build of nyx was made without HDF5 support (rebuild nyx-engine with the `hdf5` feature)".into(),
        ))
    }
}

/// Immutable, read-only results loaded from an HDF5 results file without re-meshing or modifying the active project.
/// `mesh` is `None` when the file recorded scalars/extensions only (`@fields_saved = 0`).
pub struct ResultsPreview {
    pub mesh: Option<femcore::mesh::MixedDiscretisation>,
    pub results: Vec<(String, std::sync::Arc<nyx_physics::SolveResult>)>,
    pub project: crate::project::Project,
}

impl Engine {
    /// Reads stored fields and mesh (or scalars/extensions only when `@fields_saved = 0`) from `path`
    /// in read-only preview mode without re-meshing or mutating the active project.
    pub fn read_results_preview(&self, path: &std::path::Path) -> Result<ResultsPreview, Error> {
        let raw = path.to_str().ok_or_else(|| Error::invalid("results path is not valid UTF-8"))?;
        let confined = crate::path_guard::check_path(&self.path_roots, "read_results_preview", "path", raw)?;
        let mut partial_os = confined.as_os_str().to_os_string();
        partial_os.push(".partial");
        let partial = std::path::PathBuf::from(partial_os);
        if partial.exists() {
            return Err(Error::invalid(format!(
                "{} is still being written ({} exists); try again in a moment",
                confined.display(),
                partial.display()
            )));
        }
        if !confined.exists() {
            return Err(Error::invalid(format!("{} does not exist", confined.display())));
        }
        #[cfg(feature = "hdf5")]
        {
            if let Ok(meta) = std::fs::symlink_metadata(&confined) {
                if crate::path_guard::is_reparse_or_symlink(&meta) {
                    return Err(Error::invalid(format!(
                        "refusing to read results from symbolic link {}",
                        confined.display()
                    )));
                }
            }
            let stored = crate::h5io::read_results(&confined).map_err(Error::invalid)?;
            if stored.results.is_empty() {
                return Err(Error::invalid(format!("{} contains no solved results", confined.display())));
            }
            let project = crate::project::Project::from_json(&stored.project)?;
            let mesh = if stored.fields_saved {
                match stored.mixed_mesh {
                    Some(m) => Some(m),
                    None if stored.mesh.n_cells() > 0 => Some(
                        femcore::mesh::MixedDiscretisation::from_simplex_mesh(&stored.mesh).map_err(Error::invalid)?,
                    ),
                    None => None,
                }
            } else {
                None
            };
            Ok(ResultsPreview {
                mesh,
                results: stored.results.into_iter().map(|(k, r)| (k, std::sync::Arc::new(r))).collect(),
                project,
            })
        }
        #[cfg(not(feature = "hdf5"))]
        {
            let _ = confined;
            Err(Error::Unsupported(
                "this build of nyx was made without HDF5 support (rebuild nyx-engine with the `hdf5` feature)".into(),
            ))
        }
    }

    /// The project, the mesh and the latest result of every solved physics, to be written to a file (`write_snapshot`).
    pub fn results_snapshot(&self) -> Result<Snapshot, Error> {
        let model = self.model().ok_or_else(|| Error::invalid("there is no mesh; solve first"))?.clone();
        let mut results = vec![];
        let mut own_models = std::collections::BTreeMap::new();
        for s in &self.project.physics {
            if let Some((r, _)) = self.result(&s.physics) {
                results.push((s.physics.clone(), r.clone()));
                if self.project.has_own_mesh(&s.physics) {
                    if let Some(m) = self.result_model(&s.physics) {
                        own_models.insert(s.physics.clone(), m.clone());
                    }
                }
            }
        }
        if results.is_empty() {
            return Err(Error::invalid("there are no results yet; solve first"));
        }
        let lib = self.library().ok();
        let materials = lib
            .as_deref()
            .map(|l| crate::provenance::resolve_materials_with_merged_library(&self.project, l))
            .unwrap_or_else(|| {
                crate::provenance::resolve_materials_for_project(&self.project, Some(self.base_library()))
            });
        Ok(Snapshot {
            project: self.project.clone(),
            model,
            own_models,
            results,
            checks: self.checks.clone(),
            materials,
        })
    }

    /// Writes the project, the mesh and the latest result of every solved physics into an HDF5 file, and waits for it. With `parallel` the file
    /// is written with the MPI-IO driver by all the processes of an MPI run, each calling this with the same arguments (each writes its own block
    /// of rows; the XDMF file is written by process 0 when `write_xdmf` is true).
    pub fn export_results_with_xdmf(&self, path: &str, parallel: bool, write_xdmf: bool) -> Result<Value, Error> {
        let confined = crate::path_guard::check_path(&self.path_roots, "export_results", "path", path)?;
        if write_xdmf && !self.path_roots.is_empty() {
            let xdmf_cand = confined.with_extension("xdmf");
            let xdmf_str = xdmf_cand
                .to_str()
                .ok_or_else(|| Error::invalid("export_results: derived XDMF path is not valid UTF-8"))?;
            crate::path_guard::check_path(&self.path_roots, "export_results", "path", xdmf_str)?;
        }
        write_snapshot_confined(
            &self.results_snapshot()?,
            &confined.to_string_lossy(),
            parallel,
            false,
            write_xdmf,
            &self.path_roots,
        )
    }

    pub fn export_results(&self, path: &str, parallel: bool) -> Result<Value, Error> {
        self.export_results_with_xdmf(path, parallel, false)
    }

    /// Opens a results file: its project becomes the project, the project is meshed again and the stored results become the latest results
    /// (not stale), so plots, analyses and exports work on them as after a solve. Meshing is deterministic (ADR 55), so the mesh made again
    /// is the stored one; when it is not (a file of another version of nyx) nothing is changed and the message says so. Waits for it; a window
    /// uses `start_open_results`.
    pub fn open_results(&mut self, path: &str) -> Result<Value, Error> {
        let id = self.start_open_results(path)?;
        self.wait(id)
    }

    /// What a results file holds: the project title, the mesh size and, per physics, the study, the solutions, the scalars, diagnostics and error budgets.
    pub fn results_file_info(&self, path: &str) -> Result<Value, Error> {
        let confined = crate::path_guard::check_path(&self.path_roots, "results_file_info", "path", path)?;
        #[cfg(feature = "hdf5")]
        {
            let s = crate::h5io::read_results_summary(&confined).map_err(Error::invalid)?;
            let title = serde_json::from_str::<Value>(&s.project)
                .ok()
                .and_then(|v| v.get("title").cloned())
                .unwrap_or(Value::Null);
            let material_warnings = crate::project::Project::from_json(&s.project)
                .ok()
                .map(|p| {
                    let merged =
                        if p.materials.is_empty() { None } else { self.base_library().with_texts(&p.materials).ok() };
                    let lib = merged.as_ref().unwrap_or_else(|| self.base_library().as_ref());
                    crate::provenance::check_material_drift(&s.materials, &p, lib)
                })
                .unwrap_or_default();
            Ok(json!({
                "title": title, "dim": s.dim, "cells": s.cells, "points": s.points,
                "materials": s.materials,
                "material_warnings": material_warnings,
                "results": s.results.iter().map(|(c, r)| json!({
                    "physics": c, "study": r.study, "order": r.order, "dofs": r.dofs, "seconds": r.seconds,
                    "diagnostics": r.diagnostics, "error_budget": r.error_budget,
                    "solutions": r.solutions, "scalars": r.scalars,
                })).collect::<Vec<_>>(),
            }))
        }
        #[cfg(not(feature = "hdf5"))]
        {
            let _ = confined;
            Err(Error::Unsupported(
                "this build of nyx was made without HDF5 support (rebuild nyx-engine with the `hdf5` feature)".into(),
            ))
        }
    }
}
