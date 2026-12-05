// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Immutable shared mesh wrapper caching [`MixedDiscretisation`] and one-time validation state
//! across `Physics::{validate, solve, sensitivity}` and `nyx-engine` solve chains.

use crate::Error;
use femcore::mesh::cells::CellMesh;
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::mesh::Mesh;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Arc, Mutex, Weak};

/// Immutable exchange mesh bundle caching a weak [`MixedDiscretisation`] handle and
/// tracking whether topological/geometric validation has already passed.
#[derive(Debug)]
pub struct PreparedMesh {
    mesh: Arc<Mesh>,
    validated: AtomicBool,
    geometry_validated: AtomicBool,
    mixed: Mutex<Weak<MixedDiscretisation>>,
    mixed_builds: AtomicUsize,
}

fn validate_cell_geometry<const D: usize>(cm: &CellMesh<D>) -> Result<(), Error> {
    let nc = cm.n_cells();
    let np = cm.n_points();
    if nc == 0 {
        return Err(Error::invalid("the mesh has no cells"));
    }
    if cm.offsets.len() != nc + 1 || cm.label.len() != nc {
        return Err(Error::invalid("cell CSR length mismatch"));
    }
    for c in 0..nc {
        let t = cm.types[c];
        if t.dim() != D {
            return Err(Error::invalid(format!("cell {c}: shape {t:?} has dimension {}, expected {D}", t.dim())));
        }
        let vs = cm.cell(c);
        if vs.len() != t.nv() {
            return Err(Error::invalid(format!("cell {c}: expected {} vertices for {t:?}, got {}", t.nv(), vs.len())));
        }
        for (i, &v) in vs.iter().enumerate() {
            if (v as usize) >= np {
                return Err(Error::invalid(format!("cell {c}: vertex {v} out of range")));
            }
            if vs[..i].contains(&v) {
                return Err(Error::invalid(format!("cell {c}: repeated vertex {v}")));
            }
        }
        let m = cm.measure(c);
        if !(m.is_finite() && m > 0.0) {
            return Err(Error::invalid(format!("cell {c} ({t:?}): non-positive measure {m:e}")));
        }
    }
    Ok(())
}

impl PreparedMesh {
    /// Wraps `mesh` in an immutable [`PreparedMesh`].
    pub fn new(mesh: Arc<Mesh>) -> Self {
        Self {
            mesh,
            validated: AtomicBool::new(false),
            geometry_validated: AtomicBool::new(false),
            mixed: Mutex::new(Weak::new()),
            mixed_builds: AtomicUsize::new(0),
        }
    }

    /// Convenience constructor wrapping an owned [`Mesh`].
    pub fn from_mesh(mesh: Mesh) -> Self {
        Self::new(Arc::new(mesh))
    }

    /// Underlying exchange mesh handle.
    #[inline]
    pub fn mesh(&self) -> &Arc<Mesh> {
        &self.mesh
    }

    /// Ambient spatial dimension (`2` or `3`).
    #[inline]
    pub fn dim(&self) -> usize {
        self.mesh.dim()
    }

    /// Number of cells in the exchange mesh.
    #[inline]
    pub fn n_cells(&self) -> usize {
        self.mesh.n_cells()
    }

    /// Whether every cell and facet is a pure simplex (`Tri`/`Tet`).
    #[inline]
    pub fn is_pure_simplex(&self) -> bool {
        self.mesh.is_pure_simplex()
    }

    /// Whether full mixed topological/geometric validation has completed cleanly.
    #[inline]
    pub fn is_validated(&self) -> bool {
        self.validated.load(Ordering::Acquire)
    }

    /// Number of times [`MixedDiscretisation`] had to be built for this handle (weak-cache misses).
    #[inline]
    pub fn mixed_build_count(&self) -> usize {
        self.mixed_builds.load(Ordering::Acquire)
    }

    /// Returns a live [`MixedDiscretisation`], building and weakly caching it on miss.
    pub fn discretise_mixed(&self) -> Result<Arc<MixedDiscretisation>, Error> {
        let mut guard = self.mixed.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(live) = guard.upgrade() {
            return Ok(live);
        }
        let built = Arc::new(crate::discretise_mixed(&self.mesh)?);
        self.mixed_builds.fetch_add(1, Ordering::AcqRel);
        *guard = Arc::downgrade(&built);
        Ok(built)
    }

    /// Lightweight coordinate, connectivity, and cell-measure validation without building
    /// any FEM [`MixedDiscretisation`] or `SimplexMesh` (used by FDTD, DGTD, and EME).
    pub fn check_geometry_only(&self) -> Result<(), Error> {
        if self.validated.load(Ordering::Acquire) || self.geometry_validated.load(Ordering::Acquire) {
            return Ok(());
        }
        if let Some((i, k)) = self.mesh.first_non_finite() {
            return Err(Error::NonFinite(format!(
                "the mesh has a non-finite coordinate (point {i}, axis {k}): NaN or infinity in the geometry"
            )));
        }
        match self.mesh.as_ref() {
            Mesh::D2(cm) => validate_cell_geometry(cm)?,
            Mesh::D3(cm) => validate_cell_geometry(cm)?,
        }
        self.geometry_validated.store(true, Ordering::Release);
        Ok(())
    }

    /// Ensures full mesh integrity has passed and returns the cached [`MixedDiscretisation`].
    pub fn check_and_mixed(&self) -> Result<Arc<MixedDiscretisation>, Error> {
        let mixed = self.discretise_mixed()?;
        if !self.validated.load(Ordering::Acquire) {
            crate::check_mesh_with_mixed(&self.mesh, &mixed)?;
            self.geometry_validated.store(true, Ordering::Release);
            self.validated.store(true, Ordering::Release);
        }
        Ok(mixed)
    }

    /// Ensures full mesh integrity has passed once, building `MixedDiscretisation` if not yet checked.
    pub fn check(&self) -> Result<(), Error> {
        if self.validated.load(Ordering::Acquire) {
            return Ok(());
        }
        self.check_and_mixed().map(|_| ())
    }
}
