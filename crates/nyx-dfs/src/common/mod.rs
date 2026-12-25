// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Helpers shared by the electrostatics, heat, and magnetostatics kernels: per-cell gradients and
//! values, native mixed-cell (Quad, Prism, Hex) assembly, mixed boundary/far-field Robin
//! operators, and static Infinite Element (Rational and Exponential) coordinate transformations.

mod ie;
mod mixed_asm;
mod mms;

pub(crate) use ie::*;
pub(crate) use mixed_asm::*;
pub(crate) use mms::*;

use femcore::fields::gradients_at_nodes;
use femcore::material::{self, M3};
use femcore::mesh::mixed::MixedDiscretisation;
use femcore::props::{Materials, TensorKind};
use nyx_physics::Discretisation;
use std::collections::{BTreeMap, BTreeSet};

#[inline]
pub(super) fn sub3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub(super) fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub(super) fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

#[inline]
pub(super) fn norm3(a: [f64; 3]) -> f64 {
    dot3(a, a).sqrt()
}

/// The wafer tensors of the cells in the axes of the mesh (on a cross-section the x-z block comes first, see `section::plane_tensor`).
pub(crate) fn plane_tensors(mesh: &Discretisation, t: Vec<M3>) -> Vec<M3> {
    t.iter().map(|m| femcore::section::plane_tensor(m, mesh.dim)).collect()
}

/// The wafer tensors of the cells of a [`MixedDiscretisation`] in the axes of the mesh.
pub(crate) fn plane_tensors_mixed(mesh: &MixedDiscretisation, t: Vec<M3>) -> Vec<M3> {
    t.iter().map(|m| femcore::section::plane_tensor(m, mesh.dim)).collect()
}

/// `scale[c] * grad u` at the local dofs of every cell, not averaged: `g[(c*nloc + a)*dim + k]`.
pub(crate) fn cell_gradient(mesh: &Discretisation, u: &[f64], order: usize, scale: &[f64]) -> Vec<f64> {
    let d = mesh.dim;
    let nloc = mesh.nloc(order);
    let mut g = gradients_at_nodes(mesh, u, 1, order);
    for c in 0..mesh.n_cells() {
        for a in 0..nloc {
            for k in 0..d {
                g[(c * nloc + a) * d + k] *= scale[c];
            }
        }
    }
    g
}

/// `sign * K grad(u)` at the local dofs of every cell, not averaged, `dim` values per local dof.
pub(crate) fn cell_tensor_gradient(mesh: &Discretisation, u: &[f64], order: usize, k: &[M3], sign: f64) -> Vec<f64> {
    let d = mesh.dim;
    let nloc = mesh.nloc(order);
    let mut g = gradients_at_nodes(mesh, u, 1, order);
    for c in 0..mesh.n_cells() {
        for a in 0..nloc {
            let base = (c * nloc + a) * d;
            let gv: Vec<f64> = g[base..base + d].to_vec();
            for i in 0..d {
                g[base + i] = sign * (0..d).map(|j| k[c][i][j] * gv[j]).sum::<f64>();
            }
        }
    }
    g
}

pub(crate) fn components(g: &[f64], d: usize) -> Vec<Vec<f64>> {
    (0..d).map(|k| g.chunks(d).map(|p| p[k]).collect()).collect()
}

pub(crate) fn norm_of(comps: &[Vec<f64>]) -> Vec<f64> {
    (0..comps[0].len()).map(|i| comps.iter().map(|c| c[i] * c[i]).sum::<f64>().sqrt()).collect()
}

#[inline]
pub(crate) fn axi_weight(x_q: [f64; 3], axisymmetric: bool) -> f64 {
    if axisymmetric {
        2.0 * std::f64::consts::PI * x_q[0].max(0.0)
    } else {
        1.0
    }
}

/// Validates that `mesh` is a 2D `(r, z)` meridian mesh with all vertices and edge mid-nodes
/// satisfying `r = x[0] >= -1.0e-12`.
pub(crate) fn validate_axisymmetric_mixed(mesh: &MixedDiscretisation) -> Result<(), String> {
    if mesh.dim != 2 {
        return Err(format!("axisymmetric study requires a 2D (r, z) mesh, got {}D", mesh.dim));
    }
    for v in 0..mesh.n_points() {
        let r = mesh.point3(v)[0];
        if !r.is_finite() || r < -1.0e-12 {
            return Err(format!(
                "axisymmetric study requires non-negative radial coordinates r = x[0] >= -1e-12 (vertex {v} has r = {r:.3e})"
            ));
        }
    }
    for &(e, pos) in &mesh.edge_nodes {
        let r = pos[0];
        if !r.is_finite() || r < -1.0e-12 {
            return Err(format!(
                "axisymmetric study requires non-negative radial coordinates r = x[0] >= -1e-12 (edge {e} node has r = {r:.3e})"
            ));
        }
    }
    Ok(())
}

#[inline]
pub(crate) fn domain_prop_or(materials: &Materials, dom: i32, primary: &str, alias: &str, fallback: f64) -> f64 {
    if let Some(dmap) = materials.domains.get(&dom) {
        if let Some(&v) = dmap.get(primary).or_else(|| dmap.get(alias)) {
            return v;
        }
    }
    materials.default.get(primary).or_else(|| materials.default.get(alias)).copied().unwrap_or(fallback)
}

#[inline]
pub(crate) fn minmax(v: &[f64]) -> (f64, f64) {
    v.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &x| (a.min(x), b.max(x)))
}

// ------------------------------------------------------------------ mixed-mesh material & label helpers

pub(crate) fn check_bcs_active_simplex(
    mesh: &Discretisation,
    bcs: &[crate::problem::Bc],
    extra: &[&[i32]],
) -> Result<(), String> {
    let known = mesh.boundary_labels();
    check_active_boundary_labels_groups(&known, bcs, extra)
}

pub(crate) fn check_bcs_active_mixed(
    mesh: &MixedDiscretisation,
    bcs: &[crate::problem::Bc],
    extra: &[&[i32]],
) -> Result<(), String> {
    let known_set: BTreeSet<i32> = mesh.facet_labels.iter().copied().collect();
    let known: Vec<i32> = known_set.into_iter().collect();
    check_active_boundary_labels_groups(&known, bcs, extra)
}

/// Refuses conditions none of whose boundary numbers are in the mesh, naming them. A condition that keeps some of its
/// faces (e.g. the others belong to regions left out by `active_domains`) is applied to those, and the lost numbers are
/// reported in the progress log instead of being dropped silently (M4).
fn check_active_boundary_labels_groups(
    known_vec: &[i32],
    bcs: &[crate::problem::Bc],
    extra: &[&[i32]],
) -> Result<(), String> {
    let known: BTreeSet<i32> = known_vec.iter().copied().collect();
    let (bad, partial) = missing_boundary_labels(
        &known,
        bcs.iter()
            .filter(|b| !matches!(b.kind, crate::problem::BcKind::InfiniteElement(_)))
            .map(|b| b.labels.as_slice())
            .chain(extra.iter().copied()),
    );
    if !partial.is_empty() {
        femcore::progress::note(format!(
            "warning: boundary number(s) {partial:?} of a condition are not in this mesh and are ignored; the condition is applied to its remaining faces"
        ));
    }
    if bad.is_empty() {
        Ok(())
    } else {
        Err(format!("boundary number(s) {bad:?} do not exist in this mesh (it has {known_vec:?})"))
    }
}

/// Splits the labels of condition groups that are not in `known` into `(bad, partial)`: `bad` are the labels of groups
/// none of whose labels exist, `partial` the missing labels of groups that keep at least one face.
pub(crate) fn missing_boundary_labels<'a>(
    known: &BTreeSet<i32>,
    groups: impl IntoIterator<Item = &'a [i32]>,
) -> (Vec<i32>, Vec<i32>) {
    let (mut bad, mut partial) = (Vec::new(), Vec::new());
    for grp in groups {
        let missing: Vec<i32> = grp.iter().copied().filter(|l| !known.contains(l)).collect();
        if missing.is_empty() {
            continue;
        }
        if missing.len() == grp.len() {
            bad.extend(missing);
        } else {
            partial.extend(missing);
        }
    }
    for v in [&mut bad, &mut partial] {
        v.sort_unstable();
        v.dedup();
    }
    (bad, partial)
}

pub(crate) fn check_domain_labels_mixed(
    mesh: &MixedDiscretisation,
    labels: impl IntoIterator<Item = i32>,
) -> Result<(), String> {
    let known: BTreeSet<i32> = mesh.cell_labels.iter().copied().collect();
    for l in labels {
        if !known.contains(&l) {
            return Err(format!("the mesh has no domain with number {l}"));
        }
    }
    Ok(())
}

pub(crate) fn cell_values_mixed(
    materials: &Materials,
    mesh: &MixedDiscretisation,
    name: &str,
    fallback: Option<f64>,
) -> Result<Vec<f64>, String> {
    let mut by_domain: BTreeMap<i32, f64> = BTreeMap::new();
    for d in mesh.domain_labels() {
        let v = materials.get(d, name).or(fallback).ok_or_else(|| format!("domain {d} has no value for '{name}'"))?;
        by_domain.insert(d, v);
    }
    Ok(mesh.cell_labels.iter().map(|l| by_domain[l]).collect())
}

pub(crate) fn cell_tensor_mixed(
    materials: &Materials,
    mesh: &MixedDiscretisation,
    kind: TensorKind,
    fallback: Option<f64>,
) -> Result<Vec<M3>, String> {
    let (scalar_name, pick): (&str, fn(&femcore::material::Anisotropy) -> Option<&femcore::material::Tensor>) =
        match kind {
            TensorKind::Conductivity => ("k", |a| a.conductivity.as_ref()),
            TensorKind::Permittivity => ("eps_r", |a| a.permittivity.as_ref()),
            TensorKind::PermittivityIm => ("eps_r_im", |a| a.permittivity_im.as_ref()),
            TensorKind::Permeability => ("mu_r", |a| a.permeability.as_ref()),
            TensorKind::PermeabilityIm => ("mu_r_im", |a| a.permeability_im.as_ref()),
            TensorKind::Expansion => ("alpha", |a| a.expansion.as_ref()),
            TensorKind::ResidualStress => ("residual_stress", |a| a.residual_stress.as_ref()),
        };
    let mut by_domain: BTreeMap<i32, M3> = BTreeMap::new();
    for d in mesh.domain_labels() {
        let t = match materials.aniso.get(&d).and_then(pick) {
            Some(t) => material::tensor_global(t, materials.aniso[&d].euler_deg),
            None => {
                let v = materials
                    .get(d, scalar_name)
                    .or(fallback)
                    .ok_or_else(|| format!("domain {d} has no value for '{scalar_name}'"))?;
                material::iso_tensor(v)
            }
        };
        by_domain.insert(d, t);
    }
    Ok(mesh.cell_labels.iter().map(|l| by_domain[l]).collect())
}

#[cfg(test)]
mod label_check_tests {
    use super::*;
    use crate::problem::{Bc, BcKind};

    #[test]
    fn a_condition_keeping_some_faces_passes_and_one_keeping_none_is_refused() {
        let known = [1, 2, 3];
        let partial = [Bc { labels: vec![2, 7, 8], kind: BcKind::Ground }];
        let prog = femcore::progress::Progress::new();
        {
            let _g = femcore::progress::install(&prog);
            assert!(check_active_boundary_labels_groups(&known, &partial, &[]).is_ok());
        }
        assert!(
            prog.log().iter().any(|l| l.contains("[7, 8]") && l.contains("not in this mesh")),
            "expected partial-face progress warning, got {:?}",
            prog.log()
        );
        let none =
            [Bc { labels: vec![2], kind: BcKind::Ground }, Bc { labels: vec![5, 6], kind: BcKind::Potential(1.0) }];
        let err = check_active_boundary_labels_groups(&known, &none, &[]).unwrap_err();
        assert!(err.contains("[5, 6]") && err.contains("do not exist"), "{err}");
        let set: BTreeSet<i32> = known.iter().copied().collect();
        let (bad, part) = missing_boundary_labels(&set, [&[2, 7, 8][..], &[5, 6][..], &[1][..]]);
        assert_eq!(bad, vec![5, 6]);
        assert_eq!(part, vec![7, 8]);
    }
}
