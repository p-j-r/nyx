// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r

//! Change detection between two evaluations of related feature lists, for parameter sweeps: per-feature content hashes (the operation
//! with its expressions evaluated), propagated through the input references, plus the topology signature, and analytic parameter
//! sensitivity / active dependency queries for `Morph` and `ZOnly` workflows.

use crate::eval::Evaluated;
use crate::math::Hasher64;
use crate::model::*;
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ChangeKind {
    /// nothing that matters changed
    None,
    /// the 2D overlay of a layer stack is unchanged and only z extents differ
    ZOnly,
    /// equal topology signature, moved geometry: a mesh can be morphed
    Morph,
    /// the topology changed: remesh
    Remesh,
}

#[derive(Clone, Debug, PartialEq)]
pub struct ChangeReport {
    /// features whose own content or whose inputs changed (features present in only one list included), in id order
    pub changed_features: Vec<FeatureId>,
    pub signature_equal: bool,
    pub kind: ChangeKind,
}

/// Content hash of every feature: the operation, its name, its suppression flag and the numeric value of each expression.
pub(crate) fn feature_hashes(list: &FeatureList, env: &crate::expr::Env) -> Vec<(FeatureId, u64)> {
    list.features
        .iter()
        .map(|f| {
            let mut h = Hasher64::new();
            h.str(&format!("{:?}", f.op)).str(&f.name).u64(f.suppressed as u64);
            for e in f.op.exprs() {
                // an expression that cannot be evaluated hashes as NaN; the evaluation itself reports the error
                h.f64(env.eval(e, "").unwrap_or(f64::NAN));
            }
            (f.id, h.finish())
        })
        .collect()
}

pub fn diff(old: &Evaluated, new: &Evaluated) -> ChangeReport {
    let (a, b) = (&old.feature_hashes, &new.feature_hashes);
    let mut changed: Vec<FeatureId> = vec![];
    let find = |v: &Vec<(FeatureId, u64)>, id: FeatureId| v.iter().find(|x| x.0 == id).map(|x| x.1);
    for f in &new.list.features {
        let own = find(a, f.id) != find(b, f.id);
        let inputs = f.op.inputs().iter().any(|i| changed.contains(i));
        if own || inputs {
            changed.push(f.id);
        }
    }
    for f in &old.list.features {
        if find(b, f.id).is_none() {
            changed.push(f.id);
        }
    }
    changed.sort_unstable();
    changed.dedup();
    let signature_equal = old.topology_signature() == new.topology_signature();
    let kind = if !signature_equal {
        ChangeKind::Remesh
    } else if changed.is_empty() {
        ChangeKind::None
    } else if old.overlay_geometry_hash().is_some() && old.overlay_geometry_hash() == new.overlay_geometry_hash() {
        ChangeKind::ZOnly
    } else {
        ChangeKind::Morph
    };
    ChangeReport { changed_features: changed, signature_equal, kind }
}

/// Computes post-construction analytic boundary design velocities (`face_vn` and `vertex_dp`)
/// for scalar design parameter `param` on an evaluated 3D model, suitable for `Morph`/`ZOnly` workflows.
pub fn param_sensitivities(ev: &Evaluated, param: &str) -> crate::velocity::DesignVelocityField {
    crate::velocity::compute_design_velocities(ev, param)
}

/// Returns `true` when scalar parameter `param` actively affects `feature` (or any non-suppressed
/// upstream input feature), combining cached AST variable dependencies with forward-mode `Dual`
/// branch-active sensitivity propagation across `FeatureList::params`.
pub fn param_affects_feature(list: &FeatureList, param: &str, feature: FeatureId) -> bool {
    let by_id: BTreeMap<FeatureId, &Feature> = list.features.iter().map(|f| (f.id, f)).collect();
    let Some(&root) = by_id.get(&feature) else {
        return false;
    };
    if root.suppressed {
        return false;
    }

    // 1. Transitive AST dependency closure over `list.params`.
    let mut dep_params: BTreeSet<String> = BTreeSet::new();
    dep_params.insert(param.to_string());
    for p in &list.params {
        if p.name == param {
            dep_params.insert(p.name.clone());
            continue;
        }
        if let Ok(vars) = p.value.free_vars() {
            if vars.iter().any(|v| dep_params.contains(v)) {
                dep_params.insert(p.name.clone());
            }
        }
    }

    // 2. Forward-mode dual parameter environment (detects active conditional branches & cancellations).
    let denv = crate::velocity::build_param_dual_env(list, param);

    // 3. Walk `feature` and all reachable non-suppressed upstream inputs.
    let mut visited: BTreeSet<FeatureId> = BTreeSet::new();
    let mut stack: Vec<FeatureId> = vec![feature];
    while let Some(id) = stack.pop() {
        if !visited.insert(id) {
            continue;
        }
        let Some(&f) = by_id.get(&id) else {
            continue;
        };
        if f.suppressed {
            continue;
        }
        for e in f.op.exprs() {
            let ast_hit = match e.free_vars() {
                Ok(vars) => vars.iter().any(|v| dep_params.contains(v)),
                Err(_) => false,
            };
            if !ast_hit {
                continue;
            }
            match &denv {
                Some(d) => match d.eval_dual(e, "") {
                    Ok(dual) => {
                        if dual.deriv != 0.0 {
                            return true;
                        }
                    }
                    Err(_) => return true,
                },
                None => return true,
            }
        }
        for child in f.op.inputs() {
            if !visited.contains(&child) {
                stack.push(child);
            }
        }
    }
    false
}
