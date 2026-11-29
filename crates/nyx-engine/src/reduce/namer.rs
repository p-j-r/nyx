// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Expression leaf resolver and AST parser for reduction commands.

use super::{invalid, slot, Defaults, Spec, What};
use crate::Engine;
use femcore::fieldexpr::Tree;
use femcore::formula::{Named, Names};
use nyx_physics::Error;
use serde_json::Value;

pub(super) struct Namer<'a> {
    pub(super) engine: &'a Engine,
    pub(super) d: &'a Defaults,
    pub(super) specs: &'a mut Vec<Spec>,
    /// an error that is not about the text (no result yet, no physics given), returned as it is
    pub(super) missing: Option<Error>,
    /// a name that nothing in the result or the materials has
    pub(super) unknown: bool,
}

/// `ems:Ex`, `ems:1:Ex` or `Ex`: the physics and solution a name is read from, and the name.
pub(super) fn split_target(text: &str, d: &Defaults) -> Result<(Option<String>, usize, String), String> {
    let parts: Vec<&str> = text.split(':').collect();
    match parts.as_slice() {
        [n] => Ok((d.physics.clone(), d.solution, n.to_string())),
        [p, n] => Ok((Some(p.to_string()), d.solution, n.to_string())),
        [p, s, n] => {
            let s = s.trim().parse::<usize>().map_err(|_| format!("'{s}' in '{text}' is not a solution number"))?;
            Ok((Some(p.to_string()), s, n.to_string()))
        }
        _ => Err(format!("'{text}' has more than two ':' (it is physics:solution:name)")),
    }
}

/// The material property a formula name means (`eps` and `mu` are `eps_r` and `mu_r`).
pub(super) fn prop_name(name: &str) -> &str {
    match name {
        "eps" => "eps_r",
        "mu" => "mu_r",
        other => other,
    }
}

impl Namer<'_> {
    pub(super) fn slot(&mut self, physics: &str, solution: usize, name: &str, what: What) -> Tree {
        let sol = if matches!(what, What::Field) { solution } else { 0 };
        Tree::Leaf(slot(self.specs, Spec { physics: physics.to_string(), solution: sol, name: name.to_string(), what }))
    }

    /// The physics and solution of a name, with the result they live in checked.
    pub(super) fn target(&mut self, text: &str) -> Result<(String, usize, String), String> {
        let (physics, solution, name) = split_target(text, self.d)?;
        let Some(physics) = physics else {
            let e = Error::invalid(format!(
                "the name '{name}' needs a physics: give `physics` (the results are: {})",
                self.engine.results.keys().cloned().collect::<Vec<_>>().join(", ")
            ));
            let m = e.to_string();
            self.missing = Some(e);
            return Err(m);
        };
        let Some(stored) = self.engine.results.get(&physics) else {
            let e = Error::invalid(format!(
                "there is no result for '{physics}' yet; solve first{}",
                if self.engine.results.is_empty() {
                    String::new()
                } else {
                    format!(
                        " (the results are: {})",
                        self.engine.results.keys().cloned().collect::<Vec<_>>().join(", ")
                    )
                }
            ));
            let m = e.to_string();
            self.missing = Some(e);
            return Err(m);
        };
        if stored.result.solutions.get(solution).is_none() {
            let e = Error::invalid(format!(
                "the result of '{physics}' has {} solutions; there is no {solution}",
                stored.result.solutions.len()
            ));
            let m = e.to_string();
            self.missing = Some(e);
            return Err(m);
        }
        Ok((physics, solution, name))
    }

    pub(super) fn props_of(&self, physics: &str) -> Vec<String> {
        crate::physics_for(&self.engine.registry, physics)
            .map(|p| p.properties().into_iter().map(|d| d.name).collect())
            .unwrap_or_default()
    }

    /// `eps_r_xz` and the like: a component of a tensor property of this physics, as the canonical name (`eps_r_xz`; `eps_zx` is the same).
    pub(super) fn component(&self, physics: &str, name: &str) -> Option<String> {
        let (base, i, j) = tensor_component(name)?;
        let base = prop_name(base);
        self.props_of(physics).iter().any(|p| p == base).then(|| format!("{base}_{}{}", AXES[i.min(j)], AXES[i.max(j)]))
    }
}

pub(super) const AXES: [&str; 3] = ["x", "y", "z"];

/// `eps_r_xz`: the property `eps_r` and the wafer axes of the entry, 0 x, 1 y, 2 z (the tensor is symmetric, so the order of the two letters
/// does not matter to the value). Only the tensor properties have components: the caller checks the base against the physics.
pub(super) fn tensor_component(name: &str) -> Option<(&str, usize, usize)> {
    let (base, ij) = name.rsplit_once('_')?;
    let mut it = ij.chars();
    let (a, b) = (it.next()?, it.next()?);
    if it.next().is_some() {
        return None;
    }
    let axis = |c: char| "xyz".find(c);
    Some((base, axis(a)?, axis(b)?)).filter(|(b, _, _)| matches!(prop_name(b), "eps_r" | "k" | "alpha"))
}

impl Names for Namer<'_> {
    fn name(&mut self, text: &str) -> Result<Option<Named>, String> {
        let (physics, solution, name) = self.target(text)?;
        let sol = &self.engine.results[&physics].result.solutions[solution];
        if let Some(axis) = ["x", "y", "z"].iter().position(|a| *a == name) {
            return Ok(Some(Named::Scalar(self.slot(&physics, solution, &name, What::Coord(axis)))));
        }
        if Engine::field_names(sol).contains(&name) {
            return Ok(Some(Named::Scalar(self.slot(&physics, solution, &name, What::Field))));
        }
        if let Some(axis) = ["nx", "ny", "nz"].iter().position(|a| *a == name) {
            if !self.d.boundary {
                return Err(format!(
                    "'{name}' is a component of the normal of a boundary: it exists in `integrate` with `boundary`"
                ));
            }
            return Ok(Some(Named::Scalar(self.slot(&physics, solution, &name, What::Normal(axis)))));
        }
        let comps: Vec<(usize, String)> = ["x", "y", "z"]
            .iter()
            .enumerate()
            .map(|(a, c)| (a, format!("{name}{c}")))
            .filter(|(_, n)| sol.cell_fields.iter().any(|f| f.name == *n))
            .collect();
        if comps.len() >= 2 {
            return Ok(Some(Named::Vector(
                comps.into_iter().map(|(a, n)| (a, self.slot(&physics, solution, &n, What::Field))).collect(),
            )));
        }
        let prop = prop_name(&name);
        if self.props_of(&physics).iter().any(|p| p == prop) {
            return Ok(Some(Named::Scalar(self.slot(&physics, solution, prop, What::Material(self.d.wavelength)))));
        }
        if let Some(c) = self.component(&physics, &name) {
            return Ok(Some(Named::Scalar(self.slot(&physics, solution, &c, What::Material(self.d.wavelength)))));
        }
        self.unknown = true;
        Ok(None)
    }

    fn material(&mut self, text: &str) -> Result<Tree, String> {
        let (physics, solution, name) = self.target(text)?;
        let prop = prop_name(&name).to_string();
        let props = self.props_of(&physics);
        if let Some(c) = self.component(&physics, &name) {
            return Ok(self.slot(&physics, solution, &c, What::Material(self.d.wavelength)));
        }
        if !props.contains(&prop) {
            return Err(format!("'{physics}' has no material property '{name}' (it has: {})", props.join(", ")));
        }
        Ok(self.slot(&physics, solution, &prop, What::Material(self.d.wavelength)))
    }

    fn region(&mut self, text: &str) -> Result<Tree, String> {
        let (physics, solution, name) = self.target(text)?;
        Ok(self.slot(&physics, solution, &name, What::Region))
    }

    fn known(&self) -> String {
        let mut v = vec!["x".to_string(), "y".to_string(), "z".to_string()];
        if let Some(sol) = self
            .d
            .physics
            .as_deref()
            .and_then(|p| self.engine.results.get(p))
            .and_then(|s| s.result.solutions.get(self.d.solution))
        {
            v.extend(Engine::field_names(sol));
        }
        if let Some(p) = self.d.physics.as_deref() {
            for n in self.props_of(p) {
                if matches!(n.as_str(), "eps_r" | "k" | "alpha") {
                    v.push(format!("{n} ({n}_xx ... {n}_zz for the tensor)"));
                } else {
                    v.push(n);
                }
            }
        }
        v.join(", ")
    }
}

// ------------------------------------------------------------------------------------------------------------- the engine side

/// Whether a JSON object is a single expression AST node (`op`, `field`, `num`, `const`, `coord`, `material`, `region`, `normal`)
/// rather than a batch map of named expressions (`{"energy": "...", "ex2": "..."}`).
pub(super) fn is_ast_object(m: &serde_json::Map<String, Value>) -> bool {
    if m.is_empty() {
        return false;
    }
    if m.contains_key("op") && m.keys().all(|k| matches!(k.as_str(), "op" | "args" | "n")) {
        return true;
    }
    if m.contains_key("field") && m.keys().all(|k| matches!(k.as_str(), "field" | "physics" | "solution")) {
        return true;
    }
    for key in ["num", "const"] {
        if let Some(v) = m.get(key) {
            if m.len() == 1
                && (v.is_number() || v.as_array().is_some_and(|a| a.len() == 2 && a[0].is_number() && a[1].is_number()))
            {
                return true;
            }
        }
    }
    let plain_name = |v: &Value| {
        v.as_str().is_some_and(|s| {
            !s.trim().is_empty()
                && !s.chars().any(|c| "+-*/^()<>=!,[]\"'`.:".contains(c))
                && !s.contains(" and ")
                && !s.contains(" or ")
        })
    };
    if let Some(v) = m.get("coord") {
        if m.keys().all(|k| matches!(k.as_str(), "coord" | "physics" | "solution"))
            && (v.as_str().is_some_and(|s| matches!(s, "x" | "y" | "z")) || v.as_u64().is_some_and(|a| a < 3))
        {
            return true;
        }
    }
    if let Some(v) = m.get("normal") {
        if m.keys().all(|k| matches!(k.as_str(), "normal" | "physics" | "solution"))
            && (v.as_str().is_some_and(|s| matches!(s, "nx" | "ny" | "nz" | "x" | "y" | "z"))
                || v.as_u64().is_some_and(|a| a < 3))
        {
            return true;
        }
    }
    if let Some(v) = m.get("material") {
        if m.keys().all(|k| matches!(k.as_str(), "material" | "physics" | "solution" | "wavelength")) && plain_name(v) {
            return true;
        }
    }
    if let Some(v) = m.get("region") {
        if m.keys().all(|k| matches!(k.as_str(), "region" | "physics" | "solution")) && plain_name(v) {
            return true;
        }
    }
    false
}

/// The shape of `expr` in `integrate`: a single expression, a batch list, or a batch map of named expressions.
pub(super) enum BatchExpr<'a> {
    Single(&'a Value),
    List(Vec<&'a Value>),
    Map(Vec<(String, &'a Value)>),
}

impl<'a> BatchExpr<'a> {
    pub(super) fn from_value(v: &'a Value) -> Result<Self, Error> {
        match v {
            Value::Array(arr) => {
                if arr.is_empty() {
                    return invalid("`expr` list cannot be empty");
                }
                Ok(BatchExpr::List(arr.iter().collect()))
            }
            Value::Object(m) if !is_ast_object(m) => {
                if m.is_empty() {
                    return invalid("`expr` map cannot be empty");
                }
                Ok(BatchExpr::Map(m.iter().map(|(k, val)| (k.clone(), val)).collect()))
            }
            other => Ok(BatchExpr::Single(other)),
        }
    }

    pub(super) fn is_multi(&self) -> bool {
        !matches!(self, BatchExpr::Single(_))
    }

    pub(super) fn values(&self) -> Vec<&'a Value> {
        match self {
            BatchExpr::Single(v) => vec![*v],
            BatchExpr::List(vs) => vs.clone(),
            BatchExpr::Map(entries) => entries.iter().map(|(_, v)| *v).collect(),
        }
    }
}
