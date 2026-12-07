// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The registry: the physics a build contains, by code. The engine fills it from cargo features (physics are compiled in); a project
//! loads a few of them. Nothing outside the physics crates names a physics: everything goes through `Registry::get`.

use crate::error::Error;
use crate::physics::Physics;
use std::collections::BTreeMap;
use std::sync::Arc;

#[derive(Default, Clone)]
pub struct Registry {
    by_id: BTreeMap<&'static str, Arc<dyn Physics>>,
}

/// A code is exactly three lowercase ASCII letters (ADR 12).
pub fn is_valid_code(id: &str) -> bool {
    id.len() == 3 && id.bytes().all(|b| b.is_ascii_lowercase())
}

impl Registry {
    pub fn new() -> Registry {
        Registry::default()
    }

    /// Adds a physics. Refuses a code that is not three lowercase letters and a code that is already taken.
    pub fn register(&mut self, p: Arc<dyn Physics>) -> Result<(), Error> {
        let id = p.id();
        if !is_valid_code(id) {
            return Err(Error::invalid(format!("physics code '{id}' is not three lowercase letters (ADR 12)")));
        }
        if self.by_id.contains_key(id) {
            return Err(Error::invalid(format!("physics '{id}' is registered twice")));
        }
        self.by_id.insert(id, p);
        Ok(())
    }

    pub fn get(&self, id: &str) -> Option<&dyn Physics> {
        self.by_id.get(id).map(|p| p.as_ref())
    }

    /// The codes in alphabetical order.
    pub fn ids(&self) -> Vec<&'static str> {
        self.by_id.keys().copied().collect()
    }

    pub fn len(&self) -> usize {
        self.by_id.len()
    }

    pub fn is_empty(&self) -> bool {
        self.by_id.is_empty()
    }

    /// The order in which `ids` must be solved so that every import finds its export first. An import with no matching export among `ids` is
    /// left to the user (the field simply is not available); a cycle is an error because version 1 supports one-way chains only.
    pub fn solve_order(&self, ids: &[&str]) -> Result<Vec<String>, Error> {
        let items: Vec<(&str, Option<&str>)> = ids.iter().map(|&id| (id, None)).collect();
        self.solve_order_for_studies(&items)
    }

    /// Like [`Self::solve_order`], narrowed to the actual `study_exports` and `study_imports` of each physics's active study when known
    /// (so e.g. `dfs` running `electrostatic` exports `potential` to `ems` without creating a false cycle with `ems.Q_opt -> dfs.heat_source`).
    pub fn solve_order_for_studies(&self, items: &[(&str, Option<&str>)]) -> Result<Vec<String>, Error> {
        let mut deps: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for &(id, study_opt) in items {
            let p = self.get(id).ok_or_else(|| Error::invalid(format!("no physics '{id}' in this build")))?;
            let imps = match study_opt {
                Some(st) => p.study_imports(st),
                None => p.imports(),
            };
            let mut d = vec![];
            for imp in imps {
                for &(other, other_study_opt) in items {
                    if other == id {
                        continue;
                    }
                    let exports_role = self.get(other).is_some_and(|q| {
                        let exps = match other_study_opt {
                            Some(ost) => q.study_exports(ost),
                            None => q.exports(),
                        };
                        exps.iter().any(|e| e.role == imp.role)
                    });
                    if exports_role && !d.contains(&other.to_string()) {
                        d.push(other.to_string());
                    }
                }
            }
            deps.insert(id.to_string(), d);
        }
        topo_order_deps(&deps)
    }

    /// Like [`Self::solve_order_for_studies`], further narrowed via [`Physics::spec_exports`] using each physics's
    /// full [`ProblemSpec`] and optional [`femcore::material::Library`].
    pub fn solve_order_for_specs(
        &self,
        items: &[(&str, Option<&crate::spec::ProblemSpec>)],
        library: Option<&Arc<femcore::material::Library>>,
    ) -> Result<Vec<String>, Error> {
        let mut deps: BTreeMap<String, Vec<String>> = BTreeMap::new();
        for &(id, spec_opt) in items {
            let p = self.get(id).ok_or_else(|| Error::invalid(format!("no physics '{id}' in this build")))?;
            let imps = match spec_opt {
                Some(spec) => p.study_imports(&spec.study.kind),
                None => p.imports(),
            };
            let mut d = vec![];
            for imp in imps {
                for &(other, other_spec_opt) in items {
                    if other == id {
                        continue;
                    }
                    let exports_role = self.get(other).is_some_and(|q| {
                        let exps = match other_spec_opt {
                            Some(ospec) => q.spec_exports(ospec, library),
                            None => q.exports(),
                        };
                        exps.iter().any(|e| e.role == imp.role)
                    });
                    if exports_role && !d.contains(&other.to_string()) {
                        d.push(other.to_string());
                    }
                }
            }
            deps.insert(id.to_string(), d);
        }
        topo_order_deps(&deps)
    }
}

fn topo_order_deps(deps: &BTreeMap<String, Vec<String>>) -> Result<Vec<String>, Error> {
    let mut order: Vec<String> = vec![];
    while order.len() < deps.len() {
        let next = deps
            .iter()
            .find(|(k, d)| !order.contains(k) && d.iter().all(|x| order.contains(x)))
            .map(|(k, _)| k.clone());
        match next {
            Some(k) => order.push(k),
            None => {
                return Err(Error::invalid(
                    "the physics of this project depend on each other in a cycle; only one-way chains are supported unless coupled_loop is configured",
                ))
            }
        }
    }
    Ok(order)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        BcDesc, Ctx, FieldDesc, FieldLink, MaterialAssign, Mesh, ParamDesc, ProblemSpec, PropDesc, SensitivityReport,
        SensitivityRequest, Sizing, SolveResult, StudyDesc,
    };
    use femcore::material::Library;
    use std::collections::BTreeMap;

    struct MockDfs;
    impl Physics for MockDfs {
        fn id(&self) -> &'static str {
            "dfs"
        }
        fn name(&self) -> &'static str {
            "Heat"
        }
        fn studies(&self) -> Vec<StudyDesc> {
            vec![]
        }
        fn bc_kinds(&self) -> Vec<BcDesc> {
            vec![]
        }
        fn properties(&self) -> Vec<PropDesc> {
            vec![]
        }
        fn params(&self) -> Vec<ParamDesc> {
            vec![]
        }
        fn fields(&self, _: &str) -> Vec<FieldDesc> {
            vec![]
        }
        fn exports(&self) -> Vec<FieldLink> {
            vec![FieldLink::new("dfs.T", "temperature")]
        }
        fn imports(&self) -> Vec<FieldLink> {
            vec![FieldLink::new("dfs.Q", "heat_source")]
        }
        fn validate(&self, _: &ProblemSpec, _: &Mesh) -> Result<(), Error> {
            Ok(())
        }
        fn sizing(&self, s: &ProblemSpec, _: Option<&Arc<Library>>) -> Sizing {
            Sizing { order: s.order, headroom: 1.0, wavelengths: BTreeMap::new() }
        }
        fn solve(&self, _: &Mesh, _: &ProblemSpec, _: &mut Ctx) -> Result<SolveResult, Error> {
            unreachable!()
        }
        fn sensitivity(
            &self,
            _: &Mesh,
            _: &ProblemSpec,
            _: &mut Ctx,
            _: &SensitivityRequest,
        ) -> Result<SensitivityReport, Error> {
            unreachable!()
        }
    }

    struct MockEms;
    impl Physics for MockEms {
        fn id(&self) -> &'static str {
            "ems"
        }
        fn name(&self) -> &'static str {
            "EM"
        }
        fn studies(&self) -> Vec<StudyDesc> {
            vec![]
        }
        fn bc_kinds(&self) -> Vec<BcDesc> {
            vec![]
        }
        fn properties(&self) -> Vec<PropDesc> {
            vec![]
        }
        fn params(&self) -> Vec<ParamDesc> {
            vec![]
        }
        fn fields(&self, _: &str) -> Vec<FieldDesc> {
            vec![]
        }
        fn exports(&self) -> Vec<FieldLink> {
            vec![FieldLink::new("ems.E", "optical_field"), FieldLink::new("ems.Q_opt", "heat_source")]
        }
        fn imports(&self) -> Vec<FieldLink> {
            vec![FieldLink::new("ems.temperature", "temperature")]
        }
        fn spec_exports(&self, spec: &ProblemSpec, _: Option<&Arc<Library>>) -> Vec<FieldLink> {
            let lossy = spec.study.kind == "driven"
                && (spec.bcs.iter().any(|b| b.kind == "sheet_2d") || spec.materials.values().any(|m| match m {
                    MaterialAssign::Props(map) => {
                        map.get("eps_r_im").is_some_and(|&v| v > 0.0)
                            || map.get("loss_tangent").is_some_and(|&v| v > 0.0)
                            || map.get("tan_delta").is_some_and(|&v| v > 0.0)
                    }
                    MaterialAssign::PropsTensor(map) | MaterialAssign::Override { overrides: map, .. } => {
                        matches!(map.get("eps_r_im"), Some(crate::spec::PropValue::Scalar(v)) if *v > 0.0)
                            || matches!(map.get("loss_tangent"), Some(crate::spec::PropValue::Scalar(v)) if *v > 0.0)
                            || matches!(map.get("tan_delta"), Some(crate::spec::PropValue::Scalar(v)) if *v > 0.0)
                    }
                    _ => false,
                }));
            if lossy {
                self.exports()
            } else {
                vec![FieldLink::new("ems.E", "optical_field")]
            }
        }
        fn validate(&self, _: &ProblemSpec, _: &Mesh) -> Result<(), Error> {
            Ok(())
        }
        fn sizing(&self, s: &ProblemSpec, _: Option<&Arc<Library>>) -> Sizing {
            Sizing { order: s.order, headroom: 1.0, wavelengths: BTreeMap::new() }
        }
        fn solve(&self, _: &Mesh, _: &ProblemSpec, _: &mut Ctx) -> Result<SolveResult, Error> {
            unreachable!()
        }
        fn sensitivity(
            &self,
            _: &Mesh,
            _: &ProblemSpec,
            _: &mut Ctx,
            _: &SensitivityRequest,
        ) -> Result<SensitivityReport, Error> {
            unreachable!()
        }
    }

    #[test]
    fn solve_order_for_specs_avoids_false_cycle_and_detects_lossy_cycle() {
        let mut reg = Registry::new();
        reg.register(Arc::new(MockDfs)).unwrap();
        reg.register(Arc::new(MockEms)).unwrap();

        // Generic id-only check sees a bidirectional cycle (dfs.T <-> ems.Q_opt)
        assert!(reg.solve_order(&["dfs", "ems"]).is_err());

        let dfs_spec = ProblemSpec::new("dfs", 2, "heat_stationary");
        let ems_modes = ProblemSpec::new("ems", 2, "modes");
        assert_eq!(
            reg.solve_order_for_specs(&[("dfs", Some(&dfs_spec)), ("ems", Some(&ems_modes))], None).unwrap(),
            vec!["dfs", "ems"]
        );

        let ems_driven_lossless = ProblemSpec::new("ems", 2, "driven");
        assert_eq!(
            reg.solve_order_for_specs(&[("dfs", Some(&dfs_spec)), ("ems", Some(&ems_driven_lossless))], None).unwrap(),
            vec!["dfs", "ems"]
        );

        let mut ems_driven_lossy = ProblemSpec::new("ems", 2, "driven");
        let mut props = BTreeMap::new();
        props.insert("eps_r".into(), 12.0);
        props.insert("eps_r_im".into(), 0.01);
        ems_driven_lossy.materials.insert("core".into(), MaterialAssign::Props(props));
        assert!(reg
            .solve_order_for_specs(&[("dfs", Some(&dfs_spec)), ("ems", Some(&ems_driven_lossy))], None)
            .is_err());
    }
}
