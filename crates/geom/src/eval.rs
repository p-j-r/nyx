// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Evaluation: `Evaluator` owns the cache and turns a `FeatureList` into an `Evaluated` model at a chosen tier. Cheaper tiers
//! never build costlier data: `Bounds` needs parameters only, `Classify` builds the scene (primitives and region
//! expressions) but no arrangement, `Complex` adds the arrangement, names and selectors, `Display` adds tessellation.

use crate::arrange::arrange;
use crate::complex::Complex;
use crate::error::GeomResult;
use crate::math::*;
use crate::model::*;
use crate::scene::{build_scene, Cache, Scene, Stats};

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Tier {
    Bounds,
    Classify,
    Complex,
    Display,
}

pub struct Evaluated {
    pub list: FeatureList,
    pub tier: Tier,
    pub scene: Option<Scene>,
    pub plc3_scene: Option<crate::scene::Plc3Scene>,
    pub complex: Option<Complex>,
    pub warnings: Vec<String>,
    pub(crate) sim: crate::sim::SimData,
    pub(crate) feature_hashes: Vec<(FeatureId, u64)>,
    bounds: Aabb,
}

#[derive(Default)]
pub struct Evaluator {
    pub cache: Cache,
}

impl Evaluator {
    pub fn new() -> Evaluator {
        Evaluator::default()
    }

    pub fn stats(&self) -> Stats {
        self.cache.stats
    }

    pub fn eval(&mut self, list: &FeatureList, tier: Tier) -> GeomResult<Evaluated> {
        let use_plc3 = list.dim == 3 && crate::scene::needs_plc3(list);
        let use_planar = !use_plc3 && crate::planar::needs_planar(list);
        let (scene, plc3_scene) = if use_plc3 {
            let ps = crate::scene::build_plc3_scene(list, &mut self.cache)?;
            let sc = ps.to_scene();
            (sc, Some(ps))
        } else if use_planar {
            (crate::planar::build_scene(list, &mut self.cache)?, None)
        } else if let Some(norm_list) = crate::planar::normalize_for_stack(list) {
            (build_scene(&norm_list, &mut self.cache)?, None)
        } else {
            (build_scene(list, &mut self.cache)?, None)
        };
        let bounds = {
            let (pm, b) = (crate::scene::axis_perm(scene.axis), scene.bounds);
            let (mut lo, mut hi) = ([0.0; 3], [0.0; 3]);
            for i in 0..3 {
                lo[pm[i]] = b.lo[i];
                hi[pm[i]] = b.hi[i];
            }
            if b.is_empty() {
                b
            } else {
                Aabb { lo, hi }
            }
        };
        let mut warnings = scene.warnings.clone();
        let mut ev = Evaluated {
            list: list.clone(),
            tier,
            scene: None,
            plc3_scene: None,
            complex: None,
            warnings: vec![],
            sim: Default::default(),
            feature_hashes: vec![],
            bounds,
        };
        if tier >= Tier::Complex {
            let mut cx = if let Some(ps) = &plc3_scene {
                crate::plc3::build_prims3_with_taper(
                    &ps.prims3,
                    &ps.prim_taper_rad,
                    &ps.regions,
                    &ps.sheets,
                    &[],
                    &ps.outward_pmls,
                    ps.naming,
                    ps.bounds,
                    ps.axis,
                    &ps.env,
                    None,
                    &mut self.cache,
                )?
            } else if use_planar {
                crate::planar::build(&scene, &mut self.cache)?
            } else if list.dim == 3 {
                crate::stack::build(&scene, &mut self.cache)?
            } else {
                let mut cx = arrange(&scene, &mut self.cache)?;
                cx.set_world_frame(scene.axis);
                cx
            };
            for r in &cx.regions {
                if r.measure <= 0.0 {
                    warnings.push(format!(
                        "region '{}' is empty: nothing of it is left after the other regions are painted over it",
                        r.name
                    ));
                }
            }
            cx.check_topo().map_err(|m| crate::error::GeomError(format!("self-check failed: {m}")))?;
            if cx.dim == 3 && cx.complex3.is_none() {
                cx.sync_complex3();
            }
            #[cfg(debug_assertions)]
            cx.check_geom().map_err(|m| crate::error::GeomError(format!("self-check failed: {m}")))?;
            ev.complex = Some(cx);
        }
        ev.feature_hashes = crate::diff::feature_hashes(list, &scene.env);
        ev.scene = Some(scene);
        ev.plc3_scene = plc3_scene;
        ev.warnings = warnings;
        if tier >= Tier::Complex {
            ev.compute_sim()?;
            let hole_overlaps = ev
                .plc3_scene
                .as_ref()
                .map_or_else(|| ev.scene().find_filled_hole_overlaps(), |ps| ps.find_filled_hole_overlaps());
            for (mat, hole) in hole_overlaps {
                ev.warnings.push(format!(
                    "region '{mat}' overlaps Hole region '{hole}' later in overlay painter order without subtracting it, filling part or all of the hole"
                ));
            }
            if let Some(cx) = ev.complex.as_mut() {
                if cx.dim == 3 && cx.complex3.as_ref().is_some_and(|c3| c3.regions.len() != cx.regions.len()) {
                    if cx.complex3.as_ref().is_some_and(|c3| c3.tagged_plc.is_some()) {
                        if let Some(c3) = cx.complex3.as_mut() {
                            for r in &cx.regions[c3.regions.len()..] {
                                c3.regions.push(crate::complex::Region3 {
                                    name: r.name.clone(),
                                    kind: r.kind,
                                    feature: r.feature,
                                    pinned_id: r.pinned_id,
                                    scene_index: r.scene_index,
                                    volume: r.measure,
                                    bbox: r.bbox,
                                    shells: Vec::new(),
                                    parent: r.parent,
                                });
                            }
                        }
                    } else {
                        cx.sync_complex3();
                    }
                }
            }
        }
        Ok(ev)
    }
}

impl Model {
    /// Evaluates with a throw-away cache; use an `Evaluator` for sweeps.
    pub fn eval(&self, tier: Tier) -> GeomResult<Evaluated> {
        Evaluator::new().eval(&self.list, tier)
    }
}

impl Evaluated {
    pub fn bounds(&self) -> Aabb {
        self.bounds
    }
    pub fn regions(&self) -> &[crate::complex::Region] {
        &self.complex().regions
    }
    pub fn edges(&self) -> &[crate::complex::Edge] {
        &self.complex().edges
    }
    pub fn vertices(&self) -> &[crate::complex::Vertex] {
        &self.complex().vertices
    }
    /// The layer stack of a 3D model (the overlay is the common refinement of all layers).
    pub fn layer_stack(&self) -> Option<&crate::stack::LayerStack> {
        self.complex.as_ref()?.stack.as_deref()
    }
    /// Pure 3D B-rep cell complex (`Complex3`) populated automatically on 3D evaluations at `Tier::Complex` and above.
    pub fn complex3(&self) -> Option<&crate::complex::Complex3> {
        self.complex.as_ref()?.complex3()
    }
    /// Watertight `TaggedPlc` surface triangulation attached to `Complex3`, if populated.
    pub fn tagged_plc(&self) -> Option<&crate::surface3::TaggedPlc> {
        self.complex3()?.tagged_plc.as_ref()
    }
    /// 3D crease edges (shared by two or more faces); empty in 2D, where `edges()` are the boundary curves.
    pub fn edges3(&self) -> &[crate::complex::Edge3] {
        &self.complex().edges3
    }
    pub fn faces(&self) -> &[crate::complex::Face] {
        &self.complex().faces
    }
    /// Outward normals sampled over facet `i` (see `Complex::facet_normals`).
    pub fn facet_normals(&self, i: u32) -> Vec<V3> {
        self.complex().facet_normals(i)
    }
    pub fn complex(&self) -> &Complex {
        self.complex.as_ref().expect("this evaluation did not reach the Complex tier")
    }
    pub fn scene(&self) -> &Scene {
        self.scene.as_ref().expect("scene")
    }
    /// Region id containing `p` (painter rule), without building the arrangement.
    pub fn classify(&self, p: V3) -> Option<u32> {
        if let Some(ps) = &self.plc3_scene {
            let i = ps.classify(p)?;
            return match &self.complex {
                Some(c) => c.scene_to_region.get(i).copied().flatten(),
                None => Some(i as u32),
            };
        }
        let s = self.scene();
        let pm = crate::scene::axis_perm(s.axis);
        let i = s.classify([p[pm[0]], p[pm[1]], p[pm[2]]])?;
        match &self.complex {
            Some(c) => c.scene_to_region[i],
            None => Some(i as u32),
        }
    }
    /// Distance from `p` to the nearest primitive boundary, at most `margin`.
    pub fn sdf_bound(&self, p: V3, margin: f64) -> f64 {
        if let Some(ps) = &self.plc3_scene {
            return ps.sdf_bound(p, margin);
        }
        let s = self.scene();
        let pm = crate::scene::axis_perm(s.axis);
        s.sdf_bound([p[pm[0]], p[pm[1]], p[pm[2]]], margin)
    }
    pub fn tol(&self) -> f64 {
        1e-9 * self.bounds.diagonal()
    }
}

#[cfg(test)]
mod tests {
    use super::Tier;
    use crate::model::{Model, PmlCoordKind, Side};
    use crate::surface3::TaggedPlc;

    #[test]
    fn eval_populates_complex3_on_3d_complex_tier_and_exposes_tagged_plc() {
        let mut m3 = Model::new_3d();
        let bx = m3.box_("bx", (-1.0, -1.0, 0.0), (1.0, 1.0, 2.0));
        m3.overlay(&[("bx", bx)]);
        m3.pml_outward("pml_x", PmlCoordKind::Cartesian, &[Side::XMin, Side::XMax], 0.2, 2, 2.0);

        let ev_cls = m3.eval(Tier::Classify).unwrap();
        assert!(ev_cls.complex3().is_none());
        assert!(ev_cls.tagged_plc().is_none());

        let mut ev = m3.eval(Tier::Complex).unwrap();
        let c3 = ev.complex3().expect("3D Complex tier must populate complex3 automatically");
        assert_eq!(c3.faces.len(), ev.faces().len());
        assert_eq!(c3.edges3.len(), ev.edges3().len());
        assert_eq!(c3.regions.len(), ev.regions().len());
        assert!(ev.tagged_plc().is_none());

        ev.complex.as_mut().unwrap().complex3.as_mut().unwrap().tagged_plc = Some(TaggedPlc::default());
        assert!(ev.tagged_plc().is_some());

        let mut m2 = Model::new_2d();
        let r = m2.rect("r", (0.0, 0.0), (1.0, 1.0));
        m2.overlay(&[("r", r)]);
        let ev2 = m2.eval(Tier::Complex).unwrap();
        assert!(ev2.complex3().is_none());
        assert!(ev2.tagged_plc().is_none());
    }
}
