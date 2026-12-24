// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! `LabelMap`: the compiled, deterministic mapping between names and the integer labels the solvers consume. Domain label =
//! region (1-based in overlay order, pins honoured and checked); boundary label = one per facet (ordered by provenance, then
//! position), except pinned groups, whose fragments share the pinned integer. Ints are output; users address names and rules.

use crate::error::{GeomError, GeomResult};
use crate::eval::Evaluated;
use crate::model::{Op, RegionKind};
use crate::select::{EntityKind, Selector};
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct DomainLabel {
    pub id: i32,
    pub name: String,
    pub region: u32,
    pub kind: RegionKind,
    pub pinned: bool,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoundaryLabel {
    pub id: i32,
    pub name: String,
    /// facets (2D: edges) carrying this label
    pub entities: Vec<u32>,
    pub pinned: bool,
}

/// A named group of boundary labels and the rule that produced it.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Group {
    pub name: String,
    pub rule: String,
    pub labels: Vec<i32>,
}

/// Boundary-layer prism extrusion parameters attached to a 3D boundary label via `Op::Size`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BoundaryLayerRule {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub boundary_layers: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_layer: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub growth_ratio: Option<f64>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LabelMap {
    pub domains: Vec<DomainLabel>,
    pub boundaries: Vec<BoundaryLabel>,
    pub groups: Vec<Group>,
    /// 1-based boundary label -> physical metal film thickness `t_m` (m) for finite-thickness `Op::Sheet` facets.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub sheet_thickness_m: std::collections::BTreeMap<i32, f64>,
    /// 1-based boundary label -> substrate over-etch trench depth `t_e` (m) for etched `Op::Sheet` facets.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub sheet_etch_depth_m: std::collections::BTreeMap<i32, f64>,
    /// 1-based boundary label -> anisotropic boundary-layer prism rule from `Op::Size`.
    #[serde(default, skip_serializing_if = "std::collections::BTreeMap::is_empty")]
    pub boundary_layers: std::collections::BTreeMap<i32, BoundaryLayerRule>,
}

impl LabelMap {
    /// All boundary labels whose name is `name` (a face split into fragments has several).
    pub fn boundary(&self, name: &str) -> Vec<i32> {
        let mut v: Vec<i32> = self.boundaries.iter().filter(|b| b.name == name).map(|b| b.id).collect();
        for g in self.groups.iter().filter(|g| g.name == name) {
            v.extend(&g.labels);
        }
        v.sort_unstable();
        v.dedup();
        v
    }
    pub fn name_of_boundary(&self, id: i32) -> Option<&str> {
        self.boundaries.iter().find(|b| b.id == id).map(|b| b.name.as_str())
    }
    pub fn domain(&self, name: &str) -> Option<i32> {
        self.domains.iter().find(|d| d.name == name).map(|d| d.id)
    }
    pub fn name_of_domain(&self, id: i32) -> Option<&str> {
        self.domains.iter().find(|d| d.id == id).map(|d| d.name.as_str())
    }
    pub fn edges_of_label(&self, id: i32) -> Vec<u32> {
        self.boundaries.iter().filter(|b| b.id == id).flat_map(|b| b.entities.clone()).collect()
    }
    pub fn label_of_edge(&self, e: u32) -> Option<i32> {
        self.boundaries.iter().find(|b| b.entities.contains(&e)).map(|b| b.id)
    }
}

/// Smallest positive integer not in `used`, starting the search at `from`.
fn free(used: &[i32], from: &mut i32) -> i32 {
    while used.contains(from) {
        *from += 1;
    }
    let v = *from;
    *from += 1;
    v
}

pub fn compile(ev: &Evaluated) -> GeomResult<LabelMap> {
    let cx = ev.complex();
    // domains
    let mut used: Vec<i32> = vec![];
    for r in &cx.regions {
        if let Some(p) = r.pinned_id {
            if p <= 0 {
                return Err(GeomError(format!(
                    "region '{}' is pinned to the label {p}; domain labels must be positive",
                    r.name
                )));
            }
            if let Some(o) = cx.regions.iter().find(|o| o.pinned_id == Some(p) && o.name != r.name) {
                return Err(GeomError(format!(
                    "regions '{}' and '{}' are both pinned to the domain label {p}",
                    r.name, o.name
                )));
            }
            used.push(p);
        }
    }
    let mut next = 1;
    let domains: Vec<DomainLabel> = cx
        .regions
        .iter()
        .enumerate()
        .map(|(i, r)| DomainLabel {
            id: r.pinned_id.unwrap_or_else(|| free(&used, &mut next)),
            name: r.name.clone(),
            region: i as u32,
            kind: r.kind,
            pinned: r.pinned_id.is_some(),
        })
        .collect();

    // boundaries: pins first
    let n = cx.facet_count();
    let mut label_of: Vec<Option<(i32, String, bool)>> = vec![None; n];
    let mut bused: Vec<i32> = vec![];
    for pin in &ev.scene().pins {
        if pin.id <= 0 {
            return Err(GeomError(format!(
                "the pin of '{}' uses the boundary label {}; labels must be positive",
                pin.sel, pin.id
            )));
        }
        let r = ev.resolve_inner(&pin.sel, true)?;
        if cx.dim == 3 && r.set.kind == EntityKind::Edges {
            return Err(GeomError(format!(
                "pin '{}' selects 3D edges ({:?}), not 3D faces; boundary pins in 3D must select faces",
                pin.sel, r.set.ids
            )));
        }
        if r.set.kind == EntityKind::Regions || r.set.kind == EntityKind::Vertices {
            return Err(GeomError(format!(
                "the pin of '{}' selects {:?}; only boundary facets can be pinned",
                pin.sel, r.set.kind
            )));
        }
        if r.set.ids.is_empty() {
            return Err(GeomError(format!("the pin of '{}' to label {} matches nothing", pin.sel, pin.id)));
        }
        for &e in &r.set.ids {
            if let Some((o, _, _)) = &label_of[e as usize] {
                if *o != pin.id {
                    return Err(GeomError(format!(
                        "facet '{}' is selected by pins of both {} and {}",
                        cx.facet_name(e),
                        o,
                        pin.id
                    )));
                }
            }
            label_of[e as usize] = Some((pin.id, pin.sel.to_string(), true));
        }
        bused.push(pin.id);
    }
    let mut nb = 1;
    for (e, slot) in label_of.iter_mut().enumerate() {
        if slot.is_none() {
            *slot = Some((free(&bused, &mut nb), cx.facet_name(e as u32).to_string(), false));
        }
    }
    let mut boundaries: Vec<BoundaryLabel> = vec![];
    for (e, l) in label_of.into_iter().enumerate() {
        let (id, name, pinned) = l.unwrap();
        match boundaries.iter_mut().find(|b| b.id == id) {
            Some(b) => b.entities.push(e as u32),
            None => boundaries.push(BoundaryLabel { id, name, entities: vec![e as u32], pinned }),
        }
    }

    // groups: one per auto-name, one per tag
    let mut groups: Vec<Group> = vec![];
    let mut names: Vec<&str> = (0..n as u32).map(|e| cx.facet_name(e)).collect();
    names.sort_unstable();
    names.dedup();
    let labels_of = |ids: &[u32]| -> Vec<i32> {
        let mut v: Vec<i32> =
            boundaries.iter().filter(|b| b.entities.iter().any(|e| ids.contains(e))).map(|b| b.id).collect();
        v.sort_unstable();
        v
    };
    for nm in names {
        let ids: Vec<u32> = (0..n as u32).filter(|&e| cx.facet_name(e) == nm).collect();
        groups.push(Group {
            name: nm.to_string(),
            rule: Selector::Name(nm.to_string()).to_string(),
            labels: labels_of(&ids),
        });
    }
    let mut tags: Vec<String> = ev.list.features.iter().flat_map(|f| f.tags.iter().cloned()).collect();
    tags.extend(ev.list.features.iter().filter_map(|f| {
        if let Op::Tag { name, .. } = &f.op {
            Some(name.clone())
        } else {
            None
        }
    }));
    tags.extend(ev.scene().auto_tags.iter().map(|t| t.2.clone()));
    tags.sort();
    tags.dedup();
    for t in tags {
        let sel = Selector::Tag(t.clone());
        if let Ok(r) = ev.resolve_inner(&sel, true) {
            let is_facet = if cx.dim == 3 { r.set.kind == EntityKind::Faces } else { r.set.kind == EntityKind::Edges };
            if is_facet {
                groups.push(Group { name: t, rule: sel.to_string(), labels: labels_of(&r.set.ids) });
            }
        }
    }
    let mut sheet_thickness_m = std::collections::BTreeMap::new();
    let mut sheet_etch_depth_m = std::collections::BTreeMap::new();
    let mut boundary_layers = std::collections::BTreeMap::new();
    if cx.dim == 3 {
        for b in &boundaries {
            for &e in &b.entities {
                if let Some(f) = cx.faces.get(e as usize) {
                    if f.is_sheet() {
                        if let Some(tm) = cx.sheet_thickness(&f.name).filter(|&t| t > 0.0) {
                            sheet_thickness_m.insert(b.id, tm);
                        }
                        if let Some(te) = cx.sheet_etch_depth(&f.name).filter(|&t| t > 0.0) {
                            sheet_etch_depth_m.insert(b.id, te);
                        }
                    }
                }
            }
        }
        let mut face_to_label = vec![0i32; cx.faces.len()];
        for b in &boundaries {
            for &e in &b.entities {
                if let Some(slot) = face_to_label.get_mut(e as usize) {
                    *slot = b.id;
                }
            }
        }
        let mut insert_bl = |bid: i32, rule: &crate::sim::SizeRule| {
            if bid <= 0 {
                return;
            }
            let entry = boundary_layers.entry(bid).or_insert(BoundaryLayerRule {
                boundary_layers: None,
                first_layer: None,
                growth_ratio: None,
            });
            if let Some(n) = rule.boundary_layers {
                entry.boundary_layers = Some(n);
            }
            if let Some(fl) = rule.first_layer {
                entry.first_layer = Some(fl);
            }
            if let Some(gr) = rule.growth_ratio {
                entry.growth_ratio = Some(gr);
            }
        };
        for rule in ev.size_rules() {
            if rule.boundary_layers.is_none() && rule.first_layer.is_none() && rule.growth_ratio.is_none() {
                continue;
            }
            match rule.entities.kind {
                EntityKind::Faces => {
                    for &fid in &rule.entities.ids {
                        if let Some(&bid) = face_to_label.get(fid as usize) {
                            insert_bl(bid, rule);
                        }
                    }
                }
                EntityKind::Regions => {
                    for (fi, f) in cx.faces.iter().enumerate() {
                        let a_in = f.first.is_some_and(|r| rule.entities.ids.contains(&r));
                        let b_in = f.second.is_some_and(|r| rule.entities.ids.contains(&r));
                        if a_in ^ b_in {
                            insert_bl(face_to_label[fi], rule);
                        }
                    }
                }
                _ => {}
            }
        }
    }
    Ok(LabelMap { domains, boundaries, groups, sheet_thickness_m, sheet_etch_depth_m, boundary_layers })
}

impl Evaluated {
    pub fn label_map(&self) -> GeomResult<LabelMap> {
        compile(self)
    }

    /// Integer labels (boundary labels for facets, domain labels for regions) a selector resolves to.
    pub fn select_labels(&self, sel: &Selector) -> GeomResult<Vec<i32>> {
        let lm = compile(self)?;
        let r = self.resolve(sel)?;
        let mut v: Vec<i32> = match r.set.kind {
            EntityKind::Regions => r.set.ids.iter().map(|&i| lm.domains[i as usize].id).collect(),
            EntityKind::Vertices => {
                return Err(GeomError(format!("'{sel}' selects vertices, which have no integer label")))
            }
            EntityKind::Edges if self.complex().dim == 3 => {
                return Err(GeomError(format!("'{sel}' selects 3D edges, which have no boundary face label")))
            }
            EntityKind::Faces if self.complex().dim != 3 => {
                return Err(GeomError(format!("'{sel}' selects 3D faces, which do not exist in a 2D model")))
            }
            _ => r.set.ids.iter().filter_map(|&e| lm.label_of_edge(e)).collect(),
        };
        v.sort_unstable();
        v.dedup();
        Ok(v)
    }
}

#[cfg(test)]
mod tests {
    use crate::error::GeomErrorKind;
    use crate::eval::Tier;
    use crate::model::Model;
    use crate::select::Selector;

    #[test]
    fn polygon_edges_sharing_a_name_form_one_named_boundary() {
        // LA6.2: closed polygon with three edges named "wall"
        let mut m = Model::new_2d();
        let p = m.polygon_named(
            "p",
            &[(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (1.0, 1.5), (0.0, 1.0)],
            &["wall", "wall", "roof", "roof", "wall"],
        );
        m.overlay(&[("p", p)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let lm = ev.label_map().unwrap();
        let wall: Vec<&super::BoundaryLabel> = lm.boundaries.iter().filter(|b| b.name.ends_with("wall")).collect();
        let roof: Vec<&super::BoundaryLabel> = lm.boundaries.iter().filter(|b| b.name.ends_with("roof")).collect();
        assert_eq!(wall.iter().map(|b| b.entities.len()).sum::<usize>(), 3, "{:?}", lm.boundaries);
        assert_eq!(roof.iter().map(|b| b.entities.len()).sum::<usize>(), 2, "{:?}", lm.boundaries);
        let wall_name = wall[0].name.clone();
        assert!(wall.iter().all(|b| b.name == wall_name), "{:?}", lm.boundaries);
        let mut wall_ids: Vec<i32> = wall.iter().map(|b| b.id).collect();
        wall_ids.sort_unstable();
        assert_eq!(lm.boundary(&wall_name), wall_ids);
        assert_eq!(ev.select_labels(&Selector::Name(wall_name.clone())).unwrap(), wall_ids);
        // the roof labels are disjoint from the wall labels
        let roof_name = roof[0].name.clone();
        assert!(lm.boundary(&roof_name).iter().all(|l| !wall_ids.contains(l)));

        // open polyline (2D sheet) with repeated segment names evaluates cleanly and groups under the sheet name
        let mut ms = Model::new_2d();
        let air = ms.rect("air", (-2.0, -2.0), (2.0, 2.0));
        let wire = ms.polygon_named("wire", &[(-1.0, 0.0), (0.0, 0.5), (1.0, 0.0)], &["strip", "strip"]);
        ms.sheet("strip_sheet", wire, 0.0);
        ms.overlay(&[("Air", air)]);
        let evs = ms.eval(Tier::Complex).unwrap();
        let lms = evs.label_map().unwrap();
        let strip: Vec<&super::BoundaryLabel> = lms.boundaries.iter().filter(|b| b.name == "strip_sheet").collect();
        assert_eq!(strip.iter().map(|b| b.entities.len()).sum::<usize>(), 2, "{:?}", lms.boundaries);
        assert_eq!(lms.boundary("strip_sheet").len(), strip.len());

        // 3D extruded closed polygon with repeated edge names merges lateral face names into one boundary group
        let mut m3 = Model::new_3d();
        let prof =
            m3.polygon_named("p", &[(0.0, 0.0), (2.0, 0.0), (2.0, 1.0), (0.0, 1.0)], &["wall", "side", "wall", "side"]);
        let solid = m3.extrude_along("blk", crate::model::Axis::Z, prof, 0.0, 1.0);
        m3.overlay(&[("Blk", solid)]);
        let ev3 = m3.eval(Tier::Complex).unwrap();
        let lm3 = ev3.label_map().unwrap();
        let wall3: Vec<&super::BoundaryLabel> = lm3.boundaries.iter().filter(|b| b.name.ends_with("wall")).collect();
        assert_eq!(wall3.len(), 2, "{:?}", lm3.boundaries);
        assert_eq!(lm3.boundary(&wall3[0].name).len(), 2);
    }

    #[test]
    fn rejects_3d_edge_pins_and_select_labels_and_excludes_from_boundary_groups() {
        let mut m = Model::new_3d();
        let bx = m.box_("b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        m.overlay(&[("b", bx)]);
        let ev = m.eval(Tier::Complex).unwrap();
        let edge_name = ev.edges3()[0].name.clone();
        let edge_sel = Selector::Name(edge_name.clone());

        // 1. select_labels on a 3D edge selector must fail cleanly (never alias face IDs).
        let err = ev.select_labels(&edge_sel).unwrap_err();
        assert!(err.0.contains("selects 3D edges"), "unexpected error: {}", err.0);
        assert_eq!(err.kind(), GeomErrorKind::BadSelector);

        // 2. Pinning a 3D edge selector must return an error instead of indexing cx.faces.
        let mut mp = Model::new_3d();
        let bxp = mp.box_("b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        mp.overlay_defs(
            vec![crate::model::RegionDef {
                name: "b".into(),
                input: bxp,
                kind: crate::model::RegionKind::Material,
                pinned_id: None,
            }],
            vec![crate::model::LabelPin { sel: edge_sel.clone(), id: 10 }],
        );
        let evp = mp.eval(Tier::Complex).unwrap();
        let perr = evp.label_map().unwrap_err();
        assert!(perr.0.contains("selects 3D edges"), "unexpected pin error: {}", perr.0);
        assert_eq!(perr.kind(), GeomErrorKind::BadSelector);

        // 3. Tagging 3D edges must not pollute LabelMap::groups with aliased face IDs.
        let mut mt = Model::new_3d();
        let bxt = mt.box_("b", (0.0, 0.0, 0.0), (1.0, 1.0, 1.0));
        mt.overlay(&[("b", bxt)]);
        mt.tag("tag_edge", edge_sel, "my_edge_tag");
        let evt = mt.eval(Tier::Complex).unwrap();
        let lm = evt.label_map().unwrap();
        assert!(
            !lm.groups.iter().any(|g| g.name == "my_edge_tag"),
            "3D edge tag must not appear as a boundary face group: {:?}",
            lm.groups
        );
    }
}
