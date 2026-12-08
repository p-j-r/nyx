// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Editing the geometry of a project: every edit of a `geom` feature list the window or a host can make, as a function that either does it
//! or leaves the list untouched and says why. The operations and their arguments come from `geomdesc`, so a new operation in geom
//! is available here (and as a tool) without a change in this file. Features are named by name, never by id, in this interface.

use crate::geomdesc::{args_of, build_op, find, kind_of};
use geom::expr::{Env, Expr};
use geom::math::Aabb;
use geom::model::{
    check_name, Feature, FeatureId, FeatureList, NameScheme, Op, Origin, Param, RegionDef, RegionKind, TStep,
};
use nyx_physics::Error;
use serde_json::{json, Value};
use std::collections::BTreeSet;

fn bad(e: geom::GeomError) -> Error {
    Error::Invalid(e.to_string())
}

/// Applies `edit` to a copy; the copy replaces the list only if it is still a valid feature list.
fn transact<R>(list: &mut FeatureList, edit: impl FnOnce(&mut FeatureList) -> Result<R, Error>) -> Result<R, Error> {
    let mut copy = list.clone();
    let r = edit(&mut copy)?;
    copy.validate().map_err(bad)?;
    *list = copy;
    Ok(r)
}

fn index_of(list: &FeatureList, name: &str) -> Result<usize, Error> {
    list.features.iter().position(|f| f.name == name).ok_or_else(|| {
        Error::invalid(format!(
            "there is no feature named '{name}' (the features are: {})",
            list.features.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(", ")
        ))
    })
}

fn next_id(list: &FeatureList) -> u32 {
    list.features.iter().map(|f| f.id).max().map_or(1, |m| m + 1)
}

/// A name for a feature the caller did not name: the kind in lower case and the first number not yet used (`rect1`, `rect2`).
fn auto_name(list: &FeatureList, kind: &str) -> String {
    let base = kind.to_lowercase();
    (1..).map(|n| format!("{base}{n}")).find(|c| list.feature_by_name(c).is_none()).expect("a free name exists")
}

/// Adds the feature `kind` built from `args` (see `geomdesc`); returns the name it was given.
pub fn add_feature(list: &mut FeatureList, kind: &str, name: Option<&str>, args: &Value) -> Result<String, Error> {
    if find(kind).is_none() {
        return Err(Error::invalid(format!("there is no operation '{kind}'")));
    }
    transact(list, |l| {
        let name = match name {
            Some(n) => n.to_string(),
            None => auto_name(l, kind),
        };
        check_name("feature", &name).map_err(bad)?;
        if l.feature_by_name(&name).is_some() {
            return Err(Error::invalid(format!("a feature named '{name}' exists; names must be unique")));
        }
        let op = build_op(l, kind, args)?;
        let id = next_id(l);
        l.features.push(Feature { id, name: name.clone(), op, suppressed: false, origin: Origin::Code, tags: vec![] });
        Ok(name)
    })
}

/// Changes some fields of a feature; `fields` holds only the fields to change, in the same form `add_feature` takes.
pub fn update_feature(list: &mut FeatureList, name: &str, fields: &Value) -> Result<(), Error> {
    let changes =
        fields.as_object().ok_or_else(|| Error::invalid("`fields` must be an object of the fields to change"))?;
    transact(list, |l| {
        let i = index_of(l, name)?;
        let kind = kind_of(&l.features[i].op);
        let mut args = args_of(l, &l.features[i].op);
        for (k, v) in changes {
            args[k] = v.clone();
        }
        // a feature may refer only to earlier ones: build against the part of the list before it
        let mut before = l.clone();
        before.features.truncate(i);
        l.features[i].op = build_op(&before, kind, &args)?;
        Ok(())
    })
}

/// Removes a feature that no later feature uses.
pub fn remove_feature(list: &mut FeatureList, name: &str) -> Result<(), Error> {
    transact(list, |l| {
        let i = index_of(l, name)?;
        let id = l.features[i].id;
        let users: Vec<&str> =
            l.features.iter().filter(|f| f.op.inputs().contains(&id)).map(|f| f.name.as_str()).collect();
        if !users.is_empty() {
            return Err(Error::invalid(format!(
                "'{name}' is used by {}; remove or change those first",
                users.join(", ")
            )));
        }
        l.features.remove(i);
        Ok(())
    })
}

pub fn rename_feature(list: &mut FeatureList, name: &str, new_name: &str) -> Result<(), Error> {
    transact(list, |l| {
        let i = index_of(l, name)?;
        check_name("feature", new_name).map_err(bad)?;
        if name != new_name && l.feature_by_name(new_name).is_some() {
            return Err(Error::invalid(format!("a feature named '{new_name}' exists")));
        }
        l.features[i].name = new_name.into();
        Ok(())
    })
}

/// Suppressed features stay in the list and are skipped when the model is evaluated.
pub fn suppress_feature(list: &mut FeatureList, name: &str, suppressed: bool) -> Result<(), Error> {
    transact(list, |l| {
        let i = index_of(l, name)?;
        l.features[i].suppressed = suppressed;
        Ok(())
    })
}

/// Adds or removes a tag of a feature (`remove` true removes it).
pub fn tag_feature(list: &mut FeatureList, name: &str, tag: &str, remove: bool) -> Result<(), Error> {
    transact(list, |l| {
        let i = index_of(l, name)?;
        let tags = &mut l.features[i].tags;
        if remove {
            tags.retain(|t| t != tag);
        } else if !tags.iter().any(|t| t == tag) {
            tags.push(tag.into());
        }
        Ok(())
    })
}

/// Sets a model parameter (a number, or an expression over the other parameters); creates it when new.
pub fn set_param(list: &mut FeatureList, name: &str, value: &Value) -> Result<(), Error> {
    let expr: Expr = match value {
        Value::Number(n) => Expr::Num(n.as_f64().ok_or_else(|| Error::invalid("the value is not a finite number"))?),
        Value::String(s) => Expr::Text(s.clone()),
        other => return Err(Error::invalid(format!("a parameter is a number or an expression text, not {other}"))),
    };
    transact(list, |l| {
        check_name("parameter", name).map_err(bad)?;
        match l.params.iter_mut().find(|p| p.name == name) {
            Some(p) => p.value = expr,
            None => l.params.push(Param { name: name.into(), value: expr }),
        }
        Ok(())
    })
}

pub fn remove_param(list: &mut FeatureList, name: &str) -> Result<(), Error> {
    transact(list, |l| {
        let n = l.params.len();
        l.params.retain(|p| p.name != name);
        if l.params.len() == n {
            return Err(Error::invalid(format!("there is no parameter '{name}'")));
        }
        Ok(())
    })
}

/// The feature list as a host reads it: each feature with its kind and its arguments in the form the add tools take.
pub fn describe(list: &FeatureList) -> Value {
    json!({
        "dim": list.dim,
        "params": list.params.iter().map(|p| json!({ "name": p.name, "value": p.value })).collect::<Vec<_>>(),
        "features": list.features.iter().map(|f| json!({
            "name": f.name,
            "kind": kind_of(&f.op),
            "suppressed": f.suppressed,
            "tags": f.tags,
            "args": args_of(list, &f.op),
        })).collect::<Vec<_>>(),
    })
}

/// Evaluates the model and returns the names a problem can refer to: regions and boundaries, before any mesh exists.
pub fn names(list: &FeatureList) -> Result<Value, Error> {
    names_with_eval(list).map(|(v, _)| v)
}

/// Evaluates the model at `Tier::Complex` and returns both the `geometry_names` JSON payload and the evaluated model.
pub fn names_with_eval(list: &FeatureList) -> Result<(Value, geom::eval::Evaluated), Error> {
    let empty = std::collections::BTreeMap::new();
    names_with_eval_assets(list, &empty)
}

/// Evaluates the model at `Tier::Complex` with `plc_assets` and returns `(geometry_names, evaluated)`.
pub fn names_with_eval_assets(
    list: &FeatureList,
    plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
) -> Result<(Value, geom::eval::Evaluated), Error> {
    let ev = geom::eval::Evaluator::new()
        .eval_with_assets(list, geom::eval::Tier::Complex, plc_assets)
        .map_err(|e| Error::invalid(format!("the geometry does not evaluate: {e}")))?;
    let labels = ev.label_map().map_err(|e| Error::invalid(format!("the geometry has no consistent names: {e}")))?;
    let mut boundaries: Vec<String> = labels.boundaries.iter().map(|b| b.name.clone()).collect();
    if ev.complex().dim == 3 {
        for s in ev.complex().sheet_names() {
            boundaries.push(format!("{s}:edge"));
        }
    }
    boundaries.sort_unstable();
    boundaries.dedup();
    let regions: Vec<Value> = labels
        .domains
        .iter()
        .map(|d| {
            let mut obj = serde_json::Map::new();
            obj.insert("label".into(), json!(d.id));
            obj.insert("name".into(), json!(d.name));
            obj.insert("kind".into(), json!(format!("{:?}", d.kind)));
            if let Some(r) = ev.regions().get(d.region as usize) {
                obj.insert("measure".into(), json!(r.measure));
                obj.insert("bbox".into(), json!({ "min": r.bbox.lo, "max": r.bbox.hi }));
            }
            Value::Object(obj)
        })
        .collect();
    let b = ev.bounds();
    let out = json!({
        "regions": regions,
        "boundaries": boundaries,
        "groups": labels.groups.iter().map(|g| json!({ "name": g.name, "rule": g.rule })).collect::<Vec<_>>(),
        "bounds": { "min": b.lo, "max": b.hi },
    });
    Ok((out, ev))
}

fn resolve_clearance_selector(ev: &geom::eval::Evaluated, raw: &str) -> Result<geom::select::Selector, Error> {
    let s = raw.trim();
    if s.is_empty() {
        return Err(Error::invalid("selector cannot be empty"));
    }
    if let Ok(sel) = geom::select::Selector::parse(s) {
        return Ok(sel);
    }
    if let Some((lhs, rhs)) = s.split_once('|') {
        if !lhs.contains('(') && !rhs.contains('(') && !rhs.contains('|') {
            return Ok(geom::select::Selector::Interface(lhs.trim().to_string(), Some(rhs.trim().to_string())));
        }
    }
    if ev.regions().iter().any(|r| r.name == s) {
        return Ok(geom::select::Selector::Region(s.to_string()));
    }
    if ev.list.features.iter().any(|f| !f.suppressed && f.name == s) {
        return Ok(geom::select::Selector::Name(s.to_string()));
    }
    geom::select::Selector::parse(s).map_err(|e| Error::invalid(format!("invalid selector '{s}': {e}")))
}

/// Computes exact minimum Euclidean clearance between two resolved selector strings without meshing.
pub fn clearance(list: &FeatureList, sel_a: &str, sel_b: &str) -> Result<Value, Error> {
    let empty = std::collections::BTreeMap::new();
    clearance_with_assets(list, &empty, sel_a, sel_b)
}

/// Like [`clearance`], resolving `Op::ImportPlc` assets from `plc_assets`.
pub fn clearance_with_assets(
    list: &FeatureList,
    plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
    sel_a: &str,
    sel_b: &str,
) -> Result<Value, Error> {
    let ev = geom::eval::Evaluator::new()
        .eval_with_assets(list, geom::eval::Tier::Complex, plc_assets)
        .map_err(|e| Error::invalid(format!("the geometry does not evaluate: {e}")))?;
    let sa = resolve_clearance_selector(&ev, sel_a)?;
    let sb = resolve_clearance_selector(&ev, sel_b)?;
    let rep = ev
        .clearance(&sa, &sb)
        .map_err(|e| Error::invalid(format!("clearance between '{sel_a}' and '{sel_b}': {e}")))?;
    Ok(json!({
        "distance": rep.distance,
        "status": rep.status,
        "witness_a": rep.witness_a,
        "witness_b": rep.witness_b,
    }))
}

/// Fast point-in-region and primitive SDF bound probe (`Tier::Classify`, no arrangement/mesh built).
pub fn probe(list: &FeatureList, points: &[Vec<f64>]) -> Result<Value, Error> {
    let empty = std::collections::BTreeMap::new();
    probe_with_assets(list, &empty, points)
}

/// Like [`probe`], resolving `Op::ImportPlc` assets from `plc_assets`.
pub fn probe_with_assets(
    list: &FeatureList,
    plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
    points: &[Vec<f64>],
) -> Result<Value, Error> {
    if points.is_empty() {
        return Err(Error::invalid("points must be a non-empty array of [x, z] or [x, y, z] coordinates"));
    }
    let mut coords = Vec::with_capacity(points.len());
    for (idx, p) in points.iter().enumerate() {
        let pt3 = match p.as_slice() {
            [x, z] => [*x, 0.0, *z],
            [x, y, z] => [*x, *y, *z],
            _ => {
                return Err(Error::invalid(format!(
                    "points[{idx}] must have 2 ([x, z]) or 3 ([x, y, z]) coordinates, got {}",
                    p.len()
                )));
            }
        };
        if !pt3.iter().all(|v| v.is_finite()) {
            return Err(Error::invalid(format!("points[{idx}] contains non-finite coordinates")));
        }
        coords.push(pt3);
    }
    let ev = geom::eval::Evaluator::new()
        .eval_with_assets(list, geom::eval::Tier::Classify, plc_assets)
        .map_err(|e| Error::invalid(format!("the geometry does not evaluate: {e}")))?;
    let b = ev.bounds();
    let diag = if b.is_empty() { 1.0 } else { b.diagonal().max(1.0) };
    let center = if b.is_empty() { [0.0, 0.0, 0.0] } else { b.center() };

    let mut out = Vec::with_capacity(coords.len());
    for pt3 in coords {
        let region_id = ev.classify(pt3);
        let region = region_id.and_then(|id| {
            if let Some(ps) = &ev.plc3_scene {
                ps.regions.get(id as usize).map(|r| r.name.clone())
            } else {
                ev.scene().regions.get(id as usize).map(|r| r.name.clone())
            }
        });
        let dx = pt3[0] - center[0];
        let dy = pt3[1] - center[1];
        let dz = pt3[2] - center[2];
        let margin = (dx * dx + dy * dy + dz * dz).sqrt() + 2.0 * diag;
        let sdf_bound = ev.sdf_bound(pt3, margin);
        out.push(json!({
            "point": pt3,
            "region": region,
            "region_id": region_id,
            "sdf_bound": sdf_bound,
        }));
    }
    Ok(json!({ "points": out }))
}

/// Replaces the whole feature list (the window edits it as a whole); it must be a valid list of the same dimension class (2 or 3).
pub fn set_all(list: &mut FeatureList, new: FeatureList) -> Result<(), Error> {
    new.validate().map_err(bad)?;
    *list = new;
    Ok(())
}

// ------------------------------------------------------------------------------------------------------------- place_on / align

#[derive(Clone, Copy, PartialEq, Eq)]
enum AlignMode {
    Min,
    Center,
    Max,
    None,
}

fn is_post_op(op: &Op) -> bool {
    matches!(
        op,
        Op::Overlay { .. } | Op::Pml { .. } | Op::Cut { .. } | Op::Periodic { .. } | Op::Size { .. } | Op::Tag { .. }
    )
}

fn resolve_feature_index(list: &FeatureList, v: &Value, what: &str) -> Result<usize, Error> {
    match v {
        Value::Number(n) if n.is_u64() => {
            let id = n.as_u64().unwrap() as u32;
            list.features
                .iter()
                .position(|f| f.id == id)
                .ok_or_else(|| Error::invalid(format!("{what}: there is no feature with id {id}")))
        }
        Value::String(s) => {
            if let Some(i) = list.features.iter().position(|f| f.name == *s) {
                return Ok(i);
            }
            for f in &list.features {
                if !f.suppressed {
                    if let Op::Overlay { regions, .. } = &f.op {
                        if let Some(r) = regions.iter().find(|r| r.name == *s) {
                            if let Some(i) = list.features.iter().position(|x| x.id == r.input) {
                                return Ok(i);
                            }
                        }
                    }
                }
            }
            Err(Error::invalid(format!(
                "{what}: there is no feature named '{s}' (the features are: {})",
                list.features.iter().map(|f| f.name.as_str()).collect::<Vec<_>>().join(", ")
            )))
        }
        other => Err(Error::invalid(format!("{what}: a feature is given by its name or id, not {other}"))),
    }
}

fn is_2d_profile_tree(list: &FeatureList, id: FeatureId, depth: usize) -> bool {
    if depth > 256 {
        return false;
    }
    let Some(f) = list.feature(id) else { return false };
    match &f.op {
        Op::Rect { .. }
        | Op::Circle { .. }
        | Op::Ellipse { .. }
        | Op::Polygon { .. }
        | Op::Polygons { .. }
        | Op::RoundedRect { .. }
        | Op::Contour { .. }
        | Op::Fillet2d { .. }
        | Op::Chamfer2d { .. }
        | Op::Offset2d { .. } => true,
        Op::Transform { input, .. } | Op::Pattern { input, .. } => is_2d_profile_tree(list, *input, depth + 1),
        Op::Union { ids } | Op::Intersect { ids } => {
            !ids.is_empty() && ids.iter().all(|&c| is_2d_profile_tree(list, c, depth + 1))
        }
        Op::Difference { a, .. } => is_2d_profile_tree(list, *a, depth + 1),
        Op::Imprint { target, .. } | Op::Split { target, .. } => is_2d_profile_tree(list, *target, depth + 1),
        _ => false,
    }
}

fn param_env(list: &FeatureList, ctx: &str) -> Result<Env, Error> {
    let mut env = Env::default();
    for p in &list.params {
        let val = env.eval(&p.value, &p.name).map_err(|e| Error::invalid(format!("{ctx}: {e}")))?;
        env.vars.push((p.name.clone(), val));
    }
    Ok(env)
}

fn eval_scalar_arg(env: &Env, v: Option<&Value>, default: f64, what: &str) -> Result<f64, Error> {
    match v {
        None | Some(Value::Null) => Ok(default),
        Some(Value::Number(n)) => n
            .as_f64()
            .filter(|x| x.is_finite())
            .ok_or_else(|| Error::invalid(format!("{what} must be a finite number"))),
        Some(Value::String(s)) => {
            env.eval(&Expr::Text(s.clone()), what).map_err(|e| Error::invalid(format!("{what}: {e}")))
        }
        Some(other) => Err(Error::invalid(format!("{what} must be a number or parameter expression, not {other}"))),
    }
}

fn eval_isolated_bbox_with_assets(
    list: &FeatureList,
    plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
    feat_id: FeatureId,
    eval_dim: u8,
    ctx: &str,
) -> Result<Aabb, Error> {
    let mut needed = BTreeSet::new();
    let mut stack = vec![feat_id];
    while let Some(id) = stack.pop() {
        if !needed.insert(id) {
            continue;
        }
        let Some(f) = list.feature(id) else {
            return Err(Error::invalid(format!("{ctx}: missing referenced feature id {id}")));
        };
        if f.suppressed {
            return Err(Error::invalid(format!("{ctx}: referenced feature '{}' is suppressed", f.name)));
        }
        for child in f.op.inputs() {
            stack.push(child);
        }
    }
    let mut features: Vec<Feature> = list.features.iter().filter(|f| needed.contains(&f.id)).cloned().collect();
    let ov_id = features.iter().map(|f| f.id).max().map_or(1, |m| m + 1);
    features.push(Feature {
        id: ov_id,
        name: "_bbox_overlay".into(),
        op: Op::Overlay {
            regions: vec![RegionDef {
                name: "_bbox".into(),
                input: feat_id,
                kind: RegionKind::Material,
                pinned_id: None,
            }],
            pins: vec![],
            naming: NameScheme::Feature,
        },
        suppressed: false,
        origin: Origin::Code,
        tags: vec![],
    });
    let scratch = FeatureList { format: geom::model::FORMAT, dim: eval_dim, params: list.params.clone(), features };
    let ev = geom::eval::Evaluator::new()
        .eval_with_assets(&scratch, geom::eval::Tier::Complex, plc_assets)
        .map_err(|e| Error::invalid(format!("{ctx}: failed to evaluate feature bounding box: {e}")))?;
    let mut bb = Aabb::EMPTY;
    for r in ev.regions() {
        if r.measure > 0.0 && !r.bbox.is_empty() {
            bb = bb.union(&r.bbox);
        }
    }
    if bb.is_empty() {
        bb = ev.bounds();
    }
    if bb.is_empty() || !bb.lo.iter().chain(&bb.hi).all(|x| x.is_finite()) {
        return Err(Error::invalid(format!("{ctx}: evaluated bounding box is empty or non-finite")));
    }
    Ok(bb)
}

/// Evaluates the world-space bounding box of feature `idx`, returning `(bbox, is_2d_profile_in_3d)`.
fn feature_bbox_with_assets(
    list: &FeatureList,
    plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
    idx: usize,
    ctx: &str,
) -> Result<(Aabb, bool), Error> {
    let f = &list.features[idx];
    if f.suppressed {
        return Err(Error::invalid(format!("{ctx}: feature '{}' is suppressed", f.name)));
    }
    if is_post_op(&f.op) {
        return Err(Error::invalid(format!("{ctx}: feature '{}' ({}) has no bounding box", f.name, kind_of(&f.op))));
    }
    if list.dim == 2 {
        let bb = eval_isolated_bbox_with_assets(list, plc_assets, f.id, 2, ctx)?;
        return Ok((bb, false));
    }
    if is_2d_profile_tree(list, f.id, 0) {
        let bb2 = eval_isolated_bbox_with_assets(list, plc_assets, f.id, 2, ctx)?;
        return Ok((Aabb { lo: [bb2.lo[0], bb2.lo[2], 0.0], hi: [bb2.hi[0], bb2.hi[2], 0.0] }, true));
    }
    if let Op::Sheet { input, z, thickness, etch_depth } = &f.op {
        let env = param_env(list, ctx)?;
        let z0 = env.eval(z, "Sheet.z").map_err(|e| Error::invalid(format!("{ctx}: {e}")))?;
        let tm = env.eval(thickness, "Sheet.thickness").map_err(|e| Error::invalid(format!("{ctx}: {e}")))?;
        let te = env.eval(etch_depth, "Sheet.etch_depth").map_err(|e| Error::invalid(format!("{ctx}: {e}")))?;
        let bb2 = eval_isolated_bbox_with_assets(list, plc_assets, *input, 2, ctx)?;
        return Ok((
            Aabb { lo: [bb2.lo[0], bb2.lo[2], z0 - te.max(0.0)], hi: [bb2.hi[0], bb2.hi[2], z0 + tm.max(0.0)] },
            false,
        ));
    }
    let bb = eval_isolated_bbox_with_assets(list, plc_assets, f.id, 3, ctx)?;
    Ok((bb, false))
}

fn bbox_json(bb: &Aabb) -> Value {
    json!({ "min": bb.lo, "max": bb.hi })
}

fn shifted_bbox(bb: &Aabb, delta: [f64; 3]) -> Aabb {
    Aabb {
        lo: [bb.lo[0] + delta[0], bb.lo[1] + delta[1], bb.lo[2] + delta[2]],
        hi: [bb.hi[0] + delta[0], bb.hi[1] + delta[1], bb.hi[2] + delta[2]],
    }
}

fn parse_align_mode(raw: &str, ctx: &str) -> Result<AlignMode, Error> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "center" | "centre" => Ok(AlignMode::Center),
        "min" => Ok(AlignMode::Min),
        "max" => Ok(AlignMode::Max),
        "none" => Ok(AlignMode::None),
        other => Err(Error::invalid(format!(
            "{ctx}: invalid align mode '{other}' (expected \"center\", \"min\", \"max\", or \"none\")"
        ))),
    }
}

fn parse_axis_token(raw: &str, dim: u8, is_2d_prof: bool, ctx: &str) -> Result<usize, Error> {
    match raw.trim().to_ascii_lowercase().as_str() {
        "x" => Ok(0),
        "y" => {
            if dim == 2 {
                Ok(2)
            } else {
                Ok(1)
            }
        }
        "z" => {
            if dim == 3 && is_2d_prof {
                Err(Error::invalid(format!("{ctx}: axis 'z' is not available on a 2D profile (use 'x' or 'y')")))
            } else {
                Ok(2)
            }
        }
        other => Err(Error::invalid(format!("{ctx}: unknown axis '{other}' (expected \"x\", \"y\", or \"z\")"))),
    }
}

fn insert_transform_feature(
    l: &mut FeatureList,
    target_idx: usize,
    target_id: FeatureId,
    name: Option<&str>,
    delta: [f64; 3],
) -> Result<String, Error> {
    let feat_name = match name {
        Some(n) => n.to_string(),
        None => auto_name(l, "Transform"),
    };
    check_name("feature", &feat_name).map_err(bad)?;
    if l.feature_by_name(&feat_name).is_some() {
        return Err(Error::invalid(format!("a feature named '{feat_name}' exists; names must be unique")));
    }
    let id = next_id(l);
    let feat = Feature {
        id,
        name: feat_name.clone(),
        op: Op::Transform {
            input: target_id,
            steps: vec![TStep::Translate([Expr::Num(delta[0]), Expr::Num(delta[1]), Expr::Num(delta[2])])],
        },
        suppressed: false,
        origin: Origin::Code,
        tags: vec![],
    };
    let insert_pos = l
        .features
        .iter()
        .position(|f| matches!(f.op, Op::Overlay { .. }))
        .filter(|&ov| ov > target_idx)
        .unwrap_or(l.features.len());
    l.features.insert(insert_pos, feat);
    Ok(feat_name)
}

/// Evaluates `target` and `on` bounding boxes and appends a parametric `Op::Transform` (`TStep::Translate`)
/// placing `target` onto `on`'s specified `face` with optional `clearance` and transverse `align`.
pub fn place_on(
    list: &mut FeatureList,
    target: &Value,
    on: &Value,
    face: Option<&str>,
    clearance: Option<&Value>,
    align: Option<&Value>,
    name: Option<&str>,
) -> Result<Value, Error> {
    let empty = std::collections::BTreeMap::new();
    place_on_with_assets(list, &empty, target, on, face, clearance, align, name)
}

/// Like [`place_on`], resolving `Op::ImportPlc` assets from `plc_assets`.
#[allow(clippy::too_many_arguments)]
pub fn place_on_with_assets(
    list: &mut FeatureList,
    plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
    target: &Value,
    on: &Value,
    face: Option<&str>,
    clearance: Option<&Value>,
    align: Option<&Value>,
    name: Option<&str>,
) -> Result<Value, Error> {
    transact(list, |l| {
        let t_idx = resolve_feature_index(l, target, "place_on.target")?;
        let r_idx = resolve_feature_index(l, on, "place_on.on")?;
        let t_id = l.features[t_idx].id;
        let t_name = l.features[t_idx].name.clone();
        let r_name = l.features[r_idx].name.clone();

        let (t_bb, t_2d_prof) = feature_bbox_with_assets(l, plc_assets, t_idx, "place_on.target")?;
        let (r_bb, r_2d_prof) = feature_bbox_with_assets(l, plc_assets, r_idx, "place_on.on")?;
        if l.dim == 3 && t_2d_prof != r_2d_prof {
            return Err(Error::invalid(
                "place_on cannot mix a 2D profile feature and a 3D feature; extrude, revolve, or sweep the 2D profile first",
            ));
        }

        let is_2d_cross = l.dim == 2;
        let is_3d_prof = l.dim == 3 && t_2d_prof;
        let default_face = if is_3d_prof { "ymax" } else { "zmax" };
        let face_raw = face.unwrap_or(default_face).trim().to_ascii_lowercase();
        let (face_axis, is_max, canonical_face) = match face_raw.as_str() {
            "xmin" | "-x" => (0usize, false, "xmin"),
            "xmax" | "+x" => (0usize, true, "xmax"),
            "ymin" | "-y" => {
                if is_2d_cross {
                    (2usize, false, "zmin")
                } else {
                    (1usize, false, "ymin")
                }
            }
            "ymax" | "+y" => {
                if is_2d_cross {
                    (2usize, true, "zmax")
                } else {
                    (1usize, true, "ymax")
                }
            }
            "zmin" | "-z" => {
                if is_3d_prof {
                    return Err(Error::invalid(
                        "place_on: `face` 'zmin' is invalid for 2D profiles (use xmin, xmax, ymin, or ymax)",
                    ));
                }
                (2usize, false, "zmin")
            }
            "zmax" | "+z" => {
                if is_3d_prof {
                    return Err(Error::invalid(
                        "place_on: `face` 'zmax' is invalid for 2D profiles (use xmin, xmax, ymin, or ymax)",
                    ));
                }
                (2usize, true, "zmax")
            }
            other => {
                return Err(Error::invalid(format!(
                    "place_on: invalid `face` '{other}' (expected xmin, xmax, ymin, ymax, zmin, or zmax)"
                )));
            }
        };

        let env = param_env(l, "place_on")?;
        let clearance_val = eval_scalar_arg(&env, clearance, 0.0, "place_on.clearance")?;

        let active_axes: &[usize] = if is_2d_cross {
            &[0, 2]
        } else if is_3d_prof {
            &[0, 1]
        } else {
            &[0, 1, 2]
        };
        let transverse: Vec<usize> = active_axes.iter().copied().filter(|&a| a != face_axis).collect();
        let mut modes: Vec<(usize, AlignMode)> = transverse.iter().map(|&ax| (ax, AlignMode::Center)).collect();

        match align {
            None | Some(Value::Null) => {}
            Some(Value::String(s)) => {
                let m = parse_align_mode(s, "place_on.align")?;
                for (_, mode) in &mut modes {
                    *mode = m;
                }
            }
            Some(Value::Array(arr)) => {
                if arr.len() != transverse.len() {
                    return Err(Error::invalid(format!(
                        "place_on.align: expected {} mode(s) for transverse axes, got {}",
                        transverse.len(),
                        arr.len()
                    )));
                }
                for (i, v) in arr.iter().enumerate() {
                    let s = v.as_str().ok_or_else(|| Error::invalid("place_on.align items must be text"))?;
                    modes[i].1 = parse_align_mode(s, "place_on.align")?;
                }
            }
            Some(Value::Object(map)) => {
                for (k, v) in map {
                    let ax = parse_axis_token(k, l.dim, t_2d_prof, "place_on.align")?;
                    let s = v.as_str().ok_or_else(|| Error::invalid("place_on.align values must be text"))?;
                    let m = parse_align_mode(s, "place_on.align")?;
                    if let Some((_, slot)) = modes.iter_mut().find(|(a, _)| *a == ax) {
                        *slot = m;
                    } else {
                        return Err(Error::invalid(format!(
                            "place_on.align: axis '{k}' is the normal axis of face '{canonical_face}'"
                        )));
                    }
                }
            }
            Some(other) => {
                return Err(Error::invalid(format!(
                    "place_on.align must be \"center\"|\"min\"|\"max\"|\"none\", array, or map, not {other}"
                )));
            }
        }

        let mut delta = [0.0_f64; 3];
        delta[face_axis] = if is_max {
            (r_bb.hi[face_axis] + clearance_val) - t_bb.lo[face_axis]
        } else {
            (r_bb.lo[face_axis] - clearance_val) - t_bb.hi[face_axis]
        };
        for (ax, m) in modes {
            delta[ax] = match m {
                AlignMode::Center => 0.5 * (r_bb.lo[ax] + r_bb.hi[ax]) - 0.5 * (t_bb.lo[ax] + t_bb.hi[ax]),
                AlignMode::Min => r_bb.lo[ax] - t_bb.lo[ax],
                AlignMode::Max => r_bb.hi[ax] - t_bb.hi[ax],
                AlignMode::None => 0.0,
            };
        }

        let new_name = insert_transform_feature(l, t_idx, t_id, name, delta)?;
        let res_bb = shifted_bbox(&t_bb, delta);
        Ok(json!({
            "name": new_name,
            "target": t_name,
            "on": r_name,
            "face": canonical_face,
            "translation": delta,
            "target_bbox": bbox_json(&t_bb),
            "on_bbox": bbox_json(&r_bb),
            "result_bbox": bbox_json(&res_bb),
            "features": l.features.len(),
        }))
    })
}

/// Evaluates `target` and `to` bounding boxes and appends a parametric `Op::Transform` (`TStep::Translate`)
/// aligning `target`'s `min`/`center`/`max` coordinate(s) to `to`'s along `axes` plus optional `offset`.
pub fn align(
    list: &mut FeatureList,
    target: &Value,
    to: &Value,
    axes: Option<&Value>,
    mode: Option<&Value>,
    offset: Option<&Value>,
    name: Option<&str>,
) -> Result<Value, Error> {
    let empty = std::collections::BTreeMap::new();
    align_with_assets(list, &empty, target, to, axes, mode, offset, name)
}

/// Like [`align`], resolving `Op::ImportPlc` assets from `plc_assets`.
#[allow(clippy::too_many_arguments)]
pub fn align_with_assets(
    list: &mut FeatureList,
    plc_assets: &std::collections::BTreeMap<String, geom::surface3::TaggedPlc>,
    target: &Value,
    to: &Value,
    axes: Option<&Value>,
    mode: Option<&Value>,
    offset: Option<&Value>,
    name: Option<&str>,
) -> Result<Value, Error> {
    transact(list, |l| {
        let t_idx = resolve_feature_index(l, target, "align.target")?;
        let r_idx = resolve_feature_index(l, to, "align.to")?;
        let t_id = l.features[t_idx].id;
        let t_name = l.features[t_idx].name.clone();
        let r_name = l.features[r_idx].name.clone();

        let (t_bb, t_2d_prof) = feature_bbox_with_assets(l, plc_assets, t_idx, "align.target")?;
        let (r_bb, r_2d_prof) = feature_bbox_with_assets(l, plc_assets, r_idx, "align.to")?;
        if l.dim == 3 && t_2d_prof != r_2d_prof {
            return Err(Error::invalid(
                "align cannot mix a 2D profile feature and a 3D feature; extrude, revolve, or sweep the 2D profile first",
            ));
        }

        let is_2d_cross = l.dim == 2;
        let is_3d_prof = l.dim == 3 && t_2d_prof;
        let default_axes: Vec<usize> = if is_2d_cross {
            vec![0, 2]
        } else if is_3d_prof {
            vec![0, 1]
        } else {
            vec![0, 1, 2]
        };

        let mut selected = BTreeSet::new();
        match axes {
            None | Some(Value::Null) => selected.extend(default_axes.iter().copied()),
            Some(Value::String(s)) => {
                let low = s.trim().to_ascii_lowercase();
                if low == "all" {
                    selected.extend(default_axes.iter().copied());
                } else if low.contains(',') || low.contains(' ') {
                    for tok in low.split([',', ' ']).map(str::trim).filter(|t| !t.is_empty()) {
                        selected.insert(parse_axis_token(tok, l.dim, t_2d_prof, "align.axes")?);
                    }
                } else {
                    if low.is_empty() {
                        return Err(Error::invalid("align.axes cannot be empty"));
                    }
                    for ch in low.chars() {
                        let mut buf = [0u8; 4];
                        let tok = ch.encode_utf8(&mut buf);
                        selected.insert(parse_axis_token(tok, l.dim, t_2d_prof, "align.axes")?);
                    }
                }
            }
            Some(Value::Array(arr)) => {
                if arr.is_empty() {
                    return Err(Error::invalid("align.axes cannot be an empty list"));
                }
                for item in arr {
                    let s = item.as_str().ok_or_else(|| Error::invalid("align.axes items must be text"))?;
                    selected.insert(parse_axis_token(s, l.dim, t_2d_prof, "align.axes")?);
                }
            }
            Some(other) => {
                return Err(Error::invalid(format!(
                    "align.axes must be an axis name (e.g. \"x\", \"z\", \"xy\") or array of axis names, not {other}"
                )));
            }
        }
        if selected.is_empty() {
            return Err(Error::invalid("align.axes selected no axes"));
        }

        let parse_anchor = |v: &Value, ctx: &str| -> Result<AlignMode, Error> {
            let s =
                v.as_str().ok_or_else(|| Error::invalid(format!("{ctx} must be \"min\", \"center\", or \"max\"")))?;
            let m = parse_align_mode(s, ctx)?;
            if m == AlignMode::None {
                return Err(Error::invalid(format!("{ctx} cannot be \"none\" (use \"min\", \"center\", or \"max\")")));
            }
            Ok(m)
        };
        let (target_anchor, to_anchor) = match mode {
            None | Some(Value::Null) => (AlignMode::Center, AlignMode::Center),
            Some(Value::String(_)) => {
                let m = parse_anchor(mode.unwrap(), "align.mode")?;
                (m, m)
            }
            Some(Value::Object(obj)) => {
                let tm = match obj.get("target").filter(|v| !v.is_null()) {
                    Some(v) => parse_anchor(v, "align.mode.target")?,
                    None => AlignMode::Center,
                };
                let rm = match obj.get("to").filter(|v| !v.is_null()) {
                    Some(v) => parse_anchor(v, "align.mode.to")?,
                    None => AlignMode::Center,
                };
                (tm, rm)
            }
            Some(other) => {
                return Err(Error::invalid(format!(
                    "align.mode must be \"min\", \"center\", \"max\", or {{ target, to }}, not {other}"
                )));
            }
        };

        let env = param_env(l, "align")?;
        let mut off_vec = [0.0_f64; 3];
        match offset {
            None | Some(Value::Null) => {}
            Some(Value::Number(_)) | Some(Value::String(_)) => {
                let c = eval_scalar_arg(&env, offset, 0.0, "align.offset")?;
                for &ax in &selected {
                    off_vec[ax] = c;
                }
            }
            Some(Value::Array(arr)) => {
                if arr.len() == 2 && (is_2d_cross || is_3d_prof) {
                    let a0 = eval_scalar_arg(&env, Some(&arr[0]), 0.0, "align.offset[0]")?;
                    let a1 = eval_scalar_arg(&env, Some(&arr[1]), 0.0, "align.offset[1]")?;
                    off_vec[0] = a0;
                    off_vec[if is_2d_cross { 2 } else { 1 }] = a1;
                } else if arr.len() == 3 {
                    for k in 0..3 {
                        off_vec[k] = eval_scalar_arg(&env, Some(&arr[k]), 0.0, &format!("align.offset[{k}]"))?;
                    }
                    if is_2d_cross && off_vec[1].abs() > 1e-12 {
                        return Err(Error::invalid("align.offset: 2D cross-section y offset must be 0"));
                    }
                    if is_3d_prof && off_vec[2].abs() > 1e-12 {
                        return Err(Error::invalid("align.offset: 2D profile z offset must be 0"));
                    }
                } else {
                    return Err(Error::invalid(format!(
                        "align.offset array must have 3 elements (or 2 in 2D), got {}",
                        arr.len()
                    )));
                }
            }
            Some(other) => {
                return Err(Error::invalid(format!(
                    "align.offset must be a number, parameter expression, or coordinate vector, not {other}"
                )));
            }
        }

        let coord = |bb: &Aabb, ax: usize, m: AlignMode| match m {
            AlignMode::Min => bb.lo[ax],
            AlignMode::Center => 0.5 * (bb.lo[ax] + bb.hi[ax]),
            AlignMode::Max => bb.hi[ax],
            AlignMode::None => 0.0,
        };
        let mut delta = [0.0_f64; 3];
        let mut axis_names = Vec::with_capacity(selected.len());
        for &ax in &selected {
            delta[ax] = (coord(&r_bb, ax, to_anchor) - coord(&t_bb, ax, target_anchor)) + off_vec[ax];
            axis_names.push(match ax {
                0 => "x",
                1 => "y",
                _ => "z",
            });
        }

        let new_name = insert_transform_feature(l, t_idx, t_id, name, delta)?;
        let res_bb = shifted_bbox(&t_bb, delta);
        let mode_label = match target_anchor {
            AlignMode::Min => "min",
            AlignMode::Center => "center",
            AlignMode::Max => "max",
            AlignMode::None => "none",
        };
        Ok(json!({
            "name": new_name,
            "target": t_name,
            "to": r_name,
            "axes": axis_names,
            "mode": mode_label,
            "translation": delta,
            "target_bbox": bbox_json(&t_bb),
            "to_bbox": bbox_json(&r_bb),
            "result_bbox": bbox_json(&res_bb),
            "features": l.features.len(),
        }))
    })
}
