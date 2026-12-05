// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Default "Nyxling" critters spawned automatically whenever a blank experiment is created.
//!
//! Each dimension uses Nyx's real parametric CAD primitives, transforms, patterns, overlays,
//! and swept stacks — base-free, watertight, and cleanly meshed under `strict_mesh: true`.

use crate::examples::{typical, BlankDim};
use nyx_engine::facade::geom::model::{Axis, Model, TStep};
use nyx_engine::facade::physics::PropDesc;
use nyx_engine::{Engine, SweepLayer};
use serde_json::{json, Map, Value};
use std::collections::{BTreeMap, HashSet};

/// The automatic critter spawned for a blank experiment in each dimension.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CritterKind {
    Nyxling2D,
    Nyxling25D,
    Nyxling3D,
}

impl CritterKind {
    pub fn from_dim(dim: BlankDim) -> Self {
        match dim {
            BlankDim::TwoD => Self::Nyxling2D,
            BlankDim::ThreeDSwept => Self::Nyxling25D,
            BlankDim::ThreeDSolid => Self::Nyxling3D,
        }
    }
}

struct Scale2D {
    clad_min: (f64, f64),
    clad_max: (f64, f64),
    cx: f64,
    cz: f64,
    w: f64,
    h_body: f64,
    r_ear: f64,
    r_eye: f64,
    h_2d: f64,
    h_swept: f64,
    sweep_depth: f64,
}

fn scale_2d(physics: &str) -> Scale2D {
    if physics == "ems" {
        Scale2D {
            clad_min: (-2.0e-6, -1.5e-6),
            clad_max: (2.0e-6, 1.5e-6),
            cx: 0.0,
            cz: 0.0,
            w: 1.6e-6,
            h_body: 1.2e-6,
            r_ear: 0.34e-6,
            r_eye: 0.18e-6,
            h_2d: 1.8e-7,
            h_swept: 3.4e-7,
            sweep_depth: 1.8e-6,
        }
    } else {
        // Keeps clad on [0, 1] x [0, 1] so outer & plane(x = 0) / plane(x = 1) stay untouched.
        Scale2D {
            clad_min: (0.0, 0.0),
            clad_max: (1.0, 1.0),
            cx: 0.5,
            cz: 0.5,
            w: 0.42,
            h_body: 0.38,
            r_ear: 0.11,
            r_eye: 0.055,
            h_2d: 0.045,
            h_swept: 0.095,
            sweep_depth: 1.0,
        }
    }
}

fn add_critter_params(m: &mut Model, w: f64, h_body: f64, r_ear: f64, r_eye: f64) {
    m.param("w", w)
        .param("h_body", h_body)
        .param("r_ear", r_ear)
        .param("r_eye", r_eye);
}

fn build_2d_or_25d_model(s: &Scale2D, swept: bool) -> Model {
    let mut m = Model::new_2d();
    add_critter_params(&mut m, s.w, s.h_body, s.r_ear, s.r_eye);

    let cx = s.cx;
    let cz = s.cz;
    let clad = m.rect("clad_box", s.clad_min, s.clad_max);
    let head = m.rounded_rect(
        "head",
        (format!("{cx} - w / 2"), format!("{cz} - h_body / 2")),
        (format!("{cx} + w / 2"), format!("{cz} + h_body / 2")),
        "0.22 * h_body",
    );
    let ear_l = m.circle(
        "ear_l",
        (format!("{cx} - 0.33 * w"), format!("{cz} + 0.44 * h_body")),
        "r_ear",
    );
    let ear_r = m.transform(
        "ear_r",
        ear_l,
        vec![TStep::Mirror {
            axis: Axis::X,
            at: cx.into(),
        }],
    );

    let eye_l = m.circle(
        "eye_l",
        (format!("{cx} - 0.21 * w"), format!("{cz} + 0.06 * h_body")),
        "r_eye",
    );
    let eyes = m.linear_pattern("eyes", eye_l, ("0.42 * w", 0.0, 0.0), 2.0);

    if swept {
        // Place ears before body in painter order so only the protruding upper crescents carry
        // the `ears` label; layer `body` then cleanly remaps `ears -> clad` with zero notch cut.
        let ears = m.union("ears_u", &[ear_l, ear_r]);
        m.overlay(&[
            ("clad", clad),
            ("ears", ears),
            ("body", head),
            ("eyes", eyes),
        ]);
    } else {
        let body = m.union("body_u", &[head, ear_l, ear_r]);
        m.overlay(&[("clad", clad), ("body", body), ("eyes", eyes)]);
    }
    m
}

fn build_3d_model(physics: &str) -> (Model, f64) {
    let is_ems = physics == "ems";
    let scale = if is_ems { 10.0e-3 } else { 1.0 };
    let (ox, oy, oz) = if is_ems {
        (-5.0e-3, -5.0e-3, 0.0)
    } else {
        (0.0, 0.0, 0.0)
    };
    let cx = ox + 0.5 * scale;
    let cy = oy + 0.5 * scale;

    let mut m = Model::new_3d();
    add_critter_params(
        &mut m,
        0.40 * scale,
        0.38 * scale,
        0.085 * scale,
        0.060 * scale,
    );

    let host = m.box_(
        "host_box",
        (ox, oy, oz),
        (ox + scale, oy + scale, oz + scale),
    );
    let torso_prof = m.rounded_rect(
        "torso_prof",
        (format!("{cx} - w / 2"), format!("{cy} - 0.34 * w")),
        (format!("{cx} + w / 2"), format!("{cy} + 0.34 * w")),
        "0.18 * w",
    );
    let z_torso_lo = oz + 0.27 * scale;
    let torso = m.extrude_along(
        "torso",
        Axis::Z,
        torso_prof,
        z_torso_lo,
        format!("{z_torso_lo} + h_body"),
    );

    let ear_l = m.cylinder_along(
        "ear_l",
        Axis::Z,
        (format!("{cx} - 0.32 * w"), cy, oz + 0.57 * scale),
        "r_ear",
        0.20 * scale,
    );
    let ear_r = m.transform(
        "ear_r",
        ear_l,
        vec![TStep::Mirror {
            axis: Axis::X,
            at: cx.into(),
        }],
    );
    let body = m.union("body_u", &[torso, ear_l, ear_r]);

    let pedestal = m.cone_along(
        "pedestal",
        Axis::Z,
        (cx, cy, oz + 0.05 * scale),
        0.19 * scale,
        0.095 * scale,
        0.17 * scale,
    );

    let eye_l = m.sphere(
        "eye_l",
        (
            format!("{cx} - 0.21 * w"),
            cy - 0.030 * scale,
            oz + 0.47 * scale,
        ),
        "r_eye",
    );
    let eyes = m.linear_pattern("eyes", eye_l, ("0.42 * w", 0.0, 0.0), 2.0);

    let halo = m.torus_along(
        "halo",
        Axis::Z,
        (cx, cy, oz + 0.88 * scale),
        0.18 * scale,
        0.042 * scale,
    );

    m.overlay(&[
        ("host", host),
        ("body", body),
        ("pedestal", pedestal),
        ("eyes", eyes),
        ("halo", halo),
    ]);

    let h = if is_ems { 3.8e-3 } else { 0.38 };
    (m, h)
}

fn props_material(props: &[PropDesc], chosen_study: &str, eps_override: Option<f64>) -> Value {
    let mut mat = Map::new();
    for p in props {
        if matches!(
            p.kind,
            nyx_engine::facade::physics::PropKind::Matrix3x6
                | nyx_engine::facade::physics::PropKind::Dispersive
        ) {
            continue;
        }
        if !p.needed_by.is_empty() && !p.needed_by.iter().any(|s| s == chosen_study) {
            continue;
        }
        let mut v = p.default.unwrap_or_else(|| typical(&p.name));
        if p.name == "eps_r" {
            if let Some(ov) = eps_override {
                v = ov;
            }
        }
        mat.insert(p.name.clone(), json!(v));
    }
    Value::Object(mat)
}

fn library_material_names(engine: &Engine) -> HashSet<String> {
    engine
        .list_materials_resilient()
        .0
        .as_array()
        .map(|arr| {
            arr.iter()
                .filter_map(|m| m["name"].as_str().map(str::to_string))
                .collect()
        })
        .unwrap_or_default()
}

struct MaterialCtx<'a> {
    physics: &'a str,
    chosen_study: &'a str,
    props: &'a [PropDesc],
    lib_names: &'a HashSet<String>,
}

fn assign_region_material(
    engine: &mut Engine,
    mctx: &MaterialCtx<'_>,
    region: &str,
    preferred_lib: Option<&str>,
    eps_override: Option<f64>,
) -> Result<(), String> {
    let material = match preferred_lib {
        Some(name) if mctx.physics == "ems" && mctx.lib_names.contains(name) => json!(name),
        _ => props_material(mctx.props, mctx.chosen_study, eps_override),
    };
    engine
        .call(
            "set_material",
            &json!({ "physics": mctx.physics, "region": region, "material": material }),
        )
        .map(|_| ())
        .map_err(|e| format!("set_material ({region}): {e}"))
}

fn call_cmd(engine: &mut Engine, cmd: &str, args: Value) -> Result<(), String> {
    engine
        .call(cmd, &args)
        .map(|_| ())
        .map_err(|e| format!("{cmd}: {e}"))
}

/// Populates `engine` with the base-free default Nyxling critter matching `dim`, `physics`, and `study`.
pub fn build_blank_critter(
    engine: &mut Engine,
    physics: &str,
    study: Option<&str>,
    dim: BlankDim,
) -> Result<(), String> {
    let critter = CritterKind::from_dim(dim);

    match critter {
        CritterKind::Nyxling2D => {
            let s = scale_2d(physics);
            let m = build_2d_or_25d_model(&s, false);
            call_cmd(
                engine,
                "project_new",
                json!({ "title": "New simulation", "dim": 2, "h": s.h_2d }),
            )?;
            call_cmd(engine, "set_geometry", json!({ "geometry": m.list }))?;
            call_cmd(engine, "set_mesh", json!({ "strict_mesh": true }))?;
        }
        CritterKind::Nyxling25D => {
            let s = scale_2d(physics);
            let m = build_2d_or_25d_model(&s, true);
            call_cmd(
                engine,
                "project_new",
                json!({ "title": "New simulation", "dim": 2, "h": s.h_swept }),
            )?;
            call_cmd(engine, "set_geometry", json!({ "geometry": m.list }))?;
            let mut body_remap = BTreeMap::new();
            body_remap.insert("ears".to_string(), "clad".to_string());
            body_remap.insert("eyes".to_string(), "body".to_string());
            let layers = vec![
                SweepLayer {
                    thickness: 0.22 * s.sweep_depth,
                    n: 2,
                    domain_offset: 0,
                    fill: None,
                    regions: None,
                },
                SweepLayer {
                    thickness: 0.56 * s.sweep_depth,
                    n: 3,
                    domain_offset: 0,
                    fill: None,
                    regions: Some(body_remap),
                },
                SweepLayer {
                    thickness: 0.22 * s.sweep_depth,
                    n: 1,
                    domain_offset: 0,
                    fill: Some("clad".to_string()),
                    regions: None,
                },
            ];
            call_cmd(
                engine,
                "set_mesh",
                json!({ "sweep": layers, "strict_mesh": true }),
            )?;
        }
        CritterKind::Nyxling3D => {
            let (m, h) = build_3d_model(physics);
            call_cmd(
                engine,
                "project_new",
                json!({ "title": "New simulation", "dim": 3, "h": h }),
            )?;
            call_cmd(engine, "set_geometry", json!({ "geometry": m.list }))?;
            call_cmd(engine, "set_mesh", json!({ "strict_mesh": true }))?;
        }
    }

    let desc = engine
        .call("describe_physics", &json!({ "physics": physics }))
        .map_err(|e| e.to_string())?;
    let studies = desc["studies"].as_array().cloned().unwrap_or_default();
    let want = match dim {
        BlankDim::TwoD => "two",
        BlankDim::ThreeDSwept | BlankDim::ThreeDSolid => "three",
    };
    let chosen_study = match study.filter(|s| !s.is_empty()) {
        Some(s) => s.to_string(),
        None => studies
            .iter()
            .find(|s| matches!(s["dims"].as_str(), Some(d) if d == want || d == "both"))
            .or_else(|| studies.first())
            .and_then(|s| s["kind"].as_str())
            .ok_or("this physics lists no study")?
            .to_string(),
    };
    let mut params = Map::new();
    for p in studies
        .iter()
        .filter(|s| s["kind"] == chosen_study.as_str())
        .flat_map(|s| s["params"].as_array().cloned().unwrap_or_default())
    {
        if p["required"] == true {
            let name = p["name"].as_str().unwrap_or_default().to_string();
            let v = match name.as_str() {
                "freq" | "f_search" => json!(10e9),
                _ => p["kind"]["default"].clone(),
            };
            params.insert(name, v);
        }
    }
    call_cmd(
        engine,
        "add_physics",
        json!({ "physics": physics, "study": chosen_study, "study_params": params, "order": 2 }),
    )?;

    let props: Vec<PropDesc> = serde_json::from_value(desc["properties"].clone())
        .map_err(|e| format!("properties: {e}"))?;
    let lib_names = library_material_names(engine);
    let mctx = MaterialCtx {
        physics,
        chosen_study: &chosen_study,
        props: &props,
        lib_names: &lib_names,
    };

    match critter {
        CritterKind::Nyxling2D => {
            assign_region_material(engine, &mctx, "clad", Some("silica"), Some(2.08))?;
            assign_region_material(engine, &mctx, "body", Some("silicon"), Some(12.1))?;
            assign_region_material(engine, &mctx, "eyes", Some("air"), Some(1.0))?;
        }
        CritterKind::Nyxling25D => {
            assign_region_material(engine, &mctx, "clad", Some("silica"), Some(2.08))?;
            assign_region_material(engine, &mctx, "body", Some("silicon"), Some(12.1))?;
            assign_region_material(engine, &mctx, "ears", Some("silicon"), Some(12.1))?;
            assign_region_material(engine, &mctx, "eyes", Some("air"), Some(1.0))?;
        }
        CritterKind::Nyxling3D => {
            assign_region_material(engine, &mctx, "host", Some("air"), Some(1.0))?;
            assign_region_material(engine, &mctx, "body", Some("silicon"), Some(12.1))?;
            assign_region_material(engine, &mctx, "pedestal", Some("silica"), Some(2.08))?;
            assign_region_material(engine, &mctx, "eyes", Some("silica"), Some(2.08))?;
            assign_region_material(engine, &mctx, "halo", Some("silicon"), Some(12.1))?;
        }
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_three_nyxlings_mesh_cleanly_strict_under_budget_and_roundtrip() {
        for physics in ["ems", "dfs"] {
            for dim in [BlankDim::TwoD, BlankDim::ThreeDSwept, BlankDim::ThreeDSolid] {
                let mut e = Engine::new();
                build_blank_critter(&mut e, physics, None, dim)
                    .unwrap_or_else(|err| panic!("{physics} {dim:?}: {err}"));

                {
                    let proj = e.project();
                    assert!(
                        proj.geometry.params.len() <= 4,
                        "{physics} {dim:?} params={}",
                        proj.geometry.params.len()
                    );
                    assert!(
                        proj.physics.iter().all(|s| s.bcs.is_empty()),
                        "{physics} {dim:?} should have no BCs"
                    );
                    assert!(
                        proj.mesh.strict_mesh,
                        "{physics} {dim:?} must keep strict_mesh"
                    );
                }

                e.call("mesh_build", &json!({}))
                    .unwrap_or_else(|err| panic!("mesh_build failed for {physics} {dim:?}: {err}"));
                let mesh = e.model().unwrap().mesh();
                let n_cells = mesh.n_cells();
                assert!(
                    n_cells > 0 && n_cells < 15_000,
                    "{physics} {dim:?}: cell count {n_cells} exceeded budget"
                );
                let expected_dim = match dim {
                    BlankDim::TwoD => 2,
                    BlankDim::ThreeDSwept | BlankDim::ThreeDSolid => 3,
                };
                assert_eq!(mesh.dim(), expected_dim);

                // Every evaluated domain must have a material assigned in the active physics spec
                let lm = nyx_engine::facade::geomdrive::evaluate(&e.project().geometry)
                    .unwrap()
                    .label_map()
                    .unwrap();
                assert!(!lm.domains.is_empty());
                {
                    let spec = e.project().spec(physics).unwrap();
                    for d in &lm.domains {
                        assert!(
                            spec.materials.contains_key(&d.name),
                            "{physics} {dim:?}: region '{}' missing material assignment in {:?}",
                            d.name,
                            spec.materials.keys().collect::<Vec<_>>()
                        );
                    }
                }

                // Round-trip through JSON project_load and project_script (.nys)
                let saved = e.project().to_json();
                let mut e2 = Engine::new();
                e2.call("project_load", &json!({ "json": saved }))
                    .unwrap_or_else(|err| panic!("project_load {physics} {dim:?}: {err}"));
                e2.call("mesh_build", &json!({}))
                    .unwrap_or_else(|err| panic!("reloaded mesh_build {physics} {dim:?}: {err}"));
                let script = e.call("project_script", &json!({})).unwrap();
                assert!(
                    !script["script"].as_str().unwrap_or("").is_empty(),
                    "{physics} {dim:?} script empty"
                );
            }
        }
    }
}
