// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-
//! Starting points: the example projects (files in the `examples` folder, found next to the program or in a parent folder of it, or at
//! `NYX_EXAMPLES`) and a blank simulation built from engine commands. An example is a project file like any other; nothing about a device is
//! in the program.

use nyx_engine::facade::physics::{PropDesc, PropKind};
use nyx_engine::Engine;
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

/// One example file with its title and card metadata.
#[derive(Clone, Debug)]
pub struct Example {
    pub path: PathBuf,
    pub filename: String,
    pub title: String,
    pub physics: String,
    pub study: String,
    pub dim_label: String,
    pub materials: Vec<String>,
}

/// Dimension/geometry kind for creating a blank simulation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BlankDim {
    TwoD,
    ThreeDSwept,
    ThreeDSolid,
}

static EXAMPLES_CACHE: OnceLock<Vec<Example>> = OnceLock::new();

/// The folders searched for examples, first with files wins: `NYX_EXAMPLES`, split/bundle layouts near `current_exe()`
/// (including symlinked executable targets via `canonicalize()`), and ancestor `examples` folders of the program or CWD.
pub fn dirs() -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = vec![];
    let mut push_unique = |p: PathBuf| {
        if !v.contains(&p) {
            v.push(p);
        }
    };
    if let Some(p) = std::env::var_os("NYX_EXAMPLES") {
        for dir in std::env::split_paths(&p) {
            push_unique(dir);
        }
    }
    let mut exe_dirs: Vec<PathBuf> = vec![];
    if let Ok(exe) = std::env::current_exe() {
        for cand in [Some(exe.clone()), exe.canonicalize().ok()] {
            if let Some(d) = cand.as_deref().and_then(Path::parent) {
                let dp = d.to_path_buf();
                if !exe_dirs.contains(&dp) {
                    exe_dirs.push(dp);
                }
            }
        }
    }
    for d in &exe_dirs {
        for rel in [
            d.join("examples"),
            d.join("..").join("examples"),
            d.join("..").join("Resources").join("examples"),
            d.join("..").join("share").join("nyx").join("examples"),
        ] {
            if has_projects(&rel) {
                push_unique(rel);
            }
        }
    }
    let mut starts = exe_dirs;
    starts.extend(std::env::current_dir().ok());
    for s in starts {
        let mut d: Option<&Path> = Some(&s);
        while let Some(dir) = d {
            let e = dir.join("examples");
            if has_projects(&e) {
                push_unique(e);
                break;
            }
            d = dir.parent();
        }
    }
    v
}

fn has_projects(d: &Path) -> bool {
    std::fs::read_dir(d)
        .map(|r| {
            r.filter_map(|e| e.ok())
                .any(|e| e.file_name().to_string_lossy().ends_with(".nyx.json"))
        })
        .unwrap_or(false)
}

fn load_example_meta(path: PathBuf) -> Example {
    let filename = path
        .file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_default();
    let val = std::fs::read_to_string(&path)
        .ok()
        .and_then(|t| serde_json::from_str::<Value>(&t).ok());
    let title = val
        .as_ref()
        .and_then(|v| v.get("title").and_then(Value::as_str).map(str::to_string))
        .unwrap_or_else(|| {
            path.file_stem()
                .map(|s| s.to_string_lossy().into_owned())
                .unwrap_or_default()
        });
    let dim_label = match val.as_ref() {
        Some(v) => {
            let geom_dim = v
                .get("geometry")
                .and_then(|g| g.get("dim"))
                .and_then(Value::as_u64)
                .unwrap_or(2);
            let swept = v
                .get("mesh")
                .and_then(|m| m.get("sweep"))
                .and_then(Value::as_array)
                .is_some_and(|s| !s.is_empty());
            if geom_dim == 3 {
                "3D solid".to_string()
            } else if swept {
                "3D swept".to_string()
            } else {
                "2D".to_string()
            }
        }
        None => "2D".to_string(),
    };
    let card = val.as_ref().map(nyx_engine::store_link::card_of);
    let physics = card.as_ref().map(|c| c.physics.clone()).unwrap_or_default();
    let study = card.as_ref().map(|c| c.study.clone()).unwrap_or_default();
    let materials = card.map(|c| c.materials).unwrap_or_default();
    Example {
        path,
        filename,
        title,
        physics,
        study,
        dim_label,
        materials,
    }
}

fn scan_examples() -> Vec<Example> {
    for d in dirs() {
        let Ok(rd) = std::fs::read_dir(&d) else {
            continue;
        };
        let mut files: Vec<PathBuf> = rd
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .filter(|p| p.to_string_lossy().ends_with(".nyx.json"))
            .collect();
        if files.is_empty() {
            continue;
        }
        files.sort();
        return files.into_iter().map(load_example_meta).collect();
    }
    vec![]
}

/// The examples of the first folder that has any, in file-name order (cached after first scan).
pub fn list() -> Vec<Example> {
    EXAMPLES_CACHE.get_or_init(scan_examples).clone()
}

/// A value for a property the descriptor gives no default for: a typical number, so that a new simulation runs before anything is edited.
pub fn typical(name: &str) -> f64 {
    match name {
        "eps_r" | "mu_r" => 1.0,
        "rho_v" | "Q" | "alpha" => 0.0,
        "nu" => 0.3,
        "E" => 200e9,
        "k" => 1.0,
        "rho" => 1000.0,
        "Cp" => 500.0,
        _ => 1.0,
    }
}

fn build_blank(
    engine: &mut Engine,
    physics: &str,
    study: Option<&str>,
    dim: BlankDim,
) -> Result<(), String> {
    let mut call = |cmd: &str, args: Value| {
        engine
            .call(cmd, &args)
            .map(|_| ())
            .map_err(|e| format!("{cmd}: {e}"))
    };
    match dim {
        BlankDim::TwoD => {
            call(
                "project_new",
                json!({ "title": "New simulation", "dim": 2, "h": 0.05 }),
            )?;
            call(
                "add_rect",
                json!({ "name": "plate_box", "min": [0.0, 0.0], "max": [1.0, 1.0] }),
            )?;
            call(
                "add_overlay",
                json!({ "name": "regions", "regions": [{ "name": "plate", "input": "plate_box" }] }),
            )?;
        }
        BlankDim::ThreeDSwept => {
            call(
                "project_new",
                json!({ "title": "New simulation", "dim": 2, "h": 0.125 }),
            )?;
            call(
                "add_rect",
                json!({ "name": "plate_box", "min": [0.0, 0.0], "max": [1.0, 1.0] }),
            )?;
            call(
                "add_overlay",
                json!({ "name": "regions", "regions": [{ "name": "plate", "input": "plate_box" }] }),
            )?;
            call(
                "set_mesh",
                json!({ "sweep": [{ "thickness": 1.0, "n": 8 }] }),
            )?;
        }
        BlankDim::ThreeDSolid => {
            call(
                "project_new",
                json!({ "title": "New simulation", "dim": 3, "h": 0.125 }),
            )?;
            call(
                "add_box",
                json!({ "name": "plate_box", "min": [0.0, 0.0, 0.0], "max": [1.0, 1.0, 1.0] }),
            )?;
            call(
                "add_overlay",
                json!({ "name": "regions", "regions": [{ "name": "plate", "input": "plate_box" }] }),
            )?;
        }
    }
    let desc = engine
        .call("describe_physics", &json!({ "physics": physics }))
        .map_err(|e| e.to_string())?;
    let studies = desc["studies"].as_array().cloned().unwrap_or_default();
    // a 3D electromagnetic problem is a cavity, a 2D one a waveguide cross-section: pick the first study that runs in this space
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
    let mut params = serde_json::Map::new();
    for p in studies
        .iter()
        .filter(|s| s["kind"] == chosen_study.as_str())
        .flat_map(|s| s["params"].as_array().cloned().unwrap_or_default())
    {
        // a required parameter has no usable default; give it the value the old window started with
        if p["required"] == true {
            let name = p["name"].as_str().unwrap_or_default().to_string();
            let v = match name.as_str() {
                "freq" | "f_search" => json!(10e9),
                _ => p["kind"]["default"].clone(),
            };
            params.insert(name, v);
        }
    }
    engine
        .call("add_physics", &json!({ "physics": physics, "study": chosen_study, "study_params": params, "order": 2 }))
        .map_err(|e| format!("add_physics: {e}"))?;
    let props: Vec<PropDesc> = serde_json::from_value(desc["properties"].clone())
        .map_err(|e| format!("properties: {e}"))?;
    let mut mat = serde_json::Map::new();
    for p in props {
        if matches!(p.kind, PropKind::Matrix3x6 | PropKind::Dispersive) {
            continue;
        }
        if !p.needed_by.is_empty() && !p.needed_by.iter().any(|s| s == &chosen_study) {
            continue;
        }
        let v = p.default.unwrap_or_else(|| typical(&p.name));
        mat.insert(p.name, json!(v));
    }
    engine
        .call(
            "set_material",
            &json!({ "physics": physics, "region": "plate", "material": Value::Object(mat) }),
        )
        .map_err(|e| format!("set_material: {e}"))?;
    Ok(())
}

/// Builds a blank simulation project JSON value for `physics`, `study` (empty picks the default study for `dim`), and `dim`.
pub fn blank_with(physics: &str, study: &str, dim: BlankDim) -> Value {
    let mut e = Engine::new();
    if build_blank(&mut e, physics, (!study.is_empty()).then_some(study), dim).is_err() {
        return Value::Null;
    }
    serde_json::to_value(e.project()).unwrap_or(Value::Null)
}

/// Starts a blank simulation in `engine`: a unit plate (one region `plate`, x-z) or, in 3D, the unit cube made by sweeping it along y,
/// with the physics `physics`, its first study and typical materials, and no conditions.
pub fn blank(engine: &mut Engine, physics: &str, three_d: bool) -> Result<(), String> {
    let dim = if three_d {
        BlankDim::ThreeDSwept
    } else {
        BlankDim::TwoD
    };
    build_blank(engine, physics, None, dim)
}

/// The JSON text of a blank simulation (`blank`) made on a scratch engine: the spec a new experiment starts from.
pub fn blank_json(physics: &str, three_d: bool) -> Result<String, String> {
    let mut e = Engine::new();
    blank(&mut e, physics, three_d)?;
    Ok(e.project().to_json())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn list_populates_metadata_and_is_cached() {
        let first = list();
        let second = list();
        assert_eq!(first.len(), second.len());
        if let Some(cap) = first.iter().find(|e| e.filename.contains("01_capacitor")) {
            assert_eq!(cap.physics, "dfs");
            assert_eq!(cap.study, "electrostatic");
            assert_eq!(cap.dim_label, "2D");
            assert!(!cap.materials.is_empty());
        }
        if let Some(blk) = first
            .iter()
            .find(|e| e.filename.contains("05_block_cantilever"))
        {
            assert_eq!(blk.physics, "sms");
            assert_eq!(blk.study, "static");
            assert_eq!(blk.dim_label, "3D swept");
        }
        if let Some(cav) = first.iter().find(|e| e.filename.contains("20_cavity_3d")) {
            assert_eq!(cav.physics, "ems");
            assert_eq!(cav.dim_label, "3D solid");
        }
    }

    #[test]
    fn blank_with_creates_native_3d_solid_and_filters_props_by_study() {
        let v = blank_with("dfs", "electrostatic", BlankDim::ThreeDSolid);
        assert_eq!(v["geometry"]["dim"], 3);
        let features = v["geometry"]["features"].as_array().unwrap();
        assert!(features.iter().any(|f| f["op"].get("Box").is_some()));
        assert!(features.iter().any(|f| f["op"].get("Overlay").is_some()));
        assert!(v["mesh"].get("sweep").is_none());
        let phys = &v["physics"][0];
        assert_eq!(phys["study"]["kind"], "electrostatic");
        let mat = phys["materials"]["plate"].as_object().unwrap();
        assert!(mat.contains_key("eps_r"));
        assert!(
            !mat.contains_key("k"),
            "heat conductivity should not be seeded for electrostatic"
        );
        assert!(
            !mat.contains_key("mu_r"),
            "relative permeability should not be seeded for electrostatic"
        );
    }
}
