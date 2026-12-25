// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The materials of a session: the library of material files (`materials/*.toml`, ADR 29 to 35) and the materials a project carries as TOML
//! text, which may extend a library material. A problem names a material of either (`MaterialAssign::Named` or `Oriented`); the engine
//! hands the merged library to the physics through `Ctx` and works out the wavelength an optical model is evaluated at from the study.

use crate::engine::Engine;
use femcore::material::{Library, MaterialSpec};
use nyx_physics::{Error, Physics, ProblemSpec};
use serde_json::{json, Value};
use std::path::{Path, PathBuf};
use std::sync::Arc;

fn is_cargo_profile_dir(dir: &Path) -> bool {
    dir.join("deps").is_dir() && dir.join(".fingerprint").is_dir()
}

fn is_cargo_build_tree(exe_dirs: &[PathBuf]) -> bool {
    exe_dirs.iter().any(|d| {
        is_cargo_profile_dir(d)
            || d.parent().is_some_and(|p| {
                matches!(d.file_name().and_then(|n| n.to_str()), Some("deps" | "examples")) && is_cargo_profile_dir(p)
            })
    })
}

fn sibling_candidate_dirs(exe_dirs: &[PathBuf]) -> Vec<PathBuf> {
    let mut out = Vec::new();
    for d in exe_dirs {
        for rel in [
            d.join("materials"),
            d.join("..").join("materials"),
            d.join("..").join("Resources").join("materials"),
            d.join("..").join("share").join("nyx").join("materials"),
        ] {
            if !out.contains(&rel) {
                out.push(rel);
            }
        }
    }
    out
}

fn dir_has_toml_files(d: &Path) -> bool {
    std::fs::read_dir(d)
        .map(|r| r.filter_map(|e| e.ok()).any(|e| e.path().extension().and_then(|x| x.to_str()) == Some("toml")))
        .unwrap_or(false)
}

fn env_material_dirs() -> Vec<PathBuf> {
    let mut out = Vec::new();
    if let Some(p) = std::env::var_os("NYX_MATERIALS") {
        for dir in std::env::split_paths(&p) {
            if !dir.as_os_str().is_empty() && !out.contains(&dir) {
                out.push(dir);
            }
        }
    }
    out
}

fn current_exe_dirs() -> (Option<PathBuf>, Vec<PathBuf>) {
    let exe = std::env::current_exe().ok();
    let mut exe_dirs: Vec<PathBuf> = vec![];
    if let Some(exe_path) = &exe {
        for cand in [Some(exe_path.clone()), exe_path.canonicalize().ok()] {
            if let Some(d) = cand.as_deref().and_then(Path::parent) {
                let dp = d.to_path_buf();
                if !exe_dirs.contains(&dp) {
                    exe_dirs.push(dp);
                }
            }
        }
    }
    (exe, exe_dirs)
}

fn allow_ancestor_material_scan(exe_dirs: &[PathBuf]) -> bool {
    cfg!(debug_assertions)
        || std::env::var_os("NYX_DEV_MATERIALS").is_some_and(|v| !v.is_empty() && v != "0")
        || is_cargo_build_tree(exe_dirs)
}

fn ancestor_material_dirs(exe_dirs: &[PathBuf], cwd: Option<&Path>) -> Vec<PathBuf> {
    let mut out = Vec::new();
    let mut starts: Vec<PathBuf> = exe_dirs.to_vec();
    if let Some(c) = cwd {
        starts.push(c.to_path_buf());
    }
    for s in starts {
        let mut d: Option<&Path> = Some(&s);
        while let Some(dir) = d {
            let m = dir.join("materials");
            if dir_has_toml_files(&m) {
                if !out.contains(&m) {
                    out.push(m);
                }
                break;
            }
            d = dir.parent();
        }
    }
    out
}

fn collect_default_dirs(exe_dirs: &[PathBuf], cwd: Option<&Path>, allow_ancestor_scan: bool) -> Vec<PathBuf> {
    let mut v: Vec<PathBuf> = vec![];
    let mut push_unique = |p: PathBuf| {
        if !v.contains(&p) {
            v.push(p);
        }
    };
    for dir in env_material_dirs() {
        push_unique(dir);
    }
    for rel in sibling_candidate_dirs(exe_dirs) {
        if dir_has_toml_files(&rel) {
            push_unique(rel);
        }
    }
    if allow_ancestor_scan {
        for m in ancestor_material_dirs(exe_dirs, cwd) {
            push_unique(m);
        }
    }
    v
}

/// The folders searched for bundled/configured material files, ordered highest priority first:
/// `NYX_MATERIALS` (a path list), split/bundle layouts near `current_exe()` (and its canonical target for symlinks),
/// and — only in debug/Cargo dev trees or when `NYX_DEV_MATERIALS` is set — an ancestor `materials` folder of the program or current working directory.
pub fn default_dirs() -> Vec<PathBuf> {
    let (_, exe_dirs) = current_exe_dirs();
    let allow_ancestor_scan = allow_ancestor_material_scan(&exe_dirs);
    let cwd = if allow_ancestor_scan { std::env::current_dir().ok() } else { None };
    collect_default_dirs(&exe_dirs, cwd.as_deref(), allow_ancestor_scan)
}

/// The user's writable material overlay folder (`<workspace>/materials`, i.e. `$NYX_WORKSPACE/materials` or `Documents/nyx/materials`).
/// Installed builds write fetched or custom material `.toml` files here instead of mutating read-only or signed install directories.
pub fn user_materials_dir() -> Option<PathBuf> {
    Some(crate::shared_queue::default_workspace().join("materials"))
}

fn read_toml_map(dir: &Path, notes: &mut Vec<String>) -> std::collections::BTreeMap<String, String> {
    let mut files: Vec<PathBuf> = match std::fs::read_dir(dir) {
        Ok(rd) => rd
            .filter_map(Result::ok)
            .map(|e| e.path())
            .filter(|p| p.is_file() && p.extension().and_then(|x| x.to_str()) == Some("toml"))
            .collect(),
        Err(_) => return Default::default(),
    };
    files.sort();
    let mut texts = std::collections::BTreeMap::new();
    for path in files {
        let Some(stem) = path.file_stem().and_then(|s| s.to_str()) else { continue };
        match std::fs::read_to_string(&path) {
            Ok(txt) => {
                texts.insert(stem.to_string(), txt);
            }
            Err(e) => notes.push(format!("{}: {e}", path.display())),
        }
    }
    texts
}

/// One candidate directory in the material search chain.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct MaterialLayerInfo {
    pub layer: &'static str,
    pub path: PathBuf,
    pub exists: bool,
    pub active: bool,
}

/// Precedence and path diagnostics for the active material library layers.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct MaterialPathsReport {
    pub executable: Option<PathBuf>,
    pub embedded_count: usize,
    pub precedence: &'static str,
    pub active_dirs: Vec<PathBuf>,
    pub searched_dirs: Vec<PathBuf>,
    pub user_materials_dir: Option<PathBuf>,
    pub layers: Vec<MaterialLayerInfo>,
}

/// Precedence chain from lowest-priority base to highest-priority user override.
pub const MATERIAL_PRECEDENCE: &str =
    "embedded < install_root/materials < NYX_MATERIALS < user_materials_dir (<workspace>/materials)";

/// Returns the number of built-in materials embedded via `nyx-materials`.
pub fn embedded_count() -> usize {
    nyx_materials::EMBEDDED_MATERIALS.len()
}

/// Inspects the executable path, embedded material count, searched directories, and active overlay order.
pub fn material_paths_report() -> MaterialPathsReport {
    let (executable, exe_dirs) = current_exe_dirs();
    let allow_ancestor = allow_ancestor_material_scan(&exe_dirs);
    let cwd = if allow_ancestor { std::env::current_dir().ok() } else { None };
    let sibling_candidates = sibling_candidate_dirs(&exe_dirs);
    let env_dirs = env_material_dirs();
    let ancestor_dirs = if allow_ancestor { ancestor_material_dirs(&exe_dirs, cwd.as_deref()) } else { Vec::new() };
    let user_dir = user_materials_dir();

    let mut layers = Vec::new();
    let mut searched_dirs = Vec::new();
    let mut active_dirs = Vec::new();
    let mut seen_canon = Vec::new();

    let mut push_layer = |layer: &'static str, path: PathBuf, require_toml: bool| {
        if !searched_dirs.contains(&path) {
            searched_dirs.push(path.clone());
        }
        let exists = path.is_dir();
        let active_dir = exists && (!require_toml || dir_has_toml_files(&path));
        let canon = path.canonicalize().unwrap_or_else(|_| path.clone());
        let active = active_dir && !seen_canon.contains(&canon);
        if active {
            seen_canon.push(canon);
            active_dirs.push(path.clone());
        }
        layers.push(MaterialLayerInfo { layer, path, exists, active });
    };

    // Ordered lowest -> highest precedence among disk layers (all overlay on top of embedded).
    for dir in ancestor_dirs.into_iter().rev() {
        push_layer("dev_ancestor", dir, true);
    }
    for dir in sibling_candidates.into_iter().rev() {
        push_layer("install", dir, true);
    }
    for dir in env_dirs.into_iter().rev() {
        push_layer("NYX_MATERIALS", dir, false);
    }
    if let Some(ref ud) = user_dir {
        if !searched_dirs.contains(ud) {
            searched_dirs.push(ud.clone());
        }
        let exists = ud.is_dir();
        let canon = ud.canonicalize().unwrap_or_else(|_| ud.clone());
        if exists {
            active_dirs.retain(|p| p.canonicalize().unwrap_or_else(|_| p.clone()) != canon);
            active_dirs.push(ud.clone());
        }
        layers.push(MaterialLayerInfo { layer: "workspace", path: ud.clone(), exists, active: exists });
    }

    MaterialPathsReport {
        executable,
        embedded_count: embedded_count(),
        precedence: MATERIAL_PRECEDENCE,
        active_dirs,
        searched_dirs,
        user_materials_dir: user_dir,
        layers,
    }
}

/// Loads `nyx_materials::EMBEDDED_MATERIALS` as the lowest-priority base layer, overlaid in precedence order:
/// `embedded < sibling/share (<install_root>/materials) < NYX_MATERIALS < user_materials_dir()` (`dirs[0]` beats `dirs[1]`).
/// Broken files are reported in `notes` without hiding valid materials; missing folder notes are suppressed when embedded loads cleanly.
pub fn load_library(dirs: &[PathBuf]) -> (Library, Vec<String>) {
    let mut notes = vec![];
    let embedded_map: std::collections::BTreeMap<String, String> = nyx_materials::EMBEDDED_MATERIALS
        .iter()
        .map(|(stem, body)| ((*stem).to_string(), (*body).to_string()))
        .collect();
    let (mut lib, embedded_errs) = Library::default().with_texts_lossy(&embedded_map);
    notes.extend(embedded_errs.iter().map(|e| format!("embedded materials: {e}")));
    let embedded_ok = !lib.is_empty() && embedded_errs.is_empty();

    let mut dedup: Vec<PathBuf> = vec![];
    let mut seen_canon: Vec<PathBuf> = vec![];
    for d in dirs {
        let canon = d.canonicalize().unwrap_or_else(|_| d.clone());
        if !seen_canon.contains(&canon) {
            seen_canon.push(canon);
            dedup.push(d.clone());
        }
    }

    let user_dir = user_materials_dir().filter(|p| p.is_dir());
    let user_canon = user_dir.as_ref().map(|p| p.canonicalize().unwrap_or_else(|_| p.clone()));

    for d in dedup.iter().rev() {
        let canon = d.canonicalize().unwrap_or_else(|_| d.clone());
        if user_canon.as_ref() == Some(&canon) {
            continue;
        }
        if !d.is_dir() {
            if !embedded_ok {
                notes.push(format!("{}: material folder does not exist", d.display()));
            }
            continue;
        }
        let texts = read_toml_map(d, &mut notes);
        if !texts.is_empty() {
            let (merged, errs) = lib.with_texts_lossy(&texts);
            lib = merged;
            notes.extend(errs.iter().map(|e| format!("{}: {e}", d.display())));
        }
    }

    if let Some(user_dir) = user_dir {
        let texts = read_toml_map(&user_dir, &mut notes);
        if !texts.is_empty() {
            let (merged, errs) = lib.with_texts_lossy(&texts);
            lib = merged;
            notes.extend(errs.iter().map(|e| format!("{}: {e}", user_dir.display())));
        }
    }

    if lib.is_empty() && notes.is_empty() && dirs.is_empty() {
        notes.push(
            "no material folder found (put custom .toml files in <workspace>/materials such as Documents/nyx/materials, set NYX_MATERIALS, or keep a `materials` folder next to the program)"
                .into(),
        );
    }
    (lib, notes)
}

/// The frequency (Hz) of a study, from the first parameter of the study descriptor with the unit Hz (given, else its default),
/// or an explicit `"freq"` / `"frequency"` study parameter.
pub fn study_frequency(p: &dyn Physics, spec: &ProblemSpec) -> Option<f64> {
    use nyx_physics::ParamKind;
    let studies = p.studies();
    let sd = studies.iter().find(|s| s.kind == spec.study.kind)?;
    if matches!(spec.study.kind.as_str(), "driven" | "dgtd" | "fdtd") {
        if let Some(arr) = spec.study.params.get("freqs_hz").and_then(Value::as_array) {
            let mut lo = f64::INFINITY;
            let mut hi = f64::NEG_INFINITY;
            let mut count = 0usize;
            for v in arr {
                if let Some(f) = v.as_f64().filter(|&x| x > 0.0 && x.is_finite()) {
                    lo = lo.min(f);
                    hi = hi.max(f);
                    count += 1;
                }
            }
            if count > 0 {
                return Some(0.5 * (lo + hi));
            }
        }
        let param_num = |name: &str| -> Option<f64> {
            spec.study
                .params
                .get(name)
                .and_then(Value::as_f64)
                .or_else(|| {
                    sd.params.iter().find(|d| d.name == name).and_then(|d| match d.kind {
                        ParamKind::Number { default, .. } => Some(default),
                        _ => None,
                    })
                })
                .filter(|&f| f > 0.0 && f.is_finite())
        };
        if let (Some(f_min), Some(f_max)) = (param_num("f_min"), param_num("f_max")) {
            return Some(0.5 * (f_min + f_max));
        }
        if spec.study.kind == "fdtd" {
            if let Some(lam) = param_num("wavelength_min") {
                return Some(299_792_458.0 / lam);
            }
        }
    }
    if let Some(d) = sd.params.iter().find(|d| d.unit == "Hz") {
        let f = spec.study.params.get(&d.name).and_then(Value::as_f64).or(match d.kind {
            ParamKind::Number { default, .. } => Some(default),
            _ => None,
        })?;
        return (f >= 0.0 && f.is_finite()).then_some(f);
    }
    spec.study
        .params
        .get("freq")
        .or_else(|| spec.study.params.get("frequency"))
        .and_then(Value::as_f64)
        .filter(|&f| f >= 0.0 && f.is_finite())
}

/// The frequency (Hz) of a study, from the first parameter of the study descriptor with the unit Hz (given, else its default); the free-space
/// wavelength follows. `None` for a study without a frequency, or for quasi-static `dfs` `electrostatic` studies where `freq` evaluates
/// `[dielectric]` / `[electrical]` AC loss rather than `[optical]` dispersion.
pub fn study_wavelength(p: &dyn Physics, spec: &ProblemSpec) -> Option<f64> {
    if (p.id() == "dfs" && spec.study.kind == "electrostatic") || p.id() == "sms" {
        return None;
    }
    let f = study_frequency(p, spec)?;
    (f > 0.0 && f.is_finite()).then(|| 299_792_458.0 / f)
}

fn has_thermal(m: &MaterialSpec) -> bool {
    m.thermal.conductivity.is_some()
        || m.thermal.specific_heat.is_some()
        || m.thermal.expansion.is_some()
        || m.thermal.conductivity_t.is_some()
        || m.thermal.specific_heat_t.is_some()
        || m.thermal.expansion_t.is_some()
}

fn has_electrical(m: &MaterialSpec) -> bool {
    m.electrical.permittivity.is_some() || m.electrical.permeability.is_some() || m.electrical.conductivity.is_some()
}

pub(crate) fn describe(m: &MaterialSpec) -> Value {
    json!({
        "format": m.format,
        "name": m.name,
        "description": m.description,
        "notes": m.notes,
        "kind": m.kind.map(|k| k.as_str()),
        "point_group": m.point_group.map(|p| p.as_str()),
        "crystal_setting": m.crystal_setting.map(|c| c.as_str()),
        "reference_temperature": m.reference_temperature,
        "density": m.density,
        "residual_stress": m.residual_stress,
        "elastic": m.elastic.as_ref().map(|e| json!({ "class": format!("{:?}", e.detect_class()) })),
        "optical": m.optical.is_some(),
        "thermal": has_thermal(m),
        "electrical": has_electrical(m),
        "dielectric": m.dielectric.is_some(),
        "superconducting": m.superconducting.is_some(),
        "piezoelectric": m.piezoelectric.is_some(),
        "photoelastic": m.photoelastic.is_some(),
        "electro_optic": m.electro_optic.is_some(),
        "viscoelastic": m.viscoelastic.is_some(),
        "nonlinear": m.nonlinear.is_some(),
        "interfaces": !m.interfaces.is_empty(),
        "toml": m.to_toml(),
    })
}

impl Engine {
    /// The library a solve sees: the folder's materials and the project's own, which may extend them.
    pub fn library(&self) -> Result<Arc<Library>, Error> {
        if self.project.materials.is_empty() {
            return Ok(self.base_library().clone());
        }
        let lib = self.base_library().with_texts(&self.project.materials).map_err(|errs| {
            Error::invalid(format!(
                "the materials of the project do not read: {}",
                errs.iter().map(|e| e.to_string()).collect::<Vec<_>>().join("; ")
            ))
        })?;
        Ok(Arc::new(lib))
    }

    /// Like `library`, but keeps valid base and project materials when some project material entries fail, returning their errors separately.
    pub fn library_resilient(&self) -> (Arc<Library>, Vec<String>) {
        if self.project.materials.is_empty() {
            return (self.base_library().clone(), Vec::new());
        }
        let (lib, errs) = self.base_library().with_texts_lossy(&self.project.materials);
        (Arc::new(lib), errs.into_iter().map(|e| e.to_string()).collect())
    }

    /// Reloads the base material library from disk (`default_dirs()` + `user_materials_dir()`), updating `library_notes`.
    pub fn reload_library(&mut self) {
        let (lib, notes) = load_library(&default_dirs());
        self.set_base_library_arc(Arc::new(femcore::material::BaseLibrary::from_library(lib).to_library()));
        self.library_notes = notes;
    }

    /// Replaces the folder library (tests, or a front-end that lets the person pick another folder).
    pub fn set_base_library(&mut self, library: Library) {
        self.set_base_library_arc(Arc::new(library));
    }

    fn material_rows(&self, lib: &Library) -> Value {
        json!(lib
            .names()
            .iter()
            .filter_map(|n| lib.get(n))
            .map(|m| json!({
                "format": m.format,
                "name": m.name,
                "description": m.description,
                "kind": m.kind.map(|k| k.as_str()),
                "point_group": m.point_group.map(|p| p.as_str()),
                "in_project": self.project.materials.keys().any(|k| k.eq_ignore_ascii_case(&m.name)),
                "optical": m.optical.is_some(),
                "thermal": has_thermal(m),
                "electrical": has_electrical(m),
                "elastic": m.elastic.is_some(),
                "dielectric": m.dielectric.is_some(),
                "superconducting": m.superconducting.is_some(),
                "piezoelectric": m.piezoelectric.is_some(),
                "photoelastic": m.photoelastic.is_some(),
                "electro_optic": m.electro_optic.is_some(),
                "viscoelastic": m.viscoelastic.is_some(),
                "nonlinear": m.nonlinear.is_some(),
            }))
            .collect::<Vec<_>>())
    }

    /// Formats a missing-material error, appending any matching disk loader diagnostics from `self.library_notes`.
    pub(crate) fn explain_missing_material(&self, name: &str, err: impl std::fmt::Display) -> Error {
        self.enrich_missing_material_msg(Some(name), err.to_string())
    }

    /// Appends relevant `library_notes` to an existing `"not in the library"` error so failed TOML loads are visible.
    pub(crate) fn enrich_missing_material_error(&self, err: Error) -> Error {
        if self.library_notes.is_empty() {
            return err;
        }
        let msg = err.to_string();
        if !msg.contains("not in the library") {
            return err;
        }
        self.enrich_missing_material_msg(None, msg)
    }

    fn enrich_missing_material_msg(&self, name: Option<&str>, msg: String) -> Error {
        if self.library_notes.is_empty() {
            return Error::invalid(msg);
        }
        let mut matched: Vec<&str> = Vec::new();
        if let Some(raw_name) = name.map(str::trim).filter(|s| !s.is_empty()) {
            let toml_name = format!("{raw_name}.toml");
            for note in &self.library_notes {
                if note.contains(raw_name) || note.contains(&toml_name) {
                    matched.push(note.as_str());
                }
            }
        } else {
            for note in &self.library_notes {
                let stem_hit = note
                    .split(|c: char| c.is_whitespace() || matches!(c, ':' | '/' | '\\'))
                    .filter_map(|seg| seg.strip_suffix(".toml"))
                    .any(|stem| !stem.is_empty() && msg.contains(stem));
                if stem_hit || msg.contains(note.as_str()) {
                    matched.push(note.as_str());
                }
            }
        }
        if matched.is_empty() {
            matched = self.library_notes.iter().map(String::as_str).collect();
        }
        let detail = matched.join("; ");
        if msg.contains(&detail) {
            return Error::invalid(msg);
        }
        Error::invalid(format!("{msg}; library load notes: {detail}"))
    }

    pub fn list_materials(&self) -> Result<Value, Error> {
        let lib = self.library()?;
        Ok(self.material_rows(&lib))
    }

    /// Lists all valid materials even when some project-embedded materials fail, returning any project-material and disk-loader errors alongside the rows.
    pub fn list_materials_resilient(&self) -> (Value, Vec<String>) {
        let (lib, mut errs) = self.library_resilient();
        errs.extend(self.library_notes.iter().cloned());
        (self.material_rows(&lib), errs)
    }

    pub fn describe_material(&self, name: &str) -> Result<Value, Error> {
        let lib = self.library()?;
        let m = lib.require(name).map_err(|e| self.explain_missing_material(name, e))?;
        Ok(describe(m))
    }

    /// Evaluates a material's temperature-, frequency-, wavelength-, and field-dependent multi-physics properties.
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_material(
        &self,
        name: &str,
        temperature_k: Option<f64>,
        frequency_hz: Option<f64>,
        wavelength_m: Option<f64>,
        e_field_v_per_m: Option<f64>,
        thickness_m: Option<f64>,
        film_model: Option<&str>,
        euler_deg: Option<[f64; 3]>,
    ) -> Result<Value, Error> {
        self.evaluate_material_with_sheet(
            name,
            temperature_k,
            frequency_hz,
            wavelength_m,
            e_field_v_per_m,
            thickness_m,
            film_model,
            euler_deg,
            None,
            None,
        )
    }

    /// Evaluates a material's multi-physics properties with optional `[sheet_2d]` chemical-potential (`mu_c_ev`)
    /// and magnetic-bias (`b_0_t`) overrides (`G-A2-4`).
    #[allow(clippy::too_many_arguments)]
    pub fn evaluate_material_with_sheet(
        &self,
        name: &str,
        temperature_k: Option<f64>,
        frequency_hz: Option<f64>,
        wavelength_m: Option<f64>,
        e_field_v_per_m: Option<f64>,
        thickness_m: Option<f64>,
        film_model: Option<&str>,
        euler_deg: Option<[f64; 3]>,
        mu_c_ev: Option<f64>,
        b_0_t: Option<f64>,
    ) -> Result<Value, Error> {
        use femcore::material::{bcs_surface_impedance, FilmModel};
        let lib = self.library()?;
        let m = lib.require(name).map_err(|e| self.explain_missing_material(name, e))?;
        let t_k = temperature_k.or(m.reference_temperature);
        let euler = euler_deg.unwrap_or([0.0; 3]);

        let mut out = serde_json::Map::new();
        out.insert("name".into(), json!(m.name));
        out.insert("format".into(), json!(m.format));
        out.insert("kind".into(), json!(m.kind.map(|k| k.as_str())));
        out.insert("point_group".into(), json!(m.point_group.map(|p| p.as_str())));
        out.insert("temperature_k".into(), json!(t_k));
        out.insert("euler_deg".into(), json!(euler));
        if let Some(rho) = m.density {
            out.insert("density_kg_m3".into(), json!(rho));
        }

        // Thermal evaluation at T
        let k_t = m.thermal_conductivity_at(t_k).map(|tp| tp.matrix());
        let cp_t = m.specific_heat_at(t_k);
        let alpha_t = m.thermal_expansion_at(t_k).map(|tp| tp.matrix());
        if k_t.is_some() || cp_t.is_some() || alpha_t.is_some() {
            out.insert(
                "thermal".into(),
                json!({
                    "conductivity_w_mk": k_t,
                    "specific_heat_j_kgk": cp_t,
                    "expansion_1_k": alpha_t,
                }),
            );
        }

        // Optical evaluation at (wavelength, T)
        let opt_lambda =
            wavelength_m.or_else(|| frequency_hz.filter(|&f| f >= 1.0e12 && f.is_finite()).map(|f| 299_792_458.0 / f));
        if let (Some(opt), Some(lam)) = (&m.optical, opt_lambda) {
            if let Ok(eps_c) = m.optical_permittivity(lam, t_k, euler) {
                let nk0 = opt.nk(0, lam, t_k).ok();
                let re = [
                    [eps_c[0][0].re, eps_c[0][1].re, eps_c[0][2].re],
                    [eps_c[1][0].re, eps_c[1][1].re, eps_c[1][2].re],
                    [eps_c[2][0].re, eps_c[2][1].re, eps_c[2][2].re],
                ];
                let im = [
                    [eps_c[0][0].im, eps_c[0][1].im, eps_c[0][2].im],
                    [eps_c[1][0].im, eps_c[1][1].im, eps_c[1][2].im],
                    [eps_c[2][0].im, eps_c[2][1].im, eps_c[2][2].im],
                ];
                out.insert(
                    "optical".into(),
                    json!({
                        "wavelength_m": lam,
                        "n": nk0.map(|v| v.0),
                        "k": nk0.map(|v| v.1),
                        "eps_re": re,
                        "eps_im": im,
                    }),
                );
            }
        }

        // Microwave / RF complex permittivity at (f, T, E)
        if let Some((re, im_loss)) = m.complex_microwave_permittivity(frequency_hz, t_k, e_field_v_per_m, false, euler)
        {
            let tan_delta_xx = if re[0][0].abs() > 0.0 { im_loss[0][0] / re[0][0] } else { 0.0 };
            let tan_delta_zz = if re[2][2].abs() > 0.0 { im_loss[2][2] / re[2][2] } else { 0.0 };
            out.insert(
                "dielectric".into(),
                json!({
                    "frequency_hz": frequency_hz,
                    "e_field_v_per_m": e_field_v_per_m,
                    "eps_re": re,
                    "eps_im_loss": im_loss,
                    "tan_delta_xx": tan_delta_xx,
                    "tan_delta_zz": tan_delta_zz,
                }),
            );
        }

        // Piezoelectric Legendre duals (eps^S, eps^T, C^E, C^D) rotated into the wafer frame
        if let Some(pz) = &m.piezoelectric {
            use femcore::material::{rotate_m6_textbook, rotate_tensor, rotation, PiezoForm, Piezoelectric};
            let ce_voigt = m.elastic.as_ref().map(|e| e.c);
            let rot = rotation(euler);
            let rotated = euler != [0.0; 3];
            let rot3 = |t: femcore::material::M3| if rotated { rotate_tensor(&t, &rot) } else { t };
            let rot6 = |c: femcore::material::M6| if rotated { rotate_m6_textbook(&c, euler) } else { c };
            let e_rot = pz.stress_charge(ce_voigt.as_ref()).ok().map(|e| {
                if rotated {
                    Piezoelectric { source: Vec::new(), form: PiezoForm::StressCharge, matrix: e }.rotate(&rot)
                } else {
                    e
                }
            });
            let d_rot = pz.strain_charge(ce_voigt.as_ref()).ok().map(|d| {
                if rotated {
                    Piezoelectric { source: Vec::new(), form: PiezoForm::StrainCharge, matrix: d }.rotate(&rot)
                } else {
                    d
                }
            });
            out.insert(
                "piezoelectric".into(),
                json!({
                    "eps_clamped": m.permittivity_clamped().map(rot3),
                    "eps_free": m.permittivity_free().map(rot3),
                    "c_e_pa": m.stiffness_constant_e().map(rot6),
                    "c_d_pa": m.stiffness_constant_d().map(rot6),
                    "e_c_m2": e_rot,
                    "d_c_n": d_rot,
                }),
            );
        }

        if let Some(pe) = &m.photoelastic {
            let p_mat =
                if euler != [0.0; 3] { pe.rotate_voigt(&femcore::material::rotation(euler)) } else { pe.matrix };
            out.insert("photoelastic".into(), json!({ "wavelength_m": pe.wavelength, "p_voigt": p_mat }));
        }
        if let Some(eo) = &m.electro_optic {
            let ce_voigt = m.elastic.as_ref().map(|e| e.c);
            let d_mat = m.piezoelectric.as_ref().and_then(|p| p.strain_charge(ce_voigt.as_ref()).ok());
            out.insert(
                "electro_optic".into(),
                json!({
                    "wavelength_m": eo.wavelength,
                    "r_clamped_m_per_v": eo.resolved_clamped(m.photoelastic.as_ref(), d_mat.as_ref()),
                    "r_free_m_per_v": eo.resolved_free(m.photoelastic.as_ref(), d_mat.as_ref()),
                }),
            );
        }
        if let Some(ve) = &m.viscoelastic {
            let eta_mat =
                if euler != [0.0; 3] { femcore::material::rotate_m6_textbook(&ve.matrix, euler) } else { ve.matrix };
            out.insert("viscoelastic".into(), json!({ "eta_pa_s": eta_mat, "cryo_qm_floor": ve.cryo_qm_floor }));
        }
        if let Some(nl) = &m.nonlinear {
            let n0_ref = opt_lambda
                .and_then(|lam| m.optical.as_ref().and_then(|o| o.nk(0, lam, t_k).ok().map(|v| v.0)))
                .or_else(|| m.permittivity_clamped().map(|e| e[0][0].max(1.0).sqrt()))
                .unwrap_or(1.0);
            let mut nl_obj = serde_json::Map::new();
            if let Some(tr) = nl.t_range {
                nl_obj.insert("t_range_k".into(), json!(tr));
            }
            if let Some(c2) = &nl.chi2 {
                nl_obj.insert(
                    "chi2".into(),
                    json!({
                        "wavelength_m": c2.wavelength.or(nl.wavelength),
                        "d_global_m_per_v": c2.d_global(euler),
                        "broken_centrosymmetry": c2.broken_centrosymmetry,
                    }),
                );
            }
            if let Some(qpm) = &nl.qpm {
                nl_obj.insert(
                    "qpm".into(),
                    json!({
                        "sign": qpm.sign,
                        "period_m": qpm.period,
                        "axis": qpm.axis,
                        "duty_cycle": qpm.duty_cycle,
                        "phase_offset_m": qpm.phase_offset,
                    }),
                );
            }
            if let Some(c3) = &nl.chi3 {
                let (a_mt, b_mt) = c3.isotropic_ab(n0_ref);
                nl_obj.insert(
                    "chi3".into(),
                    json!({
                        "wavelength_m": c3.wavelength.or(nl.wavelength),
                        "n_2_m2_per_w": c3.n_2,
                        "a_mt_m2_per_v2": a_mt,
                        "b_mt_m2_per_v2": b_mt,
                        "beta_tpa_m_per_w": c3.beta_tpa,
                        "sigma_fca_m2": c3.sigma_fca,
                        "k_fcd_m3": c3.k_fcd,
                        "tau_c_s": c3.tau_c,
                    }),
                );
            }
            out.insert("nonlinear".into(), Value::Object(nl_obj));
        }

        // Superconducting BCS evaluation if [superconducting] is present
        if let Some(sc) = &m.superconducting {
            let f_eval = frequency_hz.unwrap_or(5.0e9);
            let t_eval = temperature_k.unwrap_or(0.02);
            let d_eval = thickness_m.or(sc.nominal_thickness).unwrap_or(100.0e-9);
            let fm = match film_model {
                Some(s) => FilmModel::parse(s).ok_or_else(|| {
                    Error::invalid(format!("unknown film_model '{s}' (expected 'kerr', 'two_sided' or 'thin_limit')"))
                })?,
                None => sc.film_model.unwrap_or(FilmModel::Kerr),
            };
            if f_eval > 0.0 && t_eval >= 0.0 && d_eval > 0.0 {
                if let Ok(ev) = bcs_surface_impedance(sc, f_eval, t_eval, d_eval, fm) {
                    out.insert(
                        "superconducting".into(),
                        json!({
                            "tc_k": sc.tc,
                            "frequency_hz": f_eval,
                            "temperature_k": t_eval,
                            "thickness_m": d_eval,
                            "film_model": fm.as_str(),
                            "r_s_ohm_sq": ev.r_s,
                            "x_s_ohm_sq": ev.z_s.im,
                            "l_k_sq_h_sq": ev.l_k_sq,
                            "lambda_eff_m": ev.lambda_eff,
                            "delta_t_j": ev.delta_j,
                            "delta_t_mev": ev.delta_j / (1.602_176_634e-19 * 1.0e-3),
                            "sigma_1_s_per_m": ev.sigma.re,
                            "sigma_2_s_per_m": -ev.sigma.im,
                        }),
                    );
                }
            }
        }

        // 2D conductive sheet evaluation if [sheet_2d] is present (G-A2-4)
        if let Some(sh) = &m.sheet_2d {
            let f_eval = frequency_hz
                .or_else(|| wavelength_m.filter(|&w| w > 0.0 && w.is_finite()).map(|w| 299_792_458.0 / w))
                .unwrap_or(1.0e12);
            let mu_c_j = mu_c_ev.map(|v| v * 1.602_176_634e-19);
            let ev = sh.evaluate(f_eval, t_k, mu_c_j, b_0_t).map_err(Error::invalid)?;
            out.insert(
                "sheet_2d".into(),
                json!({
                    "freq_hz": ev.freq_hz,
                    "omega": ev.omega,
                    "sigma_xx": ev.sigma_xx,
                    "sigma_xy": ev.sigma_xy,
                    "sigma_yx": ev.sigma_yx,
                    "sigma_yy": ev.sigma_yy,
                    "is_non_symmetric": ev.is_non_symmetric,
                    "is_frequency_dependent": ev.is_frequency_dependent,
                }),
            );
        }

        Ok(Value::Object(out))
    }

    /// Evaluates Zimmermann arbitrary-purity BCS + sub-gap mK surface impedance for a named superconducting
    /// material or explicit parameters (`tc`, `gap_0`, `gap_0_eV`, `lambda_L`, `xi_0`, `mean_free_path`/`ell`, `sigma_n`, `dynes_gamma`, `r_res`, `x_qp_floor`).
    pub fn bcs_surface_impedance_cmd(&self, args: &Value) -> Result<Value, Error> {
        use femcore::material::{bcs_surface_impedance, FilmModel, Superconducting, EV_TO_J};
        let freq = args
            .get("freq")
            .or_else(|| args.get("frequency"))
            .and_then(Value::as_f64)
            .ok_or_else(|| Error::invalid("`freq` (Hz) is required and must be a number"))?;
        let temp = args.get("temperature").and_then(Value::as_f64).unwrap_or(0.01);

        let mat_name = args.get("material").and_then(Value::as_str).map(str::trim).filter(|s| !s.is_empty());
        let mut sc = if let Some(name) = mat_name {
            let lib = self.library()?;
            let m = lib.require(name).map_err(|e| self.explain_missing_material(name, e))?;
            m.superconducting
                .clone()
                .ok_or_else(|| Error::invalid(format!("material '{name}' has no [superconducting] block")))?
        } else {
            let tc = args
                .get("tc")
                .and_then(Value::as_f64)
                .ok_or_else(|| Error::invalid("provide either `material` or `tc` (K) for bcs_surface_impedance"))?;
            Superconducting { tc, ..Default::default() }
        };

        if let Some(v) = args.get("tc").and_then(Value::as_f64) {
            sc.tc = v;
        }
        if let Some(v) = args
            .get("gap_0")
            .and_then(Value::as_f64)
            .or_else(|| args.get("gap_0_eV").and_then(Value::as_f64).map(|e| e * EV_TO_J))
        {
            sc.gap_0 = Some(v);
        }
        if let Some(v) = args.get("lambda_L").and_then(Value::as_f64) {
            sc.lambda_l = Some(v);
        }
        if let Some(v) = args.get("xi_0").and_then(Value::as_f64) {
            sc.xi_0 = Some(v);
        }
        if let Some(v) = args.get("mean_free_path").or_else(|| args.get("ell")).and_then(Value::as_f64) {
            sc.mean_free_path = Some(v);
        }
        if let Some(v) = args.get("sigma_n").and_then(Value::as_f64) {
            sc.sigma_n = Some(v);
        }
        if let Some(v) = args.get("dynes_gamma").and_then(Value::as_f64) {
            sc.dynes_gamma = Some(v);
        }
        if let Some(v) = args.get("r_res").and_then(Value::as_f64) {
            sc.r_res = Some(v);
        }
        if let Some(v) = args.get("x_qp_floor").and_then(Value::as_f64) {
            sc.x_qp_floor = Some(v);
        }

        let thickness = args.get("thickness").and_then(Value::as_f64).or(sc.nominal_thickness).unwrap_or(100.0e-9);
        let fm = match args.get("film_model").and_then(Value::as_str) {
            Some(s) => FilmModel::parse(s).ok_or_else(|| {
                Error::invalid(format!("unknown film_model '{s}'; use two_sided, kerr or thin_limit"))
            })?,
            None => sc.film_model.unwrap_or(FilmModel::Kerr),
        };

        let ev = bcs_surface_impedance(&sc, freq, temp, thickness, fm).map_err(Error::invalid)?;
        Ok(json!({
            "material": mat_name,
            "tc_k": sc.tc,
            "frequency_hz": freq,
            "temperature_k": temp,
            "thickness_m": thickness,
            "film_model": fm.as_str(),
            "R_s": ev.r_s,
            "L_k_sq": ev.l_k_sq,
            "L_eff": ev.l_eff,
            "G_eff": ev.g_eff,
            "sigma_re": ev.sigma.re,
            "sigma_im": ev.sigma.im,
            "sigma_n": ev.sigma_n,
            "delta_J": ev.delta_j,
            "delta_meV": ev.delta_j / (EV_TO_J * 1e-3),
            "lambda_eff": ev.lambda_eff,
            "r_s_ohm_sq": ev.r_s,
            "x_s_ohm_sq": ev.z_s.im,
            "l_k_sq_h_sq": ev.l_k_sq,
            "lambda_eff_m": ev.lambda_eff,
            "delta_t_j": ev.delta_j,
            "delta_t_mev": ev.delta_j / (EV_TO_J * 1e-3),
            "sigma_1_s_per_m": ev.sigma.re,
            "sigma_2_s_per_m": -ev.sigma.im,
        }))
    }

    /// Adds (or replaces) a material the project carries, given as TOML text. It is read now, so a mistake is reported here.
    pub fn add_material(&mut self, name: &str, toml_text: &str) -> Result<Value, Error> {
        if name.trim().is_empty() || name.contains(['/', '\\', '*', ',']) {
            return Err(Error::invalid("a material name is plain text without slashes, commas or stars"));
        }
        let mut texts = self.project.materials.clone();
        texts.insert(name.to_string(), toml_text.to_string());
        let lib = self
            .base_library()
            .with_texts(&texts)
            .map_err(|errs| Error::invalid(errs.iter().map(|e| e.to_string()).collect::<Vec<_>>().join("; ")))?;
        let m = lib.get(name).expect("just added");
        let v = describe(m);
        self.project.materials = texts;
        Ok(v)
    }

    pub fn remove_material(&mut self, name: &str) -> Result<(), Error> {
        if self.project.materials.remove(name).is_none() {
            return Err(Error::invalid(format!("the project carries no material '{name}'")));
        }
        Ok(())
    }

    /// Evaluates Zimmermann arbitrary-purity BCS complex conductivity and thin-film surface impedance.
    pub fn bcs_surface_impedance(&self, args: &Value) -> Result<Value, Error> {
        self.bcs_surface_impedance_cmd(args)
    }

    /// Resolves a crystal wafer cut (`cut`, e.g. `"r-plane"`, `"c-plane"`, `"x-cut"`, `"(001)"`) and
    /// optional waveguide direction (`guide_along`, e.g. `"c_proj"`, `"a"`, `"[110]"`) to canonical Bunge Z-X-Z Euler angles.
    pub fn crystal_euler(&self, material: &str, cut: &str, guide_along: Option<&str>) -> Result<Value, Error> {
        let lib = self.library()?;
        let spec = lib.require(material).map_err(|e| self.explain_missing_material(material, e))?;
        let res = resolve_crystal_euler_with_spec(spec, cut, guide_along)?;
        let rot = femcore::material::rotation(res.euler_deg);
        Ok(json!({
            "material": spec.name,
            "point_group": spec.point_group.map(|p| p.as_str()),
            "cut": res.cut,
            "guide_along": res.guide_along,
            "euler_deg": res.euler_deg,
            "wafer_axes_in_crystal": {
                "x_lateral": res.x_lat_in_crystal,
                "y_propagation": res.y_prop_in_crystal,
                "z_normal": res.z_norm_in_crystal,
            },
            "crystal_axes_in_wafer": {
                "X": [rot[0][0], rot[1][0], rot[2][0]],
                "Y": [rot[0][1], rot[1][1], rot[2][1]],
                "Z": [rot[0][2], rot[1][2], rot[2][2]],
            },
        }))
    }
}

struct CrystalCutResolved {
    cut: String,
    guide_along: String,
    euler_deg: [f64; 3],
    x_lat_in_crystal: [f64; 3],
    y_prop_in_crystal: [f64; 3],
    z_norm_in_crystal: [f64; 3],
}

fn norm3(v: [f64; 3]) -> Option<[f64; 3]> {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    if n.is_finite() && n > 1e-12 {
        Some([v[0] / n, v[1] / n, v[2] / n])
    } else {
        None
    }
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn clean_deg(a: f64) -> f64 {
    if !a.is_finite() {
        return 0.0;
    }
    let rounded = (a * 1.0e11).round() / 1.0e11;
    if rounded.abs() < 1e-11 {
        0.0
    } else if (rounded + 180.0).abs() < 1e-11 {
        180.0
    } else {
        rounded
    }
}

fn parse_miller_triple(raw: &str, open: char, close: char) -> Option<[f64; 3]> {
    let s = raw.trim();
    let inner = s.strip_prefix(open).and_then(|t| t.strip_suffix(close)).unwrap_or(s).trim();
    if inner.is_empty() {
        return None;
    }
    if inner.contains(',') || inner.contains(char::is_whitespace) {
        let parts: Vec<&str> = inner.split(|c: char| c == ',' || c.is_whitespace()).filter(|p| !p.is_empty()).collect();
        if parts.len() != 3 {
            return None;
        }
        let v = [parts[0].parse().ok()?, parts[1].parse().ok()?, parts[2].parse().ok()?];
        return norm3(v);
    }
    let mut vals = Vec::with_capacity(3);
    let mut chars = inner.chars().peekable();
    while let Some(ch) = chars.next() {
        let sign = if ch == '-' {
            -1.0
        } else if ch == '+' {
            1.0
        } else {
            vals.push(ch.to_digit(10)? as f64);
            continue;
        };
        let next = chars.next()?.to_digit(10)? as f64;
        vals.push(sign * next);
    }
    if vals.len() != 3 {
        return None;
    }
    norm3([vals[0], vals[1], vals[2]])
}

fn resolve_crystal_euler_with_spec(
    spec: &MaterialSpec,
    cut: &str,
    guide_along: Option<&str>,
) -> Result<CrystalCutResolved, Error> {
    let mat_name = spec.name.as_str();
    let mat_lc = mat_name.to_ascii_lowercase();
    let pg = spec.point_group.map(|p| p.as_str()).unwrap_or("");
    let is_sapphire = mat_lc.starts_with("sapphire") || mat_lc.contains("al2o3");
    let is_cubic = matches!(pg, "m-3m" | "-43m" | "432" | "23" | "m-3")
        || mat_lc.starts_with("silicon")
        || matches!(mat_lc.as_str(), "si" | "gaas" | "diamond" | "inp");
    let is_trigonal_hex = matches!(pg, "-3m" | "3m" | "32" | "3" | "-3" | "6mm" | "6/mmm" | "-6m2" | "622");

    let cut_norm = cut.trim().to_ascii_lowercase().replace(['_', ' '], "-");
    let guide_opt = guide_along.map(|s| s.trim()).filter(|s| !s.is_empty());
    let guide_lc = guide_opt.map(|s| s.to_ascii_lowercase().replace(['-', ' '], "_"));

    let (cut_canon, guide_canon, z_norm, y_prop): (String, String, [f64; 3], [f64; 3]) = match cut_norm.as_str() {
        "r-plane" | "r" | "(1-102)" | "(1,-1,0,2)" => {
            if !is_sapphire && pg != "-3m" {
                return Err(Error::invalid(format!(
                    "cut '{cut}' (57.6 deg rhombohedral r-plane) applies to corundum/sapphire (-3m), not '{mat_name}'"
                )));
            }
            let theta_r = 57.6_f64.to_radians();
            let n = [0.0, theta_r.sin(), theta_r.cos()];
            let g_key = guide_lc.as_deref().unwrap_or("c_proj");
            match g_key {
                "c_proj" | "c" | "m" | "y" | "+y" => {
                    ("r-plane".into(), "c_proj".into(), n, [0.0, theta_r.cos(), -theta_r.sin()])
                }
                "_c_proj" | "-c_proj" => ("r-plane".into(), "-c_proj".into(), n, [0.0, -theta_r.cos(), theta_r.sin()]),
                "a" | "x" | "+x" => ("r-plane".into(), "a".into(), n, [1.0, 0.0, 0.0]),
                "_a" | "-a" | "_x" | "-x" => ("r-plane".into(), "-a".into(), n, [-1.0, 0.0, 0.0]),
                _ => {
                    return Err(Error::invalid(format!(
                        "unsupported guide_along '{}' for {mat_name} r-plane (expected 'c_proj' or 'a')",
                        guide_opt.unwrap_or("")
                    )));
                }
            }
        }
        "c-plane" | "(0001)" => {
            if is_cubic {
                return Err(Error::invalid(format!(
                    "cut '{cut}' is a trigonal/hexagonal plane; use '(001)', '(110)', or '(111)' for cubic '{mat_name}'"
                )));
            }
            let n = [0.0, 0.0, 1.0];
            let g_key = guide_lc.as_deref().unwrap_or("m");
            match g_key {
                "m" | "y" | "+y" => ("c-plane".into(), g_key.to_string(), n, [0.0, 1.0, 0.0]),
                "a" | "x" | "+x" => ("c-plane".into(), g_key.to_string(), n, [1.0, 0.0, 0.0]),
                _ => {
                    return Err(Error::invalid(format!(
                        "unsupported guide_along '{}' for c-plane (expected 'm'/'y' or 'a'/'x')",
                        guide_opt.unwrap_or("")
                    )));
                }
            }
        }
        "a-plane" | "(11-20)" | "x-cut" | "x" => {
            if is_cubic && matches!(cut_norm.as_str(), "a-plane" | "(11-20)") {
                return Err(Error::invalid(format!(
                    "cut '{cut}' is a trigonal/hexagonal plane; use '(100)' for cubic '{mat_name}'"
                )));
            }
            let n = [1.0, 0.0, 0.0];
            let default_g = if cut_norm == "x-cut" { "y" } else { "c" };
            let g_key = guide_lc.as_deref().unwrap_or(default_g);
            match g_key {
                "c" | "z" | "+z" => (cut_norm.clone(), "c".into(), n, [0.0, 0.0, 1.0]),
                "y" | "m" | "_y" | "-y" => {
                    (cut_norm.clone(), if cut_norm == "a-plane" { "m".into() } else { "y".into() }, n, [0.0, -1.0, 0.0])
                }
                _ => {
                    return Err(Error::invalid(format!(
                        "unsupported guide_along '{}' for {cut_norm} (expected 'y'/'m' or 'z'/'c')",
                        guide_opt.unwrap_or("")
                    )));
                }
            }
        }
        "m-plane" | "(10-10)" | "y-cut" | "y" => {
            if is_cubic && matches!(cut_norm.as_str(), "m-plane" | "(10-10)") {
                return Err(Error::invalid(format!(
                    "cut '{cut}' is a trigonal/hexagonal plane; use '(010)' for cubic '{mat_name}'"
                )));
            }
            let n = [0.0, 1.0, 0.0];
            let default_g = if cut_norm == "y-cut" { "x" } else { "c" };
            let g_key = guide_lc.as_deref().unwrap_or(default_g);
            match g_key {
                "x" | "a" | "+x" => {
                    (cut_norm.clone(), if cut_norm == "m-plane" { "a".into() } else { "x".into() }, n, [1.0, 0.0, 0.0])
                }
                "z" | "c" | "+z" => (cut_norm.clone(), "c".into(), n, [0.0, 0.0, 1.0]),
                _ => {
                    return Err(Error::invalid(format!(
                        "unsupported guide_along '{}' for {cut_norm} (expected 'x'/'a' or 'z'/'c')",
                        guide_opt.unwrap_or("")
                    )));
                }
            }
        }
        "z-cut" | "z" => {
            let n = [0.0, 0.0, 1.0];
            let default_g = if is_cubic { "[110]" } else { "y" };
            let g_raw = guide_opt.unwrap_or(default_g);
            let g = if let Some(dir) = parse_miller_triple(g_raw, '[', ']') {
                dir
            } else {
                match g_raw.trim().to_ascii_lowercase().as_str() {
                    "y" | "+y" | "m" => [0.0, 1.0, 0.0],
                    "x" | "+x" | "a" => [1.0, 0.0, 0.0],
                    _ => {
                        return Err(Error::invalid(format!(
                            "unsupported guide_along '{g_raw}' for z-cut (expected 'y', 'x', or '[110]')"
                        )));
                    }
                }
            };
            ("z-cut".into(), g_raw.to_string(), n, g)
        }
        other => {
            let n_opt = parse_miller_triple(cut, '(', ')');
            let Some(n) = n_opt else {
                return Err(Error::invalid(format!(
                    "unknown crystal cut '{cut}' for '{mat_name}' (supported: r-plane, c-plane, a-plane, m-plane, x-cut, y-cut, z-cut, (001), (110), (111), or Miller (hkl))"
                )));
            };
            if !is_cubic && !is_trigonal_hex {
                return Err(Error::invalid(format!(
                    "material '{mat_name}' does not specify a crystalline symmetry supporting cut '{cut}'"
                )));
            }
            let default_g = if n[2].abs() > 0.9999 || ((n[0] + n[1]).abs() < 1e-6 && n[2].abs() < 1e-6) {
                "[110]"
            } else {
                "[1-10]"
            };
            let g_raw = guide_opt.unwrap_or(default_g);
            let g_vec = match g_raw.trim().to_ascii_lowercase().as_str() {
                "x" | "+x" => [1.0, 0.0, 0.0],
                "y" | "+y" => [0.0, 1.0, 0.0],
                "z" | "+z" => [0.0, 0.0, 1.0],
                "-x" => [-1.0, 0.0, 0.0],
                "-y" => [0.0, -1.0, 0.0],
                "-z" => [0.0, 0.0, -1.0],
                _ => parse_miller_triple(g_raw, '[', ']').ok_or_else(|| {
                    Error::invalid(format!(
                        "unsupported guide_along '{g_raw}' for cut '{cut}' (expected Miller '[uvw]' like '[110]', '[100]', or 'x'/'y'/'z')"
                    ))
                })?,
            };
            let dot = n[0] * g_vec[0] + n[1] * g_vec[1] + n[2] * g_vec[2];
            if dot.abs() > 1e-5 {
                return Err(Error::invalid(format!(
                    "guide_along '{g_raw}' is not parallel to wafer plane '{cut}' (normal . guide = {dot:.3e})"
                )));
            }
            (other.to_string(), g_raw.to_string(), n, g_vec)
        }
    };

    let n_hat = norm3(z_norm).ok_or_else(|| Error::invalid("zero wafer normal vector"))?;
    let dot_gn = n_hat[0] * y_prop[0] + n_hat[1] * y_prop[1] + n_hat[2] * y_prop[2];
    let g_orth = [y_prop[0] - dot_gn * n_hat[0], y_prop[1] - dot_gn * n_hat[1], y_prop[2] - dot_gn * n_hat[2]];
    let g_hat = norm3(g_orth).ok_or_else(|| Error::invalid("guide_along is collinear with wafer normal"))?;
    let l_hat = norm3(cross3(g_hat, n_hat)).ok_or_else(|| Error::invalid("degenerate crystal frame basis"))?;
    // Wafer basis vectors `(x_lat, y_prop, z_norm)` expressed in crystal frame form the rows of `R`.
    let rot = [l_hat, g_hat, n_hat];
    let raw_e = femcore::material::euler_from_rotation(&rot);
    let euler_deg = [clean_deg(raw_e[0]), clean_deg(raw_e[1]), clean_deg(raw_e[2])];
    Ok(CrystalCutResolved {
        cut: cut_canon,
        guide_along: guide_canon,
        euler_deg,
        x_lat_in_crystal: l_hat,
        y_prop_in_crystal: g_hat,
        z_norm_in_crystal: n_hat,
    })
}

/// Resolves optional `"cut"` / `"guide_along"` in a `set_material` JSON object into canonical `"euler_deg"`.
pub(crate) fn resolve_material_cut_assignment(lib: &Library, raw: Value) -> Result<Value, Error> {
    let Some(obj) = raw.as_object() else {
        return Ok(raw);
    };
    let has_cut = obj.get("cut").is_some_and(|v| !v.is_null());
    let has_guide = obj.get("guide_along").is_some_and(|v| !v.is_null());
    if !has_cut && !has_guide {
        return Ok(raw);
    }
    if obj.get("euler_deg").is_some_and(|v| !v.is_null()) {
        return Err(Error::invalid(
            "set_material: 'cut'/'guide_along' and 'euler_deg' are mutually exclusive (pass one or the other)",
        ));
    }
    let cut = obj
        .get("cut")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| Error::invalid("set_material: 'guide_along' requires a non-empty 'cut' string"))?;
    let guide_along = match obj.get("guide_along").filter(|v| !v.is_null()) {
        Some(v) => Some(
            v.as_str()
                .map(str::trim)
                .filter(|s| !s.is_empty())
                .ok_or_else(|| Error::invalid("set_material: 'guide_along' must be a non-empty string"))?,
        ),
        None => None,
    };
    let mat_name = obj
        .get("material")
        .and_then(Value::as_str)
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .ok_or_else(|| Error::invalid("set_material: 'cut' requires a 'material' library/project name"))?;
    let spec = lib.require(mat_name).map_err(|e| Error::invalid(e.to_string()))?;
    let resolved = resolve_crystal_euler_with_spec(spec, cut, guide_along)?;
    let mut out = obj.clone();
    out.remove("cut");
    out.remove("guide_along");
    out.insert("euler_deg".into(), json!(resolved.euler_deg));
    Ok(Value::Object(out))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_dirs_blocks_cwd_ancestor_scan_when_not_in_dev_or_cargo_tree() {
        let root = crate::path_guard::create_private_temp_dir("nyx-mats-dirs").unwrap();
        let install_bin = root.join("install").join("bin");
        let install_mats = root.join("install").join("materials");
        let untrusted_cwd = root.join("scratch").join("work");
        let untrusted_mats = root.join("scratch").join("materials");
        std::fs::create_dir_all(&install_bin).unwrap();
        std::fs::create_dir_all(&install_mats).unwrap();
        std::fs::create_dir_all(&untrusted_cwd).unwrap();
        std::fs::create_dir_all(&untrusted_mats).unwrap();
        std::fs::write(install_mats.join("installed.toml"), "name = \"installed\"\n").unwrap();
        std::fs::write(untrusted_mats.join("evil.toml"), "name = \"evil\"\n").unwrap();

        assert!(!is_cargo_build_tree(std::slice::from_ref(&install_bin)));
        let prod_dirs = collect_default_dirs(std::slice::from_ref(&install_bin), Some(&untrusted_cwd), false);
        let canon_install_mats = install_mats.canonicalize().unwrap();
        let canon_untrusted_mats = untrusted_mats.canonicalize().unwrap();
        assert!(
            prod_dirs.iter().any(|p| p.canonicalize().ok().as_ref() == Some(&canon_install_mats)),
            "exe-relative materials must stay active: {prod_dirs:?}"
        );
        assert!(
            !prod_dirs.iter().any(|p| p.canonicalize().ok().as_ref() == Some(&canon_untrusted_mats)),
            "production must block CWD ancestor scan: {prod_dirs:?}"
        );

        let dev_dirs = collect_default_dirs(std::slice::from_ref(&install_bin), Some(&untrusted_cwd), true);
        assert!(
            dev_dirs.iter().any(|p| p.canonicalize().ok().as_ref() == Some(&canon_untrusted_mats)),
            "dev mode keeps CWD ancestor scan: {dev_dirs:?}"
        );

        let cargo_profile = root.join("target").join("release");
        let cargo_deps = cargo_profile.join("deps");
        std::fs::create_dir_all(cargo_profile.join(".fingerprint")).unwrap();
        std::fs::create_dir_all(&cargo_deps).unwrap();
        assert!(is_cargo_build_tree(&[cargo_profile]));
        assert!(is_cargo_build_tree(&[cargo_deps]));

        let _ = std::fs::remove_dir_all(&root);
    }
}
