// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! External 3D surface PLC CAD import on [`Engine`]: parses binary/ASCII `.stl`, `.msh` v4.1, and
//! `.obj` files via [`femcore::meshing::import_plc`], normalizes units and up-axis into Nyx Z-up
//! metres, repairs watertight outward winding, stores the content-addressed [`TaggedPlc`] asset
//! inside `project.plc_assets`, and inserts an [`Op::ImportPlc`] feature (and optional region).

use crate::engine::Engine;
use femcore::meshing::import_plc::{
    parse_msh_v4_bytes, parse_obj, parse_stl_bytes, plc_input_to_tagged_plc, ImportPlcOptions, UpAxis,
};
use geom::expr::Expr;
use geom::model::{check_name, Feature, NameScheme, Op, Origin, RegionDef, RegionKind};
use nyx_physics::Error;
use serde_json::{json, Value};
use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

const ALLOWED_FIELDS: &[&str] =
    &["path", "unit_scale", "up_axis", "weld_tol", "relative_weld_tol", "crease_angle_deg", "name", "region"];

fn free_feature_name(list: &geom::model::FeatureList, base: &str) -> String {
    if list.feature_by_name(base).is_none() {
        return base.to_string();
    }
    for k in 1usize.. {
        let cand = format!("{base}_{k}");
        if list.feature_by_name(&cand).is_none() {
            return cand;
        }
    }
    unreachable!("infinite iterator")
}

fn sanitize_stem(path: &Path) -> String {
    let raw = path.file_stem().and_then(|s| s.to_str()).unwrap_or("plc_part");
    let mut s: String = raw.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' }).collect();
    let trimmed = s.trim_matches('_').to_string();
    s = if trimmed.is_empty() {
        "plc_part".to_string()
    } else if !trimmed.as_bytes()[0].is_ascii_alphabetic() && trimmed.as_bytes()[0] != b'_' {
        format!("plc_{trimmed}")
    } else {
        trimmed
    };
    s
}

fn read_plc_bounded(path: &Path, max_bytes: usize) -> Result<Vec<u8>, Error> {
    use std::io::Read;
    let file = std::fs::File::open(path)
        .map_err(|e| Error::invalid(format!("import_plc: failed to read '{}': {e}", path.display())))?;
    let meta = file
        .metadata()
        .map_err(|e| Error::invalid(format!("import_plc: failed to inspect '{}': {e}", path.display())))?;
    if !meta.is_file() {
        return Err(Error::invalid(format!("import_plc: '{}' is not a regular file", path.display())));
    }
    if meta.len() > max_bytes as u64 {
        return Err(Error::invalid(format!(
            "import_plc: '{}' is {} bytes, exceeding limit ({max_bytes} bytes)",
            path.display(),
            meta.len()
        )));
    }
    let mut bytes = Vec::with_capacity((meta.len() as usize).min(max_bytes));
    let cap = (max_bytes as u64).saturating_add(1);
    file.take(cap)
        .read_to_end(&mut bytes)
        .map_err(|e| Error::invalid(format!("import_plc: failed to read '{}': {e}", path.display())))?;
    if bytes.len() > max_bytes {
        return Err(Error::invalid(format!("import_plc: '{}' exceeds limit ({max_bytes} bytes)", path.display())));
    }
    Ok(bytes)
}

fn parse_up_axis(v: Option<&Value>) -> Result<UpAxis, Error> {
    let Some(val) = v.filter(|x| !x.is_null()) else {
        return Ok(UpAxis::Z);
    };
    let s = val.as_str().ok_or_else(|| Error::invalid("import_plc: `up_axis` must be \"X\", \"Y\", or \"Z\""))?;
    match s.trim().to_ascii_uppercase().as_str() {
        "Z" => Ok(UpAxis::Z),
        "Y" => Ok(UpAxis::Y),
        "X" => Ok(UpAxis::X),
        other => {
            Err(Error::invalid(format!("import_plc: invalid `up_axis` '{other}' (expected \"X\", \"Y\", or \"Z\")")))
        }
    }
}

impl Engine {
    /// Imports a binary/ASCII `.stl`, `.msh` v4.1, or `.obj` closed surface mesh into the 3D
    /// project as a content-addressed asset in `project.plc_assets` + an `Op::ImportPlc` feature.
    pub fn import_plc(&mut self, args: &Value) -> Result<Value, Error> {
        let obj = args
            .as_object()
            .ok_or_else(|| Error::invalid(format!("import_plc: arguments must be a JSON object, got {args}")))?;
        for k in obj.keys() {
            if !ALLOWED_FIELDS.contains(&k.as_str()) {
                return Err(Error::invalid(format!(
                    "import_plc: unknown field '{k}' (expected: {})",
                    ALLOWED_FIELDS.join(", ")
                )));
            }
        }
        if self.project.geometry.dim != 3 {
            return Err(Error::invalid(format!(
                "import_plc requires a 3D project (`project_new` with `dim: 3`), but current project has dim = {}",
                self.project.geometry.dim
            )));
        }

        let raw_path = obj
            .get("path")
            .and_then(Value::as_str)
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .ok_or_else(|| Error::invalid("import_plc: `path` is required and must be a non-empty file path"))?;
        let resolved_path: PathBuf = crate::path_guard::check_path(&self.path_roots, "import_plc", "path", raw_path)?;

        let unit_scale = obj.get("unit_scale").and_then(Value::as_f64).ok_or_else(|| {
            Error::invalid("import_plc: `unit_scale` is required and must be a positive finite number")
        })?;
        if !(unit_scale > 0.0 && unit_scale.is_finite()) {
            return Err(Error::invalid(format!(
                "import_plc: `unit_scale` must be finite and strictly positive, got {unit_scale}"
            )));
        }

        let up_axis = parse_up_axis(obj.get("up_axis"))?;
        let weld_tol = match obj.get("weld_tol").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => {
                let tol = v
                    .as_f64()
                    .ok_or_else(|| Error::invalid("import_plc: `weld_tol` must be a non-negative finite number"))?;
                if !(tol >= 0.0 && tol.is_finite()) {
                    return Err(Error::invalid("import_plc: `weld_tol` must be finite and >= 0"));
                }
                Some(tol)
            }
        };
        let default_opts = ImportPlcOptions::default();
        let relative_weld_tol = match obj.get("relative_weld_tol").filter(|v| !v.is_null()) {
            None => default_opts.relative_weld_tol,
            Some(v) => {
                let rt = v.as_f64().ok_or_else(|| {
                    Error::invalid("import_plc: `relative_weld_tol` must be a non-negative finite number")
                })?;
                if !(rt >= 0.0 && rt.is_finite()) {
                    return Err(Error::invalid("import_plc: `relative_weld_tol` must be finite and >= 0"));
                }
                rt
            }
        };
        let crease_angle_deg = match obj.get("crease_angle_deg").filter(|v| !v.is_null()) {
            None => default_opts.crease_angle_deg,
            Some(v) => {
                let ang = v.as_f64().ok_or_else(|| {
                    Error::invalid("import_plc: `crease_angle_deg` must be a finite number in (0, 180)")
                })?;
                if !(ang > 0.0 && ang < 180.0 && ang.is_finite()) {
                    return Err(Error::invalid("import_plc: `crease_angle_deg` must lie in (0, 180)"));
                }
                ang
            }
        };

        let feat_name = match obj.get("name").filter(|v| !v.is_null()) {
            Some(v) => {
                let s = v
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("import_plc: `name` must be a non-empty feature identifier"))?;
                check_name("feature", s).map_err(|e| Error::invalid(format!("import_plc: {e}")))?;
                if self.project.geometry.feature_by_name(s).is_some() {
                    return Err(Error::invalid(format!(
                        "import_plc: a feature named '{s}' already exists in the project"
                    )));
                }
                s.to_string()
            }
            None => free_feature_name(&self.project.geometry, &sanitize_stem(&resolved_path)),
        };

        let region_name = match obj.get("region").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => {
                let r = v
                    .as_str()
                    .map(str::trim)
                    .filter(|s| !s.is_empty())
                    .ok_or_else(|| Error::invalid("import_plc: `region` must be a non-empty identifier"))?;
                check_name("region", r).map_err(|e| Error::invalid(format!("import_plc: {e}")))?;
                Some(r.to_string())
            }
        };

        let opts = ImportPlcOptions {
            weld_tol,
            relative_weld_tol,
            unit_scale: Some(unit_scale),
            up_axis,
            crease_angle_deg,
            ..default_opts
        };

        let bytes = read_plc_bounded(&resolved_path, opts.max_input_bytes)?;
        let ext =
            resolved_path.extension().and_then(|e| e.to_str()).map(|e| e.to_ascii_lowercase()).unwrap_or_default();

        let plc = match ext.as_str() {
            "stl" => parse_stl_bytes(&bytes, &opts),
            "msh" => parse_msh_v4_bytes(&bytes, &opts),
            "obj" => {
                let text = std::str::from_utf8(&bytes)
                    .map_err(|_| Error::invalid("import_plc(.obj): file is not valid UTF-8"))?;
                parse_obj(text, &opts)
            }
            _ => {
                let trimmed = bytes.iter().position(|b| !b.is_ascii_whitespace()).map(|i| &bytes[i..]).unwrap_or(&[]);
                if trimmed.starts_with(b"$MeshFormat") {
                    parse_msh_v4_bytes(&bytes, &opts)
                } else {
                    parse_stl_bytes(&bytes, &opts)
                }
            }
        }
        .map_err(|e| Error::invalid(format!("import_plc: {e}")))?;

        let tagged = plc_input_to_tagged_plc(&plc);
        tagged.watertight_check().map_err(|e| Error::invalid(format!("import_plc: watertight check failed: {e}")))?;

        let canonical = serde_json::to_vec(&tagged)
            .map_err(|e| Error::invalid(format!("import_plc: failed to encode normalized asset: {e}")))?;
        let asset_hash = nyx_store::util::hash_bytes(&canonical);

        let mut copy = self.project.geometry.clone();
        let next_id = copy.features.iter().map(|f| f.id).max().map_or(1, |m| m + 1);
        copy.features.push(Feature {
            id: next_id,
            name: feat_name.clone(),
            op: Op::ImportPlc {
                asset_hash: asset_hash.clone(),
                name_prefix: feat_name.clone(),
                unit_scale: Expr::Num(1.0),
            },
            suppressed: false,
            origin: Origin::Code,
            tags: Vec::new(),
        });

        if let Some(ref reg) = region_name {
            if let Some(ov) = copy.features.iter_mut().find(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. })) {
                if let Op::Overlay { regions, .. } = &mut ov.op {
                    if regions.iter().any(|r| &r.name == reg) {
                        return Err(Error::invalid(format!("import_plc: Overlay already defines region '{reg}'")));
                    }
                    regions.push(RegionDef {
                        name: reg.clone(),
                        input: next_id,
                        kind: RegionKind::Material,
                        pinned_id: None,
                    });
                }
            } else {
                let ov_id = next_id + 1;
                let ov_name = free_feature_name(&copy, "regions");
                copy.features.push(Feature {
                    id: ov_id,
                    name: ov_name,
                    op: Op::Overlay {
                        regions: vec![RegionDef {
                            name: reg.clone(),
                            input: next_id,
                            kind: RegionKind::Material,
                            pinned_id: None,
                        }],
                        pins: Vec::new(),
                        naming: NameScheme::Feature,
                    },
                    suppressed: false,
                    origin: Origin::Code,
                    tags: Vec::new(),
                });
            }
        }

        copy.validate().map_err(|e| Error::invalid(format!("import_plc: {e}")))?;
        self.project.plc_assets.insert(asset_hash.clone(), tagged.clone());
        self.project.geometry = copy;

        let bb = tagged.bbox();
        let n_faces = tagged.tris.iter().map(|t| t.face_id.0).collect::<BTreeSet<_>>().len();

        Ok(json!({
            "feature": feat_name,
            "id": next_id,
            "asset_hash": asset_hash,
            "region": region_name,
            "bbox": { "min": bb.lo, "max": bb.hi },
            "verts": tagged.verts.len(),
            "tris": tagged.tris.len(),
            "faces": n_faces,
            "creases": tagged.creases.len(),
            "corners": tagged.corners.len(),
        }))
    }
}
