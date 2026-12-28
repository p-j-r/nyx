// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The problem envelope: the one shape every physics is given. Each physics owns the typed form of `study.params`, `bcs[].params` and
//! `params` and validates them against its descriptors (`validate`); nothing physics-specific lives here.
//!
//! Regions and boundaries are named by `geom` names and selectors (ADR 2); the engine compiles them to labels through a
//! `LabelResolver` when it solves. The `format` key (first value 1) is written in every problem and checked by `validate_spec` (ADR 63).

use serde::de::{self, MapAccess, Visitor};
use serde::ser::SerializeMap;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use serde_json::Value;
use std::collections::BTreeMap;
use std::fmt;

/// A material property value given inline: a scalar, three diagonal components `[xx, yy, zz]`, six symmetric components `[xx, yy, zz, xy, xz, yz]`, a symmetric 3x3 tensor, or a 3x6 coupling matrix.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum PropValue {
    Scalar(f64),
    Diag([f64; 3]),
    Sym6([f64; 6]),
    Matrix([[f64; 3]; 3]),
    Matrix3x6([[f64; 6]; 3]),
}

/// What the material of a region is.
#[derive(Clone, Debug, PartialEq)]
pub enum MaterialAssign {
    /// the name of a material of the project or of a library (a TOML file, ADR 29)
    Named(String),
    /// a material of the project or of the library placed in the wafer frame: the Bunge angles (degrees) of its crystal axes
    Oriented { material: String, euler_deg: [f64; 3] },
    /// scalar properties given inline by descriptor name (`E`, `nu`, `rho`, ...)
    Props(BTreeMap<String, f64>),
    /// scalar or tensor properties given inline by descriptor name (`eps_r: [9.4, 9.4, 11.6]`, ...)
    PropsTensor(BTreeMap<String, PropValue>),
    /// a library/project material (with optional orientation) plus inline property overrides (`{"material": "lithium_niobate_mgo", "r33": 15.4e-12}`)
    Override { material: String, euler_deg: Option<[f64; 3]>, overrides: BTreeMap<String, PropValue> },
}

impl MaterialAssign {
    /// Returns the referenced library/project material name, if this assignment is `Named`, `Oriented`, or `Override`.
    pub fn library_name(&self) -> Option<&str> {
        match self {
            Self::Named(n) | Self::Oriented { material: n, .. } | Self::Override { material: n, .. } => {
                Some(n.as_str())
            }
            Self::Props(_) | Self::PropsTensor(_) => None,
        }
    }

    /// Returns the Bunge Z-X-Z Euler orientation angles in degrees (`[0.0; 3]` when omitted or inline-only without `euler_deg`).
    pub fn euler_deg(&self) -> [f64; 3] {
        match self {
            Self::Oriented { euler_deg, .. } => *euler_deg,
            Self::Override { euler_deg: Some(e), .. } => *e,
            Self::PropsTensor(map) => match map.get("euler_deg") {
                Some(PropValue::Diag(e)) => *e,
                _ => [0.0; 3],
            },
            _ => [0.0; 3],
        }
    }

    /// Returns `(material_name, euler_deg)` when backed by a library/project material.
    pub fn library_ref(&self) -> Option<(&str, [f64; 3])> {
        match self {
            Self::Named(n) => Some((n.as_str(), [0.0; 3])),
            Self::Oriented { material, euler_deg } => Some((material.as_str(), *euler_deg)),
            Self::Override { material, euler_deg, .. } => Some((material.as_str(), euler_deg.unwrap_or([0.0; 3]))),
            Self::Props(_) | Self::PropsTensor(_) => None,
        }
    }

    /// Returns inline property overrides when this assignment is `Override`.
    pub fn inline_overrides(&self) -> Option<&BTreeMap<String, PropValue>> {
        match self {
            Self::Override { overrides, .. } => Some(overrides),
            _ => None,
        }
    }
}

impl Serialize for MaterialAssign {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        match self {
            Self::Named(s) => serializer.serialize_str(s),
            Self::Oriented { material, euler_deg } => {
                let mut map = serializer.serialize_map(Some(2))?;
                map.serialize_entry("material", material)?;
                map.serialize_entry("euler_deg", euler_deg)?;
                map.end()
            }
            Self::Props(props) => props.serialize(serializer),
            Self::PropsTensor(props) => props.serialize(serializer),
            Self::Override { material, euler_deg, overrides } => {
                let len = 1 + usize::from(euler_deg.is_some()) + overrides.len();
                let mut map = serializer.serialize_map(Some(len))?;
                map.serialize_entry("material", material)?;
                if let Some(angles) = euler_deg {
                    map.serialize_entry("euler_deg", angles)?;
                }
                for (k, v) in overrides {
                    map.serialize_entry(k, v)?;
                }
                map.end()
            }
        }
    }
}

impl<'de> Deserialize<'de> for MaterialAssign {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        struct MaterialAssignVisitor;

        impl<'de> Visitor<'de> for MaterialAssignVisitor {
            type Value = MaterialAssign;

            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("a material name string, {\"material\": ..., ...}, or an inline property map")
            }

            fn visit_str<E: de::Error>(self, value: &str) -> Result<MaterialAssign, E> {
                Ok(MaterialAssign::Named(value.to_string()))
            }

            fn visit_string<E: de::Error>(self, value: String) -> Result<MaterialAssign, E> {
                Ok(MaterialAssign::Named(value))
            }

            fn visit_map<A: MapAccess<'de>>(self, mut access: A) -> Result<MaterialAssign, A::Error> {
                let mut obj = serde_json::Map::new();
                while let Some((k, v)) = access.next_entry::<String, Value>()? {
                    if obj.insert(k.clone(), v).is_some() {
                        return Err(de::Error::custom(format!("duplicate key '{k}' in material assignment")));
                    }
                }
                if let Some(mat_val) = obj.remove("material") {
                    let Value::String(material) = mat_val else {
                        return Err(de::Error::custom("field 'material' must be a material name string"));
                    };
                    let euler_deg = match obj.remove("euler_deg") {
                        Some(v) => {
                            let angles: [f64; 3] = serde_json::from_value(v).map_err(|e| {
                                de::Error::custom(format!("invalid 'euler_deg' for material '{material}': {e}"))
                            })?;
                            Some(angles)
                        }
                        None => None,
                    };
                    let mut overrides = BTreeMap::new();
                    for (k, v) in obj {
                        if v.is_string() {
                            return Err(de::Error::custom(format!(
                                "material '{material}' inline override '{k}' must be a scalar or tensor number, not a string"
                            )));
                        }
                        let pv: PropValue = serde_json::from_value(v).map_err(|e| {
                            de::Error::custom(format!("material '{material}' inline override '{k}' is invalid: {e}"))
                        })?;
                        overrides.insert(k, pv);
                    }
                    return Ok(if overrides.is_empty() {
                        match euler_deg {
                            Some(angles) => MaterialAssign::Oriented { material, euler_deg: angles },
                            None => MaterialAssign::Named(material),
                        }
                    } else {
                        MaterialAssign::Override { material, euler_deg, overrides }
                    });
                }
                let inline_euler: Option<[f64; 3]> = match obj.remove("euler_deg") {
                    Some(v) => {
                        let angles: [f64; 3] = serde_json::from_value(v)
                            .map_err(|e| de::Error::custom(format!("invalid inline 'euler_deg': {e}")))?;
                        if angles.iter().any(|x| !x.is_finite()) {
                            return Err(de::Error::custom("inline 'euler_deg' must contain 3 finite numbers"));
                        }
                        Some(angles)
                    }
                    None => None,
                };
                if inline_euler.is_some() && obj.is_empty() {
                    return Err(de::Error::custom(
                        "'euler_deg' without 'material' requires at least one inline property",
                    ));
                }
                for (k, v) in &obj {
                    if v.is_string() {
                        return Err(de::Error::custom(format!(
                            "unexpected string value for key '{k}'; to reference a named material use key \"material\""
                        )));
                    }
                }
                if inline_euler.is_none() && obj.values().all(Value::is_number) {
                    let mut props = BTreeMap::new();
                    for (k, v) in obj {
                        let num = v.as_f64().ok_or_else(|| {
                            de::Error::custom(format!("inline property '{k}' must be a finite number"))
                        })?;
                        props.insert(k, num);
                    }
                    return Ok(MaterialAssign::Props(props));
                }
                let mut tensor_props = BTreeMap::new();
                for (k, v) in obj {
                    let pv: PropValue = serde_json::from_value(v)
                        .map_err(|e| de::Error::custom(format!("inline property '{k}' is invalid: {e}")))?;
                    tensor_props.insert(k, pv);
                }
                if let Some(angles) = inline_euler {
                    tensor_props.insert("euler_deg".to_string(), PropValue::Diag(angles));
                }
                Ok(MaterialAssign::PropsTensor(tensor_props))
            }
        }

        deserializer.deserialize_any(MaterialAssignVisitor)
    }
}

/// The study: a `kind` the physics lists in `studies()` and its parameters.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct StudySpec {
    pub kind: String,
    #[serde(default, skip_serializing_if = "Value::is_null")]
    pub params: Value,
}

/// A boundary or domain condition: `on` is a selector over the geometry (`outer & plane(x = 0)`) or a region name.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct BcSpec {
    pub on: String,
    pub kind: String,
    #[serde(default, skip_serializing_if = "Value::is_null")]
    pub params: Value,
}

/// The file format of a problem (ADR 63). Written in every problem; a problem of another format is refused, there is no migration.
pub const FORMAT: u32 = 1;

fn current_format() -> u32 {
    FORMAT
}

fn is_false(b: &bool) -> bool {
    !*b
}

/// A problem for one physics.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProblemSpec {
    /// the file format, `1` (ADR 63)
    #[serde(default = "current_format")]
    pub format: u32,
    /// the three-letter code of the physics (`dfs`, `sms`, `ems`)
    pub physics: String,
    /// element order (1 and 2 today; the physics says which it supports)
    pub order: u8,
    pub study: StudySpec,
    /// material by region name
    #[serde(default)]
    pub materials: BTreeMap<String, MaterialAssign>,
    #[serde(default)]
    pub bcs: Vec<BcSpec>,
    /// physics-level options (`ParamDesc`s of `Physics::params`)
    #[serde(default, skip_serializing_if = "Value::is_null")]
    pub params: Value,
    /// domains explicitly excluded from `active_domains` without triggering `unintentional_inactive_hole`
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub exclude_domains: Vec<String>,
    /// opt-in to allow `materials` assignments on domains excluded by `active_domains`
    #[serde(default, skip_serializing_if = "is_false")]
    pub allow_inactive_materials: bool,
    /// opt-in to allow topological holes when `active_domains` excludes interior/prefix-matched domains
    #[serde(default, skip_serializing_if = "is_false")]
    pub allow_inactive_holes: bool,
    /// explicit opt-in to auto-attach calibrated PML / infinite_element BCs during pre-solve (`default false`)
    #[serde(default, skip_serializing_if = "is_false")]
    pub auto_pml: bool,
    /// opt-in to bypass the pre-solve error when active wave physics PML domains lack absorbing BCs
    #[serde(default, skip_serializing_if = "is_false")]
    pub allow_orphan_pml: bool,
    /// opt-in automatic polynomial order and refinement controller (`order = "auto"`, default `false`)
    #[serde(default, skip_serializing_if = "is_false")]
    pub auto_order: bool,
    /// optional target relative error (> 0) used when `auto_order` is enabled
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub target_error: Option<f64>,
}

impl Default for ProblemSpec {
    fn default() -> Self {
        Self {
            format: FORMAT,
            physics: String::new(),
            order: 1,
            study: StudySpec { kind: String::new(), params: Value::Null },
            materials: BTreeMap::new(),
            bcs: vec![],
            params: Value::Null,
            exclude_domains: Vec::new(),
            allow_inactive_materials: false,
            allow_inactive_holes: false,
            auto_pml: false,
            allow_orphan_pml: false,
            auto_order: false,
            target_error: None,
        }
    }
}

impl ProblemSpec {
    pub fn new(physics: &str, order: u8, study_kind: &str) -> ProblemSpec {
        ProblemSpec {
            physics: physics.into(),
            order,
            study: StudySpec { kind: study_kind.into(), params: Value::Null },
            ..Default::default()
        }
    }
}

/// The same JSON with every object's keys in sorted order. Contract exemplars are written and compared in this form because `serde_json`
/// keeps insertion order when any crate of the build enables `preserve_order` (the app does) and sorts otherwise.
pub fn canonical_json(v: &Value) -> Value {
    match v {
        Value::Object(m) => {
            let mut keys: Vec<&String> = m.keys().collect();
            keys.sort();
            let mut out = serde_json::Map::new();
            for k in keys {
                out.insert(k.clone(), canonical_json(&m[k]));
            }
            Value::Object(out)
        }
        Value::Array(a) => Value::Array(a.iter().map(canonical_json).collect()),
        other => other.clone(),
    }
}
