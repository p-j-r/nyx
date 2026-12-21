// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Mode matching, scalar filtering, and track predicates for mesh convergence.

use nyx_physics::{Error, Scalar, SolveResult};
use serde_json::{json, Value};

/// Signature and eigenvalue target for following modes across meshes (`Matching::Track`).
#[derive(Clone, Debug, PartialEq, Default)]
pub struct TrackFilter {
    /// Target real part of the eigenvalue (`f` in Hz, `n_b`, or `n_eff`).
    pub target: Option<f64>,
    /// Region name whose energy share (`share in <region> N`) must be at least `min_share`.
    pub region: Option<String>,
    /// Minimum energy share in `region`, in `[0.0, 1.0]`.
    pub min_share: Option<f64>,
    /// Component name whose energy share (`<component> share N`) must be at least `min_component`.
    pub component: Option<String>,
    /// Minimum energy share in `component`, in `[0.0, 1.0]`.
    pub min_component: Option<f64>,
    /// Maximum absorbing-layer energy fraction (`layer fraction N`), in `[0.0, 1.0]`.
    pub max_layer_fraction: Option<f64>,
}

pub(super) fn scalar_num(r: &SolveResult, name: &str) -> Option<f64> {
    r.scalars.iter().find_map(|(k, v)| match v {
        Scalar::Num(x) if k == name && x.is_finite() => Some(*x),
        _ => None,
    })
}

impl TrackFilter {
    /// Whether any per-mode scalar signature predicate is set.
    pub fn has_signature(&self) -> bool {
        self.region.is_some()
            || self.min_share.is_some()
            || self.component.is_some()
            || self.min_component.is_some()
            || self.max_layer_fraction.is_some()
    }

    /// Validates all target and threshold invariants.
    pub fn validate(&self) -> Result<(), Error> {
        if let Some(t) = self.target {
            if !t.is_finite() {
                return Err(Error::invalid("`track` target (`f`, `n_b` or `n_eff`) must be a finite number"));
            }
        }
        match (&self.region, self.min_share) {
            (Some(r), _) if r.trim().is_empty() => {
                return Err(Error::invalid("`track.region` must be a non-empty region name"));
            }
            (Some(_), None) => {
                return Err(Error::invalid(
                    "`track.region` requires `min_share` in [0, 1] (for example, `{ \"region\": \"Si\", \"min_share\": 0.5 }`)",
                ));
            }
            (None, Some(_)) => {
                return Err(Error::invalid("`track.min_share` requires `region`"));
            }
            (Some(_), Some(s)) if !s.is_finite() || !(0.0..=1.0).contains(&s) => {
                return Err(Error::invalid("`track.min_share` must be between 0 and 1"));
            }
            _ => {}
        }
        match (&self.component, self.min_component) {
            (Some(c), _) if c.trim().is_empty() => {
                return Err(Error::invalid("`track.component` must be a non-empty component name"));
            }
            (Some(_), None) => {
                return Err(Error::invalid(
                    "`track.component` requires `min_component` in [0, 1] (for example, `{ \"component\": \"Ex\", \"min_component\": 0.5 }`)",
                ));
            }
            (None, Some(_)) => {
                return Err(Error::invalid("`track.min_component` requires `component`"));
            }
            (Some(_), Some(s)) if !s.is_finite() || !(0.0..=1.0).contains(&s) => {
                return Err(Error::invalid("`track.min_component` must be between 0 and 1"));
            }
            _ => {}
        }
        if let Some(m) = self.max_layer_fraction {
            if !m.is_finite() || !(0.0..=1.0).contains(&m) {
                return Err(Error::invalid("`track.max_layer_fraction` must be between 0 and 1"));
            }
        }
        if self.target.is_none() && !self.has_signature() {
            return Err(Error::invalid(
                "`track` needs at least one target (`f`, `n_b` or `n_eff`) or mode filter (`region`/`min_share`, `component`/`min_component`, `max_layer_fraction`)",
            ));
        }
        Ok(())
    }

    /// Parses a `track` JSON object.
    pub fn from_value(t: &Value) -> Result<TrackFilter, Error> {
        let Some(map) = t.as_object() else {
            return Err(Error::invalid(
                "`track` must be an object (e.g. `{ \"f\": 194.4e12 }` or `{ \"f\": 194.4e12, \"region\": \"Si\", \"min_share\": 0.5 }`)",
            ));
        };
        const KNOWN: &[&str] =
            &["f", "n_b", "n_eff", "region", "min_share", "component", "min_component", "max_layer_fraction"];
        for k in map.keys() {
            if !KNOWN.contains(&k.as_str()) {
                return Err(Error::invalid(format!(
                    "unknown field '{k}' in `track` (expected `f`, `n_b`, `n_eff`, `region`, `min_share`, `component`, `min_component`, or `max_layer_fraction`)"
                )));
            }
        }
        let mut target = None;
        for k in ["f", "n_b", "n_eff"] {
            if let Some(v) = map.get(k).filter(|v| !v.is_null()) {
                if target.is_some() {
                    return Err(Error::invalid("`track` takes at most one target (`f`, `n_b` or `n_eff`)"));
                }
                let x = v
                    .as_f64()
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| Error::invalid(format!("`track.{k}` must be a finite number")))?;
                target = Some(x);
            }
        }
        let opt_text = |k: &str| -> Result<Option<String>, Error> {
            match map.get(k).filter(|v| !v.is_null()) {
                None => Ok(None),
                Some(v) => v
                    .as_str()
                    .map(|s| s.trim().to_string())
                    .filter(|s| !s.is_empty())
                    .map(Some)
                    .ok_or_else(|| Error::invalid(format!("`track.{k}` must be non-empty text"))),
            }
        };
        let opt_unit = |k: &str| -> Result<Option<f64>, Error> {
            match map.get(k).filter(|v| !v.is_null()) {
                None => Ok(None),
                Some(v) => v
                    .as_f64()
                    .filter(|x| x.is_finite() && (0.0..=1.0).contains(x))
                    .map(Some)
                    .ok_or_else(|| Error::invalid(format!("`track.{k}` must be a number between 0 and 1"))),
            }
        };
        let filter = TrackFilter {
            target,
            region: opt_text("region")?,
            min_share: opt_unit("min_share")?,
            component: opt_text("component")?,
            min_component: opt_unit("min_component")?,
            max_layer_fraction: opt_unit("max_layer_fraction")?,
        };
        filter.validate()?;
        Ok(filter)
    }

    pub fn to_json(&self) -> Value {
        let mut m = serde_json::Map::new();
        if let Some(t) = self.target {
            m.insert("f".into(), json!(t));
        }
        if let Some(r) = &self.region {
            m.insert("region".into(), json!(r));
        }
        if let Some(s) = self.min_share {
            m.insert("min_share".into(), json!(s));
        }
        if let Some(c) = &self.component {
            m.insert("component".into(), json!(c));
        }
        if let Some(mc) = self.min_component {
            m.insert("min_component".into(), json!(mc));
        }
        if let Some(mlf) = self.max_layer_fraction {
            m.insert("max_layer_fraction".into(), json!(mlf));
        }
        Value::Object(m)
    }

    pub(super) fn describe(&self) -> String {
        let mut parts = vec![];
        if let Some(t) = self.target {
            parts.push(format!("target={t}"));
        }
        if let (Some(r), Some(s)) = (&self.region, self.min_share) {
            parts.push(format!("share in {r} >= {s}"));
        }
        if let (Some(c), Some(s)) = (&self.component, self.min_component) {
            let base = c.strip_suffix(" share").unwrap_or(c.as_str());
            parts.push(format!("{base} share >= {s}"));
        }
        if let Some(m) = self.max_layer_fraction {
            parts.push(format!("layer fraction <= {m}"));
        }
        parts.join(", ")
    }

    pub(super) fn matches_mode(&self, r: &SolveResult, meta: &[ModeScalarMeta], i: usize) -> bool {
        if key(r, i).is_none() {
            return false;
        }
        let n = i + 1;
        let find_meta_or = |base_prefix: &str, legacy_name: String| -> Option<f64> {
            if let Some(entry) = meta
                .iter()
                .find(|m| m.mode_index == Some(i) && (m.base.trim_end() == base_prefix || m.base == base_prefix))
            {
                if let Some(v) = scalar_num(r, &entry.name) {
                    return Some(v);
                }
            }
            scalar_num(r, &legacy_name)
        };
        if let (Some(region), Some(min_share)) = (&self.region, self.min_share) {
            let base = format!("share in {region}");
            if !find_meta_or(&base, format!("{base} {n}")).is_some_and(|v| v >= min_share) {
                return false;
            }
        }
        if let (Some(comp), Some(min_comp)) = (&self.component, self.min_component) {
            let b = comp.strip_suffix(" share").unwrap_or(comp.as_str());
            let base = format!("{b} share");
            if !find_meta_or(&base, format!("{base} {n}")).is_some_and(|v| v >= min_comp) {
                return false;
            }
        }
        if let Some(max_lf) = self.max_layer_fraction {
            if !find_meta_or("layer fraction", format!("layer fraction {n}")).is_some_and(|v| v <= max_lf) {
                return false;
            }
        }
        true
    }

    pub(super) fn candidates(&self, r: &SolveResult, mesh_label: &str) -> Result<Vec<usize>, Error> {
        if !self.has_signature() {
            return Ok((0..r.solutions.len()).collect());
        }
        let meta = decode_mode_scalar_meta(r);
        let out: Vec<usize> = (0..r.solutions.len()).filter(|&i| self.matches_mode(r, &meta, i)).collect();
        if out.is_empty() {
            let available: Vec<&str> = r
                .scalars
                .iter()
                .filter_map(|(name, sc)| match sc {
                    Scalar::Num(_) if mode_scalar_of(r, &meta, name).is_some_and(|(_, _, m)| m == 0) => {
                        Some(name.as_str())
                    }
                    _ => None,
                })
                .collect();
            let hint = if available.is_empty() {
                String::new()
            } else {
                format!(" (mode 1 scalars: {})", available.join(", "))
            };
            return Err(Error::invalid(format!(
                "no mode on the {mesh_label} mesh ({} solved) matched track filter [{}]{hint}",
                r.solutions.len(),
                self.describe()
            )));
        }
        Ok(out)
    }
}

/// Optional scalar key storing `Vec<ModeScalarMeta>` (`R11a`) so solvers can attach explicit `mode_index` metadata to per-mode scalars.
pub const MODE_SCALAR_META_KEY: &str = "mode scalar metadata";

pub use nyx_physics::ModeScalarMeta;

/// Encodes `entries` as a `Scalar::Text` entry under [`MODE_SCALAR_META_KEY`].
pub fn encode_mode_scalar_meta(entries: &[ModeScalarMeta]) -> (String, Scalar) {
    (MODE_SCALAR_META_KEY.to_string(), Scalar::Text(serde_json::to_string(entries).unwrap_or_else(|_| "[]".into())))
}

/// Decodes [`ModeScalarMeta`] entries from `SolveResult::mode_scalars` first (`v2.2`), falling back to legacy `MODE_SCALAR_META_KEY`.
pub fn decode_mode_scalar_meta(r: &SolveResult) -> Vec<ModeScalarMeta> {
    if !r.mode_scalars.is_empty() {
        return r.mode_scalars.clone();
    }
    r.scalars
        .iter()
        .find(|(k, _)| k == MODE_SCALAR_META_KEY)
        .and_then(|(_, sc)| match sc {
            Scalar::Text(t) => serde_json::from_str::<Vec<ModeScalarMeta>>(t).ok(),
            Scalar::Num(_) => None,
        })
        .unwrap_or_default()
}

/// Resolves `(base_name, unit, zero_based_mode_index)` using optional structured [`ModeScalarMeta`] (`R11a`) first, then legacy string parsing.
pub fn mode_scalar_of(r: &SolveResult, meta: &[ModeScalarMeta], name: &str) -> Option<(String, String, usize)> {
    if let Some(m) = meta.iter().find(|m| m.name == name) {
        let idx = m.mode_index.filter(|&idx| idx < r.solutions.len())?;
        if let Some((head, unit, parsed_idx)) = mode_scalar(name, r.solutions.len()) {
            if parsed_idx == idx {
                return Some((head, unit, idx));
            }
        }
        return Some((m.base.clone(), m.unit.clone(), idx));
    }
    mode_scalar(name, r.solutions.len())
}

/// How the solutions of the two meshes are paired.
#[derive(Clone, Debug, PartialEq, Default)]
pub enum Matching {
    /// solution `i` of the present mesh against solution `i` of the finer one (ADR 61)
    #[default]
    Index,
    /// each solution against the nearest eigenvalue of the other mesh in the complex plane; only mutual nearest neighbours are a pair, the
    /// others are listed as unpaired
    Nearest,
    /// follow mode(s) matching a target eigenvalue and/or per-mode signature (`share in <region>`, `<component> share`, `layer fraction`)
    Track(TrackFilter),
}

impl Matching {
    /// From the arguments of the command: `match` is `index` or `nearest`, `track` filters by signature and/or target (`f`, `n_b`, `n_eff`) and implies `nearest`.
    pub fn from_args(args: &Value) -> Result<Matching, Error> {
        let named = match args.get("match").filter(|v| !v.is_null()) {
            None => None,
            Some(v) => match v.as_str() {
                Some("index") => Some(Matching::Index),
                Some("nearest") => Some(Matching::Nearest),
                _ => {
                    return Err(Error::invalid(
                        "`match` is \"index\" (compare solutions by position) or \"nearest\" (pair each mode with the nearest eigenvalue of the finer mesh)",
                    ))
                }
            },
        };
        match args.get("track").filter(|v| !v.is_null()) {
            None => Ok(named.unwrap_or_default()),
            Some(t) => {
                let filter = TrackFilter::from_value(t)?;
                if named == Some(Matching::Index) {
                    return Err(Error::invalid(
                        "`track` follows a mode by its eigenvalue; it cannot be used with `match`: \"index\"",
                    ));
                }
                Ok(Matching::Track(filter))
            }
        }
    }
}

/// The complex number a solution is matched by: its eigenvalue, or its value when it has none.
pub(super) fn key(r: &SolveResult, i: usize) -> Option<[f64; 2]> {
    let s = &r.solutions[i];
    s.eigenvalue.or(s.value.map(|v| [v, 0.0]))
}

/// Distance of two eigenvalues in the complex plane over the larger modulus.
pub(super) fn distance(a: [f64; 2], b: [f64; 2]) -> f64 {
    let d = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2)).sqrt();
    let scale = (a[0].hypot(a[1])).max(b[0].hypot(b[1]));
    if scale < 1e-300 {
        d
    } else {
        d / scale
    }
}

/// Legacy string heuristic: a scalar belonging to one mode carries the one-based mode number before an optional unit in brackets.
pub(super) fn mode_scalar(name: &str, n_solutions: usize) -> Option<(String, String, usize)> {
    let (body, unit) = match name.rfind(" (") {
        Some(k) if name.ends_with(')') => (&name[..k], &name[k..]),
        _ => (name, ""),
    };
    let digits = body.len() - body.trim_end_matches(|c: char| c.is_ascii_digit()).len();
    if digits == 0 || digits == body.len() {
        return None;
    }
    let n: usize = body[body.len() - digits..].parse().ok()?;
    (n >= 1 && n <= n_solutions).then(|| (body[..body.len() - digits].to_string(), unit.to_string(), n - 1))
}

/// The numbers of solution `i`, named for solution `as_index` (so that a pair of different positions compares under one name).
pub(super) fn numbers_of(r: &SolveResult, i: usize, as_index: usize) -> Vec<(String, f64)> {
    let mut out = vec![];
    let s = &r.solutions[i];
    if let Some(e) = s.eigenvalue {
        out.push((format!("eigenvalue[{as_index}].re"), e[0]));
        if e[1] != 0.0 {
            out.push((format!("eigenvalue[{as_index}].im"), e[1]));
        }
    }
    if let Some(v) = s.value {
        out.push((format!("value[{as_index}]"), v));
    }
    let meta = decode_mode_scalar_meta(r);
    for (name, sc) in &r.scalars {
        if let (Scalar::Num(x), Some((head, unit, mode))) = (sc, mode_scalar_of(r, &meta, name)) {
            if mode == i && x.is_finite() {
                out.push((format!("scalar {head}{}{unit}", as_index + 1), *x));
            }
        }
    }
    out
}

/// An imaginary part below this times the real part of its eigenvalue, on both meshes, is rounding (a quality factor above 5e7).
pub(super) const IM_FLOOR: f64 = 1e-8;

/// Zero-based mode index of a quality-factor scalar name (after `"scalar "`), such as `"Q1"` or `"Q 1 = Re/(2|Im|) of neff"`.
pub(super) fn q_mode(rest: &str) -> Option<usize> {
    // the waveguide study names it `Q 1 = Re/(2|Im|) of neff`: the quality factor of mode 1, with the formula after the number
    if let Some(n) = rest
        .strip_prefix("Q ")
        .map(|r| r.chars().take_while(char::is_ascii_digit).collect::<String>())
        .and_then(|d| d.parse::<usize>().ok())
    {
        return (n >= 1).then(|| n - 1);
    }
    mode_scalar(rest, usize::MAX).and_then(|(head, _, mode)| (head.trim() == "Q").then_some(mode))
}

/// The modes (by the index their rows carry) whose `eigenvalue[i].im` (or quality factor `Q`, when the solver reports no
/// imaginary eigenvalue) is at the rounding level on both meshes.
pub(super) fn noise_modes(compared: &[(String, f64, f64)]) -> std::collections::BTreeSet<usize> {
    let mut out = std::collections::BTreeSet::new();
    let q_floor = 1.0 / (2.0 * IM_FLOOR);
    for (name, x, y) in compared {
        if let Some(i) =
            name.strip_prefix("eigenvalue[").and_then(|s| s.strip_suffix("].im")).and_then(|s| s.parse::<usize>().ok())
        {
            let re_name = format!("eigenvalue[{i}].re");
            let Some(re) = compared.iter().find(|(n, _, _)| *n == re_name).map(|(_, a, b)| a.abs().max(b.abs())) else {
                continue;
            };
            if re > 0.0 && x.abs() <= IM_FLOOR * re && y.abs() <= IM_FLOOR * re {
                out.insert(i);
            }
            continue;
        }
        if let Some(i) = name.strip_prefix("scalar ").and_then(q_mode) {
            let im_name = format!("eigenvalue[{i}].im");
            if !compared.iter().any(|(n, _, _)| *n == im_name) && *x >= q_floor && *y >= q_floor {
                out.insert(i);
            }
        }
    }
    out
}

/// Whether a row belongs to a noise mode: its `im`, or a scalar made of it (the quality factor `Q<n>`, `f im <n> (Hz)`,
/// `n_B im <n>`, `k_y im <n> (rad/m)`, `alpha <n> (dB/cm)`, `loss <n> (dB/cm)`).
pub(super) fn is_noise(name: &str, noise: &std::collections::BTreeSet<usize>) -> bool {
    if noise.is_empty() {
        return false;
    }
    if let Some(i) =
        name.strip_prefix("eigenvalue[").and_then(|s| s.strip_suffix("].im")).and_then(|s| s.parse::<usize>().ok())
    {
        return noise.contains(&i);
    }
    let Some(rest) = name.strip_prefix("scalar ") else { return false };
    if let Some(i) = q_mode(rest) {
        return noise.contains(&i);
    }
    mode_scalar(rest, usize::MAX).is_some_and(|(head, _, mode)| {
        matches!(head.trim(), "f im" | "n_B im" | "k_y im" | "alpha" | "alpha_db_per_um" | "loss" | "Q_rad")
            && noise.contains(&mode)
    })
}

/// A pair of solutions: index on the present mesh, index on the finer mesh, distance of the eigenvalues.
pub(super) type Pair = (usize, usize, f64);

/// The pairs of mutual nearest neighbours among `coarse_indices` and `fine_indices`, and the candidate indices left without a partner.
pub(super) fn pair_nearest_in(
    coarse: &SolveResult,
    coarse_indices: &[usize],
    fine: &SolveResult,
    fine_indices: &[usize],
) -> (Vec<Pair>, Vec<usize>, Vec<usize>) {
    let nearest = |from: &SolveResult, i: usize, to: &SolveResult, to_indices: &[usize]| -> Option<(usize, f64)> {
        let a = key(from, i)?;
        to_indices
            .iter()
            .copied()
            .filter_map(|j| key(to, j).map(|b| (j, distance(a, b))))
            .min_by(|x, y| x.1.total_cmp(&y.1))
    };
    let mut pairs = vec![];
    for &i in coarse_indices {
        if let Some((j, d)) = nearest(coarse, i, fine, fine_indices) {
            if nearest(fine, j, coarse, coarse_indices).is_some_and(|(back, _)| back == i) {
                pairs.push((i, j, d));
            }
        }
    }
    let lone_coarse = coarse_indices.iter().copied().filter(|i| !pairs.iter().any(|p| p.0 == *i)).collect();
    let lone_fine = fine_indices.iter().copied().filter(|j| !pairs.iter().any(|p| p.1 == *j)).collect();
    (pairs, lone_coarse, lone_fine)
}

/// The pairs of mutual nearest neighbours, and the solutions of each mesh left without a partner.
pub(super) fn pair_nearest(coarse: &SolveResult, fine: &SolveResult) -> (Vec<Pair>, Vec<usize>, Vec<usize>) {
    let ci: Vec<usize> = (0..coarse.solutions.len()).collect();
    let fi: Vec<usize> = (0..fine.solutions.len()).collect();
    pair_nearest_in(coarse, &ci, fine, &fi)
}

pub(super) fn wildcard_match(text: &str, pat: &str) -> bool {
    if !pat.contains('*') {
        return text == pat;
    }
    let parts: Vec<&str> = pat.split('*').collect();
    let mut rest = text;
    for (idx, part) in parts.iter().enumerate() {
        if idx == 0 {
            let Some(after) = rest.strip_prefix(part) else { return false };
            rest = after;
        } else if idx == parts.len() - 1 {
            return rest.ends_with(part);
        } else {
            let Some(pos) = rest.find(part) else { return false };
            rest = &rest[pos + part.len()..];
        }
    }
    true
}

pub(super) fn quantity_matches(row_name: &str, filter: &str) -> bool {
    let f = filter.trim();
    wildcard_match(row_name, f) || row_name.strip_prefix("scalar ").is_some_and(|raw| wildcard_match(raw, f))
}

pub(super) type PairedModes = (Vec<Pair>, Vec<usize>, Vec<usize>);

pub(super) fn pair_modes(
    coarse_r: &SolveResult,
    fine: &SolveResult,
    matching: &Matching,
    coarse_label: &str,
    fine_label: &str,
) -> Result<PairedModes, Error> {
    match matching {
        Matching::Track(filter) => {
            filter.validate()?;
            let coarse_cands = filter.candidates(coarse_r, coarse_label)?;
            let fine_cands = filter.candidates(fine, fine_label)?;
            if let Some(f) = filter.target {
                let i = coarse_cands
                    .iter()
                    .copied()
                    .filter_map(|i| key(coarse_r, i).map(|k| (i, (k[0] - f).abs())))
                    .min_by(|x, y| x.1.total_cmp(&y.1))
                    .map(|(i, _)| i)
                    .ok_or_else(|| Error::invalid("the result has no eigenvalue or value to track"))?;
                let a = key(coarse_r, i).expect("chosen by its key");
                let (j, d) = fine_cands
                    .iter()
                    .copied()
                    .filter_map(|j| key(fine, j).map(|b| (j, distance(a, b))))
                    .min_by(|x, y| x.1.total_cmp(&y.1))
                    .ok_or_else(|| Error::invalid("the refined result has no eigenvalue or value to track"))?;
                Ok((vec![(i, j, d)], vec![], vec![]))
            } else {
                Ok(pair_nearest_in(coarse_r, &coarse_cands, fine, &fine_cands))
            }
        }
        Matching::Nearest => Ok(pair_nearest(coarse_r, fine)),
        Matching::Index => unreachable!("Index does not pair modes"),
    }
}

pub(super) fn skip_scalar_reason(name: &str) -> Option<&'static str> {
    if name.starts_with("scalar QNM residual ") || name.starts_with("scalar manley_rowe_") {
        return Some("residual diagnostic scalar (target 0), not a physical observable: not counted");
    }
    match name {
        "scalar max |E| (V/m)" | "scalar max |B| (T)" | "scalar max |J| (A/m^2)" => {
            Some("pointwise field peak at conductor edges/corners is singular under refinement: not counted")
        }
        "scalar V min (V)" | "scalar V max (V)" | "scalar min phi (V)" | "scalar max phi (V)" => {
            Some("potential extremum reflects discrete undershoot/round-off rather than a bulk observable: not counted")
        }
        "scalar hdm_solves"
        | "scalar symbolic_count"
        | "scalar rom_dim"
        | "scalar max_prom_residual"
        | "scalar rom_sweep_seconds"
        | "scalar maxwell_raw_asymmetry_rel"
        | "scalar equipartition_error"
        | "scalar static_dc_modes"
        | "scalar converged_modes"
        | "scalar nullspace_filtered"
        | "scalar toar_degree"
        | "scalar toar_basis_rank"
        | "scalar n_rwg_dofs"
        | "scalar n_charge_dofs"
        | "scalar n_pole_dofs"
        | "scalar n_steps"
        | "scalar newton_iterations"
        | "scalar factorizations"
        | "scalar symbolic_analyses"
        | "scalar dt_min (s)"
        | "scalar dt_max (s)"
        | "scalar lts_tiers"
        | "scalar lts_work_speedup"
        | "scalar fdtd_steps"
        | "scalar dt (s)"
        | "scalar unstable_modes"
        | "scalar buckled_modes"
        | "scalar window_mode_count"
        | "scalar physical_reference_window_count"
        | "scalar physical_reference_padded_window_count"
        | "scalar window_mode_count_est" => Some("solver telemetry scalar, not a physical observable: not counted"),
        _ => None,
    }
}

pub(super) fn is_unit_fraction_name(name: &str) -> bool {
    name.strip_prefix("scalar ").and_then(|rest| mode_scalar(rest, usize::MAX)).is_some_and(|(head, _, _)| {
        let h = head.trim();
        h.ends_with("share") || h.starts_with("share in ") || h == "layer fraction"
    })
}
