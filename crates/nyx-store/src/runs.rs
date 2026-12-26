// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Run records: one append-only line per run in `runs.jsonl`, the digest derived from them, and the small filter language of the runs table.
//!
//! A run is one Compute. Appending is one `write` of one line on a file opened for append, so a window and a detached worker can both
//! add runs without a lock, and a crash can only lose a half-written last line (which readers skip and count). Star, tag and note edits are
//! further lines `{"id":..,"patch":{..}}`, folded into the record when read; nothing is ever rewritten.

use crate::model::{Digest, Range};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};
use std::io::Write;
use std::path::Path;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum RunStatus {
    #[default]
    Ok,
    Failed,
    Cancelled,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Artifact {
    pub kind: String,
    /// relative to the experiment folder
    pub path: String,
    #[serde(default)]
    pub bytes: u64,
}

/// Compile-time build and lockfile provenance for a run (`store_run` `1.1`).
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct BuildProvenance {
    #[serde(default)]
    pub nyx_version: String,
    #[serde(default)]
    pub git_commit: String,
    #[serde(default)]
    pub git_dirty: bool,
    #[serde(default)]
    pub rustc_version: String,
    #[serde(default)]
    pub target_triple: String,
    #[serde(default)]
    pub profile: String,
    #[serde(default)]
    pub cargo_lock_blake3: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub wot_rev: Option<String>,
}

/// Execution environment provenance for a run (`store_run` `1.1`).
/// `created_utc` belongs strictly in `RunRecord` and never in deterministic HDF5 outputs.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct RuntimeProvenance {
    #[serde(default)]
    pub os: String,
    #[serde(default)]
    pub cpu_arch: String,
    #[serde(default)]
    pub nyx_threads: usize,
    #[serde(default)]
    pub nyx_factor_threads: usize,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub determinism_mode: String,
    #[serde(default)]
    pub created_utc: String,
}

/// Compact summary of solver diagnostics and warnings across a run's solved physics (`store_run` `1.1`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RunDiagnosticsSummary {
    #[serde(default)]
    pub results_with_diagnostics: usize,
    #[serde(default)]
    pub all_converged: bool,
    #[serde(default)]
    pub info_count: usize,
    #[serde(default)]
    pub warning_count: usize,
    #[serde(default)]
    pub error_count: usize,
    /// `"none"`, `"info"`, `"warning"`, or `"error"`
    #[serde(default)]
    pub worst_severity: String,
    #[serde(default)]
    pub max_algebraic_residual: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_rcond_estimate: Option<f64>,
    #[serde(default)]
    pub cholesky_fallbacks: usize,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warning_codes: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<String>,
}

/// What a mesh-convergence check said about the problem a run solved (ADR 91, productivity plan P6). Plain data: the store knows nothing of a project.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Convergence {
    /// the ratio of the finer element size to the run's own
    pub factor: f64,
    /// the largest relative difference accepted
    pub tolerance: f64,
    /// what was compared and how the solutions were matched, in words ("every eigenvalue, value and numeric scalar (4), solutions matched by index")
    pub observable: String,
    /// every compared quantity was within the tolerance
    pub passed: bool,
    /// the largest relative difference found
    #[serde(default)]
    pub worst_relative: f64,
    /// number of mesh levels compared (`2` or `3`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub grids: Option<usize>,
    /// effective grid refinement ratio `r_eff`
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub r_eff: Option<f64>,
    /// 3-grid fine-grid Roache GCI estimate (`gci_21`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gci_fine: Option<f64>,
    /// observed convergence order `p_obs`
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gci_p_obs: Option<f64>,
    /// 3-grid GCI regime (`"monotonic"`, `"oscillatory"`, `"non_convergent"`, `"low_refinement_ratio"`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gci_regime: Option<String>,
    /// validation tier (`"bound_certified"`, `"gci_verified"`, `"two_grid_checked"`, `"exploratory"`, `"non_convergent"`, ...)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tier: Option<String>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct RunRecord {
    pub id: String,
    pub t: String,
    pub sec: f64,
    pub status: RunStatus,
    /// hash of the frozen spec this run solved
    pub spec: String,
    pub femcore: String,
    /// version of the workflow's set-up this run was made on
    #[serde(default)]
    pub version: u32,
    pub params: BTreeMap<String, f64>,
    pub metrics: BTreeMap<String, f64>,
    #[serde(default)]
    pub tags: Vec<String>,
    #[serde(default)]
    pub star: bool,
    #[serde(default)]
    pub note: String,
    #[serde(default)]
    pub artifacts: Vec<Artifact>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error: Option<String>,
    /// the convergence check of the problem this run solved, when one was made (optional: runs written before it existed load without it)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub convergence: Option<Convergence>,
    /// how the run's eigensolves were started when a sweep asked for warm starts (productivity plan P5b): which point's modes, how many
    /// restarts, and that the result is not confirmed until it is solved cold (optional: other runs carry none)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reuse: Option<serde_json::Value>,
    /// compile-time build and lockfile provenance (`store_run` `1.1`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub build: Option<BuildProvenance>,
    /// execution environment provenance (`store_run` `1.1`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub runtime: Option<RuntimeProvenance>,
    /// compact solver diagnostics and warning summary across the run (`store_run` `1.1`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diagnostics: Option<RunDiagnosticsSummary>,
    /// BLAKE3 digests of resolved materials used by the project (`store_run` `1.1`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub material_hashes: Option<BTreeMap<String, String>>,
    /// physics code(s) solved by this run (optional: older runs load without it)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub physics: Option<String>,
    /// study kind(s) solved by this run (optional: older runs load without it)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub study: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh_hash: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh_cells: Option<u64>,
    /// experiment id within the workflow (`runs.jsonl` is workflow-wide in v2)
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub exp: String,
    /// content-addressed provenance script path relative to the workflow root (`specs/script-<b3>.nys`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub script: Option<String>,
    /// text-valued scalars retained on disk even when `store_fields = "none"`
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub scalar_texts: BTreeMap<String, String>,
    /// convergence / error-budget tier summary (e.g. `"exploratory"`, `"mesh_checked"`, `"gci_verified"`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error_budget_tier: Option<String>,
}

#[derive(Clone, Debug, Default, Serialize, Deserialize)]
pub struct RunPatch {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub star: Option<bool>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tags: Option<Vec<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub convergence: Option<Convergence>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub artifacts: Option<Vec<Artifact>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error_budget_tier: Option<String>,
}

#[derive(Serialize, Deserialize)]
struct PatchLine {
    id: String,
    patch: RunPatch,
}

fn append_line(path: &Path, line: &str) -> Result<(), String> {
    if let Some(dir) = path.parent() {
        if !dir.as_os_str().is_empty() {
            crate::util::create_private_dir_all(dir).map_err(|e| crate::util::io_err(dir, e))?;
        }
    }
    let mut f = crate::util::open_private_append(path).map_err(|e| crate::util::io_err(path, e))?;
    // one write call, newline included: concurrent appenders cannot interleave inside a line
    f.write_all(format!("{line}\n").as_bytes())
        .map_err(|e| crate::util::io_err(path, e))
}

pub fn append(path: &Path, r: &RunRecord) -> Result<(), String> {
    append_line(path, &serde_json::to_string(r).map_err(|e| e.to_string())?)
}

pub fn append_patch(path: &Path, id: &str, patch: RunPatch) -> Result<(), String> {
    append_line(
        path,
        &serde_json::to_string(&PatchLine {
            id: id.into(),
            patch,
        })
        .map_err(|e| e.to_string())?,
    )
}

/// The runs in file order with patches applied, and the number of lines that could not be read (a torn last line, say).
pub fn read(path: &Path) -> (Vec<RunRecord>, usize) {
    let Ok(text) = std::fs::read_to_string(path) else {
        return (vec![], 0);
    };
    parse(&text)
}

fn apply_patch(r: &mut RunRecord, patch: RunPatch) {
    if let Some(s) = patch.star {
        r.star = s;
    }
    if let Some(t) = patch.tags {
        r.tags = t;
    }
    if let Some(n) = patch.note {
        r.note = n;
    }
    if let Some(c) = patch.convergence {
        r.convergence = Some(c);
    }
    if let Some(a) = patch.artifacts {
        r.artifacts = a;
    }
}

pub fn parse(text: &str) -> (Vec<RunRecord>, usize) {
    let mut runs: Vec<RunRecord> = vec![];
    let mut idx_by_id: HashMap<String, usize> = HashMap::new();
    let mut bad = 0;
    for line in text.lines().filter(|l| !l.trim().is_empty()) {
        if let Ok(p) = serde_json::from_str::<PatchLine>(line) {
            if let Some(&idx) = idx_by_id.get(&p.id) {
                apply_patch(&mut runs[idx], p.patch);
            }
        } else if let Ok(r) = serde_json::from_str::<RunRecord>(line) {
            let idx = runs.len();
            idx_by_id.entry(r.id.clone()).or_insert(idx);
            runs.push(r);
        } else {
            bad += 1;
        }
    }
    (runs, bad)
}

/// Counts and ranges of `runs` (failed and cancelled runs count but add no ranges).
pub fn digest(runs: &[RunRecord]) -> Digest {
    let mut d = Digest::default();
    let mut ps: BTreeMap<String, Option<Range>> = BTreeMap::new();
    let mut ms: BTreeMap<String, Option<Range>> = BTreeMap::new();
    for r in runs {
        d.count += 1;
        match r.status {
            RunStatus::Ok => d.ok += 1,
            _ => d.failed += 1,
        }
        if d.last.as_deref().is_none_or(|l| r.t.as_str() > l) {
            d.last = Some(r.t.clone());
        }
        if r.star {
            d.starred.push(r.id.clone());
        }
        if r.status != RunStatus::Ok {
            continue;
        }
        for (k, v) in &r.params {
            Range::add(ps.entry(k.clone()).or_default(), *v);
        }
        for (k, v) in &r.metrics {
            Range::add(ms.entry(k.clone()).or_default(), *v);
        }
    }
    d.params = ps
        .into_iter()
        .filter_map(|(k, v)| v.map(|v| (k, v)))
        .collect();
    d.metrics = ms
        .into_iter()
        .filter_map(|(k, v)| v.map(|v| (k, v)))
        .collect();
    d
}

/// The next run id for `runs`: `r0007_7hb` (number, then three characters of entropy so two writers cannot collide).
pub fn next_id(runs: &[RunRecord]) -> String {
    let n = runs
        .iter()
        .filter_map(|r| {
            r.id.strip_prefix('r')
                .and_then(|s| s.split('_').next())
                .and_then(|s| s.parse::<u32>().ok())
        })
        .max()
        .unwrap_or(0)
        + 1;
    format!("r{n:04}_{}", crate::util::run_suffix())
}

// ------------------------------------------------------------------------------------------------------ the filter language

/// A number with an optional unit suffix, in SI: `450 nm`, `1.55um`, `193 THz`, `2e-7`, `1,5 mm`, `1.5e2 nm`.
pub fn parse_quantity(s: &str) -> Option<f64> {
    let s = s.trim();
    let split = s
        .char_indices()
        .find(|(i, c)| {
            c.is_alphabetic()
                && !(matches!(c, 'e' | 'E')
                    && s[i + 1..].starts_with(|n: char| n.is_ascii_digit() || n == '-' || n == '+'))
        })
        .map(|(i, _)| i)
        .unwrap_or(s.len());
    let (n, unit) = s.split_at(split);
    let normalized = n.trim().replace(',', ".");
    let v: f64 = normalized.parse().ok()?;
    let (mul, div) = match unit.trim() {
        "" | "m" | "Hz" | "s" | "Pa" => (1.0, 1.0),
        "cm" => (1.0, 1e2),
        "mm" => (1.0, 1e3),
        "um" | "\u{00B5}m" | "\u{03BC}m" => (1.0, 1e6),
        "nm" => (1.0, 1e9),
        "pm" => (1.0, 1e12),
        "fm" => (1.0, 1e15),
        "kHz" | "kPa" => (1e3, 1.0),
        "MHz" | "MPa" => (1e6, 1.0),
        "GHz" | "GPa" => (1e9, 1.0),
        "THz" => (1e12, 1.0),
        "ms" => (1.0, 1e3),
        "us" | "\u{00B5}s" | "\u{03BC}s" => (1.0, 1e6),
        "ns" => (1.0, 1e9),
        "ps" => (1.0, 1e12),
        "fs" => (1.0, 1e15),
        _ => return None,
    };
    Some(v * mul / div)
}

#[derive(Clone, Debug, PartialEq)]
enum Cmp {
    Gt(f64),
    Ge(f64),
    Lt(f64),
    Le(f64),
    Eq(f64),
    Ne(f64),
    Between(f64, f64),
    Is(String),
}

#[derive(Clone, Debug, PartialEq)]
struct Clause {
    field: String,
    cmp: Cmp,
}

/// A parsed filter such as `params.w between 450 nm and 550 nm and metrics.neff_re > 2.4 and star`.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Filter {
    clauses: Vec<Clause>,
}

impl Filter {
    /// Fields: `params.NAME`, `metrics.NAME`, `version`, `sec`; `status = ok|failed|cancelled`, `tag = NAME`, `star` and `note` alone.
    pub fn parse(text: &str) -> Result<Filter, String> {
        let toks: Vec<&str> = text.split_whitespace().collect();
        let mut clauses = vec![];
        let mut i = 0;
        // a value is one token, or two when the second is a unit
        let value = |i: &mut usize| -> Result<f64, String> {
            let t = toks.get(*i).ok_or("a value is missing at the end")?;
            *i += 1;
            if t.replace(',', ".").parse::<f64>().is_err() {
                return parse_quantity(t).ok_or_else(|| format!("'{t}' is not a number"));
            }
            // a plain number: a unit may follow as the next word
            match toks.get(*i).filter(|u| {
                parse_quantity(&format!("1{u}")).is_some() && **u != "and" && **u != "between"
            }) {
                Some(u) => {
                    *i += 1;
                    parse_quantity(&format!("{t} {u}"))
                        .ok_or_else(|| format!("'{t} {u}' is not a quantity"))
                }
                None => t
                    .replace(',', ".")
                    .parse::<f64>()
                    .map_err(|_| format!("'{t}' is not a number")),
            }
        };
        while i < toks.len() {
            let field = toks[i].to_string();
            i += 1;
            if matches!(field.as_str(), "star" | "starred") {
                clauses.push(Clause {
                    field: "star".into(),
                    cmp: Cmp::Is("true".into()),
                });
            } else {
                let op = *toks
                    .get(i)
                    .ok_or_else(|| format!("'{field}' needs a comparison such as > 2.4"))?;
                i += 1;
                let cmp = match op {
                    ">" => Cmp::Gt(value(&mut i)?),
                    ">=" => Cmp::Ge(value(&mut i)?),
                    "<" => Cmp::Lt(value(&mut i)?),
                    "<=" => Cmp::Le(value(&mut i)?),
                    "!=" => Cmp::Ne(value(&mut i)?),
                    "=" | "==" => {
                        if matches!(field.as_str(), "status" | "tag" | "note") {
                            let w = toks.get(i).ok_or("a word is missing at the end")?;
                            i += 1;
                            Cmp::Is(w.to_string())
                        } else {
                            Cmp::Eq(value(&mut i)?)
                        }
                    }
                    "between" => {
                        let a = value(&mut i)?;
                        if toks.get(i) != Some(&"and") {
                            return Err("'between' needs 'A and B'".into());
                        }
                        i += 1;
                        Cmp::Between(a, value(&mut i)?)
                    }
                    o => {
                        return Err(format!(
                            "'{o}' is not a comparison (use > >= < <= = != between)"
                        ))
                    }
                };
                clauses.push(Clause { field, cmp });
            }
            match toks.get(i) {
                None => {}
                Some(&"and") => i += 1,
                Some(t) => return Err(format!("expected 'and' but found '{t}'")),
            }
        }
        Ok(Filter { clauses })
    }

    pub fn is_empty(&self) -> bool {
        self.clauses.is_empty()
    }

    pub fn matches(&self, r: &RunRecord) -> bool {
        self.clauses.iter().all(|c| {
            let num = if let Some(k) = c.field.strip_prefix("params.") {
                r.params.get(k).copied()
            } else if let Some(k) = c.field.strip_prefix("metrics.") {
                r.metrics.get(k).copied()
            } else if c.field == "version" {
                Some(r.version as f64)
            } else if c.field == "sec" {
                Some(r.sec)
            } else {
                None
            };
            match (&c.cmp, num) {
                (Cmp::Is(w), _) => match c.field.as_str() {
                    "status" => format!("{:?}", r.status).eq_ignore_ascii_case(w),
                    "tag" => r.tags.iter().any(|t| t.eq_ignore_ascii_case(w)),
                    "note" => r.note.to_lowercase().contains(&w.to_lowercase()),
                    "star" => r.star,
                    _ => false,
                },
                (_, None) => false,
                (Cmp::Gt(x), Some(v)) => v > *x,
                (Cmp::Ge(x), Some(v)) => v >= *x,
                (Cmp::Lt(x), Some(v)) => v < *x,
                (Cmp::Le(x), Some(v)) => v <= *x,
                (Cmp::Eq(x), Some(v)) => (v - x).abs() <= 1e-9 * x.abs().max(1e-300) + 1e-300,
                (Cmp::Ne(x), Some(v)) => (v - x).abs() > 1e-9 * x.abs().max(1e-300) + 1e-300,
                (Cmp::Between(a, b), Some(v)) => v >= a.min(*b) && v <= a.max(*b),
            }
        })
    }
}

/// CSV of runs: id, time, status, version, then every parameter and metric column (the union, sorted).
pub fn to_csv(runs: &[&RunRecord]) -> String {
    let mut pk: Vec<&String> = runs.iter().flat_map(|r| r.params.keys()).collect();
    pk.sort();
    pk.dedup();
    let mut mk: Vec<&String> = runs.iter().flat_map(|r| r.metrics.keys()).collect();
    mk.sort();
    mk.dedup();
    let mut s = String::from("run,time,status,version,star,seconds");
    for k in &pk {
        s += &format!(",params.{k}");
    }
    for k in &mk {
        s += &format!(",metrics.{k}");
    }
    s += "\n";
    for r in runs {
        s += &format!(
            "{},{},{:?},{},{},{}",
            r.id, r.t, r.status, r.version, r.star, r.sec
        );
        for k in &pk {
            s += &format!(
                ",{}",
                r.params
                    .get(*k)
                    .map(|v| format!("{v:e}"))
                    .unwrap_or_default()
            );
        }
        for k in &mk {
            s += &format!(
                ",{}",
                r.metrics
                    .get(*k)
                    .map(|v| format!("{v:e}"))
                    .unwrap_or_default()
            );
        }
        s += "\n";
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    fn run(id: &str, w: f64, neff: f64) -> RunRecord {
        RunRecord {
            id: id.into(),
            t: "2026-11-01T00:00:00Z".into(),
            sec: 0.1,
            params: [("w".to_string(), w)].into(),
            metrics: [("neff_re".to_string(), neff)].into(),
            ..Default::default()
        }
    }

    #[test]
    fn quantities_with_units() {
        assert_eq!(parse_quantity("450 nm"), Some(450e-9));
        assert_eq!(parse_quantity("1.55um"), Some(1.55e-6));
        assert_eq!(parse_quantity("2e-7"), Some(2e-7));
        assert_eq!(parse_quantity("1.5e3Hz"), Some(1500.0));
        assert_eq!(parse_quantity("193 THz"), Some(193e12));
        assert_eq!(parse_quantity("2.5 cm"), Some(2.5e-2));
        assert_eq!(parse_quantity("10 fm"), Some(10e-15));
        assert_eq!(parse_quantity("5 ps"), Some(5e-12));
        assert_eq!(parse_quantity("120 fs"), Some(120e-15));
        assert_eq!(parse_quantity("100 Pa"), Some(100.0));
        assert_eq!(parse_quantity("25 kPa"), Some(25e3));
        assert_eq!(parse_quantity("3.2 MPa"), Some(3.2e6));
        assert_eq!(parse_quantity("169 GPa"), Some(169e9));
        assert_eq!(parse_quantity("1.5 \u{00B5}m"), Some(1.5e-6));
        assert_eq!(parse_quantity("1.5 \u{03BC}m"), Some(1.5e-6));
        assert_eq!(parse_quantity("4 \u{00B5}s"), Some(4e-6));
        assert_eq!(parse_quantity("4 \u{03BC}s"), Some(4e-6));
        assert_eq!(parse_quantity("1,5 mm"), Some(1.5e-3));
        assert_eq!(parse_quantity("1.5e2 nm"), Some(150e-9));
        assert_eq!(parse_quantity("1,5e2 nm"), Some(150e-9));
        assert_eq!(parse_quantity("3 bananas"), None);
    }

    #[test]
    fn the_filter_language_selects_runs() {
        let rs = [
            run("r1", 4.5e-7, 2.38),
            run("r2", 5.0e-7, 2.41),
            run("r3", 5.5e-7, 2.45),
            run("r4", 6.0e-7, 2.5),
        ];
        let pick = |q: &str| -> Vec<String> {
            let f = Filter::parse(q).unwrap();
            rs.iter()
                .filter(|r| f.matches(r))
                .map(|r| r.id.clone())
                .collect()
        };
        assert_eq!(
            pick("params.w between 450 nm and 550 nm and metrics.neff_re > 2.4"),
            ["r2", "r3"]
        );
        assert_eq!(
            pick("params.w between 4.5e-7 and 5.5e-7"),
            ["r1", "r2", "r3"]
        );
        assert_eq!(pick("metrics.neff_re >= 2.5"), ["r4"]);
        assert_eq!(pick("params.w < 500 nm"), ["r1"]);
        assert_eq!(pick("").len(), 4);
        assert!(pick("params.nothing > 1").is_empty());
        assert!(Filter::parse("params.w ?? 3").is_err());
        assert!(Filter::parse("params.w between 1").is_err());
        assert!(Filter::parse("params.w >").is_err());
    }

    #[test]
    fn append_only_lines_patches_and_a_torn_last_line() {
        let dir = std::env::temp_dir().join(format!("nyx-store-runs-{}", crate::util::short_id()));
        let path = dir.join("runs.jsonl");
        let mut a = run("r0001_abc", 5e-7, 2.4);
        a.version = 3;
        append(&path, &a).unwrap();
        append(&path, &run("r0002_def", 5.1e-7, 2.41)).unwrap();
        append_patch(
            &path,
            "r0001_abc",
            RunPatch {
                star: Some(true),
                tags: Some(vec!["good".into()]),
                note: Some("keep".into()),
                ..Default::default()
            },
        )
        .unwrap();
        // a crash in the middle of a line
        std::fs::OpenOptions::new()
            .append(true)
            .open(&path)
            .unwrap()
            .write_all(b"{\"id\":\"r0003_x\",\"t\":\"20")
            .unwrap();
        let (runs, bad) = read(&path);
        assert_eq!(runs.len(), 2);
        assert_eq!(bad, 1);
        assert!(
            runs[0].star && runs[0].tags == ["good"] && runs[0].note == "keep" && !runs[1].star
        );
        assert_eq!(next_id(&runs).split('_').next(), Some("r0003"));
        let d = digest(&runs);
        assert_eq!((d.count, d.ok, d.failed), (2, 2, 0));
        assert_eq!(d.starred, ["r0001_abc"]);
        assert_eq!(d.params["w"].n, 2);
        assert!((d.metrics["neff_re"].max - 2.41).abs() < 1e-12);
        assert!(to_csv(&runs.iter().collect::<Vec<_>>())
            .starts_with("run,time,status,version,star,seconds,params.w,metrics.neff_re\n"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_convergence_verdict_is_a_patch_and_old_lines_load_without_it() {
        let dir = std::env::temp_dir().join(format!("nyx-store-conv-{}", crate::util::short_id()));
        let path = dir.join("runs.jsonl");
        append(&path, &run("r0001_a", 5e-7, 2.4)).unwrap();
        append(&path, &run("r0002_b", 5e-7, 2.4)).unwrap();
        let c = Convergence {
            factor: 0.6,
            tolerance: 1e-3,
            observable: "eigenvalues, matched by index".into(),
            passed: true,
            worst_relative: 2.5e-4,
            ..Default::default()
        };
        append_patch(
            &path,
            "r0001_a",
            RunPatch {
                convergence: Some(c.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        // a later check of the same problem replaces the earlier verdict; a star patch afterwards leaves it alone
        let failed = Convergence {
            passed: false,
            worst_relative: 0.02,
            ..c.clone()
        };
        append_patch(
            &path,
            "r0001_a",
            RunPatch {
                convergence: Some(failed.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        append_patch(
            &path,
            "r0001_a",
            RunPatch {
                star: Some(true),
                ..Default::default()
            },
        )
        .unwrap();
        let (runs, bad) = read(&path);
        assert_eq!(bad, 0);
        assert_eq!(runs[0].convergence, Some(failed));
        assert!(runs[0].star);
        assert_eq!(runs[1].convergence, None);
        // a record without a verdict does not write the key, so every earlier line and exemplar is unchanged
        assert!(!serde_json::to_string(&runs[1])
            .unwrap()
            .contains("convergence"));
        let old = r#"{"id":"r1","t":"2026-10-31T00:00:00Z","sec":1.0,"status":"ok","spec":"b3:1","femcore":"0.1.0","params":{},"metrics":{}}"#;
        let parsed_old = &parse(old).0[0];
        assert!(parsed_old.convergence.is_none());
        assert!(
            parsed_old.build.is_none()
                && parsed_old.runtime.is_none()
                && parsed_old.diagnostics.is_none()
                && parsed_old.material_hashes.is_none()
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn v1_1_provenance_round_trips_and_omits_unset_fields() {
        let mut rec = run("r0009_prov", 5e-7, 2.4);
        rec.build = Some(BuildProvenance {
            nyx_version: "0.1.0".into(),
            git_commit: "deadbeef1234".into(),
            git_dirty: false,
            rustc_version: "rustc 1.99.1".into(),
            target_triple: "x86_64-unknown-linux-gnu".into(),
            profile: "release".into(),
            cargo_lock_blake3: "b3:0123".into(),
            wot_rev: None,
        });
        rec.runtime = Some(RuntimeProvenance {
            os: "linux".into(),
            cpu_arch: "x86_64".into(),
            nyx_threads: 4,
            nyx_factor_threads: 4,
            determinism_mode: "same_threads".into(),
            created_utc: "2026-11-26T00:00:00Z".into(),
        });
        rec.diagnostics = Some(RunDiagnosticsSummary {
            results_with_diagnostics: 1,
            all_converged: true,
            info_count: 0,
            warning_count: 1,
            error_count: 0,
            worst_severity: "warning".into(),
            max_algebraic_residual: 1.5e-14,
            min_rcond_estimate: Some(1.0e-5),
            cholesky_fallbacks: 0,
            warning_codes: vec!["material_approximate".into()],
            warnings: vec!["dfs: [material_approximate] approx".into()],
        });
        rec.material_hashes = Some([("silicon".into(), "b3:abcd".into())].into());
        let line = serde_json::to_string(&rec).unwrap();
        assert!(
            !line.contains("\"wot_rev\""),
            "unset wot_rev must be omitted from JSON"
        );
        let (parsed, bad) = parse(&line);
        assert_eq!(bad, 0);
        assert_eq!(parsed[0], rec);

        let mut rec_wot = rec.clone();
        rec_wot.build.as_mut().unwrap().wot_rev = Some("main@42".into());
        let line_wot = serde_json::to_string(&rec_wot).unwrap();
        assert!(line_wot.contains("\"wot_rev\":\"main@42\""));
        let (parsed_wot, bad_wot) = parse(&line_wot);
        assert_eq!(bad_wot, 0);
        assert_eq!(parsed_wot[0], rec_wot);
    }

    #[test]
    fn parse_indexed_patches_handle_many_runs_preserving_last_patch() {
        let count: usize = if cfg!(miri) { 20 } else { 200 };
        let mid: usize = if cfg!(miri) { 7 } else { 77 };
        let last: usize = count - 1;
        let mut buf = String::new();
        for i in 0..count {
            let r = run(&format!("r{i:04}"), (i as f64) * 1e-9, 1.0 + i as f64);
            buf.push_str(&serde_json::to_string(&r).unwrap());
            buf.push('\n');
        }
        for i in [0, mid, last] {
            let patch = PatchLine {
                id: format!("r{i:04}"),
                patch: RunPatch {
                    star: Some(true),
                    note: Some(format!("note-{i}")),
                    ..Default::default()
                },
            };
            buf.push_str(&serde_json::to_string(&patch).unwrap());
            buf.push('\n');
        }
        let (runs, bad) = parse(&buf);
        assert_eq!(bad, 0);
        assert_eq!(runs.len(), count);
        assert!(runs[0].star && runs[0].note == "note-0");
        assert!(runs[mid].star && runs[mid].note == format!("note-{mid}"));
        assert!(runs[last].star && runs[last].note == format!("note-{last}"));
        assert!(!runs[10].star);
    }

    #[test]
    fn patch_artifacts_and_mesh_provenance_round_trip() {
        let dir =
            std::env::temp_dir().join(format!("nyx-store-artifacts-{}", crate::util::short_id()));
        let path = dir.join("runs.jsonl");
        let mut rec = run("r0001_art", 5e-7, 2.4);
        rec.exp = "e1".into();
        rec.script = Some("specs/script-0000.nys".into());
        rec.scalar_texts.insert("mode".into(), "TE0".into());
        rec.error_budget_tier = Some("exploratory".into());
        rec.artifacts = vec![Artifact {
            kind: "log".into(),
            path: "blobs/r0001_art.log".into(),
            bytes: 42,
        }];
        rec.mesh_hash = Some("b3:deadbeef".into());
        rec.mesh_cells = Some(12345);
        append(&path, &rec).unwrap();

        let new_artifacts = vec![
            Artifact {
                kind: "log".into(),
                path: "blobs/r0001_art.log".into(),
                bytes: 42,
            },
            Artifact {
                kind: "fields".into(),
                path: "blobs/r0001_art.h5".into(),
                bytes: 4096,
            },
        ];
        append_patch(
            &path,
            "r0001_art",
            RunPatch {
                artifacts: Some(new_artifacts.clone()),
                ..Default::default()
            },
        )
        .unwrap();
        append_patch(
            &path,
            "r0001_art",
            RunPatch {
                note: Some("with fields".into()),
                ..Default::default()
            },
        )
        .unwrap();

        let (runs, bad) = read(&path);
        assert_eq!(bad, 0);
        assert_eq!(runs.len(), 1);
        assert_eq!(runs[0].artifacts, new_artifacts);
        assert_eq!(runs[0].note, "with fields");
        assert_eq!(runs[0].mesh_hash.as_deref(), Some("b3:deadbeef"));
        assert_eq!(runs[0].mesh_cells, Some(12345));
        assert_eq!(runs[0].exp, "e1");
        assert_eq!(runs[0].script.as_deref(), Some("specs/script-0000.nys"));
        assert_eq!(
            runs[0].scalar_texts.get("mode").map(String::as_str),
            Some("TE0")
        );
        assert_eq!(runs[0].error_budget_tier.as_deref(), Some("exploratory"));

        let plain_json = serde_json::to_string(&run("r0002_plain", 5e-7, 2.4)).unwrap();
        assert!(!plain_json.contains("mesh_hash") && !plain_json.contains("mesh_cells"));

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn parse_large_trace_with_patches_is_linear_and_preserves_order() {
        use std::fmt::Write;
        let (n, tail) = if cfg!(miri) {
            (64usize, 16usize)
        } else {
            (10_000usize, 2000usize)
        };
        let mut buf = String::with_capacity(n * 256);
        for i in 0..n {
            let mut r = run(&format!("r{i:05}"), 5e-7, 2.4);
            r.note = format!("init-{i}");
            writeln!(buf, "{}", serde_json::to_string(&r).unwrap()).unwrap();
        }
        // Append duplicate id to ensure patch continues targeting the first entry like linear .find()
        let mut dup = run("r00000", 5e-7, 2.4);
        dup.note = "duplicate-first-kept".into();
        writeln!(buf, "{}", serde_json::to_string(&dup).unwrap()).unwrap();

        // Worst-case reverse-order patches for the tail entries and an unmapped orphan patch + bad line
        for i in (n - tail..n).rev() {
            let p = PatchLine {
                id: format!("r{i:05}"),
                patch: RunPatch {
                    note: Some(format!("patched-{i}")),
                    ..Default::default()
                },
            };
            writeln!(buf, "{}", serde_json::to_string(&p).unwrap()).unwrap();
        }
        let first_patch = PatchLine {
            id: "r00000".into(),
            patch: RunPatch {
                note: Some("patched-first".into()),
                ..Default::default()
            },
        };
        writeln!(buf, "{}", serde_json::to_string(&first_patch).unwrap()).unwrap();
        writeln!(buf, "not-valid-json").unwrap();

        let (parsed, bad) = parse(&buf);
        assert_eq!(bad, 1);
        assert_eq!(parsed.len(), n + 1);
        assert_eq!(parsed[0].id, "r00000");
        assert_eq!(parsed[0].note, "patched-first");
        assert_eq!(parsed[n].id, "r00000");
        assert_eq!(parsed[n].note, "duplicate-first-kept");
        assert_eq!(parsed[n - 1].id, format!("r{:05}", n - 1));
        assert_eq!(parsed[n - 1].note, format!("patched-{}", n - 1));
    }
}
