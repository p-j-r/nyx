// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! What a solve returns: plain, serialisable data (flat arrays), so a result can be stored, sent to another process or compared with a
//! golden file. It does not carry an analysis: analyses are functions of a result (`nyx-analysis`).

use serde::{Deserialize, Serialize};

/// A field with one or more components, one value per dof (P1: vertices; P2: vertices then edge midpoints).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Field {
    pub name: String,
    pub unit: String,
    /// wafer-axis names of the components (`x`, `y`, `z`); empty for a scalar
    pub components: Vec<String>,
    /// `n_dofs` values for a scalar, `n_dofs * components.len()` for a vector, interleaved by dof
    pub values: Vec<f64>,
    /// Sampling polynomial order when different from `SolveResult.order` (e.g. P2 plots on a P1 solve; additive `v2.2`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_order: Option<u8>,
}

/// A field before it is averaged over the cells at a node, one value per cell node (`nloc` per cell).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CellField {
    pub name: String,
    pub unit: String,
    pub nloc: usize,
    pub re: Vec<f64>,
    /// empty for a real field
    pub im: Vec<f64>,
    /// Sampling polynomial order when different from `SolveResult.order` (e.g. P2 cell fields on a P1 solve; additive `v2.2`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub sample_order: Option<u8>,
}

/// Structured per-mode scalar metadata (`R11a`, additive `solve_result` `2.2`) pairing scalar keys to zero-based mode indices.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
pub struct ModeScalarMeta {
    pub name: String,
    pub base: String,
    #[serde(default)]
    pub unit: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mode_index: Option<usize>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum Scalar {
    Num(f64),
    Text(String),
}

/// One solution of a study: a time step, an eigenmode, a frequency.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct Solution {
    pub label: String,
    pub fields: Vec<Field>,
    /// the real value that orders the solutions: time (s), frequency (Hz) or mode number
    pub value: Option<f64>,
    /// a complex eigenvalue in the study's own unit (effective index, complex frequency), as (re, im)
    pub eigenvalue: Option<[f64; 2]>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub cell_fields: Vec<CellField>,
}

impl Solution {
    pub fn field(&self, name: &str) -> Option<&Field> {
        self.fields.iter().find(|f| f.name == name)
    }

    /// The values of a field by its flat name (`V`, `|E|`, `Ex`; see `flat_fields`).
    pub fn flat(&self, name: &str) -> Option<Vec<f64>> {
        self.flat_fields().into_iter().find(|(n, _, _)| n == name).map(|(_, _, v)| v)
    }
}

/// Severity level for structured VVUQ solver, material, or discretization warnings.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DiagnosticSeverity {
    #[default]
    Info,
    Warning,
    Error,
}

/// Structured machine-readable diagnostic warning attached to [`SolveResult`].
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct DiagnosticWarning {
    pub code: String,
    pub severity: DiagnosticSeverity,
    pub message: String,
}

/// Algebraic solve, condition, and convergence telemetry emitted by every solver (`solve_result` `2.1`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SolverDiagnostics {
    pub solver_kind: String,
    pub converged: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub iterations: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub restarts: Option<usize>,
    pub max_algebraic_residual: f64,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub per_mode_residuals: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub rcond_estimate: Option<f64>,
    #[serde(default)]
    pub cholesky_fallbacks: usize,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub warnings: Vec<DiagnosticWarning>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub active_regions: Vec<String>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub pml_regions: Vec<String>,
}

/// Spatial discretization uncertainty estimate (Prager–Synge bound, 3-grid Roache GCI, 2-grid delta, or indicator).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SpatialErrorEstimate {
    pub method: String,
    pub rel_bound: f64,
    pub is_epistemic_bound: bool,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub observed_order: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub refinement_ratio: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub safety_factor: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extrapolated_scalars_only: Option<bool>,
}

/// Numerical error budget pairing algebraic floor, discretization uncertainty, temporal error, and model truncation.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct NumericalErrorBudget {
    pub algebraic_rel: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub spatial_discretization: Option<SpatialErrorEstimate>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub temporal_rel: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub model_truncation_rel: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub combined_num_uncertainty_rel: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub alg_below_disc_ratio: Option<f64>,
}

#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct SolveResult {
    /// the code of the physics that produced it and the study kind
    pub physics: String,
    pub study: String,
    pub order: u8,
    /// 2 or 3
    pub dim: u8,
    pub dofs: usize,
    pub seconds: f64,
    pub solutions: Vec<Solution>,
    pub scalars: Vec<(String, Scalar)>,
    /// the plain-language stage log of the run
    pub log: Vec<String>,
    /// algebraic solver diagnostics and warnings (additive `solve_result` `2.1`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub diagnostics: Option<SolverDiagnostics>,
    /// decomposed numerical error budget (additive `solve_result` `2.1`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub error_budget: Option<NumericalErrorBudget>,
    /// structured per-mode scalar metadata (`R11a`, additive `solve_result` `2.2`)
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub mode_scalars: Vec<ModeScalarMeta>,
    /// typed solver-specific extension payloads (`EmeData`, `DgtdData`; additive `solve_result` `2.3`)
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub extensions: Option<crate::extensions::SolveExtensions>,
}

impl SolveResult {
    /// The first numeric scalar whose name starts with `name`.
    pub fn scalar(&self, name: &str) -> Option<f64> {
        self.scalars.iter().find(|(n, _)| n.starts_with(name)).and_then(|(_, v)| match v {
            Scalar::Num(x) => Some(*x),
            Scalar::Text(_) => None,
        })
    }

    /// Polynomial sampling order (`1` or `2`) used by the stored nodal/cell fields, falling back to `self.order`.
    pub fn field_sample_order(&self) -> usize {
        for s in &self.solutions {
            for f in &s.fields {
                if let Some(o) = f.sample_order {
                    return (o.clamp(1, 2)) as usize;
                }
            }
            for cf in &s.cell_fields {
                if let Some(o) = cf.sample_order {
                    return (o.clamp(1, 2)) as usize;
                }
            }
        }
        (self.order.max(1) as usize).min(2)
    }
}

/// Appends a per-mode scalar alongside structured [`ModeScalarMeta`] (`R11a`) for zero-based `mode_index`.
pub fn push_mode_scalar(
    scalars: &mut Vec<(String, Scalar)>,
    meta: &mut Vec<ModeScalarMeta>,
    mode_index: usize,
    base: &str,
    unit: &str,
    name: String,
    value: Scalar,
) {
    meta.push(ModeScalarMeta {
        name: name.clone(),
        base: base.to_string(),
        unit: unit.to_string(),
        mode_index: Some(mode_index),
    });
    scalars.push((name, value));
}

impl CellField {
    /// Effective sampling order (`1` or `2`) for this cell field, falling back to `fallback` when `sample_order` is `None`.
    pub fn effective_order(&self, fallback: u8) -> usize {
        self.sample_order.unwrap_or(fallback).clamp(1, 2) as usize
    }
}

impl Field {
    /// A scalar field, one value per dof.
    pub fn scalar(name: impl Into<String>, unit: impl Into<String>, values: Vec<f64>) -> Field {
        Field { name: name.into(), unit: unit.into(), components: vec![], values, sample_order: None }
    }

    /// Annotates this field with an explicit sampling polynomial order when it differs from `SolveResult::order`.
    pub fn with_sample_order(mut self, order: u8) -> Field {
        self.sample_order = Some(order);
        self
    }

    /// A vector field from one array per component (`comps[j][dof]`), stored interleaved by dof.
    pub fn vector(name: impl Into<String>, unit: impl Into<String>, names: &[&str], comps: &[Vec<f64>]) -> Field {
        assert_eq!(names.len(), comps.len(), "one array per component name");
        let n = comps.first().map_or(0, Vec::len);
        let mut values = Vec::with_capacity(n * comps.len());
        for i in 0..n {
            for c in comps {
                values.push(c[i]);
            }
        }
        Field {
            name: name.into(),
            unit: unit.into(),
            components: names.iter().map(|s| s.to_string()).collect(),
            values,
            sample_order: None,
        }
    }

    /// The array of component `j` of a vector field (the whole array for a scalar).
    pub fn component(&self, j: usize) -> Vec<f64> {
        let m = self.components.len().max(1);
        self.values.chunks(m).map(|p| p[j]).collect()
    }
}

impl Solution {
    /// The fields in the flat form the window and the golden files use: a scalar keeps its name; a vector `E` with components `x`, `z`
    /// becomes `|E|` (the norm), `Ex`, `Ez`, in that order. This is the naming of the pre-restructure results (ADR 41).
    pub fn flat_fields(&self) -> Vec<(String, String, Vec<f64>)> {
        let mut out = vec![];
        for f in &self.fields {
            if f.components.is_empty() {
                out.push((f.name.clone(), f.unit.clone(), f.values.clone()));
            } else {
                let comps: Vec<Vec<f64>> = (0..f.components.len()).map(|j| f.component(j)).collect();
                let n = comps[0].len();
                let norm: Vec<f64> = (0..n).map(|i| comps.iter().map(|c| c[i] * c[i]).sum::<f64>().sqrt()).collect();
                out.push((format!("|{}|", f.name), f.unit.clone(), norm));
                for (name, c) in f.components.iter().zip(comps) {
                    out.push((format!("{}{}", f.name, name), f.unit.clone(), c));
                }
            }
        }
        out
    }
}

/// The per-cell fields of a kernel (`femcore::fields::CellFields`) as plain serialisable data.
pub fn cell_fields_of(cf: &femcore::fields::CellFields) -> Vec<CellField> {
    cell_fields_of_with_order(cf, None)
}

/// Converts [`femcore::fields::CellFields`] to serializable [`CellField`]s with optional `sample_order` override.
pub fn cell_fields_of_with_order(cf: &femcore::fields::CellFields, sample_order: Option<u8>) -> Vec<CellField> {
    cf.fields
        .iter()
        .map(|f| CellField {
            name: f.name.clone(),
            unit: f.unit.clone(),
            nloc: cf.nloc,
            re: f.re.clone(),
            im: f.im.clone(),
            sample_order,
        })
        .collect()
}

/// The inverse of `cell_fields_of`, for code that still reads `CellFields` (the window until phase 7, the analysis until phase 5).
pub fn cell_fields_back(order: usize, fields: &[CellField]) -> femcore::fields::CellFields {
    let nloc = fields.first().map_or(0, |f| f.nloc);
    femcore::fields::CellFields {
        order,
        nloc,
        fields: fields
            .iter()
            .map(|f| femcore::fields::CellField {
                name: f.name.clone(),
                unit: f.unit.clone(),
                re: f.re.clone(),
                im: f.im.clone(),
            })
            .collect(),
    }
}

impl femcore::adapt::PlotFields for SolveResult {
    fn plot_fields(&self) -> Vec<Vec<(String, Vec<f64>)>> {
        self.solutions.iter().map(|s| s.flat_fields().into_iter().map(|(n, _, v)| (n, v)).collect()).collect()
    }
}
