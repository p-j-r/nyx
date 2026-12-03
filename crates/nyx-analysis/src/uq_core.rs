// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Shared uncertainty quantification interval, aleatoric summary, and ASME V&V 20 p-box types
//! used by both zero-solve cQED post-processing (`uq`) and sparse Polynomial Chaos surrogates (`pce`).

use serde::{Deserialize, Serialize};
use serde_json::{json, Map, Value};
use std::collections::BTreeMap;

/// Epistemic interval bracket `[low, up]` (from Prager–Synge, Roache GCI, LOO error, or solver residuals).
///
/// Never folded into Gaussian `sigma` under ASME V&V 20 strict epistemic/aleatoric separation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct EpistemicInterval {
    pub low: f64,
    pub up: f64,
    pub half_width: f64,
    pub midpoint: f64,
    pub rel_half_width: f64,
    pub source: String,
    pub is_strict_bound: bool,
}

impl EpistemicInterval {
    pub fn from_bounds(low: f64, up: f64, nominal: f64, source: impl Into<String>, is_strict_bound: bool) -> Self {
        let (lo, hi) = if low <= up { (low, up) } else { (up, low) };
        let half_width = 0.5 * (hi - lo);
        let midpoint = 0.5 * (lo + hi);
        let denom = nominal.abs().max(midpoint.abs()).max(1e-300);
        Self {
            low: lo,
            up: hi,
            half_width,
            midpoint,
            rel_half_width: half_width / denom,
            source: source.into(),
            is_strict_bound,
        }
    }

    pub fn from_rel_bound(
        nominal: f64,
        rel_bound: f64,
        non_negative: bool,
        source: String,
        is_strict_bound: bool,
    ) -> Self {
        let delta = nominal.abs() * rel_bound.abs();
        let lo = if non_negative && nominal >= 0.0 { (nominal - delta).max(0.0) } else { nominal - delta };
        let hi = nominal + delta;
        Self::from_bounds(lo, hi, nominal, source, is_strict_bound)
    }

    pub fn to_json(&self) -> Value {
        json!({
            "low": self.low,
            "up": self.up,
            "half_width": self.half_width,
            "midpoint": self.midpoint,
            "rel_half_width": self.rel_half_width,
            "source": self.source,
            "is_strict_bound": self.is_strict_bound,
        })
    }
}

/// Aleatoric statistical uncertainty summary (`1 sigma` linearized + Monte Carlo / PCE moments and quantiles).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AleatoricEstimate {
    pub linear_sigma: f64,
    pub rel_linear_sigma: f64,
    pub mc_mean: f64,
    pub mc_sigma: f64,
    pub rel_mc_sigma: f64,
    pub ci_68: [f64; 2],
    pub ci_95: [f64; 2],
    pub variance_contributions: BTreeMap<String, f64>,
    pub sensitivities: BTreeMap<String, f64>,
}

impl AleatoricEstimate {
    pub fn to_json(&self) -> Value {
        json!({
            "linear_sigma": self.linear_sigma,
            "rel_linear_sigma": self.rel_linear_sigma,
            "mc_mean": self.mc_mean,
            "mc_sigma": self.mc_sigma,
            "rel_mc_sigma": self.rel_mc_sigma,
            "ci_68": self.ci_68,
            "ci_95": self.ci_95,
            "variance_contributions": self.variance_contributions,
            "sensitivities": self.sensitivities,
        })
    }
}

/// Outer p-box envelope `[lower, upper]` combining separate aleatoric MC intervals with epistemic brackets.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PBoxEnvelope {
    pub bracket_95: [f64; 2],
    pub bracket_68: [f64; 2],
}

impl PBoxEnvelope {
    pub fn to_json(&self) -> Value {
        json!({
            "bracket_95": self.bracket_95,
            "bracket_68": self.bracket_68,
        })
    }
}

/// Metadata describing an active uncertain input parameter.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct UqParameterSpec {
    pub name: String,
    pub domain: String,
    pub nominal: f64,
    pub sigma: f64,
    pub rel_tol: f64,
    pub min_bound: f64,
    pub max_bound: f64,
}

impl UqParameterSpec {
    pub fn to_json(&self) -> Value {
        json!({
            "name": self.name,
            "domain": self.domain,
            "nominal": self.nominal,
            "sigma": self.sigma,
            "rel_tol": self.rel_tol,
            "min_bound": self.min_bound.is_finite().then_some(self.min_bound),
            "max_bound": self.max_bound.is_finite().then_some(self.max_bound),
        })
    }
}

/// Uncertainty-quantified Quantity of Interest (QoI) under strict ASME V&V 20 separation.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct UqQuantity {
    pub name: String,
    pub unit: String,
    pub nominal: f64,
    pub aleatoric: Option<AleatoricEstimate>,
    pub epistemic: Option<EpistemicInterval>,
    pub outer_envelope: Option<PBoxEnvelope>,
}

impl UqQuantity {
    pub fn to_json(&self) -> Value {
        let mut obj = Map::new();
        obj.insert("name".into(), json!(self.name));
        obj.insert("unit".into(), json!(self.unit));
        obj.insert("nominal".into(), json!(self.nominal));
        if let Some(ref a) = self.aleatoric {
            obj.insert("aleatoric".into(), a.to_json());
        }
        if let Some(ref e) = self.epistemic {
            obj.insert("epistemic".into(), e.to_json());
        }
        if let Some(ref p) = self.outer_envelope {
            obj.insert("outer_envelope".into(), p.to_json());
            obj.insert("outer_bracket_95".into(), json!(p.bracket_95));
            obj.insert("outer_bracket_68".into(), json!(p.bracket_68));
        }
        Value::Object(obj)
    }
}

/// Builds an outer p-box envelope `[lower, upper]` without conflating aleatoric and epistemic variance.
pub fn outer_pbox(
    nominal: f64,
    aleatoric: Option<&AleatoricEstimate>,
    epistemic: Option<&EpistemicInterval>,
) -> Option<PBoxEnvelope> {
    let (Some(a), Some(e)) = (aleatoric, epistemic) else {
        return None;
    };
    let shift_lo = e.low - nominal;
    let shift_hi = e.up - nominal;
    Some(PBoxEnvelope {
        bracket_95: [
            (a.ci_95[0] + shift_lo).min(a.ci_95[0]).min(e.low),
            (a.ci_95[1] + shift_hi).max(a.ci_95[1]).max(e.up),
        ],
        bracket_68: [
            (a.ci_68[0] + shift_lo).min(a.ci_68[0]).min(e.low),
            (a.ci_68[1] + shift_hi).max(a.ci_68[1]).max(e.up),
        ],
    })
}
