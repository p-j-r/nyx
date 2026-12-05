// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Small text helpers of the window (plan U3): plurals ("1 run", "2 runs"), ellipsis for long titles, SI prefixes ("201.7 µm"), and readable labels
//! for the metric and parameter keys of the runs table ("max_von_mises_pa" becomes "Max von Mises [Pa]"). Numbers are stored in SI everywhere; this is
//! only how they are shown.

/// "1 run", "2 runs", "0 runs": the noun gets an "s" unless the count is one.
pub fn plural(n: usize, noun: &str) -> String {
    format!(
        "{n} {}",
        if n == 1 {
            noun.to_string()
        } else {
            format!("{noun}s")
        }
    )
}

/// The text cut to `max` characters with an ellipsis; text that fits is returned as it is.
pub fn ellipsize(s: &str, max: usize) -> String {
    if s.chars().count() <= max {
        return s.to_string();
    }
    s.chars()
        .take(max.saturating_sub(1))
        .collect::<String>()
        .trim_end()
        .to_string()
        + "…"
}

/// The text cut with an ellipsis until `measure` (its width in points) says it fits in `max`; text that fits is returned as it is.
pub fn ellipsize_to_width(s: &str, max: f32, measure: impl Fn(&str) -> f32) -> String {
    if measure(s) <= max {
        return s.to_string();
    }
    let chars: Vec<char> = s.chars().collect();
    // the longest prefix whose text with the ellipsis fits (width grows with the prefix, so a binary search finds it)
    let (mut lo, mut hi) = (0usize, chars.len());
    while lo < hi {
        let mid = (lo + hi).div_ceil(2);
        let t: String = chars[..mid]
            .iter()
            .collect::<String>()
            .trim_end()
            .to_string()
            + "…";
        if measure(&t) <= max {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    chars[..lo]
        .iter()
        .collect::<String>()
        .trim_end()
        .to_string()
        + "…"
}

/// A time that has passed: "0.4 s", "12 s", "1:05", "1:02:09" (seconds below ten show a decimal; a minute and more show minutes and seconds).
pub fn seconds(s: f64) -> String {
    let s = if s.is_finite() { s.max(0.0) } else { 0.0 };
    if s < 10.0 {
        format!("{s:.1} s")
    } else if s < 60.0 {
        format!("{s:.0} s")
    } else {
        let t = s.round() as u64;
        if t < 3600 {
            format!("{}:{:02}", t / 60, t % 60)
        } else {
            format!("{}:{:02}:{:02}", t / 3600, (t / 60) % 60, t % 60)
        }
    }
}

/// A value with an SI prefix and four significant digits: `si(2.017e-4, "m")` is "201.7 µm", `si(6.175e6, "Pa")` is "6.175 MPa".
pub fn si(v: f64, unit: &str) -> String {
    if v == 0.0 || !v.is_finite() {
        return format!("{v} {unit}").replace("inf", "∞");
    }
    const PREFIXES: [&str; 17] = [
        "y", "z", "a", "f", "p", "n", "µ", "m", "", "k", "M", "G", "T", "P", "E", "Z", "Y",
    ];
    let mut exp = ((v.abs().log10() / 3.0).floor() as i32).clamp(-8, 8);
    loop {
        let m = v / 10f64.powi(3 * exp);
        let digits = 3 - m.abs().log10().floor() as i32; // four significant digits
        let text = format!("{m:.*}", digits.max(0) as usize);
        let rounded: f64 = text.parse().unwrap_or(m);
        if rounded.abs() >= 1000.0 && exp < 8 {
            exp += 1; // 999.97 rounds to 1000: use the next prefix
            continue;
        }
        let text = if text.contains('.') {
            text.trim_end_matches('0').trim_end_matches('.').to_string()
        } else {
            text
        };
        return format!("{text} {}{unit}", PREFIXES[(exp + 8) as usize]);
    }
}

/// User-selected length display unit.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum LengthUnit {
    #[default]
    Auto,
    Nm,
    Um,
    Mm,
    M,
}

/// User-selected frequency display unit.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum FreqUnit {
    #[default]
    Auto,
    Hz,
    KHz,
    MHz,
    GHz,
    THz,
}

/// Display unit preferences read from workspace settings.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct DisplayUnits {
    pub length: LengthUnit,
    pub frequency: FreqUnit,
}

impl DisplayUnits {
    /// Parses workspace settings strings (`"auto"`, `"nm"`, `"µm"`, `"THz"`, ...) into typed display units.
    pub fn from_settings(length_unit: &str, frequency_unit: &str) -> Self {
        let length = match length_unit.trim().to_ascii_lowercase().as_str() {
            "nm" => LengthUnit::Nm,
            "um" | "\u{00B5}m" | "\u{03BC}m" => LengthUnit::Um,
            "mm" => LengthUnit::Mm,
            "m" => LengthUnit::M,
            _ => LengthUnit::Auto,
        };
        let frequency = match frequency_unit.trim().to_ascii_lowercase().as_str() {
            "hz" => FreqUnit::Hz,
            "khz" => FreqUnit::KHz,
            "mhz" => FreqUnit::MHz,
            "ghz" => FreqUnit::GHz,
            "thz" => FreqUnit::THz,
            _ => FreqUnit::Auto,
        };
        Self { length, frequency }
    }
}

fn format_in_unit(scaled: f64, unit: &str) -> String {
    if !scaled.is_finite() {
        return format!("{scaled} {unit}").replace("inf", "∞");
    }
    if scaled == 0.0 {
        return format!("0 {unit}");
    }
    if scaled.abs() >= 1e6 || scaled.abs() < 1e-3 {
        return format!("{scaled:.3e} {unit}");
    }
    let digits = (3 - scaled.abs().log10().floor() as i32).max(0) as usize;
    let text = format!("{scaled:.digits$}");
    let text = if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        text
    };
    format!("{text} {unit}")
}

/// Formats a length in metres using the chosen `LengthUnit` (or automatic SI prefix when `Auto`).
pub fn length_with(v: f64, u: LengthUnit) -> String {
    match u {
        LengthUnit::Auto => si(v, "m"),
        LengthUnit::Nm => format_in_unit(v * 1e9, "nm"),
        LengthUnit::Um => format_in_unit(v * 1e6, "µm"),
        LengthUnit::Mm => format_in_unit(v * 1e3, "mm"),
        LengthUnit::M => format_in_unit(v, "m"),
    }
}

/// Formats a frequency in hertz using the chosen `FreqUnit` (or automatic SI prefix when `Auto`).
pub fn freq_with(v: f64, u: FreqUnit) -> String {
    match u {
        FreqUnit::Auto => si(v, "Hz"),
        FreqUnit::Hz => format_in_unit(v, "Hz"),
        FreqUnit::KHz => format_in_unit(v / 1e3, "kHz"),
        FreqUnit::MHz => format_in_unit(v / 1e6, "MHz"),
        FreqUnit::GHz => format_in_unit(v / 1e9, "GHz"),
        FreqUnit::THz => format_in_unit(v / 1e12, "THz"),
    }
}

/// Formats a `[0, 1]` share cleanly as a percentage, e.g. `"94.5 %"` or `"< 0.01 %"`.
pub fn share_pct(v: f64) -> String {
    if !v.is_finite() {
        return format!("{v} %").replace("inf", "∞");
    }
    let pct = v * 100.0;
    if pct == 0.0 || (pct < 0.0 && pct > -1e-7) {
        return "0 %".into();
    }
    if pct > 0.0 && pct < 0.01 {
        return "< 0.01 %".into();
    }
    let text = if pct.abs() >= 10.0 {
        format!("{pct:.1}")
    } else {
        format!("{pct:.2}")
    };
    let text = if text.contains('.') {
        text.trim_end_matches('0').trim_end_matches('.').to_string()
    } else {
        text
    };
    format!("{text} %")
}

/// Parses a quantity with an optional SI unit suffix into SI base units, supporting comma decimals,
/// scientific notation with units (`1.5e2 nm`), and length, frequency, time, pressure, and electrical units.
pub fn parse_quantity_si(s: &str) -> Option<f64> {
    if let Some(v) = nyx_engine::facade::store::runs::parse_quantity(s) {
        return v.is_finite().then_some(v);
    }
    let s = s.trim();
    if s.is_empty() {
        return None;
    }
    let split = s
        .char_indices()
        .find(|(i, c)| {
            (c.is_alphabetic() || matches!(c, '\u{2126}' | '\u{03A9}'))
                && !(matches!(c, 'e' | 'E')
                    && s[i + 1..].starts_with(|n: char| n.is_ascii_digit() || n == '-' || n == '+'))
        })
        .map(|(i, _)| i)
        .unwrap_or(s.len());
    let (n, unit) = s.split_at(split);
    let normalized = n.trim().replace(',', ".");
    let v: f64 = normalized.parse().ok()?;
    if !v.is_finite() {
        return None;
    }
    let (mul, div) = match unit.trim() {
        // Length (beyond runs::parse_quantity)
        "km" => (1e3, 1.0),
        // Pressure (beyond runs::parse_quantity)
        "mPa" => (1.0, 1e3),
        // Voltage
        "MV" => (1e6, 1.0),
        "kV" => (1e3, 1.0),
        "V" => (1.0, 1.0),
        "mV" => (1.0, 1e3),
        "uV" | "\u{00B5}V" | "\u{03BC}V" => (1.0, 1e6),
        "nV" => (1.0, 1e9),
        // Current
        "kA" => (1e3, 1.0),
        "A" => (1.0, 1.0),
        "mA" => (1.0, 1e3),
        "uA" | "\u{00B5}A" | "\u{03BC}A" => (1.0, 1e6),
        "nA" => (1.0, 1e9),
        "pA" => (1.0, 1e12),
        "fA" => (1.0, 1e15),
        // Power
        "GW" => (1e9, 1.0),
        "MW" => (1e6, 1.0),
        "kW" => (1e3, 1.0),
        "W" => (1.0, 1.0),
        "mW" => (1.0, 1e3),
        "uW" | "\u{00B5}W" | "\u{03BC}W" => (1.0, 1e6),
        "nW" => (1.0, 1e9),
        "pW" => (1.0, 1e12),
        "fW" => (1.0, 1e15),
        // Capacitance
        "F" => (1.0, 1.0),
        "mF" => (1.0, 1e3),
        "uF" | "\u{00B5}F" | "\u{03BC}F" => (1.0, 1e6),
        "nF" => (1.0, 1e9),
        "pF" => (1.0, 1e12),
        "fF" => (1.0, 1e15),
        // Inductance
        "H" => (1.0, 1.0),
        "mH" => (1.0, 1e3),
        "uH" | "\u{00B5}H" | "\u{03BC}H" => (1.0, 1e6),
        "nH" => (1.0, 1e9),
        "pH" => (1.0, 1e12),
        // Resistance
        "GOhm" | "Gohm" | "G\u{03A9}" | "G\u{2126}" => (1e9, 1.0),
        "MOhm" | "Mohm" | "M\u{03A9}" | "M\u{2126}" => (1e6, 1.0),
        "kOhm" | "kohm" | "k\u{03A9}" | "k\u{2126}" => (1e3, 1.0),
        "Ohm" | "ohm" | "\u{03A9}" | "\u{2126}" => (1.0, 1.0),
        "mOhm" | "mohm" | "m\u{03A9}" | "m\u{2126}" => (1.0, 1e3),
        // Conductance
        "S" => (1.0, 1.0),
        "mS" => (1.0, 1e3),
        "uS" | "\u{00B5}S" | "\u{03BC}S" => (1.0, 1e6),
        // Charge
        "C" => (1.0, 1.0),
        "mC" => (1.0, 1e3),
        "uC" | "\u{00B5}C" | "\u{03BC}C" => (1.0, 1e6),
        "nC" => (1.0, 1e9),
        "pC" => (1.0, 1e12),
        // Energy / Force / Temperature
        "MJ" => (1e6, 1.0),
        "kJ" => (1e3, 1.0),
        "J" => (1.0, 1.0),
        "mJ" => (1.0, 1e3),
        "uJ" | "\u{00B5}J" | "\u{03BC}J" => (1.0, 1e6),
        "nJ" => (1.0, 1e9),
        "MN" => (1e6, 1.0),
        "kN" => (1e3, 1.0),
        "N" => (1.0, 1.0),
        "mN" => (1.0, 1e3),
        "uN" | "\u{00B5}N" | "\u{03BC}N" => (1.0, 1e6),
        "K" => (1.0, 1.0),
        "mK" => (1.0, 1e3),
        "uK" | "\u{00B5}K" | "\u{03BC}K" => (1.0, 1e6),
        _ => return None,
    };
    let out = v * mul / div;
    out.is_finite().then_some(out)
}

/// Human-readable physics category label differentiating `dfs` sub-physics by `study_kind`.
pub fn physics_sub_label(physics_id: &str, study_kind: &str) -> &'static str {
    match physics_id {
        "dfs" | "Electrostatics" | "Heat" | "Diffusion" => match study_kind {
            "electrostatic" => "Electrostatics",
            "heat_stationary" | "heat_transient" => "Heat transfer",
            "magnetostatic" => "Magnetostatics",
            "conduction" => "Electrical conduction",
            _ => match physics_id {
                "Electrostatics" => "Electrostatics",
                "Heat" => "Heat transfer",
                _ => "Diffusion",
            },
        },
        "ems" | "Emw" => "EM waves",
        "sms" | "Solid" => "Solid mechanics",
        _ => "Other",
    }
}

/// Human-readable study name for a `(physics_id, study_kind)` pair.
pub fn human_study_name(physics_id: &str, study_kind: &str) -> String {
    match (physics_id, study_kind) {
        ("dfs", "electrostatic") => "Electrostatics".into(),
        ("dfs", "heat_stationary") => "Heat transfer, stationary".into(),
        ("dfs", "heat_transient") => "Heat transfer, transient".into(),
        ("dfs", "magnetostatic") => "Magnetostatics".into(),
        ("dfs", "conduction") => "Electrical conduction".into(),
        ("ems", "modes") => "Waveguide modes".into(),
        ("ems", "axisymmetric_modes") => "Axisymmetric modes".into(),
        ("ems", "cavity") => "Cavity eigenfrequencies".into(),
        ("ems", "bloch") => "3D Bloch modes".into(),
        ("ems", "driven") => "Driven frequency".into(),
        ("ems", "eme") => "EME".into(),
        ("ems", "nonlinear_driven") => "Nonlinear driven".into(),
        ("ems", "nonlinear_modes") => "Nonlinear modes".into(),
        ("ems", "dgtd") => "DGTD".into(),
        ("ems", "fdtd") => "FDTD".into(),
        ("sms", "static") => "Static".into(),
        ("sms", "eigenfrequency") => "Eigenfrequency".into(),
        ("sms", "axisymmetric_eigenfrequency") => "Axisymmetric eigenfrequency".into(),
        ("sms", "modes") => "Waveguide modes".into(),
        ("sms", "driven") => "Driven frequency".into(),
        (_, "" | "none") => physics_sub_label(physics_id, study_kind).into(),
        (_, other) => {
            let clean = other.replace('_', " ");
            let mut chars = clean.chars();
            match chars.next() {
                Some(first) => first.to_uppercase().collect::<String>() + chars.as_str(),
                None => String::new(),
            }
        }
    }
}

/// Splits a metric key into `(stem, unit)` when it ends with a known compound or physical unit suffix.
/// Parameter keys ("parameter_w", "w", "r_w") never carry an implicit SI unit suffix.
fn split_unit(key: &str) -> Option<(&str, &'static str)> {
    if key.starts_with("parameter_") {
        return None;
    }
    const COMPOUND_UNITS: [(&str, &str); 8] = [
        ("_v_m", "V/m"),
        ("_a_m", "A/m"),
        ("_m_s", "m/s"),
        ("_rad_m", "rad/m"),
        ("_db_cm", "dB/cm"),
        ("_w_m2", "W/m²"),
        ("_f_m", "F/m"),
        ("_j_m", "J/m"),
    ];
    for (suffix, unit) in COMPOUND_UNITS {
        if let Some(stem) = key.strip_suffix(suffix) {
            if !stem.is_empty() {
                return Some((stem, unit));
            }
        }
    }
    let (stem, last) = key.rsplit_once('_')?;
    let unit = match last {
        "pa" => Some("Pa"),
        "hz" => Some("Hz"),
        "kg" => Some("kg"),
        "rad" => Some("rad"),
        _ => {
            const SINGLE_UNITS: [(&str, &str); 8] = [
                ("m", "m"),
                ("s", "s"),
                ("k", "K"),
                ("w", "W"),
                ("v", "V"),
                ("n", "N"),
                ("j", "J"),
                ("a", "A"),
            ];
            const METRIC_PREFIXES: [&str; 22] = [
                "max_",
                "min_",
                "mean_",
                "avg_",
                "total_",
                "rms_",
                "peak_",
                "net_",
                "freq_",
                "time_",
                "power_",
                "energy_",
                "force_",
                "temp_",
                "temperature_",
                "voltage_",
                "potential_",
                "current_",
                "disp_",
                "displacement_",
                "wavelength_",
                "charge_",
            ];
            const METRIC_STEMS: [&str; 20] = [
                "max",
                "min",
                "mean",
                "avg",
                "total",
                "rms",
                "peak",
                "net",
                "freq",
                "frequency",
                "time",
                "power",
                "energy",
                "force",
                "temp",
                "temperature",
                "voltage",
                "potential",
                "current",
                "displacement",
            ];
            let is_metric =
                METRIC_PREFIXES.iter().any(|p| stem.starts_with(p)) || METRIC_STEMS.contains(&stem);
            if !is_metric {
                return None;
            }
            SINGLE_UNITS
                .iter()
                .find(|(w, _)| *w == last)
                .map(|(_, u)| *u)
        }
    };
    unit.map(|u| (stem, u))
}

/// The unit a metric key ends with ("max_u_m" is in metres), when the last word is a physical unit.
/// Parameter keys ("parameter_w", "w", "r_w") never carry an implicit SI unit suffix.
pub fn unit_of(key: &str) -> Option<&'static str> {
    split_unit(key).map(|(_, u)| u)
}

/// "max_von_mises_pa" as "Max von Mises [Pa]": first word capitalised, a few names spelled right, the unit in brackets.
pub fn key_label(key: &str) -> String {
    let clean = key
        .strip_prefix("parameter_")
        .filter(|s| !s.is_empty())
        .unwrap_or(key);
    let (stem, unit) = match split_unit(key) {
        Some((s, u)) => (s, Some(u)),
        None => (clean, None),
    };
    let raw: Vec<&str> = stem.split('_').filter(|w| !w.is_empty()).collect();
    let mut tokens: Vec<&str> = Vec::with_capacity(raw.len());
    let mut j = 0;
    while j < raw.len() {
        if j + 1 < raw.len() {
            let compound = match (raw[j], raw[j + 1]) {
                ("n", "eff") => Some("n_eff"),
                ("n", "g") => Some("n_g"),
                ("n", "b") => Some("n_B"),
                ("v", "g") => Some("v_g"),
                ("k", "y") => Some("k_y"),
                _ => None,
            };
            if let Some(sym) = compound {
                tokens.push(sym);
                j += 2;
                continue;
            }
        }
        tokens.push(raw[j]);
        j += 1;
    }
    let words: Vec<String> = tokens
        .into_iter()
        .enumerate()
        .map(|(i, w)| {
            let special = match w {
                "mises" => Some("Mises"),
                "neff" => Some("n_eff"),
                "dofs" => Some("DOFs"),
                "fsr" => Some("FSR"),
                "pml" => Some("PML"),
                "te" => Some("TE"),
                "tm" => Some("TM"),
                "e" => Some("E"),
                "re" => Some("(real)"),
                "im" => Some("(imaginary)"),
                _ => None,
            };
            let word = special.unwrap_or(w);
            let is_physics_symbol = ["n_", "v_", "k_", "f_"].iter().any(|p| word.starts_with(p));
            if i == 0 && !word.starts_with('(') && !is_physics_symbol {
                word[..1].to_uppercase() + &word[1..]
            } else {
                word.to_string()
            }
        })
        .collect();
    match unit {
        Some(u) => format!("{} [{u}]", words.join(" ")),
        None => words.join(" "),
    }
}

fn is_length_param(key: &str) -> bool {
    let k = key
        .strip_prefix("parameter_")
        .filter(|s| !s.is_empty())
        .unwrap_or(key);
    if k.starts_with("share_in_")
        || k.contains("_share")
        || k.contains("_fraction")
        || k.starts_with('q')
        || k.starts_with("neff")
        || k.starts_with("n_b")
        || k.starts_with("n_g")
    {
        return false;
    }
    [
        "width",
        "height",
        "thick",
        "diam",
        "wavelength",
        "layer",
        "box",
        "gap",
        "radius",
        "pitch",
        "period",
    ]
    .iter()
    .any(|w| k.contains(w))
        || k.starts_with('l')
        || matches!(k, "w" | "t" | "h" | "r" | "d" | "g")
        || ["w_", "h_", "t_", "r_", "d_", "g_"]
            .iter()
            .any(|p| k.starts_with(p))
}

fn is_freq_param(key: &str) -> bool {
    let k = key
        .strip_prefix("parameter_")
        .filter(|s| !s.is_empty())
        .unwrap_or(key);
    matches!(k, "freq" | "frequency" | "f_search")
        || k.starts_with("freq_")
        || k.starts_with("frequency_")
}

fn format_scalar(v: f64) -> String {
    if v.is_finite() && v.fract() == 0.0 && v.abs() < 1e9 {
        format!("{v:.0}")
    } else if v != 0.0 && (v.abs() < 1e-3 || v.abs() >= 1e6) {
        format!("{v:.3e}")
    } else {
        format!("{v:.4}")
    }
}

/// Formats a metric value using explicit `DisplayUnits` for lengths and frequencies.
pub fn metric_value_with(key: &str, v: f64, units: DisplayUnits) -> String {
    if let Some(u) = unit_of(key) {
        if v.is_finite() {
            return match u {
                "m" => length_with(v, units.length),
                "Hz" => freq_with(v, units.frequency),
                _ => si(v, u),
            };
        }
    }
    format_scalar(v)
}

/// Formats a metric value: uses SI prefixes when `unit_of(key)` finds a unit, and never treats the key as a length parameter.
#[cfg_attr(not(test), allow(dead_code))]
pub fn metric_value(key: &str, v: f64) -> String {
    metric_value_with(key, v, DisplayUnits::default())
}

/// Formats a parameter value using explicit `DisplayUnits` for lengths and frequencies.
pub fn param_value_with(key: &str, v: f64, units: DisplayUnits) -> String {
    if v.is_finite() && is_length_param(key) {
        if units.length == LengthUnit::Auto {
            if v != 0.0 && v.abs() < 1e-3 {
                let s = format!("{:.3}", v * 1e9);
                return format!("{} nm", s.trim_end_matches('0').trim_end_matches('.'));
            }
            return format_scalar(v);
        }
        return length_with(v, units.length);
    }
    if v.is_finite() && is_freq_param(key) && units.frequency != FreqUnit::Auto {
        return freq_with(v, units.frequency);
    }
    format_scalar(v)
}

/// Formats a geometric parameter value: shows small lengths in nm, otherwise uses scalar formatting.
#[cfg_attr(not(test), allow(dead_code))]
pub fn param_value(key: &str, v: f64) -> String {
    param_value_with(key, v, DisplayUnits::default())
}

/// A number as the runs table shows it: SI prefixes when the key names a unit, whole numbers without decimals, lengths of a parameter in nm,
/// small and large values in scientific notation.
#[cfg_attr(not(test), allow(dead_code))]
pub fn value(key: &str, v: f64) -> String {
    if let Some(u) = unit_of(key) {
        if v.is_finite() {
            return si(v, u);
        }
    }
    param_value(key, v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_text_is_cut_to_a_width_with_an_ellipsis() {
        let m = |t: &str| t.chars().count() as f32 * 10.0;
        assert_eq!(ellipsize_to_width("short", 100.0, m), "short");
        assert_eq!(ellipsize_to_width("0123456789", 100.0, m), "0123456789");
        // 8 characters and the ellipsis fit in 90
        assert_eq!(ellipsize_to_width("0123456789ab", 90.0, m), "01234567…");
        assert!(
            m(&ellipsize_to_width(
                "a very long workflow title indeed",
                150.0,
                m
            )) <= 150.0
        );
        // nothing fits: the ellipsis alone
        assert_eq!(ellipsize_to_width("abc def", 5.0, m), "…");
    }

    #[test]
    fn a_time_that_has_passed_reads_naturally() {
        assert_eq!(seconds(0.43), "0.4 s");
        assert_eq!(seconds(12.4), "12 s");
        assert_eq!(seconds(65.0), "1:05");
        assert_eq!(seconds(3729.0), "1:02:09");
        assert_eq!(seconds(f64::NAN), "0.0 s");
    }

    #[test]
    fn plurals_follow_the_count() {
        assert_eq!(plural(0, "run"), "0 runs");
        assert_eq!(plural(1, "region"), "1 region");
        assert_eq!(plural(2, "experiment"), "2 experiments");
    }

    #[test]
    fn long_titles_get_an_ellipsis_and_short_ones_stay() {
        assert_eq!(ellipsize("short", 22), "short");
        let t = ellipsize("Parallel-plate capacitor with two dielectrics", 22);
        assert_eq!(t.chars().count(), 22);
        assert!(t.ends_with('…'));
    }

    #[test]
    fn si_prefixes_and_four_digits() {
        assert_eq!(si(2.017e-4, "m"), "201.7 µm");
        assert_eq!(si(6.175e6, "Pa"), "6.175 MPa");
        assert_eq!(si(193.4e12, "Hz"), "193.4 THz");
        assert_eq!(si(0.0, "m"), "0 m");
        assert_eq!(si(1.0, "s"), "1 s");
        assert_eq!(si(999.97, "m"), "1 km");
        assert_eq!(si(-1.5e-9, "m"), "-1.5 nm");
    }

    #[test]
    fn keys_read_as_labels_with_their_unit() {
        assert_eq!(key_label("max_u_m"), "Max u [m]");
        assert_eq!(key_label("max_von_mises_pa"), "Max von Mises [Pa]");
        assert_eq!(key_label("neff_re"), "n_eff (real)");
        assert_eq!(key_label("neff_im"), "n_eff (imaginary)");
        assert_eq!(key_label("n_g"), "n_g");
        assert_eq!(key_label("n_b"), "n_B");
        assert_eq!(key_label("v_g_m_s"), "v_g [m/s]");
        assert_eq!(key_label("k_y_rad_m"), "k_y [rad/m]");
        assert_eq!(key_label("dofs"), "DOFs");
        assert_eq!(key_label("seconds"), "Seconds");
        assert_eq!(key_label("w"), "W");
        assert_eq!(key_label("parameter_w"), "W");
        assert_eq!(key_label("h_si"), "H si");
        assert_eq!(key_label("parameter_h_si"), "H si");
        assert_eq!(key_label("parameter_k"), "K");
        assert_eq!(unit_of("w"), None);
        assert_eq!(unit_of("parameter_w"), None);
        assert_eq!(unit_of("parameter_k"), None);
        assert_eq!(unit_of("r_w"), None);
    }

    #[test]
    fn display_units_and_with_formatters() {
        let u = DisplayUnits::from_settings("um", "GHz");
        assert_eq!(u.length, LengthUnit::Um);
        assert_eq!(u.frequency, FreqUnit::GHz);
        assert_eq!(
            DisplayUnits::from_settings("µm", "THz"),
            DisplayUnits {
                length: LengthUnit::Um,
                frequency: FreqUnit::THz
            }
        );
        assert_eq!(
            DisplayUnits::from_settings("auto", ""),
            DisplayUnits::default()
        );

        assert_eq!(length_with(1.55e-6, LengthUnit::Nm), "1550 nm");
        assert_eq!(length_with(1.55e-6, LengthUnit::Um), "1.55 µm");
        assert_eq!(length_with(2.5e-3, LengthUnit::Mm), "2.5 mm");
        assert_eq!(length_with(0.5, LengthUnit::M), "0.5 m");
        assert_eq!(length_with(2.017e-4, LengthUnit::Auto), "201.7 µm");

        assert_eq!(freq_with(193.4e12, FreqUnit::THz), "193.4 THz");
        assert_eq!(freq_with(10e9, FreqUnit::GHz), "10 GHz");
        assert_eq!(freq_with(2.5e6, FreqUnit::MHz), "2.5 MHz");
        assert_eq!(freq_with(5e3, FreqUnit::KHz), "5 kHz");
        assert_eq!(freq_with(120.0, FreqUnit::Hz), "120 Hz");

        assert_eq!(metric_value_with("max_u_m", 1.55e-6, u), "1.55 µm");
        assert_eq!(metric_value_with("freq_hz", 193.4e12, u), "193400 GHz");
        assert_eq!(param_value_with("parameter_w", 5e-7, u), "0.5 µm");
        assert_eq!(param_value_with("freq", 10e9, u), "10 GHz");

        assert_eq!(share_pct(0.945), "94.5 %");
        assert_eq!(share_pct(1.0), "100 %");
        assert_eq!(share_pct(0.0), "0 %");
        assert_eq!(share_pct(8.488141e-6), "< 0.01 %");
        assert_eq!(share_pct(0.0052), "0.52 %");
    }

    #[test]
    fn parse_quantity_si_handles_all_units_and_rejects_bad_input() {
        assert_eq!(parse_quantity_si("450 nm"), Some(450e-9));
        assert_eq!(parse_quantity_si("1,5 mm"), Some(1.5e-3));
        assert_eq!(parse_quantity_si("1.5e2 nm"), Some(150e-9));
        assert_eq!(parse_quantity_si("1,5e2 nm"), Some(150e-9));
        assert_eq!(parse_quantity_si("193 THz"), Some(193e12));
        assert_eq!(parse_quantity_si("169 GPa"), Some(169e9));
        assert_eq!(parse_quantity_si("5 ps"), Some(5e-12));
        assert_eq!(parse_quantity_si("2.5 mV"), Some(2.5e-3));
        assert_eq!(parse_quantity_si("10 uA"), Some(10e-6));
        assert_eq!(parse_quantity_si("50 Ohm"), Some(50.0));
        assert_eq!(parse_quantity_si("4.7 kΩ"), Some(4700.0));
        assert_eq!(parse_quantity_si("100 pF"), Some(100e-12));
        assert_eq!(parse_quantity_si("2.5 nH"), Some(2.5e-9));
        assert_eq!(parse_quantity_si("-w/2"), None);
        assert_eq!(parse_quantity_si("NaN"), None);
        assert_eq!(parse_quantity_si("inf"), None);
    }

    #[test]
    fn physics_labels_and_study_names() {
        assert_eq!(physics_sub_label("dfs", "electrostatic"), "Electrostatics");
        assert_eq!(physics_sub_label("dfs", "heat_stationary"), "Heat transfer");
        assert_eq!(physics_sub_label("dfs", "heat_transient"), "Heat transfer");
        assert_eq!(physics_sub_label("dfs", "magnetostatic"), "Magnetostatics");
        assert_eq!(
            physics_sub_label("dfs", "conduction"),
            "Electrical conduction"
        );
        assert_eq!(physics_sub_label("dfs", "other"), "Diffusion");
        assert_eq!(physics_sub_label("ems", "modes"), "EM waves");
        assert_eq!(physics_sub_label("sms", "static"), "Solid mechanics");
        assert_eq!(human_study_name("ems", "modes"), "Waveguide modes");
        assert_eq!(human_study_name("sms", "eigenfrequency"), "Eigenfrequency");
        assert_eq!(
            human_study_name("dfs", "heat_stationary"),
            "Heat transfer, stationary"
        );
    }

    #[test]
    fn values_show_units_whole_numbers_and_notation() {
        assert_eq!(value("max_u_m", 2.017e-4), "201.7 µm");
        assert_eq!(value("dofs", 3214.0), "3214");
        assert_eq!(value("width", 5e-7), "500 nm");
        assert_eq!(value("w", 5e-7), "500 nm");
        assert_eq!(value("parameter_w", 5e-7), "500 nm");
        assert_eq!(value("h_si", 3e-7), "300 nm");
        assert_eq!(value("parameter_h_si", 3e-7), "300 nm");
        assert_eq!(value("parameter_k", 3.5), "3.5000");
        assert_eq!(value("neff_re", 2.4), "2.4000");
    }

    #[test]
    fn metric_value_never_formats_dimensionless_metrics_as_lengths() {
        let s_box = metric_value("share_in_box_1", 8.488141e-6);
        assert!(!s_box.contains("nm"), "got {s_box}");
        assert_eq!(s_box, "8.488e-6");

        let s_frac = metric_value("layer_fraction_1", 1e-5);
        assert!(!s_frac.contains("nm"), "got {s_frac}");
        assert_eq!(s_frac, "1.000e-5");

        assert!(!value("share_in_box_1", 8.488141e-6).contains("nm"));
        assert!(!value("layer_fraction_1", 1e-5).contains("nm"));
        assert!(!value("q_factor", 1e-5).contains("nm"));
        assert!(!value("n_g_box", 1e-5).contains("nm"));
        assert!(!value("n_b_layer", 1e-5).contains("nm"));
        assert!(!value("box_share", 1e-5).contains("nm"));
        assert_eq!(param_value("parameter_w", 5e-7), "500 nm");
    }

    #[test]
    fn compound_units_match_before_single_letter_units() {
        assert_eq!(key_label("max_e_v_m"), "Max E [V/m]");
        assert_eq!(unit_of("max_e_v_m"), Some("V/m"));
        assert_eq!(metric_value("max_e_v_m", 1.6), "1.6 V/m");
        assert_eq!(unit_of("max_h_a_m"), Some("A/m"));
        assert_eq!(unit_of("velocity_m_s"), Some("m/s"));
        assert_eq!(unit_of("beta_rad_m"), Some("rad/m"));
        assert_eq!(unit_of("loss_db_cm"), Some("dB/cm"));
        assert_eq!(unit_of("poynting_w_m2"), Some("W/m²"));
        assert_eq!(unit_of("cap_f_m"), Some("F/m"));
        assert_eq!(unit_of("energy_j_m"), Some("J/m"));
    }
}
