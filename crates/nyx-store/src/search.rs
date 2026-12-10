// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Search over the manifests: plain words with a synonym table, and numbers with units matched against card dimensions, wavelengths
//! and the parameter ranges of runs. No index and no engine: a few thousand manifests scan in milliseconds.
//!
//! "300 nm sapphire plasmon" becomes the numeric term 3e-7 m and the word terms "sapphire" (also "silicon on sapphire", "Al2O3") and "plasmon".
//! A workflow is shown when at least half of the terms match; the score is the share matched. The query box says how it was understood.

use crate::model::{Experiment, Workflow};
use crate::runs::{parse_quantity, RunRecord};
use crate::workspace::Entry;

/// Tolerance for a numeric term: 2 %.
pub const TOL: f64 = 0.02;

const STOP: &[&str] = &[
    "a", "an", "the", "of", "on", "in", "and", "for", "with", "to", "from", "at", "by",
];

/// A word and what else it should find. `sos` is read as silicon on sapphire (SOI, silicon on insulator, is separate).
const SYNONYMS: &[(&str, &[&str])] = &[
    ("sos", &["silicon on sapphire", "sapphire", "al2o3"]),
    ("sapphire", &["al2o3", "alumina", "silicon on sapphire"]),
    ("al2o3", &["sapphire", "alumina"]),
    ("soi", &["silicon on insulator", "sio2", "oxide"]),
    ("silica", &["sio2", "oxide", "glass"]),
    ("sio2", &["silica", "oxide"]),
    ("silicon", &["si"]),
    ("nitride", &["si3n4", "silicon nitride"]),
    ("sin", &["si3n4", "silicon nitride"]),
    ("waveguide", &["rib", "strip", "wire", "guide"]),
    ("rib", &["waveguide"]),
    ("neff", &["effective index", "modes"]),
    ("phonon", &["solid mechanics", "elastic"]),
    ("thermal", &["heat", "temperature"]),
    ("optical", &["em waves", "electromagnetic"]),
];

#[derive(Clone, Debug, PartialEq)]
pub enum Term {
    Word(String),
    /// a quantity in SI with the text the person typed
    Number(f64, String),
}

#[derive(Clone, Debug, Default)]
pub struct Query {
    pub terms: Vec<Term>,
}

impl Query {
    pub fn parse(text: &str) -> Query {
        let toks: Vec<String> = text
            .split_whitespace()
            .map(|t| {
                t.trim_matches(|c: char| c == ',' || c == '"' || c == '\u{201c}' || c == '\u{201d}')
                    .to_lowercase()
            })
            .filter(|t| !t.is_empty())
            .collect();
        let mut terms = vec![];
        let mut i = 0;
        while i < toks.len() {
            let t = &toks[i];
            // "300 nm" as two tokens, or "300nm" as one
            if let Some(v) = parse_quantity(t).filter(|_| t.chars().any(|c| c.is_ascii_digit())) {
                if t.chars()
                    .all(|c| c.is_ascii_digit() || matches!(c, '.' | 'e' | '-' | '+'))
                {
                    if let Some(u) = toks
                        .get(i + 1)
                        .filter(|u| parse_quantity(&format!("1{u}")).is_some())
                    {
                        terms.push(Term::Number(
                            parse_quantity(&format!("{t} {u}")).unwrap_or(v),
                            format!("{t} {u}"),
                        ));
                        i += 2;
                        continue;
                    }
                    terms.push(Term::Number(v, t.clone()));
                } else {
                    terms.push(Term::Number(v, t.clone()));
                }
            } else if !STOP.contains(&t.as_str()) {
                terms.push(Term::Word(t.clone()));
            }
            i += 1;
        }
        Query { terms }
    }

    pub fn is_empty(&self) -> bool {
        self.terms.is_empty()
    }

    /// How the query was understood, as short phrases for the "Understood as" panel.
    pub fn understood(&self) -> Vec<String> {
        self.terms
            .iter()
            .map(|t| match t {
                Term::Number(v, s) => format!("{} {s}", if *v < 1e-3 { "size" } else { "value" }),
                Term::Word(w) => match SYNONYMS.iter().find(|(k, _)| k == w) {
                    Some((_, syn)) => format!("{w} (also {})", syn.join(", ")),
                    None => format!("word {w}"),
                },
            })
            .collect()
    }
}

fn near(a: f64, b: f64) -> bool {
    (a - b).abs() <= TOL * b.abs().max(1e-300)
}

fn physics_display_name(physics: &str, study: &str) -> &'static str {
    match (
        physics.to_ascii_lowercase().as_str(),
        study.to_ascii_lowercase().as_str(),
    ) {
        ("dfs", "electrostatic") | ("electrostatics", _) => "Electrostatics",
        ("dfs", "heat_stationary" | "heat_transient") | ("heat", _) => "Heat transfer",
        ("dfs", "magnetostatic") | ("magnetostatics", _) => "Magnetostatics",
        ("dfs", "conduction") => "Electrical conduction",
        ("solid" | "sms", _) => "Solid mechanics",
        ("emw" | "ems", _) => "EM waves",
        ("dfs", _) => "Diffusion",
        _ => "",
    }
}

fn haystack(wf: &Workflow) -> String {
    let mut h = format!("{} {} {:?}", wf.title, wf.tags.join(" "), wf.status);
    for e in &wf.experiments {
        let human_physics = physics_display_name(&e.card.physics, &e.card.study);
        h += &format!(
            " {} {} {} {} {} {} {} {}",
            e.title,
            e.card.summary,
            e.card.keywords.join(" "),
            e.card.materials.join(" "),
            e.card.physics,
            e.card.study,
            human_physics,
            e.card.geometry.family
        );
    }
    h.to_lowercase()
}

fn number_matches(e: &Experiment, v: f64) -> Option<String> {
    for d in &e.card.geometry.dims {
        if near(d.m, v) {
            return Some(format!("{} {} {:.0} nm", d.of, d.name, d.m * 1e9));
        }
    }
    if let Some(w) = e.card.wavelength_m {
        if near(w, v) {
            return Some(format!("wavelength {:.0} nm", w * 1e9));
        }
    }
    for (k, r) in &e.runs.params {
        if (r.min <= v * (1.0 + TOL) && r.max >= v * (1.0 - TOL))
            || near(r.min, v)
            || near(r.max, v)
        {
            return Some(format!("runs sweep {k} over {v:.3e}"));
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct Hit {
    /// index into the entries searched
    pub index: usize,
    pub score: f64,
    /// what matched, for the line under the title
    pub reasons: Vec<String>,
}

/// Workflows matching `q`, best first (ties: newest touched first). An empty query matches nothing.
pub fn search(q: &Query, entries: &[Entry]) -> Vec<Hit> {
    if q.is_empty() {
        return vec![];
    }
    let mut hits = vec![];
    for (index, e) in entries.iter().enumerate() {
        let h = haystack(&e.wf);
        let mut matched = 0;
        let mut reasons = vec![];
        for t in &q.terms {
            match t {
                Term::Word(w) => {
                    let syn = SYNONYMS
                        .iter()
                        .find(|(k, _)| k == w)
                        .map(|(_, s)| *s)
                        .unwrap_or(&[]);
                    if h.contains(w.as_str()) {
                        matched += 1;
                        reasons.push(w.clone());
                    } else if let Some(s) = syn.iter().find(|s| h.contains(**s)) {
                        matched += 1;
                        reasons.push(format!("{w} ({s})"));
                    }
                }
                Term::Number(v, s) => {
                    if let Some(r) = e.wf.experiments.iter().find_map(|x| number_matches(x, *v)) {
                        matched += 1;
                        reasons.push(format!("{s}: {r}"));
                    }
                }
            }
        }
        let score = matched as f64 / q.terms.len() as f64;
        if matched > 0 && score >= 0.5 {
            hits.push(Hit {
                index,
                score,
                reasons,
            });
        }
    }
    hits.sort_by(|a, b| {
        b.score
            .total_cmp(&a.score)
            .then_with(|| {
                entries[b.index]
                    .wf
                    .touched
                    .cmp(&entries[a.index].wf.touched)
            })
            .then_with(|| entries[b.index].wf.id.cmp(&entries[a.index].wf.id))
    });
    hits
}

#[derive(Clone, Debug)]
pub struct RunHit {
    pub index: usize,
    pub experiment: String,
    pub run: String,
    pub what: String,
}

/// Runs whose parameters match a numeric term of `q`, in the first `limit` workflows of `hits` (reads their `runs.jsonl`).
pub fn run_hits(q: &Query, entries: &[Entry], hits: &[Hit], limit: usize) -> Vec<RunHit> {
    let nums: Vec<(f64, &String)> = q
        .terms
        .iter()
        .filter_map(|t| {
            if let Term::Number(v, s) = t {
                Some((*v, s))
            } else {
                None
            }
        })
        .collect();
    let mut out = vec![];
    if nums.is_empty() {
        return out;
    }
    for h in hits.iter().take(limit) {
        let e = &entries[h.index];
        let (rs, _) = crate::runs::read(&e.dir.join("runs.jsonl"));
        for r in rs.iter().take(2000) {
            if let Some((k, v)) = matching_param(r, &nums) {
                let exp = if r.exp.is_empty() {
                    e.wf.experiments
                        .first()
                        .map(|x| x.id.clone())
                        .unwrap_or_else(|| "e1".into())
                } else {
                    r.exp.clone()
                };
                out.push(RunHit {
                    index: h.index,
                    experiment: exp,
                    run: r.id.clone(),
                    what: format!("{k} {:.0} nm", v * 1e9),
                });
                if out.len() >= 12 {
                    return out;
                }
            }
        }
    }
    out
}

fn matching_param<'a>(r: &'a RunRecord, nums: &[(f64, &String)]) -> Option<(&'a String, f64)> {
    r.params
        .iter()
        .find(|(_, v)| nums.iter().any(|(n, _)| near(**v, *n)))
        .map(|(k, v)| (k, *v))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::*;
    use std::path::PathBuf;

    fn entry(title: &str, keywords: &[&str], dims: &[(&str, f64)], tags: &[&str]) -> Entry {
        let mut wf = Workflow::new(title, "gui");
        wf.tags = tags.iter().map(|s| s.to_string()).collect();
        let card = Card {
            physics: "Emw".into(),
            keywords: keywords.iter().map(|s| s.to_string()).collect(),
            geometry: GeoCard {
                family: "2D shapes".into(),
                summary: "frame".into(),
                dims: dims
                    .iter()
                    .map(|(n, m)| Dim {
                        name: n.to_string(),
                        of: "domain 1".into(),
                        m: *m,
                    })
                    .collect(),
            },
            summary: "frame on sapphire".into(),
            ..Default::default()
        };
        wf.experiments.push(Experiment {
            id: "e1".into(),
            title: "frame".into(),
            parent: None,
            links: vec![],
            spec_hash: String::new(),
            card,
            runs: Digest::default(),
            model: None,
        });
        Entry {
            dir: PathBuf::new(),
            wf,
        }
    }

    #[test]
    fn numbers_with_units_and_words_with_synonyms() {
        let q = Query::parse("plasmon scattering on a 300 nm SOS frame");
        assert_eq!(q.terms.len(), 5, "{:?}", q.terms);
        assert!(q.terms.contains(&Term::Number(3e-7, "300 nm".into())));
        assert!(Query::parse("300nm")
            .terms
            .contains(&Term::Number(3e-7, "300nm".into())));
        assert_eq!(
            Query::parse("1550").terms,
            [Term::Number(1550.0, "1550".into())]
        );
        let es = vec![
            entry(
                "Plasmon scattering, Ag disk on SOS frame",
                &["silicon", "sapphire"],
                &[("width", 3.0e-7)],
                &["plasmon"],
            ),
            entry(
                "Nanoantenna gap sweep",
                &["sapphire"],
                &[("gap", 3.05e-7)],
                &["plasmon"],
            ),
            entry(
                "Slot waveguide",
                &["silicon", "silica"],
                &[("gap", 1e-7)],
                &[],
            ),
        ];
        let hits = search(&q, &es);
        assert_eq!(
            hits.iter().map(|h| h.index).collect::<Vec<_>>(),
            [0, 1],
            "the slot waveguide matches nothing"
        );
        assert!(hits[0].score > hits[1].score);
        assert!(hits[0].reasons.iter().any(|r| r.contains("300 nm")));
        // 305 nm is within 2 % of 300 nm? 1.7 %: yes
        assert!(hits[1].reasons.iter().any(|r| r.contains("gap")));
        assert!(
            search(&Query::parse("sos"), &es)
                .iter()
                .any(|h| h.index == 0),
            "SOS finds silicon on sapphire through the table"
        );
        assert!(
            search(&Query::parse("soi"), &es).is_empty()
                || !search(&Query::parse("soi"), &es)
                    .iter()
                    .any(|h| h.index == 0 || h.index == 1),
            "SOI is not SOS"
        );
        assert!(search(&Query::parse(""), &es).is_empty());
        let u = q.understood().join(" | ");
        assert!(
            u.contains("size 300 nm") && u.contains("sos (also silicon on sapphire"),
            "{u}"
        );
    }

    #[test]
    fn haystack_indexes_study_and_human_physics_names_and_ties_are_deterministic() {
        let mut e1 = entry("Cap A", &[], &[], &[]);
        e1.wf.id = "0000001aa".into();
        e1.wf.touched = "2026-11-28T10:00:00Z".into();
        e1.wf.experiments[0].card.physics = "dfs".into();
        e1.wf.experiments[0].card.study = "electrostatic".into();

        let mut e2 = entry("Thermal B", &[], &[], &[]);
        e2.wf.id = "0000002bb".into();
        e2.wf.touched = "2026-11-28T10:00:00Z".into();
        e2.wf.experiments[0].card.physics = "dfs".into();
        e2.wf.experiments[0].card.study = "heat_stationary".into();

        let mut e3 = entry("Mag C", &[], &[], &[]);
        e3.wf.id = "0000003cc".into();
        e3.wf.touched = "2026-11-28T10:00:00Z".into();
        e3.wf.experiments[0].card.physics = "dfs".into();
        e3.wf.experiments[0].card.study = "magnetostatic".into();

        let mut e4 = entry("Cond D", &[], &[], &[]);
        e4.wf.id = "0000004dd".into();
        e4.wf.touched = "2026-11-28T10:00:00Z".into();
        e4.wf.experiments[0].card.physics = "dfs".into();
        e4.wf.experiments[0].card.study = "conduction".into();

        let mut e5 = entry("Beam E", &[], &[], &[]);
        e5.wf.id = "0000005ee".into();
        e5.wf.touched = "2026-11-28T10:00:00Z".into();
        e5.wf.experiments[0].card.physics = "sms".into();
        e5.wf.experiments[0].card.study = "eigenfrequency".into();

        let mut e6 = entry("Wave F", &[], &[], &[]);
        e6.wf.id = "0000006ff".into();
        e6.wf.touched = "2026-11-28T10:00:00Z".into();
        e6.wf.experiments[0].card.physics = "ems".into();
        e6.wf.experiments[0].card.study = "modes".into();

        let es = vec![e1, e2, e3, e4, e5, e6];
        assert_eq!(
            search(&Query::parse("Electrostatics"), &es)
                .iter()
                .map(|h| h.index)
                .collect::<Vec<_>>(),
            [0]
        );
        assert_eq!(
            search(&Query::parse("Heat transfer"), &es)
                .iter()
                .map(|h| h.index)
                .collect::<Vec<_>>(),
            [1]
        );
        assert_eq!(
            search(&Query::parse("Magnetostatics"), &es)
                .iter()
                .map(|h| h.index)
                .collect::<Vec<_>>(),
            [2]
        );
        assert_eq!(
            search(&Query::parse("Electrical conduction"), &es)
                .iter()
                .map(|h| h.index)
                .collect::<Vec<_>>(),
            [3]
        );
        assert_eq!(
            search(&Query::parse("Solid mechanics"), &es)
                .iter()
                .map(|h| h.index)
                .collect::<Vec<_>>(),
            [4]
        );
        assert_eq!(
            search(&Query::parse("EM waves"), &es)
                .iter()
                .map(|h| h.index)
                .collect::<Vec<_>>(),
            [5]
        );
        assert_eq!(
            search(&Query::parse("eigenfrequency"), &es)
                .iter()
                .map(|h| h.index)
                .collect::<Vec<_>>(),
            [4]
        );

        // Equal score and equal timestamp tie-break deterministically by descending wf.id regardless of input order
        let mut t1 = entry("Shared title", &[], &[], &[]);
        t1.wf.id = "0000001aa".into();
        t1.wf.touched = "2026-11-28T10:00:00Z".into();
        let mut t2 = entry("Shared title", &[], &[], &[]);
        t2.wf.id = "0000009zz".into();
        t2.wf.touched = "2026-11-28T10:00:00Z".into();
        let hits = search(&Query::parse("shared"), &[t1, t2]);
        assert_eq!(hits.iter().map(|h| h.index).collect::<Vec<_>>(), [1, 0]);
    }
}
