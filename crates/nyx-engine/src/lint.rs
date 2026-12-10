// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Unified geometry and physics pre-solve linting (`lint_project`, `physics_lint`).
//!
//! Wraps [`geom::lint`] findings alongside physics-level checks (`PORT_OR_BC_EMPTY`, `BC_OVERLAP`,
//! `UNASSIGNED_REGION`, `NON_PLANAR_WAVE_PORT`, `PML_TOO_CLOSE`, `LAMBDA_PER_H`) into a deterministic,
//! serializable [`UnifiedLintReport`] with zero-token omission when clean.

use std::collections::{BTreeMap, BTreeSet};

use geom::complex::FaceGeom;
use geom::eval::Evaluated;
use geom::labels::LabelMap;
use geom::math::{dot3, norm3, sub3, Aabb, V3};
use geom::model::{Op, RegionKind, Side};
use geom::select::{EntityKind, Selector};
use nyx_physics::{Applies, BcSpec, Error, LabelResolver, ProblemSpec, Registry};
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};

use crate::project::{build_param_env, resolve_bc_param_exprs, resolve_spec_param_exprs, MeshSettings, Project};

pub use geom::lint::{
    lint_evaluated, LintCode as GeomLintCode, LintFinding as GeomLintFinding, LintOptions,
    LintReport as GeomLintReport, LintSeverity,
};

/// Physics-level pre-solve lint diagnostic codes.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum PhysicsLintCode {
    PortOrBcEmpty,
    BcOverlap,
    UnassignedRegion,
    NonPlanarWavePort,
    PmlTooClose,
    LambdaPerH,
    MaterialOnInactiveDomain,
    UnintentionalInactiveHole,
    InvalidActiveDomains,
    OrphanPmlRegions,
}

impl PhysicsLintCode {
    pub fn as_str(self) -> &'static str {
        match self {
            PhysicsLintCode::PortOrBcEmpty => "PORT_OR_BC_EMPTY",
            PhysicsLintCode::BcOverlap => "BC_OVERLAP",
            PhysicsLintCode::UnassignedRegion => "UNASSIGNED_REGION",
            PhysicsLintCode::NonPlanarWavePort => "NON_PLANAR_WAVE_PORT",
            PhysicsLintCode::PmlTooClose => "PML_TOO_CLOSE",
            PhysicsLintCode::LambdaPerH => "LAMBDA_PER_H",
            PhysicsLintCode::MaterialOnInactiveDomain => "MATERIAL_ON_INACTIVE_DOMAIN",
            PhysicsLintCode::UnintentionalInactiveHole => "UNINTENTIONAL_INACTIVE_HOLE",
            PhysicsLintCode::InvalidActiveDomains => "INVALID_ACTIVE_DOMAINS",
            PhysicsLintCode::OrphanPmlRegions => "ORPHAN_PML_REGIONS",
        }
    }
}

/// Unified lint diagnostic code across geometry (`geom::lint`) and physics (`PhysicsLintCode`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
#[serde(untagged)]
pub enum LintCode {
    Geometry(GeomLintCode),
    Physics(PhysicsLintCode),
}

impl LintCode {
    pub fn as_str(self) -> &'static str {
        match self {
            LintCode::Geometry(c) => match c {
                GeomLintCode::PinchVertex => "PINCH_VERTEX",
                GeomLintCode::GrazingGap => "GRAZING_GAP",
                GeomLintCode::ThinSliver => "THIN_SLIVER",
                GeomLintCode::ExtremeAspect => "EXTREME_ASPECT",
                GeomLintCode::SilentOverlayClip => "SILENT_OVERLAY_CLIP",
                GeomLintCode::DisconnectedRegion => "DISCONNECTED_REGION",
            },
            LintCode::Physics(c) => c.as_str(),
        }
    }
}

impl std::fmt::Display for LintCode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

impl From<GeomLintCode> for LintCode {
    fn from(value: GeomLintCode) -> Self {
        Self::Geometry(value)
    }
}

impl From<PhysicsLintCode> for LintCode {
    fn from(value: PhysicsLintCode) -> Self {
        Self::Physics(value)
    }
}

/// Single unified geometry or physics lint finding.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct LintFinding {
    pub code: LintCode,
    pub severity: LintSeverity,
    pub message: String,
    pub entities: Vec<String>,
    pub xyz: [f64; 3],
    pub measured: f64,
    pub threshold: f64,
    pub suggested_selector: Option<String>,
    pub suggested_fix: String,
}

pub type UnifiedLintFinding = LintFinding;

impl LintFinding {
    pub fn code_label(&self) -> &'static str {
        self.code.as_str()
    }
}

impl From<GeomLintFinding> for LintFinding {
    fn from(f: GeomLintFinding) -> Self {
        Self {
            code: LintCode::Geometry(f.code),
            severity: f.severity,
            message: f.message,
            entities: f.entities,
            xyz: f.xyz,
            measured: f.measured,
            threshold: f.threshold,
            suggested_selector: f.suggested_selector,
            suggested_fix: f.suggested_fix,
        }
    }
}

/// Unified geometry and physics pre-solve lint report.
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct UnifiedLintReport {
    pub findings: Vec<LintFinding>,
}

impl UnifiedLintReport {
    pub fn is_clean(&self) -> bool {
        self.findings.is_empty()
    }

    pub fn from_parts(geom_report: GeomLintReport, physics_findings: Vec<LintFinding>) -> Self {
        let mut findings: Vec<LintFinding> = geom_report.findings.into_iter().map(LintFinding::from).collect();
        findings.extend(physics_findings);
        sort_findings(&mut findings);
        Self { findings }
    }

    pub fn from_geom(geom_report: GeomLintReport) -> Self {
        Self::from_parts(geom_report, Vec::new())
    }

    pub fn critique_text(&self) -> Option<String> {
        if self.findings.is_empty() {
            return None;
        }
        let mut lines = Vec::with_capacity(self.findings.len());
        for f in &self.findings {
            let sev = match f.severity {
                LintSeverity::Info => "info",
                LintSeverity::Warning => "warning",
                LintSeverity::Error => "error",
            };
            let code = f.code_label();
            let sel = f.suggested_selector.as_deref().unwrap_or("-");
            lines.push(format!(
                "[{sev}] {code}: {} | entities=[{}] | xyz=({:.6e}, {:.6e}, {:.6e}) | measured={:.6e} threshold={:.6e} | selector={sel} | fix: {}",
                f.message,
                f.entities.join(", "),
                f.xyz[0],
                f.xyz[1],
                f.xyz[2],
                f.measured,
                f.threshold,
                f.suggested_fix
            ));
        }
        Some(lines.join("\n"))
    }
}

fn sort_findings(findings: &mut [LintFinding]) {
    findings.sort_by(|a, b| {
        b.severity
            .cmp(&a.severity)
            .then_with(|| a.code.cmp(&b.code))
            .then_with(|| a.entities.cmp(&b.entities))
            .then_with(|| a.xyz[0].total_cmp(&b.xyz[0]))
            .then_with(|| a.xyz[1].total_cmp(&b.xyz[1]))
            .then_with(|| a.xyz[2].total_cmp(&b.xyz[2]))
            .then_with(|| a.message.cmp(&b.message))
    });
}

/// Inserts `"lint"` and `"critique"` keys into `obj` ONLY when `report` has findings.
pub fn attach_lint_json(obj: &mut Map<String, Value>, report: &UnifiedLintReport) {
    if let Some(critique) = report.critique_text() {
        if let Ok(val) = serde_json::to_value(report) {
            obj.insert("lint".into(), val);
            obj.insert("critique".into(), Value::String(critique));
        }
    }
}

/// Derives geometry [`LintOptions`] from project mesh settings.
pub fn lint_options_for_project(project: &Project, _ev: &Evaluated) -> LintOptions {
    let gap_cells_active =
        project.mesh.gap_cells.is_some() || project.mesh_by_physics.values().any(|m| m.gap_cells.is_some());
    LintOptions { gap_cells_active, size_regions: Vec::new() }
}

/// Runs both geometry lint ([`geom::lint::lint_evaluated`]) and physics lint ([`physics_lint`]).
pub fn lint_project(
    project: &Project,
    ev: &Evaluated,
    registry: &Registry,
    library: Option<&femcore::material::Library>,
    opts: &LintOptions,
) -> UnifiedLintReport {
    let geom_report = lint_evaluated(ev, opts);
    let phys_findings = physics_lint(project, ev, registry, library);
    UnifiedLintReport::from_parts(geom_report, phys_findings)
}

struct LabelsOnly<'a>(&'a LabelMap);

impl LabelResolver for LabelsOnly<'_> {
    fn domains(&self, region: &str) -> Result<Vec<i32>, Error> {
        crate::meshing::resolve_domains(self.0, region)
    }
    fn boundaries(&self, s: &str) -> Result<Vec<i32>, Error> {
        Ok(self.0.boundary(s))
    }
}

const SWEEP_MIN_SYNTH_LABEL: i32 = -1001;
const SWEEP_MAX_SYNTH_LABEL: i32 = -1002;
const SHEET_EDGE_SYNTH_BASE: i32 = -2000;

struct ResolvedBcTarget {
    labels: Vec<i32>,
    label_names: BTreeMap<i32, String>,
    face_ids: Vec<u32>,
    xyz: Option<V3>,
    dest_empty: Option<String>,
}

fn facet_center(ev: &Evaluated, fi: u32) -> V3 {
    let cx = ev.complex();
    if cx.dim == 3 {
        if let Some(f) = cx.faces.get(fi as usize) {
            let p = cx.facet_project(fi, f.bbox.center());
            if p.iter().all(|x| x.is_finite()) {
                return p;
            }
            return f.bbox.center();
        }
    } else if let Some(ed) = cx.edges.get(fi as usize) {
        return cx.wv(cx.edge_point(fi, 0.5 * (ed.t0 + ed.t1)));
    }
    ev.bounds().center()
}

fn region_witness(ev: &Evaluated, ri: u32) -> V3 {
    let cx = ev.complex();
    cx.regions.get(ri as usize).map_or_else(|| ev.bounds().center(), |r| r.bbox.center())
}

fn resolve_boundary_target_details(
    s: &str,
    ev: &Evaluated,
    labels: &LabelMap,
    mesh: &MeshSettings,
) -> (Vec<i32>, BTreeMap<i32, String>, Vec<u32>, Option<V3>) {
    let cx = ev.complex();
    let s = s.trim();
    if s.is_empty() {
        return (Vec::new(), BTreeMap::new(), Vec::new(), None);
    }

    if mesh.sweep.is_some() {
        let (lo, hi) = crate::meshing::sweep_end_names(mesh.resolved_sweep_axis());
        if s == lo {
            let mut names = BTreeMap::new();
            names.insert(SWEEP_MIN_SYNTH_LABEL, lo.to_string());
            return (vec![SWEEP_MIN_SYNTH_LABEL], names, Vec::new(), Some(ev.bounds().center()));
        }
        if s == hi {
            let mut names = BTreeMap::new();
            names.insert(SWEEP_MAX_SYNTH_LABEL, hi.to_string());
            return (vec![SWEEP_MAX_SYNTH_LABEL], names, Vec::new(), Some(ev.bounds().center()));
        }
    }

    if cx.dim == 3 {
        if let Some((idx, _)) = cx.sheet_names().iter().enumerate().find(|(_, sh)| format!("{sh}:edge") == s) {
            let synth = SHEET_EDGE_SYNTH_BASE - idx as i32;
            let mut names = BTreeMap::new();
            names.insert(synth, s.to_string());
            let xyz = Selector::parse(s)
                .ok()
                .and_then(|sel| ev.resolve(&sel).ok())
                .and_then(|r| r.set.ids.first().copied())
                .and_then(|eid| cx.edges3.get(eid as usize).map(|e| e.bbox.center()))
                .unwrap_or_else(|| ev.bounds().center());
            return (vec![synth], names, Vec::new(), Some(xyz));
        }
    }

    let mut named = labels.boundary(s);
    if named.is_empty() {
        if let Some((lhs, rhs)) = s.split_once('|') {
            if !lhs.contains('(') && !rhs.contains('(') && !lhs.contains('|') && !rhs.contains('|') {
                let swapped = format!("{}|{}", rhs.trim(), lhs.trim());
                named = labels.boundary(&swapped);
            }
        }
    }
    if !named.is_empty() {
        let mut names = BTreeMap::new();
        let mut fids = Vec::new();
        for &id in &named {
            let bname = labels.name_of_boundary(id).unwrap_or(s).to_string();
            names.insert(id, bname);
            fids.extend(labels.edges_of_label(id));
        }
        fids.sort_unstable();
        fids.dedup();
        let xyz = fids.first().map(|&fi| facet_center(ev, fi));
        return (named, names, fids, xyz);
    }

    let Ok(sel) = Selector::parse(s) else {
        return (Vec::new(), BTreeMap::new(), Vec::new(), None);
    };
    let Ok(r) = ev.resolve(&sel) else {
        return (Vec::new(), BTreeMap::new(), Vec::new(), None);
    };
    match r.set.kind {
        EntityKind::Regions => {
            let mut lbls = Vec::new();
            let mut names = BTreeMap::new();
            let mut first_xyz = None;
            for &ri in &r.set.ids {
                if let Some(d) = labels.domains.get(ri as usize) {
                    lbls.push(d.id);
                    names.insert(d.id, d.name.clone());
                    if first_xyz.is_none() {
                        first_xyz = Some(region_witness(ev, d.region));
                    }
                }
            }
            lbls.sort_unstable();
            lbls.dedup();
            (lbls, names, Vec::new(), first_xyz)
        }
        EntityKind::Vertices => (Vec::new(), BTreeMap::new(), Vec::new(), None),
        EntityKind::Edges if cx.dim == 3 => (Vec::new(), BTreeMap::new(), Vec::new(), None),
        EntityKind::Faces | EntityKind::Edges => {
            let mut lbls = Vec::new();
            let mut names = BTreeMap::new();
            let mut fids = Vec::new();
            for &fi in &r.set.ids {
                if let Some(id) = labels.label_of_edge(fi) {
                    lbls.push(id);
                    names.entry(id).or_insert_with(|| labels.name_of_boundary(id).unwrap_or(s).to_string());
                    fids.push(fi);
                }
            }
            lbls.sort_unstable();
            lbls.dedup();
            fids.sort_unstable();
            fids.dedup();
            let xyz = fids.first().map(|&fi| facet_center(ev, fi));
            (lbls, names, fids, xyz)
        }
    }
}

fn resolve_bc(
    bc: &BcSpec,
    applies: Applies,
    ev: &Evaluated,
    labels: &LabelMap,
    mesh: &MeshSettings,
) -> ResolvedBcTarget {
    match applies {
        Applies::Domain => match crate::meshing::resolve_domains(labels, bc.on.trim()) {
            Ok(ids) if !ids.is_empty() => {
                let mut names = BTreeMap::new();
                let mut first_xyz = None;
                for &id in &ids {
                    if let Some(d) = labels.domains.iter().find(|d| d.id == id) {
                        names.insert(id, d.name.clone());
                        if first_xyz.is_none() {
                            first_xyz = Some(region_witness(ev, d.region));
                        }
                    }
                }
                ResolvedBcTarget {
                    labels: ids,
                    label_names: names,
                    face_ids: Vec::new(),
                    xyz: first_xyz,
                    dest_empty: None,
                }
            }
            _ => ResolvedBcTarget {
                labels: Vec::new(),
                label_names: BTreeMap::new(),
                face_ids: Vec::new(),
                xyz: None,
                dest_empty: None,
            },
        },
        Applies::Boundary => {
            let (lbls, names, fids, xyz) = resolve_boundary_target_details(&bc.on, ev, labels, mesh);
            let mut dest_empty = None;
            if bc.kind == "periodic" {
                if let Some(dest) = bc.params.get("dest").and_then(Value::as_str) {
                    let (d_lbls, _, _, _) = resolve_boundary_target_details(dest, ev, labels, mesh);
                    if d_lbls.is_empty() {
                        dest_empty = Some(dest.trim().to_string());
                    }
                }
            }
            ResolvedBcTarget { labels: lbls, label_names: names, face_ids: fids, xyz, dest_empty }
        }
    }
}

fn bc_incompatible(physics: &str, a: &BcSpec, b: &BcSpec) -> bool {
    let ak = a.kind.as_str();
    let bk = b.kind.as_str();
    match physics {
        "ems" => {
            let is_ems_excl = |k: &str| {
                matches!(
                    k,
                    "pec"
                        | "pmc"
                        | "symmetry"
                        | "surface_impedance"
                        | "waveport"
                        | "lumped_port"
                        | "lumped_jj"
                        | "diffraction_port"
                        | "periodic"
                        | "sheet_2d"
                )
            };
            let is_port = |k: &str| matches!(k, "waveport" | "lumped_port" | "lumped_jj" | "diffraction_port");
            is_ems_excl(ak) && is_ems_excl(bk) && (ak != bk || (is_port(ak) && is_port(bk)))
        }
        "dfs" => {
            let is_elec_dir =
                |k: &str| matches!(k, "ground" | "potential" | "voltage" | "terminal" | "floating_potential");
            let is_elec_neu = |k: &str| matches!(k, "surface_charge" | "current_density" | "open" | "far_field");
            let is_elec = |k: &str| is_elec_dir(k) || is_elec_neu(k);
            let is_therm_dir = |k: &str| k == "temperature";
            let is_therm_neu = |k: &str| matches!(k, "flux" | "convection" | "radiation" | "far_field");
            let is_mag = |k: &str| matches!(k, "ground" | "london_sheet" | "current_terminal");

            if is_elec(ak) && is_elec(bk) && ak != bk && (is_elec_dir(ak) || is_elec_dir(bk)) {
                return true;
            }
            if (ak == "terminal" && bk == "terminal") || (ak == "current_terminal" && bk == "current_terminal") {
                return true;
            }
            if (is_therm_dir(ak) && is_therm_neu(bk)) || (is_therm_neu(ak) && is_therm_dir(bk)) {
                return true;
            }
            if is_mag(ak) && is_mag(bk) && (ak == "ground" || bk == "ground") && ak != bk {
                return true;
            }
            false
        }
        "sms" => {
            let is_mech = |k: &str| matches!(k, "fixed" | "load" | "low_reflecting" | "symmetry");
            let is_elec_dir = |k: &str| matches!(k, "ground" | "potential" | "terminal" | "floating_potential");
            let is_elec = |k: &str| is_elec_dir(k) || k == "surface_charge";

            // Mechanical vs electrical BCs on the same piezoelectric electrode are physically compatible.
            if is_mech(ak) && is_mech(bk) && ak != bk {
                return matches!(
                    (ak, bk),
                    ("fixed", "load")
                        | ("load", "fixed")
                        | ("fixed", "low_reflecting")
                        | ("low_reflecting", "fixed")
                        | ("load", "low_reflecting")
                        | ("low_reflecting", "load")
                        | ("symmetry", "load")
                        | ("load", "symmetry")
                        | ("symmetry", "low_reflecting")
                        | ("low_reflecting", "symmetry")
                );
            }
            if is_elec(ak)
                && is_elec(bk)
                && (ak != bk && (is_elec_dir(ak) || is_elec_dir(bk)) || (ak == "terminal" && bk == "terminal"))
            {
                return true;
            }
            false
        }
        _ => ak != bk,
    }
}

fn ems_wavelength_m(project: &Project, ems: &ProblemSpec) -> Option<f64> {
    let resolved = resolve_spec_param_exprs(&project.geometry, ems).unwrap_or_else(|_| ems.clone());
    if let Some(w) =
        resolved.study.params.get("wavelength").and_then(Value::as_f64).filter(|&w| w > 0.0 && w.is_finite())
    {
        return Some(w);
    }
    let freq = ["freq", "frequency", "f_search", "f0", "f_max"]
        .iter()
        .filter_map(|k| resolved.study.params.get(*k).and_then(Value::as_f64))
        .find(|&f| f > 0.0 && f.is_finite())
        .or_else(|| {
            resolved.study.params.get("freqs_hz").and_then(Value::as_array).and_then(|arr| {
                arr.iter().filter_map(Value::as_f64).filter(|&f| f > 0.0 && f.is_finite()).reduce(f64::max)
            })
        });
    freq.map(|f| femcore::optical::C0 / f)
}

fn is_face_curved_3d(ev: &Evaluated, fi: u32) -> bool {
    let cx = ev.complex();
    if cx.facet_radius(fi).is_some() {
        return true;
    }
    if let Some(c3) = ev.complex3() {
        if let Some(surf) = c3.surface_of(fi) {
            return surf.kind_name() != "plane";
        }
    }
    !matches!(cx.faces.get(fi as usize).map(|f| &f.geom), Some(FaceGeom::Cap { .. } | FaceGeom::Planar { .. }))
}

fn check_waveport_planarity(
    ev: &Evaluated,
    bc: &BcSpec,
    face_ids: &[u32],
    physics: &str,
    findings: &mut Vec<LintFinding>,
) {
    if ev.complex().dim != 3 || face_ids.is_empty() {
        return;
    }
    let cx = ev.complex();
    let mut normals: Vec<V3> = Vec::new();
    let mut curved_count = 0usize;
    let mut centers: Vec<V3> = Vec::with_capacity(face_ids.len());

    for &fi in face_ids {
        if is_face_curved_3d(ev, fi) {
            curved_count += 1;
        }
        if let Some(f) = cx.faces.get(fi as usize) {
            centers.push(f.bbox.center());
        }
        for n in ev.facet_normals(fi) {
            let ln = norm3(n);
            if ln > 1e-15 && n.iter().all(|x| x.is_finite()) {
                normals.push([n[0] / ln, n[1] / ln, n[2] / ln]);
            }
        }
    }
    if normals.is_empty() {
        return;
    }

    let n0 = normals[0];
    let mut min_dot = 1.0_f64;
    for &n in &normals[1..] {
        let d = dot3(n0, n).clamp(-1.0, 1.0);
        if d < min_dot {
            min_dot = d;
        }
    }
    let angle_dev = min_dot.clamp(-1.0, 1.0).acos();
    let normal_nonplanar = (1.0 - min_dot) > 1e-8 || angle_dev > 1e-4;

    let diag = ev.bounds().diagonal().max(1e-30);
    let mut max_oop = 0.0_f64;
    if let Some(&p0) = centers.first() {
        for &p in &centers[1..] {
            let oop = dot3(sub3(p, p0), n0).abs();
            if oop > max_oop {
                max_oop = oop;
            }
        }
    }
    let multi_curved = face_ids.len() > 1 && curved_count >= 1;
    let multi_noncoplanar = face_ids.len() > 1 && max_oop > 1e-6 * diag;

    if normal_nonplanar || multi_curved || multi_noncoplanar {
        let measured = if normal_nonplanar { angle_dev } else { max_oop / diag };
        let threshold = if normal_nonplanar { 1e-4 } else { 1e-6 };
        let xyz = centers.first().copied().unwrap_or_else(|| ev.bounds().center());
        findings.push(LintFinding {
            code: PhysicsLintCode::NonPlanarWavePort.into(),
            severity: LintSeverity::Error,
            message: format!(
                "{physics} waveport '{}' on '{}' is not planar (normal deviation {:.3e} rad, {} face(s), {} curved)",
                bc.params.get("name").and_then(Value::as_str).unwrap_or("waveport"),
                bc.on,
                angle_dev,
                face_ids.len(),
                curved_count
            ),
            entities: vec![bc.on.clone()],
            xyz,
            measured,
            threshold,
            suggested_selector: Some(bc.on.clone()),
            suggested_fix: "Restrict the waveport condition `on` selector to a single flat planar cross-section face"
                .to_string(),
        });
    }
}

/// Evaluates physics-level pre-solve lint rules (`PORT_OR_BC_EMPTY`, `BC_OVERLAP`, `UNASSIGNED_REGION`,
/// `NON_PLANAR_WAVE_PORT`, `PML_TOO_CLOSE`, `LAMBDA_PER_H`).
pub fn physics_lint(
    project: &Project,
    ev: &Evaluated,
    registry: &Registry,
    library: Option<&femcore::material::Library>,
) -> Vec<LintFinding> {
    let mut findings = Vec::new();
    if ev.complex.is_none() || project.geometry.features.is_empty() {
        return findings;
    }
    let Ok(labels) = ev.label_map() else {
        return findings;
    };
    let has_overlay = project.geometry.features.iter().any(|f| !f.suppressed && matches!(f.op, Op::Overlay { .. }));

    for spec in &project.physics {
        let phys = spec.physics.as_str();
        let phys_desc = registry.get(phys);
        let mesh = project.mesh_for(phys);

        if mesh.active_domains.is_some() {
            match crate::meshing::audit_active_domains(ev, &labels, mesh, spec) {
                Ok(issues) => {
                    for issue in issues {
                        let code = match issue.kind {
                            crate::meshing::ActiveDomainIssueKind::MaterialOnInactive => {
                                PhysicsLintCode::MaterialOnInactiveDomain
                            }
                            crate::meshing::ActiveDomainIssueKind::UnintentionalHole => {
                                PhysicsLintCode::UnintentionalInactiveHole
                            }
                        };
                        findings.push(LintFinding {
                            code: code.into(),
                            severity: LintSeverity::Error,
                            message: issue.message,
                            entities: issue.entities,
                            xyz: issue.xyz,
                            measured: 1.0,
                            threshold: 0.0,
                            suggested_selector: None,
                            suggested_fix: issue.suggested_fix,
                        });
                    }
                }
                Err(e) => {
                    findings.push(LintFinding {
                        code: PhysicsLintCode::InvalidActiveDomains.into(),
                        severity: LintSeverity::Error,
                        message: e.to_string(),
                        entities: mesh.active_domains.clone().unwrap_or_default(),
                        xyz: ev.bounds().center(),
                        measured: 0.0,
                        threshold: 1.0,
                        suggested_selector: None,
                        suggested_fix:
                            "Check `geometry_names` for valid region names in `active_domains` and `exclude_domains`"
                                .to_string(),
                    });
                }
            }
        }

        if !ev.pml_regions().is_empty() && !spec.auto_pml {
            for w in crate::pml::audit_orphan_pml_regions_for_mesh(ev, spec, phys, mesh.active_domains.as_deref()) {
                if w.severity == nyx_physics::DiagnosticSeverity::Error {
                    findings.push(LintFinding {
                        code: PhysicsLintCode::OrphanPmlRegions.into(),
                        severity: LintSeverity::Error,
                        message: w.message,
                        entities: vec![phys.to_string()],
                        xyz: ev.bounds().center(),
                        measured: 0.0,
                        threshold: 1.0,
                        suggested_selector: None,
                        suggested_fix: format!(
                            "Call `add_pml_conditions(physics=\"{phys}\", auto_scale=True)` or set `allow_orphan_pml = true`."
                        ),
                    });
                }
            }
        }

        let mut resolved_bcs: Vec<(usize, &BcSpec, Applies, ResolvedBcTarget)> = Vec::with_capacity(spec.bcs.len());
        for (idx, bc) in spec.bcs.iter().enumerate() {
            let applies = phys_desc
                .and_then(|p| p.bc_kinds().into_iter().find(|k| k.kind == bc.kind))
                .map_or(Applies::Boundary, |k| k.applies);
            let target = resolve_bc(bc, applies, ev, &labels, mesh);

            if has_overlay && target.labels.is_empty() {
                findings.push(LintFinding {
                    code: PhysicsLintCode::PortOrBcEmpty.into(),
                    severity: LintSeverity::Error,
                    message: format!(
                        "{phys} condition '{}' (`on = '{}'{} `) resolved to 0 {}",
                        bc.kind,
                        bc.on,
                        if bc.kind == "periodic" { ", ..." } else { "" },
                        if applies == Applies::Domain { "domains" } else { "boundaries" }
                    )
                    .replace("` )", "`)"),
                    entities: vec![bc.on.clone()],
                    xyz: ev.bounds().center(),
                    measured: 0.0,
                    threshold: 1.0,
                    suggested_selector: None,
                    suggested_fix: "Check `geometry_names` for valid region/boundary names or fix the `on` selector"
                        .to_string(),
                });
            } else if has_overlay {
                if let Some(dest) = &target.dest_empty {
                    findings.push(LintFinding {
                        code: PhysicsLintCode::PortOrBcEmpty.into(),
                        severity: LintSeverity::Error,
                        message: format!(
                            "{phys} periodic condition on '{}' has destination `dest = '{dest}'` resolving to 0 boundaries",
                            bc.on
                        ),
                        entities: vec![bc.on.clone(), dest.clone()],
                        xyz: target.xyz.unwrap_or_else(|| ev.bounds().center()),
                        measured: 0.0,
                        threshold: 1.0,
                        suggested_selector: Some(bc.on.clone()),
                        suggested_fix: "Update `dest` to match an existing paired boundary name or selector"
                            .to_string(),
                    });
                }
            }

            if bc.kind == "waveport" {
                let skip_swept_cap = mesh.sweep.is_some() && {
                    let (lo, hi) = crate::meshing::sweep_end_names(mesh.resolved_sweep_axis());
                    let t = bc.on.trim();
                    t == lo || t == hi
                };
                if !skip_swept_cap && !target.face_ids.is_empty() {
                    check_waveport_planarity(ev, bc, &target.face_ids, phys, &mut findings);
                }
            }

            resolved_bcs.push((idx, bc, applies, target));
        }

        // BC_OVERLAP within the same physics on overlapping boundary labels
        for (i, (_, bc_a, app_a, tgt_a)) in resolved_bcs.iter().enumerate() {
            if *app_a != Applies::Boundary || tgt_a.labels.is_empty() {
                continue;
            }
            for (_, bc_b, app_b, tgt_b) in &resolved_bcs[i + 1..] {
                if *app_b != Applies::Boundary || tgt_b.labels.is_empty() {
                    continue;
                }
                if !bc_incompatible(phys, bc_a, bc_b) {
                    continue;
                }
                let set_b: BTreeSet<i32> = tgt_b.labels.iter().copied().collect();
                let overlap: Vec<i32> = tgt_a.labels.iter().copied().filter(|id| set_b.contains(id)).collect();
                if overlap.is_empty() {
                    continue;
                }
                let mut entities: Vec<String> = overlap
                    .iter()
                    .filter_map(|id| tgt_a.label_names.get(id).or_else(|| tgt_b.label_names.get(id)).cloned())
                    .collect();
                if entities.is_empty() {
                    entities.push(bc_a.on.clone());
                    if bc_b.on != bc_a.on {
                        entities.push(bc_b.on.clone());
                    }
                }
                entities.sort();
                entities.dedup();
                let xyz = tgt_a.xyz.or(tgt_b.xyz).unwrap_or_else(|| ev.bounds().center());
                findings.push(LintFinding {
                    code: PhysicsLintCode::BcOverlap.into(),
                    severity: LintSeverity::Error,
                    message: format!(
                        "{phys} has incompatible conditions '{}' (on '{}') and '{}' (on '{}') overlapping on boundary {}",
                        bc_a.kind,
                        bc_a.on,
                        bc_b.kind,
                        bc_b.on,
                        entities.join(", ")
                    ),
                    entities,
                    xyz,
                    measured: overlap.len() as f64,
                    threshold: 0.0,
                    suggested_selector: Some(bc_a.on.clone()),
                    suggested_fix: "Separate the conflicting boundary conditions onto disjoint boundaries or remove one"
                        .to_string(),
                });
            }
        }

        // UNASSIGNED_REGION when spec.materials has partial assignments
        if has_overlay && !spec.materials.is_empty() {
            let mut assigned: BTreeSet<i32> = BTreeSet::new();
            for pat in spec.materials.keys() {
                if let Ok(ids) = crate::meshing::resolve_domains(&labels, pat) {
                    assigned.extend(ids);
                }
            }

            let mut excluded: BTreeSet<i32> = BTreeSet::new();
            for d in &labels.domains {
                if matches!(d.kind, RegionKind::Hole | RegionKind::Void)
                    || ev.complex().regions.get(d.region as usize).is_some_and(|r| r.measure <= 0.0)
                {
                    excluded.insert(d.id);
                }
            }
            if let Some(inact) = spec.params.get("inactive").and_then(Value::as_array) {
                for pat in inact.iter().filter_map(Value::as_str) {
                    if let Ok(ids) = crate::meshing::resolve_domains(&labels, pat) {
                        excluded.extend(ids);
                    }
                }
            }
            if let Some(active) = &mesh.active_domains {
                let mut keep: BTreeSet<i32> = BTreeSet::new();
                for pat in active {
                    if let Ok(ids) = crate::meshing::resolve_domains(&labels, pat) {
                        keep.extend(ids);
                    }
                }
                for d in &labels.domains {
                    if !keep.contains(&d.id) {
                        excluded.insert(d.id);
                    }
                }
            }
            for pat in mesh.exclude_domains.iter().chain(spec.exclude_domains.iter()) {
                if let Ok(ids) = crate::meshing::resolve_domains(&labels, pat) {
                    excluded.extend(ids);
                }
            }
            for bc in spec.bcs.iter().filter(|b| b.kind == "conductor") {
                if let Ok(ids) = crate::meshing::resolve_domains(&labels, bc.on.trim()) {
                    excluded.extend(ids);
                }
            }

            for d in &labels.domains {
                if !excluded.contains(&d.id) && !assigned.contains(&d.id) {
                    findings.push(LintFinding {
                        code: PhysicsLintCode::UnassignedRegion.into(),
                        severity: LintSeverity::Warning,
                        message: format!(
                            "{phys} has partial material assignments and region '{}' has no material assigned",
                            d.name
                        ),
                        entities: vec![d.name.clone()],
                        xyz: region_witness(ev, d.region),
                        measured: 0.0,
                        threshold: 1.0,
                        suggested_selector: Some(format!("region({})", d.name)),
                        suggested_fix: format!(
                            "Assign a material with `set_material(physics=\"{phys}\", region=\"{}\", ...)` or mark inactive",
                            d.name
                        ),
                    });
                }
            }
        }
    }

    // EMS wavelength-dependent checks: PML_TOO_CLOSE and LAMBDA_PER_H
    if let Some(ems) = project.spec("ems") {
        let resolved_ems = resolve_spec_param_exprs(&project.geometry, ems).unwrap_or_else(|_| ems.clone());
        if let Some(lam) = ems_wavelength_m(project, &resolved_ems) {
            let resolver = LabelsOnly(&labels);
            let mut ctx = nyx_physics::Ctx::new(&resolver);
            ctx.library = library.cloned().map(std::sync::Arc::new);
            ctx.wavelength = Some(lam);
            ctx.frequency = Some(femcore::optical::C0 / lam);
            let props = registry.get("ems").map(|p| p.properties()).unwrap_or_default();

            let mut resolved_bcs_ems = resolved_ems.clone();
            if let Ok(env) = build_param_env(&project.geometry, &resolved_ems.study.params, &resolved_ems.params) {
                resolved_bcs_ems.bcs = resolved_ems
                    .bcs
                    .iter()
                    .map(|b| resolve_bc_param_exprs(&env, b, false).unwrap_or_else(|_| b.clone()))
                    .collect();
            }
            let mats = nyx_physics::decode::materials_by_label(&resolved_bcs_ems, &ctx, &props).ok();

            let domain_eps_mu = |id: i32| -> (f64, f64) {
                let Some(m) = mats.as_ref() else {
                    return (1.0, 1.0);
                };
                let eps = m
                    .get(id, "eps_r")
                    .or_else(|| m.get(id, "n").map(|n| n * n))
                    .or_else(|| {
                        m.aniso.get(&id).and_then(|a| a.permittivity.as_ref()).map(|p| match *p {
                            femcore::material::Tensor::Uniaxial { perp, par } => perp.max(par),
                            femcore::material::Tensor::Diagonal { x, y, z } => x.max(y).max(z),
                            femcore::material::Tensor::Symmetric { xx, yy, zz, .. } => xx.max(yy).max(zz),
                        })
                    })
                    .unwrap_or(1.0);
                let mu = m.get(id, "mu_r").unwrap_or(1.0);
                (eps.max(1e-12), mu.max(1e-12))
            };

            let ems_mesh = project.mesh_for("ems");
            let mut active_keep: Option<BTreeSet<i32>> = None;
            if let Some(active) = &ems_mesh.active_domains {
                let mut k = BTreeSet::new();
                for pat in active {
                    if let Ok(ids) = crate::meshing::resolve_domains(&labels, pat) {
                        k.extend(ids);
                    }
                }
                active_keep = Some(k);
            }

            let mut n_max = 1.0_f64;
            let mut peak_region: Option<(String, u32)> = None;
            let mut peak_n = 1.0_f64;
            for d in &labels.domains {
                if matches!(d.kind, RegionKind::Hole | RegionKind::Void) {
                    continue;
                }
                if active_keep.as_ref().is_some_and(|k| !k.contains(&d.id)) {
                    continue;
                }
                let (eps, mu) = domain_eps_mu(d.id);
                let n_dom = (eps * mu).sqrt().max(1.0);
                if n_dom > n_max {
                    n_max = n_dom;
                }
                if d.kind == RegionKind::Material && n_dom >= peak_n {
                    peak_n = n_dom;
                    peak_region = Some((d.name.clone(), d.region));
                }
            }

            // LAMBDA_PER_H check
            let h_limit = lam / (4.0 * n_max);
            if ems_mesh.h > h_limit {
                let (entities, xyz, sel) = match peak_region {
                    Some((name, ri)) => (vec![name.clone()], region_witness(ev, ri), Some(format!("region({name})"))),
                    None => (Vec::new(), ev.bounds().center(), None),
                };
                findings.push(LintFinding {
                    code: PhysicsLintCode::LambdaPerH.into(),
                    severity: LintSeverity::Warning,
                    message: format!(
                        "ems mesh.h ({:.3e} m) exceeds lambda/(4*n_max) ({:.3e} m; lambda={:.3e} m, n_max={n_max:.3})",
                        ems_mesh.h, h_limit, lam
                    ),
                    entities,
                    xyz,
                    measured: ems_mesh.h,
                    threshold: h_limit,
                    suggested_selector: sel,
                    suggested_fix:
                        "Reduce mesh.h below lambda / (4 * n_max), enable physics_sizing=true, or add local Op::Size"
                            .to_string(),
                });
            }

            // PML_TOO_CLOSE check (< lambda / 4)
            let mut pml_dom_ids: BTreeSet<i32> =
                labels.domains.iter().filter(|d| d.kind == RegionKind::Pml).map(|d| d.id).collect();
            for bc in resolved_ems.bcs.iter().filter(|b| b.kind == "pml") {
                if let Ok(ids) = crate::meshing::resolve_domains(&labels, &bc.on) {
                    pml_dom_ids.extend(ids);
                }
            }
            let has_pml_op = project.geometry.features.iter().any(|f| !f.suppressed && matches!(f.op, Op::Pml { .. }));

            if !pml_dom_ids.is_empty() || has_pml_op {
                let pml_domains: Vec<&geom::labels::DomainLabel> =
                    labels.domains.iter().filter(|d| pml_dom_ids.contains(&d.id)).collect();
                let req_gap = 0.25 * lam;

                let phys_bounds = ev
                    .complex()
                    .regions
                    .iter()
                    .enumerate()
                    .filter(|(ri, _)| {
                        labels
                            .domains
                            .iter()
                            .find(|d| d.region == *ri as u32)
                            .is_some_and(|d| !pml_dom_ids.contains(&d.id))
                    })
                    .map(|(_, r)| r.bbox)
                    .fold(None::<Aabb>, |acc, b| match acc {
                        None => Some(b),
                        Some(a) => Some(a.union(&b)),
                    });

                let dim = project.geometry.dim;
                let axes: &[usize] = if dim == 2 { &[0, 2] } else { &[0, 1, 2] };
                let active_pml_sides: Vec<(usize, bool)> = if has_pml_op && pml_domains.is_empty() {
                    let mut s_out = Vec::new();
                    for f in &project.geometry.features {
                        if f.suppressed {
                            continue;
                        }
                        if let Op::Pml { sides, .. } = &f.op {
                            if sides.is_empty() {
                                for &ax in axes {
                                    s_out.push((ax, false));
                                    s_out.push((ax, true));
                                }
                            } else {
                                for side in sides {
                                    let pair = match side {
                                        Side::XMin => (0, false),
                                        Side::XMax => (0, true),
                                        Side::YMin => (1, false),
                                        Side::YMax => (1, true),
                                        Side::ZMin => (2, false),
                                        Side::ZMax => (2, true),
                                    };
                                    if axes.contains(&pair.0) {
                                        s_out.push(pair);
                                    }
                                }
                            }
                        }
                    }
                    s_out
                } else {
                    Vec::new()
                };

                let mut regions_with_own_pml: BTreeSet<u32> = BTreeSet::new();
                for p in &pml_domains {
                    if let Some(pid) = ev.complex().regions.get(p.region as usize).and_then(|r| r.parent) {
                        regions_with_own_pml.insert(pid);
                    }
                    if let Some((stem, _)) = p.name.split_once(".pml") {
                        for d in &labels.domains {
                            if d.name == stem {
                                regions_with_own_pml.insert(d.region);
                            }
                        }
                    }
                }

                for d in &labels.domains {
                    if pml_dom_ids.contains(&d.id) || !matches!(d.kind, RegionKind::Material) {
                        continue;
                    }
                    let (eps, _) = domain_eps_mu(d.id);
                    if eps <= 1.5 {
                        continue;
                    }
                    let extends_into_pml = regions_with_own_pml.contains(&d.region);
                    let mut best: Option<(f64, String, V3)> = None;
                    let sel_core = Selector::Region(d.name.clone());
                    for p in &pml_domains {
                        let parent_match =
                            ev.complex().regions.get(p.region as usize).and_then(|r| r.parent).is_some_and(|pid| {
                                pid == d.region
                                    || ev.complex().regions.get(pid as usize).is_some_and(|pr| pr.name == d.name)
                            });
                        let has_facets = if ev.complex().dim == 2 {
                            ev.complex().edges.iter().any(|e| e.left == Some(p.region) || e.right == Some(p.region))
                        } else {
                            ev.complex().faces.iter().any(|f| f.first == Some(p.region) || f.second == Some(p.region))
                        };
                        let radial_bc_spec = resolved_ems.bcs.iter().find(|b| {
                            b.kind == "pml"
                                && matches!(
                                    b.params.get("coord").and_then(Value::as_str),
                                    Some("cylindrical" | "spherical")
                                )
                                && crate::meshing::resolve_domains(&labels, &b.on).is_ok_and(|ids| ids.contains(&p.id))
                        });
                        let is_radial_pml = p.name.contains("pml_radial")
                            || p.name.contains("pml_spherical")
                            || radial_bc_spec.is_some();
                        if !has_facets && is_radial_pml {
                            if let Some(bc_p) = radial_bc_spec {
                                if let Some(r_in) = bc_p.params.get("r_in").and_then(Value::as_f64) {
                                    let is_spherical =
                                        bc_p.params.get("coord").and_then(Value::as_str) == Some("spherical");
                                    let center = bc_p
                                        .params
                                        .get("center")
                                        .and_then(Value::as_array)
                                        .filter(|a| a.len() >= 3)
                                        .map(|a| {
                                            [
                                                a[0].as_f64().unwrap_or(0.0),
                                                a[1].as_f64().unwrap_or(0.0),
                                                a[2].as_f64().unwrap_or(0.0),
                                            ]
                                        })
                                        .unwrap_or([0.0, 0.0, 0.0]);
                                    let axis_raw = bc_p
                                        .params
                                        .get("axis")
                                        .and_then(Value::as_array)
                                        .filter(|a| a.len() >= 3)
                                        .map(|a| {
                                            [
                                                a[0].as_f64().unwrap_or(0.0),
                                                a[1].as_f64().unwrap_or(1.0),
                                                a[2].as_f64().unwrap_or(0.0),
                                            ]
                                        })
                                        .unwrap_or([0.0, 1.0, 0.0]);
                                    let axis_len = norm3(axis_raw).max(1e-12);
                                    let axis_u =
                                        [axis_raw[0] / axis_len, axis_raw[1] / axis_len, axis_raw[2] / axis_len];
                                    let mut r_max = 0.0_f64;
                                    let mut witness = ev
                                        .complex()
                                        .regions
                                        .get(d.region as usize)
                                        .map_or([0.0; 3], |r| r.bbox.center());
                                    let mut consider = |pt: V3| {
                                        let dv = sub3(pt, center);
                                        let r = if is_spherical {
                                            norm3(dv)
                                        } else {
                                            let proj = dot3(dv, axis_u);
                                            let perp = sub3(dv, [axis_u[0] * proj, axis_u[1] * proj, axis_u[2] * proj]);
                                            norm3(perp)
                                        };
                                        if r > r_max {
                                            r_max = r;
                                            witness = pt;
                                        }
                                    };
                                    let cx = ev.complex();
                                    if cx.dim == 2 {
                                        for (ei, ed) in cx.edges.iter().enumerate() {
                                            if ed.left == Some(d.region) || ed.right == Some(d.region) {
                                                consider(cx.vertices[ed.v0 as usize].p);
                                                consider(cx.vertices[ed.v1 as usize].p);
                                                for pt in cx.facet_samples(ei as u32) {
                                                    consider(pt);
                                                }
                                            }
                                        }
                                    } else {
                                        for (fi, f) in cx.faces.iter().enumerate() {
                                            if f.first == Some(d.region) || f.second == Some(d.region) {
                                                for pt in cx.facet_samples(fi as u32) {
                                                    consider(pt);
                                                }
                                            }
                                        }
                                    }
                                    let dist = (r_in - r_max).max(0.0);
                                    if !((parent_match || extends_into_pml) && dist <= 1e-12)
                                        && best.as_ref().is_none_or(|(g, _, _)| dist < *g)
                                    {
                                        best = Some((dist, p.name.clone(), witness));
                                    }
                                    continue;
                                }
                            }
                        }
                        if !has_facets && !is_radial_pml {
                            if let (Some(rc), Some(rp)) = (
                                ev.complex().regions.get(d.region as usize),
                                ev.complex().regions.get(p.region as usize),
                            ) {
                                let mut sep_sq = 0.0_f64;
                                for &ax in axes {
                                    if rp.bbox.hi[ax] < rc.bbox.lo[ax] {
                                        let dd = rc.bbox.lo[ax] - rp.bbox.hi[ax];
                                        sep_sq += dd * dd;
                                    } else if rc.bbox.hi[ax] < rp.bbox.lo[ax] {
                                        let dd = rp.bbox.lo[ax] - rc.bbox.hi[ax];
                                        sep_sq += dd * dd;
                                    }
                                }
                                let dist = sep_sq.sqrt();
                                if (parent_match || extends_into_pml) && dist <= 1e-12 {
                                    continue;
                                }
                                if best.as_ref().is_none_or(|(g, _, _)| dist < *g) {
                                    best = Some((dist, p.name.clone(), rc.bbox.center()));
                                }
                            }
                            continue;
                        }
                        let sel_pml = if has_facets { Selector::Region(p.name.clone()) } else { Selector::Outer };
                        if let Ok(rep) = ev.clearance(&sel_core, &sel_pml) {
                            // A substrate/waveguide extending continuously into outward PML (own PML or corner-flush domain wall) is intentional.
                            if (parent_match || extends_into_pml) && rep.distance <= 1e-12 {
                                continue;
                            }
                            if best.as_ref().is_none_or(|(g, _, _)| rep.distance < *g) {
                                best = Some((rep.distance, p.name.clone(), rep.witness_a));
                            }
                        } else if let (Some(rc), Some(rp)) =
                            (ev.complex().regions.get(d.region as usize), ev.complex().regions.get(p.region as usize))
                        {
                            let mut sep_sq = 0.0_f64;
                            for &ax in axes {
                                if rp.bbox.hi[ax] < rc.bbox.lo[ax] {
                                    let dd = rc.bbox.lo[ax] - rp.bbox.hi[ax];
                                    sep_sq += dd * dd;
                                } else if rc.bbox.hi[ax] < rp.bbox.lo[ax] {
                                    let dd = rp.bbox.lo[ax] - rc.bbox.hi[ax];
                                    sep_sq += dd * dd;
                                }
                            }
                            let dist = sep_sq.sqrt();
                            if (parent_match || extends_into_pml) && dist <= 1e-12 {
                                continue;
                            }
                            if best.as_ref().is_none_or(|(g, _, _)| dist < *g) {
                                best = Some((dist, p.name.clone(), rc.bbox.center()));
                            }
                        }
                    }

                    if pml_domains.is_empty() {
                        if let (Some(pbox), Some(rc)) = (phys_bounds, ev.complex().regions.get(d.region as usize)) {
                            for &(ax, is_max) in &active_pml_sides {
                                let gap =
                                    if is_max { pbox.hi[ax] - rc.bbox.hi[ax] } else { rc.bbox.lo[ax] - pbox.lo[ax] };
                                if gap >= -1e-12 && best.as_ref().is_none_or(|(g, _, _)| gap < *g) {
                                    best = Some((gap.max(0.0), "pml".to_string(), rc.bbox.center()));
                                }
                            }
                        }
                    }

                    if let Some((min_gap, pml_name, xyz)) = best {
                        if min_gap < req_gap {
                            findings.push(LintFinding {
                                code: PhysicsLintCode::PmlTooClose.into(),
                                severity: LintSeverity::Warning,
                                message: format!(
                                    "high-index region '{}' sits {:.3e} m from PML '{}' (< lambda/4 = {:.3e} m)",
                                    d.name, min_gap, pml_name, req_gap
                                ),
                                entities: vec![d.name.clone(), pml_name],
                                xyz,
                                measured: min_gap,
                                threshold: req_gap,
                                suggested_selector: Some(format!("region({})", d.name)),
                                suggested_fix:
                                    "Increase cladding buffer between high-index core and PML to at least lambda/4"
                                        .to_string(),
                            });
                        }
                    }
                }
            }
        }
    }

    sort_findings(&mut findings);
    findings
}
