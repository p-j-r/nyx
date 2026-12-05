// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The dashboard: running workflows with live status, pinned and recent ones as cards, everything older in a list, and search.
//! The rules (three days, the card cap, "done", nothing deleted) are `nyx_engine::facade::store::Workspace::sections`.

use crate::app::App;
use crate::fmt;
use crate::kit;
use crate::shell::Sheet;
use crate::theme;
use eframe::egui::{self, RichText, Sense, Vec2};
use nyx_engine::facade::store::search::Term;
use nyx_engine::facade::store::util::{ago, now_secs};
use nyx_engine::facade::store::{Card, Entry, Status, Workflow, WorkflowDir};
use std::collections::{BTreeMap, BTreeSet};

pub const PHYSICS_TAXONOMY: [&str; 6] = [
    "EM waves",
    "Solid mechanics",
    "Electrostatics",
    "Heat transfer",
    "Magnetostatics",
    "Electrical conduction",
];

#[allow(dead_code)]
pub fn physics_label(p: &str) -> &'static str {
    fmt::physics_sub_label(p, "")
}

/// Human-readable physics category for an experiment card, differentiating `dfs` sub-physics by study kind.
pub fn card_physics_label(card: &Card) -> &'static str {
    fmt::physics_sub_label(&card.physics, &card.study)
}

fn keyword_physics_category(kw: &str) -> Option<&'static str> {
    match kw.trim().to_ascii_lowercase().as_str() {
        "ems" | "emw" => Some("EM waves"),
        "sms" | "solid" => Some("Solid mechanics"),
        "electrostatic" | "electrostatics" => Some("Electrostatics"),
        "heat_stationary" | "heat_transient" | "heat" => Some("Heat transfer"),
        "magnetostatic" | "magnetostatics" => Some("Magnetostatics"),
        "conduction" => Some("Electrical conduction"),
        _ => None,
    }
}

/// All physics categories present on an experiment card (active physics + multi-physics keywords).
pub fn card_physics_categories(card: &Card) -> Vec<&'static str> {
    let mut cats = vec![];
    let primary = card_physics_label(card);
    if primary != "Other" {
        cats.push(primary);
    }
    for kw in &card.keywords {
        if let Some(c) = keyword_physics_category(kw) {
            if !cats.contains(&c) {
                cats.push(c);
            }
        }
    }
    cats
}

/// Extracts the named material from a `card.materials` entry (`"<region>: <material>"`),
/// stripping `" at ... deg"` orientation suffixes and excluding `"inline properties"`.
pub fn extract_material_name(entry: &str) -> Option<&str> {
    let raw = match entry.split_once(':') {
        Some((_, rhs)) => rhs.trim(),
        None => entry.trim(),
    };
    let mat = match raw.strip_suffix(" deg") {
        Some(without_deg) => match without_deg.rsplit_once(" at ") {
            Some((base, _)) => base.trim(),
            None => raw,
        },
        None => raw,
    };
    if mat.is_empty() || mat.eq_ignore_ascii_case("inline properties") {
        None
    } else {
        Some(mat)
    }
}

fn collect_physics_counts(entries: &[Entry]) -> Vec<(String, usize)> {
    let mut counts: BTreeMap<&'static str, usize> = BTreeMap::new();
    for e in entries {
        let mut seen: BTreeSet<&'static str> = BTreeSet::new();
        for x in &e.wf.experiments {
            for cat in card_physics_categories(&x.card) {
                seen.insert(cat);
            }
        }
        for cat in seen {
            *counts.entry(cat).or_insert(0) += 1;
        }
    }
    let mut out: Vec<(String, usize)> = PHYSICS_TAXONOMY
        .iter()
        .map(|&cat| (cat.to_string(), counts.get(cat).copied().unwrap_or(0)))
        .collect();
    if let Some(&n) = counts.get("Diffusion") {
        if n > 0 {
            out.push(("Diffusion".to_string(), n));
        }
    }
    out
}

fn collect_material_counts(entries: &[Entry]) -> Vec<(String, usize)> {
    // Key by lowercase to merge casing variants while preserving the first seen display name.
    let mut by_key: BTreeMap<String, (String, usize)> = BTreeMap::new();
    for e in entries {
        let mut seen_in_wf: BTreeMap<String, String> = BTreeMap::new();
        for x in &e.wf.experiments {
            for raw in &x.card.materials {
                if let Some(name) = extract_material_name(raw) {
                    let key = name.to_ascii_lowercase();
                    seen_in_wf.entry(key).or_insert_with(|| name.to_string());
                }
            }
        }
        for (key, name) in seen_in_wf {
            let entry = by_key.entry(key).or_insert_with(|| (name, 0));
            entry.1 += 1;
        }
    }
    let mut out: Vec<(String, usize)> = by_key.into_values().collect();
    out.sort_by(|a, b| {
        a.0.to_ascii_lowercase()
            .cmp(&b.0.to_ascii_lowercase())
            .then_with(|| a.0.cmp(&b.0))
    });
    out
}

fn workflow_summary(e: &Entry) -> String {
    let raw = e.wf.summary();
    if !raw.trim().is_empty() {
        return raw;
    }
    if let Some(last) = e.wf.experiments.last() {
        let phys = card_physics_label(&last.card);
        if last.card.dim > 0 && phys != "Other" {
            return format!("{}D · {phys}", last.card.dim);
        }
        if phys != "Other" {
            return phys.to_string();
        }
        return "Draft setup — no physics configured yet".to_string();
    }
    "No experiments yet".to_string()
}

fn card_run_state(e: &Entry) -> kit::State {
    match e.wf.experiments.last() {
        Some(x) if x.runs.ok > 0 && x.runs.failed == 0 => kit::State::Done,
        Some(x) if x.runs.failed > 0 && x.runs.ok == 0 => kit::State::Failed,
        _ => kit::State::Idle,
    }
}

fn starts_with_ignore_case(hay: &str, needle: &str) -> Option<usize> {
    if needle.is_empty() {
        return None;
    }
    let mut hc = hay.char_indices();
    let mut end_byte = 0;
    for n_ch in needle.chars() {
        let (idx, h_ch) = hc.next()?;
        if h_ch.to_lowercase().ne(n_ch.to_lowercase()) {
            return None;
        }
        end_byte = idx + h_ch.len_utf8();
    }
    Some(end_byte)
}

fn highlighted_layout_job(
    ctx: &egui::Context,
    text: &str,
    needles: &[String],
    font_id: egui::FontId,
    base_color: egui::Color32,
) -> egui::text::LayoutJob {
    let mut job = egui::text::LayoutJob::default();
    let normal_fmt = egui::TextFormat {
        font_id: font_id.clone(),
        color: base_color,
        ..Default::default()
    };
    let hit_fmt = egui::TextFormat {
        font_id,
        color: theme::accent(ctx),
        background: theme::tint(ctx),
        ..Default::default()
    };
    if needles.is_empty() || text.is_empty() {
        job.append(text, 0.0, normal_fmt);
        return job;
    }
    let mut i = 0usize;
    let mut plain_start = 0usize;
    while i < text.len() {
        let rest = &text[i..];
        let matched_len = needles
            .iter()
            .filter_map(|n| starts_with_ignore_case(rest, n))
            .max();
        if let Some(mlen) = matched_len {
            if i > plain_start {
                job.append(&text[plain_start..i], 0.0, normal_fmt.clone());
            }
            job.append(&text[i..i + mlen], 0.0, hit_fmt.clone());
            i += mlen;
            plain_start = i;
        } else {
            let step = rest.chars().next().map(char::len_utf8).unwrap_or(1);
            i += step;
        }
    }
    if plain_start < text.len() {
        job.append(&text[plain_start..], 0.0, normal_fmt);
    }
    job
}

fn query_highlight_needles(q: &nyx_engine::facade::store::search::Query) -> Vec<String> {
    let mut needles: Vec<String> = q
        .terms
        .iter()
        .map(|t| match t {
            Term::Word(w) => w.clone(),
            Term::Number(_, raw) => raw.clone(),
        })
        .filter(|s| !s.is_empty())
        .collect();
    needles.sort_by(|a, b| b.len().cmp(&a.len()).then_with(|| a.cmp(b)));
    needles.dedup();
    needles
}

fn reveal_launcher_path() -> Result<std::path::PathBuf, String> {
    #[cfg(windows)]
    {
        let sys_root = std::env::var_os("SystemRoot")
            .or_else(|| std::env::var_os("WINDIR"))
            .map(std::path::PathBuf::from)
            .filter(|p| p.is_absolute() && p.is_dir())
            .unwrap_or_else(|| std::path::PathBuf::from(r"C:\Windows"));
        let explorer = sys_root.join("explorer.exe");
        if explorer.is_file() {
            Ok(explorer)
        } else {
            Err(format!(
                "pinned explorer binary not found at {}",
                explorer.display()
            ))
        }
    }
    #[cfg(target_os = "macos")]
    {
        let open = std::path::PathBuf::from("/usr/bin/open");
        if open.is_file() {
            Ok(open)
        } else {
            Err("pinned launcher /usr/bin/open not found".into())
        }
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        use std::os::unix::fs::MetadataExt;
        let euid = nyx_engine::path_guard::current_euid();
        let is_safe = |p: &std::path::Path| -> bool {
            let Some(parent) = p.parent() else {
                return false;
            };
            let Ok(dmeta) = std::fs::metadata(parent) else {
                return false;
            };
            if !dmeta.is_dir()
                || (dmeta.mode() & 0o002) != 0
                || (dmeta.uid() != 0 && dmeta.uid() != euid)
            {
                return false;
            }
            let Ok(lmeta) = std::fs::symlink_metadata(p) else {
                return false;
            };
            if lmeta.uid() != 0 && lmeta.uid() != euid {
                return false;
            }
            let Ok(meta) = std::fs::metadata(p) else {
                return false;
            };
            meta.is_file() && (meta.mode() & 0o002) == 0 && (meta.uid() == 0 || meta.uid() == euid)
        };
        let pinned = std::path::PathBuf::from("/usr/bin/xdg-open");
        if is_safe(&pinned) {
            return Ok(pinned);
        }
        if euid != 0 {
            if let Some(path_var) = std::env::var_os("PATH") {
                for dir in std::env::split_paths(&path_var) {
                    if dir.as_os_str().is_empty() || !dir.is_absolute() {
                        continue;
                    }
                    let cand = dir.join("xdg-open");
                    if is_safe(&cand) {
                        return Ok(cand);
                    }
                }
            }
        }
        Err("could not locate a verified xdg-open launcher".into())
    }
}

fn prepare_reveal_target(
    path: &std::path::Path,
) -> Result<(std::path::PathBuf, std::path::PathBuf), String> {
    if path.as_os_str().is_empty() {
        return Err("empty folder path".into());
    }
    let raw = path.to_string_lossy();
    if raw.starts_with('-') || raw.bytes().any(|b| b < 0x20 || b == 0x7f) || raw.contains("://") {
        return Err(format!("refusing unsafe path {}", path.display()));
    }
    if let Some(colon) = raw.find(':') {
        let is_win_drive = cfg!(windows) && colon == 1 && raw.as_bytes()[0].is_ascii_alphabetic();
        if !is_win_drive {
            return Err(format!(
                "refusing URI or non-filesystem path {}",
                path.display()
            ));
        }
    }
    let canon = std::fs::canonicalize(path)
        .map_err(|e| format!("cannot resolve {}: {e}", path.display()))?;
    if !canon.is_dir() {
        return Err(format!("{} is not a folder", canon.display()));
    }
    #[cfg(windows)]
    let target = {
        let s = canon.to_string_lossy();
        if let Some(rest) = s.strip_prefix(r"\\?\UNC\") {
            std::path::PathBuf::from(format!(r"\\{rest}"))
        } else if let Some(rest) = s.strip_prefix(r"\\?\") {
            std::path::PathBuf::from(rest)
        } else {
            canon.clone()
        }
    };
    #[cfg(not(windows))]
    let target = canon;

    if !target.is_absolute() || !target.is_dir() {
        return Err(format!("{} is not an absolute folder", target.display()));
    }
    let ts = target.to_string_lossy();
    if ts.starts_with('-') || ts.bytes().any(|b| b < 0x20 || b == 0x7f) || ts.contains("://") {
        return Err(format!(
            "refusing unsafe resolved path {}",
            target.display()
        ));
    }
    let launcher = reveal_launcher_path()?;
    Ok((launcher, target))
}

impl App {
    /// Changes a workflow's pin or status on disk (open tabs are updated too).
    pub(crate) fn edit_workflow(
        &mut self,
        id: &str,
        f: impl FnOnce(&mut WorkflowDir) -> Result<(), String>,
    ) {
        let res = if let Some(d) = self.shell.open.get_mut(id).and_then(|w| w.dir.as_mut()) {
            f(d)
        } else if let Some(e) = self.shell.entries.iter().find(|e| e.wf.id == id) {
            WorkflowDir::open_with(&e.dir, nyx_engine::store_link::card_of)
                .and_then(|mut d| f(&mut d))
        } else {
            Ok(())
        };
        if let Err(e) = res {
            self.set_error(e);
        }
        self.refresh_entries();
    }

    pub fn reveal(&mut self, path: &std::path::Path) {
        let r = prepare_reveal_target(path).and_then(|(launcher, target)| {
            std::process::Command::new(&launcher)
                .arg(&target)
                .spawn()
                .map(|_| ())
                .map_err(|e| e.to_string())
        });
        if let Err(e) = r {
            self.set_error(format!("Could not open {}: {e}", path.display()));
        }
    }

    fn entry_matches_filters(&self, e: &Entry) -> bool {
        let s = &self.shell;
        let phys_ok = s.dash_physics.is_empty()
            || e.wf
                .experiments
                .iter()
                .any(|x| card_physics_categories(&x.card).contains(&s.dash_physics.as_str()));
        let status_ok = s.dash_status.is_empty()
            || format!("{:?}", e.wf.status).eq_ignore_ascii_case(&s.dash_status);
        let mat_ok = s.dash_material.is_empty()
            || e.wf.experiments.iter().any(|x| {
                x.card
                    .materials
                    .iter()
                    .filter_map(|m| extract_material_name(m))
                    .any(|m| m.eq_ignore_ascii_case(&s.dash_material))
                    || x.card
                        .keywords
                        .iter()
                        .any(|k| k.eq_ignore_ascii_case(&s.dash_material))
            });
        phys_ok && status_ok && mat_ok
    }

    fn has_active_filters(&self) -> bool {
        !self.shell.dash_physics.is_empty()
            || !self.shell.dash_material.is_empty()
            || !self.shell.dash_status.is_empty()
    }

    fn clear_filters(&mut self) {
        self.shell.dash_physics.clear();
        self.shell.dash_material.clear();
        self.shell.dash_status.clear();
    }

    pub fn dashboard_ui(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        egui::CentralPanel::default().frame(egui::Frame::new().fill(theme::page(&ctx)).inner_margin(egui::Margin::symmetric(40, 24))).show(ui, |ui| {
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
                let days = self.shell.settings().hide_after_days;
                let sub = format!("Everything you touched in the last {days} days. Older work is one search away.");
                if ui.available_width() >= 820.0 {
                    let text_w = (ui.available_width() - 320.0).max(260.0);
                    ui.horizontal(|ui| {
                        ui.allocate_ui(egui::vec2(text_w, 0.0), |ui| {
                            ui.vertical(|ui| {
                                ui.label(kit::title("Workflows", 46.0));
                                ui.add(egui::Label::new(kit::muted(ui, &sub)).wrap());
                            });
                        });
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if kit::primary(ui, "+  New workflow   Ctrl N").clicked() {
                                self.shell.sheet = Sheet::New;
                            }
                            if kit::ghost(ui, "Open .nyx").clicked() {
                                self.pick_nyx_file();
                            }
                        });
                    });
                } else {
                    ui.label(kit::title("Workflows", 46.0));
                    ui.add(egui::Label::new(kit::muted(ui, &sub)).wrap());
                    ui.add_space(6.0);
                    ui.horizontal_wrapped(|ui| {
                        if kit::primary(ui, "+  New workflow   Ctrl N").clicked() {
                            self.shell.sheet = Sheet::New;
                        }
                        if kit::ghost(ui, "Open .nyx").clicked() {
                            self.pick_nyx_file();
                        }
                    });
                }
                ui.add_space(14.0);
                self.dashboard_search(ui);
                ui.add_space(16.0);
                if !self.shell.dash_q.trim().is_empty() {
                    self.dashboard_results(ui);
                } else {
                    self.dashboard_sections(ui);
                }
            });
        });
    }

    fn dashboard_search(&mut self, ui: &mut egui::Ui) {
        let entries = self.shell.entries.clone();
        let physics = collect_physics_counts(&entries);
        let materials = collect_material_counts(&entries);
        let avail = ui.available_width();
        let has_q = !self.shell.dash_q.is_empty();
        let clear_w = if has_q { 36.0 } else { 0.0 };
        let hint = "Find a workflow, e.g. \u{201c}plasmon scattering 300 nm sapphire frame\u{201d}";

        if avail < 720.0 {
            ui.horizontal(|ui| {
                let w = (ui.available_width() - clear_w).max(160.0);
                ui.add_sized(
                    [w, 34.0],
                    egui::TextEdit::singleline(&mut self.shell.dash_q)
                        .hint_text(hint)
                        .margin(egui::Margin::symmetric(12, 8)),
                );
                if has_q
                    && ui
                        .add(egui::Button::new("×").min_size(Vec2::new(30.0, 34.0)))
                        .on_hover_text("Clear search")
                        .clicked()
                {
                    self.shell.dash_q.clear();
                }
            });
            ui.add_space(6.0);
            ui.horizontal_wrapped(|ui| {
                filter_menu_counted(ui, "Physics", &mut self.shell.dash_physics, &physics);
                filter_menu_counted(ui, "Material", &mut self.shell.dash_material, &materials);
                filter_menu(
                    ui,
                    "Status",
                    &mut self.shell.dash_status,
                    &["Active".to_string(), "Done".to_string()],
                );
                if self.has_active_filters() && ui.small_button("Clear filters").clicked() {
                    self.clear_filters();
                }
            });
        } else {
            ui.horizontal(|ui| {
                let w = (avail - 350.0 - clear_w).max(200.0);
                ui.add_sized(
                    [w, 34.0],
                    egui::TextEdit::singleline(&mut self.shell.dash_q)
                        .hint_text(hint)
                        .margin(egui::Margin::symmetric(12, 8)),
                );
                if has_q
                    && ui
                        .add(egui::Button::new("×").min_size(Vec2::new(30.0, 34.0)))
                        .on_hover_text("Clear search")
                        .clicked()
                {
                    self.shell.dash_q.clear();
                }
                filter_menu_counted(ui, "Physics", &mut self.shell.dash_physics, &physics);
                filter_menu_counted(ui, "Material", &mut self.shell.dash_material, &materials);
                filter_menu(
                    ui,
                    "Status",
                    &mut self.shell.dash_status,
                    &["Active".to_string(), "Done".to_string()],
                );
                if self.has_active_filters()
                    && ui
                        .small_button("Clear")
                        .on_hover_text("Clear active filters")
                        .clicked()
                {
                    self.clear_filters();
                }
            });
        }
    }

    fn dashboard_results(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let q = nyx_engine::facade::store::search::Query::parse(&self.shell.dash_q);
        let needles = query_highlight_needles(&q);
        let entries = self.shell.entries.clone();
        let hits = nyx_engine::facade::store::search::search(&q, &entries);
        ui.label(kit::muted(
            ui,
            format!("Understood as: {}", q.understood().join(" · ")),
        ));
        ui.add_space(6.0);
        let mut open_wf: Option<String> = None;
        let mut open_run: Option<(String, String, String)> = None;
        let mut shown = 0;
        let title_font = egui::FontId::proportional(16.0);
        let body_font = egui::TextStyle::Body.resolve(ui.style());
        for h in &hits {
            let e = &entries[h.index];
            if !self.entry_matches_filters(e) {
                continue;
            }
            shown += 1;
            let summary = workflow_summary(e);
            let reasons_text = format!("matches {}", h.reasons.join(" · "));
            let r = kit::plain_card_r(ui, |ui| {
                ui.set_width(ui.available_width());
                ui.horizontal(|ui| {
                    let title_job = highlighted_layout_job(
                        &ctx,
                        &e.wf.title,
                        &needles,
                        title_font.clone(),
                        theme::text(&ctx),
                    );
                    ui.label(title_job);
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.label(kit::muted(
                            ui,
                            format!(
                                "{} · {}",
                                if e.wf.status == Status::Done {
                                    "done"
                                } else {
                                    "active"
                                },
                                ago(e.wf.touched_secs(), now_secs())
                            ),
                        ))
                    });
                });
                let summary_job = highlighted_layout_job(
                    &ctx,
                    &summary,
                    &needles,
                    body_font.clone(),
                    theme::muted(&ctx),
                );
                ui.label(summary_job);
                let reasons_job = highlighted_layout_job(
                    &ctx,
                    &reasons_text,
                    &needles,
                    body_font.clone(),
                    theme::muted(&ctx),
                );
                ui.label(reasons_job);
            });
            let resp = ui
                .interact(
                    r.rect,
                    ui.scope_id().with(("hit", &e.wf.id)),
                    Sense::click(),
                )
                .on_hover_cursor(egui::CursorIcon::PointingHand);
            if resp.hovered() {
                ui.painter().rect_stroke(
                    r.rect,
                    12.0,
                    egui::Stroke::new(1.5, theme::accent(&ctx)),
                    egui::StrokeKind::Inside,
                );
            }
            if resp.clicked() {
                open_wf = Some(e.wf.id.clone());
            }
            ui.add_space(4.0);
        }
        if shown == 0 {
            ui.label(kit::muted(
                ui,
                "Nothing matches. Hidden and done workflows are searched too; try fewer words.",
            ));
        }
        let runs = nyx_engine::facade::store::search::run_hits(&q, &entries, &hits, 5);
        if !runs.is_empty() {
            ui.add_space(8.0);
            kit::label_caps(ui, "Runs", "");
            for r in runs {
                let wf_id = entries[r.index].wf.id.clone();
                let wf_title = entries[r.index].wf.title.clone();
                let row = kit::plain_card_r(ui, |ui| {
                    ui.set_width(ui.available_width());
                    ui.horizontal(|ui| {
                        ui.label(kit::mono(&r.run));
                        let what_job = highlighted_layout_job(
                            &ctx,
                            &r.what,
                            &needles,
                            body_font.clone(),
                            theme::text(&ctx),
                        );
                        ui.label(what_job);
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.label(kit::muted(ui, format!("{wf_title} · {}", r.experiment)));
                        });
                    });
                });
                let resp = ui
                    .interact(
                        row.rect,
                        ui.scope_id()
                            .with(("run_hit", &wf_id, &r.experiment, &r.run)),
                        Sense::click(),
                    )
                    .on_hover_cursor(egui::CursorIcon::PointingHand)
                    .on_hover_text("Open this workflow, experiment and run");
                if resp.hovered() {
                    ui.painter().rect_stroke(
                        row.rect,
                        12.0,
                        egui::Stroke::new(1.5, theme::accent(&ctx)),
                        egui::StrokeKind::Inside,
                    );
                }
                if resp.clicked() {
                    open_run = Some((wf_id, r.experiment, r.run));
                }
                ui.add_space(2.0);
            }
        }
        if let Some((wf_id, exp_id, run_id)) = open_run {
            self.open_tab(&wf_id, true);
            if self.shell.open.get(&wf_id).is_some_and(|w| w.exp != exp_id) {
                self.load_experiment(&wf_id, &exp_id);
            }
            if let Some(w) = self.shell.open.get_mut(&wf_id) {
                w.focus = Some(run_id.clone());
                w.sub = crate::shell::Sub::Runs;
                if w.runs.iter().any(|run| {
                    run.id == run_id && run.status != nyx_engine::facade::store::runs::RunStatus::Ok
                }) {
                    w.show_failed = true;
                }
            }
        } else if let Some(id) = open_wf {
            self.open_tab(&id, true);
        }
    }

    fn dashboard_sections(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let total_all = self.shell.entries.len();
        let entries: Vec<Entry> = self
            .shell
            .entries
            .iter()
            .filter(|e| self.entry_matches_filters(e))
            .cloned()
            .collect();
        let mut running_ids: Vec<String> = self.shell.run.iter().map(|r| r.wf_id.clone()).collect();
        if let Some(sw) = &self.sweep {
            if !sw.complete() && !running_ids.contains(&sw.wf_id) {
                running_ids.push(sw.wf_id.clone());
            }
        }
        let Some(ws) = &self.shell.ws else { return };
        let sec = ws.sections(&entries, &running_ids, now_secs());
        let mut open: Option<String> = None;
        let mut menu: Option<(String, &'static str)> = None;

        if entries.is_empty() {
            kit::plain_card(ui, |ui| {
                ui.set_width(ui.available_width());
                if total_all > 0 && self.has_active_filters() {
                    ui.label(
                        RichText::new("No workflows match the active filters")
                            .strong()
                            .size(17.0),
                    );
                    ui.label(kit::muted(ui, "Clear or relax the Physics, Material or Status filter to see your workflows."));
                    ui.add_space(6.0);
                    if kit::primary(ui, "Clear filters").clicked() {
                        self.clear_filters();
                    }
                } else {
                    ui.label(RichText::new("No workflows yet").strong().size(17.0));
                    ui.label(kit::muted(
                        ui,
                        "Start one from a template, or open a .nyx file somebody shared.",
                    ));
                    ui.add_space(6.0);
                    if kit::primary(ui, "New workflow").clicked() {
                        self.shell.sheet = Sheet::New;
                    }
                }
            });
            return;
        }

        if !sec.running.is_empty() {
            ui.horizontal(|ui| {
                kit::glyph(ui, kit::State::Running);
                kit::label_caps(ui, "Running", "follow along without opening anything");
            });
            ui.add_space(6.0);
            for &i in &sec.running {
                let e = &entries[i];
                let mut cancel = false;
                let mut cancel_sweep = false;
                let is_sweep_only = self.job.is_none()
                    && self
                        .sweep
                        .as_ref()
                        .is_some_and(|sw| !sw.complete() && sw.wf_id == e.wf.id);
                let cancelling = self.job.as_ref().is_some_and(|j| j.1.is_cancelled());
                kit::card(ui, theme::warm(&ctx), theme::activity(&ctx), 16, |ui| {
                    ui.set_width(ui.available_width());
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(&e.wf.title).strong().size(18.0));
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            if is_sweep_only {
                                if kit::danger(ui, "Cancel sweep").clicked() {
                                    cancel_sweep = true;
                                }
                            } else if cancelling {
                                ui.add_enabled_ui(false, |ui| kit::danger(ui, "Cancelling…"));
                            } else if kit::danger(ui, "Cancel").clicked() {
                                cancel = true;
                            }
                        });
                    });
                    ui.label(kit::muted(ui, workflow_summary(e)));
                    if let Some(j) = &self.job {
                        let st = j.1.status();
                        ui.add_space(6.0);
                        let stage_text = if st.cancelled {
                            "Cancelling…".to_string()
                        } else if st.stage.is_empty() {
                            "Starting".to_string()
                        } else {
                            st.stage.clone()
                        };
                        ui.label(RichText::new(stage_text).strong());
                        kit::bar(ui, st.fraction.map(|f| f as f32), 360.0);
                        ui.label(kit::mono(format!(
                            "{}  elapsed {:.0}:{:02.0}",
                            st.fraction
                                .map(|f| format!("{:.0} %", 100.0 * f))
                                .unwrap_or_else(|| "no percentage reported yet".into()),
                            (st.total_seconds / 60.0).floor(),
                            st.total_seconds % 60.0
                        )));
                    } else if let Some(sw) = self
                        .sweep
                        .as_ref()
                        .filter(|sw| !sw.complete() && sw.wf_id == e.wf.id)
                    {
                        let done = sw.finished();
                        let total = sw.points.len().max(1);
                        let frac = done as f32 / total as f32;
                        let stage = sw
                            .points
                            .iter()
                            .find(|p| p.state == "running")
                            .map(|p| p.stage.as_str())
                            .unwrap_or("");
                        ui.add_space(6.0);
                        let msg = if stage.is_empty() {
                            format!("Sweep {} · {done}/{total}", sw.param)
                        } else {
                            format!("Sweep {} · {done}/{total} · {stage}", sw.param)
                        };
                        ui.label(RichText::new(msg).strong());
                        kit::bar(ui, Some(frac), 360.0);
                        ui.label(kit::mono(format!("{:.0} %", frac * 100.0)));
                    }
                });
                if cancel_sweep {
                    self.cancel_sweep();
                } else if cancel {
                    self.shell.confirm_cancel = true;
                }
                ui.add_space(6.0);
            }
            ui.add_space(10.0);
        }

        let shown_count = sec.recent.len() + sec.running.len();
        let filtered = self.has_active_filters();
        let cap = self.shell.settings().dashboard_cap;
        ui.horizontal_wrapped(|ui| {
            kit::label_caps(ui, "Pinned and recent", "");
            let note = if filtered {
                format!("{shown_count} of {} matching shown", entries.len())
            } else {
                format!("{shown_count} of {} shown", entries.len())
            };
            let tip = if !sec.earlier.is_empty() {
                format!("Showing up to {cap} pinned and recently touched workflows; click to show {} in Earlier", sec.earlier.len())
            } else if filtered {
                "Showing all matching workflows; click Clear filters to see all".to_string()
            } else {
                "All workflows are shown here".to_string()
            };
            let note_resp = ui
                .add(egui::Label::new(kit::muted(ui, note)).sense(Sense::click()))
                .on_hover_text(tip);
            if !sec.earlier.is_empty() {
                note_resp.clone().on_hover_cursor(egui::CursorIcon::PointingHand);
                if note_resp.clicked() {
                    self.shell.earlier_open = true;
                }
            }
            if filtered && ui.small_button("Clear filters").clicked() {
                self.clear_filters();
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                status_legend(ui);
            });
        });
        ui.add_space(6.0);
        if sec.recent.is_empty() {
            ui.label(kit::muted(ui, "Nothing was touched recently. Open one from Earlier below, or start a new workflow."));
        }
        let cols = ((ui.available_width() + 14.0) / 300.0)
            .floor()
            .clamp(1.0, 4.0) as usize;
        let raw_w = (ui.available_width() - 14.0 * (cols as f32 - 1.0)) / cols as f32;
        let w = raw_w.min(420.0).max(240.0_f32.min(ui.available_width()));
        for row in sec.recent.chunks(cols) {
            ui.horizontal_top(|ui| {
                ui.spacing_mut().item_spacing.x = 14.0;
                for &i in row {
                    let e = &entries[i];
                    let spark = self.shell.spark.get(&e.wf.id).cloned().unwrap_or_default();
                    let (resp, card_action) = workflow_card(ui, e, &spark, w);
                    if let Some(act) = card_action {
                        menu = Some((e.wf.id.clone(), act));
                    } else if resp.clicked() {
                        open = Some(e.wf.id.clone());
                    }
                    resp.context_menu(|ui| {
                        workflow_menu_items(ui, &e.wf, &mut menu);
                    });
                }
            });
            ui.add_space(14.0);
        }

        ui.add_space(8.0);
        let head = ui.horizontal(|ui| {
            let arrow = if self.shell.earlier_open { "v" } else { ">" };
            if ui
                .add(egui::Label::new(RichText::new(arrow).strong()).sense(Sense::click()))
                .clicked()
            {
                self.shell.earlier_open = !self.shell.earlier_open;
            }
            kit::label_caps(
                ui,
                "Earlier",
                &format!(
                    "{} · untouched for {} or marked done · never deleted",
                    crate::fmt::plural(sec.earlier.len(), "workflow"),
                    crate::fmt::plural(self.shell.settings().hide_after_days as usize, "day")
                ),
            );
        });
        if head.response.clicked() {
            self.shell.earlier_open = !self.shell.earlier_open;
        }
        if self.shell.earlier_open {
            ui.add_space(4.0);
            // a table, one row per workflow: name, setup, state (glyph and word), when it was last touched
            let aw = ui.available_width();
            let gap = 18.0;
            let (w_name, w_setup, w_state) = (aw * 0.26, aw * 0.38, 110.0);
            let w_time = (aw - w_name - w_setup - w_state - 3.0 * gap - 4.0).max(60.0);
            // add_sized centres a label in its box; a table wants its text on the left
            let cell = |ui: &mut egui::Ui, w: f32, label: egui::Label| {
                ui.allocate_ui_with_layout(
                    Vec2::new(w, 22.0),
                    egui::Layout::left_to_right(egui::Align::Center),
                    |ui| {
                        ui.set_min_width(w);
                        ui.add(label)
                    },
                )
                .inner
            };
            egui::Grid::new("earlier_table")
                .num_columns(4)
                .spacing([gap, 10.0])
                .show(ui, |ui| {
                    for (h, w) in [
                        ("Workflow", w_name),
                        ("Setup", w_setup),
                        ("State", w_state),
                        ("Last touched", w_time),
                    ] {
                        cell(
                            ui,
                            w,
                            egui::Label::new(
                                RichText::new(h)
                                    .size(12.0)
                                    .strong()
                                    .color(theme::muted(&ctx)),
                            )
                            .truncate(),
                        );
                    }
                    ui.end_row();
                    for &i in &sec.earlier {
                        let e = &entries[i];
                        let done = e.wf.status == Status::Done;
                        let mut cells: Vec<egui::Response> = vec![];
                        cells.push(cell(
                            ui,
                            w_name,
                            egui::Label::new(RichText::new(&e.wf.title).strong())
                                .truncate()
                                .sense(Sense::click()),
                        ));
                        cells.push(cell(
                            ui,
                            w_setup,
                            egui::Label::new(kit::muted(ui, workflow_summary(e)))
                                .truncate()
                                .sense(Sense::click()),
                        ));
                        let state = ui.allocate_ui_with_layout(
                            Vec2::new(w_state, 22.0),
                            egui::Layout::left_to_right(egui::Align::Center),
                            |ui| {
                                ui.set_min_width(w_state);
                                kit::glyph(
                                    ui,
                                    if done {
                                        kit::State::Done
                                    } else {
                                        kit::State::Idle
                                    },
                                );
                                ui.label(kit::muted(ui, if done { "Done" } else { "Active" }));
                            },
                        );
                        cells.push(ui.interact(
                            state.response.rect,
                            ui.scope_id().with(("earlier_state", &e.wf.id)),
                            Sense::click(),
                        ));
                        cells.push(cell(
                            ui,
                            w_time,
                            egui::Label::new(kit::muted(ui, ago(e.wf.touched_secs(), now_secs())))
                                .truncate()
                                .sense(Sense::click()),
                        ));
                        ui.end_row();
                        for c in cells {
                            if c.clicked() {
                                open = Some(e.wf.id.clone());
                            }
                            c.context_menu(|ui| {
                                workflow_menu_items(ui, &e.wf, &mut menu);
                            });
                        }
                    }
                });
        }

        if let Some((id, what)) = menu {
            let pinned = self
                .shell
                .entries
                .iter()
                .find(|e| e.wf.id == id)
                .is_some_and(|e| e.wf.pinned);
            let dir = self
                .shell
                .entries
                .iter()
                .find(|e| e.wf.id == id)
                .map(|e| e.dir.clone());
            match what {
                "pin" => self.edit_workflow(&id, |d| d.set_pinned(!pinned)),
                "done" => self.edit_workflow(&id, |d| d.set_status(Status::Done)),
                "active" => self.edit_workflow(&id, |d| d.set_status(Status::Active)),
                _ => {
                    if let Some(d) = dir {
                        self.reveal(&d);
                    }
                }
            }
        }
        if let Some(id) = open {
            self.open_tab(&id, true);
        }
    }
}

fn status_legend(ui: &mut egui::Ui) {
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 6.0;
        for (state, text) in [
            (kit::State::Done, "last ok"),
            (kit::State::Idle, "draft/unrun"),
            (kit::State::Running, "running"),
            (kit::State::Failed, "failed"),
        ] {
            kit::glyph(ui, state);
            ui.label(kit::muted(ui, text).size(12.0));
            ui.add_space(4.0);
        }
    });
}

fn workflow_menu_items(
    ui: &mut egui::Ui,
    wf: &Workflow,
    menu: &mut Option<(String, &'static str)>,
) {
    let done = wf.status == Status::Done;
    if ui
        .button(if wf.pinned {
            "Unpin"
        } else {
            "Pin to the dashboard"
        })
        .clicked()
    {
        *menu = Some((wf.id.clone(), "pin"));
        ui.close();
    }
    if ui
        .button(if done {
            "Mark active again"
        } else {
            "Mark done (moves to Earlier)"
        })
        .clicked()
    {
        *menu = Some((wf.id.clone(), if done { "active" } else { "done" }));
        ui.close();
    }
    if ui.button("Open folder").clicked() {
        *menu = Some((wf.id.clone(), "folder"));
        ui.close();
    }
}

fn filter_menu(ui: &mut egui::Ui, label: &str, value: &mut String, options: &[String]) {
    let text = if value.is_empty() {
        label.to_string()
    } else {
        format!("{label}: {value}")
    };
    ui.menu_button(text, |ui| {
        if ui.selectable_label(value.is_empty(), "Any").clicked() {
            value.clear();
            ui.close();
        }
        for o in options {
            if ui.selectable_label(value == o, o).clicked() {
                *value = o.clone();
                ui.close();
            }
        }
    });
}

fn filter_menu_counted(
    ui: &mut egui::Ui,
    label: &str,
    value: &mut String,
    options: &[(String, usize)],
) {
    let text = if value.is_empty() {
        label.to_string()
    } else {
        format!("{label}: {value}")
    };
    ui.menu_button(text, |ui| {
        if ui.selectable_label(value.is_empty(), "Any").clicked() {
            value.clear();
            ui.close();
        }
        for (o, count) in options {
            let item_label = format!("{o} ({count})");
            if ui
                .selectable_label(value.eq_ignore_ascii_case(o), item_label)
                .clicked()
            {
                *value = o.clone();
                ui.close();
            }
        }
    });
}

fn workflow_card(
    ui: &mut egui::Ui,
    e: &Entry,
    spark: &[f64],
    width: f32,
) -> (egui::Response, Option<&'static str>) {
    let ctx = ui.ctx().clone();
    let colors = [
        theme::accent(ui.ctx()),
        theme::series(0),
        theme::series(1),
        theme::series(2),
    ];
    let color = colors[e.wf.id.bytes().last().unwrap_or(0) as usize % colors.len()];
    let state = card_run_state(e);
    let summary = workflow_summary(e);
    let mut header_bottom = 0.0f32;
    let r = egui::Frame::new()
        .fill(theme::card(&ctx))
        .stroke(egui::Stroke::new(1.0, theme::line(&ctx)))
        .corner_radius(12)
        .inner_margin(egui::Margin::same(14))
        .show(ui, |ui| {
            ui.vertical(|ui| {
                ui.set_width(width - 30.0);
                ui.set_min_height(150.0);
                let hdr = ui.horizontal(|ui| {
                    kit::glyph(ui, state);
                    let reserve = if e.wf.pinned { 82.0 } else { 30.0 };
                    let title_w = (ui.available_width() - reserve).max(60.0);
                    ui.allocate_ui(Vec2::new(title_w, 22.0), |ui| {
                        ui.add(
                            egui::Label::new(RichText::new(&e.wf.title).strong().size(16.0))
                                .truncate(),
                        );
                    });
                    if e.wf.pinned {
                        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                            ui.add_space(28.0);
                            ui.label(
                                RichText::new("pinned")
                                    .size(12.0)
                                    .color(theme::accent(&ctx)),
                            );
                        });
                    }
                });
                header_bottom = hdr.response.rect.bottom();
                ui.add(egui::Label::new(kit::muted(ui, summary)).truncate());
                ui.add_space(8.0);
                if spark.len() >= 2 {
                    kit::sparkline(ui, spark, color, Vec2::new(width - 30.0, 34.0));
                } else {
                    let (rect, _) =
                        ui.allocate_exact_size(Vec2::new(width - 30.0, 34.0), Sense::hover());
                    let (hint, hint_col) = if e.wf.run_count() == 0 {
                        ("No runs yet", theme::muted(&ctx))
                    } else if state == kit::State::Failed {
                        ("Last run failed", theme::danger(&ctx))
                    } else {
                        ("1 run recorded", theme::muted(&ctx))
                    };
                    ui.scope_builder(egui::UiBuilder::new().max_rect(rect), |ui| {
                        ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                            ui.label(RichText::new(hint).size(12.0).color(hint_col));
                        });
                    });
                }
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    let n = e.wf.experiments.len();
                    ui.label(kit::muted(
                        ui,
                        format!(
                            "{} · {}",
                            crate::fmt::plural(n, "experiment"),
                            crate::fmt::plural(e.wf.run_count(), "run")
                        ),
                    ));
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        ui.label(kit::muted(ui, ago(e.wf.touched_secs(), now_secs())))
                    });
                });
            })
        });
    let card_rect = r.response.rect;
    let resp = ui.interact(
        card_rect,
        ui.scope_id().with(("card", &e.wf.id)),
        Sense::click(),
    );
    let mut action = None;
    let dots_rect = egui::Rect::from_min_size(
        egui::pos2(card_rect.right() - 36.0, card_rect.top() + 10.0),
        Vec2::new(24.0, (header_bottom - (card_rect.top() + 10.0)).max(22.0)),
    );
    let mut dots_menu: Option<(String, &'static str)> = None;
    let dots_resp = ui
        .scope_builder(egui::UiBuilder::new().max_rect(dots_rect), |ui| {
            ui.push_id(("card_dots", &e.wf.id), |ui| {
                ui.menu_button("⋯", |ui| {
                    workflow_menu_items(ui, &e.wf, &mut dots_menu);
                })
                .response
                .on_hover_text("Workflow actions")
            })
            .inner
        })
        .inner;
    if let Some((_, what)) = dots_menu {
        action = Some(what);
    }
    if resp.hovered() && !dots_resp.hovered() {
        ui.painter().rect_stroke(
            card_rect,
            12.0,
            egui::Stroke::new(1.5, theme::accent(&ctx)),
            egui::StrokeKind::Inside,
        );
    }
    (resp, action)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn card_physics_label_maps_dfs_studies_and_other_physics() {
        let card = |physics: &str, study: &str| Card {
            physics: physics.into(),
            study: study.into(),
            ..Default::default()
        };
        assert_eq!(
            card_physics_label(&card("dfs", "electrostatic")),
            "Electrostatics"
        );
        assert_eq!(
            card_physics_label(&card("dfs", "heat_stationary")),
            "Heat transfer"
        );
        assert_eq!(
            card_physics_label(&card("dfs", "heat_transient")),
            "Heat transfer"
        );
        assert_eq!(
            card_physics_label(&card("dfs", "magnetostatic")),
            "Magnetostatics"
        );
        assert_eq!(
            card_physics_label(&card("dfs", "conduction")),
            "Electrical conduction"
        );
        assert_eq!(card_physics_label(&card("dfs", "other")), "Diffusion");
        assert_eq!(card_physics_label(&card("ems", "modes")), "EM waves");
        assert_eq!(
            card_physics_label(&card("sms", "eigenfrequency")),
            "Solid mechanics"
        );
    }

    #[test]
    fn material_parsing_and_counts_handle_regions_angles_and_inline() {
        assert_eq!(extract_material_name("core: SiO2"), Some("SiO2"));
        assert_eq!(
            extract_material_name("clad: silica at [0.0, 45.0, 0.0] deg"),
            Some("silica")
        );
        assert_eq!(extract_material_name("sub: inline properties"), None);
        assert_eq!(extract_material_name("air"), Some("air"));

        let mk_entry = |id: &str, materials: &[&str]| {
            let mut wf = Workflow::new(id, "gui");
            wf.id = id.into();
            wf.experiments.push(nyx_engine::facade::store::Experiment {
                id: "e1".into(),
                title: "e1".into(),
                parent: None,
                links: vec![],
                spec_hash: String::new(),
                card: Card {
                    physics: "ems".into(),
                    study: "modes".into(),
                    materials: materials.iter().map(|s| s.to_string()).collect(),
                    ..Default::default()
                },
                runs: Default::default(),
                model: None,
            });
            Entry {
                dir: std::path::PathBuf::new(),
                wf,
            }
        };
        let entries = vec![
            mk_entry("w1", &["core: silica", "sub: silica at [0, 90, 0] deg"]),
            mk_entry("w2", &["core: Silica", "clad: inline properties"]),
            mk_entry("w3", &["core: Si", "clad: SiO2"]),
        ];
        let counts = collect_material_counts(&entries);
        assert_eq!(
            counts,
            vec![("Si".into(), 1), ("silica".into(), 2), ("SiO2".into(), 1)]
        );
    }

    #[test]
    fn physics_taxonomy_and_multiphysics_keywords_count_correctly() {
        let mut wf = Workflow::new("Coupled", "gui");
        wf.experiments.push(nyx_engine::facade::store::Experiment {
            id: "e1".into(),
            title: "e1".into(),
            parent: None,
            links: vec![],
            spec_hash: String::new(),
            card: Card {
                physics: "ems".into(),
                study: "modes".into(),
                keywords: vec!["ems".into(), "sms".into(), "heat_stationary".into()],
                ..Default::default()
            },
            runs: Default::default(),
            model: None,
        });
        let e = Entry {
            dir: std::path::PathBuf::new(),
            wf,
        };
        let cats = card_physics_categories(&e.wf.experiments[0].card);
        assert!(cats.contains(&"EM waves"));
        assert!(cats.contains(&"Solid mechanics"));
        assert!(cats.contains(&"Heat transfer"));
        let counts = collect_physics_counts(&[e]);
        assert_eq!(
            counts,
            vec![
                ("EM waves".into(), 1),
                ("Solid mechanics".into(), 1),
                ("Electrostatics".into(), 0),
                ("Heat transfer".into(), 1),
                ("Magnetostatics".into(), 0),
                ("Electrical conduction".into(), 0),
            ]
        );
    }

    #[test]
    fn filters_match_case_insensitively_across_materials_and_keywords() {
        let mut app = App::with_context(egui::Context::default());
        let mut wf = Workflow::new("Test", "gui");
        wf.experiments.push(nyx_engine::facade::store::Experiment {
            id: "e1".into(),
            title: "e1".into(),
            parent: None,
            links: vec![],
            spec_hash: String::new(),
            card: Card {
                physics: "ems".into(),
                study: "modes".into(),
                materials: vec!["core: LiNbO3 at [0, 0, 90] deg".into()],
                keywords: vec![
                    "ems".into(),
                    "dfs".into(),
                    "electrostatic".into(),
                    "al2o3".into(),
                ],
                ..Default::default()
            },
            runs: Default::default(),
            model: None,
        });
        let entry = Entry {
            dir: std::path::PathBuf::new(),
            wf,
        };
        app.shell.dash_physics = "Electrostatics".into();
        app.shell.dash_material = "linbo3".into();
        assert!(app.entry_matches_filters(&entry));
        app.shell.dash_material = "AL2O3".into();
        assert!(app.entry_matches_filters(&entry));
        app.shell.dash_material = "gold".into();
        assert!(!app.entry_matches_filters(&entry));
    }

    #[test]
    fn summary_fallback_and_highlight_spans_are_safe() {
        let mut wf = Workflow::new("Blank", "gui");
        wf.experiments.push(nyx_engine::facade::store::Experiment {
            id: "e1".into(),
            title: "e1".into(),
            parent: None,
            links: vec![],
            spec_hash: String::new(),
            card: Card {
                physics: "sms".into(),
                study: "static".into(),
                dim: 3,
                ..Default::default()
            },
            runs: nyx_engine::facade::store::Digest {
                count: 1,
                ok: 0,
                failed: 1,
                ..Default::default()
            },
            model: None,
        });
        let e = Entry {
            dir: std::path::PathBuf::new(),
            wf,
        };
        assert_eq!(workflow_summary(&e), "3D · Solid mechanics");
        assert_eq!(card_run_state(&e), kit::State::Failed);

        let ctx = egui::Context::default();
        theme::apply(&ctx);
        let job = highlighted_layout_job(
            &ctx,
            "µm Sapphire 300 nm frame",
            &["300 nm".into(), "sapphire".into()],
            egui::FontId::proportional(14.0),
            theme::text(&ctx),
        );
        assert!(job.sections.len() >= 4);
    }

    #[test]
    fn reveal_refuses_non_dirs_missing_leading_dash_and_schemes() {
        let dir = nyx_engine::path_guard::create_private_temp_dir("nyx-reveal-test").unwrap();
        let file = dir.join("not_a_dir.txt");
        std::fs::write(&file, b"hi").unwrap();

        assert!(
            prepare_reveal_target(&file).is_err(),
            "regular file must be refused"
        );
        assert!(
            prepare_reveal_target(&dir.join("missing")).is_err(),
            "missing path must be refused"
        );
        assert!(
            prepare_reveal_target(std::path::Path::new("-rf")).is_err(),
            "leading '-' must be refused"
        );
        assert!(
            prepare_reveal_target(std::path::Path::new("file:///tmp")).is_err(),
            "URI scheme must be refused"
        );
        assert!(
            prepare_reveal_target(std::path::Path::new("https://example.com")).is_err(),
            "https URI must be refused"
        );

        let mut app = App::with_context(egui::Context::default());
        app.reveal(&file);
        assert!(
            app.error.is_some(),
            "App::reveal on non-dir must surface error without spawning"
        );

        let (launcher, target) =
            prepare_reveal_target(&dir).expect("valid directory should resolve");
        assert!(launcher.is_absolute());
        assert!(target.is_absolute() && target.is_dir());
        assert!(!target.to_string_lossy().starts_with('-'));

        let _ = std::fs::remove_dir_all(&dir);
    }
}
