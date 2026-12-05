// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! What the engine runs and what waits, as the window shows it (UX plan U5, ADR 88): the busy chip of the top bar, the queue popover under it
//! (cancel, priority and pause; no hold, decision D8) and the stale band. The numbers are the engine's own, read from `queue_list` (the entries an
//! assistant gets from the `queue_*` commands), not the window's own list of its jobs: a sweep submits its points straight to the engine and they
//! must show here too. Every state has a glyph and a word; amber means time and attention and nothing else.

use crate::app::App;
use crate::fmt;
use crate::kit::{self, State};
use crate::theme;
use eframe::egui::{self, Align2, RichText, Stroke, Vec2};
use serde_json::Value;

/// One job of the queue that has not finished.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub id: u64,
    pub label: String,
    pub running: bool,
    /// the stage the solver reports ("" before it reports one)
    pub stage: String,
    pub seconds: f64,
    /// place among the waiting jobs, 1 for the next to start
    pub position: u64,
    pub priority: u8,
    pub owner: String,
    pub cancel_requested: bool,
    pub wf_id: Option<String>,
    pub wf_title: Option<String>,
}

/// The running and waiting jobs, running first, waiting in the order they will start.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Activity {
    pub rows: Vec<Row>,
    pub paused: bool,
}

impl Activity {
    /// From the entries of `queue_list` (finished, failed and cancelled jobs are not activity).
    pub fn of(entries: &[Value], paused: bool) -> Activity {
        let mut rows: Vec<Row> = entries
            .iter()
            .filter_map(|e| {
                let running = match e["state"].as_str()? {
                    "running" => true,
                    "queued" => false,
                    _ => return None,
                };
                Some(Row {
                    id: e["id"].as_u64()?,
                    label: sentence(e["label"].as_str().unwrap_or("")),
                    running,
                    stage: e["stage"].as_str().unwrap_or("").to_string(),
                    seconds: e["seconds"].as_f64().unwrap_or(0.0),
                    position: e["position"].as_u64().unwrap_or(0),
                    priority: e["priority"].as_u64().unwrap_or(2).clamp(1, 3) as u8,
                    owner: e["owner"].as_str().unwrap_or("").to_string(),
                    cancel_requested: e["cancel_requested"] == true,
                    wf_id: None,
                    wf_title: None,
                })
            })
            .collect();
        rows.sort_by_key(|r| (!r.running, r.position));
        Activity { rows, paused }
    }

    pub fn running(&self) -> Option<&Row> {
        self.rows.iter().find(|r| r.running)
    }

    pub fn waiting(&self) -> usize {
        self.rows.iter().filter(|r| !r.running).count()
    }

    /// Nothing runs, nothing waits.
    pub fn is_idle(&self) -> bool {
        self.rows.is_empty()
    }

    /// The state the chip shows: running if anything runs, else queued.
    pub fn state(&self) -> State {
        if self.running().is_some() {
            State::Running
        } else {
            State::Waiting
        }
    }

    /// The words of the chip, only what the engine reports: what runs and its stage, then how many wait ("Solving · assembling · 3 waiting").
    pub fn chip_text(&self) -> String {
        let mut parts: Vec<String> = vec![];
        match self.running() {
            Some(r) => {
                if let Some(title) = &r.wf_title {
                    parts.push(format!("{title} · {}", r.label));
                } else {
                    parts.push(r.label.clone());
                }
                if r.cancel_requested {
                    parts.push("stopping".into());
                } else if !r.stage.is_empty() {
                    parts.push(r.stage.clone());
                }
            }
            None if self.paused => parts.push("Queue paused".into()),
            None => {}
        }
        let w = self.waiting();
        if w > 0 {
            parts.push(format!("{w} waiting"));
        }
        if parts.is_empty() {
            parts.push("Idle".into());
        }
        parts.join(" · ")
    }
}

/// The engine's job label ("solve ems") as a sentence start ("Solve ems").
fn sentence(s: &str) -> String {
    let mut c = s.chars();
    match c.next() {
        Some(f) => f.to_uppercase().chain(c).collect(),
        None => String::new(),
    }
}

/// Who asked, in words, for a row that is not the person's own (the window's engine only ever holds the person's jobs today; the queue entry
/// carries the owner, so a job of an assistant would say so).
pub fn asked_by(owner: &str) -> Option<&'static str> {
    match owner {
        "ai" => Some("asked by an assistant"),
        "cli" => Some("asked by a script"),
        _ => None,
    }
}

/// What the priority numbers mean to a person.
pub fn priority_word(p: u8) -> &'static str {
    match p {
        1 => "first",
        2 => "normal",
        _ => "later",
    }
}

impl App {
    /// The engine's queue as it is now.
    pub fn activity(&self) -> Activity {
        let mut a = Activity::of(
            &self.engine.queue_list(None, None),
            self.engine.jobs().paused(),
        );
        let lookup_title = |wf_id: &str| {
            self.shell.open.get(wf_id).map(|w| w.title()).or_else(|| {
                self.shell
                    .entries
                    .iter()
                    .find(|e| e.wf.id == wf_id)
                    .map(|e| e.wf.title.clone())
            })
        };
        if let Some(rc) = &self.shell.run {
            let wf_title = lookup_title(&rc.wf_id);
            let job_id = self.job.as_ref().map(|j| j.0);
            let single_row = a.rows.len() == 1;
            for r in &mut a.rows {
                if job_id.is_some_and(|id| r.id == id) || (single_row && r.running) {
                    r.wf_id = Some(rc.wf_id.clone());
                    r.wf_title = wf_title.clone();
                }
            }
        }
        if let Some(sw) = &self.sweep {
            if !sw.complete() {
                let done = sw.finished();
                let total = sw.points.len();
                let progress = format!("Sweep {done}/{total}");
                let wf_title = lookup_title(&sw.wf_id);
                let sweep_prefix = format!("Sweep {} point ", sw.id);
                let mut matched_any = false;
                for r in &mut a.rows {
                    let is_sw = sw.points.iter().any(|p| p.job_id == Some(r.id))
                        || r.label.starts_with(&sweep_prefix);
                    if is_sw {
                        matched_any = true;
                        r.wf_id = Some(sw.wf_id.clone());
                        r.wf_title = wf_title.clone();
                        r.label = format!("{progress} · {}", r.label);
                    }
                }
                if !matched_any {
                    a.rows.insert(
                        0,
                        Row {
                            id: sw.id,
                            label: progress,
                            running: true,
                            stage: String::new(),
                            seconds: 0.0,
                            position: 0,
                            priority: 3,
                            owner: "gui".into(),
                            cancel_requested: false,
                            wf_id: Some(sw.wf_id.clone()),
                            wf_title,
                        },
                    );
                }
            }
        }
        a
    }

    /// The busy chip: glyph, words and the counts, in the activity tint; a click opens the queue popover. Drawn only while something runs or waits.
    pub fn busy_chip(&mut self, ui: &mut egui::Ui, activity: &Activity) {
        if activity.is_idle() && !activity.paused && !self.show_queue {
            return;
        }
        let ctx = ui.ctx().clone();
        let text = activity.chip_text();
        let out = egui::Frame::new()
            .fill(theme::warm(&ctx))
            .stroke(Stroke::new(1.0, theme::activity_text(&ctx)))
            .corner_radius(16)
            .inner_margin(egui::Margin::symmetric(12, 5))
            .show(ui, |ui| {
                // painted by hand: the top bar lays out right to left, which would put the glyph after the words
                let font = egui::TextStyle::Body.resolve(ui.style());
                let galley = ui
                    .painter()
                    .layout_no_wrap(text.clone(), font, theme::text(&ctx));
                let (rect, _) = ui.allocate_exact_size(
                    Vec2::new(14.0 + 7.0 + galley.size().x, galley.size().y.max(14.0)),
                    egui::Sense::hover(),
                );
                kit::paint_glyph(
                    ui,
                    egui::pos2(rect.left() + 7.0, rect.center().y),
                    if activity.is_idle() {
                        State::Idle
                    } else {
                        activity.state()
                    },
                );
                ui.painter().galley(
                    egui::pos2(rect.left() + 21.0, rect.center().y - galley.size().y / 2.0),
                    galley,
                    theme::text(&ctx),
                );
            });
        let r = ui.interact(
            out.response.rect,
            ui.scope_id().with("busy-chip"),
            egui::Sense::click(),
        );
        r.widget_info(|| {
            egui::WidgetInfo::labeled(egui::Role::Button, true, format!("Queue: {text}"))
        });
        if r.on_hover_text("What runs and what waits, with cancel, priority and pause")
            .clicked()
        {
            self.show_queue = !self.show_queue;
        }
    }

    /// The queue popover under the chip: one row per job (state, what it does, its stage or its place, priority, Cancel) and Pause / Resume.
    pub fn queue_panel(&mut self, ctx: &egui::Context) {
        if !self.show_queue {
            return;
        }
        let activity = self.activity();
        let runner_status =
            self.shell.ws.as_ref().and_then(|ws| {
                nyx_engine::shared_queue::SharedQueue::new(&ws.root).runner_status()
            });
        let mut act: Vec<(Action, u64)> = vec![];
        let mut jump_to: Option<String> = None;
        let tabbar_bottom_y = ctx.data(|d| {
            d.get_temp::<f32>(egui::Id::unique("tabbar_bottom_y"))
                .unwrap_or(78.0)
        });
        let area = egui::Area::new(egui::Id::unique("queue-popover"))
            .order(egui::Order::Foreground)
            .anchor(Align2::RIGHT_TOP, Vec2::new(-12.0, tabbar_bottom_y + 4.0))
            .show(ctx, |ui| {
                egui::Frame::popup(ui.style())
                    .fill(theme::card(ctx))
                    .stroke(Stroke::new(1.0, theme::edge(ctx)))
                    .inner_margin(egui::Margin::same(14))
                    .show(ui, |ui| {
                        ui.set_width(440.0);
                        ui.label(RichText::new("Queue").strong().size(16.0));
                        if let Some((headline, mem_tip)) =
                            format_runner_summary(runner_status.as_ref(), activity.waiting())
                        {
                            let resp = ui.label(kit::muted(ui, headline).size(12.5));
                            if let Some(tip) = mem_tip {
                                resp.on_hover_text(tip);
                            }
                        }
                        ui.add_space(4.0);
                        if activity.is_idle() {
                            ui.label(kit::muted(ui, "Nothing is running or waiting."));
                        }
                        egui::ScrollArea::vertical()
                            .max_height(340.0)
                            .auto_shrink([false, true])
                            .show(ui, |ui| {
                                for r in &activity.rows {
                                    ui.horizontal(|ui| {
                                        ui.spacing_mut().item_spacing.x = 8.0;
                                        if r.running {
                                            kit::status(ui, State::Running, "Running");
                                        } else {
                                            kit::status(
                                                ui,
                                                State::Waiting,
                                                format!("Waiting, number {}", r.position),
                                            );
                                        }
                                        ui.label(RichText::new(&r.label).strong());
                                        kit::readonly_chip(ui, source_label(&r.owner));
                                        ui.with_layout(
                                            egui::Layout::right_to_left(egui::Align::Center),
                                            |ui| {
                                                if r.cancel_requested {
                                                    ui.add_enabled_ui(false, |ui| {
                                                        ui.small_button("Stopping…")
                                                    });
                                                } else if ui.small_button("Cancel").clicked() {
                                                    act.push((Action::Cancel, r.id));
                                                }
                                                if !r.running {
                                                    let mut p = r.priority;
                                                    egui::ComboBox::from_id_salt((
                                                        "queue-priority",
                                                        r.id,
                                                    ))
                                                    .selected_text(priority_word(p))
                                                    .width(70.0)
                                                    .show_ui(ui, |ui| {
                                                        for q in 1..=3u8 {
                                                            ui.selectable_value(
                                                                &mut p,
                                                                q,
                                                                priority_word(q),
                                                            );
                                                        }
                                                    });
                                                    if p != r.priority {
                                                        act.push((Action::Priority(p), r.id));
                                                    }
                                                }
                                            },
                                        );
                                    });
                                    if let Some(title) = &r.wf_title {
                                        if let Some(wid) = &r.wf_id {
                                            if ui
                                                .link(RichText::new(title).strong())
                                                .on_hover_text("Switch to this workflow")
                                                .clicked()
                                            {
                                                jump_to = Some(wid.clone());
                                            }
                                        } else {
                                            ui.label(RichText::new(title).strong());
                                        }
                                    }
                                    let mut detail: Vec<String> = vec![];
                                    if r.running {
                                        detail.push(if r.stage.is_empty() {
                                            "starting".to_string()
                                        } else {
                                            r.stage.clone()
                                        });
                                        detail.push(fmt::seconds(r.seconds));
                                        if r.cancel_requested {
                                            detail.push(
                                                "cancel requested, it stops at its next check"
                                                    .into(),
                                            );
                                        }
                                    }
                                    if let Some(who) = asked_by(&r.owner) {
                                        detail.push(who.into());
                                    }
                                    if !detail.is_empty() {
                                        ui.label(kit::muted(ui, detail.join(" · ")));
                                    }
                                    ui.add_space(4.0);
                                }
                            });
                        ui.separator();
                        ui.horizontal(|ui| {
                            if ui
                                .button(if activity.paused {
                                    "Resume the queue"
                                } else {
                                    "Pause the queue"
                                })
                                .on_hover_text(
                                    "A paused queue starts nothing new; what runs finishes",
                                )
                                .clicked()
                            {
                                act.push((Action::Pause, 0));
                            }
                            if activity.paused {
                                kit::status(ui, State::Waiting, "Paused: nothing new starts");
                            }
                        });
                    });
            });
        // a click outside the popover (and not on the top bar / chip, where p.y <= tabbar_bottom_y) or Esc closes it
        let esc = ctx.input(|i| i.key_pressed(egui::Key::Escape));
        let outside = ctx.input(|i| i.pointer.any_pressed())
            && !area.response.contains_pointer()
            && ctx
                .input(|i| i.pointer.interact_pos())
                .is_some_and(|p| p.y > tabbar_bottom_y);
        for (what, id) in act {
            match what {
                Action::Cancel => {
                    if self.job.as_ref().is_some_and(|j| j.0 == id) {
                        self.cancel_job();
                    } else {
                        self.cancel_waiting(id);
                    }
                }
                Action::Priority(p) => {
                    self.engine.jobs().set_priority(id, p);
                }
                Action::Pause => {
                    if activity.paused {
                        self.engine.jobs().resume();
                    } else {
                        self.engine.jobs().pause();
                    }
                }
            }
        }
        if let Some(wid) = jump_to {
            if !self.shell.tabs.iter().any(|t| t == &wid) && self.shell.open.contains_key(&wid) {
                self.shell.tabs.push(wid.clone());
            }
            self.show_workflow(&wid);
            self.show_queue = false;
        }
        if esc || outside {
            self.show_queue = false;
        }
        if !activity.is_idle() {
            ctx.request_repaint_after(std::time::Duration::from_millis(250));
        }
    }

    /// The stale band: one line in the activity tint with a glyph, the word and the reason, and a button to solve again when nothing else runs.
    /// Drawn above the result it is about (Results tab) and on the plot (viewport), so a stale field is never read as current.
    pub fn stale_band(&mut self, ui: &mut egui::Ui) {
        let Some(why) = self.current.and_then(|i| self.stale_reason(i)) else {
            return;
        };
        let ctx = ui.ctx().clone();
        let mut again = false;
        egui::Frame::new()
            .fill(theme::warm(&ctx))
            .stroke(Stroke::new(1.0, theme::activity_text(&ctx)))
            .corner_radius(8)
            .inner_margin(egui::Margin::symmetric(10, 6))
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 7.0;
                    kit::glyph(ui, State::Waiting);
                    ui.label(
                        RichText::new("Stale")
                            .strong()
                            .color(theme::activity_text(&ctx)),
                    );
                    ui.label(RichText::new(format!("{why}.")).color(theme::text(&ctx)));
                    if self.busy.is_none() && ui.small_button("Solve again").clicked() {
                        again = true;
                    }
                });
            });
        if again {
            self.shell_compute();
        }
    }

    /// The engine's validated state of `physics`, kept for a third of a second so a frame that asks twice (the plot and the Results tab) does
    /// not hash the project twice; a check, a solve or an edit that ends clears it (`forget_validated`).
    pub fn validated_of(&self, physics: &str) -> nyx_engine::validated::Validated {
        let mut c = self.validated_cache.borrow_mut();
        if let Some((at, p, v)) = c.as_ref() {
            if p == physics && at.elapsed() < std::time::Duration::from_millis(330) {
                return v.clone();
            }
        }
        let v = self.engine.validated(physics);
        *c = Some((std::time::Instant::now(), physics.to_string(), v.clone()));
        v
    }

    pub fn forget_validated(&self) {
        *self.validated_cache.borrow_mut() = None;
    }

    /// The validated state of the result on show (productivity plan P6, ADR 91): a glyph and a word (Exploratory, Checked, Check not affordable),
    /// the engine's reason, and for a result that is not checked a button for the check with the factor and tolerance of the Study tab. Nothing
    /// is drawn for a stale result (the band above says it, and a stale result is never checked) or for a result read from a file.
    /// Renders a calm pill banner when previewing a sweep or recorded run point so users can return to live results.
    pub fn preview_banner(&mut self, ui: &mut egui::Ui) {
        if !self.is_previewing() {
            return;
        }
        let Some(label) = self
            .current
            .and_then(|i| self.results.get(i))
            .and_then(|rv| rv.preview_label().map(str::to_string))
        else {
            return;
        };
        let ctx = ui.ctx().clone();
        let mut back = false;
        egui::Frame::new()
            .fill(theme::tint(&ctx))
            .stroke(Stroke::new(1.0, theme::accent(&ctx)))
            .corner_radius(8)
            .inner_margin(egui::Margin::symmetric(10, 6))
            .show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    ui.spacing_mut().item_spacing.x = 8.0;
                    ui.label(
                        RichText::new(format!("Previewing: {label}"))
                            .strong()
                            .color(theme::accent(&ctx)),
                    );
                    if ui.small_button("Return to live").clicked() {
                        back = true;
                    }
                });
            });
        if back {
            self.return_to_live_results();
        }
    }

    pub fn validated_line(&mut self, ui: &mut egui::Ui) {
        let Some(cur) = self.current else { return };
        if self.results[cur].is_preview() {
            return;
        }
        let Some(physics) = self.results[cur].physics.clone() else {
            return;
        };
        if self.stale_reason(cur).is_some() {
            return;
        }
        let v = self.validated_of(&physics);
        let state = validation_state(v.state);
        let ctx = ui.ctx().clone();
        let not_affordable = v.state == nyx_engine::validated::Validation::NotAffordable;
        let show_check = v.state != nyx_engine::validated::Validation::Checked
            && self.active().as_deref() == Some(physics.as_str())
            && !self.convergence_running();
        let can_check = show_check && !not_affordable;
        let mut check = false;
        ui.horizontal_wrapped(|ui| {
            kit::status(ui, state, state.word());
            ui.monospace(RichText::new(format!("[{}]", v.tier.as_str())).small().color(theme::muted(&ctx)));
            ui.label(RichText::new(v.reason.clone()).color(theme::muted(&ctx)));
            if show_check {
                let label = format!("Check convergence (x{}, tolerance {:e})", self.conv_factor, self.conv_tol);
                if can_check {
                    if ui.small_button(label).on_hover_text("Solves again on a finer mesh and compares every eigenvalue, value and number of the result; the factor and tolerance are set in the Study tab").clicked() {
                        check = true;
                    }
                } else {
                    ui.add_enabled(false, egui::Button::new(label)).on_disabled_hover_text(&v.reason);
                }
            }
        });
        if check {
            self.check_convergence();
        }
    }
}

/// The glyph state of a validated state.
pub fn validation_state(v: nyx_engine::validated::Validation) -> State {
    use nyx_engine::validated::Validation;
    match v {
        Validation::Exploratory => State::Exploratory,
        Validation::Checked => State::Checked,
        Validation::NotAffordable => State::NotAffordable,
    }
}

/// Plain-English origin label for a queue item row.
pub fn source_label(owner: &str) -> &'static str {
    match owner {
        "gui" => "Desktop",
        "ai" => "MCP",
        "cli" | "batch" | "script" => "CLI",
        _ => "Other",
    }
}

fn format_runner_summary(
    status: Option<&nyx_engine::shared_queue::RunnerStatus>,
    waiting_count: usize,
) -> Option<(String, Option<String>)> {
    let st = status?;
    let gib = 1024.0 * 1024.0 * 1024.0_f64;
    let headline = if st.active_slots > 0 || waiting_count > 0 {
        format!(
            "Running {} of {} solves · {} waiting",
            st.active_slots,
            st.max_slots.max(1),
            waiting_count.max(st.queue_depth)
        )
    } else {
        format!("Idle · up to {} solves in parallel", st.max_slots.max(1))
    };
    let mem_tip = (st.ram_budget_bytes > 0).then(|| {
        format!(
            "Memory budget: {:.1} of {:.1} GB estimated",
            (st.reserved_ram_bytes as f64) / gib,
            (st.ram_budget_bytes as f64) / gib
        )
    });
    Some((headline, mem_tip))
}

enum Action {
    Cancel,
    Priority(u8),
    Pause,
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json::json;

    fn entry(id: u64, state: &str, label: &str, position: u64, priority: u64) -> Value {
        json!({ "id": id, "state": state, "label": label, "position": position, "priority": priority, "owner": "gui", "stage": "", "seconds": 0.0 })
    }

    #[test]
    fn finished_jobs_are_not_activity_and_running_comes_first() {
        let list = vec![
            entry(1, "done", "Solving", 0, 1),
            entry(2, "queued", "Sweep point 2", 2, 3),
            entry(3, "running", "Solving", 0, 1),
            entry(4, "queued", "Sweep point 1", 1, 3),
            entry(5, "cancelled", "Solving", 0, 1),
        ];
        let a = Activity::of(&list, false);
        assert_eq!(
            a.rows.iter().map(|r| r.id).collect::<Vec<_>>(),
            vec![3, 4, 2]
        );
        assert_eq!(a.waiting(), 2);
        assert_eq!(a.state(), State::Running);
        assert!(!a.is_idle());
        assert!(Activity::of(&list[..1], false).is_idle());
    }

    #[test]
    fn the_chip_says_only_what_the_engine_reports() {
        let mut running = entry(3, "running", "Solving", 0, 1);
        assert_eq!(
            Activity::of(std::slice::from_ref(&running), false).chip_text(),
            "Solving"
        );
        running["stage"] = json!("factorising");
        let list = vec![
            running.clone(),
            entry(4, "queued", "Sweep point 1", 1, 3),
            entry(5, "queued", "Sweep point 2", 2, 3),
        ];
        assert_eq!(
            Activity::of(&list, false).chip_text(),
            "Solving · factorising · 2 waiting"
        );
        running["cancel_requested"] = json!(true);
        assert_eq!(
            Activity::of(&[running], false).chip_text(),
            "Solving · stopping"
        );
        // nothing runs and the queue is paused: the chip says so; with jobs waiting it counts them
        assert_eq!(Activity::of(&[], true).chip_text(), "Queue paused");
        assert_eq!(
            Activity::of(&[entry(4, "queued", "Solving", 1, 1)], true).chip_text(),
            "Queue paused · 1 waiting"
        );
        assert_eq!(Activity::of(&[], false).chip_text(), "Idle");
    }

    #[test]
    fn a_job_of_another_owner_says_who_asked() {
        assert_eq!(asked_by("ai"), Some("asked by an assistant"));
        assert_eq!(asked_by("gui"), None);
    }

    #[test]
    fn chip_text_prefixes_workflow_title_when_present() {
        let mut a = Activity::of(&[entry(1, "running", "Solving EM waves", 0, 1)], false);
        assert_eq!(a.rows[0].wf_id, None);
        assert_eq!(a.rows[0].wf_title, None);
        a.rows[0].wf_id = Some("wf1".into());
        a.rows[0].wf_title = Some("Waveguide".into());
        assert_eq!(a.chip_text(), "Waveguide · Solving EM waves");
    }

    #[test]
    fn activity_includes_incomplete_sweep_with_progress_and_title() {
        let mut app = App::with_context(egui::Context::default());
        let mut wf = crate::shell::OpenWf::new("wf_sw".into());
        wf.draft_title = "Ring resonator".into();
        app.shell.open.insert("wf_sw".into(), wf);
        app.sweep = Some(crate::sweepui::Active {
            wf_id: "wf_sw".into(),
            exp: "e1".into(),
            id: 42,
            param: "w".into(),
            axes: vec![],
            base: serde_json::Value::Null,
            points: vec![
                crate::sweepui::Pt {
                    value: 1e-6,
                    values: vec![1e-6],
                    label: "w = 1 um".into(),
                    job_id: Some(100),
                    state: "done".into(),
                    stage: String::new(),
                    seconds: 0.2,
                    metrics: Default::default(),
                    error: None,
                    mesh_cells: None,
                    mesh_hash: None,
                    run_id: None,
                    recorded: true,
                },
                crate::sweepui::Pt {
                    value: 2e-6,
                    values: vec![2e-6],
                    label: "w = 2 um".into(),
                    job_id: Some(101),
                    state: "queued".into(),
                    stage: String::new(),
                    seconds: 0.0,
                    metrics: Default::default(),
                    error: None,
                    mesh_cells: None,
                    mesh_hash: None,
                    run_id: None,
                    recorded: false,
                },
            ],
        });
        let act = app.activity();
        assert!(!act.is_idle());
        assert_eq!(act.rows[0].wf_id.as_deref(), Some("wf_sw"));
        assert_eq!(act.rows[0].wf_title.as_deref(), Some("Ring resonator"));
        assert!(
            act.rows[0].label.contains("Sweep 1/2"),
            "got {}",
            act.rows[0].label
        );
        assert!(act.chip_text().contains("Ring resonator"));
        assert!(act.chip_text().contains("Sweep 1/2"));
    }

    #[test]
    fn source_label_and_runner_summary_are_plain_english() {
        assert_eq!(source_label("gui"), "Desktop");
        assert_eq!(source_label("ai"), "MCP");
        assert_eq!(source_label("cli"), "CLI");
        assert_eq!(source_label("batch"), "CLI");
        assert_eq!(source_label("script"), "CLI");

        let st = nyx_engine::shared_queue::RunnerStatus {
            active_slots: 2,
            max_slots: 3,
            active_threads: 8,
            thread_budget: 12,
            reserved_ram_bytes: 4 * 1024 * 1024 * 1024,
            ram_budget_bytes: 20 * 1024 * 1024 * 1024,
            fast_lane_active: false,
            queue_depth: 5,
            slots: vec![],
            updated_ms: 0,
        };
        let (headline, tip) = format_runner_summary(Some(&st), 5).expect("summary");
        assert_eq!(headline, "Running 2 of 3 solves · 5 waiting");
        assert_eq!(
            tip.as_deref(),
            Some("Memory budget: 4.0 of 20.0 GB estimated")
        );
    }
}
