// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! The actions of the window as one table (ADR 88): the "Do something" list of the command palette and the native menu bar are two views of it, so
//! a command cannot be in one and missing from the other. The native menu (`muda`, Windows for now) shows the shortcuts; the keys themselves are
//! handled by the window (`shell_shortcuts`, and egui's own Ctrl +/- for the zoom), so nothing fires twice.

use crate::app::App;
use crate::shell::{Page, Sheet, Sub};
use crate::state::Tab;
use eframe::egui;

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Act {
    New,
    Open,
    ScriptEditor,
    ExportScript,
    ExportCsv,
    CloseTab,
    Quit,
    Undo,
    Redo,
    Palette,
    Dashboard,
    ShowGeometry,
    ShowMaterials,
    ShowPhysics,
    ShowStudy,
    ShowSweep,
    ShowResults,
    ShowRuns,
    PanelWidth(f32),
    ToggleOverview,
    ToggleDrawerTuck,
    ToggleSplitResults,
    ToggleTheme,
    Settings,
    ZoomIn,
    ZoomOut,
    ZoomReset,
    Compute,
    BuildMesh,
    CheckConvergence,
    Stop,
    Versions,
    RevertToLastRun,
    Share,
    Notes,
    OpenFolder,
    HelpShortcuts,
    HelpDocs,
    About,
}

pub struct Item {
    /// the top-level menu it belongs to
    pub menu: &'static str,
    pub label: &'static str,
    /// shown next to the label ("Ctrl+N"); empty when there is none
    pub keys: &'static str,
    pub act: Act,
}

/// Menus in order; the items of a menu in the order of this table.
pub const ACTIONS: [Item; 41] = [
    Item {
        menu: "File",
        label: "New workflow",
        keys: "Ctrl+N",
        act: Act::New,
    },
    Item {
        menu: "File",
        label: "Open a .nyx file",
        keys: "Ctrl+O",
        act: Act::Open,
    },
    Item {
        menu: "File",
        label: "Script (.nys)...",
        keys: "Ctrl+Shift+R",
        act: Act::ScriptEditor,
    },
    Item {
        menu: "File",
        label: "Export as .nys script...",
        keys: "",
        act: Act::ExportScript,
    },
    Item {
        menu: "File",
        label: "Export CSV...",
        keys: "",
        act: Act::ExportCsv,
    },
    Item {
        menu: "File",
        label: "Close tab",
        keys: "Ctrl+W",
        act: Act::CloseTab,
    },
    Item {
        menu: "File",
        label: "Quit",
        keys: "",
        act: Act::Quit,
    },
    Item {
        menu: "Edit",
        label: "Undo",
        keys: "Ctrl+Z",
        act: Act::Undo,
    },
    Item {
        menu: "Edit",
        label: "Redo",
        keys: "Ctrl+Y",
        act: Act::Redo,
    },
    Item {
        menu: "Edit",
        label: "Search or run anything",
        keys: "Ctrl+K",
        act: Act::Palette,
    },
    Item {
        menu: "View",
        label: "Dashboard",
        keys: "",
        act: Act::Dashboard,
    },
    Item {
        menu: "View",
        label: "Geometry",
        keys: "Alt+1",
        act: Act::ShowGeometry,
    },
    Item {
        menu: "View",
        label: "Materials",
        keys: "Alt+2",
        act: Act::ShowMaterials,
    },
    Item {
        menu: "View",
        label: "Conditions",
        keys: "Alt+3",
        act: Act::ShowPhysics,
    },
    Item {
        menu: "View",
        label: "Study",
        keys: "Alt+4",
        act: Act::ShowStudy,
    },
    Item {
        menu: "View",
        label: "Results",
        keys: "Alt+5",
        act: Act::ShowResults,
    },
    Item {
        menu: "View",
        label: "Sweep",
        keys: "Alt+6",
        act: Act::ShowSweep,
    },
    Item {
        menu: "View",
        label: "Runs, plots and compare",
        keys: "Alt+7",
        act: Act::ShowRuns,
    },
    Item {
        menu: "View",
        label: "Toggle Model Overview",
        keys: "Alt+O",
        act: Act::ToggleOverview,
    },
    Item {
        menu: "View",
        label: "Tuck or expand drawer",
        keys: "Ctrl+B",
        act: Act::ToggleDrawerTuck,
    },
    Item {
        menu: "View",
        label: "Toggle Split results view",
        keys: "Alt+S",
        act: Act::ToggleSplitResults,
    },
    Item {
        menu: "View",
        label: "Toggle Dark / Light look",
        keys: "Ctrl+Shift+L",
        act: Act::ToggleTheme,
    },
    Item {
        menu: "View",
        label: "Panel width: Compact",
        keys: "",
        act: Act::PanelWidth(360.0),
    },
    Item {
        menu: "View",
        label: "Panel width: Standard",
        keys: "",
        act: Act::PanelWidth(440.0),
    },
    Item {
        menu: "View",
        label: "Panel width: Wide",
        keys: "",
        act: Act::PanelWidth(560.0),
    },
    Item {
        menu: "View",
        label: "Zoom in",
        keys: "Ctrl+=",
        act: Act::ZoomIn,
    },
    Item {
        menu: "View",
        label: "Zoom out",
        keys: "Ctrl+-",
        act: Act::ZoomOut,
    },
    Item {
        menu: "View",
        label: "Reset zoom",
        keys: "Ctrl+0",
        act: Act::ZoomReset,
    },
    Item {
        menu: "View",
        label: "Settings",
        keys: "",
        act: Act::Settings,
    },
    Item {
        menu: "Run",
        label: "Compute the open experiment",
        keys: "F5",
        act: Act::Compute,
    },
    Item {
        menu: "Run",
        label: "Build mesh",
        keys: "Ctrl+M",
        act: Act::BuildMesh,
    },
    Item {
        menu: "Run",
        label: "Check mesh convergence",
        keys: "",
        act: Act::CheckConvergence,
    },
    Item {
        menu: "Run",
        label: "Stop the run",
        keys: "Esc",
        act: Act::Stop,
    },
    Item {
        menu: "Workflow",
        label: "Versions...",
        keys: "",
        act: Act::Versions,
    },
    Item {
        menu: "Workflow",
        label: "Revert to last run",
        keys: "",
        act: Act::RevertToLastRun,
    },
    Item {
        menu: "Workflow",
        label: "Share / Export .nyx...",
        keys: "",
        act: Act::Share,
    },
    Item {
        menu: "Workflow",
        label: "Workflow notes",
        keys: "",
        act: Act::Notes,
    },
    Item {
        menu: "Workflow",
        label: "Open workflow folder",
        keys: "",
        act: Act::OpenFolder,
    },
    Item {
        menu: "Help",
        label: "Keyboard shortcuts",
        keys: "",
        act: Act::HelpShortcuts,
    },
    Item {
        menu: "Help",
        label: "Documentation",
        keys: "",
        act: Act::HelpDocs,
    },
    Item {
        menu: "Help",
        label: "About nyx and licences",
        keys: "",
        act: Act::About,
    },
];

/// The top-level menus in order.
pub fn menus() -> Vec<&'static str> {
    let mut m: Vec<&'static str> = vec![];
    for i in &ACTIONS {
        if !m.contains(&i.menu) {
            m.push(i.menu);
        }
    }
    m
}

impl App {
    /// Shows a tab of the left panel of the open workflow (the one of the last tab of the window when it was on the Dashboard), with the centre on the model or the runs.
    fn show_tab(&mut self, tab: Tab, sub: Sub, sweep: bool) {
        self.shell.sheet = Sheet::None;
        if let Some(id) = self.ensure_active_workflow() {
            if let Some(w) = self.shell.open.get_mut(&id) {
                w.tab = tab;
                w.sub = sub;
                w.sweep.shown = sweep;
                w.drawer_open = true;
                w.drawer_tucked = false;
            }
            self.tab = tab;
            self.picking = None;
        }
    }

    pub fn toggle_theme_mode(&mut self, ctx: &egui::Context) {
        let dark_now = crate::theme::is_dark(ctx);
        let next_dark = !dark_now;
        if let Some(ws) = &mut self.shell.ws {
            ws.settings.theme = if next_dark { "dark" } else { "light" }.into();
            let _ = ws.save_settings();
            self.sync_look(ctx);
        } else {
            crate::theme::apply_mode(ctx, next_dark);
            self.shell.dark = next_dark;
        }
    }

    pub(crate) fn ensure_active_workflow(&mut self) -> Option<String> {
        if let Page::Workflow(id) = self.shell.page.clone() {
            return Some(id);
        }
        if let Some(id) = self.shell.tabs.last().cloned() {
            self.show_workflow(&id);
            return Some(id);
        }
        self.status = "Open or create a workflow first (Ctrl+N).".into();
        None
    }

    /// In-window themed menu bar generated from `ACTIONS`, plus the Connect menu.
    pub fn bar_ui(&mut self, ui: &mut egui::Ui) {
        let ctx = ui.ctx().clone();
        let mut chosen: Option<Act> = None;
        egui::MenuBar::new().ui(ui, |ui| {
            for name in menus() {
                ui.menu_button(name, |ui| {
                    ui.set_min_width(260.0);
                    let row_w = ui.available_width().max(260.0);
                    let mut first = true;
                    for it in ACTIONS.iter().filter(|it| it.menu == name) {
                        if !first && separator_before(it.act) {
                            ui.separator();
                        }
                        first = false;
                        let mut btn = egui::Button::new(it.label).min_size(egui::vec2(row_w, 24.0));
                        if !it.keys.is_empty() {
                            btn = btn.shortcut_text(it.keys);
                        }
                        if ui.add(btn).clicked() {
                            chosen = Some(it.act);
                            ui.close();
                        }
                    }
                });
            }
            let connect_menu = ui.menu_button("Connect", |ui| self.connect_menu(ui));
            if connect_menu.response.clicked() {
                self.refresh_connect();
            }
        });
        if let Some(act) = chosen {
            self.do_act(&ctx, act);
        }
    }

    /// Does what a menu entry or a palette entry says.
    pub fn do_act(&mut self, ctx: &egui::Context, act: Act) {
        match act {
            Act::New => self.shell.sheet = Sheet::New,
            Act::Open => {
                self.shell.sheet = Sheet::None;
                self.pick_nyx_file();
            }
            Act::ScriptEditor => self.open_nys_script(),
            Act::ExportScript => {
                self.shell.sheet = Sheet::None;
                self.export_script();
            }
            Act::ExportCsv => {
                self.shell.sheet = Sheet::None;
                self.export_csv();
            }
            Act::CloseTab => {
                if let Page::Workflow(id) = self.shell.page.clone() {
                    self.close_tab(&id);
                }
            }
            Act::Quit => ctx.send_viewport_cmd(egui::ViewportCommand::Close),
            Act::Undo => self.undo_edit(),
            Act::Redo => self.redo_edit(),
            Act::Palette => {
                self.shell.sheet = Sheet::Palette;
                self.shell.palette_q.clear();
            }
            Act::Dashboard => {
                self.shell.sheet = Sheet::None;
                self.flush();
                self.shell.page = Page::Dashboard;
                self.sync_nys_on_page_change(None);
            }
            Act::ShowGeometry => self.show_tab(Tab::Geometry, Sub::Main, false),
            Act::ShowMaterials => self.show_tab(Tab::Materials, Sub::Main, false),
            Act::ShowPhysics => self.show_tab(Tab::Physics, Sub::Main, false),
            Act::ShowStudy => self.show_tab(Tab::Study, Sub::Main, false),
            Act::ShowSweep => self.show_tab(Tab::Study, Sub::Main, true),
            Act::ShowResults => self.show_tab(Tab::Results, Sub::Main, false),
            Act::ShowRuns => self.show_tab(Tab::Results, Sub::Runs, false),
            Act::PanelWidth(w) => {
                self.shell.sheet = Sheet::None;
                self.save_inspector_width(Some(w));
                let gen_key = egui::Id::unique("wf_inspector_gen");
                let next_gen = ctx.data(|d| d.get_temp::<u64>(gen_key).unwrap_or(0)) + 1;
                ctx.data_mut(|d| d.insert_temp(gen_key, next_gen));
            }
            Act::ToggleOverview => {
                self.shell.sheet = Sheet::None;
                if let Some(id) = self.ensure_active_workflow() {
                    self.open_picker(ctx, crate::picker::PickerKind::Overview);
                    let open_now =
                        self.active_picker().open == Some(crate::picker::PickerKind::Overview);
                    if let Some(w) = self.shell.open.get_mut(&id) {
                        w.overview_open = open_now;
                    }
                }
            }
            Act::ToggleDrawerTuck => {
                self.shell.sheet = Sheet::None;
                if let Some(id) = self.ensure_active_workflow() {
                    if let Some(w) = self.shell.open.get_mut(&id) {
                        w.drawer_open = true;
                        w.drawer_tucked = !w.drawer_tucked;
                    }
                }
            }
            Act::ToggleSplitResults => {
                self.shell.sheet = Sheet::None;
                if let Some(id) = self.ensure_active_workflow() {
                    if let Some(w) = self.shell.open.get_mut(&id) {
                        w.split_results = !w.split_results;
                        w.sub = Sub::Main;
                    }
                }
            }
            Act::ToggleTheme => {
                self.shell.sheet = Sheet::None;
                self.toggle_theme_mode(ctx);
            }
            Act::Settings => {
                self.shell.sheet = Sheet::None;
                if self.shell.page != Page::Settings {
                    let prev = self.shell.page.clone();
                    self.shell.prev_page = Some(prev.clone());
                    ctx.data_mut(|d| {
                        d.insert_temp(egui::Id::unique("nyx_last_non_settings_page"), prev)
                    });
                }
                self.shell.page = Page::Settings;
            }
            Act::ZoomIn => self.step_user_zoom(ctx, 1.1),
            Act::ZoomOut => self.step_user_zoom(ctx, 1.0 / 1.1),
            Act::ZoomReset => self.reset_user_zoom(ctx),
            Act::Compute => {
                self.shell.sheet = Sheet::None;
                let _ = self.ensure_active_workflow();
                self.shell_compute();
            }
            Act::BuildMesh => {
                self.shell.sheet = Sheet::None;
                self.rebuild_mesh();
            }
            Act::CheckConvergence => {
                self.shell.sheet = Sheet::None;
                self.check_convergence();
            }
            Act::Stop => {
                if self.busy.is_some() {
                    self.shell.confirm_cancel = true;
                }
            }
            Act::Versions => {
                if let Some(id) = self.ensure_active_workflow() {
                    if self.shell.open.get(&id).is_some_and(|w| w.dir.is_some()) {
                        self.shell.sheet = Sheet::Versions;
                        self.shell.version_sel = None;
                    } else {
                        self.shell.sheet = Sheet::None;
                        self.status = "Versions start with the first saved change.".into();
                    }
                }
            }
            Act::RevertToLastRun => {
                self.shell.sheet = Sheet::None;
                self.revert_to_last_run();
            }
            Act::Share => {
                if self.ensure_active_workflow().is_some() {
                    self.shell.sheet = Sheet::Share;
                }
            }
            Act::Notes => {
                self.shell.sheet = Sheet::None;
                if let Some(id) = self.ensure_active_workflow() {
                    if let Some(w) = self.shell.open.get_mut(&id) {
                        w.notes_open = !w.notes_open;
                    }
                }
            }
            Act::OpenFolder => {
                self.shell.sheet = Sheet::None;
                if let Some(id) = self.ensure_active_workflow() {
                    if let Some(d) = self
                        .shell
                        .open
                        .get(&id)
                        .and_then(|w| w.dir.as_ref())
                        .map(|d| d.root.clone())
                    {
                        self.reveal(&d);
                    } else {
                        self.status =
                            "Nothing is saved yet: the folder appears with the first change."
                                .into();
                    }
                }
            }
            Act::HelpShortcuts => {
                self.shell.notice = Some(
                    "Shortcuts: Ctrl+K Command palette · F5 Compute · Ctrl+M Build mesh · Alt+1..7 Tabs · Alt+O Overview · Ctrl+B Drawer · Alt+S Split · Ctrl+Shift+L Theme · Ctrl+Shift+R Script · Ctrl+N/O/W File · Ctrl+=/−/0 Zoom"
                        .into(),
                );
            }
            Act::HelpDocs => {
                self.shell.notice = Some("Run `nyx api list` in a terminal for the engine reference, or open Help > About nyx.".into());
            }
            Act::About => self.shell.sheet = Sheet::About,
        }
    }
}

fn separator_before(act: Act) -> bool {
    match act {
        Act::ScriptEditor
        | Act::CloseTab
        | Act::Palette
        | Act::ShowGeometry
        | Act::ToggleOverview
        | Act::ZoomIn
        | Act::Settings
        | Act::BuildMesh
        | Act::Stop
        | Act::Share
        | Act::Notes
        | Act::About => true,
        Act::PanelWidth(w) => (w - 360.0).abs() < 1.0,
        _ => false,
    }
}

#[cfg(windows)]
fn is_valid_window(hwnd: isize) -> bool {
    #[link(name = "user32")]
    extern "system" {
        fn IsWindow(hwnd: *mut std::ffi::c_void) -> i32;
    }
    if hwnd == 0 {
        return false;
    }
    // SAFETY: `IsWindow` validates whether `hwnd` still identifies a live Win32 window before menu dispatch.
    unsafe { IsWindow(hwnd as _) != 0 }
}

/// The native menu bar (Windows). Other platforms use the command palette until their `muda` integration is tried: GTK on Linux and the main
/// thread on macOS are the risks recorded in docs/ux/UX_MERGED_PLAN.md (R2).
#[cfg(windows)]
pub struct Native {
    _menu: muda::Menu,
    /// ids (indices into `ACTIONS`) clicked since the last frame
    clicked: std::sync::Arc<std::sync::Mutex<Vec<usize>>>,
    /// the window the menu is attached to, and the look it was last given (`Auto` follows the system, which is not what Settings may say)
    hwnd: isize,
    dark: Option<bool>,
}

#[cfg(windows)]
impl Native {
    /// The menu bar takes the look of the window: dark when the window is dark, also when the system is light (and the other way round).
    pub fn set_dark(&mut self, dark: bool) {
        if self.dark == Some(dark) || !is_valid_window(self.hwnd) {
            return;
        }
        let theme = if dark {
            muda::MenuTheme::Dark
        } else {
            muda::MenuTheme::Light
        };
        // SAFETY: `hwnd` passed `IsWindow` and is the window this menu was attached to in `install`; the menu lives as long as `Native`.
        if unsafe { self._menu.set_theme_for_hwnd(self.hwnd, theme) }.is_ok() {
            self.dark = Some(dark);
        }
    }

    /// Builds the menus from `ACTIONS` and attaches them to the window of `cc`. `None` when the window has no Win32 handle or muda refuses.
    pub fn install(cc: &eframe::CreationContext<'_>) -> Option<Native> {
        use muda::{accelerator::Accelerator, Menu, MenuEvent, MenuItem, Submenu};
        use raw_window_handle::{HasWindowHandle, RawWindowHandle};
        let RawWindowHandle::Win32(h) = cc.window_handle().ok()?.as_raw() else {
            return None;
        };
        let hwnd = h.hwnd.get();
        if !is_valid_window(hwnd) {
            return None;
        }
        let menu = Menu::new();
        for name in menus() {
            let sub = Submenu::new(name, true);
            for (i, it) in ACTIONS.iter().enumerate().filter(|(_, it)| it.menu == name) {
                let accel = if it.keys.is_empty() {
                    None
                } else {
                    it.keys.parse::<Accelerator>().ok()
                };
                sub.append(&MenuItem::with_id(i.to_string(), it.label, true, accel))
                    .ok()?;
            }
            menu.append(&sub).ok()?;
        }
        let clicked = std::sync::Arc::new(std::sync::Mutex::new(vec![]));
        let (q, ctx) = (clicked.clone(), cc.egui_ctx.clone());
        MenuEvent::set_event_handler(Some(std::sync::Arc::new(move |e: MenuEvent| {
            if let Ok(i) = e.id().as_ref().parse::<usize>() {
                if let Ok(mut v) = q.lock() {
                    v.push(i);
                }
                ctx.request_repaint();
            }
        })));
        // SAFETY: the handle comes from the live window of this creation context and passed `IsWindow`.
        unsafe {
            menu.init_for_hwnd_with_theme(hwnd, muda::MenuTheme::Auto)
                .ok()?
        };
        Some(Native {
            _menu: menu,
            clicked,
            hwnd,
            dark: None,
        })
    }

    /// The actions clicked in the menu since the last call.
    pub fn take(&self) -> Vec<Act> {
        let v: Vec<usize> = self
            .clicked
            .lock()
            .map(|mut v| std::mem::take(&mut *v))
            .unwrap_or_default();
        v.into_iter()
            .filter_map(|i| ACTIONS.get(i).map(|a| a.act))
            .collect()
    }
}

#[cfg(windows)]
impl Drop for Native {
    fn drop(&mut self) {
        if is_valid_window(self.hwnd) {
            // SAFETY: `self.hwnd` passed `IsWindow` so detaching the menu bar does not touch a destroyed window handle.
            let _ = unsafe { self._menu.remove_for_hwnd(self.hwnd) };
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_table_has_every_menu_and_no_empty_label() {
        assert_eq!(
            menus(),
            vec!["File", "Edit", "View", "Run", "Workflow", "Help"]
        );
        assert!(ACTIONS.iter().all(|a| !a.label.is_empty()));
        // each action appears once: the palette and the menu show one entry per action
        for (i, a) in ACTIONS.iter().enumerate() {
            assert!(
                ACTIONS.iter().skip(i + 1).all(|b| b.act != a.act),
                "{:?} twice",
                a.act
            );
        }
    }

    #[test]
    fn menu_navigation_actions_switch_sections_and_tabs() {
        let ctx = egui::Context::default();
        let mut a = App::with_context(ctx.clone());
        a.new_draft(
            "NavTest",
            crate::shell::Start::Blank {
                physics: "ems".into(),
                three_d: false,
            },
        );
        let wid = match &a.shell.page {
            Page::Workflow(id) => id.clone(),
            other => panic!("expected workflow page, got {other:?}"),
        };
        a.do_act(&ctx, Act::ShowStudy);
        assert_eq!(a.shell.open[&wid].tab, Tab::Study);
        assert!(!a.shell.open[&wid].sweep.shown);

        a.do_act(&ctx, Act::ShowSweep);
        assert_eq!(a.shell.open[&wid].tab, Tab::Study);
        assert!(a.shell.open[&wid].sweep.shown);

        a.do_act(&ctx, Act::ShowMaterials);
        assert_eq!(a.shell.open[&wid].tab, Tab::Materials);

        a.do_act(&ctx, Act::ShowResults);
        assert_eq!(a.shell.open[&wid].tab, Tab::Results);
        a.do_act(&ctx, Act::ShowRuns);
        assert_eq!(a.shell.open[&wid].sub, Sub::Runs);
        a.do_act(&ctx, Act::ShowPhysics);
        assert_eq!(
            a.shell.open[&wid].sub,
            Sub::Main,
            "a tab of the model leaves the runs"
        );

        a.do_act(&ctx, Act::Dashboard);
        assert_eq!(a.shell.page, Page::Dashboard);
        // Running a workflow navigation action from Dashboard jumps back to the open workflow tab
        a.do_act(&ctx, Act::ShowGeometry);
        assert_eq!(a.shell.page, Page::Workflow(wid.clone()));
        assert_eq!(a.shell.open[&wid].tab, Tab::Geometry);

        a.do_act(&ctx, Act::ScriptEditor);
        assert!(a.nys.open);
        assert!(!a.nys.code.trim().is_empty());
    }

    #[test]
    fn menu_labels_shortcuts_and_bar_ui_are_aligned() {
        let find = |act: Act| {
            ACTIONS
                .iter()
                .find(|i| i.act == act)
                .expect("action in table")
        };
        assert_eq!(find(Act::ShowPhysics).label, "Conditions");
        assert_eq!(find(Act::ShowPhysics).keys, "Alt+3");
        assert_eq!(find(Act::ShowStudy).label, "Study");
        assert_eq!(find(Act::ShowStudy).keys, "Alt+4");
        assert_eq!(find(Act::ShowResults).label, "Results");
        assert_eq!(find(Act::ShowResults).keys, "Alt+5");
        assert_eq!(find(Act::ShowSweep).label, "Sweep");
        assert_eq!(find(Act::ShowSweep).keys, "Alt+6");
        assert_eq!(find(Act::ShowRuns).label, "Runs, plots and compare");
        assert_eq!(find(Act::ShowRuns).keys, "Alt+7");
        assert_eq!(find(Act::ZoomReset).label, "Reset zoom");
        assert_eq!(find(Act::Undo).keys, "Ctrl+Z");
        assert_eq!(find(Act::Redo).keys, "Ctrl+Y");
        assert_eq!(find(Act::ExportCsv).menu, "File");
        assert_eq!(find(Act::RevertToLastRun).menu, "Workflow");
        assert_eq!(find(Act::HelpShortcuts).menu, "Help");
        assert_eq!(find(Act::HelpDocs).menu, "Help");

        let ctx = egui::Context::default();
        let mut a = App::with_context(ctx.clone());
        let mut out = ctx.run_ui(Default::default(), |ui| {
            egui::Panel::top("menu_test").show(ui, |ui| a.bar_ui(ui));
        });
        out.textures_delta.clear();
    }

    #[cfg(windows)]
    #[test]
    fn native_menu_ignores_invalid_or_destroyed_hwnd() {
        assert!(!is_valid_window(0));
        assert!(!is_valid_window(-1));
        assert!(!is_valid_window(0xDEAD_BEEF_isize));

        let mut native = Native {
            _menu: muda::Menu::new(),
            clicked: std::sync::Arc::new(std::sync::Mutex::new(vec![])),
            hwnd: 0xDEAD_BEEF_isize,
            dark: None,
        };
        native.set_dark(true);
        assert_eq!(
            native.dark, None,
            "set_dark must not dispatch to an invalid HWND"
        );
    }
}
