// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx: a desktop application for finite-element simulations (window with `eframe`/`egui`, solvers in
//! the engine and the physics crates).
//!
//! Command line: `nyx [FILE]` opens the window (and a project file), `--size WxH` sets the window size,
//! `api list` and `api show COMMAND` print the command reference (see `apicmd`), `check FILE` and `run FILE` check and run a JSON-lines list of engine commands without a window (see `runfile`), `--script "cmd; cmd; ..."` drives the window for tests and screenshots (see `script`), `--batch PROJECT.nyx.json` solves
//! without a window (see `batch`). Modules: `app` (state and layout), the Connect menu (in `app`, backed by the `nyx-connect` crate), `tabs` (the inspector), `viewport` and `scene` (drawing),
//! `state` (the mesh and result on show), `examples`, `colormap`, `theme`.
//! On Windows the program is of the GUI subsystem: no console opens with the window; the command-line modes join the terminal that started them (`console`, ADR 123).
#![cfg_attr(windows, windows_subsystem = "windows")]

/// Writes `text` to stdout, exiting cleanly with status 0 on `BrokenPipe` (`GEN-1`).
/// Flushes Windows NTFS file buffers (`FlushFileBuffers`) when stdout is redirected to a file.
pub(crate) fn write_stdout_str(text: &str) {
    use std::io::Write;
    let write_res = {
        let mut handle = std::io::stdout().lock();
        handle
            .write_all(text.as_bytes())
            .and_then(|()| handle.flush())
    };
    if let Err(err) = write_res {
        if err.kind() == std::io::ErrorKind::BrokenPipe {
            console::flush_std_files();
            std::process::exit(0);
        }
        write_stderr_str(&format!("nyx: stdout write failed: {err}\n"));
        console::flush_std_files();
        std::process::exit(1);
    }
    console::note_stdout_write();
}

/// Writes `text` to stderr and flushes Windows NTFS file buffers when stderr is redirected to a file.
pub(crate) fn write_stderr_str(text: &str) {
    use std::io::Write;
    {
        let mut handle = std::io::stderr().lock();
        let _ = handle
            .write_all(text.as_bytes())
            .and_then(|()| handle.flush());
    }
    console::note_stderr_write();
}

fn exit_with(code: i32) -> ! {
    console::flush_std_files();
    std::process::exit(code);
}

macro_rules! out {
    ($($arg:tt)*) => {{
        crate::write_stdout_str(&format!($($arg)*));
    }};
}

macro_rules! outln {
    () => {{
        crate::write_stdout_str("\n");
    }};
    ($($arg:tt)*) => {{
        let mut s = format!($($arg)*);
        s.push('\n');
        crate::write_stdout_str(&s);
    }};
}

#[allow(unused_macros)]
macro_rules! err {
    ($($arg:tt)*) => {{
        crate::write_stderr_str(&format!($($arg)*));
    }};
}

macro_rules! errln {
    () => {{
        crate::write_stderr_str("\n");
    }};
    ($($arg:tt)*) => {{
        let mut s = format!($($arg)*);
        s.push('\n');
        crate::write_stderr_str(&s);
    }};
}
pub(crate) use {errln, out, outln};

mod activity;
mod apicmd;
mod app;
mod batch;
mod calm;
mod colormap;
mod commands;
mod console;
mod cvd;
mod dashboard;
mod examples;
mod feedback;
mod fmt;
mod forms;
mod geomui;
mod icons;
mod kit;
mod matcmd;
mod menu;
mod picker;
mod regions;
mod runfile;
mod scene;
mod script;
mod sheets;
mod shell;
mod spans;
mod state;
mod storecmd;
mod sweepui;
mod tabs;
mod tamagotchi;
mod theme;
mod tokens;
mod update;
mod viewport;
mod wfview;

fn main() -> eframe::Result {
    nyx_engine::path_guard::harden_process_dll_search();
    nyx_engine::process::opt_out_of_power_throttling();
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    args.retain(|a| !a.starts_with("-psn_"));
    if console::wants_console(&args) {
        console::attach_parent();
    }
    let verbose_version = matches!(args.first().map(String::as_str), Some("-VV"))
        || (matches!(args.first().map(String::as_str), Some("--version" | "-V"))
            && args.get(1).map(String::as_str) == Some("--verbose"));
    if verbose_version {
        let prov = nyx_engine::provenance::build_provenance();
        let (exe_opt, origin) = shell::current_binary_origin();
        let exe = exe_opt
            .map(|p| p.display().to_string())
            .unwrap_or_else(|| "unknown".into());
        let (ws_root, ws_src) =
            nyx_engine::facade::store::workspace::resolve_workspace_root_with_source();
        let mat_report = nyx_engine::materials::material_paths_report();
        let mat_layers = if mat_report.active_dirs.is_empty() {
            format!("{} embedded (only)", mat_report.embedded_count)
        } else {
            let disk = mat_report
                .active_dirs
                .iter()
                .map(|p| p.display().to_string())
                .collect::<Vec<_>>()
                .join(" < ");
            format!("{} embedded < {disk}", mat_report.embedded_count)
        };
        let dirty = if prov.git_dirty { " (dirty)" } else { "" };
        outln!("nyx {}", env!("CARGO_PKG_VERSION"));
        outln!("commit: {}{}", prov.git_commit, dirty);
        outln!("target: {} ({})", prov.target_triple, prov.profile);
        outln!("executable: {exe}");
        outln!("origin: {}", origin.label());
        outln!(
            "workspace: {} (source: {})",
            ws_root.display(),
            ws_src.as_str()
        );
        outln!("materials: {mat_layers}");
        outln!("materials_precedence: {}", mat_report.precedence);
        console::flush_std_files();
        return Ok(());
    }
    if matches!(args.first().map(String::as_str), Some("--version" | "-V")) {
        outln!("nyx {}", env!("CARGO_PKG_VERSION"));
        console::flush_std_files();
        return Ok(());
    }
    if matches!(args.first().map(String::as_str), Some("--help" | "-h")) {
        outln!(
            "nyx {} — finite-element photonics, phononics & electromagnetics\n\n\
             Usage:\n\
               nyx [FILE] [--workspace DIR]        Open the desktop application (optionally loading .nyx.json, .nyx, .nys, .h5)\n\
               nyx --batch FILE [--physics LIST]   Mesh and solve without a window\n\
               nyx check FILE [--json]             Validate a command list or .nys script without running\n\
               nyx run FILE [OPTIONS]              Execute a command list or .nys script headlessly\n\
                 (--workspace DIR, --workflow NAME, --no-store, --store-fields MODE, --keep-fields-last N, --max-workspace-gb X, --isolate, --param KEY=VAL, --params JSON, --progress, --json, --jsonl, --seconds N, --memory MB, --calls N)\n\
               nyx api <list|show|stubs|python>    Print the engine command catalog reference, stubs, or Python client\n\
               nyx rpc [OPTIONS]                   Serve persistent Engine JSON-RPC + binary arrays on stdio\n\
               nyx material <SUBCOMMAND>           Inspect, evaluate, or import materials\n\
               nyx store <usage|prune>             Inspect workspace disk usage or prune heavy HDF5 blobs\n\
               nyx queue <SUBCOMMAND>              Manage the shared workspace solver queue\n\
               nyx --calibrate [--json] [--save]   Measure memory bandwidth and update system profile\n\
               nyx --version | -VV | --help        Print version, verbose binary/workspace info, or this help message",
            env!("CARGO_PKG_VERSION")
        );
        console::flush_std_files();
        return Ok(());
    }
    if matches!(
        args.first().map(String::as_str),
        Some("--calibrate" | "calibrate")
    ) {
        exit_with(nyx_engine::cli_calibrate(&args[1..]));
    }
    // started by an engine as its worker (`--job FOLDER`, see `nyx_engine::worker`): solve, answer on stdout, never open a window
    if args.first().map(String::as_str) == Some("--job") {
        let _ = nyx_engine::init_thread_pool();
        exit_with(nyx_engine::worker::serve(&args));
    }
    if args.first().map(String::as_str) == Some("--worker") {
        let _ = nyx_engine::init_thread_pool_for_role(Some(2));
        exit_with(nyx_engine::worker::serve(&args));
    }
    if args.first().map(String::as_str) == Some("--worker-loop") {
        let _ = nyx_engine::init_thread_pool();
        exit_with(nyx_engine::worker::serve_loop());
    }
    if args.first().map(String::as_str) == Some("queue") {
        exit_with(nyx_engine::shared_queue::cli(&args[1..]));
    }
    if args.first().map(String::as_str) == Some("rpc") {
        exit_with(nyx_engine::rpc::cli(&args[1..]));
    }
    if args.first().map(|a| a.as_str()) == Some("--batch") {
        let _ = nyx_engine::init_thread_pool();
        if let Err((code, e)) = batch::run(&args[1..]) {
            errln!("nyx: {e}");
            exit_with(code);
        }
        console::flush_std_files();
        return Ok(());
    }
    if args.first().map(String::as_str) == Some("api") {
        if let Err((code, msg)) = apicmd::run(&args[1..]) {
            errln!("nyx: {msg}");
            exit_with(code);
        }
        console::flush_std_files();
        return Ok(());
    }
    if args.first().map(String::as_str) == Some("material") {
        if let Err((code, msg)) = matcmd::run(&args[1..]) {
            errln!("nyx: {msg}");
            exit_with(code);
        }
        console::flush_std_files();
        return Ok(());
    }
    if args.first().map(String::as_str) == Some("store") {
        if let Err((code, msg)) = storecmd::run(&args[1..]) {
            errln!("nyx: {msg}");
            exit_with(code);
        }
        console::flush_std_files();
        return Ok(());
    }
    if let Some(which) = args
        .first()
        .map(String::as_str)
        .filter(|a| matches!(*a, "check" | "run"))
    {
        let _ = nyx_engine::init_thread_pool();
        let done = if which == "check" {
            runfile::check(&args[1..])
        } else {
            runfile::run(&args[1..])
        };
        if let Err((code, msg)) = done {
            errln!("nyx: {msg}");
            exit_with(code);
        }
        console::flush_std_files();
        return Ok(());
    }
    let mut script = None;
    if let Some(i) = args.iter().position(|a| a == "--script") {
        if i + 1 < args.len() {
            script = Some(args[i + 1].clone());
            args.drain(i..i + 2);
        }
    }
    let before_nw = args.len();
    args.retain(|a| a != "--new-window");
    let new_window = args.len() != before_nw;
    let mut size = [1400.0, 860.0];
    let mut explicit_size = false;
    if let Some(i) = args.iter().position(|a| a == "--size") {
        if i + 1 < args.len() {
            let v: Vec<f32> = args[i + 1]
                .split('x')
                .filter_map(|x| x.parse().ok())
                .collect();
            if v.len() == 2 {
                size = [v[0], v[1]];
                explicit_size = true;
            }
            args.drain(i..i + 2);
        }
    }
    let mut workspace_override: Option<std::path::PathBuf> = None;
    let mut arg_i = 0usize;
    while arg_i < args.len() {
        if args[arg_i] == "--workspace" && arg_i + 1 < args.len() {
            let p = std::path::PathBuf::from(&args[arg_i + 1]);
            workspace_override = Some(if p.is_relative() {
                std::env::current_dir().map(|c| c.join(&p)).unwrap_or(p)
            } else {
                p
            });
            args.drain(arg_i..arg_i + 2);
            continue;
        }
        if let Some(val) = args[arg_i].strip_prefix("--workspace=") {
            if !val.is_empty() {
                let p = std::path::PathBuf::from(val);
                workspace_override = Some(if p.is_relative() {
                    std::env::current_dir().map(|c| c.join(&p)).unwrap_or(p)
                } else {
                    p
                });
                args.remove(arg_i);
                continue;
            }
        }
        arg_i += 1;
    }
    if let Some(bad) = args
        .iter()
        .find(|a| a.starts_with('-') && a.as_str() != "-")
    {
        errln!("nyx: unknown option '{bad}' (try 'nyx --help')");
        exit_with(2);
    }
    let arg = args.first().cloned();
    let workspace_root = workspace_override
        .unwrap_or_else(nyx_engine::facade::store::workspace::resolve_workspace_root);
    let init_workspace = workspace_root.clone();
    let _gui_lock = if script.is_none() && !new_window {
        match acquire_workspace_lock(&workspace_root, arg.as_deref()) {
            LockResult::Acquired(guard) => Some(guard),
            LockResult::AlreadyRunning => return Ok(()),
            LockResult::Failed(why) => {
                eprintln!("nyx: workspace lock failed: {why}");
                std::process::exit(1);
            }
        }
    } else {
        None
    };
    let (_hw, plan) = nyx_engine::facade::store::compute::resolve_live_compute_plan();
    let gui_cap = (plan.single_job_threads / 2).max(2);
    let _ = nyx_engine::init_thread_pool_for_role(Some(gui_cap));
    let script_has_scale = script
        .as_ref()
        .is_some_and(|s| s.split(';').any(|c| c.trim().starts_with("scale ")));
    let (_, exe_origin) = shell::current_binary_origin();
    let window_title = match exe_origin {
        nyx_connect::installs::BinaryOrigin::CargoBuildTree => "nyx (local build)",
        nyx_connect::installs::BinaryOrigin::CargoInstall => "nyx (cargo)",
        _ => "nyx",
    };
    let mut viewport = eframe::egui::ViewportBuilder::default()
        .with_inner_size(size)
        .with_min_inner_size([900.0, 600.0])
        .with_title(window_title)
        .with_drag_and_drop(true)
        .with_visible(true)
        .with_active(true)
        .with_transparent(false)
        .with_clamp_size_to_monitor_size(true);
    if script.is_none() && !explicit_size && cfg!(windows) {
        viewport = viewport.with_maximized(true);
    }
    if let Some(icon) = window_icon() {
        viewport = viewport.with_icon(icon);
    }
    let mut options = eframe::NativeOptions {
        viewport,
        ..Default::default()
    };
    let wslg = shell::is_wsl();
    if wslg {
        // Explicit FIFO presentation with single-frame queue prevents stale swapchain/compositor borders on WSLg resize/maximize.
        options.wgpu_options.surface = eframe::SurfaceConfig {
            present_mode: eframe::wgpu::PresentMode::Fifo,
            desired_maximum_frame_latency: Some(1),
        };
    } else if cfg!(windows) {
        // Native Windows: avoid Vulkan cross-adapter maximize hangs on dual-GPU AMD systems by
        // preferring DX12 + LowPower (display-attached adapter) with safe DXGI frame latency.
        options.wgpu_options.surface = eframe::SurfaceConfig {
            present_mode: eframe::wgpu::PresentMode::AutoVsync,
            desired_maximum_frame_latency: None,
        };
        if let eframe::egui_wgpu::WgpuSetup::CreateNew(ref mut setup) =
            options.wgpu_options.wgpu_setup
        {
            setup.instance_descriptor.backends =
                eframe::wgpu::Backends::from_env().unwrap_or(eframe::wgpu::Backends::DX12);
            setup.power_preference = eframe::wgpu::PowerPreference::from_env()
                .unwrap_or(eframe::wgpu::PowerPreference::LowPower);
        }
    }
    #[cfg(target_os = "linux")]
    let backend_choice = configure_linux_backend(&mut options, wslg);
    let gpu_log = std::env::var_os("NYX_GPU_LOG").is_some();
    let res = eframe::run_native(
        "nyx",
        options,
        Box::new(move |cc| {
            let mut a = app::App::new_in_workspace(cc, init_workspace);
            if !script_has_scale {
                apply_startup_window_geometry(
                    cc,
                    size,
                    a.shell.last_zoom,
                    script.is_none(),
                    explicit_size,
                );
            } else {
                cc.egui_ctx
                    .send_viewport_cmd(eframe::egui::ViewportCommand::Visible(true));
            }
            if let Some(rs) = &cc.wgpu_render_state {
                let info = rs.adapter.get_info();
                if gpu_log {
                    eprintln!(
                        "nyx: gpu adapter={} backend={:?} type={:?}",
                        info.name, info.backend, info.device_type
                    );
                }
                if wslg && script.is_none() && info.device_type == eframe::wgpu::DeviceType::Cpu {
                    eprintln!(
                        "nyx: running under WSLg with software rendering ({}); graphics may be slower.",
                        info.name
                    );
                }
            }
            #[cfg(windows)]
            if script.is_none() && std::env::var_os("NYX_NATIVE_MENU").is_some() {
                a.shell.native_menu = menu::Native::install(cc);
            }
            a.solve_in_child_processes();
            if let Some(p) = &arg {
                a.open_path(std::path::PathBuf::from(p));
            }
            if let Some(s) = &script {
                a.script = s
                    .split(';')
                    .map(|c| c.trim().to_string())
                    .filter(|c| !c.is_empty())
                    .collect();
            }
            a.maybe_start_auto_update_check(script.is_some());
            Ok(Box::new(a))
        }),
    );
    #[cfg(target_os = "linux")]
    if let Err(err) = &res {
        if wslg {
            eprintln!(
                "nyx: GUI window failed on {backend_choice} under WSLg ({err}). Try WINIT_UNIX_BACKEND=x11 if Wayland is unstable."
            );
        }
    }
    res
}

#[cfg(target_os = "linux")]
fn configure_linux_backend(options: &mut eframe::NativeOptions, wslg: bool) -> &'static str {
    use winit::platform::wayland::EventLoopBuilderExtWayland;
    use winit::platform::x11::EventLoopBuilderExtX11;
    let req = std::env::var("WINIT_UNIX_BACKEND")
        .ok()
        .map(|s| s.to_ascii_lowercase());
    let has_x11 = std::env::var_os("DISPLAY").is_some_and(|v| !v.is_empty());
    let has_wayland = std::env::var_os("WAYLAND_DISPLAY").is_some_and(|v| !v.is_empty())
        || std::env::var_os("WAYLAND_SOCKET").is_some_and(|v| !v.is_empty());
    match req.as_deref() {
        Some("x11") => {
            options.event_loop_builder = Some(Box::new(|b| {
                b.with_x11();
            }));
            "x11"
        }
        Some("wayland") => {
            options.event_loop_builder = Some(Box::new(|b| {
                b.with_wayland();
            }));
            "wayland"
        }
        _ if wslg && has_x11 => {
            // WSLg's Wayland socket frequently fails with `Broken pipe (os error 32)`; X11/XWayland is reliable.
            options.event_loop_builder = Some(Box::new(|b| {
                b.with_x11();
            }));
            "x11"
        }
        _ if has_wayland => "wayland",
        _ => "default",
    }
}

fn apply_startup_window_geometry(
    cc: &eframe::CreationContext<'_>,
    req_logical: [f32; 2],
    scale: f32,
    allow_maximize: bool,
    explicit_size: bool,
) {
    let mon_logical = cc
        .winit_window()
        .and_then(|w| w.current_monitor())
        .map(|m| {
            let sf = m.scale_factor().max(0.5) as f32;
            let sz = m.size();
            [sz.width as f32 / sf, sz.height as f32 / sf]
        });
    let safe_scale = if scale.is_finite() && scale > 0.0 {
        scale.clamp(0.5, 3.0)
    } else {
        1.0
    };
    let effective_req = if explicit_size {
        req_logical
    } else {
        let mon_unscaled = mon_logical.map(|[w, h]| [w / safe_scale, h / safe_scale]);
        shell::default_restored_window_size(req_logical, mon_unscaled)
    };
    let (inner, min_inner, exceeds) =
        shell::compute_startup_window_size(effective_req, [900.0, 600.0], scale, mon_logical);
    cc.egui_ctx
        .send_viewport_cmd(eframe::egui::ViewportCommand::MinInnerSize(
            min_inner.into(),
        ));
    let want_maximize = allow_maximize && (exceeds || (cfg!(windows) && !explicit_size));
    if !want_maximize {
        cc.egui_ctx
            .send_viewport_cmd(eframe::egui::ViewportCommand::InnerSize(inner.into()));
    }
    if let Some(w) = cc.winit_window() {
        if !want_maximize && !w.is_maximized() {
            let _ = w.request_inner_size(winit::dpi::LogicalSize::new(inner[0], inner[1]));
            if let (Some(m), Ok(pos)) = (w.current_monitor(), w.outer_position()) {
                let mpos = m.position();
                let msz = m.size();
                let sf = m.scale_factor().max(0.5) as f32;
                let phys_w = (inner[0] * sf).round() as i32;
                let phys_h = (inner[1] * sf).round() as i32;
                let (nx, ny) = if !explicit_size {
                    (
                        mpos.x + ((msz.width as i32 - phys_w) / 2).max(0),
                        mpos.y + ((msz.height as i32 - phys_h) / 2).max(0),
                    )
                } else {
                    let max_x = mpos.x + (msz.width as i32 - phys_w).max(0);
                    let max_y = mpos.y + (msz.height as i32 - phys_h).max(0);
                    (pos.x.clamp(mpos.x, max_x), pos.y.clamp(mpos.y, max_y))
                };
                if nx != pos.x || ny != pos.y {
                    w.set_outer_position(winit::dpi::PhysicalPosition::new(nx, ny));
                }
            }
        }
        w.set_visible(true);
    }
    cc.egui_ctx
        .send_viewport_cmd(eframe::egui::ViewportCommand::Visible(true));
    if allow_maximize {
        cc.egui_ctx
            .send_viewport_cmd(eframe::egui::ViewportCommand::Focus);
        if want_maximize {
            cc.egui_ctx
                .send_viewport_cmd(eframe::egui::ViewportCommand::Maximized(true));
        }
    }
}

/// The nyx mark as the icon of the window (title bar, taskbar, Alt+Tab): the same picture as the top bar, scaled once with a good filter.
fn window_icon() -> Option<eframe::egui::IconData> {
    let img = image::load_from_memory(include_bytes!("../../../docs/brand/nyx-mark.png"))
        .ok()?
        .to_rgba8();
    let img = image::imageops::resize(&img, 256, 256, image::imageops::FilterType::Lanczos3);
    Some(eframe::egui::IconData {
        rgba: img.into_raw(),
        width: 256,
        height: 256,
    })
}

enum LockResult {
    Acquired(WorkspaceLockGuard),
    AlreadyRunning,
    Failed(String),
}

struct WorkspaceLockGuard {
    // `_file` drops first so metadata is closed before releasing the OS mutex.
    _file: Option<std::fs::File>,
    #[cfg(windows)]
    _mutex: WindowsWorkspaceMutex,
}

fn unix_secs() -> u64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0)
}

fn ensure_lock_workspace(workspace: &std::path::Path) -> Result<(), String> {
    match std::fs::symlink_metadata(workspace) {
        Ok(meta) => {
            if nyx_engine::path_guard::is_reparse_or_symlink(&meta) || !meta.is_dir() {
                return Err(format!(
                    "workspace {} is a symbolic link or non-directory",
                    workspace.display()
                ));
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                if meta.uid() != nyx_engine::path_guard::current_euid() {
                    return Err(format!(
                        "workspace {} is owned by another user",
                        workspace.display()
                    ));
                }
            }
            Ok(())
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            std::fs::create_dir_all(workspace).map_err(|e| format!("{}: {e}", workspace.display()))
        }
        Err(e) => Err(format!("{}: {e}", workspace.display())),
    }
}

fn validate_lock_file_path(lock_path: &std::path::Path) -> Result<(), String> {
    match std::fs::symlink_metadata(lock_path) {
        Ok(meta) => {
            if nyx_engine::path_guard::is_reparse_or_symlink(&meta) || !meta.is_file() {
                return Err(format!(
                    "refusing symbolic link or non-regular file at {}",
                    lock_path.display()
                ));
            }
            #[cfg(unix)]
            {
                use std::os::unix::fs::MetadataExt;
                if meta.uid() != nyx_engine::path_guard::current_euid() {
                    return Err(format!("{} is owned by another user", lock_path.display()));
                }
            }
            Ok(())
        }
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
        Err(e) => Err(format!("{}: {e}", lock_path.display())),
    }
}

fn write_open_request(
    workspace: &std::path::Path,
    raw_arg: Option<&str>,
    mismatch_exe: Option<&str>,
) -> std::io::Result<()> {
    let mut obj = serde_json::Map::new();
    if let Some(arg) = raw_arg {
        let p = std::path::PathBuf::from(arg);
        let abs = if p.is_relative() {
            std::env::current_dir().map(|cwd| cwd.join(&p)).unwrap_or(p)
        } else {
            p
        };
        obj.insert(
            "path".into(),
            serde_json::Value::String(abs.to_string_lossy().into_owned()),
        );
    }
    if let Some(other) = mismatch_exe {
        obj.insert(
            "mismatch_exe".into(),
            serde_json::Value::String(other.to_string()),
        );
    }
    obj.insert("pid".into(), serde_json::json!(std::process::id()));
    obj.insert("ts".into(), serde_json::json!(unix_secs()));
    let payload = serde_json::Value::Object(obj);
    let bytes = serde_json::to_vec(&payload).unwrap_or_default();
    let dst = workspace.join("open-request.json");
    if let Ok(meta) = std::fs::symlink_metadata(&dst) {
        if nyx_engine::path_guard::is_reparse_or_symlink(&meta) || !meta.is_file() {
            return Err(std::io::Error::new(
                std::io::ErrorKind::PermissionDenied,
                format!("refusing symbolic link or non-file {}", dst.display()),
            ));
        }
        #[cfg(unix)]
        {
            use std::os::unix::fs::MetadataExt;
            if meta.uid() != nyx_engine::path_guard::current_euid() {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::PermissionDenied,
                    format!("{} is owned by another user", dst.display()),
                ));
            }
        }
    }
    nyx_engine::path_guard::write_private_atomic(&dst, &bytes)
}

fn write_lock_lease(file: &mut std::fs::File) {
    use std::io::{Seek, SeekFrom, Write};
    let exe = std::env::current_exe()
        .ok()
        .map(|p| p.display().to_string())
        .unwrap_or_default();
    let lease = serde_json::json!({
        "pid": std::process::id(),
        "exe": exe,
        "version": env!("CARGO_PKG_VERSION"),
        "ts": unix_secs(),
    });
    let _ = file.set_len(0);
    let _ = file.seek(SeekFrom::Start(0));
    let _ = file.write_all(lease.to_string().as_bytes());
    let _ = file.flush();
}

fn norm_exe_cmp(p: &std::path::Path) -> String {
    let can = std::fs::canonicalize(p).unwrap_or_else(|_| p.to_path_buf());
    let s = can.to_string_lossy();
    let trimmed = s.strip_prefix(r"\\?\").unwrap_or(&s);
    if cfg!(windows) {
        trimmed.to_ascii_lowercase()
    } else {
        trimmed.to_string()
    }
}

fn check_lock_exe_mismatch(lock_path: &std::path::Path) -> Option<(String, String)> {
    let bytes = nyx_engine::path_guard::read_verified_private_file(lock_path, 64 * 1024).ok()?;
    let v: serde_json::Value = serde_json::from_slice(&bytes).ok()?;
    let holder = v
        .get("exe")
        .and_then(|s| s.as_str())
        .filter(|s| !s.is_empty())?;
    let current = std::env::current_exe().ok()?;
    if norm_exe_cmp(std::path::Path::new(holder)) != norm_exe_cmp(&current) {
        Some((holder.to_string(), current.display().to_string()))
    } else {
        None
    }
}

fn handle_already_running(
    workspace: &std::path::Path,
    lock_path: &std::path::Path,
    open_arg: Option<&str>,
) {
    let mismatch = check_lock_exe_mismatch(lock_path);
    if let Some((ref holder, ref current)) = mismatch {
        eprintln!(
            "nyx: warning: workspace '{}' is already held by a different binary ({holder}); refusing to compete from {current}.",
            workspace.display()
        );
    }
    if open_arg.is_some() || mismatch.is_some() {
        let _ = write_open_request(
            workspace,
            open_arg,
            mismatch.as_ref().map(|(_, cur)| cur.as_str()),
        );
    }
}

#[cfg(windows)]
fn read_lock_holder_pid(lock_path: &std::path::Path) -> Option<u32> {
    let bytes = nyx_engine::path_guard::read_verified_private_file(lock_path, 64 * 1024).ok()?;
    let v: serde_json::Value = serde_json::from_slice(&bytes).ok()?;
    v.get("pid")
        .and_then(|x| x.as_u64())
        .and_then(|n| u32::try_from(n).ok())
        .filter(|&pid| pid > 0)
}

#[cfg(windows)]
fn fnv1a_128_hex(s: &str) -> String {
    const OFFSET: u128 = 0x6c62272e07bb014262b821756295c58d;
    const PRIME: u128 = 0x0000000001000000000000000000013b;
    let mut h = OFFSET;
    for &b in s.as_bytes() {
        h ^= b as u128;
        h = h.wrapping_mul(PRIME);
    }
    format!("{h:032x}")
}

#[cfg(windows)]
fn active_windows_lock_keys() -> &'static std::sync::Mutex<std::collections::HashSet<String>> {
    static ACTIVE: std::sync::OnceLock<std::sync::Mutex<std::collections::HashSet<String>>> =
        std::sync::OnceLock::new();
    ACTIVE.get_or_init(|| std::sync::Mutex::new(std::collections::HashSet::new()))
}

#[cfg(windows)]
mod win_lock_ffi {
    pub type Handle = *mut core::ffi::c_void;
    pub const WAIT_OBJECT_0: u32 = 0x0000_0000;
    pub const WAIT_ABANDONED: u32 = 0x0000_0080;
    pub const WAIT_TIMEOUT: u32 = 0x0000_0102;
    pub const INFINITE: u32 = 0xFFFF_FFFF;
    #[link(name = "kernel32")]
    unsafe extern "system" {
        pub fn CreateEventW(
            sec: *const core::ffi::c_void,
            manual_reset: i32,
            initial_state: i32,
            name: *const u16,
        ) -> Handle;
        pub fn SetEvent(handle: Handle) -> i32;
        pub fn CreateMutexW(
            sec: *const core::ffi::c_void,
            initial_owner: i32,
            name: *const u16,
        ) -> Handle;
        pub fn WaitForSingleObject(handle: Handle, millis: u32) -> u32;
        pub fn ReleaseMutex(handle: Handle) -> i32;
        pub fn CloseHandle(handle: Handle) -> i32;
    }
}

#[cfg(windows)]
struct WindowsWorkspaceMutex {
    key: String,
    stop_event: usize,
    thread: Option<std::thread::JoinHandle<()>>,
}

#[cfg(windows)]
impl Drop for WindowsWorkspaceMutex {
    fn drop(&mut self) {
        // SAFETY: `stop_event` is a valid Win32 event handle owned exclusively by this guard.
        unsafe {
            win_lock_ffi::SetEvent(self.stop_event as win_lock_ffi::Handle);
        }
        if let Some(handle) = self.thread.take() {
            let _ = handle.join();
        }
        // SAFETY: The lock-keeper thread has exited and no longer touches `stop_event`.
        unsafe {
            win_lock_ffi::CloseHandle(self.stop_event as win_lock_ffi::Handle);
        }
        active_windows_lock_keys()
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .remove(&self.key);
    }
}

/// Acquires a per-workspace Windows named mutex on a dedicated non-GPU thread so forced
/// process termination immediately abandons the OS mutex rather than leaving a zombie lock.
#[cfg(windows)]
fn acquire_windows_workspace_mutex(key: String) -> Result<Option<WindowsWorkspaceMutex>, String> {
    {
        let mut active = active_windows_lock_keys()
            .lock()
            .unwrap_or_else(|e| e.into_inner());
        if !active.insert(key.clone()) {
            return Ok(None);
        }
    }
    let remove_key = |k: &str| {
        active_windows_lock_keys()
            .lock()
            .unwrap_or_else(|e| e.into_inner())
            .remove(k);
    };
    let name_utf16: Vec<u16> = format!("Local\\NyxGuiWorkspace-{}", fnv1a_128_hex(&key))
        .encode_utf16()
        .chain(std::iter::once(0))
        .collect();
    // SAFETY: Standard Win32 unnamed manual-reset event creation.
    let stop_event =
        unsafe { win_lock_ffi::CreateEventW(core::ptr::null(), 1, 0, core::ptr::null()) };
    if stop_event.is_null() {
        let err = std::io::Error::last_os_error();
        remove_key(&key);
        return Err(format!("CreateEventW failed: {err}"));
    }
    let stop_raw = stop_event as usize;
    let (tx, rx) = std::sync::mpsc::channel::<Result<bool, String>>();
    let spawn_res = std::thread::Builder::new()
        .name("nyx-gui-lock".into())
        .spawn(move || {
            // SAFETY: `name_utf16` is null-terminated UTF-16; `stop_raw` remains open until `Drop` joins this thread.
            unsafe {
                let mutex = win_lock_ffi::CreateMutexW(core::ptr::null(), 0, name_utf16.as_ptr());
                if mutex.is_null() {
                    let err = std::io::Error::last_os_error();
                    let _ = tx.send(Err(format!("CreateMutexW failed: {err}")));
                    return;
                }
                let rc = win_lock_ffi::WaitForSingleObject(mutex, 0);
                if rc == win_lock_ffi::WAIT_OBJECT_0 || rc == win_lock_ffi::WAIT_ABANDONED {
                    let _ = tx.send(Ok(true));
                    win_lock_ffi::WaitForSingleObject(
                        stop_raw as win_lock_ffi::Handle,
                        win_lock_ffi::INFINITE,
                    );
                    win_lock_ffi::ReleaseMutex(mutex);
                    win_lock_ffi::CloseHandle(mutex);
                } else if rc == win_lock_ffi::WAIT_TIMEOUT {
                    win_lock_ffi::CloseHandle(mutex);
                    let _ = tx.send(Ok(false));
                } else {
                    let err = std::io::Error::last_os_error();
                    win_lock_ffi::CloseHandle(mutex);
                    let _ = tx.send(Err(format!("WaitForSingleObject failed: {err}")));
                }
            }
        });
    let thread = match spawn_res {
        Ok(t) => t,
        Err(e) => {
            // SAFETY: Thread did not spawn; closing `stop_event` immediately is safe.
            unsafe {
                win_lock_ffi::CloseHandle(stop_event);
            }
            remove_key(&key);
            return Err(format!("failed to spawn nyx-gui-lock thread: {e}"));
        }
    };
    match rx.recv() {
        Ok(Ok(true)) => Ok(Some(WindowsWorkspaceMutex {
            key,
            stop_event: stop_raw,
            thread: Some(thread),
        })),
        Ok(Ok(false)) => {
            let _ = thread.join();
            // SAFETY: Thread exited before closing `stop_event`.
            unsafe {
                win_lock_ffi::CloseHandle(stop_event);
            }
            remove_key(&key);
            Ok(None)
        }
        Ok(Err(why)) => {
            let _ = thread.join();
            // SAFETY: Thread exited before closing `stop_event`.
            unsafe {
                win_lock_ffi::CloseHandle(stop_event);
            }
            remove_key(&key);
            Err(why)
        }
        Err(_) => {
            let _ = thread.join();
            // SAFETY: Thread exited before closing `stop_event`.
            unsafe {
                win_lock_ffi::CloseHandle(stop_event);
            }
            remove_key(&key);
            Err("nyx-gui-lock thread terminated unexpectedly".into())
        }
    }
}

#[cfg(windows)]
fn open_windows_lock_file(lock_path: &std::path::Path) -> std::io::Result<std::fs::File> {
    use std::os::windows::fs::OpenOptionsExt;
    // `FILE_SHARE_READ | FILE_SHARE_DELETE` (1 | 4): blocks a second writer while letting metadata
    // readers inspect the lease and letting recovery rename aside a dead process's handle on NTFS.
    std::fs::OpenOptions::new()
        .write(true)
        .create(true)
        .truncate(false)
        .share_mode(1 | 4)
        .open(lock_path)
}

#[cfg(windows)]
fn remove_stale_lock_remnants(workspace: &std::path::Path) {
    let Ok(entries) = std::fs::read_dir(workspace) else {
        return;
    };
    for entry in entries.flatten() {
        if entry
            .file_name()
            .to_str()
            .is_some_and(|n| n.starts_with("nyx-gui.lock.stale."))
        {
            let _ = std::fs::remove_file(entry.path());
        }
    }
}

#[cfg(windows)]
fn acquire_workspace_lock(workspace: &std::path::Path, open_arg: Option<&str>) -> LockResult {
    if let Err(e) = ensure_lock_workspace(workspace) {
        return LockResult::Failed(e);
    }
    let lock_path = workspace.join("nyx-gui.lock");
    if let Err(e) = validate_lock_file_path(&lock_path) {
        return LockResult::Failed(e);
    }
    let mutex = match acquire_windows_workspace_mutex(norm_exe_cmp(workspace)) {
        Ok(Some(m)) => m,
        Ok(None) => {
            handle_already_running(workspace, &lock_path, open_arg);
            focus_existing_nyx_window();
            return LockResult::AlreadyRunning;
        }
        Err(e) => return LockResult::Failed(e),
    };
    remove_stale_lock_remnants(workspace);
    match open_windows_lock_file(&lock_path) {
        Ok(mut file) => {
            write_lock_lease(&mut file);
            LockResult::Acquired(WorkspaceLockGuard {
                _file: Some(file),
                _mutex: mutex,
            })
        }
        Err(e) if e.raw_os_error() == Some(32) => {
            if let Some(pid) = read_lock_holder_pid(&lock_path) {
                if nyx_engine::facade::store::flow::is_pid_alive(pid) {
                    drop(mutex);
                    handle_already_running(workspace, &lock_path, open_arg);
                    focus_existing_nyx_window();
                    return LockResult::AlreadyRunning;
                }
            }
            let stale_path = workspace.join(format!("nyx-gui.lock.stale.{}", std::process::id()));
            let _ = std::fs::remove_file(&stale_path);
            let mut recovered_file = None;
            if std::fs::rename(&lock_path, &stale_path).is_ok() {
                let _ = std::fs::remove_file(&stale_path);
                if let Ok(mut file) = open_windows_lock_file(&lock_path) {
                    write_lock_lease(&mut file);
                    recovered_file = Some(file);
                }
            }
            LockResult::Acquired(WorkspaceLockGuard {
                _file: recovered_file,
                _mutex: mutex,
            })
        }
        Err(e) => LockResult::Failed(format!("{}: {e}", lock_path.display())),
    }
}

#[cfg(windows)]
fn current_exe_basename() -> String {
    std::env::current_exe()
        .ok()
        .and_then(|p| p.file_name().map(|n| n.to_string_lossy().into_owned()))
        .filter(|s| !s.is_empty())
        .unwrap_or_else(|| "nyx.exe".to_string())
}

#[cfg(windows)]
fn process_matches_exe_basename(pid: u32, expected_basename: &str) -> bool {
    use std::ffi::OsString;
    use std::os::windows::ffi::OsStringExt;
    if pid == 0 {
        return false;
    }
    type Handle = *mut core::ffi::c_void;
    const PROCESS_QUERY_LIMITED_INFORMATION: u32 = 0x1000;
    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn OpenProcess(desired_access: u32, inherit_handles: i32, process_id: u32) -> Handle;
        fn QueryFullProcessImageNameW(
            process: Handle,
            flags: u32,
            exe_name: *mut u16,
            size: *mut u32,
        ) -> i32;
        fn CloseHandle(handle: Handle) -> i32;
    }
    // SAFETY: Standard Win32 limited process query; handle is always closed when non-null, and buffer length is checked.
    unsafe {
        let handle = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, 0, pid);
        if handle.is_null() {
            return false;
        }
        let mut buf = [0u16; 1024];
        let mut len = buf.len() as u32;
        let ok = QueryFullProcessImageNameW(handle, 0, buf.as_mut_ptr(), &mut len);
        CloseHandle(handle);
        if ok == 0 || len == 0 || (len as usize) > buf.len() {
            return false;
        }
        let exe_path = OsString::from_wide(&buf[..len as usize]);
        std::path::Path::new(&exe_path)
            .file_name()
            .and_then(|n| n.to_str())
            .is_some_and(|name| name.eq_ignore_ascii_case(expected_basename))
    }
}

#[cfg(windows)]
fn focus_existing_nyx_window() {
    type Hwnd = isize;
    type Lparam = isize;
    type Bool = i32;
    #[link(name = "user32")]
    unsafe extern "system" {
        fn EnumWindows(cb: unsafe extern "system" fn(Hwnd, Lparam) -> Bool, lparam: Lparam)
            -> Bool;
        fn GetWindowTextW(hwnd: Hwnd, buf: *mut u16, max_count: i32) -> i32;
        fn IsWindowVisible(hwnd: Hwnd) -> Bool;
        fn IsIconic(hwnd: Hwnd) -> Bool;
        fn ShowWindow(hwnd: Hwnd, cmd: i32) -> Bool;
        fn SetForegroundWindow(hwnd: Hwnd) -> Bool;
        fn GetWindowThreadProcessId(hwnd: Hwnd, pid: *mut u32) -> u32;
    }
    struct SearchState {
        expected_exe: String,
        found: Option<Hwnd>,
    }
    const SW_RESTORE: i32 = 9;
    unsafe extern "system" fn enum_cb(hwnd: Hwnd, lparam: Lparam) -> Bool {
        // SAFETY: Win32 passes a live window handle and our `SearchState` pointer in `lparam`.
        unsafe {
            if IsWindowVisible(hwnd) == 0 {
                return 1;
            }
            let mut pid: u32 = 0;
            GetWindowThreadProcessId(hwnd, &mut pid);
            if pid == 0 || pid == std::process::id() {
                return 1;
            }
            let state = &mut *(lparam as *mut SearchState);
            if !process_matches_exe_basename(pid, &state.expected_exe) {
                return 1;
            }
            let mut buf = [0u16; 64];
            let len = GetWindowTextW(hwnd, buf.as_mut_ptr(), buf.len() as i32);
            if len > 0 {
                let title = String::from_utf16_lossy(&buf[..len as usize]);
                if title == "nyx" || title.starts_with("nyx ") || title.starts_with("nyx —") {
                    state.found = Some(hwnd);
                    return 0;
                }
            }
        }
        1
    }
    let mut state = SearchState {
        expected_exe: current_exe_basename(),
        found: None,
    };
    // SAFETY: `state` lives on the stack for the synchronous duration of `EnumWindows`.
    unsafe {
        EnumWindows(enum_cb, (&mut state as *mut SearchState) as Lparam);
        if let Some(hwnd) = state.found {
            if IsIconic(hwnd) != 0 {
                ShowWindow(hwnd, SW_RESTORE);
            }
            SetForegroundWindow(hwnd);
        }
    }
}

#[cfg(unix)]
#[allow(dead_code)]
fn unix_pid_alive(pid: u32) -> bool {
    if pid == 0 || pid > i32::MAX as u32 {
        return false;
    }
    // SAFETY: `pid` is checked to lie within `1..=i32::MAX`; signal 0 probes process existence.
    let rc = unsafe { libc::kill(pid as libc::pid_t, 0) };
    if rc == 0 {
        return true;
    }
    std::io::Error::last_os_error().raw_os_error() == Some(libc::EPERM)
}

#[cfg(unix)]
fn acquire_workspace_lock(workspace: &std::path::Path, open_arg: Option<&str>) -> LockResult {
    use std::os::fd::AsRawFd;
    use std::os::unix::fs::{MetadataExt, OpenOptionsExt, PermissionsExt};
    if let Err(e) = ensure_lock_workspace(workspace) {
        return LockResult::Failed(e);
    }
    let lock_path = workspace.join("nyx-gui.lock");
    if let Err(e) = validate_lock_file_path(&lock_path) {
        return LockResult::Failed(e);
    }
    let mut file = match std::fs::OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(false)
        .mode(0o600)
        .open(&lock_path)
    {
        Ok(f) => f,
        Err(e) => return LockResult::Failed(format!("{}: {e}", lock_path.display())),
    };
    let meta = match file.metadata() {
        Ok(m) => m,
        Err(e) => return LockResult::Failed(format!("{}: {e}", lock_path.display())),
    };
    if !meta.is_file() || meta.uid() != nyx_engine::path_guard::current_euid() {
        return LockResult::Failed(format!(
            "{} has invalid file type or owner",
            lock_path.display()
        ));
    }
    if (meta.mode() & 0o7777) != 0o600 {
        let _ = file.set_permissions(std::fs::Permissions::from_mode(0o600));
    }
    // SAFETY: `file.as_raw_fd()` is an open file descriptor owned by `file`.
    let rc = unsafe { libc::flock(file.as_raw_fd(), libc::LOCK_EX | libc::LOCK_NB) };
    if rc == 0 {
        write_lock_lease(&mut file);
        return LockResult::Acquired(WorkspaceLockGuard { _file: Some(file) });
    }
    let err = std::io::Error::last_os_error();
    if matches!(err.raw_os_error(), Some(code) if code == libc::EWOULDBLOCK || code == libc::EAGAIN)
    {
        handle_already_running(workspace, &lock_path, open_arg);
        return LockResult::AlreadyRunning;
    }
    LockResult::Failed(format!("{}: {err}", lock_path.display()))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn workspace_lock_prevents_second_instance_and_writes_open_request() {
        let dir = std::env::temp_dir().join(format!("nyx-lock-test-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();

        let first = acquire_workspace_lock(&dir, None);
        assert!(matches!(first, LockResult::Acquired(_)));

        let second = acquire_workspace_lock(&dir, Some("demo.nyx"));
        assert!(matches!(second, LockResult::AlreadyRunning));

        let req_text = std::fs::read_to_string(dir.join("open-request.json")).unwrap();
        let req: serde_json::Value = serde_json::from_str(&req_text).unwrap();
        assert!(req["path"].as_str().unwrap().ends_with("demo.nyx"));

        drop(first);
        let third = acquire_workspace_lock(&dir, None);
        assert!(matches!(third, LockResult::Acquired(_)));
        drop(third);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn workspace_lock_and_open_request_fail_closed_on_symlinks() {
        let dir = nyx_engine::path_guard::create_private_temp_dir("nyx-lock-sym").unwrap();
        let outside = dir.join("outside_dir");
        std::fs::create_dir_all(&outside).unwrap();
        let lock_path = dir.join("nyx-gui.lock");
        #[cfg(unix)]
        {
            let target = outside.join("victim");
            std::fs::write(&target, "keep").unwrap();
            std::os::unix::fs::symlink(&target, &lock_path).unwrap();
        }
        #[cfg(windows)]
        {
            let st = std::process::Command::new("cmd")
                .args(["/C", "mklink", "/J"])
                .arg(&lock_path)
                .arg(&outside)
                .output()
                .unwrap();
            assert!(
                st.status.success(),
                "mklink failed: {}",
                String::from_utf8_lossy(&st.stdout)
            );
        }
        assert!(matches!(
            acquire_workspace_lock(&dir, Some("demo.nyx")),
            LockResult::Failed(_)
        ));

        let _ = std::fs::remove_dir(&lock_path);
        let _ = std::fs::remove_file(&lock_path);

        let req_path = dir.join("open-request.json");
        #[cfg(unix)]
        std::os::unix::fs::symlink(outside.join("req_target"), &req_path).unwrap();
        #[cfg(windows)]
        {
            let st = std::process::Command::new("cmd")
                .args(["/C", "mklink", "/J"])
                .arg(&req_path)
                .arg(&outside)
                .output()
                .unwrap();
            assert!(
                st.status.success(),
                "mklink failed: {}",
                String::from_utf8_lossy(&st.stdout)
            );
        }
        assert!(write_open_request(&dir, Some("demo.nyx"), None).is_err());

        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn check_lock_exe_mismatch_detects_different_binary_and_ignores_same() {
        let dir = nyx_engine::path_guard::create_private_temp_dir("nyx-lock-mismatch").unwrap();
        let lock_path = dir.join("nyx-gui.lock");
        let cur = std::env::current_exe().unwrap();
        nyx_engine::path_guard::write_private_atomic(
            &lock_path,
            serde_json::json!({ "pid": 123, "exe": cur.display().to_string(), "ts": 1 })
                .to_string()
                .as_bytes(),
        )
        .unwrap();
        assert!(check_lock_exe_mismatch(&lock_path).is_none());

        let other = dir.join("other_build").join("nyx.exe");
        nyx_engine::path_guard::write_private_atomic(
            &lock_path,
            serde_json::json!({ "pid": 123, "exe": other.display().to_string(), "ts": 1 })
                .to_string()
                .as_bytes(),
        )
        .unwrap();
        let m = check_lock_exe_mismatch(&lock_path).expect("must detect different exe");
        assert_eq!(m.0, other.display().to_string());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[cfg(windows)]
    #[test]
    fn windows_lock_share_mode_read_allows_metadata_probe_while_blocking_second_writer() {
        use std::os::windows::fs::OpenOptionsExt;
        let dir = nyx_engine::path_guard::create_private_temp_dir("nyx-lock-winshare").unwrap();
        let lock_path = dir.join("nyx-gui.lock");
        let _first = acquire_workspace_lock(&dir, None);
        assert!(matches!(_first, LockResult::Acquired(_)));

        let second_write = std::fs::OpenOptions::new()
            .write(true)
            .create(true)
            .truncate(false)
            .share_mode(1)
            .open(&lock_path)
            .expect_err("second writer must fail with sharing violation");
        assert_eq!(second_write.raw_os_error(), Some(32));

        let read_json =
            std::fs::read_to_string(&lock_path).expect("FILE_SHARE_READ must permit read");
        let parsed: serde_json::Value = serde_json::from_str(&read_json).expect("valid lock JSON");
        assert_eq!(parsed["pid"].as_u64(), Some(std::process::id() as u64));
        assert!(parsed["exe"].as_str().is_some_and(|s| !s.is_empty()));

        drop(_first);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[cfg(windows)]
    #[test]
    fn windows_lock_replaces_stale_share_delete_file_from_dead_pid() {
        use std::io::Write;
        use std::os::windows::fs::OpenOptionsExt;
        let dir =
            nyx_engine::path_guard::create_private_temp_dir("nyx-lock-stale-replace").unwrap();
        let lock_path = dir.join("nyx-gui.lock");
        let mut stale_handle = std::fs::OpenOptions::new()
            .write(true)
            .create(true)
            .truncate(true)
            .share_mode(1 | 4)
            .open(&lock_path)
            .unwrap();
        stale_handle
            .write_all(
                serde_json::json!({ "pid": u32::MAX - 1, "exe": "old-nyx.exe", "ts": 1 })
                    .to_string()
                    .as_bytes(),
            )
            .unwrap();
        stale_handle.flush().unwrap();

        let guard = acquire_workspace_lock(&dir, None);
        assert!(matches!(guard, LockResult::Acquired(_)));

        let second = acquire_workspace_lock(&dir, Some("demo.nyx"));
        assert!(matches!(second, LockResult::AlreadyRunning));

        let replaced: serde_json::Value =
            serde_json::from_str(&std::fs::read_to_string(&lock_path).unwrap()).unwrap();
        assert_eq!(replaced["pid"].as_u64(), Some(std::process::id() as u64));

        drop(guard);
        drop(stale_handle);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[cfg(windows)]
    #[test]
    fn windows_lock_enforces_single_instance_even_if_legacy_dead_handle_pins_file() {
        use std::io::Write;
        use std::os::windows::fs::OpenOptionsExt;
        let dir =
            nyx_engine::path_guard::create_private_temp_dir("nyx-lock-legacy-pinned").unwrap();
        let lock_path = dir.join("nyx-gui.lock");
        let mut stale_handle = std::fs::OpenOptions::new()
            .write(true)
            .create(true)
            .truncate(true)
            .share_mode(1)
            .open(&lock_path)
            .unwrap();
        stale_handle
            .write_all(
                serde_json::json!({ "pid": u32::MAX - 1, "exe": "old-nyx.exe", "ts": 1 })
                    .to_string()
                    .as_bytes(),
            )
            .unwrap();
        stale_handle.flush().unwrap();

        let guard = acquire_workspace_lock(&dir, None);
        assert!(matches!(guard, LockResult::Acquired(_)));

        let second = acquire_workspace_lock(&dir, Some("demo.nyx"));
        assert!(matches!(second, LockResult::AlreadyRunning));

        drop(guard);
        drop(stale_handle);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[cfg(windows)]
    #[test]
    fn process_matches_exe_basename_checks_current_process() {
        let me = current_exe_basename();
        assert!(process_matches_exe_basename(std::process::id(), &me));
        assert!(!process_matches_exe_basename(
            std::process::id(),
            "totally-unrelated-app.exe"
        ));
        assert!(!process_matches_exe_basename(0, &me));
    }

    #[cfg(unix)]
    #[test]
    fn unix_pid_alive_checks_bounds_and_self() {
        assert!(!unix_pid_alive(0));
        assert!(!unix_pid_alive(u32::MAX));
        assert!(unix_pid_alive(std::process::id()));
    }
}
