// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx: a desktop application for finite-element simulations (window with `eframe`/`egui`, solvers in
//! the engine and the physics crates).
//!
//! Command line: `nyx [FILE]` opens the window (and a project file), `--size WxH` sets the window size,
//! `api list` and `api show COMMAND` print the command reference (see `apicmd`), `check FILE` and `run FILE` check and run a JSON-lines list of engine commands without a window (see `runfile`), `--script "cmd; cmd; ..."` drives the window for tests and screenshots (see `script`), `--batch PROJECT.nyx.json` solves
//! without a window (see `batch`). Modules: `app` (state and layout), the Connect menu (in `app`, backed by the `nyx-connect` crate), `tabs` (the inspector), `viewport` and `scene` (drawing),
//! `pyscript` (the optional Python script), `state` (the mesh and result on show), `examples`, `colormap`, `theme`.
//! On Windows the program is of the GUI subsystem: no console opens with the window; the command-line modes join the terminal that started them (`console`, ADR 123).
#![cfg_attr(windows, windows_subsystem = "windows")]
mod activity;
mod apicmd;
mod app;
mod batch;
mod colormap;
mod console;
mod cvd;
mod dashboard;
mod examples;
mod feedback;
mod fmt;
mod forms;
mod geomui;
mod kit;
mod matcmd;
mod menu;
mod pyscript;
mod regions;
mod runfile;
mod scene;
mod script;
mod sheets;
mod shell;
mod spans;
mod state;
mod sweepui;
mod tabs;
mod theme;
mod tokens;
mod viewport;
mod wfview;

fn main() -> eframe::Result {
    nyx_engine::process::opt_out_of_power_throttling();
    let mut args: Vec<String> = std::env::args().skip(1).collect();
    args.retain(|a| !a.starts_with("-psn_"));
    if console::wants_console(&args) {
        console::attach_parent();
    }
    if matches!(args.first().map(String::as_str), Some("--version" | "-V")) {
        println!("nyx {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if matches!(args.first().map(String::as_str), Some("--help" | "-h")) {
        println!(
            "nyx {} — finite-element photonics, phononics & electromagnetics\n\n\
             Usage:\n\
               nyx [FILE]                          Open the desktop application (optionally loading .nyx.json, .nyx, .nys, .h5)\n\
               nyx --batch FILE [--physics LIST]   Mesh and solve without a window\n\
               nyx check FILE [--json]             Validate a command list or .nys script without running\n\
               nyx run FILE [OPTIONS]              Execute a command list or .nys script headlessly\n\
               nyx api <list|show COMMAND>         Print the engine command catalog reference\n\
               nyx material <SUBCOMMAND>           Inspect, evaluate, or import materials\n\
               nyx queue <SUBCOMMAND>              Manage the shared workspace solver queue\n\
               nyx --version | --help              Print version or this help message",
            env!("CARGO_PKG_VERSION")
        );
        return Ok(());
    }
    // started by an engine as its worker (`--job FOLDER`, see `nyx_engine::worker`): solve, answer on stdout, never open a window
    if matches!(args.first().map(String::as_str), Some("--job" | "--worker")) {
        std::process::exit(nyx_engine::worker::serve(&args));
    }
    if args.first().map(String::as_str) == Some("queue") {
        std::process::exit(nyx_engine::shared_queue::cli(&args[1..]));
    }
    if args.first().map(|a| a.as_str()) == Some("--batch") {
        if let Err(e) = batch::run(&args[1..]) {
            eprintln!("nyx: {e}");
            std::process::exit(1);
        }
        return Ok(());
    }
    if args.first().map(String::as_str) == Some("api") {
        if let Err((code, msg)) = apicmd::run(&args[1..]) {
            eprintln!("nyx: {msg}");
            std::process::exit(code);
        }
        return Ok(());
    }
    if args.first().map(String::as_str) == Some("material") {
        if let Err((code, msg)) = matcmd::run(&args[1..]) {
            eprintln!("nyx: {msg}");
            std::process::exit(code);
        }
        return Ok(());
    }
    if let Some(which) = args.first().map(String::as_str).filter(|a| matches!(*a, "check" | "run")) {
        let done = if which == "check" { runfile::check(&args[1..]) } else { runfile::run(&args[1..]) };
        if let Err((code, msg)) = done {
            eprintln!("nyx: {msg}");
            std::process::exit(code);
        }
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
    if let Some(i) = args.iter().position(|a| a == "--size") {
        if i + 1 < args.len() {
            let v: Vec<f32> = args[i + 1].split('x').filter_map(|x| x.parse().ok()).collect();
            if v.len() == 2 {
                size = [v[0], v[1]];
            }
            args.drain(i..i + 2);
        }
    }
    let arg = args.first().cloned();
    let workspace_root = std::env::var_os("NYX_WORKSPACE")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(nyx_engine::facade::store::workspace::default_root);
    let _gui_lock = if script.is_none() && !new_window {
        match acquire_workspace_lock(&workspace_root, arg.as_deref()) {
            LockResult::Acquired(guard) => Some(guard),
            LockResult::AlreadyRunning => return Ok(()),
        }
    } else {
        None
    };
    let script_has_scale = script
        .as_ref()
        .is_some_and(|s| s.split(';').any(|c| c.trim().starts_with("scale ")));
    let mut viewport = eframe::egui::ViewportBuilder::default()
        .with_inner_size(size)
        .with_min_inner_size([900.0, 600.0])
        .with_title("nyx")
        .with_drag_and_drop(true)
        .with_visible(true)
        .with_active(true)
        .with_transparent(false)
        .with_clamp_size_to_monitor_size(true);
    if let Some(icon) = window_icon() {
        viewport = viewport.with_icon(icon);
    }
    let mut options = eframe::NativeOptions { viewport, ..Default::default() };
    let wslg = shell::is_wsl();
    if wslg {
        // Explicit FIFO presentation with single-frame queue prevents stale swapchain/compositor borders on WSLg resize/maximize.
        options.wgpu_options.surface = eframe::SurfaceConfig {
            present_mode: eframe::wgpu::PresentMode::Fifo,
            desired_maximum_frame_latency: Some(1),
        };
    } else if cfg!(windows) {
        // Single-frame swapchain latency prevents frame lag on Windows maximize/restore.
        options.wgpu_options.surface.desired_maximum_frame_latency = Some(1);
    }
    #[cfg(target_os = "linux")]
    let backend_choice = configure_linux_backend(&mut options, wslg);
    let res = eframe::run_native(
        "nyx",
        options,
        Box::new(move |cc| {
            let mut a = app::App::new(cc);
            if !script_has_scale {
                apply_startup_window_geometry(cc, size, a.shell.last_zoom, script.is_none());
            } else {
                cc.egui_ctx.send_viewport_cmd(eframe::egui::ViewportCommand::Visible(true));
            }
            if wslg && script.is_none() {
                if let Some(rs) = &cc.wgpu_render_state {
                    let info = rs.adapter.get_info();
                    if info.device_type == eframe::wgpu::DeviceType::Cpu {
                        eprintln!(
                            "nyx: running under WSLg with software rendering ({}); graphics may be slower.",
                            info.name
                        );
                    }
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
                a.script = s.split(';').map(|c| c.trim().to_string()).filter(|c| !c.is_empty()).collect();
            }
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
    let req = std::env::var("WINIT_UNIX_BACKEND").ok().map(|s| s.to_ascii_lowercase());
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
) {
    let mon_logical = cc.winit_window().and_then(|w| w.current_monitor()).map(|m| {
        let sf = m.scale_factor().max(0.5) as f32;
        let sz = m.size();
        [sz.width as f32 / sf, sz.height as f32 / sf]
    });
    let (inner, min_inner, exceeds) =
        shell::compute_startup_window_size(req_logical, [900.0, 600.0], scale, mon_logical);
    cc.egui_ctx.send_viewport_cmd(eframe::egui::ViewportCommand::MinInnerSize(min_inner.into()));
    cc.egui_ctx.send_viewport_cmd(eframe::egui::ViewportCommand::InnerSize(inner.into()));
    if let Some(w) = cc.winit_window() {
        let _ = w.request_inner_size(winit::dpi::LogicalSize::new(inner[0], inner[1]));
        if let (Some(m), Ok(pos)) = (w.current_monitor(), w.outer_position()) {
            let mpos = m.position();
            let msz = m.size();
            let sf = m.scale_factor().max(0.5) as f32;
            let phys_w = (inner[0] * sf).round() as i32;
            let phys_h = (inner[1] * sf).round() as i32;
            let max_x = mpos.x + (msz.width as i32 - phys_w).max(0);
            let max_y = mpos.y + (msz.height as i32 - phys_h).max(0);
            let nx = pos.x.clamp(mpos.x, max_x);
            let ny = pos.y.clamp(mpos.y, max_y);
            if nx != pos.x || ny != pos.y {
                w.set_outer_position(winit::dpi::PhysicalPosition::new(nx, ny));
            }
        }
        w.set_visible(true);
    }
    cc.egui_ctx.send_viewport_cmd(eframe::egui::ViewportCommand::Visible(true));
    if allow_maximize {
        cc.egui_ctx.send_viewport_cmd(eframe::egui::ViewportCommand::Focus);
        if exceeds {
            cc.egui_ctx.send_viewport_cmd(eframe::egui::ViewportCommand::Maximized(true));
        }
    }
}

/// The nyx mark as the icon of the window (title bar, taskbar, Alt+Tab): the same picture as the top bar, scaled once with a good filter.
fn window_icon() -> Option<eframe::egui::IconData> {
    let img = image::load_from_memory(include_bytes!("../../../docs/brand/nyx-mark.png")).ok()?.to_rgba8();
    let img = image::imageops::resize(&img, 256, 256, image::imageops::FilterType::Lanczos3);
    Some(eframe::egui::IconData { rgba: img.into_raw(), width: 256, height: 256 })
}

enum LockResult {
    Acquired(WorkspaceLockGuard),
    AlreadyRunning,
}

struct WorkspaceLockGuard {
    #[cfg(windows)]
    _file: Option<std::fs::File>,
    #[cfg(unix)]
    lock_path: std::path::PathBuf,
    #[cfg(unix)]
    stop: std::sync::Arc<std::sync::atomic::AtomicBool>,
}

#[cfg(unix)]
impl Drop for WorkspaceLockGuard {
    fn drop(&mut self) {
        self.stop.store(true, std::sync::atomic::Ordering::Relaxed);
        if let Ok(text) = std::fs::read_to_string(&self.lock_path) {
            if let Ok(v) = serde_json::from_str::<serde_json::Value>(&text) {
                if v["pid"].as_u64() == Some(u64::from(std::process::id())) {
                    let _ = std::fs::remove_file(&self.lock_path);
                }
            }
        }
    }
}

fn unix_secs() -> u64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map(|d| d.as_secs())
        .unwrap_or(0)
}

fn write_open_request(workspace: &std::path::Path, raw_arg: &str) -> std::io::Result<()> {
    let p = std::path::PathBuf::from(raw_arg);
    let abs = if p.is_relative() {
        std::env::current_dir().map(|cwd| cwd.join(&p)).unwrap_or(p)
    } else {
        p
    };
    let payload = serde_json::json!({
        "path": abs.to_string_lossy(),
        "pid": std::process::id(),
        "ts": unix_secs(),
    });
    let bytes = serde_json::to_vec(&payload).unwrap_or_default();
    let tmp = workspace.join(format!("open-request.json.tmp.{}", std::process::id()));
    let dst = workspace.join("open-request.json");
    std::fs::write(&tmp, bytes)?;
    if std::fs::rename(&tmp, &dst).is_err() {
        let _ = std::fs::remove_file(&tmp);
        std::fs::write(&dst, serde_json::to_vec(&payload).unwrap_or_default())?;
    }
    Ok(())
}

#[cfg(windows)]
fn acquire_workspace_lock(workspace: &std::path::Path, open_arg: Option<&str>) -> LockResult {
    use std::os::windows::fs::OpenOptionsExt;
    if std::fs::create_dir_all(workspace).is_err() {
        return LockResult::Acquired(WorkspaceLockGuard { _file: None });
    }
    let lock_path = workspace.join("nyx-gui.lock");
    match std::fs::OpenOptions::new().write(true).create(true).truncate(false).share_mode(0).open(&lock_path) {
        Ok(file) => LockResult::Acquired(WorkspaceLockGuard { _file: Some(file) }),
        Err(e) if e.raw_os_error() == Some(32) || e.kind() == std::io::ErrorKind::PermissionDenied => {
            if let Some(arg) = open_arg {
                let _ = write_open_request(workspace, arg);
            }
            focus_existing_nyx_window();
            LockResult::AlreadyRunning
        }
        Err(_) => LockResult::Acquired(WorkspaceLockGuard { _file: None }),
    }
}

#[cfg(windows)]
fn focus_existing_nyx_window() {
    type Hwnd = isize;
    type Lparam = isize;
    type Bool = i32;
    #[link(name = "user32")]
    unsafe extern "system" {
        fn EnumWindows(cb: unsafe extern "system" fn(Hwnd, Lparam) -> Bool, lparam: Lparam) -> Bool;
        fn GetWindowTextW(hwnd: Hwnd, buf: *mut u16, max_count: i32) -> i32;
        fn IsWindowVisible(hwnd: Hwnd) -> Bool;
        fn IsIconic(hwnd: Hwnd) -> Bool;
        fn ShowWindow(hwnd: Hwnd, cmd: i32) -> Bool;
        fn SetForegroundWindow(hwnd: Hwnd) -> Bool;
        fn GetWindowThreadProcessId(hwnd: Hwnd, pid: *mut u32) -> u32;
    }
    const SW_RESTORE: i32 = 9;
    unsafe extern "system" fn enum_cb(hwnd: Hwnd, lparam: Lparam) -> Bool {
        // SAFETY: Win32 passes a live window handle and our `Option<Hwnd>` pointer in `lparam`.
        unsafe {
            if IsWindowVisible(hwnd) == 0 {
                return 1;
            }
            let mut pid: u32 = 0;
            GetWindowThreadProcessId(hwnd, &mut pid);
            if pid == std::process::id() {
                return 1;
            }
            let mut buf = [0u16; 64];
            let len = GetWindowTextW(hwnd, buf.as_mut_ptr(), buf.len() as i32);
            if len > 0 {
                let title = String::from_utf16_lossy(&buf[..len as usize]);
                if title == "nyx" || title.starts_with("nyx ") || title.starts_with("nyx —") {
                    let out = &mut *(lparam as *mut Option<Hwnd>);
                    *out = Some(hwnd);
                    return 0;
                }
            }
        }
        1
    }
    let mut found: Option<Hwnd> = None;
    // SAFETY: `found` lives on the stack for the synchronous duration of `EnumWindows`.
    unsafe {
        EnumWindows(enum_cb, (&mut found as *mut Option<Hwnd>) as Lparam);
        if let Some(hwnd) = found {
            if IsIconic(hwnd) != 0 {
                ShowWindow(hwnd, SW_RESTORE);
            }
            SetForegroundWindow(hwnd);
        }
    }
}

#[cfg(unix)]
fn unix_pid_alive(pid: u32) -> bool {
    if pid == 0 {
        return false;
    }
    let proc_dir = std::path::PathBuf::from(format!("/proc/{pid}"));
    if proc_dir.exists() {
        return true;
    }
    std::process::Command::new("kill")
        .args(["-0", &pid.to_string()])
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .status()
        .is_ok_and(|s| s.success())
}

#[cfg(unix)]
fn acquire_workspace_lock(workspace: &std::path::Path, open_arg: Option<&str>) -> LockResult {
    use std::io::Write;
    if std::fs::create_dir_all(workspace).is_err() {
        return LockResult::Acquired(WorkspaceLockGuard {
            lock_path: workspace.join("nyx-gui.lock"),
            stop: std::sync::Arc::new(std::sync::atomic::AtomicBool::new(true)),
        });
    }
    let lock_path = workspace.join("nyx-gui.lock");
    for _ in 0..2 {
        match std::fs::OpenOptions::new().write(true).create_new(true).open(&lock_path) {
            Ok(mut f) => {
                let lease = serde_json::json!({ "pid": std::process::id(), "ts": unix_secs() });
                let _ = f.write_all(lease.to_string().as_bytes());
                let stop = std::sync::Arc::new(std::sync::atomic::AtomicBool::new(false));
                let stop_bg = stop.clone();
                let path_bg = lock_path.clone();
                std::thread::spawn(move || {
                    while !stop_bg.load(std::sync::atomic::Ordering::Relaxed) {
                        std::thread::sleep(std::time::Duration::from_secs(5));
                        if stop_bg.load(std::sync::atomic::Ordering::Relaxed) {
                            break;
                        }
                        let lease = serde_json::json!({ "pid": std::process::id(), "ts": unix_secs() });
                        let tmp = path_bg.with_extension(format!("lock.tmp.{}", std::process::id()));
                        if std::fs::write(&tmp, lease.to_string()).is_ok() {
                            let _ = std::fs::rename(&tmp, &path_bg);
                        }
                    }
                });
                return LockResult::Acquired(WorkspaceLockGuard { lock_path, stop });
            }
            Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                let stale = match std::fs::read_to_string(&lock_path) {
                    Ok(s) => match serde_json::from_str::<serde_json::Value>(&s) {
                        Ok(v) => {
                            let pid = v["pid"].as_u64().unwrap_or(0) as u32;
                            let ts = v["ts"].as_u64().unwrap_or(0);
                            unix_secs().saturating_sub(ts) > 30 || !unix_pid_alive(pid)
                        }
                        Err(_) => true,
                    },
                    Err(_) => false,
                };
                if stale {
                    let _ = std::fs::remove_file(&lock_path);
                    continue;
                }
                if let Some(arg) = open_arg {
                    let _ = write_open_request(workspace, arg);
                }
                return LockResult::AlreadyRunning;
            }
            Err(_) => break,
        }
    }
    LockResult::Acquired(WorkspaceLockGuard {
        lock_path,
        stop: std::sync::Arc::new(std::sync::atomic::AtomicBool::new(true)),
    })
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
}
