// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! nyx-worker: solves one frozen project in its own process and writes the results file (productivity plan P4, ADR 86). It is started by the
//! window or the MCP server (`Engine::set_worker`), never by hand: see `nyx_engine::worker` for what it is given and what it answers.
fn main() {
    nyx_engine::path_guard::harden_process_dll_search();
    nyx_engine::process::opt_out_of_power_throttling();
    let args: Vec<String> = std::env::args().skip(1).collect();
    if matches!(args.first().map(String::as_str), Some("--calibrate" | "calibrate")) {
        std::process::exit(nyx_engine::cli_calibrate(&args[1..]));
    }
    // `nyx-worker queue ...` is `nyx queue ...` for a build that has no window (and for the tests)
    if args.first().map(String::as_str) == Some("queue") {
        std::process::exit(nyx_engine::shared_queue::cli(&args[1..]));
    }
    if matches!(args.first().map(String::as_str), Some("--worker")) {
        let _ = nyx_engine::init_thread_pool_for_role(Some(2));
        std::process::exit(nyx_engine::worker::serve(&args));
    }
    if args.first().map(String::as_str) == Some("--worker-loop") {
        let _ = nyx_engine::init_thread_pool();
        std::process::exit(nyx_engine::worker::serve_loop());
    }
    let sandbox_env = std::env::var("NYX_WORKER_SANDBOX").ok();
    let parsed = nyx_engine::process::parse_worker_args(&args, sandbox_env.as_deref());
    if parsed.sandbox {
        if let Some(ref job_dir) = parsed.job_dir {
            if let Err(err) = nyx_engine::process::apply_worker_sandbox(job_dir) {
                eprintln!("nyx-worker: sandbox setup failed: {err}");
                std::process::exit(1);
            }
        }
    }
    let _ = nyx_engine::init_thread_pool();
    std::process::exit(nyx_engine::worker::serve(&parsed.forward_args));
}
