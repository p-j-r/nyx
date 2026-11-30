// SPDX-License-Identifier: AGPL-3.0-only OR LicenseRef-nyx-Commercial
// Copyright (C) 2026 p-j-r
//! Binary entrypoint for the `nyx-mcp` stdio server.

fn main() {
    let _ = nyx_engine::init_thread_pool();
    nyx_mcp::cli_main();
}
