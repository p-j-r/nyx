+++
title = "Install & Quickstart"
description = "Download prebuilt Windows, Linux, and macOS installers, build nyx from source with Cargo, or wire AI hosts using nyx-connect."
template = "install.html"
+++

## Managing Installed Bundles (`nyx-setup`)

On Windows and Linux, the `nyx-setup` installer also manages updates, repairs, and uninstalls once installed:

```sh
nyx-setup install --user --yes                 # install for current user, add PATH & file links
nyx-setup install --prefix /opt/nyx --cli -y   # install CLI binaries into a custom folder
nyx-setup status --json                        # inspect install_report.v1 status as JSON
nyx-setup doctor                               # check binaries, PATH, and MCP host links
nyx-setup uninstall --purge-cache              # remove binaries & cache; keep Documents/nyx
```

## Headless Batch & Script CLI

Every installed or source-built `nyx` binary runs batch files and Monty scripts using the same engine as the desktop GUI:

```sh
nyx --batch model.nyx.json [--physics ems,sms]
nyx check script.nys [--json]
nyx run script.nys [--workspace DIR] [--seconds 120] [--memory 4096] [--calls 500]
nyx api list
nyx api show figure
nyx queue submit WORKSPACE PROJECT.nyx.json ems --priority 1
```

When running `nyx run FILE.nys`, file reads and writes stay locked inside `--workspace` (or the script's folder if omitted). On Windows, background workers opt out of OS efficiency-core power throttling (`nyx_engine::process::opt_out_of_power_throttling`) so solves run at full performance clock speeds.

### Fast, Timeout-Safe AI Host Sessions (`docs/HOST_SETUP.md`)

Instrumented AI sessions show that over `90%` of wall time often goes to chat round-trips and tool timeouts rather than solving. `nyx-mcp` prevents stalled calls with four built-in guards:

1. **Bounded wait (`--max-wait`):** Calls block for at most `90 s` by default (configurable from `1–900 s` via `"args": ["--max-wait", "60"]`).
2. **Interruptible waits & heartbeats:** Sending `notifications/cancelled`, `ping`, or another `script_wait` returns cleanly without killing the worker, while `_meta.progressToken` streams `notifications/progress` every `5 s`.
3. **One script per task:** Group geometry setup, `mesh_build`, `solve_run`, reductions (`result_info`, `analyse`, `confinement`, `probe`), and `print` into one `script_run` call instead of calling one command per turn.
4. **Estimate cost before refining:** `mesh_build` predicts RAM and runtime from local solve history, and `convergence_check` accepts `dry_run = true`, `max_cells`, and `max_seconds` to reject oversized grids before solving.
