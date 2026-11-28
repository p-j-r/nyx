+++
title = "Install & Quickstart"
description = "Download prebuilt Windows, Linux, and macOS installers, or build nyx yourself from source and connect AI hosts with nyx-connect."
template = "install.html"
+++

## Managing Installed Bundles (`nyx-setup`)

On Windows and Linux, the self-extracting `nyx-setup` installer also acts as a lifecycle manager once installed:

```sh
nyx-setup install --user --yes                 # current-user install, PATH & file associations
nyx-setup install --prefix /opt/nyx --cli -y   # custom prefix without GUI wizard
nyx-setup status --json                        # machine-readable install_report.v1 status
nyx-setup doctor                               # verify binary layout, PATH, and MCP links
nyx-setup uninstall --purge-cache              # removes binaries & temp cache; preserves Documents/nyx
```

## Headless Batch & Script CLI

Every installed or source-built `nyx` executable runs deterministic headless jobs using the same engine as the desktop UI:

```sh
nyx --batch model.nyx.json [--physics ems,sms]
nyx check script.nys [--json]
nyx run script.nys [--workspace DIR] [--seconds 120] [--memory 4096] [--calls 500]
nyx api list
nyx api show figure
nyx queue submit WORKSPACE PROJECT.nyx.json ems --priority 1
```

When running scripts (`nyx run FILE.nys`), all file I/O is confined strictly to `--workspace` (or the script's parent directory if omitted). On Windows, `nyx` opts out of OS power-throttling efficiency-core demotion (`nyx_engine::process::opt_out_of_power_throttling`) so background solves retain full performance-core clock speeds.

### Latency & Timeout Guidance for MCP Sessions (`docs/HOST_SETUP.md`)

Experience from instrumented MCP sessions shows that **over 90% of wall time in unoptimised sessions goes to model turns and tool timeouts rather than solving**. `nyx-mcp` therefore enforces four protections:

1. **Bounded Blocking (`--max-wait`):** Calls never block longer than `90 s` by default (`--max-wait SECONDS` in `1..900` inside the host's `args` array). If a host imposes a shorter timeout, set `"args": ["--max-wait", "60"]`.
2. **Pre-emptible Waits & Progress Heartbeats:** Sending `notifications/cancelled`, `ping`, or a follow-up `script_wait` interrupts a blocked wait cleanly without killing the worker job, and `_meta.progressToken` requests receive `notifications/progress` every `5 s`.
3. **One `script_run` per Task:** Combine geometry construction, `mesh_build`, `solve_run`, reductions (`result_info`, `analyse`, `confinement`, `probe`), and `print` into a single script rather than issuing separate round-trips per command.
4. **Inspect `cost` Before Refining:** `mesh_build` reports predicted time and memory from local solve history, and `convergence_check` supports `dry_run = true`, `max_cells`, and `max_seconds` to reject unaffordable meshes before solving.
