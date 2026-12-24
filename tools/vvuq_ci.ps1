<#
.SYNOPSIS
    VVUQ 3-tier verification runner (Windows PowerShell mirror of .github/workflows/vvuq-ci.yml).
.EXAMPLE
    .\tools\vvuq_ci.ps1 -Tier 1
    .\tools\vvuq_ci.ps1 -Tier 2
    .\tools\vvuq_ci.ps1 -Tier 3
#>
[CmdletBinding()]
param(
    [ValidateSet(1, 2, 3)]
    [int]$Tier = 1,
    [switch]$ExcludeNyx
)

$ErrorActionPreference = "Stop"
$RepoRoot = Split-Path -Parent $PSScriptRoot
Push-Location $RepoRoot

# Prevent premature workspace-queue dead-lease expiry during heavy 3D factorizations / swapping (§7.3).
if (-not $env:NYX_QUEUE_LEASE_DEAD_SECS) {
    $env:NYX_QUEUE_LEASE_DEAD_SECS = "60"
}

function Invoke-Checked {
    param(
        [string]$Label,
        [scriptblock]$Command
    )
    Write-Host "=== [VVUQ Tier $Tier] $Label ==="
    & $Command
    if ($LASTEXITCODE -ne 0) {
        throw "Step failed ($LASTEXITCODE): $Label"
    }
}

function Build-Workers {
    cargo build --release -p nyx-script
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    cargo build --release -p nyx-engine --bin nyx-worker
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
    cargo build --release -p nyx-connect --example fake_mcp
}

try {
    switch ($Tier) {
        1 {
            Invoke-Checked "Workspace formatting (all 16 crates)" {
                foreach ($pkg in @("geom","femcore","nyx-physics","nyx-dfs","nyx-sms","nyx-ems","nyx-analysis","nyx-store","nyx-storage","nyx-materials","nyx-engine","nyx-connect","nyx-install","nyx-mcp","nyx-script","nyx")) {
                    cargo fmt -p $pkg -- --check
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                }
            }
            if ($ExcludeNyx) {
                Invoke-Checked "Clippy (--release, --exclude nyx)" {
                    cargo clippy --release --workspace --exclude nyx --all-targets --no-deps -- -D warnings
                }
            } else {
                Invoke-Checked "Clippy (--release, workspace)" {
                    cargo clippy --release --workspace --all-targets --no-deps -- -D warnings
                }
            }
            Invoke-Checked "Build nyx-script worker, nyx-worker & nyx-connect fake_mcp" {
                Build-Workers
            }
            Invoke-Checked "nyx-engine contracts, layering, security & vvuq_report gates" {
                cargo test --release -p nyx-engine --test layering --test contracts
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-engine --test it -- geomdesc:: api_docs:: path_guard:: format:: h5:: vvuq_phase5_report::
            }
            Invoke-Checked "femcore contracts" {
                cargo test --release -p femcore --test contracts
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p femcore --test it -- linalg_contract:: material_contract::
            }
            Invoke-Checked "Workspace crate contracts (9 crates)" {
                cargo test --release -p geom -p nyx-physics -p nyx-dfs -p nyx-sms -p nyx-ems -p nyx-store -p nyx-mcp -p nyx-connect -p nyx-install --test contracts
            }
            Invoke-Checked "nyx-script contract" {
                cargo test --release -p nyx-script --test contract
            }
            Invoke-Checked "Website site-prep validation (--check)" {
                cargo run --release --manifest-path website/site-prep/Cargo.toml -- --check
            }
            Invoke-Checked "Telemetry dry-run smoke check" {
                $py = Get-Command python -ErrorAction SilentlyContinue
                if (-not $py) { $py = Get-Command python3 -ErrorAction SilentlyContinue }
                if ($py) {
                    & $py.Source tools/vvuq_telemetry.py --dry-run
                }
            }
            Invoke-Checked "P0/P1 soundness, SSRF & proptest regressions" {
                cargo test --release -p nyx-analysis --test it -- circuit_vvuq:: macromodel_vf:: pce_sobol::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-engine --lib material_fetch
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p geom --test it -- props:: gds:: fuzz_gds::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-sms --test it -- finite_guard:: prestressed_modal:: degenerate_subgradient:: piezo_adjoints::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-dfs --test it -- finite_guard:: heat_bdf2_order:: conduction_adjoint::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-ems --test it -- finite_guard:: degenerate_subgradient:: dispersive_qnm::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-storage --test it -- fuzz_nyx_storage::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-script --test it -- fuzz_script_trace::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-mcp --test it -- fuzz_mcp_framing::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p femcore --test linalg -- nleigs
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-engine --test it -- fuzz_path_and_archive:: dwr_amr:: phase4_macromodel_pce::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
            }
        }
        2 {
            Invoke-Checked "Build nyx-script worker, nyx-worker & nyx-connect fake_mcp" {
                Build-Workers
            }
            Invoke-Checked "Full workspace --release test suite (includes nyx-storage gates, examples & validation)" {
                cargo test --release --workspace
            }
            Invoke-Checked "Differential portable-kernels & linalg_contract (--features portable-kernels)" {
                cargo test --release -p femcore --features portable-kernels --test it -- portable_kernels:: linalg_contract::
            }
            Invoke-Checked "femcore extra-solvers feature tests" {
                cargo test --release -p femcore --features extra-solvers --lib --test linalg
            }
        }
        3 {
            Invoke-Checked "Build nyx-script worker, nyx-worker & nyx-connect fake_mcp" {
                Build-Workers
            }
            Invoke-Checked "Ignored deep verification tests" {
                cargo test --release --workspace -- --ignored
            }
            Invoke-Checked "Windows NYX_THREADS={1,4} & NYX_FACTOR_THREADS={1,4} determinism matrix" {
                # Self-spawning cross-thread tests run once (each manages its own NYX_THREADS / NYX_FACTOR_THREADS children).
                cargo test --release -p geom --features parallel --test it -- arrangement:: determinism::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p femcore --test it -- periodic_mesh3d:: electro_amr:: rt_equilibration::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-dfs --test it -- qcap_solvers:: farfield_electro:: determinism::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-sms --test it -- determinism::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-ems --test it -- determinism::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-analysis --test it -- figure3d:: circuit_vvuq:: macromodel_vf::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-engine --test it -- squadds_engine_smoke:: dwr_amr:: vvuq_phase5_determinism::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                # Non-self-spawning thread-count parity sweeps.
                foreach ($nt in @("1", "4")) {
                    $env:NYX_THREADS = $nt
                    cargo test --release -p femcore --test linalg -- determinism
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    cargo test --release -p femcore --test it -- portable_kernels::
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    cargo test --release -p femcore --features portable-kernels --test it -- portable_kernels::
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    cargo test --release -p nyx-ems --test it -- pml_mixed_curvilinear:: dispersive_qnm::
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    cargo test --release -p nyx-analysis --test it -- uq_cqed:: pce_sobol::
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    cargo test --release -p nyx-sms --test it -- prestressed_modal::
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    cargo test --release -p nyx-engine --test it -- vvuq_phase4_uq:: phase4_macromodel_pce::
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                }
                $env:NYX_THREADS = "4"
                foreach ($ft in @("1", "4")) {
                    $env:NYX_FACTOR_THREADS = $ft
                    cargo test --release -p nyx-ems --test it -- golden::golden_cavity_3d_box_v1 golden::golden_bloch_3d_wire_v1 golden::golden_driven_3d_prom_v1
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                }
            }
            Invoke-Checked "Full benchmarks/validation/ suites & R22 .fmsh oracle check" {
                cargo test --release -p nyx-engine --test it -- `
                    validation_cqed_cross_code:: `
                    validation_cqed_experiment:: `
                    validation_cqed_tls_scqubits:: `
                    validation_mems_piezo:: `
                    validation_photonics:: `
                    validation_thermal_nafems::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p femcore --test contracts -- mesh_fmsh_round_trip_and_version
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                cargo test --release -p nyx-ems --test it -- golden::golden_soi_wire_and_hybrid_frozen_solver_oracles_r22
            }
            if ($env:VVUQ_SKIP_TELEMETRY -ne "1") {
                $py = Get-Command python -ErrorAction SilentlyContinue
                if (-not $py) { $py = Get-Command python3 -ErrorAction SilentlyContinue }
                if ($py) {
                    $trials = if ($env:VVUQ_TELEMETRY_TRIALS) { $env:VVUQ_TELEMETRY_TRIALS } else { "3" }
                    $outPath = if ($env:VVUQ_TELEMETRY_OUT) { $env:VVUQ_TELEMETRY_OUT } else { "runs/vvuq_telemetry.json" }
                    Invoke-Checked "Quiet-runner best-of-3 telemetry ledger" {
                        & $py.Source tools/vvuq_telemetry.py --trials $trials --out $outPath
                    }
                }
            }
            Write-Host "NOTE: Nightly Miri, Kani (K1-K3), and Bolero LibFuzzer+ASan run on Linux (see tools/vvuq_ci.sh --tier 3)."
        }
    }
    Write-Host "=== [VVUQ Tier $Tier] PASSED ==="
} finally {
    Pop-Location
}
