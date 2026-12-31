<#
.SYNOPSIS
    VVUQ 3-tier verification runner (Windows PowerShell mirror of .github/workflows/vvuq-ci.yml).
.EXAMPLE
    .\tools\vvuq_ci.ps1 -Tier 1
    .\tools\vvuq_ci.ps1 -Tier 1 -ExcludeNyx -Profile release
    .\tools\vvuq_ci.ps1 -Tier 2
    .\tools\vvuq_ci.ps1 -Tier 3
#>
[CmdletBinding()]
param(
    [ValidateSet(1, 2, 3)]
    [int]$Tier = 1,
    [switch]$ExcludeNyx,
    [ValidateSet("auto", "ci", "release")]
    [string]$Profile = "auto"
)

$ErrorActionPreference = "Stop"
$RepoRoot = Split-Path -Parent $PSScriptRoot
Push-Location $RepoRoot

# Prevent premature workspace-queue dead-lease expiry during heavy 3D factorizations / swapping (§7.3).
if (-not $env:NYX_QUEUE_LEASE_DEAD_SECS) {
    $env:NYX_QUEUE_LEASE_DEAD_SECS = "60"
}

if ($Profile -eq "auto") {
    $ActiveProfile = if ($Tier -eq 1) { "ci" } else { "release" }
} else {
    $ActiveProfile = $Profile
}
$ProfileArgs = if ($ActiveProfile -eq "ci") { @("--profile", "ci") } else { @("--release") }
$Crates = if ($ExcludeNyx) { @("--workspace", "--exclude", "nyx") } else { @("--workspace") }

$PythonExe = Get-Command python -ErrorAction SilentlyContinue
if (-not $PythonExe) { $PythonExe = Get-Command python3 -ErrorAction SilentlyContinue }

# Auto-detect h5py locally when NYX_REQUIRE_H5PY is unset (CI always pins NYX_REQUIRE_H5PY=1).
if (-not (Test-Path Env:NYX_REQUIRE_H5PY)) {
    if ($PythonExe) {
        $prevErr = $ErrorActionPreference
        $ErrorActionPreference = "Continue"
        & $PythonExe.Source -c "import h5py" 2>$null
        $h5Ok = ($LASTEXITCODE -eq 0)
        $ErrorActionPreference = $prevErr
        if ($h5Ok) {
            $env:NYX_REQUIRE_H5PY = "1"
        } else {
            Write-Host "NOTE: Python h5py not found locally; set NYX_REQUIRE_H5PY=1 after installing h5py to make HDF5 interop mandatory."
        }
    }
}

function Invoke-Checked {
    param(
        [string]$Label,
        [scriptblock]$Command
    )
    Write-Host "=== [VVUQ Tier $Tier ($ActiveProfile)] $Label ==="
    & $Command
    if ($LASTEXITCODE -ne 0) {
        throw "Step failed ($LASTEXITCODE): $Label"
    }
}

function Build-Workers {
    & cargo build @ProfileArgs --locked @Crates --bins --example fake_mcp
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}

try {
    switch ($Tier) {
        1 {
            Invoke-Checked "Workspace formatting (all 16 crates)" {
                foreach ($pkg in @("geom","femcore","nyx-physics","nyx-dfs","nyx-sms","nyx-ems","nyx-analysis","nyx-store","nyx-storage","nyx-materials","nyx-engine","nyx-connect","nyx-install","nyx-mcp","nyx-script","nyx")) {
                    & cargo fmt -p $pkg -- --check
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                }
            }
            Invoke-Checked "Clippy ($ActiveProfile)" {
                & cargo clippy @ProfileArgs --locked @Crates --all-targets --no-deps -- -D warnings
            }
            Invoke-Checked "Supply-chain dependency ban & advisory check" {
                & cargo tree --locked --workspace --target all -e normal --depth 0 | Out-Null
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                foreach ($banned in @("aws-lc-sys", "openssl-sys", "ring", "zstd-sys")) {
                    $hits = & cargo tree --locked --workspace --target all -e normal -i $banned 2>$null
                    if ($LASTEXITCODE -eq 0 -and $hits) {
                        throw "Forbidden normal dependency '$banned' found in workspace graph:`n$hits"
                    }
                }
                if (Get-Command cargo-deny -ErrorAction SilentlyContinue) {
                    & cargo deny --locked --all-features check
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    & cargo deny --locked --manifest-path website/site-prep/Cargo.toml --config deny.toml check
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                } else {
                    Write-Host "NOTE: cargo-deny not installed locally; skipping local cargo-deny check (enforced in CI supply_chain job)."
                }
                if (Get-Command cargo-audit -ErrorAction SilentlyContinue) {
                    & cargo audit
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    & cargo audit --file website/site-prep/Cargo.lock
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                } else {
                    Write-Host "NOTE: cargo-audit not installed locally; skipping local cargo-audit check (enforced in CI supply_chain job)."
                }
            }
            Invoke-Checked "Python RPC unit, VVUQ release-gate & telemetry dry-run checks" {
                if (-not $PythonExe) {
                    Write-Host "NOTE: python not found; skipping Python RPC unit, release-gate, and telemetry checks."
                } else {
                    $prevPyPath = $env:PYTHONPATH
                    try {
                        $env:PYTHONPATH = "python/src"
                        & $PythonExe.Source -m unittest discover -s python/tests/unit -v
                        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    } finally {
                        $env:PYTHONPATH = $prevPyPath
                    }
                    & $PythonExe.Source -m unittest discover -s tools -p "test_vvuq_release_gate.py" -v
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    & $PythonExe.Source tools/vvuq_telemetry.py --dry-run
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                }
            }
            Invoke-Checked "Website site-prep validation (--check)" {
                & cargo run --release --locked --manifest-path website/site-prep/Cargo.toml -- --check
            }
            Invoke-Checked "Prebuild consolidated Tier 1 test targets, workers, RPC binary & fake_mcp" {
                & cargo test @ProfileArgs --locked @Crates --no-run --lib --test it --test linalg --test contracts --test contract --test layering
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                Build-Workers
            }
            Invoke-Checked "Fast closed-forms solver canary (dfs/sms/ems)" {
                & cargo test @ProfileArgs --locked @Crates --test it -- closed_forms::
            }
            Invoke-Checked "Layering, contracts, API docs, path_guard, format, h5 & vvuq_report" {
                & cargo test @ProfileArgs --locked @Crates --test layering --test contracts --test contract
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                & cargo test @ProfileArgs --locked @Crates --test it -- geomdesc:: api_docs:: path_guard:: format:: vvuq_phase5_report:: h5:: linalg_contract:: material_contract::
            }
            Invoke-Checked "Engine RPC, worker pool, stub parity & live Python RPC integration tests" {
                & cargo test @ProfileArgs --locked @Crates --lib -- symbolic_cache slice_grid cooperative_cancel rpc_ parse_worker_args material_fetch
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                & cargo test @ProfileArgs --locked @Crates --test it -- worker:: fr40_optimize:: stub worker_crash::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                if ($PythonExe) {
                    $prevPyPath = $env:PYTHONPATH
                    $prevReqBin = $env:NYX_REQUIRE_RPC_BIN
                    try {
                        $env:PYTHONPATH = "python/src"
                        $env:NYX_REQUIRE_RPC_BIN = "1"
                        & $PythonExe.Source -m unittest discover -s python/tests/integration -v
                        if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    } finally {
                        $env:PYTHONPATH = $prevPyPath
                        $env:NYX_REQUIRE_RPC_BIN = $prevReqBin
                    }
                }
            }
            Invoke-Checked "Soundness, SSRF, finite_guard, proptest & fuzz regressions" {
                & cargo test @ProfileArgs --locked @Crates --test linalg -- nleigs
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                & cargo test @ProfileArgs --locked @Crates --test it -- `
                    circuit_vvuq:: macromodel_vf:: pce_sobol:: props:: gds:: fuzz_gds:: `
                    finite_guard:: prestressed_modal:: degenerate_subgradient:: piezo_adjoints:: `
                    heat_bdf2_order:: conduction_adjoint:: dispersive_qnm:: `
                    fuzz_nyx_storage:: fuzz_script_trace:: fuzz_mcp_framing:: `
                    fuzz_path_and_archive:: dwr_amr:: phase4_macromodel_pce::
            }
        }
        2 {
            Invoke-Checked "Build workers, RPC binaries & fake_mcp" {
                Build-Workers
            }
            Invoke-Checked "Full workspace ($ActiveProfile) test suite" {
                & cargo test @ProfileArgs --locked @Crates
            }
            Invoke-Checked "Differential portable-kernels & linalg_contract (--features portable-kernels)" {
                & cargo test @ProfileArgs --locked -p femcore --features portable-kernels --test it -- portable_kernels:: linalg_contract::
            }
            Invoke-Checked "femcore extra-solvers feature tests" {
                & cargo test @ProfileArgs --locked -p femcore --features extra-solvers --lib --test linalg
            }
        }
        3 {
            Invoke-Checked "Build workers, RPC binaries & fake_mcp" {
                Build-Workers
            }
            Invoke-Checked "Ignored deep verification tests" {
                & cargo test @ProfileArgs --locked @Crates -- --ignored --test-threads=1
            }
            Invoke-Checked "Windows NYX_THREADS={1,4} & NYX_FACTOR_THREADS={1,4} determinism matrix" {
                # Self-spawning cross-thread tests run once (each manages its own NYX_THREADS / NYX_FACTOR_THREADS children).
                & cargo test @ProfileArgs --locked -p geom --features parallel --test it -- arrangement:: determinism::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                & cargo test @ProfileArgs --locked @Crates --test it -- `
                    periodic_mesh3d:: electro_amr:: rt_equilibration:: `
                    qcap_solvers:: farfield_electro:: determinism:: `
                    figure3d:: circuit_vvuq:: macromodel_vf:: `
                    squadds_engine_smoke:: dwr_amr:: vvuq_phase5_determinism::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                # Non-self-spawning thread-count parity sweeps.
                foreach ($nt in @("1", "4")) {
                    $env:NYX_THREADS = $nt
                    & cargo test @ProfileArgs --locked -p femcore --test linalg -- determinism
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    & cargo test @ProfileArgs --locked -p femcore --features portable-kernels --test it -- portable_kernels::
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                    & cargo test @ProfileArgs --locked @Crates --test it -- `
                        portable_kernels:: pml_mixed_curvilinear:: dispersive_qnm:: `
                        uq_cqed:: pce_sobol:: prestressed_modal:: vvuq_phase4_uq:: phase4_macromodel_pce::
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                }
                $env:NYX_THREADS = "4"
                foreach ($ft in @("1", "4")) {
                    $env:NYX_FACTOR_THREADS = $ft
                    & cargo test @ProfileArgs --locked -p nyx-ems --test it -- golden::golden_cavity_3d_box_v1 golden::golden_bloch_3d_wire_v1 golden::golden_driven_3d_prom_v1
                    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                }
            }
            Invoke-Checked "Full benchmarks/validation/ suites & R22 .fmsh oracle check" {
                & cargo test @ProfileArgs --locked -p nyx-engine --test it -- `
                    validation_cqed_cross_code:: `
                    validation_cqed_experiment:: `
                    validation_cqed_tls_scqubits:: `
                    validation_mems_piezo:: `
                    validation_photonics:: `
                    validation_thermal_nafems::
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                & cargo test @ProfileArgs --locked -p femcore --test contracts -- mesh_fmsh_round_trip_and_version
                if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
                & cargo test @ProfileArgs --locked -p nyx-ems --test it -- golden::golden_soi_wire_and_hybrid_frozen_solver_oracles_r22
            }
            if ($env:VVUQ_SKIP_TELEMETRY -ne "1" -and $PythonExe) {
                $trials = if ($env:VVUQ_TELEMETRY_TRIALS) { $env:VVUQ_TELEMETRY_TRIALS } else { "3" }
                $outPath = if ($env:VVUQ_TELEMETRY_OUT) { $env:VVUQ_TELEMETRY_OUT } else { "runs/vvuq_telemetry.json" }
                Invoke-Checked "Quiet-runner best-of-3 telemetry ledger" {
                    & $PythonExe.Source tools/vvuq_telemetry.py --trials $trials --out $outPath
                }
            }
            Write-Host "NOTE: Nightly Miri, Kani (K1-K4), and Bolero LibFuzzer+ASan run on Linux (see tools/vvuq_ci.sh --tier 3)."
        }
    }
    Write-Host "=== [VVUQ Tier $Tier ($ActiveProfile)] PASSED ==="
} finally {
    Pop-Location
}
