#!/usr/bin/env bash
# VVUQ 3-tier verification runner (Linux / macOS / WSL local mirror of .github/workflows/vvuq-ci.yml).
# Usage:
#   bash tools/vvuq_ci.sh --tier 1 [--exclude-nyx] [--profile ci|release]
#   bash tools/vvuq_ci.sh --tier 2 [--exclude-nyx] [--profile ci|release]
#   bash tools/vvuq_ci.sh --tier 3 [--exclude-nyx] [--profile ci|release]
set -euo pipefail

cd "$(dirname "$0")/.."

# Prevent premature workspace-queue dead-lease expiry during heavy 3D factorizations / swapping (§7.3).
export NYX_QUEUE_LEASE_DEAD_SECS="${NYX_QUEUE_LEASE_DEAD_SECS:-60}"

TIER=1
EXCLUDE_NYX=0
PROFILE=""

while [ $# -gt 0 ]; do
  case "$1" in
    --tier)
      TIER="${2:?--tier requires 1, 2, or 3}"
      shift 2
      ;;
    --exclude-nyx)
      EXCLUDE_NYX=1
      shift
      ;;
    --profile)
      PROFILE="${2:?--profile requires ci or release}"
      shift 2
      ;;
    -h|--help)
      sed -n '2,6p' "$0"
      exit 0
      ;;
    *)
      echo "Unknown option: $1" >&2
      exit 2
      ;;
  esac
done

if [ -z "$PROFILE" ]; then
  if [ "$TIER" -eq 1 ]; then
    PROFILE="ci"
  else
    PROFILE="release"
  fi
fi

case "$PROFILE" in
  ci) PROFILE_ARGS=(--profile ci) ;;
  release) PROFILE_ARGS=(--release) ;;
  *)
    echo "Invalid profile '$PROFILE' (expected ci or release)" >&2
    exit 2
    ;;
esac

if [ "$EXCLUDE_NYX" -eq 1 ]; then
  CRATES=(--workspace --exclude nyx)
else
  CRATES=(--workspace)
fi

# Auto-detect h5py locally when NYX_REQUIRE_H5PY is unset (CI always pins NYX_REQUIRE_H5PY=1).
if [ -z "${NYX_REQUIRE_H5PY+x}" ]; then
  if command -v python3 >/dev/null 2>&1 && python3 -c "import h5py" >/dev/null 2>&1; then
    export NYX_REQUIRE_H5PY="1"
  else
    echo "NOTE: Python h5py not found locally; set NYX_REQUIRE_H5PY=1 after installing h5py to make HDF5 interop mandatory."
  fi
fi

run_step() {
  local label="$1"
  shift
  echo "=== [VVUQ Tier ${TIER} (${PROFILE})] ${label} ==="
  "$@"
}

build_workers() {
  cargo build "${PROFILE_ARGS[@]}" --locked "${CRATES[@]}" --bins --example fake_mcp
}

run_supply_chain_bans() {
  cargo tree --locked --workspace --target all -e normal --depth 0 >/dev/null
  for banned in aws-lc-sys openssl-sys ring zstd-sys; do
    hits=$(cargo tree --locked --workspace --target all -e normal -i "$banned" 2>/dev/null || true)
    if [ -n "$hits" ]; then
      echo "error: forbidden normal dependency '${banned}' found in workspace graph:" >&2
      echo "$hits" >&2
      exit 1
    fi
  done
  if command -v cargo-deny >/dev/null 2>&1; then
    cargo deny --locked --all-features check
    cargo deny --locked --manifest-path website/site-prep/Cargo.toml --config deny.toml check
  else
    echo "NOTE: cargo-deny not installed locally; skipping local cargo-deny check (enforced in CI supply_chain job)."
  fi
  if command -v cargo-audit >/dev/null 2>&1; then
    cargo audit
    cargo audit --file website/site-prep/Cargo.lock
  else
    echo "NOTE: cargo-audit not installed locally; skipping local cargo-audit check (enforced in CI supply_chain job)."
  fi
}

run_python_and_gate_checks() {
  if ! command -v python3 >/dev/null 2>&1; then
    echo "NOTE: python3 not found; skipping Python RPC unit, release-gate, and telemetry checks."
    return 0
  fi
  PYTHONPATH=python/src python3 -m unittest discover -s python/tests/unit -v
  python3 -m unittest discover -s tools -p "test_vvuq_release_gate.py" -v
  python3 tools/vvuq_telemetry.py --dry-run
}

run_python_rpc_integration() {
  if ! command -v python3 >/dev/null 2>&1; then
    return 0
  fi
  NYX_REQUIRE_RPC_BIN=1 PYTHONPATH=python/src python3 -m unittest discover -s python/tests/integration -v
}

run_tier1() {
  run_step "Workspace formatting (all 16 crates)" bash -c '
    set -euo pipefail
    for pkg in geom femcore nyx-physics nyx-dfs nyx-sms nyx-ems nyx-analysis nyx-store nyx-storage nyx-materials nyx-engine nyx-connect nyx-install nyx-mcp nyx-script nyx; do
      cargo fmt -p "$pkg" -- --check
    done
  '

  run_step "Clippy (${PROFILE_ARGS[*]}, ${CRATES[*]})" \
    cargo clippy "${PROFILE_ARGS[@]}" --locked "${CRATES[@]}" --all-targets --no-deps -- -D warnings

  run_step "Supply-chain dependency ban & advisory check" run_supply_chain_bans

  run_step "Python RPC unit, VVUQ release-gate & telemetry dry-run checks" run_python_and_gate_checks

  run_step "Website site-prep validation (--check)" \
    cargo run --release --locked --manifest-path website/site-prep/Cargo.toml -- --check

  run_step "Prebuild consolidated Tier 1 test targets, workers, RPC binary & fake_mcp" bash -c '
    set -euo pipefail
    cargo test "$@" --locked --no-run --lib --test it --test linalg --test contracts --test contract --test layering
    cargo build "$@" --locked --bins --example fake_mcp
  ' _ "${PROFILE_ARGS[@]}" "${CRATES[@]}"

  run_step "Fast closed-forms solver canary (dfs/sms/ems)" \
    cargo test "${PROFILE_ARGS[@]}" --locked "${CRATES[@]}" --test it -- closed_forms::

  run_step "Layering, contracts, API docs, path_guard, format, h5 & vvuq_report" bash -c '
    set -euo pipefail
    cargo test "$@" --locked --test layering --test contracts --test contract
    cargo test "$@" --locked --test it -- geomdesc:: api_docs:: path_guard:: format:: vvuq_phase5_report:: h5:: linalg_contract:: material_contract::
  ' _ "${PROFILE_ARGS[@]}" "${CRATES[@]}"

  run_step "Engine RPC, worker pool, stub parity & live Python RPC integration tests" bash -c '
    set -euo pipefail
    cargo test "$@" --locked --lib -- symbolic_cache slice_grid cooperative_cancel rpc_ parse_worker_args material_fetch
    cargo test "$@" --locked --test it -- worker:: fr40_optimize:: stub worker_crash::
  ' _ "${PROFILE_ARGS[@]}" "${CRATES[@]}"
  run_python_rpc_integration

  run_step "Soundness, SSRF, finite_guard, proptest & fuzz regressions" bash -c '
    set -euo pipefail
    cargo test "$@" --locked --test linalg -- nleigs
    cargo test "$@" --locked --test it -- \
      circuit_vvuq:: macromodel_vf:: pce_sobol:: props:: gds:: fuzz_gds:: \
      finite_guard:: prestressed_modal:: degenerate_subgradient:: piezo_adjoints:: \
      heat_bdf2_order:: conduction_adjoint:: dispersive_qnm:: \
      fuzz_nyx_storage:: fuzz_script_trace:: fuzz_mcp_framing:: \
      fuzz_path_and_archive:: dwr_amr:: phase4_macromodel_pce::
  ' _ "${PROFILE_ARGS[@]}" "${CRATES[@]}"
}

run_tier2() {
  run_step "Build workers, RPC binaries & fake_mcp" build_workers
  run_step "Full workspace (${PROFILE_ARGS[*]}, ${CRATES[*]}) test suite" \
    cargo test "${PROFILE_ARGS[@]}" --locked "${CRATES[@]}"
  run_step "Differential portable-kernels & linalg_contract (--features portable-kernels)" \
    cargo test "${PROFILE_ARGS[@]}" --locked -p femcore --features portable-kernels --test it -- portable_kernels:: linalg_contract::
  run_step "femcore extra-solvers feature tests" \
    cargo test "${PROFILE_ARGS[@]}" --locked -p femcore --features extra-solvers --lib --test linalg
}

run_tier3() {
  run_step "Build workers, RPC binaries & fake_mcp" build_workers
  run_step "Ignored deep verification tests" \
    cargo test "${PROFILE_ARGS[@]}" --locked "${CRATES[@]}" -- --ignored --test-threads=1

  run_step "Subprocess NYX_THREADS={1,4} & NYX_FACTOR_THREADS={1,4} determinism matrix" bash -c '
    set -euo pipefail
    # Self-spawning cross-thread tests run once (each manages its own NYX_THREADS / NYX_FACTOR_THREADS children).
    cargo test "$@" --locked -p geom --features parallel --test it -- arrangement:: determinism::
    cargo test "$@" --locked --test it -- \
      periodic_mesh3d:: electro_amr:: rt_equilibration:: \
      qcap_solvers:: farfield_electro:: determinism:: \
      figure3d:: circuit_vvuq:: macromodel_vf:: \
      squadds_engine_smoke:: dwr_amr:: vvuq_phase5_determinism::
    # Non-self-spawning thread-count parity sweeps.
    for nt in 1 4; do
      NYX_THREADS="$nt" cargo test "$@" --locked -p femcore --test linalg -- determinism
      NYX_THREADS="$nt" cargo test "$@" --locked -p femcore --features portable-kernels --test it -- portable_kernels::
      NYX_THREADS="$nt" cargo test "$@" --locked --test it -- \
        portable_kernels:: pml_mixed_curvilinear:: dispersive_qnm:: \
        uq_cqed:: pce_sobol:: prestressed_modal:: vvuq_phase4_uq:: phase4_macromodel_pce::
    done
    for ft in 1 4; do
      NYX_THREADS=4 NYX_FACTOR_THREADS="$ft" cargo test "$@" --locked -p nyx-ems --test it -- \
        golden::golden_cavity_3d_box_v1 golden::golden_bloch_3d_wire_v1 golden::golden_driven_3d_prom_v1
    done
  ' _ "${PROFILE_ARGS[@]}" "${CRATES[@]}"

  run_step "Full benchmarks/validation/ suites & R22 .fmsh oracle check" bash -c '
    set -euo pipefail
    cargo test "$@" --locked -p nyx-engine --test it -- \
      validation_cqed_cross_code:: \
      validation_cqed_experiment:: \
      validation_cqed_tls_scqubits:: \
      validation_mems_piezo:: \
      validation_photonics:: \
      validation_thermal_nafems::
    cargo test "$@" --locked -p femcore --test contracts -- mesh_fmsh_round_trip_and_version
    cargo test "$@" --locked -p nyx-ems --test it -- golden::golden_soi_wire_and_hybrid_frozen_solver_oracles_r22
  ' _ "${PROFILE_ARGS[@]}"

  if [ "${VVUQ_SKIP_TELEMETRY:-0}" != "1" ] && command -v python3 >/dev/null 2>&1; then
    run_step "Quiet-runner best-of-3 telemetry ledger" \
      python3 tools/vvuq_telemetry.py \
        --trials "${VVUQ_TELEMETRY_TRIALS:-3}" \
        --out "${VVUQ_TELEMETRY_OUT:-runs/vvuq_telemetry.json}"
  fi

  if [ "$(uname -s)" = "Linux" ]; then
    if rustup toolchain list | grep -q '^nightly'; then
      for mode in stacked tree; do
        if [ "$mode" = "stacked" ]; then
          mflags="-Zmiri-disable-isolation -Zmiri-deterministic-floats"
        else
          mflags="-Zmiri-tree-borrows -Zmiri-strict-provenance -Zmiri-disable-isolation -Zmiri-deterministic-floats"
        fi
        run_step "Miri (${mode} borrows, non-rayon crates)" env MIRIFLAGS="$mflags" bash -c '
          set -euo pipefail
          cargo +nightly miri test -p geom --lib -- \
            arrange:: bvh:: curve:: curve3:: error:: expr:: gds:: labels:: math:: \
            poly_batch:: predicates:: prim:: ssi_tier1:: surface3:: topo3:: \
            scene::tests::scene_bvh3_classify_and_sdf_bound_match_brute_force \
            scene::tests::simplify_large_union_deduplicates_deterministically
          cargo +nightly miri test -p nyx-storage --lib
          cargo +nightly miri test -p nyx-install --lib -- --skip extract_nyxpack_rejects_expansion_past_declared_uncompressed_size --skip purge_cache_and_history_skips_symlinks_and_removes_regular_nyx_dirs --skip validate_install_root_rejects_bare_temp_and_unsafe_paths
          cargo +nightly miri test -p nyx-install --test contracts
          cargo +nightly miri test -p nyx-store --lib -- --skip archive::
        '
      done
      run_step "Miri (Tree Borrows + rayon, NYX_THREADS=2)" env NYX_THREADS=2 MIRIFLAGS="-Zmiri-tree-borrows -Zmiri-ignore-leaks -Zmiri-disable-isolation -Zmiri-deterministic-floats" bash -c '
        set -euo pipefail
        cargo +nightly miri test -p femcore --lib linalg::par::
        cargo +nightly miri test -p femcore --lib linalg::csr::
        cargo +nightly miri test -p femcore --lib linalg::basis::
        cargo +nightly miri test -p femcore --lib linalg::vecops::
        cargo +nightly miri test -p femcore --lib linalg::amg_elastic::
        cargo +nightly miri test -p nyx-physics --lib
      '
    else
      echo "ERROR: nightly toolchain + miri required for Tier 3 Miri checks" >&2
      exit 1
    fi

    if command -v cargo-kani >/dev/null 2>&1 || cargo kani --version >/dev/null 2>&1; then
      run_step "Kani K1 (femcore)" cargo kani -Z unstable-options --ignore-global-asm -p femcore \
        --harness verify_csr_rows_into \
        --harness verify_triplets_to_csr \
        --harness verify_csr_sum_all \
        --harness verify_raw_cols_disjoint_chunks \
        --harness verify_raw_cols_rejects_overflow
      run_step "Kani K2 (nyx-storage)" cargo kani -p nyx-storage \
        --harness verify_read_budget_no_overflow \
        --harness verify_check_shape_budget_core \
        --harness verify_check_shape_budget_overflow \
        --harness verify_packed_shape_from_tail_core \
        --harness verify_packed_5d_slice_bytes_core \
        --harness verify_packed_1d_slice_range_core
      run_step "Kani K3 (geom)" cargo kani -p geom \
        --harness verify_decode_ibm_f64_total \
        --harness verify_decode_ibm_f32_total \
        --harness verify_encode_ibm_f64_edge_cases \
        --harness verify_gds_ibm_and_framing
      run_step "Kani K4 (nyx-ems)" cargo kani -Z unstable-options --ignore-global-asm -p nyx-ems \
        --harness verify_checked_fdtd_grid_dims \
        --harness verify_checked_fdtd_grid_dims_cube_overflow \
        --harness verify_checked_fdtd_grid_dims_stride_overflow
    else
      echo "ERROR: cargo-kani required for Tier 3 Kani checks" >&2
      exit 1
    fi

    if command -v cargo-bolero >/dev/null 2>&1; then
      BOLERO_RUSTFLAGS="-Clink-dead-code=no"
      if command -v ld.lld >/dev/null 2>&1; then
        BOLERO_RUSTFLAGS="-Clink-dead-code=no -Clink-arg=-fuse-ld=lld"
      fi
      run_step "Bolero time-boxed libFuzzer + ASan campaigns (900s/target)" \
        env RUSTFLAGS="$BOLERO_RUSTFLAGS" CARGO_PROFILE_DEV_DEBUG=line-tables-only CARGO_PROFILE_DEV_INCREMENTAL=false CARGO_PROFILE_FUZZ_CODEGEN_UNITS=16 bash -c '
          set -euo pipefail
          cargo +nightly bolero test -p geom --engine libfuzzer --sanitizer address -T 900s fuzz_gds::fuzz_gds_raw_bytes_no_panic
          cargo +nightly bolero test -p geom --engine libfuzzer --sanitizer address -T 900s fuzz_gds::fuzz_gds_structured_paths_rec_box_and_library_no_panic
          cargo +nightly bolero test -p nyx-storage --engine libfuzzer --sanitizer address -T 900s fuzz_nyx_storage::fuzz_nyx_storage_arbitrary_bytes_no_panic
          cargo +nightly bolero test -p nyx-storage --engine libfuzzer --sanitizer address -T 900s fuzz_nyx_storage::fuzz_nyx_storage_mutated_hdf5_images_and_budgets_no_panic
          cargo +nightly bolero test -p nyx-script --engine libfuzzer --sanitizer address -T 900s fuzz_script_trace::fuzz_trace_guard_and_formula_parse_no_panic
          cargo +nightly bolero test -p nyx-script --engine libfuzzer --sanitizer address -T 900s fuzz_script_trace::fuzz_kernel_timeout_and_bounded_printer_no_panic
          cargo +nightly bolero test -p nyx-engine --engine libfuzzer --sanitizer address -T 900s fuzz_path_and_archive::fuzz_path_guard_and_material_validation_no_panic
          cargo +nightly bolero test -p nyx-engine --engine libfuzzer --sanitizer address -T 900s fuzz_path_and_archive::fuzz_archive_raw_and_crafted_zips_no_panic
          cargo +nightly bolero test -p nyx-mcp --engine libfuzzer --sanitizer address -T 900s fuzz_mcp_framing::fuzz_read_bounded_line_arbitrary_bytes_and_chunking
          cargo +nightly bolero test -p nyx-mcp --engine libfuzzer --sanitizer address -T 900s fuzz_mcp_framing::fuzz_pump_reader_json_rpc_and_overload_invariants
          cargo +nightly bolero test -p nyx-mcp --engine libfuzzer --sanitizer address -T 900s fuzz_mcp_framing::fuzz_session_name_backlog_and_session_cap_no_panic
        '
    else
      echo "ERROR: cargo-bolero required for Linux Tier 3 fuzzing checks" >&2
      exit 1
    fi
  else
    echo "NOTE: Nightly Miri, Kani (K1-K4), and Bolero LibFuzzer+ASan run on Linux."
  fi
}

case "$TIER" in
  1) run_tier1 ;;
  2) run_tier2 ;;
  3) run_tier3 ;;
  *)
    echo "Invalid tier '$TIER' (expected 1, 2, or 3)" >&2
    exit 2
    ;;
esac

echo "=== [VVUQ Tier ${TIER} (${PROFILE})] PASSED ==="
