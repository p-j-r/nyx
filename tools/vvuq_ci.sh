#!/usr/bin/env bash
# VVUQ 3-tier verification runner (Linux / macOS / WSL local mirror of .github/workflows/vvuq-ci.yml).
# Usage:
#   bash tools/vvuq_ci.sh --tier 1 [--exclude-nyx]
#   bash tools/vvuq_ci.sh --tier 2
#   bash tools/vvuq_ci.sh --tier 3
set -euo pipefail

cd "$(dirname "$0")/.."

# Prevent premature workspace-queue dead-lease expiry during heavy 3D factorizations / swapping (§7.3).
export NYX_QUEUE_LEASE_DEAD_SECS="${NYX_QUEUE_LEASE_DEAD_SECS:-60}"

TIER=1
EXCLUDE_NYX=0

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

run_step() {
  local label="$1"
  shift
  echo "=== [VVUQ Tier ${TIER}] ${label} ==="
  "$@"
}

build_workers() {
  cargo build --release -p nyx-script
  cargo build --release -p nyx-engine --bin nyx-worker
  cargo build --release -p nyx-connect --example fake_mcp
}

run_tier1() {
  run_step "Workspace formatting (all 15 crates)" bash -c '
    set -euo pipefail
    for pkg in geom femcore nyx-physics nyx-dfs nyx-sms nyx-ems nyx-analysis nyx-store nyx-storage nyx-engine nyx-connect nyx-install nyx-mcp nyx-script nyx; do
      cargo fmt -p "$pkg" -- --check
    done
  '

  if [ "$EXCLUDE_NYX" -eq 1 ]; then
    run_step "Clippy (--release, --exclude nyx)" \
      cargo clippy --release --workspace --exclude nyx --all-targets --no-deps -- -D warnings
  else
    run_step "Clippy (--release, workspace)" \
      cargo clippy --release --workspace --all-targets --no-deps -- -D warnings
  fi

  run_step "Build nyx-script worker, nyx-worker & nyx-connect fake_mcp" build_workers

  run_step "nyx-engine contracts, layering, security & vvuq_report gates" bash -c '
    set -euo pipefail
    cargo test --release -p nyx-engine \
      --test layering --test contracts --test geomdesc --test api_docs \
      --test path_guard --test format --test vvuq_phase5_report --test h5
  '

  run_step "femcore contracts" \
    cargo test --release -p femcore \
      --test contracts --test linalg_contract --test material_contract

  run_step "Workspace crate contracts (9 crates)" \
    cargo test --release \
      -p geom -p nyx-physics -p nyx-dfs -p nyx-sms -p nyx-ems \
      -p nyx-store -p nyx-mcp -p nyx-connect -p nyx-install \
      --test contracts

  run_step "nyx-script contract" cargo test --release -p nyx-script --test contract
  run_step "Website site-prep validation (--check)" \
    cargo run --release --manifest-path website/site-prep/Cargo.toml -- --check

  run_step "Telemetry dry-run smoke check" bash -c '
    if command -v python3 >/dev/null 2>&1; then
      python3 tools/vvuq_telemetry.py --dry-run
    fi
  '

  run_step "P0/P1 soundness, SSRF, proptest & finite_guard regressions" \
    bash -c '
      set -euo pipefail
      cargo test --release -p nyx-analysis --test circuit_vvuq
      cargo test --release -p nyx-engine --lib material_fetch
      cargo test --release -p geom --test props --test gds
      cargo test --release -p nyx-sms --test finite_guard
      for crate in nyx-dfs nyx-ems; do
        if [ -f "crates/${crate}/tests/finite_guard.rs" ]; then
          cargo test --release -p "${crate}" --test finite_guard
        fi
      done
      for target in fuzz_gds fuzz_nyx_storage fuzz_script_trace fuzz_path_and_archive fuzz_mcp_framing; do
        hit=$(find crates -maxdepth 3 -name "${target}.rs" | head -n 1 || true)
        if [ -n "$hit" ]; then
          pkg=$(printf "%s" "$hit" | cut -d/ -f2)
          cargo test --release -p "$pkg" --test "$target"
        fi
      done
      cargo test --release -p femcore --test linalg -- nleigs
      cargo test --release -p nyx-analysis --test macromodel_vf --test pce_sobol
      cargo test --release -p nyx-dfs --test heat_bdf2_order --test conduction_adjoint
      cargo test --release -p nyx-sms --test prestressed_modal --test degenerate_subgradient --test piezo_adjoints
      cargo test --release -p nyx-ems --test degenerate_subgradient --test dispersive_qnm
      cargo test --release -p nyx-engine --test dwr_amr --test phase4_macromodel_pce
    '
}

run_tier2() {
  run_step "Build nyx-script worker, nyx-worker & nyx-connect fake_mcp" build_workers
  run_step "Full workspace --release test suite (includes nyx-storage gates, examples & validation)" \
    cargo test --release --workspace
  run_step "Differential portable-kernels (--features portable-kernels)" \
    cargo test --release -p femcore --features portable-kernels --test portable_kernels
  run_step "femcore linalg_contract (--features portable-kernels)" \
    cargo test --release -p femcore --features portable-kernels --test linalg_contract
  run_step "femcore extra-solvers feature tests" \
    cargo test --release -p femcore --features extra-solvers --lib --test linalg
}

run_tier3() {
  run_step "Build nyx-script worker, nyx-worker & nyx-connect fake_mcp" build_workers
  run_step "Ignored deep verification tests" cargo test --release --workspace -- --ignored

  run_step "Subprocess NYX_THREADS={1,4} & NYX_FACTOR_THREADS={1,4} determinism matrix" bash -c '
    set -euo pipefail
    for nt in 1 4; do
      NYX_THREADS="$nt" cargo test --release -p geom --features parallel --test arrangement
      NYX_THREADS="$nt" cargo test --release -p femcore --test linalg -- determinism
      NYX_THREADS="$nt" cargo test --release -p femcore --test periodic_mesh3d --test electro_amr --test rt_equilibration --test portable_kernels
      NYX_THREADS="$nt" cargo test --release -p femcore --features portable-kernels --test portable_kernels
      NYX_THREADS="$nt" cargo test --release -p nyx-dfs --test qcap_solvers --test farfield_electro
      NYX_THREADS="$nt" cargo test --release -p nyx-sms --test determinism
      NYX_THREADS="$nt" cargo test --release -p nyx-ems --test pml_mixed_curvilinear
      NYX_THREADS="$nt" cargo test --release -p nyx-analysis --test figure3d --test uq_cqed --test circuit_vvuq
      NYX_THREADS="$nt" cargo test --release -p nyx-engine --test squadds_engine_smoke --test vvuq_phase4_uq
      NYX_THREADS="$nt" cargo test --release -p nyx-analysis --test macromodel_vf --test pce_sobol
      NYX_THREADS="$nt" cargo test --release -p nyx-sms --test prestressed_modal
      NYX_THREADS="$nt" cargo test --release -p nyx-ems --test dispersive_qnm
      NYX_THREADS="$nt" cargo test --release -p nyx-engine --test dwr_amr --test phase4_macromodel_pce
      for crate in nyx-dfs nyx-ems nyx-engine; do
        if [ -f "crates/${crate}/tests/determinism.rs" ]; then
          NYX_THREADS="$nt" cargo test --release -p "${crate}" --test determinism
        fi
      done
      if [ -f "crates/nyx-engine/tests/vvuq_phase5_determinism.rs" ]; then
        NYX_THREADS="$nt" cargo test --release -p nyx-engine --test vvuq_phase5_determinism
      fi
    done
    for ft in 1 4; do
      NYX_THREADS=4 NYX_FACTOR_THREADS="$ft" cargo test --release -p nyx-ems --test golden -- golden_cavity_3d_box_v1 golden_bloch_3d_wire_v1 golden_driven_3d_prom_v1
      if [ -f "crates/nyx-ems/tests/determinism.rs" ]; then
        NYX_THREADS=4 NYX_FACTOR_THREADS="$ft" cargo test --release -p nyx-ems --test determinism
      fi
      if [ -f "crates/nyx-engine/tests/vvuq_phase5_determinism.rs" ]; then
        NYX_THREADS=4 NYX_FACTOR_THREADS="$ft" cargo test --release -p nyx-engine --test vvuq_phase5_determinism
      fi
    done
  '

  run_step "Full benchmarks/validation/ suites & R22 .fmsh oracle check" bash -c '
    set -euo pipefail
    cargo test --release -p nyx-engine \
      --test validation_cqed_cross_code \
      --test validation_cqed_experiment \
      --test validation_cqed_tls_scqubits \
      --test validation_mems_piezo \
      --test validation_photonics \
      --test validation_thermal_nafems
    cargo test --release -p femcore --test contracts -- mesh_fmsh_round_trip_and_version
    cargo test --release -p nyx-ems --test golden -- golden_soi_wire_and_hybrid_frozen_solver_oracles_r22
  '

  if [ "${VVUQ_SKIP_TELEMETRY:-0}" != "1" ] && command -v python3 >/dev/null 2>&1; then
    run_step "Quiet-runner best-of-3 telemetry ledger" \
      python3 tools/vvuq_telemetry.py \
        --trials "${VVUQ_TELEMETRY_TRIALS:-3}" \
        --out "${VVUQ_TELEMETRY_OUT:-runs/vvuq_telemetry.json}"
  fi

  if [ "$(uname -s)" = "Linux" ]; then
    if rustup toolchain list | grep -q '^nightly'; then
      # Non-rayon crates run cleanly under both Stacked Borrows and Tree Borrows + Strict Provenance.
      for mode in stacked tree; do
        if [ "$mode" = "stacked" ]; then
          mflags="-Zmiri-disable-isolation"
        else
          mflags="-Zmiri-tree-borrows -Zmiri-strict-provenance -Zmiri-disable-isolation"
        fi
        run_step "Miri (${mode} borrows, non-rayon crates)" env MIRIFLAGS="$mflags" bash -c '
          set -euo pipefail
          cargo +nightly miri test -p geom --lib
          cargo +nightly miri test -p nyx-storage --lib
          # Third-party zlib-rs 0.6.8 `deflate::end`/`inflate::end` triggers Stacked Borrows UB; skip OS-path/symlink tests under Miri.
          cargo +nightly miri test -p nyx-install --lib -- --skip extract_nyxpack_rejects_expansion_past_declared_uncompressed_size --skip purge_cache_and_history_skips_symlinks_and_removes_regular_nyx_dirs --skip validate_install_root_rejects_bare_temp_and_unsafe_paths
          cargo +nightly miri test -p nyx-install --test contracts
          cargo +nightly miri test -p nyx-store --lib -- --skip size_ratio_and_count_caps_hold_and_corruption_is_detected
        '
      done
      # Third-party `crossbeam-epoch 0.9.21` inside `rayon` requires Tree Borrows (without strict-provenance) and `-Zmiri-ignore-leaks` for global pool threads.
      run_step "Miri (Tree Borrows + rayon, NYX_THREADS=2)" env NYX_THREADS=2 MIRIFLAGS="-Zmiri-tree-borrows -Zmiri-ignore-leaks -Zmiri-disable-isolation" bash -c '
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
      run_step "Kani K1 (femcore)" bash -c '
        set -euo pipefail
        cargo kani -Z unstable-options --ignore-global-asm -p femcore --harness verify_csr_rows_into
        cargo kani -Z unstable-options --ignore-global-asm -p femcore --harness verify_triplets_to_csr
        cargo kani -Z unstable-options --ignore-global-asm -p femcore --harness verify_csr_sum_all
        cargo kani -Z unstable-options --ignore-global-asm -p femcore --harness verify_raw_cols_disjoint_chunks
        cargo kani -Z unstable-options --ignore-global-asm -p femcore --harness verify_raw_cols_rejects_overflow
      '
      run_step "Kani K2 (nyx-storage)" cargo kani -p nyx-storage --harness verify_read_budget_no_overflow
      run_step "Kani K3 (geom)" bash -c '
        set -euo pipefail
        cargo kani -p geom --harness verify_decode_ibm_f64_total
        cargo kani -p geom --harness verify_decode_ibm_f32_total
        cargo kani -p geom --harness verify_encode_ibm_f64_edge_cases
        cargo kani -p geom --harness verify_gds_ibm_and_framing
      '
    else
      echo "ERROR: cargo-kani required for Tier 3 Kani checks" >&2
      exit 1
    fi

    if command -v cargo-bolero >/dev/null 2>&1; then
      run_step "Bolero time-boxed libFuzzer + ASan campaigns (900s/target)" bash -c '
        set -euo pipefail
        cargo +nightly bolero test -p geom --engine libfuzzer --sanitizer address --timeout 900 fuzz_gds_raw_bytes_no_panic
        cargo +nightly bolero test -p geom --engine libfuzzer --sanitizer address --timeout 900 fuzz_gds_structured_paths_rec_box_and_library_no_panic
        cargo +nightly bolero test -p nyx-storage --engine libfuzzer --sanitizer address --timeout 900 fuzz_nyx_storage_arbitrary_bytes_no_panic
        cargo +nightly bolero test -p nyx-storage --engine libfuzzer --sanitizer address --timeout 900 fuzz_nyx_storage_mutated_hdf5_images_and_budgets_no_panic
        cargo +nightly bolero test -p nyx-script --engine libfuzzer --sanitizer address --timeout 900 fuzz_trace_guard_and_formula_parse_no_panic
        cargo +nightly bolero test -p nyx-script --engine libfuzzer --sanitizer address --timeout 900 fuzz_kernel_timeout_and_bounded_printer_no_panic
        cargo +nightly bolero test -p nyx-engine --engine libfuzzer --sanitizer address --timeout 900 fuzz_path_guard_and_material_validation_no_panic
        cargo +nightly bolero test -p nyx-engine --engine libfuzzer --sanitizer address --timeout 900 fuzz_archive_raw_and_crafted_zips_no_panic
        cargo +nightly bolero test -p nyx-mcp --engine libfuzzer --sanitizer address --timeout 900 fuzz_read_bounded_line_arbitrary_bytes_and_chunking
        cargo +nightly bolero test -p nyx-mcp --engine libfuzzer --sanitizer address --timeout 900 fuzz_pump_reader_json_rpc_and_overload_invariants
        cargo +nightly bolero test -p nyx-mcp --engine libfuzzer --sanitizer address --timeout 900 fuzz_session_name_backlog_and_session_cap_no_panic
      '
    else
      echo "ERROR: cargo-bolero required for Linux Tier 3 fuzzing checks" >&2
      exit 1
    fi
  else
    echo "NOTE: Nightly Miri, Kani (K1-K3), and Bolero LibFuzzer+ASan run on Linux."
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

echo "=== [VVUQ Tier ${TIER}] PASSED ==="
