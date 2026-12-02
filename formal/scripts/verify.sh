#!/usr/bin/env bash
# End-to-end verification gate for p-j-r/nyx Lean 4 formal verification (ADR 150).
set -euo pipefail

SUITE="all"
while [ $# -gt 0 ]; do
  case "$1" in
    --suite)
      if [ $# -lt 2 ]; then
        echo "error: --suite requires core|binary|math|all" >&2
        exit 2
      fi
      SUITE="$2"
      shift 2
      ;;
    --suite=*)
      SUITE="${1#*=}"
      shift
      ;;
    -h|--help)
      echo "Usage: $0 [--suite core|binary|math|all]"
      exit 0
      ;;
    *)
      echo "error: unknown argument: $1" >&2
      exit 2
      ;;
  esac
done

case "$SUITE" in
  core|binary|math|all) ;;
  *)
    echo "error: invalid --suite '$SUITE' (expected core|binary|math|all)" >&2
    exit 2
    ;;
esac

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
FORMAL_DIR=$(cd "$SCRIPT_DIR/.." && pwd)
export PATH="$HOME/.elan/bin:$HOME/.cargo/bin:$PATH"
ulimit -S -s 524288 || true

run_lake() {
  if [ -n "${NYX_LAKE_TASKSET:-}" ] && command -v taskset >/dev/null 2>&1; then
    taskset -c "$NYX_LAKE_TASKSET" lake "$@"
  else
    lake "$@"
  fi
}

print_resources() {
  if [ -n "${CI:-}" ]; then
    echo "--- Resource telemetry ($1) ---"
    df -h /
    free -h
  fi
}

print_resources "start:$SUITE"

echo "=== 1. Check zero .py files in formal/ (ADR 13) ==="
PY_HITS=$(find "$FORMAL_DIR" \( -path '*/.vendor' -o -path '*/.lake' \) -prune -o -name '*.py' -print)
if [ -n "$PY_HITS" ]; then
  echo "error: forbidden Python files under formal/: $PY_HITS" >&2
  exit 1
fi

echo "=== 2. Check zero forbidden proof tokens in specs/proofs/theorems/tests ==="
BAD=$(grep -rnE '\b(sorry|sorryAx|admit|axiom|native_decide|bv_decide|unsafe|implemented_by|extern)\b' \
  "$FORMAL_DIR/core/NyxCore/" \
  "$FORMAL_DIR/binary/NyxBinary/Specs/" \
  "$FORMAL_DIR/binary/NyxBinary/Proofs/" \
  "$FORMAL_DIR/binary/NyxBinary/Theorems/" \
  "$FORMAL_DIR/binary/NyxBinary/Tests/" \
  "$FORMAL_DIR/math/NyxMath/Specs/" \
  "$FORMAL_DIR/math/NyxMath/Proofs/" \
  "$FORMAL_DIR/math/NyxMath/Theorems/" \
  "$FORMAL_DIR/math/NyxMath/Tests/" \
  | grep -vE 'externs|Role: |with zero|zero `sorry`|Steps\.step|Step\.extern|bounds-check|ProofLib\.Disproof' || true)
if [ -n "$BAD" ]; then
  echo "error: forbidden tokens found:" >&2
  echo "$BAD" >&2
  exit 1
fi

if [ "$SUITE" = "binary" ] || [ "$SUITE" = "all" ]; then
  echo "=== 3. Fetch/verify pinned arm64-semantics & ELF digests ==="
  bash "$SCRIPT_DIR/fetch-arm64-semantics.sh"
  bash "$SCRIPT_DIR/check-elf-digests.sh" --check
fi

if [ "$SUITE" = "core" ]; then
  echo "=== 4. Build NyxCore (+ Challenge + Solution) ==="
  (
    cd "$FORMAL_DIR/core"
    run_lake build NyxCore NyxCoreChallenge NyxCoreSolution
  )
  echo "=== 5. Run lake comparator (--paranoid Core) ==="
  (
    cd "$FORMAL_DIR/core"
    run_lake comparator --paranoid --config=comparator.json
  )
  echo "=== 6. Run TrustedClosure & Rule 5 audit (Core) ==="
  bash "$SCRIPT_DIR/trusted-closure.sh" --suite core
  echo "=== 7. Run cross-ISA differential Rust vector harness ==="
  cargo test --release --manifest-path "$FORMAL_DIR/harnesses/nyx-fv-vectors/Cargo.toml"
elif [ "$SUITE" = "binary" ]; then
  echo "=== 4. Build NyxCore + NyxBinary (+ Challenges + Solutions) ==="
  (
    cd "$FORMAL_DIR"
    # Each generated ElfFacts module peaks at ~6.5 GiB RSS; build them one at a time in CI/constrained runs
    # so concurrent Lake workers cannot exceed the 16 GiB hosted runner limit.
    if [ -n "${CI:-}" ] || [ -n "${NYX_LAKE_TASKSET:-}" ]; then
      for elf_mod in         NyxBinary.Generated.NyxFvMixedElfFacts         NyxBinary.GeneratedStorage.NyxFvStorageElfFacts         NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpElfFacts; do
        if command -v taskset >/dev/null 2>&1; then
          taskset -c 0 lake build "$elf_mod"
        else
          LEAN_NUM_THREADS=1 lake build "$elf_mod"
        fi
      done
    fi
    run_lake build NyxCore NyxBinary NyxBinaryChallenge NyxBinarySolution
  )
  echo "=== 5. Run lake comparator (strict bwrap Binary) ==="
  (
    cd "$FORMAL_DIR"
    run_lake comparator --config=binary/comparator.json
  )
  echo "=== 6. Run TrustedClosure & Rule 5 audit (Binary) ==="
  bash "$SCRIPT_DIR/trusted-closure.sh" --suite binary
elif [ "$SUITE" = "math" ]; then
  echo "=== 4. Build NyxMath (+ Challenge + Solution) ==="
  (
    cd "$FORMAL_DIR/math"
    run_lake build NyxMath NyxMathChallenge NyxMathSolution
  )
  echo "=== 5. Run lake comparator (Math) ==="
  (
    cd "$FORMAL_DIR/math"
    run_lake comparator --config=comparator.json
  )
  echo "=== 6. Run TrustedClosure & Rule 5 audit (Math) ==="
  bash "$SCRIPT_DIR/trusted-closure.sh" --suite math
else
  echo "=== 4. Build formal workspace (NyxCore + NyxBinary + NyxMath + Challenges + Solutions) ==="
  (
    cd "$FORMAL_DIR"
    if [ -n "${CI:-}" ] || [ -n "${NYX_LAKE_TASKSET:-}" ]; then
      for elf_mod in         NyxBinary.Generated.NyxFvMixedElfFacts         NyxBinary.GeneratedStorage.NyxFvStorageElfFacts         NyxBinary.GeneratedCurve3Fp.NyxFvCurve3FpElfFacts; do
        if command -v taskset >/dev/null 2>&1; then
          taskset -c 0 lake build "$elf_mod"
        else
          LEAN_NUM_THREADS=1 lake build "$elf_mod"
        fi
      done
    fi
    run_lake build NyxCore NyxCoreChallenge NyxCoreSolution NyxBinary NyxBinaryChallenge NyxBinarySolution
  )
  (
    cd "$FORMAL_DIR/math"
    run_lake build NyxMath NyxMathChallenge NyxMathSolution
  )

  echo "=== 5. Run lake comparator (6-kernel --paranoid Core, strict bwrap Binary, Math) ==="
  (
    cd "$FORMAL_DIR/core"
    run_lake comparator --paranoid --config=comparator.json
  )
  (
    cd "$FORMAL_DIR"
    run_lake comparator --config=binary/comparator.json
  )
  (
    cd "$FORMAL_DIR/math"
    run_lake comparator --config=comparator.json
  )

  echo "=== 6. Run TrustedClosure & Rule 5 audits across Core, Binary & Math ==="
  bash "$SCRIPT_DIR/trusted-closure.sh" --suite all

  echo "=== 7. Run cross-ISA differential Rust vector harness ==="
  cargo test --release --manifest-path "$FORMAL_DIR/harnesses/nyx-fv-vectors/Cargo.toml"
fi

print_resources "end:$SUITE"
echo "ALL formal/scripts/verify.sh (--suite $SUITE) CHECKS PASSED!"
