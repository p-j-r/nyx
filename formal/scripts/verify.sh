#!/usr/bin/env bash
# End-to-end verification gate for p-j-r/nyx Lean 4 formal verification (ADR 149).
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
FORMAL_DIR=$(cd "$SCRIPT_DIR/.." && pwd)
export PATH="$HOME/.elan/bin:$HOME/.cargo/bin:$PATH"
ulimit -S -s 524288 || true

echo "=== 1. Check zero .py files in formal/ (ADR 13) ==="
PY_HITS=$(find "$FORMAL_DIR" -path '*/.vendor' -prune -o -name '*.py' -print)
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
  | grep -vE 'externs|Role: |with zero|zero `sorry`|Steps\.step|Step\.extern|bounds-check|ProofLib\.Disproof' || true)
if [ -n "$BAD" ]; then
  echo "error: forbidden tokens found:" >&2
  echo "$BAD" >&2
  exit 1
fi

echo "=== 3. Fetch/verify pinned arm64-semantics ==="
bash "$SCRIPT_DIR/fetch-arm64-semantics.sh"

echo "=== 4. Build formal workspace (NyxCore + NyxBinary + Challenges + Solutions) ==="
(
  cd "$FORMAL_DIR"
  lake build NyxCore NyxCoreChallenge NyxCoreSolution NyxBinary NyxBinaryChallenge NyxBinarySolution
)

echo "=== 5. Run lake comparator (6-kernel --paranoid on core, strict bwrap on binary) ==="
(
  cd "$FORMAL_DIR/core"
  lake comparator --paranoid --config=comparator.json
)
(
  cd "$FORMAL_DIR"
  lake comparator --config=binary/comparator.json
)

echo "=== 6. Run TrustedClosure & Rule 5 audits ==="
bash "$SCRIPT_DIR/trusted-closure.sh"

echo "=== 7. Run cross-ISA differential Rust vector harness ==="
cargo test --release --manifest-path "$FORMAL_DIR/harnesses/nyx-fv-vectors/Cargo.toml"

echo "ALL formal/scripts/verify.sh CHECKS PASSED!"
