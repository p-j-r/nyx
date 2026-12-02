#!/usr/bin/env bash
# Run Rule 5 & TCB closure audits across formal/core, formal/binary, and formal/math.
set -euo pipefail

SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)
FORMAL_DIR=$(cd "$SCRIPT_DIR/.." && pwd)
export PATH="$HOME/.elan/bin:$HOME/.cargo/bin:$PATH"
ulimit -S -s 524288 || true

echo "=== TrustedClosure Audit: NyxCore ==="
(
  cd "$FORMAL_DIR/core"
  lake env lean --run TrustedClosure.lean
)

echo "=== TrustedClosure Audit: NyxBinary ==="
(
  cd "$FORMAL_DIR/binary"
  lake env lean --run TrustedClosure.lean
)

echo "=== TrustedClosure Audit: NyxMath ==="
(
  cd "$FORMAL_DIR/math"
  lake env lean --run TrustedClosure.lean
)
