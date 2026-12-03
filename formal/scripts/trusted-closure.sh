#!/usr/bin/env bash
# Run Rule 5 & TCB closure audits across formal/core, formal/binary, and formal/math.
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

if [ "$SUITE" = "core" ] || [ "$SUITE" = "all" ]; then
  echo "=== TrustedClosure Audit: NyxCore ==="
  (
    cd "$FORMAL_DIR/core"
    lake env lean --run TrustedClosure.lean
  )
fi

if [ "$SUITE" = "binary" ] || [ "$SUITE" = "all" ]; then
  echo "=== TrustedClosure Audit: NyxBinary ==="
  (
    cd "$FORMAL_DIR/binary"
    lake env lean --run TrustedClosure.lean
  )
fi

if [ "$SUITE" = "math" ] || [ "$SUITE" = "all" ]; then
  echo "=== TrustedClosure Audit: NyxMath ==="
  (
    cd "$FORMAL_DIR/math"
    lake env lean --run TrustedClosure.lean
  )
fi
