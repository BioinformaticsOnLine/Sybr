#!/bin/bash
# run_sybr.sh - kept for backwards compatibility. Runs the project that
# lives in this folder; equivalent to: sybr run --project <this folder> ...
# For new projects prefer: sybr init <dir> && cd <dir> && sybr run -j N
SCRIPT_DIR="$(cd "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")" && pwd)"
exec "$SCRIPT_DIR/sybr" run --project "$SCRIPT_DIR" "$@"
