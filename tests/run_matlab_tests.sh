#!/usr/bin/env bash
# Run the MATLAB test suite (run_tests.m).
#
# MATLAB is not installed by pixi. The executable is taken from $MATLAB_BIN if
# set, otherwise from `matlab` on PATH, otherwise from the newest
# /Applications/MATLAB_*.app on macOS.
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
root="$(dirname "$here")"
cd "$here"

matlab_bin="${MATLAB_BIN:-}"
if [[ -z "$matlab_bin" ]] && command -v matlab >/dev/null 2>&1; then
    matlab_bin="$(command -v matlab)"
fi
if [[ -z "$matlab_bin" ]]; then
    shopt -s nullglob
    for candidate in /Applications/MATLAB_*.app/bin/matlab; do
        if [[ -x "$candidate" ]]; then
            matlab_bin="$candidate"
        fi
    done
fi

if [[ -z "$matlab_bin" ]]; then
    echo "error: MATLAB not found." >&2
    echo "Set MATLAB_BIN to the matlab executable or put it on PATH." >&2
    exit 1
fi

echo "Running MATLAB tests with: $matlab_bin"
exec "$matlab_bin" -batch "run_tests"
