#!/usr/bin/env bash
# Generate the simulated banks for the wild-type fit, fit the parameters and render.
# A baseline parameter file from an earlier stage can be supplied as $1.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; cd "$ROOT"
julia --project=. ode_reference.jl
if [ $# -ge 1 ] && [ -n "${1:-}" ]; then
    julia --project=. fit.jl --r34 --start-from "$1"
else
    julia --project=. fit.jl --r34
fi
julia --project=. plot_compare_pgf.jl
