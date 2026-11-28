#!/usr/bin/env bash
# Generate the wild-type ensembles, aggregate them, fit and render.
#   ./generate.sh [seeds] [baseline.json]
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; cd "$ROOT"
SEEDS="${1:-25}"; BASELINE="${2:-}"
L=500; D=0.1
CASES="fig8a_trimer fig8a_monomeric fig8a_monomer fig8b_trimer fig8b_monomeric fig8b_monomer fig9a fig9a_ref fig9b fig9b_ref2"
for c in $CASES; do
    mkdir -p "results/gillespie/$c"
    for s in $(seq 0 $((SEEDS-1))); do
        [ -s "results/gillespie/$c/seed_$s.csv" ] && continue
        julia --project=. src/models/multisegment.jl "$c" $L $D $((1000+s)) "results/gillespie/$c/seed_$s.csv"
    done
done
julia --project=. experiments/fig5_fitting/aggregate.jl
julia --project=. src/models/ode_reference.jl
julia --project=. experiments/fig5_fitting/ode_fig8a.jl
if [ -n "$BASELINE" ]; then
    julia --project=. experiments/fig5_fitting/fit.jl --r34 --start-from "$BASELINE"
else
    julia --project=. experiments/fig5_fitting/fit.jl --r34
fi
julia --project=. src/plot/compare_render.jl
