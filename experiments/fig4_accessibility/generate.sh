#!/usr/bin/env bash
# Generate the Fig. 4 banks from scratch, then render.
# The sweep compiles sim_access_1s.cpp, runs the (k12, k21) grid on OpenMP
# threads and writes one bank plus inputs.csv per condition.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; cd "$ROOT"
OUT="${1:-results/fig4_accessibility}"
PATHS="${2:-100}"
mkdir -p "$OUT"
julia --project=. experiments/fig4_accessibility/scan.jl --binding-accessibility "$OUT" "$PATHS"
julia --project=. experiments/fig4_accessibility/analyse.jl --convergence "$OUT" --heatmap --binding-plane
ls -l "$OUT" | head
