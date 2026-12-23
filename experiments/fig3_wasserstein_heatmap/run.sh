#!/usr/bin/env bash
# Fig. 3 (121-cell W2 maps, full vs Markov and full vs ODE).
# Renders from the validated cells.csv shipped in this repository.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; cd "$ROOT"
julia --project=. -e 'include("src/plot/diffusion_render.jl"); render_response_fig3("figs/fig3_wasserstein_heatmap")'
cp -f figs/conversion_accuracy_heatmap.pdf figs/fig3_wasserstein_heatmap.pdf
ls -l figs/fig3_wasserstein_heatmap.pdf
