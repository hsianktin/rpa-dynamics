#!/usr/bin/env bash
# Fig. 3 (121-cell W2 maps, full vs Markov and full vs ODE).
# Renders from the audited cells.csv shipped in this repository.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; cd "$ROOT"
julia --project=. -e 'include("plot_diffusion_pgf.jl"); render_response_fig3("figs/fig3_wasserstein_heatmap")'
cp -f figures/conversion_accuracy_heatmap.pdf figs/fig3_wasserstein_heatmap.pdf
ls -l figs/fig3_wasserstein_heatmap.pdf
