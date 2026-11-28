#!/usr/bin/env bash
# Fig. 3 (squared Wasserstein distance between full and reduced ensembles).
# Requires data_simu/*.csv.gz, which are shipped. Renders through PGFPlotsX.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
julia --project=. wasserstein_comparison.jl
mv -f figs/wasserstein_distance_heatmap.pdf figs/fig3_wasserstein_heatmap.pdf
ls -l figs/fig3_wasserstein_heatmap.pdf
