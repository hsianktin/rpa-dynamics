#!/usr/bin/env bash
# Fig. 2 (mean/sd curves: full agent-based, reduced Markov, hydrodynamic ODE).
# Renders from the two shipped banks; the render function verifies their
# SHA-256 against the manifests before plotting.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; cd "$ROOT"
D=results/diffusion/grid_D0p1/fig3; mkdir -p "$D/W2"
for f in data/fig2_banks/*.gz; do
    n=$(basename "$f" .gz)
    case "$n" in
        w2_*) gunzip -c "$f" > "$D/W2/${n#w2_}";;
        *)    gunzip -c "$f" > "$D/$n";;
    esac
done
julia --project=. -e 'include("src/plot/diffusion_render.jl"); render_response_fig2_verified("figs/fig2_curve_comparison")'
cp -f figs/fig2_curve_comparison/fig2_verified.pdf figs/fig2_curve_comparison.pdf
ls -l figs/fig2_curve_comparison.pdf
