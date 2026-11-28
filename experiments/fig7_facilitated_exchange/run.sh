#!/usr/bin/env bash
# Fig. 7 (facilitated exchange).
#
# The model script writes figures/<name>.pdf relative to the working directory,
# so it runs inside a scratch directory and nothing outside figs/ is touched.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
SCRATCH="$ROOT/.render/fig7"
mkdir -p "$SCRATCH/figures"
cd "$SCRATCH"
julia --project="$ROOT" "$ROOT/experiments/fig7_facilitated_exchange/facilitated_exchange.jl"
mv -f "$SCRATCH/figures/facilitated_exchange.pdf" "$ROOT/figs/fig7_facilitated_exchange.pdf"
rm -rf "$SCRATCH"
ls -l "$ROOT/figs/fig7_facilitated_exchange.pdf"
