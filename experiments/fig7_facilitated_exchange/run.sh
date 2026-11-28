#!/usr/bin/env bash
# Fig. 7 (facilitated exchange). Unmodified script from the study;
# it writes figures/facilitated_exchange.pdf relative to the repository root.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
mkdir -p figures
julia --project=. experiments/fig7_facilitated_exchange/facilitated_exchange.jl
mv -f figures/facilitated_exchange.pdf figs/fig7_facilitated_exchange.pdf; rm -rf figures
ls -l figs/fig7_facilitated_exchange.pdf
