#!/usr/bin/env bash
# Fig. 6 (multi-histone binding kinetics). Unmodified script from the study;
# it writes figs/multi_histone2.pdf relative to the repository root.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
cd "$ROOT"
julia --project=. experiments/fig6_multi_histone/multi_histone.jl
mv -f figs/multi_histone2.pdf figs/fig6_multi_histone.pdf
ls -l figs/fig6_multi_histone.pdf
