# RPA dynamics: code for the figures

Code accompanying the manuscript on RPA binding dynamics under volume
exclusion. It contains two things and nothing else:

1. `src` — the reusable part: the full lattice model, the reduced Markov model
   (with its hydrodynamic rates), the Wasserstein metric, and the spatial
   simulator.
2. `experiments/figN_*` — one directory per figure, each with a `run.sh` that
   regenerates that figure from the data in this repository.

There is no test suite and no package registration. The scripts here are the
scripts that produced the figures; they are not a library API.

## Requirements

Julia 1.11 with the environment in `Project.toml`/`Manifest.toml`:

    julia --project=. -e 'using Pkg; Pkg.instantiate()'

A LaTeX installation is required: every figure is rendered through
PGFPlotsX, which calls `pdflatex` (not `lualatex`).

## Figures

| Figure | Directory | Input data | Runtime | Output |
|---|---|---|---|---|
| Fig. 6 multi-histone | `experiments/fig6_multi_histone` | none (ODE) | ~30 s | `figs/fig6_multi_histone.pdf` |
| Fig. 7 facilitated exchange | `experiments/fig7_facilitated_exchange` | none (ODE) | ~60 s | `figs/fig7_facilitated_exchange.pdf` |
| Fig. 3 Wasserstein heatmap | `experiments/fig3_wasserstein_heatmap` | `data_simu/*.csv.gz` | see below | `figs/fig3_wasserstein_heatmap.pdf` |

Run any figure with:

    bash experiments/fig6_multi_histone/run.sh

## Data

`data_simu/` holds the reduced-model, full-model and ODE bank summaries that the
Wasserstein figure consumes (about 7 MB compressed). They are the ensembles used
in the manuscript; regenerating them from scratch is the expensive step and is
documented in `experiments/fig3_wasserstein_heatmap/NOTES.md`.

## Models

The reduced-model rates are defined once, in `reduced_markov_base.jl`, and the
ODE is derived from the same functions. Do not restate them elsewhere.

```
R   = L - a1 n1 - a2 n2
rho = (n1 + n2) / (R + n1 + n2)
r1  = k1 * (1 - rho)^(a1 - 1) * R
r2  = k2 * (1 - rho)^(a2 - a1) * n1
rm1 = k-1 * n1
rm2 = k-2 * n2          # contraction: n2 -= 1 and n1 += 1
```

## Status

Figures 6 and 7 regenerate from this repository with no external inputs.
Figure 3 regenerates from the shipped bank summaries. Figures 2, 4 and 5 depend
on ensemble banks that are not included; their status is stated in each
figure's `NOTES.md`.
