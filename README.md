# RPA dynamics — code accompanying the manuscript

Two parts only: the reusable model code, and one directory per figure that
regenerates it. No test suite, no package registration.

## Requirements

Julia 1.11 with `Project.toml`/`Manifest.toml`, a C++ compiler with OpenMP,
and a LaTeX installation (`pdflatex`, used by PGFPlotsX).

    julia --project=. -e 'using Pkg; Pkg.instantiate()'

## Figures

| Figure | Script | Inputs | Runtime |
|---|---|---|---|
| Fig. 2 mean/sd curves | `experiments/fig2_curve_comparison/run.sh` | two 43 MB banks, shipped gzipped (`data/fig2_banks`) | ~30 s |
| Fig. 3 W₂ maps | `experiments/fig3_wasserstein_heatmap/run.sh` | `results/diffusion/fig3_criterion_comparison/L5000_D0p1/cells.csv`, shipped | ~20 s |
| Fig. 4 probe accessibility | `experiments/fig4_accessibility/generate.sh` | none; compiles the sampler and sweeps 9 conditions | hours |
| Fig. 5 wild-type fit | `experiments/fig5_fitting/generate.sh` | `data_exp/`, optional baseline parameters | hours |
| Fig. 6 multi-histone | `experiments/fig6_multi_histone/run.sh` | none (ODE) | ~30 s |
| Fig. 7 facilitated exchange | `experiments/fig7_facilitated_exchange/run.sh` | none (ODE) | ~60 s |

Figures 2 and 3 are the audited versions: the render functions assert the
SHA-256 of every input bank against its manifest before plotting, so a
mismatched cache fails loudly instead of producing a plausible wrong figure.

## Generating the data behind figures 2 and 3

The banks behind Fig. 2 and the 121-cell table behind Fig. 3 come from the
same sweep. To regenerate them from scratch:

    julia --project=. results/diffusion/run_grid.jl          # full model, 11x11 grid
    julia --project=. production_reduced.jl 1e-3 1e-4 4000 <stem> <seed> 5000 1800 1
    julia --project=. -e 'include("plot_diffusion_pgf.jl"); prepare_fig3_comparison()'

`prepare_fig3_comparison()` writes `results/diffusion/fig3_criterion_comparison/L5000_D0p1/cells.csv`,
which `render_response_fig3()` consumes. Grid settings used in the manuscript:
`L = 5000`, `D = 0.1`, `T = 1800`, `dt = 1`, 4000 paths per model, metric window
`0:5:1795 s`, `a1 = 20`, `a2 = 30`.

## Generating the data behind figure 4

`experiments/fig4_accessibility/generate.sh [outdir] [paths]` compiles
`src/spatial/sim_access_1s.cpp`, runs the `k12 × k21` grid with OpenMP, writes
one `Int16` bank per condition plus `inputs.csv`, then runs the accessibility
analysis. Defaults: `paths = 100`, nine conditions spanning
`k12 = 10^-6 … 10^-2`.

## Generating the data behind figure 5

`experiments/fig5_fitting/generate.sh [baseline.json]` runs `ode_reference.jl`,
then `fit.jl --r34`, then `plot_compare_pgf.jl`. The experimental traces are in
`data_exp/`; the simulated banks are produced by the previous two figures'
pipelines.

## Models

`reduced_markov_base.jl` is the single source of the reduced-model rates; the
ODE is derived from the same functions.

```
R   = L - a1 n1 - a2 n2
rho = (n1 + n2) / (R + n1 + n2)
r1  = k1 * (1 - rho)^(a1 - 1) * R
r2  = k2 * (1 - rho)^(a2 - a1) * n1
rm1 = k-1 * n1
rm2 = k-2 * n2
```

## Layout

```
simu_base.jl                 full agent-based model
reduced_markov_base.jl       reduced-model rates and updates
production_reduced.jl        reduced-model production runs (CLI)
multisegment_gillespie.jl    full-scale lattice Gillespie (CLI)
ode_reference.jl             hydrodynamic ODE reference
plot_diffusion_pgf.jl        all PGFPlotsX renders, with hash assertions
plot_compare_pgf.jl          curve renders for figures 2 and 5
diffusion_scanning.jl        accessibility sweep (compiles the C++ sampler)
results/diffusion/run_grid.jl  resumable grid runner
src/spatial/sim_access_1s.cpp  spatial sampler
data_simu/                   bank summaries for the reduced/full/ODE comparison
data_exp/                    experimental traces
data/fig2_banks/             two banks for figure 2, gzipped
```

## Known gaps

- `plot_compare_pgf.jl` writes `figs/fig8_mc_vs_ode.pdf` and `figs/fig9_mc_vs_ode.pdf`.
  The manuscript's `figs/fitting_wt_150mM_salt.pdf` is not produced by any script in
  this repository; it was vendored separately and its renderer has not been located.
- `figs/multi_histone.pdf` in the manuscript paper does not match the output of the
  current `multi_histone.jl`: the two renders differ in aspect ratio and in the curves
  themselves. The script was never committed, so the parameters used for the
  published version are not recoverable from history. Re-rendering with the current
  script is the reproducible option, and the manuscript figure should be replaced
  with it.
- The manuscript still points at `curve_comparison.pdf` and
  `wasserstein_distance_heatmap.pdf`; the audited renderers here produce
  `fig2_verified.pdf` and `conversion_accuracy_heatmap.pdf`. The manuscript needs
  its `\includegraphics` paths updated to the audited files.
