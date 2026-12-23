# Squared Wasserstein heat map

Script: `wasserstein_comparison.jl` at the repository root. It uses the exact
linear-programming optimal transport calculation in
`results/diffusion/wasserstein_metric.jl` (`Tulip.Optimizer`) and renders the
grid with PGFPlotsX.

## Inputs

| File | Content |
|---|---|
| `data_simu/rsa_plot_landscape_reduced_control.csv.gz` | full-model control bank |
| `data_simu/reduced_markov_plot_landscape_reduced_test.csv.gz` | reduced Markov bank |
| `data_simu/reduced_ode_plot_landscape_reduced_test.csv.gz` | reduced ODE bank |

Ensembles are compared at each recorded time point in the
`(short fraction, long fraction)` plane, then averaged over the time window.

## Run

```bash
bash experiments/fig3_wasserstein_heatmap/run.sh
```

## Regenerating the banks

The three banks are summaries of ensembles. Recomputing them requires a
full-model run (`src/models/full_lattice.jl`) and a reduced-model run
(`src/models/reduced_markov.jl`) per grid cell, followed by aggregation. The
main-text analysis uses `D = 100`, `L = 5000`, `dt = 1`, and 4000 full-model
and 4000 reduced-model trajectories per cell.

A Wasserstein cache is specific to its `D` value; regenerate the cache when
changing `D`.
