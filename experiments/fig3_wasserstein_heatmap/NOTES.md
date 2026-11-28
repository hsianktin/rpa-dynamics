# Fig. 3 — squared Wasserstein distance between the full and reduced ensembles

Script: `wasserstein_comparison.jl` at the repository root, copied unchanged
from the study. It calls `results/diffusion/wasserstein_metric.jl` and renders
through PGFPlotsX.

## Inputs (shipped)

| File | Content |
|---|---|
| `data_simu/rsa_plot_landscape_reduced_control.csv.gz` | full-model control bank |
| `data_simu/reduced_markov_plot_landscape_reduced_test.csv.gz` | reduced Markov bank |
| `data_simu/reduced_ode_plot_landscape_reduced_test.csv.gz` | reduced ODE bank |

The metric is the exact linear-programming optimal transport
(`Tulip.Optimizer`), not an approximation. Ensembles are compared per time
point in the `(short_frac, long_frac)` plane and averaged over the time window.

## Command

    bash experiments/fig3_wasserstein_heatmap/run.sh

## Regenerating the banks

The three banks above are *summaries* of the ensembles, not the ensembles.
Producing them requires, per grid cell, a full-model run (`src/models/full_lattice.jl`) and a
reduced-model run (`src/models/reduced_markov.jl`), then the aggregation step. The
grid and path counts used in the manuscript are recorded in
`results/diffusion/ACTIVE_STATUS.md` of the research repository
(D = 100, L = 5000, dt = 1, 4000 full and 4000 reduced paths per cell).

Do not reuse a W2 cache across different D values: the grouping key does not
include D.
