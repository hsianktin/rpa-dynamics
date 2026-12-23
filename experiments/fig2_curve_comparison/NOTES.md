# Reduced-versus-full coverage comparison

This experiment compares sample coverage traces and produces the time-averaged
Wasserstein map for the reduced Markov, full lattice, and hydrodynamic ODE
descriptions.

## Inputs

- `data_simu/rsa_plot_landscape_reduced_control.csv.gz`
- `data_simu/reduced_markov_plot_landscape_reduced_test.csv.gz`
- `data_simu/reduced_ode_plot_landscape_reduced_test.csv.gz`
- cached time-averaged distances: `data_simu/wasserstein_distance.csv` and
  `data_simu/wasserstein_distance_ode.csv` (the script recomputes them when
  absent)

Plotted sample condition: `(k_on, k_off, v_open, v_close) = (1e-4, 1e-3, 1e-4, 1e-3)`.

## Run

```bash
julia --project=. experiments/fig2_curve_comparison/wasserstein_comparison.jl
```

## Outputs

- `figs/curve_comparison.{pdf,svg,pgf}`
- `figs/wasserstein_distance_heatmap.{pdf,svg,pgf}`

The cached Wasserstein tables make the rendering step fast; delete them to
recompute the distances from the three `data_simu` banks.
