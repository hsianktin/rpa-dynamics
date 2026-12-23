# Fig. 2 — sample comparisons between the reduced and full models

## Provenance recovered

The unresolved producer was found in the btrfs snapshot
`@GMT_2025.05.01-23.00.00/obsidian/research/rpa-models`: the script
`wasserstein_comparison.jl` (SHA-256 `95d91bd0…`) writes

- `figs/curve_comparison.pgf`
- `figs/curve_comparison.pdf`
- `figs/curve_comparison.svg`

and, in the same run, `figs/wasserstein_distance_heatmap.{pgf,pdf,svg}`.
A copy is restored as `experiments/fig2_curve_comparison/wasserstein_comparison.jl`.

## Inputs

- `data_simu/rsa_plot_landscape_reduced_control.csv.gz`
- `data_simu/reduced_markov_plot_landscape_reduced_test.csv.gz`
- `data_simu/reduced_ode_plot_landscape_reduced_test.csv.gz`
- cached Wasserstein tables `data_simu/wasserstein_distance.csv` and
  `data_simu/wasserstein_distance_ode.csv` (restored alongside the script;
  the script recomputes them only when absent).

The plotted sample condition is `(k_on, k_off, v_open, v_close) =
(1e-4, 1e-3, 1e-4, 1e-3)`.

## Command

```bash
julia --project=. experiments/fig2_curve_comparison/wasserstein_comparison.jl
```

## Verification

Ran the restored script with the current Julia 1.11.3 environment. It exits 0
and regenerates both `figs/curve_comparison.pdf` and
`figs/wasserstein_distance_heatmap.pdf`.

The vendored `figs/curve_comparison.pdf` in the research repository is an
Inkscape 1.3.2 vector restyle of this script output: the manuscript asset has
split left/right legends, a `coverage ρ1a, ρ2a` y-label and cropped page
geometry. A rendered comparison confirms the same six series
(20nt/30nt × full/reduced/ODE), same curves and axes; only the presentation
markup differs. The png/svg/pdf outputs are therefore reproducible from data,
while the vendored PDF itself contains manual layout edits.

The same snapshot script is also the producer of the manuscript-named
`figs/wasserstein_distance_heatmap.pdf`; the current 2026 code renders the
equivalent audited figure under `figs/fig3_wasserstein_heatmap.pdf`.
