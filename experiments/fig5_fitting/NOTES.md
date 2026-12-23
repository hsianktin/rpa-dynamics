# ODE fit to wild-type RPA at 150 mM salt

Scripts: `fit.jl` for parameter estimation and `src/plot/compare_render.jl`
for rendering.

## Inputs

- `data_exp/exp_data_wt*/` — experimental coverage traces (CSV, one file per
  field of view)
- `results/fitting/constrained_releasedref/predictions.csv` — fitted model
  predictions used by the shipped fit
- `results/ode_ref/` — ODE reference trajectories

## Fitting

```bash
julia --project=. fit.jl --r34 --start-from <baseline.json>
```

## Rendering

```bash
julia --project=. src/plot/compare_render.jl --fig5-manuscript
```

This writes `figs/fitting_wt_150mM_salt.pdf` and `.tex`, using panel width
`2.4in`, panel height `2.5in`, `ymax = 1.45`, folds `[0, 1, 4, 10, 25]`, and
the manuscript style.

The full refit is the long-running step. The rendering command uses the
shipped predictions and takes only the plotting time.
