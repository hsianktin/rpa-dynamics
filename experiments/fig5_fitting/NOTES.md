# Fig. 5 — ODE fit to wild-type RPA at 150 mM salt

Scripts: `fit.jl` (parameter estimation, `--r34` branch) and
`src/plot/compare_render.jl` (rendering).

## What it consumes

- `data_exp/exp_data_wt*/` — the experimental coverage traces (CSV, one file
  per field of view).
- `results/gillespie/<condition>/aggregated.csv` and
  `results/ode_ref/<condition>.csv` — the simulated banks that
  `src/plot/compare_render.jl` reads when drawing model curves against the data.

## Command

    julia --project=. fit.jl --r34 --start-from <baseline.json>
    julia --project=. plot_compare_pgf.jl

`src/plot/compare_render.jl` writes `base * ".pdf"` where `base` is defined at the top
of the script; point it at `figs/fig5_fitting_wt_150mM_salt` to regenerate the
paper figure.

## Status

Not executed during the release build. The fit is a long-running optimisation
and depends on baseline parameters produced by earlier stages of the study; the
experimental data are included in `data_exp/`, the simulated banks are not.
