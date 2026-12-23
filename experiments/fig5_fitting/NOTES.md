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

Fitting:

    julia --project=. fit.jl --r34 --start-from <baseline.json>

Figure (the shipped fit under `results/fitting/constrained_releasedref/`):

    julia --project=. src/plot/compare_render.jl --fig5-manuscript

This writes `figs/fitting_wt_150mM_salt.pdf` and `.tex`.
The branch calls `render_r34_fitting` with `panel_width=2.4in`,
`panel_height=2.5in`, `ymax=1.45`, folds `[0,1,4,10,25]`, manuscript style.

The archived manuscript asset in the Obsidian repository is an Inkscape 1.4
export/restyle of this figure.  The regenerated PDF matches the manuscript
panel dimensions (317.5 x 167.4 pt vs 318.4 x 167.1 pt) and the same five
folds; the Inkscape layout/labels remain a manual post-processing step.

## Status

Executed 2026-12-23 from the shipped constrained fit results.  The full refit
itself remains the long-running step above; this renderer command needs only
the tracked predictions/parameters.
