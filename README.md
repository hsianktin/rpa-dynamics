# RPA dynamics — code accompanying the manuscript

`src/` holds the reusable model and metric code; `experiments/figN_*/` holds one
self-contained, reproducible experiment per manuscript figure. No test suite,
no package registration.

## Layout

```
src/
  common.jl                 ROOT, DATA_DIR, SIM_DIR, FIG_DIR; include this first
  models/reduced_markov.jl  reduced-model rates and the Gillespie kernel (definitions only)
  models/full_lattice.jl    full agent-based lattice model
  models/utils.jl           shared lattice helpers
  models/multisegment.jl    multisegment Gillespie
  experiments/...           every command-line driver; src/ never writes on include
  models/production_reduced.jl  reduced-model production runs (CLI)
  models/ode_reference.jl   hydrodynamic ODE reference (CLI)
  metrics/wasserstein.jl    exact LP optimal transport
  plot/diffusion_render.jl  renders for figures 2 and 3, with hash assertions
  plot/compare_render.jl    renders for the curve comparisons
  spatial/sim_access_1s.cpp spatial accessibility sampler
experiments/
  fig2_curve_comparison/    run.sh (+ banks in data/)
  fig3_wasserstein_heatmap/ run.sh (+ cells.csv in results/)
  fig4_accessibility/       generate.sh, scan.jl, analyse.jl
  fig5_fitting/             generate.sh, fit.jl, aggregate.jl, ode_fig8a.jl
  fig6_multi_histone/       run.sh, multi_histone.jl
  fig7_facilitated_exchange/run.sh, facilitated_exchange.jl
data/       shipped inputs (banks for fig. 2, experimental traces, bank summaries)
results/    generated outputs and the audited W2 table
figs/       rendered figures
```

Every script includes `src/common.jl` and resolves paths through `ROOT`, `data()`,
`sim()` and `fig()`. Nothing depends on the directory a script happens to be
started from.

## Reproducing

    julia --project=. -e 'using Pkg; Pkg.instantiate()'
    bash experiments/fig2_curve_comparison/run.sh
    bash experiments/fig3_wasserstein_heatmap/run.sh
    bash experiments/fig4_accessibility/generate.sh       # hours: full sweep
    bash experiments/fig5_fitting/generate.sh             # satisfies the fit
    bash experiments/fig6_multi_histone/run.sh
    bash experiments/fig7_facilitated_exchange/run.sh

| Figure | Inputs | Runtime |
|---|---|---|
| 2 | two 43 MB banks, shipped gzipped | ~30 s |
| 3 | 121-cell `cells.csv`, shipped | ~20 s |
| 4 | none; compiles the sampler and sweeps a 9 x 9 (k_on, k_off) grid at D=1 | hours |
| 5 | `data_exp/`, shipped ensembles | fit: minutes; ensembles: hours |
| 6 | none (ODE) | ~30 s |
| 7 | none (ODE) | ~60 s |

Figure 2 asserts the SHA-256 of every input against its manifest, and Figure 3
pins the digest of its 121-row source table, before plotting, so a stale cache fails loudly instead of producing a plausible wrong
figure.

## What each figure computes

- **Fig. 2** — mean and standard deviation of short- and long-fraction coverage
  against the reduced Markov model and the hydrodynamic ODE, for one
  `(k12, k21)` cell at `L = 5000`, `D = 0.1`, 4000 paths.
- **Fig. 3** — time-averaged squared Wasserstein distance on a 121-cell
  `(k12, k21)` grid, full versus reduced (two panels: Markov, ODE), with the
  `c = 1` heuristic delimiter overlaid.
- **Fig. 4** — relative accessibility error of the mean-count plug-in and of the
  exact finite-sector conditional mean, for probe footprints 10, 20, 30, on a
  9 x 9 grid of binding and unbinding rates at fixed D=1, k12=1e-3, k21=1e-4.
- **Fig. 5** — constrained fit of the wild-type traces at 150 mM salt.
- **Fig. 6** — multi-histone occupancy in log and linear time.
- **Fig. 7** — facilitated exchange in two stages: 20 s of pre-treatment, then a
  200 s chase after the switch.

## Known gaps

- `src/plot/compare_render.jl` writes `figs/fig8_mc_vs_ode.pdf` and
  `figs/fig9_mc_vs_ode.pdf`. The manuscript's `figs/fitting_wt_150mM_salt.pdf` is
  not produced by any script here; it was vendored separately and its renderer
  has not been located.
- `figs/multi_histone.pdf` in the manuscript does not match the current
  `multi_histone.jl` output (different aspect ratio and different curves). The
  script was never committed, so the published parameters are unrecoverable;
  re-rendering with the current script is the reproducible option.
- The manuscript still includes `curve_comparison.pdf` and
  `wasserstein_distance_heatmap.pdf`; the audited renderers here produce
  `fig2_verified.pdf` and `conversion_accuracy_heatmap.pdf`.

## Style

Julia code writes mathematics in Unicode wherever the symbol carries meaning:

- rates `k₊`, `k₋`, `kₐ`; total propensity `Λ`; uniform draw `ξ`;
  occupancies `θ`, `ρ`, `η`; vacancy fraction `φ`; weights `μ`, `ν`.
- `≈`, `≪`, `≫`, `∈`, `≤`, `≥`, `→` in comments and docstrings.
- Plumbing stays ASCII: `nbind`, `total_rate`, `seed`, `outdir`, file names.
- CSV column headers stay ASCII (`theta1`, `theta2`); they are interfaces, not
  mathematics.

## Symbols

One physical quantity, one spelling. The four rate constants are named by what
they do, not by their position in a list:

| symbol | meaning | units |
|---|---|---|
| `kₐ` | association of a free rod into an open run | 1/(s·site) |
| `k_d` | dissociation of a bound rod | 1/s |
| `k₁₂` | short → long (a second segment wraps on) | 1/s |
| `k₂₁` | long → short (a segment peels off) | 1/s |
| `D` | diffusion rate per open edge | 1/s |

Occupancies and counts:

| symbol | meaning |
|---|---|
| `a₁`, `a₂` | footprints, 20 and 30 nt |
| `a` | footprint of a particle (lattice models) |
| `ℓ₁`, `ℓ₂` | segment lengths of a two-segment particle |
| `l`, `r` | gaps to the left and right of a bound particle |
| `n₁`, `n₂` | numbers of short and long rods |
| `L` | lattice capacity in sites |
| `Λ` | total propensity |
| `ξ` | the single uniform draw per event |
| `ρ̃` | bound-site fraction in the reduced model |
| `η` | vacancy fraction in the hydrodynamic ODE |

Command-line flags and CSV headers keep their original ASCII spelling
(`k_on`, `k_off`, `k12`, `k21`, `theta1`); they are interfaces, not mathematics.

## Code notes

- Three defects were fixed on 2026-11-29: the sampler recorded observations one
  event late (`multisegment.jl`), the transition comment contradicted the code
  (`reduced_markov.jl:75`), and the history was popped unconditionally on
  absorbing exit (`reduced_markov.jl`). The Monte Carlo banks in
  `results/gillespie/` were regenerated from the corrected sampler.
- The ODE reference is the `L -> inf` equilibrium, not a short-time mean. At
  `a=6` and coverage near 0.9 the lattice relaxes slowly because free sites
  fragment into gaps shorter than the footprint; the sampler reaches the ODE
  value by `t=20000` while the mean-field curve is there by `t=50`. The
  sampler was checked three ways (exact enumeration, a per-event invariant
  check, and the closed-form `z^n` stationary law) and is correct.
- `compute_derivative!`, `two_type_ode!` and `TwoTypeParams` are defined in both
  `src/models/ode_reference.jl` and the Fig.7 script; the function bodies are
  identical. Consolidation is possible now that `ode_reference.jl` has no
  include-time side effects, but it needs a Fig.7 re-render to verify.
- Twelve `src/` functions have no caller. `render_response_fig3` is probably the
  missing Fig.3 renderer rather than dead code; the rest need a check against
  the archived figure list before removal.
- `results/diffusion` records `sha256` of `reduced_markov.jl` from commit
  `fb3e530`; the file has changed since, so that provenance link is broken.
  The Fig.3 table is now pinned separately by `cells.sha256`.
