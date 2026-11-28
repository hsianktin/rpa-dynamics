# Code audit — readability of the release

Measured on commit `66cd6cb`. Line counts are physical lines; function counts
are `^function` matches.

## What is already fine

- **One source of rates.** `reduced_markov_base.jl` defines `R`, `ρ̃`, `r₁`,
  `r₂`, `r₋₁`, `r₋₂`; `production_reduced.jl` and `ode_reference.jl` both call
  them instead of restating the formulas. No duplicated rate algebra.
- **`Simulate` / `modulate_data` "duplicates" are overloads**, not copies: two
  arities in each case, used by different call sites.
- **Figures 2 and 3 assert input hashes** before plotting, so a stale cache
  fails loudly.

## Measured problems

| Problem | Evidence | Severity |
|---|---|---|
| Scripts are flat top-level code, not functions | `gap_accessibility_analysis_k2_scanning.jl`: 507 lines, **0 functions**; `diffusion_scanning.jl`: 348 lines, 1 function | high |
| Functions are very long | `fit.jl`: 1143 lines / 7 functions (163 average); `plot_compare_pgf.jl`: 637 / 6 (106) | high |
| Output paths are string literals scattered through the code | 60 occurrences of `figs/` or `figures/` in `.jl` files | high |
| Two output directories for the same purpose | `figs/` (new renders) and `figures/` (legacy renders, including a published figure written to `figures/conversion_accuracy_heatmap.pdf`) | high |
| File names encode research history, not the paper | `wasserstein_comparison.jl`, `regenerate_fig8a_ode.jl`, `gap_accessibility_analysis_k2_scanning.jl` | medium |
| CLI arguments are positional and unvalidated | `multisegment_gillespie.jl case L D seed outfile`; `production_reduced.jl` takes 5, 8 or 10 positional arguments | medium |
| No file states what it reads and writes | headers describe the physics but not the I/O contract | medium |
| Mixed identifier conventions | Greek (`r₁`, `ρ̃`, `ΔT`) beside ASCII (`k12`, `k_on`) in the same expression | low |
| CRLF line endings in `simu_base.jl` | shows as `\r` in git diffs | low |

## Refactor order

1. **Entry points** — one `run.sh` per figure (done), each calling exactly one
   function. No figure logic at top level.
2. **Output paths** — a single `paths.jl` with `FIG_OUT` and `PAPER_FIG`, so
   moving a directory is one edit.
3. **Flat scripts into functions** — start with
   `gap_accessibility_analysis_k2_scanning.jl`: extract `read_bank`,
   `exact_access`, `analyse`, `write_heatmaps`, `main`. Verification is an
   output diff (CSV byte equality) against a pre-refactor run, since the
   repository has no tests.
4. **Long functions** — split `fit.jl` by stage (load, residuals, optimise,
   report); each stage gets a named function with explicit arguments.
5. **Naming** — rename scripts after the figure they produce and record the
   mapping in `README.md`.

Steps 1 and 2 are mechanical and safe. Steps 3 and 4 change control flow, so
each one needs a before/after output diff.

## Changes applied

- **Layout.** Reusable code moved to `src/` (`models/`, `metrics/`, `plot/`,
  `spatial/`); every figure driver moved to `experiments/figN_*`. Root now holds
  only `Project.toml`, `Manifest.toml`, `README.md`, `AUDIT.md` and the data
  directories.
- **Paths.** `src/common.jl` defines `ROOT`, `DATA_DIR`, `SIM_DIR`, `FIG_DIR` and
  `data()`/`sim()`/`fig()`. The 60 scattered path literals became ROOT-relative;
  the duplicate `figures/` output root is gone.
- **Headers.** Every script now starts with what it computes and what it reads
  and writes.
- **Dead code.** `wasserstein_comparison.jl` (superseded by the audited
  renderers) and the stray `binding_simulation.csv` at the repo root were
  removed; generated files now land under `results/`.
- **Verification.** Figures 2, 3, 6, 7 re-rendered after the move; the Fig. 4
  pipeline re-ran into a fresh directory and its `endpoint.csv`, `dynamics.csv`,
  `timecourse.csv` and `heatmap_values.csv` are byte-identical to the
  pre-restructure run. `production_reduced.jl` self-tests pass from the new
  location.

## Still open

`experiments/fig4_accessibility/analyse.jl` (507 lines, no top-level function)
and `experiments/fig5_fitting/fit.jl` (1143 lines, 7 functions) have not been
split into functions. The method for that change is a before/after output diff,
as used above; it is not a rename-and-hope edit.

## Fixed after the independent review

`REVIEW_CLAUDE.md` reproduces and measures three defects. All three are fixed:

- **`multisegment.jl` — observations recorded after the crossing event.** The
  sampler drew a waiting time, applied the reaction, advanced the clock, and only
  then wrote the grid point, so every reading carried one future event. The
  analytic probe (`/tmp/rpa_probe/probe_a.jl`, reproduced in the review) showed a
  constant `+1/L` offset; after the fix the offset is `+0.00007` at `L=100`
  instead of `+0.01007`. The fix discards the draw when the next event lies
  beyond the target and continues from the target time, which also removes the
  stage-boundary carry-over.
- **`reduced_markov.jl:75` — the transition comment disagreed with the code.**
  The code, the ODE drift, the SDE noise and the shipped self-test all implement
  `(n1, n2) -> (n1 + 1, n2 - 1)`. Only the comment was wrong; it now says so.
- **`reduced_markov.jl` — unconditional `pop!`.** Correct on the normal
  time exit, wrong when the chain reaches an absorbing state, and fatal when the
  initial state is absorbing. The loop now refuses a reaction beyond `T` and
  appends the current state, so both failures disappear: the absorbing-state
  probe went from 1000/1000 wrong final states to 0/1000, and `T = 0` on a fresh
  history no longer raises `BoundsError`.

## Known provenance break

`production_reduced.jl` writes `sha256(reduced_markov.jl)` into each run's
identity. The shipped `results/diffusion/grid_D0p1/...` files record the hash
from commit `fb3e530`; the file has changed since. Resuming an existing stem now
fails with "source mismatch", and the fixes above change the hash again. Either
regenerate into new stems or accept the historical hash as part of the record.
