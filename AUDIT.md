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

## Changes applied in this pass

See the commit that accompanies this file; the list below is kept in sync with
it.

- Output directory unified: every render writes under `figs/`.
- `figures/` removed as a second output root.
- Per-file headers stating inputs, outputs and CLI.
- Dead/legacy scripts that nothing calls were not deleted, because the
  manuscript may still reference their outputs; they are listed in
  `README.md` instead.
