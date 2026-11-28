# Fig. 2 — sample comparisons between the reduced and full models

## Unresolved: no committed script produces the vendored PDF

`figs/curve_comparison.pdf` in the research repository was vendored in commit
`f8a9cb3` ("vendor the 10 figures the manuscript includes"). Searching the
repository, no script writes that filename: the closest producer is
`plot_compare_pgf.jl`, which reads

    results/gillespie/<condition>/aggregated.csv
    results/ode_ref/<condition>.csv

and writes `<base>.pdf`, with `base` set inside the script.

Two possibilities, and they need a decision rather than a guess:

1. the figure came from an earlier version of `plot_compare_pgf.jl` whose
   `base` was `figs/curve_comparison`, in which case re-running the current
   script with that base should reproduce it;
2. the figure was assembled in a separate session with data that no longer
   exists in the repository.

Until this is settled, the figure cannot be claimed reproducible.

## What a decision requires

- the four `(k12, k21, v1, v2)` conditions shown in the manuscript panel,
- whether the comparison is full-vs-reduced or full-vs-ODE,
- the corresponding bank paths.

The manuscript caption (Fig. 2) names the conditions; matching them to
`results/gillespie/` subdirectories resolves the mapping.
