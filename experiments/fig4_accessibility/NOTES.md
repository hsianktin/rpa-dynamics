# Fig. 4 — accessibility to DNA-binding proteins of footprints 10, 20, 30

Script: `gap_accessibility_analysis_k2_scanning.jl` (copied unchanged into this
directory).

## What it consumes

Full-model accessibility banks written by `src/spatial/sim_access_1s*.cpp`:
an `Int16` array of shape `(6, T+1, paths)` with `T = 1800`, one bank per
`(k12, k21)` condition. The second invocation mode reads a `inputs.csv` that
lists the bank paths:

    julia --project=. experiments/fig4_accessibility/gap_accessibility_analysis_k2_scanning.jl \
        --convergence <outdir>

## Why the banks are not shipped

Nine conditions at `paths = 100` and `T = 1800` are several GB. Shipping them
inside the code repository would dominate its size, and they are regenerable.

## Regenerating from scratch

1. Build the spatial simulator:

       g++ -O2 -march=native src/spatial/sim_access_1s.cpp -o sim_access_1s

2. Run it once per `(k12, k21)` condition with the parameters used in the
   manuscript (see `main.tex`, Fig. 4 caption and Methods), writing one `.bin`
   per condition.
3. Collect the paths into `inputs.csv` and run the command above.

Runtime for the full sweep is on the order of hours, and the exact grid is
recorded in `results/diffusion/ACTIVE_STATUS.md` in the research repository
(11x11 grid, `L = 5000`, `dt = 1`).

## Status

Not executed during the release build: the condition banks are not in this
repository.
