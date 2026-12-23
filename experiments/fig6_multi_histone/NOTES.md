# Fig. 6 — multi-histone ODE occupancy

## Commands

Current (0.01 output grid; writes `figs/multi_histone2.{pdf,tex}`):

    julia --project=. experiments/fig6_multi_histone/multi_histone.jl

Archived manuscript name (0.001 grid; writes `figs/multi_histone.{pdf,tex}`):

    julia --project=. experiments/fig6_multi_histone/multi_histone.jl --fig6-manuscript

## Recovered history

The 2025-08-01 snapshot contains
`rpa-models-organized/code/multi_histone.jl`.  The only differences from
`experiments/fig6_multi_histone/multi_histone.jl` before adding the flag were
the output grid (`dt=0.001` vs `0.01`) and output base
(`figs/multi_histone` vs `figs/multi_histone2`).  Those two knobs are now the
`--fig6-manuscript` flag; the model equations and plotting data are unchanged.

## What the archived `multi_histone.pdf` actually is

The Obsidian file `figs/multi_histone.pdf` (2026-08-27, cairo 1.16,
176,373 bytes, 337.9 x 165.8 pt) is **not** the output of this script:
its right panel is a logarithmic decay spanning `10^0` to `10^-9`, while this
script (and the archived `figs/multi_histone.tex`, 12.1 MB, mtime 2025-07-05)
draws two linear coverage panels with `ymax=1.1`, `ymin=-0.1` and labels
multimeric/monomeric/monomer.  No `.jl` under any btrfs snapshot contains the
different labels/layout of that PDF.  It is an orphaned draft asset; its
producer/parameters were never committed and are not recoverable from the
available snapshots.  Do not treat it as a reproduction target — the current
script's canonical output is `multi_histone2.pdf`; `--fig6-manuscript`
reproduces the script-era `multi_histone.{pdf,tex}` (LuaTeX, 312.0 x 165.1 pt,
dt=0.001), not the later cairo draft.

## Verification

Executed 2026-12-23 against snapshot-equivalent dt=0.001:
`--fig6-manuscript` writes `figs/multi_histone.pdf` and `.tex` (page
312.0 x 165.1 pt).  This closes the script-provenance gap and records the
vendored cairo PDF as unrecoverable rather than silently substituting it.
