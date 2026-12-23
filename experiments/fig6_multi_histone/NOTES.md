# Multi-histone ODE occupancy

Script: `experiments/fig6_multi_histone/multi_histone.jl`.

## Commands

Default output (0.01 output grid), `figs/multi_histone2.{pdf,tex}`:

```bash
julia --project=. experiments/fig6_multi_histone/multi_histone.jl
```

Manuscript-named output (0.001 output grid),
`figs/multi_histone.{pdf,tex}`:

```bash
julia --project=. experiments/fig6_multi_histone/multi_histone.jl --fig6-manuscript
```

The flag changes only the output grid and output filename; the model and
parameters are otherwise identical between the two runs.
