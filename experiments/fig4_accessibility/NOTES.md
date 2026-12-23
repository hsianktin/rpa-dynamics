# Accessibility to DNA-binding proteins of footprints 10, 20 and 30 nt

Script: `analyse.jl`, together with the C++ spatial samplers in `src/spatial/`.

## Inputs

The sampler writes an `Int16` array with shape `(6, T+1, paths)` for a
condition, with `T = 1800`. `analyse.jl` reads these banks directly or from an
`inputs.csv` that lists their paths.

## Running

Build a spatial sampler:

```bash
g++ -O2 -march=native src/spatial/sim_access_1s.cpp -o sim_access_1s
```

Run one bank per `(k12, k21)` condition using the parameters in the technical
notes, then either pass the banks through `inputs.csv` or use the convergence
driver in `analyse.jl`.

## Data size and runtime

The nine conditions used for the full sweep total several GB and are therefore
not stored in this repository. They are regenerable with the spatial sampler.
The full sweep takes several hours on a workstation.
