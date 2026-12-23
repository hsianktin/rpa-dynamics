# Exclusion and internal structure in the association/dissociation kinetics of DNA-binding proteins in the fast diffusion limit

This repository contains the Julia and C++ code accompanying the manuscript
by Xiangting Li and Tom Chou, *J. Chem. Phys.* **165**, 234108 (2026),
<https://doi.org/10.1063/5.0358810>.

The code implements a general coarse-grained stochastic framework for
multi-conformational DNA-binding proteins that nonspecifically bind to and
unbind from a one-dimensional DNA lattice, switch between binding states, and
evolve under volume exclusion in the fast-diffusion limit. RPA binding to ssDNA
is used as the quantitative reference system, while the framework applies to
other multi-state occluders such as ssDNA-binding proteins, nucleosomes, and
multisegment complexes. The microscopic lattice simulation that first described RPA
binding, unbinding, mode switching, and diffusion on long ssDNA was
introduced by [Ding et al. (2023)](https://doi.org/10.1038/s41467-023-39579-y);
its original simulation code is maintained in
[hsianktin/RPA_model](https://github.com/hsianktin/RPA_model). The present
repository develops the reduced Markov and mean-field descriptions, compares
them with the reference lattice process, and connects them to experimental
RPA coverage traces.

![Schematic of the kinetic model for multi-conformational DNA-binding proteins](./figs/schematics-1.png)

*Schematic of the kinetic model for multi-conformational DNA-binding
proteins under volume exclusion, with RPA on ssDNA as the reference
system. (a) Association ($k_a$), dissociation ($k_d$), allowed conformational
switching (green, $k_{12}$ and $k_{21}$), and excluded transitions (red);
black arrows show binding and unbinding of the protein domains. (b) A lattice
microstate with $L=10$, $N=2$, $a_1=1$, and $a_2=4$, showing protein positions
$p_j$, conformations $\sigma_j$, and inter-protein gaps $g_j$. (c) Possible
conformational transitions of a single protein without volume exclusion.*

## Mathematical model

The DNA is represented as a one-dimensional lattice of length $L$. A bound
protein $j$ has its leftmost occupied site $p_j$ and conformational state
$\sigma_j \in \{1,2\}$ with footprint $a_1 < a_2$. The hard-core exclusion
condition is $p_j + a_{\sigma_j} \le p_{j+1}$; the intervening gaps
$g_j$ define the lattice configuration. Binding occurs in the shorter
conformation at rate

$$r_{\mathrm a} = k_{\mathrm a}\sum_{i=0}^{N}(g_i+1-a_1)
H(g_i+1-a_1),$$

unbinding from that conformation at rate $r_{\mathrm d}=k_{\mathrm d}N_1$,
and conformational switching at rates $k_{12}$ and $k_{21}$. The fraction of
sites accessible to a protein of footprint $a$ is

$$A(\mathbf g\mid a)=\frac{1}{L}\sum_{i=0}^{N}(g_i+1-a)
H(g_i+1-a),$$

which accounts for volume exclusion beyond the fraction of vacant sites.
Bulk protein concentration enters through the association rate. For the RPA
case study, $a_1=20$ and $a_2=30$ nucleotides.

In the fast-diffusion regime, positional equilibration is much faster than
binding, unbinding, and switching. The gap statistics of the hard-core lattice
gas then reduce the dynamics to a Markov chain for the occupation numbers
$(N_1,N_2)$ of the two conformations. Its mean-field limit is a closed
hydrodynamic ODE system for the occupation fractions. The repository
implements and compares:

- **Full lattice process** — an agent-based continuous-time simulation tracking
  positions and conformations of individual proteins (`src/models/full_lattice.jl`).
- **Reduced Markov model** — an exact fast-diffusion reduction in $(n_1,n_2)$
  with gap-dependent rate functions (`src/models/reduced_markov.jl`,
  `src/models/production_reduced.jl`).
- **Hydrodynamic ODE reference** — the corresponding deterministic mean-field
  equations (`src/models/ode_reference.jl`).
- **Multisegment model** — a protein composed of $m$ segments, each covering
  $a$ sites, with internal state $(l,r)$ recording segments peeled from the left
  and right ends. This model describes internal structure and facilitated
  exchange (`src/models/multisegment.jl`).
- **Spatial accessibility** — C++ samplers for the accessibility of ssDNA to
  additional DNA-binding proteins of footprints 10, 20, and 30
  (`src/spatial/`).

Model predictions are compared through the time-averaged squared
Wasserstein-2 distance between occupation distributions, and the ODE model is
fitted to wild-type RPA coverage traces at 150 mM salt.

## Code structure

```text
src/
  common.jl                    ROOT-relative path helpers
  models/
    full_lattice.jl            full agent-based lattice process
    reduced_markov.jl          fast-diffusion reduced Markov chain
    production_reduced.jl      production driver with run metadata
    ode_reference.jl           hydrodynamic ODE reference
    multisegment.jl            multisegment Gillespie process
    fit_r34.jl, fit_options.jl constrained fitting and parameter handling
  metrics/wasserstein.jl       Wasserstein-2 comparison
  plot/compare_render.jl       curve and fitting renderers
  plot/diffusion_render.jl     diffusion and heatmap renderers
  spatial/                     C++ accessibility samplers
experiments/
  fig2_curve_comparison/       mean/std coverage curves and reduced-model comparison
  fig3_wasserstein_heatmap/    121-cell W2 maps and reduced-model banks
  fig4_accessibility/          spatial accessibility sweep
  fig5_fitting/                wild-type fit, ODE comparisons, MC references
  fig6_multi_histone/          multisegment and multi-histone kinetics
  fig7_facilitated_exchange/   facilitated exchange after a concentration switch
data/                          shipped lattice and reduced-model banks
data_exp/                      experimental RPA coverage traces
data_simu/                     shipped simulation inputs and cached W2 tables
sources/publications/          archived fitted parameters from the 2023 study
results/                       generated intermediate results and fitted parameters
figs/                          rendered figures
```

Each experiment directory contains its driver (`run.sh` or `generate.sh`) and
a `NOTES.md` recording the inputs, outputs, and figure-preparation steps. The
C++ sources in `src/spatial/` are built with the system C++ compiler.

## Requirements

- Julia **1.11.3** with the pinned environment in `Project.toml` and
  `Manifest.toml`.
- A C++ compiler with OpenMP support for the spatial accessibility sweep.

Install the Julia environment once from the repository root:

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

## Reproducing the results

Run commands from the repository root. The scripts create missing output
directories and write only under `results/`, `.render/`, or `figs/`.

| Task | Command | Main output |
|---|---|---|
| Curve comparison, manuscript Fig. 2 | `julia --project=. experiments/fig2_curve_comparison/wasserstein_comparison.jl` | `figs/curve_comparison.pdf` |
| W2 heatmap, manuscript Fig. 3 | same command | `figs/wasserstein_distance_heatmap.pdf` |
| Mean/std curve workflow | `bash experiments/fig2_curve_comparison/run.sh` | `figs/fig2_curve_comparison.pdf` |
| Reduced-model W2 map workflow | `bash experiments/fig3_wasserstein_heatmap/run.sh` | `figs/fig3_wasserstein_heatmap.pdf` |
| Spatial accessibility, manuscript Fig. 4 | `bash experiments/fig4_accessibility/generate.sh` | `results/fig4_accessibility/` (hours) |
| Fit and render manuscript Fig. 6 | `julia --project=. src/plot/compare_render.jl --fig5-manuscript` | `figs/fitting_wt_150mM_salt.pdf` |
| Full wild-type refit and comparisons | `bash experiments/fig5_fitting/generate.sh [seeds] [baseline.json]` | fitted parameters and MC/ODE comparisons |
| Multi-histone kinetics, manuscript Fig. 8 | `bash experiments/fig6_multi_histone/run.sh` | `figs/fig6_multi_histone.pdf` |
| Facilitated exchange, manuscript Fig. 9 | `bash experiments/fig7_facilitated_exchange/run.sh` | `figs/fig7_facilitated_exchange.pdf` |

The Fig. 2 and Fig. 3 curve/map drivers verify SHA-256 digests of their shipped
inputs before rendering. Some final manuscript panels were laid out in vector
graphics software from the script outputs; the plotted data are produced by
the commands above.

## Reproducing the archived manuscript-named files

```bash
# curve_comparison.pdf and wasserstein_distance_heatmap.pdf
julia --project=. experiments/fig2_curve_comparison/wasserstein_comparison.jl

# fitting_wt_150mM_salt.pdf
julia --project=. src/plot/compare_render.jl --fig5-manuscript

# multi_histone.pdf (0.001 grid); default writes multi_histone2.pdf
julia --project=. experiments/fig6_multi_histone/multi_histone.jl --fig6-manuscript
```

The Fig. 1 schematic is a conceptual diagram and is supplied as
`figs/schematics-1.png`.

## References

Xiangting Li and Tom Chou, “Exclusion and internal structure in the
association/dissociation kinetics of DNA-binding proteins in the fast
diffusion limit,” *The Journal of Chemical Physics* **165**, 234108 (2026).
<https://doi.org/10.1063/5.0358810>

```bibtex
@article{Li2026RPA,
  title   = {Exclusion and internal structure in the association/dissociation
             kinetics of DNA-binding proteins in the fast diffusion limit},
  author  = {Li, Xiangting and Chou, Tom},
  journal = {The Journal of Chemical Physics},
  volume  = {165},
  number  = {23},
  pages   = {234108},
  year    = {2026},
  doi     = {10.1063/5.0358810}
}
```

Jiawei Ding, Xiangting Li, Jiangchuan Shen, Yiling Zhao, Shuchen Zhong,
Luhua Lai, Hengyao Niu, and Zhi Qi, “ssDNA accessibility of Rad51 is regulated
by orchestrating multiple RPA dynamics,” *Nature Communications* **14**,
3864 (2023). <https://doi.org/10.1038/s41467-023-39579-y>

```bibtex
@article{Ding2023RPA,
  title   = {ssDNA accessibility of Rad51 is regulated by orchestrating
             multiple RPA dynamics},
  author  = {Ding, Jiawei and Li, Xiangting and Shen, Jiangchuan and Zhao, Yiling
             and Zhong, Shuchen and Lai, Luhua and Niu, Hengyao and Qi, Zhi},
  journal = {Nature Communications},
  volume  = {14},
  number  = {1},
  pages   = {3864},
  year    = {2023},
  doi     = {10.1038/s41467-023-39579-y}
}
```

The earlier paper’s simulation code is available at
[hsianktin/RPA_model](https://github.com/hsianktin/RPA_model).
