# TECT-YM

**Which estimates survive the passage from a fixed gauge background to a
dynamical Wilson path?** This project studies that question on finite
Euclidean lattices. It began with a proposed heat-kernel representation.
It now also studies how the choice of physical sector and the path
normalization affect long-time correlations.

**Research status — open.** This is a selection of original research
notes, corrections and executable checks. External mathematical review
is welcome. The continuum Yang–Mills existence and mass-gap problem
remains open here.

## Current result

On a periodic cubic spatial graph, choose each Wilson layer from either
of two ranges of spatial and temporal couplings. The graph stays fixed
within a path. The estimate is uniform over its finite size.

| Range | Spatial coupling | Temporal coupling |
| --- | --- | --- |
| K | 0 to 0.289 | 0 to 1.3 |
| G | 0 to 0.7 | 0 to 0.4 |

For bounded gauge-invariant observables odd under a closed center sheet
flip, the normalized two-end correlation is bounded by a common factor
strictly below one raised to the number of layers, times the two actual
endpoint norms. The factor is extremely close to one. The estimate
includes the straight fundamental winding and keeps the full path
denominator, even when that denominator becomes exponentially small.

- [Wilson time composition](notes/wilson-sewing.md) gives the model, precise theorem, alternating counterexample and time conversion.
- [Variance audit](notes/variance-audit.md) derives the local bounds, treats odd periodic sizes and checks the boundary normalization.
- [Reproduction guide](checks/README.md) distinguishes the exact arithmetic, finite test cases, Lean lemmas and analytic inputs.

## Explore the earlier work

| Question | Reading |
| --- | --- |
| Does positive precision imply a positive heat mixture? | [Heat kernels and the obstruction](evidence/heat-and-reflection.md) |
| What survives coarse graining? | [Blocking and conditional decay](evidence/blocking-and-decay.md) |
| How do symmetry averaging and compression differ? | [Invariant observables and transfers](evidence/symmetry-and-compression.md) |
| Which logarithm is safe to use? | [Correction to the projected trace argument](evidence/twist-correction.md) |
| Why keep the exact winding-band powers? | [Cycle overlap and band motion](evidence/winding-bands.md) |
| What does subdivision preserve? | [Kelvin directions and Haar projections](evidence/kelvin-and-refinement.md) |

The [chronology](HISTORY.md) explains how these questions arose. The
[roadmap](ROADMAP.md) separates the open mathematical problems from
the results that can already be checked here.

## Run the checks

From the repository root, a stock Python 3.12 installation is sufficient
for the two scripts.

```sh
python -B checks/historical_examples.py
python -B checks/wilson_audit.py
```

Lean verification uses an external Mathlib checkout. See the
[version and commands](checks/README.md#lean). Neither script needs
network access or private input data.

## Project relationship

TECT-YM is an independent research project. Its related public projects
are [TECT-Preview](https://github.com/TECT-OpenPhysics/TECT-Preview)
and [Yang-Mills](https://github.com/TECT-OpenPhysics/Yang-Mills).
Each has its own definitions and review process. The results here carry
no automatic implication for the status of either project.
