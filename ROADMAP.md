# Open questions and boundaries

The project studies finite-regulator arguments that might eventually
support a physical gauge theory. The following distinctions determine
which new evidence would change the conclusions.

| Question | Evidence here | Still required |
| --- | --- | --- |
| Can the proposed scalar covariance be represented by a positive heat mixture? | A full-axis obstruction, plus a separate resolvent construction | A justified connection between any replacement and the original theory |
| Does a background estimate extend to a dynamical connection? | Covariance of finite cochain operators and a narrow linear reflection test | A dynamical gauge-invariant construction and an adequate reflection-positive observable algebra |
| Is decay uniform for the chosen odd observables? | The [path estimate](notes/wilson-sewing.md) for a union of two closed rectangles | Control on the remainder of the target rectangle with spatial coupling up to 0.7 and temporal coupling up to 1.3 |
| Does the result extend to centered even observables? | The [centered path bound](notes/even-plaquette.md) covers 6s + t ≤ 1.729 within the original box, including the exterior means | The [direct audit](notes/centered-transfer-audit.md) is internal. External review and even-sector control elsewhere remain open |
| Can the spatial graph change during a path? | [Haar isometries](evidence/kelvin-and-refinement.md) preserve projections and winding observables | A specified physical joint law between unequal rows and bounds with its own normalization |
| What survives the limit? | [Unique local path limit and nonzero plaquette weight](notes/plaquette-limit.md) at fixed spacing and positive temporal coupling in the smaller region | A single momentum projection of the local insertion vanishes. A particle pole, zero-spacing construction and physical reconstruction remain open |
| Can a spatial sum retain zero momentum? | [Positive structure factor and spectral weight](notes/zero-momentum.md) with square root volume normalization and positive temporal coupling | The fluctuation space does not supply an ordinary row eigenvector or prove an isolated pole |

The [fluctuation audit](notes/fluctuation-audit.md) verifies separate
routes to the same bounds. The [upper band estimate](notes/plaquette-band.md)
adds uniform control over edge weight for positive temporal coupling
up to 1.3 and spatial coupling up to $2^{-62}$. It yields a limiting
atom for the normalized sum. The [band audit](notes/plaquette-band-audit.md)
also tracks the two symmetry components separately. The [splitting argument](notes/plane-splitting.md)
orders them for positive spatial coupling on this small interval
from period three onward. It also controls the leading amplitude
when normalized at the corresponding volume. The [connected path audit](notes/splitting-audit.md)
recovers the splitting and gives a joint small-coupling and long-time
limit. It records a corrected boundary factor in the new path sum.
External review of the analytic radius, the invariant graphs and
the recovery of physical weights is welcome.
The [momentum band](notes/momentum-band.md) extends the isolated
cluster to all momenta on this small coupling interval. The [internal audit](notes/momentum-audit.md)
bounds the projected weight error and rederives both hopping terms.
The [curvature estimate](notes/curvature.md) gives a positive
kinetic mass of this band at fixed positive couplings. The
[internal audit](notes/curvature-audit.md) compares physical grid
differences with the limiting derivative and checks the clock sums.
The [full-zone comparison](notes/global-minimum.md) locates the
unique minimum and identifies the sharp threshold on the stationary
gauge-invariant row. The [internal audit](notes/global-audit.md)
tests joint spectral support and the local threshold coefficient.
The [joint limit](notes/joint-limit.md) resolves the fixed-spacing
crossover. The [internal audit](notes/joint-audit.md) checks
the accumulated shift, a bounded physical filter and both amplitudes.
Retain the full Gaussian sum when images exceed the first correction.
The [spatial profile](notes/spatial-kernel.md) resolves the same-normal
covariance down to one lattice step. The [spatial audit](notes/spatial-audit.md)
rederives weighted summability and the shifted correction. Its
all-time strict peak bound does not give an all-time sign.
The [relative Gaussian law](notes/gaussian-window.md) takes the
thermodynamic limit first. Check its local contour, integrated
Taylor error and the critical-distance ratio separately.
The [moving saddle audit](notes/gaussian-audit.md) tests all three.
In its log correction keep the actual scaled lattice site. The
[full quartic](notes/quartic-dispersion.md) gives a strict directional
sign. The [characteristic and Haar audit](notes/quartic-audit.md)
checks the two-sided mixing term and physical grid differences.
The [two-cube calculation](notes/mixed-quartic.md) determines the
mixed monomial sign throughout the stated box. The
[audit](notes/mixed-audit.md) and its
[controls](checks/mixed_audit.py) use two momentum variables
and an alternative count of connected supports.
The local Taylor sign alone does not settle the corresponding
difference at arbitrary momenta. A [direct comparison](notes/two-axis.md)
now gives a fixed square, a test at crossings and full coverage
for a restricted shared contribution. A [second derivation](notes/two-axis-audit.md)
checks the derivative and crossing estimates. The [double seam](notes/double-seam.md)
has a strict energy saving including the triple crossing. A
[second derivation](notes/seam-audit.md) checks both disk orders
and tightens the tail. It supplies the repeated-mark exclusion
in the earlier degree-eight argument. The [extension](notes/near-seam.md)
uses the three-component comparison near this seam, including
at a triple crossing. The [second comparison](notes/near-audit.md)
verifies the phase factors, zero components and odd-period transfer
with a different matrix bound. The [thin-strip argument](notes/thin-axis.md)
gives the strict sign on each full coordinate plane off its axes.
The [second proof](notes/plane-audit.md) checks the cycle comparison,
small increments and coverage. The [full cube](notes/three-axis.md)
comparison gives the sign from zero for all three components.
The [cube audit](notes/cube-audit.md) confirms this comparison by
a second internal argument. The [third-axis comparison](notes/third-axis.md)
gives a strict saving for adding a nonzero transverse component
to an occupied plane relative to adding it from zero. The [marginal audit](notes/marginal-audit.md)
recovers and strengthens the bound internally. The [shared momentum comparison](notes/shifted-cost.md)
orders two such costs for $h\le1/4$. The [triple seam](notes/triple-rate.md) has
a positive fourth coefficient at fixed temporal coupling. The sign at
that point persists under a switch of the double seam.
The [log-rate audit](notes/triple-audit.md) independently checks
both candidate products with shared analytic estimates.
The [radius proof](notes/triple-radius.md) gives a sufficient
neighborhood for the remaining ratios. The [radius audit](notes/radius-audit.md)
checks the matrix and error bounds with a different internal
derivation. Its stronger margin needs independent review.
The [endpoint calculation](notes/q2-equality.md) identifies all
zeros of the leading coefficient. Its [audit](notes/q2-audit.md)
locates the sharp limit at the origin. The [common plane](notes/common-seam.md)
has a strictly positive fourth coefficient away from trivial zeros.
The [internal audit](notes/common-audit.md) confirms this result
including the limiting plane and degenerate edges.
The [strip estimate](notes/pi-strip.md) covers a sufficient neighborhood
for a restricted ratio of the two coupling coefficients. The [second derivation](notes/strip-audit.md)
tests this sign through collisions. The [full comparison](notes/all-common.md)
extends the sign to the whole momentum torus for $0<t\le 1.3$
and $0<s\le\min(2^{-62},10^{-10}t)$. The [cubic audit](notes/all-audit.md)
recovers the limiting infimum and describes the sequences approaching it.
The [fixed-coupling argument](notes/fixed-infimum.md) identifies
the infimum with a mixed derivative and locates each grid minimum.
The [fixed-coupling audit](notes/fixed-audit.md) recovers this
result and separates each remaining grid point quantitatively.
The [first correction](notes/first-shift.md) determines its
positive departure from the limiting value after normalization.
The [symmetric transfer audit](notes/shift-audit.md)
checks the fourth-order shared-link coefficient by a second route.
The [ray limit](notes/coupling-ray.md) identifies the dependence on
the coupling ratio. Outside the small wedge the limiting infimum
can differ from the origin value. The [internal audit](notes/ray-audit.md)
classifies its sign and the zero set. The [sharp comparison](notes/ray-optimum.md)
evaluates the infimum for all ratios between zero and one.
The [determinant audit](notes/optimum-audit.md)
checks the conclusion by a second covering proof and bounds
the excess at nonzero common angle. The [finite split](notes/switch-shift.md)
resolves the tie on its exact ray. The [disk calculation](notes/switch-audit.md)
confirms the first split internally with smaller error allowances.
The [global argument](notes/switch-global.md) selects the exact seam
at sufficiently small fixed positive coupling on the limiting ray.
The [Schur audit](notes/optimum-check.md) confirms the comparison
internally and resolves the directional slopes. The [moving switch](notes/switch-curve.md)
gives the first change in the ratio and the global thermodynamic
classification near the limiting tie. The [contact audit](notes/curve-audit.md)
checks the crossing and quantifies the corner in the optimized
value. Individual finite-grid switches and the numerical
global cutoff remain open.
An all-orders closed formula, the largest admissible
region, external review,
relativistic interpretation and continuum scaling remain open.

## How to review this work

The most useful independent checks concern the passage to Perron
endpoints, the conditional variance proof for odd periodic sizes, and
the sign argument for the winding norm. For the even plaquette, test
the time weight, the boundary cut and the period-two moment calculation. For the
spatial sum, verify both orders of conditioning in the Gaussian test,
the summable tail and the limiting inner product. A counterexample should specify
the graph, the ordered list of couplings, the observables and the
normalization. A failure of a numerical bound can be reported with the
smallest reproducing input and the exact check that fails.

The numerical checks are reproducible finite calculations. The Lean
files address selected implications under explicit assumptions.
Neither establishes the entire analytic argument or a continuum mass gap.

[Research history](HISTORY.md) · [Reproduction guide](checks/README.md)
