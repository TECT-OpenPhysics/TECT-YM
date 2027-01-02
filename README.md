# TECT-YM

**Which estimates survive the passage from a fixed gauge background to a
dynamical Wilson path?** This project studies that question on finite
Euclidean lattices, in a thermodynamic limit and in continuous time
at fixed spatial spacing. It began with a proposed heat-kernel representation.
It now also studies how the choice of physical sector and the path
normalization affect long-time correlations.

**Research status — open.** This is a selection of original research
notes, corrections and executable checks. External mathematical review
is welcome. The continuum Yang–Mills existence and mass-gap problem
remains open here.

## Research scope and boundaries

**TECT-YM has two distinct parts.** (A) Wilson-lattice theorems at fixed spatial spacing, including infinite spatial volume where specified: correlations, spectral bands and finite-size crossover. These use the Wilson model as an input. (B) The bridge from TECT variables to Wilson observables, measure and dynamics. That correspondence remains open; results in (A) do not prove (B) or a continuum mass gap.

Related programmes: [TECT](https://github.com/TECT-OpenPhysics/TECT-Preview) (microscopic TECT derivations); [Yang–Mills](https://github.com/TECT-OpenPhysics/Yang-Mills) (independent continuum Yang–Mills); [TECT Evidence](https://github.com/TECT-OpenPhysics/TECT-Evidence) (reproduction and observational discrimination).

Keep the source theorem in its owning project. When reusing a result, cite the exact revision and state the conditions under which it applies. A cross-project link is not a proof of transfer.

## Current results

**[Kelvin local returns](notes/kelvin-return.md) · 2 January 2027.**
One square half-trace and its center-insensitive size have the
same spectral threshold on the small positive coupling rectangle
after continuous time at fixed spacing. The leading cross term
is negative. The formula retains the true finite-volume gap at
arbitrary time to volume ratios. The [checks](checks/kelvin_return.py)
include two calculations of the signed amplitude.

**[Two observations on the native grid](notes/native-cells.md) · 2 January 2027.**
A regular joint-level law with the stated root and bandwidth
assumptions has uniformly regular samples on every fixed patch.
Two readings of the same loop size at decreasing lags distinguish
the prescribed polar law from stationary Euclidean Wilson, also
in the specified limits. See the [checks](checks/native_cells.py).
The conclusion depends on that law and observation rule. Typical
cell formation, microscopic gauge dynamics and a spatial continuum
limit remain open.

**[The sharp Kelvin momentum bound](notes/kelvin-symbol.md) · 2 January 2027.**
For fixed spatial spacing after continuous time, the farthest
corners maximize the lowest energy and minimize its rise per
squared momentum. The proof uses the actual six square states,
a small explicit coupling rectangle and the allowed grid of
each period. The [checks](checks/kelvin_symbol.py) include an
independent spectral moment calculation.

**[One loop at fixed spatial resolution](notes/fixed-cells.md) · 2 January 2027.**
For a specified class of stationary fields the local limits have
absolutely continuous paths. Where the polar loop reading is regular
with positive probability, its law in time differs from the Wilson
Euclidean law on one labeled square. See the [checks](checks/fixed_cells.py).
A specified spacing can still require a separate regularity test.
Neither result derives microscopic gauge dynamics or removes the
spatial regulator.

**[How the first Kelvin Wilson band moves](notes/kelvin-motion.md) · 2 January 2027.**
At fixed spatial spacing after continuous time, six low states per
conventional momentum share a quadratic shift. Two insertions each
of square and hexagon interactions first move an excitation between
squares. For sufficiently small positive couplings the minimum is
unique at zero momentum and the kinetic curvature is positive.
Either zero coupling gives a flat band in this regime. The
[finite checks](checks/kelvin_motion.py) complement the analytic
argument. A spatial continuum limit remains open.

**[Peak locations and neighboring loops](notes/peak-law.md) · 2 January 2027.**
A regular joint volume gives zero probability to prescribed exact
peak patterns under the stated rank assumptions. A separate array
test distinguishes all fields with a fixed intensity floor and a
uniform second-order Sobolev bound from unflowed Wilson rows in
the specified refinement regimes. The [checks](checks/peak_law.py)
include near-zero fields and temporal conditioning. Deriving cells,
a preferred prior or microscopic gauge dynamics remains open.

**[Time prediction and a three-loop test](notes/face-time.md) · 2 January 2027.**
For one local fourth-order law, the same fields on all faces
can give different cubic terms. No fixed finite list of initial
face derivatives suffices over the smooth families considered.
On a separate spatial patch a signed reading of three loops
distinguishes a controlled class of mixtures from finite Wilson
laws with bounded incident couplings. Arbitrary samples admit both
signs. The [program](checks/face_time.py) checks the coefficients,
orientation and bounds. No microscopic ensemble is assumed to
satisfy the required chart estimates.

**[Which boundary data determine a loop response?](notes/boundary-data.md) · 1 January 2027.**
For a local fourth-order law at the specified real initial rays,
continuous edge values and first derivatives can miss a measurable
coefficient. Including second derivatives along all four edges
recovers it. A finite Fourier projection can distinguish even
identical face values. The [checks](checks/boundary_data.py)
include polynomial ranks and independent projection calculations.
This concerns an initial response under an assigned transport rule.
No autonomous time evolution of the measured data is inferred.

**[When two loops cease to commute](notes/loop-onset.md) · 1 January 2027.**
On a Kelvin square and hexagon a specified transverse velocity
can make the order of the paths matter at short times. The
[checks](checks/loop_onset.py) compare signed directions and
verify the initial coefficient. A translated square gives
a separate probability test on an interacting Wilson row.
The ray dynamics and polar rule are inputs. There is no inferred
microscopic law or identification of physical clocks.

**[Equal densities and transport](notes/near-plane.md) · 1 January 2027.**
For fields even under three coordinate reflections the Kelvin edge
profiles reduce to a cycle. With fewer mirrors two explicit fields
give identical pointwise density and different square and hexagon
commutators under the same polar rule. The [checks](checks/near_plane.py)
also test a proposed geometric length and the limits of point sampling.
The transport is supplied. Neither a preferred microscopic rule nor a
physical measure follows from these examples.

**[Cell symmetry and gauge probes](notes/quotient-loops.md) · 1 January 2027.**
Identifying shared vertices and edges changes which internal
symmetries can commute with spatial rotations. The note specifies
the linear spaces excluded, gives two charge assignments with the
same anomaly cancellations and central kernel, and proves a joint
test for weak and color holonomies of compact quotient Wilson laws.
The [standalone checks](checks/quotient_loops.py) cover the finite
representation and trace arithmetic. A microscopic origin of
the gauge group, chiral dynamics and a continuum limit remain open.
The pure SU(2) spectral estimates below do not transfer automatically.

**[First physical band and temporal audit](notes/kelvin-audit.md) · 1 January 2027.**
In the time scaling below the centered discrete rate is at least
$1/(6\tau)$. After continuous time at fixed spatial spacing, the Kelvin
gap differs from $6/\tau$ by a relative amount at most
$(23/4500)(100\tau D)^2$. The whole first band is separated from the
higher spectrum, with six states per conventional momentum in finite
volume. The note proves gap convergence for Kelvin and cubic tori,
including the short winding exceptions. The [finite checks](checks/kelvin_audit.py)
cover arithmetic and small graphs. The analysis awaits external
review. No continuum claim or location of the minimum follows.

**[A uniform gap in physical time](notes/kelvin-transfer.md) · 1 January 2027.**
The actual Kelvin spatial graph and the cubic control each admit a
fixed-step contraction test. For $t=\tau/a$, $s_d=a g_d$ and
$0<a\le\tau$, set $D=3g_4+10g_6$ on Kelvin or $12g_4$ on cubes.
If $\tau D\le1/100$, the energy above the vacuum is bounded below
by $1/(7\tau)$ in the full stationary physical row, including the
joint time-refinement and thermodynamic limit constructed in the note.
Here $a$ is the time step and $\tau$ a fixed time. The spatial lattice
stays fixed. The [finite checks](checks/kelvin_transfer.py) support
selected calculations. The operator and limit arguments are analytic
and await independent review. This result assumes Wilson dynamics.
It establishes neither a microscopic origin nor a four-dimensional
continuum mass gap.

**[Two adjacent faces and their perimeter](notes/wilson-three-loops.md) · 1 January 2027.**
Three simple loops distinguish SU(2) Wilson transport from any law of
multiplicative phase links at a fixed finite incident coupling bound.
The result includes quantitative error bounds, a test for separate
marginals at small coupling, [exact finite checks](checks/wilson_three_loops.py)
and the scope of prior trace identities. The three observables must
refer to the same system. No microscopic origin, physical calibration
or continuum gap follows.

**[One-face moment test](notes/wilson-moments.md) · 1 January 2027.**
A finite polynomial of a single face has opposite expectation bounds
in stationary SU(2) Wilson and the specified class of Abelian phase laws.
The test works on Kelvin and cubic spatial lattices at fixed finite
couplings, before any comparison of time units. The [exact checks](checks/wilson_moments.py)
cover Haar coefficients, variance bounds and cyclic sums. The general
estimates require analytic review. The comparison uses the original
observable and nonnegative phase couplings. It does not exclude
different measures or establish a microscopic or continuum theory.

**[Kelvin and cubic spatial cells](notes/kelvin-cells.md) · 1 January 2027.**
Use the actual edges of a periodic tiling by truncated octahedra.
The [program](checks/kelvin_cells.py) constructs both graphs, checks the
wrapping and time strips, and tests two Haar averages. The note proves
lower bounds for a change in a loop over one step and a commutator
observable at any fixed finite nonnegative spatial and positive temporal
couplings. It also computes square and hexagon correlations at zero
spatial coupling. The cell shape, SU(2) links and weights are inputs.
No microscopic derivation, calibration of physical units across graphs
or transfer of a cubic spectral gap is implied.

**[A finite correlation test](notes/finite-response.md) · 1 January 2027.**
On the original cubic grid the three plaquette polarizations at 14 and
15 stationary steps locate a specified mixed energy equality to controlled
accuracy, conditional on the stated small-coupling analytic bounds.
One momentum radius alone can produce an apparent shift of the wrong
sign. The [exact checks](checks/finite_response.py) and
[nine scalar lemmas](checks/PlaquetteFiniteResponse.lean) do not evaluate
an interacting ensemble. Both notes document the relevant prior work,
what was checked and what remains open.

**[Normalization and a correction](notes/normalization.md) · 1 January 2027.**
The optimizer switch survives removal of the common momentum weight.
Changing how the two transverse increments are measured can move the
switch, reverse its first correction or remove it from the tested window.
The actual energy stays fixed. The [limiting proof](notes/ray-optimum.md)
and [audit](notes/optimum-audit.md) now use the correct exceptional-edge
bound. The [rational program](checks/normalization.py) and
[scalar Lean checks](checks/PlaquetteNormalization.lean) leave the
analytic Wilson inputs subject to independent review.

**[Interim review and earlier work](notes/wilson-reuse.md) · 1 January 2027.**
The review maps the fixed-background tests, sector correction,
fixed-spacing bounds and momentum results to their evidence.
The [exact check](checks/wilson_reuse.py) recovers four published
isotropic dispersion coefficients and tests the binary flux projection.
The agreement leaves the two-coupling remainder and full-space spectral
hypotheses to separate verification. Abstracts supply no theorem here.

### Odd observables

For the four-dimensional Euclidean SU(2) Wilson model on a finite
periodic cubic spatial graph, choose each layer and each Perron endpoint
from either range of spatial and temporal couplings. The graph stays
fixed within each path. The estimate is uniform over finite sizes.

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

### Centered observables including even plaquettes

On the smaller region **6s + t ≤ 1.729** inside K, the
[centered path estimate](notes/even-plaquette.md) controls both
parities for arbitrary ordered layers and Perron endpoints in that
region. It bounds the covariance of exterior conditional means for
an even plaquette. A period-two example shows why that term matters.

For a fixed kernel with matching endpoints and spatial period at
least two, the normalized transfer on the orthogonal complement of
its Perron function has norm at most **15/16**. Paths with changing
couplings have a separate bound. The
[direct transfer audit](notes/centered-transfer-audit.md) recovers
the stationary result from one observed step and gives the changing
path a bound of **(31/16)(15/16)ⁿ** after n steps, with a sharper
fraction for short paths. Period one has its own estimate. The arguments are analytic and await independent
mathematical review.

### The local plaquette in infinite spatial volume

At fixed spacing and fixed couplings in the smaller region above,
the stationary path has a unique local infinite-volume limit.
The [plaquette limit](notes/plaquette-limit.md) keeps the centered
**15/16** bound. For positive temporal coupling the connected
plaquette correlation is strictly positive at every finite time
separation and decays exponentially. At zero temporal coupling
the variance stays positive and the time signal vanishes.

The lower bound concerns total weight in an excited spectral interval.
For a single specified momentum, the squared projection of the local
insertion instead tends to zero. No isolated particle state, continuum
limit or microscopic TECT correspondence follows.

### A zero-momentum fluctuation

The [zero-momentum construction](notes/zero-momentum.md) sums the
centered plaquettes in one spatial plane orientation over the whole
row and divides by the square root of the number of sites. In the
same stationary region the spatial covariance is absolutely summable.
The structure factor has a positive lower bound uniform in volume.
For positive temporal coupling a Gaussian representation of one
original step gives positive spectral weight and exponential decay
with the **15/16** bound. The limiting vector lives in the space
defined by summed covariances. The ordinary row vectors converge
weakly to zero. At zero temporal coupling only static weight survives.

The [adversarial audit](notes/fluctuation-audit.md) recovers these
claims by separate internal arguments. Transport bounds the absolute
tail, three colors improve the static floor and a Poisson representation
checks the Gaussian one-step calculation. Fixed-delay convergence alone
cannot justify interchanging the spatial limit and the long-time limit.
The audit retains the earlier sphere bounds, stationary contraction
and local thermodynamic limit as inputs. External review remains open.

### Isolation near product Haar

At fixed $0<t\le1.3$ and $0\le s\le2^{-62}$, the
[upper band argument](notes/plaquette-band.md) gives a volume-uniform
separation in the gauge-invariant, center-even zero-momentum sector.
The full band has squared weight at least $1/8$ for one normalized
plane sum. Period two has additional winding pairs. From period
three onward both symmetry components retain weight, giving at least
$1/24$ at the upper edge. The spatial and long-time limits of the
exponential rate agree. This small sufficient interval is only part
of the contraction region. The result concerns the cyclic fluctuation
measure at fixed spacing. A particle interpretation and
extension to the larger region remain open.

The [band audit](notes/plaquette-band-audit.md) gives a second internal
derivation using invariant graphs and the first two physical moments.
On the same interval it improves the squared weight on the band to
at least $32767/131072$. For one plane orientation and periods at
least three the upper edge carries at least $2/25$. The locations
and weights of both symmetry components converge separately.
If their locations merge, dividing out the leading exponential need
not preserve the order of limits for the remaining amplitude.

### Which mode sets the long-time amplitude?

For $0<s\le2^{-62}$ and $0<t\le1.3$, the [splitting result](notes/plane-splitting.md)
puts the symmetric line below the doublet in energy at zero momentum.
It applies from period three onward in the same physical sector and
in the fluctuation limit. A shared link gives the first nonzero term
at order two. A cube term controls the sign near zero temporal coupling.
The separation is uniform in volume at fixed couplings.

For one plane orientation, divide the correlation at each volume by
its own leading transfer eigenvalue raised to the number of time steps.
The spatial and long-time limits of this amplitude agree. Sending the
spatial coupling to zero before or after long time gives different
answers, $1/4$ and $1/12$ respectively. The auxiliary temporal
endpoint supplies no propagating mode at $t=0$.

The [connected path audit](notes/splitting-audit.md) recovers the
same quadratic coefficient from the time dependence of a mixed
covariance. It bounds the relative error in the normalized
splitting by $2^{-18}$. For fixed positive $t$, as $s$ decreases
to zero with $ns^2$ approaching a finite value $u$, the amplitude
above tends to $1/12+e^{-C_2(t)u}/6$. The original duration is $na$.
This is an internal calculation using the prior band results.

### Does the energy depend on momentum?

For $N\ge3$, $0<t\le1.3$ and $0\le s\le2^{-62}$, the
[Fourier band argument](notes/momentum-band.md) gives three modes
at each spatial momentum in the gauge-invariant, center-even sector.
The separation from the lower transfer spectrum and the positive
matrix weight of the three plane sources are uniform in volume.
The ordered limiting energies are continuous. A single polarization
can miss a mode. At crossings use the full coincident subspace.

For $s>0$ the lowest band energy is simple and real analytic near
zero momentum. It increases between zero and one specified point
on the body diagonal, where the other two energies coincide.
This proves nonconstant dispersion in the fixed-spacing fluctuation
space. The [internal adversarial audit](notes/momentum-audit.md) recovers
the same ordering by a one-sided calculation. It bounds the physical
weight error $\|W_N(p)-I/4\|_2$ by $2^{55}s^2$ and sharpens the
two-point energy comparison. External review remains open.

### What does the curvature measure?

At the same fixed spacing and **positive** couplings in this small
box, the [kinetic mass argument](notes/curvature.md) gives a strict
local minimum of the lowest plaquette energy at zero momentum.
Its lattice-momentum Hessian is $\kappa I$ with
$F/(7a)<\kappa<F/(4a)$, where $a$ is the time step and
$F=C_2(t)s^2+3s^4/64$. For spatial spacing $\ell$ and $\hbar=1$
the kinetic mass $1/(\ell^2\kappa)$ is positive and finite.
The proof bounds the spatial second moment before differentiating.
Actual grid differences converge to the same curvature.
The [curvature audit](notes/curvature-audit.md) compares the analytic
derivative with actual energy differences using a separate bound
on the finite-size error. It derives the two cube contributions
from a stationary correlation including insertions outside the two
observation times. Both arguments are internal. External review
is open. These results give no
finite mass at $s=0$, relativistic particle or continuum conclusion.

### Where is the lowest excitation?

For the same fixed-spacing box, the [global comparison](notes/global-minimum.md)
gives $E_1(p)-E_1(0)\ge F d(p)^2/(64a)$ with $d$ the distance to
$2\pi\mathbb Z^3$. Zero is the unique minimizing character. The
argument allows a crossing on the boundary as the coupling varies.
The excitation threshold of the gauge-invariant stationary row is
$\Delta=E_1(0)$. In infinite volume a local plaquette has a leading
connected correlation proportional to $\tau^{-3/2}e^{-\Delta\tau}$
at large physical delay. The ordinary row has no eigenvector at
that threshold. This internal result awaits independent review.
It gives no continuum mass-gap theorem or microscopic TECT derivation.

The [global audit](notes/global-audit.md) improves the lower bound
to $F d(p)^2/(46a)$ by a quadratic form estimate. It recovers the
coefficient of the local correlation from the integrated energy
window and gives an error one inverse power of physical time
smaller. It shares the earlier analytic inputs. Independent
external review remains open.

### How does finite size change the decay?

At the same fixed positive couplings the [joint limit](notes/joint-limit.md)
connects the finite zero line to the infinite-volume local signal.
For $u=\kappa n a/N^2$, the profile is the three-dimensional Gaussian
sum $\sum_{j\in\mathbb Z^3}\exp(-2\pi^2u|j|^2)$. It multiplies
the zero-character weight divided by the volume and the finite-gap
exponential. The true infinite gap can replace the finite gap on
times of order $N^2$ by an explicit accumulated error estimate.
The first correction is expressed in limiting derivatives. Their
full numerical values are not evaluated. The analytic inputs and
the new summation argument await independent mathematical review.

The [joint audit](notes/joint-audit.md) obtains the same three
regimes from a bounded polynomial in the physical rate and checks
the Gaussian coefficient with the periodic heat equation. It
sharpens the gap shift on the actual momentum grid and shows why
integer time rounding can change the first correction at a fixed
limiting argument. Independent external review remains open.

The [spatial result](notes/spatial-kernel.md) keeps the relative
phase of two faces of the same normal. For n/N^2 in any compact
positive interval it gives a periodic heat kernel and first correction
with absolute errors uniform over the torus. A weighted sum resolves
even the difference at the next site. Eventual positivity at every
offset has no practical onset estimate. This is a fixed-spacing
Euclidean correlation law. External mathematical review remains open.

The [spatial audit](notes/spatial-audit.md) checks the shifted
Gaussian correction and the contrast from physical Fourier modes.
Two signed local insertions give a strict absolute maximum at zero
separation for every integer delay, with a volume-independent bound
at fixed time. The all-site positive sign still uses the large-volume
window above. This is internal mathematical work with shared inputs.

The [infinite-volume Gaussian law](notes/gaussian-window.md)
controls the **relative** error for the same-normal covariance through
any fixed multiple of $\sqrt{\kappa\tau\log n}$. The thermodynamic
limit comes first at the same fixed positive spacings and couplings.
A higher-order expansion and a local contour shift agree on the
first correction. The latter gives relative convergence even at
$o(n^{3/4})$ distances. At order $n^{3/4}$ the limiting ratio
depends on a quartic energy coefficient evaluated below. The two proofs share earlier spectral inputs and await review.

The [moving saddle audit](notes/gaussian-audit.md) derives the same
polynomial from the physical weight, the determinant of the tilted
Hessian and the exact rate. For bounded $z=x/(\sqrt{a\kappa}n^{3/4})$
it gives the first correction of order $n^{-1/2}$ to the log ratio
and an $O(n^{-1})$ remainder at the actual site. A separate formula
at sufficiently small fixed $|x|/n$ uses the full rate function.
This internal audit shares the stationary and spectral inputs.
The synthetic lattice examples test conventions and coefficients.

The [full quartic dispersion](notes/quartic-dispersion.md) includes
the feedback from both states of the doublet. In the same fixed
small-coupling regime the dimensionless quartic is strictly negative
on the unit sphere, most negative on axes and least negative on body
diagonals. At any nonzero scaled displacement of order $n^{3/4}$ the
limiting ratio exceeds one. Pure Gaussian relative accuracy is uniform
on balls exactly for radii $o(n^{3/4})$. The argument uses the
previous analytic coefficient and spectral estimates. That calculation left
the mixed monomial sign unresolved on part of the box.
The result does not remove the regulator.

The [characteristic and Haar audit](notes/quartic-audit.md) recovers
the quartic from a physical determinant and four allowed momenta.
In the notation of that note it gives $-F/140<E_4(v)<-F/440$
for unit directions and a diagonal minus axial contrast above $F/460$.
The divided degree-six cube correction gives a sufficient test for
a negative mixed coefficient at $H\ge10^{-26}$. The test alone
is inconclusive at smaller fractions. The audit reuses the stationary, band and analytic
estimates. Independent external review is pending.

The [two-cube surface calculation](notes/mixed-quartic.md) extends
the strict negative sign of each mixed coefficient $p_i^2p_j^2$
to the entire same box of positive couplings. The degree-eight
surface contributes twice the leading logarithmic correction
at the divided endpoint. The note uses a separate connected
count for the next order and explicit positive-time errors.
It retains the earlier analytic inputs and the fixed regulator.
External review of the sign estimate remains open.

The [mixed sign audit](notes/mixed-audit.md) gives a second
derivation with [finite controls](checks/mixed_audit.py). For the two axes together the doublet
feedback is $-2RL/(9\gamma)$, with the actual zero-momentum split
$\gamma$ and separate quadratic row and column contrasts $R,L$.
The surface and logarithm leave one positive unit of $s^8/65536$
in the negative of the mixed coefficient at leading order as the
shared contribution vanishes. The internal audit retains the
stated sign. The [reproduction guide](checks/README.md) describes
the tests and shared hypotheses. The local four-value comparison
in Section 7 is extended below. The analytic inputs and the
limit argument still require independent review.

For [two perpendicular momenta](notes/two-axis.md), the cost
of both nonzero components is strictly smaller than the sum
of their separate costs for principal angles up to $\pi/2$ in
each direction. This includes the first grid step at every
$N\ge5$ in the same fixed-spacing box. The note also gives a
test valid at crossings and a sufficient condition on the
couplings for the full plane. The [earlier crossing argument](notes/global-audit.md)
gives a physical triple coincidence for some coupling on the
double seam. Its location need not equal the reference threshold.
The sign is still open in parts of the plane. These are comparisons
of one excitation. No two-particle binding or continuum conclusion
follows. The analysis assumes the prior spectral graph and
localization bounds.

The [second two-axis calculation](notes/two-axis-audit.md) retains
those bounds. At fixed couplings in the stated box, its stronger
test covers all pairs with both components nonzero for periods
from 5 through 33000 except the double seam. The seam is absent
for odd periods. The note distinguishes the possible location
of a triple crossing from the sign of the energy difference.
The [finite checks](checks/two_axis_audit.py) cover phases,
determinants and constants.

The [double seam](notes/double-seam.md) now gives
$2E(\pi,0)-E(0,0)-E(\pi,\pi)>14(s/4)^8/a$ for even periods
from six and in the limiting symbol, with the third component
zero. This includes any actual triple crossing. Combined with
the preceding audit, the strict comparison holds on all physical
pairs with both components nonzero for periods 5 through 33000.
This left some off-seam regions at larger periods open. The
[finite controls](checks/double_seam.py) test path counts and
rational estimates. The harmonic elimination, localization,
analytic bounds and infinite-volume passage require mathematical
review. External review remains open.

The [seam audit](notes/seam-audit.md) closes a gap in the
degree-eight classification in Section 4 of the preceding proof.
Two copies of one observed square in each row cannot contribute
to the degree-eight projection. The original bounds survive.
The [new controls](checks/seam_audit.py) include periodic geometry
at sizes 6, 8 and 10, quaternion moments and rational estimates.
This is a second internal derivation using shared analytic inputs.

The [neighborhood proof](notes/near-seam.md) extends the sign to
physical angles on periodic cubes of side $N\ge5$ and to the
thermodynamic symbol for $0<s\le2^{-62}$ and $0<t\le1.3$.
With $X=\sin^2(x/2)$ and $Y=\sin^2(y/2)$, the saving
$a(E(x,0)+E(0,y)-E(0,0)-E(x,y))$ exceeds $8(s/4)^8$
for $2-X-Y\le10^{-4}$ and $2(s/4)^8$ for $XY\ge1/4$.
At a triple crossing there is a further bound linear in the
distance from the seam. The comparison keeps all three rates
and uses the physical Perron normalization. The [finite tests](checks/near_seam.py)
check phase residues and scalar inequalities.

A [second internal derivation](notes/near-audit.md) uses symmetric
bounds and compressed determinants. Writing $R=2-X-Y$ and
$w=(s/4)^8$, the dimensionless saving exceeds $15w+0.22\alpha R$
for $R\le10^{-4}$ and $3.9w+0.058\alpha R$ for $XY\ge1/4$.
At an actual triple seam at the same parameters and volume it
exceeds $78w+3.6L\sqrt R$ in the inner region. The [audit tests](checks/near_audit.py)
include two deliberately defective comparisons. This is a fixed-spacing
single-excitation result with shared analytic inputs. External review remains open.

The [thin-strip result](notes/thin-axis.md) fills the remaining
regions for $N\ge5$ and the limiting symbol with $0<s\le2^{-62}$
and $0<t\le1.3$ at fixed positive spacings. For principal angles
$x,y$ in any two coordinate directions with third component zero,
$X=\sin^2(x/2)$, $Y=\sin^2(y/2)$, $w=(s/4)^8$, and the shared-link
coefficient $\alpha$ of the note,
$$
 a(E(x,0)+E(0,y)-E(0,0)-E(x,y))>XY(15w+\alpha(2-X-Y)/5)
 \qquad(XY>0).
$$
Equality to zero holds exactly on the axes. The proof uses a
directed-cycle identity to compare the actual axial and joint
rates with an error proportional to the small squared half-angle
sine. The [rational controls](checks/thin_axis.py) check phases
and margins. The comparison starts at zero momentum and concerns
a single excitation.

The [plane audit](notes/plane-audit.md) recovers the strict sign
and the two axial zero sets by one fixed diagonal similarity and
separate log increments. In the same box it improves the bound
to $XY(15w+0.22\alpha(2-X-Y))$ for $XY>0$. The [new controls](checks/plane_audit.py)
include a repeated maximum, asymmetric entries and boundary cases.
This is a second internal derivation with shared analytic inputs.
External mathematical review remains open.

The [three-axis comparison](notes/three-axis.md) extends the sign
to the entire momentum cube at the same fixed spacings and positive
couplings. Let $X_i=\sin^2(p_i/2)$ and $P=\sum_{i<j}X_iX_j$.
At physical grid angles for $N\ge5$ and in the limiting symbol,
the sum of the three energy increases along individual axes exceeds
the joint increase by more than $4(s/4)^8P/a$ when $P>0$.
Equality holds precisely on the axes. All increases start at zero
momentum. The [finite checks](checks/three_axis.py) cover selected
constants, phases and degeneracies. The proof relies on the earlier
physical spectral and Fourier estimates.

The [cube audit](notes/cube-audit.md) confirms the sign by a
second internal derivation and improves the lower bound to
$(15wP+0.20\alpha Q)/a$ for $P>0$, with $w=(s/4)^8$,
$Q=\sum_{i<j}X_iX_j(2-X_i-X_j)$ and the same shared-link
coefficient $\alpha$. This proof checks both corners without
dividing by a small band splitting. The [finite controls](checks/cube_audit.py)
include integer spectral enclosures and tests of missing terms.
The physical band and coefficient estimates are shared inputs.
External review remains open. No continuum limit or microscopic
TECT derivation follows.

The [third-axis comparison](notes/third-axis.md) asks what changes
if the excitation already carries momentum in a plane. With the
same fixed spacings and couplings, $X_i=\sin^2(p_i/2)$ and
$Z=X_3$, we obtain
$$
 E(0,0,z)-E(0)-E(x,y,z)+E(x,y,0)>10w Z(X_1+X_2)/a
$$
when $Z(X_1+X_2)>0$. Otherwise the costs agree. The comparison
uses the least centered energy at each momentum. It allows
crossings and does not assert monotonicity between arbitrary
bases. The [finite checks](checks/third_axis.py) accompany an
internal argument using the preceding physical and analytic
inputs.

The [marginal audit](notes/marginal-audit.md) rederives this
result with a direct rescaling on one winning block and two
determinant tests. For this comparison put $P=Z(X_1+X_2)$,
$Q=Z\sum_{i=1,2}X_i(2-Z-X_i)$. The stronger lower bound is
$(15wP+0.07\alpha Q)/a$ when $P>0$, with the same shared-link
coefficient. The [finite tests](checks/marginal_audit.py) check
reference roots, corners and phase conventions. This is internal
work with shared physical inputs. External review remains open.

The [shared momentum comparison](notes/shifted-cost.md) keeps
the same longitudinal component $x$ at both starting points.
For $0<s\le2^{-62}$, $0<t\le13/10$ and $h=\alpha/L\le1/4$
(including $0<t\le s/8$), it gives

$$
 (E(x,0,z)-E(x,0,0))-(E(x,y,z)-E(x,y,0))
 >15(s/4)^8\sin^2(y/2)\sin^2(z/2)/a
$$

when both transverse components are nonzero modulo $2\pi$.
The two costs coincide if either component vanishes. This uses
the same physical periods and limiting dispersion. The sign
in the full coupling box remains open. The opposite synthetic
signs in the [checks](checks/shifted_cost.py) test the error
bound alone. External review remains open.

The [triple seam calculation](notes/triple-rate.md) settles this
point at $(\pi,\pi,\pi)$ throughout the stated positive coupling
box for even $N\ge6$ and the limiting dispersion. At fixed
$t>0$ the fourth spatial coefficient of the physical product
difference is $k^8 C(t)$ with $C(t)>0.023$. The bound uses the
symmetric axial line and a separate comparison when $t\le2s$.
The [checks](checks/triple_rate.py) cover clock sums, repeated
faces, corner masses and rational margins. The proof uses shared
analytic inputs. External review and the general off-seam
comparison outside the earlier subrange remain open.

The [log-rate audit](notes/triple-audit.md) recovers the same
coefficient using only odd interaction vertices. It also gives
the exploratory bound $C(t)>1/32+11x/32+0.46x^2$ with $x=k^2$
and a separate estimate for each competing double-seam rate.
The [finite tests](checks/triple_audit.py) check projections,
time orders, periodic phases and rational error budgets.
The target was known. This is an internal audit with shared
analytic inputs and no extension away from the specified point.

The [radius proof](notes/triple-radius.md) extends the shared
momentum comparison to a neighborhood of the triple seam for
$1/4<h<1$ in the same coupling box. For $\sum_i\cos^2(p_i/2)\le1/16$,
which includes the closed torus ball of radius $1/2$ in lattice units,

$$
 (E(x,0,z)-E(x,0,0))-(E(x,y,z)-E(x,y,0))>s^4/(2560a).
$$

This holds at allowed grid momenta and in the limiting dispersion.
The [rational checks](checks/triple_radius.py) test the scalar
budgets and matrix formulas. The argument uses earlier analytic
inputs. External review, the optimal radius and the sign at
general momenta outside the earlier subrange remain open.

The [internal radius audit](notes/radius-audit.md) recovers the
full region by a different log equation and direct elimination
of one plane coordinate. It gives the additional lower bound
$s^4/(512a)$ for the same energy difference. This stronger constant
is exploratory. The [finite controls](checks/radius_audit.py) cover
periodic phases, cube orders, feedback and rational errors.
The target was known and analytic inputs are shared.

The [endpoint classification](notes/q2-equality.md) concerns the
leading term of the same energy difference. In the $q=2h\to2$
limit the reference bracket vanishes exactly at $x=\pi$, $y=0$
or $z=0$ modulo $2\pi$, for common axis $x$. The sharp lower
constant multiplying $|\cos(x/2)|\sin^2(y/2)\sin^2(z/2)$ is $4/27$.
On the common pi plane the physical second-order coefficient
vanishes. Higher orders still matter there at positive coupling.
The [exact controls](checks/q2_equality.py) test the cubic,
boundary cases and margins. Independent review remains open.

A [second internal derivation](notes/q2-audit.md) proves that the
ratio to the weight on its positive domain approaches $4/27$ exactly
when all three angles approach zero. It bounds the physical error
before taking logarithms, including at band crossings.
The [audit checks](checks/q2_audit.py) include cases where a
pointwise constant lower bound on the mixed derivative would fail.

On the [whole common pi plane](notes/common-seam.md) the physical
second coefficient cancels. At fixed positive temporal coupling the
fourth coefficient of the saving in units of the time step exceeds
$\sin^2(y/2)\sin^2(z/2)/64$ for nonzero transverse components.
The sign persists in the stated box, including the triple crossing.
The [checks](checks/common_seam.py) test the compressed matrices,
clock sums and error budgets. The analytic row and derivative
estimates remain subject to independent review.

The [internal plane audit](notes/common-audit.md) obtains the same
coefficient from a symmetric generalized eigenvalue problem. For
$h>1/4$ and both transverse half cosines nonzero the transverse
block strictly beats the isolated component. The audit gives
tighter sufficient bounds without assuming an internal spectral
gap. The [finite tests](checks/common_audit.py) include erroneous
vacuum removal and independent corner labels as adverse controls.
The analytic inputs are shared and outside review remains open.

The [common momentum strip](notes/pi-strip.md) covers
$|\cos(x/2)|\le10^{-12}$ when $\alpha\ge2\cdot10^{12}\beta$
in the same fixed-spacing box. For $YZ>0$ the dimensionless saving
exceeds $YZ(\beta+\alpha|\cos(x/2)|/5)$ for all transverse momenta.
Here $Y=\sin^2(y/2)$ and $Z=\sin^2(z/2)$. The strip can miss all
off-plane points on a finite grid. The [rational checks](checks/pi_strip.py)
test the polynomial matrix. The analytic error estimates and the
physical inputs still require independent review.

The [internal strip audit](notes/strip-audit.md) recovers the sign
by scalar elimination. In the same strip and coupling regime it gives
the stronger sufficient estimate $D>YZ(3.33\beta+0.33\alpha|\cos(x/2)|)$
for $YZ>0$. The new constants await independent review. The
[synthetic checks](checks/strip_audit.py) use directed errors and
ordered cubic roots. The physical and locality inputs are shared.

The [full comparison](notes/all-common.md) covers every common
momentum $x$ on all physical grids of side $N\ge6$ and in the
thermodynamic dispersion at fixed lattice spacing. For
$0<t\le 1.3$ and $0<s\le\min(2^{-62},10^{-10}t)$, adding $z$
to $(x,y,0)$ costs strictly less energy than adding it to $(x,0,0)$
if both $y,z$ are nonzero modulo $2\pi$. Equality holds otherwise.
The normalized infimum in (3) tends to $16/27$ as $s\downarrow0$
at fixed $t$. The proof uses earlier Wilson spectral and locality
estimates. The [finite checks](checks/all_common.py) test the
comparison on synthetic matrices.

The [cubic audit](notes/all-audit.md) rederives the sign and the
limiting value at fixed $t$. With $YZ>0$ and $s\downarrow0$, the
ratio approaches $16/27$ exactly along sequences for which all three
angles approach zero modulo $2\pi$. The limiting minimum is strictly
higher on each fixed finite grid. The [new checks](checks/all_audit.py)
use principal minors. This internal derivation shares the physical,
locality and inner-strip inputs. External review remains pending.

The [fixed-coupling result](notes/fixed-infimum.md) keeps both
couplings positive in the same range. The best lower bound for
$D/(YZ(\alpha u+\beta))$ is the continued value at zero, both on
the thermodynamic torus and over all physical grids. It is within
$10^{-12}$ of $16/27$. On each grid the minimum occurs exactly at
$(0,\pm2\pi/N,\pm2\pi/N)$ for the chosen common axis. The
[finite comparisons](checks/fixed_infimum.py) use rational
enclosures. A [second internal derivation](notes/fixed-audit.md)
shares the Wilson and large-angle inputs. It recovers the infimum
and shows that each nonminimizer exceeds its grid
minimum by more than $1/(25N^2)$ in the normalized ratio. This is
a comparison of ratios. The [independent calculation](checks/fixed_audit.py)
counts all allowed characters on periods 6 through 35. External
review of the analytic arguments remains open.

The [first correction](notes/first-shift.md) resolves the sign
of the difference from $16/27$ in the same coupling range.
At fixed positive temporal coupling it starts at order $s^2$
with positive coefficient. In fact the difference lies strictly
between $0.57\beta/\alpha$ and $3.6\beta/\alpha$ throughout
that range. The [exact checks](checks/first_shift.py) cover
spherical moments, rational intervals and the error budget.
The analytic derivation uses the prior Wilson graph and infimum
theorem and awaits independent review.

The [symmetric transfer audit](notes/shift-audit.md) recovers
the coefficient and narrows the interval for the difference
to $(0.591\beta/\alpha,2.96\beta/\alpha)$. Its
[finite checks](checks/shift_audit.py) sum the exponential
cut masks, differentiate a determinant and enclose a series
with Bernstein coefficients. This internal calculation shares
the analytic graph, spatial row bound and infimum inputs.
External review remains open.

The [joint coupling limit](notes/coupling-ray.md) keeps both
leading matrix terms as $s,t$ tend to zero with $s/t\to r>0$.
The origin quantity tends to $(16/27)(1+3r^2)/(1+r^2)^2$.
In the wedge $s\le10^{-10}t$ this gives the limiting infimum.
Outside it, a variational formula gives zero for the limiting
infimum when $r\ge1$. The [finite checks](checks/coupling_ray.py)
test the matrix derivative and scalar bounds. The graph estimates
are shared analytic inputs.

The [joint limit audit](notes/ray-audit.md) recovers the origin
formula and gives uniform convergence of the normalized comparison
for each fixed limiting ratio. The limiting infimum is strictly
positive for $0<r<1$. For $r\ge1$ a sequence approaches zero
exactly when the angles approach $(0,\pi,\pi)$ modulo periods.
A zero limit does not determine the sign at positive coupling.
The [finite checks](checks/ray_audit.py) include seam lifts,
cube contractions and 480 reference comparisons. The analytic
inputs and new estimates remain subject to external review.

The [sharp limiting comparison](notes/ray-optimum.md) gives
the lesser of $16(1+3r^2)/(27(1+r^2)^2)$ and $4(1-r^2)/(1+r^2)$
throughout $0<r<1$. The extended origin and $(0,\pi,\pi)$ exchange
optimality at $\sqrt{(\sqrt{73}-2)/9}$. The [rational checker](checks/ray_optimum.py)
covers the continuous domain after the analytic reduction. The
reduction, implementation and inherited convergence estimates await
external review. The formula concerns a joint limit at fixed
spacings. Exact optimality at fixed positive couplings near the
switch remains open.

The [determinant audit](notes/optimum-audit.md) recovers this
switch and all ties with a [second implementation](checks/optimum_audit.py).
The limiting comparison is at least its minimum times
$1+\sin^2(x/2)/48$ for common angle $x$. This is an internal
computer-assisted argument with a shared uniform convergence input.
The penalty constant is not asserted sharp.

On the exact ray $s/t=\sqrt{(\sqrt{73}-2)/9}$, the [first finite split](notes/switch-shift.md)
puts the normalized double seam more than $1.345t^2$ below the
thermodynamic origin derivative for $0<s\le2^{-62}$. This holds
on even periods at least six and in infinite volume. The
[checks](checks/switch_shift.py) cover the cut slopes, exact field
arithmetic and error budget. A [second internal derivation](notes/switch-audit.md)
uses the six-link projection and a full determinant. It recovers both
slopes and improves the lower bound to $1.3464198t^2$. The
[new checks](checks/switch_audit.py) cover disk counts, the cubic
and the separate error allowances. The [global comparison](notes/switch-global.md)
then shows that $(0,\pi,\pi)$ uniquely minimizes the normalized
saving at each sufficiently small positive coupling on this exact
ray. This holds on the thermodynamic momentum torus and separately
on each even grid of side at least six. It uses a principal
minor at the double top and uniform convergence away from two
contacts. The [finite tests](checks/switch_global.py) check the
local margins and the limiting plane. The global cutoff is not
numerically specified. A [second internal derivation](notes/optimum-check.md)
uses a Schur complement to keep both transverse states. Per unit
of total transverse departure in squared half-angle coordinates,
the smallest leading cost occurs for a one-axis departure.
The [exact checks](checks/optimum_check.py) cover local slopes,
the limiting plane and finite phase controls. The [switch curve](notes/switch-curve.md)
resolves the thermodynamic comparison for $0.71\le (s/t)^2\le0.75$
at sufficiently small positive $t$. The switching ratio is
$r_c-0.3100857858945\ldots\,t^2+O(t^4)$. The origin gives an
unattained infimum below this curve. The seam is the unique
minimizer at and above it, with an equal origin limit at the switch.
The explicit bound $0<t\le2^{-62}$ concerns the two values only.
The global cutoff is existential. The [finite checks](checks/switch_curve.py)
cover coefficient arithmetic and error budgets. The [contact audit](notes/curve-audit.md)
recovers the crossing by separate normalized heights. For the two
values the ratio remainder is at most $2^{90}t^4$. In the global
regime the left slope minus the right slope of the infimum in $s/t$
is between 4.3 and 4.4 at the switch. The [exact checks](checks/curve_audit.py)
test these coefficients and allowances. This is an internal audit
with shared analytic inputs. Finite-grid switching, external review
and continuum scaling remain open.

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
for all eighty-five scripts.

```sh
python -B checks/historical_examples.py
python -B checks/wilson_audit.py
python -B checks/even_plaquette.py
python -B checks/centered_audit.py
python -B checks/plaquette_limit.py
python -B checks/zero_momentum.py
python -B checks/fluctuation_audit.py
python -B checks/plaquette_band.py
python -B checks/band_audit.py
python -B checks/plane_splitting.py
python -B checks/splitting_audit.py
python -B checks/momentum_band.py
python -B checks/momentum_audit.py
python -B checks/curvature.py
python -B checks/curvature_audit.py
python -B checks/global_minimum.py
python -B checks/global_audit.py
python -B checks/joint_limit.py
python -B checks/joint_audit.py
python -B checks/spatial_kernel.py
python -B checks/spatial_audit.py
python -B checks/gaussian_window.py
python -B checks/gaussian_audit.py
python -B checks/quartic_dispersion.py
python -B checks/quartic_audit.py
python -B checks/mixed_quartic.py
python -B checks/mixed_audit.py
python -B checks/two_axis.py
python -B checks/two_axis_audit.py
python -B checks/double_seam.py
python -B checks/seam_audit.py
python -B checks/near_seam.py
python -B checks/near_audit.py
python -B checks/thin_axis.py
python -B checks/plane_audit.py
python -B checks/three_axis.py
python -B checks/cube_audit.py
python -B checks/third_axis.py
python -B checks/marginal_audit.py
python -B checks/shifted_cost.py
python -B checks/triple_rate.py
python -B checks/triple_audit.py
python -B checks/triple_radius.py
python -B checks/radius_audit.py
python -B checks/q2_equality.py
python -B checks/q2_audit.py
python -B checks/common_seam.py
python -B checks/common_audit.py
python -B checks/pi_strip.py
python -B checks/strip_audit.py
python -B checks/all_common.py
python -B checks/all_audit.py
python -B checks/fixed_infimum.py
python -B checks/fixed_audit.py
python -B checks/first_shift.py
python -B checks/shift_audit.py
python -B checks/coupling_ray.py
python -B checks/ray_audit.py
python -B checks/ray_optimum.py
python -B checks/optimum_audit.py
python -B checks/switch_shift.py
python -B checks/switch_audit.py
python -B checks/switch_global.py
python -B checks/optimum_check.py
python -B checks/switch_curve.py
python -B checks/curve_audit.py
python -B checks/wilson_reuse.py
python -B checks/normalization.py
python -B checks/finite_response.py
python -B checks/kelvin_cells.py
python -B checks/wilson_moments.py
python -B checks/wilson_three_loops.py
python -B checks/kelvin_transfer.py
python -B checks/kelvin_audit.py
python -B checks/quotient_loops.py
python -B checks/near_plane.py
python -B checks/loop_onset.py
python -B checks/boundary_data.py
python -B checks/face_time.py
python -B checks/peak_law.py
python -B checks/kelvin_motion.py
python -B checks/kelvin_symbol.py
python -B checks/fixed_cells.py
python -B checks/kelvin_return.py
python -B checks/native_cells.py
```

Lean verification uses an external Mathlib checkout. See the
[version and commands](checks/README.md#lean). None of the scripts need
network access or private input data.

## What can be reproduced

The [pinned research edition](https://github.com/TECT-OpenPhysics/TECT-YM/tree/f40fde1660cbf145ff27f021882be55aa7c3ec29)
contains the earlier odd-sector results. The centered path note and
its check were added later. For those, use the same revision of both
files. The [reproduction guide](checks/README.md) lists commands and versions.

- **Python** checks finite examples, exact rational inequalities and the
  message identities used to handle the denominator. Further checks
  cover the period-two coefficient, a four-link tensor comparison
  and first-exit estimates for boundary effects. The fluctuation tests
  include periodic incidence counts and conditional noise moments. Band checks
  include short cycles and an exact finite example of vacuum normalization. The audit
  checks support parity, coupled subspaces and metric errors. The splitting
  tests check shared links, short surfaces, the cube and the remainder. The connected
  path tests include 192 finite time windows and a second cube calculation.
  The Fourier tests cover phase signs, periodic incidence, spectral
  weights and a crossing example. The audit compares full Fourier
  symbols with periodic incidence and counts cube color indices.
  The curvature checks include range, lift ties, ordered cube terms
  and exact derivative margins. The audit adds direct integer times,
  a separate Haar quadrature and a finite-size comparison. The global
  comparison tests signs, coincidences, row bounds and seam margins.
  The joint limit adds gap tails, synthetic weights and dual Gaussian sums.
  The audit tests grid aliases, polynomial filtering and mixed quartic terms.
  The spatial tests use cyclic data, shifted images and spatial contrasts.
  The audit adds signed moment, two-face and modular phase controls.
  The Gaussian law adds order, moment and scalar walk controls.
  The audit compares exact path probabilities and the saddle coefficients.
  The quartic checks use rational margins, determinants and grid controls.
  The audit adds cube geometry, Haar projection and a longer stencil.
  The mixed sign checks include two-cube counts and a connected bound.
  Their audit adds periodic cuts, mixed determinants and tree counts.
  The two-axis check uses integer principal minors and rational margins.
  Its audit tests phase residues, trial roots and triangular norm bounds.
  The seam check counts both orders of the two disk fillings.
  Its audit reconstructs the edge sets on periodic grids.
- **Lean** checks six auxiliary implications in the earlier Wilson
  audit, six scalar lemmas in the direct transfer audit and six
  scalar implications each for the local, summed and adversarial
  fluctuation results. The band proof, band audit and two splitting
  calculations each add six scalar implications. The Fourier band adds
  six further scalar statements. Its audit adds five scalar lemmas
  and one ring identity. Six additional implications check curvature
  and mass algebra. Six more address the contour constant, time
  sums and grid comparison. The global result adds six auxiliary
  inequalities and identities. The joint limit and its audit each add six scalar lemmas.
  The spatial result adds six finite phase, sum and scalar lemmas.
  Its audit adds six scalar implications and identities.
  The Gaussian law adds six scalar checks including the complex shift.
  The moving saddle audit adds six further algebraic checks.
  The quartic calculation, its audit and the mixed sign calculation
  each add six scalar lemmas. The mixed sign audit and the
  two-axis comparison add six each. The two-axis audit and
  double seam each add another six. The seam audit and the
  neighborhood comparison each add six. The near-seam audit and
  the whole-plane comparison each add six. The plane audit,
  the three-axis comparison, the cube audit, the third-axis
  comparison, the marginal audit, the shared momentum comparison
  the triple seam calculation, the log-rate audit, the radius proof,
  its audit and the endpoint classification each add six.
  The endpoint audit adds seven scalar results and the common plane
  and its audit each add nine. The strip, its audit and the full
  comparison each add nine scalar checks. The cubic audit adds eleven.
  The fixed-coupling result, the first correction and their two audits each add ten.
  The joint coupling limit, its audit, the sharp limiting comparison,
  its determinant audit, the first finite split, the two-row audit,
  the global comparison, its Schur audit, the moving switch and the direct contact audit each add ten scalar implications.
  The analytic hypotheses remain subject
  to mathematical review.
- **Analytic inputs** include the conditional gradient argument, the
  Perron endpoint limit, trace sign argument, Gaussian disintegration,
  the transport comparison, Poisson representation and limiting
  fluctuation space, analytic vacuum coordinates and the physical
  projection weights. The graph equations and stationary derivatives
  and the two-parameter analytic continuation also require
  mathematical review beyond these executable checks.

The two rectangles leave part of the coupling box untreated. The new
centered result covers only the stated subset of K. Changing the graph during physical time
would require a justified joint law. The results establish neither a
microscopic derivation from TECT nor a continuum Yang–Mills mass gap.

See [how to cite the research edition](CITATION.md).

## License

`SPDX-License-Identifier: CC-BY-4.0`

**[Creative Commons Attribution 4.0 International (CC BY 4.0)](LICENSE)**
covers all existing and future original material in this public repository,
including earlier public editions, mathematical notes, verification code,
examples and original data. Attribute the work to **Jusang Lee
(TECT-OpenPhysics)**, link the [source](https://github.com/TECT-OpenPhysics/TECT-YM)
and [license](https://creativecommons.org/licenses/by/4.0/), and indicate
changes. See the [citation guide](CITATION.md) for a fixed edition.

Third-party works, data and dependencies retain their own terms. This
grant excludes unpublished material and other repositories.

## Project relationship

TECT-YM is an independent research project. Its related public projects
are [TECT-Preview](https://github.com/TECT-OpenPhysics/TECT-Preview)
and [Yang-Mills](https://github.com/TECT-OpenPhysics/Yang-Mills).
Each has its own definitions and review process. The results here carry
no automatic implication for the status of either project.
