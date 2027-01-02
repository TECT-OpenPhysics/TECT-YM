# Fixed cell size and a time test for a single loop

Consider growing tori with fixed spatial resolution. In the class
specified below a stationary field can have a nontrivial infinite
volume limit. On a regular patch a smooth observation of that
field has zero quadratic variation. The same gauge invariant
loop reading on the stationary continuous-time Wilson lattice
has strictly positive quadratic variation on every time interval.
This gives a test of **exact laws in time** with one label.
It does not require a large spatial array or a fitted clock.

## Sources and scope

* The [peak and array estimates](peak-law.md) concern exact
  incidence at fixed cutoff and a spatial refinement test. Here
  the physical cutoff is fixed and the number of modes grows.
  [Wu and Karma, Eq. (10)](https://arxiv.org/pdf/0706.3675#page=4)
  group the BCC density wave into three cosine products. We check
  its contrast below. A prepared wave supplies no ensemble probability.
* The search covered microcanonical field limits, BCC waves,
  Hamiltonian evolution and conditioned heat paths.
  [Chatterjee, Theorem 1](https://arxiv.org/pdf/1203.4027#page=9)
  holds mass and energy fixed in a different nonlinear
  Schroedinger problem. Here densities are held fixed. We take
  no equilibrium selection or limit dynamics from that result.
* [Betz and Ueltschi, (6.4)-(6.5)](https://arxiv.org/pdf/0711.1188#page=18)
  give a weighted bridge representation on flat tori. We derive
  the normalization on products of unit spheres from the heat
  semigroup below. The [physical band study](kelvin-audit.md)
  supplies local convergence of the stationary Wilson laws on
  the parameter domain specified below. No excited-band expansion
  is needed for this test.

## Verification

### Fixed resolution hypotheses

Write $\theta$ for spatial coordinates on tori of side $2\pi n$,
with Fourier frequencies $k/n$. Use a complex triple $U$ and
a complex scalar $b$ with rectangular physical cutoffs $K,2K$,
respectively. Take $K$ a fixed positive integer. Extend fields
periodically to space. Use stationary, spatially translation
invariant path laws on differentiable fields. Assume that in
normalized spatial mean, uniformly in volume and time,
$$
 \mathbb E\langle |U|^6+|b|^4\rangle\le C,\qquad
 \mathbb E\langle |U|^2\rangle\ge m>0 .
$$
Suppose their velocities are rectangular Fourier projections
of terms with a common bound in expected spatial mean of the
$6/5$ power. This includes finite sums of products bounded by
a constant times products of spatial derivatives of the fields,
where each vector factor counts $1/6$, each scalar factor $1/4$,
and the total is at most $5/6$. The number of derivatives is
fixed. The product assertion follows from the kernel bound
below and Hoelder's inequality on space and probability together.
The constants may depend on $K$. All time variables here are
the clocks of the specified laws.

One possible finite-volume law is the regular coarea measure
of the two-level lemma in the peak study. In coordinates
$\theta/n$ the boxes are now $Kn,2Kn$. The charge sphere and
the mixed Hessian argument apply at each fixed $n$ if the
hypotheses there hold. In particular multiplication by one
nonzero component of $U$ injects the vector variation of that
component into the doubled scalar box. After fixing $r$ real
linear vector outputs and taking the tangent the mixed rank
argument leaves at least $2(2Kn+1)^3-r-2$ directions of rank
in the restricted symmetric form. For zero outputs and for
two prescribed point values at $Kn\ge2$ this suffices for the
finite density bound. At distinct points the two values are onto
by separating a single coordinate. A specified inner product
vanishes on a Lebesgue null set of value pairs. None of these
density constants has to persist at infinite volume.

For a geometrical example use
$f=\cos\theta_1\cos\theta_2+\cos\theta_2\cos\theta_3+
\cos\theta_3\cos\theta_1$. Its mean square is $3/4$ by the twelve
coefficients $1/4$. The intensity of a unit mean square envelope
proportional to $1+\alpha f$, $0<\alpha<1/3$, drops by
$$
 ((1+3\alpha)^2-(1+\alpha)^2)/(1+3\alpha^2/4)
$$
from an aligned maximum to a quarter-period axial displacement.
The two aligned corners per conventional period are strict maxima
and persist under small $C^2$ perturbations. Their Hessian for
$f$ is $-2I$. Repeating the field preserves this drop. The flat
envelope has no isolated maxima. The level, lifetime and weight
of either preparation require separate dynamical inputs.

### Bounds independent of the box

For a derivative of fixed order insert a smooth frequency cutoff
equal to one on the retained box. Periodize its differentiated
inverse Fourier kernel on the large torus. Its ordinary integral
of absolute value is bounded by the full-space integral. Convolution
using ordinary volume therefore bounds the derivative in any
normalized spatial $L^p$ norm by the field in that norm times a
constant independent of $n$.

For completeness the sharp projection itself has a uniform bound.
For a real zero-mean trigonometric polynomial $u$ on a circle,
let $v$ be its Hilbert transform, so $u+iv$ has only strictly
positive frequencies. The sixth power has zero mean. Taking the
real part and applying Hoelder gives, for $Y=\|v\|_6/\|u\|_6$
when $u$ is nonzero,
$$
 Y^6\le1+15Y^2+15Y^4.
$$
Thus $Y<5$. Subtract the mean and split real and imaginary parts
for general inputs. The positive frequency projection follows
by linear combination with the identity and the mean. Modulations
and subtraction give every interval projection. Self-adjointness
gives the dual bound on $L^{6/5}$ by density. Fubini gives the
rectangular result. Only after this step do we apply the smooth
kernel estimate to derivatives of projected velocities.

On each compact space-time box $I\times B$ these bounds and spatial
stationarity give a uniform expectation for the $6/5$ power of
the $W^{1,6/5}(I;W^{j,6/5}(B))$ norm for every fixed $j$.
Use the field moment bound itself for the term without a time
derivative. Choose $j>r+3$ for any desired integer $r$. Bounded
sets have a uniform $1/6$ time modulus in the spatial Sobolev
norm by integration and Hoelder, and compact spatial embedding
in $C^r$ on a smaller box. Markov's inequality and compactness
give tightness in local continuous time with all spatial derivatives
by a countable exhaustion and summable error budgets. Subsequential
weak limits are stationary in both variables. Lower semicontinuity
of the Sobolev norm follows by weak compactness in the reflexive
spaces and identification of distributional derivatives on each
box. Thus the limit has locally absolutely continuous paths in
each $C^r$ almost surely. This last step matters since a Hoelder
exponent of $1/6$ alone would be insufficient.

At a fixed point and time the original second moments pass to
the limit along the subsequence by uniform integrability from
the sixth and fourth moments. In particular
$\mathbb E|U(0)|^2\ge m$. There is no assertion that every
highest moment passes, that the limiting equations have been
constructed or that the infinite-volume limit is unique.

### Which readings are covered

For a finite labeled square, use the two-planes perpendicular
to the complex rays at its vertices. Multiply the unitary polar
parts of the consecutive frame overlaps in order to get $W$.
Use the center and frame invariant real reading
$$
 F(W)=1-|\operatorname{tr}(W)/2|^2 .
$$
The overlap of two such frames is invertible exactly when the
two defining vectors have nonzero inner product. This follows
by testing the second plane against the line perpendicular to
the first. At a regular sample all four overlaps are invertible.
The inverse positive square root is smooth locally there and
frames can be chosen smoothly. Continuity gives an open time
interval of regularity. On each compact subinterval the reading
is absolutely continuous by the preceding bounds. The same
argument covers stable moving vertices if nondegenerate isolated
peaks persist with fixed neighbor incidence and nonsingular
bisectors. The implicit maps from the $C^2$ field to the maxima
and from four independent sites to a vertex are then locally
continuously differentiable. Arbitrary relabeling is excluded.

The distinction between exact and almost every spacing is relevant.
At time zero a limiting sample is spatially real analytic almost
surely. Indeed its weighted spatial $L^1$ integral with weight
$(1+|\theta|)^{-5}$ has finite expectation by stationarity.
Against any Schwartz test with transform supported outside the
cutoff the pairings of the periodic approximants vanish. Their
tails on the complement of a large ball have uniformly small
expected absolute value, so this passes to the limit by compact
truncation. A countable dense set of tests in the exterior gives
compact Fourier support almost surely. The inverse transform of
a compactly supported distribution extends analytically by
pairing it with the exponential times a smooth cutoff and expanding
on compact sets.

Take fixed offsets $v_j$ and vertices $a v_j$ in the field chart.
On the event $U(0)\ne0$, of positive probability, each squared
overlap of the defining vectors is real analytic in scale $a$ and
positive at zero. The exceptional positive scales on this event
are locally finite. Fubini gives positive probability of regularity
for almost every fixed scale. It also holds for every sufficiently
small fixed scale by continuity and an increasing union of events
of common radius. A prescribed larger scale could be exceptional.
For example the vector $(1,e^{i\theta_1},0)$ is everywhere nonzero
yet orthogonal across an axial separation $\pi$. This example
only tests the logical inference from a norm bound.

### A Wilson bridge test on one square

Take the [continuous-time Wilson law](kelvin-transfer.md)
on the uncollapsed periodic Kelvin graph, $n\ge2$, with $SU(2)$
links. Its Hamiltonian is
$$
 -\sum_i\Delta_i/(2\tau)+\sum_f g_{|f|}(1-W_f),
$$
where $W_f$ is the real half-trace, $\tau>0$ is a time and the
$g_d$ are finite nonnegative energies. Use the stationary vacuum
law with its actual ground subtraction. The finite-volume assertions
need no smallness. Use $100\tau(3g_4+10g_6)\le1$ to invoke the
earlier local joint limit, with spatial spacing fixed.

On $[-T,T]$ the free kinetic heat paths are independent spherical
Brownian motions with generator $\Delta/(2\tau)$. Start with
product Haar. The stationary law has weight proportional to the
positive ground functions at both endpoints times the exponential
of minus the integrated spatial potential. Indeed for a fixed finite
graph the potential is bounded. Expanding that exponential and
integrating over ordered times gives the norm convergent Duhamel
series between successive cylinder insertions. The normalizer
for a unit ground vector is $e^{-2T E_0}$ with the actual ground
energy $E_0$. The positive ground function is invariant by uniqueness
and gauge symmetry. Multiplications by invariant loop readings
stay in that space, so this computation also gives their physical
law.

Condition on both endpoints and all columns except the four
square links. Only incident faces remain in the tilt. Their
coefficient sum is at most $G=4(g_4+2g_6)$. The normalized density
against four independent pinned bridges is bounded above by
$e^{4TG}$ because the integrated potential has oscillation at most
$4TG$. On the middle interval $[-T/2,T/2]$ a bridge from $u$ to
$v$ has density against stationary free motion
$$
 p_{T/2}(u,X_{-T/2})p_{T/2}(X_{T/2},v)/p_{2T}(u,v)
$$
with $p$ the normalized sphere heat kernel. This follows by
the Markov product rule. Positivity and continuity on the compact
sphere give a uniform upper bound for fixed $T,\tau$. Multiplying
four bounds and integrating out the conditioning gives domination
by a constant independent of volume. The same inequality passes
for bounded nonnegative continuous functions of any finite set
of loop readings in the stationary limit. On a countable dense
set of times including all rational dyadic subdivisions the
cylinder inequality extends to measures by regularity and the
monotone class theorem. In particular the limiting reading has
a continuous version and inherits free almost sure tests. This
uses no lower bound on an infinite product of endpoint weights.

For the free loop let $q_0$ be its real quaternion coordinate.
Then $F=1-q_0^2$. Each of its four distinct links acts on the
product by isometries, including inversion, so its contribution to
the squared gradient of $F$ is $4q_0^2(1-q_0^2)$. For every
positive rational-length interval with rational endpoints the
sums of squared increments on equal dyadic subdivisions converge
almost surely to
$$
 \int \frac{16}{\tau}q_0(t)^2(1-q_0(t)^2)\,dt
 =\int\frac{16}{\tau}F(t)(1-F(t))\,dt>0.                         \tag{3}
$$
Indeed the conditional second moment of an increment over $h$
is $h$ times the displayed density plus $O(h^2)$ by applying
the free generator to the squared difference. The conditional
fourth moment is $O(h^2)$ because its value and first generator
term vanish at the starting point. Both expansions are uniform
by smoothness and compactness. The sum of centered squared
increments has variance $O(h)$ by conditional orthogonality.
Chebyshev and summability along dyadic partitions prove almost
sure convergence, and continuity gives the integral. At a fixed
time the free product is Haar, so its integrand is positive almost
surely. Countably many intervals suffice. Domination transfers
(3), including its strictly positive sign, to the interacting
law. The mean rate $2/\tau$ computed under free Haar is **only**
a normalization check.

### Consequence for observation laws

For an absolutely continuous path each squared sum is at most
the largest increment times total variation and tends to zero.
A positive probability of regularity at even one fixed time gives
positive probability of some rational subinterval of finite
variation. Thus no completion at exceptional samples can give
the Wilson time law in that case. Any fixed positive conversion
of clocks retains this distinction. For the countable comparison
one uses dyadic subdivisions in the converted intervals. It follows
also that some finite collection of observation times distinguishes
the two laws, since equal laws on all such collections would
determine the same countable product measure. This existence
argument gives no prescribed mesh or uniform precision.

## Adopted results

For the specified finite regular levels a fixed labeled square
of distinct sites is regular almost surely at a prescribed time.
For every stationary subsequential field limit under the stated
bounds the time-law obstruction holds at any spacing with positive
regular probability, in particular almost every imposed spacing.
If the reading is singular with probability one at a specified
spacing, the regular construction supplies no observable there.
No exclusion of an arbitrary replacement rule on such a law
follows. The conclusion also concerns joint limits of fields and
readings on any countable sample set, since the local reading is
continuous at every regular field and the graph of that relation
is closed over the regular open set.

Run `python -B checks/fixed_cells.py` for rational checks
of the repeated wave, frequency boxes, projection identities,
the time exponents and the radial generator. Those checks use
no sampled probabilities. The compactness and path statements
are analytic arguments.

## Limits and pending checks

Cell formation with typical long lifetimes, selection of the
underlying measure, a direct derivation of the polar connection
and any identification of a physical clock are open. The test
compares a classical time law to a Wilson **Euclidean** observation
law. It gives no real-time quantum equivalence criterion. Time
averaging, a cutoff tending to infinity, a different link construction
or a singular scaling limit would require new analysis. Neither a
spatial continuum limit nor a continuum mass gap follows. No
independent external review or formal path proof is claimed.
