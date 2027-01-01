# Distinguishing a Wilson face from positive phase models

One spatial face suffices. For any fixed finite Wilson couplings we
give a polynomial in its unmodified fundamental half trace whose
stationary expectation is strictly negative. The same polynomial of
a phase loop has nonnegative expectation in a class of Abelian Gibbs
models. The separation is uniform in volume, phase cutoff and all
nonnegative phase couplings. There is no need to synchronize clocks
to perform this test. We also improve a lower bound on the one-step
Wilson change.

## Setting and results

Use the [finite Wilson row](kelvin-cells.md) on either a periodic
Kelvin spatial lattice ($n\ge2$ conventional cells per direction) or a
periodic cubic lattice ($n\ge3$). Time is a separate Euclidean direction,
with original step $a>0$ and $\hbar=1$. We use continuous SU(2) links,
product probability Haar measure, the invariant row, no spin cutoff
or gauge fixing, and the stationary law with the true Perron endpoints.
Each spatial polygon of size $d$ costs $s_d(1-W)$ and each time strip
costs $t(1-W)$, where $s_d\ge0$ and $t>0$ are finite, dimensionless
and $W$ is half the trace in the fundamental representation.

For a simple spatial face $f$ write $W_f=\cos\theta$ and let $B$ bound
the sum of incident couplings at one of its links, including both time
strips. Thus we can take
$$
 B=2t+s_4+2s_6\quad\text{on Kelvin},\qquad B=2t+4s_4\quad\text{on cubes}.
$$
The proof also applies to other finite stationary slabs with the same
single-link structure and bound. No incident term may use the chosen
link more than once.

In the comparison model take phase variables on a finite product of
cyclic groups or circles with probability Haar measure. Conditional on
any extra variables, the density relative to this phase measure is
proportional to
$$
 \exp\left(\sum_b c_b\,\operatorname{Re}\gamma_b\right),
 \qquad c_b\ge0,
$$
with finitely many unitary characters $\gamma_b$. The character labels
and nonnegative finite weights may depend on the extra variables.
Observe $X=\operatorname{Re}\gamma$ for any such character, including
an oriented face word. The extra variables may be mixed with any
probability law. This assumption concerns the conditional phase density
and the actual readout, independent of how time is defined.

Let $T_j(\cos\theta)=\cos(j\theta)$ and define
$$
 S_m(x)=\frac1m\sum_{j=1}^m T_{2j}(x),\qquad
 R_m(B)=\min\left\{\prod_{j=1}^m\frac{B}{B+4j},
                    \frac{(B/2)^{2m}}{(2m+1)!}\right\}.
$$
For every positive integer $m$ we have
$$
 \mathbb E_{\rm phase} S_m(X)\ge0,\qquad
 \mathbb E_{\rm Wilson} S_m(W_f)\le -g_m(B),\qquad
 g_m(B)=\frac{1-(2m+1)R_m(B)}{2m}.
$$
Always choose an order with $g_m(B)>0$. The choice $m=\lfloor B\rfloor+1$
works, since for $B>0$ the reciprocal product exceeds $2m+1$ already
from $1+2m(m+1)/B$. At $B=0$ take $m=1$. Much smaller orders often
suffice. For $B\le2$ the second winding alone gives a gap of at least
$1/4$. Equivalently $\mathbb E X^2\ge1/2$ but
$\mathbb E W_f^2\le3/8$ there. For $B=8$ the test with $m=3$ gives
at least $1/90$. These orders are sufficient, with no optimality claim.

Each polynomial has absolute value at most one on $[-1,1]$, so the
two scalar laws have total variation distance at least $g_m(B)/2$
in the supremum-over-events convention. Since $|T_k'|\le k^2$
by $|\sin(k\theta)|\le k|\sin\theta|$, every coupling of the two
scalar variables satisfies
$$
 \mathbb E |X-W_f|\ \ge\ \frac{3g_m(B)}{2(m+1)(2m+1)} .
$$
This also bounds the sum of allowable mean absolute readout errors
if one seeks identical noisy distributions. Under a common finite
upper bound on $B$ the expectation gap persists in any weak limits
of these **scalar laws**. Existence of a full field limit is unnecessary.

A second result concerns the true Wilson time step. Set
$$
 v(B)=\frac{3}{(3+2B)(4+B)}.
$$
Then
$$
 \operatorname{Var}(W_f)\ge v(B),\qquad
 \mathbb E[(W_f(a)-W_f(0))^2]\ge v(B).
$$
For instance $v(2)=1/14$. This improves the earlier $e^{-2B}/4$:
the logarithmic derivative of $v$ is at least $-11/12$ and both
expressions start at $1/4$. The improvement is polynomial at large
$B$. Neither inequality estimates a vacuum spectral gap.

## Sources and scope

* [Schmidt, Delgado Mercado and Gattringer](https://arxiv.org/pdf/1211.1573#page=4),
  pp. 3–4, discuss positive flux weights for specified Abelian gauge
  and matter systems. We check the required insertion signs by direct
  character expansion below, including aliases at finite cyclic order.
* [Matsudo](https://arxiv.org/pdf/1910.08894#page=4), Eqs. (3.8)–(3.9),
  compares the eigenangle Haar measures in proposed Abelian projections.
  We preserve the original readout and measure. Neither an area law nor
  an approximation of the angular probability densities is used.
* The series and recurrence below agree with [DLMF 10.32](https://dlmf.nist.gov/10.32)
  Eqs. 2–3 and [DLMF 10.29](https://dlmf.nist.gov/10.29) Eqs. 1–2.
  [Segura](https://arxiv.org/pdf/2207.02713#page=3), Sec. 2.1, studies
  bounds from the Riccati equation for Bessel ratios. We obtain the
  covariance estimate directly by differentiating the normalized mean.
* The [spatial cell calculation](kelvin-cells.md) supplies the incidence
  and stationary cylinder conventions. We use only its finite construction.
  We also considered multiple windings, moment positivity in lattice
  gauge theory and trigonometric polynomials. No exhaustive search or
  claim of priority is intended.

## Verification

### The conditional law

In a slab keep every link but one spatial link at an interior time,
including the vertical links and the other row of interest. Indeed
the stationary cylinder weight is the product of the symmetric transfer
kernels, divided by the corresponding powers of their Perron value, with
one vacuum vector at either end. Expanding the vertical Haar averages
once per strip gives full spatial weight on the interior row. The endpoints
are fixed under the conditional integration. There is no replacement
of the vacuum by an independent row. Take the slab large enough for
both requested times.

Identify SU(2) with unit quaternions $q$ and Haar with uniform measure
on the three-sphere. Each affected trace is $d_i\cdot q$ for a real
unit vector $d_i$, since inversion and unit left and right multiplication
are orthogonal. All unaffected factors cancel. The normalized density
is $e^{r b\cdot q}/Z(r)$ with $b$ a unit vector, $0\le r\le B$.
The face under test reads $d\cdot q$ with $d$ fixed and unit.
The direction $b$ may be arbitrary, including antiparallel to $d$.
All estimates below hold before averaging the conditioning.

### The character estimate

Define $U_n(\cos\theta)=\sin((n+1)\theta)/\sin\theta$ by continuous
extension at the endpoints. This is the character of the symmetric
power of degree $n$ by summing the weights. In particular
$U_{2m}=1+2mS_m$ and $|U_n|\le n+1$. Rotate by quaternion multiplication
so that $b$ becomes the identity. The unnormalized density becomes
central. Averaging its representation matrix gives a scalar by
irreducibility. Taking its trace and then multiplying by the fixed
rotation for the tested face gives
$$
 \mathbb E[U_n(d\cdot q)\mid\text{others}]
   = U_n(d\cdot b)\,\frac{I_{n+1}(r)}{I_1(r)} .
$$
In detail the unnormalized trace integral in the rotated coordinate
is $(2/\pi)\int_0^\pi e^{r\cos\theta}\sin\theta\sin((n+1)\theta)d\theta
=I_n-I_{n+2}=2(n+1)I_{n+1}/r$. Divide by the dimension and by
$Z=2I_1/r$. The cosine integral follows from expanding
$\exp((r/2)(z+z^{-1}))$ on the unit circle. The coefficient
$I_n=\sum_{k\ge0}(r/2)^{2k+n}/(k!(k+n)!)$ also gives the recurrence
by subtraction. Use continuity at zero throughout.

For integer $j\ge1$ integration by parts or expansion in even powers
gives $I_j(r)$ proportional to
$r^j\int_{-1}^1 e^{rx}(1-x^2)^{j-1/2}dx$, with positive constant
independent of $r$. For example the integral of $x^{2k}$ with this
weight at zero is the beta integral with parameters $k+1/2,j+1/2$,
which reproduces the displayed series. Thus
$I_{j+1}/I_j=I_j'/I_j-j/r$ is a tilted mean in $(0,1)$ for $r>0$.
Consequently
$$
 \frac{I_{2j+1}}{I_{2j-1}}
 =\frac{1}{1+(4j/r) I_{2j}/I_{2j+1}}
 \le\frac{B}{B+4j}.
$$
Multiplication and the termwise factorial comparison of $I_{2m+1}$
to $I_1$ prove the two bounds in $R_m$. The conditional estimate
for $S_m$ follows from the character formula and is independent of
the volume.

On the phase side expand each exponential as the absolutely convergent
double series of $\gamma_b^p\bar\gamma_b^q$ with coefficients
$(c_b/2)^{p+q}/(p!q!)$. Inserting $\gamma^{2j}$ and integrating
the phases only keeps characters trivial on the group. The numerator
is real and nonnegative, and the denominator is positive. All terms
congruent to zero are retained on cyclic groups. Take real parts
and average. Thus the finite test separates **one scalar distribution**
even if the other observables and times are ignored.

### A variance estimate from the same link

Write $A=Z'/Z=I_2/I_1$. Rotational symmetry splits the conditional
covariance into the longitudinal variance $A'$ and three equal
transverse variances $A/r$. For the latter use integration by parts
on the axial density proportional to $e^{rx}\sqrt{1-x^2}$, giving
$1-\mathbb E x^2=3A/r$. Therefore
$$
 A'=1-3A/r-A^2,\qquad (A')'+(2A+3/r)A'=3A/r^2 .
$$
Since $I_1=I_3+4 I_2/r$ and $I_3<I_2$, we have $A\ge r/(4+r)$.
The transverse bound follows at once. For $w=v(r)$ one has $w'\le0$,
so $w'+(2A+3/r)w\le(2+3/r)w=3/(r(4+r))\le3A/r^2$.
Multiply the differential inequality for $A'-w$ by $r^3Z^2$ and
integrate from zero. The boundary term vanishes since both variances
are finite at zero, where all four equal $1/4$. Thus $A'\ge v(r)$.
Monotonicity of $v$ gives a covariance floor in every direction.
Conditional mean squared error against any fixed value is at least
this variance. Use the unconditional mean or the already conditioned
neighboring face value, then average.

## Adopted results

The group identities and character expansion are standard.
The comparison gives a finite order chosen solely from a Wilson
link budget, a quantitative discrepancy in the original scalar units
and a uniform polynomial bound on a one-step observable. The
[exact check](../checks/wilson_moments.py) integrates Taylor coefficients
in a separate coordinate system, verifies tilted variance enclosures,
checks finite group character sums and lists sufficient orders.
The equations and bounds for arbitrary parameters are analytic arguments,
not conclusions from the finite examples.

## Limits and pending checks

A single harmonic need not work at every coupling. The aligned
one-link law at $r=8$ has positive second winding, as enclosed by the
program. This is a conditional example, not a claim about an entire
Wilson ensemble. The nonnegative Fourier condition also matters:
reweighting a uniform phase by $1-\cos(2\theta)$ produces exactly the
SU(2) Haar half-trace law. Thus unconstrained phase distributions,
twists, nonlinear readouts and changes of measure can evade the test.
The result applies to an individual face or one selected independently
with fixed probabilities. The polynomial must be applied before
averaging over faces. It does not compare a nonlinear function of a
spatial mean. A fixed finite order and a uniform positive separation
are not asserted along diverging Wilson budgets. There is no physical
clock calibration, continuum construction, mass gap or external review.
