# Peak locations and neighboring Wilson loops on a Kelvin grid

Two operations give quite different tests. One can locate sites by
maxima of a field. One can also impose a grid and measure loops there,
even on fields with no such maxima. We give a finite-dimensional
probability result for the first operation and a uniform obstruction
for the second. The obstruction uses an entire array of **unflowed**
loops at one time. It allows arbitrary distributions of fields with
a common norm bound and a nonzero total vector intensity.

## Sources and scope

The search included TECT Cell, body-centered cubic (BCC) peaks, Kelvin
and truncated octahedral cells, phase-field crystals, conditioned
critical points, frame transport and Wilson plaquettes. Relevant
passages and the limits on reuse are as follows.

* [Wu and Karma, Eq. (10)](https://arxiv.org/pdf/0706.3675#page=4)
  use the BCC density mode given below. Grouping their twelve waves
  into three sets of four gives the factor four. Their bulk free
  energy does not select a probability distribution here.
  [Hain, Klatt and Schroeder-Turk, p. 2](https://arxiv.org/pdf/2009.05416#page=2)
  describe a Voronoi second moment. It integrates squared distance
  to each generating site. Neither that criterion nor minimum area
  is extremized in the present incidence test.
* [Franzosi, discussion of (8)](https://arxiv.org/pdf/1204.6144#page=3)
  gives the joint level weight. For two functions the squared normal
  Jacobian is the determinant of their gradient Gram matrix. We
  check finiteness even at the specified exceptional level if it
  contains critical points. [Gass and Stecconi, Theorem 1.8](https://arxiv.org/pdf/2305.17586#page=6)
  and [Marinucci and Stecconi](https://arxiv.org/pdf/2409.20129#page=1)
  concern Gaussian inputs. Conditioning on two nonlinear conserved
  quantities need not preserve Gaussianity. We estimate volumes
  directly, without a formula for the mean number of maxima.
* [Peled and Spinka, (29)-(33)](https://arxiv.org/pdf/1708.00058#page=24)
  use opposite deformations. We recompute the action cost on a
  pinned quaternion column and use a thin shell on the three-sphere.
  [Luescher, (4.4)](https://arxiv.org/pdf/1006.4518#page=14)
  studies plaquette smoothness with Wilson flow. Smoothing would
  change the conditional law required here. We use the actual
  stationary row of the [Kelvin transfer](kelvin-transfer.md).

Our [earlier three-loop test](face-time.md) assumed a controlled
chart or a bound on the probability of losing it. Here we treat
small fields and spatial differences explicitly. The search supports
these limited comparisons and makes no claim of priority.

## Verification

### Two fixed levels and a density lemma

On the angular three-torus of period $2\pi$ take a complex triple $U$
and complex scalar $b$ with Fourier boxes of radii $K,2K$ in maximum
norm, $K\ge1$. Use real Lebesgue measure in orthonormal Fourier
coordinates. Suppose that

1. $Q$ is a positive diagonal quadratic form, scalar on each field.
   $H$ is smooth and its only interaction between the two fields is
   $-e\langle\operatorname{Re}(\bar b U^T U)\rangle$ with $e\ne0$,
   in normalized spatial average.
2. The specified joint level $Q=q>0,H=E$ contains a regular point and
   excludes $U$ identically zero. Both properties concern whole
   polynomials. Zeros at individual locations are allowed.

On the regular part use the normalized measure proportional to
$$
 \frac{d\sigma}{|\nabla Q\wedge\nabla H|}.
$$
It assigns no extra weight to critical strata. For a Hamiltonian
flow preserving $Q,H$ and volume, this law is stationary. Indeed
in regular coordinates the transverse variables $Q,H$ stay fixed
and volume preservation transports the remaining weighted Jacobian
pointwise. Regularity is preserved by the invertible flow.

Write $M=(2K+1)^3$. The total mass before normalization is finite
and positive. A rank $r$ real linear reading of **vector coefficients
only** has bounded density if
$$
 2M-r-2\ge3,\qquad D=6M+2(4K+1)^3-r\ge4.                         \tag{1}
$$
The bound is uniform on compact families of full rank readings
at fixed $K$. Near a regular point where the reading is a submersion
on the level the density also has a local positive lower bound.

To prove this, scale to $Q=|v|^2+|y|^2$ and take the reading to be
the orthogonal coordinates $v$ in the measured subspace. The output
change of basis costs a bounded Jacobian. Work in a compact enlarged
slab around the level where $U$ remains nontrivial. The mixed Hessian
from a nonzero component $U_j$ to the scalar row is multiplication
by $-2eU_j$ up to constant scalings. All products fit in the doubled
box. Laurent polynomials have no zero divisors, so this block has
real rank $2M$. Restricting the vector domain to the unmeasured
directions loses at most $r$. Subtracting any multiple of the
charge Hessian leaves the mixed block unchanged. Restriction of the
remaining Hessian to a sphere tangent loses at most two further
ranks. A real symmetric form of rank at least three has two strict
directions of one sign.

At fixed $v,Q$, put $y=R\omega$ with $\omega$ on the unit sphere.
For $R$ separated from zero, the angular energy has a nonzero
derivative or, at a critical point, the two strict directions just
proved. On a regular chart a slab of energy half-width $\eta$ costs
$O(\eta)$. On a critical chart reverse the sign if needed, shrink
the chart and keep the Hessian at least $cI$ on a two-dimensional
disk. With the other coordinates held fixed the stationary center
continues inside a larger disk by the implicit function theorem.
About that center the radial derivative is at least $c$ times
radius. Polar integration bounds area by $4\pi\eta/c$. All chart
weights are locally bounded. These arguments persist under small
parameter or $C^2$ changes and a finite cover suffices.

There is a separate issue when the measured coordinates consume
almost all the charge. Set $\ell=H_y(v,0)$ and $A=H_{yy}(v,0)$.
For $R\downarrow0$ subtract $H(v,0)$ and divide by $R(R+|\ell|)$.
In angular $C^2$ the result is
$$
 \frac{\ell\cdot\omega}{R+|\ell|}
 +\frac{R}{2(R+|\ell|)}\omega^T A\omega+O(R).
$$
Along convergent parameter subsequences a vanishing quadratic prefactor
leaves a unit linear function with nondegenerate critical points.
Otherwise the same mixed rank survives at the limiting $(v,0)$,
also after a scalar identity is subtracted and the tangent taken.
Here we need only sequences whose slabs meet the enlarged level.
Compactness and the preceding charts bound the angular slab by
$C\eta/[R(R+|\ell|)]$. The polar volume per unit $dQ$ contributes
$R^{D-2}/2$, enough even at collapse. The origin in the residual
space has zero ambient volume.

Consequently joint slabs in $Q,H$ over any open output set cost
at most a constant times both widths and its Lebesgue volume.
On compactly supported regular charts divide by the widths and
take the limit, using a partition with sum at most one. Exhaust
the regular locus to bound its mass at the exact level. This step
avoids selecting a generic energy or prescribing a disintegration
on a null set of energies. Local regular coordinates prove positivity
and the asserted lower bound. The case $r=0$ proves normalization.

### Incidence of peaks

Use $\rho=|U|^2$. At $m$ separated points read each value and three
angular first derivatives, $r=24m$. For $K\ge m$ these samples
are onto. For each point multiply factors $1-\cos(\theta_i-p_i)$,
one for each other point $p$, choosing a separating coordinate $i$.
The product has zero first jet at all other points and nonzero
value at the chosen point. Multiply it also by the three sines
centered there to control derivatives separately. These polynomials
fit the box. For two points differing in at least two coordinates,
$K=1$ also works. For derivative $j$ take the factor in a
separating coordinate other than $j$. Adjust the gradient of a
single value factor with these derivative polynomials. Condition
(1) still holds, with rank reserve four at $K=1,m=2$. At two
points differing in only one coordinate this last interpolation
can fail. The value and derivative along that line have only
three real scalar Fourier parameters.

At fixed nonzero value $u$, each of the three gradient components
is $2\operatorname{Re}(u^*\partial_i U)$. On a bounded derivative
set the volume for all three to be smaller than $\delta$ in absolute
value is at most $C\delta^3/|u|^3$. This is integrable in six real
value dimensions. The joint probability at $m$ sites is thus
$O_K(\delta^{3m})$, uniformly on compact admissible site families.
There is no independence hypothesis.

At fixed cutoff the Hessian of $\rho$ and the time derivative of
its gradient are bounded on the compact level for a smooth flow.
A net of possible translated sites at spacing $\delta$ therefore
detects maxima up to distance $\delta$ by small gradients. This
gives the following upper bounds for existence, including arbitrary
additional peaks.

| Requested configuration, with positive minimum separation | At one time | At some time in a fixed bounded interval |
| --- | --- | --- |
| Two maxima with fixed admissible displacement up to $\delta$ | $O_K(\delta^3)$ | $O_{K,T}(\delta^2)$ |
| A prescribed triangle up to translation, rotation, bounded positive scale and errors $\delta$, $K\ge3$ | $O_K(\delta^2)$ | $O_{K,T}(\delta)$ |

The first net costs three powers, the second seven (three for
translation, three for rotation and one for scale). A time net
costs one more. Take countably many compact ranges for arbitrarily
small positive separations or unbounded observation times. Thus
exact occurrences have probability zero, even along the trajectory.
For example an exact regular Kelvin Voronoi neighborhood with
distinct sites forces a fixed triangle shape, since each neighbor
is the reflection of the center across its common face. Periodic
duplicates of the same site must be excluded from that argument.
For an axis-aligned BCC pattern with $n$ periods, the diagonal
displacement $(\pi/n)(1,1,1)$ already suffices, including $n=1$.
A deformed cell with the same incidence has no such exact constraint.

There is a sharpness criterion. Suppose two strict nondegenerate
peaks at the required displacement occur at a regular preparation
where their first jets are free on the level. Nearby peaks move
by the inverse Hessian times the negative gradient variation.
Their displacement has rank three since at positive values the
gradients can be changed independently. Smooth positive volume
in these coordinates gives a matching lower bound $c_K\delta^3$
at one time. For constructing a witness one can use the BCC mode
$$
 f=\cos(n x)\cos(n y)+\cos(n y)\cos(n z)+\cos(n z)\cos(n x)
$$
with a small positive amplitude on a constant background. Its
two aligned corners per period have Hessian $-2n^2 I$.

### The signed observable on an imposed grid

Put $a=\pi/(2n)$ in angular units. Use the three words $P,R,R'$
of the earlier test at this spacing with fixed anchor, $n\ge2$.
They use a common vertex $A$. Read the planes perpendicular to
the complex ray, multiplying unitary polar factors of consecutive
frame overlaps. For a unitary loop $W$ use $v(W)=q_0 q$ when
$W=e^{i\phi}(q_0 I+i q\cdot\sigma)$ with real unit quaternion
$(q_0,q)$. The ambiguity in the sign of the lift cancels. Write
$S_-$ for the negative part of the determinant of these three
rows in the given order. The area determinant is positive.
Use any measurable unitary completion at exceptional samples.

At fixed $K$, write $r=|U(A)|$. The value density bound gives
$\Pr(r<x)\le C_K x^6$. If $r>C_K' a$, rotate the ray at the base
to the last coordinate. Dividing the transverse components by
the longitudinal coordinate on the patch gives chart and linear
sizes $T=O_K(a/r)$ and Taylor error $R_0=O_K((a/r)^2)$, by bounded
first and second derivatives and an upper bound on $r$. Increase
$C_K'$ to meet $T\le1/20,R_0\le1/400$. Equation (3) of the earlier
test bounds $S_-$ by $3d(6T^2+d)^2$ with $d=180T^4+12TR_0$.
Thus it is $O_K((a/r)^7)$ there and at most $1/8$ elsewhere.
Summing dyadic shells starting at $C_K'a$ costs $O_K(a^6)$
because $\sum_{j\ge0}2^{-j}<\infty$. Both loss of this chart
control and the negative mean are bounded by $C_K a^6$.

The mean has this exact order if on the level the anchor value
and derivative are free near a simple node with derivative
$c (u_1+u_2+u_3)e_3$ on displacements $u$, $c>0$. Here simple
means a nonzero linear term. In an open neighborhood choose value
$-5ac e_3/2$ to tolerance $\epsilon a$ and add derivative
$c\lambda(u_1+i u_2,u_3,0)$ to tolerance $\epsilon$, for a
sufficiently small fixed $\lambda>0$ and then small $\epsilon>0$.
In graph units the limiting chart at offset $u=p-A$ is
$$
 \lambda(u_1+i u_2,u_3)/(u_1+u_2+u_3-5/2).
$$
No denominator vanishes at a vertex. For each word replace $u$
by $u/(\sum u_i-5/2)$ in its oriented area sum. The three rows
are multiplied respectively by $12/5,4/25,-52/135$. The linear
chart basis $(e_1,i e_1,e_2)$ in the plane has curvature determinant
one. Thus the signed leading term in $\lambda$ is
$-3328\lambda^6/625$ with error $O(\lambda^8)$ by the polar
expansion, irrespective of the denominator signs. The open
neighborhood keeps a strictly negative value uniformly for small
$a$. Its volume is bounded below by a constant times $a^6$.
For actual chart failure use instead a positive anchor $ac\lambda e_3$
and the same derivative. At offset $(0,1,-1)$ the limiting ratio
has norm $\sqrt2$, also stable. These are separate lower witnesses.
All constants in this section may depend on the cutoff.

### A uniform array test without a specified probability law

Assume only
$$
 \langle |U|^2\rangle\ge m_0>0,\qquad
 \sum_k (1+|k|^2)^2|\widehat U(k)|^2\le B^2.                       \tag{2}
$$
No cutoff, phase alignment or choice of ensemble enters the constants
below. On the imposed Kelvin grid take one square $P$ per conventional
period, translating by $4a\,j$ for $j$ modulo $n$ in each direction.
Compare each to the next square in the first coordinate direction.
These two squares have no common edge for $n\ge2$. Use
$$
 w(W)=\sqrt{1-|\operatorname{tr}W/2|^2}=|q|.
$$
This is invariant under independent central phases. There are
$c,C>0$ depending only on (2) and the stencil such that for all
large $n$ **at least** $cn^3$ pairs obey
$$
 w(P_j),w(P_{j+e_1})\le Ca^2,\qquad
 |w(P_j)-w(P_{j+e_1})|\le Ca^3.                                  \tag{3}
$$
One may complete undefined edges elsewhere arbitrarily. The
conclusion holds even if the grid origin depends on the field.

Indeed the shell $\|k\|_\infty=l$ contains $24l^2+2$ modes. By
Cauchy-Schwarz, splitting at $l=1/|h|$ with multipliers bounded by
$\min(2,\sqrt3 l|h|)$, (2) gives a uniform $1/2$ Hoelder bound.
There is a ball of fixed positive radius with $|U|\ge\sqrt{m_0}/2$
by the maximum and this modulus. A concentric smaller ball contains
a fixed positive fraction of the grid for all large $n$.

For one or two differences in fixed offsets $a u_i$ let
$M_s(k)=\prod_{i=1}^s(e^{ia k\cdot u_i}-1)$. On any translated
grid the mean square of this difference is at most
$$
 B^2\max_{\ell\bmod n}
 \sum_{k\equiv\ell\bmod n}\frac{|M_s(k)|^2}{(1+|k|^2)^2}
 \le C B^2 a^{2s},\qquad s=1,2.                                  \tag{4}
$$
Discrete Parseval groups aliases before Cauchy-Schwarz. For the
representative in the centered half-open cube use $|M_s|\le C(a|k|)^s$.
Every shifted representative with shift $n j$, $j\ne0$, has norm
at least $n\|j\|_\infty/2$. Their total costs $O(n^{-4})$ by the
shell count and $|M_s|\le2^s$. This handles unresolved wavelengths.
Markov's inequality with a large fixed constant leaves at least
half the guaranteed fraction with all required first differences
$O(a)$ and mixed second differences $O(a^2)$.

On such a pair take the first base as common ray chart. Both sets
of coordinates $z_i,z'_i$ are $O(a)$ and $z'_i-z_i=d+O(a^2)$
for a common $d=O(a)$ by bounded second derivatives of the chart
map on this nonzero patch. In the polar expansion the leading
loop term is $\sum(z_i z_{i+1}^*-z_{i+1}z_i^*)/2$ with error
$O(a^4)$. A common translation cancels in a closed sum. Hence the
two vectors $v$ differ by $O(a^3)$ and have norm $O(a^2)$.
The matrices are near identity, so $w$ is small and
$|v|=w\sqrt{1-w^2}$ has a Lipschitz inverse there. This proves
(3) even at vanishing curvature.

The cubic scale for individual pairs is attainable in (2). For
$n$ divisible by four use a global chart $(z,0)$ at last component
one with $z=\sin y+i(\sin t+k^{-2}\cos(k(x+t)))$, $k=n/4$,
where $t$ is the third spatial angle. Base the first square at zero.
In its imaginary coordinate the perturbation at the two opposite
vertices $t=\pm a$ has difference $-2k^{-2}\sin(kx)\sin(ka)$.
Only this difference enters the area since the other diagonal
has real length $\sin(2a)$. Translation by $4a$ changes $\sin(kx)$
from zero to one. The leading magnitude of the difference of $w$
is $\sin(2a)k^{-2}\sin(ka)$ up to $O(a^4)$ by the skew projection
and the fixed sign of the main area. Here $ka=\pi/8$. In particular
the coefficient after division by $a^3$ is $128\sin(\pi/8)/\pi^2$.
In this chart the nontrivial overlap phase on an edge is the
argument of $1+z_i\bar z_j$. Taking the square root of the trace deficit gives
$|\sin(\sum\arg(1+z_i\bar z_j)/2)|$ for $w$. The factor one half
here cancels the two in the opposite-vertex difference. This
corrects a factor in a preliminary calculation before the first
public edition. The cubic order is unchanged. This example
tests the norm class and does not assert a sharp statistical threshold.

### If the sites themselves move

A version requiring only bounded displacements is useful. Suppose
a fixed fraction of a grid of $n^3$ boxes has a local peak
(maximum on a ball of radius $\alpha a$) within $A a$ of its
assigned center. Here $\alpha,A$ are fixed positive constants.
Measure contrast as the drop from the peak to a specified lower
point at distance at most $A a$, or the largest such drop.
Under (2) the sum of squared contrasts is at most $C a$.
In particular their root mean square is $O(a^2)$.

Here are details independent of any sampling theorem. The scalar
$\rho$ has uniformly bounded $H^2$ norm. In Fourier convolution
split $1+|k+l|^2$ between twice the two input weights, then use
the $\ell^1$ bound on unweighted coefficients by Cauchy-Schwarz.
On each enlarged cube of side a fixed multiple of $a$ subtract
the affine function matching average and average gradient.
The uniform residual is at most
$C a^{1/2}\|D^2\rho\|_{L^2(\text{cube})}$. To see this, rescale
to a unit cube, apply Poincare twice and bound the supremum by
the second-order Sobolev norm. The latter bound follows also by
extending across each end with $3f(-x)-2f(-2x)$ in inward
coordinates for a short distance. Values and first derivatives
match. Apply a fixed smooth cutoff, periodize and use the same
Fourier absolute sum. The affine slope times $\alpha a$ is at most
twice the residual by comparing the peak with the point a radius
away in the uphill direction. Hence the drop is at most a fixed
multiple of the residual. Squaring and summing proves the assertion
by bounded overlap. This requires an actual ball of maximality.
A bare critical point need not satisfy that hypothesis.

If instead the **vertices of the imposed graph** move by at most
$A a$ from their grid positions, the same affine subtraction on $U$
shows that a fixed fraction of the squares in the nonzero ball
still have $w\le Ca^2$. Indeed the squared oscillation per cube
is bounded by a constant times
$a^{-1}\|\nabla U\|_2^2+a\|D^2 U\|_2^2$ on that enlarged cube,
including its average slope. Summed over the grid and divided by
$n^3$ this is $O(a^2)$. Apply Markov's inequality within the
guaranteed fraction and use the small-chart polar expansion.
This conclusion allows state-dependent displacements with fixed
labels. It requires neither a lower bound on edge lengths nor a
Taylor approximation to the field at a nodal point. The sharper
neighbor difference in (3) used equal translated stencils.

### A conditional Wilson estimate through time refinement

Take a finite periodic spatial lattice with $SU(2)$ Wilson face
scores equal to a nonnegative coupling times the real half-trace.
Use the true stationary strip of the symmetric transfer with its
Perron eigenvalue and positive endpoints. In temporal gauge, pin
one spatial edge at times $-L,L$ and all other columns. At the
free sites $q_i$ of this edge the density relative to product
probability Haar on the unit three-sphere is proportional to
$$
 \exp\left(t\sum_{i=-L}^{L-1}q_i\cdot q_{i+1}
             +\sum_{|i|<L} h_i\cdot q_i\right),\qquad |h_i|\le b.
$$
Each incident face contains the edge once. Hence $b$ can be the
sum of its incident spatial coefficients, one square and two
hexagons here. The time coefficient is $t\ge0$. The central
spatial factor occurs once. Conditioning removes the fixed
Perron endpoints and the global normalization. The stationary
law permits any positive integer $L$.

Let $p$ be the conditional central density and put
$$
 J_L=2t/L+b(2L^2+1)/(3L).
$$
For unit imaginary quaternion $u$ left-multiply column entry $i$
by $\exp(\pm u\theta f_i)$ with $f_i=1-|i|/L$. Endpoints are
unchanged. In the mean of opposite log scores each temporal
inner product gains a cosine of the angle difference and each
local field term a cosine of its angle. Using $1-\cos x\le x^2/2$,
$\sum (\Delta f)^2=2/L$ and $\sum_{|i|<L} f_i^2=(2L^2+1)/(3L)$,
the arithmetic-geometric mean and Haar invariance yield
$$
 p(e^{u\theta}y)+p(e^{-u\theta}y)\ge 2e^{-J_L\theta^2/2}p(y).
$$
Integrating directions and radii up to $r=(1+J_L)^{-1/2}\le1$
gives $p(y)\le C r^{-3}\int_{B(y,r)}p(z)\,dz$, since normalized
ball volume is $(2/\pi)\int_0^r\sin^2 x\,dx\ge c r^3$.

At fixed other links a loop using this edge once is an isometry
of its quaternion, allowing inversion. For any interval $I$
of length $\delta$ in $[0,1/2]$, the Haar volume of
$\{w\in I\}\cap B(y,r)$ is at most $C\delta r^2$. Project onto
the three imaginary coordinates on both hemispheres. The density
is bounded for $w\le1/2$, the projected ball has radius at most
$r$, and each sphere of radius $w$ meets that ball in area at most
$4\pi r^2$ (use the full sphere for $w\le r$ and the smaller cap
otherwise). Integrating the local bound for $p$ and interchanging
integrals proves
$$
 \Pr(w\in I\mid\text{exterior})\le C\delta\sqrt{1+J_L}.             \tag{5}
$$
Using a ball instead of an annulus gives $C x^3(1+J_L)^{3/2}$
for $w\le x\le1/2$. Replacing the annulus by a ball of radius
$\delta$ would in general be false.

In each pair condition on a private edge column of the first
square, with the second square fixed. Apply (5) with width at
most $2Ca^3$, restricted to $w\le Ca^2$. Sum probabilities and
use Markov's inequality on the fraction of good pairs. The event
in (3) has Wilson probability at most
$$
 C' a^3\sqrt{1+J_L}.                                                \tag{6}
$$
This needs no independence across pairs. In particular if
$J_L=o(a^{-6})$ for some choices of $L$, total variation distance
(supremum over measurable events) between the two laws of the
**arrays of sizes** tends to one. The event depends on resolution.
This says nothing about singularity of any particular continuum
limit on a fixed space of observables. For $b>0$ choose
$L=\max(1,\lceil\sqrt{t/b}\rceil)$, giving $J_L\le b+3\sqrt{tb}$.
For $b=0$ take $L\ge1+t$. Thus $t=\tau/\Delta,b=\Delta G$ with
fixed finite $\tau,G$ and bounded original time step $\Delta$
is covered uniformly. Spatial and temporal spacings need no
common clock. No convergence of the time process is needed.

For the displaced vertices keep the Wilson graph and coefficients
under the same conditional assumptions. Use the single-loop ball
estimate and Markov's inequality instead. The probability of
the corresponding positive fraction is $O(a^6(1+J_L)^{3/2})$.
Separation therefore persists for $J_L=o(a^{-4})$. This argument
compares the induced array to a fixed Wilson law, or a mixture
of Wilson laws with the stated uniform bound. Wiring changes or
conditioning a Wilson law on an event involving its links are
outside this argument.

For the signed mean one can also keep a positive lower bound at
bounded $\tau G$ when $t\ge1$. Put $L=\lceil6t\rceil$. The
normalized free column kernel has harmonic multipliers
$I_{j+1}(t)/I_1(t)$ from the normalized character integral.
For consecutive ratios $r_m=I_{m+1}/I_m$ the tilted spherical
coordinate has positive variance
$1-r_m^2-(2m+1)r_m/t$, by integrating its density proportional
to $e^{tx}(1-x^2)^{m-1/2}$. Thus $r_m\le(1+(m+1/2)/t)^{-1}$.
Degree $j$ contributes at most $(j+1)^2(2/5)^{6j}$ to the
absolute kernel deviation after $L$ steps by the projection
kernel diagonal. The sum for $j\ge1$ is below $1/60$.
Integrate the two interiors and retain the central field once.
The density relative to Haar is bounded below by
$d=(59/61)^2 e^{-2(2L-1)b}$. For $t<1$ one may use
$d=e^{-2(2t+b)}$ at $L=1$. Integrate a private edge of each
of the three words successively. Haar then gives independent
loops under the reference integrals. The mean of $|q_0 q|$
is $1/\pi$, and independent unit directions have mean absolute
determinant $\pi/8$ by two spherical integrations. Sign symmetry
gives $\mathbb E S_-\ge d^3/(16\pi^2)$. The fixed-cutoff field
upper bound therefore separates the signed means too.

## Adopted results

The regular joint law gives the stated peak and signed upper
bounds under (1), with matching powers under explicit submersion
conditions. The separate array estimate (6) applies to every law
satisfying (2), even if it is singular. The additional Wilson
smoothing estimate uses the fundamental $SU(2)$ action. A mere
choice of a weak subgroup in a larger matter theory supplies
no such conditional column.

Run `python -B checks/peak_law.py` with Python 3.11+ beside
the earlier programs. Exact checks include the five jet ranks
$8,7,8,11,12$, the oriented area ratios and 64 tent lengths.
Floating checks include both polar signs, 12 translated alias
tests, four cubic probes and 64 opposite column rotations.
These are tests of finite identities. The density, covering,
uniform estimates and limiting conclusions use the proofs above.

## Limits and pending checks

Conditional volume need not describe a prepared ensemble, and an
exact metric event differs from a stable neighborhood of incidence
types. The constants for peak incidence and the signed mean are
for fixed $K$. Only (2)-(6) give the cutoff-independent comparison.
Overlap failures outside the guaranteed patch do not determine
the answer. Changing the reading, smoothing the Wilson fields,
losing the vector floor, allowing the norm budget to grow or
changing the spatial geometry requires new checks. Neither the
existence of physical cells nor microscopic gauge dynamics, a
standard model spectrum, continuum construction or a mass gap
follows. External review and formal verification are pending.
