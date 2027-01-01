# Three simple loops distinguish Wilson transport from arbitrary phases

Take two adjacent spatial faces and the simple outer boundary of
their union. Three real numbers from these short loops can distinguish
stationary SU(2) Wilson fields from **any** law of commuting phase
links. The joint test is quantitative at all finite couplings.
At small incident coupling even the three separate marginal laws
suffice, with no simultaneous observations. The statements concern
distributions and errors at fixed lattice spacings.

## Setting and conclusions

Use the finite [Kelvin or cubic Wilson construction](kelvin-cells.md).
Space is periodic with $n\ge2$ conventional Kelvin periods per axis
or $n\ge3$ cubic ones. There is one additional Euclidean time direction,
with original step $a>0$. Use probability Haar on continuous SU(2)
links, the gauge-invariant row and the symmetric transfer operator
divided by its true Perron value, with its positive vacuum at both
ends of a stationary cylinder. Write $W$ for the real fundamental
half trace. Face costs are $s_d(1-W)$ for spatial size $d$, and
$t(1-W)$ on time strips. All couplings are finite and dimensionless,
$s_d\ge0$, $t>0$. The incident bound for a spatial link is

$$
 B=2t+s_4+2s_6\quad\text{(Kelvin)},\qquad
 B=2t+4s_4\quad\text{(cube)}.
$$

Use a pair of faces sharing exactly one edge and only its endpoints
as common vertices. In either mesh, the faces incident at an edge
have this property in the stated range. Indeed in the infinite
tiling they are convex and intersect precisely at that edge. In the
Kelvin tiling each edge is the meeting of three cells, with one square
and two hexagons. Two of the three faces belong to a common convex
cell. In the cubic tiling coplanar neighbors also meet only along
the edge. The union lifts without further vertex identification.
In the Kelvin coordinates of the construction, a face has coordinate
span at most 4, and for a hexagon at most 3 (its coordinates have
fixed signs relative to its cell center). With at most one square
the span is at most 7, less than the minimum torus period 8.
For cubes the span is at most two unit spacings. The three perimeters
are $(4,6,8)$ or $(6,6,10)$ on Kelvin and $(4,4,6)$ on cubes.

Call the based face products $A,D$. Orient them to traverse their
common edge in opposite directions. Start $A$ with this edge and
end $D$ with its inverse, so cyclic cancellation gives the outside
trace. At the same time and location record

$$
 x=W(A),\qquad y=W(D),\qquad z=W(AD),\qquad
 F=1-x^2-y^2-z^2+2xyz .
$$

For the comparison take genuine phase links with inverse on reversal,
product along a path and the cosine of the total phase for each loop.
They may be arbitrarily correlated, sampled from a mixture, measured
in a selected ensemble or given new weights. They give $F=0$
identically. For Wilson, $0\le F\le1$ and, with
$C_B=(1+B/2)(2+B)$, we obtain

$$
 \mathbb E F\ge \frac{6}{(4+B)^2},\qquad
 \Pr(F\le u)\le\min(1,C_B u)\quad(u\ge0).
$$

These bounds hold even conditionally on all other links except
one private edge of each face, at an interior time. In particular
the exact joint laws are mutually singular at every finite budget.
For comparison the earlier commutator expectation bound gives only
$(3/8)e^{-4B}$ for the mean of $F$. The new mean bound agrees at
zero and improves it for $B>0$.

If $B\le4/5$, take $r(w)=4w^2-1$ and $q(w)=r(w)(r(w)-11)$.
There is also a comparison requiring only second and fourth moments
of the individual traces,

$$
 \frac13\sum_{w=x,y,z}\mathbb E q(w)
 \begin{cases}
 \le0 &\text{for phases},\\
 \ge373/1875 &\text{for Wilson}.
 \end{cases}
$$

This second test applies to estimates of three marginals of the same
system. Arbitrary independent choices of three different underlying
states would invalidate its phase premise.

## Sources and scope

* [Watson](https://arxiv.org/pdf/hep-th/9311126#page=5), Eqs. (12)–(15),
  gives SU(2) trace coordinates in vector notation.
  [Matheus](https://www.numdam.org/item/10.5802/tsg.365.pdf#page=3),
  Proposition 1.1, gives the classical commutator formula with full
  traces. We rederive it with half traces and identify three simple
  paths. No dynamical result about a character variety is used.
* [Baringhaus and Grübel](https://arxiv.org/pdf/2301.03870#page=7),
  Theorem 2(a), treats a spherical beta mixture for the von Mises–Fisher
  law. We use a different expansion for squared projections of ranks
  two and three and prove its coefficients below.
* The [single-face estimates](wilson-moments.md) and the earlier
  [cell comparison](kelvin-cells.md) give the conditional setting
  and reference bounds. The single-face test assumed nonnegative
  phase couplings. Here there is no sign assumption on the phase law.
  Searches also considered Haar commutators, lattice loop constraints,
  Gram determinants and angular mixtures. No claim of priority is made.

## Verification

### Trace algebra

Write unit quaternions as $A=(x,v)$ and $D=(y,w)$. Then
$z=xy-v\cdot w$ and
$$
 F=(1-x^2)(1-y^2)-(z-xy)^2
   =|v\times w|^2=\tfrac12(1-W(ADA^{-1}D^{-1})).
$$
For the last equality the quaternions $AD$ and $DA$ differ by
$(0,2v\times w)$ and their inner product equals the commutator
half trace. Conversely every triple in $[-1,1]^3$ with $F=0$
is realized on this patch by phases. Choose angles with cosines
$x,y$ and choose the sign of the second sine to give $z$.
When either sine vanishes $z=xy$ is forced. Each face has a
private edge that can set its angle. This proves the local converse,
with no simultaneous extension claimed for an entire lattice.

### A conditional projection estimate

Fix a stationary slab with the row of interest in its interior.
Expand the temporal Haar integral at each strip. Conditioning on
everything except one spatial link leaves the two endpoint vacuum
factors and all transfer denominators independent of that link.
The two half spatial weights combine to one. Each incident trace
is a linear form with unit coefficient vector in the quaternion
coordinates. Any one of our simple loops using the link once has a
product obtained by an orthogonal transformation of that link.
Thus its conditional quaternion $Q$ has density proportional to
$\exp(\rho b\cdot Q)$ on the unit three-sphere with $|b|=1$ and
$0\le\rho\le B$. The direction can depend on all the fixed data.

Let $P$ be the squared projection of $Q$ onto any fixed $k$-plane,
$k=2,3$. Put $a_1=k/2$, $a_2=(4-k)/2$. Under Haar, $P$ has beta
law with these two parameters by normalizing four independent
standard Gaussian coordinates. Directional components in the two
subspaces are independently uniform conditional on $P$. Expand
the exponential. Odd terms integrate to zero in any statistic of
$P$. The even term of order $2l$ gives a nonnegative mixture with

$$
 w_l=\frac{(\rho/2)^{2l}}{l!(l+1)!},\quad
 \Pr(N=l)=w_l/\sum_jw_j,\quad
 J\mid N=l\sim{\rm Binomial}(l,p),\quad
 P\mid l,J\sim{\rm Beta}(a_1+J,a_2+l-J),
$$

where $p$ is the squared projection of $b$ onto the same plane.
Indeed at degree $2j$ in the first component its spherical moment is
$(1/2)_j/(a_1)_j$ times $P^j$, using rising factorials. The second
contributes $(1/2)_{l-j}/(a_2)_{l-j}$ times $(1-P)^{l-j}$. Beta
integration cancels both denominators and leaves $(2)_l$ in the
denominator. The binomial expansion now gives the displayed weights,
also at $p=0,1$ by continuity. The series is absolutely convergent.

The consecutive weight identity gives $\mathbb E[N(N+1)]=\rho^2/4$,
hence $\mathbb E N\le B/2$. Jensen's inequality yields
$$
 \mathbb E P\ge\mathbb E\frac{a_1}{2+N}\ge\frac{k}{4+B}.
$$
For $k=2$, the beta variable with $J=0$ is smallest in stochastic
order for fixed $l$. One can use successive order statistics of
$l+1$ uniforms for parameters $(1+J,1+l-J)$. Its distribution
function is $1-(1-u)^{l+1}\le(l+1)u$ on $[0,1]$ at $J=0$.
For $k=3$, the beta inverse moment is $(1+l)/(1/2+J)$.
It follows that
$$
 \Pr(P_2\le u)\le(1+B/2)u,\qquad
 \mathbb E[1/P_3]\le 2+B .
$$

With $D$ fixed, use one private link of $A$ and the imaginary plane
perpendicular to $w$. Then $F=|w|^2P_2$. The exceptional $w=0$
has probability zero by conditioning on the private link of $D$.
Now integrate the bounds using $|w|^2=P_3$ for $D$, conditioning
on the private link of $A$ and the remaining data in this second
application. This is iterated expectation over the two one-link
conditionals. It needs no independence of staples. In the independent
Haar case the two factors have means $3/4$ and $1/2$. Also
$\Pr(F\le u)/u\to 2$ at zero by dominated convergence since the
second factor is conditionally uniform and the inverse moment of
the first is 2. Spatial weights zero give this equal-time law at
any fixed $t>0$.

### Errors and many pairs

Each of the three partial derivatives of $F$ has absolute value at
most 4 on the cube. For every coupling of the Wilson and phase
triples the expected sum of the three absolute differences is at
least $3/[2(4+B)^2]$. The chance that all three errors are at most
$\delta$ is at most $\min(1,12C_B\delta)$. When both instruments have
uniform absolute error $\delta$, the event that the recorded $F$
exceeds $12\delta$ is impossible for phases and has Wilson probability
at least $1-24C_B\delta$. Clip to the physical interval first.
For an approximately multiplicative phase model with an underlying
exact triple within error $\eta$ per coordinate, add $\eta$ to its
instrument error.

There are $72n^3$ such face pairs on Kelvin and $18n^3$ on cubes,
by choosing two incident faces at each edge. Greedily select a maximal
edge-disjoint family. Each of the at most eleven edges of a patch
lies in at most $4\cdot6\cdot3=72$ patches, by choosing a face
through it and the second face at one of that face's edges. The
family thus has size $M$ at least the total divided by 792. In
any predetermined order the conditional probability of
$F>1/(2C_B)$ given the earlier outcomes is at least $1/2$, since
they use neither private link of the next patch. For the number $S$
of successes this gives $\mathbb E[3^{-S}]\le(2/3)^M$ by iteration.
Thus
$$
 \Pr(S\le M/4)\le(2\,3^{-3/4})^M .
$$
No factorization of the field or spatial mixing rate is assumed.

### A test from separate marginals

Write the phase triple as cosines of $\alpha,\beta,-\alpha-\beta$.
Let $u,v,w$ be the exponentials of twice these three angles, with
$uvw=1$, and $R+iI=u+v+w$. Then
$$
 \sum r=3+2R,\qquad \sum q=2(R^2-I^2-11R-12).
$$
The first is affine and the second harmonic in $R,I$. Their extrema
over the compact image relevant to the two inequalities occur at its
boundary by the maximum principle. Every boundary value has two
equal phases among $u,v,w$. Indeed the two derivatives are proportional
to $i(u-w)$ and $i(v-w)$, independent over the reals unless two
points coincide, since a line intersects a circle at most twice.
At equal doubled phases the three squared cosines are, up to
permutation, $s,s,(2s-1)^2$. Direct substitution gives
$$
 \sum r=(4s-1)^2,\qquad
 \sum q=8s(2s-3)(4s-1)^2\le0.
$$
This proves $\sum r^2\le11\sum r$. The factor 11 is attained at
$s=0$ with positive denominator. At $s=1/4$ all second moments
can individually match the Haar value $1/4$ exactly. Mixing with
uniform even sign flips of the three cosines also matches their
zero means and third moments. Hence checking through degree three
in separate marginals cannot distinguish the independent Haar
benchmark. Degree four suffices.

For SU(2) let $U_j$ be the degree $j$ character, with
$U_j(\cos\theta)=\sin((j+1)\theta)/\sin\theta$. Here $r=U_2$ and
$q=1-10U_2+U_4$. For each of the three simple loops the single-link
argument of the [moment proof](wilson-moments.md) gives
$|\mathbb E U_{2j}|\le(2j+1)(B/2)^{2j}/(2j+1)!$.
Indeed after rotating the tilt to the identity its degree $2j$
Fourier multiplier is $I_{2j+1}(\rho)/I_1(\rho)$, bounded termwise
by the factorial ratio. The same proof works for the outer boundary
since the observed link occurs exactly once. Consequently
$$
 \mathbb E q\ge 1-5B^2/4-B^4/384
   \ge 373/1875 \qquad (B\le4/5).
$$
The derivative of $q$ is $64w^3-104w$, with magnitude at most 52
on the physical interval. This gives a sufficient separation under
individual absolute readout errors whose two bounds sum to less
than $(373/1875)/52$.

## Adopted results

The classical trace formula, incidence and single-link character
estimate supply inputs. The bounds above quantify a three-loop
test with volume-independent errors, a lower tail, many simultaneous
patches and a separate marginal test. The [program](../checks/wilson_three_loops.py)
uses the two earlier Python modules. It checks periodic geometry,
exact rational quaternion identities, beta weights, angular and
polynomial Haar integrals and adversarial phase examples. The
analytic bounds for arbitrary couplings and volume require mathematical
review.

## Limits and pending checks

The observation map and the common phase composition rule matter.
Three unconnected random variables or a different function for each
path need not obey this constraint. The marginal bound at $B=1$
from this estimate is negative, which leaves that test open there.
The joint test still applies. Neither test identifies the microscopic
origin of transport. No spectral gap, continuum existence, uniform
bound for diverging budgets, independent peer review or formal proof
is asserted.
