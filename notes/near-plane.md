# What two equal density patterns can hide on a Kelvin lattice

A body-centered set of peaks fixes its Euclidean Voronoi cells. It
leaves another question open. Do two loops on their edges act in the
same way when their order is interchanged?

For scalar components even in each coordinate the answer is yes for
every common reversible rule on the sampled edge profiles. With fewer
reflections it can be no, even at **identical pointwise density** and
with the **same rule**. We give an explicit pair and explain why the
resolution of a second field matters. All transport prescriptions in
this note are tests. No microscopic transport law is postulated as a
consequence of the geometry.

## Sources and scope

* [Pilot, section 3](https://www.scirp.org/pdf/jhepgc_2181695.pdf#page=15)
  compares a proposed vacuum length with a Kelvin cell calculation.
  We checked equations (3-12) to (3-27) against explicit sampling laws
  below. Only the geometric question is used. For context on the
  dependence of chord problems on sampling, see
  [Shukla, introduction](https://arxiv.org/pdf/1908.06608#page=1).
* [Nahum and Chalker, Fig. 3](https://arxiv.org/pdf/1112.4818#page=6)
  give an earlier use of this skeleton. We reconstruct its incidence
  and use different field and link rules.
* [Sjoqvist, Kult and Aberg, pp. 3-4](https://arxiv.org/pdf/quant-ph/0607198#page=3)
  discuss ordered polar factors. [Ruseckas et al., pp. 1-2](https://arxiv.org/pdf/cond-mat/0503187#page=1)
  study an effective non-Abelian potential with a degenerate dark
  subspace and varying laser couplings. A prescribed projected
  connection and dynamical gauge links require different inputs.
* [Wang et al., pp. 1-2](https://arxiv.org/pdf/1006.5148#page=1)
  discuss plane and stripe phases in another spinor model.
  [Radzihovsky, Weichman and Park, pp. 9-10](https://arxiv.org/pdf/0711.0425#page=9)
  discuss conversion between atoms and molecules. A term involving
  the real part of a conjugate charge-two amplitude times a squared
  charge-one field locks a relative phase by maximizing a cosine.
  We use no phase diagram, material identification or dynamics from
  those papers.
* [Ganzburg, Eq. (1.5)](https://arxiv.org/pdf/1901.04400#page=4)
  gives the $L^2$ to supremum constant for Fourier polynomials.
  The instance here follows directly from counting and Parseval.

The geometry and Wilson conventions extend [the cell comparison](kelvin-cells.md)
and [the quotient observables](quotient-loops.md). Time is
untouched. These are equal-time tests at fixed spatial scales.

## Verification

### Which length is being averaged?

Use straight regular truncated octahedra of edge $L$. In units
$L/\sqrt2$ take the signed permutations of $(0,1,2)$, centers
$4\mathbb Z^3$ and their translates by $(2,2,2)$. The inequalities
$|x_j|\le2$, $\sum |x_j|\le3$ give the face planes. Pyramids from
the center give $V=8\sqrt2 L^3$. The area is $S=(6+12\sqrt3)L^2$.

For an isotropic flux of stationary lines, weight oriented crossings
by the positive normal component. The integral over the entering
hemisphere is $\pi$ per unit area. The square crossing fraction is
$6/(6+12\sqrt3)=0.224009\ldots$. In the indexed equations (3-15)
and (3-16) the displayed decimal probabilities sum to $1.020$.
More importantly, after joining on a square there remain ten squares
**and sixteen hexagons**. After joining on a hexagon there remain
twelve squares **and fourteen hexagons**. Equation (3-17) counts only
the first kind in the first case and the second kind in the second.
The outer areas in units of $L^2$ are $10+24\sqrt3$ and
$12+21\sqrt3$. No convex weighting of these yields $30.465$.

A direct crossing experiment avoids a convexity assumption on a
glued pair. Average over a typical face crossing along a stationary
line in the periodic tiling. For each direction the integral of
the distance to the next exit over incoming projected area is $V$,
by slicing a convex cell into segments. Integrating directions gives
$4\pi V/(\pi S)$ for the next segment. Reversal gives the same mean
backward. Thus the two successive full segments together have mean
$$
 8V/S\simeq3.379166956 L .
$$
No independence of lengths is used. A cube gives $4L/3$ by this
experiment. Conditioning on a chosen kind of face or starting from
a uniform interior point changes the law.

Equation (3-25) instead displays a directional average. Literal
parallel faces do not specify a distance in a generic direction.
For the natural extension by parallel supporting planes the result
for **one** cell is $3L$. Indeed, take the six unoriented unit
edge directions $g=(e_i\pm e_j)/\sqrt2$ for $i<j$. The sum of the
six centered line segments of length $L$ has exactly this cell as
its convex hull. In the original coordinates the 64 endpoint sums
obey the face inequalities and include all 24 vertices, as the code
checks. The width is $L\sum_g |g\cdot u|$ and each absolute cosine
has spherical mean $1/2$. For the union with a translate by $v$,
support width adds $|v\cdot u|$, hence the mean is
$3L+|v|/2$ with $|v|/L=2\sqrt2$ or $\sqrt6$. An individual pair
also loses full octahedral symmetry. A cube has mean width $3L/2$.
These calculations give no deduction of a unique geometry from
$3.13L$. They do not test a separately specified material model.

### A symmetry test that uses the whole edge

Use the unit conventional torus with angular coordinates $\theta_j$.
An integer coordinate $j$ on the graph means angle $\pi j/2$.
Take the periodic lift for cells. There are 12 vertices, 24 edges,
14 faces and two centers per box. Even in one box our two loops
have distinct vertices on each boundary and one common edge. We
check this small quotient explicitly. A crossing counts one passage
between cells even if both centers have other adjacent images. We use no spectral theorem
for short periods.

Let a list of scalar fields, real or complex, be periodic on the
box. Assign a unitary to the ordered fields at an edge's two ends,
or to their full profiles along that straight edge. Use the same
function everywhere in a common frame and inverse on reversal.
An independent frame at each site only conjugates based loops
together. Explicit direction labels, rotating components or
extra link variables need separate tests.

Suppose each coordinate reflection leaves all these fields unchanged.
The absolute residues of a vertex are a permutation of $0,1,2$.
Neighbors exchange $0,1$ or $1,2$. These transpositions give a
six-cycle. Every directed edge with the same ordered folded ends is
a reflected translate of every other such edge. Each moving coordinate
has a unique unit step after choosing its sign and the fixed coordinate
has the same residue. Thus the whole profiles also match. If the
common half shift is a symmetry, identify opposite labels by swapping
$0,2$, giving a triangle. The script also checks directed orbits
including the translated cells. A spanning tree removes every edge
matrix but one by frame changes. All based loops therefore commute.
Squares retrace, and hexagons go around the six-cycle once or the
triangle twice, up to orientation. This argument does not require
weak fields or a choice of gauge group.

Retain the half shift. With two mirrors the quotient has four sites
and five edges. Every square still retraces. Two adjacent hexagons
can read `ABDACD` and `ACDABD`. Give $AB,AC$ the unit quaternions
$(1+i)/\sqrt2,(1+j)/\sqrt2$ and all other unoriented edges identity.
With one mirror the quotient has five sites and eight edges.
A square and a hexagon can read `ABDC` and `ABEDCE`. Assign $i,j$
to $AB,ED$ and identity elsewhere. These are consistent endpoint
rules on distinct labels. In either case take products in path order.
The observable
$$
 F(P,R)=\|PR-RP\|_F^2/8
$$
for two-dimensional unitaries ranges from zero to one, is invariant
under a phase on either matrix and equals the squared cross product
of the vector parts for unit quaternions. The examples give $1/2$
and $1$. Reversing a whole loop preserves the result.

### Identical density with a single fixed polar rule

Here is an explicit field realization using the same prescription on
both fields. It avoids a table of assigned links. Use the square
and hexagon starting at $(-2,-1,0)$, next $(-2,0,-1)$. The square
continues through $(-2,1,0),(-2,0,1)$, the hexagon through
$(-1,0,-2),(0,-1,-2),(0,-2,-1),(-1,-2,0)$. Under first-coordinate
reflection and the half shift the labels are the words above, in
lexicographic order of least representatives
$(0,1,2),(0,2,1),(0,2,3),(0,3,2),(1,0,2)$.

For a label $J$ let $H_J$ be the sum over its distinct residues $v$
of the products of the three cardinal functions
$$
 k(\theta_j-\pi v_j/2),\qquad
 k(u)=(1+2\cos u+\cos 2u)/4 .
$$
It is one on those residues and zero on the others. Its value and
gradient vanish at either center since at least two factors vanish.
Put $X_i=\cos\theta_i$, $f=X_1X_2+X_2X_3+X_3X_1$, $a=1-i\epsilon H_C$,
$B=\epsilon H_B$, $D=\epsilon(H_D+H_C)$. For sufficiently small
$\epsilon>0$ compare the two vectors
$$
 (1+\epsilon f)(aB,aD,a),\qquad
 (1+\epsilon f)(aB,\bar aD,a).
$$
Their squared norms agree pointwise. The density is
$1+2\epsilon f+O_{C^2}(\epsilon^2)$. The centers are still critical.
Only the aligned corners maximize $f$, with strictly negative angular
Hessian there. To see that no other local maximum survives, an
interior stationary point in cosine coordinates has all three
coordinates zero with an indefinite Hessian. Two interior coordinates
with a third at an endpoint cannot be stationary. For one interior
coordinate the endpoints must be opposite and one angular curvature
is positive. Mixed corners also have positive curvature in a direction.
Compactness away from the aligned corners and local strict concavity
finish the test. The common half shift preserves equal peak heights.
Thus both give the same regular Voronoi cells. A common phase of
arbitrary winding and constant normalization leave the rays unchanged.

For a nonzero vector use its orthogonal two-plane with orthonormal
frame $S$. The edge matrix is the unitary polar factor of $S_x^*S_y$.
Require invertibility. It holds here by proximity to the fixed plane.
With $e_3$ as reference, at $A,E$ the normal is $e_3$. At $B,D$
the normals are proportional to $e_3+\epsilon e_1,e_3+\epsilon e_2$.
At $C$ the second coefficient is $\epsilon\alpha$ with
$\alpha=1$ or $(1+i\epsilon)/(1-i\epsilon)$ respectively. In a tilted
coordinate replace the corresponding frame column $e_j$ by
$(e_j-\epsilon\bar\alpha e_3)/\sqrt{1+\epsilon^2}$ with phase one
at $B,D$. Products involving a reference frame have positive overlap
and trivial polar unitary. The $BD$ overlap has equal diagonal
$h=1/\sqrt{1+\epsilon^2}$ and upper entry $\epsilon^2 h^2$.
Its real rotation has squared sine $\epsilon^4/(2+\epsilon^2)^2$.
The $DC$ unitary is diagonal with second entry the phase of
$1+\epsilon^2\bar\alpha$. It occurs on both loops and cancels
on the right in the commutator norm. Consequently
$$
 F=\left(\frac{\epsilon^2}{2+\epsilon^2}\right)^2
 \frac{1-\operatorname{Re}(1+\epsilon^2\alpha)/|1+\epsilon^2\alpha|}{2}.
$$
The first field gives zero and the second gives a strictly positive
value asymptotic to $\epsilon^{10}/4$. The code also uses the test
phase $i$. In particular the form of the $BD$ overlap yields tangent of the
rotation angle $\epsilon^2/(2\sqrt{1+\epsilon^2})$ by making the
rotated overlap positive symmetric. The two products are this
rotation times the diagonal, and the diagonal itself.
The calculation needs neither a determinant square root
nor a choice between the two SU(2) lifts. At a zero or singular
overlap the rule itself would need additional data.

### Near a plane and the cost of sampling

Here are portable sufficient hypotheses, with normalized spatial
measure on a fixed three-torus. Suppose a nonnegative excess $d$
controls, with fixed constants, the squared errors of a vector field
$\psi$ in $H^2$ and a scalar $\chi$ in $L^2$ relative to
$(\sqrt t\,v e^{i\phi},w e^{2i\phi})$, $t>0$, $v$ a fixed real unit
vector, $\phi=\phi_0+n\cdot\theta$ and all three $n_j=\pm1$.
Write $K,2K$ for rectangular Fourier cutoffs.

One way to verify the vector hypothesis is a bound on the squared
$H^2$ error from $v g$ on the eight-mode shell and the squared
$L^2$ error of $|\psi|^2$ from $t$. By embedding,
$\||g|^2-t\|_2=O(\sqrt d)$. Let $A$ be a largest coefficient
modulus, attained at $n$, so $A^2\ge(t-O(\sqrt d))/8$.
At frequency $m-n$ of $|g|^2$ the pair $(m,n)$ contributes a product
of modulus $A|g_m|$. Every other first index differs from $n$ on a
strict superset of the flipped coordinates. In descending order of
three, two, one flips the resulting bounds on $A|g_m|$ are respectively
$1,2,6$ times the density error, by the triangle inequality. Parseval
then gives $A=\sqrt t+O(\sqrt d)$. This proves the claim with constants
independent of the cutoff.

For the polar rule the vector error is uniformly $O(\sqrt d)$.
Use coordinates where $v=e_3$. Project the first two basis vectors
onto each plane and orthonormalize by the positive inverse square
root of their Gram matrix. The lower row is $O(\sqrt d)$, the upper
block is $I+O(d)$. Every overlap and polar factor is $I+O(d)$.
A commutator of two fixed loop products is therefore $O(d^2)$
and $F=O(d^4)$ at every origin.

For a more general common endpoint rule assume uniform local
Lipschitz continuity near ideal pairs, identity on equal inputs,
reversal, and invariance under the simultaneous weighted phase
$(\psi,\chi)\mapsto(e^{iu}\psi,e^{2iu}\chi)$. On a box of $N$
conventional periods in each direction, with the total torus held
fixed, the ideal phase steps on Kelvin edges are $0,\pm\pi/N$,
on cube edges $\pm2\pi/N$. Thus the ideal links on each graph are
one matrix, its inverse or identity. Products on contractible faces
are identity. These statements include edges crossing the seam.
Extra directional inputs would invalidate the reduction.

If $D$ is the maximum field error at the patch vertices, telescoping
unitary products gives face errors $O(D)$ for small $D$. Hence
$F\le C\min(1,D^4)$ using boundedness elsewhere. Averaging the
**whole patch** over uniform translations gives
$\mathbb E_{\rm shift}F\le C d$ since $\min(1,D^4)\le D^2$.
The same holds without shifting for a translation-invariant ensemble
after averaging $d$. At a fixed origin Cauchy on the $(4K+1)^3$
scalar coefficients instead gives $F\le C\min(1,K^6 d^2)$.
In particular a positive fixed signal costs at least order $K^{-3}$.
Constants can depend on fixed sampling and the chosen rule.

This loss is possible. On the grid of denominator $4N$ take $M=K$
a large multiple of $4N$ and
$$
 D_M(\theta)=\prod_{j=1}^3 M^{-1}\sum_{k=1}^M e^{ik\theta_j}.
$$
It vanishes on all nonzero grid differences, has zero mean, modulus
at most one and squared norm $M^{-3}$. Distinct grid translates are
orthogonal by the same geometric sum. Choose consecutive private
vertices on each of our two faces and set values $b=1,2$ on the
square, $i,2i$ on the hexagon and zero elsewhere. Use $N\ge2$.
Let $g$ be the superposition of their translated kernels with those
coefficients. Set $\chi=e^{2i\phi}(w+g)$ and change $\psi$ only by
replacing $t$ by $t-20/M^3$. This stays inside the two boxes and
preserves the mean of $|\psi|^2/2+|\chi|^2$. A smooth local scalar
potential with bounded second derivatives on this range changes
in mean by $O(M^{-3})$ if its linear term in the rotating variables
has constant coefficients. No scalar derivative cost is included. To interpret this as an
excess estimate one also requires that the remaining terms change by
$O(M^{-3})$ under the small rescaling of the plane and that the
reference is minimizing.

At each end use $z=\chi\bar p^2/\max(|p|^2,t/2)-w$, $p=v^*\psi$.
For endpoints $z,y$ use the unit quaternion
$$
 u=zy(y-z)/2,\qquad
 (1-|u|^2,\,2\operatorname{Re}u,\,2\operatorname{Im}u,\,0)/(1+|u|^2).
$$
It is phase invariant, regular even at zero and inverted by reversal.
At the grid $z=b$. Only one edge on each face acts, by orthogonal
pure units up to signs. Thus $F=1$. The integrated order is also
sharp here. For shifts in a sufficiently small cube of side $c/M$
the field evaluations in the rotating variables vary by $O(c)$
by differentiating the finite sums. Thus $F$ stays above $1/2$ on
a set of measure at least a fixed multiple of $M^{-3}$.
This is a deliberately supplied observation rule.

## Adopted results

Under a positive compact Wilson law with total incident exponent
bounded in magnitude by $B$ per edge, hold all but one private
edge of each face fixed. The pair density dominates $e^{-4B}$
times probability Haar. Each face uses its private edge once,
so under comparison Haar the two products are independent Haar.
Each SU(2) quaternion has mean squared vector length $3/4$ and the
mean squared sine between the vectors is $2/3$. Thus
$\mathbb E F\ge(3/8)e^{-4B}$. This applies in a stationary interior
row at the original time step, where the endpoint Perron factors
cancel from the conditional distribution. The same bound holds
for the phase-blind weak probe with product Haar lifts under the
stated bounded costs. Adding the color commutator test from the
companion gives $\mathbb E(FJ_3)\ge e^{-4B}/3$ by Haar comparison
and $\mathbb E_{\rm Haar}J_3=8/9$. No independence under the
interacting measure is needed.

A reflection-symmetric readout as above therefore cannot reproduce
even this marginal. In the near-plane setting a translation-invariant
ensemble matching it needs a strictly positive mean excess at
fixed $B$ and fixed Lipschitz constants. At a fixed origin only
a bound of order $K^{-3}$ follows in general.

Run `python -B checks/near_plane.py`. The standard-library
checks reconstruct the geometry, enumerate the edge orbits,
evaluate the quaternion words exactly, compare six pairs of polar
calculations numerically and check shell and sampling identities.
The general estimates and conditional measure comparison are analytic.

## Limits and pending checks

The sharp point example gives a value, not a Wilson distribution.
The near-plane bounds require the specified stability inputs.
An energetic selection of space, a preferred transport prescription,
a law of motion and an invariant physical measure require independent
evidence. No identification of a microscopic theory, origin of the
Standard Model, regulator removal, continuum mass gap or priority
claim follows. Independent review of the analytic arguments remains
open.
