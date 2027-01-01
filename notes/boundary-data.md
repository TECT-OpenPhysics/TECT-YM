# Which boundary data determine the initial response of two Kelvin loops?

For a local fourth-order evolution one can know both fields on
every edge, with their first spatial derivatives, and still fail
to determine the first response. There is a sharp positive result
for a simple Kelvin vertex. Knowing all ambient derivatives through
order two along its four edges determines every derivative through
order four at the vertex. Continuous values on the six incident
faces also suffice. A Fourier projection changes the answer even
with complete face data.

The local claims below concern a specified ordered polar measurement
and an explicitly stated velocity. The projection calculation is an
exact test on a conversion term. It separates a finite truncation
from the smooth limit. No distribution over unresolved data is needed.

## Sources and scope

* [Horstmeyer and Atay, Propositions 1 and 2](https://arxiv.org/pdf/1607.01237#page=5)
  relate autonomous reduction to the derivative of a projection
  and to its flow. We use only the elementary necessary condition.
  Two inputs with the same retained data must give the same output
  at every time if a single rule on those data predicts each trajectory.
  One different Taylor coefficient suffices to refute that prediction.
  We do not assume that our observations form a smooth submersion.
* [Chorin, Hald and Kupferman, Eq. (2.10)](https://arxiv.org/pdf/math/0101022#page=7)
  separate the effects of unresolved initial data and memory in
  a projection formalism. We import no statistical closure or kernel.
* [Harbourne, introduction](https://arxiv.org/pdf/alg-geom/9509002#page=1)
  gives the algebraic formulation of prescribing multiplicities at
  projective points. We need a small real polynomial argument and
  give it below. The [multidimensional Dirichlet kernel](https://encyclopediaofmath.org/wiki/Partial_Fourier_sum)
  gives a second way to check the finite projection. Both computations
  use normalized angular averages.
* We use the [Kelvin geometry](kelvin-cells.md) and the
  [two ordered loop calculation](loop-onset.md), including
  the polar rule, vertex lifts, and smoothness hypotheses there.
  The new question holds the initial samples of the complex fields
  fixed, so that phase increments are included.

## Verification

### What is being predicted?

Use angles $(x,y,z)$ of period $2\pi$. Graph coordinates are in
units $\pi/2$. The centers have residues $(0,0,0)$ and $(2,2,2)$
modulo four. Every vertex is a signed permutation of $(0,1,2)$
modulo four. The following eight lifts specify two faces.

| Letter | Coordinates |
|---|---|
| A | $(-2,-1,0)$ |
| B | $(-2,0,-1)$ |
| G | $(-2,1,0)$ |
| H | $(-2,0,1)$ |
| U | $(-1,0,-2)$ |
| D | $(0,-1,-2)$ |
| C | $(0,-2,-1)$ |
| V | $(-1,-2,0)$ |

Take the closed words $ABGH$ and $ABUDCV$, in this order at
the same labeled vertex. For a nonvanishing complex triple take
the complex two-plane perpendicular to its ray. Each oriented edge
uses the unitary polar factor of the overlap of its orthonormal
frames. Work near a common ray, so all factors are nonsingular.
The two loop products $P,R$ give
$$
 C_{\rm loop}=[P,R],\qquad F=\|C_{\rm loop}\|_F^2/8,\qquad
 A_\epsilon=\lim_{\tau\to0}\frac{F(\tau)}{\tau^2}
             =\|\dot C_{\rm loop}(0)\|_F^2/8
$$
when the initial products commute. Keep the supplied time $\tau$.
At an initially real ray field in a common chart, all these
nearby transports can be made real proper rotations. Site motion
alone has zero derivative of the commutator: for every nearby
choice of sites the two products would still commute with the
field frozen. This argument allows moving, smoothly labeled cells.
Local frame changes conjugate the based commutator and its derivative
at a commuting start. A common phase multiplier of a field leaves
its instantaneous ray unchanged.

There is a useful control. For the old equal-magnitude signed
carriers $\exp(i\sigma\cdot\theta)$, $\sigma_j=\pm1$, $\theta=(x,y,z)$,
read the phase increments of the component along the reference
ray, dividing out the known common envelope. Quarter-turn increments
have residues $\sigma\cdot(b-a)$ modulo four on a lifted edge $ab$.
Differences of two choices of $\sigma$ are twice binary differences
modulo four. Every edge uses two axes and every pair occurs. Equality
forces the binary differences to be identical on all axes. The only
remaining ambiguity is overall reversal, which preserves the
directional second derivative. Thus the leading response for that
specific family can be recovered from the increments. A doubled
scalar phase alone misses all signs. We next allow variations of
the fields within cells.

### Local information at one vertex

Assume the instantaneous vector velocity is a known local function
of field derivatives through order four, evaluated on smooth fields.
Supplying those derivatives at every vertex suffices for $A_\epsilon$
under the preceding real-ray condition. We give two ways of recovering
them from boundary data. In this paragraph a derivative measured
along an edge means a value of an **ambient** partial derivative
at each point of that edge. Tangential derivatives alone do not
supply this information.

1. Four outgoing lines at a vertex are in general position. At
   $A$ their directions are $(0,1,\pm1),(\pm1,-1,0)$.
   Every triple is independent. If two smooth fields have identical
   derivatives through order two along all four edges, let $p_m$
   be a homogeneous Taylor term of degree $m\le4$ of their difference
   in one real component. Restrict each partial derivative of order
   at most two to the half-line and read its Taylor coefficients.
   Thus $p_m$ and its derivatives through order two vanish at each
   direction. In the two-plane spanned by any two directions the
   binary form $p_m$ has two distinct projective roots of multiplicity
   at least three. Equivalently in the two basis vectors its nonzero
   monomials would need both exponents at least three. It must vanish
   there. The six distinct planes require six distinct linear
   factors, impossible for a nonzero such $p_m$. This proves
   uniqueness, with reconstruction by linear equations.
2. Every vertex is incident to six face planes. Two are coordinate
   planes modulo $\pi$ and four are
   $x\pm y\pm z=\pi/2$ modulo $\pi$. Equality of the actual fields
   on each face gives equality of the Taylor polynomials on an
   open sector of that plane by radial restriction. Six factors
   again suffice. Global values on the faces are stronger than
   needed. The sectors must reach the vertex.

For clarity the exact ranks of the edge data on homogeneous
polynomials are as follows. The rows are obtained by differentiating
each monomial and evaluating at the four directions.

| Highest supplied ambient order | degree 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| 0 | 1 | 3 | 4 | 4 | 4 |
| 1 | 1 | 3 | 6 | 10 | 12 |
| 2 | 1 | 3 | 6 | 10 | 15 |

A local operator may ignore the last three missing combinations.
To prove necessity in the present test we need an actual response
that sees one of them.

### An edge ambiguity for the leading coefficient

Use the cardinal label $X=(X_1,X_2)^T$ of the earlier loop calculation.
Explicitly each component is the sum over the respective set
$$
 \{(0,2,1),(2,0,3)\},\qquad
 \{(0,2,3),(2,0,1),(0,3,2),(2,1,0)\}
$$
of $\prod_j k(\theta_j-\pi b_j/2)$, with
$k(t)=(1+2\cos t+\cos 2t)/4$.
On the hexagon the labels are $0,e_1,0,e_2,e_2,0$, on the square
$0,e_1,e_2,e_2$. Take
$$
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad
 N=-\Delta_\theta,\quad w=(0,1,1),\quad D_w=-4(w\cdot\nabla)^2,
 \quad W=\sin^2 x\sin^2 y\sin^2 z\sin x\cos z .
$$
For signs $s=\pm1$ put $Z_s=(I+sWJ/4)(X+e_2)$ and take a ray
with coordinates $(\epsilon Z_s,1)$ in a common frame. Both signs
can use the same nonzero scalar envelope, including a carrier
$\exp(iw\cdot\theta)$, and the same second field.
The two squared norms of $Z_s$ are exactly equal because $J$ is
skew orthogonal. First-coordinate reflection interchanges the
signs. Every edge has some coordinate fixed at a multiple of
$\pi$. Thus $W$ and its gradient vanish on the entire skeleton.
At vertices two coordinates are multiples of $\pi$, giving
vanishing through order three. In particular the full fields,
the polar maps and all phase increments where defined agree on
the edges, even with common continuous lifts. At an initial vertex
the two words still commute and the hexagon retraces in ray space.

Here is the velocity assumption for this test. In a chart with real
initial coordinates $\epsilon Z_s$, suppose the imaginary velocity
divided by $\epsilon$ at these vertices is
$$
 Y_s=c+L Z_s+b N Z_s-\alpha(N^2+D_w)Z_s-M N Z_s+O(\epsilon)
 \tag{1}
$$
where $c$ is constant, $L$ real, $b$ scalar, $\alpha>0$ and $M$
a common real symmetric matrix. We also allow a term annihilated
by the differences below. The real velocity is $O(\epsilon)$.
The powers $N^2+D_w$ occur in the even part of the shifted fourth
power, since averaging $|n\pm w|^4$ and removing the constant
gives $|n|^4+2|w|^2|n|^2+4(n\cdot w)^2$.
For a two-vector function define
$$
 B(Y)=[Y_A-Y_U,\ Y_U+Y_D-Y_C-Y_V],\qquad
 q(T)=(T_{11}-T_{22},T_{12}+T_{21}).
$$
For completeness, the polar product of two graph frames at small
coordinates $a,b$ is $I+(ab^*-ba^*)/2$ through degree two, since
normalization terms are Hermitian. Summing gives square area
$\epsilon^2J/2$ and zero hexagon area. Adding a constant label
does not change either closed area. The imaginary part of the
hexagon derivative divided by $\epsilon^2$ is
$\operatorname{Sym}B(Y)$ through leading order by collecting the
coefficient of each vertex against next minus previous label.
Real skew parts commute with $J$. Since the hexagon starts at
identity, taking the bracket with $J/2$ gives
$$
 A_\epsilon/\epsilon^8=|q(B(Y))|^2/16+O(\epsilon).
 \tag{2}
$$
This uses the full matrix derivative at a commuting start, not the
derivative of the squared norm, which vanishes at zero time.

Direct differentiation of the cardinal functions gives
$$
 B(X)=0,\quad B(NX)=-J/2,\quad B(N^2 X)=-5J,\quad
 B(D_w X)=\begin{pmatrix}2&-4\\0&0\end{pmatrix}.
$$
On the hexagon only $U,V$ have nonzero $N^2 W$, respectively
$8,-8$: the local monomial is the signed product of the two
squared small coordinates. Its bilaplacian is twice $2\cdot2$.
At each of these sites $J(X+e_2)=e_1$. Consequently
$q(B(N^2(WJ(X+e_2))))=(-8,16)$.
Write $t=(2,-4)$ and $m=q(MJ/2)$. Then
$$
 A_{\epsilon,s}/\epsilon^8=
 \frac{|m-(1-s)\alpha t|^2}{16}+O(\epsilon).
 \tag{3}
$$
For $|m|<\alpha\sqrt{20}$ the minus sign has strictly larger
coefficient. The full first derivatives along the edges, even
supplemented by third-order vertex data, are therefore insufficient.
Together with the rank argument this is sharp **among the three
continuous edge data classes in the table** for a local evolution
realizing (1). A finite list of selected linear combinations
could require fewer measurements. No minimality in that sense
has been established.

### A phase test that keeps the entire initial ray

A different pair keeps the common chart $\epsilon Z$ throughout
space at time zero. Use $Z=X+\sin(2y)e_1$ and multiply the whole
triple by $1+s i\epsilon g$, where
$g=\sin x\sin y\sin z\cos z$. A field with twice the phase can
use the square of this factor. Both pointwise populations agree,
and so do all data insensitive to the local common weighted phase.
On every edge the complex fields themselves agree. The factor has
zero winding, so phase unwrapping provides no extra distinction
there. This pair need not match all first derivatives along edges.

To specify the calculation, take a scalar fourth-order dispersion
acting on the triple by $-i\alpha N^2$, in the same time as (1).
Assume a carrier $\exp(iw\cdot\theta)$ and a common real envelope
$1+O(\epsilon)$ smoothly. Lower terms are allowed if their odd-in-sign
contribution to the imaginary chart velocity is $O(\epsilon^3)$.
The added sine contributes zero to (1) at the sites: it and its
even constant-coefficient derivatives vanish there. The first
leading vector is $r=m-\alpha t$ for both signs.
For $D=(N-2i w\cdot\nabla+|w|^2)^2$ the sign-dependent term in
the imaginary chart velocity, divided by $\epsilon$, is
$$
 s\epsilon\alpha\,\operatorname{Im}
      \{D(g Z)-Z Dg\}+O(\epsilon^2).
$$
At the sites $g=\nabla g=0$. The imaginary part reduces to
$4\operatorname{div}(\nabla g)(w\cdot\nabla Z)
 +8(\operatorname{Hess}g\,w)\cdot\nabla Z$.
The first term is zero since the quadratic vanishing factor is a
product of two different small coordinates. The gradients of $X$
vanish there as well, a cancellation if the original stencil
is used alone. With the added sine, the resulting first-component
values in hexagon order are $0,0,-16,0,0,16$ with second component
zero. The pair of differences is $8t$. Thus
$$
 (A_{\epsilon,+}-A_{\epsilon,-})/\epsilon^9
      =2\alpha\, r\cdot t+O(\epsilon).
 \tag{4}
$$
Indeed the squared difference of the two vectors $r\pm\epsilon d$
in (2), in the sense of subtracting their squared norms, has first
term $4\epsilon r\cdot d$. The common first correction cancels.
All frame corrections to the linear velocity map in (2) are relative
$O(\epsilon^2)$, by smooth even expansion at the common sites. This
also justifies the next-order use of (2) below. The leading power
$\epsilon^8$ alone cannot detect this pair.

### Complete face data and Fourier projection

For a distinct obstruction set
$$
 G=\sin x\sin y\sin z\cos z\prod_{j,k=\pm1}\cos(x+jy+kz),
 \quad L=K-4+(K\bmod 2),\quad
 G_L=G\prod_{a=x,y,z}\cos(La).
$$
The factor is zero on every face of the tiling. At a vertex it
vanishes through order five by the six plane factors. It is odd in
$x$ and invariant under the common half shift. Keep the triple
fixed with chart $\epsilon X$ and vary a doubled scalar field by
the factor $1+s i\epsilon G_L$. Both scalar densities are the same.
The internal relative phase can differ away from the faces.
For the vector and scalar rectangular cutoffs $K,2K$, $K\ge4$,
the scalar with doubled carrier fits since $L+8\le2K$.
This does not imply that a product with the vector fits the
**vector** cutoff.

Let $P_K^w$ keep frequencies with $|n+w|_\infty\le K$, i.e.
project in the original coordinates and then remove the carrier.
Consider a term in the triple velocity proportional to $i$ times
the scalar times the conjugated triple, projected onto the vector
box. Its sign-dependent contribution to the imaginary chart
velocity divided by $\epsilon$ is
$$
 -s\epsilon d\,\operatorname{Im}
 \left(e^{i\beta}\{P_K^w(G_L X)-X P_K^w G_L\}\right)
 +O(\epsilon^2),
$$
where $d$ is the real coupling times the reference scalar amplitude.
This follows by subtracting the longitudinal velocity in the quotient
derivative. A common scalar envelope $1+O(\epsilon)$ in the vector
does not affect the term shown. Without the projection the braces
vanish identically. Set
$$
 T_K=q(B(P_K^w(G_L X)-X P_K^w G_L)).
$$
For otherwise equal velocities with leading vector $r$ as above,
$$
 (A_{\epsilon,+}-A_{\epsilon,-})/\epsilon^9
 =-\tfrac14 d\,r\cdot\operatorname{Im}(e^{i\beta}T_K)+O_K(\epsilon).
 \tag{5}
$$
Here are the real and imaginary parts of $2^{20}T_K$.

| Cutoff | Real | Imaginary |
|---|---|---|
| 4 | $(64,-128)$ | $(384,512)$ |
| 5 | $(-72,-16)$ | $(-48,-64)$ |
| 6 | $(-8,16)$ | $(-48,-64)$ |
| 7 | $(72,16)$ | $(48,64)$ |
| 8 | $(8,-16)$ | $(48,64)$ |
| 9 | $(-72,-16)$ | $(-48,-64)$ |

For $K\ge6$ repeat rows 6 through 9 modulo four. The following
finite sum specifies the calculation completely. For $p=G,GX_j$
expand the sines and cosines into Laurent coefficients $p_n$.
At any sampled vertex $a$ in graph units use
$$
 (P_K^w(p\prod\cos(L\theta_j)))(a)
 =\tfrac18\sum_{b\in\{\pm1\}^3}
 \sum_{|n+w+Lb|_\infty\le K}p_n i^{(n+Lb)\cdot a}.
$$
The product coefficient of each cardinal component uses the three
copies of $(1,2,2,2,1)/8$ with the appropriate quarter-turn phases.
In a coordinate with sign $b_j$ the test is
$-K-L\le b_j(n_j+w_j)\le K-L$.
The input has $|n+w|_\infty\le9$.
At $K=6$, $K+L=8$, so this endpoint deserves a check: the
possible $+9$ occurs in the last coordinate with $n_z=8$.
It can contribute at $K=10$ for negative shift but not at $K=6$.
We evaluate both rows separately and they agree after applying
the two differences. For $K\ge7$ the lower restriction drops out
and the upper one depends only on parity. The phase now depends
only on the residue modulo four. Direct convolution also checks
the exceptional rows and the first period. For the unmodulated
fixed $G$, the same computation gives zero for $5\le K\le8$
and every term fits at $K\ge9$.

Thus complete face values, even with finite local derivatives
through order five at the vertices, can be insufficient at a
finite cutoff. This statement requires a nonzero contraction in
(5). It is witnessed for example by $m=0$, $d>0$, $\beta=\pi/2$,
$\alpha>0$, since the real column dotted with $t$ is never zero.
Here the incident faces are read continuously and the velocity
comes from the projected product. The local recovery theorem
applies to the **unprojected** velocity.

### Stability and interpretation

If a full velocity before projection has bounded spatial $H^{10}$
norm, omitting the modes outside a box of radius $K$ costs
$O(K^{-17/2})$ in point values. Apply Cauchy-Schwarz with squared
weights $(1+|n|^2)^{-10}$ and sum shells of size $O(j^2)$.
With nonvanishing longitudinal component bounded away from zero
and well-conditioned overlaps this also bounds the error in the
commutator derivative and in $A_\epsilon$ on bounded sets. This is
an absolute bound in the original time. For the fixed set of
real initial ray fields considered here, the motion of the sites
does not enter. There is no division by $\epsilon$ in that estimate.
It is not an error bound on the normalized difference in (5).

The examples in (5) change the input with $K$. Multiplying $G_L$
by $(1+L)^{-14}$ gives uniform $H^{14}$ control and multiplies the
displayed first difference by that same factor. A nonzero test
at each cutoff therefore coexists with convergence. Even a
fixed smooth input can have unresolved information at a given
cutoff. No counterexample to convergence of a fixed smooth
trajectory follows.

## Adopted results

The derivative order in the table has a direct use. For a specified
fourth-order local velocity and these real initial rays the second
ambient derivatives along the edges, or just the values on all
incident faces, determine the first short-time coefficient.
Edge values and first derivatives do not suffice in general,
even if all vertex derivatives through third order are supplied.
A finite spectral projection may require nonlocal data in
addition. Equations (3), (4) and (5) separate a leading failure,
a phase effect one order later, and a projection effect.

Run `python -B checks/boundary_data.py` using Python 3.11+
and the adjacent loop program. No extra packages are required.
The program uses rational ranks, integer Laurent numerators with
powers of two and quarter turns, signed controls, direct grid
convolution at four cutoffs and 12 floating-point polar products.
The integer sums in the complex representation are well within
the exact binary range. For example the coefficient one-norm of
the unscaled face numerator is at most $2^8$, each cardinal
numerator has one-norm at most $4\cdot512$, and the eight shifted
copies introduce at most another factor eight. The independent
28-point grid per axis integrates each required product exactly
in exact arithmetic by the finite geometric sum. Floating errors
are allowed in that cross-check only and in the full polar test.

## Limits and pending checks

These results concern prediction from boundary data under a supplied
law. An exact initial response does not give autonomous evolution
of the retained data for later times. Reflection also changes the
hexagon. Reflecting both the fields and the observed paths preserves
the answer. A probability kernel for a selected mixture of hidden
states is a separate question. No microscopic selection of the
polar rule, quantum time conversion, continuum gauge theory,
mass gap, empirical inference or priority is claimed. External
mathematical review remains open.
