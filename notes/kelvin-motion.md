# How the first Kelvin Wilson band starts to move

We use the continuous-time $SU(2)$ Wilson Hamiltonian on the
[periodic Kelvin graph](kelvin-cells.md), with its spatial
spacing fixed. There are six low states per conventional momentum,
counted with multiplicity. At second order **all six move together**.
The first motion between different squares uses a common hexagon
twice. It selects zero momentum for sufficiently small **positive**
square and hexagon couplings, with no lower bound on their ratio.

## Statement

Use the [physical band conventions](kelvin-audit.md).
There are $n\ge2$ conventional periods along each axis. Use
dimensionless angles $p$ for these translations, a length $\ell$
per period, $\hbar=1$, a time $\tau>0$ and spatial energies $g_4,g_6$.
Write $x=\tau g_4$, $y=\tau g_6$, $s=|x|+|y|$ and
$\xi=100(3x+10y)$ for real nonnegative inputs. We work inside
$\xi\le1$ and shrink to a sufficiently small neighborhood of the
origin. All energies below are measured above the actual interacting
vacuum. Let $E_j(p)$ be the six ordered physical energies in finite
volume at allowed momenta or in the infinite stationary row.
Uniformly in the graph and momenta,
$$
 2\tau E_j(p)=12+\frac7{60}x^2-\frac1{45}y^2+O(s^4).              \tag{1}
$$
For each pair of distinct squares $u,v$, count hexagons touching
both along edges, with multiplicity, to obtain $M_{vu}$. Put
$M_{uu}=0$. In the Fourier symbol use the physical center offsets
in units of $\ell$. There is a six-dimensional band matrix with
the physical eigenvalues in units $1/(2\tau)$ of the form
$$
 A(p)=dI+x^2y^2[-\kappa M(p)+R(p)],\qquad
 \kappa=\frac{29}{5728320},\qquad \|R\|_{C^2}\le C s^2.          \tag{2}
$$
Here $d$ is the diagonal coefficient **in position space**.
It includes a common fourth-order shift which (2) need not evaluate.
The estimate uses a smooth interpolation on finite tori specified
below. Values of the spectrum there are asserted only on the grid.

With $x,y>0$ sufficiently small there is $c>0$ independent of
volume and ratio such that
$$
 2\tau(E_1(p)-E_1(0))\ge c x^2y^2\operatorname{dist}(p,2\pi\mathbb Z^3)^2 .
                                                                    \tag{3}
$$
The infinite-volume Hessian is
$$
 \nabla_p^2 E_1(0)=\frac{x^2y^2}{2\tau}
 \left(\frac{29}{954720}+O(s^2)\right)I_3 .                        \tag{4}
$$
In physical wave number the Hessian gains $\ell^2$. Its reciprocal
scalar is the kinetic mass, finite and positive at each such pair.
On either coordinate axis the band is exactly flat in this small
regime. No uniform positive lower curvature is claimed at the axes.

## Sources and scope

* The [earlier transfer](kelvin-transfer.md) and the band
  calculation above give the continuous-time stationary row and
  first-band isolation at fixed spatial spacing. We use the actual
  Perron normalization before taking continuous time. We check
  the support and Fourier estimates needed for a complex parameter
  argument below. A quadratic enclosure alone would allow completely
  flat bands.
* The [Hamiltonian strong-coupling calculation, (31)-(34)](https://www.andrew.cmu.edu/user/cmorning/static_potentials/SU2_3D/SC/strong_coupling.pdf#page=6)
  gives a second-order vacuum expansion and a normalized trace.
  We reproduce the normalization by Haar orthogonality. Our sphere
  has unit radius and the fundamental eigenvalue is 3 rather than
  the spin Casimir $3/4$. The spatial graph and sector differ from
  the static-source problem discussed there.
* [Drouffe and Zuber, p. 73 of the PDF](https://www.lpthe.jussieu.fr/~zuber/MesPapiers/dz_PR83.pdf#page=73)
  discuss strong-coupling dispersion and refer to older work.
  This is a secondary lead. The search included Hamiltonian
  glueball dispersion, strong coupling, Kelvin, BCC Voronoi and
  truncated octahedral lattices. We adopt no coefficient from this
  survey and infer no priority. The use of degenerate perturbation,
  character orthogonality and a linked expansion has precedents.
  The checks here concern the actual six square orbits and their
  common hexagons.

## Verification

### Free spectrum and unit conventions

Discard a scalar from $2\tau H$ and write
$$
 L-x\sum_u F_u-y\sum_h F_h,\qquad L=-\sum_i\Delta_{S^3,i}.
$$
Here $u$ runs over squares, $h$ over hexagons and $F$ is the **full**
fundamental trace. In particular $F$ has Haar norm one. Use all
gauge invariants on products of probability Haar. A degree $j$
costs $j(j+2)$ per link. A two-valent vertex forces equal degrees.
The shortest cycles are squares, each edge in just one, and there
are no triangles. The six square orbits therefore give free energy
12 and all other nonconstant physical energies are at least 18.
For example a larger representation on a square costs at least
32 and fundamental supports have even valencies. These facts,
including small tori, are checked in section 5 of the band calculation.

Here is the local combinatorics in one convention. Use center
coordinates in units $\ell/4$. A hexagon joins the two Voronoi
centers $4j$ and $4j+2\sigma$, $\sigma_i=\pm1$. The six incident
squares have centers
$$
 4j+2\sigma_i e_i,\qquad 4j+2\sigma-2\sigma_i e_i,\qquad i=1,2,3.  \tag{5}
$$
Indeed each edge of the bisector arises by adding one axial
neighbor of one of its two cells. The other hexagon on the edge
joins that neighbor to the opposite cell. This gives six distinct
squares and six distinct other hexagons, even modulo $4n$ for
$n=2$. To check the latter, the other six hexagon centers are
$4j+\sigma+2\sigma_i e_i$ and $4j+\sigma-2\sigma_i e_i$.
Each square meets eight distinct hexagons. No two faces share
two links. In particular the labels of the axial bonds at
period two must retain the direction before periodic identification.

### Uniform analytic coordinates

We detail the volume issue because finite-dimensional perturbation
of the extensive potential alone gives no useful uniform disk.
Work modulo constants, using $P_0$ to discard Haar constants. On
invariant product Fourier coefficients $B_J$ use the sum of
matrix trace norms, and on logarithms the norm
$$
 \|S\|_*=\max_i\sum_{J:j_i>0}c_J\|B_J\|_1,\qquad
 c_J=\sum_i j_i(j_i+2).
$$
Use the bilinear derivative product $\Gamma$ in invariant frames,
without complex conjugating either argument. Section 4 of the band
calculation gives
$$
 \|L^{-1}P_0\Gamma(S,T)\|_*\le(2/9)\|S\|_*\|T\|_*,
 \qquad \|P_0\Gamma(S,f)\|\le\|S\|_* \|Lf\|/9.
$$
To recall the bounds, tensoring multiplies trace norms. Projection
to the irreducible blocks and partial trace of multiplicities
contract their sum. On link $i$ the contracted derivative multiplier
has norm at most $\sqrt{c_i c'_i}$ by the row and column Casimir
identity. On invariant blocks $\sum\sqrt{c_i}\le c_J/\sqrt3$
and $\sqrt{c_i}\le c_J/\sqrt{27}$, since a nontrivial block has
at least four active links and $c_i+9\ge6\sqrt{c_i}$.
Anchor either input for the first inequality and just $S$ for
the second. None of this uses real coefficients.

On the closed bidisk $|x|\le1/800,|y|\le1/2000$ one has
$100(3|x|+10|y|)<1$. With $U=x\sum F_u+y\sum F_h$, solve
$$
 S=L^{-1}P_0(U+\Gamma(S,S)).
$$
A length-$d$ trace lies in one product block with trace norm at
most $2^d$ by Schur orthogonality. Thus the linear term has
norm at most $.128$. The ball $2/15$ maps into itself and the
Lipschitz constant is at most $8/135$. Iteration converges
holomorphically on a neighborhood of this bidisk. On real inputs
$e^S$ is the positive ground state by the differential product rule.
After conjugation and passage modulo constants the operator is
$D=L+B$, $B=-2P_0\Gamma(S,\cdot)$ with
$\|B f\|\le\|Lf\|/30$. This change of coordinates retains all
physical eigenvalues above the ground energy at finite volume.
Smooth divided eigenfunctions have absolutely summable kinetic
Fourier coefficients there, by repeated elliptic differentiation.
The compact-resolvent argument uses the kinetic domain, with
finite-volume constants for this membership only.

On $|z-12|=3$ we have $\|L(z-L)^{-1}\|\le6$ and
$\|(z-L)^{-1}\|\le1/3$. Neumann expansion gives a Riesz projection
$\Pi$ with $\|\Pi-P\|\le1/4$ for $P$ the free square projection.
This also proves rank persistence. The coordinate matrix
$$
 A=P D\Pi P(P\Pi P)^{-1}
$$
on the free span is holomorphic and $\|A-12I\|\le5$ by inserting
$z-12$ in the contour integral. The inverse is on this span.
The matrix need not be Hermitian. The previous physical isolation
and the rank give precisely all the first-band eigenvalues on real
inputs. Each free square occupies a distinct Fourier block with
norm between 1 and 16. Thus the column sums of absolute Taylor
coefficients of $A-12I$ at bidegree $(i,j)$ are at most
$80\cdot800^i 2000^j$, independently of the spatial volume.

Each coefficient of $S$ depends on connected clusters of its
inserted faces. Indeed a derivative contraction needs an active
link common to both arguments and the inverse of $L$ does not
enlarge support. In a resolvent word every insertion must attach
to the cluster already touching the initial square. Free
projections, the contour integral and products in the inverse
of $P\Pi P$ preserve this property by concatenation, since the
intermediate square is in the preceding support. This reasoning
can be applied first with distinct variables per face at a fixed
volume, using formal coefficients of any fixed degree.

A term of total degree $m$ therefore moves the square center
by at most $C(m+1)$ in period units. On a torus choose a shortest
lift of each coordinate difference between physical centers,
averaging phases over ties. Use the phase of that lift in the
translation symbol. This matches the center convention on the
allowed grid, including the change of basis across reciprocal
seams. The column bounds imply a uniform $C^2$ bound coefficient
by coefficient with extra factor at most $C'(1+m)^2$. The same
works at any fixed derivative order on a smaller bidisk. For
$n$ larger than a constant times $m+1$ every contributing cluster
lifts uniquely from a fixed starting square, with all incidences
unchanged. Haar projections, products and free kinetic multipliers
on such supports are identical. Thus each coefficient stabilizes
and the symbols converge with derivatives. No summation over
unmarked vacuum bubbles occurs in these coordinates. The previous
thermodynamic band result identifies the ordered limiting
eigenvalues by continuity along allowed momenta.

### Parity and two separate factors

Each occurrence of a face contributes the parity of its boundary
under independent link sign reversals. Differentiation preserves
these parities, as do all free projections. An entry between two
squares requires the inserted faces and the two squares together
to leave a closed set of odd faces. If that set is nonempty it
contains a hexagon. Its six edges require six distinct partners.
Even seven faces cannot suffice. At equality every hexagon would
have to touch every other face. A square needs four distinct
hexagons and three pairwise edge-adjacent hexagons are impossible.
In dual language the latter would give three pairwise incident
diagonal bonds between the two center cosets. They must have a
common endpoint since the diagonal graph is bipartite. Their
other endpoints would be pairwise axial neighbors, impossible
for three corners of a cube including at period two. This also
excludes an all-hexagon set of seven. The diagonal starts in
even orders through order five.

For arbitrary order a closed set has either zero or at least
four axial bonds (odd square faces) on **each** center coset.
Indeed mark each dual bond by its face parity. The sum on each
dual triangle vanishes by the primal edge condition. Any axial
unit square in the coset can be coned to the opposite center at
the center of a neighboring conventional cube. Four such triangles
give zero circulation. If there is a nontrivial period then
all $n^2$ parallel lines of that direction have odd sum.
Otherwise path integration gives a binary vertex potential.
A nonconstant potential varying in $d$ of the three coordinate
directions has at least $2d n^{3-d}$ marked bonds, by periodicity
on a varying line in each direction and replication in the other
$3-d$ directions. These arguments count parallel bonds separately.

For distinct endpoint squares, zero or one square insertion
leaves a nonempty set of at most three marked axial bonds. Thus
every off-diagonal term contains $x^2$. At $y=0$ the Hamiltonian
is a sum over disjoint square link sets. The span of functions
of one square holonomy trace per square, with products allowed,
is invariant. Its vacuum and the states with one first excitation
give the whole band by continuity and dimension. Equivalently
the positive vacuum factors and the transformed generator preserves
single-square functions modulo constants. Consequently $A$ is
scalar there. One hexagon insertion is impossible since any
marked square needs four distinct hexagons and a lone hexagon
cannot close. This proves the second factor $y^2$ to all orders.
The real-space diagonal is constant by lattice transitivity.
These arguments rule out a hidden lower-order hopping on extremely
unbalanced rays.

### Second order in physical coordinates

At fixed finite volume ordinary degenerate perturbation is
legitimate to compute Taylor coefficients. In any analytic band
basis reducing to the trace basis at zero, the first nonscalar
coefficient is the same under similarity. The free vacuum
correction is $-N_4 x^2/12-N_6 y^2/18$ at second order. For
an excited square the same-square term uses $F_u^2=1+\chi_1$
where $\chi_1$ is the spin-one character, giving $1/12-1/20$.
Every disjoint face cancels its vacuum shift, since its kinetic
energy adds. The off-diagonal square-to-square terms through the
vacuum and through two squares cancel by $1/12+1/(12-24)=0$.

For each of the eight touching hexagons the shared edge carries
degree zero or two. Integrating the link gives one half of a
single fused trace by fundamental orthogonality. Its squared
weight is $1/4$, and the total squared norm is one by integrating
a private link on each face. The remaining weight is $3/4$.
The intermediate costs are 24 and 32. The correction per such
hexagon including vacuum subtraction is
$$
 -\frac{1}{4\cdot12}-\frac3{4\cdot20}+\frac1{18}=-\frac1{360}.
$$
This proves (1). Its quadratic shift vanishes on $4y^2=21x^2$.
As a separate control, on a pure square the character chain has
diagonal $4j(j+2)$ and off-diagonal $-x$. Solving its three-term
recursion through degree four gives a gap
$12+7x^2/60-1259x^4/1728000+O(x^6)$. The cubic control has
adjacent squares sharing edges, so the disjoint-square argument
does not carry over.

### Fourth order from a marked-square heat kernel

We give the calculation of the first nonscalar coefficient without
an extensive fourth-order energy subtraction. At fixed volume
first solve the square product at $y=0$. Let $g(x),e(x)$ be the
normalized lowest two one-square class functions. At zero, in
the character basis starting at index zero,
$$
 g=|0\rangle+x|1\rangle/12+O(x^2),\qquad
 e=|1\rangle+x(-|0\rangle/12+|2\rangle/20)+O(x^2).
$$
The product sector with one $e$ is degenerate. One hexagon touches
six different squares on one link apiece. It takes these states
outside their product sector, since the central parity on a single
marked link differs from that of an entire square, even with
square interactions. Two different hexagons cannot contribute
to the desired $x^2y^2$ coefficient by the closed-set check.
A repeated hexagon must touch source and destination, as otherwise
an unchanged square remains orthogonal under its own evolution.

The second-order reduced resolvent in $y$ for this repeated face
is minus the integral of the heat kernel relative to the one-excitation
energy. Indeed its marked sector has energy at least 18 at $x=0$
(six independent links) and is orthogonal to the low class sector.
The inequality persists at sufficiently small $x$ for each fixed
volume by bounded perturbation. Passive square factors cancel
against their ground energies. A scalar vacuum subtraction has
no off-diagonal entry. As the entire lower-order matrix is
scalar, this computes the coefficient in (2) independently of the
analytic coordinates. We use this integral for a derivative at
zero only, and the preceding holomorphic bounds for its remainder.

For one marked square multiply by an entry of its marked link
matrix, normalized by $\sqrt2$, denoting the multiplier by $T$.
Between class functions the two marked indices give a scalar
contraction times the normalized identity tensor on fundamental
entries. This follows by independent vertex rotations at the two
ends of this link within the one-square problem. Thus one can
use any single normalized entry. Contracting all six links into
a hexagonal trace cancels the six normalizations since the Haar
norm of that trace is one. For $T|0\rangle$ the cost is 3. For
$T|1\rangle$ the costs $E=9,17$ have weights $p_E=1/4,3/4$.
Indeed the other three edges cost 9, and averaging the marked
edge projects the product onto the singlet with squared norm
$1/4$ by Haar orthogonality. The total norm is one by integration
on any unmarked edge.

Let $H_\square(x)=L_\square-xF_\square$. For one end of
the transition differentiate
$\langle Tg(x),e^{-t H_\square(x)}Te(x)\rangle$ at zero,
using dimensionless integration time $t$. The unperturbed value
vanishes. After removing $e^{-3t}$ the derivative is
$$
 A(t)=-1/12+\sum_{E=9,17}p_E\left(
 e^{-(E-3)t}/12+\frac{1-e^{-(E-3)t}}{E-3}\right)
 =\frac1{84}-\frac{e^{-6t}}{48}+\frac{e^{-14t}}{112}.
$$
Here the first term uses the vacuum part of $e'$, the second
uses $g'$ and the integral term comes from differentiating the
semigroup with $F_\square T|0\rangle=T|1\rangle$. The degree-two
character in $e'$ has zero matrix element against $T|0\rangle$
by the unmarked edges. The other end gives the same derivative.
Both factors vanish at zero, so all other factors, including the
subtracted energy in the exponential, are needed only at zero.
The result per common hexagon is exactly
$$
 -\int_0^\infty e^{-(18-12)t} A(t)^2\,dt=-\frac{29}{5728320}.
$$
This square integral fixes the sign. In particular dropping the
derivative of the eigenvectors would change the answer.

An independent check keeps the time order in the free reduced
resolvent at energy 12. Write $c=1/12$, and let $q,r$ independently
take $12,20$ with weights $1/4,3/4$ from the two marked links.
The middle intermediate state can be just the hexagon, or all
three faces. The first and last propagators then have sums
$c-1/q,c-1/r$ or $-c-1/q,-c-1/r$ respectively. To see this,
on the first side removing the source before inserting the
hexagon gives the vacuum, inserting the target first gives
two squares, and inserting the hexagon first gives cost $12+q$.
Reverse source and target on the last side. The remaining orders
with both squares or both hexagons first do not contribute.
The lowest component is projected out and an unmarked higher
character cannot return to the required external trace. The
derivative of the resolvent denominator subtracts the product of
the second-order diagonal term $-(1/q+1/r)/2$ **after averaging**
and the two off-diagonal squared propagators $2c^2$. In total
the averaged integrand is
$$
 -\frac{(c-1/q)(c-1/r)}6
 -\frac{(c+1/q)(c+1/r)}{q+r-6}
 +c^2(1/q+1/r)
 =-\frac{(q+r)(q-18)(r-18)}{864qr(q+r-6)} .
$$
A missing contact replaces one variable by 18 and gives zero.
The average agrees with the integral. The parity exclusion through
degree five and the two separate factors now give (2) by summing
the bivariate coefficient bounds, including up to two momentum
derivatives, on a smaller bidisk.

### From the six orbit labels to the physical minimum

Each hexagon contributes the complete graph on its six square
labels. Thus $M(p)=D(p)D(p)^*-8I$ with incidence columns given
by (5) for the eight signs, using phases of the square centers
relative to the hexagon center in period units. Equivalently sum
the steps from a square to the other five in each of eight
hexagons. Each such step has coordinates of magnitude at most
$1/2$ in period units, so no tie is used in the leading matrix.
The row sum at zero is 40. The infinite graph is connected.
The six residues modulo
one are the three singleton and three doubleton subsets with
coordinates $1/2$ at the indicated positions. A singleton is
adjacent to each containing doubleton in both signs of the added
coordinate. A doubleton can remove either coordinate in both
signs. Thus full translations in each direction are obtainable
at some residue by adding and removing with the same sign.
The six residues are connected. Reversing paths transports all
full translations to any chosen residue.

For a unit cell vector the quadratic form of $40I-M(p)$ is
the sum of squared phase differences over the undirected steps
with multiplicities. Equality forces a covariantly constant
vector on the connected graph, hence all three full translation
phases equal one. This also proves simplicity at zero. At each
starting square the sum of step vectors is zero and the sum of
their outer products is $6I_3$. For example from the first
singleton the two other singletons give eight steps each with
coordinates $(\pm1,\pm1,0)/2$ up to exchanging the last axes.
The two containing doubletons give eight steps apiece along one
of the other axes of length $1/2$, and the complementary doubleton
gives eight steps $(\pm1,\pm1,\pm1)/2$. The signs occur equally
by reflection in the starting center's coordinate planes.
The first derivative kills the constant vector. Consequently the
top eigenvalue of $M$ has Hessian $-6I_3$ at zero. This derivation
uses the physical offsets. Integer cell phases alone require a
basis derivative.

Finally divide the nonscalar part by $x^2y^2$, retaining the
entire six-dimensional matrix. Near zero the lowest eigenvalue
of $-\kappa M$ is simple with positive Hessian. On a fixed small
ball a separating contour and the resolvent identity control
the eigenvalue and its first two derivatives under the $O(s^2)$
perturbation. The interpolated matrices satisfy conjugation under
$p\mapsto-p$ and are similar there by inversion symmetry, including
the average over tied lifts. Thus the simple branch is real and
even, with scalar Hessian at zero by the cubic symmetries. Taylor
integration gives (3) on this ball. Outside it compactness gives
strict separation above the minimum at zero momentum.
Even at crossings, each perturbed eigenvalue lies within the
operator norm of the error of the spectrum of the Hermitian
leading matrix by its resolvent estimate. This proves (3) globally
without a gap between arbitrary higher branches. It also gives (4).
The infinite physical energy infimum is therefore $E_1(0)$ by
the thermodynamic visibility proof in the band calculation.

## Adopted results

At fixed spatial spacing the first physical gap moves at second
order. Its first nonconstant dispersion has degree four. The
uniform lowest-momentum selection and positive kinetic mass use
two strictly positive small couplings. The common diagonal term
in (2) is immaterial for energy differences. The analytic proof
does not give a practical numerical radius of minimum selection.

Run `python -B checks/kelvin_motion.py` beside the earlier cell
program with Python 3.11+. It checks periodic incidence for two,
three and four periods, quaternion projections, the pure square
chain, both rational expressions for the hopping, drift and
second moments and the bounds in the analytic projection.
The graph argument for general periods and the analytic estimates
are mathematical arguments, not formalized tests.

## Limits and pending checks

The order-four term in the absolute energy at the quadratic
cancellation ratio is not determined here. No general claim is
made for larger couplings or arbitrary simultaneous limits in
volume and time. No spatial continuum limit, matching to a
microscopic cell, absolute scale calibration or four-dimensional
Yang-Mills gap follows. The calculation is internally checked.
External review and formal verification remain open.
