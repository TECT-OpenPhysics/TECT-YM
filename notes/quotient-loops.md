# What can a Kelvin cell tell us about internal gauge symmetry?

There are two distinct tests. The first asks whether *spatial*
multiplicities can carry an independent color group. The second
asks what one can measure **if** an internal gauge group has been
specified. Neither assumes a mechanism that creates a cell.

* A single scalar amplitude on each identified Kelvin vertex does
  not support a nontrivial commuting SU(3) action of the type defined
  below. The same holds on the oriented edge amplitudes or on the face
  amplitudes separately. The result even holds with proper rotations
  alone. Counting 24 vertices per cell without identifying the shared
  sites gives a different answer.
* Given a specified chiral carrier there is a straightforward route
  to the familiar hypercharges. The anomaly sums and the common central
  kernel alone still admit inequivalent assignments.
* For every usual central quotient one can measure noncommutation in
  **both** simple factors without choosing lifts. A joint statistic for
  two neighboring loops has mean at least $e^{-4B}/3$ for the specified
  finite Wilson weights. This tests the law of transport. It cannot
  identify the full gauge group or its global form.

## Sources and scope

The comparison uses published passages checked on 1 January 2027.
Search terms included truncated octahedral honeycomb, Kelvin, BCC,
tetrakaidekahedral, triamond, octahedral representations, gauge links,
Standard Model quotient and Wilson lines. We found precedents for
the geometry and for central symmetry in lattice actions. We make no
priority claim.

| Source and location | Input checked here and limit |
|---|---|
| [Nahum and Chalker, v2](https://arxiv.org/pdf/1112.4818#page=6), Fig. 3 and the construction around Eq. (13) | The BCC Voronoi skeleton has four links at each vertex. Their link phases and tricolour model do not specify nonabelian transport. |
| [Kavaki and Lewis, v2](https://arxiv.org/pdf/2401.14570#page=5), triamond geometry | A distinct SU(2) lattice with three links per site and shortest loops of length ten. Its Hamiltonian is not used. |
| [Cano and Bradlyn, v1](https://arxiv.org/pdf/2006.04890#page=5), little groups, pp. 5 and 8 | Use the full point group at zero momentum. We prove a necessary condition for a continuous family of internal actions. Matching little-group data would not establish equivalence of bands. |
| [Baez and Huerta, v2](https://arxiv.org/pdf/0904.1556#page=42), Theorem 1 and the Spin construction that follows | Reconstruct the even part of the exterior algebra and its group kernel. No spontaneous symmetry breaking assumed. |
| [Foot, Lew and Volkas, v1](https://arxiv.org/pdf/hep-ph/9209259#page=7), Eq. (16) | An extra singlet permits a charge ambiguity. Recheck with one fixed integer normalization and the full central kernel. Their charge convention and Yukawa assumptions are separate. |
| [Tong, v2](https://arxiv.org/pdf/1705.01853#page=8), Sec. 3 | Check the identified center on electric probes using integer hypercharge. No magnetic spectrum inferred. |
| [Wang, Wen and Witten, v4](https://arxiv.org/pdf/1810.00844#page=3), introduction | Check the ordinary four-dimensional doublet parity test. No general global consistency statement. |
| [Bakker, Veselov and Zubkov, v3](https://arxiv.org/pdf/hep-lat/0502006#page=4), Eqs. (6)–(8) and p. 5 | Match the five gauge terms locally. Their simulations use a quenched approximation. No phase diagram or equivalence of global sectors is used. |
| [Magee and Puder, v2](https://arxiv.org/pdf/1902.04873#page=2), Thm. 1.1 | Verify the one-commutator character mean by Haar integration. Extend the test to adjacent faces with finite interactions below. |

We use the [periodic cell construction](kelvin-cells.md) and the
[three-loop calculation](wilson-three-loops.md). The latter also
discusses the classical trace identities. The formulas and checks
below are independent of particle mass estimates.

## Verification

### 1. Gluing before counting

Use coordinates in quarter units of the conventional spatial period.
The center lattice is $L=4\mathbb Z^3+\mathbb Z(2,2,2)$. The
Voronoi inequalities at the origin are $|x_i|\le2$ and
$\sum|x_i|\le3$. They follow by bisecting the six axial and eight
diagonal displacements. The vertices are signed permutations of
$(0,1,2)$ of norm $\sqrt5$. Every further center is at least
$\sqrt{32}$ away. The cell has 24 vertices, 36 edges of length
$\sqrt2$ and 14 faces. A vertex belongs to four cells, an edge to
three and a face to two, giving **6, 12, 7** orbits of the primitive
translations. The conventional cubic period contains two primitive
cells. We count orbits at zero momentum, without identifying the
endpoints of a spatial path in the original graph.

Specify a complex scalar per site, one complex coefficient per edge
with sign under reversal, or one scalar per face (unsigned or signed
by orientation). Use one of these spaces at a time. An internal
action here is a continuous unitary action commuting with translations
and spatial symmetries. On the infinite lattice require a jointly
continuous momentum symbol on the full Brillouin torus. On a finite
torus the result below applies to its zero fiber. It applies to
every fiber there as well if the internal representations have common
multiplicities, as for an on-site action. This linear test does not
cover arbitrary local gauge transformations.

Here is the multiplicity calculation. For a signed permutation $g$
let $p$ be its underlying coordinate permutation, $d=\det g$,
$s=\operatorname{sgn}p$ and $r=d\,\mathrm{tr}(g)$. Use the ordered
character list
$$
 (1,s,\#\operatorname{Fix}(p)-1,r,sr)
$$
and the same list times $d$. These are characters from the trivial,
sign, coordinate sum-zero, axial vector and twisted axial vector
representations and their parity partners. The inner products over
the 48 elements form the identity matrix, verified by summing over
six permutations and eight sign choices. The dimensions squared
sum to 48. Restricting to rotations pairs the columns, with the
five restricted characters orthonormal.

Each list in the table gives **copies** of the spatial irreducibles,
not their dimensions. For each $g$, count fixed objects, subtracting
reversed ones for signed coefficients, then take character products
averaged over the group.

| Space | First five | Last five |
|---|---|---|
| Isolated cell vertices | 1 1 2 1 1 | 0 0 0 2 2 |
| Isolated cell faces, unsigned | 2 0 1 0 1 | 0 1 0 2 0 |
| Isolated cell edges, signed | 0 2 2 3 1 | 1 0 1 2 3 |
| Glued vertices | 1 0 1 0 0 | 0 0 0 0 1 |
| Glued edges, signed | 0 1 1 1 0 | 0 0 0 1 1 |
| Glued faces, unsigned | 2 0 1 0 1 | 0 0 0 0 0 |
| Glued faces, signed | 0 1 0 2 0 | 0 0 0 0 0 |

For reproducibility, represent a site by the smaller of $x$ and
$x+(2,2,2)$ after reduction modulo 4. Take an oriented edge to its
initial site class and **unreduced** displacement. Compare with the
reversed pair to fix the sign. The faces have normals in the axial
and body-diagonal directions, identified up to inversion. A signed
face transforms by $d$ times the sign of the normal change. The
[checker](../checks/quotient_loops.py) also counts independent
commuting matrix entries directly as signed orbits of ordered pairs,
discarding those with a negative stabilizer. Their number equals the
sum of squared multiplicities in every row. It verifies equivariance
of the actual boundary matrices, their product zero and ranks 5
and 4. In particular quotienting edge data by exact gradients
cannot create a missing multiplicity.

By Schur's lemma the commuting unitary group is the product of
$U(m)$ over copy counts $m>0$. Even after pairing columns for
rotations, the glued rows have $m\le2$. A homomorphism from the
simple Lie algebra $\mathfrak{su}(3)$ to any such factor is zero
by dimension. Connectedness gives trivial action of SU(3). For
glued edges or vertices under full symmetry all factors are abelian,
also excluding a nontrivial SU(2) action. For signed edges the proper
group alone allows a $U(2)$ block. Allowance does not select it.

At zero momentum these counts use the entire point group. For
a jointly continuous translation-invariant action the multiplicity
of each **internal** irrep, the Haar inner product of its character
with the fiber character, is integer-valued and continuous in
momentum. It is constant on the connected torus. Triviality at zero
therefore suffices. A discontinuous momentum prescription or looking
only away from zero would not justify this step.

As a control, for rotations the isolated vertices give copy counts
$(1,1,2,3,3)$. One could insert a color action there. Even with full
symmetry, repeating a site variable three times allows a color action
on the added copies. Combining different degrees without preserving
them can also change the answer. Neither prescription follows from
the gluing rule. The result only excludes the specified carriers
and linear commuting actions.

### 2. Which hypotheses fix the charges?

As an independent input take a complex five-dimensional defining
space with an ordered $3+2$ splitting preserved by a subgroup of
SU(5). Its full block stabilizer is $S(U(3)\times U(2))$. A
$4+1$ choice yields a different subgroup, so the split matters.
The primitive central weights satisfy $3a+2b=0$ and are
$(-2,3)$ up to sign. With $z\in U(1)$ the covering map is
$$
 (C,U,z)\longmapsto\mathrm{diag}(z^{-2}C,z^3U).
$$
Choose a sixth root of the weak block determinant to recover a
preimage. The kernel is generated by
$k=(e^{2\pi i/3}I_3,-I_2,e^{i\pi/3})$. Normalize the integer
charge as $q=6Y$, $Q_{\rm em}=T^3_{\rm weak}+Y$.

Take the even exterior powers of the five. A monomial of color
degree $i$ and weak degree $j$ has charge $-2i+3j$. Using
$\Lambda^2\mathbf3=\overline{\mathbf3}$ gives the following
left-handed multiplets including a sterile singlet. The 16 is
the chiral spinor for Spin(10) in the usual lift. The element
$-1$ in the spin cover acts as minus the identity on spinors,
so the global group SO(10) would need additional lift data.

| Multiplet | $(i,j)$ | $(SU(3),SU(2))$ | $q$ | Alternative $q$ |
|---|---|---|---:|---:|
| $Q$ | 1,1 | 3,2 | 1 | 1 |
| $u^c$ | 2,0 | anti-3,1 | -4 | 8 |
| $d^c$ | 2,2 | anti-3,1 | 2 | -10 |
| $L$ | 3,1 | 1,2 | -3 | -3 |
| $e^c$ | 0,2 | 1,1 | 6 | -6 |
| $N^c$ | 0,0 | 1,1 | 0 | 12 |

For a representation with color triality $i$ and weak parity $j$,
descent through the full center requires
$2i+3j+q=0\bmod 6$. Both columns obey this. A kernel element
on $Q$ forces both simple factors to be scalar, and fixes $z$
from their product. Thus the common kernel on each list is exactly
$\langle k\rangle$. The alternative has the same *nonabelian*
multiplets, with a charged last singlet. It is not the exterior
assignment. In particular it does not reproduce the observed
electric charges.

In four spacetime dimensions the color cubic coefficient cancels
between two fundamentals and two conjugates. The weak doublet has
opposite Cartan weights and zero cubic trace. Four doublets pass
the ordinary mod-two count. With $q_Q=1$ fixed, the mixed color,
weak and gravitational equations give, in the same order as above,
$$
 (1,u,-2-u,-3,e,6-e).
$$
Indeed the linear tests are $2+u+q_d=0$, $3+q_L=0$ and the
dimension-weighted charge sum zero. The dimension-weighted cubic
sum is $18((e-3)^2-(u+1)^2)$. Thus at the full central quotient
the complete integer choices with these multiplets and this normalization
are $u=-4+6m$ and $e=3\pm(u+1)$, $m\in\mathbb Z$. The sign exchanges
the two last singlets. A **neutral** last singlet would set $e=6$
and give $u=-4$ or $2$, just exchanging the two anti-triplet labels.
This extra condition must come from somewhere. The ambiguity is
related to the familiar mixing with baryon minus lepton number
and a rescaling. For instance the alternative is
$-3q_{\rm usual}+4[3(B-L)]$ in left-handed notation.

### 3. Genuine transport tests for both factors

Let $G_\Gamma=(SU(3)\times SU(2)\times U(1))/\Gamma$ for any
subgroup of $\langle k\rangle$. A bare weak half trace changes sign
under $k$. In particular using the pure SU(2) Wilson action on a
quotient containing a weak sign would depend on the lift. Use the
following two representations, which descend even for the full kernel:
$$
 V_2=z^{-3}U,\qquad V_3=z^{-2}C .
$$
The first is the lepton doublet and the second is conjugate to
the usual $d^c$. These are probe choices. We continue using them
even when discussing a different assignment. The abelian factors
of the two probes cancel in each commutator.

Take neighboring spatial faces $A,D$ sharing one edge and no
other vertices except its ends. Use common base point and orient
the shared edge first in $A$ and last, reversed, in $D$. The trace
of $AD$ is the outer trace by cyclic cancellation. Set
$$
 J_m=1-\frac1m\operatorname{Re}\operatorname{tr}
 [V_m(A),V_m(D)]_{\rm group},\qquad
 [P,R]_{\rm group}=PRP^{-1}R^{-1}.
$$
Then $J_m=\|PR-RP\|_F^2/(2m)$ by unitarity, so the tests are
nonnegative, gauge invariant, independent of all lifts and zero
precisely on commuting pairs in that representation. For the
three complex half traces $x,y,w$ of $V_2(A),V_2(D),V_2(AD)$,
$$
 F=1-|x|^2-|y|^2-|w|^2+2\operatorname{Re}(xy\bar w)=J_2/2.
$$
Indeed $x,y,w$ acquire phases $\alpha,\beta,\alpha\beta$ relative
to the SU(2) lifts. Removing them gives the real half traces of two
unit quaternions and their product. Writing the imaginary vectors as
$v,b$, the product scalar is the product of scalars minus $v\cdot b$.
Substitution gives $F=|v\times b|^2$ and the quaternion difference
of the two products is $(0,2v\times b)$. Hence $0\le F\le1$.
Independent arbitrary phases for the three readings would break
this argument. The complex observations are joint, with a prescribed
orientation. The real parts alone need not determine the statistic.

Three traces are **insufficient** for the analogous color test.
With $\omega=e^{2\pi i/3}$ take $P=\mathrm{diag}(1,\omega,\omega^2)$
and $R$ either $P$ or a cyclic permutation matrix. In both cases
the traces of $P,R,PR$ vanish. The first pair commutes, while the
second commutator is $\omega^{\pm1}I_3$ and $J_3=3/2$. All matrices
are special unitary. They are realized on the chosen patch by
assigning one private edge per face and identities elsewhere.
The additional commutator path thus makes a measurable difference.

### 4. Joint lower bound for a finite interacting law

Use the periodic Kelvin geometry with at least two conventional
periods on each axis, or the cubic control with at least three.
Adjacent pairs of the required kind exist in both. In the Kelvin
case the union has coordinate spans at most seven in the above units,
less than the shortest axial period eight. The cubic spans are at
most two sites in coordinate difference. Keep a fixed spatial
spacing and time step, with one Euclidean time direction. Consider
a finite slab with the two selected links in an interior time row,
or a single spatial lattice. Use probability Haar per independent
$G_\Gamma$ link and real dimensionless face costs
$$
 S=\sum_{f,\rho}\lambda_{f,\rho}
 \left(1-\operatorname{Re}\operatorname{tr}\rho(H_f)/\dim\rho\right)
$$
for finite unitary representations of the chosen group,
$\lambda_{f,\rho}\ge0$, with $H_f$ the ordered holonomy.
Let $B$ bound the sum of all incident coefficients at **each**
selected private edge, including the two time strips where present.
Boundary weights must be independent of those links. This includes
stationary slab endpoints if constructed with a true positive
Perron normalization. We do not need a spectral estimate.

Condition on the other links. The varying costs lie in $[0,4B]$,
counting a common face at most once. The conditional density with
respect to two independent Haar links is at least $e^{-4B}$ because
its normalizing integral is at most one after removing fixed costs.
Under this reference law $A,D$ are independent Haar by left and
right invariance and inversion. Lift via probability Haar on the
product group. Its pushforward is Haar by translation invariance.
The color and weak variables in the lifted reference law are
independent. No independence of the **interacting** holonomies
has been assumed.

Averaging $PRP^{-1}$ over Haar $P\in SU(m)$ gives
$(\operatorname{tr}R/m)I$ by conjugation invariance. Then
$\int|\operatorname{tr}R|^2\,dR=1$ by orthogonality. Thus
$\mathbb E_{\rm Haar}J_m=1-1/m^2$. In particular the joint test obeys
$$
 \mathbb E(FJ_3\mid\text{other links})\ge
 e^{-4B}\frac38\frac89=\frac13 e^{-4B}.
$$
Since $J_3\le2$, both factors are noncommuting on a set of conditional
probability at least $e^{-4B}/6$. This even rules out mixtures
in which **at each sample** one factor or the other commutes.
The same unconditional lower bound survives any weak local limit
with a common $B$, by continuity. It vanishes as a guaranteed bound
when $B$ diverges.

For the gauge part of Eq. (7) of Bakker, Veselov and Zubkov put
$z=e^{i\theta/3}$ in that expression. In units of the common
nonnegative coupling the coefficients are $2,1,6,3,3$ for the
real normalized traces in $z^{-3}U$, $z^6$, $z(C\otimes U)$,
$z^{-2}C$ and $z^4C$. The weak trace is real before multiplying
by a phase. Each term passes the central test. This is a local
character match. For these terms alone one may use
$B=15\max_e\sum_{f\ni e}\beta_f$. Extra weights require their own
bounds. We do not assert equality of configuration spaces after
a branch choice, or apply the result to a fermion determinant.

If, after conditioning on all color and abelian lifts, the weak
dependence involves only constant and fundamental terms linear
in each single weak link (as here for the five terms on simple
faces), a sharper weak test also holds. The magnitude of each
linear coefficient is at most its coupling by the normalized
character bound. Write $B_2$ for the incident sum over the weak
terms only. The conditional weak one-link density on the unit
three-sphere is proportional to $\exp(\rho b\cdot Q)$ with
$\rho\le B_2$, $|b|=1$. Use independent Haar lifts **before**
conditioning. A squared projection of rank $j$ has conditional
mean at least $j/(4+B_2)$. To see this, split the tilt vector
between the plane and its orthogonal complement. Expand the
exponential, integrate the odd terms to zero and use the spherical
squared-coordinate moments $(1/2)_l/(j/2)_l$ in the plane. The
total even degree $2n$ has weight proportional to
$(\rho/2)^{2n}/(n!(n+1)!)$. Within it, the projected squared
length has a beta mixture with parameters
$(j/2+l,(4-j)/2+n-l)$ for $0\le l\le n$: these are the Haar
parameters shifted by the two even powers. The weights are
nonnegative. The ratio of consecutive total weights gives
$\mathbb E[n(n+1)]=\rho^2/4$. Jensen on the mean lower bound
$(j/2)/(2+n)$ gives the assertion. Conditional on the other
holonomy, $F$ is its imaginary squared length times a rank-two
projection. Average first on one private link, then bound the
other imaginary squared length by the rank-three estimate on
the other link, using iterated single-link conditioning. This
gives $\mathbb E F\ge 6/(4+B_2)^2$. For the five terms above use
$B_2=8\max_e\sum_{f\ni e}\beta_f$. This bound alone supplies no
joint estimate by multiplication under the interacting law.

## Adopted results

The spatial obstruction follows from explicit incidence and
characters. The conditional matter and Wilson comparisons use
standard representation theory and compact-group integration.
Run `python -B checks/quotient_loops.py` with the standard library.
It checks the two spatial symmetry groups, incidence matrices,
the exterior list, anomaly arithmetic including a failing control,
3,600 phased weak pairs and the color example by rational arithmetic.
It does not numerically sample a functional integral.

## Limits and pending checks

A truncated octahedron is a hypothesis here. Neither its
stability nor the choice of local field space, symmetry breaking,
fermions, their masses or couplings is derived. A nonzero joint
test does not distinguish these groups from every possible group.
No contraction rate is transferred from pure SU(2) to the product
or quotient theories. No continuum, global anomaly classification,
empirical or external verification claim follows.
