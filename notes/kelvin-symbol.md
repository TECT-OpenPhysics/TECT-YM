# A sharp momentum bound for the lowest Kelvin Wilson energy

Keep the spatial period length $\ell$ fixed and take continuous
Euclidean time in the [Wilson transfer](kelvin-transfer.md).
Use $n\ge2$ conventional cells in each direction, or the infinite
stationary system. Momentum $p$ is the angle for translation by
$\ell$. Write $E_1$ for the **lowest** of the six energies above
the actual vacuum in the isolated square band. Put $x=\tau g_4$,
$y=\tau g_6$, with time $\tau>0$, spatial energies $g_d$ and
$\hbar=1$. A conservative sufficient domain is
$$
 x,y>0,\qquad z=\max(128x,1024y)\le 10^{-11}.
$$
Put $q=2\pi\lfloor n/2\rfloor/n$ on a finite grid, $q=\pi$ at
infinite volume and $Q=(q,q,q)$. Use shortest representatives
in $[-\pi,\pi]$. Then
$$
 0<\frac{E_1(Q)-E_1(0)}{3q^2}
    =\min_{p\ne0}\frac{E_1(p)-E_1(0)}{|p|^2}.                    \tag{1}
$$
Exactly the farthest corners $|p_i|=q$ attain this minimum.
These are also exactly the maxima of $E_1$. Zero is its unique
minimum in momentum. If exactly $j$ coordinates are $\pi$ modulo
$2\pi$, the lowest energy has multiplicity $1,2,2,6$ respectively
for $j=0,1,2,3$. Multiplicities use conventional translations.
Opposite momenta retain their own fibers when distinct. Odd
periods have no seam samples.

With $r=\cos(q/2)$, $\kappa=29/5728320$ and $\epsilon=1/1000$,
$$
 E_1(Q)-E_1(0)=\frac{8\kappa x^2 y^2}{2\tau}
 (5-2r-2r^2-r^3+\delta), \qquad |\delta|\le2\epsilon.           \tag{2}
$$
This gives a volume independent positive estimate since $0\le r\le1/2$.
For physical wave number the quadratic constant gains $\ell^2$.

## Sources and scope

* [The physical band calculation](kelvin-audit.md), sections
  4-7, supplies the identification of the physical spectrum,
  overlap and thermodynamic limit at $100(3x+10y)\le1$. We use its
  operator bounds below. The [motion calculation](kelvin-motion.md)
  obtained a qualitative lower bound and a curvature. Here we
  recalculate the hopping by spectral moments, give a numerical
  domain and determine the extremizers and seam ranks.
* The search included Hamiltonian strong coupling, glueball
  dispersion, Kelvin cells and BCC Voronoi graphs. In the
  [Hamiltonian comparison, (31)-(34)](https://www.andrew.cmu.edu/user/cmorning/static_potentials/SU2_3D/SC/strong_coupling.pdf#page=6)
  the spin Casimir gives $3/4$ for one fundamental link. Multiplication
  by four is required on our unit sphere. We recalculate the
  vacuum subtraction. [Yarotsky, Theorem 1](https://arxiv.org/pdf/math-ph/0412040#page=3)
  treats perturbative ground state stability under its own local
  hypotheses. It supplies no extremizer used here. No external
  dispersion coefficient or priority assertion is needed.

## Verification

### A uniform analytic matrix

Write $F$ for the full fundamental trace, with Haar norm one.
Dropping a scalar, $2\tau H=L-U$ where $L$ sums positive kinetic
operators on unit three-spheres and
$U=x\sum_u F_u+y\sum_h F_h$ runs over squares and hexagons.
All operators act on the gauge invariant space. Each degree $j_i$
costs $c_i=j_i(j_i+2)$. The only nonconstant free states below
18 are square traces of cost 12. Each link belongs to one square
and two hexagons. The small tori are included in the physical
band calculation.

Write $P$ for the free square projection and $P_0$ for projection
away from Haar constants. In product Fourier blocks use the sum
of trace norms and the anchored norm
$\|S\|_*=\max_i\sum_{J:j_i>0} c_J\|S_J\|_1$, $c_J=\sum_i c_i$.
For the bilinear gradient product $\Gamma$,
$$
 \|L^{-1}P_0\Gamma(S,T)\|_*\le(2/9)\|S\|_*\|T\|_*,
 \qquad \|P_0\Gamma(S,f)\|\le\|S\|_*\|Lf\|/9.
$$
The contraction on a link costs at most $\sqrt{c_i c'_i}$
by the row and column Casimir identities. Tensor product followed
by block pinching and multiplicity trace does not increase the
product of trace norms. Use $\sum_i\sqrt{c_i}\le c_J/\sqrt3$
and $\sqrt{c_i}\le c_J/\sqrt{27}$ from the minimum four active
links, anchoring either factor in the first bound. This works
with complex coefficients.

On $|x|\le1/128, |y|\le1/1024$ the equation
$S=L^{-1}P_0(U+\Gamma(S,S))$ maps the radius $R=3/10$ ball into
itself with strict slack and Lipschitz constant at most $4R/9$.
The linear contribution is at most $16/128+128/1024=1/4$.
A cyclic trace has coefficient a permutation matrix on the product
of its defining spaces for coherently oriented links. Since
the squares have disjoint links, choose orientations coherent
on every square simultaneously. Thus all square blocks have
trace norm 16. For a hexagon in these coordinates use Schur
orthogonality. Its one product block has dimension 64 and
Hilbert-Schmidt norm 8 since the full trace has Haar norm one.
Cauchy-Schwarz gives trace norm at most 64. No invariance of
trace norm under a partial transpose is needed. At real parameters
$e^S$ is the positive ground state by the product rule. Conjugation
with its energy removed, modulo constants, gives
$D=L-2P_0\Gamma(S,\cdot)$ with relative bound $2R/9$. This is
the actual interacting subtraction. The kinetic domain and
elliptic membership are as in section 4 of the physical calculation.

On $|\lambda-12|=3$, $\|L(\lambda-L)^{-1}\|\le6$. The Neumann
ratio is at most $2/5$, giving $\|\Pi-P\|\le2/3$ for the Riesz
projection. In
$$
 A=PD\Pi P(P\Pi P)^{-1}
$$
the inverse on the square span costs at most 3. Inserting
$\lambda-12$ in the contour costs at most $3/(1-2/5)$, so
$\|A-12I\|\le15$. The uniform physical isolation is used only in
the smaller real region. Every absolute column sum at bidegree
$(i,j)$ is bounded by $15\cdot128^i1024^j$ by Cauchy's formula
and equality of square norms. Absolute row sums obey the same
bound. Signed permutations, translations and body centering act
transitively, so all row sums agree, all column sums agree, and
the totals coincide. This allows a nonsymmetric matrix.

The coefficients attach one connected cluster to the starting
square. Each gradient contraction needs a shared link, kinetic
multipliers preserve support, and products in the projection
inverse concatenate through a square in the preceding support.
Adjacent face centers differ by at most $1/2$ in each coordinate
in units $\ell$. A final square has a link in the resulting
support. At degree $m=i+j$ this bounds twice the displacement in
each coordinate by $m+1$. Use shortest periodic lifts, averaging
ties separately. They agree in phase at allowed momenta. For
$n$ larger than a constant times $m+1$, all such clusters lift
uniquely from an anchor with the same incidence and coefficients.
The resulting symbols converge with every fixed number of derivatives
on smaller disks by summation. Finite interpolation only serves
these bounds. The earlier physical identification along allowed
grids supplies the limiting band.

### Parity, ground energy and an independent moment calculation

Square labels are the six nonempty proper subsets $a$ of
$\{1,2,3\}$, at offsets $\mathbf1_a/2$. A diagonal dual bond from
$j$ to $j+\sigma/2$, $\sigma_i=\pm1$, has six incident squares
at $j+\sigma_i e_i/2$ and $j+\sigma/2-\sigma_i e_i/2$.
The other six hexagons on its six edges have distinct centers
$j+\sigma/4\pm\sigma_i e_i/2$, including at period two.
Parallel axial bonds must retain their midpoints.

Link signs force the odd inserted faces together with the endpoint
squares to form a closed set. A nonempty set needs a hexagon and
six distinct neighbors. Seven faces would force every marked
hexagon to touch every other marked face. A square needs four
hexagons. Three mutually touching hexagons are impossible because
the diagonal bonds lie in a bipartite graph and would share one
endpoint, with three pairwise axial neighbors among cube corners.
This excludes seven also when all are hexagons. At arbitrary
order axial bond parities on each center coset have zero sum on
each unit plaquette by coning to a neighboring opposite center
and summing the four dual triangles. Nontrivial circulation marks
at least $n^2$ parallel lines. Otherwise the marks are differences
of a binary potential, with at least $2d n^{3-d}$ marked bonds
if it varies in $d>0$ directions. Thus a nonempty set of at most
three marked squares is impossible. Offsite entries need at least
two square insertions. A single hexagon cannot close. At $y=0$
the link sets of the squares factor, and the positive product
ground state and its one-square excitations give a scalar band.
It follows that every offsite term has $x^2y^2$ as a factor and
degree five is absent. The real-space onsite term $d_0$ is scalar.

At degree two the vacuum shift is
$-N_4x^2/12-N_6 y^2/18$ with $N_d$ the face counts. Disjoint faces
cancel it. Two square transitions through the vacuum and the
two-square state cancel by $1/12-1/12=0$. A repeated excited square
gives $1/12-1/20+1/12=7/60$ by $F^2=1+\chi_{\rm spin\,1}$.
On a shared link the singlet gives half a fused trace, of squared
norm $1/4$. The total norm squared is one by integrating the
private links. The intermediate energies are 24 and 32. All eight
incident hexagons give $8(-1/48-3/80+1/18)=-1/45$. Hence
$d_0=12+7x^2/60-y^2/45+O((|x|+|y|)^4)$.

For another route to the fourth-order hopping, at $y=0$ use on
one square $h=L_u-xF_u$, normalized class ground and first
excitation $g,e$ with energies $a_0,a_1$, and $\Delta=a_1-a_0$.
Real signs give $g(0)=1$, $e(0)=F_u$. Mark an edge by $Tf=U_i f$,
using matrix inner product $\operatorname{tr}(V^*W)/2$. This
is an isometry. Put $A_i=h-a_0$ acting on marked functions, and
use spectral measures $\nu=\langle Tg,P_{A_i}Te\rangle$ and
$\mu=\langle Tg,P_{A_i}Tg\rangle$. Independent endpoint rotations
make each marked entry contraction scalar by Schur orthogonality.
For unnormalized matrix entries the two indices must match and
each square gives one half of this scalar. Tracing the hexagon
sums $2^6$ assignments and cancels all six halves.

At order $y^2$ the second-order reduced resolvent between different
squares has contribution per common hexagon
$$
 -\int\frac{d\bar\nu(a)d\nu(b)\prod_{i=1}^4 d\mu(t_i)}
                {a+b+\sum_i t_i-\Delta}.                       \tag{3}
$$
Indeed each square keeps its four link parities modulo simultaneous
flip. Different hexagons have different marks, since each has
six separate marked squares and no two share two edges. An
untouched endpoint gives zero by orthogonality. Other square
ground energies cancel. The marked-sector minimum is 3 at zero,
so the denominator stays positive near zero by bounded perturbation.
This calculation uses a physical orthonormal basis at finite volume.
Any analytic basis change equal to the identity initially preserves
the first nonscalar Taylor term since all lower terms are scalar.

The first three moments of $\nu$ satisfy
$$
 m_0=m_1=0,\qquad m_2=4\langle g,L_i e\rangle
       =\langle g,L_u e\rangle=x\langle g,F_u e\rangle.
$$
In fact $A_i Tf=T(h-a_0+3)f-2\sum_b(X_b U_i)X_b f$ for the three
unit edge derivatives. The four matrices $U_i,X_b U_i$ are
pointwise orthonormal. Apply this identity on both sides for
$m_2$ and use square symmetry. At zero $Tg$ costs 3 and $Te$
costs 9 or 17 by the shared singlet calculation. Outside these
three isolated clusters both projected vectors are $O(x)$ in
the graph norm by bounded perturbation and the three contour
projections. Hence the omitted cross moments through degree
two are $O(x^2)$ by Cauchy-Schwarz. Within each cluster one
vector is $O(x)$, the total variation is $O(x)$ and the width
is $O(x)$. Thus the first-order masses at $3,9,17$ solve
$\sum_E E^j w_E=\mathbf1_{j=2}$ for $0\le j\le2$. They are
$(4,-7,3)/336$. The spectator measures tend to $\delta_3$.
In (3) the four spectator energies cancel the free gap 12.
The leading coefficient per contact is consequently
$$
 -\sum_{E,F}\frac{w_Ew_F}{E+F}=-\frac{29}{5728320}.
$$
This also checks the sign without using a time-ordered expansion.

### The full folded symbol and crossings

Put $c_i=\cos(p_i/2)\in[0,1]$ and $B=(d_0 I-A)/(8\kappa x^2y^2)$.
Each of the eight hexagons of a square reaches one square of
each other label, with equally frequent signs in the differing
coordinates. Thus $B=T+D_1$ where
$$
 T_{aa}=0,\qquad T_{ab}=\prod_{i\in a\triangle b}c_i\quad(a\ne b).
$$
Reflections fix each label modulo translations. Each phase
therefore contributes a product of Chebyshev polynomials
$T_{2|\Delta_i|}(c_i)$ for displacement $\Delta$, odd precisely
in the differing coordinates. Reciprocal seam changes conjugate
by the diagonal signs $(-1)^{\mathbf1_{i\in a}}$. These facts
include ties of the shortest lifts. Use $|T_l'|\le l^2$ and
$|T_l(c)|\le l c$ for odd $l$ on $[0,1]$ by the multiple-angle
sine inequality. Each absolute row sum of $D_1$ or of a first
partial in $c$ is at most $\epsilon$. Also
$|(D_1)_{ab}|\le\epsilon\prod_{i\in a\triangle b}c_i$.
Indeed all three estimates are bounded by
$$
 \frac{15\cdot128^2\,1024^2}{8\kappa}
 \sum_{t\ge2}(t+1)(t+5)^3 z^t
 \le\frac{15\cdot128^2\,1024^2}{8\kappa}
       \frac{3\cdot7^3 z^2}{1-3z}<\epsilon .
$$
Here the remaining degree is $t=m-4$ and removing the onsite
term only deletes one displacement.

The matrix $B+\epsilon I$ is nonnegative. Write $b(c)$ for the
Perron root less this shift. At physical momenta it gives the
lowest energy through $2\tau E_1=d_0-8\kappa x^2y^2 b(c)$.
The blocks are indexed by fixed memberships on zero coordinates
of $c$. For zero through three such coordinates their sizes are
$(6),(3,3),(1,1,2,2),(1,1,1,1,1,1)$. Each block is irreducible
or a singleton. Complementation by body centering pairs the two
triples and the two doubles. At $c=0$ all diagonal entries agree
by permutation and complementation. On two seams with remaining
coordinate $u>0$, a double has row advantage at least
$(1-3\epsilon)u$ over a singleton by the derivative bound.
This proves the asserted multiplicities without dividing by an
internal gap.

Write $b_t=b(t,t,t)$. At equal arguments the row sums are equal
and the matrix is symmetric. Permutations and complementation
can interchange any two labels as an ordered pair. The leading
row sum of a singleton $i$ or its complement is
$f_i=(1+c_i)(c_j+c_k)+c_1 c_2 c_3$, where $j,k$ are the other
coordinates. Thus $b_t=2t+2t^2+t^3+O(\epsilon)$ with absolute
error at most $\epsilon$. For $h=\max(c_i-r)$ compare $B$ with
its symmetric entrywise minimum with its transpose. After shifting,
monotonicity and the constant unit vector bound $b(c)$ below by
the mean row sum of that minimum. Relative to $(r,r,r)$ each
error entry loses at most $3\epsilon h$. The leading entries
increase weakly and four directed entries gain $h$ on a largest
axis. Hence $b(c)-b_r\ge(2/3-18\epsilon)h$. This proves the
maximum energy assertion, also on odd grids.

### Sharp ratio

Put $t_i=(1-c_i)/(1-r)$, $S=\sum_i t_i$, and let $P_m$ be the
probability of a mixed outcome in three independent Bernoulli
trials of parameters $t_i$. For row $i$ compare the leading
row sum with the chord $5+(S/3)(f_i(r,r,r)-5)$. At binary vertices
the chord surplus is zero for all equal. Divided by $(1-r)^2$,
it is $(r+4)/3$ for a single success, $2(r+1)/3$ for two
including $i$, and $(2r+5)/3$ for two excluding $i$. Multiaffine
interpolation gives surplus at least $P_m/12$.
For the error row sum its deviation from its own chord is at most
$2\epsilon(1-r)S(3-S)/3$ by comparison to the two endpoints.
Indeed $S(3-S)=\sum_i t_i(1-t_i)+2P_m\le3P_m$ by the sum
of squared pair differences. The maximum row bound therefore gives
$$
 b_1-b(c)\ge (b_1-b_r)S/3+P_m/14 .
$$
Since $\sin u/u$ decreases on the required interval,
$t_i=\sin^2(p_i/4)/\sin^2(q/4)\ge p_i^2/q^2$.
The mixed probability is positive except at the origin and
the farthest corners. This proves (1) and (2). The simple
infinite-volume branch at zero has Hessian in $2\tau E_1$
equal to $2\kappa x^2 y^2(3+\delta')I$, $|\delta'|\le\epsilon$,
by the row derivative bound and the two constant eigenvectors
at $c=(1,1,1)$. This agrees with the earlier kinetic mass.

## Adopted results

The sharp constant uses the actual two sampled endpoint energies.
It converges to the infinite-volume endpoint expression by the
coefficient convergence above. The physical separation from higher
energies and the loop weight are inherited on the stated domain.
Run `python -B checks/kelvin_symbol.py`. It checks the
moments and shifts by rational arithmetic, builds the contacts
at periods two through five and tests the seam sizes, polynomial
slacks and derivative bound. The floating grid test through period
19 checks the leading row comparison only. The proof of the
perturbed assertion is analytic.

## Limits and pending checks

On either axis all six energies agree at all momenta in the small
region. No positive uniform curvature as a coupling vanishes is
claimed. The sufficient rectangle is small and no optimal coupling
threshold is asserted. The result uses a fixed spatial regulator,
a specified Wilson action and continuous time. The comparison
with a microscopic cell law, spatial regulator removal and the
continuum mass gap remain separate questions. No formalization of
the analytic proof or external review is claimed.
