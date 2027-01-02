# How long can face data predict a loop, and can a mixture agree with Wilson?

We study a particular reading of a nonzero complex triple on a
Kelvin lattice. Ordered changes of two-dimensional frames can be
noncommutative. There are two distinct tests of that observation.

* Continuous initial values on all faces determine the quadratic
  time coefficient of a two-loop measurement in the real initial
  chart below. The cubic coefficient can differ. Even any fixed
  finite number of ambient derivatives on all faces can leave a
  later time coefficient undetermined.
* Giving the interior a probability law changes the question.
  Three loops at one vertex give a separate equal-time test. With
  explicit bounds on their sampled chart, **every** mixture of
  such readings differs from a finite Wilson law with a specified
  interaction bound. We give the error, scale and a counterexample
  to extending the sign test to arbitrary samples.

The two tests have different hypotheses. The second requires no
assumption on a time evolution. The first uses the local classical
equations, with no identification of their clock with Euclidean time.

## Sources and scope

The search included TECT Cell, Kelvin space, tetrakaidekahedral and
truncated octahedral graphs, BCC cells, brane bricks, composite gauge
fields, Wilson actions, observability and non-Abelian quantum geometry.
A name match or a shared polyhedron cannot identify an evolution.
Here is what can be checked across the models.

| Passage | Comparison and limit |
|---|---|
| [Pilot, section 3](https://www.scirp.org/pdf/jhepgc_2181695.pdf#page=15) and [Nahum and Chalker, Fig. 3](https://arxiv.org/pdf/1112.4818#page=6) | There is an earlier physical space hypothesis and a distinct model with loops on the BCC Voronoi edges. We use the incidence from [direct construction](kelvin-cells.md). The [chord checks](near-plane.md) explain why the proposed length inference is withheld. |
| [Franco, Lee and Seong, Fig. 6 and following paragraph](https://arxiv.org/pdf/1510.01744#page=12) | A periodic brick encodes a two-dimensional quiver. Pairing opposite faces gives four hexagon pairs and three square pairs for the single brick. The prose count of four squares is inconsistent with the three paired Fermi fields. Counting six follows independently from the six axial bisectors. This use of a three-torus supplies no spatial Wilson time evolution. |
| [Kavaki and Lewis, geometry and Eq. (22)](https://arxiv.org/pdf/2401.14570#page=5) | Three links at a triamond site and ten steps per elementary path differ from four incident links and the four- and six-step paths here. |
| [Balakrishna and Mahanthappa, Eqs. (5)-(6)](https://arxiv.org/pdf/hep-th/9503096#page=5) and [Sjoqvist, Kult and Aberg, Eq. (22)](https://arxiv.org/pdf/quant-ph/0607198#page=4) | If the columns of $S$ are an orthonormal frame of a complex two-plane, $Z=S^*$ satisfies $ZZ^*=I_2$. The traced expression in (6) without its prefactor reduces to $\|(I-SS^*)\partial S\|_F^2$ by differentiating $S^*S=I$. This checks a kinematic identity. We prescribe successive polar factors and import no large-flavor dynamics or integration measure. |
| [Ruseckas et al., Eqs. (9)-(10)](https://arxiv.org/pdf/cond-mat/0503187#page=3) and [Zhao et al., Eqs. (1)-(4)](https://arxiv.org/pdf/2608.12221#page=2) | The curvature changes by conjugation and uses the skew part of a projected derivative Gram matrix. We fix signs by computing polar words directly. Our three spatial directions and one complex normal differ from a four-parameter second-Chern bound. |
| [Tong, section 3](https://arxiv.org/pdf/1705.01853#page=8), [Bakker, Veselov and Zubkov, Eq. (7)](https://arxiv.org/pdf/hep-lat/0502006#page=4) and [Creutz, introduction](https://arxiv.org/pdf/2501.01833#page=2) | Global center choices matter for line probes. A coupled plaquette action can be tested by the weak reading below. The Wilson fermion proposal has additional Higgs and matter inputs. Our bound requires a positive bounded local conditional density. No fermion determinant or continuum construction is inferred. |
| [Krener, Eqs. (33)-(35)](https://www.eolss.net/sample-chapters/c18/E6-43-21-15.pdf#page=6), [Horstmeyer and Atay, Propositions 1-2](https://arxiv.org/pdf/1607.01237#page=5), [Chorin, Hald and Kupferman, Eq. (2.10)](https://arxiv.org/pdf/math/0101022#page=7) | Compare output derivatives on a fiber of initial measurements. A deterministic prediction gives identical derivatives whenever they exist. This implication needs neither a finite-dimensional rank criterion nor analytic time dependence. A conditional prediction with unresolved data is a separate possibility. |

We use the paths, time convention and verified initial expansions of
[loop onset](loop-onset.md) and [boundary recovery](boundary-data.md).
The new comparisons concern subsequent derivatives and a signed
three-loop statistic. These are scoped calculations. The search
does not establish priority.

## Verification

### Setup for the time question

Use angular variables $(x,y,z)$ with period $2\pi$ and the two
centers $0,(\pi,\pi,\pi)$. Write coordinates in units of $\pi/2$
for the following paths, closed by returning to their first entry.
$$
 P=(A,B,G,H),\quad R=(A,B,U,D,C,V),
$$
$$
 A=(-2,-1,0),\quad B=(-2,0,-1),\quad G=(-2,1,0),\quad H=(-2,0,1),
$$
$$
 U=(-1,0,-2),\quad D=(0,-1,-2),\quad C=(0,-2,-1),\quad V=(-1,-2,0).
$$
The letters $P,R$ also denote the ordered products of the unitary
polar factors of $S_i^*S_j$ along the words. At chart coordinate
$a\in\mathbb C^2$ take $S(a)=(I,-a)^* (I+aa^*)^{-1/2}$, where the
first factor stacks $I$ over $-a^*$. This frame spans the plane
normal to $(a,1)$. Let $C_0(\tau)=[P,R]$ denote the matrix
difference $PR-RP$ at time $\tau$ and put $F=\|C_0\|_F^2/8$.
An arbitrary common base-frame change leaves this number fixed.

Use the local equation
$$
 u_\tau=-i\alpha N^2u+L(j^2 u,b),\quad b_\tau=D(u,b),\qquad
 N=-\Delta,\qquad \alpha>0,
$$
where $j^2$ denotes all spatial derivatives through order two and
the functions are smooth in real coordinates. Assume the needed
classical time derivatives exist. A sufficient Hamiltonian class
is described below. For $s=\pm1$ take the initial triple and a
common scalar partner in the form
$$
 u_s=c_\epsilon e^{iw\cdot\theta}(1+\epsilon f)
          \binom{\epsilon Z_s}{1},\qquad w=(0,1,1),\quad
 Z_s=(I+sTJ)(X+e_2),
$$
$$
 J=\begin{pmatrix}0&1\\-1&0\end{pmatrix},\quad
 f=\cos x\cos y+\cos y\cos z+\cos z\cos x,\qquad d=(3-f)/4 .
$$
Here $c_\epsilon$ is common and bounded away from zero. $X$ is
the real two-vector from boundary recovery. Its two entries sum
the products $\prod_i k(\theta_i-\pi b_i/2)$ over the respective
sets $\{(0,2,1),(2,0,3)\}$ and
$\{(0,2,3),(2,0,1),(0,3,2),(2,1,0)\}$, where
$k(t)=(1+2\cos t+\cos 2t)/4$. The labels on $R$ are
$0,e_1,0,e_2,e_2,0$. The two real sign choices have exactly
equal pointwise norms by skew symmetry. At the vertices $T=0$,
$d=1$. At the centers $d$ has at least a double zero.

Assume fixed sites or translations by the moving nondegenerate
density maxima, with the diagonal half shift preserved. Assume
the common initial imaginary chart velocity divided by $\epsilon$
has the value from boundary recovery, Eq. (1), up to terms
annihilated by $qB$ and $O(\epsilon)$:
$$
 qB(Y)=r=m-\alpha t,\quad t=(2,-4),\quad
 B(Y)=[Y_A-Y_U,\;Y_U+Y_D-Y_C-Y_V],\quad
 q(M)=(M_{11}-M_{22},M_{12}+M_{21}).
$$
Here and below this formula for $r$ denotes the leading term as
$\epsilon\to0$. In the cited equation $m=q(MJ/2)$ for its symmetric
matrix $M$. We require $r\cdot t<0$ and bounded normalized velocities.
For example the linear equation $L=D=0$ with fixed sites satisfies
this hypothesis with $m=0$. We do not assume that the common phase
of a position-dependent carrier is a symmetry of the equations.

### Which derivative separates the two fields?

For a time order $j\ge2$ suppose the perturbation vanishes to
order at least $4j-1$ at all vertices, and through derivative
$4j+1$ at the centers. A zero of order $k$ means that derivatives
of degree less than $k$ vanish. Inductively the $j$th time
derivative of the vector equals
$$
 (-i\alpha)^jN^{2j}u+\text{a function of spatial derivatives through }4j-2.
$$
Indeed applying the principal part adds four derivatives, whereas
a term using a lower part even once gains at most two in that
step. The formula also holds for non-holomorphic lower terms by
the real chain rule. The scalar equation is order zero.

The derivatives of center positions agree through order $j$.
Differentiate the spatial gradient of the density at a maximum,
solving at each step with the common invertible Hessian. At order
$k$ this needs spatial derivatives through $4k+1$. The translated
sites therefore have the same derivatives. At a site all terms in
the $j$th material derivative involving motion use spatial order
at most $4(j-1)+1$. More site derivatives at lower time order
still fit this bound. The signs thus have equal sampled derivatives
through $j-1$. Their difference at order $j$ uses only the displayed
principal part at the **initial** site. The same chain rule applies
to the chart, including division by its longitudinal component.
That component has zero principal difference.

Let $Y_j$ be the leading imaginary chart derivative at order $j$,
taking the plus value minus the minus value and dividing by
$\epsilon$. It follows that
$$
 Y_j=2\operatorname{Im}\big[
 (-i\alpha)^j(N-2i w\cdot\nabla+|w|^2)^{2j}
                   (TJ(X+e_2))\big]
$$
at the sites. Dropping the real initial envelope in this expression
costs $O(\epsilon)$ for each fixed polynomial. The products have
$C_0(0)=0$. The hexagon retraces in the ray labels, and the
square has leading skew area $\epsilon^2J/2$. The polar factor
through degree two is $I+(ab^*-ba^*)/2$. Its real variations
commute in the two-dimensional real rotation group. Collecting
the imaginary variation of the hexagon gives $\operatorname{Sym} B$.
Consequently the common $C_0'(0)$ and the difference of the $j$th
derivatives have leading terms $i\epsilon^4[J/2,\operatorname{Sym}B]$
using respectively $Y$ and $Y_j$, with errors $O(\epsilon^5)$.
Products of lower derivatives cancel exactly in the difference.
The Frobenius inner product of these bracket maps on two real
arguments is half the dot product of their $qB$ vectors. Therefore
$$
 \lim_{\epsilon\downarrow0}\epsilon^{-8}
 \lim_{\tau\to0}\frac{F_+(\tau)-F_-(\tau)}{\tau^{j+1}}
 =\frac{r\cdot qB(Y_j)}{8j!}.                                      \tag{1}
$$
Only $j$ derivatives of the matrix commutator are needed. Multiply
the Taylor difference by the common linear term in the sum. This
accounts both for the factor two and the time factorial.

### A cubic separation with equal face values

Set
$$
 g=\sin x\sin y\sin z\prod_{\eta,\xi=\pm1}\cos(x+\eta y+\xi z),
 \qquad T=d^5g\sin(2y)\cos z .
$$
All coordinate and diagonal faces lie in the zero set of $g$.
At each vertex six of its plane factors vanish. The sine of twice
the second coordinate also vanishes. A reflection in $x$ exchanges
the signs and a common half translation preserves each field.
The preceding hypotheses hold with $j=2$. Terms of order eight
are real, and the only surviving imaginary term in one signed
perturbation is $8\alpha^2(w\cdot\nabla)N^3T$ times $J(X+e_2)$.
In hexagon order the scalar $(w\cdot\nabla)N^3T$ equals
$$
 (0,0,288,0,0,-288).
$$
In local displacements $(a,b,c)$ the degree-seven polynomial at
$U$ is $-2b^2c\,H$, at $V$ its negative, with
$H=\prod_{\eta,\xi=\pm1}(a+\eta b+\xi c)$.
Only the $c$ derivative contributes at $U$. For independent
standard normals $(a,b,c)$ one has $\mathbb E[b^2c^2H]=3$ by
expanding $H=\sum a^4-2\sum_{i<k}a_i^2a_k^2$ in the three
variables. Integration by parts and
$\Delta^n p(0)=2^n n!\mathbb E[p]$ for homogeneous degree $2n$
give $2\cdot48\cdot3$. The latter identity follows on monomials
by the even Gaussian moments. At sites with odd second graph
coordinate the polynomial is odd in $a$, and at sites with odd
third coordinate $\cos z$ supplies one more zero. The program
also checks the shifted eighth-order Fourier multiplier directly.

Since $J(X+e_2)=e_1$ at $U,V$, $qB(Y_2)=-2304\alpha^2 t$.
Thus (1) is **$144\alpha^2(\alpha|t|^2-m\cdot t)>0$**.
The common quadratic coefficient is fixed exactly for each
$\epsilon$ by the six incident face planes, as shown in boundary
recovery. The cubic difference is strict for all sufficiently
small fixed positive modulations. Reversing the carrier reverses
the odd multiplier. A zero carrier kills it. This is consistent
with time reversal for conjugate data in a reversible law.

### Arbitrarily many face derivatives

For any positive **odd** integer $l$ take $j=3l$ and
$$
 T=d^{2j+1} g^{2l}\sin x\cos z .
$$
All ambient derivatives through $2l-1$ agree everywhere on every
face. At vertices the perturbation has order at least $12l=4j$.
At $U,V$ the homogeneous forms are respectively plus and minus
$(bcH)^{2l}$, while at the other sampled sites the order is higher.
The even power and the sign factor preserve the half shift and the
reflection pairing. Put
$$
 L_l=2^{2j}(2j)!\,\mathbb E[(bcH)^{2l}]>0,\qquad
 \sigma=(-1)^{(j+1)/2}.
$$
The highest symbol alone survives. Then $Y_j$ at $U,V$ equals
$\pm 2\sigma\alpha^j L_l e_1$. In (1) the answer is
$-\sigma\alpha^j L_l(r\cdot t)/(8j!)$, which is nonzero.
All earlier coefficients of the two outputs coincide. In
particular the first differences for $l=1,3$ occur at orders
four and ten. For every fixed finite list of initial ambient
derivatives, even with finitely many initial time derivatives
of the face fields and the measured output, choose $l$ so large
that every requested mixed spatial and temporal derivative uses
at most $2l-1$ spatial derivatives of the initial fields. The
moving-face chain rule uses the common site derivatives as well.
This gives an obstruction to deterministic prediction on the
union of the prepared families. The inputs vary with $l$.
This argument says nothing about infinite jets, time histories
on an interval, or a conditional expectation under a prescribed law.

### Regularity and cutoff order

For the Hamiltonian class of loop onset, section on sufficient
smoothness, the following extends the required derivative count.
Use smooth finite-mode data at fixed $j$ and put $m_0=j+1$,
$s_0=4m_0+2$. Take a bootstrap ball in $H^{s_0}$ on the fixed
three-torus. Separate the two components as in that section.
The time derivatives up to order $m_0$ are then bounded in
$H^{s_0-4k}$ at order $k$. The equation differentiated $m_0$
times has leading linearization $\mathcal J\Pi_K H''Y$ on
$Y=\partial_\tau^{m_0}(u,b)$. Every remaining product contains
only derivatives in time of orders at most $m_0-1$, bounded in
$H^6$ or higher. Spatial order in that remainder is at most two,
so its $H^2$ bound is uniform in $K$. The shifted Hessian energy
estimate there bounds the derivative of that energy inside the
ball. Its shift and coercivity constants use only a fixed low
$H^6$ ball.

For explicit closure, keep the $H^{s_0-2}$ norm below its initial
bound plus one. This is possible on a short interval inside any
chosen larger ball by integrating in $H^{s_0-4}$ and interpolating
the difference with the large bound. Keep the energy of $Y$ and
the $H^{s_0}$ norm of $b$ also below their initial bounds plus one
by integration inside the ball. The principal expression for
$\partial_\tau^{m_0}u$ is unchanged by projection of retained
modes. Its remainder is bounded in $H^2$ solely by the smaller
$H^{s_0-2}$ bound. To see this even for nested projections, count
the spatial derivatives on each branch of the differentiated
expression. A branch using a lower term has depth at most
$4m_0-2$ in spatial derivatives. Products in $H^2$ are bounded
and each projection has norm at most one. Elliptic inversion of
$N^{2m_0}$, with the constant mode bounded separately, now gives
an $H^{s_0}$ bound for $u$ independent of the chosen large ball.
Choose that ball larger first and shorten the interval as needed.
The difference estimate in loop onset gives convergence at low
order, and interpolation gives convergence in $H^{s_0-1}$.
The equations successively give convergence through time order
$j$ in at least $H^5$, enough for the moving maxima by implicit
differentiation. Products, denominators and derivatives are
taken on a fixed smooth coordinate range. This proof needs no
interval uniform in $j$.

First take the smooth fixed-input limit of the Fourier projections,
then time to zero, then modulation to zero. One cannot divide a
projected output difference by $\tau^{j+1}$ while a lower-order
projected difference remains. Even agreement of all initial face
values at finite cutoff need not imply the local quadratic answer.

### Three simultaneous loops at equal time

Now take a patch in ordinary three-space with spacing $a>0$ in
graph units. Add the reflected hexagon $R'$ obtained by negating
the last coordinate in $R$. Use these three words **in their given
order**, with a common base, on a patch without extra identifications
(at least two conventional periods per axis suffice). For comparison
use the three cyclic positive unit squares in the cubic lattice.
Let $D$ have rows $\sum_i p_i\times p_{i+1}/2$ in graph units.
For the Kelvin words these rows are $(2,0,0),(-3,-3,-3),(3,3,-3)$,
so $\det D=36$. For the cubic control $\det D=1$.

For a unitary loop $W$ define a real three-vector $v(W)$ by
taking the traceless skew part of $\overline{\operatorname{tr} W/2}\,W$
in the ordered basis $i\sigma_1,i\sigma_2,i\sigma_3$ of Pauli
matrices. For $W=e^{i\phi}(q_0 I+i q\cdot\sigma)$ it is $q_0q$,
with no lift choice. Use
$$
 S_*=\operatorname{sgn}(\det D)\det[v(P),v(R),v(R')],\qquad
 S_-=\max(0,-S_*).                                                  \tag{2}
$$
The vectors are rows. A common conjugation acts by a proper rotation.
A path reversal negates both the area row and its vector. A change
of order permutes both triples. Reflections of space preserve the
area determinant sign since area vectors are axial. The statistic
therefore has fixed meaning under all these changes. It is
independent of any central phase, hence meaningful even for the
weak projection of $(SU(3)\times SU(2)\times U(1))/\Gamma$ with
$\Gamma$ in the usual diagonal order-six center. For example the
lepton probe $u^{-3}W_2$ descends because $(-1)e^{-i\pi}=1$
on the generator. This reading alone cannot distinguish the
choice of quotient or establish a color degree of freedom.

Move the ray at the base to the last coordinate by a constant
unitary. Write the chart at point $p$ as $z_p$ and suppose
$$
 |z_p|,\ |L(p-A)|\le T\le 1/10,\qquad
 |z_p-L(p-A)|\le R_0
$$
for a real-linear map $L \colon \mathbb R^3\to\mathbb C^2$. Here $A$
denotes the base, zero in the cubic case. Chart norms are Euclidean.
Let $u_i=L e_i$, and write $B$ for the three rows of traceless
skew coordinates of $u_j u_k^*-u_k u_j^*$ in cyclic order.
Let $g_{ij}=\operatorname{Re}(u_i^*u_j)$. We claim
$$
 \det B=\det g\ge0,\quad
 \left|S_*-|\det D|\det g\right|
 \le 3E(6T^2+E)^2,\qquad E=180T^4+12T R_0 .                       \tag{3}
$$
In the absolute value the subtracted term is $|\det D|\det g$.

To prove the identity, orthonormal real triples in $\mathbb C^2$
all have the same determinant on the left. Indeed $U(2)$ maps
any unit real normal to any other. Within its perpendicular real
three-plane an orthogonal change $O$ of the triple acts on pairs
by $\det(O)O$, of determinant one. On $e_1,ie_1,e_2$ the three
rows are $(1,0,0),(0,-1,0),(0,0,-1)$. For an arbitrary real
basis change $M$ the corresponding cofactor matrix has determinant
$(\det M)^2$. This gives the identity including singular triples
by continuity. Independently, the skew coordinates for columns
$(a,b),(c,d)$ are
$(\operatorname{Im}(a\bar d-c\bar b),
\operatorname{Re}(a\bar d-c\bar b),
\operatorname{Im}(a\bar c-b\bar d))$.
Substitution gives the sum of squares of the four three-row minors
of the real four-by-three derivative matrix by Cauchy-Binet.
The one-complex-normal hypothesis matters. With another normal,
the rows add. Adding the rows from $2(e_1,e_1,ie_2)$ to the
calibration gives determinant $-3$.

Here is the finite error proof in operator norm. Put $q=T^2$.
An overlap $A_{ij}$ equals
$(I+zz^*)^{-1/2}(I+zy^*)(I+yy^*)^{-1/2}$.
Writing $A_{ij}=I+U$ gives $\|U\|\le2q$. Each outer factor is a
contraction within $q/2$ of identity. The skew part of $U$ differs
from $(zy^*-yz^*)/2$ by at most $5q^2/4$, from the product of
the two outer deviations and their action on $zy^*$. In the
polar inverse square root set $H=U+U^*+U^*U$ so
$\|H\|\le(4+4q)q=hq$. The remainder after $I-H/2$ has norm
at most $.42 h^2 q^2$ by the scalar second derivative on this
interval and the spectral theorem. Multiplication on the left by
$I+U$ gives a total edge error bounded by
$(5/4+2+h+.42(1+2q)h^2)q^2<15q^2$.
Multiplying at most six factors costs at most
$[90+15(1+15q)^2(1+q+15q^2)^4]q^2<112q^2$ beyond the sum of
their leading areas. The loop is within $8q$ of identity.
Multiplying by the conjugate half-trace changes the traceless
skew vector by at most another $64q^2$ since scalar parts drop
out and the skew coordinate map has norm at most one. Replacing
the chart by the linear samples costs at most $2TR_0$ per edge.
Their signed sums are precisely the rows of $DB$. Each linear
row has norm at most $6q$. Telescoping the determinant in three
rows proves (3). In a bounded $C^2$ family in a nonvanishing
chart, $T=O(a)$ and $R_0=O(a^2)$, hence $S_-=O(a^7)$.
There is no exact sign rule for all finite samples.

For a check on that caveat use the lifted Kelvin patch. Set all
charts to zero except the following six, with $u>0$ small.
Use $ue_1,\ \pm iue_1$ at $B,G$, then $ue_1,ue_2$ at $D,C$
and $iue_1,ue_2$ at their reflected partners. Only the three
indicated consecutive pairs contribute skew terms. In cyclic
Pauli coordinates the leading rows for the plus choice are
$-u^2 e_3/2,u^2 e_2/2,u^2 e_1/2$ in real three-space.
Flipping the sign at $G$ flips their determinant. Arbitrary
finite samples therefore allow both signs even near the base ray.

### A Wilson comparison that survives mixing

Use independent probability Haar links before the real face
weights in [the quotient calculation](quotient-loops.md).
Bound the sum of all nonnegative coefficients of costs
$\lambda(1-\operatorname{Re}\operatorname{tr}\rho/\dim\rho)$
incident on each of three selected links by $B_0$, including
time strips if present. Use a single spatial row or an interior
row of a finite slab whose endpoint weights are independent of
the selected links. On each face take one edge absent from the
other two words. The counts of available edges are $2,4,4$ and
$2,2,2$ in the respective geometries. Conditional on all other
links the varying action has oscillation at most $6B_0$.
Thus the conditional density relative to three Haar links is
at least $\exp(-6B_0)$. Left and right translations and inversion
give independent Haar loop matrices under the reference law.
A product Haar lift gives the same statement for the weak
components modulo central phases. No change of a transfer
normalization or physical time is involved.

Under $SU(2)$ Haar, write $q_0=\cos\theta,\ q=n\sin\theta$
with density $2\sin^2\theta/\pi$ on $[0,\pi]$ and uniform
unit $n$. The mean length of $v$ is $1/\pi$. For three independent
uniform directions the mean absolute determinant is
$(\pi/4)(1/2)$ by first averaging the sine of the included angle,
then the absolute normal projection. Both signs are equiprobable.
Consequently
$$
 \mathbb E_{\rm Wilson} S_-\ge e^{-6B_0}/(16\pi^2),\qquad
 \mathbb P_{\rm Wilson}(S_*<0)\ge e^{-6B_0}/2 .                     \tag{4}
$$
These bounds are independent of volume at fixed incident budget.
For example $B_0\le1$, $T\le1/20$, $R_0\le1/400$ give an upper
bound $1252503/512000000000$ for every mixture in (3), whereas
(4) exceeds $3136/214358881$ using $e<11/4$, $\pi<22/7$.
The discrepancy is at a fixed common spatial patch. It needs no
assumption about how interiors are mixed. A law with probability
$\delta$ outside the controlled set has upper bound at most
the right side of (3) plus $\delta/8$, since $|v|\le1/2$.
This gives a quantitative necessary tail probability for matching.
The comparison requires bounds on actual sampled fields. It does
not predict their probability in any microscopic equilibrium.

## Adopted results

Continuous face values recover the first local coefficient on the
stated preparations. The cubic counterexample and (1) separate
subsequent terms even after including arbitrary fixed finite initial
derivative orders. The three-loop identity, (3) and (4) give a
different test, conditional on the range of spatial samples. The
latter extends to the phase-independent weak observable on all
four usual global forms. A shared shape, a doublet frame and an
assigned Wilson measure are three distinct inputs.

Run `python -B checks/face_time.py` with Python 3.11+ and the
adjacent boundary and loop programs. The code checks the shifted
symbol and Gaussian contractions, the matrix normalization,
eight mixed polar differences, 6,561 tangent triples, 32 oriented
products, a second normal, unrestricted samples of both signs,
and the finite bounds. The polar samples use floating point. The
small integer tangent tests are exact in binary arithmetic. The
general proofs are analytic.

## Limits and pending checks

The time example uses the assigned polar rule on exactly labeled
cells. The three-loop result concerns a patch without extra
periodic identifications. We do not transport it to the one-box
time example by identifying vertices. Neither result rules out
other state spaces, rough ensembles, diverging incident budgets,
or a controlled effective description at other scales. No
derivation of the cell, gauge group, physical clock, fermions,
continuum theory or Yang-Mills gap is claimed. Independent review
and formal verification of the new arguments remain open.
