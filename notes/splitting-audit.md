# Checking the Wilson plane splitting by connected correlations

## 1. Decision and scope

The symmetric branch has lower energy. Two calculations give the same
quadratic coefficient, including its sign. A separate estimate via the
free resolvent recovers the uniform error with extra room. The long-time
amplitude has a crossover at times of order the inverse splitting.

This is an internal adversarial rederivation. The earlier plane splitting result and its
constants were known. We retain the previously audited stationary law,
free link expansion, support coordinates, physical band weights and
fixed-delay thermodynamic limits. The connected response below uses
neither an assumed splitting nor a measured energy. The analytic
estimates are separate from the finite and scalar checks.

Use the four-dimensional Euclidean Wilson system, continuous SU(2),
periodic cubic space with $V=N^3$, $N\ge3$, fixed lattice spacing,
two-sided stationary time with step $a>0$, normalized product Haar
measure and no representation cutoff. In quaternion coordinates set

$$
 z(t)=\int_{S^3}e^{t q_0}dq,\quad
 A(X,Y)=z(t)^{-3V}e^{t\sum_e X_e\cdot Y_e},\quad
 p_f=\operatorname{Tr} W_f,\quad U_i=\frac12\sum_{f\parallel i}p_f,
 \quad U=\sum_i U_i .
$$

Here $W_f$ is the ordered product around a face. Put $M=e^{sU/2}$,
$K=MAM$, $Kh=\lambda_0 h$, $h>0$, $\|h\|_2=1$, $L=K/\lambda_0$.
Use the gauge-invariant, zero-momentum, three-sheet-even sector off
the Perron line. For $N\ge5$ the known full zero-momentum band
has the same three modes since its rank is already three in the even
sector. Unrestricted periods three and four have short windings.
At period two the even band has twelve modes. We do not apply this
argument to them.

Let $S$ be the symmetric line and $D$ the two-dimensional sum-zero
component in the isolated band. The earlier band audit gives, for
$0<t\le13/10$ and $0\le s\le2^{-62}$,

$$
 k=I_2(t)/I_1(t),\quad x=k^2,\quad b=x^2,\quad a_2=I_3(t)/I_1(t),
 \qquad 127/128\le\rho_i/b\le129/128,\quad i=S,D.
$$

All lower modes have ratio to $b$ at most $73/128$. We use the physical
orthogonal projections. Nothing here weakens the $27b/64$ separation or
the earlier $15/16$ stationary contraction. The normalized split and
comparison polynomial are

$$
 d_N=(\rho_S-\rho_D)/b,\qquad
 C_2=3\left(\frac{x}{4(1-x)}+\frac{3xa_2}{4(1-xa_2)}
              -\frac{b}{1-b}\right),\qquad
 F=C_2s^2+3s^4/64 .
$$

We obtain on that box, also in the full infinite spatial limit,

$$
 C_2\ge t^2/128,\qquad
 \boxed{|d_N-F|\le 2^{73}t^2s^4+2^{101}s^6\le 2^{-18} F.}
$$

The coefficient $3/64$ is a limiting coefficient at the analytic
temporal endpoint. It is not substituted as the exact quartic for
general positive $t$.

## 2. A slice test for missing periodic surfaces

In a product with free evolution, flipping one spatial link at every
time tests the parity of the faces using it. This remains true in a
free resolvent word before momentum projection. Thus the odd faces
form a binary cycle. To classify cycles with at most seven faces,
slice horizontally. Write $H_j$ for the horizontal squares at height
$j$ and $Z_j$ for the planar edges under vertical faces in slab $j$.
Closedness says

$$
 \partial Z_j=0,\qquad \partial H_j=Z_{j-1}+Z_j
 \quad\text{over }\mathbb F_2.
$$

Each nonempty slab costs at least three faces, even for period three.
Three such slabs are impossible. With exactly two there is an empty
slab and at least two transitions to or from zero on the cyclic list,
requiring two more horizontal faces. With no slabs, a nonempty layer
must contain all $N^2$ squares by propagation across edges.

For one nonempty slab its edge set is the boundary of the horizontal
set at each end. Thus its size is even and at least four. Both end sets
are nonempty, so it has exactly four edges. One end must be a single
square. The other has the same boundary and is either that square or
its complement, the latter costing at least eight. The only possibility
is one cube. This also explains the cutoff in the argument. A wrapping
plane at period three already has nine faces and odd area.

For the perturbation argument keep all momenta until testing parity.
The free $b$-space in this sector has orthonormal basis $p_f$ (all faces).
In fact odd twice-spin labels give circuits with even total winding.
The total degree is even since the total number of odd edges modulo
two is the sum of the lifted displacements modulo two. At degree four
only a fundamental square survives. A simple three-cycle cannot
stand alone, a repeated edge is unavailable, and a nonempty graph
with exclusively even labels requires at least three occupied links by the
no-leaf rule and absence of parallel edges. The bivalent singlet
on a square is unique. All other nonconstant degrees are at least six.

Let $P$ project on the full free square space. At fixed volume expand
the contour projection $\Pi(s)$ of $K$ near $b$ by a resolvent series.
In $P\Pi(s)P$ and $PK\Pi(s)P$ a degree $j$ word contains $j$ inserted
faces and two outside faces. Free resolvents commute with every link
flip. Thus no odd term through degree five survives. The same reasoning
at the vacuum uses zero outside faces. On momentum zero, the matrices
are scalar on each of $S,D$ by permutation symmetry. Dividing their
respective entries gives the raw eigenvalues since each label occurs
once and $P\Pi(0)P=P$. Division by the true Perron eigenvalue preserves
the zeros at orders one, three and five. The intermediate use of all
momenta is essential since a single link flip need not commute with
translation averaging. No global sign symmetry of odd tori is needed.

## 3. Symmetric transfer and the shared link

Write $K=A+sK_1+s^2K_2+\cdots$. Direct differentiation gives

$$
 K_1=(UA+AU)/2,\qquad
 K_2=(U^2A+AU^2+2UAU)/8 .
$$

Since $PK_1P=0$, the first-order correction to the vector off $P$ is
$(b-A)^{-1}(1-P)K_1v$, with the inverse restricted to $1-P$.
Substitution in the quadratic equation gives for each intermediate
eigenvalue $r\ne b$ the following multiplier between two $U$ insertions,
after division by $b$,

$$
 \frac{b+r}{4b}+\frac{(b+r)^2}{4b(b-r)}
 =\frac{b+r}{2(b-r)}=:H(r).
$$

The scalar shift from $\lambda_0$ is common to both labels. The
constant channel in the intermediate inverse is still required.
At different orientations only the two arrangements of the outside
faces survive by Section 2. One arrangement gives $H(1)$ from
$p_f^2,p_g^2$ since their nonconstant parts have different exact
supports. For disjoint links the other gives $H(b^2)$ and the sum
vanishes. Dropping the first would leave a contribution from order
$V^2$ pairs before dividing by $V$.

For a shared link orient both traces so one uses $q$ and the other
$q^{-1}$. Orthogonality of fundamental matrix entries gives

$$
 \int \operatorname{Tr}(Bq)\operatorname{Tr}(q^{-1}C)dq
 =\tfrac12\operatorname{Tr}(BC).
$$

The two remaining three-link paths are independent Haar products.
The right hand side has squared norm $1/4$. The unprojected product
has squared norm one by conditioning on $q$. The remaining $3/4$
is the adjoint component of the fundamental times its dual.
The six private edges are all fundamental, giving $r=k^6,k^6a_2$.
The factors $1/2$ from each insertion cost $1/4$. Each face has two
links of the common direction and two neighbors of the specified
other orientation per such link, with no duplicate for $N\ge3$.
The two plane sums thus supply $4V/V$. In the normalized basis
$e_i=2U_i/\sqrt V$ the off-diagonal coefficient divided by $b$ is

$$
 H(1)+\tfrac14 H(k^6)+\tfrac34 H(k^6a_2)=C_2/3 .
$$

A permutation-invariant three by three matrix has eigenvalue difference
three times the off-diagonal entry. For a sign check, rewrite
$C_2/3=x(1-3x)/(4(1-x^2))+3xa_2/(4(1-xa_2))$.
The link series gives $t/5\le k\le t/4$ from
$1/k=4/t+I_3/I_2$ and $I_3/I_2\le t/6$. Thus $x\le(13/40)^2<1/9$
and $C_2\ge x/2\ge t^2/50$, more than needed.

## 4. Independent calculation from the stationary connected path

### From the original observable to two time intervals

Let $G_{ij}(n,s)=\operatorname{Cov}_s(e_i(0),e_j(n))$, $i\ne j$,
$n\ge0$. Here the covariance is in the stationary Perron path.
At fixed finite volume start with the free path, with Haar first row
and transition $A$. Tilt each row from $-m$ through $n+m$ by
$e^{sU}$ and divide by the tilted partition function. This is the
symmetric transfer product with end vectors $M1$. As $m$ grows,
the two tails project onto the actual $h$. At fixed $N,t>0$ this
limit can be differentiated near $s=0$. Indeed the simple vacuum
of $A$ is isolated. A small complex neighborhood keeps its spectral
projection analytic and the rest of the transfer powers exponentially
smaller by a resolvent contour. The leading boundary coefficient
is nonzero at zero. The normalized expectations converge locally
uniformly there, using bilinear continuation from the real path.
There is no required uniform-in-volume differentiation in this step.

Differentiate the log partition function twice in sources for the
observed rows, then take the $s^2$ coefficient. This gives the free
fourth cumulant with the two $U$ insertions at arbitrary integer
times and a factor $1/2!$. For fixed external faces $f,g$, parity
forces one insertion of each face. The two orders cancel the
factorial also at equal times. Each inserted trace has a half factor.
Only the pairing of like faces can be disconnected.

Write $u$ for the time of the extra $f$ and $v$ for the extra $g$.
Let $l$ count common **steps** of the two intervals with endpoints
$(0,u)$ and $(n,v)$, and $m'=|u|+|v-n|$. Disjoint links give zero
cumulant by independence of free link paths, even at a common vertex.
For a shared link, the ordered four-point moment is

$$
 b^{m'-2l}\left[\tfrac14(k^6)^l+\tfrac34(k^6a_2)^l\right]
$$

when the intervals overlap or touch. One way to see this without
a reduced inverse is to integrate the private link paths first.
The three-link staples on each face transport the fundamental by
$k^3$ per step. Second moments of a Haar quaternion give the
remaining factor on the shared link as the expectation of
$(q_0\cdot q_u)(q_n\cdot q_v)$ in its stationary free chain.
Steps outside the overlap produce $k$ each by conditioning at
the nearer end, using reversibility on the left. On the overlap,
the squared dot product of the two endpoint quaternions has mean
$1/4+(3/4)a_2^l$ since its traceless part is a degree-two harmonic.
This gives the displayed expression, also for nested intervals.
With a gap, each conditional dot product has constant mean and
the moment is $b^{m'}$. The subtraction in all cases is $b^{m'}$.
Thus touching at one instant contributes zero. An uncentered
correlation would fail this test.

### Summing the boundary terms

For $l\ge1$ put
$$
 W_l=\tfrac14 x^l+\tfrac34(xa_2)^l-b^l,\qquad B=b/(1-b).
$$
After division by $b^n$ each nonzero contribution is
$b^{m'-l-n} W_l$. Include the factors $4V/V$ and $1/4$ as above.
The exact finite-delay answer is
$$
 \boxed{b^{-n}[s^2]G_{ij}(n,s)=
 2(1+2B)\sum_{l\ge1}b^l W_l+
 \sum_{l=1}^n
 (n+1-l+2B+B^2{\bf1}_{l=n})W_l .}
$$

* With both insertion times negative, $l=\min(-u,-v)$ and the
  excess exponent is $l+|u-v|$. At fixed $l$ the summed multiplier
  is $b^l(1+2B)$.
  Both beyond $n$ give the same amount.
* In the remaining overlapping cases the common interval is
  $[p,q]\subset[0,n]$, $p=\max(0,v)$, $q=\min(n,u)$.
  Each of the $n+1-l$ positions has baseline weight one.
  At $p=0$ or $q=n$ the corresponding extra length runs over
  all positive integers with summed weight $B$. Both tails are
  possible together only at $l=n$. For $n=0$ this entire sum is empty.

A first count in this audit missed the $b^l$ outside $[0,n]$.
At $n=0$ with just one extra row on each side, the only contributing
pairs are $u=v=\pm1$. Direct subtraction gives $2bW_1$, rejecting
$2W_1$. The extra steps to reach the observed interval must still be
paid. This corrects the finite-delay response in the new derivation.
It changes no slope or earlier theorem. For a window $[-m,n+m]$ the
outer sum ends at $m$ with $B$ replaced there by
$\sum_{j=1}^{m-l}b^j$, and the inner sum uses $\sum_{j=1}^m b^j$.

The series converge absolutely because $x,xa_2,b<1$. In particular
the boundary terms do not affect the slope. Dividing by $n$ and
sending $n$ to infinity gives $\sum_l W_l=C_2/3$ directly.

To identify the slope, at each fixed volume resolve $G_{ij}$ into
the two band labels, the centered lower part and zero vacuum term.
At $s=0$ the two mixed spectral weights are $1/3,-1/3$ for $e_i,e_j$.
Both eigenvalue derivatives vanish. The lower **vector** projections
vanish at zero on both sides, so their quadratic contribution after
division by $b^n$ decays at least as fast as $(9/16)^n$ times a
fixed-volume constant. This follows by factoring a lower projection
on each side and differentiating before taking large time. The
quadratic weight derivatives on the band are independent of $n$.
The slope is therefore $[s^2]d_N/3$. This identifies the coefficient
using connected observations on the original time scale. It avoids
interchanging the small-coupling expansion with the asymptotics of
a single dominant exponential.

## 5. Independent radius and remainder test

### Two complex variables

Use real $0<t\le13/10$ and, separately, complex $|t|\le1/4$ in
the sheet-even space. In the free multiplier $a_j=B_j/B_0$,
$$
 B_j=\sum_{l\ge0}\frac{(t/2)^{j+2l}}{l!(l+j+1)!}.
$$
After removing the leading monomial, the remaining factor differs
from one by at most $\sum_{l\ge1}64^{-l}=1/63$. This also bounds
the inverse denominator by $63/62$. Hence $|k|\ge |t|/5$,
$|a_j|\le(|t|/3)^j$ for $j\ge1$. By Section 2 the divided free map
on nonconstant invariant supports extends evenly and analytically
through $t=0$, with value the square projection. The complement
costs at most $5^4|t|^2/3^6<9/16$. Uniform diagonal bounds give
operator holomorphy by Cauchy on smaller disks, with strict slack
at the stated boundary. At real $t$ the link-series comparison
$B_{j+1}/B_j\le t/(2j+4)$ gives $a_j\le k^j$ by iteration.
The non-square terms here thus also cost at most $9/16$ after
division by $b$.

Use the audited mean-one coordinates
$E(C)=\exp(\sum_X |c_X\rangle\langle1_X|)1$ on nonempty exact
link supports, extended by identity outside each support. Each
$c_X$ has zero mean on each link of $X$. Write
$$
 M_r=V^{-1}\sum_X |X|r^{|X|}\|c_X\|_2,\qquad J_r=r\partial_r M_r .
$$
The linear free map in these coordinates is $\mathcal A$.
For $Q=4/3$ the bounds from radius one to $Q$ are
$\|\mathcal A/b\|\le Q^4$ and $\|\mathcal A\|\le1/2$.
Indeed a degree $j$ costs at most $Q^j$. For $j\ge6$ the divided
cost is bounded by $Q^j k^{j-4}$ on the real interval, and by
$5^4(Q/3)^j |t|^{j-4}$ on the disk. Both bounds decrease with $j$.

Let $\Phi_s$ denote multiplication by $e^{sU}$ normalized to Haar
mean one in these coordinates. Its generator $Y$ is the nonconstant
part after conjugation by the exponential of the creators. To
review the volume count, creators disjoint from a face cancel.
Translation invariance bounds the weighted sum incident on a
given link by $M_r$, or $J_r$ with a size mark. On the two sides
of a face this costs at most $\exp(8M_r)$. A repeated outside link
kills a term, so at most sixteen orthogonal output supports on the
face remain, with total norm cost at most four by Cauchy-Schwarz.
The $3V$ faces cancel the divisor $V$ up to the factor three.
Marking the face or one input gives
$$
 M_r(Y)\le12r^4 e^{8M_r}(4+8J_r).
$$
No volume bound on multiplication by $e^{sU}$ on raw row vectors
is used.

Take $R=2^{-17}$ and start at $M_Q\le3/32$. Along a spatial ray
of length $u\le R$ use $r=Q-4096u\ge5/4$. Up to $M_r=1/8$,
the upper derivative is at most
$$
 36Q^4(4+8J_r)-(4096/Q)J_r\le456 .
$$
Since $456R<1/32$ this closes the bootstrap. The field is polynomial
at fixed volume and the bounded solution continues analytically
in the complex endpoint by Picard iteration on short subintervals.
Also $J_1\le2M_r$ by $m(4/5)^m\le2$ (the maximum is at four and
five). Consequently $M_1(Y)\le216$ and
$$
 M_1(\Phi_s(C)-C)\le216|s|,\qquad
 \|\Phi'_s(C)-I\|_{Q\to1}\le (216\cdot64/5)|s|
 \quad (M_Q(C)\le1/64).
$$
The derivative bound uses a Cauchy margin $5/64$. On $M_1\le1/64$,
$\Phi_s\mathcal A$ has Lipschitz constant below $3/4$ and displacement
at the origin below $1/256$. The analytic fixed point $C_*$ follows
by iteration. The normalized derivative divided by $b$ is
$$
 T=\Phi'_s(\mathcal A C_*)\,\mathcal A/b,\qquad
 \|T-\mathcal A/b\|_{1\to1}
 \le (216\cdot64/5)Q^4 R=1/15 .
$$

### Which spectrum is bounded

At real positive parameters iteration is the normalized action of
$MKM^{-1}$, hence $E(C_*)=cMh$ with $c=\langle1,Mh\rangle^{-1}$.
Its scalar growth is $\lambda_0$. For $R_h=1-|h\rangle\langle h|$
the map $c^{-1}R_h M^{-1}E'(C_*)$ intertwines $T$ with the physical
$L/b$, since the differentiated scalar is removed by $R_h$. The
inverse on $y\perp h$ applies $E'(C_*)^{-1}$ to
$cMy-E(C_*)\langle1,cMy\rangle$. These identities at fixed volume
do not estimate physical weights through a condition number.

For the free map on each exact support the resolvent is diagonal in
orthogonal harmonics. On $|z-1|=1/10$ its norm is at most ten, since
the other eigenvalues have modulus at most $9/16$. The same bound
holds in $M_1$ by summing **after** taking each support norm. The
resolvent preserves all imposed symmetries. A Neumann expansion
therefore isolates a rank-three contour projection throughout both
domains. Rank and the ranks of its permutation components are
constant by continuity from $s=0$. Taking traces within each label,
divided by its multiplicity, gives analytic scalar locations. The
two-dimensional label is irreducible over the complex numbers
(the commutant on the three free coordinates is spanned by identity
and the all-ones matrix). For real parameters these are the actual
band ratios since the audited band lies inside the contour and has
the same rank. Thus $|d_N|\le1/5$ on $|s|\le R$ and $d_N$ is even
in $t$ on the auxiliary temporal disk.

## 6. Temporal endpoint without singular vacuum coordinates

At fixed volume and real $s$ take $t\downarrow0$ in the symmetric
kernel. On the sheet-even invariant zero-momentum row,
$$
 A=|1\rangle\langle1|+b P_0+o_N(b)
$$
in operator norm, with $P_0$ projecting on the three $e_i$. Thus $K$
has leading rank-one part $|M1\rangle\langle M1|$ with eigenvalue
$Z=\int e^{sU}$. The next operator is $bMP_0M$. Compress off
$M1$ with $R_0=I-|M1\rangle\langle M1|/Z$. The moving vacuum
changes the small eigenvalue calculation only by $o_N(b)$.
Indeed eliminating the vacuum block at spectral parameter $O_N(b)$
costs two cross blocks of size $O_N(b)$ with a bounded inverse
across the gap $Z$. Equivalently the orthogonal vacuum projection
moves by $O_N(b)$, making the compressed rank-one term $O_N(b^2)$.
The Perron denominator tends to $Z$.

The three nonzero eigenvalues of the resulting compression divided
by $b$ and by the Perron factor are those of the Gram matrix
$$
 Z^{-1}\langle R_0 M e_i,R_0 M e_j\rangle
 =\operatorname{Cov}_{e^{sU}/Z}(e_i,e_j).
$$
It is positive definite by independence in Haar $L^2$ modulo
constants and strict positivity of the tilted density. By continuity
and permutation symmetry near $s=0$ these are the two labeled
locations continued in Section 5. This calculation needs no uniform
norm estimate on $M$. Equality for small positive real $s$ at each
fixed volume identifies the Taylor coefficients at zero. At $t=0$
itself there is no physical propagation.

Give each orientation its own coupling $s_i$. The off-diagonal
covariance is $(4/V)\partial_i\partial_j\log Z$. Factor out the
single-face partition functions $z(s_i)$ before expanding. Each
remaining nonconstant face coefficient has zero mean on any private
link, by Haar invariance. With no odd powers, total degree at most
six involves at most three faces. Each has a private edge since
distinct faces share at most one link. With odd powers the slice
test forces the boundary of one cube, each power one. There are
$V$ such terms in the logarithm since no lower nonconstant terms
remain after factoring.

For an independent Haar calculation, orient the cube consistently
and use full traces. Glue the bottom and four walls along the
four bottom edges, then glue the lid along one upper edge. Each
gluing integrates an independent edge present once on each side
with opposite orientations, joining the two cyclic words at cost
$1/2$. The remaining seven edges (the four verticals and three lid edges)
form a tree on eight vertices.
The last closed word therefore reduces by immediate inverse pairs
to the identity with trace two. Including the six half traces gives
$2^{-5}\cdot2\cdot2^{-6}=2^{-10}$. A separate finite check below
uses the quaternion group as a degree-two quadrature on each link.
Fix the four vertical and three lower tree links first by vertex
gauge rotations. Conditional on the tree the other five are still
independent Haar because each is left and right translated by fixed
matrices. Replacing each by a uniform signed quaternion axis then
integrates the product exactly. This uses equality of second moments
and the fact that each remaining link occurs twice. The same rule for
the shared-link norm is applied to the staples before the central
link, whose conditional total is then constant.

The mixed degree-six term is $V2^{-10}s_1^2s_2^2s_3^2$. The two
different derivatives, the $4/V$ and the threefold eigenvalue
difference give $[s^4]d_N(s,0)=3/64$.

### Closing both errors

Write $c_4(t)=[s^4]d_N(s,t)$ and $H=2^{68}/5$.
Cauchy on the spatial disk gives $|c_4|\le H$. For $0<t\le1/8$
evenness on the temporal disk gives
$$
 |c_4(t)-3/64|\le H\,16t^2/(1-16t^2)\le2^{73}t^2 .
$$
Above $1/8$ use $H+3/64\le2^{73}/64$. Section 2 eliminates degree
five. The tail from degree six costs at most
$s^6/(5R^6(1-s/R))\le2^{101}s^6$.
Relative to the two positive terms in $F$ the costs are at most
$2^{-44}$ and $1/(3\cdot2^{17})$. Taking the larger proves the
bound in Section 1, hence also the earlier absolute and relative
bounds. This separation of errors is necessary since $C_2$ vanishes
with $t$.

## 7. Energy, amplitude and the order of limits

Put $\epsilon=2^{-18}$. With $E_i=-\log\rho_i/a$, the mean value
theorem yields for positive couplings
$$
 \frac{128}{129}(1-\epsilon)F
 \le a(E_D-E_S)
 \le \frac{128}{127}(1+\epsilon)F .
$$
Pass to the spatial limit at fixed $s,t$ by the previous labeled
convergence. No weak-limit differentiation is required. For clarity,
for a pure label the fixed-lag moments converge and the spectrum lies
on a common compact interval. A continuous cutoff rising from zero at
$73b/128$ to one at $127b/128$ isolates the atom. Its mass and first
moment converge, and the positive mass lower bound makes their ratio
converge. The infinite-space statement concerns the cyclic fluctuation
space. For fixed $s>0$ the energy **difference** retains a lower bound
proportional to $s^4/a$ as $t\downarrow0$, even though the difference
of transfer eigenvalues vanishes with $b$. At $t=0$ the logarithms
of those eigenvalues are undefined.

For the original single plane take
$\psi=(U_1-\langle h,U_1h\rangle)h/\sqrt V$ and
$A_N(n)=\langle\psi,L^n\psi\rangle/\rho_{S,N}^n$.
The orthogonal decomposition gives
$$
 A_N(n)=w_{S,N}+w_{D,N}\exp[-na(E_{D,N}-E_{S,N})]+r_N(n),
 \qquad 0\le r_N(n)\le C_0(73/127)^n ,
$$
where $C_0$ bounds the static variance. The squared weights are
at least $2/25,4/25$ and converge separately. The energy lower
bound removes the doublet term uniformly in volume for fixed $s,t>0$.
Both iterated limits and every joint space and time limit equal
$w_S\ge2/25$. Dividing further by the static variance divides this
answer by its positive limiting value. A common infinite-volume
exponential at finite volume instead inserts
$(\rho_{S,N}/\rho_S)^n$. Mere convergence is insufficient, as seen
from a hypothetical relative factor $1+1/N$ raised to $N$.

### A test between the two orders

The unit-source estimates bound each pure-label band weight between
$1/4-2^{45}s$ and $1/4+2^{43}s$. For the single plane the projection
factors are $1/3,2/3$. The missing static mass is at most
$(2^{45}+2^{43})s$. At fixed positive $t$, both band ratios to $b$
tend uniformly to one as $s\downarrow0$ by the spatial Cauchy
bound and the contour localization. Therefore
$$
 a(E_{D,N}-E_{S,N})/s^2\ \longrightarrow\ C_2(t)
$$
uniformly in $N$, including its limiting value. Along any sequence
$s\downarrow0$, $ns^2\to\tau\in[0,\infty]$ we get
$$
 \boxed{A_N(n)\longrightarrow
 \tfrac1{12}+\tfrac16\exp[-C_2(t)\tau].}
$$
The convention at infinity follows from the lower bound. The estimate
on missing mass also covers bounded $n$ when $\tau=0$. This gives
$1/12$ for long time first and $1/4$ for switching off $s$ first.
These numbers use division by the leading exponential alone. If one
also divides by the static variance, they become $1/3$ and $1$.
The time in the original experiment remains $na$. The variable
$\tau$ describes an order of limits and changes no transfer step.

## 8. Adversarial checks and residual uncertainty

The companion exact script compares finite-window cumulants with
a direct time enumeration, tests the omitted vacuum, checks shared
link weights, closes periodic slices, evaluates the cube by quadrature
and tests scalar inequalities and amplitude examples. It deliberately
includes the period-two wrapping exception. Its rational transfer
examples test identities and do not estimate Wilson couplings.
Lean checks selected scalar identities and inequalities. The analytic
operator, Haar and infinite-volume arguments still require mathematical
review. This internal test reuses the previous stationary fluctuation
and physical band results. It gives no general momentum spectrum,
normalizable infinite-row momentum state, continuum mass gap,
microscopic TECT derivation or external validation.
