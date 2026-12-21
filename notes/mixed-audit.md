# A dual cut and two-momentum audit of the mixed Wilson coefficient

## 1. Result, fixed inputs and audit boundary

The [two-cube calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/2f8e2237f901804b8d28f3774da05964080d299c/notes/mixed-quartic.md)
survives the tests below. We rederive its sign without subtracting
axial and diagonal Taylor coefficients. We also give a tighter
remainder and an explicit sufficient neighborhood for a strict
energy comparison on physical characters. These refinements are
exploratory consequences of the audit.

Take four-dimensional Euclidean SU(2) Wilson theory with dynamical
links, periodic cubic spatial period $N\ge5$, two-sided stationary
time and reflection $n\mapsto-n$. Use the complete gauge-invariant
row with product probability Haar measure, all spins and no gauge
fixing. Write $P_f$ for the fundamental half trace on a spatial
square. With $M=\exp(s\sum_f P_f/2)$ and $A_t$ the product of
normalized temporal kernels proportional to $\exp(t X\cdot Y)$
on unit quaternions, put $K=M A_t M$. The physical operator is
$K/\lambda_0(K)$ and centering uses its Haar-unit Perron vector.
Throughout,

$$
 0<t\le13/10,\qquad 0<s\le2^{-62},\qquad
 a,\ell>0,\qquad \tau=na .
$$

The spacings and couplings stay fixed when taking the volume limit.
Physical momentum is $p/\ell$. In terms of modified Bessel functions
let $k=I_2(t)/I_1(t)$, $x=k^2$, $j=I_3(t)/I_1(t)$, $b=k^4$ and

$$
 C_2=3\left(\frac{x}{4(1-x)}+\frac{3xj}{4(1-xj)}
                         -\frac{x^2}{1-x^2}\right),\qquad
 \alpha=C_2s^2/12,\quad \beta=s^4/256,\quad w=\beta^2 .
$$

Keep the previous definitions
$\beta_8=\beta(1-5s^2/12+5s^4/48)$, $B_c=\beta_8+8w$,
$\lambda=\alpha+B_c$, $G=12\lambda$, $h=\alpha/\lambda$.
Here $\lambda$ labels a reference coefficient, distinct from the
Perron eigenvalue. Let $F=12(\alpha+\beta)$ and $S=\alpha+w$.

Set $e(p)=a[E_1(p)-E_1(0)]$ on the lowest centered branch.
Define $C$ to be the Taylor coefficient of $p_1^2p_2^2$ in $e$,
equivalently $\partial_1^2\partial_2^2 e(0)/4$. By cubic symmetry
the choice of distinct axes does not matter. Our bound is

$$
 \boxed{\left|-C-\frac{\alpha}{9}(1-2h/3)-w\right|
                 < 7\cdot10^{-12} S.}                              \tag{1}
$$

In particular $C<-\alpha/28-99999w/100000<0$ with no lower cutoff
on $h$. This holds for the shortest-lift coefficients and in the
thermodynamic limit. The physical energy coefficient is $\ell^4 C/a$.
The bound on the right in (1) scales with the couplings.

This is a second internal mathematical derivation. It uses the
following earlier analytic inputs, identified in the pinned edition.

* The momentum and curvature audits supply the stationary graph $B$
  over full square traces. On the grids the three upper centered
  rates are $b$ times its roots, with all representations included.
  We use the established second-order hopping and
  $t^2/50\le C_2\le t^2/4$. The global minimum, gap, positive
  curvature and centered $15/16$ contraction retain their earlier
  scope.
* We use the curvature audit's supportwise estimates for the flow
  and free complement, and its marked-component localization.
  At the divided temporal endpoint the free map vanishes before
  division, and its divided derivative projects onto squares.
  Consequently the graph there is the square compression of the
  normalized spatial derivative at the constant input. On a square,
  proper supports are forests and give no invariant coefficient by
  leaf integration. Differentiating the normalized density therefore
  gives the covariance of two full traces, or four times the Hessian
  of the one-row log partition function in half-trace couplings.
  This is only a device for extracting coefficients.
* We use the physical projection and analytic disk of the
  characteristic and Haar audit, Sections 2 and 5. On the complex
  polydisk $|p_i|\le1/16$ the simple branch satisfies $|e(p)|\le F$
  uniformly. The fixed-order spatial coefficients stabilize on
  shortest lifts for $N>2(j'+1)$ at spatial order $j'$.

## 2. Closed surfaces by dual cuts

In spatial order $j'$ there are $j'$ insertions and two exterior
faces. Flipping any one spatial link on every time slice preserves
the free evolution, Haar measure, gauge invariance and the sheet
restriction. It changes the signs of incident couplings and of the
corresponding exterior traces. Uniqueness of the normalized stationary
solution and the contour graph gives the same covariance for graph
entries. Thus the faces occurring oddly must meet every link evenly.

Mark their dual edges over the binary field. The sum on every dual
elementary square is zero by the link condition. Each straight
period has the same parity as every translate parallel to it, by
summing the intervening squares. Odd parity would need at least
$N^2$ marked edges, one in each disjoint parallel line. Through
fifteen occurrences $N^2\ge25$ excludes this. Integrate the marks
from a base vertex to assign two colors to the dual vertices.
Interchanging adjacent coordinate steps changes a path by an
elementary square and a full period costs zero parity, so the
color is well defined. Marked edges are exactly the cut between
the colors. In particular the cut has even size by degree six.
This excludes odd spatial degrees through thirteen, including on
odd tori.

For a cut of size at most ten slice the dual lattice into planes
perpendicular to any one axis. A nonconstant two-dimensional
slice has at least four internal cut edges. If a row and column
both change, each cyclic line contributes at least two. If one
family is constant on each line, a change repeats on all parallel
lines of the other family. Hence at most two slices in each
direction are nonconstant. All constant slices have the same
color because perpendicular slices intersect and every direction
has constant slices.

The other color is confined to at most two coordinate values in
each direction. These values need not be adjacent. For each axis
let $n_i$ count the parallel lines meeting the other color. Each
such line contributes at least two cuts, so $\sum n_i\le5$.
Three distinct vertices would already contribute at least seven
lines. Each of the three vertices lies on three coordinate lines,
so there are nine incidences before identifying shared lines.
A shared line identifies a pair, and three pairwise aligned pairs would have to be
collinear, impossible with only two available coordinate values.
Thus the other color consists of zero, one or two vertices.
Two nonneighbors cost twelve cuts. The only nonempty possibilities
are therefore the six faces of a cube and the ten faces of a
face-adjacent pair. Across a seam the same test counts cyclic
neighbors. This argument imposes no smoothness on the surface
and covers possible contacts along an edge.

## 3. Haar calculation by successive gluing

Normalize the weight of each face separately by
$z(y)=\int e^{yP}\,dU$ with $P=\tfrac12\operatorname{tr}U$.
A positive-degree coefficient has zero mean over each private
link. An all-even contribution through total degree ten uses at
most five distinct faces. For five to survive, each would have
to meet the other four on four different edges. Two neighbors
at opposite edges of the first face cannot meet along a link
on any of these tori. Fewer than five leave a private edge
immediately. For six odd cube faces plus up to two additional
pairs, an outside square shares at most one edge of the cube
skeleton and at most one edge of a second outside face. Hence
the extra pairs have to lie on the cube. Ten odd faces already
exhaust the available degree. Removed single-face logarithms
affect only the scalar equal-face part. The normalized integral
starts at degree six beyond its constant, so it agrees with the
logarithm in positive degrees through ten.

For a direct Haar calculation orient each surface outward. In
the normalized class function $e^{yP}/z(y)$ the coefficient of
the fundamental character $\chi=2P$ is $2k_0(y)$, where
$k_0=z'/z$. Orthogonality on each shared edge forces the same
representation on both sides, hence on the whole surface. This
argument can be made order by order in finite character
polynomials. Any representation above the fundamental starts
at least at second degree per face. It cannot enter at total
degree ten or less on either surface.

For full fundamental traces the identity

$$
 \int\chi(AU)\chi(U^{-1}B')\,dU=\chi(AB')/2
$$

follows from the two-entry Haar moment. Equivalently the half
trace version has factor $1/4$. Glue along a spanning tree of
the face adjacency graph of the sphere, merging one face at a
time. After $m-1$ gluings the remaining edge set is a tree on
the primal vertices. Indeed a cycle of remaining edges would
disconnect the chosen dual tree on the sphere, and Euler's
identity gives exactly one fewer remaining edge than vertices.
The residual closed word reduces by backtracking, so the last
full trace is two. The integral is $2^{2-m}$. The two surfaces
lift to ordinary spheres even when they cross the chosen seam.

Thus the fundamental term per surface is $4\prod_{f}k_0(y_f)$.
Taking distinct exterior derivatives, then setting all $y_f=s$
and converting to full traces, gives

$$
 16\, k_0'(s)^2 k_0(s)^{m-2}.
$$

The Haar radial density is proportional to $\sqrt{1-P^2}$ on
$[-1,1]$. Integrating the derivative of
$(1-P^2)^{3/2}e^{yP}$ gives $y z''+3z'=yz$.
Consequently $y k_0'=y(1-k_0^2)-3k_0$, and

$$
 k_0(y)=y/4-y^3/96+y^5/1536+O(y^7).
$$

For $m=6$ the terms through order eight are precisely $\beta_8$.
For $m=10$ they give $s^8/65536=w$. This verifies the same
multiplicities even when the two observed faces are adjacent.
There is no choice of a distinguished first half of the box.

## 4. Ten-face Fourier sums and a direct mixed derivative

Use face-center phases. Put $d_i=2\cos(p_i/2)$ and
$U=dd^T-2I$ for the distinct-face cube sum. Center a two-cube
box at its internal face, with long axis $i$. Its two end faces
give $2\cos p_i=d_i^2-2$. For normal $j\ne i$ the four centers
give $d_i d_j$ from the independent half steps. The three rows
of surface sums are exactly $U$. Summing their outer products
and removing the equal-face terms gives

$$
 V=U^TU-10I .
$$

For any given output normal there are two end occurrences and
four side occurrences in each of the other two orientations.
Thus ten equal-face terms are removed. Each occurrence sees nine
other faces, giving ninety paths per row. The maximal displacement
is two in sup norm, strictly less than $N/2$. No two-step
translation is replaced by a shorter one at the minimum period.
Opposite characters are conjugate and reciprocal shifts conjugate
the symbols by the signs of the center phases. There is no extra
factor for the opposite momentum.

Let $J$ be the shared-link symbol, with $J_{ii}=2\sum_{j\ne i}\cos p_j$
and $J_{ij}=d_i d_j$ off the diagonal. In $B$ remove the scalar
equal-face term and use the reference
$B_*=\alpha J+\beta_8 U+wV$. Scalars at zero are retained in the
actual rate. By independent coordinate reflections the lifted
graph is even in each variable. Put $X=p_1^2$, $Y=p_2^2$ and
$p_3=0$. Write $A_1,A_2,T$ for the coefficients of $X,Y,XY$
respectively in the full graph. Let $u=(1,1,1)^T/\sqrt3$,
$Q=I-uu^T$ and $B(0)=ruu^T+(r-\gamma)Q$. We verify $\gamma>0$
in Section 6. Comparing the $XY$ coefficient in the characteristic
equation gives the mixed coefficient of the rate,

$$
 m=u^TTu+\frac{u^T(A_1QA_2+A_2QA_1)u}{\gamma}.                 \tag{2}
$$

Indeed in the $u,Q$ splitting the two off-block factors vanish
at zero. Through degree $XY$ the complementary inverse can be
replaced by $Q/\gamma$. Its first variation would require one
more power of $X$ or $Y$. This retains both states and both orders.

Let $R$ be the first row sum of $A_1$ minus its second row sum,
and $L$ the analogous column contrast. The last two row sums
are equal by exchange, as are the last two column sums. Hence
$QA_1u=R(2,-1,-1)^T/(3\sqrt3)$ and the left factor uses $L$.
For $A_2$ permute the first two entries. The dot product of the
two integer triples is $-3$, giving **negative** feedback
$-2RL/(9\gamma)$ in (2). This is a crossed derivative. The axial
fourth derivative has a different sign for the analogous product.

For transparency the reference entries are as follows. The last
column is the averaged $XY$ coefficient and the quadratic column
is the averaged $X$ coefficient.

| Symbol | Split at zero | Quadratic | Row and column contrast | Mixed |
| --- | ---: | ---: | ---: | ---: |
| $J$ | 12 | $-4/3$ | $1/2$ | $1/24$ |
| $U$ | 12 | $-1$ | $-3/2$ | $1/24$ |
| $V$ | 96 | $-20$ | $-12$ | $7/3$ |

To obtain the table use $d_1=2-X/4+O(X^2)$ and the corresponding
$d_2$. For the last row, $V=(d^Td-4)dd^T-6I$.
The mixed average is $8/24+2$ because $d^Td-4$ starts at
$8-X-Y$ and $(u^Td)^2$ starts at $12-X-Y+XY/24$ modulo
$X^2,Y^2$. The quadratic term from differentiating the scalar
$d^Td-4$ has equal row sums. Thus the reference contrasts are
both $(4\alpha-3\lambda)/2$ and the reference split is $G$.
Writing $r_2$ for the actual quadratic coefficient of the rate,

$$
 r_{2,*}=-4\alpha/3-\beta_8-20w,\qquad
 m_*=\lambda/24+2w-\frac{(4\alpha-3\lambda)^2}{216\lambda}
     =\frac{\alpha}{9}(1-2h/3)+2w.                               \tag{3}
$$

At $\alpha=0$ the cube part cancels in this rate contrast.
The extra $2w$ remains. This is an algebraic limiting test.

## 5. Independent uniform error budget

Use absolute sums over input labels and displacements, maximized
over output labels, with weight $\max(1,\|\delta\|_\infty^4)$.
All bounds are taken before Fourier transformation. Split tied
shortest lifts equally in each tied coordinate. Absolute mass
and even moments at a tie are preserved. The marked chain gives
$\|\delta\|_\infty\le j'+1$ for the term of spatial degree $j'$.

Recall how the analytic input enters. In support coordinates the
free divided complement has radius at most $9/16$ and the tangent
perturbation costs $1/45$. On the radius $7/32$ contour about
one the free resolvent costs $32/7$. The Neumann bound on the
projection difference is therefore $32/283$. Graph normalization
costs at most $(1+32/283)/(1-32/283)$. A bounded face list costs
at most four in the incident norm. Extraction of one face costs
one. This recovers $A_0=28/251$ for the row bound on $B-I$ and
$A_0R_*^{-j'}$ on its coefficients, $R_*=2^{-17}$. Put
$q=s/R_*\le2^{-45}$.

### Audit of the previous tail and a new count

A fixed marked output and $m$ distinct link-connected squares
allow at most $48^{m-1}$ sets by a deterministic ordered spanning
tree with at most $4^{m-1}$ shapes and at most twelve choices
per attachment. The degree-twelve multiplicities give
$\binom{11}{m-1}$. The previous $49^{11}$ sum is valid even
for winding sets. For one normalized exponential its coefficient
moduli are at most one through degree fourteen. Division by the
single-face integral gives, by induction at degree $i\ge2$, the
bound $1/i!+\sum_{j'=1}^{\lfloor i/2\rfloor}1/(4(2j')!)<1$,
using the second Haar moment. In the normalized integral $1+Z$
each multivariate coefficient thus costs at most one. Since $Z$
starts at six, the degree-twelve log coefficient costs at most
$1+\binom{12}{6}2^{-20}/2<2$. This checks the previously used
$-Z^2/2$ term, including overlapping cubes.

For the old budget these estimates with $4\cdot12\cdot11$ for
the two derivatives and trace conversion give an endpoint
contribution below $1.87\cdot10^{-7}w$ at order ten.
The order-twelve and higher Cauchy tail is at most
$A_0 13^4 q^{12}/(1-2q)<1.187\cdot10^{-5}w$.
The original time estimate with factor $128t^2$ on orders
$4,6,8,10$ is below $10^{-10}\alpha$. Thus the preceding
$13\cdot10^{-6} S$ bound survives.

For a separate count, root the support at the observed face and
explore in fixed neighbor order. A root has twelve slots and a
descendant has eleven after excluding its parent. Slots for a
previously discovered face are unused. The recorded slot tree
determines every face by following its path, so this is an
injection into trees even on a torus. The log is additive on
disjoint link components after setting other couplings to zero.
Only such connected supports need be counted.

Let $T=1+z T^{11}$ count one optional descendant slot. The
rooted tree series is $zT^{12}$. For $m$ vertices its coefficient
is $t_m=12\binom{11m+1}{m-1}/(11m+1)$ by power series inversion
of $T-1=z(1+(T-1))^{11}$, including $t_1=1$. The recurrence
alone suffices for the finite values. With total degree $n'$ before
the two derivatives, set
$D_{n'}=\sum_{m=1}^{n'}t_m\binom{n'-1}{m-1}$. Then

$$
 D_{12}=523601437974595,\qquad D_{14}=364012716969383897.
$$

At fourteen, the additional log product is of types six and
eight. Odd terms below that order vanish by the cut argument.
A degree-six factor costs $2^{-10}$ and a degree-eight factor
at most one. Labeling the occurrences overcounts decompositions,
so the coefficient is bounded by $1+\binom{14}{6}2^{-10}<4$.
Since every factor of $Z$ has degree at least six, $Z^3$ has
no term below degree eighteen. Summing the distinct second
derivative labels at fixed first multiplicity $k'$ costs
$k'(n'-k')\le(n')^2/4$. The four from full traces cancels that
denominator. Equal-face terms are absorbed in the scalar. The
bounds at $n'=12,14$ for the endpoint are therefore

$$
 T_{n'}=(n')^2(n'-10)D_{n'}(n'-1)^4s^{n'-2}.
$$

### Paying for the physical clock

For each degree $j'=4,6,8,10,12$ use even analyticity in $t$
on $|t|\le1/4$. The difference from the endpoint, divided by
$t^2$, is analytic at zero. The maximum principle on this disk
gives $32 A_0 R_*^{-j'}$ by two boundary bounds. Equivalently
apply the scalar principle to each dual unit functional on the
row space. For $t\ge1/4$ the same conclusion follows from two
real bounds. The quadratic coefficient already has its actual
clock. The entire positive-time change, including any repeated
faces, is charged once.

Let $\mathcal E$ be the weighted error of the reference after
removing the true equal-face scalar. Odd degree thirteen is
absent, so

$$
 \mathcal E\le T_{12}+T_{14}
   +32t^2 A_0\sum_{j'=4,6,8,10,12}(j'+1)^4q^{j'}
   +\frac{A_0 15^4 q^{14}}{1-2q}
 <\delta S,\qquad \delta=2\cdot10^{-11}.                       \tag{4}
$$

For the last tail $(16/15)^4<2$. Divide its bound and the two
endpoint estimates by $w$, and the time bound by
$t^2s^2/600\le\alpha$. The ratios are largest at $s=2^{-62}$.

| Term | Strict upper bound after division |
| --- | ---: |
| Endpoint at ten | $6.81\cdot10^{-12}$ |
| Endpoint at twelve | $1.2\cdot10^{-45}$ |
| Positive-time changes | $1.86\cdot10^{-11}$ |
| Fourteen and higher | $1.7\cdot10^{-32}$ |

Use the maximum of the two budgets multiplying $\alpha$ and $w$
after adding the three terms proportional to $w$.

## 6. Actual split, Perron denominator and sign

At zero the error is permutation invariant. Its two eigenvalues
are bounded by the row norm, so $|\gamma-G|\le2\delta S$.
Set $\epsilon=\delta S/G\le\delta/11$ using
$\beta_8\ge0.99\beta$ and $w\le\beta$. Thus the complementary
inverse in (2) exists. The quadratic error row norm is at most
$\delta S/2$. Row and column contrast errors are bounded by
$\delta S$ and $3\delta S/2$ respectively. For the latter, a
difference of two column sums costs at most the sum of all
three absolute row sums. Both reference contrasts have magnitude
at most $G/8$.

Direct mixed differentiation introduces $\delta_1^2\delta_2^2/4$
on each displacement, so its error costs at most $\delta S/4$.
Applying (2) to the two different contrast errors gives

$$
 |m-m_*|\le\delta S
 \left[\frac14+\frac29
 \frac{5/16+3\epsilon/2+2/64}{1-2\epsilon}\right]
 <\delta S/3.                                                   \tag{5}
$$

Here the last $2/64$ pays explicitly for the varying denominator.
No inverse gap independent of the couplings is assumed.

To identify the rate, write $v_*$ for the normalized stationary
coordinate vector proportional to $M$ times the Perron vector.
The one-sided operator $MKM^{-1}$ fixes that line with growth
$\lambda_0(K)$. Differentiating its action divided by its constant
entry gives the original operator divided by that growth, plus a
multiple of $v_*$. Applying $M^{-1}$ and projecting away the Perron
line removes that multiple. Division by $b$ is a separate change of
rate units. This recovers the eigenvalues of the physical centered
operator divided by $b$, with no claim of a uniformly conditioned
change of coordinates.

The physical energy difference is $-\log(r(p)/r)$, with the
factor $b$ canceling between already normalized rates. Exponentiate
the two-variable energy Taylor series and compare its $XY$ term:

$$
 -C=m/r-r_2^2/r^2.                                             \tag{6}
$$

There is one product of the two identical quadratic coefficients.
Omitting it leaves $2w$ at the formal zero shared fraction, while
charging it twice gives spurious cancellation at leading order.

Since the graph starts at identity with zero linear term,
$|r-1|\le A_0q^2/(1-q)<\eta=10^{-27}$. From (3) and (4),
$|r_2+\beta|\le2\alpha+10^{-30}\beta$, since
$5s^2/12+(20+\delta/2)\beta<10^{-30}$. Together with
$|r_2-\beta|\le3(\alpha+\beta)$ and $\alpha\le t^2s^2/48$
this gives $|r_2^2-w|<\eta S$ by
$6\alpha+9\beta+3\cdot10^{-30}<\eta$.
Using $m_*\le2S$ in (5) and (6), the error against $m_*-w$
divided by $S$ is bounded by

$$
 \frac{\delta}{3(1-\eta)}+\frac{2\eta}{1-\eta}
                 +\frac{4\eta}{(1-\eta)^2}<7\cdot10^{-12}.
$$

This proves (1). The previous sign margin follows since
$1-2h/3\ge1/3$. The slack in all numerical comparisons is
uniform in $N$.

## 7. A physical four-value test

This section is an additional consequence. With dimensionless
energies let

$$
 H_N(x,y)=e_N(x,y,0)-e_N(x,0,0)-e_N(0,y,0)+e_N(0,0,0).
$$

Only mixed even terms remain. On $\rho=\max(|x|,|y|)\le1/32$
Cauchy on the inherited polydisk gives, for $xy\ne0$,

$$
 \left|\frac{H_N(x,y)}{x^2y^2}-C_N\right|
 \le 16^4 F\left[(1-16^2\rho^2)^{-2}-1\right]
 \le 4\cdot16^6 F\rho^2.
$$

Indeed the two geometric sums begin at one in each squared
variable. For the last bound use $16^2\rho^2\le1/4$.
Consequently on actual grid characters it suffices that

$$
 0<|x|,|y|,\qquad \rho^2\le S/(224\cdot16^6 F)
 \quad\Longrightarrow\quad H_N(x,y)<-S x^2 y^2/56 .             \tag{7}
$$

The radius lies inside the stated disk since $S/F\le1/12$.
This condition can require a very large period. It asserts
nothing about the first step on every small grid or about
the entire Brillouin zone. For physical energies divide by $a$.

For a grid sequence $z\to0$, take $x=y=z$ and define
$Q_N(z)=H_N(z,z)/z^4$. The combination
$(4Q_N(z)-Q_N(2z))/3$ also removes the sixth-degree terms.
Its error is $O(Fz^4)$ uniformly for $|z|\le1/64$ by the same
geometric sums starting at total degree eight. Every value is
taken on the same grid. At fixed positive couplings, the marked
coefficient stabilization and the summable weighted tail give
convergence of the matrices and the split in (2). The physical
grid limits therefore give (1) and (7) in infinite volume as well,
using the same bounds on the limiting analytic branch. This check
does not assign a physical energy to an arbitrary interpolation.

## 8. What was checked

The finite program tests periodic cuts after the slicing reduction,
the fundamental convolution, the radial series, all ordered shifts
in the three box forms and synthetic nonsymmetric determinants
in the quotient $X^2=Y^2=0$. It computes the tree counts recursively,
compares the closed coefficient formula and tests the margins and
mixed stencil. Six Lean declarations check scalar steps. Neither
finite enumeration nor these declarations replace the general cut,
analytic or transfer arguments. No failed implication of the
previous sign proof was found. The earlier directional, gap and
effective mass results are preserved under their fixed hypotheses.
External review, a microscopic TECT derivation and a continuum
Yang-Mills construction and mass gap remain outside this result.
