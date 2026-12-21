# A positive rate product at the double seam

## Result

In the [two-axis audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a2bc6fbd86aad617b9de04c4660b3580feb45f1d/notes/two-axis-audit.md)
the triple crossing was located but the sign there was open.
Use the same assumptions. The spatial torus now has even period
$N\ge6$, or we take the limiting physical symbols on the infinite
lattice. Odd finite tori have no such momentum. The spacings $a,\ell$
are fixed and positive, time is $na$, momentum is $p/\ell$,
$0<s\le 2^{-62}$ and $0<t\le13/10$. Put
$k=I_2(t)/I_1(t)$, $x=k^2$, $b=x^2$, $z=s/4$, $\beta=z^4$,
$w=z^8$ and $u=t^2/s^2$. Suppress the third argument zero.

For the largest of the three centered band rates **divided by**
$b$, uniformly in volume,
$$
 \boxed{D_r=r(0,0)r(\pi,\pi)-r(\pi,0)^2>15w.}                 \tag{1}
$$
For the actual dimensionless rates multiply the bound by $b^2$.
In particular
$$
 2E(\pi,0)-E(0,0)-E(\pi,\pi)
 =a^{-1}\log(1+D_r/r(\pi,0)^2)>14w/a .
$$
Use $r\le129/128$ and $\log(1+y)\ge y/(1+y)$.
The energy saving refers to a single band sampled at four momenta.
At any actual triple crossing the divided product difference exceeds
$79w$. No uniqueness of the crossing is required.

## 1. Channels and phases

Work with dynamical four-dimensional Euclidean SU(2) Wilson links,
normalized product Haar measure, the full gauge invariant row and
two-sided stationary time with reflection at zero. Let $P_f$ be the
half trace of a square, $M=\exp(s\sum P_f/2)$, and $A_t$ the product
of normalized temporal convolutions with weights $\exp(t X\cdot Y)$
on unit quaternions. There is no gauge fixing or spin truncation.
The operator is $K/\lambda_0(K)$ for $K=M A_t M$, centered at
the Haar-unit positive Perron vector. The three physical rates are
$b$ times the three roots of the square graph $B$, in units of one
time step. Indeed in constant-entry-one coordinates the tangent of
the normalized $MKM^{-1}$ is its action divided by $\lambda_0(K)$
modulo the vacuum line. Conjugating back and taking the orthogonal
representative gives the stated centered operator. Use the
[physical graph estimates](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a2bc6fbd86aad617b9de04c4660b3580feb45f1d/notes/curvature-audit.md)
and the [weighted bound](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a2bc6fbd86aad617b9de04c4660b3580feb45f1d/notes/mixed-audit.md)
as inputs. In particular the rest costs at most $73b/128$ and the
three divided rates are in $[127,129]/128$. The even sheet sector
suffices for the graph and for complex coefficient calculations.
The physical bounds include the other sectors.

Write $\alpha,\beta_8,L,h,S,\mu$ as in the two-axis audit.
With $d_i=2\cos(p_i/2)$ set
$J_{ii}=2\sum_{j\ne i}\cos p_j$, $U_{ii}=2\cos p_i$,
$J_{ij}=U_{ij}=d_i d_j$ off diagonal. Up to a common constant
scalar the graph is
$$
 \alpha J+\beta_8 U+w(U^2-10I)+R,\qquad
 \|R\|_{\rm row}\le\mu S,\quad \mu=2\cdot10^{-11}.
$$
Here $S=\alpha+w$, $L=\alpha+\beta_8+8w$, $h=\alpha/L$.
If $t>2s$, then $\alpha\ge t^2s^2/600>1.7\beta$ and $h>0.6$.
Equation (4) of the two-axis audit, with $[u_h]=2h-1$ there,
gives $\log(1+D_r/r(\pi,0)^2)>0.7L$ since its scalar is below
$1.01$, $S\le L$ and the box term is positive. Thus $D_r>L/2>15w$.
This argument does not select a particular axial root.

In the rest assume $t\le2s$. Directly from the Bessel formula of
that audit,
$$
 |\alpha/\beta-u|<10^{-30}.
$$
Indeed $1/k=4/t+I_3/I_2$, $0<I_3/I_2\le t/6$ and
$I_3/I_1\le x$. In the expression
$\alpha=s^2(x/(1-x)+3xj/(1-xj)-4x^2/(1-x^2))/16$,
$j=I_3/I_1$, the parentheses differ from $x$ by at most $9x^2$.
In particular $S<5\beta$.

At zero write $r_0$ for the symmetric row sum. At $(\pi,0)$
the first coordinate decouples. The symmetric sum $A$ of the
last two entries of row three wins. For $J$ it ties the isolated
diagonal at 4, for $U$ it beats it by 8, and it beats the
antisymmetric line by 8 for each stencil. The corrections
$2(90w+\mu S)$ cannot close either gap. At $(\pi,\pi)$ the exact
matrix is $\operatorname{diag}(d,d,c)$. Keep both first states.
Define the row contrast $\mathcal H(B)=H=r_0-2A+c$.
Then
$$
 D_r=r_0 H-(r_0-A)^2+r_0(d-c)_+ .                            \tag{2}
$$
These are exact fixed symmetry lines. The zero line remains
top by the earlier split. No division by $d-c$ occurs.

Indeed two $N^{-3/2}$ factors cancel the origin sum. For row
three and column $j$ use center displacement
$\delta=n+(e_3-e_j)/2$. Separate reflections replace each
phase by its cosine and reciprocal seam shifts conjugate by
the center signs. Thus the multiplier for $\mathcal H$ is
$(1-\cos\pi\delta_1)(1-\cos\pi\delta_2)$, using both axes
before identifying their values. Adding a period preserves it.

| Column | Nonzero class | Multiplier |
| --- | --- | ---: |
| 3 | both coordinates odd integers | 4 |
| 1 | first half-integral, second odd | 2 |
| 2 | first odd, second half-integral | 2 |

All other classes vanish. In particular equal faces, link
neighbors and any two faces of one cube drop out. Call the
remaining contributing ordered pairs $f,g$ selected pairs.
For products, the three fixed lines used by $\mathcal H$
are common eigenlines at their respective momenta, including
for equivariant nonsymmetric matrices. Their values are

| Matrix | Zero | Axis | Third at seam |
| --- | ---: | ---: | ---: |
| $J$ | 12 | 4 | -4 |
| $U$ | 10 | 6 | 2 |

Consequently $\mathcal H(U^2)=32$, $\mathcal H(JU)=
\mathcal H(UJ)=64$, $\mathcal H(J^2)=128$. The first of these
comes with $w$ at the divided $t=0$ endpoint by the mixed audit.
We next compute both positive-clock terms.

## 2. Eliminate the vacuum before counting paths

Compute Taylor coefficients first at fixed volume. Divide the
spatial multiplication $M^2$ by its Haar integral $Z$, retaining
$\Lambda=\lambda_0(K)/Z$. In a real orthonormal harmonic basis
including 1 its matrix is
$$
 \begin{pmatrix}1&m^T\\m&G\end{pmatrix},\qquad C=G-mm^T.
$$
Thus $C$ is single-row covariance under the tilt. Pairings in
the analytic continuation are bilinear. The free matrix on
nonconstants is $bF$. On full square traces (space $P$) we
have $F=I$. At total link degree six (space $Q$), $F=xI$.
The odd edges form circuits and a singlet cannot have a leaf.
At six a square with an additional label of degree two would
require a chord or parallel edge, and a degree increase on
just one square edge violates the bivalent condition. An
all-even support requires at least four edges. The other
possibility is a simple six-cycle with unit labels, unique
trace and no sheet winding. At degree eight (space $T$) write
$F=x^2 W+O(x^3)$. On eight distinct fundamental edges $W=I$
including the whole invariant multiplicity. Keep all other
labels until excluded. Higher degrees start at $x^3$.

Write $\lambda=\Lambda r$ on one fixed line. Eliminate the
constant coordinate of the eigenproblem at eigenvalue $b\lambda$
of $(M^2/Z)A_t$. The nonconstant equation has matrix
$$
 \left(C-\frac{b\lambda}{1-b\lambda}mm^T\right)F .
$$
Eliminating its complement of $P$ gives, in that line,
$$
 \lambda=C_{PP}+xD/\lambda+
 x^2\{Y/\lambda+V/\lambda^2-\lambda m_Pm_P^T\}+O(x^3),
$$
$$
 D=C_{PQ}C_{QP},\quad
 Y=C_{PT}W C_{TP},\quad V=C_{PQ}C_{QQ}C_{QP}.
$$
Terms on the right denote values on the line after matrix
multiplication. This follows by expanding the complementary
inverse at the unit cluster. Its free limit at $x=0$ is
$\lambda^{-1}I$. Put $C_0=C_{PP}$. The coefficients of $x,x^2$
are therefore
$$
 D/C_0,\qquad
 Y/C_0+V/C_0^2-D^2/C_0^3-C_0 m_Pm_P^T.                     \tag{3}
$$
Here the quotients are scalar on each line. In particular a
second traversal has a negative feedback term. The division
by $\Lambda=1+x^2 m_P^Tm_P+O(x^3)$ subtracts
$C_0 m_P^Tm_P$ at this order, a scalar multiple with contrast
zero through spatial degree four since $m_P=O(s)$.
This calculation only extracts coefficients. Volume-uniform
errors will be estimated on the normalized graph itself.

For clarity use independent spatial couplings $s_f$ until
collecting coefficients. For any fixed trace $L'$,
$C(f,L')=2\partial_{s_f}\langle L'\rangle_s$.
A disk of $m$ fundamental faces with simple boundary $L'$
contributes $2\prod(s_i/4)$ to the full boundary trace at
multilinear order. Glue a face by
$\int\chi(AU)\chi(U^{-1}B')\,dU=\chi(AB')/2$ and use
$\int\chi^2=1$. For a disk with interior vertices one can
close the boundary by one trace and glue on the resulting
sphere along a dual tree, as in the mixed audit. Hence the
derivative costs exactly $z^{m-1}$ after setting $s_i=s$.
In particular
$$
 C_0=v I+z^4 U+O(s^6),\qquad D=z^2(12I+J)+O(s^4),
 \qquad v=1+O(s^2).
$$
The first identity uses the endpoint calculation, the second
the unique pair of faces filling a six-edge boundary with two
faces. Two distinct such fillings would give a cut of size at
most four. We only use equal diagonal terms through degree two
in $v$, where $v$ equals the variance of a single tilted trace.

## 3. The term linear in $x$

Count both differentiated faces among the occurrences. In $D$
the two spatial rows have the same odd edge boundary, a six-cycle.
Consequently their total odd face set is a binary closed surface.
Through eight occurrences this set is empty or a cube by the
dual cut argument of the mixed audit. In particular there is no
wrapping exception. In both rows mark the observed face before
differentiation. For these orders we can normalize each face by
its individual integral. The remaining partition factor starts
at degree six and a six-cycle needs at least two faces on either
side, so it cannot enter. A repeated even positive degree with
a private edge off the boundary integrates to zero.

* With empty odd set, at most four distinct faces occur. If a
  face occurs evenly on each side, its private edge is outside
  the common odd boundary. Each such face has a private edge
  since it meets at most three other faces. Thus every face
  occurs oddly on both sides. A two-face filling consists of
  neighbors. A three-face filling of perimeter six requires
  three distinct shared edges, hence a corner of a cube.
  Four faces of perimeter six need at least five adjacent
  pairs. If three faces meet on the same edge, cancellation
  there saves only two edges and the other face can save at
  most six more, insufficient. With no such triple the
  adjacency graph contains two triangles with common edge.
  Every triangle along distinct links lies on one cube
  (opposite edges cannot give adjacent neighbors, and at
  adjacent edges the two neighbors must turn to the same
  side). The common perpendicular pair fixes that cube.
  None of these fillings admits a selected pair.
* With cube parity the only possible extra outside face $h'$
  occurs twice. It shares at most one link with the skeleton.
  If it occurs twice on one side, the private-edge test
  excludes it. If once on each, split the six cube faces
  between the rows. Adding $h'$ to either patch increases
  perimeter by at least two. To finish at six the patch
  must have perimeter four and share the edge, hence be a
  singleton $q$ or the complementary five faces. This follows
  also by minimizing the perimeter at sizes two and three
  and using complementation. The empty patch gives only four
  after adding $h'$.
* For a selected pair the observation on the two-face side
  must be $h'$, since $q$ and the other five faces belong
  to one cube. The opposite observation is one of those five.
  The two rows are disks bounded by the same six-cycle.
  The product of the differentiated coefficients is
  $z\,z^5=z^6$. The choices are exactly the link step
  $h'\to q$ followed by a cube step and the reversed order.
  Conversely every selected path of either type has its
  link-only endpoint outside that cube. A cube step between
  distinct faces specifies the cube uniquely, including
  across a period.

Thus for the selected entries $D$ first contributes
$z^6(JU+UJ)$. In (3) the inverse of $C_0$ subtracts
$z^6(12I+J)U$ in the contrast. Scalar corrections multiply
lower contrasts that vanish. This leaves **one** copy,
$\mathcal H(D/C_0)=64z^6+O(s^8)$. Dropping either order of
the two disks would give a spurious cancellation.

## 4. The term quadratic in $x$

Through spatial degree four there are at most six occurrences.
Cube parity cannot contain a selected pair. In the even case
both observed faces $f,g$ occur twice or more, with room for
at most one further face $q$. Products of covariances respect
the same edge parities by independent link-center flips.

First consider $Y$. The labels on the intermediate edges are
restricted by each of the two spatial rows. An edge absent
from one row cannot carry any label. The odd faces common to
the two rows (those split oddly between them) must account
for all odd edges of this intermediate state.

* If an observed face occurs only on one side, it has a
  private edge absent on the other. Integrating that edge
  makes its tilt a scalar integral, canceled in the normalized
  expectation before differentiation.
  **Clarification from the [seam audit](seam-audit.md), Section 4.**
  Presence on both rows also permits two copies of $f$ and
  one of $g$ per row, or the exchange. The repeated square
  carries spin zero or one on its whole loop by the square
  of the fundamental character. The other loop carries spin
  one half. Thus the total twice-spin degree is four or twelve,
  even at a shared vertex. Neither contributes here.
  Both observations therefore split oddly in a surviving term.
  If only $f,g$ split, the eight distinct edges force
  unit labels throughout and no other label. The projection
  used by the contraction is exactly the vector
  $\chi_f\chi_g$ at leading order, even if the two squares
  meet at a vertex. Through the required orders any extra
  $q$ twice in one row integrates away on its private edge.
  The two individual observations are independent under
  their separate tilts. Contracting with the leading vector
  in the other row gives $C(f,\chi_f\chi_g)=v m_g$ and
  $C(g,\chi_f\chi_g)=v m_f$ through cubic order, with
  single-face means and variance. Indeed a correction to both
  leading vectors would already cost at least degree six
  in the product. The means agree with the full means through
  cubic order by the same private-edge test. Hence this part
  of $Y/C_0$ cancels $C_0 m_Pm_P^T$ through degree four.
  The off-diagonal term in $C_0$ would cost two more powers.
* If all three split, the perimeter of the union is at least
  eight. Equality requires $q$ to share a link with each
  end on distinct edges. The perimeter is a simple cycle.
  To see this, attach the two end squares on different edges
  of $q$. At opposite edges they stay disjoint. At adjacent
  edges their only possible extra contact beyond the corner
  would require coincident outward steps, giving a shared
  link between $f,g$. The lift fits in a box of width at most
  three and projects injectively. Thus $W=1$ on the unique
  trace of this disk and its two derivatives give $z^4$
  per such path.

For $V$ the two end rows each need at least two occurrences.
A three-occurrence end would be a corner, impossible here
since only $f,g,q$ are available. A four-occurrence end
would leave the central row empty, reducing to the corresponding
term of $D$ with zero contrast. With two at each end the
fillings must be $f,q$ and $q,g$. The remaining insertions
are $f,g$ in the central row. At this order the product of
the two six-cycle means is absent, since each starts at two.
Integrate the three outer links of $f$ against its tilt.
The conditional mean of the six-cycle trace is $z\chi_q$
to first order by fundamental orthogonality on the open path.
The other outer links independently give $z\chi_q$ as well.
The central integral therefore gives $z^2\int\chi_q^2=z^2$.
Including the two end factors gives a second $z^4$ per path.

Finally $-D^2/C_0^3$ subtracts one such contribution since
$\mathcal H((12I+J)^2)=\mathcal H(J^2)$. Lower terms of
$Y,V$ and the vacuum subtraction have zero net contrast
and the only order-four nonscalar factor in $C_0$ would
multiply a vanishing constant. We obtain $128z^4$ for the
coefficient of $x^2$ through spatial degree four.
For a check, the exact spatial degree two at arbitrary clock
is scalar plus $\alpha J$ and has identically zero contrast.
There is no missing $t^6s^2$ term.

Combining the endpoint and (3), with $x=t^2/16+O(t^4)$,
gives the entire Taylor polynomial through joint degree eight,
$$
 H_{\le8}=32z^8+64(t^2/16)z^6+128(t^2/16)^2z^4
         =w(32+64u+128u^2).                                  \tag{4}
$$
All odd temporal degrees vanish on the even sheet space,
and odd spatial degrees through eleven vanish by the cut test.
The substitutions in (4) concern polynomial coefficients only.

## 5. A small-support estimate for the joint remainder

The global spatial Cauchy radius alone is too costly for some
degree-ten terms. We bound the **normalized** graph coefficient
on a restricted set of at most eight active face variables.
Keep all links, all square coordinates and all spin labels.
Use $|s_i|\le1/64$, $|t|\le1/4$ on this set. The unnormalized
multiplication differs from identity in operator norm by at
most $e^{1/8}-1<0.134$ and its mean differs from one by less
than $0.009$ because the linear mean vanishes. Therefore
$\|m\|,\|G-I\|<\delta=0.145$ in Hilbert norm. The
[free harmonic estimates](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a2bc6fbd86aad617b9de04c4660b3580feb45f1d/notes/momentum-audit.md)
give $|b|\le12^{-4}$, $\|F\|=1$ and
$\|F|_{P^\perp}\|\le625/(729\cdot16)<0.054$ on nonconstants.

In ordinary density coordinates with constant coefficient one
the fixed nonconstant vector $q$ solves
$$
 q=(m+bGFq)/(1+b m^TFq).
$$
The ball $\|q\|\le1/5$ is invariant, since the numerator costs
at most $\delta+(1+\delta)|b|/5$ and the denominator is at
least $l=1-\delta|b|/5$. Its derivative costs at most
$|b|(1+\delta+\delta/5)/l<1$. The divided tangent
$(G-qm^T)F/(1+b m^TFq)$ differs from $F$ by at most
$(\delta+\delta/5+\delta|b|/5)/l<0.18$.
On the radius $0.45$ contour around one the free resolvent
costs at most $1/0.45$, so the projection difference costs
less than $\eta=0.18/(0.45-0.18)$. Graph normalization over
$P$ gives a bound $1+0.18(1+\eta)/(1-\eta)<3$ on the
compressed graph. It agrees near the origin with the earlier
creator-coordinate graph because the density change of variables
and its derivative retain every square coordinate. Indeed proper
nonempty subsets of a square are forests and cannot carry
a nonconstant invariant tensor. The two tangents are similar
there and their normalized graphs have identical square rows.
This gives an analytic extension for the **individual**
coefficients without a bound on the full similarity.

Use the marked-component rule of the curvature audit. Every
nonzero monomial, together with its input and output faces,
forms a link-connected set even if its output variable is
inactive. For a fixed output and $n=j+2$ occurrences, the
number with multiplicities, before choosing the input, is
bounded by
$$
 D_n=\sum_{m=1}^n
 \frac{12}{11m+1}\binom{11m+1}{m-1}\binom{n-1}{m-1}.
$$
This counts deterministic rooted exploration trees with twelve
initial and eleven subsequent child slots, as in the mixed
audit. The input costs at most $n$ choices. Cauchy on the
restricted polydisk thus charges $3nD_n64^j4^m$ per row
at spatial degree $j$ and temporal degree $m$.
No assumption of injective lifting at order ten is used.

With $Q=2^{17}s$, $A_0=28/251$ and $r_*=8s$, the following
costs bound the rest of $H$, including the factor four for
the contrast.

| Terms | Absolute bound |
| --- | --- |
| $j=4,6,8$, $m\ge10-j$ even | $\sum_j12(j+2)D_{j+2}(64s)^j r_*^{10-j}/(1-r_*^2)$ |
| $j=10$, $m=0$ | $4\cdot 12^2\cdot2D_{12}11^4 s^{10}$ |
| $j=10$, $m\ge2$, and $j\ge12$ | $4A_0(Q^{10}r_*^2/(1-r_*^2)+Q^{12}/(1-Q))$ |

The middle line uses the endpoint log estimate of the mixed
audit. The last uses its full row Cauchy bound. After division
by $w$ all ratios increase with $s$. At $s=2^{-62}$ the first
is less than $0.0053$ and the last two sum to less than
$10^{-8}$. These are upper bounds on the complete tails,
including arbitrary even temporal powers. In particular the
first uncomputed joint order is ten, among
$s^{10},t^2s^8,t^4s^6,t^6s^4$. Its scale is controlled.

## 6. Recover the product

From the row estimate and the first table of eigenvalues,
$$
 |(r_0-A)/\beta-(4+8u)|<10^{-8}.
$$
Indeed the error costs at most
$2\mu S/\beta+8\cdot10^{-30}+200s^2$, using
$\beta_8/\beta$ and the box row count. Also $|r_0-1|<10^{-27}$.
Since $u\le4$, squaring costs at most $73\cdot10^{-8}$ in
units of $w$. Insert (4) into (2). In the same units the
leading subtraction is
$$
 32+64u+128u^2-(4+8u)^2=16+64u^2.
$$
In particular
$$
 \left|\frac{D_r-r_0(d-c)_+}{w}-(16+64u^2)\right|<0.01 .       \tag{5}
$$
At $d=c$ the two-axis audit gives $|h-1/2|<5.01\cdot10^{-12}$.
The formula for $L$ then implies $|u-1|<10^{-9}$, proving the
stated crossing margin. Such a crossing exists by continuity
between the small-clock regime and $t=1$. The other branch
can only increase the product. This proves (1) without
extending a simple eigenvalue through a triple root.
Ordered physical roots pass to the infinite volume limit by
the earlier coefficient stabilization and uniform tail. The
numerical margins have slack in that limit.

The first finite test expected 48 ordered outside splits. There
are 12 cube edges, two outside choices and two incident inside
faces per edge, giving 48 **per size** (one and five). The
corrected control checks both counts separately. The selected
path sums in the proof use both orders and subtract the
denominator feedback once. The Python controls test geometry
and rational budgets. The six Lean results concern scalar
identities and implications. Neither verifies the full harmonic
and analytic argument. Independent review remains open.
This result preserves the previous two-axis inequalities,
fixed-spacing threshold, positive effective mass and centered
$15/16$ contraction. It implies no sign on all remaining thin
off-seam regions, no microscopic TECT derivation and no
continuum construction or continuum mass gap.
