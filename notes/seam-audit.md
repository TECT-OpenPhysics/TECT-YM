# Testing the Wilson rate product at a threefold crossing

## Finding and limits of the audit

The [double-seam result](https://github.com/TECT-OpenPhysics/TECT-YM/blob/2efa0d697efea89478c9dcd587fccac78f36d8fb/notes/double-seam.md)
survives the following internal tests. We knew the targets $15w$
and $79w$. We separate the stationary tangent first, solve a
graph equation in that tangent, use open-path integration and
count the allowed Taylor monomials by parity. This gives a
second derivation and a smaller certified error. We use the
previous free harmonic spectrum, analytic localization of the
full graph, physical spectral window and limiting interpretation.
These inputs are shared. Independent external review remains open.

Use dynamical four-dimensional Euclidean SU(2) Wilson links on
periodic spatial cubes of even side $N\ge6$, or the limiting
physical symbols. The spatial spacing $\ell$ and time step $a$
are fixed and positive, time is $na$ and momentum is $p/\ell$.
Keep $0<s\le2^{-62}$ and $0<t\le13/10$. Odd finite periods
have no momentum component $\pi$. Use the full gauge invariant
product probability Haar row, all spins, no gauge fixing, the
two-sided stationary law and time reflection at zero.

With $I_i$ the modified Bessel functions, put
$$
 k=I_2(t)/I_1(t),\quad x=k^2,\quad b=x^2,\quad z=s/4,\quad
 \beta=z^4,\quad w=\beta^2,\quad u=t^2/s^2 .
$$
Suppress the third component zero, let $E$ be the least centered
band energy and put $r=e^{-aE}/b$. Write $r_0=r(0,0)$,
$A=r(\pi,0)=r(0,\pi)$ and
$D=r_0 r(\pi,\pi)-A^2$. The following margins have slack:
$$
 D>(16-5\cdot10^{-10})w,\qquad
 D>(80-6\cdot10^{-10})w\quad\text{at every triple crossing}.
$$
The actual product difference is $b^2D$. In particular the
physical energy saving still exceeds $14w/a$ by
$\log(1+D/A^2)/a$ and $15/((129/128)^2+15w)>14$.
These are bounds at fixed couplings, with no uniformity as a
positive lower constant independent of both couplings.

## 1. Normalize first

Let $\chi_f=2P_f$ be the full trace of a spatial plaquette,
$M=\exp(\sum_f s_f P_f/2)$ with $s_f=s$ for the physical model,
and $K=M A_t M$ with the normalized product temporal kernel
proportional to $\exp(t\sum_e X_e\cdot Y_e)$ on unit quaternions.
Write $Z=\langle1,M^2 1\rangle$ and express multiplication by
$M^2/Z$ on constants and nonconstants in a real harmonic basis as
$$
 \begin{pmatrix}1&m^T\\m&G\end{pmatrix},\qquad C=G-mm^T .
$$
Here $C$ is a one-row tilted covariance, and complex continuations
use bilinear pairings. On nonconstants in the sheet-even subspace
write $A_t=bF$. The square space $P$ consists of orthonormal
full traces. Use $Q$ for total twice-spin degree six and $T$ for
degree eight. The
[harmonic input](https://github.com/TECT-OpenPhysics/TECT-YM/blob/2efa0d697efea89478c9dcd587fccac78f36d8fb/notes/momentum-audit.md)
gives
$$
 F=P+xQ+x^2 T W T+O(x^3).
$$
Indeed each degree-$j$ link has multiplier $I_{j+1}/I_1$,
starting at $t^j/(2^j(j+1)!)$. Total degree is even. The
degree-six classification is checked below. On eight fundamental
edges $W$ is identity even when the invariant multiplicity exceeds
one. At fixed volume the omitted terms are analytic near zero by
the uniform free bounds of Section 5. Zero time coupling only
extracts coefficients of the divided operator.

In the chart with constant entry one, the stationary nonconstant
part $q$ and the exact divided tangent $L$ satisfy
$$
 \Lambda=1+b\,m^TFq,\qquad q=(m+bGFq)/\Lambda,\qquad
 L=(G-qm^T)F/\Lambda .
$$
This follows by differentiating the projective map, with
$\Lambda=\lambda_0(K)/Z$. The fixed density is proportional to
$M\Omega$, where $\Omega$ is the Haar-unit Perron vector.
Undoing $M$ and projecting orthogonally off $\Omega$ kills the
normalization derivative along the Perron line. Thus $bL$ is
similar to the physical centered $K/\lambda_0(K)$. We never
estimate a volume-independent condition number of this similarity.

The [square graph](https://github.com/TECT-OpenPhysics/TECT-YM/blob/2efa0d697efea89478c9dcd587fccac78f36d8fb/notes/curvature-audit.md)
in these coordinates has the same matrix $B$ over $P$ as the
localized creator graph. On a square, a partition into proper
nonempty supports has a forest factor with a leaf, and its invariant
contribution is zero. Both the chart change and its derivative
therefore preserve the square coordinates. This is also why the
sparse continuation below determines the required Taylor coefficients.
We use the physical three rates per momentum in $b[127,129]/128$
with all remaining centered rates at most $73b/128$, including
the other sheet sectors.

Expand at fixed volume. With $h=m_P^Tm_P$,
$$
 \Lambda=1+x^2h+O(x^3),\quad
 q=m+x^2 C_{\cdot P}m_P+O(x^3),\quad
 L=CF-x^2 C_{\cdot P}(m_Pm_P^T+hI)P+O(x^3).
$$
The last projection denotes restriction to the square input.
The rank-one and scalar terms have different origins. The first
comes from the shift of the stationary vector and the second
from its one-step normalization. A tilted covariance alone
would miss both terms.

Let the graph have top block $I$ and lower block $X$. The exact
invariance equations are
$$
 B=L_{PP}+L_{P\perp}X,\qquad XB=L_{\perp P}+L_{\perp\perp}X .
$$
Write $B=B_0+xB_1+x^2 B_2+\cdots$ and likewise for $X$.
Setting $C_0=C_{PP}$ gives
$$
 B_0=C_0,\quad X_{Q,0}=C_{QP}C_0^{-1},\quad
 X_{T,0}=C_{TP}C_0^{-1},\qquad B_1=C_{PQ}X_{Q,0},
$$
$$
 X_{Q,1}=(C_{QQ}X_{Q,0}-X_{Q,0}B_1)C_0^{-1},
$$
$$
 B_2=C_{PT}W X_{T,0}+C_{PQ}X_{Q,1}-C_0(m_Pm_P^T+hI).
$$
These products have the indicated order before symmetry
reduction. In particular the negative term in $X_{Q,1}$ comes
from the motion of the square block itself. All these inversions
are around the identity. None uses a gap between the three
upper states.

## 2. Test the actual lines, including a possible axial switch

In face-center coordinates a row of normal three and a column
of normal $i$ have relative phase displacement
$n+(e_3-e_i)/2$. The two normalization factors $N^{-3/2}$
cancel the origin sum. Reflections preserve each normal and a
reciprocal translation conjugates by the signs of the offsets.
At $(\pi,0)$ the first coordinate decouples and exchange of
the other two gives symmetric and antisymmetric lines. At
$(\pi,\pi)$ the matrix is exactly $\operatorname{diag}(d,d,c)$.
At zero the symmetric line wins by the established split.
All statements apply to the actual graph, without a symmetry
assumption on its transpose.

For reference, take the
[weighted estimate](https://github.com/TECT-OpenPhysics/TECT-YM/blob/2efa0d697efea89478c9dcd587fccac78f36d8fb/notes/mixed-audit.md).
Apart from a common scalar, the matrix is
$\alpha J+\beta_8 U+w(U^2-10I)+R$ with
$\beta_8=\beta(1-5s^2/12+5s^4/48)$,
$\|R\|_{\rm row}<2\cdot10^{-11}(\alpha+w)$ and, for $j=I_3/I_1$,
$$
 \alpha=\frac{s^2}{16}
 \left(\frac{x}{1-x}+\frac{3xj}{1-xj}-\frac{4x^2}{1-x^2}\right),
 \qquad t^2s^2/600\le\alpha\le t^2s^2/48 .
$$
The exact spatial degree two is scalar plus $\alpha J$.
The shared-link steps $J$ and distinct-face cube steps $U$
both have off-diagonal entries $4\cos(p_i/2)\cos(p_j/2)$.
Their respective diagonal entries are $2\sum_{j\ne i}\cos p_j$
and $2\cos p_i$. The fixed-line values follow immediately.

| Line | $J$ | $U$ |
| --- | ---: | ---: |
| Zero symmetric | 12 | 10 |
| Axial isolated | 4 | -2 |
| Axial symmetric pair | 4 | 6 |
| Axial antisymmetric pair | -4 | -2 |
| Double seam first two | 0 | -2 |
| Double seam third | -4 | 2 |

For $t>2s$, $\alpha>1.7\beta$. On each line replacing the
full graph by the scalar plus $\alpha J+\beta U$ costs less
than $10^{-9}\alpha$ by the weighted estimate and the 90 box
paths. The maximum over axial lines obeys the same error even
if the winner changes. Thus $d>c$,
$r_0-2A+d>1.6\alpha$ and $|r_0-A|<11\alpha$. This gives
$$
 D=r_0(r_0-2A+d)-(r_0-A)^2>1.4\alpha
$$
using $\alpha<10^{-3}$. This proof uses no earlier two-axis
energy inequality.

Now let $t\le2s$. The recurrence $1/k=4/t+I_3/I_2$ with
$I_3/I_2\le t/6$, $j\le x$ gives
$|\alpha/\beta-u|<10^{-30}$. Indeed $x/(t^2/16)$ differs
from one by at most $t^2/12$, and the parentheses in the
formula for $\alpha$ differ from $x$ by at most $9x^2$.
The axial symmetric pair line beats the other two by at least
$8\beta$ in the two-stencil approximation, much larger than
the error. For a matrix evaluated on zero, each axial symmetric
line and the third seam line write $\mathcal H$ for zero minus
both axial values plus the seam value. Define $H=\mathcal H(B)$.
Then
$$
 D=r_0H-(r_0-A)^2+r_0(d-c)_+ .
$$
On each line multiplication of equivariant matrices is scalar
multiplication. Reflection averaging in row three gives weight
$(1-\cos\pi\delta_1)(1-\cos\pi\delta_2)$ at displacement
$\delta$. It is four on odd-odd integers and two on half-integer
and odd pairs in either order. It is zero elsewhere, independently
of period lifts. Call positive-weight pairs selected. In particular
their two faces share no link and no cube. The table gives
$\mathcal H(U^2)=32$, $\mathcal H(JU)=\mathcal H(UJ)=64$,
$\mathcal H(J^2)=128$. Scalar, single-link and single-cube
matrices vanish under the contrast.

## 3. The six-link test

The odd representation labels have even incidence at every
vertex. At degree six they cannot all vanish, since an all-even
support without a leaf needs at least four edges of degree at
least two. Four odd links would form a plaquette. A single
extra degree-two edge would require a chord, while increasing
one of the four labels alone violates equality at a bivalent
vertex. Six odd edges therefore form one circuit with fundamental
labels. A repeated vertex would give two cycles of length at
least four. At period six a straight winding fails the sheet
test. The remaining circuit carries one normalized full trace.

For a trace $L'$ on a circuit use
$C(f,L')=2\partial_{s_f}\langle L'\rangle_s$. Thus one marks
an occurrence of $f$ in a filling of the circuit, keeping both
rows separately. For a fundamental disk of $m$ distinct faces
the coefficient of the boundary trace is $2\prod_i(s_i/4)$.
One way to count it is to integrate edge indices using
$\int U_{ab}\overline{U}_{cd}=\delta_{ac}\delta_{bd}/2$.
Orient the disk and cap it by its inverse boundary trace.
Every edge gives $1/2$ and every remaining vertex index gives
two. Euler's formula gives $2^{1-m}$ for the product of full
traces including the cap. The $m$ half traces and one marked
derivative give $z^{m-1}$ in the covariance. This includes the
complementary patch of five faces with one outside square.

Test $D_6=C_{PQ}C_{QP}$ through eight occurrences including
the two marks. Each row needs at least two occurrences. The
two odd boundaries agree, so the total odd set is closed by
independent link sign flips. Recall the small-cut argument.
A nontrivial dual period requires $N^2$ marked edges. Otherwise
the marked edges are a cut. With at most ten edges at most two
slices perpendicular to each axis can be nonconstant, each
costing at least four internal cuts. Constant slices agree by
intersection across axes. The other color fits in at most two
values per coordinate. Three points would meet at least seven
axis lines and cost at least fourteen cuts. This leaves the
empty set, a cube and, only at ten, a pair of neighboring cubes.
Odd spatial orders through thirteen vanish by even cut size.

Normalize each face tilt by its own integral. The remaining
one-row partition correction starts at six occurrences and
cannot enter $D_6$ here. If a face has a private edge missing
from the circuit, integration over it cancels its normalized
tilt exactly, before marking. With empty total odd set there
are at most four distinct faces. Each has a private edge, so
all must occur oddly in both rows. A six-edge boundary cannot
split between disjoint link components, since separate nonempty
boundaries would cost at least eight and a closed component
alone would cost six faces. For two faces this leaves neighbors.
Three faces require three distinct cancellations, so the shared
edges make a cube corner. For four faces at least five of six
pairs must touch. Three faces around one edge cannot achieve
five cancellations, even counting the fourth face against all
three. Four at one edge also fail. Hence there are two triangles
sharing a pair, with distinct shared edges. At one square the
two neighbors in such a triangle must attach along adjacent
edges and turn to the same side to meet. The common perpendicular
pair determines a single cube for both triangles. These local
arguments are valid on the periodic grid because a connected
set of at most four faces lifts along a tree with total span
at most four, below the period. No selected endpoints survive.

For cube parity a selected pair needs an outside face. Only
one such face is possible, twice. It has private edges, so it
must split once into each row. It meets at most one skeleton
edge. On each row the cube patch must then have boundary four
and use that edge. Empty and full patches give total boundary
four, and subsets of size two through four have boundary at
least six before attachment. Thus the rows contain that outside
face plus either one cube face or the complementary five.
The outside face is the mark on the short side, since any
mark on the cube there would leave a zero-weight pair or
require the outside mark on the long side. In the latter
case the short cube face shares the attachment link with
the outside face, also giving zero. Conversely each selected
link-then-cube path specifies this placement, and each selected
cube-then-link path specifies the reverse placement. The
weight per path is $z z^5=z^6$.

At leading order $D_6=z^2(12I+J)+O(s^4)$ from the twelve
neighbor pairs of a square and uniqueness of their two-face
fillings. The endpoint covariance has
$C_0=v I+z^4 U+O(s^6)$ with $v=1+O(s^2)$, scalar to the
required order. This follows by differentiating the spatial
log integral. Through ten total occurrences any nontrivial
cross term has cube or two-cube parity. An empty parity set
of at most five faces has private-edge elimination (five
mutually touching on distinct links would force opposite
neighbors to meet). Outside pairs on a cube also have a
private edge. A closed fundamental sphere contributes
$4\prod_i(s_i/4)$ at multilinear order by the same index
count. In particular the two-cube term is $w$ per marked
path, so $\mathcal H(C_0)=32w$ through degree eight.
Single-cube corrections stay on a cube and have zero contrast.

In $B_1=D_6 C_0^{-1}$ the inverse subtracts the product
$z^6(12I+J)U$ in the contrast. Hence both placements and
their feedback give $(64+64-64)z^6$ through spatial degree
six. Omitting one order would falsely predict a vanishing
leading determinant at $u=1/2$.

## 4. Degree eight, the central row and the vacuum

We need $B_2$ through spatial degree four. There are at most
six occurrences including both marks. Cube parity cannot
connect selected marks. With empty parity there are the two
end faces $f,g$ and at most one further face $q'$.
Consider first $Y=C_{PT}W C_{TP}$. Each observed face has
a private link. If absent from the other row, this link is
absent from the intermediate support and the normalized
derivative vanishes.

**First gap in the short argument.** Presence in both rows
alone does not force an odd split, as used implicitly in the
previous note, Section 4. The six occurrences allow two copies
of $f$ and one of $g$ in **each** row, or the exchange. No other
face then occurs. On a row the spatial product is generated
by functions of the two link-disjoint holonomies. The coefficient
in question is in the span of
$\chi_f^2\chi_g$ and $\chi_g$ after normalization. Indeed
the quadratic normalized tilt adds only a constant on $f$,
and differentiation with respect to the marked variable
preserves this span. By $1/2\otimes1/2=0\oplus1$ these vectors
have total twice-spin degree four or twelve. The characters
on $f$ are trivial or spin one on **all four** of its edges.
The four edges of $g$ are fundamental. Even when the loops
meet at a vertex, recoupling there cannot change the edge
labels. Degree eight has zero projection. This closes the
missing exclusion without altering any coefficient. As a
check on the logic, an even split cannot be rejected on the
basis of link parity alone, since degree two on one square
edge would have even parity too.

Each observed face must now split oddly. If the extra face
occurs twice in only one row it has a private link and
integrates away. There are two surviving types.

1. Only the two ends split. The odd boundary has eight
   distinct links, exhausting the degree. The leading vector
   is $\chi_f\chi_g$ times the other face's leading mean.
   This follows by projecting the leading tilted product on
   the eight links. Orthogonal projection is onto the **whole**
   invariant space. Even if the squares meet at a vertex, the
   unit product vector already lies there and no second copy
   is counted. The independent private paths give norm one.
   In a correction of total degree four one factor must still
   be leading because the row degrees here are odd. Contract
   the other with that product vector. Any unsplit extra face
   integrates away on a private link, and tilting just $f,g$
   gives exactly $v_f m_g$ and $v_g m_f$, with individual trace
   variances and means. Through quadratic order the variances
   equal $v$ and through cubic order the means equal the
   single-face means. An additional tilt would need a closed
   surface or a face without a private link. Consequently the
   disconnected part of $Y C_0^{-1}$ contributes
   $v m_f m_g$ through degree four. It cancels the entry of
   $-C_0m_Pm_P^T$ including the variance correction. The
   scalar term $-h C_0$ has zero contrast to this order.
   These are coefficient identities at each volume, before
   any estimate of a remainder.
2. All three split. The end faces are link-disjoint. The
   third face must cancel two different links to have
   perimeter at most eight. Hence it touches each end once.
   The eight remaining edges force fundamental labels with
   no budget for a doubled edge or a higher representation.
   At opposite attachment edges the two added squares stay
   apart. At adjacent edges an extra coincidence beyond the
   common corner would require the same outward step and
   thus a shared link between the ends. The boundary is a
   simple cycle. The disk calculation gives $z^2$ at each
   end and a net $z^4$ per selected two-link path.

For $V=C_{PQ}C_{QQ}C_{QP}$ each end needs at least two
occurrences. With an empty middle this reduces to $D_6$ and
has zero contrast to this order. With one middle occurrence
one end needs a three-face corner, impossible among $f,g,q'$.
With two middle occurrences the ends must be $f,q'$ and
$q',g$. This leaves one insertion of $f$ and one of $g$ in
the center. The product of the two six-loop means starts at
spatial degree four in the center alone. To compute the
remaining integral, fix the holonomy $H'$ of the middle
square. Each private side path supplies an independent Haar
variable $p$ after absorbing fixed links. Then
$$
 \frac{s}{2}\int\chi(p)\chi(p^{-1}H')\,dp=z\chi(H').
$$
This is the second moment of a unit quaternion. The middle
row therefore contributes $z^2\int\chi(H')^2\,dH'=z^2$,
giving a second $z^4$ with the two end factors. The finite
test uses the eight signed coordinate vectors only for
polynomials of degree at most two in each integrated quaternion.
It does not approximate the tilted measure by a finite group.

On the three symmetry lines the graph recurrence gives
$Y/C_0+V/C_0^2-D_6^2/C_0^3$ before the two stationary
corrections. At this order a nonscalar term in $C_0$ would
multiply a zero constant. The feedback subtracts
$\mathcal H((12I+J)^2)z^4$. The net quadratic-clock contrast
is $(128+128-128)z^4$. Dropping the central row would even
change the predicted sign at $u=1$.

Since the spatial order-two contrast vanishes at every
clock and $x=t^2/16+O(t^4)$, combining all three orders gives
$$
 H_{\le8}=w(32+64u+128u^2).
$$
This counts **joint** degree in $s,t$. Uncomputed degree-ten
terms can arise from $s^{10},s^8t^2,s^6t^4,s^4t^6$.
For the product the square of the drift must also be expanded.

## 5. A separate tail estimate

### Restricted norm by a graph contraction

Fix a spatial order $j'$ and keep only the at most $j'$ active
couplings of an individual monomial. On $|s_f|\le1/(8j')$,
$|t|\le1/4$, the spatial exponent has modulus at most $1/8$.
Its exponential minus the constant and linear parts costs
at most $e_*=(1/128)/(1-1/24)$. The mean linear term vanishes.
Thus $\|m\|,\|G-I\|\le(1/8+2e_*)/(1-e_*)<\delta=0.145$.
The free Bessel series give $|k|\ge |t|/5$ and each positive
degree-$i$ multiplier at most $(|t|/3)^i$ in modulus.
Hence $|b|\le12^{-4}$ and the complementary part of $F$
costs at most $625/(729\cdot16)<0.054$. These are Hilbert
operator bounds on the full sheet-even row, independent of
the number of freely evolving links.

The stationary iteration preserves the ball of radius $1/5$:
the numerator costs at most $\delta+(1+\delta)|b|/5$
and the denominator is at least $l=1-\delta|b|/5$.
The Lipschitz constant is at most
$|b|(1+\delta+\delta/5)/l<1$. Thus
$\|L-F\|\le(\delta+\delta/5+|b|\delta/5)/l<0.18$.
Without estimating a spectral projection, iterate
$$
 X\longmapsto (L_{\perp P}+L_{\perp\perp}X)
                 (L_{PP}+L_{P\perp}X)^{-1}.
$$
For $\|X\|\le y=0.4$ the inverse costs at most
$1/g$, $g=1-0.18(1+y)$. The image costs at most
$(0.18+0.234y)/g<y$. Subtract the two graph equations
with their respective right factors to obtain a Lipschitz
constant at most $(0.234+0.18y)/g<1$. Uniform iteration gives
analyticity and $\|B-I\|<0.26$. The small graph agrees near
zero with the physical continuation by uniqueness and the
unchanged square coordinates. Thus each positive spatial
coefficient costs at most $0.26(8j')^{j'}4^m$ at temporal
order $m$. No spatial volume factor enters this individual
estimate. We next pay for the number of nonzero coefficients.

### Rooted counts with parity

Fix the output square. The marked-component rule of the
curvature audit implies link connectivity of the two exterior
faces and the active faces. In brief, distinct link components
factor under the normalized iteration and free evolution.
Varying the component containing the input stays in it, also
under graph projection. An output square must have every
link covered by that component. This holds even if the output
itself carries no coupling.

Count multisets with $n=j'+2=2r'$ occurrences, including
the output and input before distinguishing the input. For
$n=6,8,10$ the following sum is an upper bound:
$$
 K_n=\sum_{h'=1}^{r'} 12^{h'-1}(h'-1)!
       \binom{r'-1}{h'-1}
 +(r'+3)\prod_{i=0}^{r'-4}13(6+i)
 +10\,\mathbf1_{n=10}.
$$
An empty product is one. For empty odd set grow $h'$ distinct
faces from the fixed output with at most twelve neighbors
per existing face, then distribute the pairs. For cube parity
fix the lower cube vertex by translation. Add the $r'-3$
extra pairs in connected order, allowing a face already present
or a neighbor. There are at most $6+r'-3$ choices for which
face to translate onto the fixed output. No rotation is needed
because the elementary cube has a single orientation as a set.
For box parity the marked face lies on the surface of two
adjacent cubes. It is an end in two ways or a side in eight.
The count works on a torus since a repeated translate can only
decrease the number. The possible input costs a further $n$.
At larger orders forget parity. At most $48^{h'-1}$ connected
sets of size $h'$ through the output follow by encoding an
ordered spanning tree by a contour word with two symbols and
twelve directions per tree edge. Distributing the occurrences
gives at most $49^{n-1}$ multisets.

Put
$$
 T_j=0.26(j+2)(8js)^j
 \begin{cases}K_{j+2}&j=4,6,8,\\49^{j+1}&j=12,\end{cases}
 \quad Q_*=2^{17}s,\quad R=8s,\quad A_*=28/251.
$$
Here $j$ indexes spatial order. The global row estimate
$A_* Q_*^j$ at that order, also on the temporal disk, is
the full-support input of the curvature audit. The factor $R$
in temporal tails uses $t\le2s$ and only even orders occur.

At spatial degree ten at the divided endpoint $t=0$ use the log of the row
integral. A coefficient of a single normalized face exponential
has supremum norm at most one through degree twelve. After
the linear term this follows recursively from
$1/i!+\sum_{k=1}^{\lfloor i/2\rfloor}1/(4(2k)!)<1$
using the half-trace second moment. The normalized partition
minus one starts at degree six with cube coefficients
$4/4^6=2^{-10}$. At degree twelve the log therefore costs
at most $1+\binom{12}6 2^{-21}<2$ per multiset. It is
additive across disjoint link components. Charge $12\cdot11$
choices of two ordered derivative marks, four for full traces
and four for the contrast. Equal-face logarithms do not enter.

The entire error in $H$ is bounded by the sum of these five
terms, with no asymptotic constant left unspecified:
$$
 \frac{4\sum_{j=4,6,8}T_jR^{10-j}}{1-R^2}
 +16\cdot12\cdot11\cdot2\cdot49^{11}s^{10}
 +\frac{4 A_* Q_*^{10}R^2}{1-R^2}
 +4T_{12}+\frac{4 A_*Q_*^{14}}{1-Q_*}
 <4\cdot10^{-10}w .
$$
The rational comparisons are made at $s=2^{-62}$ after
dividing by $w$. Every ratio is increasing. The possible
odd spatial orders below fourteen vanish. No term with
spatial degree two contributes.

## 6. Crossing and product

For the two comparisons below subtract the common
scalar and keep $\beta(uJ+U)$. The error in their difference,
divided by $\beta$, is at most
$$
 8\cdot10^{-30}
 +\frac{2}{\beta}
 \left(\frac{T_4R^2}{1-R^2}+T_6+T_8+
              \frac{A_* Q_*^{10}}{1-Q_*}\right)<10^{-18}
$$
for the comparisons used here ($r_0-A$ and $d-c$), where
the $J$ differences are at most eight. The order-four
endpoint term is the single cube. In particular
$$
 \left|(r_0-A)/\beta-(4+8u)\right|<10^{-18},\qquad
 \left|(d-c)/\beta-4(u-1)\right|<10^{-18}.
$$
Hence $d=c$ implies $|u-1|<10^{-18}$ independently of
the previously reported crossing enclosure. There is at
least one such crossing by continuity from $t=s/2$ to $2s$.
There is no uniqueness claim. Also
$|r_0-1|\le A_*Q_*^2/(1-Q_*)<10^{-27}$ by the full graph bound.
Squaring the drift costs at most $73\cdot10^{-18}$ in units
of $w$ since $4+8u\le36$. Therefore
$$
 \boxed{\left|(D-r_0(d-c)_+)/w-(16+64u^2)\right|
                         <5\cdot10^{-10}} .
$$
Here $32+64u+128u^2-(4+8u)^2=16+64u^2$. The result keeps all
three roots through the crossing and incurs no loss of a
small divisor. At a crossing $16+64u^2>80-10^{-14}$.
This proves the claimed margins with slack. Fixed-order
stabilization and the summable global bound pass the graph
to the limiting symbol. The ordered roots pass by convergence
of the real-rooted characteristic polynomials, without choosing
individual eigenvectors. The earlier limiting spectral measure
identifies the ordered rates with the physical band.

### What the checks cover

The independent program constructs periodic links from vertices,
roots at a corner crossing the coordinate seams and partitions
the full incident cube supports. At periods 6, 8 and 10 it finds
12, 8 and 16 six-edge fillings of sizes two, three and four.
The weighted sums are 32 for the boxes, 64 per disk placement
and 128 for the three-face paths. It also checks quaternion
second moments and the rational budgets. Six scalar Lean tests
address the quotient, feedback, disconnected cancellation and
three bounds. The initial absolute-value proof required an
explicit conversion between the negative fraction and the
negation of the quotient. The corrected proof uses linear
arithmetic for that conversion. No coefficient changed.

These checks do not formalize the infinite-dimensional argument.
The first uncomputed joint order remains ten. Its bounded
contribution cannot reverse the sign. This leaves the original
fixed-spacing threshold, effective mass, two-axis tests, band
separation and centered $15/16$ contraction unchanged. General
thin regions away from this seam remain outside the result.
There is no inference of binding, microscopic TECT emergence,
a continuum limit or a continuum Yang-Mills mass gap.
