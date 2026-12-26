# The Wilson product at the triple seam at fixed temporal coupling

## 1. Statement

We resolve the point left open in Section 6 of the
[shared momentum comparison](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fe06fee06c3e9b26cb2a57c5c3e4165f4e6e09f0/notes/shifted-cost.md).
Use four-dimensional Euclidean dynamical SU(2) Wilson links on periodic
spatial cubes of even side $N\ge6$, or the limiting thermodynamic symbol.
The triple seam is absent on odd physical grids. Keep the untruncated
gauge-invariant probability Haar row, without gauge fixing, with stationary
two-sided time reflected at zero. Keep spatial spacing $\ell>0$, step
duration $a>0$, time $na$, momentum $p/\ell$ and $\hbar=1$.

Write $M=\exp(s\sum_f\chi_f/4)$ with $\chi_f$ the full fundamental
plaquette trace. The product temporal kernel $A$ has probability density
proportional to $\exp(t U\cdot V)$ per link in unit quaternions.
Use the actual Perron eigenvalue $\Lambda$ of $K=MAM$. The stationary
map is $K(\Omega f)/(\Lambda\Omega)$ for the positive Haar-unit Perron
vector $\Omega$. Thus the centered rates are the rates off the Perron
line of $K/\Lambda$. For modified Bessel functions put
$$
 k=I_2(t)/I_1(t),\quad x=k^2,\quad j=I_3(t)/I_1(t),\quad b=x^2,\quad
 r(p)=e^{-aE(p)}/b
$$
with $E$ the least centered energy. Define $T=r(\pi,\pi,\pi)$,
$A_+=r(\pi,0,0)$ when the symmetric pair wins, and
$D=r(\pi,\pi,0)$ when a first or second normal wins. We use these
letters also for those fixed lines before taking maxima. Write
$$
 \mathcal P=r(\pi,\pi,\pi)r(\pi,0,0)-r(\pi,\pi,0)^2.
$$

For each fixed $0<t\le13/10$, uniformly in the stated volumes,
$$
 \boxed{\mathcal P=s^4 C(t)+R,\qquad C(t)>0.023,\qquad
 |R|<2\cdot10^{-7}s^4,\qquad 0<s\le2^{-62},\quad 2s<t.}       \tag{1}
$$
In fact $R=O(s^6)$ with an explicit bound below. For the undivided
physical product of rates $e^{-aE}$ the coefficient is $b^2 C(t)$.
For the energy difference
$2E(\pi,\pi,0)-E(\pi,\pi,\pi)-E(\pi,0,0)$ it is $C(t)/a$.
Only the last expression uses the logarithm. We also determine the
sign at the point when $t\le2s$, where the fixed-line expansion need
not describe the winning double seam.

### A finite formula for the coefficient

Use $d(z)=z/(1-z)$, $e(z)=z/(1-z)^2$ and put
$$
 A_2=\frac{d(x)+3d(xj)-4d(b)}{16},\qquad
 B_2=\frac{e(x)+3e(xj)-4e(b)}{16}.
$$
For three distinct faces $f,g,q$ let $S$ be a subset of
$\{fg,fq,gq\}$ specifying pairwise shared links. At this stage
each such link is different. For $m=|S|$ sum over subsets $L\subseteq S$
of links in the singlet. Give each subset mass
$$
 p_S(L)=
 \begin{cases}
 (1/4)^{|L|}(3/4)^{m-|L|},&m\le2,\\
 (6,3,0,1)_{|L|}/16,&m=3
 \end{cases}
$$
where the four entries start at index zero. For an edge label $i$ use
$z_i=b$ if $i\notin S$, $z_i=x$ if $i\in L$ and $z_i=xj$ otherwise.
Define
$$
 F(S)=\frac1{16}\sum_{L\subseteq S}p_S(L)
 d(x^{4-m}j^{m-|L|})
 (1+d(z_{fg})+d(z_{fq}))(1+d(z_{fg})+d(z_{gq})).
$$
Write subscripts in order $fg,fq,gq$ as binary digits. Put
$$
 H=F_{011}-F_{010}-F_{001}+F_{000},\qquad
 V=F_{111}-F_{110}-F_{101}+F_{100}.
$$
With the two clock factors
$$
 P_o=\frac{(1+x)^4(1+8x+x^2)}{(1-x^2)^3},\qquad
 P_a=\frac{1+8x+26x^2+36x^3+26x^4+8x^5+x^6}{(1-x^2)^3},
$$
our result is
$$
 \boxed{C(t)=\frac{P_o+P_a}{64}+24H+8V+16 A_2^2-32 A_2 B_2.}       \tag{2}
$$
All inputs vary with the original temporal coupling. In particular
no small-$t$ truncation is used in (2).

## 2. Elimination before ordering the lines

We use the free spectrum and homogeneous graph of the
[momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fe06fee06c3e9b26cb2a57c5c3e4165f4e6e09f0/notes/momentum-audit.md),
the full band interpretation and the row estimates of the
[mixed audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fe06fee06c3e9b26cb2a57c5c3e4165f4e6e09f0/notes/mixed-audit.md).
At fixed volume and $t>0$, use the similar one-sided operator
$\exp(sU)A/b$, $U=\sum_f\chi_f/2$. Let $P$ be projection on all
orthonormal square traces and $Q=1-P$ in the sheet-even space,
including the vacuum in $Q$. The free eigenvalue on $P$ is one.
All nonconstant complementary multipliers are at most $x$, while
the vacuum multiplier is $1/b$. We retain all momenta in paths
before evaluating on the specified lines. The exact Schur equation
for the raw eigenvalue $z$ near one is
$$
 z v=(I+P W P+P W D_z W P+P W D_z W D_z W P+\cdots)v,\qquad
 W=\exp(sU)-I,\quad D_z=Q(A/b)(z-A/b)^{-1}Q ,
$$
with the inverse on $Q$. Indeed solving the complementary equation
by geometric expansion separates successive nonempty exponential
blocks. At $z=1$ a cut between blocks contributes $d(r'/b)$
at free multiplier $r'$ outside $P$, zero in $P$. Its derivative
contributes $-e(r'/b)$ outside $P$. These identities are used
only for coefficients at finite volume.

A free link flip commutes with the resolvents and projections.
Every term through order four has its two marked faces plus the
insertions. The faces of odd multiplicity form a closed binary set.
By the small-cut classification in the mixed audit this set is
empty or one elementary cube. Odd orders through five vanish.
Denote the quadratic and quartic Schur terms by $S_2(z)$ and
$S_4(z)$. Symmetry gives the following scalar lines, even for a
directed matrix. In face-center phases an off-diagonal entry
vanishes if either of its two normals is at angle $\pi$ by reflection
and the half offset. Exchange of equal angles preserves the matrix.
Thus at the triple seam all three entries on the diagonal coincide,
at the double seam the first two coincide and the third is separate,
and at the axial seam the pair has symmetric and antisymmetric lines
beside the isolated first normal. This uses the actual grid
characters with two factors $N^{-3/2}$ canceling the origin sum.

Use $J$ for the link-neighbor matrix and $J_\perp$ for just its
perpendicular steps. The diagonal of $J$ is $2\sum_{l\ne i}\cos p_l$
and the off-diagonal is $4\cos(p_i/2)\cos(p_j/2)$.
For a line value $Y$ use $\mathcal H(Y)=Y_T+Y_{A_+}-2Y_D$.

| Line | $J$ | $J_\perp$ | opposite cube steps |
|---|---:|---:|---:|
| triple | -4 | 0 | -2 |
| axial isolated | 4 | 0 | -2 |
| axial symmetric pair | 4 | 4 | 2 |
| axial antisymmetric pair | -4 | -4 | 2 |
| double first or second | 0 | 0 | -2 |
| double third | -4 | 0 | 2 |

On the nonzero characters,
$$
 S_2(1)=uI+A_2 J,\qquad S_2'(1)=vI-B_2 J .
$$
For different exterior faces the ordering with two equal faces
on each side of the cut meets only in the vacuum. The other
ordering has ratio $b$ on disjoint links, replaced on neighbors by
$x,xj$ with weights $1/4,3/4$. The two insertions cost $1/4$.
Taking the neighbor excess gives exactly $A_2,-B_2$.
Any uniform off-diagonal background is a scalar after removing
the all-ones matrix, which vanishes at these characters.
The scalars $u,v$ can depend on volume. In particular one must
not differentiate the disjoint cancellation as if it held for all $z$.

Each raw line has fourth coefficient $S_4(1)+S_2'(1)S_2(1)$
by substitution. Hence the motion of the spectral parameter
contributes $-32 A_2 B_2$ to $\mathcal H$. The quadratic
contrast is zero. The product of the quadratic shifts contributes
$(u-4A_2)(u+4A_2)-u^2=-16 A_2^2$. The raw product difference
is divided by $\Lambda^2$ with $\Lambda(0)=1$. Its terms below
degree four vanish, so this last division preserves the coefficient.
The axial symmetric-minus-isolated difference also starts at
degree four. For that difference the spectral feedback cancels.
Thus no scalar of unknown size is estimated uniformly before cancellation.

## 3. Six distinct faces and repeated faces

For six distinct faces we use the exact calculation in Section 3
of the [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fe06fee06c3e9b26cb2a57c5c3e4165f4e6e09f0/notes/curvature-audit.md).
Here it also follows directly by cutting the four remaining faces
into ordered nonempty blocks. After any proper nonempty group
of insertions the boundary has six or eight fundamental links.
On any already doubled link only its singlet can finish, since
no subsequent face touches it. Each cut therefore gives $d(x)$
or $d(x^2)$. The uncut Haar integral including the four insertion
halves is $1/256$ by elementary sphere integration. The orderings
inside a block cancel its factorial. The finite sum over ordered
partitions gives $P_o/256$ per opposite neighbor and $P_a/256$
per perpendicular neighbor. Thus the contribution to both
$\mathcal H$ and the axial split is $(P_o+P_a)/64$.

We now give the repeated-face calculation. All equal exterior
faces contribute a scalar for the homogeneous cubic lattice.
For distinct marks $f,g$ and just those two distinct faces,
the extra pair is on $f$ or $g$. The result depends only on
whether they share a link. Indeed private links are independent
free paths and can be reversed, permuted or integrated along
either staple. Thus this contributes only a scalar, an all-ones
matrix and a multiple of $J$, invisible to both contrasts.
It remains to insert $f,g,q,q$ with $q$ distinct from both marks.

For clarity, invariance under relabeling here can be tested using
the full product free kernel. On sheet-even gauge invariants the
intermediate square projection agrees with projection onto the
whole link-harmonic eigenspace of total fundamental degree four
with four occupied fundamental edges. Indeed the invariant part of
that space consists precisely of the square traces. Free spectral
multipliers and the cut with these labels removed depend only on
the link representations on the supports reached. This permits
using link relabelings in individual integrals without identifying
the full gauge groups of two graphs.

### Outside cuts and the empty middle cut

Use the twelve different words of the multiset $f,g,q,q$,
read from the input $f$ toward the output $g$. Each word costs
$1/16$ times the reciprocal factorials of its exponential blocks.
Let the first and last pair include the corresponding exterior mark.
For two distinct faces $i$ define $u_i=d(b)$ off a shared link
and $u_i=(d(x)+3d(xj))/4$ on one. For a doubled face use
$u_{ff}=u_{gg}=d(1/b)$. Denote the two values by $u_L,u_R$.

Without a cut between the second and third insertions the word
contributes
$$
 \frac1{16}\left(\frac1{24}+\frac{u_L+u_R}{6}
                             +\frac{u_Lu_R}{2}\right)             \tag{3}
$$
except for the word $gqqf$ where the two outside pairs are both
$fg$. In that word the joint outside factor is the average of the
square of the cut multiplier. It depends only on $fg$ because
the two $q$ traces integrate to one over a private link.
It has zero mixed difference in the other two incidences.

Here is a contraction proof of (3). A face among three has a
private link. For a shared pair its two-link-channel projections
are the mean in the common link and the remainder. The first has
squared norm $1/4$ by fundamental orthogonality and the second
$3/4$. Multiplying by the repeated end trace and integrating one
of its private links gives respectively $1/4$ and $3/4$ times
the other trace. This follows also from
$\int\chi(BU)\chi(CU)\,dU=\chi(BC^{-1})/2$ after orienting the
two occurrences in the same direction. For the mean channel
first integrate the shared link using the same formula, and
then the private link. All other link factors cancel in inverse
pairs. The disjoint version gives one. For a doubled outside
pair the spin-one remainder has zero private-link integral.
When both outside pairs differ and share a face, the two
noncommon faces are the ones to integrate. When a doubled
pair is present it can be integrated first. This proves the
factorization even when two private paths meet at a vertex.

Hold the incidence $fg$ fixed and take the mixed finite difference
in $fq,gq$ (both present minus each singly present plus neither).
In (3) only $qfgq,qgfq$ can survive. Their two products give
$2(4A_2)^2/32=A_2^2$.

### The middle cut

In eight words exactly one face has odd multiplicity on the left
including the input. The same face is odd on the right. On each
side the other, doubled face is absent from the opposite side.
Project onto the trivial channel of its private links, since that
projection commutes with the cut and the other side is independent
of them. The contraction just proved leaves only the common
square trace. The middle cut kills this vector. This also handles
an outside vacuum channel without dropping it in advance.

In the four remaining words the halves each contain all three
faces. The possible first pairs are $fg,fq$ and the possible
last pairs are $fg,gq$, independently. First suppose all shared
links are distinct. Decompose $\chi_f\chi_g\chi_q$ by singlet
or spin one on each shared link. The projections on distinct
links commute. A cut on the first or last pair gives exactly
$d(z_i)$ in this decomposition because the third face does not
touch that pair's common link. A missing outside cut costs $1/2$
for the two insertions in its block. The middle has $12-2m$
private fundamental edges and $m-|L|$ spin-one edges, giving the
ratio $x^{4-m}j^{m-|L|}$. Summing the four choices gives exactly
$F(S)$ above. No intermediate state is truncated in this procedure.

To check the masses, the full product has norm one by integrating
one private link per face. Projecting onto one specified singlet
costs $1/4$ in squared norm by the merged trace identity, with the
third squared trace integrated out. Projecting onto two specified
singlets in a chain gives $1/16$ by two successive mergers and
unit norm of the resulting trace. Each merger integrates a
shared link using the trace identity and leaves a factor $1/2$
before squaring. A private link appearing just once in the
resulting word gives unit norm, even if a vertex is revisited. At a cube corner the same two
mergers give a trace with the third shared link traversed twice
in immediate opposite directions at the corner. It cancels.
Equivalently the remaining edge at that vertex must carry the
trivial representation. The remaining six-link trace has norm
one. Thus the triple singlet has mass $1/16$, exactly two have
mass zero, each specified single has mass $3/16$, and none has
mass $6/16$. Independent Bernoulli masses would give the wrong
answer at this corner.

### Summation over the third face

For each fixed $fg$ incidence the value for three distinct faces
on distinct shared links depends only on the other two incidence
bits, by the contractions above. Expand that value as a constant,
two linear terms and the mixed difference times their product.
Summing the first three terms over $q\ne f,g$ depends only on
$fg$, since every face has twelve neighbors. Both contrasts kill
the resulting matrix. When all three share **one** link, assign
the corner value temporarily. The correction also depends only
on $fg$ being neighbors. Indeed there are two other faces on
that link, and every such three-face calculation has the same
three independent private staples and one common link, up to
inversion of whole traces. It contributes a multiple of $J$.

Consequently the mixed difference for disjoint ends is
$A_2^2+H$, and for neighboring ends with three distinct shared
links it is $A_2^2+V$. The number of two-step paths is $J^2$
apart from the scalar returns. Neighboring ends always have
the two common neighbors on the same link. Only perpendicular
ends have further common neighbors, exactly two at the two
ends of the link, making cube corners. In fact the two different
attachment links on the third face must meet at a common endpoint
of the original link and go in the two outward directions.
For example take the shared link along axis three with the
faces extending in directions $u,v$ perpendicular to that axis.
The remaining parallel-to-three edges have transverse positions
$u,v$, at Manhattan distance two. They cannot be opposite edges
of a unit square. Two outward edges in parallel directions could
only occur for $v=-u$, where the segments extend into different
unit intervals. An outward edge and a parallel-to-three edge
cannot meet without the original link. Coplanar ends have no such turn.
These counts are unchanged for $N\ge6$. Thus modulo terms
annihilated in both comparisons the repeated-face part is
$$
 (A_2^2+H)J^2+2(V-H)J_\perp .
$$
Here $\mathcal H(J^2)=32$, $\mathcal H(J_\perp)=4$. The axial
split sees zero and four respectively. This gives (2) after
both corrections in Section 2, and gives the axial split
$$
 [s^4] (A_+-A_{\rm isolated})=(P_o+P_a)/64+8(V-H).             \tag{4}
$$

## 4. Uniform sign and physical remainder

By the Bessel bounds $0<j\le x<1/9$. Every $F$ is nonnegative.
For $m=0,1,2$ a useful upper bound is
$$
 U_m=\frac{25}{256}\frac{(1/9)^{4-m}(1/3)^m}{1-(1/9)^{4-m}} .
$$
Indeed each parenthesis is at most $5/4$ and the expectation
of $j^{m-|L|}$ is $((1+3j)/4)^m$. Thus $H\ge-2U_1$,
$H\le U_2+U_0$ and $V\ge-2U_2$. Both $P_o,P_a$ are at least
one. Also $0<A_2\le (d(1/9)+3d(1/81))/16=:a_*$ and
$B_2\le(e(1/9)+3e(1/81))/16=:b_*$. This proves
$$
 C(t)\ge1/32-48U_1-16U_2-32a_* b_*>0.023,\qquad
 [s^4] (A_+-A_{\rm isolated})\ge1/32-8(3U_2+U_0)>0.027 .
$$
In the formal endpoint $t\downarrow0$, (2) tends to $1/32$.
This checks the coefficient after taking $s\to0$ first. In more detail, $H=O(x^2)$,
$V=x/256+O(x^2)$ by the triple singlet, and the quadratic
products are $O(x^2)$. The cube contribution is
$(2+20x)/64+O(x^2)$, so $C=1/32+11x/32+O(x^2)$.
The scale here is the divided rate. At $t=0$ the physical
centered operator itself vanishes.

To control remainders return to the homogeneous analytic physical
graph. Its line eigenvalues agree with the normalized Schur roots
by equivariance and uniqueness at fixed volume. Each fixed line
is one dimensional after the stated symmetries, or a scalar on
a repeated block. Thus similarity causes no unknown fourth-order
commutator on these values. The mixed audit bounds their positive
degree-$n$ coefficients by $K_0 2^{17n}$ with $K_0=28/251$.
For $Q_*=2^{17}s\le2^{-45}$, orders one, three and five vanish.
The axial difference tail costs at most $2K_0 Q_*^6/(1-Q_*)$.
For the product difference the tail costs at most
$$
 2Q_*^6\left(\frac{2K_0+5K_0^2}{1-Q_*}
       +\frac{K_0^2 Q_*}{(1-Q_*)^2}\right)<2\cdot10^{-7}s^4
$$
by convolution, since $Q_*^6/s^4\le2^{-22}$. Both estimates
are uniform in volume. Fixed-line convergence along even grids
passes them to the limiting dispersion. The symmetric pair
therefore beats the isolated axial line. For $t>2s$ the
[seam audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fe06fee06c3e9b26cb2a57c5c3e4165f4e6e09f0/notes/seam-audit.md)
Section 2 gives the winning double line and excludes the axial
antisymmetric line by the quadratic split and the $10^{-9}\alpha$
error on each line. This proves (1). Finally the exact log is
$\log(1+\mathcal P/D^2)$ and $D(0)=1$, giving the stated
energy coefficient in the original units.

### Check when the two couplings shrink together

At the point itself the sign extends to all $0<t\le 2s$.
Use $\alpha=s^2 A_2$, $\beta=(s/4)^4$, $w=\beta^2$ and
$h=\alpha/(\alpha+\beta(1-5s^2/12+5s^4/48)+8w)$.
For $h\le1/4$ use the shared momentum comparison. Otherwise
$0.32\beta<\alpha<22\beta$ by the previous bounds
$t^2s^2/600\le\alpha\le t^2s^2/48$. On each line, the
common scalar plus $\alpha J$ and the cube terms with weight
$\beta$ approximate the rate within $10^{-8}\beta$ by the
mixed audit error $2\cdot10^{-11}(\alpha+w)$, the radial
correction $\beta(5s^2/12+5s^4/48)$ and $90w$.
The same errors hold for maxima. Removing the common scalar,
the three approximate winners are
$$
 -4\alpha-2\beta,\quad 4\alpha+6\beta,\quad
 \max(-2\beta,-4\alpha+2\beta).
$$
Their linear contrast is $8\min(\alpha,\beta)>2.56\beta$.
For the actual winners the common double rate is at least
$127/128$ and each difference from it costs at most $200\beta$.
Multiplying the linear contrast by the double rate and adding
the product of those two differences gives $\mathcal P>2\beta$.
Together the cases establish strict saving at the triple seam
throughout the original box. This does not extend the fixed-$t$
coefficient formula across a switch in the double line.

## 5. Reproduction boundary

The companion program counts words and cube time partitions,
checks corner projections by exact quadrature, enumerates local
two-step paths, and tests the rational margins. The six Lean
identities concern algebra only. This is an internal derivation
with shared analytic inputs. External review remains open. The
result leaves the full comparison away from the triple seam
unresolved outside the earlier subrange. No microscopic TECT
derivation or continuum Yang-Mills conclusion is inferred.
