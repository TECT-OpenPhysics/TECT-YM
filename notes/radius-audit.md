# An adversarial check of the Wilson triple-seam radius

## 1. Decision and independence

The [radius statement](https://github.com/TECT-OpenPhysics/TECT-YM/blob/f5b4e75a2b32aa1e95da5ecfd5712d5899033d45/notes/triple-radius.md) survives this internal
audit. We recover the fourth-order matrix by a different spectral
equation. We do not use the global reference sign, the weighted
mixed-derivative error, the sign of the two-step term, or a gap
between any two of the three rates. The resulting stronger constant
is exploratory. The target was known.

Use the same four-dimensional Euclidean dynamical SU(2) Wilson
transfer, gauge-invariant product probability Haar row, no gauge
fixing, all spins, periodic spatial side $N\ge5$ and stationary
two-sided time with reflection at zero. Keep the spatial spacing
$\ell$, time step $a$, momentum $p/\ell$, time $na$ and $\hbar=1$.
For full fundamental traces let $U=\sum_f\chi_f/2$, $M=e^{sU/2}$,
$K=M A_t M$. The product temporal kernel is proportional per
quaternion link to $\exp(t X\cdot Y)$ and normalized to probability.
For the positive Haar-unit Perron function $\Omega$ and actual
eigenvalue $\Lambda$, use the transition $K(\Omega f)/(\Lambda\Omega)$
in density $\Omega^2$. Centering excludes precisely the Perron line.

Put $k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$, $\kappa=k^4$,
$d(z)=z/(1-z)$, $e(z)=z/(1-z)^2$ and
$$
 A_2=(d(v)+3d(vj)-4d(v^2))/16,\quad
 B_2=(e(v)+3e(vj)-4e(v^2))/16,\quad
 \alpha=s^2 A_2,\quad \beta=s^4/256,
$$
$$
 L=\alpha+\beta(1-5s^2/12+5s^4/48)+8\beta^2,\qquad h=\alpha/L.
$$
For $p=(x,y,z)$ on principal representatives use
$c_i=\cos(p_i/2)$, $X_i=1-c_i^2$, $T=\sum_i X_i$,
$D_X=\operatorname{diag}(X_i)$. Subscripts retain just the
specified components of momentum. For example $c_3=1$ at $xy$.
Set $[f]=f_{xyz}+f_x-f_{xy}-f_{xz}$. For the least centered
energy set $r=e^{-aE}/\kappa$ and $D=[\log r]=-a[E]$.

**Result.** On physical grids and for the thermodynamic symbol,
for every choice of common axis,
$$
 0<s\le2^{-62},\quad 0<t\le13/10,\quad h>1/4,\quad
 R=\sum_i c_i^2\le1/16\ \text{at the full argument}
 \quad\Longrightarrow\quad
 \boxed{D>\beta/2.}                                             \tag{1}
$$
The target was $D>\beta/10$. In physical units the new lower bound
for $(E_{xz}-E_x)-(E_{xyz}-E_{xy})$ is $s^4/(512a)$.
Neither increment is assumed positive.

We share the free representation theory, stationary construction,
band identification and thermodynamic limit in the
[momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/f5b4e75a2b32aa1e95da5ecfd5712d5899033d45/notes/momentum-audit.md) and the analytic estimates
in Section 1 of the [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/f5b4e75a2b32aa1e95da5ecfd5712d5899033d45/notes/curvature-audit.md).
In particular $0<j\le v<1/9$, $\alpha\ge t^2s^2/600$.
On the full centered row the three divided rates at each momentum
are in $[127/128,129/128]$, all remaining ones at most $73/128$.
The selected rate is the maximum, including at coincidences.
These inputs and the original centered contraction are not new
claims of this check.

## 2. Which matrix can be expanded?

Let $P$ be the full projection onto the orthonormal square traces
and $Q=I-P$ in the even sheet sector, including the vacuum in $Q$.
Use $B=A_t/\kappa$. On the range of $P$ the free eigenvalue is one.
The stationary derivative in creator coordinates, divided by
$\kappa$, has a unique invariant upper graph normalized by $P$.
Call its three by three matrix at a character $G$. We use the
principal matrix logarithm.

At finite volume the raw transfer is $MKM^{-1}/\kappa=e^{sU}B$.
For a raw upper vector $u$ subtract $u_*\langle 1,u\rangle$,
where $u_*$ is its right vacuum normalized to constant coefficient
one. This is the derivative of normalization, up to the common
vacuum factor. The normalized derivative acts with exactly the
raw eigenvalue divided by $\Lambda$. Inverting the creator
derivative preserves the square coefficient of this subtraction.
Indeed any product of two nonempty disjoint supports filling one
square would require an invariant component on a proper forest,
zero by integrating at a leaf. At each of our four characters the
translation average of $u$ vanishes, since the common momentum
component is nonzero. Thus the new square coordinate is exactly
$Pu$. The upper graphs agree in these coordinates after the Perron
division. Similarity alone would not suffice for this conclusion.
No such identity is required here at the zero character.

The projected graph uses square coordinates with identity
compression, not an individually normalized eigenbasis. Work at
fixed $N,t$ for coefficient extraction. To avoid differentiating
eigenvectors at degeneracies, use the odd interaction of the
[point audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/f5b4e75a2b32aa1e95da5ecfd5712d5899033d45/notes/triple-audit.md) before selecting any line.
For $e^{sU}Bu=e^y u$, put $w=(e^y+B)u/2$,
$V=2\tanh(sU/2)$ and
$$
 H_y(z)=\frac{e^y+z}{2(e^y-z)},\qquad C_y=Q H_y(B)Q .
$$
Inverses are taken only on the complement. Then
$Vw=(e^y-B)u$, $Qw=C_yVw$ and
$$
 2\tanh(y/2)Pw=P V(I-C_yV)^{-1}Pw .
$$
Importantly, $Pw=(1+e^y)Pu/2$ is scalar on each vector.
Cancel this factor **before** lifting the equation to the graph.
For real $s$ near zero the symmetric transfer supplies a spanning
family of projected eigenvectors. Each power of $y$ on the right
therefore acts by right multiplication by the raw log matrix.
This is a matrix identity also when a spanning family is nonunique.

Write $C=C_0$, $S=PUCUP$, $S'=PUC'_0UP$.
Each term with two marks must have even use of every link by
independent sign flips. The odd face set through seven occurrences
is empty or a unit cube. Indeed dual marked edges have zero
binary circulation, with a nontrivial period costing at least
$N^2$ marks. Otherwise they are a cut. Each nonconstant parallel
slice costs at least four in-slice edges, so in each direction
at most one slice is nonconstant. The constant slices share one
color by intersection. The opposite color fits on one vertex.
This test also applies to inserted square projections, which commute
with link flips. With no exterior marks it gives the same parity
for the vacuum by its simple contour projection. Thus degrees one,
three and five vanish. Since $y=O(s^2)$ the cubic in the left
side first matters at degree six. Writing $Y=\log G+(\log\Lambda)I$
gives
$$
 Y=s^2S+s^4\bigl(P[UCUCUCU-(U^3CU+UCU^3)/12]P+S'S\bigr)
     +O_{N,t}(s^6).                                            \tag{2}
$$
Here $H_0(z)=1/2+d(z)$ and $\partial_y H_y(z)|_0=-e(z)$.
There is no additional $-S^2/2$ in this log equation.

## 3. Reconstructing the nonconstant spatial terms

Use the link and cube incidence matrices with unsigned entries.
A face of normal $i$ has center displaced by
$\sum_{l\ne i}e_l/2$. A link in direction $j\ne i$ gives a
Fourier entry $2c_l$ for the third direction $l$, and a cube
gives $2c_i$. Taking Gram products and subtracting the self
counts four and two yields
$$
 J=4(cc^t+2D_X-TI),\qquad J_\perp=4(cc^t-I+D_X),\qquad
 O=2I-4D_X,\qquad J_{\rm cube}=O+J_\perp .
$$
Here $J_\perp$ is the perpendicular part of $J$.
The two $N^{-3/2}$ factors cancel the origin count. Using doubled
displacements modulo $2N$ makes shortest ties identical on
physical characters. Shifting an angle by $2\pi$ conjugates all
matrices by the same signs, up to an irrelevant common sign of
the basis. No absolute value is taken on an individual path.

For distinct marks the two quadratic orderings give the vacuum
and the product of the two traces. Off shared links the multipliers
are $1/\kappa,\kappa$ and $H_0$ cancels between them. On a shared
link the latter channel splits as $v,vj$ with weights $1/4,3/4$.
The insertion factor is $1/4$. The derivative need not cancel
on disjoint ends. A uniform background over distinct ends is
a scalar on nonzero characters because the all-ones matrix
vanishes there. Consequently $S=u_0 I+A_2J$,
$S'=u_1 I-B_2J$ with common scalars. The feedback in (2) supplies
$-A_2 B_2 J^2$ modulo $I,J$.

For six distinct faces orient the cube consistently. Haar
contraction gives $2^{8-12-4}=1/256$ including four half traces.
Cutting an ordering after one, two and three insertions yields
multipliers $v$ or $v^2$ from six or eight remaining edges. If
the corresponding $H_0$ values are $l,m_0,r_0$, the two cubic
vertices give total weight $lm_0r_0-(l+r_0)/12$. Summing over
the orders gives the two polynomials divided by $(1-v^2)^3$,
$$
 P_o=\frac{(1+v)^4(1+8v+v^2)}{(1-v^2)^3},\qquad
 P_a=\frac{1+8v+26v^2+36v^3+26v^4+8v^5+v^6}{(1-v^2)^3}.
$$
The companion check builds the actual face boundaries on a torus
and tests the polynomial identities at seven distinct rational
arguments after clearing denominators of degree at most six in
the resulting numerators.

For repeated faces the critical test is whether an omitted term
can vanish on the three special lines but survive away from them.
Equal ends give a scalar. For just two distinct faces, relabeling
private staples or reversing traces shows dependence only on
whether the ends share a link. The free multiplier depends on link
labels and on the invariant row the removed four fundamental
edges are exactly a square. Thus the removal respects these
relabelings. For three different faces use the incidence bits
$fg,fl,gl$ of the marks $f,g$ and third face $l$. At fixed $fg$
the constant and the two linear terms in $fl,gl$ sum to functions
of $fg$ alone, because both degrees are twelve. The two possible
third faces sharing the very same link also give only an incidence
correction by relabeling their private staples.

For distinct shared links, use the private-link contractions of
Section 4 of the point audit. The cubic terms have one cut and
depend on at most one of the last two bits after private integration.
Eight of the twelve linear words have just one odd face at the
middle cut. Integrating out private links of the other doubled
face leaves that square, which $C$ kills. The other four words
choose the left pair from $fg,fl$ and the right from $fg,gl$.
Project the product of three traces jointly. Each specified
singlet has weight $1/4$ and any two have weight $1/16$ by two
trace mergers. In the triangle the third is forced by the common
vertex. Hence the weights per subset of sizes zero through three
are $(6,3,0,1)/16$ there. On a forest the labels are independent.

For incidence set $S_0$ and singlet subset $L_0$ use $z_i=v$
on $L_0$, $vj$ on the other shared links and $v^2$ elsewhere.
Put $r_0=v^{4-|S_0|}j^{|S_0|-|L_0|}$ and define
$$
 F_{S_0}=\frac1{16}\mathbb E\left[
 d(r_0)(H_0(z_{fg})+H_0(z_{fl}))(H_0(z_{fg})+H_0(z_{gl}))\right].
$$
The actual middle cut uses $H_0(r_0)$ instead. In its extra half
the mixed difference sees only the product for $fl,gl$.
Pairwise independence gives $(4A_2)^2/32=A_2^2/2$.
Write $H=F_{011}-F_{010}-F_{001}+F_{000}$,
$V_c=F_{111}-F_{110}-F_{101}+F_{100}$.
There are $J^2$ ordered two-step paths, including twelve scalar
returns. Neighboring ends have two same-link intermediates.
The other common neighbors must attach at one endpoint of the
shared link by perpendicular edges. They exist only for perpendicular
ends and there are two. The other parallel-to-link edges of the
two marks lie at transverse distance two. No short periodic
identification changes these counts for $N\ge6$.

Thus, before projecting onto any special line, the log is
$$
 \log G=gI+bJ+\beta(P_oO+P J_\perp+m J^2)+E_6,\qquad
 P=P_a+512(V_c-H),\quad m=256(H+A_2^2/2-A_2 B_2).              \tag{3}
$$
Here and below $P$ in a scalar coefficient denotes the corrected
perpendicular clock, not the earlier projection. The common $g,b$
are real polynomials through degree four. This independently gives
the matrix in the target, including the square coefficient.
The factors multiplying $J$ cannot be dropped from a top comparison.

## 4. Two errors and a gap-free eigenvalue check

On all free square coordinates the curvature audit gives
$\|G-I\|_\infty\le28/251$ on $|s|\le2^{-17}$ for real admissible
$t$ and on the auxiliary even disk $|t|\le1/4$. Its log therefore
costs at most $28/223$. Character compression cannot increase
this absolute row norm. Cauchy with $u=2^{17}s\le2^{-45}$ gives
$$
 \|E_6\|_\infty\le(28/223)u^6/(1-u)<8\cdot10^{-6}\beta .
$$
Only the normalized graph is estimated here.

For an independent way to handle small and intermediate $h$, take
the fourth log coefficient at the divided analytic endpoint $t=0$.
By Section 6 of the momentum audit the graph there is the full
trace covariance from one spatial row. Its degree two is scalar
and its degree four off the diagonal is $(O+J_\perp)/256$ by
the cube integral. Taking the log changes only the scalar at
this order. The endpoint is not a physical rate at $t=0$.
Evenness and the maximum principle in the temporal disk give
$$
 \log G=g_0I+\alpha J+\beta(O+J_\perp)+E_t+E_6,\qquad
 \|E_t\|_\infty\le32(28/223)2^{68} t^2s^4<4\cdot10^{-14}\alpha .
                                                               \tag{4}
$$
Indeed subtract the value at the center and divide by $t^2$.
On the boundary use two Cauchy bounds on the fourth coefficient.
For $t\ge1/4$ the same two real bounds suffice. The last step
uses $\alpha\ge t^2s^2/600$. This avoids the aggregate estimate
of the original proof.

For a Hermitian core $A$ plus a possibly directed three by three
error $E$ with real final eigenvalues, put the sum in unitary
Schur form $D_0+N_0$ with real diagonal and strictly upper remainder.
The upper part of the skew difference is $N_0$, hence
$\|N_0\|_F\le2\|E\|_F$. In that basis $A$ differs from $D_0$ by
at most $3\|E\|_F$ in operator norm. The variational principle gives
$$
 |\lambda_{\max}(A)-\max\operatorname{spec}(A+E)|
 \le3\sqrt3\|E\|_\infty .                                    \tag{5}
$$
This uses reality from the original physical similarity. No internal
separation or eigenvector conditioning is involved. For the
four-term bracket the total multiplier can be rounded up to 21.

## 5. Direct local secular bounds

Put $f_q=\lambda_{\max}(cc^t+qD_X)$ and write the three full
cosines as $u,v_1,v_2\ge0$. We prove directly
$$
 [f_q]\ge
 \begin{cases}
  1/10 & 0.49\le q\le1.7,\\
  0.34(2-q) & 1.7\le q\le2 .
 \end{cases}                                                   \tag{6}
$$
At the full point $f_q\ge q$ by a missing cosine or by the
rank-one secular sum at $q$, which equals $3/q$ if none vanish.
At the axis the last two coordinates give at least two.

For a plane let $w=(u,v_i)^t$. The top block is
$qI+ww^t-q\operatorname{diag}(w_j^2)$, the last diagonal is
one and the off-block column is $w$. By Cauchy-Schwarz the top
block is bounded above by $(q+(1-q/2)/16)I$.
For the first interval compare to the scalar
$B_*=(q+2-1/10)/2$. The two diagonal gaps are positive and
$$
 (B_*-1)(B_*-q-(1-q/2)/16)-1/16\ge1/100
$$
by concavity and endpoint substitution. This bounds both plane
tops by $B_*$ and proves the first line.

For the second interval write $\delta=2-q$ and $A=q/(q-1)$.
Eliminate the last row at the plane top $\lambda\ge q>1$.
The coefficient of $ww^t$ becomes $\lambda/(\lambda-1)\le A$.
The diagonal excess over $q$ is thus bounded by $A\delta w_j^2$
and the off-diagonal magnitude by $Auv_i$. The two plane tops
together are at most
$$
 2q+A\{\delta(R+u^2)+u(v_1+v_2)\}.
$$
On the axis test the equal superposition of the first coordinate
and the normalized symmetric pair of the other two. This gives
$(q+2)/2-(q-1)u^2/2+\sqrt2 u$. With the full lower bound,
$$
 [f_q]\ge \delta/2+\sqrt2u-u^2/2
                  -A\{\delta(R+u^2)+u(v_1+v_2)\}.
$$
Use $A\le17/7$, $u\le1/4$, $\delta\le3/10$ and
$v_1+v_2\le\sqrt{2R}<3/8$. The result is at least
$(39/112)\delta+(51/280)u$, proving (6) even at the exact
triple degeneracy. This step needs no sign theorem at $q=2$.

## 6. Combining the margins

First suppose $\alpha\le10^4\beta$. Since $h>1/4$,
$\alpha>0.33\beta$ by $L-\alpha>0.99\beta$. In (4) the symmetric
top up to a term affine in $T$ is $4(\alpha+\beta) f_q$ with
$q=2\alpha/(\alpha+\beta)>0.49$. The affine term has zero bracket.
The cost in (5) for four terms is below $0.001\beta$. The first
line of (6) therefore gives $D/\beta>4(1.33)/10-0.001>1/2$.
The second gives $D/\beta>8(0.34)-0.001$.

For $\alpha>10^4\beta$ use (3). To check the clock bounds take
$z=1/9$ and
$$
 U_i=\frac{25z^{2-i}}{256\,3^i(1-z^{4-i})}\quad(0\le i\le2),\qquad
 p_i=\frac{(1-z)^{-i}+3z(1-z^2)^{-i}}{16}\quad(i=1,2).
$$
The two outer factors cost at most $5/4$ each. For $i\le2$
shared links the mean of $j^{i-|L_0|}$ is $((1+3j)/4)^i$,
so $F_{S_0}\le U_i v^2$. At a triangle
$F_{111}\le25z(1+9z^2+6z^3)/(4096(1-z))$.
Also $0<A_2\le p_1v$ and $0\le B_2\le p_2v$ by $(1+v)^2\ge4v$.
Expanding $H,V_c$ gives
$$
 -(3U_2+U_0)v^2\le V_c-H\le F_{111}+3U_1v^2,\quad
 -2U_1v^2\le H\le(U_2+U_0)v^2 .
$$
The clock polynomials have positive series with
$P_o+P_a\ge2+20v$. Rational substitution now gives
$$
 1\le P_o<3.01,\quad 0.78<P<3,\quad P_o+P\ge2+18v,\quad
 |m|\le4.21v^2<0.052 .
$$
Here $512(3U_2+U_0)<18$ and
$256\max(U_2+U_0+p_1^2/2,2U_1+p_1p_2)<4.21$.

Compare entry $(2,3)$ of the two degree-four polynomials in
(3) and (4) at $(2\pi/N,0,0)$. The common tail cancels.
Since $J_{23}=4$ and $\|J\|_\infty\le12$,
$$
 |4(b-\alpha)|\le4\cdot10^{-14}\alpha+
 \beta(4|P-1|+144|m|)<4\cdot10^{-14}\alpha+16\beta.
$$
In particular $b>9900\beta$. With $B'=b+\beta P$ the core
$bJ+\beta(P_oO+P J_\perp)$ equals
$$
 4B'(cc^t+q'D_X)+\{\beta(2P_o-4P)-4bT\}I,\qquad
 q'=2-\beta(P_o+P)/B'\in(1.7,2).
$$
The second line of (6) yields a bracket at least
$4(0.34)\beta(P_o+P)$.

Finally charge the square term in **all four** matrices, even
where it helps the target. The link incidence Gram gives
$J\ge-4I$. At the full point $f_2\le2+R$ and $T=3-R$.
At either plane the elimination above gives $f_2\le2+2uv_i$
and $T\ge2-R$. Hence these three norms of $J$ are at most four.
At the axis the two by two block at two has diagonals
$2-u^2,2$ and off-diagonal $\sqrt2u$, giving
$\|J\|_2\le4(1+R+\sqrt{2R})<5.67$.
Thus the total cost is below $81|m|\beta$ when $m\ne0$, and
zero otherwise. The remaining directed error from (5) costs
less than $0.001\beta$. We obtain
$$
 D/\beta\ge4(0.34)(2+18v)-81(4.21)v^2-0.001>1
$$
by the endpoints of a concave quadratic. This proves (1).
In particular the original use of a common sign for $m$ is
consistent, and the result tolerates charging both signs.

## 7. Geometry, limits and failure tests

For $\delta_i=\pi-|p_i|$, $4R\le\sum_i\delta_i^2$. Hence the
closed ball of radius $1/2$ in lattice momentum, or $1/(2\ell)$
physically, is included. This is not a coordinatewise cube.
At three simultaneous deviations $1/2$, the sum of squares of
the half-angle sines exceeds $1/16$ by $\sin u\ge u-u^3/6$.
That only defeats the proposed inclusion. It says nothing
about a physical reversal. On odd periods the nearest point has
distance $\sqrt3\pi/N$ and $R=3\sin^2(\pi/(2N))$. For $N\le9$
even the latter exceeds $1/16$ by the sine bound at $1/6$.
The ball is sampled from odd period eleven. At even periods the
center exists and the next distance $2\pi/N$ first enters at
fourteen. No finite state was added by interpolation.

At fixed positive couplings approach interior points by physical
characters and boundary points from inside, using continuity of
the limiting ordered top. The strict numerical slack in Section 6
is independent of the period. This transfers (1) to the limit.
The lower bound vanishes as $s$ tends to zero. No positive
physical rate at $t=0$ is being asserted.

The companion program also tests phase translations and two-step
incidences directly on even and odd periodic lattices, the error
budgets and the effect of omitting spectral feedback. Six scalar
Lean statements check selected algebraic implications. Neither
establishes the analytic inputs or the full Wilson theorem by
formal verification. This is not external peer review. Maximality,
general momenta beyond the established ranges, a microscopic TECT
derivation and a continuum Yang-Mills mass gap remain open.
