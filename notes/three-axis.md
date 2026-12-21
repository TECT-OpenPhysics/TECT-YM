# Strict comparison of three axial increases with the joint Wilson energy increase

## 1. Result

Use the four-dimensional Euclidean dynamical SU(2) Wilson model
with fixed $0<s\le2^{-62}$, $0<t\le13/10$, fixed positive spatial
spacing $\ell$ and time step $a$, two-sided stationary time with
reflection at zero, and periodic spatial cubes of side $N\ge5$
or the physical thermodynamic symbol. Keep probability product Haar,
the gauge-invariant row, all representations and no gauge fixing.
Write $E(p)$ for the least centered energy at momentum $p/\ell$,
$\hbar=1$. At finite volume we use only physical grid angles.
For principal angles $p=(x,y,z)$ put $X_i=\sin^2(p_i/2)$,
$(X_1,X_2,X_3)=(X,Y,Z)$ and
$$
 T=\sum X_i,\quad C=3-T,\quad P=\sum_{i<j}X_iX_j,\quad
 Q=\sum_{i<j} X_i X_j(2-X_i-X_j),\quad w=(s/4)^8.
$$
Our claim is
$$
 D=a\left(\sum_i(E(p_i e_i)-E(0))-(E(p)-E(0))\right)
 \quad\boxed{>4wP\quad\text{if }P>0.}                       \tag{1}
$$
At $P=0$ the two sides are zero. If just one component vanishes,
the [plane theorem](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ce73c04c2d50b5ac5a31417dc6a1cb5c6d924c10/notes/plane-audit.md)
still gives the stronger $D>P(15w+0.22\alpha(2-T))$ for $P>0$.
Three pairwise comparisons by themselves would not imply (1).
A change proportional to $XYZ$ in the joint energy would escape
every one of them. We compare all five energies at once.

## 2. Exact rates and inputs

For the spatial plaquette half traces $P_f$ use $M=\exp(s\sum_f P_f/2)$
and $K=M A_t M$, with normalized temporal product kernels proportional
to $\exp(t X_e\cdot Y_e)$ on quaternions. With $\Omega$ the Haar-unit
positive Perron vector, the stationary one-step kernel is
$K(U,V)\Omega(V)/(\lambda_0(K)\Omega(U))$ against Haar measure.
In the stationary two-point function the factors telescope. Multiplying
both functions by $\Omega$ gives the matrix element of
$(K/\lambda_0(K))^n$ at time $na$. Subtracting the mean projects
away precisely the vacuum. This checks the clock and denominator
before any three-dimensional matrix comparison.

Put $k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$ for the modified
Bessel functions, and
$$
 \alpha={s^2\over16}\left({v\over1-v}+{3vj\over1-vj}
                         -{4v^2\over1-v^2}\right),\quad
 L=\alpha+(s/4)^4(1-5s^2/12+5s^4/48)+8w,
 \quad h=\alpha/L,\quad \epsilon=w/L,\quad S=\alpha+w.
$$

We use the [physical band](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ce73c04c2d50b5ac5a31417dc6a1cb5c6d924c10/notes/global-audit.md),
the [full weighted error](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ce73c04c2d50b5ac5a31417dc6a1cb5c6d924c10/notes/mixed-audit.md)
and the scalar bounds in the [two-axis analysis](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ce73c04c2d50b5ac5a31417dc6a1cb5c6d924c10/notes/two-axis-audit.md).
In particular $t^2s^2/600\le\alpha\le t^2s^2/48$,
$0<h<1$, $S\le L<10^{-37}$, $\epsilon<10^{-75}$,
$L^2\le3S$ and $|L^2-w|\le2L\alpha+3s^2w$.

Use $c_i=\cos(p_i/2)\ge0$, $A=2\operatorname{diag}(X_i)-TI$.
The face-center offset is $({\bf1}-e_i)/2$. The two $N^{-3/2}$
character factors cancel the sum of origins. Use independent equal
averages of shortest lifts at ties. Separate reflections give products
of cosines and reciprocal shifts conjugate by offset signs. The
shared-link stencil has diagonal $4(1-T+X_i)$ and off-diagonal
$4c_i c_j$. The cube and double cube stencils are $U=4cc^t-2I$
and $U^2-10I$, respectively. These identities retain all three
components, including when a cosine vanishes. Collecting terms gives
$$
 B=\rho I+4LF,\quad F=H_h+G,\quad H_h=cc^t+hA,\quad
 G=\epsilon K_1+W,\quad K_1=-4Tcc^t.                         \tag{2}
$$
The scalar is common to all angles, $|\rho-1|<2\cdot10^{-27}$
by the symmetric row at zero. Each absolute Fourier row of $4LW$
summed with weight $\max(1,\|\delta\|_\infty^4)$ at displacement
$\delta$ costs at most $\mu S$, $\mu=2\cdot10^{-11}$.
The graph need not be symmetric. Its three physical roots in
$B$ are real and belong to $[l,b]=[127/128,129/128]$.
They give the three largest centered rates after multiplication
by $k^4$. The rest are at most $73k^4/128$.

Use $r$ for the largest root of $B$, $o=r(0)$, $r_i=r(p_i e_i)$.
For any function use $[f]=f(p)+2f(0)-\sum_i f(p_i e_i)$.
Then $E=-\log(k^4r)/a$ and
$$
 D=[\log r]=\log\frac{o^2r}{r_1r_2r_3}.                     \tag{3}
$$
This uses the actual Perron denominator at every point.

## 3. The simultaneous reference comparison

Write $u_h=\lambda_{\max}(H_h)$. We prove $[u_h]\ge h Q/24$.
Add the linear term $hT$, which cancels. For $cc^t+2h\operatorname{diag}(X_i)$
the axial tops $a_i\in[2,3]$ satisfy
$$
 a_i^2-(3+(2h-1)X_i)a_i+4hX_i=0,\qquad
 3-a_i=(1-2h+4h/a_i)X_i\ge (1-2h/3)X_i\ge X_i/3 .
$$
Indeed the two equal coordinates reduce the axis to a two by two
problem. The polynomial has opposite weak signs at two and three
and the pole $2hX_i$ is strictly below two. Set
$z_*=\sum_i a_i-6+hQ/24$. For each $i$ the two incident terms of
$Q$ cost at most $\sum_{j\ne i}X_j$, since $X_i(2-X_i-X_j)\le1$.
The remaining term also costs at most that sum. Thus
$a_i-z_*\ge(1/3-2/24)\sum_{j\ne i}X_j$.
If $z_*$ is at or below the largest pole the desired bound follows
by diagonal comparison. Otherwise multiply one minus the rank-one
secular sum by $z_*$ and subtract the three zero axial residuals.
This gives
$$
 z_*-3+T-\sum_i\frac{2hX_i(1-X_i)}{z_*-2hX_i}
 =\frac{hQ}{24}
 -\sum_i\frac{2hX_i(1-X_i)(a_i-z_*)}
 {(z_*-2hX_i)(a_i-2hX_i)}
 \le hQ(1/24-1/18)\le0.
$$
Both denominators in each product are positive and at most three.
Here $Q=\sum_i X_i(1-X_i)\sum_{j\ne i}X_j$. The secular sum is
decreasing above the poles, so the top is at least $z_*$. This
also handles the endpoints where a residue disappears.

## 4. Two errors for the logarithm

We claim
$$
 D\ge0.16\alpha Q+15.9 wP-
 \begin{cases}
 0.0002 SP,& C-2h\max_i X_i\ge0.98,\\
 4\cdot10^{-10} S,&\text{always}.
 \end{cases}                                                 \tag{4}
$$
For the absolute bound use the symmetric top of $H_h+\epsilon K_1$.
Its difference from $u_h-4\epsilon TC$ is between zero and
$72\epsilon h/(1-12\epsilon)$. Indeed use a maximizing vector
of $H_h$ for the lower bound. A maximizing unit vector $v'$ of
the perturbed form satisfies
$(1-4\epsilon T)(C-|c^tv'|^2)\le6h$ by comparison to $c/\sqrt C$
and $\|A\|\le3$. Use it in the unperturbed upper estimate.
At $C=0$ the change is zero. In a unitary triangularization of $B$
its Hermitian reference $B-4LW$ differs from the real diagonal
of the triangular form by at most $\sqrt2\|4LW\|_F$ in Frobenius
norm. The lower triangle and diagonal are supplied by the error,
the upper entries by conjugation. Hermitian min-max now costs at
most $\sqrt6\mu S$ per ordered root, also at a tie.

For the relative bound, fix any one angle and vary the other two.
The entire box to zero has reference gap at least $0.98$ for
$0\le h'\le h$, by restriction to $c^\perp$ after removing the
scalar shift. Around any real center use two complex increments of
radii $0.1$. Replace only $4LW$ by its Taylor polynomial $R_*$ of
degree two in each increment. This matches every required jet
through $(2,2)$ by resolvent inversion and the simple-root formula
modulo the cubes of the increments. It requires no complex strip
for the actual remainder.

Pure positive derivatives of $cc^t$ cost at most one in operator
norm by the absolute majorant with $1/2$ on one row and matching
column. Mixed derivatives cost at most $1/4$. Those of $A,T$ cost
at most $1/2$ and vanish for mixed indices. With $b_0=0.106>e^{0.1}-1$,
$$
 \|\Delta H_{h'}\|\le3b_0+b_0^2/4<0.321,\quad
 \|A\|<4,\quad \|K_1\|\le4(3+b_0)(3+2b_0+b_0^2/4)<41,\quad
 \|R_*\|\le\sqrt3(1.105)^2\mu S<2.12\mu S .
$$
On a circle of radius $0.49$ about the real reference top the
resolvent of $H_{h'}+z'K_1+v'R_* /(4L)$ costs at most six for
$0\le z'\le\epsilon$, $0\le v'\le1$, since
$0.49-0.321-41\epsilon-2.12\mu/4>1/6$. The continued rank-one
projection costs less than three. Its trace against a direction
bounds a first variation by three times the direction norm.
Differentiating the contour gives a mixed variation bound
$3(0.49)6^2<53$ times the two direction norms. Locally fixed
circles agree along this continuation. At $h'=0,v'=0$ the
isolated root is exactly $(1-4z'T)C$. Integrate in $h',z'$
and then in $v'$. In both calculations
$$
 r=\rho+4Lu_h-16wTC+e,
$$
where the real physical error costs at most
$\sqrt6\mu S+288wh/(1-12\epsilon)$ and the disk surrogate costs
at most $3(2.12)\mu S+4(53)(4)(41)wh$. Here $wh=\epsilon\alpha$.

On the real cube $|u_h|\le3$ by the diagonal lower and row upper
bounds. On the disks $|u_h|<4$, $|u_h-C|\le12h$ by continuation.
Thus $q=r-\rho$ satisfies $|q|\le20L$, $|q-4LC|\le300 S$ and
$$
 |q^2-16wC^2|\le300 S(33L)+16(3.106)^2(2L\alpha+3s^2 w).
$$
With the cubic tail $2(21L)^3$ the quadratic replacement in the log
costs below $10^{-29}S$ after the powers of $\rho$. Hence
$$
 \log r=\log\rho+4Lu_h/\rho-16wTC/\rho-8wC^2/\rho^2+\mathcal R
$$
with $|\mathcal R|\le6\cdot10^{-11} S$ on the physical cube
or $2\cdot10^{-10}S$ on the local disks. The two $w$ terms
give $16(1-(1/\rho-1)^2)wP$ since $[T^2]=2P$. The absolute
bound uses six error units. For the relative bound decompose
$[\mathcal R]$ into the $xy$ rectangular difference at fixed $z$
plus $xz$ at $y=0$ and $yz$ at $x=0$. The continued real simple
root is even in each coordinate and coincides with the physical
one at grid points. Cauchy bounds each mixed $(2,2)$ derivative
by $4\cdot10^4(2\cdot10^{-10})S$. Integrating twice in each
variable costs at most $\pi^4 X_iX_j/4$. Summation proves (4)
without a sixth derivative.

## 5. Two small angles and one large angle

Order $X\le Y\le Z$ by permutation. Suppose $0<X\le Y\le10^{-6}$,
$Z\ge2/3$, $h\ge1/2$. Put $B_*=X+Y$, $u=\sqrt{1-Z}$,
$\gamma=1+h/3$. We show $D>0.34LB_*$.

For clarity write $\lambda$ for the spectral abscissa in $F$
coordinates and append subscripts for arguments. For an off-diagonal
involving index three put $m_{ij}=u$, otherwise put $m_{ij}=1$.
Then with $d_0=10^{-8}$
$$
 |G_{ij}|\le d_0m_{ij},\qquad
 |G_{ij}(p)-G_{ij}(0,0,z)|\le d_0 B_* m_{ij}.
$$
In a cosine product a half-integer frequency in the third direction
retains $u$ at cost $2|\delta_3|$, by the odd multiple sine bound.
Changing a small angle costs at most $\pi^2\delta_i^2X_i/2$.
Telescoping therefore costs at most ten Fourier weights after
retaining $m_{ij}$. The explicit change in $Tcc^t$ costs at most
$4B_*m_{ij}$ since $1-c_i\le X_i$.

At $(0,0,z)$ exchange of the first two coordinates gives identical
links $uB'$ to index three and reverse links $uC'$ with both
factors within $d_0$ of one. Set both to one at $u=0$.
Conjugate by $\operatorname{diag}(1,1,\sqrt{C'/B'})$, inverse
on the left. This makes the axial graph symmetric. Keep this
similarity fixed at $p$. Off-diagonals remain nonnegative since
$c_1,c_2$ are close to one. Replacing opposite entries by their
minimum yields a symmetric lower matrix. A shift to nonnegative
matrices, comparison of powers and spectral radii, then removal
of the shift justify this order of abscissae even at ties.

Relative to the balanced axial matrix the lower matrix changes by
$XV_1+YV_2$ with operator error below $10^{-4}B_*$, where
$$
 V_1=\begin{pmatrix}h-1&-1/2&-u/2\\-1/2&-h&0\\-u/2&0&-h\end{pmatrix},
$$
and $V_2$ exchanges indices one and two. Indeed the square root
remainders are at most $X_i^2$, the cross product at most $XY$,
and the similarity factors differ from one by at most $2d_0$.
Each entry error before taking minima is at most
$(3B_*+6d_0)B_*$. The two linear parts agree under transposition.

Use a nonnegative unit top vector $(a_*,a_*,b_*)$ at the axis,
obtained by averaging with the exchange and renormalizing. For either
$V_i$ the difference between $\gamma$ and the loss is
$$
 (2h/3)a_*^2+(1-2h/3)b_*^2-u a_* b_*>0.09 .
$$
After subtracting $0.09(2a_*^2+b_*^2)$, the first diagonal is
positive and the determinant is at least $229/45000$ by concavity
at $2h/3=1/3,2/3$ and $u^2\le1/3$. Thus
$\lambda_z-\lambda\le(\gamma-0.09+0.001)B_*$.
The small-axis estimate (5) of the plane theorem gives
$\lambda_0-\lambda_i\ge(\gamma-0.001)X_i$ for $i=1,2$.
The reference diagonal lower and row upper bounds are $-3,3$,
so the five rates differ by less than $30L$.
Use separate mean values in $\log(o/r_1)+\log(o/r_2)-\log(r_3/r)$.
Then $D/(4LB_*)\ge0.088/b-(4/3)30L/l^2>0.085$.
No inverse difference of band roots has entered.

## 6. Where an absolute error could dominate

First remove $X=0$ by the plane result or exact cancellation.
If $Z\le0.4$, then $C-2hZ\ge1$ and $Q\ge1.2P$.
If $Y\le10^{-6}$, then $Q\ge0.999P$. Use the relative bound
when $C-2hZ\ge0.98$. Otherwise in this latter case
$(1+2h)Z>2.02-2\cdot10^{-6}$, so Section 5 applies and $P\le2B_*$.
In all these cases (1) follows.

Now $Z>0.4$, $Y>10^{-6}$, hence $P>4\cdot10^{-7}$.
If $Q\ge10^{-8}$ use the absolute bound (4). Otherwise put
$p'=1-Y$, $q'=1-Z$, $R=p'+q'$. From $YZR\le Q$ get $R<0.025$,
then $YZ>0.95$ and $R<2\cdot10^{-8}$.
Also $0.97 X(1-X)\le Q$, so $X<3\cdot10^{-8}$ or
$1-X<3\cdot10^{-8}$. When $\alpha\le10^8w$ the absolute bound
already suffices since $P>0.95$. We are left with just these two
corners for $\alpha>10^8 w$. Thus
$$
 L/h=L^2/\alpha<3\cdot10^{-8},\qquad \epsilon<10^{-8}h.
$$

Write $d=10^{-5}$. On this last coupling range,
$$
 |G_{ii}|\le dh,\qquad |G_{ij}|\le dh c_i c_j\quad(i\ne j).
$$
Indeed two odd half-frequencies cost at most four weights and
$W$ costs at most $\mu(1+10^{-8})h/4$ before the phase factors.
In a diagonal the change from a corner costs at most $dh$ times
the sum of changes of the $X_i$. This holds too for the pair block
on an axis when moving from its seam. All moving frequencies there
are integers, costing at most twice the weight per unit change
from zero or one. The explicit term costs at most $16\epsilon$
per unit. From the origin on a small axis the same $dhX$ change
holds for all entries, since the cosine bound there costs at most
five weights. Use symmetric lower and upper matrices by taking the
minimum and maximum of each opposite pair as in Section 5.
In particular a top differs from the reference by at most $3dh$.
We use $\lambda_0\ge3-3dh$.

For $h>0.53$ each large axis with $p_i'=1-X_i\le5\cdot10^{-8}$
has top at most $2-h+p_i'+2\sqrt{p_i'}+3dh<2-h+0.001$
by comparison to the seam. Near the double seam the second
diagonal of $F$ is at least $-X-dh$, and the small axis has top
at most $3+3dh$. Thus $[\lambda]>0.05$. Near the triple seam
the joint top is at least $-h(1+5\cdot10^{-8})-3dh$ by the
diagonal perturbation of $cc^t-hI$, giving $[\lambda]>1$.
In either case use
$$
 |\log r-\log\rho-4L\lambda/\rho|\le1000 L^2 .
$$
Since $6000L^2<0.00018\alpha$, (1) follows.

## 7. Small $h$ at both corners

Let $h\le0.53$, $m=1+2.2h+2.2h^2<3$, $n=m+h/2$.
At the axial seam let $A_F$ denote the equal pair row sum,
$|A_F-(2-h)|\le2dh$. The isolated diagonal is at most $h+dh$.
For any of the large axes with deficit $v=1-X_i$,
$$
 \lambda_i\le A_F+m v .                                      \tag{5}
$$
Use the true seam pair plus $hv I$ and $dhv$ times the all-ones
pair matrix as upper bound. The isolated diagonal is at most
$h+(1-h)v+dh$, its links at most $(1+dh)\sqrt v$. The symmetric
pair dominates the antisymmetric direction. Subtract the upper
matrix from the target on the isolated and symmetric directions.
The first diagonal is at least $2-2.001h>0$, the second at least
$v(1+1.199h+2.2h^2)$. Its determinant is nonnegative by
$$
 (2-2.001h)(1+1.199h+2.2h^2)-2(1+dh)^2\ge0.20h .
$$
Divide the polynomial by $h$ and check the endpoints by concavity.
At $v=0$ the block is diagonal.

At the triple corner $C\le5\cdot10^{-8}$. Keep $cc^t$ exactly
and bound $A+I$ in norm by $C$. Thus
$\lambda\ge C-h(1+C)-3dh$. Summing (5) gives
$[\lambda]\ge2h-(m-1+h)C-15dh>1.99h$. The logarithm estimate
of Section 6 proves (1). Dropping the $C$ in this joint estimate
would lose uniformity when $h$ is small.

It remains to move transversely away from the double seam.
Let $C_F=1-2h+G_{11}(0,\pi,\pi)$ be the **singleton**, whether
or not it wins. Write $A_0=\rho+4LA_F$, $c_0=\rho+4LC_F$.
By Section 3 of the [seam neighborhood audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ce73c04c2d50b5ac5a31417dc6a1cb5c6d924c10/notes/near-audit.md),
$$
 o c_0-A_0^2>15.9w,\qquad o>A_0>0 .                          \tag{6}
$$
Indeed $h\le0.53$ forces $t\le2s$ and $\alpha>10^8w$
exceeds the required threshold. On odd periods $R<2\cdot10^{-8}$
forces $N\ge100$ by $1/N\le\sin(\pi/(2N))\le\sqrt R$.
The comparison there transfers the fixed entries through spatial
order sixteen with tail below $10^{-75}w$ per entry. We assign
no physical state to an absent seam angle.

We claim
$$
 \lambda\ge C_F-(1-h+dh)X+nR.                               \tag{7}
$$
At $R=0$ use the first diagonal directly. For $R>0$ compress
a symmetric lower matrix with links $(1-dh)c_ic_j$ to the radial
direction $(0,\sqrt{p'},\sqrt{q'})/\sqrt R$ and the first coordinate.
The first compressed diagonal is at least $(1-h)R-dh-hX$,
since the numerator after extracting $-dh-hX$ is
$(1-h)(p'^2+q'^2)+2(h+1-dh)p'q'$. The other diagonal is at least
$C_F-(1-h+dh)X+(1-d)hR$. The link is $(1-dh)\sqrt{(1-X)R}$.
Decrease both diagonals to these lower bounds and subtract the
matrix from the target. Its second difference is
$R(1+1.70001h+2.2h^2)$ and the first at most
$$
 (1-X)(1-2h)+2dh+(n-1+h)R\le(1-X)(1-1.999h).
$$
The determinant is negative because
$$
 (1-1.999h)(1+1.70001h+2.2h^2)-(1-dh)^2\le-0.29h,
$$
by expansion. This proves (7) without selecting a simple root.

One more relative estimate is necessary. The first axis obeys
$$
 \lambda_1\le\lambda_0-(1+0.3h)X.                            \tag{8}
$$
Use the exact positive reference vector $(b_*,1,1)$ with
$b_*=\sqrt{1-X}\,a_1/(a_1-2hX)$. The denominator exceeds $1.9$
and $|b_*-1|\le4X$. Its reference eigenvalue is $a_1-hX$,
so Section 3 gives loss at least $(1+h/3)X$. The common row sum
of $G(0)$ is $\lambda_0-3$. Applying $G$ to this vector and dividing
componentwise differs from that common value by at most $20dhX$,
by the entry changes in Section 6 and $b_*\ge1-4X$.
The positive-vector upper bound after shifting proves (8).
An error merely of order $X^2$ would not suffice here.

Finally multiply the positive axial upper bounds from (5),(8)
and use (7). Dropping nonnegative cross terms gives
$$
\begin{aligned}
 o^2r-r_1r_2r_3\ \ge{}&
 o(o c_0-A_0^2)+4L(o^2 n-oA_0m)R-16oL^2m^2p'q'\\
 &+4L\big((1+0.3h)A_0^2-o^2(1-h+dh)\big)X .
\end{aligned}
$$
The $R$ coefficient before $4L$ exceeds $o^2h/2$, covering
the cost $p'q'\le R^2/4$ since $L/h<3\cdot10^{-8}$.
The $X$ bracket is positive by $o-A_0<30L$, $A_0>0.99$,
$o\in[l,b]$ and the same $L/h$ bound. By (6) and the logarithmic
mean value theorem, $D>15.9 l w/b^3>14w$. Since $P\le3$,
this completes (1).

## 8. Limits and verification boundary

The lower margin is independent of the spatial period at fixed
parameters and given angles. The physical band identification
and convergence along grids transfer the non-strict bound to
each limiting angle. The strict inequalities above apply directly
to the limiting symbol with the same Fourier estimates and seam
baseline. There is no uniform positive constant as $P$ tends to
zero. The earlier centered contraction, physical gap and positive
effective mass keep their original hypotheses.

The accompanying finite checks test the partition, constants,
finite phase conventions and selected algebraic comparisons.
The six Lean statements cover scalar identities and determinant
inequalities. The physical band, analytic estimates and the proof
as a whole require mathematical review. This is a fixed-spacing
one-excitation statement from zero momentum. It gives no comparison
at an arbitrary base point, pair binding, microscopic derivation
from TECT or continuum Yang-Mills conclusion.
