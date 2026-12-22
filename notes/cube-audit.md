# Testing the three-axis Wilson energy inequality at fixed spacing

## 1. Decision and physical meaning

The [three-axis bound](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a94ff2704d46663dd3bf8c6a249cb14317dd28e4/notes/three-axis.md)
passes this internal adversarial audit. Its target was known.
We obtain a stronger estimate as an exploratory consequence.
For $p=(x,y,z)$ in principal lattice angles put
$$
 X_i=\sin^2(p_i/2),\quad (X_1,X_2,X_3)=(X,Y,Z),\quad
 P=\sum_{i<j}X_iX_j,\quad Q=\sum_{i<j}X_iX_j(2-X_i-X_j).
$$
Writing $E$ for the least centered energy at momentum $p/\ell$
and $\Delta E(p)=E(p)-E(0)$, the result is
$$
 D=a\left(\sum_i\Delta E(p_i e_i)-\Delta E(p)\right)
 \quad\boxed{>15wP+0.20\alpha Q\qquad(P>0).}                 \tag{1}
$$
Here $w=(s/4)^8$, and $\alpha$ is the positive shared-link
coefficient below. The old target was $4wP$. When $P=0$ the
expression cancels exactly. No estimate is uniform as a strictly
positive constant down to the axes. The [stronger plane bound](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a94ff2704d46663dd3bf8c6a249cb14317dd28e4/notes/plane-audit.md) with coefficient $0.22$ on $\alpha Q$ remains available.

Use dynamical SU(2) Wilson theory in four Euclidean dimensions,
full gauge-invariant product probability Haar row, all spins,
no gauge fixing, periodic spatial side $N\ge5$, two-sided stationary
time reflected at zero and the physical thermodynamic symbol.
Keep $0<s\le2^{-62}$, $0<t\le13/10$, $a,\ell>0$ fixed, with
$\hbar=1$ and time $na$. Use grid characters only at finite volume.
These statements concern a single excitation and increments from zero.

For spatial fundamental half traces let $M=\exp(s\sum_f P_f/2)$.
The product temporal kernel $A_t$ uses the normalized quaternion
density proportional to $\exp(t X_e\cdot Y_e)$ on each link.
Let $K=M A_t M$ and $\Omega$ be its Haar-unit positive Perron vector.
Multiplication by $\Omega$ takes the stationary row with density
$\Omega^2$ unitarily to the Haar row and intertwines its transition
with $K/\lambda_0(K)$. The constant becomes precisely the Perron line.
Equivalently, normalize $MKM^{-1}$ by its output integral on densities
of integral one. The derivative at the normalized $M\Omega$ is the
same divided operator modulo that line, since differentiating the
denominator produces only a vector on the line. Orthogonal
representatives after undoing $M$ recover the centered operator.
No condition number of $M$ enters. With $k=I_2(t)/I_1(t)$, set
$r=e^{-a E}/k^4$, $o=r(0)$, $r_i=r(p_i e_i)$ and
$[f]=f(p)+2f(0)-\sum_i f(p_i e_i)$. Then
$$
 D=[\log r]=\log(o^2 r/(r_1r_2r_3)).
$$
Both the common factor $k^4$ and the unit of time are accounted
for. Dropping one $o$ changes even the value at the origin.

## 2. Inputs retained and phase checks

Let $v=k^2$, $j=I_3(t)/I_1(t)$ for modified Bessel functions and put
$$
 \alpha={s^2\over16}\left({v\over1-v}+{3vj\over1-vj}
                       -{4v^2\over1-v^2}\right),\quad
 L=\alpha+(s/4)^4(1-5s^2/12+5s^4/48)+8w,\quad
 h=\alpha/L,\quad \epsilon=w/L,\quad S=\alpha+w .
$$
We use the [physical band](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a94ff2704d46663dd3bf8c6a249cb14317dd28e4/notes/global-audit.md)
and [weighted Fourier estimates](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a94ff2704d46663dd3bf8c6a249cb14317dd28e4/notes/mixed-audit.md).
The three centered graph roots are real, divided by $k^4$ and
in $[l,b]=[127/128,129/128]$. All other centered rates are at most
$73k^4/128$. The largest graph root gives $r$. We import
$t^2s^2/600\le\alpha\le t^2s^2/48$, $|o-1|<10^{-27}$ and the
row estimate below. Consequently $0<h<1$, $\epsilon<10^{-75}$,
$S\le L<10^{-37}$, $L^2\le3S$ and $|L^2-w|\le2L\alpha+3s^2w$
by squaring $L-\alpha$.

Set $T=X+Y+Z$, $C=3-T$, $c_i=\cos(p_i/2)$ and
$A=2\operatorname{diag}(X_i)-TI$. An entry from normal $i$ to
$j$ has doubled displacement $2n+e_i-e_j$. The two character
normalizations $N^{-3/2}$ cancel the origin count. Average both
shortest lifts at a tie separately per coordinate. Their characters
agree on the grid, also for odd $N$. Reflection preserves the half
trace. Thus each entry uses cosine products, with a reciprocal shift
conjugating the symbol by signs. There is no extra multiplicity at
a missing or self-opposite angle.

The four shared parallel steps give $4(1-T+X_i)$ and perpendicular
half-steps give $4c_ic_j$. Cube steps give $U=4cc^t-2I$. For the
double cube the return count is ten per normal, hence
$U^tU-10I=(32-16T)cc^t-6I$. Collecting these terms gives
$$
 B=\rho I+4LF,\qquad F=H_h+G,\quad H_h=cc^t+hA,\quad
 G=\epsilon K_1+W,\quad K_1=-4Tcc^t .
$$
After subtraction of the true equal-face scalar, the absolute
Fourier sum per row of $4LW$ weighted by
$\max(1,\|\delta\|_\infty^4)$ is bounded by $\mu S$,
$\mu=2\cdot10^{-11}$. Evaluating the symmetric row at zero
gives $|\rho-1|<2\cdot10^{-27}$. Write $\lambda$ for the spectral
abscissa of $F$, with $\lambda_0,\lambda_i$ its zero and axial
values. In these coordinates $r=\rho+4L\lambda$.

A half frequency retains $c_i$ at cost $2|\delta_i|$ by the
odd sine multiple bound, including exact vanishing at the seam.
Two such costs use at most four weights. In particular all
off-diagonals of $F$ are nonnegative. A real diagonal shift to
nonnegative matrices permits order comparison by powers and removal
of the shift. Taking opposite entries both equal to their minimum
or both equal to their maximum gives symmetric bounds. It follows
that $\lambda$ differs from the symmetric reference top without
$W$ by at most $3\mu S/(4L)$, using the row norm of the difference
of each symmetric bound. No variational principle is applied to
a nonsymmetric graph. The diagonal lower and row upper bounds for
$H_h$ are $-3,3$ since $A_{ii}\le X_i$. Thus rates at any two
points under consideration differ by less than $30L$.

## 3. An identity at the actual rank-one root

Put $u_h=\lambda_{\max}(H_h)$. Add $hT$ to remove the scalar
shift. First take all $X_i$ interior. Let $z$ be the joint
top after the shift and $a_i$ the corresponding axial tops.
They are above their active poles. For the joint top
$\sum_i(1-X_i)/(z-2hX_i)=1$. At three the sum is at most one,
so $z\le3$. The axial quadratic
$a_i^2-(3+(2h-1)X_i)a_i+4hX_i=0$ has its larger root in $[2,3]$.
Hence $d_i=3-a_i=(1-2h+4h/a_i)X_i\ge X_i/3$.

Use $D_*=z+6-\sum_i a_i=[u_h]$, $t_i=\sum_{j\ne i}d_j$.
Subtracting the axial equations from the joint one, each first
multiplied by its own root, gives
$$
 D_*=\sum_i b_i(t_i-D_*),\qquad
 b_i=\frac{2h X_i(1-X_i)}{(z-2hX_i)(a_i-2hX_i)}
 \ \ge\ b_i^0=\frac{2h X_i(1-X_i)}9 .
$$
In particular $D_*\ge0$ by rearrangement. Replacing the weights
by lower bounds in a normalized average without checking signs
would be unjustified. For each $i$ one has
$Q\le2(T-X_i)$ since each incident term costs at most the other
coordinate and the remaining pair costs at most their sum.
Thus $t_i\ge Q/6$. If $D_*\ge Q/6$ we are done. Otherwise
all $t_i-D_*$ are positive, so
$$
 (1+\sum b_i^0)D_*\ge\sum b_i^0 t_i\ge 2hQ/27,\qquad
 \sum b_i^0\le1/6,\qquad [u_h]\ge4hQ/63 .                     \tag{2}
$$
The last step uses $Q=\sum X_i(1-X_i)(T-X_i)$. Continuity of
the symmetric top on the closed cube proves (2) also at a pole,
including when the top is a missing-residue diagonal. This does
not require a continuous maximizing vector. For the old trial
root, the factors $a_i-z_*$ are at least $(T-X_i)/4$.
Above the poles the old residual is at most
$hQ(1/24-1/18)$ and at or below a pole the diagonal suffices.
Both arguments therefore agree on the sign.

## 4. A finite derivative calculation

We rederive two bounds, retaining the logarithmic correction:
$$
 D\ge0.253\alpha Q+15.9wP-
 \begin{cases}
 0.0001SP,& C-2h\max_i X_i\ge0.98,\\
 4\cdot10^{-10}S,&\text{always}.
 \end{cases}                                                  \tag{3}
$$
On real characters compare the top of
$(1-4\epsilon T)cc^t+hA$ with $u_h-4\epsilon TC$. The difference
is nonnegative by a maximizing vector of $H_h$. For an optimizer
of the first matrix the deficit $C-|c^tv'|^2$ is bounded by
$6h/(1-12\epsilon)$ by comparison with $c/\sqrt C$, using
$\|A\|\le3$. At $C=0$ the perturbation vanishes. Thus
$$
 r=\rho+4Lu_h-16wTC+e,\qquad
 |e|\le3\mu S+288wh/(1-12\epsilon).
$$
For comparison, in a unitary triangularization of $B$, the
Hermitian matrix $B-4LW$ differs from the real diagonal of
the triangularization by at most $\sqrt2\|4LW\|_F$ in Frobenius
norm, since one triangle determines the opposite entries.
This also validates the old $\sqrt6\mu S$ bound on ordered roots.

For the relative calculation use two real angle increments at
any center in the box to zero. The third angle is fixed. Work
modulo the cubes of both increments, with ordinary Taylor
coefficients including factorials. The real reference gap is at
least $C-2h\max_i X_i$ throughout for $0\le h'\le h$, by testing
$c$ and restricting to $c^\perp$ after the scalar shift.
For the family $H_{h'}+z'K_1+v'W$ with
$0\le z'\le\epsilon$, $0\le v'\le1$, use a circle of radius
$0.49$ around the real unperturbed top. Its center-point
resolvent costs less than $2.05$ by the Neumann estimate. The
projection remains rank one along the parameters. The real
branch coincides with the physical top on the grid, and the
interpolated simple root only serves differentiation.

For every nonconstant coefficient $(i,j)$, $0\le i,j\le2$,
the matrix norm is at most $M_{ij}/(i!j!)$, with $M=1.51$ for
pure and $0.26$ for mixed derivatives. Indeed pure derivatives
of $cc^t$ have the absolute majorant with a single row and
matching column of halves (norm one), mixed ones cost $1/4$,
and pure derivatives of $A,T$ cost $1/2$. The $K_1$ derivatives
through order four cost below $100$ by the product rule, and
the $4LW$ derivatives cost $\sqrt3\mu S$ by the fourth weight.
Resolvent multiplication bounds projection coefficients by
$$
 b_{00}=0.49(2.05),\quad
 b_{ij}=2.05\!\!\sum_{\substack{0\le u\le i,\ 0\le v\le j\\u+v>0}}
 \frac{M_{uv}}{u!v!}\, b_{i-u,j-v}.
$$
Coefficientwise upper rows, indexed from zero, are
$(1.005,3.11,11.18)$, $(3.11,19.79,102.60)$,
$(11.18,102.60,682.10)$. Convolving the **unrounded** bounds
with $1/(i!j!)$ costs below $922$ at $(2,2)$. Integrating
$\operatorname{tr}(\Pi\,4LW)$ in $v'$ therefore contributes
at most $3\sqrt3(922)\mu S$ to that coefficient of $e$.
No complex continuation of the actual Fourier tail is used.

For details on the remaining costs, give a jet the sum of its
coefficient norms weighted by $0.1^{i+j}$. This norm is
submultiplicative. The resolvent norm is below six since
$2.05/(1-2.05(3(0.105)+0.105^2/4+0.001))<6$.
Here the nonconstant norm uses the exact pure and mixed reference
bounds plus the two tiny perturbations. The projection norm is
below three, $\|K_1\|<41$ and $\|A\|<4$ in this norm. At $h'=0$
and $v'=0$ the top is $(1-4z'T)C$. Integrate the mixed variation
in $h',z'$ using the contour derivative of the projection.
Its contribution to $e$ costs at most $4(53)(4)(41)wh$ since
$3(0.49)6^2<53$. This includes the common factor $4L$.
The $v'$ contribution costs at most $9(2.12)\mu S$ in jet norm.
Also $\|u_h-C\|\le36h$ by integration in $h'$ and
$\|u_h\|\le3+3(9)(0.321)<12$ by integrating the nonconstant
variation with the constant part fixed (the looser bound suffices). Thus for $q=r-\rho$,
$\|q\|<60L$, $\|q-4LC\|<400 S$ and
$$
 \|q^2-16wC^2\|\le400 S(74L)+16(3.106)^2(2L\alpha+3s^2w).
$$
Together with the cubic tail $2(61L)^3$ this costs below
$10^{-29}S$ after scaling by powers of $\rho$. These loose
bounds also hold pointwise on the full real cube. It follows that
$$
 \log r=\log\rho+4Lu_h/\rho-16wTC/\rho-8wC^2/\rho^2+\mathcal R .
$$
The pointwise remainder costs below $6.1\cdot10^{-11}S$.
The relative calculation bounds its $(2,2)$ coefficient by
$10^{-7}S$, using $wh=\epsilon\alpha$ and at most $10^4$ to
extract that coefficient from the last jet estimates.

The contrast equals the rectangular difference in $x,y$ at $z$,
plus those in $x,z$ at $y=0$ and $y,z$ at $x=0$. Evenness gives
zero first derivatives on each coordinate plane. Integrate each
mixed fourth derivative twice per variable. The factorials cancel
and the cost is at most $10^{-7}\pi^4 SP$. In particular the
old bound $0.0002SP$ survives. Omitting the fixed nonzero slice
would lose every genuine three-coordinate term. Six pointwise
errors suffice elsewhere. Finally $[T^2]=2P$, so the explicit
$w$ contribution is $16(1-(1/\rho-1)^2)wP$. With (2) this
proves (3).

## 5. Relative control near an axis

Order $X\le Y\le Z$. Let $B_*=X+Y>0$, $Y\le10^{-6}$,
$Z\ge2/3$, $h\ge1/2$. We recover $D>0.34LB_*$ by reversing
closed paths. Set $u=\sqrt{1-Z}$ and $\gamma=1+h/3$.
Let $J$ have the same diagonal as $F$ and off-diagonals
$\sqrt{F_{ij}F_{ji}}$. With a common positive shift on both
matrices, pair every closed walk contributing to a trace of a
power with its reverse. Their arithmetic mean dominates the
geometric mean, which gives the corresponding walk in the
symmetric matrix. The even-power trace limit gives
$\lambda\ge\lambda_{\max}(J)$ after undoing the shift.
At an axis, the exchange of the two equal components makes
the forward and reverse triangle products equal. The three by
three characteristic polynomial then agrees exactly with that
of $J$ since the two-cycle products also agree. The same is
true if both products vanish. This comparison has no fixed error
at the axis.

For entries joining index three to another, factor out $u$.
For the others take factor one. The error $G$ after factoring
costs at most $10^{-8}$ and its change from $(0,0,z)$ costs
at most $10^{-8}B_*$. Indeed changing a small coordinate costs
$\pi^2\delta_i^2 X_i/2$ in a cosine. Retaining $u$ needs at
most ten weights in total. The explicit change costs at most
$16\epsilon B_*$ after factoring. At $u=0$ use the exact zeros.
For positive factors, both scaled entries are within $10^{-8}$
of the same reference, at least $1-B_*$. Along the segment
from the old pair to the new pair, both derivatives of the
geometric mean differ from $1/2$ by less than $3\cdot10^{-8}$.
The reference change has size at most $B_*$. Thus replacing
entries by geometric means preserves this change to within
$10^{-7}B_*$. The square-root expansion has entry error at most
$3B_*^2$. The resulting symmetric matrix changes by
$XV_1+YV_2$ with norm error below $10^{-4}B_*$, where
$$
 V_1=\begin{pmatrix}h-1&-1/2&-u/2\\-1/2&-h&0\\-u/2&0&-h\end{pmatrix}
$$
and $V_2$ exchanges indices one and two. In the original fixed
similarity argument the ratio of the two scaled links and its
inverse have square roots within $2\cdot10^{-8}$ of one.
Taking minima after that fixed transformation also respects the
same norm budget, since $3(3B_*+6\cdot10^{-8})<10^{-4}$.

Take a nonnegative unit top vector of $J(0,0,z)$, add its
exchange and renormalize to $(a_*,a_*,b_*)$. For both cost forms,
$\gamma$ minus the loss is
$(2h/3)a_*^2+(1-2h/3)b_*^2-u a_*b_*$. Subtract
$0.09(2a_*^2+b_*^2)$. The first diagonal is positive and the
determinant is at least $229/45000$ by endpoint evaluation of
the concave quadratic for $2h/3\in[1/3,2/3]$. Hence
$\lambda_3-\lambda\le(\gamma-0.089)B_*$ also at a tie.

We give a common check for small axial losses. For $v'=X_i\le10^{-6}$
the exact reference vector on that axis has entry
$b_*'=\sqrt{1-v'}a_i/(a_i-2hv')$ on index $i$, others one.
Its eigenvalue is $a_i-hv'$ and $|b_*'-1|\le4v'$. Its loss
from three is at least $\gamma v'$ by the formula for $d_i$.
If the entries of $G(0)$ cost at most $g$ and the axis changes
at most $gv'$ each, the ratios of $G$ applied to this vector to
its entries differ from the common origin row sum by at most
$20gv'$. Indeed the ratios of vector components differ from one
by at most $4v'/(1-4v')$, and the three entry changes each
cost at most $gv'(1+4v')/(1-4v')$. A positive-vector upper
comparison gives
$$
 \lambda_0-\lambda_i\ge(\gamma-20g)v'.                       \tag{4}
$$
Here $g=10^{-8}$ works. Integrate the three log increments
separately. The two axial denominators and the joint denominator
are in $[l,b]$ with spread below $30L$. Thus
$D/(4LB_*)\ge0.088/b-(4/3)30L/l^2>0.085$.
Since $P\le2B_*$ and $Q\le B_*+2XY\le1.000001 B_*$,
this implies (1).

## 6. Reduction to the corners

The proof also covers a zero component without calling the
plane sign. Assume $P>0$. If $Z\le0.4$, then $C-2hZ\ge1$
and $Q\ge1.2P$. If $Y\le10^{-6}$, then $Q\ge0.999P$.
In either case the relative estimate in (3) suffices whenever
$C-2hZ\ge0.98$. Otherwise the second case forces
$(1+2h)Z>2.02-2\cdot10^{-6}$, so Section 5 applies.

Else $YZ>4\cdot10^{-7}$. If $Q\ge10^{-8}$, the absolute
cost in (3) is covered separately by $0.053\alpha Q$ and
$0.9wP$. If $Q<10^{-8}$, set $p'=1-Y$, $q'=1-Z$,
$R=p'+q'$. Since $YZR\le Q$, first $R<0.025$, then
$YZ>0.95$ and $R<2\cdot10^{-8}$. The bound
$Q\ge0.97X(1-X)$ implies either $X<3\cdot10^{-8}$ or
$1-X<3\cdot10^{-8}$. If $\alpha\le10^8w$, the absolute
cost is below $0.041w$ and (1) follows. Otherwise
$$
 \epsilon<10^{-8}h,\qquad L/h=L^2/\alpha<3\cdot10^{-8}
$$
by the bound for $|L^2-w|$.

In these last two corners use $d=10^{-5}$. Section 2 gives
$|G_{ii}|\le dh$ and $|G_{ij}|\le dh c_ic_j$ off the diagonal.
For a diagonal the change from the corner costs at most $dh$
times the sum of coordinate changes in $X_i$. The same holds
for the pair block moving from its axial seam, since the moving
frequencies are integers. The integer cosine change from either
endpoint costs at most twice the weight times the change in
$X_i$. The explicit term costs at most $16\epsilon$ per unit.
At the small axis (4) holds with $g=dh$ by the five-weight
cosine estimate at zero, giving the required relative loss
$(1+0.3h)X$. Keeping only an $O(X^2)$ remainder would allow
an arbitrarily large error relative to $hX$.

For $h>0.53$ each large axial top is below $2-h+0.001$.
The change from its unperturbed seam costs at most
$v'+2\sqrt{v'}+3dh$ for deficit $v'=1-X_i\le5\cdot10^{-8}$.
The origin top is at least $3-3dh$. Near the double seam
use a large-index diagonal at least $-X-dh$ and the small
axis upper bound $3+3dh$, giving $[\lambda]>0.05$.
Near the triple seam, $\|A+I\|\le C\le5\cdot10^{-8}$, hence
$\lambda\ge C-h(1+C)-3dh$ and $[\lambda]>1$.
In either case $|D-4L[\lambda]/\rho|\le6000L^2<0.00018\alpha$.
Since $Q<10^{-8}$ and $P\le3$, (1) follows.

## 7. Directed row comparisons for small h

Take $h\le0.53$ under the remaining conditions. Define
$$
 m=1+2.2h+2.2h^2,\quad n=m+h/2,\quad
 b_+=1+1.15h+2.2h^2,\quad b_-=1+1.8h+2.2h^2 .
$$
At an axial seam let $A_F$ be the equal pair row sum. It is
within $2dh$ of $2-h$ and dominates the isolated diagonal
$h+G_{ii}$. At a large axis with deficit $v'$ use a vector with
isolated entry $b_+\sqrt{v'}$ and pair entries one. The pair
row increment is bounded by
$v'(h+2dh+b_+(1+dh))\le m v'$.
For $v'>0$ the isolated upper test reduces to
$$
 b_+(2-2h-3dh+(m-1+h)v')\ge2(1+dh).
$$
Indeed $b_+(1-h)\ge1+0.08h$ by concavity after extracting $h$.
At $v'=0$ compare the isolated diagonal separately. Thus
$\lambda_i\le A_F+mv'$. Near the triple seam this gives
$$
 [\lambda]\ge2h-(m-1+h)C-15dh>1.99h
$$
using $\lambda\ge C-h(1+C)-3dh$. The term $C$ cancels the
zeroth-order part of the axial drift. The log estimate in
Section 6 now proves (1).

Near the double seam write $C_F=1-2h+G_{11}(0,\pi,\pi)$,
$A_0=\rho+4LA_F$, $c_0=\rho+4LC_F$. The input needed is
$$
 o c_0-A_0^2>15.9w,\qquad o>A_0>0 .                          \tag{5}
$$
In particular this must hold for the singleton, even when it
loses to the equal pair. Here $t\le2s$ follows from the lower
bound for $\alpha$ since $t>2s$ would imply
$\alpha>1.7(s/4)^4$ and $L-\alpha<1.01(s/4)^4$.
In Section 6 of the [seam audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a94ff2704d46663dd3bf8c6a249cb14317dd28e4/notes/seam-audit.md),
subtracting $o$ times the positive excess of the equal pair
over the singleton gives precisely $o c_0-A_0^2$ and leaves
$(16+64t^4/s^4)w$ within $5\cdot10^{-10}w$. This verifies the
choice of baseline at even periods and in the limit. For odd
periods $N^{-1}\le\sin(\pi/(2N))\le\sqrt R$ implies $N>7000$.
The [localization input](https://github.com/TECT-OpenPhysics/TECT-YM/blob/a94ff2704d46663dd3bf8c6a249cb14317dd28e4/notes/curvature-audit.md)
bounds the coordinate span through order sixteen by seventeen.
The lifts, incidence and shortest displacements therefore agree
with a larger even cube. Compare the fixed zero row, axial
pair row and singleton entries before choosing any winning root.
The two tails per value cost at most
$2(28/251)(2^{17}s)^{17}/(1-2^{17}s)<10^{-75}w$.
Thus (5) transfers to the interpolation. The inequality $o>A_0$
also follows by direct row comparison. No off-grid spectrum is
postulated.

For the key lower comparison set
$$
 J=C_F-(1-h+dh)X+nR,\qquad
 v_*=(\sqrt{1-X},\,b_-\sqrt{p'},\,b_-\sqrt{q'})^t .
$$
We check $Fv_*\ge Jv_*$ directly. The first row surplus divided
by $\sqrt{1-X}$ is at least
$R((1-d)h+b_-(1-dh)-n)\ge0$.
For either other row the surplus after removing its positive
square-root factor is bounded below by
$$
 (1-X)\{1-dh-b_-(1-2h)\}
 -b_-\{2dh+(n-1+h+dh)R\}>0.
$$
Indeed the two large coordinates contribute at least
$b_-((1-h-dh)R-hX-dh)$ before subtracting the target
and the first coordinate contributes $(1-dh)(1-X)$.
The brace in the first term exceeds $0.19h$ by expansion,
$b_-<3$ and $n-1+h+dh<5h$. A vanishing square-root factor
gives a zero row residual exactly by reflection. A nonzero
nonnegative lower vector suffices by iteration after shifting.
We obtain $\lambda\ge J$ with no inverse gap. The earlier
compressed determinants give the same result. Their respective
slacks after extracting $h$ are at least $0.29$ and $0.20$ by
coefficient signs for the lower comparison and endpoint testing
of the concave quadratic for the upper comparison.

## 8. Restoring the physical product

Write $j_*=1+0.3h$ and $d_*=1-h+dh$. Multiplication of the
positive bounds gives
$$
\begin{aligned}
 o^2r-r_1r_2r_3\ge{}&
 o(oc_0-A_0^2)+4Lo(on-A_0m)R-16oL^2m^2p'q'\\
 &+4L(j_*A_0^2-d_*o^2)X .
\end{aligned}
$$
The omitted cross terms are $4Lj_*X$ times
$4LA_0mR+16L^2m^2p'q'\ge0$. Since $o-A_0<30L$,
$A_0>0.99$, $o\in[l,b]$ and $L/h<3\cdot10^{-8}$,
the last bracket exceeds $1.2h$. Also $on-A_0m>oh/2$.
Using $4p'q'\le R^2$, $m<3$ and dividing the product
difference by at most $b^3$ in the logarithmic mean value
theorem yields
$$
 D>15.4w+1.8\alpha R+4.5\alpha X .
$$
Indeed $15.9 l/b^3>15.4$, $(2l^2-36b(3\cdot10^{-8})R)/b^3>1.8$
and $4(1.2)/b^3>4.5$. Now $P\le1+2X$ and $Q\le R+2X$.
As $X<3\cdot10^{-8}$ this proves (1) also in the last corner.

All arguments are on the physical grid or apply directly to the
limiting symbol using the same estimates. Alternatively the slack
in each region permits taking limits of the estimates before
weakening to (1). The fixed-spacing physical gap, positive
effective mass and centered $15/16$ contraction retain their
previous hypotheses.

## 9. What the tests can reject

A trial energy increment $T-P+4XYZ$ satisfies the strict sign
on all three planes off the axes yet reverses it at $(1,1,1)$
in squared half-sines. Also a zero component in an upper test
vector can hide a larger decoupled diagonal. Both are synthetic
counterexamples to shortcuts, not physical counterexamples.
The rational checks in `cube_audit.py` test the actual
reference top by positive-definiteness bisection, the finite
derivative recursion, both row witnesses, path reversal and
partition boundaries. The six Lean statements in `PlaquetteCubeAudit.lean`
address scalar steps. The estimate (1) is an internal second
derivation. It shares the graph, its coefficient bounds and the
singleton input. Neither the analytic chain nor external review
is automated. This audit makes no claim about shifted base
increments, two-particle binding, microscopic TECT emergence or
the continuum Yang-Mills gap.
