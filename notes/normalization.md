# Which Wilson comparison changes when the momentum scale changes?

The switch survives removal of the common-momentum weight. Its
location changes if one changes the transverse momentum convention.
Even the direction of the first correction can be reversed while
leaving the leading convention unchanged. These statements concern
the extrema of a divided energy difference. The physical energy,
including its minimum, is the same in all tests.

## Setting and result

Use the four-dimensional Euclidean Wilson theory with dynamical
SU(2) links, normalized product Haar rows, all spins, the full
gauge-invariant restriction, no gauge fixing and stationary two-sided
time reflected at zero. Take the thermodynamic limit of periodic
spatial cubes at fixed spacing $\ell>0$ and step $a>0$. Use
$\hbar=1$, physical momentum $p/\ell$ and time $na$. On the
lowest centered plaquette band use $aE=-\log\rho$, where $\rho$
comes from the actual transfer divided by its Perron eigenvalue.
For spatial and temporal couplings $s,t>0$ put
$$
 u=(s/t)^2\in I=[0.71,0.75],\quad x=t^2,\quad
 q=2/(1+u)\in Q=[8/7,200/171].
$$
All global positive-coupling assertions below hold for sufficiently
small $0<t<t_* \le 2^{-62}$, uniformly in the indicated parameters,
with existential $t_*$. Limits at zero concern coefficients.

Use $X,Y,Z=\sin^2(p_i/2)$ in coordinate order and
$c_i=\sqrt{1-X_i}$ in the principal zone. A period shift acts by
sign conjugation. Let
$$
 [E]=E(X,Y,Z)-E(X,Y,0)-E(X,0,Z)+E(X,0,0),\qquad
 B=\frac{-a[E]}{(\alpha+\beta)YZ},\qquad YZ>0.
$$
Here $\nu=(I_2(t)/I_1(t))^2$, $j=I_3(t)/I_1(t)$, $d(v)=v/(1-v)$,
$\alpha=s^2(d(\nu)+3d(\nu j)-4d(\nu^2))/16$ and $\beta=s^4/256$.
Both weights are positive in this regime. The earlier quantity is
$B/W_t$ with $W_t=(\alpha c_1+\beta)/(\alpha+\beta)$.

For $|\epsilon|\le\eta=1/16$ change the two transverse units by
$$
 L_\epsilon=(1+\epsilon Y)(1+\epsilon Z),\qquad
 B_{\epsilon,V}=B/(V L_\epsilon),\qquad
 0<V\le1+X/48,\qquad V=1\ \text{on}\ X=0.                 \tag{1}
$$
For approaching the origin assume $V\to1$ there. The common factor
can in particular be $1$, $W_t$, or any interpolation between them.
The transverse convention uses the same function $y(1+\epsilon y)$
on both axes. It is increasing, even in the corresponding angle
and periodic, with unchanged quadratic term at small angle. It
corresponds to changing the finite-momentum unit without changing
the transfer. The tested span was chosen for certification. It is
not an inferred physical scale or an optimal radius.

Write $S=B(0,0,0)$ by the continuous extension near the origin and
$T=B(0,1,1)$ at angles $(0,\pi,\pi)$. Then
$$
 \boxed{\inf B_{\epsilon,V}=\min\{S,T/(1+\epsilon)^2\}.}      \tag{2}
$$
The origin is a limit only. The double seam is the unique attaining
point modulo periods when it wins or ties. All minimizing sequences
must approach the winning set. At equality both contacts are allowed.
Equation (2) uses no smoothness of $V$ elsewhere. For the stated
necessity about sequences take fixed $u,t,\epsilon$.

For fixed $\epsilon$ in $[-1/50,1/50]$ there is exactly one switch
in $I$, from the origin limit at smaller $u$ to the seam at larger
$u$. It is strictly decreasing in $\epsilon$. Its limiting squared
ratio is the unique root in $I$ of
$$
 27(u^2-1)+4(1+\epsilon)^2(1+3u)=0.                         \tag{3}
$$

| Transverse change | Limit of the switching ratio $s/t$ |
| --- | --- |
| $-1/100$ | $(0.85560591,0.85560592)$ |
| $0$ | $(0.85270834,0.85270835)$ |
| $1/100$ | $(0.84978376,0.84978377)$ |

At $\epsilon=-1/16$ only the origin limit wins throughout $I$.
At $+1/16$ only the seam wins. These statements do not exclude a
switch outside $I$. For the original transverse units the full
previous switching curve, including the shift and the equality of
the two physical heights, survives every common weight in (1).
A positive factor depending only on the couplings cannot change
any minimizer or tie, although the values and their derivatives
can change.

## Sources and scope

The [joint limit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/093f0cea00ed85175fd8b8f5360cb103507caae5/notes/ray-audit.md), Sections 1, 4–5,
supplies convergence of the **divided** quantity in the thermodynamic
symbol, including moving ratios and the exceptional axes. The
[determinant calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/093f0cea00ed85175fd8b8f5360cb103507caae5/notes/optimum-audit.md), Sections 1–6,
supplies a method for testing a proposed lower bound. Its old
target contains a factor tending to $1-q/2$ at $X=1$ and cannot by
itself establish (2). We replace that target throughout. The
[contact calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/093f0cea00ed85175fd8b8f5360cb103507caae5/notes/switch-curve.md) and
[contact audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/093f0cea00ed85175fd8b8f5360cb103507caae5/notes/curve-audit.md), Sections 1–4, supply the
analytic graph bounds, actual clock counts and per-height errors.
All four checks and the [literature comparison](https://github.com/TECT-OpenPhysics/TECT-YM/blob/093f0cea00ed85175fd8b8f5360cb103507caae5/notes/wilson-reuse.md)
were replayed at the linked revision. The latter matches the
isotropic dispersion at orders four and six to Münster (1985),
Eq. (28) and Table 1. The equal-coupling line has $u=1$, outside
$I$. No optimizer theorem or remainder is imported from that match.
A targeted search for anisotropic lattice glueball dispersion,
mixed energy differences and submodularity found no exact comparison
used here. No priority claim follows.

## Verification

### A stronger limiting estimate

Write $f=\lambda_{\max}(cc^\top+q\,\mathrm{diag}(X,Y,Z))$.
By multiplication by $W_t$, the joint limit gives
$B\to4[f]/(YZ)$ uniformly in the divided sense along any sequence
with convergent $u$ and $t\downarrow0$. We prove
$$
 \frac{[f]}{YZ L_\epsilon}\ \ge\ m(1+X/24),\qquad
 m=\min\left\{\frac{2q(3-q)}{27},\frac{q-1}{(1+\epsilon)^2}\right\}. \tag{4}
$$
Only the two stated contacts can saturate the weaker bound $m$,
including limits on the axes.

We give the changes to the determinant proof in detail. Use $a_1,b_1$
for the single losses called $a,b$ in that proof, distinct from the time
step. For brevity only in this calculation write $a,b$ for them.
At spectral parameter $q+v$, $v>0$, the top solves
$\sum_i c_i^2/(v+qc_i^2)=1$ when at least two cosines are active.
With fewer, use the top $q$, including all missing cosines.
Put $f(X,0,0)=t_0=2+k$, $z=t_0-q$, $D=t_0-qk$, $\delta=1-k$.
The base equation gives $0\le k\le1$, $1-X=kz/D$ and
$X=t_0\delta/D\le3\delta$.
Losses $a,b,d_*$ are the changes down from $t_0$, divided by $z$,
on adding $Y$, $Z$, or both. Single losses increase from zero to
$l$ as follows from the secular equation. We use the pointwise target
$$
 M=m(1+\delta/8)L_\epsilon/z,\qquad
 h=a+b-MYZ,\qquad [f]=z(a+b-d_*).
$$
Thus it suffices to show $d_*\le h$. In this part $M$ is evaluated
once for each point and held fixed when testing the polynomial.

**Endpoint.** The positive or zero root $v_*=z(1-l)$ of
$P(v)=v^2+(q-1)(1+kz/D)v-q(2-q)kz/D$ describes the remaining two
cosines. At $v_0=(z-q+1)/2$,
$$
 4D P(v_0)=\delta((3/2-q)(k^2+3k+4)+k\delta/2).
$$
Move the test point down by $(q-1)\delta/16$. It stays positive
since $q\le200/171$. On this segment $v\le1$, $kz/D\le1$,
and $4D P'(v)\le8(2+2(q-1))$. The resulting loss is strictly
less than $4(3/2-q)\delta$ for $\delta>0$. Hence
$$
 z(2l-1)\ge(q-1)(1+\delta/8)\ge z M YZ.
$$
The last step uses $y(1+\epsilon y)\le 1+\epsilon$. The first
inequality is strict for $k<1$. This handles $Y=Z=1$.
**Correction to both earlier edge arguments.** At $X=Z=1$, $Y>0$,
we have $k=0$, $b=d_*=1$. The [first proof](https://github.com/TECT-OpenPhysics/TECT-YM/blob/093f0cea00ed85175fd8b8f5360cb103507caae5/notes/ray-optimum.md)
and the determinant calculation cited above both reversed an
inequality on this edge. The single equation for $0<Y<1$ gives
$$
 Y=aR_a,\qquad R_a=\frac{2-(2-q)a}{1+(q-1)a}.
$$
The numerator minus the denominator is $1-a$, and twice the
denominator minus the numerator is $qa$. Thus $Y/2\le a\le Y$,
including $Y=1$ by continuity. For example $q=6/5,a=1/2$ gives
$Y=8/11$, disproving the earlier $a\ge Y$. For every $1<q<2$ the
two old targets have $M\le1/6$ and $M\le17/96$, respectively,
since $w\le1$. Hence $a>MY$ still holds. This repairs this step in
both proofs on their original range. The stated minima are unchanged.
For the present stronger target
$z/2\ge(2-200/171)/2>(q-1)(1+1/8)$, and
$z M\le(q-1)(1+1/8)((1+\eta)/(1-\eta))^2<z/2$ on $Q$.
Exchange $Y,Z$ for the other edge.

**Interior test.** Define
$$
 p=D/t_0,\quad g=qk\delta/(t_0z),\quad
 V_a=1-pa,\quad u_a=V_a/(V_a+g),\quad J_a=qa+(1-a)u_a,
 \quad R_a=(t_0-za)/J_a,\quad L_a=1-za/u_a.
$$
Use exchanged expressions for $b$. Subtracting the base secular equation
gives the increasing function
$$
 F(s')=s'(1+g/(1-ps'))-
 \sum_{y\in(Y,Z)}\frac{y(1-s')}{z(1-s')+q(1-y)}.
$$
The sum counts both entries with multiplicity. Its root is $d_*<1$.
The singles give $Y=aR_a$, $1-Y=(1-a)u_a L_a/J_a$,
so $L_a\ge0$. Put $N=MR_a R_b$, $P_a=1-aN$, $P_b=1-bN$,
$U=1-ph$. When $h<1$ the determinant identity from Section 3 of
the linked calculation is
$$
 \mathcal S=\frac{F(h)}{qab}
 =\frac{P_a}{D_a}+\frac{P_b}{D_b}-\frac Nq+
 \frac{g}{qU}\left[p(P_a/V_a+P_b/V_b)-N\right],\qquad
 D_a=z(1-h)J_a/L_a+q(1-a)u_a.
$$
Use zero for the reciprocal if $L_a=0$. This follows by subtracting
the two single equations using $h-a=bP_a$ and $h-b=aP_b$.
At $a\le b$, $z(l-a)\le L_a$ since the derivative of $za/u_a$
is at least $z$, with endpoint at most one. Thus
$z(1-h)\le z(l-a)+z(l-b)\le 2L_a$ by the new endpoint bound.
This recovers the ordered denominator estimate even with the
point-dependent target. If $h\ge1$, no polynomial test is needed.

**Closed rational cover.** The [program](../checks/normalization.py)
uses the interval operations of Sections 4–5 of the determinant
calculation with the following replacements. They cover a continuum
of metrics without sampling $\epsilon$.

* On all boxes use both upper estimates
$$
 zM/(1+\delta/8)\le
 \min\left\{\frac{2q(3-q)}{27}\prod_{y=Y,Z}(1+\eta y),\
 (q-1)\prod_{y=Y,Z}\frac{1-\eta y}{1-\eta}\right\}.
$$
The first product increases with the metric parameter, the second
decreases before taking endpoints since $y\le1$. Use an upper bound
on $Y$ in the first and a lower bound in the second. These are
$\min(1,a_+ R_{a,+})$ and $a_-(t_{0,-}-z_+ a_+)/J_{a,+}$
respectively. Use the same rules for $Z$. On $Q$ the parabola
increases. Only upper bounds on $N$ are needed.
* On $\delta,a,b\le e=1/32$ use the first estimate only, with
$N'\ge N$ given by equality in it. This amounts to replacing
$W_0,T_a,T_b$ in Section 4 by
$$
 W_0=(3-q)(1+\delta/8)/z,\qquad
 T'_a=T_a(1+3\eta aT_a),\qquad T_a=R_a/3
$$
and its exchange. Then $N'=(2q/3)W_0 T'_a T'_b$.
For $W_0-1$ use $\delta(1+(3-q)/8)/z$ and lower bound zero.
Keep the original lower bound for $T_a$. If $T_0$ is its old
upper bound, use $T_0+3\eta eT_0^2$ for the new one. Decrease
$x_R$ in the upper estimate $T_a-1\le c_R\delta-x_R a$ by
$3\eta T_0^2$. Only these product estimates change, since the
single-loss formulas themselves are unaltered. With the enlarged
target the program certifies
$\mathcal S>(2/25)\delta+(1/8)(a+b)$ off the origin on this
box, using $Q$ as one interval. The stronger target suffices
by monotonicity of $F$ in its argument.
* Elsewhere start from $Q\times[0,1]^3$ in $(q,k,a,b)$, bisect
the widest coordinate weighted by $(3,4,5,6)$, and apply the
ordered tests to $a\le b$. Bound $P_a,P_b$ below and require
both positive. For the last test bound the square bracket in
$\mathcal S$ below and multiply it by $g$, using the less favorable
endpoint. Likewise multiply the remaining terms by $qU$.
Positive sum certifies the sign. A second test can discard the
second positive summand and use $D_a\le2J_a+q(1-a)u_a$.
Boxes stop only by proof or exclusion. The maximum depth is 33
and the 18,141 leaves have total relative volume one. The 180
additional cubic evaluations test the residual algebra only.

For $YZ>0$ these signs give $d_*<h$ whenever the joint top is
above $q$. At an axis with this strict spectral separation and
$YZ=0$, $h=d_*<1$ on the axis. In a neighborhood use
$$
 [f]/(zYZ)-M=\frac{q\mathcal S}{R_a R_b F'(\xi)}
$$
by the mean value theorem between $d_*$ and $h$. The derivative has
a finite positive limit, and the test stays strict except at the
origin. For the larger local target use the corresponding $h$.
At the exceptional corner $X=Z=1,Y=0$ the joint limit gives
$4[f]/(YZ)=2(2-q)$ by continuity, agreeing with $a/Y\to1/2$.
The exchanged case is identical. The origin and seam heights in
the limit are $S_0=8q(3-q)/27$, $T_0=4(q-1)$ before the transverse
weight. This completes (4), including equality.

### Why positive couplings give the same two candidates

For (2) it suffices to treat $V=1+X/48$, since every smaller
positive denominator in (1) weakly increases the ratio and both contacts
remain unchanged. In the limit (4) excludes other contacts. The
uniform divided convergence and compactness of $Q$ and the metric
interval then exclude the complement of two fixed small boxes for
all sufficiently small $t$. A uniform absolute bound on the undivided
energies alone would not do so.

At the origin, averaging the mixed derivative over the rectangle
gives local convergence through one derivative in the sine squares
from the simple-root bounds. The limiting slopes of $B$ are
$S_0(1-2q/3)$ in $X$ and $S_0 q/6$ in each transverse variable.
For instance, in the rank-one equation expand the simple root as
$3+p\sum X_i+d_2(\sum X_i)^2+b\sum X_i^2+r(\sum X_i)^3+w(\sum X_i)(\sum X_i^2)+e_3\sum X_i^3+\cdots$.
Multiplying the secular equation by the root gives
$p=q/3-1$, $d_2=-qp/9$, $b=qp/3$,
$r=qp^2/27-qd_2/9$ and $w=-qb/9+(q/9-2q^2/27)p$.
The mixed slopes are $24r$ and $4(3r+w)$.
After division these subtract $S_0/48$ and $S_0\epsilon$
respectively. Both stay strictly positive uniformly.

On the double seam line the limiting slope in $X$ before division
is $4(1-2q/3)$ by subtracting twice the single derivative $q/2-1$
from the base derivative $q/3-1$. After division the slope is
$(4(1-2q/3)-T_0/48)/(1+\epsilon)^2>0$. To leave the line, put
$\sigma=2-Y-Z$. Use the full scaled graph of Section 4 of the
contact audit, with its common affine part removed. With
$d_t(X)$ the equal transverse diagonal on the line, the vector
$((29/5)\sigma,\sqrt{1-Y},\sqrt{1-Z})$ gives a joint top at
least $d_t(X)+(28/5)\sigma$ near the seam. Indeed the first-row
slack divided by $\sigma$ tends uniformly to $1-(29/5)(q-1)>0$,
and in each transverse row the gained coefficient $29/5$ exceeds
$28/5+(q-1)$. Vanishing components are permitted after a scalar
shift to a nonnegative matrix. The two subtracted single terms
increase by at most $2.45\sigma$ in total since $2/(2-q)<2.45$.
Thus the positive bracket strictly increases. Its transverse
denominator decreases since each $y(1+\epsilon y)$ is increasing.
This proves the local exclusion even for unequal approaches to
the double eigenvalue. No reciprocal internal gap is used.

### Crossing location and the first correction

Put $C=(1+\epsilon)^2$ and $G=CS-T$. The fixed candidates give
an equality exactly at $G=0$. From the leading heights,
$$
 G_0=C\,\frac{16(1+3u)}{27(1+u)^2}-\frac{4(1-u)}{1+u}.
$$
The sign is that of (3). For the first correction use the actual
degree-six contact coefficients from the contact audit,
$$
 J=1+(-7/48-u/12)x,\quad O=u+(12u/16-7u^2/24)x,\quad
 A=u+(10u/16-7u^2/24)x,\quad l=J+A,\quad w=2J-O+A,
 \quad m_c=1+u-7x/48.
$$
They include the two positive-time clock counts. Define $G_1$
by differentiation at $x=0$ of
$$
 C\frac{8w(3l-w)}{27lm_c}-\frac{4(J-O)}{m_c}.
$$
Indeed the single and paired quadratic recurrences give
$p_i=i(w/3-l)$, $b_i=p_i(w-il-p_i)/(3l)$, so that the first
numerator is $4(b_2-2b_1)$. The double top is $w$ on the
two transverse lines. Using the other line would give zero
for the seam bracket.

For $0<t\le 2^{-62}$ the sum of the absolute errors in the two
heights through first order is at most $2^{91}x^2$ on the
complex ratio disks of radius $1/100$ from the contact audit.
We use the positive sum of its two numerator budgets divided by
$1.6$, plus both denominator and Taylor errors, before any
subtraction. Thus for fixed $\epsilon$,
$$
 |G-G_0-xG_1|\le2^{92}x^2,\quad
 |\partial_u(G-G_0-xG_1)|\le2^{99}x^2,\quad
 |G_1|\le8192,\quad |G_1'|\le819200.
$$
The latter bounds use $|S_{\rm retained}|,|T_{\rm retained}|<32$
on $|x|\le1/64$ and Cauchy. Direct differentiation on $I$ gives
$2.4<G_0'<2.8$ and $|G_0''|<100$. Hence $2<G_u<3$.
Endpoint signs at $\epsilon=\pm1/50,\pm1/16$ follow by rational
substitution with leading margins above $1/100$ at the relevant
ends. Since $G_\epsilon=2(1+\epsilon)S>0$, every internal root
decreases strictly with the metric parameter.

For $|\epsilon|\le1/50$ let $u_e$ solve (3). Uniformly,
$$
 \left|u_{\rm sw}-u_e+\frac{G_1(u_e)}{G_0'(u_e)}x\right|
 \le 2^{92}x^2.                                               \tag{5}
$$
The trial displacement is at most $4096x$, well inside the
endpoint margins. The residual divided by $x^2$ is bounded by
$50(4096)^2+819200(4096)+2^{92}<2^{93}$. Divide by the slope 2.

Even a perturbation vanishing in the joint limit can change the
first shift. At $\epsilon=cx$, let $u_c=(\sqrt{73}-2)/9$,
$h=4(1-u_c)/(1+u_c)$ and $D_1=(263457-30563\sqrt{73})/1728$.
The implicit equation now has the first displacement
$$
 u_{\rm sw}=u_c-\frac{D_1+2ch}{G_0'(u_c;0)}x+O_c(x^2).
$$
Here $D_1$ is obtained from the displayed contact formula at
$\epsilon=0$. It satisfies $0<D_1<4h$, so $c=0$ and $c=-2$
give opposite displacements in both $u$ and its positive square root.
At $c=-D_1/(2h)$ the first shift cancels. This last choice is a
calibration, not a prediction.

## Adopted results

The switch is robust against removing the common weight. The
competition between a small-momentum response and a zone-boundary
response persists for a range of transverse units, but its numerical
location depends on how the comparison weights finite momentum.
The following controls distinguish this effect from actual energy.

* For any $e\ge1/16$, $(1+ey)/(1+y/16)$ increases on $[0,1]$.
  Relative to the positive endpoint of our tested interval, the
  extra denominator is greatest at the double seam. Therefore the
  seam still wins throughout $I$. This includes $e=1/3$, which
  cancels the quartic term of $4y(1+y/3)$ in its expansion in the
  angle. It also holds for the squared-angle convention
  $y\mapsto(\arcsin\sqrt y)^2$. Indeed
  $(\arcsin\sqrt y)^2/y=1+y/3+\cdots$ has positive subsequent
  coefficients by squaring the arcsine series, so its ratio to
  $1+y/16$ increases. Continue to $y=1$ by continuity.
* Equality of the two contact factors alone is insufficient.
  With $\epsilon=0$ and $V=1+X/3$, the limiting origin slope
  becomes $S_0(1-2q/3-1/3)<0$. This persists for small positive
  $t$. At the old tie a small fixed positive $X$ and sufficiently
  small positive $Y,Z$ beat **both** contacts. This is an
  actual-energy comparison with a changed unit. It does not
  identify the new minimizer.
* Without the division by $YZ$ the positive dimensionless saving
  $-a[E]$ has infimum zero throughout this window by continuity
  at either missing increment. Positive reweighting preserves
  the sign. The zero-infimum test cannot select this switch.

There is still an exact way to specify the old crossing directly
from the dispersion. In angle coordinates the equality is
$$
 4\,\partial_{p_2}^2\partial_{p_3}^2 E(0)=
 E(0,\pi,\pi)-E(0,\pi,0)-E(0,0,\pi)+E(0).
$$
Indeed each sine square supplies a second derivative of one half,
and $YZ=1$ at the double seam. The coupling scale and time step
cancel. This is a comparison of a local derivative and a particular
finite difference in the specified lattice units. No change of the
ground state or of the minimizing energy momentum is entailed.

## Limits and pending checks

The [fraction check](../checks/normalization.py) implements (4)
and scalar tests. The [Lean file](../checks/PlaquetteNormalization.lean)
verifies ten scalar steps including the repaired edge. Neither
verifies the analytic Wilson construction end to end. The result is
internal, uses previously derived analytic inputs and makes no claim
of external review, exact finite-grid switching, arbitrary coupling
or normalization, phase transition, microscopic TECT derivation,
continuum mass gap or priority.
