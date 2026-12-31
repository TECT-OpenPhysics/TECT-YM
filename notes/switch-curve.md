# Where the Wilson saving changes its global optimizer

## Result

The tie in the limiting problem moves to a smaller ratio when the
couplings are positive. Set
$$
 r=s/t,\quad u=r^2,\quad x=t^2,\quad v=\sqrt{73},\qquad
 u_c=(v-2)/9,\quad r_c=\sqrt{u_c},\qquad I=[71/100,3/4].
$$
Here $s,t$ are respectively the spatial and temporal Wilson couplings.
Work in the thermodynamic limit of the periodic spatial cubes. In the
window $u\in I$ there is a unique switching ratio for all sufficiently
small positive $t$. It is analytic in $x$ at zero, with
$$
 \boxed{\displaystyle r_{\rm sw}(t)=r_c-\kappa t^2+e(t),\quad
 \kappa=\frac{28324-1259v}{7776\,v\,r_c},\quad |e(t)|\le2^{94}t^4.}       \tag{1}
$$
Thus $0.85270834829823<r_c<0.85270834829824$ and
$0.3100857858945<\kappa<0.3100857858946$. The bound in (1) and
uniqueness for the **two values** hold for $0<t\le2^{-62}$.
The **global** comparison below holds for $0<t<t_g$ for some common
$t_g\in(0,2^{-62}]$. We have no numerical lower bound on $t_g$.

Use the four-dimensional Euclidean SU(2) Wilson model, all dynamical
links and representations, the gauge invariant row with probability
Haar measure, no gauge fixing, and stationary two-sided time reflected
at zero. Keep $\hbar=1$, spacing $\ell>0$, original time $na$ with
step duration $a>0$, and physical momentum $p/\ell$. Use the lowest
centered plaquette band energy $E$. With $X_i=\sin^2(p_i/2)$,
$(X,Y,Z)=(X_1,X_2,X_3)$, $c_i=\sqrt{1-X_i}$, set
$$
 [f]=f(X,Y,Z)-f(X,Y,0)-f(X,0,Z)+f(X,0,0).
$$
For modified Bessel functions at $t$ put $\nu=(I_2/I_1)^2$,
$j=I_3/I_1$, $d(z)=z/(1-z)$ and define
$$
 \alpha=s^2(d(\nu)+3d(\nu j)-4d(\nu^2))/16,\quad\beta=s^4/256,
 \qquad R=\frac{-a[E]}{YZ(\alpha c_1+\beta)}\quad (YZ>0).
$$
Write $R_\pi$ for $R$ at momentum $(0,\pi,\pi)$ modulo periods,
and $R_0$ for the limiting value at zero, equivalently
$-4a\,\partial_{p_2}^2\partial_{p_3}^2 E(0)/(\alpha+\beta)$.
The factor four accounts for the two second angle derivatives of
squared half-angle sines. For $u\in I$, $0<t<t_g$,
$$
 \inf_{YZ>0}R=\min(R_0,R_\pi).
$$

| Ratio within the window | Global behavior on the original domain |
|---|---|
| $r<r_{\rm sw}(t)$ | $R_0<R_\pi$. The infimum is approached only towards the origin and is not attained. |
| $r=r_{\rm sw}(t)$ | $R_0=R_\pi$. The double seam attains the infimum. The origin also gives this limit. |
| $r>r_{\rm sw}(t)$ | $R_\pi<R_0$. The double seam is the unique minimizer. |

Even at equality the seam is the only admissible minimizing point.
The first coordinate is the common momentum throughout. This is a
switch of a normalized comparison, with no change of energy minimum
or assertion of a thermodynamic phase transition.

## 1. Inputs and regularity under changes of ratio

We use the [joint limit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/96991959be0c11854211aec2943b224b88c76a5c/notes/ray-audit.md), the [limiting classification](https://github.com/TECT-OpenPhysics/TECT-YM/blob/96991959be0c11854211aec2943b224b88c76a5c/notes/optimum-audit.md), the [disk expansion](https://github.com/TECT-OpenPhysics/TECT-YM/blob/96991959be0c11854211aec2943b224b88c76a5c/notes/switch-audit.md)
and the [contact audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/96991959be0c11854211aec2943b224b88c76a5c/notes/optimum-check.md). Specifically, we share the
physical graph and its analytic bounds, the low-degree incidence
coefficients, the support counts and the classification of the
limiting contacts. The previous positive-coupling classification
fixed the ratio. We must check the dependence on that ratio before
differentiating or excluding a competing minimum.

At finite volume multiplication by the Haar-unit Perron vector
$\Omega$ identifies the stationary transition
$K(\Omega f)/(\lambda_0\Omega)$ with the true symmetric transfer
$K/\lambda_0$ on the centered space. The physical three-orientation
log graph has top $-aE-4\log(I_2/I_1)$ in the limit. We remove only
common scalar terms affine in the sine squares, which have zero
bracket. Use the matrix $B$ of the joint limit after division by
$4(\alpha+\beta)$, and denote its spectral abscissa by $F$. Then
$$
 R=4[F]/(YZ W_t),\qquad W_t=(\alpha c_1+\beta)/(\alpha+\beta).
$$
For $q=2/(1+u)$, $g=q-1$ and $D=\mathrm{diag}(X,Y,Z)$ the reference
is $cc^\top+qD$, with top $f_q$, weight $W=1-q/2+qc_1/2$ and
$H_q=4[f_q]/(YZ W)$. The positive denominator is retained even for
derivatives along the common momentum.

At spatial order $n$ and temporal order $m$ the log coefficient
has absolute row bound $(28/223)2^{17n}4^m$. The total doubled
frequency is at most $3n$. Reflection and the two face-center
offsets give an odd frequency exactly on the two changing normals,
and a full period shift is diagonal sign conjugation. Factoring
$c_i c_j$ from the off-diagonal $ij$ leaves polynomials in the
sine squares. Their cost through three derivatives is bounded by
$(1+3n)^3 3^{3n}$ by the Chebyshev recurrence. The stabilized
series therefore converges uniformly with these derivatives on a
smaller coupling disk. In particular the $C^3$ estimates of the
contact audit are uniform on $I$ since $s/t$ is bounded and bounded
away from zero. The off-diagonal factors after stripping are
$1+O(t^2)$ and diagonals are $1+g X_i+O(t^2)$. The characteristic
coefficients pair all the square roots in permutation cycles,
including for nonsymmetric matrices.

The temporal continuation is even by the joint input. For **every**
fixed spatial order, parity with both insertion marks included
requires the odd faces to form a closed binary surface. On large
enough tori its dual one-cochain has zero periods, since any nonzero
period needs at least $N^2$ edges. Thus it is a cut, of even size
by even valence. The spatial order must be even. Coefficient
stabilization gives this to all orders in infinite volume.
After subtracting the constant scalar, the motion starts at total
degree four with terms $s^2t^2$ and $s^4$. The substitution
$s=\sqrt u\,t$ and division by $U=s^2t^2/256$ now give an analytic
extension in $(u,x)$ near $I\times\{0\}$. The point $t=0$ here
is a series endpoint, not a physical centered state.

## 2. The two physical values and an exact sign function

Use the disk coefficients before specializing $u$. They are
obtained separately at bidegrees $(2,2),(4,0),(2,4),(4,2),(6,0)$
in $(s,t)$, so changing the ratio requires no extrapolation from
a single measured coefficient. In units $U$ the weights on
link-adjacent, opposite and additional perpendicular incidences are
$$
 a_1=1+(-7/48-u/12)x,\quad a_2=u+(12u/16-7u^2/24)x,\quad
 a_3=u+(10u/16-7u^2/24)x.
$$
Off the diagonal this gives $4(a_1+a_3)c_i c_j$ and on the diagonal
$4(a_1-a_2)X_i$ modulo a common affine scalar. Define
$$
 L=a_1+a_3=1+u+Ax,\qquad T=2a_1-a_2+a_3=2+B_1x,
 \qquad A=\frac{-7+26u-14u^2}{48},\quad B_1=-\frac{7(1+u)}{24}.
$$
The retained matrix is $4(Lcc^\top+TD)$. The four tops
after division by four at origin, two singles and seam are
$3L,2L,2L,T$. Reflection kills all off-diagonals incident to a
missing cosine. Exchange keeps the seam pair exactly equal and
the pair is separated from the third state. At zero the top is
simple. The mixed $YZ$ coefficient of the retained top before
division by four is $8T(3L-T)/(27L)$, by expanding
$\sum_i L(1-X_i)/(\lambda-TX_i)=1$ at $\lambda=3L$ and multiplying
by four. The seam bracket is $4(T-L)$.

Define the **exact** sign function by
$$
 P(u,x)=\frac{27L}{4}\frac{\alpha+\beta}{U}\,(R_0-R_\pi).
$$
The multiplier is positive on the real window. This uses the
original denominator identically and avoids approximating it.
The two roots at the seam are represented by their common diagonal,
so this sign function is analytic even though the nearby ordered
bands need not be analytic in momentum. We obtain
$$
 \begin{aligned}
 P&=27L^2-21LT-2T^2+O(x^2)\\
  &=P_0(u)+xP_1(u)+\mathcal E(u,x),\\
 P_0(u)&=27u^2+12u-23,\qquad
 P_1(u)=(322+634u+1530u^2-756u^3)/48 .
 \end{aligned}                                                    \tag{2}
$$

## 3. Error and derivative on an explicit interval

For real $0<t\le2^{-62}$ we show
$$
 |\mathcal E|\le2^{98}x^2,\qquad
 |\partial_u\mathcal E|\le2^{105}x^2,\qquad 50<P_u<53.          \tag{3}
$$
For Cauchy in $u$ work on disks of radius $1/100$ around the
interval. In particular $0<|u|<1$ and $|s|\le t$. Use the
continued graph entries and the analytic roots specified below,
never an ordering of complex eigenvalues.

In the support estimate of Section 3 of the disk calculation,
replace $(0.728)^{n/2-1}$ by 1 to dominate $|u|^{n/2-1}$ at
spatial orders $n=2,4,6,8$. The tail at orders at least ten still
uses $|s|^8/t^6\le |s|^2\le 2^{-124}$. Explicitly, for
$i=(n+2)/2$, put
$$
 A_i=\sum_{k=0}^{i-1}12^k k!\binom{i-1}k,\qquad
 B_i=\mathbf1_{i\ge3}(i+3)13^{i-3}(i+2)!/5!+10\mathbf1_{i=5}.
$$
The operator error in units $U$, divided by $x^2$, is bounded by
$$
 512(0.32)\frac43\sum_{n=2,4,6,8}
 (n+2)4^{8-n} f^n \{A_i(8i)^n+B_i(8n)^n\}
 +1024\frac{28}{223}(2^{17}f)^{10}2^{-124}.
$$
It is below $2^{76}$ at real corners with $f=1$, and below
$2^{82}$ on $X=0$, $|Y|,|Z|\le1/32$ with $f=(6/5)^3$.
These bounds use the original sparse support and temporal Cauchy
estimates independent of $u$, before any real eigenvalue selection.

On these disks $|A|,|B_1|<1$, $1.69<|L|<1.77$,
$1.99<|T|<2.01$. At real momenta of the four corners the retained
matrix is normal even for complex coefficients: $D$ kills $c$
there. The relevant clusters have separation greater than $4/5$
by the bounds on $|T|-|L|$ and $2|L|-|T|$. Homotopy and the normal
resolvent keep each selected eigenvalue within the operator error
of its retained value. The double root stays equal by symmetry.
Thus the bracket error costs at most $4\cdot2^{76}x^2$.

For the mixed coefficient divide by $4L$. The retained matrix
is within $1/5$ of the all-ones matrix since the change of each
cosine is at most $1/60$ and $|T/L|<2$. The scaled perturbation
costs less than $1/1000$. The resolvent circle of radius $3/2$
about 3 bounds the simple projection by two throughout the segment.
The rank-one trace derivative bounds the eigenvalue displacement
after undoing the scale by twice the unscaled error. Cauchy in
$Y,Z$ adds $32^2$. The quadratic coefficient from the retained
polynomial costs at most $27+21+2=50$. Consequently
$$
 \frac{27(1.77)}4\left(2\cdot32^2\cdot2^{82}+4\cdot2^{76}\right)
 +50<2^{98}.
$$
Cauchy in $u$ now costs 100. With $|P_1|<70$ and $|P_1'|<125$
on $I$, (3) follows. In particular a small bound on the values alone
was not used to infer monotonicity. $P_0$ is below $-4/5$ at the
left endpoint and above 1 at the right, so the opposite signs persist.

## 4. Location, direction and an error check

There is exactly one zero $u_{\rm sw}(x)$ of the **actual** $P$ on
$I$ at every stated positive $t$. This implicit equation specifies
the ratio beyond the displayed series. The analytic implicit
function theorem applies at $(u_c,0)$ since
$$
 P_0'(u_c)=6v,\quad P_1(u_c)=(28324-1259v)/648,\qquad
 b=\frac{P_1(u_c)}{6v}\in(0.5288254766417,0.5288254766418).
$$
Set $y=u_c-bx\in I$. By Taylor expansion of the quadratic $P_0$,
the mean value bound for $P_1$ and (3),
$$
 |P(y,x)|\le(27+125+2^{98})x^2<32\cdot2^{94}x^2 .
$$
The derivative bound gives $|u_{\rm sw}-y|\le2^{94}x^2$.
To pass to the **ratio** use $\kappa=b/(2r_c)$ and
$(r_c-\kappa x)^2=y+\kappa^2x^2$. The sum of the two positive
square roots exceeds 1.6. This proves (1), including its stated
error constant. The analytic branch is decreasing for sufficiently
small positive $t$ because its derivative in $x$ starts at
$-\kappa<0$. For the full two-value interval the following
enclosure already fixes the direction.
$$
 r_c-0.31009t^2 < r_{\rm sw}(t) < r_c-0.31008t^2 .
$$
For example $r=r_c-0.32t^2$ puts the origin lower while
$r=r_c-0.30t^2$ puts the seam lower. The formula with only the
first correction need not order points within the remainder.
At fixed $r_c$, undoing the multiplier in (2) recovers the
earlier positive origin excess coefficient
$4P_1(u_c)/(27(1+u_c)^2)$.

## 5. Why the crossing decides the entire momentum problem

The tilt of the two contact heights does not by itself preclude a
third lower value. We give the uniform neighborhood argument.
For all $u\in I$ one has $1.14<q<1.17$. Every limiting inequality
below has slack on this compact interval. For any sequence
$t\downarrow0$, $u\to u_*\in I$, the joint calculation gives
uniform convergence of the **divided** $R$ to $H_{2/(1+u_*)}$.
This includes sequences tending to a missing axis, in particular
the corner where a single derivative at a double eigenvalue
would be unjustified. The limiting classification at each such
$u_*$ leaves only the origin and double seam as possible contacts.

Near the origin the simple gap is three at the reference point.
Uniform $C^3$ convergence of the simple root gives $C^1$ convergence
of the divided extension by averaging $F_{YZ}$ over the shrinking
rectangle. In the contact audit formulas put $p=1-q/3$,
$d_2=qp/9$, $h_3=qp(3-2q)/81$. The reference slopes are
$$
 H_X(0)=24h_3+2qd_2>0.29,\qquad
 H_Y(0)=H_Z(0)=4q^2(3-q)/81>0.11 .
$$
Here the origin bracket coefficient is $2d_2$. Replacing it by
$g$ in the weight derivative would silently impose the old tie.
Thus throughout a fixed small box, for all sufficiently small $t$,
$$
 R-R_0\ge 0.25X+0.10(Y+Z).
$$

Near the seam let $\sigma=2-Y-Z$. On its line the joint top is
an equal diagonal pair, and the other three terms are simple.
The common derivative of the divided line comparison tends to
$4(1-2q/3)+qg>1$. For $\sigma>0$ put $\theta=(1-Y)/\sigma$.
Eliminate only the first state as in the contact audit. The
denominator tends to $g>0.14$. After subtracting the common
diagonal on the line and dividing by $\sigma$, the remaining
block tends to
$$
 \begin{pmatrix}
 h\theta & k\sqrt{\theta(1-\theta)}\\
 k\sqrt{\theta(1-\theta)} & h(1-\theta)
 \end{pmatrix},\quad h=1/g-g,\quad k=1/g+1 .
$$
Indeed the diagonal errors after subtraction are $O(t^2)\sigma$
before division by the stripped derivative bounds. Each coupling
product through the first state carries a factor $1-Y$, $1-Z$
or their geometric mean. This holds for arbitrarily unequal
departures, without assuming symmetric graph coordinates.
The limiting scaled discriminant is at least $h^2$ since $k>h>0$.
Its upper root is at least $h$, uniformly in $\theta$. Each subtracted single has limiting slope $2/(2-q)$ in its own departure, by differentiating $2/\lambda+(1-Y)/(\lambda-qY)=1$ at $Y=1$ with respect to $1-Y$. Restoring
the single terms and the weight gives limiting transverse slope
at least $4(1/g-2/(2-q))>13$. All these limits are joint in
$t,X,\sigma$ with $u$ in the window: otherwise take convergent
subsequences of $u,\theta$ and apply the same estimates there.
It follows on a fixed small seam box that
$$
 R-R_\pi\ge X+12\sigma .
$$

Outside the two open boxes a vanishing or negative excess over
the smaller contact along any sequence $t\downarrow0$ would,
by compactness and divided convergence, give a third limiting
contact. Hence the excess there has a common strictly positive
lower bound. The boxes and this last bound establish the claimed
global classification, without using a finite momentum mesh.
At equality there are two optimal limits but just one attained
minimum. In particular the infimum as a function of $r$ has a
corner. The left derivative minus the right one is the derivative
of $R_0-R_\pi$ there, strictly positive by (3) and $du/dr=2r$.

## 6. Scope of the checks

The [rational check](../checks/switch_curve.py) recomputes the
retained polynomial, radical enclosures, operator and derivative
allowances and uniform limiting margins. The
[Lean file](../checks/PlaquetteSwitchCurve.lean) verifies ten
scalar steps. They do not certify the analytic graph, support
estimates or global exclusion. This is an internal result awaiting
independent review. Individual finite grids do not contain the
origin limit on the original domain. We have not computed their
switches, extended to arbitrary couplings, derived microscopic
TECT dynamics or constructed a continuum Yang-Mills theory.
