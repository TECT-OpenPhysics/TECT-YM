# A strip around the common pi plane

## 1. Energy comparison

Consider the dynamical SU(2) Wilson lattice in four Euclidean dimensions.
Keep the original positive spacings $\ell,a$, dimensionless momenta
$p=(x,y,z)$, physical momenta $p/\ell$, time $na$ and $\hbar=1$.
Use the periodic cubic spatial grid of side $N\ge6$ or the limiting
dispersion. On the untruncated gauge invariant Haar row let
$M=\exp(s\sum_f\chi_f/4)$ with full fundamental traces and
$K=M A_t M$ with probability temporal product density proportional
per quaternion link to $\exp(t X\cdot Y)$. For the Haar-unit positive
Perron vector $\Omega$ use $K(\Omega f)/(\Lambda\Omega)$, with the
actual Perron eigenvalue $\Lambda$, in density $\Omega^2$. Time is
two-sided and reversible under $n\mapsto-n$. No gauge fixing is used.

Let $E$ be the least centered energy at the specified momentum,
selected by the maximum of the three upper rates. Put
$$
 [f]=f(x,y,z)+f(x,0,0)-f(x,y,0)-f(x,0,z),\qquad D=-a[E].
$$
A positive $D$ means that the presence of $y$ lowers the cost of
adding $z$. It does not require positive individual increments.

Use modified Bessel functions $k=I_2(t)/I_1(t)$, $j=I_3(t)/I_1(t)$,
$v=k^2$, $d(q)=q/(1-q)$, and write
$$
 A_2=(d(v)+3d(vj)-4d(v^2))/16,\quad
 \alpha=s^2 A_2,\quad \beta=s^4/256,\quad \sigma=(2^{62}s)^2.
$$
Use principal representatives and put
$$
 u=|\cos(x/2)|,\quad A=u^2,\quad B=\cos^2(y/2),\quad C=\cos^2(z/2),
 \quad Y=1-B,\quad Z=1-C.
$$
**Sufficient conditions and conclusion.** For any choice of common
axis take
$$
 0<t\le13/10,\quad 0<s\le 2^{-62},\quad
 \alpha\ge 2\cdot10^{12}\beta,\qquad u\le10^{-12}.               \tag{1}
$$
For example $s\le 10^{-7}t$ suffices for the clock condition since
$A_2\ge t^2/600$. Every fixed allowed positive $t$ qualifies for
all sufficiently small $s$. For all transverse momenta with $YZ>0$,
$$
 \boxed{D> YZ(\beta+b u/4)\ \ge\ YZ(\beta+\alpha u/5).}          \tag{2}
$$
Here $b$ is the through-fourth shared-link coefficient defined below.
Equality $D=0$ holds when $YZ=0$. The guaranteed distance from $\pi$
on the momentum circle is $2\arcsin(10^{-12})$ on either side.
This is a sufficient width, with no claim to optimality. In finite
volume the result applies only to actual grid points. In particular
some grids have no such point and many have only the exact plane.

## 2. Inputs and approximation to be proved

Take Sections 1 through 4 of the
[plane audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/40cc190c5196c453970062a6ffd56ca55a7dd6ce/notes/common-audit.md)
and Sections 2 through 4 and 6 of the
[radius audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/40cc190c5196c453970062a6ffd56ca55a7dd6ce/notes/radius-audit.md)
as analytic inputs. These include the stationary graph, the local
propagation bounds and the physical identification in the
[momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/40cc190c5196c453970062a6ffd56ca55a7dd6ce/notes/momentum-audit.md)
and [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/40cc190c5196c453970062a6ffd56ca55a7dd6ce/notes/curvature-audit.md).
All four characters are nonconstant. The two $N^{-3/2}$ factors
leave one copy per displacement. The compression of the whole
three-state graph has real physical rates divided by $k^4$ in
$[127/128,129/128]$, with all others at most $73/128$.
For its logarithm, the largest eigenvalue is $\log r$ with
$r=\exp(-aE)/k^4$, hence $D=[\log r]$.

Write $c=(u,\sqrt B,\sqrt C)^t$, $D_c=\operatorname{diag}(A,B,C)$,
$T=A+B+C$, $L=T-1$, $N_c=cc^t-2D_c$. The center phases give
$$
 J=4(LI+N_c),\qquad O=4D_c-2I,\qquad J_\perp=4(cc^t-D_c).
$$
Reflections give cosine products. A reciprocal shift changes signs
by diagonal conjugation. In the notation of (6) of the plane audit,
$$
 \log G=gI+bJ+\beta(P_o O+P J_\perp+mJ^2)+E_6.
$$
We use $|b-\alpha|\le10^{-14}\alpha+4\beta$ from the nonzero
grid comparison at $(2\pi/N,0,0)$ of the radius audit, valid also
at odd periods. The coefficients $P_o,P,m$ are the cut sums of
Section 2 of the plane audit, with
$1\le P_o<3.01$, $0.78<P<3$, $2\le S=P_o+P<6.01$ and
$|m|<0.052$. In particular
$$
 \delta=\beta/b\le10^{-12},\quad w=u+\delta\le2\cdot10^{-12},
 \quad \eta=\delta\sigma.
$$
This $w$ denotes a width in the estimates here.

Put $R=B+C$, $H=BC/R$ extended by zero, $q=S\delta$, and define
$$
 f(H)=qH+\sqrt{q^2 H^2+4u^2H}.
$$
We will show
$$
 \boxed{\left|D-4b[f(H)]-32\beta mYZ\right|
 \le4bYZ(10^9 w^2+0.01\eta).}                                  \tag{3}
$$
The square root treats the mixing and the existing splitting
together. Separate pointwise error bounds would lose the factor $YZ$.

## 3. The sign of the mixed term

On positive rectangles $2H_B H_C=H H_{BC}$ with
$H_{BC}=2BC/R^3$. For $g_*=\sqrt{q^2 H^2+4u^2H}$,
$$
 g_*'=(q^2H+2u^2)/g_*,\qquad g_*''=-4u^4/g_*^3,\qquad
 -H g_*''\le g_*'/2 .
$$
Squaring gives $g_*'\ge q$ and $g_*'\ge u/\sqrt H$.
Since $H\le1/2$, it follows that
$$
 f'+Hf''/2\ge q+3g_*'/4\ge 3q/2+u/3.
$$
Integrate the mixed derivative up to $(1,1)$ and use continuity at
zero. Direct subtraction gives
$$
 [H]=YZ\frac{R+2BC}{2R(1+B)(1+C)}\ge YZ/4
$$
with quotient $1/2$ at the origin. The numerator after clearing
the inequality is $B(1-B)+C(1-C)+BC(2-R)$. Thus
$[f(H)]\ge YZ(3q/8+u/12)$. The error in (3) divided by $4bYZ$
is at most $0.012w$. Even charging $8|m|\delta$ against the
positive part gives (2).

## 4. Three roots and small transverse cosines

Subtract the scalar $g+4bL+\beta(-2P_o+16mL^2)$ and divide
the remaining matrix by $4b$. Its symmetric polynomial part is
$$
 M_{ii}=D_{c,ii}(-1+\delta(P_o+4m(2-T))),\qquad
 M_{ij}=c_i c_j(1+\delta(P+4m(T-2+2D_{c,kk})))\quad(i\ne j)
$$
where $k$ is the remaining index. This follows by squaring $N_c$.
The remaining error $U=E_6/(4b)$ can be directed. We keep it
**without subtracting any of its diagonals**. The subtracted
scalar contributes exactly $32\beta mYZ$.

Lift shortest displacements with ties split under all reflections.
The absolute spatial row at degree $n\ge6$ costs at most
$0.6(s/(3/65536))^n/(4b)$ and the individual frequencies are
at most $3n/2$. Summed with weight $(n/6)^4$ the cost is below
$2.5\cdot10^{-10}\eta$ by the geometric series. Use this
interpolation for the error only. Its eigenvalues need physical
interpretation only at grid points.

For $R>0$ rotate the last two coordinates to
$(\sqrt C,\sqrt B)/\sqrt R$ and $(\sqrt B,-\sqrt C)/\sqrt R$.
In the first two coordinates the leading matrix is
$$
 K_0=\begin{pmatrix}0&2u\sqrt H\\2u\sqrt H&2qH\end{pmatrix}.
$$
The two transverse polynomial coefficients add to $S+8mA$,
so the exact polynomial second diagonal is $2\delta H(S+8mA)$.
The top of $K_0$ is $f(H)$. The polynomial correction in this
block costs at most $30w^2$ in operator norm, the coupling to
the last coordinate at most $18w\sqrt R$, and the last diagonal
is at most $-0.99R$. Indeed the transverse perturbation has
entries bounded by $6\delta c_i c_j$ in absolute value and the
first-row interaction has length at most $2u\sqrt R$.
Completing the square against $0.99R$ and testing the upper
compression from below give an error below $400w^2$.
At $R=0$ the polynomial top is zero directly.

On a physical character use a real orthogonal Schur basis for
$M+U$. All its eigenvalues are real. The off-diagonal entries
of the rotated symmetric $M$ are bounded by $\|U\|_2$ by the
zero lower triangle and symmetry. The diagonal changes by at
most that amount. Thus the sorted top changes by at most
$3\|U\|_2$ relative to $M$. Writing $e$ for the top of $M+U$
minus $f(H)$, we have at all physical points
$$
 |e|\le 1000w^2+10^{-8}\eta.                                  \tag{4}
$$
For $B,C\le3/4$ the four values in the bracket suffice, since
$YZ\ge1/16$. No gap estimate at $R=0$ is needed.

## 5. Keep both upper states

Use two rectangles. On $B,C\ge1/2$ use both variables. On
$B\ge3/4$, $0\le C\le1/2$ vary only $B$. All estimates include
the reflected rectangles obtained by interchanging $B,C$.
At each point take the sum of absolute Taylor coefficients times
$l^{\rm degree}$ with $l=1/100$, keeping each active exponent
at most one. This is a submultiplicative norm on truncated jets.
For example the mixed derivative costs $10^4$ times the norm.
For matrices the following bounds are per entry.

A frequency $h$ in an active variable costs $3h^2$ for a derivative
by the Chebyshev polynomial in the half cosine. Hence
$$
 \|U_{ij}\|_{\rm jet}\le 2.5\cdot10^{-10}(1+243l)^2\eta
 \le 3\cdot10^{-9}\eta.
$$
In the one-variable rectangle, remove a factor $u$ on entries
12 and 13 and a factor $\sqrt C$ on 13 and 23, also for the
reverse directions. Half frequencies at the differing axes give
these factors exactly, at cost at most $2|h|$ each by the odd
cosine polynomial or the multiple-angle sine bound. The quotients
extend to zero. Their jets cost at most
$2.5\cdot10^{-10}18^2(1+243l)\eta<4\cdot10^{-7}\eta$.
These estimates use at most fourth powers of frequencies.

In the rotated basis write
$$
 M+U=\begin{pmatrix}K_1&V\\ W&-R+d_1\end{pmatrix}.
$$
Direct product estimates give the following jet bounds
$$
 \|K_1-K_0\|\le 30w^2+6\cdot10^{-8}\eta,\qquad
 \|K_1\|,\|V\|,\|W\|,\|d_1\|\le60w.                           \tag{5}
$$
For detail, $\sqrt B,\sqrt C$ cost at most $1.02$ each,
$R^{-1/2}$ at most $1.2$, $R^{-1}$ at most $1.4$. The rotation
entries cost at most $1.3$. The two coefficients multiplying
$\delta$ in $M$ cost below 6. Each rotated transverse error has
at most four products with two rotation entries. For $K_1-K_0$
use the second diagonal formula above and on the first row or
column the factors $u^2$ and $u\delta$. In the one-variable case
we have additionally
$$
 \|V_1\|,\|W_1\|\le5u,\quad
 \|V_2\|,\|W_2\|\le60w\sqrt C,\quad
 \|(K_1-K_0)_{12,21}\|\le30w u\sqrt C.                         \tag{6}
$$
The last notation bounds either entry separately. In the second
bound both transverse diagonal terms have a rotation factor
$\sqrt C$, and both off-diagonals already contain it. In the last
bound the term from axis 2 has that rotation factor while the term
from axis 3 contains it before rotation.

Use the invariant graph with last coordinate $X$ times the first
two. Solve
$$
 X=R^{-1}(W+d_1 X-X K_1-X V X),\qquad K_2=K_1+VX.
$$
Iteration on the jet ball $\|X\|\le100w$ is a contraction.
Indeed the image costs at most
$1.4(60w+180w\cdot100w+120w(100w)^2)$ and the Lipschitz
constant at most $1.4(180w+240w\cdot100w)$. This also gives the
actual derivatives by implicit differentiation at the value
solution. In (6) the same iteration preserves
$\|X_1\|\le100u$, $\|X_2\|\le100w\sqrt C$. For the cross terms
use $\|(K_1)_{12,21}\|\le5u\sqrt C$, $u\le w$.
Consequently
$$
 \|K_2-K_0\|\le\epsilon=6100w^2+6\cdot10^{-8}\eta,\qquad
 \epsilon<10^{-7}w.                                            \tag{7}
$$
In the one-variable case the off-diagonal errors are also at most
$6100w u\sqrt C$. The remaining scalar block is $-R+d_1-XV$,
strictly below the upper pair. This graph uses no inverse
proportional to the separation within the pair.

## 6. Derivative cost of the ordered upper root

Write $t_1,h_1$ for the half trace and half diagonal difference of
$K_2$, and $j_1,j_2$ for its off-diagonals. For $K_0$ these are
$qH,-qH,v_0,v_0$ with $v_0=2u\sqrt H$. The upper root is
$$
 t_1+\sqrt{h_1^2+j_1j_2}.
$$
We justify this real branch also during interpolation.

On the two-variable rectangle let $G_*=\sqrt{q^2H^2+v_0^2}$
evaluated at the point. Then $G_*^2\ge\delta^2/4+u^2\ge w^2/5$.
Divide the three radical entries by this fixed number $G_*$.
For the leading entries each constant has modulus at most one
and the nonconstant jet norm is below $0.08$. Indeed
$H_B/H,H_C/H\le2$ and $H_{BC}/H\le2$. The square root of $H$
obeys the same jet bound by the chain rule. Interpolate the
entries linearly from $K_0$ to $K_2$. The normalized squared
radicand (the expression under the root) has constant at least
$0.999$ and nonconstant norm below $0.4$ by (7), since
$2(2\cdot0.08+0.08^2)<0.34$. Its inverse square root costs
below $1.4$ by the binomial series. The derivative of that
radicand along the segment costs at most $4.4\epsilon/G_*$.
Restoring scale and including the half trace yields
$$
 \|e\|_{\rm jet}\le5\epsilon .
$$
In particular the mixed derivative costs at most $50000\epsilon$.

In the one-variable rectangle, if $u\sqrt C>0$, divide both
off-diagonals by $u\sqrt C$. The leading coefficient
$2\sqrt{B/R}$ has value between $1.5$ and 2, and nonconstant
jet norm below $0.1$. Both coefficients are positive by (7)
and the factored estimate following it. Their geometric mean
differs from the leading coefficient by at most $4\cdot6100w$
in jet norm. Indeed along the straight segment the square roots
of either ratio cost below 2 by the binomial series, bounding
the two partial derivatives. At $u\sqrt C=0$ both entries vanish.

Thus the radical is the Euclidean length of
$V_*=(h_1,\sqrt{j_1j_2})$. Relative to
$V_0=(-qH,2u\sqrt H)$, the error in length of the **vector
difference** is at most $6\epsilon$ and the derivative of that
difference has length at most $600\epsilon$. Now
$|V_0'|\le3|V_0|$ by $H_B/H\le1/B$ for $C>0$ and directly
at zero. The change of unit vector times $|V_0|$ costs at most
$2|V_*-V_0|$ by the triangle inequality. The difference of
length derivatives therefore costs at most $636\epsilon$
almost everywhere. At a zero vector use a subgradient of norm
at most one, which gives the same estimate wherever the length
is differentiable. Lengths are absolutely continuous. Together
with the trace this gives $|e_B|\le1000\epsilon$ almost
everywhere, including the limiting crossing case. At $C=1$
use the first-derivative bound $500\epsilon$ from the two-variable
case.

Integrate on the rectangle when both variables are at least $1/2$.
Otherwise if $B\ge3/4$ and $C\le1/2$, integrate along the two
$B$ edges and use $Z\ge1/2$. Include the exchanged case.
Together with (4) this gives
$$
 |[e]|\le YZ\max\{64(1000w^2+10^{-8}\eta),50000\epsilon,
                         4000\epsilon\}
 \le YZ(10^9 w^2+0.01\eta).
$$
This proves (3). The derivative bounds are used only where the
two-state graph is separated from the last state.

## 7. Limits and checks

Volume never enters the constants. The bounds use true characters
before passage to the limiting symbol. Approximate from within
the strip by physical grids using convergence of the ordered band,
then use continuity at its endpoints. The clock $b$ can equivalently
be taken at its thermodynamic value there. Its local coefficients
through degree four stabilize by the finite propagation bound and
the centered graph construction. The weaker last bound in (2)
needs only $\alpha$.

At fixed positive $t$, $b/\alpha\to1$. For bounded
$\rho=\alpha u/\beta$ the scaled formula is
$$
 D/\beta=4[S H+\sqrt{S^2 H^2+4\rho^2 H}]+32mYZ+O_t(s^2YZ),
$$
uniformly on each bounded range of $\rho$. To see the weight
when replacing $bu/\beta$ by $\rho$, use the function
$S H+\sqrt{S^2H^2+4r^2H}$. Its derivative in $r$ is bounded,
as are the mixed $B,C$ derivatives of that derivative for
$B,C\ge1/2$. For $B\ge3/4$ apply $H\partial_H$ to
$4r\sqrt H/\sqrt{S^2 H+4r^2}$, costing at most its magnitude,
and use $H_B/H\le1/B$. The zero edge follows by continuity.
The same three rectangles give the weighted substitution.
At $\rho=0$ this reproduces the plane coefficient.
The established centered contraction, physical mass and effective
mass estimates retain their previous fixed-spacing scopes.

The rational checks probe the complete polynomial spectrum, signs,
the transition scale and the error budget. They do not simulate
the Wilson vacuum. The Lean statements concern scalar algebra only.
There is no claim about every common momentum, an optimal strip,
external verification, microscopic TECT emergence or a continuum
Yang-Mills mass gap.
