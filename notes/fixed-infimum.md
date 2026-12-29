# Where the optimal energy saving is determined at fixed coupling

## 1. Statement

Keep the four-dimensional Euclidean periodic SU(2) Wilson model
of the [cubic audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/afdbe8f3d099c4745ebcd8ce39afa83937ec6ea5/notes/all-audit.md).
Fix the two lattice spacings $\ell,a>0$, use $\hbar=1$ and fix
**both** couplings throughout:
$$
 0<t\le 13/10,\qquad 0<s\le\min(2^{-62},10^{-10}t).
$$
Use a spatial cube of period $N\ge6$ or its thermodynamic dispersion.
Let $E$ be the least energy of the centered plaquette band at
physical momentum $(x,y,z)/\ell$, with angles modulo $2\pi$.
At finite volume take physical characters only. Choose any common
axis and put
$$
 [g]=g(x,y,z)+g(x,0,0)-g(x,y,0)-g(x,0,z),\quad D=-a[E],
$$
$$
 (X,Y,Z)=(\sin^2(x/2),\sin^2(y/2),\sin^2(z/2)),\quad
 (A,B,C)=(1-X,1-Y,1-Z),\quad u=\sqrt A,\quad W_0=X+Y+Z .
$$
Write $k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$ in terms of
modified Bessel functions and $d(w)=w/(1-w)$. Define
$$
 \alpha=\frac{s^2}{16}\{d(v)+3d(vj)-4d(v^2)\},\qquad
 \beta=s^4/256,\qquad R=\frac{D}{YZ(\alpha u+\beta)}\quad(YZ>0).
$$
The energy saved when adding $z$ with $y$ already present is $D/a$.
At $YZ=0$ this saving vanishes and the ratio is undefined.

**Fixed-coupling theorem.** The greatest lower bound of $R$ on the
thermodynamic torus and also on the union of physical grids is
$$
 \boxed{R_*=\frac{-a}{\alpha+\beta}
        \partial_Y\partial_Z E_\infty(0)
        =\frac{-4a}{\alpha+\beta}\partial_y^2\partial_z^2 E_\infty(0)} .
$$
Capitals denote derivatives in the three sine-square coordinates.
Indeed $\partial_y^2 Y(0)=\partial_z^2 Z(0)=1/2$. We find
$|R_*-16/27|<10^{-12}$, without identifying it with $16/27$
at fixed coupling. More precisely
$$
 R_\infty\ge R_*+W_0/400,\qquad R_N\ge R_*+W_0/500 .                \tag{1}
$$
The infimum is approached exactly when all three momenta tend to
zero and is never attained on these domains. On **each** finite
grid the minimum occurs exactly at
$$
 (0,\ \pm 2\pi/N,\ \pm 2\pi/N)
$$
with independent signs. For $g=\partial_Y R_\infty(0)$ in the
analytic extension, $0.17<g<0.24$ and
$$
 \min R_N=R_*+2g\sin^2(\pi/N)+O(N^{-4}).                          \tag{2}
$$
The small-period part of the last location assertion uses a finite
rational check. The infimum and (1) do not need that enumeration.

## 2. Retained inputs

Use the full gauge-invariant Haar row without gauge fixing or a
spin cutoff, two-sided stationary time with reflection at zero,
$M=\exp(s\sum_f\chi_f/4)$ for full fundamental traces and
$K=M A_t M$ with per-link temporal probability proportional to
$\exp(t X'\cdot Y')$ in unit quaternions. Multiplication by the
positive Haar-unit Perron vector $\Omega$ conjugates
$K(\Omega f)/(\Lambda\Omega)$ in density $\Omega^2$ to $K/\Lambda$,
with the actual eigenvalue $\Lambda$. Centering removes its line.
Use the normalized square graph $G$ with the additional division
by $k^4$. Thus the top of $\log G$ is $-aE-4\log k$ at physical
points, including zero. The constant cancels. Time is still $na$.

We use Sections 2 through 6 of the cubic audit as analytic inputs.
For $c=(u,\sqrt B,\sqrt C)^t$, $T=A+B+C$ write
$N_c=cc^t-2\mathrm{diag}(A,B,C)$. Its top $r$ solves
$r^2(T+r)=4ABC$, with the nonnegative root including closed faces.
After removing the scalar and dividing by $4b$ as in that audit,
the top $\lambda$ of $F=N_c+E_*$ gives
$$
 D=4b[\lambda]+32\beta mYZ,\qquad
 w=b/\alpha,\quad\eta=\beta/\alpha,\quad\delta=\beta/b .
$$
The term $32\beta mYZ$ must be retained. For distinct indices
$i,j,k'$,
$$
 (E_*)_{ii}=\delta c_i^2(P_o+4m(2-T))+U_{ii},\qquad
 (E_*)_{ij}=\delta c_i c_j(P+4m(T-2+2c_{k'}^2))+U_{ij}.
$$
Here $1\le P_o<3.01$, $0.78<P<3$, $|m|<0.052$, and $U$ starts
with degree six in $s$ before division. From $\alpha\ge s^2t^2/600$
and $4|b-\alpha|\le4\cdot10^{-14}\alpha+16\beta$,
$$
 \eta\le2.35\cdot10^{-20},\qquad |w-1|<1.1\cdot10^{-14},\qquad
 \delta<2.4\cdot10^{-20}.
$$
These bounds are uniform in the period. Write $p=16/27$.
For $u\ge10^{-12}$ the inherited estimates are
$$
 R_0=\frac{4[r]}{uYZ}\ge p(1+X/8+(Y+Z)/96),\qquad
 \left|R-\frac{wu}{u+\eta}R_0\right|
       \le\frac{132002\eta}{u+\eta}.                              \tag{3}
$$
For $u\le10^{-12}$ use the inner bound
$D/(YZ)\ge 2.85\beta+0.602\alpha u$. This retains the crossing.
The bounds extend to the ordered limiting dispersion by physical
grid convergence, with either estimate sufficient at the interface.

## 3. A complex neighborhood in the three sine squares

We need slope control after dividing by $YZ$. An absolute error
on $R$ alone cannot give this. For example, subtracting
$\epsilon X/(\epsilon^2+X)$ from a function of common slope at
most $0.15$ costs at most $\epsilon$ on the real box and defeats
the origin at $X=\epsilon^2$ for small $\epsilon>0$.

Use the [strip audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/afdbe8f3d099c4745ebcd8ce39afa83937ec6ea5/notes/strip-audit.md),
Sections 2 and 3, for an absolute spatial row bound
$0.9(18000s)^n$ at degree $n$ in the log and frequency cutoffs
$3n/2$ in each coordinate. Interpolate only the remainder, splitting
shortest displacement ties in each coordinate equally. Doubled
lifts differing by $2N$ agree on every character, also for odd $N$.
Reflections yield products of cosines. Half frequencies keep the
normal-dependent sign conjugation under reciprocal shifts.
Between characters this is a calculation device.

On the closed polydisc of radii $1/32$ about zero, a cosine of
frequency $f$ in $x$ is the average of the powers $2|f|$ of
$\sqrt{1-X}\pm i\sqrt X$. The first root is principal and the
second cancels in odd powers. Both bases have modulus below $1.2$.
The three factors together thus cost at most $1.2^{9n}$.
Set $\sigma=(2^{62}s)^2$ and
$$
 q=18000\,2^{-62}1.2^9<3\cdot10^{-14},\qquad
 C_0=\frac{0.9\cdot64\cdot18000^6\,1.2^{54}}{2^{124}(1-q)}
     <2\cdot10^{-6}.
$$
Summing from any $L\ge6$ after division by $4b$ bounds the row
norm by $\delta\sigma C_0 q^{L-6}$. The geometric bound gives
holomorphy on a neighborhood of the closed polydisc.

In Euclidean operator norm $N_c$ is within $0.1$ of the all-ones
matrix minus $2I$. Each diagonal difference is at most $1/32$
and off diagonal use $|\sqrt{1-X}-1|\le1/(32\cdot1.98)$ and
$|\sqrt{1-X}|\le1.016$. Each entry of $E_*$ costs at most
$5\delta$, hence its norm is at most $15\delta$. The circle
$|\zeta-1|=1$ around the simple eigenvalue of the constant matrix
has resolvent bound $1/0.89$ along all these interpolating segments.
The simple eigenvalue varies by at most $3/0.89$ times the operator
change, by integrating the derivative $\mathrm{tr}(\Pi F')$
with the rank-one contour projection $\Pi$. This does not require
symmetry of the perturbation. On the real box this selects the top.
Thus $e=\lambda-r$ is holomorphic with $|e|\le100\delta$.

The extension of $R$ is the average over $0\le h,l\le1$ of
$$
 \mathcal K=\frac{4w(r_{YZ}+e_{YZ})+32\eta m}{u+\eta}
 \quad\text{evaluated at }(X,hY,lZ).                               \tag{4}
$$
This follows by integrating twice, including the two deleted edges
in the bracket. Write $\mathcal K_0=4r_{BC}/u$. On the real box
$[0,1/64]^3$ Cauchy with radius $d_0=1/64$ bounds $e_{YZ}$ by
$100\delta/d_0^2$ and each first derivative of it by
$200\delta/d_0^3$, including the repeated-index factorial.

## 4. Local growth

Write $K_0=T+r$, $H=2T+3r$, $W=2AT+6BC+4Tr+3r^2$. Implicit
differentiation of the cubic gives, for $i=A,B,C$,
$$
 r_i=\frac{r(K_0-i)}{iH},\qquad
 r_{BC}=\frac{rK_0W}{BC H^3},\qquad
 \mathcal K_0=\frac{8\sqrt{K_0}\,W}{\sqrt{BC}\,H^3}.
$$
In the first formula the letter $i$ in the fraction denotes
the coordinate itself. Put $f=63/64$. All of $A,B,C,r$ lie in
$[f,1]$ by monotonicity and homogeneity. Thus
$$
 l_*=\frac{f(4f-1)}9\le r_i\le h_*=\frac{4-f}{9f^2},\quad
 27 f^2\le W\le27,\quad f(12+18l_*)\le W_i\le12+18h_*.
$$
For example $W_A=2T+2A+4r+(4T+6r)r_A$ while
$W_B=2A+6C+4r+(4T+6r)r_B$. It follows that
$p f^3\le\mathcal K_0\le p/f^5$, inside $(0.565,0.642)$.
The logarithmic derivative
$$
 \partial_i\log\mathcal K_0+\frac{\mathbf1_{i\ne A}}{2i}
 =\frac{1+r_i}{2K_0}+\frac{W_i}W-\frac{3(2+3r_i)}H
$$
lies between
$$
 \frac{1+l_*}8+\frac{f(12+18l_*)}{27}-\frac{2+3h_*}{3f}>-0.22
 \quad\text{and}\quad
 \frac{1+h_*}{8f}+\frac{12+18h_*}{27f^2}-\frac{2+3l_*}3<-0.12 .
$$

To pass to (4), subtract $\mathcal K_0$ using the multiplier
$wu/(u+\eta)$ from (3). Its distance from one is bounded by
$1.1\cdot10^{-14}+2\eta$, and its first derivatives cost at most
$2\eta$ since $u>0.98$. The bounds above give
$|\mathcal K_0|,|\partial_i\mathcal K_0|<1$. Thus the value error
is below $10^{-12}$ by Section 3. The first derivative error
is bounded by
$$
 20(200\delta/d_0^3+100\delta/d_0^2+\eta+1.1\cdot10^{-14})<10^{-9}.
$$
Change signs for the sine squares. In (4) a transverse derivative
is weighted by $h$ or $l$ with integral $1/2$, while the common
derivative has weight one. This proves throughout the box
$$
 0.06<R_X<0.15,\qquad 0.17<R_Y,R_Z<0.24 .                         \tag{5}
$$
For example the transverse lower bound follows from
$0.565(1/2+0.12)/2-10^{-9}>0.17$. At the origin the leading
kernel is $p$ and its corrected logarithmic derivative above
is $-1/6$ for all three indices. Thus the three slopes of the
averaged leading expression are $8/81,16/81,16/81$.
Omitting the varying $u$ in the leading denominator would instead
give $-16/81$ on the common axis. These are leading slopes with
the stated error allowance, not exact Wilson slopes.

## 5. Global separation and finite volume error

Denote the continued value by $c_N=R_N(0)$ or $c_\infty=R_*$.
It lies within $10^{-12}$ of $p$ by (4). The same construction
for the limit follows by stabilization below. In the box, integrate
(5). Outside it $W_0\ge1/64$. For $u\ge1/2$ use (3) to get
$$
 R\ge p(1+X/8+(Y+Z)/96)-3\cdot10^{-12}
   > c_N+0.07X+0.006(Y+Z)                                      \tag{6}
$$
with the corresponding $c_\infty$ in the limit. In fact the
multiplier differs from one by less than $10^{-12}$ and the
additive loss is below $10^{-12}$, so one can use the lower
bound for $R_0$ before paying these errors. For
$10^{-12}\le u\le1/2$, $X\ge3/4$ and the multiplier exceeds
$0.999$, giving $R>0.644$. For smaller $u$, $R\ge0.602$.
Since $W_0\le3$, the surplus over the corresponding continued
value is always at least $W_0/400$, and off the box at least
$0.006/64$.

To compare different volumes, use Section 2 of the
[curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/afdbe8f3d099c4745ebcd8ce39afa83937ec6ea5/notes/curvature-audit.md).
Graph coefficients of degree $n$ stabilize when $N>2(n+1)$
by lifting the marked connected components. For $N\ge256$ and
$n<L=\lfloor N/4\rfloor$, this holds for every factor in the
log. The summed displacement of a log product has each coordinate
bounded by $3n/2<N/2$, so shortest lifts reproduce its ordinary
convolution. This includes the coefficients through four.
In particular $b$ is fixed, since after subtracting the fixed
clock terms the off-diagonal coefficient of $J$ determines $b$.
Thus the absolutely convergent limiting series agrees with the
ordered dispersion near zero by grid approximation. The two
tails give
$$
 \|F_N-F_\infty\|_2\le6 C_0\delta q^{L-6},\qquad
 |\lambda_N-\lambda_\infty|\le24 C_0\delta q^{L-6}.
$$
The second bound uses the same contour on the joining segment.
By the mixed Cauchy bound and (4) on the real box,
$$
 |R_N-R_\infty|\le8\cdot64^2\cdot24 C_0\delta q^{L-6}<2^{-N}.
$$
Indeed $q<2^{-10}$ and $10(L-6)>N$. This comparison also holds
at the continued origin. At physical points with $YZ>0$ one has
$W_0\ge2\sin^2(\pi/N)\ge8/N^2$. For $6\le N<256$ the error
$|c_N-R_*|\le2\cdot10^{-12}$ is less than $W_0/2000$.
For $N\ge256$ use $2^{-N}<8/(2000N^2)$, first at 256 and then
by the decreasing ratio. This proves (1).

Necessity follows directly from (1). Conversely if all angles
tend to zero on the physical grids with $YZ>0$, their periods
must diverge. The box estimate and convergence of $c_N$ then give
the claimed limit, with no constraint on relative speeds.
Continuity suffices on the thermodynamic torus. The points in
(2) supply an approaching sequence on both. This proves sharpness
even if one omits the finite comparison below.

## 6. Location on individual grids

For $N\ge256$ the stated candidate lies in the box. By (5)
it wins strictly there up to the sign choices, with cost above
$c_N$ at most $0.48\pi^2/N^2<0.006/64$. This wins outside also.
Taylor expansion of the analytic limiting extension, symmetry in
$Y,Z$ and the exponential estimate of Section 5 give (2).
In particular $N^2(\min R_N-R_*)\to2\pi^2 g>0$.

For $6\le N\le255$ use absolute grid indices $i,j,k'$ between
zero and $\lfloor N/2\rfloor$, with $1\le j\le k'$ by symmetry.
At $u=0$ the lower bound is $2.85$. Otherwise
$u\ge\sin(\pi/(2N))\ge1/N$. Thus (3) sandwiches $R$ between
$(1\pm10^{-12})R_0\pm10^{-12}$. The companion program verifies
that the candidate upper endpoint is below both $1$ and $p+5/N^2$.
If $i\ge5$ or $k'\ge15$, the first lower bound of (6) applies
by this same multiplier estimate. Since $X\ge4i^2/N^2$ and
likewise for $Y,Z$, its surplus over $p$ exceeds $5/N^2$
even after the absolute loss. For the remaining competitors the
program checks a separation above the candidate of more than
$1/(25N^2)$, including zeros of a transverse cosine.

Here is the exact finite procedure. Use
$\pi=16\arctan(1/5)-4\arctan(1/239)$ by the tangent addition law
and the first-quadrant branch. Alternating sums of lengths 27 and
28 bracket the two arctangents. Round the lower angle down to units
$1/D_0$ with $D_0=2^{88}$. Use cosine through degree 30, charging
the degree 32 term and the angle error by the Lipschitz bound.
The endpoints zero and $\pi/2$ are exact. Squaring integer cosine
bounds gives lower and upper triples $(a',b',c')$ in units
$1/D_0^2$. By monotonicity bracket $D_0 r$ by binary search for
the largest integer $m'$ satisfying
$$
 (m')^2 D_0^2(a'+b'+c'+m'D_0)\le4a'b'c'.
$$
Round the upper root outward. Use opposite extrema on the two
negative terms of the bracket and on the positive denominator.
This gives rational enclosures without evaluating a tiny Wilson
difference in floating point.

## 7. Reproduction and limits

Run the companion `fixed_infimum.py` with standard Python and
assertions enabled. Expect 250 periods and 123932 retained
competitors after symmetry and the analytic exclusions. This
checks arithmetic inequalities and cubic enclosures. The companion
Lean file checks ten scalar implications. Neither verifies the
analytic graph, the Wilson clock sums or passage to infinite volume.
Independent review of this fixed-coupling argument remains open.
No closed all-orders value for the mixed derivative, larger
coupling domain or optimal growth coefficient is claimed. The
existing centered contraction, band separation and gap retain
their fixed-spacing scope. No microscopic TECT derivation,
experimental inference, regulator removal or continuum Yang-Mills
mass gap follows.
