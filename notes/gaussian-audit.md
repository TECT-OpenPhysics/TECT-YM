# Testing the infinite-volume Gaussian law at the moving saddle

## 1. Verdict and fixed inputs

We audit the [relative Gaussian law](https://github.com/TECT-OpenPhysics/TECT-YM/commit/91f4b2bd66a2561598f4254bc3aa9d00db95b65f)
for two parallel spatial plaquettes. The estimates survive. In particular,
the critical ratio is a limit of the **unexpanded** exponential. We give a
uniform error and the next term in its logarithm at actual lattice sites.
There is no assumption of a nonzero quartic coefficient.

Work on the four-dimensional Euclidean SU(2) Wilson lattice with three
periodic space directions of length $N\ge5$ in sites. Time is two-sided
and stationary. Keep the time coupling $0<t\le13/10$, space coupling
$0<s\le2^{-62}$ and both spacings $a,\ell>0$ fixed. Retain all spins,
the gauge-invariant row with product Haar probability, no gauge fixing
and the original step. In units with $\hbar=1$, $\tau=na$ is physical
Euclidean time, $\ell x$ the displacement and $p/\ell$ physical momentum.
First take infinite spatial volume at fixed integer $x,n$, then study
growing displacements and positive integer times. No estimate is uniform
in a vanishing coupling or a change of regulator.

The inputs from the preceding edition are as follows.

* The stationary local limit, the spatial influence bound and the
  $15/16$ centered contraction (centered, fluctuation and momentum
  audits) apply to the actual Perron row. At fixed delay $n$, the
  sum of absolute covariances outside sup radius $l$ is at most
  $8\sigma^{n+(l-2)_+}/[\sqrt{12}(1-\sigma)]$ with
  $\sigma=(12s+2t)/\sqrt{12}<1$, using periodic distance before
  the limit. Four source links and at most two translates per target
  link account for the eight. A connecting walk needs at least $n$
  time steps and $(l-2)_+$ spatial steps.
* Use the physical upper-cluster separation and Gram bounds, the
  strict simple maximum at zero for the leading rate, its separation
  from the doublet there, the positive Hessian and the global quadratic
  rate loss (momentum audit sections 2 and 5, curvature audit sections
  4 to 6, global audit sections 3 to 5). These are shared estimates.
  We do not reprove the small-coupling construction here.

Write $\Delta$ for the invariant stationary gap, $\kappa I_3$ for the
energy Hessian at zero in dimensionless momentum, $D=a\kappa>0$ and
$e(p)=a(E(p)-\Delta)$. The simple line contributes physical diagonal
weight $w_i(p)$ for normal $i$, with $w=w_i(0)>2/25$. Set

$$
 y=\frac{x}{\sqrt{Dn}},\qquad z=\frac{y}{n^{1/4}},\qquad
 G=\frac{w\,e^{-\Delta\tau}}{(2\pi D n)^{3/2}}\exp(-|y|^2/2).
$$

All error constants below may depend on this fixed model. All directional
bounds on a displayed ball hold simultaneously at its lattice sites.

## 2. Recovering the measure before moving any contour

Let $P_i(x)$ be the fundamental half trace on the unit square,
$M=\exp[(s/2)\sum_{x,i}P_i(x)]$ and $K=M A_t M$ with normalized product
one-link convolution proportional to $\exp(t X\cdot Y)$ in quaternion
coordinates. Write $h$ for the positive Haar-unit Perron vector and
$\lambda_0$ for its eigenvalue, both volume dependent. With
$f_x=P_i(x)-\int h^2P_i(x)$ and $g_x=hf_x$, the two-ended path gives

$$
 C_N(x,n)=\frac{\langle g_0,K^n g_x\rangle}
                    {\langle h,K^n h\rangle}
         =\langle g_0,(K/\lambda_0)^n g_x\rangle .
$$

The denominator is exactly $\lambda_0^n$. The statement at zero delay
uses the identity. Equivalently the stationary probability step is
$h^{-1}(K/\lambda_0)h$ acting on functions. The intermediate factors
cancel before any limiting operation. There is no common global Haar
density assumed in infinite volume.

Here is a direct reconstruction via finite joint measures. Take the
inner product conjugate linear in the first slot. For $V=N^3$, real grid
character $p$ (momentum in a half-open zone), put
$\psi_i=V^{-1/2}\sum_b e^{ip\cdot(b+d_i)}g_b$, where $d_i$ is the
face-center offset. The scalar moment $m_N(p,n)$ of $\psi_i$ is
$\sum_b e^{ip\cdot b} C_N(b,n)$ by translation invariance and $V$
ordered pairs per difference. Both center factors cancel, even for
a change of lift. Summing the grid characters therefore gives

$$
 C_N(x,n)=\frac1V\sum_p e^{-ip\cdot x}m_N(p,n).
$$

The same identities hold for polynomial tests of the rate. Every
self-inverse character occurs once. In particular an extra factor of
two from opposite momenta or an extra inverse volume would fail even
at zero displacement and delay.

For fixed $n$, use centered representatives of the displacements.
Truncating both sums at fixed radius and then using the common tail
above gives **uniform convergence on the grids** to the continuous
series $m(p,n)=\sum_{b\in\mathbb Z^3} e^{ip\cdot b}C_i(b,n)$, where
$C_i$ denotes the local thermodynamic limit. The finite measures are
nonnegative on $[0,15/16]$ with uniformly bounded masses by the static
tail. Polynomial approximation therefore identifies a unique limiting
measure along every grid sequence and extends convergence to continuous
rate tests. Apply the Riemann sum at fixed $x,n$. This proves the
inverse formula with $dp/(2\pi)^3$ on one zone. This argument does not
require $n/N^2$ to stay away from zero, and never interchanges a
growing delay with finite-volume convergence.

For clarity, why are the physical coefficients analytic? Use the three
columns and their matrix measure near zero. The fixed upper-cluster gap
admits exponentially accurate polynomial filters with at most exponential
coefficient cost (expand the reciprocal square root of the squared
centered and scaled rate on its two separated intervals). With the
known center phases removed, the moment tail bounds the Fourier
coefficients of the filtered matrices at offset $b$ by
$C(\rho^m+H^m\sigma^{(\|b\|_\infty-2)_+})$, $\rho<1$, $H>1$,
for filter order $m$. Choosing $m$ a sufficiently small positive
multiple of $\|b\|_\infty$ rounded down gives exponential decay.
Restore the center phases locally. Thus the cut mass $W$ and first
moment $Z$ are analytic. On the three-dimensional cut space the finite
column isometry gives the Hermitian representative $W^{-1/2}ZW^{-1/2}$.
The same formula passes to the limit by the uniform positive Gram bound
and continuous functional calculus. Its simple top projector $P$ is
analytic near zero by a small fixed resolvent circle, and
$w_i=(W^{1/2}PW^{1/2})_{ii}$. In particular $w=W_{\rm sym}(0)/3$.
Using a right eigenvector's Euclidean length could change the answer.
Coordinate reflections preserve the trace and the normal label up to
orientation, making $e,w_i$ separately even near zero. No eigenvector
continuation through a zone-boundary collision is required.

Fix a sufficiently small cube $Q=[-\delta,\delta]^3$. Continuity and
the gap to the doublet separate the other rates on $Q$. The global
rate loss separates all centered rates outside $Q$. Thus for some
$\eta>0$ and all lattice offsets,

$$
 e^{\Delta\tau}C_i(x,n)
 =\int_Q w_i(p)\exp[-n e(p)-i p\cdot x]\,\frac{dp}{(2\pi)^3}
       +O(e^{-\eta n}).                                      \tag{1}
$$

Only the real-axis static mass and unit-modulus phase enter the error.
On shrinking the cube fix a new $\eta$ before sending $n$ to infinity.
The contraction alone would not suffice after removing the gap.

## 3. Absolute expansion and the smallest signal

Write $W_j,E_j$ for the degree $j$ Taylor parts of $w_i,e$, including
factorials. In particular $E_2(p)=D|p|^2/2$. Use $v=\sqrt{Dn}\,p$.
For a scalar complex parameter $h$, define by their even series

$$
 F_v(h)=w_i(\sqrt{h/D}\,v)
           \exp[-e(\sqrt{h/D}\,v)/h].
$$

The singularity is removable and there is no square-root choice.
On $|h|\le r/(1+|v|^2)$, for sufficiently small fixed $r>0$,
the exponent differs from $-|v|^2/2$ by at most
$C |h||v|^4\le |v|^2/4$, using the convergent series on a smaller
complex ball. Thus $|F_v|\le C e^{-|v|^2/4}$. Choose $Q$ so that
$3D\delta^2<r/4$. On the rescaled cube and for large $n$,
$(1+|v|^2)/(nr)\le1/2$. Cauchy's coefficient bound and a geometric
sum at $h=1/n$ give a tail after degree $J$ bounded by

$$
 2C e^{-|v|^2/4}\left(\frac{1+|v|^2}{nr}\right)^{J+1}.
$$

This is integrable at cost $O_J(n^{-J-1})$ independently of $x$.
The coefficient of $h^j$ is a Gaussian times a polynomial of degree
at most $4j$ since an exponent term of order $k\ge1$ costs $2k+2$
powers. Extending each polynomial integral from the scaled cube costs
exponentially little at fixed order. The phase is $e^{-iv\cdot y}$.
Consequently

$$
 \frac{(2\pi Dn)^{3/2}}{w}\,e^{\Delta\tau}C_i(x,n)
 =e^{-|y|^2/2}\sum_{j=0}^J n^{-j}P_j(y)+O_J(n^{-J-1}),          \tag{2}
$$

where $P_0=1$ and $\deg P_j\le4j$. The complement in (1) costs at most
$C n^{3/2}e^{-\eta n}$ here. The Gaussian at $|y|\le A\sqrt{\log n}$
is at least $n^{-A^2/2}$. For fixed $A>0$ take $J=\lceil A^2/2\rceil+1$
**before** taking the limit. The divided error is $O_A(n^{-2})$.
Orders two through $J$ together cost $O_A((1+|y|^8)/n^2)$ since
$(1+|y|^4)/n$ tends uniformly to zero. Thus

$$
 \sup_{|y|\le A\sqrt{\log n}}|C_i/G-1|
 \le C_A(1+\log^2 n)/n .
$$

At $J=1$ the divided bound alone stops implying decay at $A=2$.
This is a failed error estimate, with no evidence of a threshold of
the signal there. No growing-order assertion follows from (2).

For $W_2(v)=\sum_j A_jv_j^2$ and
$E_4(v)=B\sum_j v_j^4+C\sum_{j<k}v_j^2v_k^2$, the first coefficient
before the transform is $W_2(v)/(wD)-E_4(v)/D^2$ relative to the
Gaussian. Integrating by parts against $e^{-iv\cdot y}$ in each
coordinate gives $U(u)=1-u^2$, $V(u)=u^4-6u^2+3$ for the second and
fourth moments after division. Hence

$$
 P_1(y)=\frac{\sum_j A_jU(y_j)}{wD}
 -\frac{B\sum_j V(y_j)+C\sum_{j<k}U(y_j)U(y_k)}{D^2}.          \tag{3}
$$

This retains both the normal dependence of the weight and all mixed
derivatives ($C=\partial_1^2\partial_2^2 e(0)/4$).

## 4. Moving the exact saddle, including its boundary

Take $u=x/n$ and set $H(h)=-e(-ih)$. This is a real analytic even
function of real $h$ near zero with Hessian $D I_3$ there. Solve
$\nabla H(h)=u$ by the local inverse theorem. The solution is real,
analytic and odd, $h=u/D+O(|u|^3)$. Put

$$
 I(u)=u\cdot h-H(h),\qquad L(h)=H''(h)=e''(-ih).
$$

Shrink the local cube and collar so $\operatorname{Re} e''$ as a
quadratic form on real vectors is at least $(D/2)I_3$ throughout.
This uses holomorphic power series of the two scalar coefficients
only. For $p=r-ih$ the phase-corrected energy
$e(p)+i u\cdot p$ has constant term $I(u)$ and zero first derivative,
since $\nabla e(-ih)=-iu$. On the entire translated real cube its
real part exceeds or equals $I(u)+D|r|^2/4$ by real Taylor integration.

**Side test without assuming a favorable phase sign.** Move one
coordinate at a time. On any of the six vertical faces a real
coordinate has magnitude $\delta$, and $e$ on the real face is at
least $b\delta^2$ for some $b>0$. Choose $|u|\le u_0$ so small
that the change of real part under every partial shift is at most
$b\delta^2/4$ and $|u||h|\le b\delta^2/4$. The integrand on the
sides is bounded by $C\exp(-nb\delta^2/2)$ and their areas are bounded.
Further reduce $u_0$ until $I(u)<\min(b\delta^2/2,\eta)/2$ on this
closed ball. Both the sides and (1)'s real complement then remain
exponentially small relative to $n^{-3/2}\exp(-nI(u))$. The original
linear shift $h=u/D$ satisfies the same two face tests, and replacing
$I$ by $|u|^2/(2D)$ works for its boundary comparison. No cancellation
of opposite faces, analytic cutoff or complex continuation of the
complement is needed.

**Uniform interior test.** Put $r=v/\sqrt n$. For fixed small $u$
let $\phi(r)=e(r-ih)+i u\cdot(r-ih)-I(u)$. The analytic function

$$
 w_i(\xi v-ih)\exp[-\phi(\xi v)/\xi^2]
$$

has removable value $w_i(-ih)\exp[-v^TLv/2]$ at $\xi=0$. On
$|\xi|\le c/(1+|v|)$ the cubic and higher terms in the exponent cost
at most $C|\xi| |v|^3\le D|v|^2/8$ for small $c$, uniformly on the
closed parameter ball. Thus it is bounded by $C'e^{-D|v|^2/8}$.
One can take an inner cube of radius $\delta'<\delta$ with
$\sqrt3\delta'<c/4$. Its outer collar on the translated contour is
exponentially suppressed by the preceding quadratic bound. On the
scaled inner cube the Cauchy remainder through degree three at
$\xi=n^{-1/2}$ integrates to $O(n^{-2})$, by the same geometric
estimate with ratio $(1+|v|)/(c\sqrt n)$. Odd coefficients integrate
to zero by $v\mapsto-v$ and all fixed polynomial tails are exponential.

Write $w_h=w_i(-ih)$ and $W_{h,j},F_{h,j}$ for the homogeneous
degree $j$ parts of the translated weight and $\phi$ in $r$. Then
with $V_h$ a real centered normal of covariance $L(h)^{-1}$,

$$
 c_1(h)=\frac{1}{w_h}\mathbb E\left[
 W_{h,2}-W_{h,1}F_{h,3}+w_h(F_{h,3}^2/2-F_{h,4})\right](V_h).
$$

Here the expectation evaluates the entire bracket at $V_h$.
Analyticity of the coefficients and polynomial Gaussian moments
give analyticity in $h$. Inversion of $h$ changes the sign of
each odd-degree factor and preserves this expression. Conjugation
gives the same result, so it is real. Reduce $u_0$ to ensure $w_h>w/2$.
The resulting uniform formula on $|x|\le u_0 n$ is

$$
 e^{\Delta\tau} C_i(x,n)=
 \frac{w_h e^{-nI(u)}}{(2\pi n)^{3/2}\sqrt{\det L(h)}}
 \left(1+\frac{c_1(h)}n+O(n^{-2})\right).                     \tag{4}
$$

The square root is positive. In particular the signal is eventually
positive throughout this small cone. The existence of a fixed positive
$u_0$ uses fixed couplings and a strict spectral separation. Formula
(4) makes no assertion that a pure Gaussian works on that cone.

## 5. Comparing the two relative expansions

Write $r_0=u/D=y/\sqrt{Dn}$. Since
$H(h)=D|h|^2/2-E_4(h)+E_6(h)+O(|h|^8)$, one has

$$
 h=r_0+D^{-1}\nabla E_4(r_0)+O(|r_0|^5),\qquad
 I(u)=\frac{|u|^2}{2D}+E_4(r_0)+
 \frac{|\nabla E_4(r_0)|^2}{2D}-E_6(r_0)+O(|r_0|^8).
$$

Indeed completing the quadratic costs $-D|h-r_0|^2/2$ while
expanding $E_4(h)$ gains the full linear term in $h-r_0$.
Ignoring the saddle displacement would miss half the gradient
square after combining the two contributions. With $\mathcal L$
the ordinary three-variable Laplacian, put

$$
 Q_2(y)=-\frac{W_2(y)}{wD}+\frac{\mathcal L E_4(y)}{2D^2},
 \qquad c_0=\frac{\sum_j A_j}{wD}-\frac{9B+3C}{D^2}.
$$

The weight contributes $-W_2(r_0)/w$ to its log ratio and the
inverse square root of the determinant contributes
$+\mathcal L E_4(r_0)/(2D)$, each up to $O(|r_0|^4)$, since
$L=D I_3-E_4''(h)+O(|h|^4)$. Evaluating the centered Gaussian moments
in (4) gives $c_1(h)=c_0+O(|h|^2)$. For $|y|\le R n^{1/4}$ with
any fixed $R$, (4) now yields

$$
 \log(C_i/G)=\frac{c_0+Q_2(y)-E_4(y)/D^2}{n}
             +O_R((1+|y|^6)/n^2).
$$

The numerator equals (3) term for term. In particular the Laplacian
of a pure fourth power is $12y_j^2$, and that of a mixed square
is $2(y_j^2+y_k^2)$. Dropping the determinant spoils both comparisons.
The log stays bounded for fixed $R$, so exponentiating gives

$$
 C_i/G=1+P_1(y)/n+O_R((1+|y|^8)/n^2).                         \tag{5}
$$

This proves uniform relative convergence for $|y|\le b_n$ with
any nonnegative $b_n=o(n^{1/4})$. At fixed $x$, taking the ratio
to the coincident value cancels $c_0/n$ and gives
$1-C_i(x,n)/C_i(0,n)=|x|^2/(2Dn)+O_x(n^{-2})$.
The earlier strict absolute peak at **every** integer time still
uses the two signed tests, independent of this approximation.
All earlier periodic absolute estimates retain their original
positive compact range of $n/N^2$.

## 6. Boundary ratio and a quantitative test

At $|z|\le R$, (5) by itself is insufficient. Instead insert
$r_0=z/(\sqrt D\, n^{1/4})$ directly in the logarithm of (4),
retaining the degree-six term of $I$:

$$
 \boxed{\log(C_i/G)=-E_4(z)/D^2+
 \frac{1}{\sqrt n}\left[Q_2(z)+\frac{E_6(z)}{D^3}
                -\frac{|\nabla E_4(z)|^2}{2D^4}\right]+O_R(n^{-1}).} \tag{6}
$$

Here $n|r_0|^8$, $|r_0|^4$ and $c_1(h)/n$ are all $O_R(n^{-1})$.
Thus the ratio differs from $\exp[-E_4(z)/D^2]$ by $O_R(n^{-1/2})$
uniformly on the **moving** scaled ball. For $z\to v_*$ the limit
is $\exp[-E_4(v_*)/D^2]$. Replacing $z$ by $v_*$ in the leading term
costs an additional $O_R(|z-v_*|)$, which cannot generally be hidden in
the time error. Nearest-site rounding of $\sqrt D n^{3/4}v_*$
costs $O(n^{-3/4})$ there. Use the actual site in (6) to retain
its stated remainder.

The controls allow zero, positive or negative $E_4$ on a direction.
A zero on one ray need not kill its transverse gradient. We have
not determined which possibilities occur in the Wilson model.
At $s=0$ the positive curvature input fails and at $t=0$ the
centered step vanishes. Neither endpoint is covered. The positive
weight in a momentum fluctuation is no assertion of a normalizable
eigenstate for the ordinary stationary row.

## 7. What was checked

The independent finite control uses a common clock. With probability
$q$ take three independent lazy steps with probabilities $(1,2,1)/4$
on $(-1,0,1)$, otherwise stay put in all coordinates. Add one
independent endpoint mark on axis one with probabilities $(1,6,1)/8$.
The multiplier is $(1-q+q\prod_j\cos^2(p_j/2))^n(3+\cos p_1)/4$.
This is a synthetic example with dependent coordinates with $D=q/2$,
$B=D^2/8-q/48$, $C=D^2/4-q/16$, $W_2=-p_1^2/8$ and $w=1$.
A fourth cumulant check tests signs and directional zeros. At
$q=4/5$ the axis and body diagonal have opposite signs. There is
an axial zero at $2/3$ and a diagonal zero at $8/9$.

The script compares exact common-clock binomial sums with direct
path recursion. It also checks asymmetric character inversion,
finite Taylor budgets, the mixed polynomial, lattice rounding and series reversion.
It reports numerical discrepancies for $n=m^4$, $m=2,4,6$,
at axial and diagonal offsets with component magnitudes $m^2/2$
or $m^3/2$. The first diagnostic is the largest absolute difference
between $n\log(C/G)$ and (3), the second compares $\log(C/G)$ with
the leading term of (6). A further exploratory check includes the
correction in (6) using the sixth cumulant of the one-step projection.
On these symmetry rays the quartic gradient is radial, so its squared
norm at a nonzero vector $v$ is $16 E_4(v)^2/|v|^2$ by homogeneity.
Maxima run over the three clock choices and
both rays. These finite diagnostics are not proofs of limiting rates.
The six Lean checks cover only scalar identities and implications.

This is an internal rederivation sharing the preceding Wilson spectral
inputs. The stationary construction, analytic inequalities and their
application require mathematical review. No external replication,
real-time transport, microscopic TECT derivation, continuum limit or
continuum mass gap is inferred.
