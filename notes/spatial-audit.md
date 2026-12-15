# Adversarial audit of the two-site spatial Wilson law

## 1. Scope and outcome

The same-normal spatial profile, its first correction and its peak
estimate survive this internal audit. We also obtain an exact, exponentially
weak but volume-independent strict peak bound at **every** integer time
in the finite system. All-site positivity retains its large-volume
time window. The two statements have different proofs.

Keep the four-dimensional Euclidean stationary Wilson system on
$\Lambda_N=(\mathbb Z/N)^3$, $N\ge5$, $V=N^3$, with two-sided time,
$0<t\le13/10$, $0<s\le2^{-62}$ and fixed positive time and space
spacings $a,\ell$. Use all representations on the gauge-invariant row,
product Haar probability and no gauge fixing. In temporal row coordinates
$A$ has independent normalized quaternion kernels proportional to
$\exp(t X_e\cdot Y_e)$. For a fixed normal $i$ let $P_i(z)$ be the
fundamental half trace on the unit square based at $z$. Put
$$
 M=\exp((s/2)\sum_{z,i}P_i(z)),\quad K=MAM,\quad
 L=K/\lambda_0(K),\quad Lh=h,\quad h>0,\quad \|h\|_2=1 .
$$
The positive Perron vector is translation invariant. The finite stationary
mean is $\mu=\langle h,P_i(0)h\rangle$. For $g_z=h(P_i(z)-\mu)$ put
$$
 C(x,n)=\langle g_0,L^n g_x\rangle,\qquad
 \tau=na,\quad y=x/N\bmod\mathbb Z^3,\quad
 S(x)=V e^{\Delta\tau}C(x,n).
$$
The first slot is conjugate linear. The two-sided stationary law is
reversible. The physical separation is $\ell x$ modulo $N\ell$, the
momentum is $p/\ell$, and energies are negative log rates divided by
$a$. The infinite stationary invariant gap is $\Delta$, the finite one
$\Delta_N$. No change of vacuum or clock enters.

The previous result is the target, not an input to the argument.
We share the earlier analytic band, stationary and finite-size estimates
listed in Section 4. This is not external validation. The new short-time
argument uses only the Wilson kernel and finite local algebra.

## 2. Strict peak before any large-time approximation

Reality, translation invariance and self-adjointness give
$C(-x,n)=C(x,n)$. Fix $x\ne0$ modulo periods. For **both** signs define
$$
 f_\pm=P_i(0)-\mu\ \pm(P_i(x)-\mu),\qquad
 T_\pm(n)=\langle h f_\pm,L^n h f_\pm\rangle
          =2[C(0,n)\pm C(x,n)].
$$
The sum test also rules out an exact negative tie. Work on the union
$U$ of the links on the two faces, with exterior $W$. There are at
most eight links and at most 26 spatial faces incident to them: each
marked face and at most three further faces per edge. Overlap only
reduces the count. Distinct same-normal squares have at least one link
in just one of the two. Integration in that link gives Haar orthogonality
even for a shared edge. Each half trace has Haar mean zero and squared
norm $1/4$ by the unit quaternion second moment. Thus with exterior fixed,
$$
 b_\pm=\int f_\pm^2\,dU=\tfrac12+(1\pm1)^2\mu^2\ge\tfrac12 .
$$
This is a local Haar calculation, not a variance in the interacting vacuum.

Let $B=Mh$. The equations $\lambda_0 B=M^2 A B$ and
$\lambda_0 h=M A B$ imply, at every fixed exterior,
$$
 B_{\min}\ge d B_{\max},\quad d=e^{-52s-16t},\qquad
 h_{\min}\ge d_h h_{\max},\quad d_h=e^{-26s-16t}.
$$
Indeed each varying action term changes by at most two in half-trace
units. The eight temporal factors in the kernel cost at most $16t$ in
the log ratio. Positive integration against the same $B$ preserves the
ratio. Extrema are only over $U$. Consequently
$T_\pm(0)\ge b_\pm d_h^2$ by integrating $h_{\max}^2$ over $W$ and
using $\|h\|=1$. Also $T_\pm(0)\le4$ by the variance bound for a
random variable in $[-2,2]$.

Let $k$ be the one-link linear eigenvalue. Rotation invariance gives
$k=\int q_1 e^{tq_1}dq/\int e^{tq_1}dq\in(0,1)$ by pairing opposite
coordinates. The exponential dot-product expansion is a sum of
positive tensor Gram kernels. Thus the local convolution $A_U$ is
positive semidefinite. Each face is linear in each of its own four
quaternions and constant on the other links, hence has eigenvalue
$k^4$ even on this union. Constants have eigenvalue one. With either
choice $f,b$ the form inequality
$A_U\succeq k^4 |f\rangle\langle f|/b$ follows on their span and
its orthogonal complement. There is no independence assumption for
the two faces in the interacting row.

Tensor with the positive semidefinite exterior operator $A_W$.
Since $F(W)=\int B f^2 dU\ge b d B_{\max}(W)$, pointwise positivity
of its kernel gives
$$
 \begin{aligned}
 \lambda_0 T_\pm(1)&\ge(k^4/b)\langle F,A_W F\rangle
 \ge k^4 b d^2\langle B_{\max},A_W B_{\max}\rangle,\\
 \lambda_0&=\langle B,A B\rangle
 \le\langle B_{\max},A_W B_{\max}\rangle .
 \end{aligned}
$$
Here $A_U$ preserves constants. The same exterior form pays for the
actual Perron denominator. No global bound on the minimum of $h$ is
needed. For $n\ge1$ convexity on the nonnegative spectral measure of
$L$ gives $T_\pm(n)\ge T_\pm(1)^n/T_\pm(0)^{n-1}$. In particular,
$$
 \boxed{C(0,n)-|C(x,n)|\ \ge\
 \begin{cases}
 d_h^2/4 & n=0,\\
 2(k^4d^2/8)^n & n\ge1 .
 \end{cases}}                                                \tag{1}
$$
This comparison adapts the earlier one-face variance argument to
two signed tests. It covers all nonzero displacements and is independent
of the volume at a fixed time. It also passes to fixed $x\ne0,n$ in
the thermodynamic local limit. It gives neither a sign for $C(x,n)$
nor the sharp diffusive-time magnitude. At $t=0$ the temporal kernel
is constant, the centered step vanishes, and strictness for $n\ge1$
would fail.

## 3. Translation projectors and checks on normalization

Let $U_z g_b=g_{b+z}$ be active translations, commuting with $L$.
For $j\in J_N=[-N/2,N/2)^3\cap\mathbb Z^3$ put
$p_j=2\pi j/N$ and
$$
 \Pi_j=V^{-1}\sum_z e^{ip_j\cdot z} U_z .
$$
Character orthogonality gives mutually orthogonal projections summing
to the identity, and $U_x\Pi_j=e^{-ip_j\cdot x}\Pi_j$. Set
$m_j(n)=V\langle \Pi_j g_0,L^n\Pi_j g_0\rangle\ge0$. Project the
two local insertions, without assigning a norm to a Bloch plane wave:
$$
 V C(x,n)=\sum_{j\in J_N} e^{-ip_j\cdot x}m_j(n),
 \qquad \sum_x C(x,n)=m_0(n).                               \tag{2}
$$
The normalized face-centered Fourier vector is exactly
$\sqrt V e^{ip_j\cdot d_i}\Pi_jg_0$ where
$d_i=\sum_{l\ne i}\hat e_l/2$. Expanding its quadratic form gives
$V^{-1}\sum_{b,z} e^{ip_j\cdot(z-b)} C(z-b,n)$.
There are $V$ ordered pairs per difference. This gives the forward
transform, including its sign. Conjugate phases cancel the common
center even when a lift changes the column by a sign. Opposite
characters have equal real moments. The half-open convention counts
each self-inverse character once, including every combination of
zero and a Nyquist coordinate when $N$ is even. Adding a period to
$x$ changes nothing. A sign reversal in just one transform can hide
behind inversion symmetry. An asymmetric cyclic control is needed
to test the convention separately.

## 4. Weighted residual by a real segment estimate

Return to $0<r_-\le n/N^2\le r_+<\infty$. The constants may depend
on the window and the fixed spacings and couplings. Use the following
inputs from the global and joint-limit audits, prior to spatial summation.

* The centered contraction is at most $15/16$. Each Fourier column has
  bounded static mass by absolute covariance summability. Near zero
  the leading line is simple with normalized rate
  $\exp(-a\Delta_N-e_N(p))$, and weight $w_{i,N}(p)$. The remaining
  rates there and the whole spectrum outside the ball are bounded
  above by $\exp(-a\Delta_N-\xi)$ for some fixed $\xi>0$.
  This uses the local separation and the global quadratic energy
  bound, not a continuation of a single eigenvector across seams.
* On a small fixed ball, $e_N(p),e(p)\ge b_0|p|^2$ for some $b_0>0$,
  $e(p)=a(E(p)-\Delta)$ and $e(0)=e_N(0)=0$.
  At physical grid points the errors for $e_N-e$ and $w_{i,N}-w_i$
  are bounded by $Ce^{-cN}|p|^2$ and $Ce^{-cN}$ respectively.
  The limiting functions are real analytic and separately even.
  Energy has cubic symmetry and Hessian $D I$, $D=a\kappa>0$,
  and $w=w_i(0)>2/25$.
* For $q=2^{17}s\le2^{-45}$,
  $$
  \tau|\Delta_N-\Delta|\le
  n\frac{128}{127}\frac{56}{251}\frac{q^{N-2}}{1-q}=n d'_N .
  $$
  The common rate shift is included. In the stated window its
  exponential costs at most $e^{n d'_N}-1=O(e^{-cN})$.

Set $u=Dn/N^2$, $z=2\pi\sqrt{u/D}\,j$, $X=D|z|^2/2$ and $h_j=e^{-X}$.
The weight and energy Taylor polynomials use
$$
 W_2(z)=\sum_l A_l z_l^2,\quad Q_4(z)=B_4\sum_l z_l^4+
 C_4\sum_{l<m}z_l^2z_m^2 ,
$$
where $A_l=\partial_l^2w_i(0)/2$, $B_4=\partial_1^4e(0)/24$,
$C_4=\partial_1^2\partial_2^2e(0)/4$. The last denominator is
$2!2!$. The weight need not be invariant under permutations moving
the face normal.

For $p=p_j$ in the ball, putting $Y=n e(p)$ gives
$$
 |Y-X-Q_4(z)/n|\le C|z|^6/n^2,\qquad
 |Y-X|\le C |z|^4/n,\qquad
 |w_i(p)-w-W_2(z)/n|\le C|z|^4/n^2 .
$$
Both endpoints of the scalar segment $[X,Y]$ are at least
$b|z|^2$ for $b=\min(b_0,D/2)>0$. The entire segment therefore
retains Gaussian decay, even if $|Y-X|$ is large. The integral
remainder of the exponential yields
$$
 |e^{-Y}-e^{-X}+(Y-X)e^{-X}|\le
 \tfrac12|Y-X|^2 e^{-b|z|^2}.
$$
Expand the constant part of the weight to this order. Use the
first-order Lipschitz bound $|Y-X|e^{-b|z|^2}$ for the remaining
weight difference $O(|z|^2/n)$. Replacing finite weights and
exponents by limiting ones on the physical grid costs at most
$Ce^{-cN}(1+|z|^2)e^{-b|z|^2}$. Hence after removing the separated
part, the absolute coefficient error in the finite-gap normalization
is at most
$$
 C e^{-b|z|^2}\left[(|z|^4+|z|^6+|z|^8)n^{-2}
                       +(1+|z|^2)e^{-cN}\right]
$$
against $w h_j+B_j/n$, where $B_j=h_j[W_2(z)-wQ_4(z)]$.

Write $a_j=e^{\Delta\tau}m_j(n)$ for $j\in J_N$, extended by zero
elsewhere, and $r_j=a_j-w h_j-B_j/n$. For any fixed nonnegative
integer $k$, the separated part in the weighted sum costs at most
$C_k N^{3+k}e^{-\xi n}$ in finite-gap units. The shell
$\|j\|_\infty=l\ge1$ has $24l^2+2$ elements, and $|z|$ is comparable
to $|j|$ on the window. Thus every fixed polynomial cost is summable
against this Gaussian. Indices in the approximation outside the ball
or beyond the cube have $|j|\ge c_1 N$, with total weighted tail
$O_k(e^{-c_2 N^2})$ by reserving half the exponent. The weighted
finite-gap array is consequently bounded. Applying the accumulated
shift to this whole array proves
$$
 \boxed{\sum_{j\in\mathbb Z^3}(1+|j|^k)|r_j|
                \le C_k N^{-4}.}                              \tag{3}
$$
At $k=0$ use weight two. This holds for each fixed $k$ separately.
It gives the requested square weight and permits a fourth-moment
cross-check. It says nothing about uniformity in $k$ or off-grid
derivatives of a chosen finite dispersion.

## 5. Shifted Gaussian images and correction

Let $\phi_u(v)=(2\pi u)^{-3/2}\exp(-|v|^2/(2u))$ and
$H(u,y)=\sum_m\phi_u(y+m)$, $m\in\mathbb Z^3$.
For Fourier coefficients with positive phase, unfold the unit cell.
The one-dimensional Gaussian transform $I(\omega)$ satisfies
$I'=-u\omega I$, $I(0)=1$ by integration by parts. The product
therefore gives $h_j$ at $\omega=2\pi j$ in three dimensions.
Absolute convergence yields the negative-phase synthesis in (2).
For each displacement put $v=y+m$, $b_l=v_l/\sqrt u$. Introduce
$$
 P_2(b)=1-b^2,\qquad P_4(b)=b^4-6b^2+3 .
$$
Differentiating the real Gaussian twice and four times gives
$-u\partial_l^2\phi_u=P_2(b_l)\phi_u$ and
$u^2\partial_l^4\phi_u=P_4(b_l)\phi_u$. Distinct axes factor.
The resulting **shifted** correction is
$$
 \boxed{G_i(u,y)=\sum_m\phi_u(v)
 \left[\frac{\sum_l A_l P_2(b_l)}{D}
 -\frac{w}{D^2}\left(B_4\sum_l P_4(b_l)
 +C_4\sum_{l<m'}P_2(b_l)P_2(b_{m'})\right)\right].}             \tag{4}
$$
Here $m'$ indexes coordinates only. Integration by parts in the
unfolded transform gives exactly $B_j$: the quadratic term uses
$(u/D)(2\pi j_l)^2$, the fourth-order terms use $(u/D)^2$ and the
energy term has a minus sign. All differentiations and sums are
dominated on compact positive $u$ intervals by a polynomial times
a Gaussian in the image index for $y$ in a bounded cell. Equations
(2)-(4) give
$$
 S(x)=wH(u,y)+G_i(u,y)/n+R(x),\qquad
 R(x)=\sum_j r_j e^{-2\pi i j\cdot y},\quad
 \sup_x |R(x)|\le C N^{-4}.                                  \tag{5}
$$
Using $\Delta_N$ gives the same estimates. In the original covariance
units the absolute errors are $O(e^{-\Delta\tau}N^{-5})$ before the
correction and $O(e^{-\Delta\tau}N^{-7})$ after it.

Within a centered cell, exactly $b$ half-period coordinates give
$2^b$ nearest copies, including all eight at the corner. This does
not double any finite character. All images are included in (4)-(5).
With $u_\pm=D r_\pm$ the nearest image gives
$$
 H(u,y)\ge (2\pi u_+)^{-3/2}\exp[-3/(8u_-)]>0 .
$$
On this window $G_i$ is bounded. Thus the actual $S(x)$ is positive
at every site for sufficiently large $N$. The available onset may be
extremely large. The proof does not force a positive off-site sign at
short times. Indeed on a circle the spectrum with constant coefficient
one and coefficients one at frequencies one and minus one gives
$1+2\cos(2\pi y)$, negative at a half-period despite nonnegative
spectral coefficients. This is an algebraic countertest only.

## 6. Sharp contrast without subtracting approximate site values

Put $\rho=\operatorname{dist}(y,\mathbb Z^3)$, choosing a shortest
representative. By (2) the **exact** normalized loss is
$$
 S(0)-S(x)=\sum_{j\in J_N}a_j[1-\cos(2\pi j\cdot y)] .
$$
Every term is nonnegative. On the six first modes $j=\pm\hat e_l$,
$w_{i,N}(p_j)\ge w/2$ for all sufficiently large $N$ by continuity
and the weight estimate. Uniformly in the window,
$n e_N(p_j)=2\pi^2u+O(N^{-2}+e^{-cN})$ and the common-gap error
is exponentially small. Dropping the other spectral components gives
$a_j\ge w e^{-2\pi^2u_+}/4$ there. For $|v|\le1/2$,
$1-\cos(2\pi v)=2\sin^2(\pi v)\ge8v^2$ by the chord bound.
Using both signs and the second moment of the array for the reverse
inequality gives
$$
 4w e^{-2\pi^2u_+}\rho^2\le S(0)-S(x)
 \le 2\pi^2\rho^2\sum_j |j|^2 a_j\le C\rho^2 .              \tag{6}
$$
With a single step this gives the explicit lower bound
$4w e^{-2\pi^2u_+}e^{-\Delta\tau}N^{-5}$ in the original units.
It does not rely on first controlling a small difference between
two order-one image sums. Separately, taking real parts of (5) at
grid sites and using (3) with $k=2$ recovers
$|R(0)-R(x)|\le C N^{-4}\rho^2$. One need not impose artificial
symmetry on the zero extension at a Nyquist face.

For a nearest neighbor on axis $l$ the cosine remainder gives the
additional coefficient
$$
 \begin{aligned}
 N^2[S(0)-S(\hat e_l)]
 &=2\pi^2 w\sum_j j_l^2 h_j
   +\frac{2\pi^2}{n}\sum_j j_l^2 B_j\\
 &\quad-\frac{(2\pi)^4 w}{24N^2}\sum_j j_l^4 h_j
   +O(N^{-4}).                                             \tag{7}
 \end{aligned}
$$
Indeed the omitted cosine term costs $C N^{-4}\sum_j |j|^6 a_j$
in these units by Taylor's theorem. The fourth moment of $B_j/n$
costs $O(N^{-4})$ after its prefactor. The weighted errors follow
from (3). The leading term is positive and independent of the axis.
For any fixed integer $x$ the leading term is multiplied by $|x|^2$
by cubic symmetry. The correction to a nearest step can depend on
the face normal. No nonzero anisotropy is inferred.

## 7. Endpoint checks and verdict

* At $y=0$, $H=\Theta=\sum_j h_j$ and the normalized correction
  $G_i/\Theta$ equals
  $(\sum_l A_l)M_2-3w(B_4 M_4+C_4 M_2^2)$, by factorization in the
  three coordinates. Here $M_h$ is the normalized one-dimensional
  moment of $2\pi\sqrt{u/D}\,k$ with weights $e^{-2\pi^2u k^2}$.
  This restores the first coincident correction. The formula has
  not been divided by $w$.
* By (2), $V^{-1}\sum_x S(x)=e^{\Delta\tau}m_0(n)=w+O(e^{-cN})$
  from the gap comparison, zero weight and separation. In contrast,
  the average of $H$ on the grid is $\sum_{j\in N\mathbb Z^3}h_j$,
  and the corresponding sum for $G_i$ uses $B_j$, with $B_0=0$.
  Their nonzero aliases are $O(e^{-cN^2})$. Equation (5) is
  consistent at its stated precision.
* With $n=\lfloor rN^2\rfloor$, $\delta=n-rN^2$, Taylor expansion
  at fixed grid $y$ gives the $N^{-2}$ coefficient
  $D\delta w\,\partial_u H(Dr,y)+G_i(Dr,y)/r$ about $wH(Dr,y)$.
  Replacing $y$ by an intended position $y_*$ adds the leading
  spatial term $w\nabla H(Dr,y_*)\cdot(y-y_*)$ on a nearby lift.
  It can be order $N^{-1}$, since the axis profile differs between
  zero and the half-period, and one can round a rational point
  with nonzero derivative along periods one modulo its denominator.
  The actual time and offset avoid both substitutions.

No failing inference was found in the stated spatial theorem.
The exact maximum (1) and the sharper one-step test (7) are additions.
The former is weaker in magnitude at long times. It does not replace
(6). Couplings and spacings remain fixed. There is no uniform
onset for vanishing coupling claimed here, no radial monotonicity
theorem, no new exchange of time-window endpoints, no continuum
construction, microscopic derivation or real-time diffusion claim.

Finite synthetic controls test phase and normalization with modular
roots, local link geometry, signed moments, Gaussian polynomials and
the first-pair comparison. Floating image and contrast checks are
diagnostics. Six Lean statements test only finite algebra and order
implications. The operator inputs, infinite sums and estimates
require independent mathematical review.
