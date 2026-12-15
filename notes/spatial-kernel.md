# A periodic spatial profile for two Wilson plaquettes

## 1. Local signal and statement

Use the same stationary four-dimensional Euclidean SU(2) Wilson model
as in the joint-limit audit. Space is the cubic torus
$\Lambda_N=(\mathbb Z/N)^3$, $N\ge5$, $V=N^3$. Time is two-sided.
Fix $0<t\le13/10$, $0<s\le2^{-62}$, temporal step $a>0$ and spatial
spacing $\ell>0$. Use all spins on the gauge-invariant row in product
Haar probability, without gauge fixing. For a spatial square based at
$y$ of normal $i$, let $P_i(y)$ be its fundamental half trace. Put
$$
 M=\exp\big((s/2)\sum_{i,y} P_i(y)\big),\quad K=MAM,\quad
 L=K/\lambda_0(K),\quad g_y=h_N(P_i(y)-\langle h_N,P_i(y)h_N\rangle).
$$
Here $A$ is the temporal Haar convolution with independent quaternion
kernels proportional to $\exp(t X_e\cdot Y_e)$, each normalized to
integral one. The positive Perron vector $h_N$ has Haar norm one.
Use the actual finite mean in both insertions. Our observable is
$$
 C_{i,N}(x,n)=\langle g_0,L^n g_x\rangle,\qquad x\in\Lambda_N .
$$
The inner product is conjugate linear in the first slot. Both faces
have the same normal. Time reflection reverses the stationary path.
The physical time is $\tau=na$ and the separation is $\ell x$ modulo
$N\ell$. No rescaling of an individual local insertion is made.

Let $\Delta_N$ be the finite invariant gap and $\Delta$ the infinite
stationary invariant gap. Write $e(p)=a(E(p)-\Delta)$ for the limiting
relative step energy with dimensionless momentum $p$ (physical $p/\ell$).
Let $D I$ be its Hessian at zero, $D=a\kappa>0$, and $w=w_i(0)>2/25$
the limiting leading physical weight in the normalized Fourier column.
Define
$$
 u=Dn/N^2=\kappa\tau/N^2,\quad y=x/N\bmod\mathbb Z^3,\quad
 H(u,y)=\sum_{j\in\mathbb Z^3} e^{-2\pi^2u|j|^2} e^{-2\pi i j\cdot y}.
$$
$H$ is real. Reversing the two insertions yields the same profile.
For **each fixed** $0<r_-\le r_+<\infty$, let $r_-\le n/N^2\le r_+$.
The constants below may depend on this interval and the fixed model.
For all sufficiently large $N$, simultaneously at every site,
$$
 \boxed{\quad S_N(x):=N^3e^{\Delta\tau}C_{i,N}(x,n)
 = w H(u,y) + \frac{G_i(u,y)}{n} + R_N(x),\qquad
 \sup_x |R_N(x)|\le C N^{-4}.\quad}                         \tag{1}
$$
The correction $G_i$ is given in Section 4. In particular the leading
absolute error in the **original** covariance is at most
$C e^{-\Delta\tau}N^{-5}$, or $C e^{-\Delta\tau}N^{-7}$ with the
correction. One can use $\Delta_N$ in (1) as well. Results with
$\Delta$ require the accumulated-shift estimate below.

Let $\rho(y)=\operatorname{dist}(y,\mathbb Z^3)$ in Euclidean norm.
There is a stronger contrast estimate
$$
 |R_N(0)-R_N(x)|\le C N^{-4}\rho(y)^2,\qquad
 c \rho(y)^2\le S_N(0)-S_N(x)\le C\rho(y)^2               \tag{2}
$$
for $c>0$. A bounded uniform error alone would not separate the
leading peak from a neighboring site. This extra factor does.
For large $N$ the signal is strictly positive everywhere in this
window and strictly largest at the coincident site modulo periods.
No radial ordering of all other points is asserted.

## 2. Exact Fourier identity and inputs

Use a single half-open cube $J_N=[-N/2,N/2)^3\cap\mathbb Z^3$,
$p_j=2\pi j/N$ and $d_i=\sum_{l\ne i}\hat e_l/2$. With the
momentum convention of the momentum audit set
$$
 \psi_j=V^{-1/2}\sum_{z\in\Lambda_N} e^{ip_j\cdot(z+d_i)}g_z,\qquad
 m_j(n)=\langle\psi_j,L^n\psi_j\rangle.
$$
Inversion gives $g_x=V^{-1/2}\sum_j e^{-ip_j\cdot(x+d_i)}\psi_j$.
Translations commute with $L$ and orthogonalize distinct characters.
The two center phases cancel, including at a change of lift. Hence
$$
 V C_{i,N}(x,n)=\sum_{j\in J_N}e^{-2\pi i j\cdot x/N}m_j(n).
                                                               \tag{3}
$$
One may also expand $m_j(n)$ directly. Translation invariance leaves
$V$ ordered pairs at each offset, giving
$m_j(n)=\sum_x e^{ip_j\cdot x} C_{i,N}(x,n)$. In particular the sum
over $x$ equals $m_0(n)$. This checks the signs and volume factors.
The diagonal spectral moments are real and nonnegative by positivity
of $L$. Conjugation pairs $j$ with $-j$ modulo $N$. A self-inverse
character is counted once, even if its centered vector acquires a
sign under a reciprocal shift. Equation (3) is unchanged by adding a
period to $x$. The cosine form is exact at grid sites. Positivity of
the moments alone does not imply positivity of (3) at all sites.

We use the following fixed-spacing estimates from the
joint-limit audit, Sections 1 through 4, and the
global minimum audit. They are analytic inputs. The
coincident asymptotic for an already summed signal would not suffice.

* The centered $15/16$ contraction is retained. The total spectral
  mass of each $\psi_j$ is uniformly bounded by static summability.
  The largest rate at zero is $\exp(-a\Delta_N)$. The relative step
  energy of the leading line is $e_N(p)$, with $e_N(0)=0$ and
  $e_N(p)\ge b_0 |p|^2$ in the principal cube for some fixed $b_0>0$.
  The limiting inequality holds as well. On a fixed small ball at
  zero, the leading line is simple, of physical weight $w_{i,N}(p)$.
  Other rates there, and all rates outside, are at most
  $\exp(-a\Delta_N-\xi)$ for some fixed $\xi>0$. This follows by
  shrinking the ball inside the local separation region and using
  the global bound outside. No choice of a line through a crossing
  on the zone boundary is needed.
* On the ball at physical grid points,
  $|w_{i,N}(p)-w_i(p)|\le Ce^{-cN}$ and
  $|e_N(p)-e(p)|\le Ce^{-cN}|p|^2$. The limiting functions are
  analytic there and even under the coordinate reflections. Only
  the energy requires full cubic invariance.
* With $q=2^{17}s\le2^{-45}$,
  $$
    \tau|\Delta_N-\Delta|\le n d'_N,\qquad
    d'_N=\frac{128}{127}\frac{56}{251}\frac{q^{N-2}}{1-q}.
  $$
  This bound includes the common zero-momentum shift with the true
  Perron divisor. In our window $n d'_N\le r_+ N^2 d'_N$ is exponentially
  small in $N$. No conclusion for unrestricted times is required.

## 3. Summable errors before inserting phases

Extend $A_{N,j}=e^{\Delta_N\tau}m_j(n)$ by zero outside $J_N$.
Set $z_j=2\pi\sqrt{u/D}\,j$, $h_j=\exp(-2\pi^2u|j|^2)$ and
$$
 W_2(z)=\sum_l A_l z_l^2,\quad
 Q_4(z)=B\sum_l z_l^4+C_4\sum_{l<m}z_l^2z_m^2,\qquad
 B_j=h_j[W_2(z_j)-wQ_4(z_j)] .
$$
Here $A_l=\partial_l^2 w_i(0)/2$, $B=\partial_1^4 e(0)/24$,
$C_4=\partial_1^2\partial_2^2 e(0)/4$. No quartic coefficient is
fitted to a spatial observation. We prove
$$
 \sum_{j\in\mathbb Z^3}(1+|j|^2)
 \left|A_{N,j}-w h_j-B_j/n\right|
 \le C(n^{-2}+e^{-cN}).                                    \tag{4}
$$

First discard the separated part of the physical measure. Its cost
in this sum is bounded by $C N^5 e^{-\xi n}$, since there are $N^3$
indices and $|j|^2\le3N^2/4$. Inside the ball the remaining term is
$w_{i,N}(p_j)e^{-n e_N(p_j)}$. Replacing the mass and relative
energy by their limits costs pointwise at most
$$
 C e^{-cN}(1+|z_j|^2)e^{-b_0|z_j|^2}
$$
by the real exponential difference bound and $z_j=\sqrt n\,p_j$.
On the fixed window $2\pi\sqrt{r_-}|j|\le|z_j|\le
2\pi\sqrt{r_+}|j|$. Every fixed polynomial in $j,z_j$ times a
Gaussian of fixed positive width in $z_j$ is absolutely summable
with a common bound. This pays the extra factor in (4).

For the local replacement put $v=1/n$. At fixed $z\ne0$, write
$w_i(\sqrt v z)=f(v|z|^2)$ and $e(\sqrt v z)/v=|z|^2 g(v|z|^2)$,
where the direction of $z$ is held fixed. On a smaller closed ball,
even analyticity gives bounded first and second derivatives of
$f,g$ in their scalar argument, uniformly in direction. For example
one may restrict the convergent multivariate series to a line,
then bound the differentiated series on a smaller radius.
We have $g\ge b_0$. The value and derivative at $v=0$ of
$f(v|z|^2)\exp(-|z|^2g(v|z|^2))$ are
$$
 e^{-D|z|^2/2}w,\qquad
 e^{-D|z|^2/2}[W_2(z)-wQ_4(z)] .
$$
Its second derivative on $[0,1/n]$ is bounded in magnitude by
$C(|z|^4+|z|^6+|z|^8)e^{-b_0|z|^2}$, directly by the product
rule. At zero the expansion is exact. Taylor's formula therefore
costs $O(n^{-2})$ after the weighted sum. All added indices outside
the ball, including repetitions of characters beyond $J_N$, have
$|j|\ge c_1 N$ for a fixed $c_1>0$. Reserve half the Gaussian
exponent to bound their weighted sum by $C e^{-c_2N^2}$. This proves
(4) with no estimate that relies on cancellation at a specific $x$.

The weighted norm of $A_{N,\cdot}$ is now bounded by a constant.
Replacing $A_{N,j}$ by $e^{\Delta\tau}m_j(n)$ on $J_N$ and zero off
it adds at most $C(e^{n d'_N}-1)$ to (4). Thus for this latter array
the residual coefficients $r_j$ after subtracting $w h_j+B_j/n$
satisfy $\sum_j(1+|j|^2)|r_j|\le C N^{-4}$. This also explains
why a mere order $N^{-2}$ error in the common gap would be inadequate.
No complex interpolation of a finite-grid dispersion has been used.

## 4. Kernel, first correction and zero displacement

Multiply by the phases in (3) and sum. Their absolute value is one.
This proves (1) with
$$
 G_i(u,y)=\sum_j B_j e^{-2\pi i j\cdot y}
 =-\frac{u}{D}\sum_l A_l\partial_l^2H
 -w\left(\frac{u}{D}\right)^2
 \left(B\sum_l\partial_l^4H+
       C_4\sum_{l<m}\partial_l^2\partial_m^2 H\right).       \tag{5}
$$
The spatial derivatives here act on the **unit torus variable** $y$.
Each pair of derivatives supplies a minus sign. The sums converge
absolutely with all fixed derivatives on compact positive $u$ windows.

To identify the kernel, periodize the Gaussian on $\mathbb R^3$:
$$
 H(u,y)=(2\pi u)^{-3/2}
       \sum_{m\in\mathbb Z^3}\exp(-|y+m|^2/(2u)).          \tag{6}
$$
Indeed the right hand side has total mass one, solves
$\partial_u H=\tfrac12\Delta_y H$ by termwise differentiation and
converges weakly to a point mass at zero by rescaling the Gaussian.
Its Fourier coefficients solve the scalar ODE with initial value
one and exponent $-2\pi^2|j|^2u$. Uniqueness of the continuous
Fourier sum gives (6). At a face, edge or corner of the centered
cell there can be two, four or eight equally near images. Keeping
one of them is insufficient. For $u_\pm=D r_\pm$ a nearest image
already gives the uniform lower bound
$$
 H(u,y)\ge (2\pi u_+)^{-3/2}\exp[-3/(8u_-)]>0 .
$$
Combined with (1), $w>0$ and bounded $G_i$, this yields eventual
positivity. The lower bound can be extremely small. There is no
practical finite-size threshold claimed here.

At $x=0$ the kernel is exactly $\Theta(u)=\sum_j h_j$. Dividing
by it and using the three independent coordinate sums gives
$$
 \frac{G_i(u,0)}{\Theta(u)}
 =\Big(\sum_l A_l\Big)M_2(u)-3w[B M_4(u)+C_4M_2(u)^2]=R_i(u)
$$
where $M_h(u)$ is the normalized one-dimensional moment of
$2\pi\sqrt{u/D}\,k$ with weights $\exp(-2\pi^2u k^2)$.
This recovers the previous first correction, including the three
mixed pairs, in the common time window. The identity of observables
at zero holds for every $n,N$ so the other coincident regimes of the
joint audit also remain intact. We do not claim these compact-window
absolute bounds with the same constants at either endpoint.

As a normalization check the discrete spatial mean of $H(u,x/N)$
samples only $j\in N\mathbb Z^3$, giving $1+O(e^{-cN^2})$.
For $G_i$ the zero term vanishes and the mean is $O(e^{-cN^2})$.
This agrees to the stated order with
$V^{-1}\sum_x S_N(x)=e^{\Delta\tau}m_0(n)=w+O(e^{-cN})$
from the physical zero column. A grid average is not the continuous
integral of the periodized Gaussian.

## 5. Resolving displacements down to one lattice step

Take $y$ with coordinates in $[-1/2,1/2]$. The real part of the
residual sum represents $R_N$ exactly at lattice sites, even for
self-inverse modes. Thus
$$
 |R_N(0)-R_N(x)|\le
 2\pi^2\rho(y)^2\sum_j |j|^2 |r_j|
 \le C N^{-4}\rho(y)^2
$$
by $1-\cos v\le v^2/2$. The same estimate with $B_j$ in place of
$r_j$ bounds $|G_i(u,0)-G_i(u,y)|$ by $C\rho(y)^2$. In the leading
contrast every cosine loss has a nonnegative coefficient. Retain only
the six modes $\pm\hat e_l$. For $|t|\le1/2$ concavity of sine gives
$1-\cos(2\pi t)=2\sin^2(\pi t)\ge8t^2$. Consequently
$$
 16 e^{-2\pi^2u_+}\rho(y)^2
 \le H(u,0)-H(u,y)
 \le 2\pi^2\sum_j |j|^2 h_j\,\rho(y)^2 .
$$
Multiply by $w$, absorb the $O(1/n)$ and residual contrast errors
and obtain (2). This verifies a distinct peak even when
$\rho(y)=1/N$. For any fixed integer offset $x$ one obtains more:
$$
 N^2[S_N(0)-S_N(x)]
 =2\pi^2 w |x|^2\sum_j j_1^2 e^{-2\pi^2u|j|^2}+O_x(N^{-2}).
                                                               \tag{7}
$$
Expand the cosine to second order and bound the fourth moment
uniformly. Reflections cancel the cross terms and cubic symmetry
equalizes the three diagonal entries. The contrast of the $1/n$
correction in (1) is already $O_x(N^{-4})$. In particular the
nearest-site contrast of the **unscaled** signal is of order
$e^{-\Delta\tau}N^{-5}$ on this window. Losing the phase would
force the contrast to vanish.

## 6. Limits, rounding and scope

If $n/N^2\to r>0$ finite and $x/N\to y_*$ modulo periods then
$S_N(x)\to w H(Dr,y_*)$. For $n=\lfloor r N^2\rfloor$ put
$\delta=n-rN^2$. At the actual grid offset $y=x/N$,
$$
 S_N(x)=w H(Dr,y)
 +\frac{D\delta w\,\partial_u H(Dr,y)+G_i(Dr,y)/r}{N^2}
 +O(N^{-4}).
$$
This follows by smoothness in $u$ and $1/n=1/(rN^2)+O(N^{-4})$.
If also replacing $y$ by a target $y_*$ rounded to the grid,
the leading term changes by
$w\nabla_y H(Dr,y_*)\cdot(y-y_*)+O(|y-y_*|^2)$
using a nearby lift. That effect can be of order $N^{-1}$.
For example, $H(u,\cdot)$ on a coordinate axis has distinct
values at zero and a half-period by Section 5, so some open
interval has nonzero derivative. Choose a rational target in it.
Along periods one modulo its denominator the coordinate rounded
down differs by a fixed nonzero fraction of $1/N$. This is why
the uniform approximation uses the actual site and the actual time.

These claims concern correlations in Euclidean time. The heat
equation describes the scaling profile of a band with a quadratic
minimum. It supplies no real-time diffusion, continuum gauge theory,
microscopic TECT derivation, new particle interpretation or
normalizable infinite-volume vector at the threshold. The constants
can deteriorate as a coupling vanishes. The fixed positive spacings
and the quoted narrow coupling range are essential here.

The finite checks in the spatial kernel script test discrete
characters, aliases, lost phases and quartic terms on synthetic data.
Numerical comparisons with shifted Gaussian images are diagnostics.
The Lean lemmas in PlaquetteSpatialKernel.lean cover finite
norm, phase and scalar identities only. The analytic inputs and the
new estimates remain subject to independent mathematical review.
