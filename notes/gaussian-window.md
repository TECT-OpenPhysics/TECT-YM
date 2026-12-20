# Relative Gaussian accuracy for an infinite-volume plaquette correlation

## 1. The law and its quantifiers

We consider the four-dimensional Euclidean SU(2) Wilson model in the
stationary infinite-volume state, with the lattice regulator retained.
Fix $0<t\le13/10$, $0<s\le2^{-62}$, time step $a>0$ and spatial
spacing $\ell>0$. Take periodic spatial cubes of side $N\ge5$ first,
all representations on the gauge-invariant row with product Haar
probability, no gauge fixing and two-sided reversible time. The
thermodynamic limit precedes the large-time estimate.

For a fixed normal $i$ use the spatial unit-square fundamental half
trace $P_i(x)$. On a finite row set
$$
 M=\exp((s/2)\sum_{x,i}P_i(x)),\quad K=M A_t M,\quad
 L_N=K/\lambda_0(K),\quad g_{x,N}=h_N(P_i(x)-\langle h_N,P_i(x)h_N\rangle).
$$
The temporal convolution $A_t$ has independent one-link kernels
proportional to $\exp(t X_e\cdot Y_e)$ in unit quaternion coordinates,
normalized to integral one. The positive Perron vector $h_N$ has Haar
norm one. For every fixed integer displacement and delay let
$$
 C_i(x,n)=\lim_{N\to\infty}\langle g_{0,N},L_N^n g_{x,N}\rangle,
 \qquad x\in\mathbb Z^3,\quad n\in\mathbb Z_{\ge0}.
$$
This is the connected covariance in the stationary local limit. The
physical time is $\tau=na$, the separation is $\ell x$ and the
momentum is $p/\ell$ in units with $\hbar=1$.

Let $\Delta>0$ be the stationary invariant gap, let $\kappa I$ be
the Hessian of the lowest energy in dimensionless $p$ at zero and let
$w=w_i(0)>2/25$ be the leading physical weight in the normalized
same-normal Fourier fluctuation. Set
$$
 D=a\kappa>0,\qquad y=\frac{x}{\sqrt{Dn}},\qquad
 \mathcal G_i(x,n)=
 \frac{w e^{-\Delta\tau}}{(2\pi\kappa\tau)^{3/2}}e^{-|y|^2/2}.
$$
The width in physical length units is $\ell\sqrt{\kappa\tau}$.
For every fixed $A>0$, uniformly at all sites
$|x|\le A\sqrt{\kappa\tau\log n}$, as $n\to\infty$,
$$
 \boxed{\frac{C_i(x,n)}{\mathcal G_i(x,n)}
 =1+\frac{P_i^{(1)}(y)}{n}
   +O_A\left(\frac{1+|y|^8}{n^2}\right),\qquad
 \sup\left|\frac{C_i}{\mathcal G_i}-1\right|
 \le C_A\frac{1+(\log n)^2}{n}.}                             \tag{1}
$$
The supremum is over the stated window. The polynomial is given in
Section 4. The constants may depend on the fixed model. In particular
the signal is positive throughout this window for all sufficiently
large $n$. No uniform onset as a coupling vanishes is asserted.

Section 3 uses an arbitrary but **fixed** expansion depth selected
before taking the limit. Section 5 gives a second estimate by a local
complex translation and proves uniform relative convergence whenever
$|y|\le b_n$ with $b_n=o(n^{1/4})$. We give a conditional boundary
test at order $n^{1/4}$ in $y$. No sign or nonvanishing of the full
quartic tensor is assumed.

## 2. Exact measure before any spatial asymptotics

The analytic inputs are from the momentum audit (Sections 2 and 5),
global minimum audit (Sections 3 through 5), and spatial audit
(Sections 2 through 4). They can be checked at the
[pinned preceding edition](https://github.com/TECT-OpenPhysics/TECT-YM/commit/b8b0f11bf1912187e426ce446cbd50b3c54c7890).
We state the needed conclusions to isolate dependence on that work.

* The finite and limiting moments have absolutely summable spatial
  tails, bounded outside sup distance $l$ by
  $8\sigma^{n+(l-2)_+}/[\sqrt{12}(1-\sigma)]$ with
  $\sigma=(12s+2t)/\sqrt{12}<1$. In finite volume use periodic distance.
  Local convergence holds at each fixed delay. Retain the $15/16$
  contraction on the centered invariant space.
* In a ball about zero the leading rate is simple and equals
  $\exp[-a\Delta-e(p)]$ where $e(p)=a(E(p)-\Delta)$.
  Its diagonal physical weight $w_i(p)$ and $e(p)$ are real analytic
  and separately even on the ball. The energy has cubic symmetry,
  $e(0)=0$, $e''(0)=D I$ and $e(p)\ge b|p|^2$ there for fixed $b>0$.
  The weight is obtained from the Hermitian compression with the
  physical Gram matrix. It is not determined by a graph eigenvector
  norm. Analyticity of these limiting functions is used only locally.
* On a sufficiently small closed cube $Q=[-\delta,\delta]^3$ in the
  ball, the other spectrum is at most $\exp(-a\Delta-\eta)$ for some
  $\eta>0$. The same bound holds for the **whole** centered spectrum
  outside $Q$, by global minimality with the quadratic lower bound.
  Shrinking $Q$ can reduce $\eta$. No individual projection through
  zone-boundary crossings is used.

To see the normalization, the finite diagonal moment of the column
$N^{-3/2}\sum_z e^{ip\cdot(z+d_i)}g_{z,N}$, where $d_i$ is the
half-face offset, is the Fourier sum of the covariances with positive
phase. Each offset has $N^3$ ordered pairs and the two center phases
cancel. The moment limit is the Fourier series of $C_i(\cdot,n)$
by the first input and the order of the two limits. Inverting this
absolutely convergent series gives the local covariance, with
negative phase and measure $dp/(2\pi)^3$ on a single Brillouin torus.
The static bound controls the total spectral mass at each momentum.
Consequently, for all integer $x$ and all positive $n$,
$$
 e^{\Delta\tau} C_i(x,n)=
 \int_Q e^{-ip\cdot x} w_i(p)e^{-n e(p)}\frac{dp}{(2\pi)^3}
 + O(e^{-\eta n}).                                           \tag{2}
$$
The constant is independent of $x$ since the phase has modulus one.
This is an identity with an estimated remainder **after** taking
the thermodynamic limit. It holds for each pair $(x,n)$, so growing
offsets can be chosen in it. No finite-period estimate for a compact
positive range of $n/N^2$ is evaluated at zero. No finite exponent
is replaced at a delay growing with the period.

## 3. Real expansion with a budget for the smallest signal

Use $z=\sqrt n\,p$ and write $\zeta=x/\sqrt n=\sqrt D\,y$.
For a unit direction $\theta$, define
$$
 f_\theta(q)=w_i(\sqrt q\,\theta),\qquad
 g_\theta(q)=e(\sqrt q\,\theta)/q,\quad g_\theta(0)=D/2 .
$$
Evenness removes odd degrees. On a smaller cube all derivatives of
each fixed order in $q$ are bounded uniformly in direction up to
$q=|p|^2$. This follows by restricting the local convergent power
series to a closed ball inside its convergence region and taking
the cube inside that ball. Also $g_\theta(q)\ge b$ on the segments
used below, decreasing $b$ if necessary.

For fixed $z\ne0$, $\theta=z/|z|$, expand
$$
 F_z(v)=f_\theta(v|z|^2)\exp[-|z|^2 g_\theta(v|z|^2)]
$$
at $v=0$ through degree $J$, where $0\le v\le1/n$ and
$z\in\sqrt n\,Q$. At $z=0$ take the constant $w$. For fixed $m$,
the product and chain rules bound its $m$-th derivative by
$$
 C_m(1+|z|^{4m})e^{-b|z|^2}.
$$
Each derivative pays $|z|^2$ from the argument and at most one
additional $|z|^2$ from the exponent. Taylor's integral remainder
therefore costs $O_J(n^{-J-1})$ in absolute integral, before any
division by a small Gaussian. In particular the estimate does not
require $|z|^4/n$ to be small throughout the integration cube.

Let $W_{2j}$ and $E_{2j}$ denote the homogeneous Taylor parts of
$w_i$ and $e$ with factorials included. Thus $W_0=w$ and
$E_2(z)=D|z|^2/2$. The coefficient of $v^j$ is
$e^{-D|z|^2/2}T_j(z)$ with
$$
 T_j(z)=[v^j]\left(\sum_{h=0}^{j} W_{2h}(z)v^h\right)
 \exp\left[-\sum_{h=1}^{j} E_{2h+2}(z)v^h\right].
$$
The degree is at most $4j$, since a factor of order $h\ge1$ costs
at most $4h$ powers. Each coefficient can now be integrated on
$\mathbb R^3$ with exponentially small truncation error. The
Gaussian Fourier transform with negative phase and measure
$dz/(2\pi)^3$ is $(2\pi D)^{-3/2}e^{-|\zeta|^2/(2D)}$.
A factor $z_l$ acts as $i\partial_{\zeta_l}$. Define
$$
 P_i^{(j)}(y)=w^{-1}e^{|y|^2/2}\,
 T_j(iD^{-1/2}\nabla_y)e^{-|y|^2/2}.
$$
These are real polynomials of degree at most $4j$, with
$P_i^{(0)}=1$. Including the volume element $n^{-3/2}$, we obtain
uniformly over **all** $x$ the absolute expansion
$$
 \frac{(2\pi Dn)^{3/2}}w e^{\Delta\tau} C_i(x,n)
 =e^{-|y|^2/2}\sum_{j=0}^{J} n^{-j}P_i^{(j)}(y)
 +O_J(n^{-J-1}).                                             \tag{3}
$$
The separated term in (2) costs $O(n^{3/2}e^{-\eta n})$ in these
units and can be absorbed at any fixed order.

On $|y|\le A\sqrt{\log n}$ the Gaussian is at least $n^{-A^2/2}$.
After division the last error costs $O_J(n^{-J-1+A^2/2})$.
Choose $J=\lceil A^2/2\rceil+1$, once for each fixed $A$.
The cost is now $O_A(n^{-2})$. The finitely many terms of orders
$2$ through $J$ are bounded together by
$C_A(1+|y|^8)/n^2$, since $(1+|y|^4)/n$ tends to zero uniformly there.
The term of order one costs $C(1+|y|^4)/n$. This proves (1).

For comparison, using only $J=1$ and an absolute bound gives a
relative remainder of order $n^{-2+A^2/2}$. At $A=2$ that test
already stops forcing decay. This is a failure of a truncated
estimate. Equation (3) resolves it for every fixed $A$. It would
be unjustified to let $J$ grow with time without controlling $C_J$.

## 4. First spatial correction and checks

Write $W_2(z)=\sum_l A_l z_l^2$,
$E_4(z)=B_4\sum_l z_l^4+C_4\sum_{l<m}z_l^2z_m^2$.
Here $A_l=\partial_l^2 w_i(0)/2$, $B_4=\partial_1^4 e(0)/24$ and
$C_4=\partial_1^2\partial_2^2 e(0)/4$. The normal is fixed, so the
three $A_l$ need not be equal. With $U(v)=1-v^2$ and
$V(v)=v^4-6v^2+3$, $T_1=W_2-wE_4$ gives
$$
 \boxed{P_i^{(1)}(y)=
 \frac{\sum_l A_l U(y_l)}{wD}
 -\frac{B_4\sum_l V(y_l)+C_4\sum_{l<m}U(y_l)U(y_m)}{D^2}.}      \tag{4}
$$
The factor $1/w$ belongs to the weight correction. At $x=0$
the coefficient is $\sum_l A_l/(wD)-3(3B_4+C_4)/D^2$,
the coincident infinite-volume **relative** coefficient. No sign
or nonvanishing is assumed for it. For fixed lattice displacement
the first coefficient changes by $O_x(1/n)$ since it is even.
Keeping the Gaussian change separately gives
$$
 1-\frac{C_i(x,n)}{C_i(0,n)}
 =\frac{|x|^2}{2Dn}+O_x(n^{-2}).
$$
This recovers a positive one-step spatial loss. The earlier exact
strict absolute maximum still holds at all fixed integer times.
The eventual positive sign in (1) uses the new relative estimate.

## 5. An independent error estimate by local complex translation

The following argument also tests whether the logarithmic radius
is intrinsic. It only uses the holomorphic extensions of the two
limiting scalar functions around zero, supplied by their real
analytic power series. It never moves the unknown complementary
spectral measure or a nonanalytic cutoff into complex momentum.

Fix $B>0$ and allow $|y|\le B n^{1/4}$. Shrink $Q$ so the functions
are holomorphic on a neighborhood of the cube with a small imaginary
collar. In the integral in (2) shift $p$ to $p-i x/(Dn)$, one coordinate
at a time. Each vertical side has real part on a face of the cube.
There $\operatorname{Re} e\ge b\delta^2/2$ by continuity for sufficiently
small shifts, since the real energy is at least $b\delta^2$.
All partial shifts have $\operatorname{Im}p\cdot x\le0$, so the phase
does not grow. The total side cost is $O(e^{-c n})$. This estimate
applies for all sufficiently large $n$ because $|x|/(Dn)\le
B n^{-1/4}/\sqrt D$. Even after multiplication by
$n^{3/2}e^{|y|^2/2}$, this cost and the separated part of (2)
are exponentially small for each fixed $B$.

On the translated cube put $v=\sqrt{Dn}\,\operatorname{Re}p$,
$Z=v-iy$ and $p=Z/\sqrt{Dn}$. Use the complex bilinear square
$Z\cdot Z$, and the ordinary complex Euclidean norm for bounds.
The quadratic exponential including the phase is exactly
$\exp[-(|v|^2+|y|^2)/2]$. Define
$$
 R=n[e(p)-D(p\cdot p)/2],\qquad R_4=E_4(Z)/(D^2 n).
$$
On the cube with its collar, the power series bounds give
$$
 |R|\le C |Z|^4/n,\quad |R-R_4|\le C|Z|^6/n^2,\quad
 w_i(p)=w+W_2(Z)/(Dn)+O(|Z|^4/n^2).
$$
In particular $|R|\le |v|^2/4+C_B$: use
$|Z|^4\le2(|v|^4+|y|^4)$ and
$|v|^2/n\le 3D\delta^2$, first fixing local series bounds and then
reducing $\delta$. Thus the translated integral divided by the
leading signal is dominated by $C_B e^{-|v|^2/4}$, including for
large real $v$ in the growing cube.

The inequalities $|e^{-R}-1+R|\le |R|^2 e^{|R|}/2$ and
$|e^{-R}-1|\le |R|e^{|R|}$ show that replacing
$w_i(p)e^{-R}/w$ by
$$
 1+W_2(Z)/(wDn)-R_4
$$
costs at most $C_B n^{-2} (|Z|^4+|Z|^6+|Z|^8)e^{|v|^2/4}$.
Against the normalized Gaussian in $v$ the cost is at most
$C_B n^{-2}(1+|y|^8)$. The polynomial integrals extend over all
real $v$ with exponentially small tails. For independent standard
normal coordinates, the expectations of $Z_l^2$ and $Z_l^4$ are
$U(y_l)$ and $V(y_l)$, and the mixed moments factor. This reproduces
(4) including all directional coefficients, with the same remainder
bound on the larger window. At the outer edge the bound itself
need not be small.

In particular, for **any** nonnegative sequence $b_n=o(n^{1/4})$,
$$
 \sup_{|x|\le\sqrt{\kappa\tau}\, b_n}
 \left|\frac{C_i(x,n)}{\mathcal G_i(x,n)}-1\right|
 \le C\left[\frac{1+b_n^4}{n}+\frac{1+b_n^8}{n^2}\right]\longrightarrow0 .
                                                               \tag{5}
$$
Use $B=1$ eventually. This result does not require selecting a growing
Taylor depth in Section 3.

### Boundary test

For a sequence of actual lattice sites with $y/n^{1/4}\to v_*$,
the translated integrand at every fixed real $v$ has
$R_4\to E_4(-i v_*)/D^2=E_4(v_*)/D^2$ and
$R-R_4=O_v(n^{-1/2})$. The weight tends to $w$ and the cube grows
to all of $\mathbb R^3$. Apply the preceding domination with a fixed
$B>|v_*|$ to the unexpanded integrand, extended by zero off the cube:
$$
 \boxed{\frac{C_i(x,n)}{\mathcal G_i(x,n)}
 \longrightarrow \exp[-E_4(v_*)/D^2],
 \qquad \frac{x}{\sqrt D\,n^{3/4}}\longrightarrow v_* .}        \tag{6}
$$
Rounding a vector to a lattice site preserves this hypothesis.
If the full quartic polynomial is nonzero on a direction, pure
Gaussian relative accuracy fails at that scale in that direction.
If it vanishes there the ratio tends to one on that ray at this scale.
The actual directional nonvanishing is **open** in this proof.
A truncated hopping stencil cannot settle it. No universal maximal
range or statement beyond this scaling follows here.

## 6. Evidence and limitations

The fixed model and all preceding inputs are shared with the earlier
Wilson work. Equations (3) and (5) provide two controls of the small
signal. Both rely on the same local analyticity and physical
normalization. No external mathematical review is implied.

The finite checks compare order budgets, Taylor products, Gaussian
moments and differentiated polynomials. An independent scalar lattice
walk tests the signs and scaling in a known analytic example. It
uses no Wilson observations. Its floating comparisons are diagnostics.
The six Lean lemmas cover scalar implications and identities only.
The stationary limit, spectral inputs, Fourier estimates and contour
bounds still require mathematical review.

No finite-time all-site sign outside the stated results, real-time
diffusion, continuum limit, microscopic TECT origin or relativistic
mass identity follows. In particular this result stays on the
infinite lattice with fixed positive spacings.
