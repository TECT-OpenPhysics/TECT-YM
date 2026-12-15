# Adversarial audit of the joint time and volume limit

## 1. Verdict, units and inputs

The joint-limit law survives this internal rederivation. We improve
the explicit gap-shift estimate on physical grids and give a scalar
formula for the first correction. No unrestricted exchange of
long-time and volume amplitudes follows. We know the targets and
reuse earlier analytic estimates. This is not an external review.

Use the four-dimensional Euclidean SU(2) Wilson transfer with periodic
cubic spatial period $N\ge5$, all spins, two-sided stationary time,
fixed step duration $a>0$ and spatial spacing $\ell>0$. Fix
$0<t\le13/10$ and $0<s\le2^{-62}$, temporal and spatial respectively.
On product Haar probability the time convolution $A$ has independent
kernels proportional to $\exp(t X_e\cdot Y_e)$ normalized on the
unit quaternions. For $P_i(y)$ the fundamental half trace of the
spatial face of normal $i$ anchored at $y$, set
$$
 M=\exp((s/2)\sum_{y,i} P_i(y)),\quad K=MAM,\quad
 L=K/\lambda_0(K).
$$
Use the positive Haar-unit Perron vector $h_N$, the actual
$f_{i,N}(y)=P_i(y)-\langle h_N,P_i(y)h_N\rangle$, and the single-site
signal
$$
 C_{i,N}(n)=\langle h_N f_{i,N}(0),L^n h_N f_{i,N}(0)\rangle .
$$
Centering by the infinite mean at finite volume could leave an
undamped squared bias. Use $\tau=na$, energy $-\log\lambda/a$ on
positive rates and physical momentum $p/\ell$ with $\hbar=1$.

The pre-existing inputs used here are the stationary boundary
comparison, the absolute spatial covariance estimate, the momentum
audit's physical moment representation and local analyticity, the
curvature audit's graph construction and coefficient bound, and
the global audit's separation and invariant threshold. We specify
their content below. We do not use the joint-limit formula, its
power-filter argument or its complex derivative estimate as inputs.

* On the full centered invariant row the three upper rates in each
  character are in $[127b/128,129b/128]$, all remaining rates in
  $[0,73b/128]$, where $b=[I_2(t)/I_1(t)]^4>0$. The centered
  $15/16$ contraction is unchanged. With
  $x=\sqrt b$, $j_t=I_3(t)/I_1(t)$, write
  $F=3s^2[x/(4(1-x))+3xj_t/(4(1-xj_t))-x^2/(1-x^2)]+3s^4/64$.
  For the top rate $\lambda_N(p)$ set
  $\Delta_N=-\log\lambda_N(0)/a$,
  $e_N(p)=\log(\lambda_N(0)/\lambda_N(p))$.
  On the principal grid $e_N(p)\ge F|p|^2/46$.
  The same bound holds in the limit with no subscript.
  The limiting $\Delta$ is the true stationary invariant threshold
  off the vacuum, without a normalizable threshold vector there.
* At zero the top divided rate is on the permutation-symmetric line,
  with gap at least $3F/4$ to the doublet. On $|p|\le1/8$ the
  divided graph changes from its normal zero value by at most
  $F|p|^2$ in Euclidean operator norm. This gives local separation
  by the normal resolvent bound and spectral counts. We use only
  **physical** momenta for finite-volume energy comparisons.
  Near zero the limiting $e$ and the leading physical weight
  $w_i(p)$ are real analytic. The Hessian of $e$ is $D I$,
  $D=a\kappa\in(F/7,F/4)$, and $w=w_i(0)>2/25$.
  Inversion and individual axis reflections act evenly on the
  diagonal weight. The energy is invariant under cubic symmetry.
* The same stationary law in finite and infinite spatial volume
  has the local Wilson conditional specification. Changes
  of boundary data at interaction distance at least $l$ change the
  conditional mean of a smooth test $f$ by at most
  $\pi\sigma^l\sum_e \|\nabla_e f\|_\infty/(1-\sigma)$,
  $\sigma=(12s+2t)/\sqrt{12}<1$. This sums all boundary paths.
  For a fixed normal, the absolute tail of spatial covariances
  outside sup distance $l$ at time separation $h\ge0$ is at most
  $8\sigma^{h+(l-2)_+}/(\sqrt{12}(1-\sigma))$ in both systems,
  using periodic distance where applicable.

## 2. A sharper scalar comparison before accumulating time

Put $A_0=28/251$, $R=2^{-17}$ and $q=s/R\le2^{-45}$.
The divided graph on spatial squares has constant coefficient the
identity and its degree $j\ge1$ Taylor coefficient in the uniform
coupling has absolute row sum at most $A_0 R^{-j}$ (curvature audit,
Section 1). The graph acts on the whole translation orbit before
taking a character. These are already **Perron-normalized** divided
rates. In the similarity from the normalized tangent to the Haar
complement, the derivative of the normalizing scalar points along the
vacuum and is projected out. The divisor at the fixed point remains
$\lambda_0(K)$. A global spatial partition function is not estimated
twice. The only factor removed from $L$ in the graph is $b$.

### Rechecking support and periodicity

Use a marked input square and distinguish monomials in the individual
face couplings before specializing them to $s$. We use the local
factorization mechanism of the curvature audit, Section 2, as follows.
With inactive couplings set to zero the transfer on disjoint link
unions is a tensor product before restriction. Varying a tangent in
the marked component leaves the other factors at their stationary
values. The normalized image factors, so these other eigenvalue
factors cancel. The logarithmic creator coordinates add. The free
support resolvent and the square projection preserve variations
inside the marked link union. So do the convergent contour expansion
and the inverse of its compression on the included squares.
Thus an active component disconnected by links from the mark cannot
contribute, including in the on-site scalar. All supported output
squares must be kept, even those with zero face coupling.

A monomial of degree $j$ uses at most $j+1$ distinct faces including
the mark. Lift a spanning tree of their link incidences with the mark
fixed. Each added square enlarges each coordinate span by at most one,
since the two squares have a link in common. Repetitions cost degree
without enlarging the box. If $j\le N-3$, each span is at most $N-2$.
All vertices in that box are injective modulo $N$. Two coordinate
values there differing by one modulo $N$ in the positive direction
differ by exactly one: the alternative $1-N$ is outside the span.
Thus non-tree incidences lift consistently. Any supported output
face lifts as an ordinary unit square, including its closing edge.
The converse projection of the marked cluster is injective, with
the same multiplicities, local link data and incidence constraints.
The lift is unique once the mark is fixed. A cut through the unused
interval avoids the links in each direction, so no center winding
restriction appears in the local component. Identical components
use identical free multipliers, support inverses, Haar integrals
and square extractions.

Here the audit differs from the shortest-displacement comparison.
A lifted center displacement need not be the shortest one. But for
$p=2\pi k/N$ and integer $m$, the phase at displacement $\delta+Nm$
is precisely that at $\delta$, also for half-integral $\delta$.
In particular at zero the phase is one. To compare to a larger
period at nonzero momentum one can take multiples of $N$ and
pass to the limit on the common character. At zero any larger
period works. The anchored input calculation gives the symbol
column by column. Translation invariance also bounds each character
row sum by the full spatial row norm. Hence the symbols agree
coefficientwise through degree $N-3$ **on the grid**. This argument
does not extend that order of agreement to arbitrary off-grid lifts
or derivatives. The span test intentionally stops before $N-1$,
where the elementary neighbor test alone fails.

At zero the graph acts by its common row sum on the top line.
Taking two geometric tails, the divided top rates differ by at most
$2A_0 q^{N-2}/(1-q)$. Use the lower divided rate $127/128$ and
integrate the reciprocal on the interval between them. This gives
$$
 \boxed{
 \tau|\Delta_N-\Delta|\le n\,d'_N,\qquad
 d'_N={128\over127}{56\over251}{q^{N-2}\over1-q}.}           \tag{1}
$$
Thus the former $q^{\lfloor(N-1)/2\rfloor}$ bound for $N\ge15$
survives. This improves the bound, without identifying the first
actual wrapping coefficient. For the signal the relative error of
changing the gap factor is bounded by $e^{n d'_N}-1$. A true shift
$a(\Delta_N-\Delta)=1/N^2$ would give $e^{-r}$ for $n/N^2\to r$.
An $O(N^{-2})$ gap control alone would therefore fail this test.

## 3. Independent physical filter for weights and rates

### A time-uniform moment comparison

For a fixed normal let $\mu_{N,p}$ be the scalar spectral measure of
$N^{-3/2}\sum_y e^{ip\cdot(y+d_i)}h_N f_{i,N}(y)$, with $d_i$ the
offset of the square center. Its moments $M_{N,h}$ are the Fourier
sums of diagonal covariances. Use $\mu_p,M_h$ for the limiting
objects. Put $L_0=\lfloor N/8\rfloor$. For displacements of sup norm
less than $L_0$ place both insertions inside the spatial box of
link bases $[-2L_0,2L_0]^3$ over times $[-L_0,h+L_0]$.
Its interaction collar embeds for large $N$ since $4L_0+3<N$.
There is no time identification. Every walk to the exterior has
length at least $L_0-2$. Whatever the length of the slab, the tests
are just two half traces with summed gradient bound eight for
the product, four for each mean. The boundary estimate compares
any two exteriors of this same interior, hence also the two averages
over exterior data. Subtracting the two products of means costs at
most two single-test errors. The far displacements use the absolute
tails. Since phases have modulus one this gives
$$
 \sup_{p\in\mathrm{grid},\ h\ge0}|M_{N,h}(p)-M_h(p)|
 \le C(1+N^3)\sigma^{L_0-2}\le C'e^{-c_0 N},                 \tag{2}
$$
where the supremum over $p$ is on the physical grid and $h$ is
integral. The total masses are uniformly bounded by the static
comparison. In particular no boundary area grows with $h$.

### A bounded polynomial in the undivided physical rate

Choose $T$ strictly between the limiting top and second rates at
zero. By the zero comparison, local graph bound and uniform doublet
separation, one may fix $T$ as the limiting top minus $bF/4$.
There is a fixed ball and a $g>0$ such that the leading rate lies
above $T+g$ and every other rate below $T-g$ throughout the ball
in both systems, for all large $N$. For example take the absolute top shift
at zero smaller than $bF/32$ and the local variation below $bF/32$
and take $g=bF/8$. The spectra here are centered, so there is no
vacuum contribution.

For odd $d$, set $y=(1+\lambda-T)/2$ and
$$
 P_d(\lambda)=\sum_{k>d/2}{d\choose k}y^k(1-y)^{d-k}.
$$
On $[0,1]$, $0\le P_d\le1$. On the low side each term in the wrong
tail without its binomial factor is at most $[y(1-y)]^{d/2}$
because $y\le1/2$. On the high side use symmetry. The error from
the indicator of the top line is at most $(1-g^2)^{d/2}$.
In the power basis of $\lambda$, the sums of the absolute
coefficients of $y$ and $1-y$ add to two. Thus the coefficient
sum of $P_d$ is bounded by $2^d$, also after multiplying by
$\lambda$. The polynomial is bounded on the spectrum, but this
coefficient growth must still be paid in (2).

Taking the nearest odd $d$ to $\gamma N$ with
$0<\gamma<c_0/\log 2$, apply (2) to $P_d$ and $\lambda P_d$.
The differences of the respective top masses and mass times
rate are at most $C[(1-g^2)^{d/2}+2^d e^{-c_0 N}]$.
On a smaller ball $w_i(p)\ge w/2$ by continuity. The same
comparison gives $w_N(p)\ge w/4$ for large $N$.
Subtracting the two products and using the mass lower bound yields
$$
 \boxed{|w_N(p)-w_i(p)|+|\lambda_N(p)-\lambda(p)|
                \le C e^{-c N}.}                            \tag{3}
$$
This proves exponential convergence from physical data without
dividing a moment by a small rate to a growing power. It independently
checks exponential gap convergence at zero, though with a weaker
unspecified exponent. The error exponent can become very small
as couplings approach zero.

### Recovering the squared momentum gain using only grid points

Taking logarithms is Lipschitz at rates at least $127b/128$. The
centered dispersion error is therefore $O(e^{-cN})$. At $p=0$
the error vanishes exactly. Elsewhere on the physical grid
$|p|\ge2\pi/N$. Consequently
$$
 |e_N(p)-e(p)|\le C N^2 e^{-cN}|p|^2
                 \le C' e^{-c'N}|p|^2                       \tag{4}
$$
on the ball, with $0<c'<c$. This step would not be justified at
arbitrarily small non-grid momenta. It explains why replacing the
relative dispersion is safe even when replacing the common gap
could accumulate an error.

## 4. Independent summation and first correction

Take one half-open grid, with no duplication of self-opposite
characters. At an insertion the inverse Fourier transform contributes
$N^{-3/2}$ and a center phase. The phases cancel in the diagonal
covariance and only equal momenta pair. Near zero the leading line
is simple. Off that ball bound the **whole** measure by its static
mass times the global spectral comparison. On the ball the other
rates are separated by a fixed fraction from the zero top rate.
Thus for some $\xi>0$,
$$
 N^3 e^{\Delta_N\tau} C_{i,N}(n)=
 \sum_{p\ \mathrm{in\ ball}} w_N(p)e^{-n e_N(p)}
       +O(N^3 e^{-\xi n}).                                  \tag{5}
$$
No choice of a line across a boundary collision is needed.

Set $u=Dn/N^2$, $z=\sqrt n\,p$, and $z_j=2\pi\sqrt{u/D}\,j$.
Write
$$
 S(u)=\sum_{k\in\mathbb Z} e^{-2\pi^2 u k^2},\qquad
 \Theta(u)=S(u)^3.
$$
A direct count gives $S(u)\asymp 1+u^{-1/2}$: count the integers
$|k|\le u^{-1/2}$ for the lower bound and split the rest by
$m\le\sqrt u |k|<m+1$ for the upper, with at most
$2(1+u^{-1/2})$ entries per bin. The same bins control any fixed
power of $\sqrt u |k|$ against any Gaussian of positive fixed width.
By taking products, every polynomially weighted Gaussian in $z_j$
sums in absolute value to at most $C\Theta(u)$. For $|p|$ outside
the ball one can reserve half the exponent to gain $e^{-c n}$.
This pays for all added copies outside the half-open cube.
Also $N^3/\Theta(u)\le C n^{3/2}$. Thus (5)'s last term is
$O(\Theta(u)n^{-2})$ even for very slowly growing times.
Use (3), (4), and the real bound
$|e^{-x}-e^{-y}|\le |x-y|e^{-\min(x,y)}$ for real $x,y$.
Replacing the leading mass and relative energy by their limits
in (5) costs at most
$C e^{-cN}\sum_j(1+|z_j|^2)e^{-F|z_j|^2/46}
 \le C'e^{-cN}\Theta(u)$ after decreasing $c$.

### A derivative in inverse time at fixed rescaled momentum

By the separate reflections and the signed permutations of the
energy write
$$
 W_2(z)=\sum_l A_l z_l^2,\qquad
 Q_4(z)=B\sum_l z_l^4+C_4\sum_{l<m}z_l^2 z_m^2.
$$
Here $A_l=\partial_l^2 w_i(0)/2$,
$B=\partial_1^4 e(0)/24$ and $C_4=\partial_1^2\partial_2^2 e(0)/4$.
The mixed coefficient uses $2!2!$, not $4!$. These are derivatives
of the full physical functions. They are not inferred from the
distinct-face stencil alone.

For fixed $z$ vary $v$ from zero to $1/n$ in
$$
 J(v,z)=w_i(\sqrt v\,z)\exp[-e(\sqrt v\,z)/v].
$$
At zero use the analytic extensions in $v$ from evenness. This is
a method of evaluating a Taylor remainder, not a new time variable.
For $|z|/\sqrt n$ inside the ball, along each unit direction the
weight is an analytic function of $v|z|^2$ and the exponent before
negation is $|z|^2$ times another such function. Their derivatives
through second order in the scalar argument are uniformly bounded
on a smaller ball by analyticity and compactness. The latter
function is at least $F/46$ by the global bound. The product rule
therefore gives
$$
 |\partial_v^2 J|\le C(|z|^4+|z|^6+|z|^8)e^{-F|z|^2/46}.
$$
At zero,
$$
 J(0,z)=w e^{-D|z|^2/2},\qquad
 \partial_v J(0,z)=
 e^{-D|z|^2/2}\big[ W_2(z)-w Q_4(z)\big].
$$
Taylor with integral remainder and the bin estimate give, with
constants independent of the time-to-volume ratio,
$$
 \boxed{\displaystyle
 {N^3 e^{\Delta_N\tau} C_{i,N}(n)\over\Theta(u)}
 =w+{R_i(u)\over n}+O(n^{-2}+e^{-cN}).}                     \tag{6}
$$

### Three one-dimensional sums suffice

For $h=2,4$ define
$$
 M_h(u)=\frac{\sum_{k\in\mathbb Z}(2\pi\sqrt{u/D}\,k)^h
                         e^{-2\pi^2 u k^2}}{S(u)}.
$$
These are Gaussian moments, distinct from the transfer moments
in Section 3. With $A_\Sigma=\sum_l A_l$, independent summation
of the three integer components gives
$$
 \boxed{R_i(u)=A_\Sigma M_2(u)
             -3w\,[B M_4(u)+C_4 M_2(u)^2].}                 \tag{7}
$$
In the sum each of the three mixed pairs contributes separately.
This equals the prior unnormalized correction divided by $\Theta$.
In particular the first correction to the **relative** leading
factor is $R_i/(nw)$, not $R_i/n$. Equations (6) and (7) leave
the three derivative combinations unevaluated. The correction can
vanish. No sign or first nonzero order is inferred.

## 5. Heat kernel check and three regimes

On a circle of length one consider
$$
 K_u(x)=\sum_{l\in\mathbb Z}
   \frac{\exp(-(x+l)^2/(2u))}{\sqrt{2\pi u}}.
$$
It solves $\partial_u K=\partial_x^2 K/2$, has total mass one
and tends weakly to a unit point at zero as $u\downarrow0$ by
the real Gaussian integral. For $u$ bounded away from zero on
compact intervals derivatives commute with the sum. Integration
by parts gives the Fourier coefficient equation
$\partial_u\widehat K(k)=-2\pi^2 k^2\widehat K(k)$ with initial
value one. Thus $K_u(0)=S(u)$ by the absolutely convergent Fourier
series. At zero its second and fourth spatial derivatives give
$$
 M_2=-{u\over D}{K_u''(0)\over K_u(0)},\qquad
 M_4={u^2\over D^2}{K_u^{(4)}(0)\over K_u(0)}.
$$
In the image sum the polynomials multiplying the Gaussian for
$D M_2$ and $D^2 M_4$ are respectively $1-l^2/u$ and
$3-6l^2/u+l^4/u^2$, normalized by the image mass.
These formulas check the reciprocal scale, moment signs and
Fourier normalization without importing the previous summation.

**Small $u$.** The image at zero dominates. The other images give
$$
 \Theta(u)=(2\pi u)^{-3/2}
 [1+6e^{-1/(2u)}+O(e^{-1/u})],\qquad
 R_i(u)\longrightarrow {A_\Sigma\over D}
              -{3w(3B+C_4)\over D^2}.
$$
For the moments a polynomial in $1/u$ times the first image
exponential still tends to zero. Thus $n=o(N^2)$, $n\to\infty$
gives
$$
 C_{i,N}(n)\sim {w e^{-\Delta\tau}\over(2\pi\kappa\tau)^{3/2}},
$$
since $n d'_N\to0$ and $N^3 u^{3/2}=(\kappa\tau)^{3/2}$.
Taking infinite volume first also gives this leading law and
the stated first coefficient by (6) and fixed-time convergence.
Along general small-$u$ paths the image error need not be
$o(1/n)$. The correction in (6) is relative to the **full**
Gaussian sum. For example, $n=\lfloor N^2/(2D\log N)\rfloor$
has $e^{-1/(2u)}\sim N^{-1}$, larger than $1/n$.

**Positive finite $u$.** For $n/N^2\to r\in(0,\infty)$,
$$
 N^3 e^{\Delta\tau} C_{i,N}(n)\to w\Theta(Dr).
$$
On any compact positive interval for $n/N^2$, (1) costs
exponentially little, (6) gives an $O(N^{-2})$ error against
$w\Theta(u)$ and $O(N^{-4})$ after the actual correction.
Replacing $u$ by its limit requires attention to the speed.
For $n=\lfloor rN^2\rfloor$, let $\delta=n-rN^2\in(-1,0]$.
Smoothness of the two functions on compact positive intervals gives
$$
 N^3 e^{\Delta\tau} C_{i,N}(n)=w\Theta(Dr)
 +\frac{D\delta w\Theta'(Dr)+\Theta(Dr)R_i(Dr)/r}{N^2}
 +O(N^{-4}).                                                \tag{8}
$$
The first term of this numerator would be missed by freezing
the argument before expansion. For $r=1/2$ the two parities of
$N$ give $\delta=0,-1/2$, and $\Theta'(Dr)<0$ from its series.
Hence the scaled second coefficient about the limiting argument
need not converge. The earlier $O(N^{-2})$ statement remains valid.

**Large $u$.** The direct Fourier modes give
$\Theta(u)=1+6e^{-2\pi^2u}+O(e^{-4\pi^2u})$ and
$R_i(u)=O((u+u^2)e^{-2\pi^2u})$. Alternatively (5) and the
global comparison bound the nonzero contributions in the scaled
signal by $C[\Theta(2Fu/(46D))-1]$, with the zero remainder
$O(e^{-\xi n})$. Hence $N^3e^{\Delta_N\tau}C_{i,N}(n)\to w$
as $N,n\to\infty$ with $u\to\infty$. At fixed period the exact
limit is $w_N(0)$ by finite spectral separation. Using $\Delta$
instead in the joint limit is justified if $n d'_N\to0$, for
example for $n=o(q^{-(N-2)})$ at fixed $q$. This is sufficient,
not necessary. An upper bound on the shift cannot decide its
actual sign or prove failure on longer paths.

The endpoint shell remainders follow by factoring out the
squared-length-two exponential from all remaining nonzero triples
and bounding the residual sum at a fixed positive Gaussian width.
At no stage is the normalized zero-character fluctuation identified
with an ordinary infinite-row threshold eigenvector. Replacing
momentum by $p/\ell$ changes the Hessian to $\ell^2\kappa I$ and
side length to $N\ell$, leaving $u$ unchanged.

## 6. Boundaries and reproducibility

No failing implication was found in the stated joint-limit law.
Using the stronger stabilization order for off-grid derivatives,
dropping image terms too early, assuming a fixed second coefficient
after rounding, and using the infinite gap for unrestricted times
would exceed the proof. At $s=0$ the positive curvature scale
vanishes, and at $t=0$ the centered rates vanish. There is no
uniform assertion as these parameters approach zero, no continuum
passage, no microscopic TECT derivation and no relativistic mass
identity.

The rational controls test periodic steps and aliases, a bounded
binomial filter and its coefficients, synthetic spectra and mixed
quartic terms. Floating heat-kernel comparisons are diagnostics only.
Six scalar Lean lemmas concern a short step, the binomial margin,
a product bound, a grid inequality and correction algebra. They
do not certify the analytic construction or the infinite limits.
The result remains subject to independent mathematical review.
