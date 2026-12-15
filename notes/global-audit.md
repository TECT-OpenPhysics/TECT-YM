# Hostile audit of the global Wilson minimum and stationary gap

## 1. Decision and fixed inputs

The global comparison survives with a stronger constant. In the
notation of the global minimum note, at each physical momentum
and also in the infinite-volume limit,
$$
 r_1(0)-r_1(p)\ge {11\over50}F S,\qquad
 E_1(p)-E_1(0)\ge {F\over46a}\,d(p)^2.                  \tag{1}
$$
The full invariant stationary edge and the stated local prefactor
survive. We also give the integrated local spectral weight at the
edge. The audit is internal, with shared inputs and known targets.
It is neither external review nor an end-to-end formal proof.

Take the four-dimensional Euclidean SU(2) Wilson model with all
spins, spatial volume $V=N^3$ periodic, original stationary time step
$a>0$, spatial spacing $\ell>0$, $0<t\le13/10$, $0<s\le2^{-62}$.
Use all gauge-invariant functions for $N\ge5$. At $N=3,4$ impose
even parity under each center sheet. The full-space limit uses only
$N\ge5$. The one-step Haar operator is
$L=MAM/\lambda_0(MAM)$, with $M=\exp(s\sum P/2)$ over spatial
half traces, and $A$ the product of Haar-normalized kernels
$\exp(t X_e\cdot Y_e)$ on unit quaternions. The Haar-unit positive
ground state is $h$. No normalization by a free or approximate
ground state is used.

Here are the inputs retained from the stationary, momentum and
curvature arguments. They are hypotheses of this rederivation.
Use $k=I_2(t)/I_1(t)$, $x=k^2$, $b=x^2$, $j=I_3(t)/I_1(t)$ and
$$
 C_2=3\left({x\over4(1-x)}+{3xj\over4(1-xj)}
                -{x^2\over1-x^2}\right),\quad
 \alpha=C_2s^2/12,\quad\beta=s^4/256,\quad F=12(\alpha+\beta).
$$
The opposite and adjacent six-face coefficients are respectively
$$
 o=\beta{(1+x)^4(1+8x+x^2)\over(1-x^2)^3},\quad
 v=\beta{1+8x+26x^2+36x^3+26x^4+8x^5+x^6\over(1-x^2)^3}.
$$
Use $o\ge v\ge\beta$, $t^2/50\le C_2\le t^2/4$ and
$o/\beta\le1+6t^2$. Put $H=4(\alpha+v)\ge F/3$.

* The three centered top rates in each character are $b$ times
  the roots of a real graph matrix $B=gI+D+R$, between $127b/128$
  and $129b/128$ **after** multiplication by $b$. All remaining
  centered rates are in $[0,73b/128]$. The larger centered-space
  bound $15/16$ is retained. $g$ is independent of momentum.
  The graph need not be symmetric. The two stencils below are in
  $D$. The curvature audit, Section 4, for the time-dependent cube
  coefficients gives, with $\epsilon=2^{-14}$,
  $$
    R_{ij}(p)=\sum_\delta R_{ij,\delta}e^{ip\cdot\delta},\qquad
    \max_i\sum_{j,\delta}|R_{ij,\delta}|
               \max(1,\|\delta\|_\infty^2)\le\epsilon F .
  $$
  Repeated faces stay in this error. The bound and even reflection
  symmetry hold on shortest lifts with ties split. The limiting
  matrices exist by coefficient stabilization. Only on actual grids
  and their limits do we infer physical spectra.
* Retain the limiting stationary row law $\pi_0$, convergence of
  fixed local space-time moments and the stationary one-step Markov
  representation, the smooth-cylinder covariance comparison, and
  the momentum audit's continuous physical matrix measures $\nu_p$.
  Its Section 5 gives real analytic upper mass $W$ and first moment
  near zero. $\|W-I/4\|_2\le2^{55}s^2$ and the limiting leading
  energy has dimensionless-momentum Hessian $\kappa I$ with
  $F/(7a)<\kappa<F/(4a)$. This input concerns a neighborhood only.
  Use $E=-\log(\lambda)/a$ on positive rates, with $\hbar=1$.

## 2. Reconstructing the spectra and boundary phases

Write $p$ in the closed principal cube, $d=|p|$,
$c_i=\cos(p_i/2)$, $y_i=1-c_i^2$, $S=\sum y_i$. The center of
normal $i$ is offset by $d_i=\sum_{j\ne i}\hat e_j/2$.
For a link in direction $k$ there are two incident centers for
each normal $i\ne k$, displaced by plus and minus half a step on
the remaining axis. Thus the unoriented incidence matrix in center
phases is $U_{ki}=2c_l$ when $\{k,i,l\}=\{1,2,3\}$ and zero on
the diagonal. Each face is counted four times on the return.
For a cube the row is $2c^T$, with two returns per face. Removing
returns and correcting the two opposite neighbors gives the
independent count
$$
 D=\alpha(U^TU-4I)+v(4cc^T-2I)+2(o-v)\operatorname{diag}(\cos p_i).
$$
The signs are those of the half trace, invariant under face reversal.
This yields diagonal $2\alpha\sum_{j\ne i}\cos p_j+2o\cos p_i$ and
off-diagonal $H c_i c_j$. In particular the return subtraction
does not remove the parallel opposite face.

For either part alone set the coefficients of the other to zero.
For the sum let $u_i=D_{ii}-Hc_i^2$. The trace is
$\sum(u_i+Hc_i^2)$, the sum of principal two-minors is
$\sum_{i<j}[u_i u_j+H(u_i c_j^2+u_j c_i^2)]$, and expanding the
six permutations in the determinant leaves
$\prod u_i+H\sum_i c_i^2\prod_{j\ne i}u_j$. Thus the whole spectrum
is given by the zeros of
$$
 \prod_i(z-u_i)-H\sum_i c_i^2\prod_{j\ne i}(z-u_j).
$$
Do not add separately ordered eigenvalues of the two parts.
In each equal-$u$ group split off the orthogonal complement of
its restricted cosine vector. This retains the whole group if
that vector vanishes. In the remaining coordinates, one per
nonzero group, the equation is
$1=H\sum_g \|c_g\|^2/(z-u_g)$. For $H>0$ there is one solution
between consecutive active poles and one above the last, by strict
monotonicity and the pole limits. Add any coincidence with an
inactive eigenvalue. If all groups vanish or $H=0$ take the diagonal.
At zero this gives $4\alpha+2o+2H$ and a double root lower by $3H$.

For the exact graph the spectral disks of radius $\sqrt3\epsilon F$
about the eigenvalues of $gI+D$ follow from the normal resolvent
and $\|R\|_2\le\sqrt3\|R\|_\infty$. Any separated union retains its
count by a contour along $gI+D+uR$, $0\le u\le1$. At collisions
use whole physical projections. This estimate alone cannot compare
nearby characters.

A shift by $2\pi m$ multiplies column $i$ by
$J_{ii}=(-1)^{\sum_{l\ne i}m_l}$. Matrix representatives transform
by conjugation with $J$, including at ties since differences are
integral translations of center offsets. A stabilizing signed
permutation carries the same return sign after the permutation.
Opposite momenta are conjugate. A self-opposite grid point is counted
once, with each component zero or, for even $N$, possibly $\pi$.

For $i\ne j$ a displacement is half-integral in axes $i,j$ and
integral in the third. Independent reflection averaging turns
each exponential into a product of cosines. For odd $m$,
$|\cos(mu/2)|\le |m|\cos(u/2)$ on the principal interval by
$|\sin(mw)|\le |m|\sin w$ at $w=(\pi-|u|)/2$.
Consequently
$$
 |R_{ij}(p)|\le4\epsilon F c_i c_j.
$$
The factor four comes from $4|\delta_i\delta_j|$. Thus the active
block ($c_i>0$) has strictly positive off-diagonals. After adding
a scalar, positivity gives a simple leading root there. Each
inactive coordinate splits off. At one seam compare its scalar to
both roots of the active block, with discriminant
$(B_{ii}-B_{jj})^2+4B_{ij}B_{ji}>0$. Two inactive coordinates
are equal by exchange and at the corner all three coincide.
In the interior the lower pair can still coincide, for example on
the body diagonal by the permutation action after reflections.

There is a stronger crossing test. Along $(u,\pi,\pi)$ subtract
the corner where the error is scalar. Since
$|\cos(nu)-(-1)^n|\le 2n^2 c_1^2$ for integral $n$, we obtain
$$
 |B_{11}-B_{22}-4(o-\alpha)c_1^2|\le4\epsilon F c_1^2 .
$$
At $t=s^2$, $\alpha/\beta\le(256/48)s^2<1/100$. At $t=1$,
$\beta/\alpha\le(600/256)s^2<1/100$ and $o\le7\beta$.
Since $\epsilon F=12\epsilon(\alpha+\beta)$ the two signs are
strictly opposite for **each** $|u|<\pi$. At fixed $s$ the finite
graph is continuous in $t$ on this compact interval by its
separated analytic construction. Stabilization with a uniform
tail preserves this in the limit. A triple coincidence occurs for
some intermediate coupling at each such momentum in the limit
and at each such allowed even-grid point. Neither a common
crossing coupling nor a list of all crossings follows.

## 3. A different comparison for nonnormal matrices

Take a unit complex right eigenvector $z$ at any physical momentum.
Its eigenvalue is real. We estimate the real part of the quadratic
form, without a variational principle for $B$. At zero permutation
symmetry gives a common diagonal and a common off-diagonal $H+e$,
$|e|\le\epsilon F$, so the row sum is $r_1(0)$. Against that scalar
the diagonal loss from $D$ in coordinate $i$ is
$4\alpha(S-y_i)+4o y_i\ge0$. The remaining reference loss is $H Q$,
where
$$
 Q=\sum_{i<j}(|z_i|^2+|z_j|^2-2c_i c_j\operatorname{Re}\bar z_i z_j)
   =2+\sum c_i^2|z_i|^2-|c^Tz|^2.
$$
Set $Y=\sum y_i |z_i|^2$. The bounds
$|c^Tz|^2\le 3-S$ and $|c^Tz|^2\le3(1-Y)$ give respectively
$Q\ge S-Y$ and $Q\ge2Y$. Twice the first plus the second proves
$Q\ge 2S/3$. The constant is attained for equal cosines and a
constant unit vector.

The zero-momentum error contributes $e\sum_{i<j}|z_i-z_j|^2$
before allowing for its change. With $m=|z_i|^2+|z_j|^2$,
$r=2\operatorname{Re}(\bar z_i z_j)$ and $c=c_i c_j$,
$2(m-cr)-(m-r)=(1-c)(m+r)+c(m-r)\ge0$.
Thus the combined loss is at least $(H-2\epsilon F)Q$.
Evenness and the moment bound give
$$
 \|R(p)-R(0)\|_2\le{\sqrt3\over2}\epsilon F\|p\|_1^2
 \le {3\sqrt3\over2}\pi^2\epsilon F S\le26\epsilon F S
$$
using $d^2\le\pi^2 S$. Subtracting at the same volume is essential.
Two separate absolute errors would lose the tiny momentum regime.
We conclude for every such root
$$
 r_1(0)-r(p)\ge[(1/3-2\epsilon)2/3-26\epsilon]FS
 > {11\over50}FS\quad(S>0).
$$
At zero the weak inequality holds as well. Integrating $1/r$ up to
the actual divided top rate costs at most the denominator $129/128$.
Since $\pi^2<10$ and $(128/129)(11/50)/10>1/46$, (1) follows.
Only the rate ratio cancels $b$. The physical gap retains it.
This proof does not use the sign of the off-diagonals away from zero.
The lower bound is uniform in $N$ at fixed couplings. The nearest
nonzero momenta themselves approach zero.

## 4. Testing for an invisible invariant sector

Let $\lambda_N=b r_{1,N}(0)\to\lambda_*=b r_1(0)$. Multiplication
by $h$ is unitary from the probability row to the Haar row.
It intertwines translations and gauge transformations by uniqueness
of the positive vacuum and identifies the stationary one-step
operator $T_N$ with $L$. For $N\ge5$, decompose any centered
invariant vector jointly under $T_N$ and the three spatial shifts.
All rates in a given character satisfy the upper bound from (1)
by the ordering of the remaining spectrum. The joint measure is
therefore supported on
$$
 0\le\lambda\le\lambda_N-{11\over50}bF S(p).                 \tag{2}
$$

Take any continuous invariant cylinder $f$ with its own mean removed
in each volume. For its joint measure every integral of
$\lambda^n e^{i m\cdot p}$ converges, for $n\ge0$, $m\in\mathbb Z^3$.
These are fixed space-time correlations (choose the matching
translation sign), including the zeroth moment. The limiting
commuting shifts and self-adjoint stationary transfer $T$ give the
same moments by the stationary Markov construction. Polynomial and
trigonometric approximation on $[0,1]\times\mathbb T^3$ now gives
weak convergence. In particular the positive part of
$\lambda+(11/50)bF S-\lambda_*$ has limiting integral zero, since
its integrals are bounded by $|\lambda_N-\lambda_*|$ times bounded
masses. This avoids any convergence assumption on spectral projectors.

Continuous cylinder functions are dense on the compact product
with its row law. Gauge averaging is a contraction and uses only
the endpoints of a cylinder's links. Averaging and subtracting the
mean therefore give density in
$\mathcal H_0=L^2(\pi_0)^{\rm gauge}\ominus\mathbb C1$.
The positive part just tested is a bounded operator, hence vanishes
on this whole space. In particular
$$
 \lambda_*\|f\|^2-\langle f,T f\rangle\ \ge\
 {11bF\over200}\sum_j\|(I-U_j)f\|^2,                       \tag{3}
$$
where $U_j$ now denotes translation by one lattice site and the
factor four comes from the squared character difference.
No completeness of the three observable columns was assumed.
An orthogonal invariant sector above the rate bound would give a
nonzero projection detected by some centered invariant cylinder.

A threshold eigenvector would be supported at spatial momentum
zero. To exclude it, take a smooth centered cylinder. The
stationary covariance comparison bounds its correlations with its
own translates at $m$ by a support-dependent constant times
$\sum_{l\ge(\|m\|_\infty-C)_+} q^l$,
$q=(12s+2t)/\sqrt{12}<1$. Indeed the gradient endpoints belong to
fixed finite supports and each walk step advances by at most one
in sup distance, up to fixed endpoint offsets. Take the volume limit
at each fixed translate first. The bound is summable since the
number of translations within radius $l+C$ grows only cubically.
For averages of translates over a cube of size $M^3$, the squared
norm is at most this absolute sum divided by $M^3$. Any invariant
vector for the shifts pairs equally with the average and the
original function. Smooth invariant cylinders are dense by smooth
approximation on finite products followed by gauge averaging.
Thus no nonzero centered translation-invariant vector exists.
The same averaging with a character rules out individual momentum
atoms. This conclusion concerns the ordinary row.

## 5. Measuring the edge through energy windows

Use a local centered spatial half trace $f_i=P_i(0)-\pi_0(P_i(0))$
and its scalar transfer measure $\mu_i$. In finite volume the
Fourier columns are $V^{-1/2}\sum_y e^{ip\cdot(y+d_i)}h f_{i,N}(y)$
with the finite mean. Fourier inversion contributes $V^{-1/2}$
and the conjugate center phase. Distinct characters are orthogonal,
so each diagonal spectral measure receives exactly $1/V$.
The weak limit is
$$
 \mu_i=\int_{\mathbb T^3}(\nu_p)_{ii}\,{dp\over(2\pi)^3}.
$$
Indeed each moment of the diagonal fiber measures converges along
every sequence of grids approaching a point by the momentum audit.
Compactness and continuity imply uniform approximation on the grids
by the limiting moment function (otherwise take a bad subsequence).
Use Riemann sums and then polynomials. There is no additional
multiplicity from a choice of half-zone.

At zero the simple physical line has projector
$\mathbf 1\mathbf 1^*/3$ by permutation symmetry, the doublet and
the ordering. In Hermitian coordinates the physical weight is
$w_i(p)=(W^{1/2}P_{\rm top}(p)W^{1/2})_{ii}$. Thus
$w_i(0)=W_{\rm sym}(0)/3>2/25$. Using graph eigenvector lengths
instead would not compute the observable's weight. Near zero,
analyticity of $W$ and the physical first upper moment gives
analyticity of the simple projector by a local contour. Inversion
gives $w_i(p)=w_i(0)+O(|p|^2)$. Likewise
$E_1(p)=\Delta+\kappa|p|^2/2+O(|p|^4)$,
$\Delta=-\log(\lambda_*)/a$. All local error constants here may
depend on the fixed positive couplings and spacing.

For sufficiently small $u>0$ the window from $\Delta$ to
$\Delta+u$ sees only this simple line near zero. This follows
from (1) outside a fixed ball and continuity and separation inside.
By (1) any contributing point has $|p|^2=O(u)$. The expansion then
sandwiches the contributing region between balls of squared radii
$2(u\mp C u^2)/\kappa$ for a large fixed $C$. The lower inclusion
uses the expansion throughout the smaller ball. With
$G_i(u)=\mu_i([e^{-a(\Delta+u)},\lambda_*])$ we obtain
$$
 \boxed{\displaystyle G_i(u)=
 {w_i(0)\over6\pi^2}\left({2\over\kappa}\right)^{3/2}
 u^{3/2}+O(u^{5/2}).}                                      \tag{4}
$$
Here $4\pi/3$ is the unit ball volume, divided by $(2\pi)^3$.
Positive mass in every such window proves sharpness of (2).
In particular
$$
 \|T|_{\mathcal H_0}\|=\lambda_*,\quad
 0<\Delta=\lim_{N\to\infty}-a^{-1}\log\lambda_N<\infty .
$$
Positivity and finiteness follow from $0<k\le13/40$ and the
band bounds. The edge is continuous spectrum for this self-adjoint
operator by (3) and the absence of eigenvectors. No assertion of
purely absolutely continuous spectrum is needed.

For $\tau=na>0$, integrate the positive kernel
$e^{-\tau v}=\int_v^\infty\tau e^{-\tau u}\,du$ against the
energy excess distribution. Zero transfer mass contributes nothing
at positive time. Tonelli gives
$$
 e^{\Delta\tau}\langle f_i,T^n f_i\rangle
   =\tau\int_0^\infty e^{-\tau u}G_i(u)\,du .
$$
The far tail is exponentially small by the finite total mass.
Multiplying the coefficient in (4) by
$\Gamma(5/2)=3\sqrt{\pi}/4$ yields
$$
 \boxed{\displaystyle
 \langle f_i,T^n f_i\rangle=e^{-\Delta\tau}
 \left[{w_i(0)\over(2\pi\kappa\tau)^{3/2}}
                 +O(\tau^{-5/2})\right].}
$$
This checks the Gaussian normalization through a different integral.
Changing to physical momentum $p/\ell$ contributes $\ell^3$ and
replaces $\kappa$ by $\ell^2\kappa$, canceling the volume factor.
The kinetic mass remains $1/(\ell^2\kappa)$. Measuring time in
steps would put $a$ in the power as well as the exponential.
At finite volume and fixed site the first line carries
$w_{i,N}(0)/V$ and survives exponentially rescaled long time with
the **finite** gap. The extra power of time then diverges.
At infinite volume the sharp zero-character line belongs to the
separate fluctuation completion. It does not supply a normalizable
stationary row vector.

## 6. Review boundary

No implication of the global minimum note failed within these inputs.
The tests target phase aliases, inactive poles, nonnormality, exchange
of limits and a missing invariant sector. The rational program checks
finite models of the identities and margins, including synthetic
coefficients and asymmetric defects. Six Lean statements check scalar
steps only (in the window factor take $q=\sqrt{\pi}$,
$r=\sqrt{2/\kappa}$). Neither tests the analytic transfer hypotheses.
At $s=0$ the dispersive comparison loses its positive coefficient.
At $t=0$ there is no positive centered rate. No uniform window size
as the couplings vanish, general regulator path, relativistic rest
mass, microscopic TECT emergence, continuum limit or continuum
Yang-Mills mass gap follows.
