# The native Kelvin grid and a two-time test for one loop

A smooth polar reading can lose its meaning when neighboring
vectors become orthogonal in the limit. A result for almost
every spacing leaves this possibility at the specified spacing.
Here we control whole finite patches **at that spacing**, for
one class of regular joint-level laws. Under the assumptions
below the same loop size at two times distinguishes these laws
from the Wilson law with error tending to zero as the lag tends
to zero. The test is uniform in volume, at fixed physical cutoff.

## Sources and scope

* The [fixed-scale time test](fixed-cells.md) gives regularity
  of subsequential paths and a conditional comparison of Wilson
  paths with free heat paths. The [peak study](peak-law.md)
  gives a finite-dimensional density estimate. Neither alone
  controls a specified spacing in all large volumes. We keep
  the same imposed grid and distinguish it from moving peaks.
* We screened regular microcanonical projections, entropy per
  site, conditioned Fourier fields and Kelvin lattice readings.
  [Franzosi, (8)](https://arxiv.org/pdf/1204.6144#page=3)
  uses the exterior product of constraint gradients. For two
  constraints its squared norm is the product of their squared
  norms less the squared inner product. We verify the exact
  regular-level passage below. [Chatterjee, Theorem 1](https://arxiv.org/pdf/1203.4027#page=9)
  concerns a different field, with mass and energy held fixed.
  Here charge and energy per volume are fixed. No prior assertion
  of equivalence of ensembles or typical cell selection is used.
* For the second law use continuous-time stationary Kelvin Wilson
  at fixed spacing as in the [physical row](kelvin-audit.md).
  The [four-column bridge calculation](fixed-cells.md)
  is checked for the local time interval below. The same size
  reading has a separate [long-time test](kelvin-return.md).

## Verification

### 1. Inputs and claims

On tori of side $2\pi n$, $n\ge2$, write $\theta$ for position,
$N=n^3$, and $\langle\cdot\rangle$ for spatial average. Use a
complex triple $U$ and a scalar $b$ in Fourier modes
$e^{ik\cdot\theta/n}$ with $\|k\|_\infty\le Kn,2Kn$, respectively.
Fix an integer $K\ge2$. Work with Lebesgue measure in real and
imaginary coefficient coordinates, so $\|\cdot\|_2$ agrees with
root mean square in space. Assume
$$
 Q=\|U\|_2^2/2+\|b\|_2^2=q>0,\qquad
 H=H_1(U)+H_2(b)-e\operatorname{Re}\langle\bar b U^T U\rangle=E
$$
with fixed real $e\ne0$. These smooth functions are translation
invariant. Use the normalized regular coarea law proportional to
$d\sigma/|\nabla Q\wedge\nabla H|$ on the rank-two locus. No
separate mass is assigned to critical points. Require the following.

1. The joint level has $\|U\|_2\ge c>0$, and derivatives of $H$
   through order three on the charge ball are bounded by a polynomial
   in $n$ in coefficient norm.
2. There is a regular preparation with two adjustable real
   coordinates. More precisely, in orthogonal coordinates split
   off two real coefficients $v$ from the remaining $w$. There
   are centers of bounded total norm, fixed $p\ge2$ and $\delta>0$
   such that whenever the perturbation in $w$ has spatial $L^p$
   norm at most $\delta$, the two equations have a solution in
   $v$ with nonsingular Jacobian. One can equivalently use a
   common ball of small perturbations in finitely many fixed
   spatial derivative $L^p$ norms, including order zero. This is
   a local controllability hypothesis on the levels. It is checked,
   for example, by a uniformly simple two-variable root with
   coefficients stable under these perturbations.
3. For the time assertion use stationary, translation invariant
   field paths as in the fixed-scale time test. We need its
   finite moment bounds and a volume independent estimate
   $\mathbb E|U(t+h,\theta)-U(t,\theta)|\le C h$ for $0<h<1$.
   This follows from the projected velocity bound in that test
   by integration. Time and length units are fixed, independently
   of $n$. The first two hypotheses suffice at one time.

Use the grid of angular step $\pi/2$, hence $(4n)^3$ labels.
A native Kelvin square has offsets $(2,1,0),(2,0,1),(2,-1,0),
(2,0,-1)$ in these steps, up to translation and rotation. The
grid also contains other sites. We may translate a sampling
pattern by every grid shift by spatial stationarity even if a
shift is not a symmetry of the labeled tiling.

For **every fixed finite grid patch** of distinct labels the
vector values have relative entropy bounded uniformly in $n$
against independent standard real Gaussian coordinates. Constants
can depend on the patch and the fixed inputs. This persists in
every subsequential local limit. In particular every such square
has nonzero values and invertible neighboring overlaps almost
surely at each fixed time.

### 2. Cost of the exact shell and an upper bound for its projection

Let $\gamma_n$ be a product Gaussian of variance $N^{-1}$ per
real coefficient. Write $Z_n$ for the regular coarea mass weighted
by its density. On the charge sphere the Gaussian exponential
factor lies between $e^{-Nq}$ and $e^{-Nq/2}$. Hence the normalized
weighted and unweighted regular laws dominate one another up to
$e^{C N}$, once finiteness and positivity are proved.

First $Z_n\ge e^{-C N}$. In the $w$ coordinates add centered
Gaussian noise of variance $\sigma^2/N$ around the preparation.
Each real field value and each required spatial derivative of the
noise has variance bounded by $C_K\sigma^2$. This follows from
the number of frequencies, fixed derivative multipliers and
orthogonal compression. The expected spatial $p$-moments are
$O(\sigma^p)$. Choosing fixed small $\sigma$ puts at least half
the probability in the allowed ball. There $\|w\|_2$ is uniformly
bounded. The original $w$ density relative to this smaller
Gaussian is at least $\sigma^{D-2}e^{-CN}$ in dimension $D=O(N)$.
At the solution, $v$ is bounded by charge and its independent
Gaussian density is at least $e^{-CN}$ up to constants. The
Jacobian determinant has a polynomial upper bound. The graph
formula for regular coarea integrates the density divided by
that determinant, summing all simple roots. This follows by
a change to $(w,Q,H)$ on local diffeomorphism charts and a
partition of unity. At least one such root for each allowed $w$
suffices. No product assumption on the constrained law enters.

For the upper bound keep **all** sampled values of $U$ fixed.
We first exhibit a small set of invisible directions with a
quantitative mixed Hessian. In a component $a$ with
$\|U_a\|_2\ge c/\sqrt3$ use the four orthonormal functions
$$
 \phi_j=\sqrt2\sin(2\theta_1)e^{ij\theta_2/n},\quad j=0,1,2,3.
$$
They vanish at all grid sites and fit the vector box. Let $M$
have columns the scalar Fourier coefficients of $U_a\phi_j$.
All products fit in the doubled scalar box. We claim
$$
 s_{\min}(M)\ge c_K n^{-3}\|U_a\|_2 .
$$
Indeed if Laurent coefficients occupy an interval of length $L$,
then multiplication by $z-r$ has norm from below
$\max(1,|r|)/L$ on these inputs. For $|r|\le1$ recover the input
from the highest frequency downwards by at most $L$ shifts of the
output with multipliers of modulus at most one. For $|r|>1$
start at the lower endpoint and use multipliers bounded by
$1/|r|$. This also works for vector-valued coefficients. Factor
the degree at most three polynomial in $e^{i\theta_2/n}$. The
coefficient norm is at most $2^3$ times the absolute leading
coefficient times the product of $\max(1,|r|)$ over roots.
Each intermediate length is $O_K(n)$. In coordinate one the sine
is a constant times a shifted difference of stride $4n$.
Each residue chain has bounded length at fixed $K$. This proves
the claim without any lower bound on a point value.

Choose four scalar rows of maximum absolute minor. If their
matrix is $B$, write $M=CB$. Every entry of $C$ has modulus at
most one by replacing a row and using Cramer's rule. Hence
$s_{\min}(B)\ge s_{\min}(M)/(2\sqrt{N_b})$ where
$N_b=(4Kn+1)^3$. There are $O_K(n^{12})$ choices including the
component. For each choice take sixteen real coordinates $z=(x,y)$,
using amplitudes $\sqrt2 x$ in the four complex vector directions
and $y$ in the four complex scalar directions, identifying each
complex four-space with $\mathbb R^8$. Now
$$
 Q=Q_{\rm rest}+|z|^2,\qquad
 H_{yx}=-2\sqrt2 e\,\operatorname{Realification}(B).
$$
Thus open sets where the mixed block has least singular value
greater than $\lambda=c' n^{-9/2}$ cover the level for sufficiently
small fixed $c'>0$. Use fixed coordinates within each such set
and sum upper bounds over choices. The minor is selected pointwise
only for establishing the cover.

### 3. A slice near a critical point or a collapsing radius

Fix a choice and the remaining coordinates. Put $f(z)=H$ on
this slice and $R^2=q-Q_{\rm rest}>0$. Use a polynomial bound
$L\ge1$ on the second and third derivatives, and take $\lambda\le1$.
For all $\eta>0$ on the good set just specified,
$$
 \frac1{2\eta}\int_{S_R^{15}\cap{\rm good}}
 \mathbf1_{|f-E|<\eta}\frac{d\sigma_R}{2R}
 \le C L^2\lambda^{-3}R^{12}.                                     \tag{1}
$$
In a chart $z(t)=R(\omega\sqrt{1-|t|^2}+t)$, $t\perp\omega$,
centered at a good point, set $D(t)=f(z(t))/R^2$. Its Hessian
at zero is the tangent compression of
$A=D^2f(R\omega)-\alpha I$ with
$\alpha=\nabla f(R\omega)\cdot\omega/R$. The scalar shift leaves
the mixed block unchanged. On the eight-dimensional $y$ space,
$|Av|\ge\lambda |v|$. Imposing $v\perp\omega$ and $Av\perp\omega$
loses at most two dimensions. Thus the compressed Hessian has at
least six singular values at least $\lambda$ and at least three
eigenvalues of one sign of that size.

Subtract the affine Taylor polynomial of $f$ at $R\omega$ before
scaling. The chart function becomes an affine function of $t$
plus $\alpha\sqrt{1-|t|^2}$ plus a remainder with second and
third derivatives bounded by $CL$ on $|t|\le1/2$. Indeed the
gradient remainder before scaling is at most $CL R$ and every
chart derivative of $z$ costs $O(R)$. If $|\alpha|>2CL$ with
the constant enlarged, the square-root term forces definiteness
throughout the chart. Otherwise the third derivative is $O(L)$.
In either case on a ball of radius $\rho=c''\lambda/L$ some fixed
two-plane has Hessian at least $\lambda/2$ after a possible sign
change. Freeze the other thirteen coordinates. On the resulting
closed disk minimize the signed function, possibly at the boundary.
On any feasible ray from that minimum the radial derivative is at
least $\lambda r/2$ by convexity. The area in a band of width
$2\eta/R^2$ is at most $C\eta/(\lambda R^2)$ by polar integration.
A separated net centered at good points needs $O(\rho^{-15})$
charts. Multiply by $O(\rho^{13})$ for the frozen coordinates
and $O(R^{14})$ for the charge surface factor. This proves (1).

The Gaussian density on the sixteen coordinates, including the
constant change of variables, is at most
$C n^{24} e^{-n^3R^2/2}$. Since
$\sup R^{12}e^{-n^3 R^2/2}\le C n^{-18}$, (1) costs at most
$C n^6L^2\lambda^{-3}$ per choice. The measured values are
independent of these sixteen coordinates under the reference
product Gaussian. Thus any bounded nonnegative continuous
function of the samples integrates against the unnormalized
weighted regular level at most $C L^2 n^{63/2}$ times its
reference expectation, after summing all choices.

To justify this passage, impose $Q=q$ first and bound the
normalized energy strips as above with the open good sets.
On compact regular charts with a continuous cutoff bounded by
one and supported inside their union, the two-level change of
variables gives the exact joint coarea integral in the limit of
these strips. Use sums of chart cutoffs bounded by one and
exhaust the regular locus. The residual set $R=0$ has zero
charge surface and zero regular joint area by dimension. This
proof does not impose regularity on a slice at its critical
energy. It also proves finiteness of $Z_n$.

### 4. Removing the volume cost

For the full sample vector $S$ and the regular probability $\mu_n$
we now have
$$
 S_*\mu_n\le e^{C N} S_*\gamma_n .
$$
In the unitary discrete Fourier basis on the $(4n)^3$ points the
sample covariance is diagonal with eigenvalues $64$ times the
number of retained aliases per residue in three dimensions.
Indeed each coefficient has variance $n^{-3}$ per real coordinate,
and sampling multiplies an alias sum by $(4n)^{3/2}$. Complex
coefficients are circular, so this also diagonalizes the real
covariance after realification. Every residue occurs, and the
alias count is at most $(1+\lfloor K/2\rfloor)^3$. Parseval with
Cauchy-Schwarz on each alias class bounds $|S|^2\le C_K N q$ on
the charge sphere. Comparing Gaussian densities on this support
therefore gives $S_*\mu_n\le e^{C' N}\Gamma$ for the standard
independent product Gaussian $\Gamma$. Its relative entropy
cost is at most $C'N$.

For a patch $A$ pack disjoint translates greedily. Each selection
removes at most $|A-A|\le |A|^2$ possible anchors. At least
$(4n)^3/|A-A|$ disjoint patches fit. Relative entropy against a
product is at least the sum of the marginal entropies on disjoint
blocks. Indeed marginalization decreases it by conditional Jensen
and the difference on the blocks is the nonnegative relative
entropy against the product of their actual marginals. Translation
invariance makes these marginal costs identical. Hence
$$
 D(\mu_{n,A}\Vert\Gamma_A)\le C' |A-A|/64.                         \tag{2}
$$
This holds for a patch translated by a common arbitrary spatial
offset too. The bound passes to local weak limits by lower
semicontinuity, for instance by the supremum over bounded
continuous $f$ of $\int f\,d\mu-\log\int e^f d\Gamma$. To see
this formula use Jensen after tilting for the upper bound,
then truncate the log density and approximate the bounded functions
in both measures by continuous functions. A singular part gives
an infinite supremum by continuous cutoffs on sets of arbitrarily
small reference mass.

For a patch event $A_0$, testing its two outcomes gives
$\mu(A_0)\log(1/\Gamma(A_0))\le D+\log 2$.
For a native square define the good event at scale $0<\delta<1$
by requiring $\delta\le|U_j|\le1/\delta$ and
$|U_i^*U_j|\ge\delta$ for consecutive vertices.
Under the product Gaussian the exceptional probability is
$O(\delta)$. For an inner product first remove $|U_i|<\sqrt\delta$
at cost $O(\delta^3)$. Conditionally the remaining linear form
is a circular Gaussian of scale at least $\sqrt\delta$, giving
cost $O(\delta)$. Gaussian tails and union bounds handle the
other conditions. Consequently the regular probability and
each limiting law give an exceptional probability at most
$$
 C/\log(1/\delta)                                                  \tag{3}
$$
for small $\delta$. This proves the asserted regularity with a
uniform modulus at the original spacing.

### 5. A two-time discrimination test

At each vertex use the plane perpendicular to the sampled ray.
Take the ordered product of unitary polar transports around the
square and read $Y=1-|\operatorname{tr}(W)/2|^2$. This quantity
is independent of the frames and a common phase of the loop.
On good data the plane projections $P_j$ change by at most
$C\delta^{-1}$ times the change in vectors. For an edge the
ambient matrix $P_jP_i+(I-P_j)(I-P_i)$ has smallest singular
value equal to the magnitude of the normalized ray inner product,
at least $\delta^3$. This follows by splitting off the common
plane direction and taking principal angles in the two-dimensional
remainder. Its polar unitary restricts to the desired transport.
For two invertible matrices $A=U_A H_A$, $B=U_B H_B$ the
difference $D=I-U_A^*U_B$ solves
$$
 H_A D+D H_B=U_A^*(A-B)-(A-B)^* U_B.
$$
Integration between the two decaying positive exponentials
bounds $\|D\|$ by $2\|A-B\|/(s_{\min}A+s_{\min}B)$.
Insert the base projection in the ambient trace and telescope
the four unitaries. Between any two good configurations
$|\Delta Y|\le C\delta^{-4}\sum_j|\Delta U_j|$.
Only the endpoint configurations need to be good.

In fixed time units take $h\downarrow0$ and define
$\mathcal A_h=\{|Y(h)-Y(0)|\le h^{3/4}\}$. By stationarity, (3)
and the increment hypothesis, with $\delta=h^{1/32}$,
$$
 \Pr_{\rm field}(\mathcal A_h^c)
 \le C/\log(1/h)+C h^{1/8}.                                       \tag{4}
$$
The estimate holds also in every stationary subsequential limit.
The increment bound passes by truncation and the polar formula
is continuous at regular endpoints. Any completion at exceptional
samples leaves the two-time laws unchanged.

For comparison prescribe a fixed positive conversion of the
field lag to Wilson Euclidean time. On a fixed interval containing
both observations in its middle half, the four Wilson columns
are dominated by a constant times stationary independent heat
paths on unit three-spheres. Indeed condition on their endpoints
and all other columns. The actual positive ground endpoint
functions cancel, and on $[-T,T]$ the incident potential tilts
the four bridges by at most $\exp(16T(g_4+2g_6))$ after
normalization. The middle half of a pinned heat bridge has
density bounded by the squared maximum of $p_{T/2}$ divided
by the positive minimum of $p_{2T}$. This is uniform in volume
and transfers to limiting local joint laws by continuous tests.
Use fixed finite nonnegative spatial energies at finite volume
and $100\tau(3g_4+10g_6)\le1$ for the known thermodynamic row.

For four free links the square product has stationary Haar law.
Conditionally on the initial links its class transition is that
of a single heat kernel of four times the duration. Central
increments commute in convolution and inversion preserves them.
Equivalently a degree $j$ character of the product is an
eigenfunction on each of the four links. In angular variables
$\theta,\phi\in[0,\pi]$ the Haar density is $2\sin^2\theta/\pi$
and the characters are $\sin((j+1)\theta)/\sin\theta$.
Orthogonality and completeness follow from the sine series.
With $a=\cos\theta$, $b'=\cos\phi$ the two-point joint density
against $da\,db'$ is
$$
 \frac4{\pi^2}\sum_{j\ge0}e^{-c h j(j+2)}
 \sin((j+1)\theta)\sin((j+1)\phi),
$$
where $c$ is twice the clock conversion divided by $\tau$.
Its absolute value is at most $C h^{-1/2}$ by Gaussian summation.
Remove $|a|<h^{1/8}$ at cost $O(h^{1/8})$ by the Haar marginal.
On the complement the condition $|a^2-b'^2|\le h^{3/4}$ leaves
total $b'$ length at most $4h^{5/8}$ by factoring the difference.
The domination therefore gives
$$
 \Pr_{\rm Wilson}(\mathcal A_h)\le C h^{1/8}.                     \tag{5}
$$

## Adopted results

For this imposed square and the same two readings, total variation
distance (supremum over events) tends to one uniformly in volume
and in the indicated limits, by (4)-(5). At lags $h_j=e^{-j^2}$
the two errors are summable. Thus on the countable sequence
of samples the two path laws are mutually singular by the first
Borel-Cantelli lemma. Neither assertion needs independence of
the lags. The test uses a pair of readings for each lag. It does
not assert disjoint supports at a fixed nonzero lag.

Run `python -B checks/native_cells.py` for finite checks
of the alias and hidden directions, the radius exponents, a
shift recurrence, native square packing and the short-time powers.
They complement the analytic bounds. No probability sampling or
formal verification is asserted.

## Limits and pending checks

The regular exact level, uniform adjustable root, finite physical
bandwidth and prescribed polar map are hypotheses. The conclusion
does not cover an arbitrary singular prior on the same levels.
Different cutoffs could destroy the constants. Reading loops
on moving cells selected by peaks, establishing typical formation,
and justifying a physical relation between classical and quantum
time are separate problems. Neither gauge dynamics from a cell
hypothesis nor a continuum mass gap follows. External review
remains pending.
