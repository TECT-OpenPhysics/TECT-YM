# Which Kelvin Wilson square probes see the gap?

Two different readings of one spatial square see the **same**
lowest energy on the small positive coupling rectangle below.
One is the half-trace $X$. The other is $Y=1-X^2$, insensitive
to the center, used in the [path test](fixed-cells.md).
The signed ratio of their lowest-state amplitudes at zero
momentum is $-x/15$ to first order. Their long-time covariance
matrix, including its negative cross entry, has a rank-one
leading term. We obtain the physical coefficient, a finite-size
return formula and the first inverse-time correction.

## Sources and scope

Use the [stationary transfer](kelvin-transfer.md),
[physical projection and gap](kelvin-audit.md),
[band motion](kelvin-motion.md) and
[sharp momentum bound](kelvin-symbol.md). We specify the
input estimates and check their use below. The graph is periodic
Kelvin space with $n\ge2$ conventional periods of length $\ell$
in each direction. Use all gauge invariants, probability Haar,
continuous Euclidean time and the actual vacuum energy $E_0$.
The kinetic operator on each unit quaternion has degree costs
$j(j+2)/(2\tau)$ with $\tau>0$. A spatial face contributes
$g_d(1-X_f)$ with $X_f$ the fundamental half-trace, $d=4,6$.
In units $\hbar=1$ take **fixed** positive parameters
$$
 x=\tau g_4,\qquad y=\tau g_6,\qquad
 z=\max(128x,1024y)\le10^{-11}.
$$
The spectrum is measured in units $1/(2\tau)$ and $s=t/(2\tau)$
is time in these units. All exponential estimates in $n$ below
allow constants depending on this fixed pair. Let $u_n(p)$ be
the lowest excitation energy times $2\tau$, $p$ a conventional
cell angle. Omit the subscript for the stationary infinite row.
Write $d>0$ for the common diagonal entry of $\nabla^2u(0)$.
Let $C_{AB,n}(t)$ be the connected covariance of $A$ at time zero
and $B$ at time $t$ on the same square, $A,B\in\{X,Y\}$.

The search included plaquette correlations, strong coupling,
lattice asymptotics and quasiparticles. [Yarotsky, Theorem 4](https://arxiv.org/pdf/math-ph/0411042#page=5)
gives an analytic one-particle dispersion under different
hypotheses. Its local excitation does not supply our folded
projection or the residue. The [cubic minimum](global-audit.md)
and [joint limit](joint-audit.md) are methodological controls.
They have a different time step, dispersion and three square
labels. We use none of their numerical constants. The Gaussian
saddle and Poisson summation are standard. No priority claim
is made.

## Verification

### 1. Physical projection and its convergence

Center every probe in the actual vacuum. Use $n^{-3/2}$ times
the Fourier sum over the $n^3$ conventional cells for each of six
square labels. Use one fixed representative per label, so phases
are periodic. Put $T=\exp[-2\tau(H-E_0)]$. The following
bounds from the physical projection calculation apply to the
matrix spectral measure of $T$ on the six $X$ probes. They also
apply to its support and spatial tails after adjoining $Y$.

* The entire isolated cluster has six states per momentum
  counting multiplicity. Its spectral variable is in
  $L=[e^{-12.1},e^{-11.9}]$. All higher energies have variable
  in $[0,e^{-17}]$. These intervals follow from the relative
  error $23[100(3x+10y)]^2/4500$ at 12 and the lower endpoint
  17.4 for higher energies. Centering removes the vacuum.
* On the half-traces the orthogonal low Gram $W$ is at least
  $I/10$. Indeed the shortest-loop Dirichlet estimate is
  $(12/8)\sum|a_i|^2$, using the one remaining Haar link on
  each disjoint square. At most $( (21/20)/(5/2) )^2$ of this
  form fraction can lie above the band by the drift residual
  estimate of section 6 of the physical calculation. More
  precisely this is a fraction of the **actual** form. Division
  by the band upper bound $12(1+1/100)$ gives the claimed floor
  for every coefficient vector. This step uses orthogonal
  projection in the interacting vacuum norm.
* For every integer power $k\ge0$ the connected kernel in
  real space is $O(e^{-c|r|_\infty})$, uniformly in $k,n$, using
  shortest cell representatives. At $|r|_\infty\le c'n$ its
  difference from the infinite kernel is $O(e^{-c''n})$,
  also uniformly in $k$. To check this extra quantifier, use
  the section 2 rectangle exit bound of the physical calculation,
  $C(2^{-l}+\exp[-v/(6\tau)])$ for $l$ spatial moves or a
  time exit distance $v$. For covariance enclose just one probe
  in a box of spatial radius a small fraction of the separation.
  For the difference of two volumes enclose both in a common
  embedded box with spatial margin proportional to $n$. Coface
  moves have bounded spatial range. Extend the time faces
  a further $v$ past the earlier and later probes, and let $v$
  increase without bound. The number of observed links remains
  bounded independently of the lag. Compare expectations of
  products and the individual means separately. The bounded
  continuous readings use the same estimate before taking
  continuous time. Thus the result follows without a time
  factor growing with $k$.

Let $W_{AB}$ and $J_{AB}$ be the integrals of $1$ and of the
spectral variable $\lambda$ over $L$ between the probes.
Write $W=W_{XX}$ and $J=J_{XX}$. Here and below the same
definitions with subscript $n$ apply on the grids. For an
explicit cutoff use $v=e^{11.9}\lambda$ and
$$
 P_m(\lambda)=\sum_{j=m}^{4m}\binom{4m}j v^j(1-v)^{4m-j}.
$$
On the upper cluster $1-v\le1/5$, and on the other interval
$v\le1/100$. The union bound for $3m$ misses or $m$ successes
and $\binom{4m}m\le(256/27)^m$ give error at most
$(64/675)^m$. Coefficient absolute sums of $P_m,\lambda P_m$
are at most $(1+2e^{11.9})^{4m}$. The total spectral masses
are uniformly bounded by the summable equal-time correlations.
In real space the same cutoff error bound holds by Cauchy-Schwarz
for the two local probes. Taking $m$ a sufficiently small fixed
fraction of either the separation or $n$ in the two estimates
gives exponential spatial tails and exponential convergence on
the inner box for all the filtered kernels. Small distances are
covered by increasing the constant.

Fourier sum these filtered kernels, averaging shortest lift ties
per coordinate. The interpolants agree on the physical grids.
Splitting the sum at $c'n$ and shrinking a common complex strip
absorbs both the number of sites and the exponential phase growth.
The matrices converge there with error $O(e^{-cn})$ for some
$c>0$, also with each fixed number of derivatives on a narrower
strip. No continuation in time is required.

On the normalized projected $X$ columns the physical low transfer is
$$
 B=W^{-1/2}JW^{-1/2}.
$$
The columns span the cluster by the rank and the lower bound.
For a bounded continuous test $g$ the low spectral matrix between
$A,B'$ is exactly
$$
 W_{AX}W^{-1/2}g(B)W^{-1/2}W_{XB'} .                              \tag{1}
$$
The finite identity passes to the limit by continuous approximation
on the separated supports and convergence of all integer moments.
The matrix logarithm gives the six physical energies. Near zero
the lowest one is simple, so its orthogonal projection $P_1$
and $u$ are analytic on a fixed neighborhood. Indeed $W$ is
uniformly invertible and the top eigenvalue of $B$ separated
there by the sharp momentum study and continuity. The same
contours work on a smaller complex neighborhood for large $n$.
This proves exponential convergence of the eigenvalue, projection
and their derivatives there. In particular
$|u_n(0)-u(0)|\le C e^{-cn}$. No other internal crossing requires
a rank-one projection. Interpolants have spectral meaning only
on physical grids.

### 2. The center-insensitive reading

Use the nonorthogonal coordinates of the sharp momentum study
only to compute a **map between probes**. Denote by $P$ the free
square projection, by $\Pi$ the interacting Riesz projection in
the ground-conjugated generator modulo constants, and by $F_i=2X_i$
the full square trace. The spin-one character $G_i=F_i^2-1$ has
cost 32, while $F_i$ costs 12. Thus $Y_i=(3-G_i)/4$. In the
physical low span the projected $Y$ columns are the projected
$X$ columns times
$$
 M=-\tfrac12(P\Pi P)^{-1}P\Pi G,                                 \tag{2}
$$
where the right side is expressed in the $F$ basis and $G$ denotes
the input list. This follows by applying $P$ to the projected
vectors. Its restriction to the range of $\Pi$ is invertible.
The quotient by constants represents physical centering since
the exact positive ground conjugation sends constants to the
vacuum. For clarity, the contour action on smooth inputs agrees
with the physical projection modulo constants. At a finite
volume the physical resolvent solves the conjugated elliptic
equation, its smooth solution lies in the kinetic Fourier domain
by Sobolev estimates, and uniqueness there follows from the
Neumann bound. Hence (2) remains an equality after returning to
the physical inner product.

On $|x|\le1/128,|y|\le1/1024$ the earlier anchored fixed point
has radius $3/10$. The circle $|\lambda-12|=3$ has perturbation
ratio at most $2/5$, so $\|\Pi-P\|\le2/3$ and the inverse in
(2) costs at most 3 in the Fourier trace norm. Each $F$ block
has norm 16 and each $G$ block has norm at most $3^4=81$ by
Schur orthogonality. The absolute column sums at degree $(i,j)$
in (2) are at most $6\cdot128^i1024^j$ by Cauchy, using $PG=0$.
Transitivity gives the same row bound.

Every entry has a factor $x$. In the absence of square insertions
the even input $G$ and odd output $F$ would leave a single marked
axial bond. The parity proof in the sharp momentum study excludes
this at every order. In brief each axial plaquette on a center
coset has even circulation by coning it to the other coset. A
nontrivial period marks at least $n^2$ bonds, and a potential
difference cannot mark just one bond on a periodic line. This
also treats the parallel bonds at period two.

To first order in $x$, the vacuum logarithm is
$x\sum F_i/12$ on the square axis. The disjoint links exclude
other squares in the first derivative of (2). The projection
of the gradient product $\Gamma(F_i,G_i)$ onto $F_i$ is
$(12+32-12)/2=16$ times $F_i$ since $F_iG_i$ contains $F_i$
once. Inserting the drift $-2\Gamma(F_i,\cdot)/12$ into the
resolvent gives $(-2\cdot16/12)/(12-32)=2/15$ before the
factor $-1/2$. Independently, in the physical character chain
the derivative of the ground state contributes $1/12$ and that
of the excited state contributes $1/(32-12)$. These add to
$2/15$. Dropping either term changes the answer.

In every momentum, including seams,
$$
 \|M(p)/x+I/15\|_2\le6\cdot128((1-z)^{-2}-1)<10^{-7}.             \tag{3}
$$
Indeed the bound sums $i\ge1,j\ge0,i+j\ge2$ and uses both
absolute sum bounds. Thus every projected combination of size
probes has norm at least $x/(16\sqrt{10})$ times its coefficient
norm. These estimates pass to the limit by $M=W^{-1}W_{XY}$.
The sign is for $Y=1-X^2$.

### 3. From the whole cluster to one square

Define $w_{AB}(p)$ near zero by taking one sixth of the trace
in (1) with $g(B)=P_1$. Use $w_{AB,n}$ for finite grids.
The average over six labels gives exactly the same **integrated**
return as each individual label, by lattice transitivity.
This equality need not hold pointwise in $p$. Inversion and
cubic permutations make the trace even in each coordinate and
symmetric. This follows by conjugation with translation phases
and permutations on both probe lists. For the interpolants one
can symmetrize these scalar functions over the point group near
zero after projection. This keeps the grid values and all
convergence estimates. The same applies to $u_n$.

At zero the lowest vector is invariant under permutations and
body centering. Indeed the shifted symbol of the sharp momentum
study has a strictly positive unique top vector there and commutes
with these transitive permutations. All coordinate changes and
the physical Gram normalization intertwine them. Thus $P_1(0)$
is the projection onto the constant six-vector in normalized
probe coordinates. Write $w=w_{XX}(0)$ and let $m$ be the row
sum of $M(0)$. Then
$$
 (w_{AB}(0))=w\begin{pmatrix}1&m\\m&m^2\end{pmatrix},
 \quad w=\frac{\mathbf1^*W(0)\mathbf1}{36}\ge\frac1{60},
 \quad -x/14<m<-x/16 .                                            \tag{4}
$$
In particular $w_{YY}(0)\ge x^2/15360$. The same holds at every
finite period. This normalization includes the six labels once,
with no extra factor in the reciprocal cell volume. A variance
bound alone could have missed the lowest state.

### 4. Simultaneous time and volume

Fix any one entry of the covariance matrix. Write its limiting
weight as $w_0+w_2|p|^2+O(|p|^4)$ and write
$$
 u(p)=u(0)+d|p|^2/2+U_4(p)+O(|p|^6),\qquad
 U_4(p)=a\sum p_i^4+b\sum_{i<j}p_i^2p_j^2.
$$
These are physical Taylor coefficients from (1). In particular
$d=2\kappa x^2y^2(3+\delta)$, $|\delta|\le1/1000$,
$\kappa=29/5728320$ by the sharp momentum result. For
$\rho=s/n^2$ set $v_k=2\pi\sqrt\rho\, k$,
$$
 \Theta(\rho)=\sum_{k\in\mathbb Z^3} e^{-d|v_k|^2/2},
 \qquad
 D(\rho)=\sum_k e^{-d|v_k|^2/2}
                  (w_2|v_k|^2-w_0 U_4(v_k)).
$$
Then, uniformly for large $n$ and $s\ge1$ without a restriction
on their ratio,
$$
 n^3 e^{s u_n(0)} C_{AB,n}(t)
 =w_0\Theta(\rho)+D(\rho)/s+
   O\big(\Theta(\rho)(s^{-2}+e^{-cn})\big).                       \tag{5}
$$
If using finite derivatives and finite weights in all coefficients,
including the Gaussian curvature, the exponential error can be
dropped. Here the reflected interpolants specified above fix the
meaning of these derivatives.

To see this, use the inverse discrete Fourier transform at the
origin with factor $n^{-3}$. Outside a fixed small ball the sharp
bound gives an energy excess uniformly bounded below. Inside,
the other five levels are separated and the higher spectrum has
a larger gap everywhere. Their total after gap extraction and
before multiplication by $n^3$ is $O(e^{-\eta s})$ by bounded
total masses. Exponentially accurate convergence in a neighborhood
of zero and evenness give a centered energy error
$O(e^{-cn}|p|^2)$, since the exact finite gap has been removed.
In the small ball put $v=\sqrt s\,p$. Taylor expansion of weight
and exponent through $1/s$ has absolute error at most
$$
 C(1+|v|^{10})e^{-c'|v|^2}(s^{-2}+e^{-cn}).
$$
For this estimate shrink the ball so that higher terms in the
energy are absorbed by a fraction of the quadratic, then use
the linear Taylor remainder for the exponential. The same
argument applies for the finite coefficients with uniform bounds
and curvature bounded away from zero. Extending the small-ball
Gaussian sum to all integers costs an exponentially small relative
error. Indeed the sum of any fixed polynomial times such a
Gaussian is at most $C(1+\rho^{-3/2})$ by product comparison
with one-dimensional integrals, and $\Theta$ is comparable to
that quantity by counting a central cube and the origin.
This also absorbs $n^3e^{-\eta s}$ at order $s^{-2}\Theta$.
No replacement of a finite gap times an arbitrarily long time
has been made.

Poisson summation of the Gaussian gives
$$
 \Theta(\rho)=(2\pi d\rho)^{-3/2}
 \sum_{j\in\mathbb Z^3} e^{-|j|^2/(2d\rho)}.
$$
Thus $\rho\to0$ restores the infinite spatial leading law in
the joint limit, a positive finite ratio retains all images,
and $\rho\to\infty$ leaves just the zero mode in finite-gap units.
The $1/s$ correction uses the full sum in (5). Even for
$\rho\to0$ the nonzero images need not be $o(1/s)$.
The infinite gap can replace the finite gap in the leading
exponential when $s|u_n(0)-u(0)|\to0$, in particular at
subexponential times. To preserve the displayed remainder at
order $s^{-2}$ it suffices that the product is $O(s^{-2})$.
Exponential convergence of gaps alone does not ensure this at
arbitrary times. For example a hypothetical shift $2^{-n}$
would give a factor $e^{-1}$ at $s=2^n$.

### 5. Infinite volume, spectral threshold and the order of limits

The limiting local spectral measure is the normalized angle
integral of the label-averaged spectral matrices. This follows
first for powers by covariance summability, then for continuous
tests by compact spectral support in the transfer variable.
For physical time $t$ the same argument uses $\lambda^s$.
Gaussian integration with variance $1/d$ gives
$$
 C_{AB}(t)=\frac{e^{-s u(0)}}{(2\pi d s)^{3/2}}
 \left[w_0+\frac1s\left(\frac{3w_2}{d}
     -\frac{(9a+3b)w_0}{d^2}\right)+O(s^{-2})\right].              \tag{6}
$$
Consequently the coefficient of $t^{-3/2}e^{-\Delta t}$ is
$w_0(\tau/(\pi d))^{3/2}$, $\Delta=u(0)/(2\tau)$. The signed
matrix in (4) fixes every leading entry. In dimensionless energy
within $h>0$ of the threshold the integrated weight is
$$
 \frac{w_0}{6\pi^2}(2h/d)^{3/2}+O(h^{5/2}).
$$
Indeed the radial derivative is $d|p|+O(|p|^3)$, giving a radial
endpoint $\sqrt{2h/d}(1+O(h))$. Both positive diagonal probes
see the same edge. At fixed volume and long time the amplitude
in finite-gap units is instead $w_{AB,n}(0)/n^3$. Thus the
unscaled rate converges, while a power-normalized infinite-volume
amplitude cannot be obtained by first sending time to infinity
at fixed volume.

There is also no normalizable eigenvector at this gap in the
centered infinite physical row. At finite volume the whole
centered Hamiltonian satisfies the lower bound $u_n(0)+c L_{\rm tr}$
in dimensionless units, where $L_{\rm tr}$ has translation symbol
$\sum_i(2-2\cos p_i)$. This follows on the low band by the sharp
bound and on the remaining spectrum by isolation and
$L_{\rm tr}\le12$. The operators commute. Thus
$T\le e^{-u_n(0)}\exp(-cL_{\rm tr})$ there. Pass this bounded
inequality on centered local functions using a uniform polynomial
approximation in the translations and convergence of joint local
expectations, then density. Equality at the threshold would
force all three conventional translations to fix that vector.
Spatial clustering by the same exit argument for local tests
and approximation in norm exclude such a nonzero centered vector.
This distinguishes the infinite local threshold from the
zero-momentum fluctuation sector.

## Adopted results

The actual half-trace and the center-insensitive square have a
common stationary rate at every fixed positive pair above.
Their signed amplitude ratio, physical lower weights and limits
are (3)-(6). Run `python -B checks/kelvin_return.py`.
The checker compares the character and drift calculations,
bounds the analytic tail and the polynomial filter, and checks
Gaussian factors, seams and a hypothetical shift. The Poisson
sum comparison is numerical. The general convergence statements
are analytic.

## Limits and pending checks

At $x=0$ the size probe has zero projection onto the first band
by the same parity rule. At $y=0$ the dispersion in this regime
is flat. The time estimates are for fixed positive couplings and
fixed spatial spacing. No coupling-uniform large-time crossover,
spatial continuum limit, microscopic gauge derivation, external
review or formal proof of these arguments is claimed.
