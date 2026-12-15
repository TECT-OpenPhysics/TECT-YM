# The global minimum of the Wilson plaquette band and the stationary spectral edge

## 1. Result and hypotheses

At the fixed positive spacings below, the unique minimizing momentum
is zero modulo $2\pi\mathbb Z^3$. Write $d(p)$ for the Euclidean
distance to that reciprocal lattice, in dimensionless momentum. For
every physical grid and in the thermodynamic limit,
$$
 \boxed{ E_1(p)-E_1(0)\ \ge\ {F\over64a}\,d(p)^2. }
$$
Use the energies on the **same** volume on both sides before taking
the limit. The infinite-volume value $\Delta=E_1(0)$ is also the
bottom of the excitation energies on the full gauge-invariant
stationary row off the vacuum. There is no normalizable eigenvector
at this threshold on that row. The normalized zero-momentum
fluctuation has a sharp line there. A fixed local square has a
different large-time law, derived in Section 6.

Work with the four-dimensional Euclidean SU(2) Wilson transfer on a
cubic spatial torus of side $N$, volume $V=N^3$, stationary two-sided
time with reflection $n\mapsto-n$, lattice spacing $\ell>0$ and
step duration $a>0$. The couplings satisfy
$$
 0<t\le13/10,\qquad 0<s\le2^{-62}.
$$
Use the product Haar probability measure and the gauge-invariant
space even under all three center sheets at $N\ge3$. From $N\ge5$
the spectral conclusions hold on the entire gauge-invariant space.
There is no spin cutoff or gauge fixing. For dynamical link rows
$X,Y$ and spatial plaquette half traces $P_i(y)$ normal to axis $i$,
write
$$
 M=\exp\left({s\over2}\sum_{y,i}P_i(y)\right),\quad
 A(X,Y)={\exp(t\sum_e X_e\cdot Y_e)\over z(t)^{3V}},\quad
 z(t)=\int_{S^3}e^{tq_0}\,dq,\quad K=MAM,\quad L=K/\lambda_0(K).
$$
With the positive Haar-unit Perron vector $h$ use the columns
$$
 \Psi_i(p)= {h\over\sqrt V}
 \sum_y e^{ip\cdot(y+d_i)}
 (P_i(y)-\langle h,P_i(y)h\rangle),\quad
 d_i=\tfrac12\sum_{j\ne i}\hat e_j .
$$
Conjugate the left phase. Energies are $-\log\rho/a$ with $\rho$
an actual rate of $L$. Physical delay is $na$.

The shared inputs are the stationary plaquette limit, Sections 4
and 5, the absolute covariance estimate of the zero-momentum note,
Section 2, the momentum audit, Sections 2 through 7, and the
curvature audit, Sections 1 through 6. We use the following content.

* For $k=I_2(t)/I_1(t)$, $x=k^2$, $b=k^4$ and $a_2=I_3(t)/I_1(t)$,
  the upper rates in each momentum sector are $b r_j(p)$, ordered
  with $r_1\ge r_2\ge r_3$ and $127/128\le r_j\le129/128$.
  All other centered rates are at most $73b/128$. The centered
  $15/16$ contraction remains in force. The upper Gram matrix $W$
  of the three columns has $\|W-I/4\|_2\le 2^{55}s^2$, so $W>(6/25)I$.
  These are physical weights.
* The divided graph matrix $B_N$ has the same three rates after
  division by $b$ on the allowed momenta. Its coordinates need
  not be orthogonal. On real lifts it is real, even in each
  coordinate and covariant under permutations. Shortest lifts
  of center displacements, split symmetrically at ties, interpolate
  the entries. Off-grid spectra have no finite-state interpretation.
* The lifted matrices converge uniformly at fixed couplings by
  stabilization of coefficients and the exponential tail. The
  limiting roots including multiplicities agree with the physical
  ones by approaching with actual grids and taking characteristic
  polynomials. The limiting matrix of physical measures $\nu_p$
  is weakly continuous in consistent lifts. Its upper part is
  $W^{1/2}dE_{B_{\rm phys}(p)} W^{1/2}$ in the Hermitian rate
  coordinates of the momentum audit. Its rates on the cut are $b r_j$.
  The stationary vacuum and local time moments have full-sequence
  limits. Near zero the first energy is simple and analytic with
  Hessian $\kappa I$, $F/(7a)<\kappa<F/(4a)$.

## 2. Joint spectrum of the two stencils

Use the coefficients
$$
 C_2=3\left({x\over4(1-x)}+{3xa_2\over4(1-xa_2)}
                          -{x^2\over1-x^2}\right),\quad
 \alpha=C_2s^2/12,\qquad\beta=s^4/256,\qquad F=12(\alpha+\beta),
$$
$$
 o=\beta{(1+x)^4(1+8x+x^2)\over(1-x^2)^3},\qquad
 v=\beta{1+8x+26x^2+36x^3+26x^4+8x^5+x^6\over(1-x^2)^3}.
$$
Here $o,v$ are the opposite and adjacent **six-distinct-face**
contributions. Repeated faces and all further terms remain in the
error. We use $o\ge v\ge\beta$, $C_2\ge t^2/50$, and $F>0$.
Use a principal lift $-\pi\le p_i\le\pi$ and put
$$
 c_i=\cos(p_i/2),\quad S=\sum_i(1-c_i^2),\quad
 H=4(\alpha+v)\ge F/3,\quad \epsilon=1/16384.
$$
Suppressing the volume index, the curvature audit gives
$B=gI+D+R$, with a scalar $g$ independent of $p$,
$$
 D_{ii}=2\alpha\sum_{j\ne i}\cos p_j+2o\cos p_i,\qquad
 D_{ij}=H c_i c_j\quad(i\ne j),
$$
$$
 \max_i\sum_{j,\delta}|R_{ij,\delta}|
              \max(1,\|\delta\|_\infty^2)\le\epsilon F ,
 \qquad R_{ij}=\sum_\delta R_{ij,\delta}e^{ip\cdot\delta}.
$$
In particular every second partial costs at most $\epsilon F$ in
absolute row sum. No derivative of an eigenvector is taken.

The two stencils need not share eigenvectors. Their sum has
$$
 D=\operatorname{diag}(u_i)+Hcc^T,\qquad
 u_i=4\alpha\left(\sum_l c_l^2-1\right)-2o+
                       4(o-2\alpha-v)c_i^2.
$$
Its entire characteristic polynomial is
$$
 \prod_i(z-u_i)-H\sum_i c_i^2\prod_{j\ne i}(z-u_j).
$$
This follows by multilinearity since two replaced columns are
parallel. To evaluate it even at coincident diagonal values, group
all equal $u_i$. In a group of size $m$ with squared cosine norm
$w$, retain $m$ copies if $w=0$ and $m-1$ if $w>0$. If at least one group is active, solve
$1-H\sum_{w>0}w/(z-u)=0$. This function is increasing between
successive active poles, with one zero in each such interval and
one above the largest pole. With no active group the diagonal is
the full answer. Add multiplicities when a root hits an inactive
value. This rule includes vanishing cosines, flat diagonals and
all accidental coincidences of the reference. In particular at
zero the constant-line rate of $D$ is $4\alpha+2o+2H$, separated
by $3H$ from the doublet. At the opposite corner $D$ is scalar.

Only the reference has this particular rank-one formula. For
the exact graph an eigenvalue lies within $\sqrt3\epsilon F$ of
the reference spectrum shifted by $g$, by the normal resolvent
estimate. A connected cluster of the resulting disks isolated
from the other disks keeps its total multiplicity by continuation
along $gI+D+\theta R$. A separated disk does not label a vector
through a subsequent collision. For the exact energies and
weights always use the physical Hermitian space and whole
projections at degeneracy.

## 3. Control of the exact graph, including reciprocal faces

On changing a lift by $2\pi m$, the three columns transform by
$J_m=\operatorname{diag}_i(-1)^{\sum_{l\ne i}m_l}$. The graph
transforms by conjugation with $J_m$ because every displacement
uses the actual face centers. The same is true of $D,R$.
Inversion and conjugation pair $p,-p$, which give a single fiber
if equal modulo periods. At $Qp=p+2\pi m$ a signed permutation
acts with the axis permutation followed by $J_m$. A reflection
through the origin in just one coordinate leaves each entry
unchanged on unreduced lifts.

For $i\ne j$, $R_{ij}$ is antiperiodic under a reciprocal shift
in direction $i$ or $j$. Evenness forces zero on each of the two
corresponding seams. Integrate its mixed partial from the nearest
seam in each coordinate. Since $\pi-|p_i|\le\pi c_i$,
$$
 |R_{ij}(p)|\le\epsilon F(\pi-|p_i|)(\pi-|p_j|)
                 \le10\epsilon F c_i c_j .
$$
The elementary inequality follows from concavity of sine on
$[0,\pi/2]$. Thus every off-diagonal entry of $B$ is nonnegative
on the principal cube, strictly positive precisely when both
cosines are positive. The proof also applies to the limiting graph.
No positive sign assumption was made on the spatial coefficients
of the remainder.

The active indices with $c_i>0$ give one irreducible block if
there is more than one such index. The other indices are scalars.
Adding a sufficiently large scalar to the diagonal of the active
block gives a positive matrix. Its leading eigenvalue is simple
by Perron theory. In particular the leading energy is simple in
the open zone. At a single seam retain a scalar and the two roots
$$
 (B_{ii}+B_{jj}\ \pm
 \sqrt{(B_{ii}-B_{jj})^2+4 B_{ij} B_{ji}})/2
$$
on the two active indices. Compare the scalar to **both** roots.
With two seams there is one active scalar and an equal pair by
axis interchange. At three seams the matrix is exactly scalar.
Along a body diagonal inside the zone the lower pair is exactly
degenerate by permutations and reflections. None of these rules
orders levels by extrapolating their labels from zero.

### A real crossing away from the minimum

Take $p=(0,\pi,\pi)$ on any even torus in scope, or in the
thermodynamic limit. Let $D_* = B_{11}-B_{22}$ in this paragraph.
Take the first coordinate along the active normal.
The preceding symmetry gives $B_{22}=B_{33}$ and
$$
 |D_* - 4(o-\alpha)|\le2\epsilon F .
$$
At $t=s^2$, the estimate $C_2\le3x/(1-x)\le t^2/4$ gives
$\alpha/\beta\le(256/48)s^2<1/100$, so $D_*>0$.
At $t=1$, $\beta/\alpha\le(600/256)s^2$ and $o\le7\beta$
by the clock sum bound $P_o-1\le6t^2$. Hence $D_*<0$.
The errors fit since $2\epsilon F=24\epsilon(\alpha+\beta)$.
For fixed positive $s$ the graph varies continuously in $t$
on $[s^2,1]$. At finite volume this follows from the analytic
flow and its separated contour, using the continuous free
multipliers. The stabilization estimate of the curvature audit
has a tail independent of $t$, giving continuity also in the
limit. At least one coupling therefore has an exact three-way
coincidence there. The coupling may vary with volume. This is a
crossing as the coupling varies at a fixed seam momentum. No
uniqueness or complete enumeration of crossing loci is asserted.

## 4. Uniform strict comparison on the whole zone

At $p=0$ all row sums are the actual leading divided rate $r_1(0)$
by permutation symmetry and strict positivity off the diagonal.
The diagonal part of the reference loses in row $i$ the amount
$$
 4\alpha\sum_{j\ne i}(1-c_j^2)+4o(1-c_i^2)\ge0.
$$
The off-diagonal loss in that row is $H T_i$ where
$$
 T_i=\sum_{j\ne i}(1-c_i c_j)
 =\tfrac12\left(S+1-c_i^2+\sum_{j\ne i}(c_i-c_j)^2\right)
 \ge S/2 .
$$
For the error, zero first derivatives at the origin and the
second-moment bound give
$$
 \|R(p)-R(0)\|_\infty\le
 \tfrac12\epsilon F\|p\|_1^2
 \le\tfrac32\epsilon F d(p)^2\le15\epsilon F S .
$$
Use $d(p)^2\le\pi^2 S<10 S$ for nonzero $p$ in the principal
cube. Subtract at the same period before estimating the error.
Two independent error bounds could exceed the entire reference
loss for the smallest nonzero momentum.

The Gershgorin upper endpoint of row $i$ is its diagonal plus
the absolute values of its off-diagonal entries. Section 3 shows
this is exactly its row sum, regardless of normality. Hence
$$
 r_1(0)-r_1(p)\ \ge\ (1/6-15\epsilon)F S.
$$
There is an independent safety check that does not even require
the mixed-derivative sign argument. Write the common off-diagonal
error at zero as $e$, $|e|\le\epsilon F$. For $y=c_i c_j\in[0,1]$,
convexity at $y=0,1$ gives
$$
 |Hy+e|\le H+e-(H-2\epsilon F)(1-y).
$$
Add the row change in $R$ only after using this bound. The upper
endpoint then drops by at least
$(F/3-2\epsilon F)T_i-15\epsilon F S$.
Both routes give the common conservative estimate
$$
 r_1(0)-r_1(p)\ge (1/6-16\epsilon)F S
                  ={509\over3072}F S .
$$
The divided rates at actual momenta are positive. Integration of
$1/r$ up to $r_1(0)\le129/128$ gives
$$
 a(E_1(p)-E_1(0))
 =\log {b r_1(0)\over b r_1(p)}
 \ge {128\over129}{509\over3072}F S
 \ge {F\over64} d(p)^2 .
$$
The same lower bound holds for every other branch relative to
$E_1(0)$. The common factor $b$ cancels in the difference only.
The true vacuum divisor entered the graph and all physical
moments. This argument neither takes a Rayleigh quotient of
a nonsymmetric matrix nor selects a continuously labeled upper
vector. On each finite grid the nearest other character therefore
costs at least $F(2\pi/N)^2/(64a)$. The **coefficient** is uniform.
The spacing of distinct momentum energies need not stay positive
as $N$ tends to infinity.

## 5. The full invariant stationary row

Let $\lambda_N=b r_{1,N}(0)$ and $\lambda_*=b r_1(0)$ in the limit.
The eigenvalue at zero is simple, and all other centered modes of
the finite gauge-invariant row at $N\ge5$ have strictly smaller
rates. The $15/16$ bound on the larger centered space is unchanged.
The thermodynamic limit of $\lambda_N$ is $\lambda_*$ by the
momentum audit. The comparison also passes along any grids tending
to any prescribed momentum, including at seams.

To determine the physical stationary edge one needs both an upper
bound for arbitrary invariant tests and sharpness for some tests.
The momentum fluctuation Hilbert spaces alone do not supply both.

### A form inequality on all invariant vectors

Conjugation by multiplication by $h$ from the probability row
$L^2(h^2\,dX)$ to Haar space identifies its stationary one-step
operator $T_N$ with $L$. This conjugation commutes with translations
and gauge transformations by uniqueness of the normalized positive
vacuum. Let $U_i$ be a single spatial translation in direction $i$.
The finite spectral theorem over all characters and Section 4 give
on the centered invariant space
$$
 \lambda_N\|f\|^2-\langle f,T_N f\rangle
 \ \ge\ {509 b F\over 4\cdot3072}
               \sum_i\|(I-U_i)f\|^2 .                         \tag{1}
$$
Indeed $\sum_i|1-e^{ip_i}|^2=4S$. All lower spectrum obeys the
same bound by the fiber ordering. We take $N\ge5$ to cover the
**entire** invariant space.

Let $\pi_0$ denote the limiting stationary row law, $\Omega=1$,
and $T$ its conditional one-step transfer. The stationary path
construction gives a positive self-adjoint contraction commuting
with gauge transformations and translations, and convergence of all
fixed local products, including products across one time step.
Apply (1) to the embeddings of a continuous invariant cylinder
function centered in each volume. The right side uses only finitely
many translates. Pass to the limit with the actual centering.
Continuous invariant cylinders are dense in the invariant
$L^2(\pi_0)$ by approximating with cylinders and averaging over
site gauge transformations. Only the finitely many endpoints of
the supporting links affect this average. Thus (1) holds with
$\lambda_*,T$ for every centered invariant vector. In particular
there is no unobserved invariant sector with a larger transfer rate.

There is also no centered invariant eigenvector at $\lambda_*$.
Equality on the left of (1) would force invariance under all spatial
translations. To see that spatial mixing excludes such a vector,
apply the covariance estimate of the zero-momentum note to two
fixed smooth cylinders with one translated to infinity. Their
gradient sums are finite. The required walk length grows at least
as the sup distance minus a constant depending on the two supports.
The tail is bounded by a constant times a geometric sum with
ratio $(12s+2t)/\sqrt{12}<1$. Pass first to the stationary
infinite-volume law at each displacement. Density, Cauchy-Schwarz
and unitarity extend decay of centered pairings to all row
vectors. A translation-invariant centered vector has constant
self-pairing, so it must vanish.

### Sharpness without a single-momentum atom

Write $f_i=P_i(0)-\pi_0(P_i(0))$ for a fixed local square. Let
$\mu_i$ be its stationary spectral measure for $T$. With normalized
Haar measure $dp/(2\pi)^3$ on the momentum torus,
$$
 \mu_i=\int_{\mathbb T^3}(\nu_p)_{ii}\,{dp\over(2\pi)^3}.       \tag{2}
$$
For each nonnegative integer moment this follows by Fourier
inversion of the absolutely summable spatial covariance series.
For equal normal labels the face-center phases cancel. The measures
are finite with common compact support, so equality of moments
implies (2) by polynomial approximation. In particular the argument
uses every momentum, with the appropriate spatial normalization.

At zero the leading line has weight
$w_i(0)=(W(0)|_{\rm sym})/3>2/25$ for each normal, where the
restriction denotes the scalar on the symmetric line. This follows
from the physical Gram formula and permutation symmetry. The
separated upper line has continuous weight $w_i(p)$ in a
neighborhood of zero. Every interval $(\lambda_*-\eta,\lambda_*]$
with $\eta>0$ receives strictly positive mass from a ball of
positive measure by continuity of the rate and weight. Equation
(1) provides the reverse inclusion. Thus on
$\mathcal H_0=L^2(\pi_0)^{\rm gauge}\ominus\mathbb C\Omega$,
$$
 \boxed{\|T|_{\mathcal H_0}\|=\lambda_*,\quad
 \Delta=-{1\over a}\log\lambda_*=E_1(0)
   =\lim_{N\to\infty}-{1\over a}\log\lambda_N .}
$$
In particular
$$
 {1\over a}\log{128\over129b}\le\Delta\le
 {1\over a}\log{128\over127b}.
$$
These bounds are finite and strictly positive because
$0<k\le13/40$. The logarithm is used on positive transfer
spectrum. Null modes, if any, do not lower the energy. This is
the gap above the vacuum **in this fixed-spacing gauge-invariant
stationary theory**. Its lower excitation edge is in the continuous
spectrum of the ordinary infinite row. There is no claim that
the whole spectrum is absolutely continuous. In the separate
momentum-zero fluctuation completion the line is an eigenvalue.
There is no contradiction with the vanishing weight of a local
insertion at any one momentum in large volume.

## 6. A local observable detects the same edge

A further check follows at fixed positive couplings with infinite
volume taken first. For $\tau=na$,
$$
 \boxed{\displaystyle
 \lim_{n\to\infty}\tau^{3/2}e^{\Delta\tau}
       \langle f_i,T^n f_i\rangle
   ={w_i(0)\over(2\pi\kappa)^{3/2}}>0 .}
$$
Choose a small ball where the leading eigenvalue is simple with
uniform separation from the other two and the lower spectrum.
Inside the ball the other rates are bounded away from $\lambda_*$,
and outside the ball the global comparison gives a fixed positive
energy increment. Both contributions, after the indicated scaling,
vanish by the finite integrated static mass. In the leading term
of (2), put $y=\sqrt{\tau}\,p$. The analytic expansion
$E_1(p)=\Delta+\kappa |p|^2/2+O(F|p|^4/a)$ yields the pointwise
Gaussian limit. The weight is bounded and continuous near zero.
After extension by zero off the rescaled ball the integrand is
bounded by a constant times $\exp(-F |y|^2/(64a))$. Dominated
convergence and the Gaussian integral with the normalized momentum
measure give the stated coefficient. Here $\kappa$ is the Hessian
in dimensionless momentum and $m_{\rm kin}=1/(\ell^2\kappa)$ for
$\hbar=1$. There is no extra factor of $a$ or $\ell^3$ in this
normalization. At fixed finite $N$ the zero-character weight of
a local square instead contains $1/V$. Taking long time there
first does not produce this prefactor.

## 7. Boundaries and reproducibility

At $s=0$ the band is flat and the minimizing momentum is no longer
unique. At $t=0$ there is no positive centered transfer rate.
The present result gives no uniform lower separation between all
pairs of moving bands. No claim is made for other regulator paths,
a microscopic TECT origin, equality of kinetic and rest masses,
a relativistic dispersion, a continuum construction or a continuum
Yang-Mills mass gap.

The companion Python program uses rational cosine triples, including
synthetic weights to test the determinant near repeated poles, zero
coordinates and unequal stencil scales. The checks use no fit to Wilson couplings.
The program also tests reciprocal lifts, actual
finite momentum indices, row defects, crossing margins, false use
of two separate error bounds and Fourier normalization. The six
Lean lemmas check scalar identities and implications. The graph
bound, gauge-invariant density, infinite-volume functional calculus,
mixing, and integration of the threshold contribution are analytic
arguments. This is an internal result with shared inputs. The new
claims require independent mathematical review.
