# One finite-size law for local Wilson plaquette decay

## 1. What is connected

Take the four-dimensional Euclidean SU(2) Wilson theory on a periodic
cubic spatial lattice of side $N$ and volume $V=N^3$, with two-sided
stationary time. Fix the positive temporal and spatial spacings
$a,\ell$ and the temporal and spatial couplings
$$
 0<t\le13/10,\qquad 0<s\le2^{-62}.
$$
Use all spins, Haar probability, and the full gauge-invariant row for
$N\ge5$. Use the temporal convolution $A$ with one-link density
$\exp(t X\cdot Y)/z(t)$ on unit quaternions, $z(t)$ its Haar
normalizer. For spatial plaquette half traces $P_i(y)$ normal to axis
$i$ put
$$
 M=\exp((s/2)\sum_{i,y}P_i(y)),\quad K=MAM,\quad L=K/\lambda_0(K).
$$
Let $h_N$ be the positive Haar-unit Perron vector, $\pi_N=h_N^2\,dX$,
$f_{i,N}=P_i(0)-\pi_N(P_i(0))$. We study the **single-site** connected
correlation
$$
 C_{i,N}(n)=\langle h_N f_{i,N}, L^n h_N f_{i,N}\rangle,\quad
 \tau=na,\qquad n\in\mathbb N.
$$
Center separately in each volume. An error in the vacuum subtraction
could swamp the decaying signal.

Let $\Delta_N$ be the actual first invariant excitation energy,
$\Delta$ the sharp infinite stationary invariant threshold, and
$\kappa I$ the Hessian of the limiting first energy in dimensionless
momentum $p$ at zero. Write $w=w_i(0)>2/25$ for the single-normal
weight of the limiting zero-character top line in the normalized
Fourier fluctuation. Use
$$
 D=a\kappa>0,\qquad u={Dn\over N^2}={\kappa\tau\over N^2},
 \qquad \Theta(u)=\sum_{j\in\mathbb Z^3}e^{-2\pi^2u|j|^2}.
$$

**Joint law.** There are positive constants $c,C$ depending only
on the fixed parameters, for which, for all sufficiently large $N,n$
without a restriction on their ratio,
$$
 \boxed{\displaystyle
 C_{i,N}(n)={w\over N^3}\,e^{-\Delta_N\tau}\Theta(u)
 (1+\varepsilon_{N,n}),\qquad
 |\varepsilon_{N,n}|\le C(n^{-1}+e^{-cN}).}                 \tag{1}
$$
There is also a first correction in Section 5. The exact shift obeys,
for $N\ge15$,
$$
 \boxed{\displaystyle
 |\tau(\Delta_N-\Delta)|\le n\,d_N,\qquad
 d_N={128\over127}{2A_0 q^m\over 1-q},\quad
 A_0={28\over251},\quad q=2^{17}s\le2^{-45},\quad
 m=\lfloor(N-1)/2\rfloor.}                                \tag{2}
$$
Hence if $n/N^2\to r\in(0,\infty)$,
$$
 \boxed{\displaystyle N^3e^{\Delta na}C_{i,N}(n)
 \longrightarrow w\Theta(Dr).}                              \tag{3}
$$
On compact positive intervals for $n/N^2$ the error against the
profile evaluated at the **actual** argument is $O(N^{-2})$.
Replacing $n/N^2$ by its limit introduces the separate parameter
error. For $n=\lfloor rN^2\rfloor$ that error is also $O(N^{-2})$.
The two ends of the same profile recover the infinite-volume
power law and finite-volume single line with their respective
normalizations. In particular order-one crossover is governed by
$Dn/N^2$, which matters when $D$ is very small.

## 2. Inherited estimates and the accumulated gap

This is an internal extension using the stationary plaquette limit
(Sections 4 and 5), momentum audit (Section 5), curvature audit
(Sections 1, 2, 5 and 6), and global audit (Sections 1 through 5).
Here is the precise input.

* For $b=[I_2(t)/I_1(t)]^4$, the three upper centered rates in
  each character are $b r_{j,N}(p)$ with
  $127/128\le r_{j,N}\le129/128$. All other centered rates are
  in $[0,73b/128]$. They are rates of $L$, with the full Perron
  divisor. Retain the centered $15/16$ contraction. The real graph
  $B_N(p)$ gives the divided three roots on physical grids. It is
  not assumed Hermitian. At zero it is permutation invariant and
  the leading vector is the constant line, separated by at least
  $3F/4$ in divided units. Here $F=12(\alpha+\beta)>0$ is the
  global audit's scale, with $\alpha=C_2s^2/12$ and
  $\beta=s^4/256$. Explicitly with $x=\sqrt b$ and $j=I_3(t)/I_1(t)$,
  $C_2=3[x/(4(1-x))+3xj/(4(1-xj))-x^2/(1-x^2)]$.
* In the principal cube the first energy
  $E_N(p)=-a^{-1}\log(b r_{1,N}(p))$ satisfies
  $a(E_N(p)-\Delta_N)\ge F|p|^2/46$, $\Delta_N=E_N(0)$.
  The limiting analog holds, $\Delta=E(0)$ is the actual invariant
  gap and $F/7<D<F/4$. On $|p|\le1/8$ one has
  $\|B_N(p)-B_N(0)\|_2\le F|p|^2$, including the limiting version.
  The physical leading weight and energy are real analytic in a
  neighborhood of zero in the limit. The weight comes from the
  Hermitian compression with the physical Gram matrix. Analyticity
  follows there from exponential Fourier tails for the upper
  zeroth and first moments, invertibility of the Gram matrix and
  a local simple contour. In particular both functions are even
  by inversion. No individual line is needed near a seam collision.
* On the common lifts the constant graph coefficient is $I$.
  At degree $j\ge1$ the absolute row sum of spatial coefficients
  is bounded by $A_0(2^{17})^j$. The coefficients agree between
  volumes whenever both periods exceed $2(j+1)$. This is the
  connected support statement for the **normalized** graph, including
  the scalar part. Splitting a shortest-lift tie does not increase
  the absolute sum. Stationary conditional boundary and covariance
  bounds used below are independent inputs.

For $j<m$ one has $2(j+1)\le2m<N$. Comparing with any larger period
and summing both remaining tails in the unweighted norm gives
$$
 \|B_N(p)-B(p)\|_\infty\le \eta_N={2A_0q^m\over1-q}.
$$
At zero the row sum equals the leading root exactly, so the divided
rates differ by at most $\eta_N$, with no eigenvector condition
number. Since $b$ cancels in the difference of logarithms and the
derivative of $\log$ is at most $128/127$ on the divided interval,
(2) follows. In particular
$$
 \left|e^{\Delta\tau}e^{-\Delta_N\tau}-1\right|\le e^{n d_N}-1 .
                                                               \tag{4}
$$
This is a bound on the accumulated bias. Mere convergence of gaps
would not suffice. A bias $a(\Delta_N-\Delta)=N^{-2}$ would leave
a factor $e^{-r}$ in (3).

For later use choose a sufficiently small fixed ball
$|p|\le p_0\le1/8$ about zero. The other two roots there are at
least $F/2$ below the leading one in divided units, by the normal
resolvent at zero, the perturbation bound and continuity of ranks.
The lower spectrum is separated as well. Uniformly on this ball,
on allowed grids,
$$
 |\lambda_N(p)-\lambda(p)|\le C\eta_N,\qquad
 \lambda_N(p)=e^{-aE_N(p)},\quad \lambda(p)=e^{-aE(p)}.        \tag{5}
$$
For detail, use a circle of radius $F/3$ about the limiting divided
leading root at zero. Both graph matrices are within $F/8$ of the
normal limiting matrix at momentum zero for large $N$, by the above bounds
and $\|B_N-B\|_2\le\sqrt3\eta_N$. On this circle both resolvents
have norm at most $1/(F/3-F/8)$. The contour integral of $z$ times
their resolvent difference, followed by trace, bounds the difference
of the enclosed simple roots by $C\eta_N$. This argument avoids an
unjustified Lipschitz estimate on general nonnormal spectra.

Write $e_N(p)=a(E_N(p)-\Delta_N)$ and $e(p)=a(E(p)-\Delta)$.
A useful stronger estimate is
$$
 |e_N(p)-e(p)|\le C e^{-cN}|p|^2.                            \tag{6}
$$
Indeed degree $j$ propagates by at most $j+1$ in sup norm.
On $\|\operatorname{Im}p\|_1\le\log 2$ the same tail estimate costs
at most $4A_0(2q)^m/(1-2q)$ since each phase costs at most $2^{j+1}$.
Shrink the ball and take a fixed complex polydisk around it, inside
the strip, on which the limiting graph stays within $F/16$ of its
zero value. The converging graphs stay within $F/8$ for large $N$.
The same contour gives exponentially accurate analytic simple roots.
Shrink again so a single analytic logarithm applies to the divided
roots near their positive zero value. Cauchy's inequalities give the
same exponential estimate for their second derivatives on a smaller
ball. Subtracting at zero removes the constant and evenness removes
the linear term. This proves (6) on that ball, still called $p_0$.
No off-grid finite eigenstate is used.

## 3. Exponential comparison of actual physical weights

Let $M_{N,h}(p)$ be the diagonal $h$-th spectral moment for the
Fourier column
$$
 {h_N\over\sqrt V}\sum_x e^{ip\cdot(x+d_i)}
 (P_i(x)-\pi_N(P_i(x))),\qquad d_i=\tfrac12\sum_{j\ne i}\hat e_j.
$$
The integer $h\ge0$ here denotes a test time. Distinct characters
are orthogonal. Each local diagonal moment is the average of the
fiber moments with factor $1/V$, since the inverse center phases
cancel. Use one half-open cube, including each self-opposite
character once. The limit moment is $M_h(p)$. At fixed positive
couplings we claim
$$
 \sup_{p\ \mathrm{on\ grid},\,h\ge0}|M_{N,h}(p)-M_h(p)|
 \le C e^{-c_0N}.                                            \tag{7}
$$

Both moments are Fourier sums of centered covariances across time
$h$. Put $L_0=\lfloor N/8\rfloor$ and $\sigma=(12s+2t)/\sqrt{12}<1$.
The absolute tails at spatial sup distance at least $L_0$ are each
bounded by $8\sigma^{h+(L_0-2)_+}/(\sqrt{12}(1-\sigma))$ by the
momentum audit. Use shortest representatives on the finite grid.
For each closer displacement take the interior set of links with
spatial base coordinates in $[-2L_0,2L_0]^3$ and temporal rows
$[-2L_0,h+2L_0]$. The interaction collar embeds without spatial
identification for all sufficiently large $N$. There is no temporal
period. The two plaquettes are at least $L_0-2$ interaction steps
from the exterior, since a step changes each base coordinate by
at most one. Their product has summed gradient sup norms at most
eight and each single half trace at most four, also at coincident
links by the product rule. The conditional boundary estimate
$\pi\sigma^{L_0-2}\sum L_i/(1-\sigma)$ applies equally to both
systems with the same interior specification. It controls the
difference of expectations of the product and of each single
factor for any two exterior laws. Subtract the respective means.
Summing at most $(2L_0+1)^3$ terms proves (7) after decreasing
$c_0>0$. The support size of the test and boundary estimate do
not grow with $h$. The zeroth moments are uniformly bounded by
the absolute covariance bound.

Let $w_N(p)$ and $w_i(p)$ be the respective physical top weights
on the small ball. All other rates there are at most $\theta<1$
times the corresponding top rate, uniformly, by the local separation.
Positivity of the physical measure gives
$$
 |M_{N,h}(p)/\lambda_N(p)^h-w_N(p)|\le C\theta^h
$$
and the analogous limiting bound. With $\lambda_- =127b/128>0$
the difference of the normalized moments is at most
$$
 C e^{-c_0N}\lambda_-^{-h}
 + C h\eta_N\lambda_-^{-h-1}.
$$
Here we used (5) and the derivative bound on the inverse power.
Choose $h=\lfloor\gamma N\rfloor$ with $\gamma>0$ so small that
$\gamma\log(1/\lambda_-)$ is less than half both exponential
decay constants in (7) and $\eta_N$. Absorb the polynomial losses
into a smaller positive exponent. This proves
$$
 \sup_{|p|\le p_0\ \mathrm{on\ grid}}
 |w_N(p)-w_i(p)|\le C e^{-cN}.                               \tag{8}
$$
The auxiliary time $h$ extracts a weight. It does not replace the
physical observation time $n$. Direct division of (7) at $h=n$
could be useless at diffusive times. The argument uses a power
filter on physical moments, without a choice of graph eigenvector
norm.

## 4. Uniform summation over momenta

Put $p_j=2\pi j/N$, $j$ an integer triple in the half-open cube
$-N/2\le j_l<N/2$. The exact finite spectral decomposition gives
$$
 N^3 e^{\Delta_N\tau} C_{i,N}(n)=
 \sum_{|p_j|\le p_0} w_N(p_j)e^{-n e_N(p_j)}
       +O(N^3 e^{-\xi n}),                                  \tag{9}
$$
where $\xi>0$ depends on fixed couplings and $p_0$. On the small
ball this uses the ratio bound for the rest, and outside the ball
it uses the global energy bound for the entire character. The
total static mass per character is bounded. Thus degeneracies
or crossings outside this ball cause no missing terms.

For comparison put $z_j=\sqrt n\,p_j$ and extend the reference sum
over **all** $j\in\mathbb Z^3$. For any fixed $v>0$ and nonnegative
integer $k$ one has
$$
 \sum_j (1+|z_j|^k)e^{-v|z_j|^2}
 \le C_{k,v,D}\Theta(u),\qquad
 \Theta(u)\asymp_D 1+N^3n^{-3/2}.                          \tag{10}
$$
Indeed absorb the polynomial into half the Gaussian, then factor
into three one-dimensional sums. With mesh $h'=2\pi\sqrt n/N$,
comparison of the decreasing Gaussian with its integral bounds
each sum above by $1+C/h'$ and below by both one and $c/h'$.
The part with $|p_j|>p_0$ gains a further $e^{-c'n}$ by keeping
a fraction of the exponent. This includes every added image outside
the principal cube. In (9) the many omitted states also cost at
most $C n^{3/2}e^{-\xi n}\Theta(u)$. An estimate by $N^3$ without
this last comparison would fail for slowly growing times.

On the ball use (6) and (8). The difference of the two decaying
exponentials is bounded by $n|e_N-e|$ times the larger exponential,
and both have $e_N,e\ge F|p|^2/46$. Thus replacing $w_N,e_N$ by
$w_i,e$ costs at most $C e^{-cN}\Theta(u)$ in (9). This eliminates
any $n e^{-cN}$ loss in the **relative** dispersion for arbitrary
long times. In contrast, changing the common gap in front of the
sum still uses (4).

## 5. First correction and error

Define homogeneous polynomials of the limiting analytic functions
by Taylor expansion at zero,
$$
 w_i(p)=w+W_2(p)+O(|p|^4),\qquad
 e(p)=D|p|^2/2+Q_4(p)+O(|p|^6).
$$
Here $W_2$ is half the weight Hessian on the argument and $Q_4$
is the fourth differential of the step energy divided by $24$.
They can be anisotropic. No identification of $Q_4$ with one
cube contribution or evaluation of all those derivatives is assumed.
Define
$$
 z_j(u)=2\pi\sqrt{u/D}\,j,\qquad
 H_i(u)=\sum_{j\in\mathbb Z^3} e^{-2\pi^2u|j|^2}
       [W_2(z_j(u))-w Q_4(z_j(u))].
$$
Then the sharpened version of (1) is
$$
 \boxed{\displaystyle
 N^3 e^{\Delta_N\tau} C_{i,N}(n)=
 w\Theta(u)+{H_i(u)\over n}
     +O\big(\Theta(u)(n^{-2}+e^{-cN})\big).}                 \tag{11}
$$
For a point on the ball let $A=D|z|^2/2$ and $B=n e(p)$,
$z=\sqrt n\,p$. Both $A$ and $B$ are at least $c_1|z|^2$.
Taylor expansion along their segment gives
$$
 \left| e^{-B}-e^{-A}+(B-A)e^{-A}\right|
 \le (B-A)^2 e^{-c_1|z|^2}/2.
$$
Now $|B-A|\le C|z|^4/n$ and
$|B-A-Q_4(z)/n|\le C|z|^6/n^2$.
Also $|w_i(p)-w-W_2(z)/n|\le C |z|^4/n^2$.
Multiplying and using boundedness of the weight leaves an error
at most $C(|z|^4+|z|^6+|z|^8)e^{-c_1|z|^2}/n^2$ per point.
Equation (10) and its tail version prove (11). In particular
$|H_i(u)|\le C\Theta(u)$, so $w>0$ gives (1).
This first correction is an analytic formula in limiting
derivatives, not a numerical determination of their values.

With the infinite gap the right side of (11) must be multiplied
by $e^{-\tau(\Delta_N-\Delta)}$. If $n d_N\le1$, this changes the
error inside the big O by at most an additional $C\Theta(u)n d_N$.
This is exponentially small on each fixed diffusive interval.
Together with continuity (even local analyticity) of the convergent
Gaussian sums for $u>0$, this proves (3) and its stated error.

## 6. Both ends of the same law

Periodize the one-dimensional Gaussian $e^{-2\pi^2u x^2}$ with
period one. Completing the square in its Fourier transform, or
solving the transformed first-order Gaussian derivative equation,
gives coefficients $(2\pi u)^{-1/2}e^{-j^2/(2u)}$. The sums and
the Fourier series converge absolutely. Evaluate at zero and
take the third power to get
$$
 \Theta(u)=(2\pi u)^{-3/2}
       \sum_{l\in\mathbb Z^3} e^{-|l|^2/(2u)}.                \tag{12}
$$
This checks the $2\pi$ and character counting independently.
At $u\downarrow0$ the dual sum is
$1+6e^{-1/(2u)}+O(e^{-1/u})$. At $u\to\infty$ the direct sum is
$1+6e^{-2\pi^2u}+O(e^{-4\pi^2u})$. In either expansion the six
nearest nonzero integer vectors give the first shell. Bound the
remaining terms after extracting the squared-length-two factor
by the convergent Gaussian sum at a fixed endpoint.

* **Infinite-volume side.** If $N,n\to\infty$ and $u\to0$, then
  $n=o(N^2)$, hence $n d_N\to0$. Equations (1), (4), (12) give
  $$
   C_{i,N}(n)=
   {w e^{-\Delta\tau}\over(2\pi\kappa\tau)^{3/2}}
   \left[1+O\left(n^{-1}+e^{-cN}+n d_N+e^{-1/(2u)}\right)\right].
  $$
  The same leading constant holds if infinite volume is taken
  first by the stationary limit and then (1) for large $n$.
  In (11), $H_i(u)/\Theta(u)$ tends as $u\downarrow0$ to the
  expectation of $W_2(Z)-w Q_4(Z)$ for a normal vector with
  covariance $D^{-1}I$ by Gaussian Riemann sums. Thus a derivative
  formula for the first correction also survives in the iterated
  infinite-volume limit.
* **Finite-volume side.** At each fixed $N\ge5$, the invariant
  first line is separated from every other rate at that $N$,
  by the finite grid, strict minimum and simple zero line.
  Consequently
  $$
     \lim_{n\to\infty} N^3 e^{\Delta_N na} C_{i,N}(n)=w_N(0).
  $$
  More precisely, the nonzero characters cost in this scaled
  expression at most $C[\Theta(2Fu/(46D))-1]$ by the global
  estimate, since $n F |p_j|^2/46=2\pi^2[2Fu/(46D)]|j|^2$.
  At zero the other lines cost at most $C\theta^n$.
  Hence the same normalized expression tends to $w$ whenever
  $N,n\to\infty$ and $u\to\infty$, by (8). The single-site factor
  is $1/N^3$. Normalizing by $\Delta$ also works if $n d_N\to0$,
  including all polynomial time sequences in this regime.
  Without that condition or another estimate on the true shift,
  (4) need not be small. At fixed $N$ a nonzero gap shift would
  cause an exponential discrepancy in the long-time limit.

Equivalently, throughout the crossover with negligible gap bias the
ratio to the infinite-volume leading law is asymptotic to
$(2\pi u)^{3/2}\Theta(u)$. The two iterated **amplitudes** with the
same power of time are not interchangeable. The crossover retains
the dependence on the order of limits. In physical momentum $p/\ell$
the curvature is $\ell^2\kappa$ and the box length is $N\ell$,
so the scaling parameter is unchanged. No extra factor of $a$,
$\ell^3$, the number of normals, or two for opposite characters occurs.

## 7. Scope and checks

This adds a finite-size asymptotic at fixed positive couplings to the
existing global and stationary results. It does not establish constants
uniform as either coupling vanishes. At $s=0$ the quadratic scale
vanishes, and at $t=0$ the centered positive rate disappears.
There is no isolated infinite-row threshold vector, microscopic TECT
derivation, equality of kinetic and rest masses, continuum construction
or continuum Yang-Mills claim.

The standalone program checks conservative shift tails, character
representatives, collar geometry, a synthetic weight extraction and
Gaussian normalization. Floating Gaussian sums and synthetic bands
are diagnostics only. The six Lean statements concern scalar logarithms,
time factors, scaling, the correction product, first shell and volume
conversion. The proof of the uniform physical estimates and asymptotic
summation is analytic, uses the specified prior inputs and remains
subject to independent review.
