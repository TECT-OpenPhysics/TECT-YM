# A uniform gap in physical time on the Kelvin spatial lattice

A spatial lattice can stay fixed while its time step goes to zero.
In this setting we bound the normalized transfer on **every** state
orthogonal to the vacuum. We also keep a fluctuating face observable
and a quantitative test against commuting phases in the same limit.
The smallness condition is explicit and quite restrictive.

## Model and results

Use the [Kelvin or cubic construction](kelvin-cells.md) with continuous
SU(2) links, probability Haar, periodic space and a separate Euclidean
time. Take $n\ge2$ conventional periods per axis on Kelvin and $n\ge3$
on cubes. Keep the spatial period length per conventional cell fixed.
There is no representation cutoff. Let $W_f$ be half the fundamental
trace of the ordered spatial holonomy, one term per unoriented face.
Let $a>0$ be the time step. Use dimensionless spatial coefficients
$s_d\ge0$ for $d$-gons and coefficient $t>0$ on every temporal strip.
Define

$$
 C=\begin{cases}
 3s_4+10s_6 &\text{Kelvin},\\
 12s_4 &\text{cube}.
 \end{cases}
$$

We give two sufficient tests, each with constant coefficients in time.

1. **Fixed mesh.** If $C+2t\cosh\eta\le\sqrt{12}$ for $\eta>0$,
   the norm on the vacuum complement is at most $e^{-\eta}$.
   In particular $C+481t/240\le\sqrt{12}$ suffices for $15/16$.
   Both meshes pass at $s_d=1/16,\ t=13/10$.
2. **Time refinement.** In units with $\hbar=1$, take a time $\tau>0$
   and energies $g_d\ge0$. Put
   $t=\tau/a,\ s_d=a g_d,\ D=C/a$ and assume
   $0<a\le\tau,\ \tau D\le1/100$. Then, writing $\lambda$ for the
   actual Perron value of the row transfer $K$, we obtain
   $$
   \left\|(K/\lambda)|_{\Omega^\perp}\right\|
      \le \exp[-a/(7\tau)].
   $$
   The physical energy lower bound $1/(7\tau)$ holds through the
   continuous-time limit. The norm bound per step tends to one.

These results apply in the finite physical row and the infinite-volume
stationary row constructed below. Under test 2, local continuous
cylinder expectations have a common limit as $n\to\infty$, $a\to0$
at fixed physical times, including both iterated limits. At finite
volume the limiting Hamiltonian before subtracting its ground energy is

$$
 H=-\frac1{2\tau}\sum_e\Delta_{S^3,e}+V,\qquad
 V=\sum_f g_{|f|}(1-W_f).
$$

The sphere has radius one. The infinite-volume conclusion concerns the
generator in the vacuum row representation, including the closure of
all local gauge invariants. No equality with the limit of the finite
spectral edges is needed.

Under test 2, every simple face has variance at least $121/576$.
For two adjacent faces and their perimeter the [three-loop test](wilson-three-loops.md)
has mean determinant at least $14641/55296$. Even the test using
separate marginal laws has a positive lower bound $1/9$ for its
averaged polynomial. All three bounds hold through time refinement.
A raw commuting phase law on the same paths gives zero determinant
and a nonpositive averaged polynomial.

## Sources and scope

* [Lüscher](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf#page=7),
  Proposition 1, establishes transfer properties in a lattice setting.
  We check the continuous pure-gauge kernel and endpoint factors here.
* [Yarotsky](https://arxiv.org/pdf/math-ph/0412040#page=3), Theorem 1
  and the setup on pp. 2–3, gives stability at sufficiently small
  perturbation of gapped classical systems, allowing infinite-dimensional
  sites. There is substantial overlap in the time limit. Group the
  independent edge rotors by conventional cell on the full row. Each
  site has a constant free ground vector and a gap $3/(2\tau)$. For
  a fixed block containing every interaction assigned to its base cell,
  distribute the free sum over its translates with equal multiplicity
  correction. The block product ground state is simple and gapped,
  and after rescaling the block gap to one the perturbation is bounded
  by a fixed multiple of $\tau\sum_d g_d$. This explains why qualitative
  weak-interaction stability is expected. We use no threshold from that
  theorem and make no priority claim.
* [Rebeschini and van Handel](https://arxiv.org/pdf/1308.4117#page=7),
  Theorem 2.4, develop comparison through coupled block updates. Below
  we give the finite iteration and boundary sum for our own blocks.
  The [Bessel integral](https://dlmf.nist.gov/10.32#E2) and
  [derivative rules](https://dlmf.nist.gov/10.29#E4) fix conventions.
  We derive the estimates used on all spins.
* We use the geometry above, the [sphere calculation](centered-transfer-audit.md)
  and the trace identity and phase inequality of the three-loop test.
  We check the needed constants below. A geometric weight prescription,
  a measured speed or a microscopic action is not supplied.

## Verification

### 1. Which row contracts

Write $M=\exp[-\sum s_{|f|}(1-W_f)/2]$ and let $T$ be the tensor
product of the normalized kernels $k_t(x,y)=e^{t x\cdot y}/Z_t$
on unit quaternions. Let $P$ average the vertex gauge action. Each
one-edge kernel is invariant under simultaneous left and right
translations of its arguments. The spatial factor is invariant.
Integration of temporal links therefore gives $K=MPTPM$ with
$K=MTM=A$ on the invariant subspace. The dropped time-strip constants
cancel in every normalized power. $A$ is compact and self-adjoint with
strictly positive continuous kernel and positive quadratic form, the
latter also following from the strictly positive Fourier multipliers
in section 4. Its top eigenfunction $\Omega$ is strictly positive and
simple by the positive kernel, hence invariant. Normalize in product
Haar. Both transfers have the same top eigenvalue $\lambda$.

On the full row work with the stationary chain
$$
 \nu=\Omega^2\,dU,\qquad Qf=A(\Omega f)/(\lambda\Omega).
$$
Multiplication by $\Omega$ is unitary from $L^2(\nu)$ to the Haar row.
The chain is reversible. For products of invariant row observations
all intermediate functions are invariant and the projected transfer
gives precisely the same expectations. The full chain uses matched
gauge frames through time. It need not be invariant under independent
gauge changes at every row.

Fix the initial row $x$ and integrate $m$ steps with free endpoint
function 1. At step $k\le m$ the conditional expectation is
$$
 \frac{A^k(f A^{m-k}1)(x)}{A^m1(x)}.
$$
As $m\to\infty$ for fixed finite volume, mesh and $k$, this tends
uniformly to $Q^k f$. Indeed the spectral limit for
$\lambda^{-j}A^j1$ is uniform after one smoothing step and
$\min\Omega>0$. No bound on the minimum uniform in volume is used.
Interior faces have full weight and the free end has half weight.
Only this finite strip and rectangles with arbitrary pins are used
for the boundary estimates. We never bound a derivative of an
unknown Perron endpoint.

### 2. How to sum boundary influences

Use one of two seminorms per coordinate $i=(e,k)$, either the maximum
tangent derivative in that link or its oscillation with all other
coordinates fixed. Each free coordinate belongs to exactly one of $N$
update blocks. An update averages the entire block conditional on the
rest. Write $J$ for their uniform mixture.

An update erases the seminorms on its own block. For another coordinate
$j$ it keeps at most the old seminorm plus
$\sum_{i\text{ in block}}B_{ij}v_i$ where $v_i$ are the old seminorms.
Use $B_{ij}=0$ within a block. The same prescription to pinned
coordinates defines a matrix $R$. The estimates establishing these
rules follow below. With row vectors, free seminorms after one update
are bounded by $v[(1-1/N)I+B/N]$. Boundary seminorms increase by
at most $vR/N$.

If the free row sums of $B$ are strictly below one, iteration drives
the free seminorm sum to zero. Thus the iterates converge uniformly
to the conditional mean on the strip. Indeed their oscillation in
the entire free set is bounded by this sum times 1 or the sphere
diameter, and their conditional integral is unchanged. For an interior
observable the total boundary response is bounded coordinatewise by
$$
 v\sum_{j\ge0}B^j R .
$$
This follows by summing the geometric series for the mixture. Pass
Lipschitz inequalities by differences, without differentiating a limit.
For a smooth limit the coordinate Lipschitz and maximum derivative
constants agree. Each path terminates on its first boundary hit.
This orientation of the matrix lets us count outgoing influences of
one observed link, with no factor for the size of the observed row.

### 3. Fixed mesh

At an edge in the BCC Voronoi skeleton, the three meeting cells have
one axial and two diagonal center pairs. They supply one square and
two hexagons. A cubic edge has four squares. A changed link in a
$d$-gon acts on $d-1$ others, giving $C$ including multiplicities.
No face repeats a link in our volume range. Products by unit quaternions
and inversion are orthogonal. A single free link has density
proportional to $e^{h\cdot q}$ on the round three-sphere.

For clarity, the two local variance bounds used here follow as follows.
For a linear score $u\cdot q$ the variance is at most $|u|^2/4$.
With $x=|h|^2$ the normalizer has coefficients
$c_j=1/(4^j j!(j+1)!)$ by the Haar slice integral. Its logarithmic
derivative in $x$ is an average of $(j+1)c_{j+1}/c_j=1/(4(j+2))$
with weights $c_j x^j$. This decreases since its derivative in
$\log x$ is a covariance with $j$. The Hessian of the log normalizer
in $h$ is thus bounded by $I/4$, also at zero.

For general smooth $f$ the variance is at most one third of the mean
squared gradient. To check this, in polar coordinate $z$ along the
field, put $u=|h|$. In transverse spherical degree $j$ the symmetric
diffusion is
$$
 A_j=(1-z^2)\partial_z^2+[u(1-z^2)-3z]\partial_z-j(j+1)/(1-z^2).
$$
For $j\ge1$ insert $g=(1-z^2)^{j/2}e^{-buz}$ with $b=j/(2j+3)$.
Then $-A_jg/g=j(j+2)+b(1-b)u^2(1-z^2)$. For $j=0$ differentiate
the eigenfunction equation in $z$. Replace $-3z$ by $-5z$ and
add potential $-3-2uz$ to the operator. With $g=e^{-2uz/5}$ the
corresponding negative quotient is $3+6u^2(1-z^2)/25$.
In each case subtracting the quotient from the negative form on $v$
leaves the integral of $(1-z^2)g^2|(v/g)'|^2$ with respect to the
symmetric density, proportional to $e^{uz}(1-z^2)^{1/2}$ or
$e^{uz}(1-z^2)^{3/2}$ respectively. Smooth angular modes have the
indicated endpoint factor and smooth radial modes have bounded
derivatives there. Boundary terms vanish. The differentiated mode is
nonzero for any nonconstant radial mode. Compact elliptic spectral
decomposition now gives the claimed variance bound.

For single-site blocks differentiate a conditional mean in a different
coordinate. The direct derivative costs its old bound. The other term
is a covariance with a linear score whose coefficient norm is at most
the sum of common interaction weights. The two variance bounds give
that sum divided by $\sqrt{12}$ as the response coefficient.
The total spatial row cost is at most $C/\sqrt{12}$, and each time
direction costs at most $t/\sqrt{12}$. Free sums are strictly below
one. Weight each step from time $i$ to time $j$ by $e^{\eta(i-j)}$.
The weighted outgoing sums including exits are at most one by test 1.
Thus the sum of weighted paths hitting the initial boundary is at most
one, by induction on the maximum path length. At row $k$ this gives
an unweighted bound $e^{-\eta k}$. The free top has no exit.
With general pins, the unweighted response to boundaries at graph
distance at least $l$ is at most $[(C+2t)/\sqrt{12}]^l$ by killing
before the first $l$ steps. Here distance counts interaction steps.

### 4. A long time interval for one spatial edge

For test 2 put $G=g_4+2g_6$ on Kelvin or $4g_4$ on cubes.
Then $G\le D/3$. Take one update block to be all free times of one
spatial edge in a rectangle. Its conditional law is the chain $k_t$
with one-site weights $e^{h_i\cdot q_i}$, $|h_i|\le aG$, and any
fixed endpoints or a free end. Fields come from other columns.
The constant part of the potential cancels. We will allow arbitrary
positive exterior messages at a cut.

Let $L=\lceil6t\rceil$, so $6\tau\le aL\le7\tau$.
First ignore the fields. On harmonics of degree $j$ on $S^3$ the
one-edge multiplier is $I_{j+1}(t)/I_1(t)$. Indeed insert the
character $\sin((j+1)\theta)/\sin\theta$ against
$(2/\pi)\sin^2\theta\,d\theta$, divide by $j+1$ and normalize the
constant term. Integration by parts gives this ratio.
For $m\ge1$ write $r_m=I_{m+1}/I_m$. Expanding the exponential
against $(1-v^2)^{m-1/2}$ on $[-1,1]$ gives a normalizer proportional
to $I_m(t)/t^m$. Differentiating its log by the series shows that
$r_m$ is the tilted mean of $v$. Thus $r_m'>0$ by variance, while
integration of the derivative of $e^{tv}(1-v^2)^{m+1/2}$ gives
$$
 0<r_m'=1-r_m^2-(2m+1)r_m/t.
$$
In particular $r_m\le [1+(m+1/2)/t]^{-1}$ by taking the positive
quadratic root. Multiplication and the increase of
$(1+c/t)^t$ for $c>0$ give
$$
 (I_{j+1}/I_1)^L\le z^j,\qquad z=(2/5)^6.
$$
The diagonal of the degree $j$ projection kernel is its dimension
$(j+1)^2$ by rotation invariance, and Cauchy–Schwarz bounds the
off-diagonal by the same number. Therefore the density of the free
$L$-step kernel relative to Haar differs from one by at most
$$
 \sum_{j\ge1}(j+1)^2 z^j=(1+z)/(1-z)^3-1<\epsilon=1/60.
$$

With intermediate fields restored, the $L$-step kernel, excluding
both endpoint weights, is between
$m_0=(1-\epsilon)e^{-(L-1)aG}$ and
$M_0=(1+\epsilon)e^{(L-1)aG}$.
Multiply this kernel at its destination by any common positive
integrable message including its local field, then normalize.
Every resulting transition dominates the normalized message by
$$
 \alpha=m_0/M_0\ge (59/61)(1-7/150)=8437/9150>11/12.
$$
We used $2LaG\le7/150$. This argument works in either direction.
A fixed destination pin is deterministic.

### 5. Influence of a whole column

Changing another spatial link at time $j$ changes only the field at
$j$ in the updated column. Its change in norm is at most $2w$,
where $w$ is the sum of shared spatial weights, including multiplicity.
The marginal law at $j$ changes in total variation by at most $w$.
Indeed interpolate the field and differentiate each event probability.
The derivative is a covariance of an indicator and a score of range
at most $4w$, bounded by $w$ by the range bounds on both variances.

Couple the two values at $j$ maximally. Conditional on that value the
past and future split and the two systems have identical specifications
on each side. Starting from unequal values, couple the next $L$-step
cut by the common part just proved. Once equal, keep the chains equal
in that direction. Fill each intervening bridge with its correct
conditional law, identically if its two endpoints agree between the
copies. For a remaining interval shorter than $L$ use the probability
of disagreement at the preceding cut. This constructs a single
coupling with probability of difference at $i$ bounded by
$$
 w\,h(i-j),\qquad h(r)=b^{\lfloor |r|/L\rfloor},\quad b=1/12.
$$
For a changed time pin on the same column use $h$ with prefactor 1,
starting at that pin. A changed lateral pin uses the spatial rule.
No conditional independence between different spatial columns
is required.

Telescoping a bounded observable by changed coordinates proves the
update rule of section 2 for oscillations. In the row indexed by
observed $(e,i)$ a move to $(f,j)$ costs at most $w_{ef}h(i-j)$,
and $\sum_f w_{ef}\le aD$. A time pin costs at most $h$ once per
end. Put $\mu=1/(7\tau)$, $E=11/4>e^{\mu aL}$, using $e<11/4$
from the exponential series. Summing in both time directions gives
$$
 aD\sum_{r\in\mathbb Z} h(r)e^{\mu a|r|}
 \le \frac{2aDL E}{1-bE}
 \le q_*=\frac{462}{925}.
$$
A single time exit has weighted cost at most $E$.
Counting every spatial move with an additional factor 2 gives
$2q_*=924/925<1$. The strict comparison is close for these rounded
constants. It gives an explicit tail in space. In a rectangle the
weighted sum over exits is at most $(2E+2q_*)/(1-2q_*)$, including
both time ends. Thus for each unit of initial oscillation, total
influence from lateral exits requiring at least $l$ spatial moves
and time exits at distance at least $u$ in physical time is at most
$$
 \frac{2E+2q_*}{1-2q_*}\,(2^{-l}+e^{-\mu u}).
$$
Ignore a common fixed bottom when estimating other exits. For the
full spatial torus, free top and initial boundary only, omit the
spatial tilt. The sharper estimate for initial-row influence on an
observable at step $k$ is
$E e^{-\mu ak}/(1-q_*)$ times the sum of its oscillations.

### 6. From strip bounds to all states

First work at finite volume. Pass the free top to infinity as in
section 1, obtaining the respective bounds on the sum of initial
seminorms of $Q^k f$. The estimates hold at every $k$. A nonconstant
eigenfunction of $Q$ with nonzero eigenvalue $\rho$ has a smooth
representative by kernel smoothing and strict positivity of $\Omega$.
Its seminorm sum is finite and nonzero. Apply the estimate and cancel
this same sum from both sides. For test 1 this gives
$|\rho|^k\le e^{-\eta k}$, and for test 2
$|\rho|^k\le E e^{-\mu ak}/(1-q_*)$.
Take $k$th roots and let $k$ grow **before** any volume or mesh limit.
Compactness and self-adjointness give the norm bounds including on
the physical row. No conversion of a growing sum of link errors to
a uniform norm estimate for general functions has been made.

### 7. Removing only the time mesh at finite volume

On each finite product of harmonics the tensor convolution has
derivative $\sum_e\Delta_e/(2\tau)$ at $a=0$. Indeed
$t(1-r_m)\to m+1/2$ for fixed $m$ by setting $y=t(1-v)$ in
the tilted integral above. The density is proportional to
$e^{-y}y^{m-1/2}(2-y/t)^{m-1/2}$ on $[0,2t]$, so the limit follows
by dominated convergence for its first two integrals. Summing
$m+1/2$ for $1\le m\le j$ gives $j(j+2)/2$.
There is no replacement of $\tau$ by the time step.

Hence $T^{\lfloor u/a\rfloor}$ converges strongly to the free heat
semigroup, uniformly on bounded time intervals, on both continuous
functions in supremum norm and Haar $L^2$. Use density of finite
harmonics and contraction. For $A^{\lfloor u/a\rfloor}$
the limit is $e^{-uH}$. At fixed volume $M=e^{-aV/2}$, so
$(A-T)/a\to -V$ strongly with norm at most $\|V\|_\infty$.
Expand the power in ordered insertions of $A-T$. For a fixed number
of insertions the sums converge to the time-ordered integrals by
the free convergence, uniform on compact sets of input functions
by boundedness, and ordinary Riemann sums. Terms of order $j$ are
bounded by $(u\|V\|_\infty)^j/j!$. This gives the bounded perturbation
series. It works also for durations tending to $u$, and for any
finite box with fixed lateral links. No volume uniformity of this
series is claimed.

For fixed $u>0$ there is operator norm convergence on the finite
Haar row. To see the high-degree control, take $0<v<u$,
$k=\lfloor v/a\rfloor$ and project onto total harmonic degree at most
$J$ by $P_J$. Then for $m=\lfloor u/a\rfloor$
$$
 \|(1-P_J)A^m\|\le ka\|V\|_\infty+
   (1+3a/(2\tau))^{-(J+1)k}.
$$
Replace the leftmost $k$ factors by the free powers and use the
all-degree ratio estimate. The adjoint has the same bound.
Take the upper limit in $a$, increase $J$, then decrease $v$.
The limit is compact by the bounded perturbation of a compact
resolvent, and convergence on the finite-dimensional projections
is in norm. This proves the assertion.

The limiting ground state is simple and positive. For instance
the heat kernel with bounded nonnegative potential dominates
$e^{-u\|V\|_\infty}$ times the strictly positive free heat kernel
by the product limit. Consequently $\lambda^m\to e^{-uE_0}$ and
the positive normalized ground vectors converge in $L^2$ by isolation
of that eigenvalue. Gauge symmetry persists. Dividing by these
actual top values proves the gap bound for $H-E_0$ and convergence
of stationary cylinder expectations, also when observation times
coalesce. Absolute ground energies are used only at finite volume.

### 8. Joint limits and the physical row

Consider continuous products on finitely many links and times.
Around their support place a finite spatial box enlarged by $l$
coface steps, keeping its interaction neighborhood embedded in each
torus being compared. Give it a finite time window with both ends
receding beyond the observations. Conditional on the exterior, the
matched stationary path on the rectangle is exactly the specified
Gibbs law, since the Perron factors telescope outside the rectangle.
Its dependence on all pins is bounded by the exit sums. The initial
seminorm sum for any fixed product is bounded independently of the
mesh by twice its supremum bound times the number of observed
coordinates for test 2. For test 1 first use smooth products. Therefore
two tori large enough to contain the same box give expectations
differing at most by the boundary estimate for that box, after
integrating their possibly very different boundary laws. Let the
time ends recede, then increase $l$. For test 2 this comparison is
uniform in $a$ at matched times on the discrete grid.

This proves the fixed-mesh thermodynamic limit. For test 2 approximate
any large volume by one sufficiently large **fixed** torus with this
uniform error. Use section 7 there and then send the error to zero.
This proves the common joint limit for any sequences of sample times
converging in physical units. It also proves convergence in the
reverse order of limits. Products are dense in continuous cylinder
functions. Positivity and consistency give stationary path laws by
extension. Simultaneous spatial gauge invariance is preserved.

Here is a separate check that no hidden memory variable is needed
for the limiting row. For a fixed future local continuous product and
initial configuration $x$, condition on the entire initial row.
In any large torus use the same spatial box as above, bottom $x$,
lateral links fixed to identity and a free top strictly after the last
observation. This conditional expectation depends continuously on
only finitely many coordinates of $x$. Its uniform error relative to
the true prediction is bounded by the same side and top exit sums.
To compare the free top with a pinned top, condition both laws on
the last row of the box and apply the bound on the open interior.
The half weight at the top then cancels. The bottom is common and
contributes no error.

At fixed box and fixed physical horizon the free-top prediction
has a uniform limit under test 2 by the continuous-function product
argument of section 7. Use the frozen-link potential on all faces
meeting the box and independent temporal convolution only for free
links. The ratio has denominator at least
$\exp[-(\text{horizon})\|V_{\rm box}\|_\infty]$ for this fixed box.
The common bottom factor cancels. At fixed mesh no such passage is
needed. Increasing the buffers therefore approximates predictions
uniformly by continuous cylinder functions of the initial row. Indeed
two such approximants can be compared on a single larger torus at a
common small mesh for every assignment of the required bottom links.

Multiply the finite conditional identity by any continuous past
product including the bottom. First pass to the limit with the fixed
approximant, then remove its uniform error. Density and bounded
approximation give the Markov property. This step avoids assuming
that an arbitrary weak limit of Markov paths is Markov.
Stationarity and reversal yield a self-adjoint contraction semigroup
on the limiting row $L^2$. The operators are positive in quadratic
form by the same two-time limit. In continuous time strong continuity
at zero follows for local continuous functions from the finite-torus
approximation uniform in time and finite-volume strong continuity,
then on the whole row by density.

Pass the finite-volume bound
$$
 |\operatorname{Cov}(\overline{f(X_0)},g(X_u))|
 \le e^{-\mu u}\sqrt{\operatorname{Var}(f)\operatorname{Var}(g)}
$$
with covariance understood as the centered product, to all such
functions and then by density to the entire orthogonal complement
of constants. Use $u=ka$ and $\mu=\eta/a$ for test 1.
The invariant subspace is reducing. Haar averaging over the product
of vertex groups takes cylinder approximants to local invariant
ones, so their closure exhausts this subspace. In continuous time
the spectral theorem gives a generator with a unique constant
vacuum and spectrum on its complement contained in $[\mu,\infty)$.
This argument makes no assumption of an isolated excited level.

### 9. A local witness and a phase test immune to the time cutoff

In test 2 pin one column at times $-L,L$ about its center and fix
all other columns. The unnormalized central density after integrating
the two interiors is a product of the two long kernels **and one
central field factor**. Thus its minimum divided by its maximum
is at least
$$
 \left(\frac{1-\epsilon}{1+\epsilon}\right)^2
 e^{-2(2L-1)aG}\ge (11/12)^2.
$$
This proves domination of Haar by that factor for the normalized
conditional law. Under Haar on a single link a simple loop has mean
zero and variance $1/4$, even at fixed other links. By minimizing
the squared difference from a constant, the stationary variance
of each such loop is at least $v_*=121/576$.

For adjacent faces orient the common edge oppositely so that
$A,D'$ are their based products and $AD'$ gives the perimeter
up to cyclic reduction. With half traces $x,y,z$ of these three
products put $F=1-x^2-y^2-z^2+2xyz$. It is the squared cross
product of the imaginary parts of $A,D'$. Each face has a private
edge. For a nonnegative central observable integrate one private
edge against the Haar lower bound. The resulting observable is
independent of that column, so apply the bound again on the other
private edge under the original law. This uses iterated inequalities,
not independent column distributions. With both edges Haar the
face products are independent Haar at fixed remaining links and
$\mathbb E F=6/16$ by coordinate symmetry. Hence
$\mathbb E F\ge(11/12)^4(3/8)=14641/55296$.
For commuting phase links the corresponding vectors are parallel
and $F=0$ for every realization.

For a separate marginal test let $p(w)=(4w^2-1)(4w^2-12)$.
The phase inequality $\sum_{w=x,y,z}p(w)\le0$ follows as in the
three-loop argument. For clarity the three doubled phases have
product one, and writing their sum as $R+iI$ the polynomial sum is
$2(R^2-I^2-11R-12)$. This harmonic polynomial maximizes on the
boundary of the trace image. The two angle derivatives of the sum
of phases are independent unless two phases coincide, since three
distinct unit points cannot be collinear. On that boundary the
squared cosines are $s,s,(2s-1)^2$ and the sum is
$8s(2s-3)(4s-1)^2\le0$.

In the Wilson column the unnormalized central density, after dropping
constants, is between
$(1-\epsilon)^2 e^{-(2L-1)aG}$ and
$(1+\epsilon)^2 e^{(2L-1)aG}$. It therefore differs from one by
at most $2/23$, using $e^{-7/150}\ge143/150$.
Under Haar the polynomial has mean 1 and second moment 102, by
integrating powers of one coordinate. For each loop separately the
normalized expectation is at least
$$
 \frac{1-(2/23)\sqrt{102}}{1+2/23}>\frac19 .
$$
Each of the three loops has an edge occurring once, including the
outer boundary on the smallest allowed tori. The bounds survive
both limits by continuity. The older one-link estimate involving
$2t$ alone would deteriorate along this scaling.

Finally for a face of length $d$ let $v=\operatorname{Var}(W_f)$
in continuous time. At finite volume the ground state identity,
obtained by integration by parts using $H\Omega=E_0\Omega$, gives
$$
 \langle W_f\Omega,(H-E_0)W_f\Omega\rangle
 =\frac1{2\tau}\mathbb E\sum_e|\nabla_e W_f|^2
 \le\frac{d}{2\tau}.
$$
Centering leaves the form unchanged. Jensen's inequality on its
spectral measure and the gap bound yield, also after the volume limit,
$$
 v\exp[-du/(2\tau v)]
 \le\operatorname{Cov}(W_f(X_0),W_f(X_u))
 \le v e^{-u/(7\tau)},\qquad u\ge0 .
$$
In particular the physical sector is nontrivial. The spectral bottom
above the vacuum is finite and positive at this fixed spatial spacing.
The witness need not attain it.

## Adopted results

The input is a specified Wilson model. The fixed-mesh estimate uses
a local sphere inequality. The time-refinement argument instead
controls a full column by its exact normalized free kernel, proves a
boundary estimate independent of the number of time slices, and
retains the same physical observations. The [finite checker](../checks/kelvin_transfer.py)
requires the companion geometry module. It checks five periodic
grids, rational coefficient identities, weighted rows, two-ended
conditional sums on a binary control and the constants in the
sufficient tests. The binary control is solely a test of conditional
probability arithmetic. No sampling or finite spin surrogate supplies
an analytic bound.

## Limits and pending checks

The influence tests are sufficient. Doubling the interaction budget
in the displayed rounded spatial estimate would already lose the
strict inequality. Failure of a test does not show gap closure.
At $g_d=0$ the independent rotors provide a normalization check.
A simple $d$-edge fundamental loop has energy $3d/(2\tau)$.
The uniform bound is deliberately weaker. This work does not
establish agreement of the two lattice dispersions, a microscopic
choice of gauge group, an origin for the spatial tiling, or a
four-dimensional continuum theory. Spatial refinement, physical
scale calibration and a continuum Yang–Mills gap remain open.
No external review or machine proof of the analysis is claimed.
