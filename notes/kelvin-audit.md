# The first physical band and the thermodynamic gap on a Kelvin lattice

We independently check the [time refinement estimate](kelvin-transfer.md)
and study its continuous-time Hamiltonian. The main extra result is
**convergence of the finite-volume physical gaps** after taking continuous
time at fixed spatial spacing. For Kelvin the gap is within a relative
$23/4500$ of $6/\tau$ throughout the stated small interaction regime.
The lowest band includes six states per momentum of the conventional
translation cell, counted with multiplicity. It need not consist of six
distinct energies.

## Model and conclusions

Use the [periodic Kelvin and cubic graphs](kelvin-cells.md), respectively
$n\ge2$ and $n\ge3$ conventional periods on each spatial axis, one
Euclidean time, probability Haar on continuous SU(2), and all gauge
invariants. A link is a unit quaternion on the sphere of radius one.
Let $W_f$ be half the trace of the ordered product around a face.
Use the stationary Wilson transfer with dimensionless coefficients
$t>0$ in time and $s_d\ge0$ on each unoriented spatial $d$-gon.
At fixed step $a>0$ put $C=3s_4+10s_6$ on Kelvin, $12s_4$ on cubes.
The bound $e^{-\eta}$ on the full centered norm holds if
$C+2t\cosh\eta\le\sqrt{12}$ and $\eta>0$.

For the time limit put $t=\tau/a,\ s_d=a g_d,\ D=C/a$ and
$\xi=100\tau D$. Assume $0<a\le\tau$, $0\le\xi\le1$.
Here $\hbar=1$, $\tau$ is a fixed time, $g_d$ have energy units, and
the spatial spacing stays fixed. We obtain a centered norm at most
$e^{-a/(6\tau)}$ before the time limit. For this regime the local
joint limit of volume and time refinement holds, including both orders.
The continuous-time Hamiltonian at finite volume is
$$
 H=-\sum_i\Delta_i/(2\tau)+\sum_f g_{|f|}(1-W_f).
$$
We measure energies above its actual ground energy. Write $e$ for the
first positive free energy in units $1/(2\tau)$ and $h$ for a lower
bound on all higher free energies in these units. The table concerns
the entire physical spectrum, without any restriction on center sheets.

| graph | $e$ | $h$ | first band rank | relative error coefficient $c$ | next energy at least, times $\tau$ |
|---|---:|---:|---:|---:|---:|
| Kelvin | 12 | 18 | $6n^3$ | $23/4500$ | $87/10$ |
| cube, $n=3$ | 9 | 12 | $3n^2$ | $143/20700$ | $29/5$ |
| cube, $n=4$ | 12 | 15 | $3n^3+3n^2$ | $19/2100$ | $29/4$ |
| cube, $n\ge5$ | 12 | 15 | $3n^3$ | $19/2100$ | $29/4$ |

Every first band energy $E$ satisfies
$$
 |2\tau E/e-1|\le c\,\xi^2 .
$$
All shortest simple loops together see that entire band with a uniform
lower bound in the physical norm. In the thermodynamic limit the Kelvin
and large-cube bounds still hold, with the finite ranks replaced by a
momentum description. For either family, if $\Delta_n$ is the true
physical gap of the continuous-time finite torus, then
$$
 \lim_{n\to\infty}\Delta_n=\Delta_\infty
 =\min_{p\in(\mathbb R/2\pi\mathbb Z)^3}E_1(p).
$$
Here $\Delta_\infty$ is the gap in the stationary physical row and
$E_1$ the lowest ordered band energy. This is a statement about a
spectral infimum. It does not require a normalizable infinite-volume
state at that energy.

## Sources and scope

* [Rebeschini and van Handel](https://arxiv.org/pdf/1308.4117#page=7),
  Theorem 2.4, give a general comparison by coupled updates. We use
  a finite two-copy average below. We compare its constants and
  boundary assumptions with the time refinement proof. The Bessel
  normalization can also be checked from
  [DLMF 10.32.2](https://dlmf.nist.gov/10.32#E2).
* [Wichmann, Schütte, Metsch and Wethkamp](https://arxiv.org/pdf/hep-lat/0112015#page=2),
  Section II, Eqs. (1)–(2), use a logarithm of the ground state and
  a linear equation for the excitation divided by it. We verify the
  signs and factors for the round sphere below. Their truncated
  glueball calculations do not supply an error bound for this graph.
* [Yarotsky](https://arxiv.org/pdf/math-ph/0411042#page=3),
  Theorem 1, Eq. (4), gives relative spectral neighborhoods under
  weak local perturbations of noninteracting sites. Related ground
  state stability is discussed in [the earlier comparison](kelvin-transfer.md).
  Independent rotors grouped by cell have a product free ground state
  and bounded finite-range interactions. The full product spectrum
  also contains single-edge excitations excluded by gauge invariance.
  We need the **physical** free list, a quantitative interval, the
  disappearance of a linear shift and a uniform physical probe.
  We do not import perturbation constants or a particle interpretation.
* The [cubic band audit](plaquette-band-audit.md) and
  [momentum argument](momentum-band.md) motivate the checks on windings
  and matrix measures. Their discrete-time near-product interval
  does not permit $t\to\infty$. We derive both the physical band
  and the required moment bounds here. Prior work on coupled clusters,
  product stability and Gibbs comparison precludes a claim that these
  methods are new. No exhaustive search or priority claim is intended.

## Verification

### 1. Boundary audit with two copies

Let $M=\exp[-\sum_f s_{|f|}(1-W_f)/2]$ and $T$ be independent link
convolution with density proportional to $e^{t x\cdot y}$. Its
single-link normalization is the integral against probability Haar.
Joint gauge transformations of the two rows preserve this kernel.
Averaging the temporal links inserts the orthogonal gauge projector,
which commutes with $A=MTM$. The latter has a strictly positive
continuous kernel, so its simple top vector $\Omega$ is invariant.
Its top eigenvalue $\lambda$ is also the physical Perron value.
In the matched frame use the stationary chain with density $\Omega^2$
and transition $Qf=A(\Omega f)/(\lambda\Omega)$. Invariant row products
have exactly the physical laws because every intermediate function
stays invariant. This does not identify arbitrary noninvariant
histories with a gauge-averaged path.

For any finite spacetime rectangle compare two Gibbs measures with
different pins. Use the same random update block in the two copies,
starting with their Gibbs marginals, which are preserved by each
update. Write $d_i$ for expected distance of the two copies at a
coordinate and $p_j$ for fixed boundary distances. Suppose the new
expected distance at a refreshed coordinate $i$ is at most
$\sum B_{ij}d_j+\sum R_{ij}p_j$ with nonnegative matrices. If the
blocks partition the free coordinates, averaging over a uniform
update and then over $m$ iterations gives
$$
 \bar d\le B\bar d+Rp+O(N/m)
$$
for $N$ blocks, using bounded distances and telescoping. No coupling
convergence is necessary. If the row norm of $B$ is below one, the
bound is the sum of first-exit paths $\sum_{k\ge0}B^kRp$. A local
observable costs the sum of its coordinate Lipschitz constants times
these distances. The estimates also hold for different boundary
laws by conditioning on the pins. All limits in the update count
are taken on a finite rectangle.

For fixed mesh take the geodesic distance and single-link blocks.
A conditional law is $e^{u\cdot q}$ times Haar up to normalization.
For the score $v\cdot q$ the variance bound is $|v|^2/4$. Indeed
the log derivative in $|u|^2$ of the partition function is a weighted
mean of $1/[4(j+2)]$ with weights $|u|^{2j}/(4^j j!(j+1)!)$.
It decreases because the successive slopes decrease, so the Hessian
in $u$ is at most $I/4$.

We also checked the [sphere estimate](centered-transfer-audit.md)
at arbitrary field. With axial coordinate $z$ the symmetric operator
at transverse degree $j$ has second derivative coefficient $1-z^2$,
drift $|u|(1-z^2)-3z$ and potential $-j(j+1)/(1-z^2)$.
For $j>0$, division by $(1-z^2)^{j/2}e^{-j|u|z/(2j+3)}$ gives a
nonnegative derivative square plus potential at least $j(j+2)$
for its negative quadratic form. In degree zero differentiate the
eigen-equation in $z$. The drift now ends in $-5z$ and the added
potential in the operator is $-3-2|u|z$. Division by
$e^{-2|u|z/5}$ leaves $3+6|u|^2(1-z^2)/25$ and a nonnegative
square. The integrating densities have powers $1/2$ and $3/2$
of $1-z^2$ respectively with the same exponential tilt. Smooth
modes have vanishing flux at both poles. Thus variance for a
one-Lipschitz test is at most $1/3$, by smooth approximation.

Along a geodesic change of an exterior coordinate, differentiating
any such test mean gives a covariance with a score whose vector
norm is at most the sum of shared weights per unit speed. Quaternion
multiplication and inversion preserve lengths. By the dual formula
for transport distance, a coupling exists with expected distance at
most that weight times the exterior distance divided by $\sqrt{12}$.
One may take measurable near minimizers with error tending to zero,
by finite partitions of the compact sphere and finite transport
tables, then sampling the conditional laws within each partition.
Account for several changes by the triangle inequality.

An edge sees a square and two hexagons on Kelvin, or four squares
on cubes. Each $d$-gon contributes $d-1$ neighbors. Hence the
fixed-mesh full row cost is at most $(C+2t)/\sqrt{12}<1$.
Multiplying the cost of a step from time $i$ to $j$ by
$e^{\eta(i-j)}$ still gives row sums at most one. Paths stopping
at a bottom boundary $k$ rows away have total cost at most
$e^{-\eta k}$ by the subprobability bound. The top with free end
has no time exit and half spatial weight. General distant boundary
effects decay at least geometrically in graph distance by the
untilted row sum. This includes $15/16$ at the stated test with
$2\cosh\eta=481/240$.

### 2. Strong temporal bonds without a long residual interval

Use a full spatial edge history as a block and discrete distance
(disagreement). We shorten the cut spacing to $L=\lceil5t\rceil$.
Let $G=g_4+2g_6$ or $4g_4$ respectively. The external fields along
a column satisfy $|u_i|\le aG$, $G\le D/3$.

The normalized free convolution eigenvalue in harmonic degree $j$
is $I_{j+1}(t)/I_1(t)$ by the character integral with density
$(2/\pi)\sin^2\theta\,d\theta$. Equivalently use
$2\sin\theta\sin((j+1)\theta)=\cos(j\theta)-\cos((j+2)\theta)$
and integrate by parts. For $m\ge1$ the mean of $v$ under the tilt
$e^{tv}(1-v^2)^{m-1/2}$ is $r_m=I_{m+1}/I_m$ by series expansion.
Integrating a derivative gives $(2m+1)r_m=t(1-\mathbb E v^2)$.
Strict variance and the quadratic root give
$$
 r_m < \exp[-\operatorname{arsinh}((m+1/2)/t)].
$$
Since $t\operatorname{arsinh}(3/(2t))$ increases for $t\ge1$ and
$(3+\sqrt{13})/2>33/10$, the $L$-step multiplier is bounded by
$z^j$, $z=(10/33)^5$. The degree projection has constant diagonal
$(j+1)^2$ and its kernel is bounded by the same value by
Cauchy–Schwarz. The free density thus differs from one by at most
$(1+z)/(1-z)^3-1<\epsilon=1/90$.

An $L$-step bridge kernel excluding endpoint fields lies between
$(1\pm\epsilon)e^{\pm(L-1)aG}$ with the respective signs. Multiplying
at its endpoint by any common positive integrable message and
renormalizing gives overlap at least
$$
 \frac{89}{91}e^{-2(L-1)aG}\ge\frac{89}{91}\frac{24}{25}>\frac{15}{16}
$$
because $aL\le6\tau$. The estimate works in both directions.
For a single changed external field at time $j$ of size at most
$2w$, the marginal at $j$ changes in total variation by at most
$w$, also with two pins. Its likelihood ratio has maximum divided
by minimum at most $e^{4w}$. For a ratio in $[m,M]$ of mean one,
convexity gives total variation at most
$(1-m)(M-1)/(M-m)$ for $m<M$. Maximizing for fixed $M/m$ yields
$\tanh w\le w$ in this application. Use the sum of common spatial
weights for $w$.

Couple at $j$, then outwards using common endpoint parts. Conditional
on that value the two sides are separate. Within a pair of cuts
fill the bridges identically when both endpoints agree. Use the
last cut probability unchanged for a short remainder. The result
at time $i$ is at most $w b^{\lfloor|i-j|/L\rfloor}$ with $b=1/16$.
Use prefactor one at a changed time pin. For several changes glue
the successive path couplings, summing their coordinate costs. This
justifies simultaneous use of one bound for all times in section 1.
There is no assumption of independent spatial columns.

Weight time moves by $e^{a|i-j|/(6\tau)}$. Each time exit costs
at most $E=11/4>e$. All spatial moves in a row cost together at most
$$
 q=\frac{12E}{100(1-bE)}=\frac{528}{1325}.
$$
Indeed both directions together give at most $2L$ destinations per
block distance and $aLD\le6/100$. Even putting weight two on each
spatial move leaves $2q<1$. For a rectangle, exits at least $l$
spatial moves away or time distance at least $u$ away have total
unweighted cost at most
$$
 \frac{2E+2q}{1-2q}\big(2^{-l}+e^{-u/(6\tau)}\big).
$$
For a bottom pin alone on a torus use $E e^{-ka/(6\tau)}/(1-q)$
from row $k$. This verifies the earlier rate and improves it.
Replacing the upper bound $e$ by $11/4$ is harmless here.

To check the center separately, take pins at $\pm L$ and retain
the central field **once**. The unnormalized density after dropping
constant potentials lies between $(89/90)^2(24/25)$ and
$(91/90)^2(25/24)$, since $(2L-1)aG\le1/25$. Its minimum-to-maximum
ratio is at least $(15/16)^2$, using
$(89/91)^2\exp[-2(2L-1)aG]\ge[(89/91)(24/25)]^2$.
Both estimates hold with arbitrary exterior columns. Thus any
nonnegative observable of one row can be integrated below by
replacing any $k$ specified links by independent Haar at cost
$(15/16)^{2k}$, one inequality at a time. In particular the
variance of a simple loop is at least $225/1024$ by centering
before replacing one link. For the [three-loop determinant](wilson-three-loops.md)
replace one private link of each face. The identity
$F=|\operatorname{Im}A\times\operatorname{Im}B|^2$ follows by
quaternion multiplication. Independent Haar gives $6/16$, hence
$\mathbb EF\ge151875/524288$. The unnormalized density differs
from one by less than $1/15$. The polynomial
$(4W^2-1)(4W^2-12)$ has Haar mean 1 and second moment 102 by
the slice integral, giving expectation at least
$(15-\sqrt{102})/16>3/10$ separately on all three paths.
For phases the three doubled arguments can be chosen with sum zero.
Writing the sum of their exponentials as $R+iI$, the sum of the
polynomials is $2(R^2-I^2-11R-12)$. Its maximum is on the boundary
by harmonicity. At that boundary two phases agree, since otherwise
the two angle derivatives span the plane. At equal phases the sum is
$8s(2s-3)(4s-1)^2\le0$ with $s$ their squared half-angle cosine.
The three-loop assumptions on simple paths and shared orientations
are unchanged.

### 3. Powers, high degrees and the limiting physical row

On an open strip the mean at $k$ with initial configuration $x$ is
$A^k(f A^{m-k}1)(x)/A^m1(x)$. The spectral theorem and one smoothing
step give the uniform limit $Q^k f$ as $m\to\infty$ at fixed volume.
For a smooth bounded test the boundary bounds control its predicted
oscillation by a constant times the respective exponential in $k$.
That constant may depend on the test and volume. In particular every
nonconstant eigenfunction with nonzero eigenvalue is smooth and
bounded. Its predicted oscillation is its original oscillation times
the $k$th power of the absolute eigenvalue. Taking roots first
at fixed volume proves both full norm bounds by compactness, with
the true Perron division. Equivalently the spectral radius follows
from decay of the even moments on a dense family. Removing the
constant Fourier coefficient in Haar without transforming the
vacuum would give no such conclusion.

For an independent check on spectral escape set $B_a=(1-A)/a$
at fixed volume in the time scaling. The free counterpart
$B_a^0=(1-T)/a$ is diagonal and $B_a-B_a^0$ is bounded by
$\|V\|_\infty$, $V=\sum_f g_{|f|}(1-W_f)$, since $0\le M\le1$.
This difference tends strongly to $V$. In a fixed harmonic block
the free limit is the kinetic sum. Changing variables to $t(1-v)$
in the tilted integral gives $t(1-r_m)\to m+1/2$ by the Gamma
integral. Thus the free degree $j$ contribution is $j(j+2)/(2\tau)$.
If total degree exceeds $J$, the free difference operator is bounded
below there by
$$
 [1-\exp(-(J+1)a\log(33/10)/\tau)]/a.
$$
This follows from the same inverse hyperbolic sine bound as above.
For any normalized vectors with uniformly bounded $B_a$ expectation
as $a\downarrow0$, the squared high-degree tail has upper limit
$O(1/(J+1))$. The finite low-degree spaces therefore give subsequential
strong compactness. Min–max on finite harmonic approximants bounds
the first $k$ eigenvalues above by the limiting Hamiltonian levels
in the limit superior, since they form a form core. Conversely take
orthonormal low eigenvectors and pass to a convergent subsequence
using the tail estimate. Testing against finite harmonics gives the
limiting eigen-equation with multiplicities retained. This proves
convergence of each ordered finite-volume level. The eigenvalues
in question lie below the accumulation point $1/a$ for small $a$.
The argument works in each reducing gauge sector. If $b_i(a)$
are these levels, the original energy difference is
$a^{-1}\log[(1-ab_0)/(1-ab_i)]$, with the same limit.

For stationary products at finite volume use the product limit on
continuous functions as well. Convergence of free powers is uniform
for bounded durations on finite harmonics and then by density and
contraction on continuous functions. Insert $A-T$ at ordered step
positions in the power. For fixed insertion count $j$ the sums tend
to the perturbation integrals since $(A-T)/a\to -V$ strongly also
on continuous functions, uniformly on compact families of inputs by
boundedness. The norm bound per order is
$(u\|V\|_\infty)^j/j!$ for duration $u$. This works with fixed
lateral links too. The limiting heat semigroup has positive kernel
by comparison with the free heat kernel times $e^{-u\|V\|_\infty}$.
Its vacuum is simple, as used when taking the limit of the
normalized ground vectors. The argument makes no uniform assertion
about $\|V\|_\infty$ as volume grows.

To check the order of limits, condition the two tori outside the
same embedded rectangle. Their conditional laws are precisely the
pinned specifications because the Perron factors telescope. The
exit cost times the sum of the coordinate oscillations bounds
differences for products on a fixed finite set of links and times.
Retreating the ends and sides gives an approximation by a fixed
large torus uniform in $a$ for test 2. Thus local stationary
expectations converge jointly at all convergent physical sample
times, even coalescing ones. For test 1 use the geometric bound
with smooth approximants at fixed mesh. Positivity and consistency
give the limiting path laws.

The same argument for the future given the bottom row works uniformly
in the bottom configuration. Fix identity lateral pins on a finite
spatial enlargement, with a free top after the observations. First
condition both specifications on their last row, so the last half
weight cancels and the top is just another exit. The resulting error
is bounded by the side and top costs, regardless of the common bottom.
At fixed box and horizon the free-top numerator and denominator have
uniform limits on this bottom by the continuous-function argument,
with denominator bounded below by $e^{-u\|V_{\rm box}\|_\infty}$ for
horizon $u$. Thus predictions are uniform limits of continuous
bottom cylinder functions. Multiplying by arbitrary past products
and passing to the limit proves the Markov property. This step is
essential because Markov laws need not be closed under weak limits.

The row semigroup is reversible and strongly continuous in continuous
time, the latter by fixed-torus approximation on cylinders and then
density. Passing the centered covariance bounds to this dense family
and using contraction gives the claimed gaps on the whole row.
Simultaneous vertex transformations preserve the path law and
their product Haar average sends cylinders to local invariants.
These exhaust the physical row after closure. The bounds hold also
there. For a simple $d$-edge face of variance $v$, integration by
parts in the finite-volume ground state gives the first centered
spectral moment at most $d/(2\tau)$, because each link gradient
has norm at most one. Jensen's inequality and joint convergence give
$v e^{-du/(2\tau v)}\le\operatorname{Cov}(W(0),W(u))
\le v e^{-u/(6\tau)}$ in the continuous-time limit.

### 4. An independent spectral test in continuous time

Use units $1/(2\tau)$ for the rest of the argument. Write
$L=-\sum_i\Delta_i$, $U=2\tau\sum_f g_{|f|}W_f$, so the Hamiltonian
in these units is $L-U$ plus a scalar. At finite volume write a
function as a sum of $\operatorname{Tr}(B_J\pi_J)$ with one product
representation for each tuple $J=(j_i)$ of nonnegative degrees.
Let $X_J$ be its active links, $c_i=j_i(j_i+2)$, $c_J=\sum_i c_i$.
Use the unweighted Fourier norm $\sum_J\|B_J\|_1$ with matrix trace
norm and, on logarithms modulo constants, use
$$
 \|S\|_*=\max_i\sum_{J:i\in X_J} c_J\|B_J\|_1.
$$
Work on invariant functions. At fixed volume the latter is equivalent
to the summed kinetic norm, so it is complete. The constants of
equivalence are never used in the spectral inequalities.

Here are details on multiplication, important for long loops.
Products start with coefficient $B\otimes B'$ and tensor product
representation. After unitary decomposition, keep diagonal blocks
and partially trace multiplicities. The sum of trace norms cannot
increase by duality against block diagonal contractions tensored with
multiplicity identities. Thus the Fourier norm is submultiplicative.
For a $d$-edge half trace the Fourier norm is at most
**$2^{d-1}$**. Indeed it is in one fundamental product block of
dimension $2^d$ and has Haar norm $1/2$, so Schur orthogonality
gives $\|B\|_{\rm HS}=\sqrt{2^d}/2$ and the trace norm bound
follows. A consistently directed cycle attains it with half a cyclic
permutation. This upper bound remains valid under arbitrary inversions
without assuming that partial transpose preserves the trace norm.

Use an orthonormal invariant derivative frame on each SU(2). For two
blocks the multiplier for $\nabla_i f\cdot\nabla_i g$ has operator
norm at most $\sqrt{c_i c'_i}$ on their tensor product. Indeed the
row of generators on the first tensor factor and the column on the
second have operator norms $\sqrt{c_i}$ and $\sqrt{c'_i}$ by the
Casimir identity. This proof controls all entangled coefficients.
Write $\Gamma(S,f)=\sum_i\nabla_i S\cdot\nabla_i f$. Use two bounds
on any nonconstant gauge-invariant block,
$$
 \sum_i\sqrt{c_i}\le c_J/\sqrt3,\qquad
 \sqrt{c_i}\le c_J/\sqrt{27}.
$$
For the second, gauge invariance rules out any vertex of active degree
one by integration there. At four or more active edges
$c_J\ge c_i+9\ge6\sqrt{c_i}$. Three edges require a triangle with
all labels equal by the two-valent singlet rule. Hence
$c_J=3c_i$ there. Our graphs are simple.

Write $P_0$ for removal of the **Haar constant**. Counting products
that can still depend on a fixed link requires one input support to
contain it. Anchoring first one support and then the other and summing
the shared derivative link using the two bounds gives
$$
 \|L^{-1}P_0\Gamma(S,F)\|_*
 \le (2/9)\|S\|_*\|F\|_*,
 \qquad
 \|P_0\Gamma(S,f)\|_{\rm Fourier}
 \le (\|S\|_*/9)\|Lf\|_{\rm Fourier}.
$$
In the second bound sum over each block of $f$, using
$\sum_{J:i\in X_J}\sqrt{c_i}\|B_J(S)\|_1\le\|S\|_*/\sqrt{27}$
on the other side. This explains why the factor two occurs only
in the first bound. Output components supported away from a given
link may disappear without increasing either estimate.

Set $R=2\xi/15$ and $\beta=\xi/30$. The log ground state equation is
$$
 S=S_1+L^{-1}P_0\Gamma(S,S),\qquad S_1=L^{-1}P_0 U .
$$
The bound on the linear input is
$\|S_1\|_*\le\xi\max(16/300,128/1000)$, since an incident face
costs at most $2\tau g_d 2^{d-1}$ and $D$ counts it with weight
$d-1$. This estimate includes the two hexagons on Kelvin. The
map preserves the radius $R$ and its Lipschitz constant is at most
$4R/9<1$. At zero take $S=0$. The real solution has continuous
derivatives through order two by absolute summability and solves
$(L-U)e^S=\text{constant}\cdot e^S$ by the product rule. Strict
positivity identifies the true vacuum, which is smooth by elliptic
regularity. There is no normalization by a truncated vacuum energy.

Conjugating by this ground vector and passing to functions modulo
constants gives the excitation operator
$$
 L+B,\qquad Bf=-2P_0\Gamma(S,f),\qquad
 \|Bf\|_{\rm Fourier}\le\beta\|Lf\|_{\rm Fourier}.
$$
This is a spectral coordinate change at each finite volume only.
The physical norm will be recovered separately. Every nonzero-energy
eigenvector divided by the ground vector is smooth. Its nonconstant
part has finite Fourier kinetic norm by Sobolev estimates at fixed
finite dimension, or repeated integration by parts in all factors.
Thus no physical eigenvalue can be missed. For its representative
$f$ and dimensionless energy $z$,
$\|(L-z)f\|_{\rm Fourier}\le\beta\|Lf\|_{\rm Fourier}$.
Every such energy belongs to a relative $\beta$ neighborhood of
some allowed free eigenvalue. This uses the discrete free spectrum
and $\beta<1$, without self-adjointness of the coordinate matrix.

### 5. Short cycles and the first correction

The free energy of a block in these units is $c_J$. At a two-valent
vertex the two spins must coincide and the singlet has multiplicity
one. Fundamental labels around a shortest simple loop therefore
give one half trace per support. Fundamental supports have even
degree at every vertex by central signs. Larger labels cost at
least eight per such link. On a triangle they must all agree,
and on four or more edges with one larger label the cost is at
least 17. In Kelvin a four-edge active set must be a cycle so a
larger label there costs at least 32. Five or more edges with
a larger label cost at least 20.

To check the Kelvin short cycles, reduce each coordinate modulo four
and fold its residue to $0,1,2$ by reflection. The three results
are a permutation of $(0,1,2)$, and traversing an edge transposes
two entries. This is a bipartition, including periodic seams.
A four-step loop lifts without winding since one step changes each
coordinate by at most one and the period is at least eight.
At $(0,1,2)$ the neighbors are $(0,2,1),(0,2,3),(\pm1,0,2)$.
Among pairs the only common neighbors other than the start are
$(0,3,2)$ for the first pair and $(0,-1,2)$ for the last pair,
by the same nearest-link rule. These give exactly the two incident
squares. Translations and signed permutations exhaust vertices.
Every edge is on just one square. The six square orbits of the
conventional translation lattice are free, as seen from their
centers on axial pairs of Voronoi sites. Thus $e=12$ and the rest
starts at least at 18.

On cubes four steps close locally only as a square without backtracking.
At $n=3$ straight three-step windings are the shortest loops.
At $n=4$ straight four-step windings supplement the squares. Indeed
an odd displacement of three in one coordinate cannot be the sole
winding in four steps. Distinct shortest loops share at most one
edge, and at most five shortest loops use any one edge. These counts
give the remaining rows of the table. All first ranks persist by
continuity along the segment of scaled potentials from zero. The
relative neighborhoods are disjoint across the first gap and bounded
perturbations at fixed volume give norm-resolvent continuity. This
also preserves each translation multiplicity, without choosing
an individual vector at a crossing.

Write $P$ for the free first-block projection, $Q_1=1-P$ on the
nonconstant quotient. These are Fourier coordinate restrictions.
The linear part $B_1$ from $S_1$ satisfies $PB_1P=0$. On every link
a derivative preserves parity under sign reversal. A nonzero
entry would require the symmetric difference of two shortest
supports to be a single face. On Kelvin distinct squares have
eight edges in their difference, and equal ones give the empty set.
On cubes distinct shortest squares or four-windings give at least
six, while distinct three-windings are disjoint. No such term survives.
Consequently
$$
 \|(B-B_1)f\|_{\rm Fourier}\le
 (2R/9)^2\|Lf\|_{\rm Fourier}\le\beta^2\|Lf\|_{\rm Fourier}.
$$
For a first-band eigenvalue $z$ the high-coordinate equation gives
$$
 \big(1-\beta-e(1+\beta)/h\big)\|LQ_1 f\|_{\rm Fourier}
 \le \beta e\|Pf\|_{\rm Fourier}.
$$
The prefactor is positive, so $Pf\ne0$. Substitution in the low
equation gives
$$
 |z/e-1|\le\beta^2\left(1+\frac1{1-\beta-e(1+\beta)/h}\right).
$$
Using the endpoint value of $\beta$ only inside the parentheses
gives the three rational coefficients in the table. In particular
the free value at zero coupling has the original scale $e/(2\tau)$.

### 6. Physical visibility for every linear combination

Let $\nu$ be the true vacuum law at finite volume and continuous
time. The dimensionless self-adjoint generator on functions in this
law is $\mathcal L=L-2\Gamma(S,\cdot)$, with no projection here.
Integration by parts gives the form $\mathcal E(f)=\|\nabla f\|^2_{L^2(\nu)}$.
For all shortest loops of length $d=e/3$ let
$f=\sum_\ell a_\ell(W_\ell-\nu W_\ell)$ with arbitrary complex
coefficients. Then
$$
 \mathcal E(f)\ge(3d/8)\sum_\ell|a_\ell|^2 .
$$
Indeed for a fixed edge differentiate only its incident shortest
loops. They have pairwise disjoint remaining edges. Choose one other
link from each and apply the Haar lower bound to the squared norm
of this derivative sum. At most five replacements are needed and
$(15/16)^{10}>1/2$. The cross terms vanish under replacement and each
individual mean squared gradient is $3/4$, since the face is a unit
linear coordinate in the differentiated variable and averaging the
other link makes its coefficient uniform. Sum over the $d$ edges.
The replacement inequalities pass by continuity to the finite-volume
time limit.

Here we detail a bound on the derivative of the drift. Use ordered
left-invariant derivatives throughout, so no commuting of two
derivatives on the same link is presumed. At each configuration
the matrix of second derivatives of $S$ has norm at most $R$ on
the orthogonal sum of link tangent spaces. For two real test
vectors $v,w$ the contribution of one representation block is at
most
$$
 \|B_J(S)\|_1\,c_J
 \left(\sum_{i\in X_J}|v_i|^2\right)^{1/2}
 \left(\sum_{i\in X_J}|w_i|^2\right)^{1/2}.
$$
Apply the generator bound $\sqrt{c_i}$ for each directional derivative
and Cauchy–Schwarz, then sum by another Cauchy–Schwarz and the
definition of the anchored norm. The real matrix has the same
complex operator norm. Also $|\nabla_i S|\le R/\sqrt{27}$ by
the single-edge bound. For one shortest loop every ordered pair
of link derivatives in unit directions has absolute value at most
one by norm preservation of quaternion products, including two
derivatives of the same link. Thus at an output link the contribution
of that loop to the second derivative of $f$ contracted with
$\nabla S$ has norm at most $|a_\ell|dR/\sqrt{27}$. Summing squares
over output links using multiplicity at most five gives
$5d^3 R^2\sum|a_\ell|^2/27$, since a loop uses $d$ output links.
Dividing by the form lower bound gives a norm ratio at most
$R\sqrt{5d^2\cdot8/81}<47R/16$. Consequently
$$
 \mathcal E((\mathcal L-e)f)^{1/2}
 \le 2(1+47/16)R\,\mathcal E(f)^{1/2}
 \le (21/20)\,\mathcal E(f)^{1/2}.
$$
Here $(L-e)f$ is constant, so its gradient vanishes.

If $\Pi$ is the **orthogonal** first-band projection in $L^2(\nu)$,
the next energies are at least $h(1-\beta)$ and
$h(1-\beta)-e\ge5/2$. The last estimate weights the spectral
residual by energy. The high part therefore carries at most
$[(21/20)/(5/2)]^2$ of the form. Divide the remaining form by
the first band upper endpoint to obtain
$$
 \|\Pi f\|^2\ge
 \frac{1-[(21/20)/(5/2)]^2}{8(1+1/100)}
 \sum_\ell|a_\ell|^2>\frac1{10}\sum_\ell|a_\ell|^2
$$
for nonzero coefficients. This lower bound and the rank count show
that these projected loops span the whole finite-volume band. It
would be insufficient to check one diagonal entry per orbit.

### 7. Spectral edge in infinite volume

Now take Kelvin $n\ge2$ or cubes $n\ge5$. Choose one square per
translation orbit as a representative, with $r=6$ or $3$ respectively.
Use conventional cell translations, without reducing by further
lattice symmetries. The character $p$ has components $2\pi k/n$.
Use the $r$ centered sums with phase $e^{ip\cdot x}$ and factor
$n^{-3/2}$ over cells $x$. At zero coupling their projected rank
is $r$ and the same holds at every allowed coupling. Section 6
therefore applies to each momentum, with its constant unchanged.

In units $1/(2\tau)$ consider the positive matrix spectral measure
of $T_*=\exp(-\mathcal L)$ on these $r$ probes, corresponding to
physical duration $2\tau$. Each integer moment is a spatial Fourier
sum of connected correlations with that many time steps. We verify
uniform summability. For two bounded local loops separated by periodic
cell distance $l$ in the maximum norm, put the first in a rectangle
whose spatial enlargement excludes the other. It can take at least
$c_0l-c_1$ coface moves to leave this rectangle for fixed $c_0>0$
and finite $c_1$, since each move changes a cell address by only a
bounded amount. For example use a ball of radius $\lfloor l/3\rfloor$
around the first support with a fixed margin for its cells. The
conditional mean oscillation bound of section 2, with time ends
receding arbitrarily far, bounds the covariance by a constant times
$2^{-c_0l}$, uniformly in time, mesh and torus. This follows by
subtracting the unconditional mean inside the expectation against
the second observation. The continuous-time limit inherits the bound.
At most a constant times $(1+l)^2$ cells have this distance.

Local convergence and this tail bound give convergence of every
matrix moment whenever allowed $p_n\to p$. They also give continuity
of the limiting moments on the conventional momentum torus. Uniform
mass bounds and polynomial approximation on $[0,1]$ give the same
for every continuous scalar test of $T_*$. Choose a continuous cutoff
$\chi$ one on the exponential image of the first band and zero at
one and on $[0,\exp(-h(1-\beta))]$. Use the spectral support just
proved, with $h=18$ or 15. With $dM$ denoting the matrix measure set
$$
 W=\int\chi\,dM,\quad Z=\int x\chi(x)\,dM(x),\qquad
 B=W^{-1/2}ZW^{-1/2}.
$$
Then $W\ge I/10$. At finite $n$, normalizing the projected probes by
$W^{-1/2}$ gives a unitary onto the first band in that character.
Thus $B$ gives all its eigenvalues in the exponential variable.
The identity
$\int g\chi\,dM=W^{1/2}g(B)W^{1/2}$ for continuous $g$
passes to the limit. Eigenvalues remain bounded away from zero
in this band. Apply $-\log/(2\tau)$ and order them to obtain
continuous energies, including at crossings. Opposite momenta give
complex conjugate matrices. Different cell origins give diagonal
phase changes of basis and preserve energies. The finite grids fill
the momentum torus. Subsequence compactness and approximation of a
minimizer therefore give convergence of the finite minima to
$m=\min_p E_1(p)$.

For any local invariant test pass the bound with the actual
$\Delta_n$ in its centered covariance to the infinite row, obtaining
a gap of at least $m$ by density. Conversely the sum over $r$ local
square spectral measures is the normalized momentum average of
$\operatorname{Tr}dM_p$. This follows for every polynomial by finite
Fourier inversion and the convergent Fourier sums, then for every
continuous test by uniform approximation. Every neighborhood of the
minimum contains first-band weight on a nonempty open set of momenta,
by continuity of the top eigenvalue of $B$ and $W\ge I/10$.
A nonnegative continuous cutoff there gives positive local spectral
mass. Hence the physical gap is at most $m$, proving equality.
There is also no extra spectrum in the open separating interval.
For each centered local invariant, continuous spectral tests of
$T_*$ supported there vanish by the finite bounds and moment
convergence, and these vectors are dense. This argument does not
interchange the large-volume and long-time limits of amplitudes.

## Adopted results

The earlier physical-time estimate survives the checks. We retained
the Wilson setup, the sphere input after checking its reduction,
and the trace and moment constructions. The comparison with two
copies, the shorter block, the independent spectral compactness
argument, the explicit continuous-time estimates in the invariant
Fourier algebra and the physical form bound establish the indicated
scope. The [finite checker](../checks/kelvin_audit.py) uses the
previous geometry module. It separately enumerates short cycles,
tests center parity, the two-ended conditioning and arithmetic of
the estimates, including the loss from dropping a source. Its
three-state chain is a control for bridge arithmetic only.

## Limits and pending checks

The convergence of the spectral edge is proved for the continuous-time
Hamiltonians as spatial volume grows. Joint convergence for local
observations alone would not imply convergence of the discrete-time
spectral edges along arbitrary double sequences. The interval for each
graph is an enclosure. The intervals do not imply equality between models. We have not
proved nonconstant dispersion or the location of its minimum in this
regime. No spatial continuum, scale calibration, microscopic derivation,
confinement or four-dimensional mass-gap conclusion follows. The
arguments and checks are internal. Independent review is welcome.
