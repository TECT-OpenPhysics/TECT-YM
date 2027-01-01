# When two initially commuting Kelvin loops cease to commute

A square and a hexagon can respond to a difference between two
transverse velocities. The first coefficient is a squared eigenvalue
difference. Neither movement of the sampling points alone nor a
common change of local frames produces it. We derive this diagnostic
and a separate test on two translated squares. The latter distinguishes
a class of coherent fields from a finite Wilson law even when the first
test is strictly positive.

## Sources and scope

* [Sjoqvist, Kult and Aberg, Eqs. (22)-(23)](https://arxiv.org/pdf/quant-ph/0607198#page=4)
  give ordered unitary factors and the change of frames. We use
  overlaps in the opposite transport direction, multiplied in path
  order. Adjoints reverse the convention without changing the norm
  used below.
* [Gawlik and Leok, Eq. (66)](https://arxiv.org/pdf/1608.04491#page=17)
  derive a Lyapunov equation for the polar derivative. We recover
  the needed case by differentiating the unitarity equations.
* [Nahum and Chalker, Fig. 3](https://arxiv.org/pdf/1112.4818#page=6)
  discuss the edges of body-centered Voronoi cells. We use the
  [one-box geometry and polar rule](near-plane.md), including
  identification of vertices, and the [finite Wilson convention](kelvin-cells.md).
  The same geometry supports different dynamics.
* [Feola and Iandoli, Section 1](https://arxiv.org/pdf/2003.04815#page=1)
  and [Iandoli, Theorem 1.1](https://arxiv.org/pdf/2309.06117#page=2)
  address local evolution for second-order quasilinear Hamiltonian
  equations. Our sufficient smoothness argument below uses a
  constant fourth-order principal part and a lower-order
  variational perturbation on a fixed torus. We do not transfer
  those well-posedness theorems.

We check the ordered product directly and assume an explicit tangent
law before interpreting its coefficient. Neither a basis of physical
states nor a connection is deduced from the shape of a cell. All times
below refer to the evolution used to supply the states. No identification
of this time with a Euclidean transfer step is made.

## Verification

### The two paths

Take torus angles $\theta\in(\mathbb R/2\pi\mathbb Z)^3$.
The entries in the table are in units $\pi/2$ and are reduced
modulo four when sampling. Both paths start with $AB$.

| Vertex | Coordinates | Initial transverse label |
|---|---|---|
| A | $(-2,-1,0)$ | $0$ |
| B | $(-2,0,-1)$ | $e_1$ |
| G | $(-2,1,0)$ | $e_2$ |
| H | $(-2,0,1)$ | $e_2$ |
| U | $(-1,0,-2)$ | $0$ |
| D | $(0,-1,-2)$ | $e_2$ |
| C | $(0,-2,-1)$ | $e_2$ |
| V | $(-1,-2,0)$ | $0$ |

Use the square $ABGH$ and hexagon $ABUDCV$, both closed back
to $A$. Initial labels may agree at distinct points. Their velocities
need not agree. Set
$$
 k(u)=(1+2\cos u+\cos 2u)/4,\qquad
 H_T(\theta)=\sum_{b\in T}\prod_{j=1}^3 k(\theta_j-\pi b_j/2).
$$
Use the sets
$$
 T_1=\{(0,2,1),(2,0,3)\},\qquad
 T_2=\{(0,2,3),(2,0,1),(0,3,2),(2,1,0)\}.
$$
The real two-vector $X=(H_{T_1},H_{T_2})^T$ gives exactly the table
by cardinal interpolation. Both sets are invariant under the common
half shift. Define
$$
 N=-\sum_j\partial_{\theta_j}^2,\qquad
 D_0=-4\left(\sum_j\partial_{\theta_j}\right)^2 .
$$

For each point choose a ray with coordinates $(z_1,z_2,1)$.
Let $S$ be an orthonormal two-frame of its complex orthogonal
complement. Each edge carries the unitary polar factor of
$S_j^*S_k$. Require full rank. Take the square and hexagon products
$P,R$ and define
$$
 C=PR-RP,\qquad F=\|C\|_F^2/8.
$$
Their common starting frame conjugates both products. Unit phases
on either product cancel out of $F$. In particular no determinant
square root is needed. Reversing one path gives the same norm since
$[P^{-1},R]=-P^{-1}[P,R]P^{-1}$. The scalar $F$ lies in $[0,1]$.

### A coefficient determined by the velocity

At time zero take $z(\theta)=\delta X(\theta)$ with small
$\delta>0$. Suppose the ray in a fixed chart has $C^2$ time norm
$O(\delta)$ along the eight moving sites near zero. For the initial
imaginary velocity assume
$$
 \operatorname{Im}\dot z =
 \delta\{w+L X+c_1 N X+c_2 N^2 X+c_3 D_0X-M N X\}+O(\delta^2).
 \tag{1}
$$
Here $w$ is a real constant vector, $L$ any constant real matrix,
$c_j$ real scalars and $M$ a real symmetric two by two matrix with
eigenvalues $\lambda_1,\lambda_2$. The real velocity is unrestricted
within the stated norm. One may add to (1) any term whose two
sample differences below vanish. A change of sampling sites with
bounded speed adds only real velocity initially. We will prove
$$
 F(\tau)=\delta^8\tau^2
 \left(\frac{(\lambda_1-\lambda_2)^2}{64}
          +O(\delta+|\tau|)\right).
 \tag{2}
$$
The constants are uniform if the preceding bounds are uniform.
The initial hexagon is exactly identity. The nontrivial sections
of its word have the form of a retracing segment or a step between
identical rays. This uses the full matrix product at zero.

For the derivation take
$$
 S(z)=\binom{I}{-z^*}(I+zz^*)^{-1/2}.
$$
If $A=UH$ with $H>0$ and $U$ unitary, differentiate $U^*A=H$
and take the skew part. The skew generator $Y=U^*\dot U$ solves
$HY+YH=U^*\dot A-\dot A^*U$. At identity it is just the skew
part of $\dot A$. Expanding the two frames gives
$$
 U_{jk}=I+\tfrac12(z_jz_k^*-z_kz_j^*)+O(\delta^4).
$$
Indeed the quadratic Gram corrections are Hermitian. The same order
holds for the first two time derivatives of the remainder by the
chart bound and the smooth even expansion. Each loop through
quadratic order therefore contributes its signed matrix area. With
$J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$
the initial square is $I+\delta^2J/2+O(\delta^4)$.

For any real vector function $Y$ put
$$
 B(Y)=\sum_{j\in ABUDCV}Y_j(X_{j+1}-X_{j-1})^T
   =[Y_A-Y_U,\ Y_U+Y_D-Y_C-Y_V].
$$
Indices in the sum follow the cyclic word.
If $\operatorname{Im}\dot z=\delta Y+O(\delta^2)$, the imaginary part of the hexagon
derivative is $\delta^2\operatorname{Sym} B(Y)+O(\delta^3)$
where $\operatorname{Sym} B=(B+B^T)/2$. Every real part of the
quadratic derivative is skew and thus proportional to $J$. In fact
moving any sites alone while retaining these real rays gives real
orthogonal transports in real frames, all close to identity and
hence proper rotations in two dimensions. Their based products
commute. No assumption of zero site velocity is needed.

Direct substitution yields
$$
 B(1)=0,\quad B(X)=0,\quad B(NX)=-J/2,\quad
 B(N^2X)=-5J,\quad B(D_0X)=0.
$$
Here the first equality means constant input in each component.
For example the first and second components of $NX$ in hexagon
order are $(0,9,0,0,1,0)/2$ and $(1,1,0,9,9,0)/2$.
One route uses the derivatives of $k$ at four angles. Another sums
frequencies $n_j=-2,\ldots,2$ with one-dimensional coefficients
$1/8,1/4,1/4,1/4,1/8$. The symbols are respectively
$1,|n|^2,|n|^4,4(\sum n_j)^2$. Both routes are included in the checks.

Only $\operatorname{Sym}(MJ/2)$ remains. Writing
$M_0=M-\operatorname{tr}(M)I/2$ gives
$$
 \dot C(0)= i\delta^4[J/2,(MJ-JM)/4]+O(\delta^5)
           = i\delta^4 M_0/2+O(\delta^5).
$$
This is a common-frame formula. Differentiating a simultaneous
conjugation introduces no additional term at $C(0)=0$.
Since $\|M_0\|_F^2=(\lambda_1-\lambda_2)^2/2$ and
$\ddot C=O(\delta^4)$ by the loop expansion, (2) follows.
Thus a nonzero eigenvalue difference gives a strict lower bound
on a whole small time interval. An isotropic $M$ suppresses this
coefficient only. It does not force commutation at higher order.

### Keeping initial rays fixed while changing a carrier

Replace $D_0$ in (1) by $D_\sigma=-4(\sigma\cdot\nabla_\theta)^2$,
$\sigma_j=\pm1$. This is the directional term in the even part
of a shifted fourth-order dispersion. Indeed, averaging
$|n+\sigma|^4$ and $|n-\sigma|^4$ and subtracting $|\sigma|^4$
gives $|n|^4+6|n|^2+4(n\cdot\sigma)^2$. An odd part acting on
a real modulation contributes only real velocity after multiplication
by $-i$. Set $T_\sigma=B(D_\sigma X)$. The same two differentiations
as before give the following complete table up to simultaneous
reversal.

| Direction | First row | Second row |
|---|---|---|
| $+++$ | $(0,0)$ | $(0,0)$ |
| $-++$ | $(4,-8)$ | $(0,0)$ |
| $+-+$ | $(-4,4)$ | $(8,-8)$ |
| $++-$ | $(0,-4)$ | $(0,8)$ |

For any real matrix $T$ write
$q(T)=(T_{11}-T_{22},T_{12}+T_{21})$. With
$S=\operatorname{Sym}(MJ/2+c_3 T_\sigma)$ the leading term of
$\dot C$ is now $i\delta^4[J/2,S]$. Squaring gives the coefficient
$
 \frac{|q(S)|^2}{16},\qquad |q(MJ/2)|=|\lambda_1-\lambda_2|/2.
$
For example with zero response matrix and $c_3=1$, the first
two coefficients are zero and five. With a common $M$ and $c_3$,
a sufficient condition for the second coefficient to be strictly
larger is $\sqrt{80}|c_3|>|\lambda_1-\lambda_2|$ by the reverse
triangle inequality.

The scalar phase of a field can carry such a direction even though
the ray discards it identically. Every component of $X$ is invariant
under reflection in the first coordinate. If the rest of the initial
envelope has this mirror and the evolution is reflection equivariant,
the reflected carrier reproduces the reflected solution. The square
is fixed under this reflection on the torus. The labeled hexagon is
sent to a different hexagon. Thus a comparison at the *same* labeled
paths can distinguish the two states. Reflecting both the paths
and the fields must instead give identical measurements. This is
a directional test and gives no separation of unlabelled ensembles
averaged over all such symmetries.

### Sufficient smoothness on a fixed box

We give details of one way to justify uniformity in (2). This
auxiliary statement is for smooth, prepared data. It has no
large-volume quantifier. Use real coordinates for a vector field
$u$ and a second field $b$ on the three-torus. Let $\mathcal J$
be a constant orthogonal complex structure acting separately on
the two fields. Project orthogonally onto Fourier boxes of sizes
$K$ and $2K$, respectively, writing $\Pi_K$ for the combined
projection. Consider
$$
 Z_t=\mathcal J\Pi_K\nabla H(Z),\quad Z=(u,b),\qquad
 H=\tfrac12\langle u,(\alpha N^2+\beta N)u\rangle+
 \int [V(u,b)+\tfrac12\sum_j\langle\partial_j u,
 G(u)\partial_j u\rangle].
$$
Take $\alpha>0$, $\beta$ real, $G$ smooth symmetric and $V$
smooth on the relevant bounded sets, with normalized spatial
pairing throughout. The second field has no spatial derivatives
in the energy. A dot or subscript $t$ here means differentiation
in the supplied time variable. Assume smooth initial data with
uniformly bounded $H^{14}$ norms, for example a bounded family
of fixed finite Fourier support. The vector and second field
coefficients are fixed. In this paragraph all Sobolev norms
are spatial and inhomogeneous.

There is a common local interval on which $Z$ stays bounded in
$H^{14}$, with time derivatives of orders $j=1,2,3$ bounded
in $H^{14-4j}$. Here and below a finite-dimensional solution
can be continued as long as it stays bounded. For clarity we
give the energy estimates, including the derivative count.

1. Bootstrap on a bounded $H^{14}$ ball. Direct differentiation
   gives the stated bounds on the derivatives within the ball.
   The non-principal part of the vector gradient has order at most
   two, affine in second derivatives with coefficients smooth in
   $u$, plus terms quadratic in first derivatives and a potential.
   The gradient in $b$ has order zero. All products in the estimates
   use $H^s$ as an algebra for $s\ge2$ in three dimensions and
   smooth composition on bounded ranges. The projections have
   norm at most one on each such space.
2. Let $A=H''(Z)$. The quadratic form of $A+cI$ is comparable to
   $\|v\|_{H^2}^2+\|d\|_2^2$ on pairs $(v,d)$ for sufficiently
   large fixed $c$. Only the fourth-order principal operator on $v$
   contributes two derivatives to each slot. Use one-derivative
   interpolation and a shift for all lower terms. The bounds and
   the shift here need only a bound for $Z$ in $H^6$.
   The differentiated form $A_t$ is bounded in this energy norm
   when $Z_t$ is bounded in $H^6$. The shift is only for estimates.
3. With $Y=\partial_t^3 Z$ one has
   $Y_t=\mathcal J\Pi_K(AY+T)$, where $T$ consists of three
   terms with first and second time derivatives paired and a
   term with three first time derivatives in the differentiated
   gradient. Thus $T$ is bounded in $H^2$ even in the vector
   slot. In the derivative of $\langle Y,(A+cI)Y\rangle$ the
   leading pairing $\langle\Pi_K AY,\mathcal J\Pi_K AY\rangle$
   vanishes. The shift term against $\mathcal J\Pi_K AY$ is
   bounded by the form norm squared since $\mathcal J$ preserves
   that norm up to constants. Pair $T$ through the form against
   $\mathcal J\Pi_K T$. This bounds the derivative of the energy
   by a constant on the bootstrap ball, without any inverse power
   of the mesh. The $H^{14}$ norm of $b$ is bounded directly by
   integrating its order-zero equation.
4. To close the bootstrap without a circular choice of ball, first
   restrict $\|Z\|_{H^6}$ to one plus its initial bound. For any
   proposed larger $H^{14}$ ball this is maintained for a short
   time by integrating $Z_t$. Use the shift of step 2 fixed by
   the low ball. The initial third-derivative energy and initial
   high norm of $b$ are bounded by initial data. Keep both below
   their respective initial bounds plus one for a short time depending on
   the proposed large ball. Now the bound on $u_{ttt}$ in $H^2$
   recovers $u_{tt}$ in $H^6$ by elliptic inversion of $\alpha N^2$,
   retaining its zero mode. The latter mode and the low norms of
   $u_{tt},u_t$ needed here can be bounded at the same time by
   integrating $u_{ttt}$ and $u_{tt}$ in $H^2$.
   In detail, the twice differentiated lower terms use at most
   $u_{tt}$ in $H^4$ (absorb by interpolation), $u_t$ in $H^4$
   and $b_t,b_{tt}$ in $H^2$. To control $u_t$ already in $H^6$
   first invert the once differentiated equation with $u_{tt}$
   in $H^2$ and absorb the lower $H^4$ norm of $u_t$.
   The needed $b$ derivatives follow from the order-zero equation.
   Now $u_t$ in $H^6$ gives $u$ in $H^{10}$ by the original
   equation, absorbing the lower $H^8$ norm. With $u_{tt}$ in
   $H^6$ the once differentiated equation gives $u_t$ in $H^{10}$
   and finally the original equation gives $u$ in $H^{14}$.
   In the last two steps use the $H^6$ and $H^{10}$ bounds already
   obtained for coefficients, absorbing the highest lower-order
   norm by interpolation. For example, in $H^{10}$ a product of
   $G(u)$ with $\partial^2 u$ uses the known $H^{10}$ norm of
   $G(u)$ and an $H^{12}$ norm of $u$. The quadratic gradient
   products use one high factor and one bounded low factor by
   Leibniz and Sobolev embedding. Thus the recovered bound depends
   only on initial and low bounds. Choose a larger bootstrap ball
   and then a sufficiently short common interval.
5. The same estimates for the difference from a fixed smooth
   reference trajectory give $O(\delta)$ in these norms for
   $O(\delta)$ initial differences in $H^{14}$, provided the
   reference and its time derivatives are uniformly smooth.
   To see the size control explicitly, write $W=Z-Z_*$,
   $Y=\partial_t^3 W$. The top linear term is $A(Z)Y$.
   The forcing has norm $H^2$ bounded by a constant times
   $\|W\|_{H^6}+\|W_t\|_{H^6}+\|W_{tt}\|_{H^4}$, using the high
   bounds of both solutions. As above, $W_t$ in $H^6$ is bounded
   by $W_{tt}$ in $H^2$ and $W$ in $H^6$, by elliptic inversion
   of the linearized equation with a source
   $(A(Z)-A(Z_*))Z_{*t}$. Then $W_{tt}$ in $H^6$ is bounded by
   the same quantities and the norm of $Y$ in $H^2$.
   Here the norm of the second component of $Y$ in $H^2$
   follows from the twice differentiated order-zero equation.
   The second components of $W_t,W_{tt}$ in $H^6$ also follow
   in this order. Consequently the shifted energy of $Y$ plus
   $\|W_{tt}\|_{H^2}^2+\|W\|_{H^6}^2$ satisfies a linear
   Gronwall bound. Integrate the second field difference in
   $H^{14}$ as well, using step 4 on differences to bound the
   first field in $H^{14}$ by these quantities and that second
   field norm. This proves the size control. In this use the
   reference solves every projection exactly, as a constant
   or a common carrier plane with its doubled partner does
   for phase-invariant equations that preserve that ansatz.
6. For a common smooth initial field and increasing cutoffs one
   can also take the limit. In the full equation the discarded
   gradient tail is $O(K^{-8})$ in $H^2$ by the $H^{10}$ bound
   on the gradient. Subtract two such equations and use the
   symmetric Hessian averaged on the line segment of the states.
   The same form estimate without projection gives a Cauchy
   bound in $C_t(H^2\times L^2)$, including the initial tails.
   Interpolate with the high bound to get convergence in $C_tH^{13}$
   of both fields, then in $C_t H^9$ and $C_t H^5$ for the first
   and second time derivatives by the equations and projected
   tails. The limit solves the unprojected classical equations
   locally and is unique in this regular class by the difference
   estimate. This is a smooth fixed-box limit only.

For sampling at moving extrema suppose the reference vector density
is constant in space and $(|u|^2-|u_*|^2)/\delta$ initially has two
isolated nondegenerate maxima with a uniform negative Hessian in
their neighborhoods and elsewhere either nonzero gradient or a
positive curvature direction, uniformly away from zero. The estimates
give uniform spatial $C^3$ bounds on the rescaled density with the
time derivatives needed for twice differentiating its gradient.
The implicit function theorem preserves the maxima with bounded
velocities and accelerations on a smaller common interval. If a
common half shift preserves the density, the two centers remain half
a box apart and their periodic Voronoi cells translate. A nonvanishing
reference with fixed ray then gives the stated chart estimates along
the paths. The limit of fields, sites and their time derivatives
through order two suffices to pass (2), including the time coefficient.

### How much symmetry does the calculation require?

The labeling can be obtained from smooth moving peaks. For example set
$X_j'=\cos\theta_j$ and
$
 f_\nu=X_1'X_2'+X_2'X_3'+X_3'X_1'
        +\nu(X_1'+X_2'+X_3').
$
For small $|\nu|$ the two aligned corners are still the only local
maxima by the strict saddle and maximum test in the preceding
[geometry calculation](near-plane.md). They have different
heights when $\nu\ne0$. For a small positive modulation $r$, the
density $(1+r f_\nu)^2(1+\delta^2 |X|^2)$ has the same sites if
$\delta/r$ stays bounded. Its gradient vanishes at the two corners
and the scaled perturbation of $2f_\nu$ in $C^2$ is small after
subtracting one and dividing by $r$. Moreover $Nf_\nu$ has constant
value $-2$ at all eight vertices since the cosine triple is always
a permutation of $(-1,0,1)$. Thus any constant vector times
$N f_\nu$ can be added to (1). A single cosine need not cancel.

For small shifts of the two maxima the vertices are obtained by
solving three independent perpendicular-bisector equations using
the same periodic images. In graph units the four nearest centers
at each vertex are at squared distance five, the next at thirteen,
and the determinant of the three difference vectors has magnitude
32. The signed permutations cover every vertex type. Centers
outside the enumerated range are farther by the coordinate bound.
Hence the vertices move smoothly as long as the two sites move
sufficiently little. There is no new type of vertex in an arbitrarily
small perturbation. Otherwise take a converging subsequence in a
periodic box. Its four nearest labels come from a bounded set and
must tie at a point of the original tiling. The only such ties are
the simple vertices already continued. Edges and their cyclic orders
are preserved by the same finite incidences. Thus a broken half
shift does not require a fixed-site approximation to (2).

### A different test of the probability law

Let $P'$ be the square obtained by translating $P$ by $(2,2,2)$.
The eight square sites are distinct on this one-box torus.
For a unitary loop put $W(P)=|\operatorname{tr}P/2|^2$.
If the half shift preserves the rays at all times, even up to
a common unitary, the two $W$ values agree exactly. This property
survives random translations, mixtures of these states and the
smooth limit. In a finite SU(2) Wilson slab of at least three rows,
condition on everything but one interior spatial link private to
$P$, including the vertical links. Keep the stationary endpoint
vectors. The same row law uses the original Perron denominator
and time step. Write $B$ for the sum of absolute incident weights
in the half-trace convention. The conditional density against
probability Haar is proportional to $\exp(\ell\cdot q)$ on
$S^3$ for a quaternion $q$, with $\rho=|\ell|\le B$ since each
face uses this link once. This holds also for the simple one-box
faces. Multiplying by the other edges or reversing the link just
rotates the Haar coordinates. Thus $W(P)$ is the square of a
coordinate and $W(P')$ is fixed.

Exact equality has conditional probability zero. In particular
the two-observable laws have total variation distance one in the
supremum-over-events convention. A bounded continuous comparison is
$$
 \mathbb E (W(P)-W(P'))^2\ \ge\
 \max\{e^{-2B}/16,\ (4+B)^{-2}\}.
 \tag{3}
$$
The first term follows by Haar domination and the coordinate
moments $1/4,1/8$ of orders two and four. For the other bound take
the measured coordinate as the first and rotate the remaining
coordinates to put $\ell$ in the first two. Expand the exponential
and integrate out signs. Conditional on exponents $2j,2(n-j)$,
the squared coordinate has a beta law with parameters
$1/2+j,3/2+n-j$, by the Dirichlet law of squared Haar coordinates
(obtained by normalizing four independent standard Gaussians).
For $S=2+n$ its variance is at least $1/(4S^2)$ since the
parameter product is at least $(S-1/2)/2\ge(S+1)/4$.
Rotational invariance or the same Dirichlet moments give total
degree weights proportional to $(\rho/2)^{2n}/(n!(n+1)!)$.
Their recurrence gives $\mathbb E[n(n+1)]=\rho^2/4$. Jensen
and $\mathbb E n\le B/2$ give (3). Conditional variance bounds
the conditional squared difference for any fixed second value.
No factorization of the interacting measure is used. The proof
also works on a cubic graph for any pair of simple squares with
a private edge, without imposing an extra half-shift law on that
model. The one-box cubic quotient is not used.

Even when the half shift is lost there is a stable, weaker
distinction for the whole near-constant chart. Each face matrix
in that frame differs from identity by $O(\delta^2)$. For unitaries
with eigenangles $\alpha,\beta$ one has
$1-W=\sin^2((\alpha-\beta)/2)=O(\delta^4)$. Thus the squared
difference in (3) is $O(\delta^8)$, uniformly over a short
interval for any family with the common bounds. This excludes
even mixtures confined to a sufficiently small such neighborhood
at fixed $B$. No equality of the two samples is asserted in
the broken case.

There is also a test of dynamical sufficiency. Suppose two
preparations give the same complete initial ray field and sites,
hence identical polar links in the same frames. Assume (1) with
different limiting coefficients, including the signed variant. If the initial rays and
sites agree for each small $\delta$, the expansion separates the later
commutators in a common sufficiently short punctured interval.
No deterministic rule on the initial configuration alone predicts
both, and no single transition kernel from that configuration
agrees with both individual point-mass output laws. This does not
exclude an effective kernel for a specified mixture of hidden
states. The statement concerns exact prediction for each input.

## Adopted results

Formula (2) identifies an onset criterion for the specified normal
velocity. Formula (3) is a separate law obstruction that can hold
at the same time. The distinction is between a local order test
and two observations of the same configuration at different sites.

Run `python -B checks/loop_onset.py` with Python 3.11+
and the standard library. The checks compare local differentiation
with Fourier sums, 125 exact symmetric matrix examples with the
commutator formula, and 12 floating-point full polar comparisons
with frame and reversal controls. They include the isotropic
cancellation, all eight signed carriers, cardinal moments and the translated pair. The
general dynamical and measure estimates are analytic.

## Limits and pending checks

The projected prescription is supplied. Existence of an underlying
probability law on physical gauge fields is a separate question.
A coherent preparation is a restricted family and need not be
typical. No implication for all microscopic states, long times,
weak-data uniqueness, a continuum quantum gauge theory, a mass
gap or priority is claimed. Independent review of the analytic
arguments is pending.
