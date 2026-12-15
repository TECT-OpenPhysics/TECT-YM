# Adversarial check of the Wilson plaquette band

## 1. Scope, tests and result

This is a second internal derivation of the upper band result.
The common inputs are the Wilson row, the stationary contraction,
local thermodynamic limit and the summability
argument of the fluctuation audit. We do not
assume any positive-coupling band estimate or overlap estimate.
We test the following possible failures separately.

* A short winding or a disconnected graph could change the free rank.
* A local expansion could count arbitrary spectator links, or lose
  control of entangled tensors or complex parameters.
* A quotient could preserve eigenvalues while distorting physical
  weights, or normalize by the wrong eigenvalue.
* The branch seen at long time could disappear at infinite volume.

Use continuous SU(2) on a three-dimensional periodic cubic row of
side $N\ge2$, $V=N^3$ sites and normalized product Haar measure.
Time is two-sided, Euclidean, with one step of duration $a>0$.
For an elementary spatial face use the fundamental half trace $P_f$.
Let $U_i$ sum it over all sites in orientation $i$, $U=\sum_i U_i$,
and $G=\sum_i u_i U_i$ for any real unit vector $u$.
Write

$$
 A(x,y)=z(t)^{-3V}\exp(t\sum_e x_e\cdot y_e),\quad
 z(t)=\int_{S^3}e^{t x_0}dx,\quad M=e^{sU/2},\quad
 K=MAM,\quad L=K/\lambda_0(K).
$$

The dot product is on unit quaternions. Write $h$ for the positive
Haar-unit Perron function of $K$, $m=\langle h,Gh\rangle$ and
$\psi_G=(G-m)h/\sqrt V$. Set $S_G(n)=\langle\psi_G,L^n\psi_G\rangle$,
with the volume implicit. The physical sector is gauge invariant,
translation invariant and even under all three center sheets.
The vacuum line is removed for spectral statements. For $N\ge5$
we can drop the sheet restriction. All claims below use

$$
 0<t\le13/10,\qquad 0\le s\le 2^{-62},\qquad
 k=z'(t)/z(t),\qquad b=k^4 .
$$

The scoped result survives. The band is separated from the rest by
at least $27b/64$. We also obtain the following stronger controls
on the **same** interval, with $\mathsf P$ the full physical band
projection and $w_G=\|\mathsf P\psi_G\|^2$.

$$
 |S_G(0)-1/4|,\quad |S_G(1)/b-1/4|\ \le 2^{43}s,\qquad
 1/4-2^{45}s\le w_G\le1/4+2^{43}s .
$$

For an individual orientation and $N\ge3$, the symmetric and
two-dimensional components have squared weights at least $2/25$
and $4/25$. Both labeled locations and weights converge. The
upper edge remains visible even at a crossing. At $N=2$ we claim
only the full projection estimate. The previously proved $15/16$
contraction on the larger stationary region is unchanged.

## 2. Reconstructing the free spectrum

### Tensor moments in place of a Fourier integral

The fundamental trace is $\chi_1=2x_0$. The symmetric powers of
the doublet have characters $\chi_d$ and dimensions $d+1$.
On diagonal matrices the weights are $d,d-2,\ldots,-d$, so
$\chi_1\chi_d=\chi_{d+1}+\chi_{d-1}$, with $\chi_{-1}=0$.
Irreducibility also follows from the raising and lowering operators
connecting the distinct monomials in two variables. These
representations suffice: the doublet is self-dual, the recursion
decomposes its tensor powers, and their matrix coefficients span
the dense algebra of coordinate polynomials on the sphere.

In the $j$th power of $\chi_1$ the multiplicity of $\chi_d$ is
the number of nonnegative unit-step walks from 0 to $d$ in $j$
steps. For $j=d+2l$ reflection at the first visit to $-1$ gives
$\binom{j}{l}-\binom{j}{l-1}$. Other lengths have zero multiplicity.
Haar orthogonality and centrality give the scalar of the link
convolution by expanding the exponential and dividing by $d+1$.
Before division by $z$, this is

$$
 B_d=\sum_{l\ge0}\frac{(t/2)^{d+2l}}{l!(d+l+1)!}.
$$

The expansion is absolutely convergent, also after differentiation
on bounded parameter sets. Thus $z=B_0$, $z'=B_1$ and
$a_d=B_d/B_0=I_{d+1}(t)/I_1(t)$. For every $d\ge0$ termwise
comparison gives $B_{d+1}/B_d\le t/[2(d+2)]$. The series also
gives $B_0=4B_1/t+B_2$. Consequently $k\le13/40$ and

$$
 a_2/k^2=(B_2/B_1)(4/t+B_2/B_1)
 \le(4+t^2/6)/6<3/4 .
$$

On the row, for each assignment of nonnegative integer labels to
links take the product of these multipliers. At each vertex take
the singlets of the tensor product of its incident representations
(dual on one end). Their tensor product is the invariant space for
the assignment. Apply the three parity tests to the odd labels.
For translation invariants sum over each translation orbit with
coefficients fixed by its stabilizer. This describes all multiplicities,
including cases where intertwiners mix. Zero is included as an
accumulation point. The product kernel is compact and all its
multipliers are strictly positive for $t>0$.

### Low-support audit

A single occupied incident edge cannot give a singlet. If all
occupied labels are even, at least two links are needed, costing
at most $a_2^2\le9b/16$. If any label is odd, vertex parity
requires its odd support to lie in the cycle space over
$\mathbb F_2$. A sheet tests the parity of crossings of the
associated cut. Moving the cut changes it by a vertex coboundary,
so on gauge invariants the sign commutes with translation.

An even sheet signature makes every component of the total
integer winding vector even, for any Euler orientation.
A reduced circuit of length at most four that has zero lift
displacement is a square (opposing steps cannot immediately
retrace the same edge). With nonzero even displacement in units
of periods only four straight steps at period two fit, which
reuse edges. If the support decomposes into two shorter circuits,
both must be digons at period two, on distinct lines of the same
axis to cancel their signs. There are four lines per axis and
six unordered pairs. Their difference in the transverse binary
square is preserved by translation and takes three nonzero values.
Each yields one orbit per axis. Each bivalent loop gives one
singlet tensor up to scale. Its trace, or the product of traces
on disjoint loops, is fixed by the stabilizer. This last check
prevents counting an orbit that cancels in the average.
Squares have three orbits, even at period two where positive
links between the same vertices remain distinct.

These four-link graphs with every label one give $b$, with
translation rank 12 for $N=2$ and 3 otherwise. Additional links
cost at most a factor $k$ and a higher label on four occupied
links costs at most $a_2/k$. Both ratios are below $9/16$.
Without the sheets the fundamental windings have multipliers
$k^2,k^3,k^4$ at periods two, three and four, respectively.
At period five or larger even an unrestricted winding needs
at least five links. The restriction really matters below five.

## 3. Testing the uniform complex neighborhood

Use the exact support projections from the two link projections
onto constants and their orthogonal complement. Write $c_X$ for
a tensor in the summand with nonempty support $X$. Its creation
operator $T_X=|c_X\rangle\langle 1_X|$ is extended by the identity
off $X$. Intersecting supports give zero product because a
constant bra kills the mean-zero factor of the other output.
Disjoint factors tensorize. Thus these operators commute and
positive-degree products of length above $3V$ vanish. With
$\Omega=1$, the unit constant coefficient chart

$$
 E(C)=\exp(\sum_X T_X)\Omega
$$

has the finite convolution logarithm as inverse. Evaluation on
$\Omega$ identifies the algebra linearly with row tensors, so
$E'(C)v=\exp(\sum_X T_X)\sum_X v_X$ gives a bounded bijection
onto the Haar mean-zero tangent hyperplane for fixed $N$.
No uniform Hilbert condition number is invoked. All symmetries
act by tensor isometries and link permutations preserving the
constant factors. Sheet and translation restrictions are imposed
on gauge invariants. On disjoint supports $A$ factorizes, giving
$AE(C)=E(\mathcal A C)$ where $\mathcal A$ acts support by support.

On translation-invariant arrays put

$$
 M_r(C)=V^{-1}\sum_X |X|r^{|X|}\|c_X\|_2,\qquad
 J_r(C)=r\partial_r M_r(C),\qquad Q=3/2.
$$

The norms $M_r$ are equivalent to the Hilbert norm for each
fixed $N$. For a fixed orientation each link sees the same sum of
$r^{|X|}\|c_X\|_2$ over incident sets. Summing over its $V$ translates
shows that sum is at most $M_r$, even with shorter support orbits.
Inserting one more size gives $J_r$. The free map from radius 1 to
radius 2 costs at most $2k\le13/20$. On the stated sector it costs
at most $16b$: use $(2k)^{|X|}$ for size at least four and $2^{|X|}a_2^2$
for smaller sizes. On that sector it costs at most $b$ at equal radii.

### Two local polynomials

For a single face $f$, let $T(f)$ sum just the creators meeting
it. In the conjugation of multiplication by $P_f$, all other
creators cancel exactly. Moreover $T(f)^5=0$. The only products
needed on the two sides of the face are therefore

$$
 \sum_{p,q=0}^4\frac{(-1)^p}{p!q!}T(f)^p P_f T(f)^q\Omega .
$$

A local product with two creators sharing an outside link vanishes,
including across the multiplication, which acts trivially there.
Otherwise the outside support is fixed to their outside union.
This follows by commuting the constant and mean-zero projections
on that link past the face. It does not require Schmidt rank one.
Each product has Hilbert norm bounded by the product of its creator
norms since $\|P_f\|_\infty\le1$. At most sixteen orthogonal exact
support outputs remain on the face. The **sum** of their norms
costs at most four times the product bound by Cauchy-Schwarz.
The output size is bounded by $4+\sum |X|$ and its weight by
$r^4\prod r^{|X|}$.

For a sum $G$ with $|u_i|\le1$ (including $U$), call the scalar
coefficient of the conjugated vector $Vg_G$ and its array part
$Y_G$. Summing the two local polynomials costs at most
$e^{4M_r}e^{4M_r}$. Marking one creator for its size on either
side costs at most $8J_r$ times this bound. There are $3V$ faces.
Thus

$$
 |g_G|\le3e^{8M_r},\qquad
 M_r(Y_G)\le12r^4 e^{8M_r}(4+8J_r).
$$

These estimates have no factor from the number of spectators,
representation dimensions or volume. In particular the looser
factor 48 of the first proof is safe.

### Radius and continuation

Solve $\dot C=Y_U(C)$, $\dot f=g_U(C)$, $f(0)=0$ to define
$\Phi_s(C_0),\phi_s(C_0)$. Differentiation verifies the identity
$e^{sU}E(C_0)=e^{V\phi_s(C_0)}E(\Phi_s(C_0))$.
Follow any complex ray for length $u\le2^{-18}$ with
$r=2-8192u$, starting at $M_2\le1/32$. As long as $M_r\le1/16$
the upper right derivative of $M_r$ is bounded by

$$
 1536+3072J_r-(8192/r)J_r\le1536 .
$$

This uses the triangle inequality also at vanishing components.
The gain $1536\,2^{-18}<1/32$ closes the estimate, and
$r\ge63/32>15/8$. At fixed volume the polynomial field is bounded
and Lipschitz on bounded balls, by finite multilinear estimates
even for infinite-dimensional links. To see single-valued joint
analyticity, solve on the real interval $[0,1]$ with right side
multiplied by the complex endpoint $s$. Picard iteration on
short subintervals is locally uniformly contractive in the
initial datum and endpoint. The bound continues the solutions
through 1 and their local analytic definitions agree by uniqueness.
All Cauchy estimates below can also use radii approached from within.

Since $\sup_{m\ge1}m(4/5)^m\le2$ (maximum at 4 and 5),
$J_Q\le2M_{15/8}$. Thus $M_Q(Y_G)\le12Q^4\cdot2\cdot5<640$.
For inputs of radius-2 norm at most $1/32$,

$$
 M_Q(\Phi_s-I)\le640|s|,\qquad |\phi_s|\le6|s|.
$$

Here the first bound is on the displacement at each input.
Cauchy on lines bounds its derivative from radius 2 to $Q$ by
$40960|s|$ at $M_2\le1/64$. Now set

$$
 F=\Phi_s\mathcal A,\qquad f=\phi_s\mathcal A,\qquad
 H=2^{-21},\qquad |s|\le H .
$$

On $M_1\le1/64$ the Lipschitz bound for $F$ is
$(1+40960H)13/20<3/4$, and $M_1(F(0))\le640H$.
Hence this ball is invariant with a unique fixed point $C_*$,
analytic by uniform iteration. In particular

$$
 M_1(C_*)\le2560|s|,\quad M_Q(C_*)\le4096|s|,\quad
 M_{15/8}(C_*)\le1/16 .
$$

The last two estimates follow by applying the flow to $\mathcal A C_*$.
The fixed point inherits all symmetries by iteration from zero.

## 4. Direct physical tangent and a graph test for isolation

Write $B=e^{sU}A=MKM^{-1}$. Then $BE(C)=e^{Vf(C)}E(F(C))$.
For real $s$, $K$ has a strictly positive continuous kernel on a
compact row and is positive semidefinite by the free multipliers.
Compactness and the strict inequality in the absolute-value
Rayleigh test for sign-changing functions give a simple top
line with a strictly positive vector. Its coefficient in
$M^{-1}\Omega$ is positive. Normalizing $B^j\Omega$ by its
constant coefficient and passing to the limit therefore gives

$$
 E(C_*)=cMh,\qquad c=\langle\Omega,Mh\rangle^{-1},\qquad
 e^{V f(C_*)}=\lambda_0(K).
$$

### A two-sided inverse

Set $R=I-|h\rangle\langle h|$, $D=F'(C_*)$, $Z=E'(C_*)$.
On the designated sector use

$$
 T v=c^{-1}R M^{-1}Zv,\qquad
 T^{-1}y=Z^{-1}\big(cMy-E(C_*)\langle\Omega,cMy\rangle\big)
 \quad(y\perp h).
$$

Since $E(C_*)$ has Haar mean one, the argument of $Z^{-1}$ has mean zero.
Applying $R$ kills the subtracted term after $M^{-1}$. Conversely
the other composition subtracts the unique multiple of $E(C_*)$
that restores Haar mean zero and hence returns $v$. The maps are
bounded inverses at fixed volume. Differentiation of $BE(C)$ gives
$TD=LT$ because $R$ kills the derivative of the scalar after applying
$M^{-1}$. In particular the relevant metric in coordinates is
$T^*T$ with the ordinary tangent Hilbert inner product. It need
not have a uniform condition number.

### Invariant graph decomposition

We work in the $M_Q$ norm. The derivative estimate, with smoothing
on its right, gives

$$
 D/b=\mathcal A/b+E,\qquad \|E\|\le\delta=655360|s|.
$$

Keep the factor $b$ until after restricting to the sector. In
particular $\|D/b\|<2$ throughout the complex disk $|s|\le H$.
For isolation use only $|s|\le2^{-31}$, so $\delta\le1/256$.
Split into the free band and its complement. Each projection has
norm at most one since it is orthogonal support by support and
preserves the constraints. The two free blocks are $I$ and $C$
with $\|C\|\le9/16$. Every perturbation block $E_{ij}$ costs at most
$\delta$. An invariant graph $(x,Xx)$ is obtained by solving

$$
 X=(I-C)^{-1}(E_{21}+E_{22}X-XE_{11}-XE_{12}X).
$$

For the other graph $(Yy,y)$ solve

$$
 Y=(-E_{12}-E_{11}Y+YE_{22}+YE_{21}Y)(I-C)^{-1}.
$$

Both maps take the ball of radius $r_0=1/32$ to itself and
contract there. Their respective size and Lipschitz bounds are

$$
 \frac{16}{7}\delta(1+r_0)^2<r_0,\qquad
 \frac{32}{7}\delta(1+r_0)<1 .
$$

Since $\|XY\|,\|YX\|<1$ the graphs are complementary, by solving
the two linear equations for their coordinates. Their restrictions
are similar to $I+E_{11}+E_{12}X$ and $C+E_{22}+E_{21}Y$.
Thus the first block differs from identity by at most
$\eta=2^{20}|s|$, and the second has norm at most $9/16+\eta$.
For $|s|\le2^{-31}$ we have $\eta<1/128$. At real physical
parameters similarity and positivity recover

$$
 \sigma_{\rm up}/b\subset[1-\eta,1+\eta],\qquad
 \sigma_{\rm low}/b\subset[0,73/128].
$$

No extra eigenvalues are hidden in a residual subspace. In the
physical Hilbert space the graphs become the orthogonal spectral
subspaces since the two spectra are disjoint and $L$ is self-adjoint.
The graph over the free upper block is equivariant by unique
iteration and has the same rank and symmetry type as that block.
The derivative estimate and graph proof recover the original gap
even if no branch inside the cluster can be separated.

## 5. Physical weight from two moments

We now work back on the larger disk $|s|\le H$. Only at real $s$
will a moment be interpreted as a physical inner product.

### Reconstruct the left normalization at one point

For real $s$ let $\ell(v)=\langle h,M^{-1}v\rangle$.
The function $p(C)=V^{-1}\log(\ell E(C)/c)$ is defined locally
at $C_*$, since the ratio there equals one. It obeys
$p(C)=f(C)-f(C_*)+p(F(C))$ by $\ell B=\lambda_0\ell$.
No lower bound on the size of its initial log neighborhood is needed.
Writing $\alpha=p'(C_*)$, $\beta=p''(C_*)$, both as complex
multilinear derivatives, gives

$$
 \alpha=f'+\alpha D,\qquad
 \beta=f''+\alpha F''+\beta(D\,\cdot,D\,\cdot)
$$

at the fixed point. Define their analytic continuations by these
linear equations, using the convergent geometric series in $D$ and
in precomposition by two copies of $D$. In radius-1 norms,
$\|D\|\le3/4$. On $M_1\le1/64$ Cauchy from $1/32$ gives
$\|f'\|\le384|s|$ and $\|F'-\mathcal A\|\le40960|s|$.
A further radius $1/128$ at $C_*$ bounds the respective second
derivatives by 128 times these estimates. Thus

$$
 \|\alpha\|\le1536|s|,\qquad
 \|\beta\|\le
 \frac{128(384+1536\cdot40960 H)}{1-9/16}|s|
 \le131072|s|.
$$

These estimates use only derivatives at the fixed point. In
particular a small overlap of a large-volume vacuum with the
constant vector does not enter the bound.

### Two insertions

Write $Y=Y_G(C_*)$, and let
$J(C)=\ell(G E(C))/(V\ell E(C))$ for real $s$ near the fixed
point. The identity $G E(C)=V g_G(C)E(C)+E'(C)Y_G(C)$ gives

$$
 j=J'(C_*)=g_G'+\beta(\cdot,Y)+\alpha Y_G'.
$$

This expression continues analytically. On $M_Q\le1/128$ one has
$J_1\le2M_Q$ (use $m(2/3)^m\le2$), hence $M_1(Y_G)<128$ and
$|g_G|\le6$. Since $M_Q(C_*)\le4096H=1/512$, Cauchy on a
radius $1/256$ gives, in the norm dual to $M_Q$,

$$
 \|j\|\le 6\cdot256+131072H\cdot128+
 1536H\cdot128\cdot256<2048 .
$$

At the fixed point $M_Q(Y)\le640$ by the stronger radius estimate.
For real parameters the explicit inverse calculation gives

$$
 TY=(G-m)h,\qquad
 jv=V^{-1}\langle (G-m)h,Tv\rangle .
$$

Indeed the scalar part of $G E(C_*)$ is removed by $R$ after
applying $M^{-1}$, and the quotient rule for $J$ subtracts the
physical mean. Thus $j D^n Y=S_G(n)$, including delay zero.
For the upper graph projection $\Pi$ along the other graph this
also gives $j\Pi Y=V^{-1}\langle TY,\mathsf P TY\rangle=w_G$.
Replacing this by a coordinate norm squared would be unjustified.

Only two scalar functions are needed to lower bound that weight:
$jY$ and $j(D/b)Y$. Both are analytic of modulus at most
$2048\cdot2\cdot640<2^{22}$ on $|s|\le H$. At zero they
both equal $1/4$. In fact different faces have distinct link
sets, so cross integrals vanish, and a single product of four
independent Haar links is Haar with half-trace variance $1/4$.
The factor $1/V$ cancels the number of translates. Cauchy's
coefficient bound for $0\le s\le2^{-62}$ now gives the respective
errors at most

$$
  (2048\cdot2\cdot640)s/(H-s)\le 2^{43}s .
$$

Set $\epsilon=2^{43}s$. We have the two errors at most
$\epsilon$ even as $b\downarrow0$ with $t>0$.

### An affine spectral witness

Set $d=73/128$. By spectral support and positivity,

$$
 1/4-\epsilon\le S_G(1)/b
 \le d S_G(0)+(1+\eta-d)w_G .
$$

Therefore

$$
 1/4-w_G\le\frac{(1+d)\epsilon+\eta/4}{1-d+\eta}
 \le4\epsilon,\qquad w_G\le S_G(0)\le1/4+\epsilon.
$$

Here $\eta=2^{-23}\epsilon$. The bound gives $w_G\ge 32767/131072>6/25$ throughout the stated interval,
recovering the original $1/8$ with room to spare. This test
uses no analytic continuation of the spectral projection and
no continuity estimate for the physical similarity in volume.

## 6. Labeling the branches and passing to both limits

For $N\ge3$ identify the band through the free-to-graph map
followed by $T$. This intertwines the action of axis permutations.
In this basis every commuting matrix has constant diagonal and
constant off-diagonal entries. Hence $L$ on the band is scalar
on the line spanned by $(1,1,1)$ and on its sum-zero plane.
The physical images are orthogonal because the group average is
the orthogonal projection onto invariants. The argument works
through exact degeneracy, without ordering two close eigenvalues.

The coefficient map $u\mapsto\mathsf P\psi_G$ is equivariant and
injective by the weight estimate. A single orientation has squared
coefficient lengths $1/3$ on the line and $2/3$ on the plane.
For each of the two normalized components the estimate $6/25$
applies. This gives at least $2/25$ and $4/25$ for the two
contributions of one orientation. This reasoning would fail if
the same symmetry type had extra copies. We do not apply it to
the twelve-dimensional period-two cluster.

### Labeled convergence without selecting subsequences

For orientations $i,j$ repeat the stationary spatial covariance
bound with one source face of type $i$ and targets of type $j$.
In the transport comparison each source still has four links,
and each target link belongs to at most two faces of its fixed
orientation. Face to link offsets still cost at most one each.
Thus the absolute tail for displacements at periodic sup distance
at least $l$ is at most

$$
 C_0 q^{n+(l-2)_+},\qquad
 q=(12s+2t)/\sqrt{12}<1,\qquad C_0=8/(\sqrt{12}(1-q)).
$$

The local stationary limit gives convergence of the finite inner
part for fixed $l,n$, then the bound sends the tails to zero.
By bilinearity $S_G(n)$ converges for **every fixed** $u$, with
mass bounded by $3C_0$. The positive measures on $[0,15/16]$
therefore converge weakly by polynomial approximation.

Take each of the two fixed normalized symmetry components of
one orientation in turn. Choose a continuous function $\chi$
zero up through $73b/128$ and one from $127b/128$ upward, linear
in between. The band mass and the location for that component are

$$
 \int\chi\,d\nu_{G,N},\qquad
 \frac{\int x\chi\,d\nu_{G,N}}{\int\chi\,d\nu_{G,N}} .
$$

Both converge because the denominator is at least $6/25$.
Each cut measure is a single atom, so the limiting cut measure
is an atom at the limiting labeled location. The single-orientation
measure is the sum of the two symmetry measures with coefficients
$1/3,2/3$, since the group average also commutes with all powers
of the full transfer. The maximum $\rho_N$ of the two labeled
locations therefore tends to their limiting maximum $\rho$,
which carries weight at least $2/25$. Merging adds both weights.
This locates the top in the cyclic fluctuation space. It does not
produce a normalizable momentum eigenvector in the ordinary
infinite-row Hilbert space.

### Two rates and a failed stronger exchange

Write $S_N$ for the single-orientation moments. In units of
$\rho_N$, their measure is supported in $[0,1]$ with an atom
of mass at least $c_0=2/25$ at 1 and total mass at most $C_0$.
The limit has the same bounds in units of $\rho$. Thus
$c_0\le S_N(n)/\rho_N^n\le C_0$ and, for $n\ge1$,

$$
 0\le1-\frac{S_N(n+1)}{\rho_N S_N(n)}
 \le\frac{C_0}{c_0(n+1)} .
$$

Indeed $(n+1)(1-x)x^n\le1-x^{n+1}\le1$ on $[0,1]$.
The normalized root is between $c_0^{1/n}$ and $C_0^{1/n}$.
This proves the joint and both iterated limits of roots and
consecutive ratios, all equal to $\rho$ before normalization.
Taking $-\log(\cdot)/a$ is continuous there for fixed $t>0$.
One step still costs $a$. The unscaled correlations vanish
jointly by the inherited contraction.

With $0<y<15/16$, the measures
$\frac13\delta_y+\frac23\delta_{y(1-1/j)}$ illustrate the limit
of this inference. For moments divided by $y^n$ the time-first
iterated limit is $1/3$, while volume first gives 1. If the
upper weight instead tends to zero at a fixed separated pair
of locations, even the two edge rates can differ. These are
logical controls. They do not assert Wilson branch merging or
disappearance. The proof excludes the second failure here.

## 7. What the controls distinguish

The finite algebra checks are independent of the analytic radius
argument. For the local cancellation test the links have four
characters each, indexed by two bits. The first creation superposes
two different characters on a pair of links. Reversing the product
order and deleting creators disjoint from the face leaves all output
coefficients unchanged. Deleting the intersecting entangled term
changes the vector.

For a metric test use the ordinary Euclidean inner product in three
dimensions with $h=(1,2,2)/3$, $u=(2,-1,0)$ and $v=(2,4,-5)$.
Let $L$ act on these orthogonal vectors by $1,1/8,1/32$,
respectively. Form $B=(7/3)MLM^{-1}$ with $M$ diagonal with
entries $(2,5,3)$, and take $G$ diagonal with entries $(-1,2,1)$.
Use the affine chart of coordinate sum one, so here the normalization
functional is the sum of coordinates and $V=1$. Check the derivative
and Hessian equations directly on this chart. The physical upper
weight is $4/5$. Using the bare squared length of the coordinate
projection gives $2978/18225$. Dropping the Perron denominator,
the mean subtraction or replacing one step by two also changes
the result. In a separate two-block test, conjugate a diagonal
operator by prescribed graph columns. Changing a quadratic sign
in the graph equation breaks the identity.

## 8. Scope of verification

* No failed implication was found within the stated hypotheses.
  The center cuts, period-two exception, $1/\sqrt V$ scaling,
  full physical step and actual Perron denominator are essential.
  At $t=0$ the kernel is rank one and division by $b$ is invalid.
  The result gives no positive gap independent of $t$ at zero.
* The finite checks use vertex and cut
  syndromes rather than closed-walk enumeration, tensor multiplicities,
  exact local factorization with overlapping supports, a nonorthogonal
  change of coordinates for a positive matrix, and rational stress
  tests. The finite matrix and finite alphabet are controls only.
  The Lean declarations concern scalar
  estimates. Neither implements the full operator proof.
* This rederivation shares the model, exact support chart and earlier
  stationary inputs. It is internal and remains open to independent
  review. It gives no claim of internal splitting, a pole at other
  momenta, a continuum field theory, a Yang-Mills mass gap or a
  microscopic derivation from TECT.
