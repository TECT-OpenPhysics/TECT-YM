# Momentum-resolved Wilson plaquette bands

## 1. Result

We work at fixed lattice spacing in the four-dimensional Euclidean
SU(2) Wilson system with normalized Haar links, periodic cubic space
of side $N\ge3$, $V=N^3$, and two-sided stationary time of step $a>0$.
Use the original gauge-invariant row, even under the three center
sheets, with the Perron line removed. For $N\ge5$ the isolation and
physical conclusions also hold without the sheet restriction. Keep
all representations. Write

$$
 A(X,Y)=z(t)^{-3V}e^{t\sum_e X_e\cdot Y_e},\quad
 z(t)=\int_{S^3}e^{tq_0}dq,\quad
 M=e^{sU/2},\quad K=MAM,\quad L=K/\lambda_0(K).
$$

Here links are unit quaternions, $U$ sums the fundamental half traces
$P_i(x)$ on all spatial squares, indexed by base site $x$ and normal
axis $i$. The positive Perron vector $h$ of $K$ has Haar norm one.
Take $0<t\le13/10$, $0\le s\le2^{-62}$ and set
$k=I_2(t)/I_1(t)$, $b=k^4$. Wave numbers are dimensionless radians
per spatial lattice step. For a chosen lift of $p\in(2\pi/N)\mathbb Z^3$
modulo $2\pi\mathbb Z^3$ let $d_i=\frac12\sum_{j\ne i}\hat e_j$ and

$$
 \Psi_N(p)u=\frac{h}{\sqrt V}\sum_{x,i}
 u_i e^{ip\cdot(x+d_i)}
 \left(P_i(x)-\langle h,P_i(x)h\rangle\right),\qquad u\in\mathbb C^3 .
$$

The inner product is conjugate linear in its first slot. All delays
$n$ refer to the original physical duration $na$. We obtain the following
results, using the stationary path, harmonic and support estimates of
the earlier zero-momentum work.

* For **every** allowed momentum the upper cluster has rank three.
  Its transfer spectrum divided by $b$ is in $[127/128,129/128]$,
  and the rest in $[0,73/128]$. The separation is at least $27b/64$.
  The earlier $15/16$ contraction is unchanged.
* For its orthogonal projection $\mathsf P_N(p)$, the physical weight
  matrix $W_N=\Psi_N^*\mathsf P_N\Psi_N$ satisfies
  $$
    (1/4-2^{45}s)I\le W_N\le(1/4+2^{43}s)I .
  $$
  In particular the lower bound exceeds $6/25$. Every normalized
  band mode has total squared overlap at least this large summed
  over the three plane sources. A prescribed single plane can miss a mode.
* Along **every** $N\to\infty$, $p_N\to p$ the three locations with
  multiplicities and the matrix weights of separated clusters converge.
  The limiting ordered energies $-\log\rho_j(p)/a$ are continuous
  throughout the momentum torus. The physical upper transfer has a
  locally real analytic three by three Hermitian matrix representative.
  At crossings we retain the whole coincident subspace.
* At $s>0$ and $\max_i(1-\cos p_i)\le1/8$ the highest transfer
  location is simple, separated from the other two by at least
  $3bF/4$ with $F$ defined in Section 6. Its limiting energy is
  real analytic and genuinely varies near zero. At the body diagonal
  point with $1-\cos p_i=1/8$ it is strictly higher than at zero.
  The other two stay exactly degenerate on that diagonal.
  This result does not yet determine the Hessian at zero.

All limits concern the cyclic fluctuation space of the three sources
at fixed momentum. We give neither a normalizable momentum vector in
the ordinary infinite row nor a continuum particle interpretation.

## 2. Symmetries and the free count

Actively translating a face by $y$ gives character $e^{-ip\cdot y}$
on the sum. The Perron function is invariant by uniqueness. Centering
vanishes in the sum at nonzero momentum. Complex conjugation takes
$(p,u)$ to $(-p,\bar u)$. Distinct characters are orthogonal. For
$p=-p$ modulo reciprocal periods use just one complex fiber with its
induced real structure. In particular, a real cosine and sine pair
does not give six independent states there. Else the two fibers give
six complex band dimensions together, or six real dimensions in their
conjugation-fixed subspace.

A signed permutation $R$ of axes transports the face center
$x+d_i$ to $x'+d_{R i}$ up to periods. Here $R i$ ignores sign.
Reversal of the boundary leaves the trace unchanged. Thus $R$
transports $(p,u)$ to $(Rp,D_Ru)$ for the ordinary permutation
matrix $D_R$. Changing the lift by $2\pi m$ multiplies the columns
of $\Psi$ by the diagonal matrix
$$
 J_m=\operatorname{diag}_i(-1)^{\sum_{j\ne i}m_j}.
$$
In the little group $Rp=p+2\pi m$ the matrix is $J_mD_R$ in the
original lift. Inversion and conjugation imply real symmetric
moment matrices in this centered convention. At the zone boundary
matrix expressions in different lifts are conjugate, with equal
spectra. This also specifies how to take limits across a seam.

The earlier free classification uses twice-spin labels on links.
Odd labels form cycles of even total winding in the sheet-even
sector. No leaf supports a singlet. At total degree four the only
nonconstant possibilities for $N\ge3$ are fundamental squares,
one bivalent invariant per face. Their full traces $2P_i(x)$ are
orthonormal, and translations act freely on each set of $V$ faces
of a given orientation. Each character therefore occurs three times.
The rest costs at most $9b/16$ by the harmonic bound. At $N\ge5$
any additional odd winding has at least five links and costs at
most $k^5<9b/16$. At periods three and four unrestricted windings
can be higher than or coincident with the squares. The twelve
zero-momentum modes at period two also preclude this rank argument.
All free projections used below preserve the sheet, gauge and
momentum constraints.

## 3. A uniform nonlinear estimate for all characters

### Why keeping just one character would fail

The support coordinates in the band audit write a mean-one row as
$E(C)=\exp(\sum_X T_X)1$ with
$T_X=|c_X\rangle\langle1_X|$ on the nonempty link set $X$, extended
by identity, where $c_X$ has zero mean in each link of $X$.
Intersecting creators multiply to zero, disjoint ones commute.
The inverse is the finite convolution logarithm, and the derivative
is a bijection onto the Haar-mean-zero tangent space at fixed volume.
The free map $AE(C)=E(\mathcal A C)$ is linear on the arrays.

Decompose an array into its translation characters $C=\sum_p C_p$
by the usual character projections with factor $1/V$. Take
$$
 M_r(C)=\sum_p V^{-1}\sum_{X\ne\varnothing}|X|r^{|X|}
   \|(C_p)_X\|_2,\qquad J_r=r\partial_r M_r .
$$
This is a norm equivalent to the Hilbert norm at each fixed volume.
No uniform comparison of these norms is required. Each single-character array
has constant support norms on a translation orbit. Consequently
the weighted incident sum at one link is bounded by $M_r$, from
summing the incident counts over the $V$ translates and then over
characters. A size mark gives $J_r$. This works for shorter orbits
as well, including a zero projection from a stabilizer.

For a plane combination $G$ use the uncentered sum in $\Psi$ with
$\|u\|_2\le1$, omitting $h/\sqrt V$. Also allow $G=U$. Decompose
$$
 G E(C)=Vg_G(C) E(C)+E'(C)Y_G(C).
$$
Every local term of the conjugated multiplication is summed over
faces. With each of its input arrays in a single character and
$G$ carrying momentum $p$, the **whole sum** has character
$p+\sum_j p_j$. The constant part vanishes unless this is zero.
This follows by translating the full ordered multilinear expression
before bounding individual supports. Norms are then bounded by the
triangle inequality over face locations and input sets within that
one output character. Summing over the input characters gives the
ordinary product of their summed norms, with no factor counting
characters. In contrast, projecting each individual localized face
into every character before this step could cost volume.

For clarity, disjoint creators cancel on conjugation. Only creators
touching a face appear, with at most four per side. An outside link
shared across the two sides kills the term. The outside union is
therefore fixed, and at most sixteen orthogonal outputs on the face
cost a factor four in summed Hilbert norms. Multiplication by the
half trace has norm at most one. Summing the two sides by the incident
estimate costs $e^{8M_r}$. Marking an input size costs $8J_r$,
and the face itself costs at most four links. There are $3V$ terms
in the spatial sum. This proves the same bounds as at zero momentum,
$$
 |g_G|\le3e^{8M_r},\qquad
 M_r(Y_G)\le12r^4e^{8M_r}(4+8J_r).
$$
The complex conjugate source has opposite character and obeys the
same bound. This extension is needed even at the invariant fixed
point since second derivatives use mixed characters.

### Analytic fixed point, spectrum and true normalization

Here are the quantitative estimates used below. They also specify
which parts of the prior arguments are being reused. Let $\Phi_s$
be normalized multiplication by $e^{sU}$ in the chart, with scalar
factor $e^{V\phi_s}$. They are the flows of $Y_U,g_U$. Write
$F_s=\Phi_s\mathcal A$, $f_s=\phi_s\mathcal A$,
$D=F_s'(C_*)$ at the fixed point and $T=D/b$. Use the even sheets
throughout the auxiliary disk $|t|\le1/4$, including at large $N$. The link multipliers are
$B_j/B_0$ with
$$
 B_j=\sum_{l\ge0}\frac{(t/2)^{j+2l}}{l!(j+l+1)!}.
$$
As in the splitting audit, factoring the leading monomial leaves
an error at most $1/63$ on this disk. Thus $|t|/5\le |k|\le |t|/3$
and $|B_j/B_0|\le(|t|/3)^j$ for $j\ge1$. The sheet condition makes
the total degree even by the parity of the sum of lifted winding
displacements. After degree four comes at least six. Thus the free
array map divided by $b$ extends analytically and evenly to zero as
the free face projection. Off that projection its norm is at most
$5^4|t|^2/3^6<9/16$. These statements are uniform diagonal bounds
in each exact support and commute with characters. At real positive
$t$ use the previous real free bounds.

With $Q=4/3$, for the map from $M_1$ to $M_Q$ the cost of
$\mathcal A/b$ is at most $Q^4$ and that of $\mathcal A$ at most
$1/2$. For total degree $j$ use $Q^j k^{j-4}$ on the real interval
(the consecutive ratios after $k$ are at most $t/6\le k$) or
$5^4(Q/3)^j |t|^{j-4}$ for $j\ge6$ on the disk. Follow complex
spatial rays of length $u\le R=2^{-17}$ starting at $M_Q\le3/32$.
At $r=Q-4096u\ge5/4$ the upper derivative of $M_r$ while $M_r\le1/8$
is at most $36Q^4(4+8J_r)-(4096/Q)J_r\le456$.
As $456R<1/32$, the bound closes. Analytic dependence follows by
Picard iteration for the polynomial field on bounded balls at fixed
volume. Since $J_1\le2M_r$ there, the displacement in $M_1$ is at
most $216|s|$ and $|\phi_s|\le9|s|$. The Cauchy margin $5/64$
at $M_Q\le1/64$ gives
$$
 \|\Phi_s'-I\|_{Q\to1}\le(216\cdot64/5)|s|.
$$
Hence $F_s$ contracts the $M_1$ ball of radius $1/64$ with factor
below $3/4$ and displacement at zero below $1/256$. Its analytic
fixed point $C_*$ is invariant. In the summed norm
$$
 \|T-\mathcal A/b\|_{1\to1}\le (216\cdot64/5)Q^4|s|\le1/15 .
$$
These bounds include all characters. The derivative at $C_*$
preserves each one. The free resolvent on each support in $M_1$
costs at most the inverse distance to $\{1\}\cup[0,9/16]$ for
real $t$, or to $\{1\}\cup\{|z|\le9/16\}$ for complex $t$.
On $|z-1|=1/10$ the perturbed resolvent therefore costs at most
30. The contour projection $\Pi$ has rank three per character
by continuation from $s=0$. For real $s\le2^{-62}$ the perturbation
is at most $\eta=2^{20}s<1/128$, giving Section 1 by the same
resolvent comparison and physical positivity.

Indeed $B=MKM^{-1}=e^{sU}A$ yields
$BE(C)=e^{V f_s(C)}E(F_s(C))$. At real couplings iteration from
the constant function gives $E(C_*)=cMh$,
$c=\langle1,Mh\rangle^{-1}$, with scalar growth $\lambda_0$ by
strict positivity. The map
$$
 \mathcal T=c^{-1}(I-|h\rangle\langle h|)M^{-1}E'(C_*)
$$
intertwines $D$ with $L$ by differentiation. Its inverse at
$y\perp h$ applies $E'(C_*)^{-1}$ to
$cMy-E(C_*)\langle1,cMy\rangle$. Both maps preserve characters.
Thus the contour gives the physical orthogonal projection after
similarity. In particular it is the original Perron denominator,
even in a nonzero momentum sector without a vacuum of its own.

## 4. Physical weights for complex polarizations

Here we use the two-moment test of the band audit. We give the
bounds to check that the left and right insertions need not have
the same momentum. For real $s$ define $\ell(v)=\langle h,M^{-1}v\rangle$
and take the first two derivatives $\alpha,\beta$ of
$V^{-1}\log(\ell E(C)/c)$ at $C_*$. The scalar left eigenvector
equation gives
$$
 \alpha=f_s'+\alpha D,\qquad
 \beta=f_s''+\alpha F_s''+\beta(D\,\cdot,D\,\cdot).
$$
Geometric series define their analytic continuations. No uniform
logarithm neighborhood is used. For the following coarser bounds
use $H=2^{-21}$, $|s|\le H$ and $Q'=3/2$.
Starting at $M_2\le1/32$ with $r=2-8192u$ up to $u=2^{-18}$
gives $M_r\le1/16$ by the derivative bound $1536$ and $r>15/8$.
Then $J_{Q'}\le2M_r$. This gives displacement at most $640|s|$
in $M_{Q'}$ and $|\phi_s|\le6|s|$. The free map costs at most
$13/20$ from radius one to two, or at most $16$ after division
by $b$ for real $t$. Thus
$$
 M_1(C_*)\le2560|s|,\quad M_{Q'}(C_*)\le4096|s|,\quad
 \|D\|_{1\to1}\le3/4,\quad \|T\|_{Q'\to Q'}<2.
$$
Indeed Cauchy with margin $1/64$ gives
$\|f_s'\|\le384|s|$ and
$\|F_s'-\mathcal A\|_{1\to Q'}\le40960|s|$ on $M_1\le1/64$.
The fixed point is the same by uniqueness. A further margin $1/128$
at the fixed point bounds the two second derivatives by 128 times
these estimates. Summing the geometric series gives
$\|\alpha\|\le1536|s|$ and $\|\beta\|\le131072|s|$.

Write $Y_G=Y_G(C_*)$ and let $j_G$ be the derivative at $C_*$
of $\ell(GE(C))/(V\ell E(C))$. Its analytic formula is
$g_G'+\beta(\cdot,Y_G)+\alpha Y_G'$.
For $M_{Q'}\le1/128$ the local bounds give $|g_G|\le6$ and
$M_1(Y_G(C))\le128$. At $C_*$ use the stronger $M_{Q'}(Y_G)\le640$
from $M_{15/8}(C_*)\le1/16$. A Cauchy margin $1/256$ gives
$\|j_G\|_{(M_{Q'})^*}\le6\cdot256+131072H\cdot128+
1536H\cdot128\cdot256<2048$. For real parameters
$$
 \mathcal T Y_G=(G-\langle h,Gh\rangle)h,\qquad
 j_{\bar G}v=V^{-1}\langle\mathcal T Y_G,\mathcal T v\rangle .
$$
The second formula uses the quotient rule. It is the opposite
character on the left that gives the physical moment. Keeping the
same character on both sides would give zero for $2p\ne0$.

Thus $j_{\bar G}Y_G$ and $j_{\bar G}T Y_G$ are the static and
one-step divided moments for a unit polarization. Both equal $1/4$
at $s=0$ by orthogonality of distinct traces, and both have analytic
modulus bounded by $2048\cdot2\cdot640$ for $|s|\le H$. Cauchy bounds
their changes by $\epsilon=2^{43}s$ on the physical interval.
With $d=73/128$ and $w=u^*W_Nu$, spectral positivity yields
$$
 1/4-\epsilon\le d(1/4+\epsilon)+(1+\eta-d)w,\qquad
 w\le1/4+\epsilon .
$$
Since $\eta=2^{-23}\epsilon$, this proves $w\ge1/4-4\epsilon$.
In particular $\mathsf P_N\Psi_N W_N^{-1/2}$ is unitary onto
the band. Its three singular directions cannot be lost in the
limit. This argument never estimates the Hilbert norm of the
similarity uniformly in volume.

## 5. Thermodynamic dispersion and the crossing rule

For the positive matrix measure $\nu_{N,p}=\Psi_N^*\,dE_L\,\Psi_N$
the $ij$ moment of degree $n$ is
$$
 \sum_x e^{ip\cdot(x+d_j-d_i)}
 \operatorname{Cov}(P_i(0,0),P_j(x,n)).
$$
For each pair the stationary transport estimate of the band audit
bounds the absolute tail beyond periodic sup distance $l$ by
$C_0 q^{n+(l-2)_+}$, where
$q=(12s+2t)/\sqrt{12}<1$, $C_0=8/(\sqrt{12}(1-q))$.
Each fixed target orientation uses a given link at most twice,
regardless of source orientation. The character has modulus one.
Truncation, local convergence and then removal of the truncation
give a unique moment limit for any sequence of allowed $p_N\to p$.
Use compatible lifts. Every real momentum can be so approximated.
Compact support in $[0,15/16]$, bounded mass and polynomial
approximation yield a weak limit $\nu_p$, continuous in $p$.

Use a continuous cutoff $\chi$ equal to zero through $73b/128$
and one from $127b/128$ upward. Define, first at finite volume,
$$
 W=\int\chi\,d\nu,\qquad Z=\int \lambda\chi\,d\nu,\qquad
 B_p=W^{-1/2}ZW^{-1/2}.
$$
Here $B_p$ denotes the physical three by three transfer matrix,
distinct from the row operator $B$. The isometry of Section 4 gives
$$
 \int g\chi\,d\nu = W^{1/2} g(B_p) W^{1/2}
$$
for any continuous $g$. All factors converge since $W\ge(6/25)I$.
The same identity therefore holds in the limit. In the Hilbert
completion of vector polynomials with inner product
$\int f^*d\nu_p\,g$ modulo null vectors, multiplication by
$\lambda$ represents the transfer. Its cut space is exactly three
dimensional by this identity and density. For an isolated cluster
with matrix projection $P_J$ the physical weight is
$W^{1/2}P_JW^{1/2}$ of rank $\operatorname{rank}P_J$, with every
nonzero eigenvalue at least $6/25$ by compression of $W$. Such
weights converge using a cutoff within the limiting gap. At a
collision this statement applies to the combined cluster. Selecting
individual eigenvectors there need not have a path-independent
limit. Ordered eigenvalues and energies are continuous by the
Hermitian min-max principle and the positive lower band edge.

### Why the matrix is locally analytic

Exponential spatial decay at each fixed delay alone would not justify
analyticity of a sharp spectral projection. Here is the extra argument.
For the **limiting** measure let $z=\lambda/(2b)$, so its support is
in $[0,73/256]\cup[127/256,129/256]$. Use the polynomial $P_m(z)$
giving the probability of at least $\lceil 3m/8\rceil$ successes in
$m$ independent trials with parameter $z$. On the lower and upper
intervals its error from the desired step is at most $r^m$ for
some $r<1$. Indeed the exponential Markov bounds have bases
$e^{-3v/8}(1-z+ze^v)$ on the lower side and
$e^{3v/8}(1-z+ze^{-v})$ on the upper, with uniformly negative
derivatives at $v=0$. Take one sufficiently small $v>0$.

Use the moments to form approximants to $W,Z$ by replacing $\chi$
with $P_m$. Each has Fourier expansion in the base-site displacement
after removing the known phase $e^{ip\cdot(d_j-d_i)}$. The sum of
absolute coefficients of $P_m(\lambda/(2b))$ in powers of $\lambda$
is at most $(1+1/b)^m$ by the binomial expansion. Multiplication
by $\lambda$ just shifts the index. Hence at displacement $x$ the
Fourier coefficient of either limiting matrix after phase removal
is bounded by a constant times
$$
 r^m+(1+1/b)^m q^{(\|x\|_\infty-2)_+}.
$$
The first term follows by integrating the uniform approximation
error in real momentum. Choosing $m$ proportional to $\|x\|_\infty$
with sufficiently small positive factor makes both terms exponentially
small at fixed $t>0$. Thus the matrices extend locally holomorphically
in momentum. The positive inverse square root on real momenta also
extends locally, for instance by a convergent binomial series near
$I/4$. Simple eigenvalues inherit local analyticity. The strip in
this argument may shrink as $t$ tends to zero.

## 6. Testing whether the energies vary

We now work in the even sector. A quantitative expansion on the
three free coordinates avoids the need to resolve close eigenvectors
numerically. Write
$$
 x=k^2,\quad a_2=I_3(t)/I_1(t),\quad
 C_2=3\left(\frac{x}{4(1-x)}+
     \frac{3xa_2}{4(1-xa_2)}-\frac{x^2}{1-x^2}\right),\qquad
 F=C_2s^2+3s^4/64.
$$
The splitting audit gives $C_2\ge t^2/50$.
Use $\|\cdot\|_1$ for the matrix column-sum norm. In $M_1$ the
three normalized free face modes have norm $4/\sqrt V$ each and
their linear combinations have this common factor times the vector
one-norm. Each of the $V$ distinct exact supports in one mode
contributes $4/(V\sqrt V)$, including the volume divisor of $M_1$. The common factor
cancels in the induced matrix norm.

### An analytic representative in free coordinates

Let $P$ project on the free band of one character and restrict all
operators in this paragraph to that character. Its basis consists
of Fourier sums of the **full** traces with the face-center phases
of Section 1 and factor $1/\sqrt V$. On the contour in
Section 3 the resolvent difference costs at most $30\cdot(1/15)\cdot10$.
Thus $\|\Pi-P\|\le2$. For a smaller estimate on the graph, solve
for the upper graph $X$ over $P$ directly. If $C$ is the free
complement and $E_{ij}$ the perturbation blocks, then
$$
 X=(I-C)^{-1}(E_{21}+E_{22}X-XE_{11}-XE_{12}X).
$$
On the ball of radius $1/2$ the size and Lipschitz bounds are
$(16/7)(1/15)(3/2)^2<1/2$ and $(32/7)(1/15)(3/2)<1$.
Its analytic restriction
$$
 A_p=I+E_{11}+E_{12}X,\qquad \|A_p-I\|_1\le1/10
$$
represents the entire upper block by continuation from zero
(the restriction stays strictly inside the contour for $|s|<R$).
It is similar to $B_p/b$ for real couplings. It need not be
Hermitian in these coordinates.

We justify the low-order selection rule in this particular basis.
At fixed volume temporarily include all momenta. For the raw $K$
the contour graph normalized by its free coordinates has a series
of words in free resolvents and face multiplications, with one
insertion per degree. This follows by expanding its contour
projection and inverting its free compression near identity.
A single link flip tests every word. The slice argument in the
splitting audit shows that a nonempty closed binary surface of at
most seven faces is a cube. In brief, the nonempty vertical slabs
cost at least three faces each, and two slabs need at least two
additional horizontal transitions. One slab needs equal boundaries
at both ends, of even length at least four. With at most seven faces
one end is a single square and the other cannot be its complement
of size at least eight. With no slabs a whole layer costs at least
nine. Thus the raw graph restriction and the Perron eigenvalue
have zero odd coefficients through order five, by counting the
two exterior faces for the graph and none for the vacuum.

To pass this rule to $A_p$, pull the raw upper graph vectors $v$
back by $\mathcal T^{-1}$ and project on the free faces. Projection
of $E'(C_*)w$ on a single square equals projection of $w$ there.
Indeed any partition into proper nonempty supports has an invariant
factor on a forest, which vanishes by leaf integration. The resulting
change of free coordinates is therefore the free compression of
$$
 v\longmapsto c Mv-cMh\,\langle1,cMv\rangle .
$$
At zero it is identity. Its odd terms through five vanish as well.
To see this, expand the vacuum contour applied to $1$, with unit
normalization by the square root of its vacuum entry. Both that
entry and the scalar defining $c$ have only even terms through five.
With two exterior faces the preceding word count applies. Products
of scalar entries may be tested jointly by the same flip, since
the product of invariant integrals with odd total parity vanishes.
This proves the asserted zeros, and the second-order coefficient
is unchanged by this near-identity similarity since the constant
matrix is scalar and the linear term vanishes. Restriction to a
character comes **after** the word test.

### The two hopping matrices

For distinct faces $f,g$ the two second-order insertions are forced
to be $f,g$ by parity. Use the symmetric-kernel calculation with
$H(r)=(b+r)/(2(b-r))$. It includes the intermediate vacuum.
A disjoint pair gives $[H(1)+H(b^2)]/4=0$. Every link-sharing pair,
including coplanar neighbors, gives
$$
 [H(1)+H(k^6)/4+3H(k^6 a_2)/4]/4=C_2/12.
$$
There are six private fundamental links and the shared singlet
and triplet weights are $1/4,3/4$ by integrating the shared link.
Equal-face entries, including the denominator change, give a
scalar independent of momentum by translation and axis symmetry.

For the quartic coefficient at the analytic endpoint $t=0$, the
array $\mathcal A$ vanishes and $\mathcal A/b$ becomes the face
projection. Hence $T=\Phi'_s(0)P$ there. The upper restriction
is exactly $P\Phi'_s(0)P$, since there are no complementary input
columns. By the same forest argument on the output, this is the
covariance of the full trace modes under the single-row law
proportional to $e^{sU}$. Give every face its own coupling. The
degree-six term of the log partition function involving distinct
faces is the cube term with coefficient $2^{-10}$ per cube.
Indeed after division by the separate face factors, a private
edge kills any selected face and parity forces a cube through
degree six. Integrating five joins of full traces gives $2^{-5}$
times the remaining identity trace two, with six further half
factors. Two derivatives at distinct faces and conversion from
half to full trace give $4\cdot2^{-10}=1/256$ per common cube.
Equal-face terms are again scalar.

In centered coordinates put $c_i=\cos(p_i/2)$ and define real
symmetric matrices $J,H_c$ by
$$
 J_{ii}=2\sum_{j\ne i}\cos p_j,\quad
 (H_c)_{ii}=2\cos p_i,\quad
 J_{ij}=(H_c)_{ij}=4c_i c_j\quad(i\ne j).
$$
The first diagonal counts four coplanar link neighbors, the second
two opposite cube faces. Different normals give the four displacements
$(\pm\hat e_i\pm\hat e_j)/2$ in both cases. These lists are distinct
modulo periods from three onward, including at the seam. Thus with
a scalar $g_N(s,t)$ independent of momentum (identity and the two
equal-face terms),
$$
 A_p=g_N I+\alpha J(p)+\beta H_c(p)+E_p,\qquad
 \alpha=C_2 s^2/12,\quad \beta=s^4/256,\quad
 12(\alpha+\beta)=F .
$$

### Error control and separation

On the spatial disk $R$ use $\|A_p-I\|_1\le1/10$.
Its fourth coefficient costs at most $2^{68}/10$. The change
from $t=0$ costs at most $2^{73}t^2$, by even Cauchy summation
with multiplier $16t^2/(1-16t^2)$ up to $t=1/8$ and twice the
coefficient bound above that. The tail from degree six is at most
$s^6/(10R^6(1-s/R))\le2^{101}s^6$. In particular
$$
 \|E_p\|_1\le 2^{73}t^2s^4+2^{101}s^6\le2^{-18}F,\qquad
 \|E_p\|_2\le2^{-17}F
$$
where the second norm is Euclidean operator norm, using dimension
three. The relative estimate compares the terms separately with
$t^2s^2/128$ and $3s^4/64$. All constants are independent of
volume and momentum. There is no physical propagation at $t=0$.

Let $h_p=\max_i(1-\cos p_i)\le1/8$, using lifts near zero.
Since $1-h_p/2\le c_i c_j\le1$, the two symmetric matrices change
from zero momentum by at most $8h_p$ in row-sum and Euclidean norm.
At zero, the comparison matrix $g_N I+\alpha J+\beta H_c$
has top minus doublet difference $F$. Throughout the neighborhood
the true matrix therefore lies within $(1/12+2^{-17})F<F/8$
of this **normal** zero-momentum comparison. Its eigenvalues are
in the two disks of that radius by a resolvent estimate. Counting
by straight interpolation preserves one in the upper disk and two
in the lower one. At real couplings the eigenvalues are real.
Thus the top gap is at least $3bF/4$ and the corresponding energy
gap at least $(128/129)(3F/4)/a$. At zero the sharper splitting
audit, including its amplitude limits, still applies.

On the body diagonal $p=(\theta,\theta,\theta)$, axis permutations
force the line and the exact doublet. Even if only proper rotations
are used as generators, inversion is a symmetry of these half traces,
so the whole permutation group acts. The top line is the symmetric
one by the same perturbation bound on the invariant line. Its
comparison transfer divided by $b$ decreases from its zero-momentum value by
$(8\alpha+6\beta)(1-\cos\theta)$. At
$\theta_*=\arccos(7/8)$ this is at least $F/16$. For the limiting
statement choose finite diagonal momenta approaching $\theta_*$
from below. Compare with zero at the **same** volume, cancelling
$g_N$. Each of the two errors on the line is at most $2^{-17}F$.
Consequently for $p_*=(\theta_*,\theta_*,\theta_*)$ and $s>0$,
$$
 \rho_1(0)-\rho_1(p_*)\ge b(1/16-2^{-16})F,\qquad
 E_1(p_*)-E_1(0)\ge\frac{128}{129a}(1/16-2^{-16})F>0 .
$$
The simple branch is analytic on an open neighborhood of this
segment by Section 5 and the strict gap. A real analytic function
constant on a subinterval would be constant along the segment.
Thus the dispersion is nonconstant arbitrarily near zero. A
uniform bound on values alone would not determine the sign of
the quadratic Taylor coefficient in momentum.

### Which individual sources see the top

Return to the Hermitian representative $B_p$ near zero. The simple projection and its weight matrix are continuous.
At zero each individual plane sees the symmetric line with squared
weight at least $2/25$ and the combined doublet with at least $4/25$.
Thus at fixed positive couplings a possibly smaller neighborhood
has lower bounds $1/25$ and $2/25$ respectively, also for all
sufficiently large finite volumes by sequential convergence.
The finitely many smaller grids may be included by shrinking the
neighborhood to exclude their nonzero points. On the body diagonal
the original $2/25,4/25$ bounds hold by permutation symmetry and
Section 4. A polarization orthogonal to the line there has **zero**
top overlap. There is no lower bound for every source on every
individual branch.

For example the limiting single-plane autocorrelation on that
smaller neighborhood, divided by the top transfer location to
the power $n$, tends to the top weight. This holds jointly for
$p_N\to p$ inside the neighborhood and $n,N\to\infty$, using
the finite location at each volume. The remainder is at most
the static upper bound times
$\max(73/127,1-(128/129)3F/4)^n$ by the two gaps.
A fixed unscaled local insertion still has vanishing projection
at one momentum in the spatial limit. Its projection carries a
further factor $1/\sqrt V$ compared with the Fourier fluctuation.

## 7. Verification boundary

This is an internal analytic derivation using the existing stationary
Wilson path, free classification, harmonic and support estimates,
and zero-momentum splitting audit. The exact controls test character
arithmetic, symmetry including reciprocal shifts, periodic neighbor
lists, spectral weights, crossings, the cutoff approximation and
scalar bounds. The Lean statements address only scalar consequences.
The analytic estimates, control of all spins and thermodynamic passage
remain subject to independent review.

The result does not assert an isolated line at every momentum,
analytic labels through general collisions, a positive effective
mass, a continuum limit, a derivation from microscopic TECT dynamics
or a Yang-Mills mass gap.
