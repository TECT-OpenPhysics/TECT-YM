# Isolation and visibility of the Wilson plaquette band near product Haar

## 1. Result and quantifiers

Take a periodic spatial cubic lattice of period $N\ge2$, $V=N^3$
sites, $3V$ positive links and stationary two-sided Euclidean time
with step $a>0$. Use normalized product Haar on continuous SU(2).
Let $P_f$ denote the fundamental half trace on a spatial face,
$U_i$ its sum in plane orientation $i$ over all sites, and
$U=U_1+U_2+U_3$. On the full Haar row set

$$
 A(x,y)=z(t)^{-3V}\exp(t\sum_e x_e\cdot y_e),\quad
 M=e^{sU/2},\quad K=MAM,\quad L=K/\lambda_0(K).
$$

The dot denotes the unit quaternion inner product,
$z(t)=\int e^{t\,\mathrm{Re}\,u}du$, and $h$ denotes the positive
Haar-unit Perron function of $K$. Put

$$
 O_i=V^{-1/2}(U_i-\langle h,U_i h\rangle),\qquad
 S_N(n)=\langle hO_1,L^n hO_1\rangle,\qquad n=0,1,\ldots .
$$

The vacuum, centering and physical time $na$ are those of this
kernel. Work at zero momentum in the gauge-invariant subspace
even under each of the three center sheets. This is an exact
reducing subspace containing the three insertions. For $N\ge5$
the separation below holds in the entire gauge-invariant
zero-momentum space as well.

Here is an explicit sufficient interval, chosen for simple estimates.
The fixed parameters satisfy

$$
 0<t\le 13/10,\qquad 0\le s\le 2^{-62},\qquad
 k=z'(t)/z(t),\quad b=k^4 .
$$

This lies inside the earlier stationary region $6s+t\le1.729$.
We retain its $15/16$ centered contraction and use the previous
fluctuation audit for convergence of fixed-delay moments and the
limiting cyclic space. The new conclusions are as follows.

* In the indicated centered sector the whole upper band lies in
  $[127b/128,129b/128]$. The rest lies in $[0,73b/128]$.
  The separation is at least $27b/64$, uniformly in $N$ for each
  fixed $t>0$. Its projection is the continuation of the entire
  free eigenspace at $b$.
* Each $hO_i$ has squared projection at least $1/8$ on the band.
  For $N\ge3$ the band carries one symmetric and one two-dimensional
  irreducible plane representation. Each branch has weight at least
  $1/24$ for $hO_i$, including the larger transfer eigenvalue,
  with weights added when eigenvalues coincide. There is no
  assumption of a gap between these two branches.
* The limiting measure of the fluctuation has at most two points
  in the upper band and has an atom of weight at least $1/24$ at
  its upper edge $\rho$. In particular

$$
 \lim_{N\to\infty}\lim_{n\to\infty} S_N(n)^{1/n}
 =\lim_{n\to\infty}\lim_{N\to\infty} S_N(n)^{1/n}
 =\rho\in[127b/128,129b/128].
$$

The joint limit also holds. The associated energy is $-\log\rho/a$.
This is a statement about one fixed-spacing channel and its
fluctuation measure. It does not assert norm convergence to an
ordinary infinite-row momentum eigenvector.

## 2. The exact free spectrum

Let $I_j(t)=\sum_{l\ge0}(t/2)^{2l+j}/(l!(l+j)!)$ for integers
$j\ge0$. A link harmonic of twice-spin $d$ has multiplier

$$
 a_d=I_{d+1}(t)/I_1(t),\qquad a_0=1,\quad a_1=k .
$$

Indeed the coefficients of the Fourier expansion of $e^{t\cos\theta}$
are $I_j$, by multiplying the two exponential series. The SU(2)
class integral has density $2\sin^2\theta/\pi$ on $[0,\pi]$.
Multiplying by the character $\sin((d+1)\theta)/\sin\theta$ gives
$I_d-I_{d+2}=2(d+1)I_{d+1}/t$ by the power series. Divide by the
dimension $d+1$ and the integral for $d=0$. In particular the
fundamental normalized character gives $z'/z$. The matrix
coefficients give a complete orthogonal decomposition. Equivalently
their span contains the coordinate polynomials by tensor products,
which are dense. The row multiplier is the product over links,
restricted to vertex singlets and then translation invariants.
This description keeps arbitrarily high spins.

Termwise $I_{j+1}/I_j\le t/[2(j+1)]$. Consequently

$$
 0<k\le13/40,\quad
 k^{-1}=4/t+I_3/I_2,\quad
 a_2/k^2\le(4+t^2/6)/6<3/4,\qquad a_d\le a_2\ (d\ge2).
$$

The support consists of links with $d>0$. There can be no degree-one
vertex. Links of odd $d$ form a mod-two cycle by the central gauge
transformation at each site. The three sheet signs measure its
winding parity. A nonempty even-winding-parity odd-link cycle
has at least four edges. To see this, decompose it into edge-disjoint
circuits. A shorter circuit is a period-two digon or a period-three
straight winding, each with nonzero winding parity. At four edges
and trivial parity there are elementary squares and, at period two,
also pairs of parallel winding digons. A single four-edge circuit
lifts to a square if its displacement is zero. A nonzero displacement
of trivial parity at that length would have to be four straight
steps at period two, reusing edges. Two digons of the same axis
on distinct lines are disjoint. For $N\ge5$ no circuit of length
at most four winds, regardless of sheet sign.

Thus four fundamental links on the stated supports give $b$ and
exhaust its eigenspace. Each bivalent vertex has one invariant
contraction up to scale, so each support gives one dimension.
All other nonconstant multipliers are at most $9b/16$.
Indeed, with no odd links there are at least two nontrivial links,
giving at most $a_2^2$. With odd links, a fifth occupied link
costs at least a factor $k$ in the upper estimate, and replacing
a fundamental by a higher harmonic costs at most $a_2/k$ as a
ratio. For $N\ge3$ in the even sector the translation sums of the
three squares therefore span the whole free band. At $N=2$ the
extra pairs give three relative nonzero transverse offsets per
axis, so the band rank at zero momentum is twelve. The additional
nine vectors must be retained. At $N=3,4$ unprojected winding
states have eigenvalues $k^3,b$ respectively. At $N=2$ the
fundamental winding has eigenvalue $k^2$. The sheet restriction is
essential to an all-period plaquette statement.

## 3. Removing the extensive vacuum factor

The estimate $\|M\|=e^{3sV/2}$ loses uniformity at the first
multiplication. We use an exact coordinate change at finite $N$.
Write $\Omega=1$ and split each link space into constants and
their orthogonal complement. For a nonempty link set $X$ let
$\mathcal H_X$ be the exact-support summand, with a mean-zero
factor on each link of $X$. For $c_X\in\mathcal H_X$ write
$\widehat c_X$ for the rank-one map $|c_X\rangle\langle1_X|$
on those links extended by identity outside. These operators
commute, multiply by tensor product on disjoint supports and
have product zero on intersecting supports. Their operator
norms are $\|c_X\|_2$.

Let $C=(c_X)$, $\widehat C=\sum_X\widehat c_X$ and
$E(C)=e^{\widehat C}\Omega$. This parametrizes the affine chart
$\langle\Omega,E\rangle=1$ bijectively. In the commutative creation
algebra all positive-degree elements are nilpotent, so the inverse
is the finite logarithm. The differential sends $D$ to
$e^{\widehat C}\sum_X d_X$. These are bounded invertible coordinates
on the tangent space at each fixed finite volume. Their global
condition numbers need no uniform bound. The coordinates respect
gauge actions, translations, center sheets and cubic symmetries,
since these preserve the link constant lines and permute the
support summands. Gauge invariance is imposed on the full tensors.

Use translation-invariant arrays and norms

$$
 \|C\|_r=V^{-1}\sum_{X\ne\emptyset}|X|r^{|X|}\|c_X\|_2,\qquad
 J_r(C)=V^{-1}\sum_X |X|^2r^{|X|}\|c_X\|_2,\quad 1\le r\le2 .
$$

They are equivalent to the tangent Hilbert norm for each fixed
volume. At any link the sum of $r^{|X|}\|c_X\|_2$ over sets
containing that link is at most $\|C\|_r$, by translation within
its orientation. With an extra $|X|$ it is at most $J_r$.
The product operator acts exactly by $AE(C)=E(\mathcal A C)$
where $\mathcal A$ applies $A$ on each summand. Therefore

$$
 \|\mathcal A\|_{1\to2}\le 2k\le13/20,\qquad
 \|\mathcal A\|_{1\to2,\mathrm{sector}}\le16 b .
$$

For the second estimate, supports of size at least four use
$(2k)^{|X|}$, and smaller nonempty allowed supports use
$2^{|X|}a_2^2$. The first estimate works even before gauge
restriction.

### The spatial multiplication flow

For $G=\sum_i u_i U_i$ with real $|u_i|\le1$ decompose
$e^{-\widehat C}G e^{\widehat C}\Omega$ into its vacuum component
$V g_G(C)$ and its nonempty array $Y_G(C)$. The scalar uses
the linear constant coefficient, also for complex arrays. The
equations for multiplication by $e^{uG}$ are exactly

$$
 C'=Y_G(C),\qquad f'=g_G(C),\qquad
 e^{uG}E(C_0)=e^{V f(u)} E(C(u)),\quad f(0)=0 .
$$

This follows by differentiating the right side. For $G=U$
write $\Phi_s$ for the resulting array map and $\phi_s$ for $f$.

Here are uniform estimates for the vector field. In the nested
commutators for one face every creation support must meet that
face, by commutation of all creations. The term of order $l$
costs at most $2^l/l!$ times the product of the input norms.
Outside the face, overlapping creation factors give zero and
otherwise the exact outside support is fixed. This last assertion
also holds for entangled tensors by expanding in simple tensors
and taking Hilbert limits. The operator norm product bound uses
the original Hilbert tensors, with no sum over expansion ranks.
On the four face links there are at most sixteen orthogonal
support projections. Each costs at most one. Output weights cost
at most $r^4\prod r^{|X|}$ and output size at most $4+\sum|X|$.
There are at most $3V$ faces. With $M_r=\|C\|_r$ this gives

$$
 |g_G(C)|\le3e^{8M_r},\qquad
 \|Y_G(C)\|_r\le 48 r^4 e^{8M_r}(4+8J_r(C)).
$$

Indeed each undistinguished creation sums to at most $4M_r$,
and the size-weighted one to $4J_r$. For the scalar coefficient
only the vacuum projection is needed.

For complex $|s|\le 2^{-18}$ follow the straight ray with parameter
$u$ equal to distance along the ray, starting at $M_2\le1/32$.
Set $r=2-32768u$. While $M_r\le1/16$, $e^{8M_r}<2$ and the
upper norm derivative is at most

$$
 6144+12288J_r-16384J_r .
$$

Indeed the radius contribution is $r'J_r/r$ and $15/8\le r\le2$. The increase is at most $6144/2^{18}<1/32$. This closes
the bootstrap and continues the analytic flow on the disk, by
the bounded polynomial vector field on bounded sets at fixed
volume. Equivalently its analytic germ continues along radial
segments with locally uniform existence and analytic dependence
on the complex endpoint. No infinite-volume ODE is assumed.

Put $Q=3/2$. Since $m(4/5)^m\le2$ for integers $m\ge1$
(check through five and then take successive ratios),
$J_Q\le2 M_{15/8}$. Thus the field in norm $Q$ costs at most
$48Q^4\cdot2\cdot5<4096$ along these paths. Integration gives

$$
 \|\Phi_s(C)-C\|_Q\le4096|s|,\qquad |\phi_s(C)|\le6|s|.
$$

For $M_2\le1/64$ the derivative of $\Phi_s-I$ from norm 2
to norm $Q$ costs at most $2^{18}|s|$, by the complex Cauchy
estimate in each unit direction with radius $1/64$.

## 4. The normalized derivative and the entire cluster

For the rest of the argument take $|s|\le H=2^{-31}$. Write

$$
 B=MKM^{-1}=e^{sU} A,\quad
 F_s=\Phi_s\circ\mathcal A,\qquad f_s=\phi_s\circ\mathcal A,\qquad
 B E(C)=\exp(V f_s(C))E(F_s(C)).
$$

On $M_1\le1/64$, the map $F_s$ has Lipschitz constant at most
$(1+2^{18}H)13/20<3/4$ in norm 1. Its value at zero has norm
at most $4096H$, so this ball is invariant. The iterates from
zero converge uniformly there in the parameter to an analytic
fixed point $C_*$. We have
$\|C_*\|_1\le4\cdot4096H=2^{-17}$,
$\|C_*\|_Q\le(13/20)2^{-17}+4096H\le2^{-16}$ and
$\|C_*\|_{15/8}\le1/16$, using its equation for the latter two.
It inherits every stated symmetry.

For real $s$, the iterates in the chart are $B^j\Omega$ divided
by their constant coefficients. Since $K$ is compact, strictly
positivity improving and positive semidefinite, its simple Perron
line dominates these powers. Both endpoint pairings with that
line are strictly positive. Consequently $E(C_*)$ is proportional
to $Mh$ and $\exp(Vf_s(C_*))=\lambda_0(K)$. No estimate on the
size of the proportionality constant is being used.

Fix real $s$. Differentiating the last identity for $B E(C)$
at $C_*$ and taking the quotient by the line of $E(C_*)$ kills
the derivative of the scalar. Thus

$$
 D=F_s'(C_*)\quad\text{is similar to}\quad
 L\big|_{h^\perp}
$$

in the translation-invariant row, with the same identity on the
specified physical sectors. Explicitly the isomorphism to the
quotient sends $v$ to the class of
$e^{\widehat C_*}\sum_X v_X$. The image before quotient is the
whole mean-zero Haar hyperplane, transverse to $E(C_*)$.
Apply $M^{-1}$ and take the orthogonal representative modulo $h$.
All these maps are bounded with bounded inverse on their indicated
spaces at fixed $N$. This proves the spectral identity at the
actual Perron denominator. It does not compare projection norms
in different coordinates.

For complex $s$ use $D$ defined by the same derivative, in norm
$Q$ on the sector. The previous bounds give

$$
 \|D-\mathcal A\|_{Q\to Q}
 \le 2^{18}|s|\,16 b \le b/128 .
$$

Here the perturbation acts after the smoothing by $\mathcal A$.
The small factor $b$ is essential as $t$ tends to zero.
The free resolvent at $z$ has norm at most the reciprocal distance
to $\{b\}\cup[0,9b/16]$. Indeed, use the Hilbert estimate on
each exact support after imposing gauge and sheet constraints,
then sum the weighted norms. Translation restriction commutes
with the resolvent. A Neumann series places the spectrum in the
closed $b/128$ neighborhoods of the two sets. On
$|z-b|=b/5$ the free distance is at least $b/5$. The Riesz
projection

$$
 P_s=(2\pi i)^{-1}\oint_{|z-b|=b/5}(z-D)^{-1}\,dz
$$

is analytic with norm at most $(1-5/128)^{-1}<2$. Its rank
is constant by norm continuity, also after applying any fixed
isotypic projection commuting with $D$. At real $s$ the spectrum
is nonnegative by similarity. This gives the two real intervals
and their claimed separation. The construction applies without
sheet restriction for $N\ge5$ by the same support bounds.

## 5. Physical weights without a volume-dependent change of norm

For complex $s$ let

$$
 W_s(C)=\sum_{j\ge0}\big(f_s(F_s^j C)-f_s(C_*)\big).
$$

On $M_1\le1/64$ the derivative of $f_s$ in norm 1 is at most
$384H$, using $|f_s|\le6H$ up to $M_1=1/32$. Therefore the sum
is analytic in the interior and bounded by
$384H(2/64)\cdot4\le64H$. On $M_1\le1/128$ its derivative
costs at most $8192H$. For real $s$ put
$\ell(v)=\langle h,M^{-1}v\rangle$, linear in $v$. Then

$$
 e^{V W_s(C)}=\ell(E(C))/\ell(E(C_*)).
$$

Indeed iterate the exact chart identity using $\ell B=\lambda_0\ell$
and pass to the limit. Differentiating this equality along the
multiplication flow gives

$$
 J_G^{\rm obs}(C)=g_G(C)+W_s'(C)Y_G(C)
 =\frac{\ell(G E(C))}{V\ell(E(C))}.
$$

Use the first expression as the analytic definition for complex
$s$. On $\|C\|_Q\le1/128$ we have $J_1(C)\le2M_Q$,
$\|Y_G(C)\|_1\le48\cdot2(4+8/64)<512$ and
$|J_G^{\rm obs}|\le6+8192H\cdot512\le8$. Cauchy with radius
$1/256$ at $C_*$ bounds its norm-$Q$ derivative by 2048.
The stronger fixed-point radius also gives
$\|Y_G(C_*)\|_Q\le4096$.

Let $O_G=(G-\langle h,Gh\rangle)/\sqrt V$. At real $s$ we obtain
the exact identity

$$
 \langle hO_G,L^n hO_G\rangle
 =(J_G^{\rm obs})'(C_*)D^n Y_G(C_*).
$$

In fact start at the chart of $e^{vG}E(C_*)$, advance $n$ times
by $F_s$ and differentiate the final observable at $v=0$. The
ratio being differentiated is
$\langle h,G L^n e^{vG}h\rangle/(V\langle h,e^{vG}h\rangle)$,
since $M$ commutes with $G$. Its derivative subtracts precisely
the squared mean divided by $V$. This includes $n=0$.

Consequently the **squared physical projection** onto the band is

$$
 w_G(s)=(J_G^{\rm obs})'(C_*)P_s Y_G(C_*).
$$

For example, sum the moment identity into the two resolvents
near infinity, continue on their common resolvent set off the real
spectra to the contour, and integrate. Use the centered sector
for the physical resolvent. Equivalently use the finite-volume
similarity above. The right side continues holomorphically with
bound $2048\cdot2\cdot4096=2^{24}$. Only the real parameters
have a physical interpretation.

Take $\sum_i u_i^2=1$. At $s=0$ distinct elementary faces
have an unpaired link, even at period two. The product around
each face is Haar and the half trace has variance $1/4$. Thus
$w_G(0)=1/4$ by the exact free spectrum. Cauchy on the $s$ disk
gives, for $0\le s\le2^{-62}$,

$$
 |w_G(s)-1/4|\le 2^{24}\frac{s}{H-s}\le1/8 .
$$

The result controls every normalized real plane combination.
A uniform estimate for the unnormalized Haar coordinate vectors
would not have established this physical statement.

## 6. Branches, limiting measure and time

For $N\ge3$ the axis permutations act on the free band by
permuting the three plane sums. Orientation reversals preserve
the real half trace. This representation is the direct sum of
the constant line and the irreducible plane of coefficients
summing to zero. By the isotypic ranks above these occur once
each throughout the continuation. Each restriction of $L$ on
the band is therefore scalar. This argument keeps the entire
degenerate subspace even at crossings.

The unit coefficient of $U_1$ has squared components $1/3$ and
$2/3$ on these representations. Centering and multiplication by
$h$ intertwine the symmetry, as do the physical projections. Thus
the squared weights of the two orthogonal components in the band
are at least $1/24$ and $1/12$, respectively. Write $\rho_N$ for
the larger eigenvalue. For $N=2$ only the full-band bound is
asserted. It would be unjustified to assign the rank-three
argument to the additional winding pairs.

Let $C_0$ be the earlier uniform static upper bound on $S_N(0)$.
At every $N\ge3$, positivity gives

$$
 \rho_N^n/24\le S_N(n)\le C_0\rho_N^n .
$$

In particular for $n\ge1$ the difference between $\log\rho_N$
and $\log S_N(n)/n$ in absolute value is at most
$\max(\log24,|\log C_0|)/n$. By the previous fixed-delay
convergence, $\log\rho_N$ is Cauchy as $N\to\infty$
(first choose $n$ large, then compare volumes). This proves
both iterated and joint root limits in Section 1. For consecutive
ratios the same interchange holds. They are nondecreasing by
log convexity, bounded above by $\rho_N$, and the ratio at
delay $n$ is at least $(S_N(n)/S_N(0))^{1/n}$ for $n\ge1$.
Taking $-\log(\cdot)/a$ preserves these limits at fixed $t>0$.
The unscaled correlators themselves tend jointly to zero by
the existing $15/16$ bound.

The limiting fluctuation measure is the previous weak limit on
$[0,15/16]$. The two closed intervals retain all mass. A continuous
cutoff equal to one on the upper interval and zero on the lower
passes the band weight to the limit. Along a subsequence the two
branch locations and masses converge by compactness. This proves
that the limiting upper part is a sum of at most two atoms with
weight at least $1/24$ at $\rho=\lim\rho_N$. Coincident atoms
add. In the cyclic fluctuation space this yields an isolated top
point, while the uniform finite-volume gap asserted here is only
from the whole band to its complement. In particular
$S(n)/\rho^n\to\nu(\{\rho\})$ by dominated convergence. No exchange
for separately rescaled amplitudes is assumed when branches merge.

## 7. Failure tests and boundaries

* A product-Haar calculation alone gives $S_N(n)=b^n/4$ at
  $s=0$. A direct operator-norm perturbation of $M$ then loses
  uniformity exponentially in volume. The chart and its left
  functional remove that loss for the small interval proved here.
  The analytic bounds cease to certify weights before they can
  cover the earlier full contraction region. This is a limitation
  of the estimates, with no evidence of a transition at the cutoff.
* Even an isolated pair of levels can lose its upper edge in
  the weak limit if its higher weight tends to zero. For example
  give $x<y$ positive masses $1-1/j,1/j$, respectively, with
  $0<x<y<15/16$. Alternatively the uniform measures on finer
  equally spaced grids of $[x,y]$ tend to a continuous measure
  having no atom at $y$. These logical controls explain the
  remaining possibilities outside the proof. Neither is a
  counterexample in the Wilson model.
* At $t=0$ the normalized transfer has rank one. At $t>0$
  there is no asserted lower gap uniform as $t\downarrow0$.
  A different period, nonzero momentum, a local unscaled
  insertion or a changing time step requires its own analysis.
* The companion finite checks exercise counts, inequalities,
  a finite chart model and spectral failure controls. Lean checks
  scalar implications only. The analytic estimates, operator
  identifications and limiting arguments require mathematical
  review. The stationary limit and contraction are inherited
  inputs. There is no external certification, microscopic TECT
  derivation, continuum construction or Yang-Mills mass-gap claim.
