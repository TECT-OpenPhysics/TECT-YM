# The symmetric plaquette branch separates from the doublet

## 1. Statement

Take the four-dimensional Euclidean SU(2) Wilson row with periodic
cubic space of period $N\ge3$, volume $V=N^3$, and two-sided stationary
time of fixed step $a>0$. Haar measure on each link is normalized.
Let $P_f$ be the fundamental half trace around an elementary spatial
square. Write $U_i$ for its sum in plane orientation $i$, $U=\sum_i U_i$,
and use the following kernel and physical normalization:

$$
 A(x,y)=z(t)^{-3V}\exp(t\sum_e x_e\cdot y_e),\quad
 z(t)=\int_{S^3}e^{t x_0}\,dx,\quad M=e^{sU/2},\quad
 K=MAM,\qquad L=K/\lambda_0(K).
$$

Here the dot product is on unit quaternions. Restrict the gauge-invariant
zero-momentum sector to vectors even under the three closed center sheets.
Remove the positive Haar-unit Perron vector $h$. Write $\rho_S$
and $\rho_D$ for the upper-band eigenvalues on the symmetric line
and the sum-zero doublet of plane orientations, with $N$ implicit.
For $N\ge5$ the same top-band statements hold without the sheet
restriction. The period-two cluster has twelve modes and is excluded
from the splitting assertion.

Use the same interval as in the band audit:

$$
 0<t\le13/10,\qquad 0<s\le2^{-62},\qquad
 k=z'(t)/z(t),\quad x=k^2,\quad b=k^4,\quad
 a_2=I_3(t)/I_1(t).
$$

The symbol $a_2$ is the spin-one link multiplier. It has no time
units. Define

$$
 C_2(t)=3\left(\frac{x}{4(1-x)}
       +\frac{3xa_2}{4(1-xa_2)}-\frac{x^2}{1-x^2}\right),
 \qquad F(s,t)=C_2(t)s^2+\frac3{64}s^4 .
$$

For every such period and in the full thermodynamic limit,

$$
 \boxed{\left|\frac{\rho_S-\rho_D}{b}-F(s,t)\right|
       \le 2^{77}t^2s^4+2^{109}s^6\le F(s,t)/512.}
$$

Here $C_2(t)\ge t^2/128$. The first nonzero coefficient of the
physical transfer difference is **$bC_2(t)$ at order two**.
The fourth-order term displayed in $F$ is the small-$t$ limit
of the fourth coefficient of the difference divided by $b$.
Its explicit error matters when $t$ can be arbitrarily small.

The symmetric mode has the larger transfer eigenvalue and the
lower energy. Writing $E_i=-\log(\rho_i)/a$ and using the audited
band enclosure gives the positive separation

$$
 \frac{128}{129a}\frac{511}{512} F(s,t)
 \le E_D-E_S\le
 \frac{128}{127a}\frac{513}{512} F(s,t).
$$

For fixed $t>0$ the energy difference starts with $C_2(t)s^2/a$.
For one plane sum the amplitude after division by the leading
exponential now has a joint large-space, large-time limit. The
normalization uses each volume's own leading eigenvalue. Section 7
states exactly which limits this covers.

We use the support chart, stationary $15/16$ contraction, physical
similarity, full band isolation, symmetry labels and fixed-delay
thermodynamic results of the preceding band argument and its audit.
The new issues are the sign of the mixing, the two small parameters,
and control of the leading amplitude. No representation cutoff is used.

## 2. Short closed surfaces and the selection rule

A product of plaquettes can contribute to a Haar integral only if
the faces of odd multiplicity have zero mod-two boundary. Indeed
flipping any individual link by the nontrivial central element
tests its parity. The same rule applies with free transfer factors
and their reduced resolvents inserted, because free transfer
commutes with each link flip. We will use this rule even for odd
periods, where a global flip of all plaquettes need not be available.

Here is the complete small-support fact. For $N\ge3$, a nonempty
set of at most seven faces with zero boundary consists of the six
faces of one elementary cube. To prove it, put one binary mark
on each dual edge crossing a selected face. The sum around every
dual square vanishes mod two. The parity on parallel straight
windings is then common to all $N^2$ lines of that direction,
so it is zero for a set of size below nine. The marks are a
difference of binary site values. One can integrate them from a
base point, since paths are related by square interchanges, backtracks
and the three period shifts. Thus the marks form a cut. Each
nonconstant coordinate line costs at least two edges, and every
line costs an even number.

There can be at most three nonconstant lines. If one direction
is constant throughout, each nonconstant line of another direction
is repeated at least $N$ times. Two active directions would cost
at least $2N$ lines, while just one would cost $N^2$. Thus all
three directions are active and there is exactly one nonconstant
line in each. Off the exceptional line in any one direction, the
other parallel lines are constant and agree. Indeed the transverse
torus minus one point is connected, and adjacent constant lines
of different colors would give at least $N$ nonconstant transverse
lines. The three background colors agree by intersection of the
three complements. Every exceptional site must therefore belong
to all three exceptional lines. Their intersection contains at most
one site. A nontrivial cut isolates just that site and gives a cube.

For coefficient calculations it is convenient first to keep all
translations in the gauge-invariant sheet-even space. The free
eigenspace at $b$ has orthonormal basis $p_f=2P_f$ over all faces,
by the free harmonic classification and unique bivalent singlets.
Let $P$ be its projection and $Q=1-P$ **including the vacuum**.
They commute with the individual link flips. The zero-momentum
basis is $e_i=V^{-1/2}\sum_{f\parallel i}p_f$.
The unnormalized transfer $B=MKM^{-1}=e^{sU}A$ can be reduced to
the free band by writing its perturbed invariant subspace as the
graph of $X(s):P\to Q$, $X(0)=0$. At fixed finite volume it exists
analytically near zero. The graph equation
$Q B(P+X)=X P B(P+X)$ has invertible linearization $QAQ-b$
on the range side. Equivalently one can iterate its rearrangement
with this fixed inverse on a small ball. This local neighborhood
is used only to compute coefficients.

At degree $j$ the reduced map $P B(P+X)$ is built from words of
total degree $j$ in face insertions, with free multipliers,
projections and reduced inverses between them. This follows by
recursion from the graph equation and the expansion of $e^{sU}$.
Any product of intermediate band maps retains this property since
the inserted projection commutes with link flips. A matrix element
between two basis faces adds two more faces. Hence orders 1, 3 and
5 vanish by the short-surface rule. The same argument for the
one-dimensional vacuum block, without the two extra faces, makes
the odd coefficients of $\lambda_0$ vanish through degree five.
In particular division by the true Perron factor preserves these
zeros. This is a finite-order selection rule, with no assumption
of a global $s\mapsto-s$ symmetry.

## 3. The second coefficient and the vacuum cancellation

At first order the graph coefficient is
$b(b-QAQ)^{-1}QUP$. Multiplying back into the band shows that the
quadratic coefficient of the unnormalized band map divided by $b$
is

$$
 P U Q\, H(A)\, Q U P,\qquad H(r)=\frac12+\frac{r}{b-r}.
$$

Indeed $PU^2P/2$ supplies the half, $PUP=0$, and the excursion
through $Q$ supplies the fraction. Here the first-order term vanishes as a full matrix, so no choice
of basis within the free band affects this coefficient. In the
zero-momentum subspace axis symmetry makes the reduced map a
matrix with common diagonal and common off-diagonal entries at
every order. The denominator $\lambda_0$
equals one at zero and changes this coefficient only by a scalar
matrix. It drops out of the difference. One must still keep
the intermediate vacuum in $Q$.

Take different plane orientations and faces $f,g$ of those types.
The short-surface rule forces the two inserted faces to be $f,g$
in either order. Since $U=\sum p_f/2$, the off-diagonal entry is

$$
 \frac14\left(\langle p_f^2,H(A)p_g^2\rangle+
                    \langle p_f p_g,H(A)p_f p_g\rangle\right)
$$

with $H$ used off the band. In the first pairing $p_f^2$ is the
sum of 1 and the spin-one character around $f$. The latter has
exact support $f$ and is orthogonal to the corresponding tensor
on $g$. This leaves $H(1)$. If the faces share no link, the second
pairing is $H(b^2)$ since the product is normalized and uses eight
fundamental links. Then $H(1)+H(b^2)=0$ exactly. Even pairs meeting
at a single vertex cancel. There is no remaining extensive term.

A check using the symmetric kernel $K$ gives the same rule.
For a free intermediate eigenvalue $r$, the direct second-order
coefficient of $K$ between band vectors, with the two $U$ factors
understood, is $(b+r)/4$. The excursion from two first derivatives
adds $(b+r)^2/[4(b-r)]$. Their sum divided by $b$ is $H(r)$,
including at $r=1$. Omitting the latter channel would leave a
spurious off-diagonal contribution from every distant pair.

If $f,g$ share a link, their six other links are distinct and
fundamental. Conditional on the shared link, the two remaining
staples are independent Haar quaternions. The product $p_f p_g$
has squared norm one. As a function of the shared quaternion $q$,
up to orientation choices it is $4(q\cdot v)(q\cdot w)$ with
independent uniform $v,w$ on $S^3$. Its projection on the constant
link is $v\cdot w$, with squared norm $1/4$. The traceless
quadratic is the spin-one part (the doublet tensor square is
singlet plus triplet). It has squared norm $3/4$. Hence the
entry for a shared pair is

$$
 \frac14\left[H(1)+\frac14 H(k^6)+\frac34 H(k^6 a_2)\right].
$$

Each $f$ has four neighbors of the specified perpendicular
orientation, two at each of its two links parallel to the common
axis. The translation sum contributes $4V/V=4$. The symmetric
minus doublet eigenvalue of a three-by-three matrix with common
diagonal and common off-diagonal is three times its off-diagonal.
Using $H(1)=-H(b^2)$ gives exactly $C_2(t)$ of Section 1.

For the sign, the link series in the audit gives
$t/5\le k\le t/4$, since $1/k=4/t+I_3/I_2\le4/t+t/6$.
Consequently $x\le(13/40)^2$ and $x/(1-x^2)<1/8$.
Dropping the nonnegative triplet contribution proves

$$
 C_2\ge 3x(1/4-x/(1-x^2))\ge3x/8\ge t^2/128 .
$$

This determines the first nonzero term at each fixed $t>0$.
A bound on the next term independent of $t$ alone would still
allow a loss of the sign as $t$ approaches zero.

## 4. A uniform analytic bound with room for the sixth order

The finite-volume power series of Section 2 is insufficient
for a uniform conclusion. We give new radius estimates in the
audited coordinates. We need a disk in $s$ large enough to
control a sixth-order error against a fourth-order signal.

### Free map at complex temporal coupling

In addition to all real $0<t\le13/10$, allow complex $|t|\le1/4$.
The latter disk is only an analytic device. The link coefficients
are $a_d=B_d/B_0$ with

$$
 B_d=\sum_{\ell\ge0}\frac{(t/2)^{d+2\ell}}{\ell!(d+\ell+1)!}.
$$

On the disk the factor left after removing the leading monomial
differs from 1 by at most $\exp(1/64)-1\le1/63$.
Hence $|t|/5\le|k|\le|t|/3$ and $|a_d|\le(|t|/3)^d$
for $d\ge1$, by $(d+1)!\ge 2^d$ and the ratio of the two
series factors being bounded in modulus by $64/62$.

Use the center-even physical sector for this disk, including at
large periods. An assignment of twice-spins has even total degree:
the odd edges form circuits with even total winding in every
direction, so their total length is even, also for odd $N$.
On the nonconstant sector the minimum total degree is four and
degree four consists only of fundamental squares. Indeed there
are no loops of length one or two, there is no unpaired leaf,
and the nonempty odd cycle requires at least four links.
Every other multiplier divided by $b$ is bounded by
$(5^4/3^6)|t|^2<9/16$. The divided free map thus extends
analytically to $t=0$ as the square projection. These bounds on
the diagonal multipliers also hold in operator norm by orthogonal
decomposition on each exact support. The uniform estimates, or
Cauchy on the diagonal entries, give operator analyticity. Every
multiplier used here is even in $t$ on this sector.

### Smaller input radius for the spatial map

Recall the audited chart. For each nonempty link set $X$, $c_X$
has mean zero on each link of $X$ and is constant elsewhere.
The commuting creators $T_X=|c_X\rangle\langle1_X|$ on those
links, extended by identity, give $E(C)=\exp(\sum_X T_X)1$.
Intersecting creators have zero product. The chart parametrizes
Haar-mean-one vectors with a finite logarithmic inverse.
Work with translation-invariant gauge and sheet invariant arrays.
For $r\ge1$ write

$$
 M_r(C)=V^{-1}\sum_X|X|r^{|X|}\|c_X\|_2,\qquad
 J_r=r\partial_r M_r .
$$

The array map of $A$ is $\mathcal A$ acting on each support.
By the free bounds, including the real-parameter bounds of the
audit, in the indicated sector

$$
 \|\mathcal A\|_{1\to3/2}\le1/2,\qquad
 \|\mathcal A/b\|_{1\to3/2}\le(3/2)^4,\qquad
 \|\mathcal A/b\|_{1\to1}\le1.
$$

For real $t$, size $m\ge4$ uses $k^m$ and smaller supports use
the free bound $9b/16$. For complex $t$ the degree is at least
the size, and for degree $j\ge6$ the weighted ratio is bounded
by $(3/2)^j5^4 |t|^{j-4}/3^j$, maximized at six.
These estimates include the extension at zero for the divided map.

Write $\Phi_s$ for the chart map of multiplication by $e^{sU}$
followed by normalization to constant coefficient one.
Its vector field $Y$ is the nonconstant part of
$\exp(-\sum T_X)U E(C)$. We use the local estimate in the audit,

$$
 M_r(Y)\le12 r^4 e^{8M_r}(4+8J_r).
$$

The factor 12 uses at most $3V$ faces and the square-root cost
of sixteen orthogonal support outputs on one face. Creators
disjoint from the face cancel before estimating. This estimate
applies also for the smaller radii used here.

Set $R=2^{-18}$. Begin at $M_{3/2}\le1/16$ and run along
any complex spatial ray of length $u\le R$, with $r=3/2-8192u$.
While $M_r\le1/8$ we can use $e^{8M_r}<3$, and the upper
right derivative is at most

$$
 36(3/2)^4(4+8J_r)-(8192/r)J_r\le729 .
$$

Since $729R<1/16$, the bootstrap closes. Also $r\ge47/32$,
so $J_1\le2M_r$ by $m(32/47)^m\le2$ for positive integers $m$
(check through three and then ratios). This gives $M_1(Y)\le216$.
Existence and analytic dependence follow as in the audit by
solving on a unit time interval with the field multiplied by
the complex endpoint. In particular

$$
 M_1(\Phi_s(C)-C)\le216|s|,\quad
 \|\Phi'_s(C)-I\|_{3/2\to1}\le4608|s|
 \quad(M_{3/2}(C)\le1/64).
$$

The derivative uses a Cauchy margin of $3/64$. The map
$\Phi_s\mathcal A$ takes the $M_1$ ball of radius $1/64$ into
itself, since its value at zero costs at most $216R$ and the
Lipschitz constant is at most $(1+4608R)/2<3/4$.
Its fixed point $C_*$ is analytic by iteration. The quotient
derivative is

$$
 D/b=\Phi'_s(\mathcal A C_*)\,(\mathcal A/b).
$$

For real parameters this is exactly similar to $L/b$ on the
centered sector. Indeed the constant-normalized iterates of
$B$ give $E(C_*)=cMh$ with $c=\langle1,Mh\rangle^{-1}$.
Differentiating and projecting off $h$ gives the intertwiner
$c^{-1}(I-|h\rangle\langle h|)M^{-1}E'(C_*)$ of the audit.
The scalar growth is $\lambda_0(K)$ and the tangent removes
its derivative. This identification needs only finite-volume
invertibility. No uniform condition number is used.

### The two labeled analytic functions

In $M_1$, the perturbation of $\mathcal A/b$ costs at most
$\delta=4608(3/2)^4R<9/100$. Both free block projections cost
at most one, since they are orthogonal on each support. The
free complement costs at most $9/16$. For clarity, if the
complement is $C$ and the perturbation has blocks $E_{ij}$,
the upper graph solves

$$
 X=(I-C)^{-1}(E_{21}+E_{22}X-XE_{11}-XE_{12}X).
$$

The lower graph has the same norm estimates by solving
$Y=(-E_{12}-E_{11}Y+YE_{22}+YE_{21}Y)(I-C)^{-1}$.
On the graph balls of radius $1/2$ the two size bounds are
at most $(16/7)\delta(3/2)^2<1/2$, and the Lipschitz bounds
are at most $(32/7)\delta(3/2)<1$. The graphs are analytic
and complementary. The upper restriction in the free basis
is $I+E_{11}+E_{12}X$, within $3\delta/2$ of identity. Permutations
of axes commute with the construction, so the symmetric line
and doublet still give analytic scalars. At positive real
parameters these are the audited ratios $\rho_S/b,\rho_D/b$.
Thus their difference $d_N$ satisfies

$$
 |d_N(s,t)|\le3\delta<1/3,\qquad |s|\le R,
$$

both for the real temporal interval and the auxiliary temporal
disk, uniformly in volume. On the disk $d_N$ is even in $t$.
The analytic functions agree with the finite-volume Taylor
calculation at positive $t$ by identification of the symmetry
labels near $s=0$. This avoids a volume-dependent estimate on
the full vacuum term of the raw resolvent.

## 5. The limiting fourth coefficient

Put $c_{4,N}(t)=[s^4]d_N(s,t)$. To calculate its value at zero,
use only the analytic extension. The physical kernel at $t=0$
is rank one and has no propagating excitation.

At $t=0$, $\mathcal A=0$ on the arrays and
$D/b$ in the extended sense is $\Phi'_s(0)P$, with $P$ now
restricted to the zero-momentum square subspace. Its upper
block on the free graph is $P\Phi'_s(0)P$ because the columns
from the complement vanish. Projecting a gauge-invariant
chart vector onto a fundamental face gives the same coefficient
as projecting the associated mean-one row vector. Indeed a
partition of a square into two or more nonempty proper supports
would have a leaf in each nontrivial proper subgraph. Every
such invariant tensor vanishes. This also applies upon
differentiation along invariant directions.

The derivative of normalized multiplication on a free input
$e_j$ is therefore read by $e_i$ as the covariance of $e_i,e_j$
under the **single-row** law proportional to $e^{sU}$. In
particular its off-diagonal entry equals

$$
 \frac4V\,\partial_i\partial_j
 \log\int\exp\left(\sum_l s_l U_l\right)\,d\mathrm{Haar}
 \bigg|_{s_l=s},\qquad i\ne j .
$$

To find total degree six before differentiating, divide out
each face's independent scalar $\int e^{s_i P_f}=z(s_i)$.
In each remaining factor expand the mean-zero part of
$e^{s_i P_f}/z(s_i)$. A nonconstant term with a private link
integrates to zero over that link. An odd-power selection must
have its odd faces forming a closed surface. If there are none,
at most three distinct faces occur through degree six. Any such
set has a private link, since two distinct elementary faces
share at most one link at $N\ge3$. If odd faces occur, the
short-surface lemma requires exactly a cube, all six powers
linear. Thus the first mixed term of the logarithm is the cube
contribution. There are $V$ cubes, each with two faces in
each orientation.

Orient the faces coherently, which does not change the real
half traces. On each of twelve links the doublet matrix and
its conjugate integrate to a pair of index deltas divided by
two. At each of eight vertices the deltas identify the three
incident face corners, leaving one free doublet index. The six
half traces contribute another $2^{-6}$. Hence

$$
 \int\prod_{f\subset\partial\text{cube}}P_f
 =2^{8-12-6}=2^{-10},\qquad
 [\text{mixed degree six}]\log Z=V2^{-10}s_1^2s_2^2s_3^2 .
$$

After two distinct derivatives the prefactor $4/V$ gives
$s^4/64$ off diagonal. Multiplication by three yields
$c_{4,N}(0)=3/64$ for every $N\ge3$. This term accounts for
the sign even when the second coefficient tends to zero.

## 6. Uniform remainder and energy order

On the two temporal domains, Cauchy gives
$|c_{4,N}(t)|\le2^{72}/3$. For $0<t\le1/8$, evenness on the
temporal disk and another Cauchy estimate give

$$
 |c_{4,N}(t)-3/64|
 \le(2^{72}/3)\frac{16t^2}{1-16t^2}\le2^{77}t^2 .
$$

For $t\ge1/8$ the same last bound follows directly from
$2^{72}/3+3/64\le2^{77}/64$. Since degree five vanishes,
the sum from degree six is at most
$(1/3)(s/R)^6/(1-s/R)\le2^{109}s^6$.
Now $2^{77}s^2\le2^{-47}$, while $2^{109}s^2\le2^{-15}$.
Compare the first error with $t^2 s^2/128$ and the second
with $3s^4/64$ separately. This proves the relative error
in Section 1. The coefficient, sign and bounds hold for the
full spatial limit by the audited convergence of each label.
In particular the estimate itself gives the leading coefficient
of the limiting difference without differentiating a weak limit.
The energy inequalities follow by the mean value theorem for
$\log$ using the two ratios in $[127/128,129/128]$. The expansion
of the energy difference follows since both ratios tend to one.

## 7. What can be exchanged

Let $S_N(n)=\langle\psi,L^n\psi\rangle$ with
$\psi=(U_1-\langle h,U_1h\rangle)h/\sqrt V$.
Use the audited physical weights $w_{S,N},w_{D,N}$ for this
single orientation. They converge separately to $w_S,w_D$
and satisfy $w_{S,N}\ge2/25$, $w_{D,N}\ge4/25$.
Write $C_0$ for the uniform static upper bound. Since
$\rho_D/\rho_S\le1-\gamma$ with
$\gamma=(128/129)(511/512)F(s,t)$, and the rest of the spectrum
has ratio at most $73/127$, we obtain

$$
 0\le S_N(n)/\rho_{S,N}^n-w_{S,N}
 \le C_0\max(1-\gamma,73/127)^n .
$$

This gives the joint and both iterated limits

$$
 \lim_{N,n\to\infty} S_N(n)/\rho_{S,N}^n
 =\lim_{n\to\infty}S(n)/\rho_S^n=w_S\ge2/25 ,
$$

where in this display the unsubscripted $\rho_S$ is the
thermodynamic value. Dividing also by $S_N(0)$ passes through
the limits because it converges to a positive number. For a
pure sum-zero source use its own leading doublet rate and the
lower-band ratio $73/127$. These assertions concern ratios
at the corresponding volume. Using the infinite-volume rate
at every finite volume would introduce the factor
$(\rho_{S,N}/\rho_S)^n$. Convergence of the rates alone does
not control this factor for arbitrary joint sequences.

At $s=0$, $S_N(n)=b^n/4$ and the combined weight is $1/4$.
At any fixed $s>0$ only the symmetric contribution survives the
leading normalization at long time. In fact the audited bound
for a unit symmetric source gives
$(1/4-2^{45}s)/3\le w_S\le(1/4+2^{43}s)/3$.
Thus the amplitude approaches $1/12$ as $s$ decreases to zero
**after** long time. At each fixed finite volume continuity
at fixed delay gives $1/4$ in the reverse order. The same
fixed-delay continuity holds after the spatial limit since the two
band weights converge to their free values by the audited
unit-source estimates, the remaining mass tends to zero by
the static bound there, and both locations tend to $b$.
Consequently the spatial and temporal limit interchange at
fixed positive couplings does not extend uniformly to switching
off the spatial coupling.

## 8. Verification boundary

The finite controls test small periodic incidence, the cube
contraction, representation weights, the reduced coefficient
and exact inequalities. The periodic control grows a partial
surface at an exposed edge,
then compares it with cube boundaries indexed by the actual normal
axis. In a first test the comparison used the pair enumeration index
as the normal. That convention failed and is now explicitly checked.
The shared-link control uses the fourth Haar moment on the unit
sphere and a signed-axis second-moment rule only for the two
independent staples. The symmetric-kernel check tests the reduced
formula on rational link inputs, without treating them as measured
Wilson coefficients. Auxiliary scalar Lean statements leave
the operator and thermodynamic arguments analytic. This result
uses the previously audited physical fluctuation space. It does
not concern an ordinary infinite-row momentum vector, nonzero
momenta, a changing regulator, a microscopic TECT derivation or
a continuum Yang-Mills mass gap. Independent mathematical review
is pending.
