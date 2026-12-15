# Adversarial checks on the momentum-resolved Wilson band

## 1. Decision and fixed inputs

The outer separation, rank, paired momenta, limiting energies and
strict diagonal energy difference of the momentum band survive this
internal audit. Two stronger bounds follow. With the notation below,
$$
 \|W_N(p)-I/4\|_2\le 2^{55}s^2,\qquad
 E_1(p_*)-E_1(0)\ge {128\over129a}(1/16-2^{-18})F>0
 \quad(s>0).
$$
The first estimate includes zero spatial coupling. The second uses
the limiting energy, and does not assert monotonicity or a nonzero
second derivative. All norms on physical matrices below are Euclidean
operator norms unless specified.

Use the four-dimensional Euclidean SU(2) Wilson transfer at fixed
spacing with normalized product Haar measure, periodic cubic space
of side $N\ge3$, volume $V=N^3$, stationary time step $a>0$ and
$0<t\le13/10$, $0\le s\le2^{-62}$. A link is a unit quaternion.
Write $P_i(x)$ for the fundamental half trace of the square normal
to axis $i$ at $x$, $U=\sum_{x,i}P_i(x)$, $M=e^{sU/2}$,
$$
 A(X,Y)=z(t)^{-3V}e^{t\sum_e X_e\cdot Y_e},\qquad
 z(t)=\int_{S^3} e^{tq_0}dq,\qquad K=MAM,\quad L=K/\lambda_0(K).
$$
The positive Perron function $h$ has Haar norm one. Work in the
gauge invariant row, even under all three center sheets, off the
Perron line. All spins are included. From period five the sheet
restriction can be dropped for the real spectral conclusions.
No gauge fixing is used. Keep the stationary boundary law, reflection
$n\mapsto-n$ and physical delay $na$.

We reuse three analytic inputs from the centered and local path
arguments and the fluctuation audit. They are the $15/16$ centered
contraction, local stationary convergence, and the single-link
conditional transport bound $1/\sqrt{12}$ per unit change in the
linear field. We also use the Haar representation decomposition.
The previous answers were known. The methods below test the
momentum extension by a linkwise norm, a direct contour response,
a polynomial sign approximation, a one-sided transfer expansion and
an index contraction on the closed cube. This is neither outside
review nor a formalization of the analytic inputs.

## 2. Test the multiplicities before estimating a gap

For $p\in(2\pi/N)\mathbb Z^3$ choose a lift modulo $2\pi\mathbb Z^3$.
Set $d_i=\sum_{j\ne i}\hat e_j/2$, $G=\sum_{x,i}u_i e^{ip\cdot(x+d_i)}P_i(x)$,
$$
 \Psi_N(p)u={1\over\sqrt V}(G-\langle h,Gh\rangle)h .
$$
Translation by $y$ gives the character $e^{-ip\cdot y}$.
Conjugation sends $(p,u)$ to $(-p,\bar u)$. Summing a geometric
progression in each coordinate gives orthogonality of different
characters. Pairing without conjugating can give zero even for the
static weight when $2p\ne0$ modulo periods. At a self-inverse point
there is one fiber with its real structure. Counting two independent
fibers there doubles the answer. Centering affects only momentum zero.

Changing lifts by $2\pi m$ multiplies the columns by
$J_m=\operatorname{diag}_i(-1)^{\sum_{j\ne i}m_j}$. Under a signed
permutation $R$, the difference $R d_i-d_{Ri}$ is integral and is
absorbed into the base. Orientation reversal preserves the trace.
With $D_R$ the axis permutation on the three labels, the action
at $Rp=p+2\pi m$ is $J_mD_R$. Composition follows from
$D_R J_m D_R^{-1}=J_{Rm}$. Inversion and complex conjugation give
real symmetric physical moments in this convention. Along the body
diagonal near zero the whole permutation group acts, with one
constant line and the irreducible sum-zero pair. At general $p$
only the actual stabilizer constrains multiplicities.

Write $B_j=\sum_{l\ge0}(t/2)^{j+2l}/(l!(j+l+1)!)$,
$a_j=B_j/B_0=I_{j+1}(t)/I_1(t)$, $k=a_1$, $b=k^4$.
The Haar multipliers on a labeling are products of $a_j$ with
$j$ twice spin. Consecutive series terms give
$B_{j+1}/B_j\le t/(2j+4)$ on the real interval, and
$1/k=4/t+B_2/B_1$. Thus $t/5\le k\le t/4$ and $a_j\le k^j$.
A singlet cannot have a leaf. The odd labels form circuits, whose
total winding components are even by the three sheets. Hence total
degree is even, including at odd periods. A nonempty all-even
labeling requires at least three edges. Odd supports of size at
most four must form a square, since a winding triangle fails a
sheet and there are no digons. A closed four-step lift with no
retracing is a square. Its bivalent singlets are unique. These full
traces are orthonormal. Each normal gives a free orbit of size $V$,
so each character occurs once per normal. Other degrees are at
least six, hence cost at most $k^2b$. Without the sheet test,
windings at three and four can be higher than or level with the
band. From five their cost is at most $kb$. Neither case at five
or above reaches $9b/16$. A period-two digon pair explains why the
argument is restricted to $N\ge3$.

## 3. A second norm without any count of momenta

Let $X$ be an exact nonempty support, with Haar mean zero separately
on each of its links. Use $T_X=|c_X\rangle\langle 1_X|$ extended by
identity and $E(C)=\exp(\sum_X T_X)1$. Intersecting creators have
zero product. Disjoint ones tensorize, so the finite logarithm in
this commutative nilpotent algebra inverts the chart. Its derivative
maps bijectively to the constant-coefficient-zero hyperplane. Free
evolution gives $AE(C)=E(\mathcal A C)$ by factorization. All
coordinate changes here are bounded at fixed $N$. No comparison of
their Hilbert condition numbers across volumes will be used.

For each actual link $e$ put
$$
 S_e(r)=\sum_{X\ni e}r^{|X|}\|c_X\|_2,\quad
 D_e(r)=r\partial_r S_e(r),\qquad S(r)=\max_e S_e(r).
$$
This norm handles arbitrary superpositions. Indeed write
$GE(C)=Vg_G(C)E(C)+E'(C)Y_G(C)$, also allowing $G=U$.
For a single face conjugate its multiplication by the exponential.
Only creators touching the face remain, at most four on each side.
A repeated outside link gives zero. Otherwise outside support is
fixed and the at most sixteen orthogonal face outputs cost a factor
four by Cauchy-Schwarz. The two exponential sums cost $e^{8S}$
since a face meets at most $4S$ total weighted input. For output
through $e$ count first the at most four faces through $e$.
Otherwise mark an input containing $e$ on either side. A marked
$X$ meets at most $4|X|$ faces. Its multiplicity cancels the
corresponding factorial index. For $r\ge1$ this gives
$$
 |g_G|\le3e^{8S},\qquad S_e(r;Y_G)\le4r^4 e^{8S}(4+8D_e).
$$
Use $\|u\|_2\le1$. In particular one may use the looser factor
12 in place of 4. On a shrinking radius the negative derivative
is attached to the **same** maximizing link. Taking an upper right
derivative over the finitely many maximizers preserves the bound.

For comparison, in the earlier summed character norm the incident
estimate follows by summing over the $V$ translates of $e$ for a
single character and dividing by $V$. A support with stabilizer
$H$ appears with its actual multiplicity in this sum. Its character
projection averages the stabilizer action with the conjugate
character, which can annihilate it. Products have the sum character
only after summing translates of the whole multilinear map. Then
the triangle inequality costs the convolution of the character
norms. A normalized full-trace vector has the earlier norm
$4\|u\|_1/\sqrt V$, whereas the linkwise norm at radius one is
$2\max_i\sum_{j\ne i}|u_j|/\sqrt V$. The common volume factors cancel
on the band as maps between the same coordinate norms. Neither is
a physical weight. We retain the earlier summed norm for a matrix
column-sum bound in Section 6.

### Radius and outer gap

The following estimates work in either norm. In the summed one use
the factor 12, from $3V$ faces, the factor four and $1/V$, with
the derivative mark on the summed norm. Write the flows of $Y_U,g_U$
as $\Phi_s,\phi_s$ with initial values identity and zero. Then
$e^{sU}E(C)=e^{V\phi_s(C)}E(\Phi_s C)$.
Put $Q=4/3$, $R=2^{-17}$. On the auxiliary complex disk $|t|\le1/4$
use the sheet-even space. After factoring the leading term of
$B_j$, the relative tail is bounded by $\sum_{l\ge1}64^{-l}=1/63$.
Thus $|k|\ge |t|/5$, $|a_j|\le(|t|/3)^j$ for $j\ge1$.
The free map divided by $b$ extends evenly to zero with value the
square projection. On complementary degree $j\ge6$ its cost
from radius one to $Q$ is at most $5^4(Q/3)^j|t|^{j-4}$.
At real $t$ the corresponding bound is $Q^j k^{j-4}$.
Thus $\mathcal A/b$ costs at most $Q^4$, and $\mathcal A$
at most $1/2$. At radius one the free complement costs at most
$9/16$ after division. These estimates hold separately on each
support by orthogonality.

Start at radius $Q$ with norm at most $3/32$ and follow a complex
ray for length $v\le R$ at radius $r=Q-4096v\ge5/4$.
Until the norm reaches $1/8$, its derivative is at most
$36Q^4(4+8D)-(4096/Q)D\le456$ for the corresponding mark $D$.
Since $456R<1/32$ it stays inside. Local polynomial Picard iteration
at fixed volume with complex endpoint multiplying the field gives
analytic dependence up to this bound. As $m(4/5)^m\le2$, at radius
one the field costs at most 216, and $|g_U|\le9$.
Cauchy with margin $5/64$ at inputs of norm at most $1/64$ gives
$\|\Phi_s'-I\|_{Q\to1}\le216(64/5)|s|$.

Let $F_s=\Phi_s\mathcal A$, $f_s=\phi_s\mathcal A$ and $C_*=F_s(C_*)$.
On the ball of radius $1/64$ at norm one, $F_s$ is a contraction
with derivative below $3/4$ and displacement at zero at most $216|s|$.
Iteration gives an invariant analytic fixed point. With
$D=F_s'(C_*)$, $T=D/b$, the bound on $T-\mathcal A/b$ is
$216(64/5)Q^4|s|\le1/15$. Translation projectors are contractive
also in the linkwise norm. Within each character the free resolvent
is bounded by the reciprocal distance to its supportwise spectral
set. On $|z-1|=1/10$ it costs at most 10 and the perturbed one
at most 30. Continuation preserves rank three. At real physical
parameters the perturbation costs less than $1/128$. After the
physical identification below the upper interval divided by $b$
is $[127/128,129/128]$ and the lower spectrum lies in $[0,73/128]$.
This is at least $27b/64$ separation in transfer units, at fixed $t$.

## 4. Direct projection of the physical response

The one-sided transfer $B=e^{sU}A=MKM^{-1}$ acts on $E(C)$
as $e^{V f_s(C)}E(F_s(C))$. For real couplings the positive compact
kernel has a simple maximal eigenvalue. Starting at the constant
row, its Perron coefficient after conjugation is positive. Normalized
iteration thus gives $E(C_*)=cMh$, $c=1/\langle1,Mh\rangle$,
$e^{V f_s(C_*)}=\lambda_0(K)$. With $Q_h=I-|h\rangle\langle h|$,
$$
 \mathcal T=c^{-1}Q_h M^{-1}E'(C_*),\qquad
 \mathcal T^{-1}y=E'(C_*)^{-1}
   (cMy-E(C_*)\langle1,cMy\rangle),\quad y\perp h .
$$
The subtraction makes the inverse tangent Haar-mean-zero.
Multiplying out uses $\langle1,E(C_*)\rangle=1$ and gives both
identities. Differentiation kills only the Perron component and
gives $\mathcal T D=L\mathcal T$. The actual orthogonal band
projection is $\mathcal T\Pi\mathcal T^{-1}$ for the Riesz
projection $\Pi$ of $T$. No momentum-dependent vacuum is introduced.

### Sum the scalar normalization before differentiating

In the linkwise norm at radius one, on the ball of size $1/64$,
put
$$
 p_s(C)=\sum_{j\ge0}\{ f_s(F_s^j C)-f_s(C_*)\}.
$$
The Cauchy margin above and free smoothing give
$\|f_s'\|\le 9(64/5)|s|/2$ there. Uniform convergence and the
chain rule give $\|p_s'\|\le231|s|$. For real $s$, apply the left
functional $\ell(v)=\langle h,M^{-1}v\rangle$ to repeated
one-sided evolution. The product telescopes, yielding
$\ell E(C)=c\exp(Vp_s(C))$. This identity follows by convergence at
fixed volume. It needs no assumed uniform lower bound on $c$.
For complex $s$ use the converging series only.

Let $w=9/8$ be a support radius. Then
$\|C_*\|_1\le864|s|$ and $\|C_*\|_w\le(432+462)|s|<1/128$.
Indeed $m(9/10)^m\le4$ bounds the mark from radius $5/4$ to $w$,
so the field at $w$ costs at most $36w^4(4+8/2)<462$.
For inputs of $w$-norm at most $1/64$ the mark at radius one is
at most $4/64$. Hence $\|Y_G\|_1\le162$ there, and at the fixed
point $\|Y_G(C_*)\|_w\le462$.
Define
$$
 J_G(C)=g_G(C)+p_s'(C)Y_G(C),\qquad j_G=J_G'(C_*).
$$
The modulus on that ball is at most $9+231 R\cdot162<10$,
so $\|j_G\|_{w^*}\le1280$. Cauchy for the flow into radius $w$
and real-$t$ smoothing from $w$ to $Q$ give
$$
 \|T-\mathcal A/b\|_{w\to w}\le462(64/5)(Q/w)^4 R<1/10 .
$$
On $|z-1|=1/5$ the free resolvent costs 5. The Neumann series
gives $\|\Pi\|_{w\to w}\le2$. This is the same projection as before
by continuation or nesting of the contours in the resolvent set.

At real couplings $J_G(C)=\ell(GE(C))/(V\ell E(C))$.
Projecting the insertion and differentiating this quotient yield
$$
 \mathcal T Y_G=(G-\langle h,Gh\rangle)h,\qquad
 j_{\bar G}v=V^{-1}\langle \mathcal T Y_G,\mathcal T v\rangle .
$$
In particular $u^*W_Nu=j_{\bar G}\Pi Y_G$ with
$W_N=\Psi_N^*\mathsf P_N\Psi_N$ and $\mathsf P_N$ the physical
band projection. On the complex spatial disk continue the prescribed
opposite source with fixed conjugated coefficients. Do not
conjugate $s$. The scalar analytic bound is $1280\cdot2\cdot462$.

At zero, $W_N=I/4$. Its first derivative vanishes. Indeed
$\mathsf P_N\mathsf P_N'\mathsf P_N=0$ by idempotence, both
unperturbed sources lie in that projection, and the derivative of
the centering contributes a vacuum vector. The derivative of $h$
lies in the free square space by the first-order eigenvector
equation with perturbation $(UA+AU)/2$. The remaining inner products
are triple traces and vanish by the parity test in Section 6.
Cauchy now gives the sharper estimate
$$
 \|W_N-I/4\|_2\le
 {1280\cdot2\cdot462\over R^2(1-s/R)}s^2\le 2^{55}s^2 .
$$
This implies both previous linear bounds.
It applies to every unit complex polarization, hence to the
Hermitian matrix. Each normalized band vector has total squared
overlap greater than $6/25$ by the equality of the nonzero spectra
of the two Gram products. A single chosen polarization can have
zero overlap with a branch. An unscaled local insertion at a given
momentum has an extra $1/\sqrt V$ in amplitude.

## 5. Limit and analyticity without choosing a basis at collisions

Let $\nu_{N,p}=\Psi_N^*\,dE_L\,\Psi_N$. Its degree $n$ moment has
entries
$$
 \sum_x e^{ip\cdot(x+d_j-d_i)}
  \operatorname{Cov}(P_i(0,0),P_j(x,n)).
$$
There are exactly $V$ translates per displacement. The stationary
conditional comparison gives an absolute tail for periodic sup
distance at least $l$ of
$$
 {8\over\sqrt{12}(1-q)}q^{n+(l-2)_+},\qquad
 q=(12s+2t)/\sqrt{12}<1 .
$$
Indeed a link has four spatial faces with three other links and two
time neighbors. The nonnegative influence matrix has row sum at
most $q$. A walk requires at least $n$ time edges and $(l-2)_+$
spatial edges after allowing both endpoints. Summing target
indicators first costs two per link for a fixed normal and there
are four initial links. This includes mixed normals. Free strip
ends may be sent away first at fixed volume to recover the two
Perron boundaries.

Local convergence on each finite ball and then the tail give the
same moments for every grid sequence $p_N\to p$ with consistent
lifts. Positivity, compact spectral support in $[0,15/16]$ and the
static bound extend convergence from polynomials to all continuous
functions by uniform approximation. The resulting matrix measure
$\nu_p$ is weakly continuous. The fixed open gap carries no mass.
Use a continuous cutoff $\chi$ equal to zero on the lower interval
and one on the upper. With $W=\int\chi\,d\nu$,
$Z=\int\lambda\chi\,d\nu$ and $B_p=W^{-1/2}ZW^{-1/2}$, the finite
isometry $\mathsf P_N\Psi_N W^{-1/2}$ is onto by equal ranks.
Consequently for every continuous $g$,
$$
  \int\chi g\,d\nu=W^{1/2}g(B_p)W^{1/2}.
$$
All terms pass to the limit by uniform positivity of $W$ and
continuous functional calculus. This identity identifies the cut
polynomial completion with three dimensions. Explicitly send
$\chi\sum\lambda^j v_j$ to $\sum B_p^j W^{1/2}v_j$. The map
preserves the norm and constants already span the target.
Multiplication by $\lambda$ therefore has precisely the three
eigenvalues with multiplicities. Separated clusters have weight
$W^{1/2}P_J W^{1/2}$ with the correct rank. For instance a rotating
rank-one splitting of a double eigenvalue can have no limiting
individual projections although its summed projection is fixed.
The ordered energies $-\log\rho_j(p)/a$ are continuous by the
variational principle and the positive bottom of this cluster.

### A different filter

Set $y=\lambda/b-25/32$. On the two intervals
$27/128\le |y|\le25/32$. Approximate the cutoff by
$$
 Q_m={1\over2}\left(1+y\sum_{j=0}^m
       {\binom{2j}{j}\over4^j}(1-y^2)^j\right).
$$
The binomial series for $(y^2)^{-1/2}$ gives uniform error at most
$r^{m+1}/(2(1-r))$, $r=1-(27/128)^2$. The sum of absolute power
coefficients in $\lambda$ is bounded by $C_b D_b^m$ with
$D_b=1+(1/b+25/32)^2$ by submultiplicativity and geometric summation.
Multiplication by $\lambda$ for $Z$ preserves this bound.
In the limiting matrices remove the known face-center phase from
each entry. The Fourier coefficient at $x$ is bounded by a constant
times $r^m+D_b^m q^{(\|x\|_\infty-2)_+}$ by integrating the uniform
real error and applying the walk estimate to the polynomial.
Choose $m=\lfloor\|x\|_\infty\log(1/q)/(2\log D_b)\rfloor$.
Both terms decay exponentially. Polynomial shell counts preserve
absolute convergence on a smaller complex strip. Restore the phases
and use the convergent power series for the inverse square root
around $I/4$ locally. Thus the Hermitian representative is locally
real analytic, with no claim of a uniform strip as $t\downarrow0$.
Simple eigenvalues inherit analyticity. At a collision retain the
whole subspace, including on crossing a reciprocal seam.

## 6. Test both motion coefficients and their coordinates

Use the summed norm at radius one here so the induced free norm
is the column-sum norm. Let $P$ denote the free square projection.
Write $T=\operatorname{diag}(I,C)+E$ in free and complementary
coordinates. For $|s|\le R$ the invariant graph over $P$ solves
$$
 X=(I-C)^{-1}(E_{21}+E_{22}X-XE_{11}-XE_{12}X).
$$
Both projections are contractions support by support. On the ball
of radius $1/2$ the size is at most $(16/7)(1/15)(3/2)^2<1/2$
and the Lipschitz factor at most $(16/7)(1/15)3<1$.
The analytic matrix $A_p=I+E_{11}+E_{12}X$ therefore satisfies
$\|A_p-I\|_1\le1/10$. Its graph exhausts the contour space by
continuation and rank, using strict interior radii. It is similar
to $B_p/b$ for physical couplings. Its coordinates need not be
orthogonal. The graph is even in $t$ on the auxiliary disk.

### Closed faces and changes of basis

Project a closed binary surface of at most seven faces onto each
coordinate plane over the binary field, dropping edge-on faces.
Its projected boundary vanishes, so the projection is empty or
a whole plane. The latter costs $N^2\ge9$. Thus faces of each
normal occur in pairs over the same projected square. If a normal
is absent, closure forces all remaining strips parallel to that
axis to extend through every layer. Their transverse edges form
cycles costing at least three strips, hence at least $3N$ faces.
Otherwise there are precisely two faces per normal. Each of the
four edges of one face must meet one of the other four transverse
faces, all distinct. The two parallel copies are therefore separated
by one lattice step, and the transverse faces join corresponding
edges to form the unit cube. This argument includes the periodic seam.

For the raw one-sided transfer $B$ at fixed $t>0$ take its analytic
upper graph with free coordinates fixed by $P$. Its columns are
$\Pi_B P(P\Pi_B P)^{-1}$ on $P$, using the contour about $b$
near $s=0$. Work with *all* momenta before selecting a character.
A free resolvent commutes with flipping any one link. A degree $j$
word has $j$ face insertions and the two exterior square traces.
Each link must be used evenly. Intermediate square projections in
a product have paired equal exterior faces. The projected matrix
therefore has zero odd coefficients through order five. The same
test with no exterior faces applies to the vacuum eigenvalue,
obtained by dividing constant entries of $B\Pi_0$ and $\Pi_0$.

The change of upper coordinates also requires a parity test.
Write $v_*=E(C_*)$, the raw right vacuum normalized to constant
entry one. For a raw upper graph vector $v$ use
$E'(C_*)^{-1}(v-v_*\langle1,v\rangle)$. Differentiating the
normalized action of $B$ shows directly that this pullback
intertwines $B/\lambda_0$ on the upper graph with $D$.
Its square compression is $Pv-Pv_*\langle1,v\rangle$. Indeed
a proper nonempty subset of one square is a forest, with no
nonzero gauge-invariant exact-support component by leaf integration.
Thus disconnected terms of the derivative cannot contribute there.
Each of $Pv_*$ and $\langle1,v\rangle$ has one exterior face and
starts at order one. Their product has two and obeys the same
parity rule. This uses $v_*=\Pi_0 1/\langle1,\Pi_0 1\rangle$.
The coordinate change starts with identity and has no odd terms
through five. Consequently the quadratic matrix is unchanged and
odd orders through five vanish also for $A_p$. A fourth-order
commutator could survive at positive $t$. We compute the fourth
coefficient in the actual chart at the analytic endpoint instead.

### Quadratic motion from the one-sided kernel

Since $B=A+sUA+s^2 U^2 A/2+\cdots$ and $PUP=0$, the raw
first-order complement is $b(b-A)^{-1}(I-P)UP$. Substitution
and division by $b$ assign to an intermediate multiplier $r$
the weight
$$
 1/2+r/(b-r).
$$
For distinct external faces $f,g$ the inserted faces must be $f,g$
in either order. Each half trace insertion costs $1/2$. With
full traces $\tau_f$, the product $\tau_f^2$ is one plus a spin-one
trace on exactly $f$. Its only common channel with $\tau_g^2$
is the vacuum. The other ordering for disjoint links gives $r=b^2$.
The two weights sum to zero. Dropping the vacuum would produce
an extensive false motion even for distant faces.

For a shared link write the two full traces as $2v\cdot q$ and
$2w\cdot q$ using Haar unit quaternions $v,w$ from independent
private paths, allowing inversions. The product has unit squared
norm by conditioning on $q$. Its mean in $q$ is $v\cdot w$ with
squared norm $1/4$, and its traceless quadratic remainder has
squared norm $3/4$. This gives the singlet and spin-one channels
$k^6$ and $k^6a_2$. Subtracting the disjoint cost, the result per
neighbor is $C_2/12$, where
$$
 x=k^2,\qquad C_2=3\left({x\over4(1-x)}
             +{3xa_2\over4(1-xa_2)}-{x^2\over1-x^2}\right).
$$
The first and last terms inside combine to $x(1-3x)/(4(1-x^2))$.
Since $x<1/9$, $C_2\ge x/2\ge t^2/50$. Equal faces and the Perron
division change only a common diagonal term at this order.

### Fourth order at the divided endpoint

At $t=0$ in the continuation, $\mathcal A=0$, $\mathcal A/b=P$
and $T=\Phi_s'(0)P$. Thus $A_p$ is the restriction of
$P\Phi_s'(0)P$. Differentiate the normalized multiplication at input
one in a square direction. The output square coordinate equals
its Haar coefficient by the forest argument. This gives the
covariance of the full traces under the one-row density proportional
to $e^{sU}$. This endpoint computes a coefficient only.

With separate couplings $s_f$, divide the partition function by
$\prod_f z(s_f)$. A nonconstant coefficient on a face has mean
zero on each private link. If all powers are even, at most three
faces occur through degree six. Each has a private link. Otherwise
the odd faces must form the entire cube by the projection test.
Thus through degree six the logarithm has only single-face terms
and one mixed monomial per cube. Orient the cube outward. Every
edge integration pairs a fundamental entry with its conjugate and
gives two index identifications and a factor $1/2$. At each of
eight vertices the three corner indices become one free index.
Twelve edge factors, eight index sums and six half traces give
$2^{-12+8-6}=2^{-10}$. Differentiating at two distinct faces
and converting to full traces gives $4\cdot2^{-10}=1/256$ per
common cube. Equal faces again give a scalar.

### Symbols and a tighter remainder

Compute the symbols also as incidence products. In the face-center
basis set $c_i=\cos(p_i/2)$. The unsigned link-to-face incidence
matrix has zero diagonal and entry $2c_k$ for link direction $i$
and face normal $j\ne i$, where $k$ is the remaining axis.
The cube-to-face row has entries $2c_j$. Their respective Gram
products minus the self counts $4I,2I$ give $J,H_c$ with
$$
 J_{ii}=2\sum_{j\ne i}\cos p_j,\qquad (H_c)_{ii}=2\cos p_i,
 \qquad J_{ij}=(H_c)_{ij}=4c_i c_j\quad(i\ne j).
$$
This accounts for coplanar and opposite faces as well as transverse
ones. Distinct neighbors have multiplicity one for $N\ge3$.

Put $\alpha=C_2 s^2/12$, $\beta=s^4/256$,
$F=12(\alpha+\beta)=C_2s^2+3s^4/64$. For a common scalar $g_N$
including the two equal-face terms,
$$
 A_p=g_N I+\alpha J+\beta H_c+E_p.
$$
The fourth coefficient has column norm at most $R^{-4}/10$.
Its change from the endpoint costs at most that bound times
$16t^2/(1-16t^2)$ for $t\le1/8$ by evenness and Cauchy.
For larger $t$ use twice the bound, at most $128t^2$ times
the bound. Sum the spatial tail from degree six. This gives
$$
 \|E_p\|_1\le {128\over10R^4}t^2s^4+
       {s^6\over10R^6(1-s/R)}\le 2^{-20} F,\qquad
 \|E_p\|_2\le 2^{-19}F .
$$
For the last comparison divide the two terms by $t^2s^2/50$
and $3s^4/64$ separately and use $s\le2^{-62}$. At zero both
errors vanish. The Euclidean bound costs at most $\sqrt3$.
The gain over the earlier estimate uses the unrounded sixth-order
tail. It does not require a larger analytic disk.

## 7. Does the sign survive both errors?

For $h_p=\max_i(1-\cos p_i)\le1/8$ take the lifts near zero.
Then $1-h_p/2\le c_i c_j\le1$. The row-sum changes of $J,H_c$
are at most $8h_p$. Compare to the symmetric matrix at zero with
the same $g_N$ and without $E_0$. Its constant line exceeds the
sum-zero pair by $F$. The perturbation costs at most
$(1/12+2^{-19})F<F/8$. The resolvent of the normal reference and
straight interpolation give one root and two roots in the two
disjoint disks when $s>0$. The actual roots are real by similarity.
The leading transfer gap is at least $3bF/4$. This comparison does
not apply a Hermitian eigenvalue inequality to a nonnormal chart.

On the body diagonal the constant line is the leading one by the
same bound and permutation symmetry. The other two roots coincide.
Putting $h=1-\cos\theta$ just in this calculation, the two symbol
row sums are $12-8h$ and $10-6h$. Compare at the **same volume**
to cancel $g_N$. For grid points approaching
$p_*=(\arccos(7/8),\arccos(7/8),\arccos(7/8))$ along the
diagonal from below, the comparison drop tends to
$(8\alpha+6\beta)/8\ge F/16$. Two scalar errors cost at most
$2^{-18}F$ together. Hence
$$
 \rho_1(0)-\rho_1(p_*)\ge b(1/16-2^{-18})F .
$$
Integrate $1/(a\rho)$ and use $\rho\le129b/128$ to get the
opening energy inequality. Local analyticity along the connected
segment excludes constancy on any neighborhood of zero. Bounds
on values alone do not determine the Hessian there.

At zero and along this diagonal each plane has weight at least
$2/25$ on the leading line and $4/25$ on the pair by symmetry
and the Gram bound. By continuity at fixed positive couplings a
possibly smaller neighborhood retains $1/25,2/25$ respectively,
also along convergent finite grids. Dividing a plane correlation
by its own finite leading factor $\rho_{1,N}^n$, the remainder
is bounded by the static mass times
$\max(73/127,1-(128/129)3F/4)^n$. This gives the joint large
volume and time limit there. It does not justify substituting
the limiting exponential before taking long time. At $s=0$ the
three modes remain flat and coincident. The zero-momentum splitting
and its separate small-coupling limits are unchanged.

## 8. Failed controls and verification boundary

Two attempted tests failed in the new verifier. Assigning a face at
$x$ normal to $i$ to cubes based at $x$ and $x+\hat e_i$ failed
at period three, index $(0,0,1)$ in the first and third normals.
The inverse incidence uses $x-\hat e_i$. Every cube edge must
belong to exactly two boundary faces. Also, even at odd periods,
negating and swapping the first two axes fixes index $(1,N-1,0)$
modulo $N$, with lift shift $(-1,-1,0)$ and sign $(-1,-1,1)$.
For a pure sign reversal without permutation, a nontrivial sign
requires even period. The corrected checks preserve the original
symbol and general stabilizer law.

The companion Python tests attack phase aliases, stabilizers, wrong
normalization, omission of the vacuum, incidence signs, color loops,
collisions and the numerical margins. They include all momentum
indices at periods three through seven, a finite field evaluation
of the incidence identities and a search of small closed surfaces
through a fixed seed. The auxiliary ring identity for the projection
corner needs no axioms in Lean. Five scalar implications use the
standard three reported in the reproduction guide. The untruncated operator bounds, Haar and path
arguments and analytic continuations require mathematical review.
The infinite-volume statement concerns the cyclic fluctuation space
at each momentum. It does not produce a normalizable plane wave in
the infinite row. No effective mass, microscopic TECT derivation,
continuum limit or Yang-Mills mass gap follows.
