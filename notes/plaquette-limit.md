# A nonzero plaquette signal in the thermodynamic Perron state

## 1. Statement

Fix the original positive lattice spacing and the same spatial and
temporal Wilson couplings at every time and volume. Assume

$$
0\le s\le 7/10,\qquad 0\le t\le13/10,\qquad 6s+t\le1729/1000 .
$$

Use continuous SU(2) on the positive links of the spatial cubic torus
of period $N\ge2$, and two-sided discrete Euclidean time. A time step
has the fixed original duration $a>0$. Take normalized product Haar,
$r(q)=\mathrm{Re\,Tr}(q)/2$ and $V$ the sum of $r$ of spatial
plaquettes, once per site and unordered plane. Use the full kernel

$$
K=M A M,\quad M=e^{sV/2},\quad
A(y,x)=\prod_e e^{t y_e\cdot x_e}/z(t),\quad
z(t)=\int_{S^3}e^{tq_0}\,dq,\qquad L=K/\lambda_0(K).
$$

Here the dot product of unit quaternions equals $r(y_e x_e^{-1})$.
Let $h=h_N$ be the positive Haar-unit Perron function. Its stationary
row probability is $\pi_N=h_N^2\,dU$. Let $P$ be the half trace of
one elementary xy plaquette at the origin, $m_N=\pi_N P$,
$F_N=P-m_N$ and $C_N(n)=\langle h_N F_N,L^n h_N F_N\rangle$.
The center is recomputed in each actual vacuum. Put

$$
R=15/16,\quad \kappa=z'(t)/z(t),\quad
v=\tfrac14 e^{-8s-4t},\qquad c=\tfrac14\kappa^4 e^{-52s-16t}.
$$

The inputs from the direct centered transfer audit are the two
one-link sphere inequalities and $\|L|_{h_N^\perp}\|\le R$ on
this region. The latter uses matched stationary boundaries. No
extension to other coupling regions is assumed.

* The full sequence of stationary paths converges on local observables
  to a unique Gibbs law for this link representation on the infinite
  spatial lattice times the time line. It is stationary, reversible
  and Markov in the full rows. Its one-row law $\pi$ with the constant
  vector 1 in $L^2(\pi)$ realizes the local Perron vacuum limit.
* Write $C(n)$ for the resulting connected correlation and allow the
  subscript $*$ to denote either this limit or any finite period.
  Then $v\le C_*(0)\le1$. For $t>0$ and every integer $n\ge1$,

$$
\boxed{\quad 0<c^n\le C_*(n)\le C_*(0) R^n.\quad}
$$

* With $E_*$ the spectral resolution of the normalized row transfer
  in its actual stationary space, the centered insertion $F_*$ obeys

$$
\boxed{\quad
\|E_*([c/2,R])F_*\|^2\ \ge\ \frac{c}{2R-c}>0 \quad(t>0).
\quad}
$$

  In Haar coordinates use $h_N F_N$ for the insertion. This is a
  volume-uniform lower bound on **total excited spectral weight**.
  A single normalized state of definite spatial momentum cannot
  retain a uniform overlap with this fixed local insertion. Section 6
  proves the opposite upper bound for that stronger interpretation.
* For $t=0$ the variance bound survives, but $C_*(n)=0$ for $n\ge1$.
  Consequently no positive time-signal lower bound can be uniform
  down to zero temporal coupling.

## 2. Actual stationary path and local variance

The row kernel
$T_N f=h_N^{-1}L(h_N f)$ preserves constants and is reversible on
$\pi_N$. The density on any consecutive rows $0,\ldots,n$ is
$h_N(U_0)\prod_i L(U_{i+1},U_i)h_N(U_n)$ against Haar. Its integral
is exactly one. Taking a longer interval with the observed variables
strictly inside shows that the full conditional law in any finite
space-time set of links has weight

$$
\exp\left(s\sum_{p\ {\rm touching}}r(U_p)+
 t\sum_{\text{touching matching bonds}} q_i\cdot q_j\right).
$$

Use exactly the terms meeting the set. A spatial face occurs with two
halves. The distant Perron factors cancel on conditioning, but they
are present in the stationary law. This formula extends to conditioning
on the infinite complement by the cylinder identity. It is also the
local specification used below.

Condition on all but one of the four face links at time zero. Four
spatial terms and two time bonds contribute to its field, of norm at
most $4s+2t$. The conditional Haar density is at least $e^{-8s-4t}$.
At fixed other links $P$ is a unit linear coordinate on the round
three-sphere. Haar integrates $(P-b)^2$ to $1/4+b^2$ for every real
$b$. Taking the best conditional constant and then total variance
proves $C_N(0)\ge v$. The upper bound follows from $|P|\le1$.
This step alone gives no positive-time conclusion.

## 3. Lower bound after one true time step

### Keep the exterior operator

Separate the four distinct positive links $u$ on the observed face
from the rest $w$. Set $B(u,w)=M(u,w)h_N(u,w)>0$ and denote its
minimum and maximum over $u$ at fixed $w$ by $B_-(w),B_+(w)$.
There are at most $1+4(4-1)=13$ spatial faces touching this set,
counting each action term once. This remains an upper bound when
some neighboring faces share two links at period two. The Perron
equation reads

$$
\lambda_0 B=e^{sV} A B .
$$

Comparing the two values at the same exterior, the spatial factor
costs at most $e^{26s}$. In the convolution integral the ratio of
the kernels costs at most $e^{8t}$, since just four matching terms
change, each by at most $2t$ in the exponent. Integration against the
same positive $B$ preserves the ratio bound. Thus pointwise

$$
B_-\ge d B_+,\qquad d=e^{-26s-8t}.
$$

No minimum over all exterior variables enters.

Write $A=A_u\otimes A_w$. Each normalized one-link operator is
self-adjoint, Markov and positive semidefinite by expanding the
exponential in tensor powers of the dot product. Its linear coordinate
eigenvalue is $\kappa$ by rotation, with $0<\kappa<1$ for $t>0$
by pairing opposite first coordinates. Constants have eigenvalue one.
Hence $P(u)$, multilinear in the four real quaternions, has eigenvalue
$\kappa^4$ for $A_u$, and its Haar mean and squared norm are 0 and
$1/4$. Let $f=P-m_N$, $b=\int f^2du=1/4+m_N^2$. On the span of
$1,P$ both eigenvalues are at least $\kappa^4$. On its orthogonal
complement the operator is nonnegative. In particular

$$
A_u\succeq\kappa^4\,|f\rangle\langle f|/b .
$$

The centered function need not be an eigenfunction. Tensoring this
inequality with the positive semidefinite $A_w$ and putting
$g(w)=\int B(u,w)f(u)^2du\ge b d B_+(w)$ gives

$$
\langle Bf,A(Bf)\rangle
 \ge \frac{\kappa^4}{b}\langle g,A_w g\rangle
 \ge \kappa^4 b d^2\langle B_+,A_w B_+\rangle .
$$

The last comparison uses the pointwise nonnegative exterior kernel.
It is distinct from the operator positivity needed in the tensor step.
For the actual denominator, the same kernel and the unit integral
on the four face links give

$$
0<\lambda_0=\langle B,A B\rangle
       \le\langle B_+,A_w B_+\rangle .
$$

Dividing yields $C_N(1)\ge\kappa^4 b d^2\ge c$. This is a comparison
of paired forms. Replacing the exterior kernel by its constant
projection just in the numerator would leave an uncontrolled ratio.

### Spectral consequence

In the stationary space let $\mu_N$ be the spectral measure of $F_N$
for $T_N$. The unitary $f\mapsto h_N f$, positivity of $A$ and the
input contraction place it on $[0,R]$, with total mass $C_N(0)$
and first moment $C_N(1)$. There is no vacuum atom. For
$W=\mu_N([c/2,R])$ one has

$$
c\le C_N(1)\le(c/2)(C_N(0)-W)+RW
    \le c/2+(R-c/2)W.
$$

This proves the window estimate. Jensen's inequality for the measure
divided by its total mass gives for $n\ge1$

$$
 C_N(n)\ge C_N(1)^n/C_N(0)^{n-1}\ge c^n .
$$

The upper bound follows by integrating $\lambda^n\le R^n$.
At $s=0$ the exact check is $h_N=1$, $m_N=0$ and
$C_N(n)=\kappa^{4n}/4$. At $t=0$, $K$ is rank one for every $s$.
In that case all centered vectors have transfer eigenvalue zero.

## 4. Full-sequence construction of the limiting state

### An estimate for arbitrary distant boundary data

Work first in a finite set $D$ of space-time links with exterior
values fixed. Use the interaction graph in which distinct links in
one spatial face, or matched in time, are adjacent. For $i\ne j$ let
$B_{ij}$ in this section denote the sum of weights of the interaction
terms containing both, divided by $\sqrt{12}$, and set $B_{ii}=0$.
This matrix is unrelated to the Perron amplitude of Section 3.
Use the periodic interaction counts with multiplicity when on a torus.
The common row bound is

$$
\sum_j B_{ij}\le q=(12s+2t)/\sqrt{12}\le 3.458/\sqrt{12}<1 .
$$

The direct transfer audit establishes for all fields on $S^3$ a
Poincare constant $1/3$ for functions and a coordinate covariance
bound $I/4$. For clarity, apply them to the conditional mean over
one link $i$. Differentiating in another link $j$ contributes the
conditional mean of the derivative and the covariance with a
linear score of coefficient norm at most $\sqrt{12}B_{ij}$.
The score bound and conditional Poincare bound cancel this factor
$\sqrt{12}$ by Cauchy-Schwarz. With $a_i$ the conditional-system
$L^2$ norm of a partial gradient and $P_i$ single-link averaging,

$$
a_i(P_i f)=0,\qquad
a_j(P_i f)\le a_j(f)+B_{ji}a_i(f)\quad(j\ne i).
$$

A boundary derivative satisfies the same second inequality. All
norms here integrate over the interior at the current fixed boundary.
For a smooth function $f$ supported on $S\subset D$ let $L_i(f)$
be the supremum of its gradient length at link $i$. The vector of
boundary gradients of the normalized interior average satisfies

$$
|\nabla_{\partial D}\mathbb E_D f|_{\rm componentwise}
  \le B_{\partial D,D}(I-B_{DD})^{-1}(L_i(f))_{i\in D}.
$$

Here $\partial D$ means the exterior neighbors of $D$. To verify this,
iterate the average $J$ of all $P_i$ with $p=1/|D|$. The interior
gradient vector at iteration $k$ is bounded by
$[(1-p)I+pB_{DD}]^k L(f)$. Each update adds at most $pB_{\partial D,D}$
times the previous vector to the boundary derivative bound.
Interior gradients tend to zero and the iterates converge in $L^2$
to the preserved mean by bounded-density comparison with product Haar
on this fixed finite set. Differentiate the preserved mean at finite
$k$. The extra covariance of the iterate with the boundary score
vanishes by this convergence. Summing the geometric series proves
the display without differentiating a limit.

Vary the boundary variables successively along great circles of
length at most $\pi$. By symmetry of the matrix, the summed
coefficients are weights of paths **starting** at the observation
links and first leaving $D$ at the boundary. If the graph distance
from $S$ to $D^c$ is at least $b\ge1$, their sum per start is at most
$\sum_{j\ge b}q^j$. Thus any two fixed exteriors give expectations
differing by at most

$$
\varepsilon_b(f)=\pi\,\frac{q^b}{1-q}\sum_{i\in S} L_i(f).
$$

This bound already sums the whole boundary. No surface-area factor
or periodic parity restriction is being suppressed. It remains valid
when part of the exterior is fixed in common and only the other part
is at distance $b$, by summing paths to changed coordinates only.

### Convergence and uniqueness

Identify a fixed local experiment with its image modulo $N$ for all
sufficiently large $N$. Take a finite box $D$ about its support in
the infinite space-time lattice. For sufficiently large periods the
box and its entire interaction collar embed without identifications.
Conditioning each stationary path on its exterior gives the very same
interior specification, with different distributions of boundary data.
The difference of any two such averages is at most
$\varepsilon_b(f)$. Let the box grow after this comparison. All
smooth cylinder expectations are Cauchy along the full sequence.

Equivalently lift each path by periodic repetition to the common
compact metrizable product space. Smooth cylinders are uniformly
dense in continuous functions. The positive normalized limiting
functional gives a probability law $\mathbb P$. Every finite-set
conditional identity passes to it by testing against continuous
exterior cylinders, since the finite kernel is continuous in the
finite collar. A monotone class argument extends the identity to
bounded measurable tests. Hence $\mathbb P$ satisfies the given
local Gibbs specification. Any other law satisfying it is within
$\varepsilon_b(f)$ for every such box and test, so it is equal to
$\mathbb P$. This uniqueness is for the specified space-time link
law. The temporally matched form has simultaneous spatial site
gauge symmetry. We do not impose independent gauge averaging at
each time in an exterior-conditioned law.

One can also obtain total variation convergence on each fixed finite
set of links. Condition on its collar. The density on the set is a
continuous function of its variables and the collar with a strictly
positive normalizer. Mixing it over the weakly converging collar laws
gives pointwise convergence of the densities. The finite local energy
bounds them uniformly for this fixed set. Dominated convergence
proves the assertion. This includes bounded local observables,
their products at any fixed times and their actual centers.

## 5. Keeping the physical time transfer in the limit

Weak convergence of stationary Markov processes alone would not
justify multiplying a limiting two-row operator. Here the boundary
estimate supplies the missing property. Fix row zero. Consider a
future local test and a growing finite box in strictly positive
times whose lower boundary is row zero. Its conditional mean, given
all variables outside the box, is determined by the local
specification. Compare it to the mean with all the other boundary
values set to the identity, keeping the actual row zero. The
difference tends to zero uniformly, since the sides and top recede
and the bottom data agree. The latter mean is a continuous function
of finitely many coordinates of row zero. Conditioning again on the
whole past through zero shows that the conditional future expectation
is measurable with respect to row zero alone. Density and the monotone
class theorem give the Markov property. Translation in time and
reversal pass from every stationary finite system.

Write $\pi$ for the time-zero marginal, $\Omega=1$ and
$Tf(x)=\mathbb E[f(U_1)\mid U_0=x]$ on $L^2(\pi)$. This is a
self-adjoint Markov contraction and
$\langle f,T^n g\rangle=\mathbb E[\overline{f(U_0)}g(U_n)]$.
By convergence of one-step local products, for any local continuous
$f$,

$$
0\le\langle f,Tf\rangle,\qquad
\langle f-\pi f,T(f-\pi f)\rangle
      \le R\,\|f-\pi f\|^2 .
$$

Boundedness and density give the same inequalities on the full
space. Thus $T$ is positive semidefinite, its vacuum line is simple,
and $\|T|_{\Omega^\perp}\|\le R$. The site gauge group acts
simultaneously on the two rows, so its invariant subspace is
preserved and contains $P$. This gives the same statement there.
All finite products of time transfers with bounded local insertions
between vacuum vectors converge by the path construction. This is
the sense in which the **actual Perron vacua** have a local limit.
No norm convergence of differently sized Haar eigenfunctions, or
global density relative to infinite product Haar, is asserted.

Take $F=P-\pi P$. The arguments of Section 3 now apply directly
to its limiting spectral measure using $C(0)\ge v$ and $C(1)\ge c$
from the convergent local moments. There is no need to assume
convergence of discontinuous spectral projections at the cut.
The measures themselves converge weakly by convergence of all
moments on the common compact interval and polynomial approximation.

At physical time $\tau=na$, the upper bound is
$C(0)\exp[-\log(16/15)\tau/a]$. For $t>0$ the spectral window
has finite energies between $\log(16/15)/a$ and $\log(2/c)/a$
under $\lambda\mapsto-\log(\lambda)/a$. Also, if $\lambda_P$ is
the upper edge of the support of the limiting plaquette measure,

$$
c\le\frac{C(1)}{C(0)}\le\lambda_P
  =\lim_{n\to\infty} C(n)^{1/n}\le R .
$$

Indeed intervals ending at that edge have positive measure for every
positive width. Their contribution gives the lower limit and the
support bound gives the upper one. The edge need not be an atom or
the lightest excitation of the full theory.

## 6. What overlap is possible?

For $t>0$ projecting $F_*$ to $[c/2,R]$ and normalizing produces
a unit excited vector whose overlap with $F_*$ is at least
$\sqrt{c/(2R-c)}$. Such a vector is generally a superposition.
There is a quantitative obstruction to demanding this of one
normalized translation eigenstate.

For a smooth local function $g$ the finite averaging argument in
Section 4 also yields

$$
\mathrm{Var}(g)\le\frac{1}{3(1-q)}
                 \sum_i\mathbb E|\nabla_i g|^2 .
$$

For a finite system telescope the variance as
$\sum_{k\ge0}\langle(I-J)g,J^k g\rangle$. Conditional covariance
bounds each term in absolute value by
$(p/3)a(g)^T[(1-p)I+pB]^k a(g)$. The geometric sum gives the claim,
first for real parts separately when needed. On a finite spatial
torus use free finite time strips, whose end faces have half weight.
Extending both ends to infinity gives the actual stationary row laws
by positive compact Perron convergence at fixed $N$. The same
inequality holds in the local limit.

Let $P_x$ range over all spatial translates, $\mathcal V=N^3$,
and take any character $\chi$ of the spatial translation group.
For $g=\sum_x\overline{\chi(x)}(P_x-m_N)$ each x or y link appears
at most twice, with gradient length at most two in the sum. There
are $2\mathcal V$ such links. The gradient squares sum to at most
$8\mathcal V$, also at period two. The character projector applied
to the original centered plaquette is $g/\mathcal V$ up to the
choice of sign for the character convention. Thus

$$
\|\Pi_\chi F_N\|^2\le\frac{8}{3(1-q)\mathcal V}.
$$

This bounds the squared overlap with **any** normalized vector of
that momentum, including simultaneous transfer eigenvectors. A
volume-uniform positive overlap with one specified momentum is
impossible for the unaveraged plaquette. This upper bound makes
no claim about the degeneracy of a transfer eigenvalue. In the
infinite system the same estimate for averages over growing cubes
forces zero overlap with any normalizable translation eigenvector:
the average has norm tending to zero, but its pairing with a matching
eigenvector equals the original pairing. For a finite set of translates
the sum of occurrence counts is four times its size and each link
has at most two occurrences, giving the same gradient bound.

For a sharp check at $s=0$, different spatial translates have
different sets of positive links even at $N=2$. One unpaired Haar
link kills their cross moment. Hence every momentum projection has
squared norm exactly $1/(4N^3)$ although the local insertion itself
is an eigenvector with eigenvalue $\kappa^4$. The distinction
between momentum resolution and energy resolution matters.

## 7. Limits and adversarial checks

The zero temporal bond tests the distinction between static variance
and a propagating signal. Period one repeats a link inside the face
and is excluded. The previous odd-sector cancellation cannot center
this even observable conditionally. Uniform bounds concern volume at
fixed parameters. For a compact subregion bounded away from $t=0$,
one may also minimize the explicit positive constants there by
continuity. Neither the estimates nor the existence proof takes a
weak-coupling or zero-spacing limit.

The standalone finite tests examine incidence multiplicities,
orthogonality and tensor comparison, boundary path summation, changing
normalizations, scalar spectral bounds and momentum averaging.
The Lean file checks only scalar implications. The full local
comparison, uniqueness, Markov step and spectral arguments are
analytic and await independent review. This is a fixed-spacing result
for the stated Wilson law. It supplies no isolated particle pole,
microscopic derivation from TECT, continuum reconstruction or
continuum Yang-Mills mass gap.
