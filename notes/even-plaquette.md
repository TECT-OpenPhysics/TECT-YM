# Even plaquettes and exterior correlations in a finite Wilson path

A closed center sheet flips the sign of a winding that crosses it once.
An elementary plaquette crosses it twice or misses it. Subtracting its
unconditional mean does not restore the odd symmetry. In fact the
exterior means can have **strictly positive covariance at separated
times** (Section 6). We estimate that covariance by controlling both
the original path and the path with its exterior fixed.

## 1. Law and result

Use continuous SU(2), normalized product Haar on positive spatial links
of the periodic cubic graph $(\mathbb Z/N\mathbb Z)^3$, and open
Euclidean time, in four dimensions. One graph is fixed throughout a
path. All representations are retained. Put $r(U)=\mathrm{Re\,Tr}(U)/2$,
$V=\sum_p r(U_p)$ with one plaquette per site and unordered coordinate
pair, and use the symmetric Wilson kernel

$$
K_{s,t}(y,x)=e^{s(V(y)+V(x))/2}
  \prod_e \frac{e^{t\,r(y_e x_e^{-1})}}{z(t)},\qquad
z(t)=\int e^{t r(q)}\,dq,\qquad L_{s,t}=K_{s,t}/\lambda_0(K_{s,t}).
$$

Write $l,d$ for positive unit Perron functions of two possibly different
kernels. Choose every layer and each of those two kernels independently in

$$
0\le s\le 7/10,\quad 0\le t\le T=13/10,\quad 6s+t\le H=1729/1000.
$$

This is a pre-existing smaller region inside the odd-sector range.
Use the probability law with density

$$
\frac{l(U_0)\,d(U_n)\prod_{i=0}^{n-1}L_i(U_{i+1},U_i)}
{\langle d,L_{n-1}\cdots L_0 l\rangle}
$$

against product Haar. The denominator is strictly positive and may be
very small. Scalar factors of the original transfer cancel between its
numerator and denominator. Common site gauge transformations commute
with each layer. Simplicity makes the boundary states gauge invariant.
Thus inserting the site-Haar projection at intermediate rows gives the
same physical matrix elements with invariant insertions. We condition
the displayed positive representative before any such insertion of
projections. We never project a gauge-dependent frozen configuration.

Let $\mathcal A$ contain exactly the history on rows $0,\ldots,n$ of
all links except the positive x links based at $x=0$. Take real row
observables $F(U_0),G(U_n)$ in the respective marginal $L^2$ spaces.
Write $\sigma_F,\sigma_G$ for their actual standard deviations. In
particular take the xy half trace based at the origin, centered using
each actual marginal. The bounds hold for $n\ge1$. For $N\ge2$ set

$$
b_n=\min\{(999/1000)^n,\ 2600(15/16)^{n-2}\}.
$$

For $N=1$ use $b_n=\tanh(3T)^n$. Then

$$
|\mathrm{Cov}(F,G)|\le b_n\sigma_F\sigma_G,\qquad
|\mathrm{Cov}(F,G\mid\mathcal A)|\le b_n\sigma_{F\mid\mathcal A}\sigma_{G\mid\mathcal A}
$$

almost surely for the conditional statement, and

$$
\boxed{|\mathrm{Cov}(\mathbb E[F\mid\mathcal A],\mathbb E[G\mid\mathcal A])|
\le \frac{2b_n}{1+b_n}\sigma_F\sigma_G.}
$$

The same statements hold for complex observables with Hermitian
covariance by complexification of the real operators. A half trace has
standard deviation at most one. No lower bound on its centered norm is
needed. A common exponential envelope follows by taking the larger of
the two size-dependent bounds. A zero temporal bond makes the two
parts of the chain independent even under the pinning.

## 2. Free tails and one-link estimates

First extend the chain by $m$ copies of the left boundary kernel to
the past and $m$ copies of the right one to the future, with constant
functions at the open ends. Freeze either nothing or the specified
exterior **only on the original rows**. Leave every auxiliary link
free. This avoids assuming a linear one-link field for a Perron
function. The kernels are continuous, compact, symmetric and strictly
positive pointwise on a compact space. The top eigenvalue is simple
and strictly dominates the modulus of all others by positivity
improvement. Consequently $L^m1\to h\langle h,1\rangle$ in $L^2$
for the corresponding unit Perron function $h$. One more application
gives uniform convergence since $L:L^2\to C$ is bounded. After the
tails are integrated out, the normalized densities on the free original
variables converge for each fixed exterior. Their limiting normalizers
are strictly positive at fixed graph and path. This argument takes no
uniform lower bound and interchanges no large-volume and tail limits.
It suffices to prove bounds uniform in $m$ for smooth row functions.
Pass to the limit and then use density in the actual marginal spaces,
also for each pinned law.

For $N\ge2$ all four links in one face are distinct. Given the other
links, a free link $q$ has density proportional to $e^{h\cdot q}$ on
the round unit three-sphere of quaternions. Multiplication by a unit
quaternion and inversion are orthogonal real maps. Two separate
one-link bounds are needed for this law:

$$
\mathrm{Var}_h f\le\tfrac13\mathbb E_h|\nabla f|^2,\qquad
\mathrm{Cov}_h(q)\preceq I/4.
$$

For the coordinate bound write $x=|h|^2$. The sphere partition
function has coefficients $c_k=1/(4^k k!(k+1)!)$ in powers of $x$,
by integrating the first coordinate with density proportional to
$\sqrt{1-u^2}$. Its logarithmic derivative is the average of
$1/(4(k+2))$ with weights proportional to $c_k x^k$. The derivative
of this average for $x>0$ is its covariance with $k$ divided by $x$,
hence nonpositive. The Hessian in $h$ of the log partition function
is bounded above by twice the initial logarithmic derivative times
the identity. Continuity includes zero.

For the functional bound rotate the field to the pole and write
$u=|h|$, $w=e^{u\cos\theta}\sin^2\theta$, $a=w'/w$.
In spherical harmonics on the transverse two-sphere the radial operator
is $D_j=\partial^2+a\partial-j(j+1)/\sin^2\theta$.
For $j\ge1$, $g=\sin^j\theta\,e^{-\beta u\cos\theta}$,
$\beta=j/(2j+3)$, satisfies

$$
-D_jg/g=j(j+2)+\beta(1-\beta)u^2\sin^2\theta.
$$

For a nonconstant radial eigenfunction its derivative satisfies the
differentiated equation with operator $D_0+a'$. Here
$g=\sin\theta\,e^{-2u\cos\theta/5}$ gives
$-(D_0+a')g/g=3+6u^2\sin^2\theta/25$.
In either case integration by parts expresses the quadratic form
of the negative operator on $v$ as the integral of
$g^2|(v/g)'|^2+(-Dg/g)|v|^2$ against $w$, using the corresponding
operator $D$. Regular modes vanish to order at least $j$ at the poles
and the radial derivative vanishes there to first order or higher.
The boundary terms vanish. Compact elliptic spectral decomposition
now gives the functional bound after removal of constants.

## 3. A covariance bound retaining the time labels

Work on the extended finite system, allowing any additional pins.
For free links $i\ne j$ define $B_{ij}$ to be the sum of the weights
of terms containing both, divided by $\sqrt{12}$. A spatial occurrence
has weight $(s_-+s_+)/2$ from the incident layers. A time bond has
weight $t$. Missing layers contribute zero. Count all occurrences,
including parallel ones at $N=2$. Set $B_{ii}=0$. This is a symmetric
nonnegative matrix. Each link occurs in four spatial faces with three
other links each and has at most two temporal neighbors. Thus

$$
\sqrt{12}\sum_j B_{ij}\le (6s_-+t_-)+(6s_++t_+)\le 2H.
$$

Let $P_i$ average link $i$ conditionally, and let $a_i(f)$ be the
$L^2$ norm of the length of the round gradient in that link under
the current law. Differentiating a normalized conditional expectation
in a unit tangent at $j$ gives the mean of the derivative plus the
conditional covariance with the derivative of the log weight.
Its part depending on $q_i$ is linear in $q_i$ with coefficient norm
at most $\sqrt{12}B_{ij}$, by the product rule and orthogonality.
Apply the two one-link inequalities and Cauchy-Schwarz, taking the
supremum over unit tangents pointwise before the outer norm. Jensen's
inequality and the triangle inequality give

$$
a_i(P_i f)=0,\qquad a_j(P_i f)\le a_j(f)+B_{ji}a_i(f)\quad(j\ne i).
$$

For $M>0$ free variables set $p=1/M$, $J=p\sum_iP_i$ and
$D=(1-p)I+pB$. Then $a(J^k f)\le D^k a(f)$ componentwise.
The symmetric nonnegative matrix $D$ has operator norm below one
by the row sum bound. At each fixed finite system a crude Poincare
constant exists by comparison of its positive smooth density with
product Haar. Thus $J^k f$ converges to its mean in $L^2$. No uniform
estimate from that comparison is used. Each $P_i$ is an orthogonal
projection, so telescoping and the conditional covariance bound give

$$
\begin{aligned}
|\mathrm{Cov}(f,g)|
&\le \sum_{k\ge0}|\langle(I-J)f,J^k g\rangle|\\
&\le \tfrac p3\sum_{k\ge0} a(f)^T D^k a(g)
=\tfrac13 a(f)^T(I-B)^{-1}a(g).
\end{aligned}
$$

With no free variables the covariance is zero. The averaging index
$k$ has no role in physical time.

Write $\delta=\sqrt{12}-2H>0$ and $c=\sqrt{12}/3$.
For a function of one row the variance constant is at most
$C=c/\delta$. In a half path with the adjacent exterior **row**
fixed across a bond of weight $t$, the first free row has the sharper
constant $C_t=c/(\delta+t)$. Indeed
$\sqrt{12}(I-B)$ dominates the diagonal matrix of its row sums,
since the difference is a weighted graph Laplacian. At the cut each
free link has lost its temporal neighbor, saving at least $t$ in
that diagonal bound. The temporal field itself remains. Invert the
positive definite inequality and restrict the gradient to the cut row.

For two row functions at distance $d$ one can keep this distance
in the resolvent. Conjugate $B$ by the diagonal matrix with entries
$e^{\alpha\,\mathrm{time}(i)}$, with $\alpha=\log(16/15)$.
The symmetric part multiplies temporal entries by
$\cosh\alpha=1+1/480$. Its row sums are at most
$(2H+2T/480)/\sqrt{12}$. Thus the conjugate of $I-B$ has real part
bounded below by $\delta_\alpha/\sqrt{12}$, where
$\delta_\alpha=\delta-2T/480>0$. Cauchy-Schwarz gives the reciprocal
bound on the norm of its inverse. Taking the later row on the left
and undoing the conjugation yields

$$
|\mathrm{Cov}(f,g)|\le (c/\delta_\alpha)(15/16)^d
       \|a(f)\|_2\|a(g)\|_2.
$$

## 4. From gradients to centered row functions

In either law the free rows form a Markov chain by factorization
at each row, with both boundary messages included. For a function $X$
of one row let $S$ be its conditional mean at a neighboring row across
a bond $t$. In a unit tangent direction of that conditioning row the
derivative is the covariance with the sum of the corresponding linear
scores $t\sum_e v_e\cdot q_e$ on the first row of the conditioned
half path. Terms fixed by the pins drop out. The sum of the squared
coefficient lengths before multiplication by $t$ is at most one.
Apply the cut variance bound to the score, then Cauchy-Schwarz to
the covariance. Pointwise and after integration this gives

$$
|\nabla S|^2\le t^2 C_t\,\mathrm{Var}(X\mid\text{neighbor}),\qquad
\|a(S)\|_2^2\le t^2 C_t(\sigma_X^2-\sigma_S^2).
$$

The row variance estimate gives
$\sigma_S^2\le C t^2 C_t(\sigma_X^2-\sigma_S^2)$.
Since $t^2/(\delta+t)$ is increasing,

$$
\frac{C T^2 C_T}{1+C T^2 C_T}=
\frac{(4/3)T^2}{\delta(\delta+T)+(4/3)T^2}<(999/1000)^2 .
$$

This is a centered operator bound between the actual row marginals
in either direction. Composing gives the first exponential in $b_n$.
For $n\ge2$ replace $F$ by its conditional mean on row 1 and $G$
by its conditional mean on row $n-1$. Their covariance is unchanged
by conditional independence, including when both new rows coincide.
Apply the distance estimate to the two smoothed functions. The
prefactor is at most

$$
\frac{c}{\delta_\alpha}T^2 C_T
=\frac{(4/3)T^2}{(\delta-2T/480)(\delta+T)}<2600 .
$$

Both strict comparisons already follow from $\sqrt{12}>34641/10000$.
For $n=1$ the second exponential with its prefactor exceeds one.
This proves the stated bounds for $N\ge2$, with the tail limit taken
as in Section 2.

For $N=1$ spatial links repeat in a face. Use the two-row joint law
directly. Absorb both marginal weights into two positive factors.
Only the matching exponential between at most three free link pairs
remains. For two possible values of the first row, the ratio of the
two conditional densities of the next row has maximum divided by
minimum at most $e^{12t}$. The same holds backwards. If a likelihood
ratio of mean one ranges from $a$ to $b$, convexity bounds its
total variation distance from the reference law by
$(b-1)(1-a)/(b-a)$, with zero for a constant ratio. At fixed $b/a=R$
the maximum is $(\sqrt R-1)/(\sqrt R+1)$ by $a=1/\sqrt R$.
Thus each conditional operator contracts oscillation by at most
$\tanh(3t)$. Its adjoint is the reverse conditional operator in
the actual marginals. Their positive self-adjoint product is compact
and maps into continuous functions by continuous positive densities.
Any nonzero centered eigenvalue has a nonconstant continuous
eigenfunction, so applying both oscillation estimates bounds that
eigenvalue by $\tanh^2(3t)$. Taking square roots and composing proves
the remaining case. A deterministic row gives zero centered response.

## 5. The exterior term and physical time

Write $p=\sigma_{\mathbb E[F\mid\mathcal A]}/\sigma_F$ and define
$q$ similarly for $G$. Zero total variances are trivial. By total
covariance the exterior term is the difference between the full
covariance and the average of the conditional covariances. Its
absolute value in units of $\sigma_F\sigma_G$ is bounded by

$$
\min\{pq,\ b_n(1+\sqrt{1-p^2}\sqrt{1-q^2})\}
\le \min\{pq,\ b_n(2-pq)\}\le \frac{2b_n}{1+b_n}.
$$

Here total variance and Cauchy-Schwarz control the average absolute
conditional covariance, and two unit vectors give the middle
inequality. No small denominator was estimated separately.

If original step durations are $0<a_i\le a_{\max}$ and
$\tau=\sum_i a_i$, a factor $r^n$ with $0<r<1$ is bounded by
$\exp(-|\log r|\tau/a_{\max})$. The original dyadic spacings permit
$a_{\max}=1$. No time change is made. The weighted estimate uses
$r=15/16$ and prefactor $2600(16/15)^2$ for $N\ge2$, with at most
twice that prefactor for the exterior term. Use $\tanh(3T)$ for
the single-site case.

For constant layers and matching endpoints $h$, multiplication by
$h$ identifies $L^2(h^2\,dU)$ unitarily with Haar space and sends
constants to $h$. The centered correlation operator is conjugate to
$L^n$ on $h^\perp$. Self-adjointness and $n$th roots therefore give

$$
\|L|_{h^\perp}\|\le 15/16\quad (N\ge2).
$$

This includes the physical subspace and both center parities.
The prefactor cannot be removed this way for changing layers.
There is no comparison of a product to powers of its diagonal part,
no representation truncation and no removal of motion inside a band.

## 6. A Wilson test where odd cancellation fails

Consider $N=2$, $n\ge1$, all layers $(0,t)$ with fixed $0<t\le T$
and both Perron boundaries at $(\epsilon,0)$. The latter kernels
have rank one, so the boundary factors are proportional to
$\exp(\epsilon V/2)$. Choose $\epsilon>0$ sufficiently small.
At zero perturbation each spatial link evolves independently by
the normalized Haar convolution. Its conditional first moment across
$n$ steps is $k$ times the initial quaternion, where
$k=(z'(t)/z(t))^n\in(0,1)$ by rotation, reflection and strict
positivity. In particular the ordinary plaquette has temporal
eigenvalue $k^4$ across the path and the straight winding has $k^N$.

Use indices $0,1$ here for the **two endpoints**. Write the chosen
xy plaquette at end $i$ as
$P_i=r(u_i a_i v_i^{-1} b_i^{-1})$. The two x links $u_i,v_i$ are
on the sheet. The y links $a_i,b_i$ issue at $y=0$ at the far and
near sides. The other face using that pair of x links starts at
$y=1$ and has trace $r(v_i a'_i u_i^{-1}(b'_i)^{-1})$ with two
distinct other y links. Invert its product and cyclically permute
to write it in the same order as $P_i$ using $(a'_i)^{-1},(b'_i)^{-1}$.
All other faces either miss the pair or leave an unmatched Haar
variable in the first variation.

For independent Haar $u,v$ the integral of
$r(u a v^{-1} b^{-1}) r(u c v^{-1} d^{-1})$ is
$r(a c^{-1})r(b d^{-1})/4$. Integrate $u$ by the spherical second
moment, then use conjugation averaging in $v$. Given the exterior
at zero perturbation, contributions from the opposite time end
gain the factor $k^2$ for the two independent sheet links. Put

$$
X=\tfrac14 r(a_0 a_1^{-1})r(b_0 b_1^{-1}),\qquad
Y_{ij}=\tfrac14 r(a_i a'_j)r(b_i b'_j).
$$

Let $m_i(\epsilon)$ be the exterior conditional mean of $P_i$ minus
its full mean. It vanishes at zero. Differentiating the two endpoint
weights gives, for $j=1-i$,

$$
m_i'(0)=\tfrac12\{Y_{ii}+k^2(X-k^2/4+Y_{ij})\}.
$$

Indeed the same-face same-time term $1/4$ cancels on centering,
$\mathbb E X=k^2/4$ and each $Y$ has zero mean. The mixed moments
of $X$ with each $Y$ vanish by the sign symmetry of a primed link
chain. Independence of the four y chains and the one-link first and
second moments give

$$
\mathbb E[Y_{ij}Y_{hl}]=k^{2|i-h|+2|j-l|}/256 .
$$

For example the two a traces contribute
$k^{|i-h|+|j-l|}/4$ by their dot-product form, with the identical
factor for b. Consequently

$$
\mathbb E_0[m_0'(0)m_1'(0)]
=\tfrac14\left[\frac{3k^4+k^8}{256}+k^4\mathrm{Var}_0(X)\right]>0.
$$

Smooth dependence is uniform in the exterior for each fixed finite
path by compactness and positive denominators. The covariance of
the two centered conditional means equals $\epsilon^2$ times this
coefficient plus $O(\epsilon^3)$, since the change of the exterior
law contributes only at higher order. This proves strict positivity
for sufficiently small positive perturbation at each fixed separation.
It gives no uniform perturbation radius. An odd winding instead has
zero conditional mean at every perturbation by simultaneous sheet
flip, which fixes the exterior and the Perron functions.

## 7. Review boundary

The signs of the cut saving and of the conjugation, multiplicities
at period two, the score norm in the complete row, and retaining
unfrozen tails all matter. Ignoring the cut saving invalidates the
quoted short-time arithmetic. The same weighted row-sum test fails
at the far corner of the original box. That failure says nothing
about the actual correlation there.

The accompanying Python check tests exact constants, geometry,
moment contractions and finite conditional identities. The analytic
argument for continuous variables and arbitrary path length requires
separate mathematical review. No Lean statement in this collection
certifies this argument. The estimate is for fixed finite spatial
geometry throughout each path. It gives no graph-changing dynamics,
microscopic derivation from TECT, limiting continuum theory or
continuum Yang-Mills mass gap.
