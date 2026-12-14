# Positive zero-momentum plaquette weight at fixed lattice spacing

## 1. Observable and result

Use the stationary four-dimensional Euclidean SU(2) Wilson path with
periodic spatial cube of side $N\ge2$, volume $V=N^3$ in sites,
positive original time step $a$ and fixed couplings

$$
0\le s\le7/10,\qquad 0\le t\le13/10,\qquad 6s+t\le1729/1000 .
$$

Spatial links are unit quaternions, with normalized product Haar on
each row. Write $r(u)=\mathrm{Re\,Tr}(u)/2$. The spatial potential
$U$ sums $r$ over all faces once per site and unordered plane. With
$M=e^{sU/2}$ and $z(t)=\int e^{t r(u)}du$, the transfer is

$$
K(y,x)=M(y)M(x)\prod_e \frac{e^{t x_e\cdot y_e}}{z(t)},\qquad
L=K/\lambda_0(K),\qquad T_N f=h^{-1}L(h f).
$$

Here $h=h_N$ is the actual positive Haar-unit Perron vector.
The row law is $\pi_N=h^2 d x$. Use the stationary path with
these same Perron endpoints. Write $P_x$ for the half trace of
the xy face based at spatial site $x$, $F_x=P_x-\pi_N P_x$ and

$$
O_N=\frac1{\sqrt V}\sum_x F_x,\quad
S_N(n)=\mathbb E[O_N(0)O_N(n)]
      =\langle h O_N,L^n h O_N\rangle,\qquad n\ge0.
$$

The last expression retains every representation and all motion
inside each spectral band. Translation invariance follows from
simplicity of the Perron line. Thus $O_N=\sqrt V\,\Pi_0 F_0$
for the row translation projector $\Pi_0$. The insertion is gauge
invariant and centered. $S_N(0)$ is the static structure factor at
zero momentum in this normalization.

The inputs are the tilted-sphere bounds and the stationary centered
contraction of the direct transfer audit, and the local thermodynamic
limit of the plaquette study. These apply to this very path. Write

$$
 R=15/16,\quad q=(12s+2t)/\sqrt{12}<1,\quad
 d=e^{-8s-4t},\quad l=d^2/10,\quad U_0=8/[3(1-q)] .
$$

For $t>0$ put

$$
 D=5(1+4/t)^4,\qquad p=\frac{l}{l+D}.
$$

The constants are deliberately conservative. The full sequence has
a limit $S(n)=\lim_{N\to\infty}S_N(n)$ for every $n$. With the
infinite state and its own centering,

$$
 S(n)=\sum_{x\in\mathbb Z^3}
      \mathrm{Cov}(P_0(0),P_x(n)).
$$

The sum is absolutely convergent with a uniform summable tail.
For either finite periods or the limit, denoted by a star,

$$
\boxed{l\le S_*(0)\le U_0,\qquad
       l p^n\le S_*(n)\le S_*(0) R^n\quad(t>0).}
$$

The zero-momentum spectral measure $\nu_*$ of this **fluctuation**
has support in $[0,R]$, mass $S_*(0)$ and moments $S_*(n)$. It obeys

$$
\boxed{\nu_*([p/2,R])\ \ge\ \frac{l p}{2R-p}>0.}
$$

No fixed individual eigenvalue is presumed. The limiting object
lives in a space with the spatially summed covariance as inner
product. Section 5 distinguishes it from an ordinary translation
eigenvector in the infinite-volume row space. At $t=0$ the static
bound holds but all positive-time correlations vanish.

## 2. Uniform absolute tails and the thermodynamic limit

Start with finite open time strips. Use free ends, then take their
distance from both observations to infinity at fixed $N$. As in the
local limit construction, powers of the normalized positive compact
transfer applied to one converge to a positive multiple of $h$.
The interior expectations therefore tend to the actual stationary
ones. This step uses no volume-independent lower bound on an
unnormalized partition function.

Index all positive links in the strip, including their times.
For $i\ne j$ let $B_{ij}$ be the sum of the weights of common action
terms divided by $\sqrt{12}$, with $B_{ii}=0$. The spatial weights
are $s$ in the interior and $s/2$ at a free end. Count parallel terms
with multiplicity. Four spatial occurrences per link each have three
other variables. Time is a matching on each adjacent pair of rows,
so $B$ is symmetric, nonnegative entrywise and has row sums at most
$q$. At period two the four variables in one face are still distinct.

For differentiable cylinder functions let $a_i(f)$ be the $L^2$
norm of the partial gradient length. The bilinear comparison is

$$
|\mathrm{Cov}(f,g)|\le
\tfrac13 a(f)^T \sum_{k\ge0}B^k a(g).
$$

To recall its proof, single-link averaging $P_i$ kills its own
gradient and satisfies $a_j(P_i f)\le a_j(f)+B_{ji}a_i(f)$ elsewhere.
This follows by differentiating the normalized mean. Its linear
score uses coordinate covariance at most $I/4$ and the fluctuation
uses Poincare constant $1/3$ for the tilted three-sphere. For
$J=b\sum_iP_i$, with $b$ the reciprocal number of links, the gradient
iteration is bounded by $[(1-b)I+bB]^k$. This tends to zero.
At each fixed finite system comparison of its smooth positive
density with product Haar gives a finite Poincare constant. Thus
$J^k g$ tends to its mean in $L^2$. Telescope with
$\langle(I-J)f,J^k g\rangle$ and use conditional Cauchy-Schwarz
and the single-link Poincare inequality. The geometric sum gives
the display, with no dependence on the crude comparison constant.

Write $C_N(x,n)=\mathrm{Cov}(P_0(0),P_x(n))$.
Use the periodic sup distance of the base site $x$ from zero.
Each face has four gradients bounded by one. Each link on the
target row is used by at most two xy faces. In one spatial move
between links in a common face the base can move by at most one in
sup distance, and a temporal move has no spatial displacement.
The starting and ending link bases can each differ by one from
their face bases. Hence for integer $b\ge0$, path lengths reaching
a target with $|x|_\infty\ge b$ are at least $n+(b-2)_+$.
Summing over all such targets **before** bounding the row powers
gives

$$
\sum_{|x|_\infty\ge b}|C_N(x,n)|
 \le \frac{8}{3}\sum_{k\ge n+(b-2)_+}q^k
 = U_0 q^{n+(b-2)_+}.
$$

Here $0^0=1$. The bound passes through the time-strip limit. For
fixed sites the known local Perron limit gives $C_N(x,n)\to C(x,n)$.
Use centered representatives of each torus, choosing one side at
ties. On any fixed cube all sites embed for large $N$. Finite sums
followed by exhaustion give the same tail in infinite volume.
Translation invariance gives $S_N(n)=\sum_x C_N(x,n)$ exactly.
The tail estimate and local convergence therefore identify the
full limit, without interchanging two uncontrolled infinite sums.
At $n=0,b=0$ this gives $S_N(0)\le U_0$.

This step alone cannot establish positivity. For instance a centered
spatial difference $P_x-P_{x+\hat x}$ has vanishing periodic sum
by telescoping, even at zero spatial coupling with positive local
variance. Nor do we assume positivity of individual cross terms.

## 3. Excluding cancellation of the static sum

Work at time zero in the actual stationary space-time law.
Take all positive x links in this row. Join two if they share a
spatial face. There are at most four neighbors, including on odd
periods, since only opposite x edges can be paired in one face.
Greedy selection, removing a vertex and its neighbors at each step,
gives an independent set $I$ of at least $V/5$ links.
Freeze the entire rest of the space-time configuration. The links
in $I$ are now conditionally independent. This follows directly
from the local specification with the full spatial weight and both
temporal neighbors. It would not follow just from a factorization
of the one-row Perron density.

For $e\in I$ its two adjacent xy faces contribute
$q_e\cdot w_e$ to the unnormalized sum, with
$w_e=u_e+v_e$ the sum of two unit vectors determined by their
other three links. Inversion and orientation are absorbed into the
orthogonal quaternion maps that define these vectors. No observed
face contains two selected links. The one-link field has norm at
most $4s+2t$, so its normalized density is at least $d$ times
Haar. Minimizing the squared error over constants gives

$$
\mathrm{Var}(q_e\cdot w_e\mid I^c)\ge d |w_e|^2/4 .
$$

The two vectors might oppose each other. Choose a y link of one
of those faces, based at the lower y coordinate of that oriented
face. It is absent from the other face. The two sets of y links
start at consecutive y coordinates, different even for $N=2$.
Condition on **all** other links, this time including the selected
x links. The chosen y link has density at least $d$ times Haar
under this single-link conditioning. As it varies, one staple vector
runs through an orthogonal image of the unit sphere, the other
remains fixed. The Haar average of $|u_e+v_e|^2$ is two. Accordingly
$\mathbb E|w_e|^2\ge2d$. This is a separate unconditional moment
estimate by the tower rule. We do not treat two staples as independent.

By total variance and conditional independence,

$$
 S_N(0)\ge \frac{d}{4V}\sum_{e\in I}\mathbb E|w_e|^2
 \ge \frac{|I|}{2V}d^2\ge l .
$$

## 4. A one-step lower bound without assuming a sign for spatial correlations

### Exact Gaussian factorization of the physical step

Assume $t>0$. Write $B_0(x)=M(x)h(x)$ and let $\gamma$ be product
standard Gaussian measure on one real four-vector $g_e$ per spatial
link. Define

$$
 W_g(x)=\exp\left(\sqrt t\sum_e g_e\cdot x_e\right),\qquad
 H(g)=\int B_0(x)W_g(x)\,dx .
$$

If there are $m=3V$ links, the Gaussian moment formula gives

$$
 \int W_g(x)W_g(y)\,d\gamma(g)
 =e^{tm}\exp\left(t\sum_e x_e\cdot y_e\right).
$$

Consequently the probability density on $x,y,g$ against Haar,
Haar and $\gamma$ is

$$
\frac{B_0(x)W_g(x)\,B_0(y)W_g(y)}
     {e^{tm} z(t)^m\lambda_0(K)} .
$$

Integration in $g$ recovers the two-row stationary law exactly.
The Gaussian marginal is proportional to $H(g)^2 d\gamma(g)$.
Given $g$, the rows are independent with the same law proportional
to $B_0(x)W_g(x)dx$. Conversely, given $x,y$ the Gaussian vectors
are independent with means $\sqrt t(x_e+y_e)$ and covariance $I_4$.
This is a disintegration of one layer. There is no additional
physical step, projection or change of vacuum.

Put $O=O_N$ and $m_O(g)=\mathbb E[O(x)\mid g]$. Then
$S_N(1)=\mathbb E m_O(g)^2$. To lower bound this quantity an
observable of the Gaussian variables alone is needed. The unknown
second row in the conditional mean of $g$ cannot simply be deleted.


### Recovering the centered sum

Extend the plaquette to real quaternions by using **conjugation**
on reversed edges. Off the sphere this is not the group inverse.
In cyclic order write

$$
 Q_f(z)=\mathrm{Re}(z_1 z_2\overline{z_3}\,\overline{z_4}).
$$

It is real multilinear and bounded in modulus by the product of
the four Euclidean norms. Using the **second** row define

$$
 z_e=g_e/\sqrt t-y_e,\qquad
 A(g,y)=V^{-1/2}\sum_f (Q_f(z)-\pi_N P_0),\qquad
 J(g)=\mathbb E[A(g,y)\mid g].
$$

The sum runs over all xy faces. Conditional on the two rows,
$z_e=x_e+\xi_e/\sqrt t$ with independent standard four-vector
noises. The four links on each face are distinct. Hence
$\mathbb E[A\mid x,y]=O(x)$. The conditional second moment of a
single uncentered polynomial is bounded by $(1+4/t)^4$ since
$\mathbb E[|z_e|^2\mid x,y]=1+4/t$. Disjoint faces have
conditionally independent noise. Each face overlaps at most four
other observed faces by the link incidence count. Conditional
Cauchy-Schwarz for the at most $5V$ ordered pairs, including the
diagonal, gives

$$
 \mathrm{Var}(A\mid x,y)\le D,\qquad
 \mathbb E[J^2]\le\mathbb E[A^2]\le v+D,\qquad v=S_N(0).
$$

Centering here is with the original row mean. There is no error
proportional to $V$ from squaring a disconnected mean. Now compute
the same pairing in the two orders,

$$
 v=\mathbb E[O(x) A(g,y)]
   =\mathbb E[m_O(g) J(g)] .
$$

The second equality uses conditional independence and the fact
that $A$ does not use $x$ as an argument. Allowing $A$ to read
$x$ would invalidate this equality. By Cauchy-Schwarz,

$$
 v^2\le S_N(1)(v+D),\qquad S_N(1)\ge v\frac{v}{v+D}\ge v p.
$$

Only the auxiliary noise covariances were cut off at disjoint
supports. Wilson covariances at distinct faces were never dropped.
This distinction permits an extensive numerator and an extensive
second moment before dividing by volume.

## 5. Spectral meaning and the limiting observable

In the finite row space the transfer is a positive self-adjoint
contraction, unitarily equivalent to $L$ by multiplication by $h$.
For $t>0$ positivity also follows from the same two-row square
for arbitrary row tests. It commutes with spatial translations and
preserves the physical invariant sector. The spectral measure
$\nu_N$ of $O_N$ is supported in $[0,R]$ by centering and the full
centered contraction. It has mass $v$ and first moment at least
$pv$, so $p\le R$. For $w=\nu_N([p/2,R])$,

$$
 pv\le S_N(1)\le(p/2)(v-w)+Rw,\qquad
 w\ge v p/(2R-p).
$$

Apply Jensen to powers in the probability measure $\nu_N/v$ to get
$v p^n\le S_N(n)\le v R^n$ for every integer $n\ge1$.
The measures on this compact interval have uniformly bounded mass.
All moments including order zero converge by Section 2. Polynomial
density therefore gives weak convergence to a unique measure $\nu$.
Its mass and first moment obey the same inequalities, so the window
bound holds directly in the limit, even with an atom at the cutoff.

There is also a construction directly in the infinite Perron state.
Write $T$ for its row transfer and $F_x$ for the plaquette centered
in this state. For increasing spatial cubes $\Lambda$ define
$O_\Lambda=|\Lambda|^{-1/2}\sum_{x\in\Lambda}F_x$ in $L^2(\pi)$.
Then

$$
 \langle O_\Lambda,T^n O_\Lambda\rangle
 =\sum_x\frac{|\Lambda\cap(\Lambda-x)|}{|\Lambda|} C(x,n)
 \longrightarrow S(n).
$$

The weights are bounded by one and tend to one at fixed displacement.
The same proof works with either cube translated by a fixed vector.
For polynomials $A,B$, the limiting inner product of the sequences
$A(T)O_\Lambda$ and $B(T)O_\Lambda$ is therefore

$$
 \int_{[0,R]}\overline{A(\lambda)}B(\lambda)\,d\nu(\lambda).
$$

Take the quotient by sequences of limiting norm zero and complete
this cyclic span. It is $L^2(\nu)$ by polynomial density. The vector
represented by $O_\Lambda$ corresponds to the polynomial one, of
squared norm $S(0)$. Every fixed translation acts trivially since
the translated difference has limiting norm zero. One original
transfer step induces multiplication by $\lambda$. It is bounded
by $R$ on this space and has no vacuum component. The vector one
here is a fluctuation, distinct from the vacuum one in $L^2(\pi)$.

Indeed $O_\Lambda$ tends weakly to zero in the ordinary row space.
For a fixed smooth local test the sum over all translates of the
absolute mixed covariance is finite by Section 2 with the initial
four gradients replaced by the finite sum of the test gradient
bounds. Thus the pairing is $O(|\Lambda|^{-1/2})$. The norms are
bounded and smooth local tests are dense by cylinder approximation.
The positive limiting norm excludes strong convergence there. On
each torus the original local projection has squared norm exactly
$S_N(0)/V$. The changed normalization is essential.

For physical time $\tau=na$ and $t>0$ this gives

$$
 l p^n\le S(n)\le S(0)\exp[-\log(16/15)\,\tau/a].
$$

The limiting exponential rate in this observable also exists.
With $\rho=\sup\operatorname{supp}\nu$, the upper bound by
$S(0)\rho^n$ and positive mass in every left neighborhood of
$\rho$ give $\lim_{n\to\infty} S(n)^{1/n}=\rho\in[p,R]$.
The corresponding energy in inverse time units is
$-\log(\rho)/a$. This does not identify an atom or the bottom of
the entire excited spectrum.

## 6. Endpoint and failure tests

* At $t=0$ the kernel has rank one and the stationary rows are
  independent. The static argument still applies. The measure is
  $S(0)\delta_0$ and $S(n)=0$ for $n>0$. No positive propagation
  bound can be uniform down to this endpoint.
* At $s=0$ the row is product Haar. Different translated faces
  leave an unpaired link even at period two. Each face has variance
  $1/4$ and is an eigenfunction with multiplier $(z'(t)/z(t))^4$
  by independent one-link averaging. Thus the exact structure
  factor is $S_*(n)=(z'(t)/z(t))^{4n}/4$, including $n=0$.
* Period one would invalidate multilinearity in distinct inputs.
  An average divided by $V$ instead of $\sqrt V$ loses all the
  limiting weight. The variance estimate alone would allow a
  spectral measure concentrated at zero.
* The finite checks test conventions and failure cases. The Lean
  lemmas concern scalar implications only. The spatial comparison,
  conditional law, Gaussian argument and limiting construction are
  analytic steps subject to independent review. The result concerns
  this fixed-spacing Euclidean Wilson model. It asserts no Gaussian
  limit for higher moments, isolated particle, microscopic TECT
  derivation, continuum reconstruction or continuum Yang-Mills mass
  gap.
