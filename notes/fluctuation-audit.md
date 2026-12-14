# Adversarial audit of the zero-momentum Wilson fluctuation

## 1. Fixed object and verdict

The bounds in the zero-momentum plaquette argument survive this
internal audit. The static, tail and noise constants can be strengthened. The following
derivations do not use its covariance series, packing bound, Gaussian
witness estimate or limiting spectral measure as premises. We also
check the original Gaussian step directly. This is a second mathematical
derivation in the same project. It reuses the following inputs.

* The tilted unit three-sphere inequalities in Section 1 of the
  centered transfer audit, namely Poincare constant $1/3$ and coordinate
  covariance at most $I/4$ for any linear tilt.
* The centered stationary transfer bound $R=15/16$ in that audit.
* Local convergence, stationarity, the row Markov property and the
  action of translations in the fixed-spacing plaquette limit.

Consider the four-dimensional Euclidean SU(2) Wilson model on a
periodic spatial cube of side $N\ge2$ and two-sided discrete time,
with fixed step $a>0$. Set $V=N^3$, $m=3V$. Use common couplings

$$
0\le s\le 7/10,\quad 0\le t\le 13/10,\quad 6s+t\le 1729/1000.
$$

Let $x,y$ be successive rows of unit quaternions with normalized
product Haar reference measure. Let $P_b$ be the real quaternion
part (half matrix trace) around the xy face at site $b$.
Let $U$ sum over all sites and all three unordered planes,
$M(x)=\exp(sU(x)/2)$ and $z(t)=\int\exp(t\,\mathrm{Re}\,u)\,du$.
Write $h$ for the positive Haar-unit Perron function of

$$
 K(x,y)=M(x)M(y)e^{t x\cdot y}/z(t)^m,\qquad
 x\cdot y=\sum_e x_e\cdot y_e,\qquad \lambda_0=\lambda_0(K).
$$

Write $T_N f=h^{-1}K(hf)/\lambda_0$, $\pi_N=h^2 dx$,
$F_b=P_b-\pi_N P_b$ and $O=V^{-1/2}\sum_b F_b$.
Translation invariance and gauge invariance of $h$ follow by
simplicity. The gauge-invariant insertion is centered in the true
row law. For $n\ge0$ let

$$
 C_N(b,n)=\langle F_0,T_N^n F_b\rangle,\qquad
 S_N(n)=\langle O,T_N^n O\rangle=\sum_b C_N(b,n).
$$

In the last identity the double sum has exactly $V$ ordered pairs
per displacement. Use the corresponding infinite stationary
covariances $C(b,n)$ with their own centering and $S(n)=\sum_b C(b,n)$.
We prove existence of this sum below.

For $q=(12s+2t)/\sqrt{12}<1$ and $d=e^{-8s-4t}$ put

$$
 L_*=\frac{d^2}{6},\quad U_*=\frac{8}{\sqrt{12}(1-q)},\qquad
 D_*=\frac{(1+4/t)^4-1}{2},\quad p_*=\frac{L_*}{L_*+D_*}
 \quad(t>0\text{ for the last two}).
$$

With either $S_N$ or $S$ denoted by $S_\circ$, the audit gives

$$
 L_*\le v=S_\circ(0)\le U_*,\qquad
 v p_*^n\le S_\circ(n)\le v R^n \quad(t>0).
$$

In particular the original $d^2/10$, $8/[3(1-q)]$ and noise
allowance $5(1+4/t)^4$ are valid. A separate Poisson representation
recovers the original temporal estimate without the Gaussian one.
The limiting object and the spectral window are derived in Section 5.
At $t=0$ the static bounds survive and all strictly positive delays vanish.

## 2. Spatial response from a transport comparison

Work on an open finite strip with free endpoints, density proportional
to the product of the original kernels. The spatial weights are $s$
in the interior and $s/2$ at the endpoints. For single-link indices
$i,j$ including time, let $B_{ij}$ be the sum of the weights of
joint terms divided by $\sqrt{12}$ if $j\ne i$, and set $B_{ii}=0$.
Four faces with three other links and two temporal matches give
row sums at most $q$. At $N=2$ distinct faces can couple the same
two links. Count each occurrence.

Equip each unit sphere with geodesic distance. For a link with
linear field $u$ let its conditional law be $\mu_u$. Vary the
field along a segment of velocity $v$. The derivative of the mean
of a 1-Lipschitz test is its covariance with $v\cdot x_i$.
The two sphere inequalities give magnitude at most
$|v|/\sqrt{12}$. This extends to Lipschitz tests by smoothing with
small random rotations, which preserve the Lipschitz bound. Thus
the minimum mean distance between draws with fields $u,u'$ is
at most $|u-u'|/\sqrt{12}$. Here we use compact metric transport
duality for distance cost. It follows by projecting to finite nets,
applying finite transport linear programming duality (distance cost
reduces the dual to 1-Lipschitz potentials by the triangle inequality)
and letting the mesh tend to zero. Projecting or lifting a coupling
costs at most twice the mesh, and potentials extend by the infimum
of their values plus distance.

Perturb the strip by a single source $e^{\epsilon P_b(n)}$,
normalizing again. The source is separately linear on its four
distinct links with coefficient of norm one. Write $u_i$ for the
indicator of those links. Take a coupling of the two strip laws
minimizing the sum of the expected link distances, with components
$\delta_i$. It exists by compactness. Replace just the pair at $i$
conditionally on the two exteriors, using a minimum-cost coupling
of their respective single-site laws. Marginals of the full strips
are unchanged. If needed use arbitrarily accurate measurable
replacements by taking finite Borel cells on the sphere, choosing
a minimum-cost finite transport table and sampling within the cells.
A table can be selected by the first optimal feasible basis of the
finite program, using the cell probabilities. The cost error tends
uniformly to zero with the mesh.

Optimality of the original sum bounds its $i$-component by the
replacement cost. Vary all other links in turn. Each incident
term changes the local field by at most its weight times the
distance moved, by quaternion isometries. The source adds at most
$|\epsilon|u_i$ at the new exterior. This gives componentwise

$$
 \delta\le B\delta+|\epsilon|u/\sqrt{12}.
$$

Iterate, using $\delta_i\le\pi$ and $q<1$. The source response
of the initial plaquette is bounded by the sum of its four
distances. Divide by $|\epsilon|$ and pass to zero. Differentiating
the normalized expectation gives the covariance, with the mean
product subtracted. Hence its absolute value is at most

$$
 \frac1{\sqrt{12}}\sum_{i\in f_0(0)}
           \sum_{k\ge0}(B^k u)_i .
$$

A walk changing time by $n$ has at least $n$ temporal edges with no
spatial displacement. A spatial edge moves the base by at most one
in periodic sup distance. Each end may cost one more unit between
link and face bases. For targets at distance at least $b$ the
minimum length is therefore $n+(b-2)_+$. At each target link
the sum of indicators over all xy targets on its row is at most
two. Sum the nonnegative response bounds before taking row norms.
For integer $b\ge0$ the result is

$$
 \sum_{\|x\|_\infty\ge b}|C_N(x,n)|
 \le U_* q^{n+(b-2)_+},\qquad 0^0=1 .
$$

To pass from strips to this stationary inequality first send the
free ends away at fixed $N$. Compact strict positivity gives the
Perron projection on both ends of the normalized expectation. Its
nonzero overlap factors cancel. No uniform rate of this projection
is required. In centered torus representatives each fixed finite
set embeds eventually. Local convergence and exhaustion give the
same absolute tail in infinite volume. Truncate the two sums at a
common radius, pass to the limit on the finite ball and let the
radius tend to infinity. This proves $S_N(n)\to S(n)$ for every
fixed delay. No count proportional to the number of targets remains.

## 3. Static lower bound from orthogonal residuals

Use the stationary path. Let $E_e$ integrate a positive x link $e$
at time zero given every other space-time link, and put
$r_e=(I-E_e)O$. The conditional specification follows already from
the three-row law. Both neighbors contribute, so its field has norm
at most $4s+2t$. Its density is bounded below by $d$ against Haar
since the exponent lies between $-(4s+2t)$ and $4s+2t$.

The two xy faces at $e$ have sum $x_e\cdot w_e$ with $w_e=u_e+v_e$
the sum of the two unit staple vectors. More explicitly,
$r_e=(x_e-E_e x_e)\cdot w_e/\sqrt V$, since every other
observed face is measurable off $e$. The Haar component of the
conditional variance is at least $d|w_e|^2/4$ by the variance
formula for a mixture. The two faces use transverse links with
different y base coordinates, including at period two. Select one
such y link occurring only in the first face. Now integrate that
link given **all the others**, including $e$. Its own Haar component
again has weight at least $d$. Label the varying staple $u_e$.
Under that component $u_e$ has mean zero by an orthogonal transformation and $v_e$ is unchanged.
The average squared norm of the sum is two. Consequently

$$
 \mathbb E|w_e|^2\ge 2d,\qquad
 A=\sum_e\|r_e\|_2^2\ge \sum_e\frac{2d^2}{4V}=d^2/2.
$$

These are two separate one-link integrations in the original
law. There is no nesting assumption on the two conditioning fields.

Color the x links by $c(y)+c(z)$ modulo three at their base sites.
On an even circle alternate zero and one. On an odd circle alternate
on the first $N-1$ sites, then use two on the last. This is proper
for both transverse circles. No two different links of the same
color share an action term at time zero. Indeed a common spatial
face would require a unit offset in y or z. The residual $r_e$
depends only on $e$, its spatial neighbors in the incident faces
and its temporal matches. Thus $r_{e'}$ of the same color is
measurable off $e$ for $e'\ne e$, giving exact orthogonality.

Put $W=\sum_e r_e$. By projection, $\langle O,W\rangle=A$.
Cauchy-Schwarz across the three colors gives $\|W\|^2\le3A$,
so $A^2\le3vA$. This proves $v\ge d^2/6$ without selecting a
positive-density subset or treating the two staples as independent.

## 4. Audit of one physical step

### The denominator and both conditionings

For $t>0$ let $B_0=M h$. Start from the actual stationary pair

$$
 dP(x,y)=
 \frac{B_0(x) B_0(y)e^{t x\cdot y}}{z(t)^m\lambda_0}\,dx\,dy .
$$

The Perron equation gives marginal $h^2dx$ and total mass one.
Reversing time exchanges the two rows. Multiplying $n$ conditional
transition densities telescopes the $h$ ratios, giving $h$ at
both ends and exactly $\lambda_0^{-n}$ multiplying the $n$ kernels.

Adjoin $g=\sqrt t(x+y)+\xi$ to this pair with standard independent
real Gaussian coordinates in $\xi$. The likelihood relative to
standard Gaussian is

$$
 \exp(\sqrt t\,g\cdot(x+y)-t m-t x\cdot y).
$$

In particular the dot product cancels, leaving the product of the
two identical factors $B_0(x)e^{\sqrt t\,g\cdot x}$ and its y copy
over $e^{tm}z(t)^m\lambda_0$. Conditional on $g$ the rows are iid.
The Gaussian reference must be tilted by the **square** of the
one-row integral. The link coordinates of $g$ are independent given $(x,y)$.
We impose no independence on the tilted marginal.

The following test applies to either auxiliary variable $G$ below.
Let $H O=\mathbb E[O(x)\mid G]$, an operator between the row and
auxiliary probability spaces. Conditional independence and exchange
give $H^*H=T_N$ as bilinear forms. Suppose $A(G,y)$ recovers $O(x)$
in conditional mean given $(x,y)$ with expected conditional variance
at most $D$. Set $J=\mathbb E[A\mid G]$. Then

$$
 H^*J=\mathbb E[J\mid x]=\mathbb E[A\mid x]=O(x),
 \qquad \|J\|^2\le v+D .
$$

The middle equality uses the fact that $A$ reads only $G,y$.
Pairing with $O$ and using Cauchy-Schwarz gives

$$
 v^2\le \|H O\|^2\|J\|^2\le S_N(1)(v+D).
$$

No inversion of a compact transfer or pointwise lower bound on
the full Perron amplitude is being assumed.

### Counting the error by subsets

Write $Q_f(z)=\mathrm{Re}(z_1 z_2\bar z_3\bar z_4)$ in face order,
using quaternion conjugation off the unit sphere. Suppose $z=x+\eta$
with independent centered link noises given both rows. Define $A$
by the original centered normalized sum with $Q_f(z)$ in place of
$P_f$. Multilinearity gives the correct conditional mean, since all
four inputs are distinct. Subtract $O(x)$ and expand each face by
nonempty subsets of links carrying a noise. Terms with different
subsets are conditionally orthogonal, by integrating a link appearing
in just one subset. Any fixed nonempty subset belongs to at most
two xy faces, since any one of its links belongs to at most two.
This counts shared pairs too, even on the smallest torus. Squaring
the sum for each subset thus costs at most twice the sum of squares.
There are exactly $V$ faces, cancelling the square normalization.

For $G=g$ use $z=g/\sqrt t-y$. Then each noise has covariance
$I_4/t$. For a subset of size $k$ the conditional squared norm of
the real term in expectation is exactly $4^{k-1}/t^k$. Integrate
one noisy link last. Its linear coefficient has length equal to
the product of all other lengths by quaternion multiplication.
The last integration supplies $1/t$ and each other noisy link
supplies $4/t$. Thus

$$
 \mathbb E[(A-O)^2\mid x,y]\le
 2\sum_{k=1}^4 {4\choose k}4^{k-1}t^{-k}
 =\frac{(1+4/t)^4-1}{2}=D_* .
$$

Using $v\ge L_*$ gives $S_N(1)\ge v\,p_*$.
Using group inversion on a noisy reversed link would destroy
multilinearity. Omitting the y subtraction would instead evaluate
the conditional mean at $x+y$. On $y=x$ this multiplies the
uncentered plaquette by sixteen. By continuity the bias persists
on open neighborhoods of such pairs with nonzero plaquette.

### A second representation using differences of Poisson counts

A different auxiliary law gives an independent normalization and
first-moment check. For each of the $4m$ real coordinates $j$ and
sign $\sigma=\pm1$, draw conditionally independent counts $K_{j\sigma}$
with means

$$
 \lambda_{j\sigma}=(t/2)(1+\sigma x_j)(1+\sigma y_j).
$$

All rates are nonnegative. Relative to independent Poisson laws of
mean $t/2$, the likelihood is

$$
 e^{-t x\cdot y}
 \prod_{j,\sigma}(1+\sigma x_j)^{K_{j\sigma}}
                  (1+\sigma y_j)^{K_{j\sigma}} .
$$

Use $0^0=1$. This follows by adding the two rates, whose sum is
$t(1+x_j y_j)$. The likelihood cancels the interaction in $dP$
exactly with denominator $z(t)^m\lambda_0$ unchanged. Given all
counts the rows are iid under the corresponding reweighted row
law. For the auxiliary variable $G$ consisting of all counts set

$$
 z_j=(K_{j+}-K_{j-})/t-y_j.
$$

Subtracting the rates gives $t(x_j+y_j)$. Thus the conditional
mean of $z_j$ is $x_j$ and the error variance is $(1+x_j y_j)/t$.
Summing over one link gives $(4+x_e\cdot y_e)/t\le5/t$.
Using the product of squared lengths for the conditional second
moment on each subset gives an error allowance

$$
 D_{\rm P}=2[(1+5/t)^4-1]\le 5(1+4/t)^4 .
$$

The difference at $u=1/t$ is
$5+40u+180u^2+280u^3+30u^4$. Hence this non-Gaussian check by
itself recovers the original one-step lower bound. Neither
auxiliary law is an extra time slice. The operator $H$ maps into
a different space and only $H^*H$ advances the Wilson clock by $a$.

## 5. Constructing the limit before taking spectral measures

Use formal delay vectors $e_j$, $j\ge0$, and define a Hankel form
$\langle e_i,e_j\rangle=S(i+j)$. These are **transfer powers**
applied to a vector. Random variables observed at two path times
would instead give a difference of delays. For finite coefficients
$c_j$ put $X_N=\sum_j c_j T_N^j O$. The limiting quadratic form
is $\lim_N\|X_N\|^2\ge0$ by Section 2. On formal finite sums set $B e_j=e_{j+1}$.
Symmetry follows by inspection. Passing the finite-volume bounds
for centered $X_N$ to the limit gives

$$
 0\le\langle X,BX\rangle\le R\langle X,X\rangle,\qquad
 \|BX\|^2\le R^2\|X\|^2.
$$

Hence null vectors map into the null space. Quotient and complete.
The bounded positive self-adjoint extension has spectrum in $[0,R]$
and $e_0$ has squared norm $v\ge L_*$. There is no vacuum eigenvalue
one in this space. The spectral theorem now gives a positive measure
$\nu$ for $e_0$ with moments $S(n)$. The finite measures converge
weakly to it by uniform mass control, common compact support and
polynomial approximation.

To connect this abstract shift to the given infinite row theory,
let $T$ be its transfer and $O_\Lambda$ the same normalized sum on a
cube, centered using that law. For fixed displacement $w$ the mixed
inner product of $T^i O_\Lambda$ with the translate by $w$ of
$T^j O_\Lambda$ is

$$
 \sum_x C(x,i+j)
 \frac{|\Lambda\cap(\Lambda+w-x)|}{|\Lambda|}.
$$

Each overlap fraction is at most one and tends to one as the side
grows. Absolute summability yields precisely the Hankel form for
every $w$. This gives an isometry from the quotient into the
completion of these sequences with limiting inner product, onto
the closed span they generate. Translated differences have limiting
norm zero, and the shift agrees with one original step of $T$.
Each finite torus sum was translation invariant already.

The ordinary-row interpretation fails a separate test. For a
fixed smooth local row function $f$, replace the initial indicator
in Section 2 by its partial Lipschitz constants. The absolute sum
of mixed covariances is bounded by
$2\sum_i\mathrm{Lip}_i(f)/[\sqrt{12}(1-q)]$. Thus $|\langle f,O_\Lambda\rangle|$ tends to
zero like $|\Lambda|^{-1/2}$. Density and bounded norms give weak
convergence to zero. The positive limiting norm rules out strong
convergence. The original finite-volume projection of $F_0$ still
has squared norm $S_N(0)/V$.

### Window, delays and order of limits

Let $\nu_\circ$ stand for any of the above measures. On $[0,R]$
use the continuous affine minorant $(x-h_*)/(R-h_*)$ of the
indicator of $[h_*,R]$, with $h_*=p_*/2$. We have $p_*\le R$ by
the first moment and $v>0$. Hence

$$
 \nu_\circ([p_*/2,R])\ge\frac{v p_*}{2R-p_*}>0 .
$$

The original wider window follows as well. No continuity assumption
at a cutoff is needed. Independently of Jensen, the moments are
log-convex by Cauchy-Schwarz on the powers $x^{(n-1)/2}$ and
$x^{(n+1)/2}$. Positive first moment implies positive moments
of every order. Consecutive ratios are nondecreasing from at least
$p_*$ and bounded by $R$. Their limit equals the root limit by
taking logarithmic averages. The latter equals the upper support
edge $\rho$ since every left neighborhood of the edge has positive
mass. Thus for $\tau=na$ the upper envelope is
$v\exp[-\log(16/15)\tau/a]$ and the observed asymptotic energy is
$-\log(\rho)/a$ in inverse time units.

The order of limits matters. For $0<b<R$ the measures
$(1-1/j)\delta_b+(1/j)\delta_R$ have all the fixed-order moments
converging to those of $\delta_b$, while each upper edge is $R$.
An atom approaching the window cutoff from below can also change
the window mass discontinuously. These are logical controls, not
Wilson counterexamples. The theorem takes the spatial limit first
at each fixed delay. It needs neither convergence of finite-volume
edges nor equality of limiting window masses.

## 6. Verdict and verification limits

* No failed implication was found in the stated theorem. For
  $s=0$ the actual product Haar row gives $S(n)=(z'/z)^{4n}/4$
  for $n>0$, with $S(0)=1/4$. Distinct faces have an unpaired
  link and each of four independent link averages supplies $z'/z$.
  At $t=0$ the rank-one transfer kills all centered functions in
  one step. The positive propagation statement requires $t>0$.
* A wrong marginal of the auxiliary field, using the first row
  inside the test, or shifting by a physical half-step would
  invalidate the inference. The normalization and conditional
  identities above exclude these changes. A nonzero spectral
  interval need not contain a single particle pole.
* The finite denominator control uses one link with uniform reference
  on the eight signed axes and $t=\log 2$. For any chosen positive
  nonconstant $b$, let $A$ be the normalized exponential convolution
  on those axes, $r=A b$ and $\lambda=\langle b,r\rangle$.
  Then $h=\sqrt{b r/\lambda}$ and $M=b/h$ give $M A M h=\lambda h$.
  The check uses the resulting joint law and verifies that omitting
  either denominator changes its mass and that the square of the
  Markov transition differs from one step. This is a normalization
  test with a manufactured potential, not a replacement for SU(2).
* The companion checks use finite graph and transport controls,
  exact rational moment calculations and deliberately false
  variants. Six Lean statements check scalar steps. The transport,
  conditional laws, disintegrations and Hilbert space arguments
  require mathematical review. The inherited contraction and
  thermodynamic limit have not been externally certified here.
  This audit provides no microscopic TECT derivation, coupling
  extension, continuum construction or continuum Yang-Mills mass gap.
