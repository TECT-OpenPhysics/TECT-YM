# The first finite-coupling split at the Wilson switch

## 1. Which value is lower?

On the exact ray of the [limiting tie](https://github.com/TECT-OpenPhysics/TECT-YM/blob/30228272354ba50eac208604c5c22977e3b30d9e/notes/optimum-audit.md)
the double seam is lower. Write
$$
 u=(\sqrt{73}-2)/9,\quad s=\sqrt u\,t,\qquad 0<s\le2^{-62},
 \quad x=t^2,\quad L=1+u,\quad q=2/L.
$$
Here $t>0$ is the temporal coupling. In particular $t<2^{-61}$.
We use the four-dimensional Euclidean SU(2) Wilson theory with
dynamical links, all representations, gauge invariant probability
Haar row, no gauge fixing, periodic spatial side $N$ and the
stationary two-sided time law reflected at zero. The spatial
spacing $\ell$ and step duration $a$ stay positive and fixed.
Physical momentum is $p/\ell$, time $na$, and $\hbar=1$.
Use the least centered plaquette band energy $E$. Subscripts
$N$ or $\infty$ specify the volume.

With modified Bessel functions evaluated at $t$, put
$$
 k=I_2/I_1,\quad v=k^2,\quad j=I_3/I_1,\quad D(w)=w/(1-w),
 \quad A_2=(D(v)+3D(vj)-4D(v^2))/16,
 \quad \alpha=s^2 A_2,\quad\beta=s^4/256.
$$
For even $N\ge6$ or the thermodynamic symbol take
$$
 R_{\pi,N}=\frac{-a}{\alpha+\beta}
 \big(E_N(0,\pi,\pi)+E_N(0,0,0)-E_N(0,\pi,0)-E_N(0,0,\pi)\big),
$$
$$
 R_*=\frac{-4a}{\alpha+\beta}
       \partial_{p_2}^2\partial_{p_3}^2 E_\infty(0).
$$
Use the same notation with $N=\infty$ for the first quantity.
The second is the origin limit of the divided physical saving.
It is not an evaluation of a quotient with zero denominator or a
finite-grid derivative. There is no exact seam on odd grids.

Set $H_0=4(q-1)=8q(3-q)/27$. Uniformly in those volumes,
$$
 R_{\pi,N}=H_0+\frac{11243-1585\sqrt{73}}{1728}x+e_{\pi,N},
 \qquad R_*=H_0+\frac{68675-8037\sqrt{73}}{432}x+e_*,
 \qquad |e_{\pi,N}|,\ |e_*|\le2^{100}x^2 .                  \tag{1}
$$
Consequently
$$
 \boxed{R_{\pi,N}-R_*=\frac{30563\sqrt{73}-263457}{1728}\,t^2
                          + e,\qquad |e|\le2^{101}t^4.}        \tag{2}
$$
The coefficient lies between $-1.3465$ and $-1.3464$ and the
error is smaller than $0.001t^2$. Thus the seam lies more than
$1.345t^2$ below the origin. In infinite volume the origin can
no longer give the global infimum at these positive couplings.
This argument compares two values and leaves open whether a
third momentum does still better.

## 2. Inputs and choice of expansion

Write $M=\exp(s\sum_f\chi_f/4)$ for full fundamental square traces,
$K=M A_t M$ with normalized quaternion convolution proportional per
link to $\exp(tU\cdot U')$, and $K\Omega=\Lambda\Omega$ for the
positive Haar-unit vacuum. Multiplication by $\Omega$ takes the
stationary map $g\mapsto K(\Omega g)/(\Lambda\Omega)$ on density
$\Omega^2$ to $K/\Lambda$. Centering removes precisely that line.
We use the full square graph $G$ of this normalized transition
after further division by $k^4$. Its largest log eigenvalue at
physical momenta is $-aE-4\log k$.

We use these analytic and coefficient inputs at their original scope.

* The [joint audit, Sections 2 and 3](https://github.com/TECT-OpenPhysics/TECT-YM/blob/30228272354ba50eac208604c5c22977e3b30d9e/notes/ray-audit.md)
  gives the physical spectral identification, even temporal
  continuation, absolute log row bound $28/223$ on
  $|s|\le2^{-17}$, $|t|\le1/4$, shortest lifts and stabilization.
* The [symmetric shift audit, Sections 2 to 4](https://github.com/TECT-OpenPhysics/TECT-YM/blob/30228272354ba50eac208604c5c22977e3b30d9e/notes/shift-audit.md)
  supplies the fourth spatial coefficient as a function of the
  clock, including its ordered cut sums. Those Taylor identities
  are taken at $s=0$ for each $t>0$. Its dominance estimate
  requiring $s\le10^{-10}t$ is inapplicable here.
* The [mixed audit, Sections 2 and 3](https://github.com/TECT-OpenPhysics/TECT-YM/blob/30228272354ba50eac208604c5c22977e3b30d9e/notes/mixed-audit.md)
  supplies the parity classification and endpoint covariance.
  The [seam audit, Sections 1 and 5](https://github.com/TECT-OpenPhysics/TECT-YM/blob/30228272354ba50eac208604c5c22977e3b30d9e/notes/seam-audit.md)
  supplies the restricted graph estimate and rooted counts.
  We apply the logarithm also in the restricted problem.

Put $X_i=\sin^2(p_i/2)$, $Y=X_2$, $Z=X_3$, $c_i=\sqrt{1-X_i}$,
$D_X=\operatorname{diag}(X_i)$ and $D_c=I-D_X$. In face-center
coordinates the three incidence matrices are
$$
 J=4(cc^\top+2D_X-\operatorname{tr}(D_X)I),\quad
 O=4D_c-2I,\quad J_\perp=4(cc^\top-D_c).
$$
$J$ counts shared edges, $O$ opposite cube faces and $J_\perp$
the normal-changing part of $J$. Period shifts conjugate by signs.
The two factors $N^{-3/2}$ cancel the translation count.

## 3. All joint terms through degree six

Use the unit $U=s^2t^2/256$ for the log matrix. Below, constant
scalars can vary with the couplings and volume. All terms of
lower order than $U$ are scalar. The series give
$$
 v=\frac{x}{16}(1-x/12+O(x^2)),\quad j=x/24+O(x^2),
 \quad \alpha/U=256A_2/x=1+d x+O(x^2),
$$
$$
 d=-1/12+1/16+3/24-4/16=-7/48,\qquad \beta/U=u .
$$
The spatial fourth-order log term, up to a scalar, is
$\beta(B_JJ+P_oO+P J_\perp+mJ^2)$. Its expansion in $v$ is
$$
 (B_J,P_o,P,m)=(0,1,1,0)+v(-4/3,12,10,0)+O(v^2).              \tag{3}
$$

Here are details of the linear terms. Write $H(y)=1/2+D(y)$.
Use the symmetric audit's cut weight
$H_1 H_{\rm mid} H_3-(H_1+H_3)/12$ after cancellation of the
removed square by the log, together with its separate derivative
term. A six-edge cut has $H=1/2+v+O(v^2)$ and an eight-edge cut
has no linear part. Hence an outer six-edge cut adds $1/6$,
a middle one $1/4$ in a cube word. The 24 orders per pair give
48 outer and 16 middle occurrences for an opposite pair,
36 outer and 8 middle for an adjacent pair. Their slopes are
12 and 8 respectively.

For the three-face terms let bits $1,2,4$ indicate the three
shared links $fg,fl,gl$, with marks $f,g$ and a doubled face $l$.
Mask 8 denotes three on one link. Each present pair is singlet
with mass $1/4$. The outer-only terms give $-1/8$ per pair.
In the four surviving middles the left slot takes bits 1 or 2,
the right takes bits 1 or 4. Each present slot contributes
$(1/4)(1/4)$ per use. The only linear middle contribution is
the three-link corner with all three singlets, of mass $1/16$,
four times $1/4$ times that mass. On the single shared link
the middle starts changing at order $v^3$ or later and the
outer marginals suffice. The slopes at masks 0 through 8 are
$$
 (0,1/8,0,1/8,0,1/8,0,3/16,1/8).
$$
Thus the disjoint chain correction has slope zero, the corner
correction $1/16$. The latter contributes $32/16=2$ to $P$,
giving $8+2=10$. In the two-face term only the common-link
degree-one multiplier has slope $3/4$, with mass $1/3$.
The two orderings and subtraction give
$2((1/3)(3/4)(3/2)/2-2(1/4)/3)=1/24$.
In the neighbor formula all third-face differences cancel at
linear order. The derivative term contributes $-(1/2)(1/4)$,
leaving $16(1/24-1/8)=-4/3$. The chain subtraction is quadratic,
so $m$ has zero linear coefficient. These are log coefficients
with the intermediate vacuum and extensive cancellation retained.

The remaining term comes from spatial order six at the divided
endpoint. The one-row full trace covariance has diagonal
$1-s^2/8+O(s^4)$, since for the half trace $P_f$ the moments
are $1/4,1/8$ at powers two and four and the diagonal is
$4(\log\mathbb E\exp(sP_f))''$ to this order. Its off-diagonal
part through degree six is
$\beta(1-5s^2/12)(O+J_\perp)$. Indeed only one cube with one
possible extra face pair contributes, by the mixed audit.
The fundamental coefficient of a normalized face exponential
is $f(y)=y-y^3/24+O(y^5)$, giving the factor from
$f'(s)^2 f(s)^4$. Passing to the matrix logarithm divides this
motion by the diagonal through this order. Thus the factor is
$1-7s^2/24$, not the raw covariance factor. The square of the
off-diagonal motion first enters at degree eight. Zero temporal
coupling here is an analytic coefficient device only.

In units of $U$ the result after subtracting a constant scalar is
$$
 (1+A x)J+(u+B x)O+(u+C x)J_\perp+\mathcal E,
$$
$$
 A=d-u/12,\quad B=3u/4-7u^2/24,\quad C=5u/8-7u^2/24 .        \tag{4}
$$
Odd spatial orders through nine vanish by the binary cut rule.
All temporal orders are even. Thus (4) exhausts joint degree six.

## 4. Restoring the ordered root and physical quotient

Put $l=A+C$, $w=2A-B+C$, $L_x=L+lx$, $V_x=2+wx$,
$Q_x=V_x/L_x$, $D_x=L+dx$. Modulo an affine scalar in the sine
squares, the polynomial in (4) is exactly
$$
 4L_x(cc^\top+Q_x D_X).
$$
The affine scalar disappears from both comparisons. On the
stated ray $1.15<q<1.16$, $|A|,|B|,|C|<1$ and
$1.1<Q_x<1.2$. The ordered tops of the matrix in parentheses
at zero, a single seam and the double seam are $3,2,Q_x$.
The double top is a pair, separated from the third value 1.
No division by the spacing of that pair is made. On the physical
grid the off-diagonal entries vanish at the double seam by
reflection in the two seam axes, since the half-angle factors
change signs under the period shifts. Exchange symmetry identifies
the two corresponding diagonal entries. The estimates below
also work without relying on equality of the perturbed pair.

At the origin, set one or two transverse sine squares to $y$,
with $m'=1,2$ the count. On the two constant groups the polynomial
of the top is
$$
 \lambda^2-(3+(Q_x-m')y)\lambda+(3-m')Q_x y.
$$
The root at 3 has quadratic coefficient
$Q_x m'(3-m')(Q_x-3)/27$. Subtracting twice the single-axis
coefficient gives $2Q_x(3-Q_x)/27$. In angle coordinates each
second derivative of a sine square contributes $1/2$. The
physical denominator is $(\alpha+\beta)/U=D_x+O(x^2)$.
The two rational responses, before the errors of Section 5, are
$$
 S(x)=\frac{4(V_x-L_x)}{D_x},\qquad
 T(x)=\frac{8V_x(3-Q_x)}{27D_x}.
$$
In particular, neither the motion scale nor the effective
diagonal coefficient can be substituted for the denominator.

Use $2q^2+21q-27=0$. The derivatives at zero are
$$
 S'(0)=4(A-B-(q-1)d)/L,\quad
 T'(0)=\frac{8}{27L}((3-2q)w+q^2l-q(3-q)d).
$$
In the difference the change of common normalization multiplies
the zero leading difference and cancels. The scale change does
too, giving
$$
 (S-T)'(0)=\left(4-\frac{8(3-2q)}{27}\right)\frac{w-ql}{L}.
$$
Substituting $u$ gives (1) and (2). The exact field calculation
encloses $S'(0)$ in $(-1.3306,-1.3305)$ and $T'(0)$ in
$(0.0158,0.0159)$. As an adverse control, dropping the $3u/4$
and $5u/8$ contributions from $B,C$ while keeping $A$ gives
a **positive** difference coefficient between 0.010 and 0.011.
The temporal change of cube and corner motion is decisive.

## 5. A volume-independent error small enough for this comparison

We give the budget because a bound that is only small compared
with the leading motion would not decide a tie. Work at physical
seams and on the complex sine-square polydisk $|X_i|\le1/16$
about the origin. Use the Euclidean operator norm. We claim
$$
 \|\mathcal E\|\le2^{89}x^2,\qquad
 |(\alpha+\beta)/U-D_x|\le2^{12}x^2.                          \tag{5}
$$

For each spatial monomial of degree $j'=2,4,6,8$, turn off all
couplings outside its support. The restricted analytic graph
from the seam audit satisfies $\|G-I\|<0.26$ on
$|s_f|\le1/(8j')$, $|t|\le1/4$ in the square basis.
Consequently $\|\log G\|<0.31$ by the convergent norm series.
The restricted and full Taylor coefficients agree since the
same square coordinates and chart are used on this support.
Cauchy gives $0.31(8j')^{j'}4^m$ for each entry at temporal
degree $m$. The marked-component rule also holds for the log.
Indeed an active log word concatenates graph entries through
intermediate squares. Each next entry is connected by links to
its input and its output edges lie in the union with that input.
Induction keeps all active faces in the component of the initial
input and covers all output edges. The intermediate marks cancel
in link parity.

For $j'=4,6,8$ put $n=j'+2$, $r'=n/2$. With output fixed, a
bound on the number of multisets including both marks is
$$
 K_n=\sum_{i=1}^{r'}12^{i-1}(i-1)!\binom{r'-1}{i-1}
 +(r'+3)\prod_{i=0}^{r'-4}13(6+i)+10\,\mathbf1_{n=10}.
$$
This is the rooted count from the seam audit for paired faces,
a cube plus extra pairs, or the two-cube boundary. It gives
$319,11815,597707$. For $j'=2$ use $K_4=49^3$ by connected
tree counting. Allow $n$ choices for the input in each case.
These counts apply also to equal marks. A repeated translate
on a short periodic lattice does not increase the upper count.

By spatial propagation in the joint audit the doubled total
frequency at degree $j'$ is at most $3j'$. Average both signs
of each shortest tie. Each unit of doubled frequency costs
at most $\sqrt{17/16}+1/4<1.3$, with the sign average analytic
in the sine squares. Use $f=1.3^3$. Passing from maximum
absolute row sum to the Euclidean norm costs less than 2 for
the three by three symbol. For $j'=2,4,6,8$ sum from temporal
degree $8-j'$ upwards by evenness. After dividing by $U x^2$
use $s^{j'-2}t^{2-j'}\le1$. The discarded part costs at most
$$
 2\cdot256\cdot0.31\sum_{j'=2,4,6,8}
 (j'+2) K_{j'+2}(8j'f)^{j'} 4^{8-j'}\cdot2 .
$$
The final factor 2 bounds the geometric sum. For $j'\ge10$
use the global log row estimate and $s^8/t^6\le s^2$.
The additional cost is at most
$$
 2\cdot256(28/223)(2^{17}f)^{10}\cdot2\cdot 2^{-124}.
$$
The total is below $2^{89}$. This avoids using the global
analytic radius alone at order eight. Fixed-order stabilization
and absolute convergence pass the estimates to the limiting
symbol. Equal low-order scalars have been removed exactly.

For the second estimate of (5), on $|t|=1/4$ the normalized
Bessel series after removing the leading monomial differ from
1 by at most $1/63$ by geometric summation. Hence
$|k|\le(64/62)/16$, $|j|\le(64/62)/384$ and
$|256 A_2/t^2|<4$ there. The quotient extends analytically,
with the denominator Bessel series nonzero after removing its
leading factor. Even Cauchy summation from order four gives
$4\cdot4^4\cdot2<2^{12}$ as required.

Both $D_x$ and the actual denominator in units of $U$ exceed 1.
At the seams the model matrix is real symmetric. The simple
top at zero or a single seam and the entire two-dimensional
top at the double seam are isolated from the rest by more
than $0.4$ in units of $U$. The resolvent of a normal matrix
places the eigenvalues within the perturbation norm of its
spectrum. Continuity along the perturbation preserves the cluster
counts. The actual rates are real at physical points, hence the
four-value error before denominator restoration is at most
$4\cdot2^{89}x^2$.

On the origin polydisk the matrix $cc^\top+Q_xD_X$ is within
$1/3$ of the all-ones matrix by $|c_i-1|\le1/31$ and $|Q_x|<2$.
After division by $4L_x$ the discarded error costs less than
$1/1000$. The contour about 3 of radius $3/2$ keeps a simple
projection of norm less than 2 along the segment adding the
error. Differentiating in the segment parameter and using the
rank-one trace bound gives an eigenvalue displacement at most
twice the error norm, also after undoing $4L_x$. Cauchy on
$Y,Z$ therefore bounds the mixed coefficient error by
$2\cdot16^2\cdot2^{89}x^2$.

Finally $S,T$ as rational functions of complex $x$ are bounded
by 64 on $|x|\le1/64$ since $|L_x|,|D_x|\ge1-2/64$,
$|L_x|\le2+2/64$, $|V_x|\le2+4/64$, $|Q_x|<3$.
Restoring the true denominator costs at most $64\cdot2^{12}x^2$.
Cauchy beyond first order on the rational functions costs less
than $2^{20}x^2$ each. Adding the three allowances proves (1).

## 6. Checks and boundaries

The [rational program](../checks/switch_shift.py) enumerates cube
orders, applies the projected pair rules, evaluates the two
corrections in the quadratic field and checks the error budget.
The [Lean file](../checks/PlaquetteSwitchShift.lean) checks ten
scalar steps. Neither verifies the full Wilson graph construction.
This is an internal computer-assisted calculation requiring
independent review. It does not claim a new finite-coupling global
minimizer, a shifted critical curve, a physical state at zero
coupling, microscopic TECT emergence or a continuum Yang-Mills
mass gap. Approaching the ratio with unspecified detuning need
not preserve the sign of the coefficient in (2).
