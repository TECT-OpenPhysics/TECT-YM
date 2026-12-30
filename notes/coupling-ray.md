# The optimal Wilson energy saving on joint small-coupling rays

## 1. Two quantities and their domains

Let $s$ be the spatial and $t$ the temporal coupling. Keep the
four-dimensional Euclidean SU(2) Wilson theory on the full gauge-invariant
Haar row, all spins, no gauge fixing, stationary two-sided time reflected at
zero and spatial cubic periods $N\ge6$. Fix spatial spacing $\ell>0$,
time step $a>0$ and $\hbar=1$. Use the lowest centered plaquette band
energy $E$ at momentum $(x,y,z)/\ell$ with angles modulo $2\pi$.
Use grid characters at finite volume. For any choice of common axis let
$$
 X=\sin^2(x/2),\quad Y=\sin^2(y/2),\quad Z=\sin^2(z/2),
 \qquad [g]=g(x,y,z)-g(x,y,0)-g(x,0,z)+g(x,0,0).
$$
With modified Bessel functions evaluated at $t$, set
$$
 k=I_2/I_1,\qquad v=k^2,\qquad j=I_3/I_1,\qquad d(b)=b/(1-b),
$$
$$
 A_2=(d(v)+3d(vj)-4d(v^2))/16,\qquad
 \alpha=s^2 A_2,\qquad \beta=s^4/256 .
$$
Recall the dimensionless quantities
$$
 R=\frac{-a[E]}{YZ(\alpha\sqrt{1-X}+\beta)}\quad(YZ>0),\qquad
 R_*=\frac{-4a}{\alpha+\beta}\partial_y^2\partial_z^2E_\infty(0).
$$
The energy saved in adding $z$ in the presence of $y$ is $-[E]$.
The derivatives are in angles. Write $I$ for the infimum of $R$ on
the thermodynamic torus, or separately over the union of physical grids.

The [fixed-coupling audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ab1e64040a9d333fa5f28c002afceea1c023233a/notes/fixed-audit.md)
gives $I=R_*$ in the wedge
$0<t\le13/10,\ 0<s\le\min(2^{-62},10^{-10}t)$.
Let $s,t$ decrease to zero with $s/t\to r$, $0<r<\infty$. Put
$u=r^2$, $p=16/27$. Our result for the origin derivative is
$$
 \boxed{\lim R_*=L(r)=p\,\frac{1+3u}{(1+u)^2}.}                 \tag{1}
$$
In particular this is **the sharp limiting saving throughout the wedge**,
including each fixed ray $0<r\le10^{-10}$. In the wedge both iterated
orders with the large-volume grid minimum and all joint orders give (1).
Even within this wedge there is no path-independent value at the origin
of the coupling plane.

For the derivative alone the larger band domain
$0<t\le13/10,\ 0<s\le2^{-62}$ suffices. On this domain we also give
a limiting three-by-three variational formula for $I$ in Section 5.
For $r\ge1$ we obtain $\lim I=0$ even though $L(r)>0$. In particular
at $s=t$ the derivative tends to $16/27$ while the sharp saving tends to
zero. The two assertions refer to different observables outside the wedge.

## 2. What remains after division

Use full fundamental square traces $\chi_f$,
$M=\exp(s\sum_f\chi_f/4)$ and $K=M A_t M$. The temporal convolution
has one-link density proportional to $\exp(t U\cdot U')$ in unit
quaternions, normalized to probability. For the positive Haar-unit
Perron vector $K\Omega=\Lambda\Omega$, multiplication by $\Omega$
carries $K(\Omega f)/(\Lambda\Omega)$ on density $\Omega^2$ to
$K/\Lambda$, with centered vectors in $\Omega^\perp$. The normalized
derivative takes the quotient by this same line even at the trivial
character. Time stays $na$. The two Fourier factors $N^{-3/2}$ cancel
the translation count.

We use the following analytic inputs from a fixed edition.

* The [momentum audit, Sections 2 to 7](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ab1e64040a9d333fa5f28c002afceea1c023233a/notes/momentum-audit.md)
  and [curvature audit, Sections 1 and 2](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ab1e64040a9d333fa5f28c002afceea1c023233a/notes/curvature-audit.md)
  give the normalized graph $G$ on square coordinates after free
  division by $k^4$, its spatial norm, deletion and thermodynamic
  limit. The three divided rates lie in $[127/128,129/128]$, other
  centered rates are at most $73/128$. Thus the largest log eigenvalue
  at a physical momentum is $-aE-4\log k$. Use the even-sheet
  construction for the auxiliary complex temporal disk.
* Use the [radius audit, Sections 3 and 4](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ab1e64040a9d333fa5f28c002afceea1c023233a/notes/radius-audit.md)
  before imposing its angular or dominance tests. The absolute spatial
  row norm of $\log G$ is at most $m=28/223$ for $|s|\le2^{-17}$
  and $|t|\le1/4$ on the divided analytic graph. The quadratic
  shared-link term follows from the singlet and triplet weights
  $1/4,3/4$. At the divided temporal endpoint the covariance of
  one row gives the fourth-order cube incidence with coefficient
  $1/256$ after discarding a scalar.
* The [cubic audit, Section 2](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ab1e64040a9d333fa5f28c002afceea1c023233a/notes/all-audit.md)
  excludes odd degrees through five by center parity and planar
  projection. Its support argument excludes an extra term at the
  zero character. These coefficient identities are independent of
  the small ratio required by its final inequality.

Write $c_i=\sqrt{1-X_i}$ on principal representatives,
$(X_1,X_2,X_3)=(X,Y,Z)$, $D=\operatorname{diag}(X_i)$ and
$S=X+Y+Z$. The square center offsets $\sum_{j\ne i}e_j/2$
give shared-link incidence $4(cc^t+2D-S\,\mathrm{Id})$ and total
cube incidence $4cc^t-2\,\mathrm{Id}$. A reciprocal shift acts
by diagonal sign conjugation. For an angle-independent scalar $g$,
$$
 \log G=g\,\mathrm{Id}+4\alpha(cc^t+2D-S\,\mathrm{Id})
             +\beta(4cc^t-2\,\mathrm{Id})+E_t+E_6 .            \tag{2}
$$
$E_t$ is the change of the degree-four term from $t=0$ and $E_6$
contains degrees six and higher. The even temporal disk and Cauchy
in the spatial disk give in the absolute spatial row norm
$$
 \|E_t\|\le32m\,2^{68}t^2s^4,\qquad
 \|[s^n]\log G\|\le m\,2^{17n}.
$$
Indeed the difference of two degree-four coefficients on the temporal
circle costs $2m\,2^{68}$ before division by $(1/4)^2$.
The auxiliary endpoint carries no physical energy.

Put $\rho=s/t$, $b=256A_2/t^2$, $h=\alpha/(\alpha+\beta)$,
$w=1-h$, $h_0=1/(1+\rho^2)$, $w_0=1-h_0$. Then
$$
 h=b/(b+\rho^2),\qquad
 |b-1|\le t^2,\qquad |h-h_0|\le2w_0t^2,\qquad w\le2w_0
 \quad(0<t\le1/4).
$$
In fact $k=t/(4+t I_3/I_2)$ by the Bessel recurrence and
$I_3/I_2\le t/6$ termwise, so $|16v/t^2-1|\le t^2/12$.
Using $j\le v\le t^2/16$ from the same bounds,
$|16A_2-v|\le8v^2/(1-v)$, giving the claimed estimate.
Subtract the affine scalar $g-4\alpha S-2\beta$ from (2) and
divide by $4(\alpha+\beta)$. This leaves
$$
 B=cc^t+2hD+U,\qquad U=(E_t+E_6)/(4(\alpha+\beta)).
$$
A scalar affine in $X,Y,Z$ drops out of both tests. For the upper
root $F$ of $B$ at physical points,
$$
 R=\frac{4[F]}{YZ(1-h+h\sqrt{1-X})},\qquad R_*=4F_{\infty,YZ}(0).
                                                               \tag{3}
$$
Each angular second derivative at zero contributes $1/2$ from
the corresponding sine square. The full free scalar and the Perron
normalization have thus been accounted for before differencing.

## 3. A uniform bound at the origin

For definiteness take $0<s,t\le10^{-19}$. At degree $n$ the shortest
displacement per axis is at most $3n/2$. Deletion gives $j+1$ at
graph degree $j$ and a log product uses only factors of degree at
least two. Split shortest ties equally across both signs per tied
coordinate. Reflection fixes the normal labels. Grouping the
Fourier terms gives products of cosines with doubled frequencies
at most $3n$ per axis and no increase of the absolute coefficient
sum. All these lifts agree on the grid. The incidence terms in
(2) already use shortest lifts. Stabilization at fixed degree
passes these estimates to infinite volume.

For $|X_i|\le1/192$ a doubled frequency $d_i$ gives the half-sum
of $(\sqrt{1-X_i}\pm i\sqrt{X_i})^{d_i}$, analytic by parity in
$\sqrt{X_i}$ and bounded by $1.075^{d_i}$. Thus the Euclidean
operator norm of $U$ satisfies
$$
 \|U\|_2\le 1.74\cdot64m\,w
 (32\cdot2^{68}1.075^{36}t^2+2\cdot2^{102}1.075^{54}s^2)
 \le w(2\cdot10^{24}t^2+8\cdot10^{33}s^2)=:\epsilon .
$$
Here $1/(4(\alpha+\beta))=64w/s^4$, the geometric tail ratio is
$2^{17}1.075^9s<1/2$ and $1.74>\sqrt3$. In particular
$\epsilon<10^{-4}$. The core $cc^t+2hD$ differs from the all-ones
matrix by less than $0.03$ in operator norm, since
$|c_i-1|\le1/383$. The circle of radius $3/2$ about 3 separates
one eigenvalue along the entire segment adding $U$. The resolvent
bound gives projection norm at most $1.5/(1.5-0.03-10^{-4})<1.04$.
The derivative of that root along the segment is the trace of the
rank-one projection times $U$, hence has modulus at most
$1.04\epsilon$, including for a directed error. At real points
near zero the root is the ordered top by separation. Cauchy on
the bidisk now bounds the mixed derivative error by
$192^2\cdot1.04\epsilon$. This step controls the ratio even at
arbitrarily small transverse momenta.

## 4. Computing the mixed derivative twice

For $f_q=\lambda_{\max}(cc^t+qD)$ the simple root at the origin
is 3, with a complementary doublet at zero. First use $q=2h$.
At $X=0$ multiply the secular equation
$\sum_i(1-X_i)/(f_q-qX_i)=1$ by $f_q$ and work modulo $Y^2,Z^2$.
Writing $f_q=3+l(Y+Z)+m_1YZ$ gives
$$
 3l=q-3,\qquad 9m_1=-2ql,\qquad m_1=2q(3-q)/27 .
$$
Independently let $e={\bf1}/\sqrt3$, $P=\mathrm{Id}-ee^t$ and
$H=cc^t+qD$. At zero,
$H_Y=q e_2e_2^t-(e_2{\bf1}^t+{\bf1}e_2^t)/2$, and likewise for
$H_Z$ with $e_3$. Differentiating the normalized eigenvector gives
$PH_Ye/3$ and $PH_Ze/3$. Consequently
$$
 e^t H_{YZ}e+\tfrac23 e^t H_Y P H_Ze
 =\tfrac16-\tfrac{2}{27}(q-3/2)^2=m_1.
$$
Freezing the eigenline would give $4/6$ for every ray. This
incorrectly removes the effect of the whole doublet.

The derivative of $8q(3-q)/27$ has modulus at most $8/9$ on
$[0,2]$. Replacing $2h$ by $2h_0$ in this answer and using Section 3,
$$
 \boxed{|R_*-L(\rho)|\le w_0(10^{30}t^2+3\cdot10^{39}s^2).}     \tag{4}
$$
The large constants are sufficient and have no optimality claim.
Substitution gives (1), including the continuous extension to $r=0$.
Moreover
$$
 L(r)-p=p\,u(1-u)/(1+u)^2,\qquad
 p(1+u)-L(r)=p\,u^2(3+u)/(1+u)^2.
$$
The [fixed-time expansion and audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ab1e64040a9d333fa5f28c002afceea1c023233a/notes/shift-audit.md)
gives $p+s^2F(t)/(432A_2)+O_t(s^4)$ with $F(t)\to1$.
Keeping just its first two terms gives the second display's
overestimate $p(1+u)$ in the joint limit. The fixed-$t$ remainder
cannot be dropped. The derivative of $L$ in $u$ is
$p(1-3u)/(1+u)^3$. Thus within the wedge distinct positive ratios
have distinct limits, and along arbitrary paths in it $R_*\to p$
if and only if $s/t\to0$.

In the wedge use Section 6 of the fixed-coupling audit. For the
minimum $M_N$ on one grid at $(0,\pm2\pi/N,\pm2\pi/N)$,
$$
 0<M_N-R_*\le0.442\pi^2/N^2+2^{-N},\qquad N\ge36.
$$
This estimate is uniform in both couplings. For fixed $N$ the grid
is finite and (2) gives convergence at each tested point. These
facts prove the stated exchanges without identifying a finite-grid
minimum with $R_*$.

## 5. What the optimum means beyond the wedge

Here fix $0<r<\infty$ and use $q=2/(1+r^2)$, so $0<q<2$.
For either definition of $I$ we obtain
$$
 \lim I=\mathcal I(q)=
 \inf_{\substack{0\le X,Y,Z\le1\\YZ>0}}
 \frac{4[f_q]}{YZ(1-q/2+(q/2)\sqrt{1-X})}.                    \tag{5}
$$
The same limit holds for individual grid minima along $N\to\infty$.
We give details since uniform convergence of the undivided bracket
alone would not justify (5).

In the interpolation of Section 3 the diagonal errors are polynomials
degree by degree in $X_i$, and each off-diagonal error $U_{ij}$
has the factor $c_i c_j$. Indeed the Chebyshev polynomial of doubled
frequency $d$ in $c_k$ has parity $d$. For $i\ne j$ precisely the
axes $i,j$ have odd frequencies by the center offsets, including
shortest ties. Its absolute coefficient sum is at most $3^d$ by
the Chebyshev recurrence. After division by the indicated factors
the other powers are powers of $1-X_k$. On the closed real cube,
derivatives through order two cost at most $(1+3n)^2 3^{9n}$
per unit of spatial row bound at degree $n$. With the bounds in
Section 2 and $2^{17}3^9s\to0$, the diagonal errors and the
factored off-diagonal errors tend uniformly to zero in $C^2$,
including along varying periods. In particular the interpolated
off-diagonals are $c_i c_j(1+o(1))$, with the same control on
derivatives of the relative error.

For real arguments add a common constant to the diagonal to make
the matrix nonnegative. Its Perron root minus the constant gives
the spectral abscissa, equal to the physical top on-grid. By
continuity of roots it tends uniformly to $f_q$. This proves the
upper bound in (5) by testing fixed points or grid approximations
with $YZ>0$. For the lower bound take any sequence and a convergent
subsequence of its arguments. If $YZ$ stays positive the result
is immediate. With $Y,Z\to0$ the limiting top is simple since the
two unshifted coordinates give a top at least $2>q$ and the
rank-one update has at most one root above $q$. A local contour
thus gives convergence of the mixed derivative in $Y,Z$. Average
it on the shrinking rectangle. The resulting value is a limit
of admissible reference quotients, hence at least $\mathcal I(q)$.

It remains to take $Y\to0$ with $Z$ bounded away from zero, or its
permutation. At $Y=0$ the joint top exceeds $q$ if at least two
cosines remain nonzero, since the secular sum over the active
coordinates at $q$ is at least $2/q>1$. With one active cosine
it also exceeds $q$ if $q<1$. The same local contour argument,
now differentiating only in $Y$, covers these cases. It covers
the subtracted point $(X,0,0)$ as well. No derivative in a
coordinate approaching a vanishing cosine is used.

The only exceptional case is $X,Z\to1$, $Y\to0$, $1\le q<2$.
Along the interval $0\le y'\le Y$ in the sine-square variable,
the diagonal derivatives of $B$ in $y'$ are at least $-o(1)$
since the core derivatives tend to $(0,q-1,0)$. All off-diagonal
derivatives are $o(1)$ since each contains a small cosine after
differentiation or a vanishing relative error derivative. To use
these signs without dividing by a small gap, first take all cosines
positive. For positive right and left Perron vectors $v_i,w_i$,
the ratios $w_i/v_i$ have maximum at most four times their
minimum. In fact opposite off-diagonals differ by a factor at most
two. If successive ordered ratios differed by more than two, take
the set above the break. The sum of $w_i B_{ij}v_j$ across the cut
out of that set would strictly exceed the reverse sum, contradicting
the left and right equations summed on the set. There are only
two breaks. Thus $\|w\|_2\|v\|_2/(w^tv)\le4$. The top derivative
is bounded below by $-o(1)$ by the positive diagonal weights and
this bound on the off-diagonal contribution. Integrate first and
then use continuity for exactly missing cosines.

At the subtracted point the limiting derivative is $q/2-1$
by the two-coordinate symmetric eigenvector at $(1,0,0)$.
The liminf of the quotient is therefore at least
$4(1-q/2)/(1-q/2)=4$, above the origin test $L(r)\le2/3$.
This closes the exceptional case and proves (5).

By the [secular comparison, Section 2](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ab1e64040a9d333fa5f28c002afceea1c023233a/notes/shifted-cost.md),
$[f_q]\ge0$ for $0<q<2$. At $(x,y,z)=(0,\pi,\pi)$ the four
tops are $\max(1,q),2,2,3$. Hence
$$
 0\le\mathcal I(q)\le \min\{L(r),4(\max(1,q)-1)\}.
$$
This proves the zero limit for $r\ge1$. Even below one, the origin
cannot control the infimum when $4(q-1)<L(r)$ and $q>1$.
We have not evaluated (5) in closed form throughout
$10^{-10}<r<1$. No sign at strictly positive couplings outside
the wedge follows from a zero limiting optimum.

## 6. Verification boundary

The accompanying exact Python program checks the full determinant
in the truncated two-variable ring against the complementary
projection, Bessel enclosures at seven rational arguments, contour
constants, distinct rays, a failed truncation and the corner test.
The Lean statements check scalar implications. Both leave the
analytic Wilson construction, contour estimates, infimum passage
and physical identification to the mathematical argument and its
shared inputs. Independent review remains open. No physical transfer
at zero coupling, continuum limit, microscopic derivation from TECT
or continuum Yang-Mills mass gap is inferred.
