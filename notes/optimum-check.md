# An adversarial check of the exact Wilson minimum

## Outcome and scope

The [global result](https://github.com/TECT-OpenPhysics/TECT-YM/blob/dfd7fbbf78200ca2d475c2b7831ce14960ba9569/notes/switch-global.md) survives this internal
rederivation with a known target. We find the full leading cost
of leaving the double seam. It is smallest on a one-sided departure.
We also obtain the two common-direction slopes without inferring
them from a global lower bound.

Keep the four-dimensional Euclidean SU(2) Wilson model with dynamical
links, all representations, no gauge fixing and the gauge invariant
probability Haar row. Use stationary reflected two-sided time,
a periodic spatial cube of even side $N\ge6$ or the thermodynamic
torus. Keep the spacing $\ell>0$, step duration $a>0$,
time $na$, physical momentum $p/\ell$ and $\hbar=1$.
Use spatial coupling $s$ and temporal coupling $t$ on the exact ray
$$
 u=(\sqrt{73}-2)/9,\quad s=\sqrt u\,t,\quad q=2/(1+u),\quad
 g=q-1,\qquad 2q^2+21q-27=0 .
$$
Write $(X,Y,Z)=(\sin^2(p_i/2))_{i=1}^3$, $X_i$ for these coordinates,
$c_i=\sqrt{1-X_i}$ and $D=\mathrm{diag}(X,Y,Z)$. Define
$$
 [f]=f(X,Y,Z)-f(X,Y,0)-f(X,0,Z)+f(X,0,0).
$$
With the least centered plaquette band energy $E_N$ use
$$
 v=(I_2(t)/I_1(t))^2,\quad j=I_3(t)/I_1(t),\quad d(z)=z/(1-z),
$$
$$
 \alpha=s^2(d(v)+3d(vj)-4d(v^2))/16,\quad\beta=s^4/256,\quad
 R_N=-a[E_N]/(YZ(\alpha c_1+\beta))\quad(YZ>0).
$$
Here $I_i$ are modified Bessel functions. With $R_{\pi,N}$ denoting
the value at momentum $(0,\pi,\pi)$, we verify that there are
$C,t_0>0$ common to these volumes such that for every $0<t<t_0$
$$
 R_N-R_{\pi,N}\ \ge\ C\min\{t^2+X+Y+Z,\ X+2-Y-Z\}.              \tag{1}
$$
This selects just that momentum modulo periods within each volume,
with the first axis fixed as the common direction. We can require
$s\le2^{-62}$ but do not certify that entire interval for (1).
The energy itself has a different optimization problem.

## 1. What is shared and what is checked again

We retain the physical identification and the log expansion of the
[joint calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/dfd7fbbf78200ca2d475c2b7831ce14960ba9569/notes/ray-audit.md) and [disk calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/dfd7fbbf78200ca2d475c2b7831ce14960ba9569/notes/switch-audit.md).
In particular, the stationary transition sends $f$ to
$K(\Omega f)/(\lambda_0\Omega)$ for the actual Haar-unit Perron
vector $\Omega$ of the symmetric Wilson transfer $K$. Multiplication
by $\Omega$ gives $K/\lambda_0$ on the centered complement.
The top of the three-orientation log graph is
$-aE_N-4\log(I_2/I_1)$. Scalar shifts affine in the sine squares
have zero bracket. In the coordinates of Section 3 of the joint
calculation, remove its indicated scalar and divide by $4(\alpha+\beta)$.
For the resulting real matrix $B$, write $F$ for its spectral
abscissa. Thus
$$
 R_N=4[F]/(YZ W_t),\qquad W_t=(\alpha c_1+\beta)/(\alpha+\beta)
 \longrightarrow W=1-q/2+qc_1/2 .
$$
No eigenvector-dependent normalization enters the comparison.

Here is a separate check of the regularity required on this ray.
At spatial order $n$, the uniform absolute log row bound
$28/223$ on $|s|\le2^{-17},|t|\le1/4$ gives the joint coefficient
bound $(28/223)2^{17n}4^j$ at temporal order $j$. Use the shared
connected displacement bound $3n/2$ in sum distance. In doubled
units a shortest representative $m'$ of $m$ obeys
$m'-m\in2N\mathbb Z$. At a character $2\pi k/N$ the phases
therefore agree. At a tie split both signs independently. A full
period shift multiplies the entry by $(-1)^m$. This is conjugation
because the odd axes are exactly the two changing normals.
The symmetric shortest lift commutes with the coordinate permutations.
A finite extension used below has no physical status between characters.

By reflection a term uses products of cosines, hence Chebyshev
polynomials of summed degree at most $3n$ in the $c_i$. Their
absolute coefficient sum is at most $3^{3n}$ by recurrence. Factor
$c_i c_j$ from every off-diagonal $ij$. What remains, like the
diagonals, is polynomial in $1-X_k$ term by term. Through three
derivatives the extra cost is at most $(1+3n)^3$ on the cube.
The sum at total degrees $n+j\ge8$ is $O(t^8)$ uniformly, since
$s\le t$ and a polynomial times a geometric series converges on a
fixed smaller disk. At low degrees the disk calculation excludes
odd orders and gives only scalar, unit-step and half-step-pair
terms through degree six. None of those displacements has a tie.
Consequently the stripped remainder after division by $s^2t^2/256$
is $O(t^4)$ through three derivatives. This proof needs no sharp
numerical support budget. In particular
$$
 B_{ii}=1+gX_i+O(t^2),\qquad
 B_{ij}=c_ic_j(1+O(t^2))\quad(i\ne j)
$$
with uniform $C^3$ bounds on the indicated errors. At small positive
coupling a scalar shift makes $B$ nonnegative. No symmetry between
opposite entries is presumed. Characteristic coefficients retain
$C^3$ convergence at the faces since the two appearances of each
moved index pair its square roots. Near simple limiting tops we
therefore have $C^3$ root convergence by implicit differentiation.

## 2. An independent origin test

Put $f=\lambda_{\max}(cc^\top+qD)$ and $H=4[f]/(YZ W)$.
The simple root at zero has gap three. Integrating $F_{YZ}$ on
the rectangle and rescaling it to a unit square gives $C^1$
convergence of the local extension of $R_N$ to $H$. The error
after division is uniform even if one side is arbitrarily shorter
than the other. An absolute error in the undivided energies would
not suffice.

Use $S_i=X^i+Y^i+Z^i$. The rank-one equation, multiplied by $f$,
gives
$$
 f=3+(q/f-1)S_1+(q^2/f^2-q/f)S_2+
 (q^3/f^3-q^2/f^2)S_3+O(S_1^4).
$$
Expand about 3 in symmetric powers. In
$$
 f=3+pS_1+d_2 S_1^2+b S_2+r S_1^3+w S_1 S_2+e S_3+O(S_1^4)
$$
the needed coefficients are
$$
 p=q/3-1,\quad d_2=-qp/9,\quad b=qp/3,\quad
 r=qp^2/27-qd_2/9,\quad w=-qb/9+(q/9-2q^2/27)p .
$$
In particular $2d_2=g$ on the switch. The divided slopes are
$$
 H_X(0)=24r+qg\in(0.32706,0.32707),\qquad
 H_Y(0)=H_Z(0)=4(3r+w)\in(0.12197,0.12198).                   \tag{2}
$$
The $qg$ comes from differentiating the physical weight.

For the contact height use the inherited log coefficients, not
the asserted split. In units $s^2t^2/256$, let $x=t^2$,
$$
 J=1+(-7/48-u/12)x,\quad O=u+(12u/16-7u^2/24)x,\qquad
 P=u+(10u/16-7u^2/24)x .
$$
These multiply the shared, opposite and additional perpendicular
incidences. Their off-diagonal is $4(J+P)c_i c_j$ and their diagonal
modulo an affine common scalar is $4(J-O)X_i$. Thus the effective
rank-one matrix has scale $l=J+P$ and parameter $Q=(2J-O+P)/l$.
The physical denominator at the contacts in these units is
$D_0=1+u-7x/48+O(x^2)$. The seam top stays double by reflection
and exchange, with a fixed gap to the remaining state. Hence
using the mixed coefficient above at $Q$ and the four corner
tops $Q,2,2,3$, the auxiliary origin minus the physical seam is
$$
 \frac{l}{D_0}\left(\frac{8Q(3-Q)}{27}-4(Q-1)\right)+O(x^2).
$$
The factor in parentheses vanishes at zero, so the slope is
$$
 -4(4q+21)Q'(0)/27=(263457-30563\sqrt{73})/1728
 \in(1.34641986,1.34641987).
$$
This cancellation concerns the **difference** only. Dropping the
12 and 10 temporal motions reverses its sign. The uniform remainder
above applies to the finite auxiliary mixed coefficient by the
simple-root argument and to the physical corners by symmetry.
The angular second derivative of each sine square at zero is
$1/2$, giving the usual factor four for the thermodynamic mixed
angular derivative. No equality of finite and infinite derivatives
is needed. For sufficiently small $t$ on a fixed origin box we get
$$
 R_N-R_{\pi,N}\ge 1.3464198t^2+0.30X+0.10(Y+Z).                \tag{3}
$$

## 3. All paths through the double eigenvalue

Set $A=1-Y,\ B'=1-Z,\ \sigma=A+B'$. Along $\sigma=0$ the
transverse diagonal $d_t(X)$ occurs twice and exceeds the first
diagonal near $X=0$. On this line the two single tops have limiting
slope $q/2-1$ in $X$, from the two active coordinates at eigenvalue
2. The base has slope $q/3-1$ and the joint top has limiting slope
zero. With $W'(0)=-q/4$, the common slope is therefore
$$
 L_X=4(1-2q/3)+qg \in(1.09496,1.09497).
$$
These derivatives converge along the line. We only differentiated
the equal diagonal and simple subtracted roots. In each single term
the limiting derivative in its departure $A$ or $B'$ is $2/(2-q)$. Indeed
at $X=0$ the secular equation is
$2/\lambda+A/(\lambda-q+qA)=1$ at the first single term.
Its upper root at $A=0$ is simple. The increases in the singles
therefore sum to $(2/(2-q)+o(1))\sigma$.

For the joint term do not select one of the two transverse axes.
Write
$$
 B=\begin{pmatrix} b & r^\top\\ v_0 & T\end{pmatrix},
 \qquad
 S=T+\frac{v_0r^\top}{F-b}.
$$
As $X,\sigma,t\to0$ the spectral abscissa tends to $q$ uniformly
and $b\to1$, so this denominator tends to $g>0$. With both
departures positive, the positive Perron vector after a scalar
shift restricts to a positive eigenvector of $S$ with eigenvalue
$F$. Thus $F$ is the upper root of $S$, also on the edges by
continuity. We never divide by the gap of the winning pair.

For $\sigma>0$ put $\theta=A/\sigma$. Direct subtraction from
the line and division by $\sigma$ give
$$
 \frac{S-d_t(X)I}{\sigma}=
 \begin{pmatrix}
 h\theta & k\sqrt{\theta(1-\theta)}\\
 k\sqrt{\theta(1-\theta)} & h(1-\theta)
 \end{pmatrix}+o(1),\qquad h=1/g-g,\quad k=1+1/g .
$$
Indeed the diagonal changes of $T$ are $-gA,-gB'$ plus
$O(t^2)\sigma$ by integration, and its off-diagonals are
$\sqrt{AB'}(1+O(t^2))$. Each product in the eliminated term
contains $(1-X)$ times $A,B'$ or $\sqrt{AB'}$, with relative
errors $O(t^2)$. This is the step that excludes a hidden
$t^2/\sigma$ loss. Uniformity includes sequences with
$\sigma$ smaller than every power of $t$. Transpose errors can
differ. The exact two by two root formula gives
$$
 F=d_t(X)+\sigma(\mu(\theta)+o(1)),\qquad
 \mu(\theta)=\frac{h+\sqrt{h^2+4(k^2-h^2)\theta(1-\theta)}}2 .
$$
The scaled discriminant tends uniformly to a quantity at least
$h^2>0$. Without the common state the one-sided transverse top
would be unchanged, yielding a false negative slope of the saving.

Since $YZ=1-\sigma+O(\sigma^2)$ and the line bracket tends to $g$,
restoring both denominator factors gives
$$
 R_N-R_{\pi,N}=(L_X+o(1))X+(\Gamma(\theta)+o(1))\sigma,\qquad
 \Gamma(\theta)=4\left(\mu(\theta)-2/(2-q)+g\right).             \tag{4}
$$
The errors vanish jointly as $X,\sigma,t\to0$, uniformly in
volume and angle ratio. For $\sigma=0$ use only the line term.
As $k-h=q>0$, the minimum slope occurs at $\theta=0,1$
and the maximum at $\theta=1/2$. The exact range has endpoints
$$
 4(1/g-2/(2-q))\in(15.81478,15.81479),\qquad
 4(1/g-2/(2-q))+2q\in(18.13079,18.13080).
$$
These are limiting slopes in **squared half-angle variables**.
They are not positive-coupling constants for arbitrary displacements.
In a fixed sufficiently small box and at sufficiently small positive
couplings the uniform bound is
$$
 R_N-R_{\pi,N}\ge X+15\sigma.                                  \tag{5}
$$

## 4. A check on escape through the axes

For the compact part we use just the common-coordinate bound
$H\ge4g(1+X/48)$ of the [limiting audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/dfd7fbbf78200ca2d475c2b7831ce14960ba9569/notes/optimum-audit.md).
This is a shared global input. We independently check the other
contacts and the passage to the divided quotient.

At $X=0$ let $a',b'$ be the losses from 3 of the two single
tops. The single secular equation gives
$Y=a'(3-a')/(3-q+ga')$, and analogously for $Z$. These losses
increase from 0 to 1. Put $a'=m/(1+m)$, $b'=n/(1+n)$ and
$$
 r=1+m,\quad s'=1+n,\quad D=3-q+2m,\quad E=3-q+2n,\quad
 L=rs'DE,\quad U=m(3r-m),\quad V=n(3s'-n).
$$
Thus $Y=U/(rD), Z=V/(s'E)$. At the trial
$\lambda=3-a'-b'+gYZ$, the
[exact program](../checks/optimum_check.py) expands
$$
 L^3\det\big((1,1-Y,1-Z)^\top\mathbf{1}^\top+
 q\,\mathrm{diag}(0,Y,Z)-\lambda I\big)/(mn).
$$
The determinant agrees with the symmetric one by the rank-one
formula, also at zero cosines by continuity. The code uses all
six permutations with coefficients in $\mathbb Q(\sqrt{73})$,
without interpolation. This gives 32 positive coefficients and
just four missing powers in the square through bidegree $(5,5)$,
namely $(0,0),(4,5),(5,4),(5,5)$. This also checks the zero
pattern of the previous Bernstein test by a different basis.

In particular after dividing the unscaled determinant by $YZ$
we have this polynomial divided by $L^2(3r-m)(3s'-n)$.
The denominator has bidegree $(5,5)$ and is positive. The
quotient extends positively to the compactified quadrant except
at the two specified contacts. For instance the edge $m=0$
has positive coefficients of all degrees 1 through 5 in $n$,
and the leading $m^5$ coefficient is positive for every finite
$n\ge0$. A positive determinant implies $f>\lambda$, and
the other two factors have bounded absolute values. Thus this
strictness survives division even at an excluded single axis.

For a sequence of physical points converging to $YZ>0$, root
continuity suffices. When both increments vanish the limiting
base top is at least two, simple above $q$, so average the mixed
derivative. With only $Y\to0$ and $Z$ bounded away from zero,
average the first derivatives at the joint and single terms.
Two nonzero cosines suffice for simplicity above $q$, by the
secular sum at $q$ being at least $2/q$. Only $X,Z\to1$ requires
a further estimate. Exchange handles the other axis.

Here is an alternative to differentiating a Perron vector at
this corner. Eliminate the second normal as in Section 3 with
small coordinate $y\in[0,Y]$ and remaining block $T$ on
normals 1 and 3. The eliminated diagonal tends to 1, the top to
$q$ and $T$ to $qI$. For trial $\lambda$ near $q$ the upper
root $\phi_y(\lambda)$ of
$T+v_0r^\top/(\lambda-b)$ is nonincreasing in $\lambda$ by
nonnegativity of the products and a common shift. Its fixed
point is the full top, including missing cosines by continuity.
At fixed $\lambda$ the diagonal derivatives in $y$ are
$O(t^2+1-X+1-Z)$. Each off-diagonal is
$\sqrt{(1-X)(1-Z)}$ times a uniformly positive bounded factor
with bounded derivative. In the two by two root formula
$$
 (a+d)/2+\left\|\big((a-d)/2,\sqrt{bc}\big)\right\|_2
$$
for entries $a,b,c,d$, both arguments of the norm therefore
have Lipschitz constant $O(t^2+1-X+1-Z)$ in $y$. By the reverse
triangle inequality the root has the same bound. Monotonicity
in $\lambda$ transfers it unchanged to the fixed point. Compare
the two fixed points at the smaller argument. Consequently the
joint increment divided by $Y$ tends to zero even at a collision.
The single derivative tends to $q/2-1$ and $W_t\to1-q/2$,
giving divided limit 4 for both the reference and the physical
comparison.

Every sequence outside fixed open contact boxes therefore has
a convergent subsequence of arguments on which the difference
from the seam tends to a strictly positive number. A sequence
violating a uniform positive separation would contradict this
by compactness. Together with (3) and (5) this proves (1),
since its minimum factor never exceeds three. Individual grids
need no density assumption.

## Limits of verification

The exact tests include 1,176 character and displacement cases,
76 at tied representatives, on sides 6, 8 and 10. The
[ten Lean checks](../checks/PlaquetteOptimumCheck.lean) cover
scalar implications only. This second internal derivation
uses common physical identification, analytic bounds, incidence
coefficients and the stated common-coordinate envelope.
It is not a formalization of the infinite-dimensional argument
or external peer review. No numerical global cutoff, optimizer
on odd grids, detuned transition, microscopic TECT derivation
or continuum Yang-Mills result follows.
