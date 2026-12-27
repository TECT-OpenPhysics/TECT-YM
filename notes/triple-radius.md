# A fixed radius for the shared momentum inequality near the triple seam

## 1. Statement and inputs

Use four-dimensional Euclidean dynamical SU(2) Wilson theory as in the
[shared momentum comparison](https://github.com/TECT-OpenPhysics/TECT-YM/blob/9a8e2549cf333d4cb38a58931a8b6d1471301c93/notes/shifted-cost.md), Sections 1, 2 and 4.
The row is gauge invariant with probability product Haar measure,
all representations and no gauge fixing. Space is periodic of side
$N\ge5$, time stationary and two-sided with reflection at zero.
The result includes the limiting thermodynamic dispersion. Write
$\ell,a>0$ for the fixed spacings, $p/\ell$ for physical momentum,
$na$ for physical time and $\hbar=1$. Use the least centered energy
$E$ at each character. For $p=(x,y,z)$ write subscripts for retained
components and put
$$
 [f]=f_{xyz}+f_x-f_{xy}-f_{xz},\quad
 D=-a[E]=a\{(E_{xz}-E_x)-(E_{xyz}-E_{xy})\}.
$$
For $0<s\le2^{-62}$ and $0<t\le13/10$, set
$$
 v=k^2,\quad k=I_2(t)/I_1(t),\quad j=I_3(t)/I_1(t),\quad
 A_2=(d(v)+3d(vj)-4d(v^2))/16,\quad d(u)=u/(1-u),
$$
$$
 \alpha=s^2 A_2,\quad \beta=(s/4)^4,\quad w=\beta^2,\quad
 L=\alpha+\beta(1-5s^2/12+5s^4/48)+8w,\qquad h=\alpha/L.
$$
These are the same Bessel ratios and coefficients as before.
Let $c_i=\cos(p_i/2)$ on principal representatives, $X_i=1-c_i^2$,
$T=\sum_i X_i$ and $R=\sum_i c_i^2$ at the full argument.

**Theorem.** For any choice of common axis,
$$
 \boxed{\quad 1/4<h<1,\qquad R\le1/16
          \quad\Longrightarrow\quad D>\beta/10.\quad}           \tag{1}
$$
In particular the entire closed torus ball of radius **$1/2$ radian**
about $(\pi,\pi,\pi)$ works, with physical radius $1/(2\ell)$.
Indeed if $\delta_i=\pi-|p_i|$, then
$4R=4\sum_i\sin^2(\delta_i/2)\le\|\delta\|_2^2$.
The saving in energy is greater than $s^4/(2560a)$.
The estimate compares two changes. Their individual signs are not
assumed. The original global $D>15w X_2 X_3$ for $h\le1/4$
and $X_2X_3>0$ is unchanged.

Keep $K=M A_t M$ with $M=\exp(s\sum_f\chi_f/4)$ for full fundamental
traces and the normalized temporal kernel proportional to
$\exp(t U\cdot V)$ per quaternion link. Use the actual positive
Haar-unit vacuum $\Omega$ and Perron eigenvalue $\Lambda$.
The stationary transition is $K(\Omega f)/(\Lambda\Omega)$.
Put $r=e^{-aE}/k^4$, so $D=[\log r]$. A scalar cancels in this
contrast only after using the same normalization for all four terms.

We import the three-dimensional band at each physical momentum and its
thermodynamic limit from the [momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/9a8e2549cf333d4cb38a58931a8b6d1471301c93/notes/momentum-audit.md),
the analytic row bounds of the [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/9a8e2549cf333d4cb38a58931a8b6d1471301c93/notes/curvature-audit.md)
and the estimates in the [mixed](https://github.com/TECT-OpenPhysics/TECT-YM/blob/9a8e2549cf333d4cb38a58931a8b6d1471301c93/notes/mixed-audit.md) and
[marginal](https://github.com/TECT-OpenPhysics/TECT-YM/blob/9a8e2549cf333d4cb38a58931a8b6d1471301c93/notes/marginal-audit.md) audits. The three divided rates
are in $[127/128,129/128]$ and the rest are at most $73/128$.
We always take the largest of the three. On each argument evaluate
the cosines and $T$ anew, including a cosine of one for any deleted
angle. The Fourier phases use doubled face-center displacements
$2n+e_i-e_j$ with shortest ties split. Reciprocal shifts conjugate
the symbol by diagonal signs, and two factors $N^{-3/2}$ cancel
the origin sum. There is no extension of a finite grid to fictitious
eigenvalues.

## 2. Two comparisons for the reference matrix

Write $D_X=\operatorname{diag}(X_i)$ and
$f_q=\lambda_{\max}(cc^t+qD_X)$. By Section 2 of the shared momentum
comparison $f_q\ge q$, $(f_q)_x\ge2$ and $[f_q]\ge0$ for
$0<q<2$, hence also for $q=2$ by continuity. In the following
estimates $R\le1/16$ always refers to the full argument.

For $1/2\le q\le17/10$ both plane tops are at most
$B=(q+2-1/40)/2$. Indeed split off the coordinate with cosine one
and apply Cauchy-Schwarz to the other pair. The Rayleigh quotient
is bounded above by the top of
$$
 \begin{pmatrix}q+1/16&1/4\\1/4&1\end{pmatrix}.
$$
Both diagonal gaps to $B$ are positive. The determinant of the
difference is concave in $q$ with endpoint values $313/3200$ and
$1/3200$. Thus $[f_q]\ge q+2-2B=1/40$.

For $17/10\le q\le2$ write $d_*=2-q$. At a plane take any unit
maximizer at $q$. Its squared mass in the deleted coordinate is at
most $(1/16)/(q-1)^2$ by that row of the eigenvalue equation.
Its expectation of $D_X$ is therefore at least
$$
 \eta(q)=\frac{15}{16}\left(1-\frac{1}{16(q-1)^2}\right).
$$
Testing the same vector at two shows that the plane loses at
least $\eta(q)d_*$ on going from two to $q$. The full top loses
at most $d_*$ by $D_X\le I$. The axis loses at most $d_*/2$.
In fact at two the nontrivial axial block is
$$
 \begin{pmatrix}2-c_1^2&\sqrt2 c_1\\ \sqrt2 c_1&2\end{pmatrix}.
$$
A top vector can be chosen with first mass at most one half,
also at $c_1=0$. Test this vector at $q$. Combining with
$[f_2]\ge0$ gives
$$
 [f_q]\ge(2\eta(q)-3/2)d_*
 \ \ge\
 \begin{cases}
  0.12d_* & q\ge1.7,\\
  0.25d_* & q\ge1.999 .
 \end{cases}                                                   \tag{2}
$$
The second estimate strengthens the first on the overlap. Neither
requires differentiation of a multiple eigenvalue.

For $q=2h$ the reference top is $f_q-hT$, and $[T]=0$.
The shared momentum comparison, equation (4), gives
$$
 D\ge4L[f_q]/\rho+15.9w X_2X_3-2.5\cdot10^{-10}(\alpha+w),
 \quad |\rho-1|<2\cdot10^{-27}.
$$
Here $\alpha+w\le L<10^{-37}$ and
$0.99\beta<L-\alpha<1.01\beta$. For $1/4<h\le0.85$ this gives
$D>0.09L>\beta/10$. For $0.85\le h\le0.9999$, (2) gives
$D>0.9\beta$ since $d_*=2(1-h)$ and $L\le10^4(L-\alpha)$.
The absolute error proportional to $L$ cannot be used this way
all the way to $h=1$.

## 3. Fourth order in the full logarithmic matrix

Use this section for $h>0.9999$. All four characters in (1) are
nonzero. We first work at finite volume. The region excludes odd
$N\le9$ as checked below, so the local incidence counts for $N\ge6$
apply. Let $B_N$ be the divided physical graph matrix in free square
coordinates in the curvature audit. Write
$$
 J=4(cc^t+2D_X-TI),\quad J_\perp=4(cc^t-I+D_X),\quad O=2I-4D_X.
$$
These are respectively the full link-neighbor matrix, its perpendicular
part and the opposite cube steps. Use $B_2,H,V,P_o,P_a$ of the
[fixed temporal coefficient](https://github.com/TECT-OpenPhysics/TECT-YM/blob/9a8e2549cf333d4cb38a58931a8b6d1471301c93/notes/triple-rate.md), Sections 1-3,
with its $x$ replaced by $v$. Specifically $B_2$ replaces $d(u)$
in $A_2$ by $e(u)=u/(1-u)^2$. Define
$$
 P_a^*=P_a+512(V-H),\qquad m=256(H+A_2^2/2-A_2 B_2).
$$
We will use the following decomposition, with real $g,b$ independent
of the nonzero character and possibly dependent on volume:
$$
 \log B_N=gI+bJ+\beta(P_o O+P_a^* J_\perp+m J^2)+E_6,
 \qquad \|E_6\|_\infty<8\cdot10^{-6}\beta.                    \tag{3}
$$
Here $b$ starts at $\alpha$. This assertion needs the matrix
before taking the scalar contrasts in the point calculation.

First, at a nonzero character the free square coordinates agree
exactly for the raw one-sided graph and the normalized derivative
graph. Section 6 of the momentum audit gives the compression of
the pullback of a raw vector $u$ as
$P u-Pu_*\langle1,u\rangle$ with raw vacuum $u_*$.
A proper nonempty subset of a square is a forest, so disconnected
terms cannot contribute to the compression. Translation kills
$\langle1,u\rangle$ here. Both graphs have identity projection on
the free coordinates. Thus division by the actual $\Lambda$ is
required, with no extra fourth-order change of basis on these
characters. We do not assert this for the zero character.

Second, let $Z$ be the raw graph matrix for $\exp(s\sum_f\chi_f/2)A_t/k^4$.
Use the Schur terms $S_2(z),S_4(z)$ of the fixed temporal coefficient.
Coefficient extraction at fixed $N,t$ gives
$$
 Z=I+s^2S_2(1)+s^4\{S_4(1)+S_2'(1)S_2(1)\}+O_{N,t}(s^6).
$$
Indeed each Taylor term in $z-1$ of the Schur matrix multiplies
the corresponding power of $Z-I$ on the right. This follows by
applying the identity to projected eigenvectors spanning the graph
for real $s$ near zero, since the one-sided transfer is similar to
the symmetric one. Equivalently solve the complementary graph
equation by series. Odd orders through five vanish by the closed
face test. The log adds $-S_2(1)^2/2$ at degree four and subtracts
$\log\Lambda$ times the identity.

For clarity, the incidence reduction before evaluating any lines
is as follows. Here equivalence discards only a common scalar and
a multiple of $J$ on nonzero characters.

* $S_2(1)=u_0 I+A_2 J$ and $S_2'(1)=u_1 I-B_2 J$.
  This keeps the intermediate vacuum derivative.
* Six distinct faces give $(P_o O+P_a J_\perp)/256$ in $S_4(1)$.
  The only nonempty closed odd support is a cube. Its six- and
  eight-link cuts give the two clock sums.
* Equal marks give a scalar. Two distinct faces alone give only
  incidence terms. For three distinct faces expand the dependence
  on the two incidences of the extra face into a constant, two
  linear terms and their mixed difference. The first three sum to
  a function of end incidence since the degree is twelve. Such
  terms give only $I,J$ and an all-ones matrix, the latter zero
  on every nonzero character. The same-link correction is a
  multiple of $J$.
* By the ordered word and singlet sums of Section 3 of the fixed
  temporal coefficient, the mixed differences are $A_2^2+H$ and
  $A_2^2+V$. Count two-step paths by $J^2$ with scalar returns.
  For adjacent ends the two same-link paths are absorbed into $J$.
  Only perpendicular ends have two additional paths on distinct
  links. Thus the repeated part is equivalent to
  $(A_2^2+H)J^2+2(V-H)J_\perp$.

This gives (3) through order four, including both the negative
feedback and the log correction. At the seam
$4(P_o+P_a^*)+32m=256C(t)$, in agreement with the
[point audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/9a8e2549cf333d4cb38a58931a8b6d1471301c93/notes/triple-audit.md). The separate coefficient of
$J$ has not been canceled by evaluating a line.

Finally use the normalized graph, for which
$\|B_N-I\|_\infty\le28/251$ on $|s|\le2^{-17}$ on all faces.
The matrix log series costs at most $28/223<0.126$.
By Cauchy and parity, with $Q=2^{17}s\le2^{-45}$, the tail is
at most $0.126 Q^6/(1-Q)<8\cdot10^{-6}\beta$ since
$Q^6/s^4\le2^{-22}$. Fourier row sums retain this bound.
No uniform norm of the raw similarity or vacuum expansion was used.

## 4. Bounds with the original clock

Put $z_0=1/9$ so $0<j\le v<z_0$. Use the following constants
from Section 5 of the point audit:
$$
 U_i=\frac{25 z_0^{2-i}}{256\,3^i(1-z_0^{4-i})}\quad(0\le i\le2),
 \quad p_0=\frac{(1-z_0)^{-1}+3z_0/(1-z_0^2)}{16},\quad
 p_1=\frac{(1-z_0)^{-2}+3z_0/(1-z_0^2)^2}{16}.
$$
The nonnegative three-face sums $F$ with $i\le2$ incidences
are bounded by $U_i v^2$, and $0<A_2\le p_0v$,
$0\le B_2\le p_1v$. For the latter sign use
$(1+v)^2\ge4v$. The corner weights give
$$
 F_{111}\le \frac{25}{256}\frac{z_0(1+9z_0^2+6z_0^3)}
                                      {16(1-z_0)}.
$$
Indeed the two outer factors cost at most $5/4$ each.
Expanding the two mixed differences gives
$$
 -(3U_2+U_0)v^2\le V-H\le F_{111}+3U_1v^2,
 \qquad -2U_1v^2\le H\le(U_2+U_0)v^2.
$$
The positive clock series give $P_o+P_a\ge2+20v$.
Evaluation at $z_0$ and the preceding bounds yield
$$
 1\le P_o<3.01,\quad 0.78<P_a^*<3,\quad
 P_o+P_a^*\ge2+18v,\quad |m|\le4.21v^2<0.052.                \tag{4}
$$
In particular $512(3U_2+U_0)<18$ and
$256\max(U_2+U_0+p_0^2/2,2U_1+p_0p_1)<4.21$.

To control $b$ test entry $(2,3)$ at the physical character
$(2\pi/N,0,0)$. The matrix estimate of the shared momentum
comparison gives
$$
 B_N=\rho I+4L(cc^t+h(2D_X-TI))-16wTcc^t+W_0,\qquad
 \|W_0\|_\infty\le2\cdot10^{-11}(\alpha+w).
$$
Here $\|B_N-\rho I\|_\infty<30L$ and $w/L<10^{-75}$.
Expand the log around $\rho I$ with quadratic error at most
$(30L/\rho)^2/(1-30L/\rho)$. Thus its tested entry differs
from $4L$ by less than $10^{-8}L$. In (3) the entry of $J$
is four, that of $O$ zero and $\|J\|_\infty\le12$.
Hence $|4b-4L|<10^{-8}L+20\beta$.
Since $\beta/L<0.000102$, we have $b>0.999L$ and $b>9000\beta$.

## 5. Keeping the crossings

Let $M_0=bJ+\beta(P_o O+P_a^* J_\perp)$,
$B_*=b+\beta P_a^*$ and $q'=2-\beta(P_o+P_a^*)/B_*$.
Then $1.999<q'<2$ and exactly
$$
 M_0=4B_*(cc^t+q'D_X)+\{\beta(2P_o-4P_a^*)-4bT\}I .
$$
The scalar has zero bracket. By (2),
$[\lambda_{\max}(M_0)]\ge\beta(P_o+P_a^*)$.
It is essential to retain the perpendicular and opposite clocks
in the leading matrix, even where there is no preferred top vector.

For the term $\beta m J^2$ use its common sign. Everywhere $J\ge-4I$
since $(J+4I)/4$ has quadratic form
$\sum_{i<j}|c_j u_i+c_i u_j|^2$ on a vector $u$.
At the full argument $\lambda_{\max}(J)\le-4+8R$.
At the axis the block in Section 2 gives
$\lambda_{\max}(J)\le4(1+R+\sqrt{2R})<5.67$.
At a plane the same two-by-two upper comparison at $q=2$
has top at most $2+2/16$ by its determinant test. As
$T\ge2-1/16$, the plane norm of $J$ is at most four.
For $m<0$ only full and axial tops can cost in a lower bound,
at most $(16+5.67^2)|m|\beta$. For $m\ge0$ only the two
planes can cost, at most $32m\beta$. Either cost is below
$49\cdot4.21v^2\beta$ for $v>0$.

The symmetric core of (3) may have coincident eigenvalues.
The Euclidean norm of the remaining directed error is at most
$\sqrt3\|E_6\|_\infty<0.000014\beta$. Along the straight perturbation
each eigenvalue stays within this radius of the symmetric spectrum
by the resolvent bound. Every connected component of the three
closed disks retains its count by continuity. The component
containing the largest center therefore retains a real part at
least that center minus five radii. The upper loss is at most one
radius. The actual log rates are real by the physical similarity.
For the four terms together a loss of $0.001\beta$ suffices.
Consequently
$$
 D/\beta\ge 2+18v-49\cdot4.21v^2-0.001>1
$$
by concavity and the two endpoint values on $[0,1/9]$.
This proves (1) without any inverse internal band gap.

## 6. Physical grids and limits

On an odd grid the closest point has $\|\delta\|_2=\sqrt3\pi/N$
and $R=3\sin^2(\pi/(2N))$. For $N\le9$ the latter exceeds $1/16$
by $\sin u\ge u-u^3/6$ at $u=1/6$ and monotonicity. For odd
$N\ge11$ even the ball includes the nearest points. On an even
grid the center is present, and the first other points enter the
ball at $N=14$. These are sampling facts, not finite-volume
extensions by interpolation. All estimates have strict numerical
slack uniform in the grid. The limiting symbol obeys them by
taking physical sequences from inside the region and using
continuity up to the boundary at fixed couplings. No exchange of
the coupling and volume limits is required.

The radius is sufficient. No maximal radius, global inequality
for $h>1/4$, new continuum claim or microscopic TECT derivation
is inferred. This is an internal analytic argument conditional
on the cited physical and analytic inputs. Exact rational controls
check the margins and example matrices. The Lean checks cover
scalar identities only. Independent review of the off-seam matrix
reduction remains open.
