# The complete zero set of the limiting shared-momentum contrast

## 1. Result

Use dimensionless momenta $p=(x,y,z)$ modulo $2\pi$ with $x$ common
to the two costs. Write
$$
 [f]=f(x,y,z)+f(x,0,0)-f(x,y,0)-f(x,0,z).
$$
For $c_i=\cos(p_i/2)$ put $A=c_1^2$, $B=c_2^2$, $C=c_3^2$,
$X=1-A$, $Y=1-B$, $Z=1-C$, $T=X+Y+Z$ and
$$
 f_q=\lambda_{\max}(cc^t+q\,\operatorname{diag}(X,Y,Z)),
 \qquad \mathcal B_q=[f_q].
$$
Evaluate the cosines anew at each argument. The shift $-qT/2$
in the [reference symbol](https://github.com/TECT-OpenPhysics/TECT-YM/blob/76bee8a730cceb146e5c4c82b6b574e6e1854b84/notes/shifted-cost.md) has zero bracket.
Reciprocal shifts conjugate the symbol by diagonal signs, so all
results include the periodic seams and both momentum signs.

**Theorem.** On the entire momentum torus,
$$
 \boxed{\frac4{27}\sqrt A\,YZ\ \le\ \mathcal B_2
                    \ \le\ 4\sqrt A\,YZ.}                       \tag{1}
$$
The lower constant is optimal for this product weight.
In particular the complete equality set is
$$
 \boxed{\mathcal B_2=0\iff
       x=\pi\ \text{or}\ y=0\ \text{or}\ z=0\pmod{2\pi}.}       \tag{2}
$$
The first plane is the only nontrivial one when both transverse
momenta are nonzero. The planes where just a transverse momentum
equals $\pi$ are not additional zero sets. Permute the coordinates
together with the choice of common axis.

There is also a quantitative distinction between the endpoint and
the approach to it. On $x=\pi$ and $1\le q<2$,
$$
 \mathcal B_q\ge\frac{q(2-q)}4 YZ,\qquad
 \lim_{q\uparrow2}\frac{\mathcal B_q}{2-q}=
 \begin{cases}
 \displaystyle YZ\frac{2BC+B+C}{(B+C)(1+B)(1+C)} & B+C>0,\\
 1 & B=C=0 .
 \end{cases}                                                   \tag{3}
$$
The limit is at least $YZ/2$. These are statements about the
ordered reference top. Section 6 distinguishes the physical
leading coefficient from the full Wilson cost at positive coupling.

## 2. All three roots, including missing cosines

At $q=2$ subtract $2I$ from the matrix. Its diagonal entries are
$-A,-B,-C$ and off-diagonal entries are $c_i c_j$. Expanding the
determinant gives
$$
 \det(rI-cc^t+2\operatorname{diag}(A,B,C))
       =r^2(r+S)-4ABC,\qquad S=A+B+C .                          \tag{4}
$$
Each principal minor of size two of the shifted matrix vanishes.
The identity agrees with the rank-one secular equation wherever
all its denominators are nonzero, but still holds at every pole.
Write $r(A,B,C)$ for the unique nonnegative solution. Then
$f_2=2+r$. With $ABC>0$ the top is positive after shifting and
simple. The discriminant is $16ABC(S^3-27ABC)$, so only the two
lower roots coincide when $A=B=C>0$. For $ABC=0$ the three
shifted eigenvalues are $0,0,-S$. They are all zero only at the
triple seam. Thus at $A=0$ each of the four tops is two, even
when the top eigenspaces differ. If $B=0$ alone, for example,
only the full and $xy$ symbols have that particular degeneracy.
Their cancellation does not imply cancellation of the other two.

The bracket is the rectangular increment
$$
 r(A,B,C)+r(A,1,1)-r(A,B,1)-r(A,1,C).
$$
It vanishes by identity if $Y=0$ or $Z=0$. We prove strictness
everywhere else with $A>0$ without dividing by a vanishing band gap.

## 3. A positive mixed kernel and its sharp lower estimate

First take $A,B,C>0$. Set $K=S+r$, $H=2S+3r$ and
$P=2AS+6BC+4Sr+3r^2$. By (4),
$$
 r_B=\frac{r(K-B)}{BH},\qquad
 r_{BC}=\frac{r K P}{BC H^3}>0 .                               \tag{5}
$$
For the second identity differentiate the first, using
$r_C=r(K-C)/(CH)$. The numerator after clearing $BC H^3/r$ is
$$
 C(H-2(K-B))H+\{(K-B+r)H-3r(K-B)\}(K-C)=KP .
$$
In particular, positivity follows already from a mixed derivative
in **squared cosines**. To obtain a uniform estimate keep the
weight
$$
 w(B,C)=\frac{8BC}{(B+C)^3}.
$$
A constant bound for $r_{BC}/\sqrt A$ alone cannot hold up to all
faces. For fixed positive $B,C$ its limit at $A\downarrow0$ is
$3\sqrt{BC}/(2(B+C)^{5/2})$, arbitrarily small at $C=1$, $B\downarrow0$.

We claim $r_{BC}\ge(4/27)\sqrt A\,w(B,C)$. Let $m=(B+C)/2$
and vary $D=BC$ at fixed $m,A$. By (4) and (5),
$$
 \frac{r_{BC}}{\sqrt A\,w}=\frac{2m^3\sqrt K\,P}{D^{3/2}H^3}.
$$
Its minimum for that sum occurs at $D=m^2$. To see this, let
$\mathcal L=D\,\partial_D$ at fixed sum. Implicit differentiation
gives $\mathcal L\log r=K/H\le1/2$ and
$\mathcal L\log\sqrt K=r/(2H)\le1/6$. Each nonnegative summand of
$P=2AS+6D+4Sr+3r^2$ has logarithmic derivative at most one.
Also $\mathcal L\log H\ge0$. The logarithmic derivative of the
ratio is at most $1/6+1-3/2=-1/3$. Increasing $D$ to $m^2$
keeps both coordinates between their original values.

At $B=C=m$, the cubic factors as
$(r+2m)(r^2+Ar-2Am)$. Write $u=r/m$ so that
$0<u<2$, $A=mu^2/(2-u)$. Substitution gives
$$
 \frac{r_{BC}}{\sqrt A\,w}
 =\frac{\sqrt{2-u}}{\sqrt m}\,
   \frac{4(u^2-4u+6)}{(4-u)^3(u+2)} .
$$
The first factor is at least one. For $u\le1$ use $m\le1$.
For $u\ge1$ use $2-u\ge m u^2$ from $A\le1$, giving a
lower bound $u\ge1$. For the second factor the exact certificate is
$$
 27(u^2-4u+6)-(4-u)^3(u+2)
 =(u-1)^2\{(u-4)^2+18\}\ge0.
$$
Equality in the pointwise estimate occurs at $A=B=C=1$.

## 4. Integrating all the way to the edges

For $b,c\ge0$ set $F(b,c)=4bc/(b+c)$ with the continuous value
zero at the origin. Its mixed derivative is exactly $w(b,c)$.
For a function of two variables denote its rectangular increment
on $[B,1]\times[C,1]$ by $\Delta$. For positive lower endpoints
apply the fundamental theorem of calculus twice. By continuity
the resulting inequalities extend to both zero edges. Directly,
$$
 \Delta F=2YZ\frac{2BC+B+C}{(B+C)(1+B)(1+C)}\ge YZ
 \quad (B+C>0).
$$
Indeed twice the numerator of the fraction minus its denominator
is $B(1-B)+C(1-C)+BC(2-B-C)\ge0$. At the origin $\Delta F=2$.
This proves the lower estimate. The weight matters. A balanced
pointwise comparison with $4BC/(B+C)^2$ alone would have integral
strictly below $YZ$ on a nonempty rectangle. With $A=1$ and
$B,C\uparrow1$ from below, the quotient $\mathcal B_2/(\sqrt A\,YZ)$
tends to $r_{BC}(1,1,1)=4/27$ by (5). Thus no larger uniform lower
constant is possible, even using sequences of physical grids.

For an independent size check observe that $H^3-4KP$ is nonnegative.
Its expansion is
$$
 \begin{aligned}
 &8A^2(B+C)+16A(B^2+C^2)+8ABC+8(B^3+C^3)\\
 &+r\{12A^2+32A(B+C)+20(B^2+C^2)+16BC\}+26Sr^2+15r^3 .
 \end{aligned}
$$
Consequently $r_{BC}\le r/(4BC)\le
\sqrt A/(2\sqrt{BC}\sqrt{B+C})$. After removing $\sqrt A$ the
majorant is decreasing in each coordinate, so its average over
the upper rectangle is at most its average over the unit square.
This follows by averaging first in one coordinate, then the other.
Substitute $b=u^2,c=v^2$ in the unit-square integral. The result is
$2\int_0^1\int_0^1(u^2+v^2)^{-1/2}\,du\,dv\le4$, using $1/u$
on $0<v<u$ and symmetry. This proves (1) by continuity, including
$A=0$. It also proves (2) with no positivity assumption about the
full Wilson contrast at nonzero coupling.

The order in (1) is uniform even near intersections. For example
at fixed $Y,Z>0$ the contrast vanishes linearly in the distance
$\pi-|x|$ on principal representatives. More precisely define
$G(b,c)=2\sqrt{bc/(b+c)}$ with $G(0,0)=0$. By (4),
$$
 \lim_{A\downarrow0}\frac{\mathcal B_2}{\sqrt A}=\Delta G,
 \qquad (4/27)YZ\le\Delta G\le4YZ .
$$
In contrast, each transverse zero contributes a quadratic factor
in its angle since $Y=\sin^2(y/2)$ and $Z=\sin^2(z/2)$.

## 5. What happens on the whole common seam before the limit?

On $A=0$ let $d=q-1\in[0,1]$. Subtract $qI$ from the matrix.
One eigenvalue is zero. The other two come from diagonals $-dB,-dC$
and off-diagonal $c_2 c_3$. The larger of these is
$$
 R_d(B,C)=\tfrac12\{\sqrt W-d(B+C)\},\qquad
 W=d^2(B-C)^2+4BC .
$$
It is nonnegative because $W-d^2(B+C)^2=4(1-d^2)BC$.
Thus this formula remains the top at every tie. At $d=1$ the
whole expression vanishes. For $B,C>0$,
$$
 \partial_{BC} R_d=\frac{2(1-d^2)BC}{W^{3/2}}
 \ \ge\ \frac{1-d^2}{4}w(B,C).
$$
The derivative identity follows by expanding
$W W_{BC}-W_B W_C/2=8(1-d^2)BC$. The bound uses $W\le(B+C)^2$.
Integrating as before gives the first part of (3).
For $BC>0$, rationalization gives
$$
 \frac{R_d}{1-d}
 =\frac{2(1+d)BC}{\sqrt W+d(B+C)}
 \longrightarrow \frac{2BC}{B+C}.
$$
On either zero edge $R_d$ vanishes identically. The four-term
limit is therefore $\Delta F/2$, proving (3). No assertion about
the double limit with $x$ moving is needed. The disappearance
at $q=2$ is a genuine degeneracy of the reference, not a reason
to assign a zero to the actual energy difference at positive $s$.

## 6. Physical normalization and scope of the coefficient

The matrix statement needs no physical assumptions. Its application
uses the [momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/76bee8a730cceb146e5c4c82b6b574e6e1854b84/notes/momentum-audit.md), Sections 2 and 6,
the [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/76bee8a730cceb146e5c4c82b6b574e6e1854b84/notes/curvature-audit.md), Section 1, and the
[radius audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/76bee8a730cceb146e5c4c82b6b574e6e1854b84/notes/radius-audit.md), Sections 2 and 4. These are
shared analytic inputs. Use four-dimensional Euclidean dynamical
SU(2) Wilson theory, product probability Haar measure on the full
gauge-invariant row, no gauge fixing, all representations, periodic
spatial side $N\ge5$ and stationary two-sided time reflected at zero.
For full plaquette traces put $M=\exp(s\sum_f\chi_f/4)$,
$K_{\rm phys}=M A_t M$ with probability temporal kernel proportional
to $\exp(t U\cdot V)$ per quaternion link. Use the actual positive
Haar-unit Perron function $\Omega$ and eigenvalue $\Lambda$.
The stationary map is $K_{\rm phys}(\Omega f)/(\Lambda\Omega)$
in density $\Omega^2$. Time is $na$, physical momentum $p/\ell$,
and $a,\ell>0$ stay fixed with $\hbar=1$. The two Fourier factors
$N^{-3/2}$ cancel the origin sum.

Take $0<s\le2^{-62}$, $0<t\le13/10$. With $k=I_2(t)/I_1(t)$,
$v=k^2$, $j=I_3(t)/I_1(t)$ and $d_0(z)=z/(1-z)$ set
$$
 A_2=\{d_0(v)+3d_0(vj)-4d_0(v^2)\}/16,\qquad
 \alpha=s^2 A_2,\qquad \beta=s^4/256,\qquad
 L=\alpha+\beta(1-5s^2/12+5s^4/48)+8\beta^2 .
$$
Here $A_2\ge t^2/600$ and $q=2h=2\alpha/L<2$. At fixed positive
$t$ the endpoint corresponds to $s\downarrow0$. For the least
centered energy define
$$
 D=-a[E]=a\{(E_{xz}-E_x)-(E_{xyz}-E_{xy})\}.
$$
The four-term bracket cancels the common log factors only after
normalization. We have, uniformly over all physical characters
including zero and the limiting symbol,
$$
 |D-4\alpha\mathcal B_2|
 \le 21\frac{28}{223}\frac{(2^{17}s)^4}{1-2^{17}s}.            \tag{6}
$$
To see this use the normalized square graph divided by $k^4$.
Its three rates are the upper centered rates, real and positive,
separated from the remaining spectrum. The coefficient of degree
two in its log is a common scalar plus $A_2 J$, with
$J=4(cc^t+2\operatorname{diag}(X,Y,Z)-TI)$. This uses the
quadratic coefficient in the physical chart, also at zero
momentum. The raw vacuum cancellation of disjoint hops must be
kept. The change of square coordinates starts at degree two and
commutes with the identity at degree zero. No fourth-order raw
coordinate identity at zero is assumed.

The incident-norm contour bound yields absolute row norm
$\|G_N-I\|_\infty\le28/251$ on $|s|\le2^{-17}$ before Fourier
selection. Consequently $\|\log G_N\|_\infty\le28/223$. Odd orders
one and three vanish by link parity. Cauchy gives the right side
of (6) without the factor 21 for the matrix remainder from degree
four onward. For each three by three symbol, unitary triangularization
of a Hermitian core plus error $E'$ with real final spectrum bounds
the top displacement by $3\sqrt3\|E'\|_\infty$. Indeed the strictly
upper part in triangular coordinates has Frobenius norm at most
$2\|E'\|_F$ by the skew difference. The core thus differs from the
real diagonal there by at most $3\|E'\|_F$ in operator norm.
Summing four costs gives less than 21. This reasoning retains all
three competing roots and requires no internal gap. The common
thermodynamic symbol inherits the bound by continuity along
physical grids.

In particular the coefficient of $s^2$ in the energy saving is
$4 A_2 \mathcal B_2/a$ at fixed positive $t$. More generally
$D/(4\alpha)\to\mathcal B_2$ uniformly whenever $q\to2$ in the
stated box since $s^4/\alpha\to0$. For each fixed momentum off
(2) the physical sign is positive for sufficiently small $s$
at fixed $t$. A sufficient condition at finite $s$ is that
$(16/27)\alpha\sqrt A\,YZ$ exceed the right side of (6).
The estimate is not relative near the zeros.

On $y=0$ or $z=0$ the full physical contrast is identically zero
by cancellation. On $x=\pi$ with $YZ>0$ the leading coefficient
alone vanishes. Here the reference correction in (3), after
multiplication by $4L$, has the same spatial order as the physical
fourth-order terms. The endpoint calculation alone cannot decide
their competition. The existing positive result near the triple
seam is consistent with this classification.

On even grids at fixed common axis there are $2N^2-N$ trivial
zeros and $(N-1)^2$ further zeros of the reference contrast.
On odd grids only the first count occurs. Indeed $\pi$ is absent,
and for nonzero transverse components the contrast is at least
$(4/27)\sin(\pi/(2N))\sin^4(\pi/N)$. This is a grid-dependent
lower bound on the reference, not a volume-independent physical
gap. The formulas use the torus identification of both ends.

## 7. Tests and limits

The companion program checks the determinant and mixed numerator,
isolates roots by exact rational bisection, tests the balanced
case, the sharp limit, the two seam formulas and finite grid counts.
It includes a failure of a constant uniform pointwise derivative
bound, and a transverse-only seam as a test against exchanging
the role of the common component. Six Lean declarations check
scalar identities and an inequality. They do not formalize the
integrals, the analytic graph inputs or the full physical theorem.
This is internal work. Independent mathematical review remains
open. There is no inference of a microscopic TECT model, a
regulator limit, or a continuum Yang-Mills mass gap.
