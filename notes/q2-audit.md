# A second derivation of the endpoint zeros and the sharp constant

## 1. Decision and scope

This internal audit checks the [endpoint result](https://github.com/TECT-OpenPhysics/TECT-YM/blob/dec14af167f94e5e4a6d50b32887653d2b35ce0f/notes/q2-equality.md).
We retain its full momentum torus, the ordered top of all three
bands, the common direction and its physical conventions. The previous
answer is known. No external review is implied.

For dimensionless $(x,y,z)$ modulo $2\pi$ use the bracket
$$
 [f]=f(x,y,z)+f(x,0,0)-f(x,y,0)-f(x,0,z).
$$
Write $c_i=\cos(p_i/2)$, $(A,B,C)=(c_1^2,c_2^2,c_3^2)$,
$(X,Y,Z)=(1-A,1-B,1-C)$, $T=X+Y+Z$, and
$$
 f_q=\lambda_{\max}(cc^t+q\,\mathrm{diag}(X,Y,Z)),\quad
 \mathcal B_q=[f_q],\qquad W=\sqrt A\,YZ .
$$
Our estimates are
$$
 \boxed{\frac4{27} W\left(1+\frac X8+\frac{Y+Z}{96}\right)
       \le\mathcal B_2\le 4\log(1+\sqrt2)\,W.}                 \tag{1}
$$
This recovers the complete equality set $x=\pi$ or $y=0$ or
$z=0$ modulo $2\pi$. The infimum of $\mathcal B_2/W$ on $W>0$
is $4/27$. It is never attained there. A sequence in that domain
approaches the infimum **if and only if** all three angles tend
to zero on the torus. The extra margins in (1) are sufficient,
with no optimality claim for those margins or the upper bound.

## 2. Ordering without a secular pole

Subtract $2I$. With $D=\mathrm{diag}(c_i)$ the matrix becomes
$D({\bf1}{\bf1}^t-2I)D$. For invertible $D$, congruence gives
one positive and two negative eigenvalues since the middle form
has spectrum $1,-2,-2$. With one or two nonzero cosines the
active block is a negative outer product of rank one. In the
two-coordinate case use the vector $(c_i,-c_j)$. The spectrum is
$0,0,-(A+B+C)$. With no active coordinate the top is triple.
Shifting any angle by $2\pi$ conjugates the matrix by a diagonal
sign. Congruence fixes the inertia here, not the eigenvalue sizes.

For $ABC>0$, a positive shift $r$ bounds the shifted top from
above precisely when
$$
 \frac A{r+2A}+\frac B{r+2B}+\frac C{r+2C}\le1 .
$$
This follows by dividing the quadratic form by the positive
diagonal $rI+2D^2$ and testing a rank-one projection. The
left side strictly decreases from $3/2$ to zero. Multiplying
only at the positive root gives $r^2(A+B+C+r)=4ABC$.
Thus $f_2=2+r$ including the separate zero cases. In particular
$A=0$ kills all four shifted tops, while at $A=1,B=C=0$
the bracket is one. Changing only which axis is common can
change the answer. At $B=1$ or $C=1$ cancellation is exact.

## 3. An imbalance polynomial in place of constrained optimization

For positive $A,b,c\le1$ write $r=r(A,b,c)$ and $K=A+b+c+r$.
Logarithmic differentiation of $r^2K=4Abc$ gives
$$
 L=2/r+1/K,\quad Lr_b=1/b-1/K,\quad Lr_c=1/c-1/K,
 \qquad Lr_{bc}=2r_b r_c/r^2+(1+r_b)(1+r_c)/K^2 .
$$
All three derivatives are positive. The same first derivative
formula holds for $A$, giving $r\le r(1,1,1)=1$ and $K\le4$.

Use the geometric mean $m=\sqrt{bc}$ and set
$$
 v=(b+c)/(2m)\ge1,\qquad u=r/m=2\sqrt{A/K}\in(0,2).
$$
To check the change of variables use $A/m=u^2(u+2v)/(4-u^2)$,
$K/m=4(u+2v)/(4-u^2)$ and $bc=m^2$. In the last derivative above
substitute $r_b r_c=(1/(bc)-(b+c)/(bcK)+1/K^2)/L^2$ and
$r_b+r_c=((b+c)/(bc)-2/K)/L$. Cancellation gives
$$
 m r_{bc}=\frac{4u\,P}{H^3},\quad H=16v+12u-u^3>0,\quad
 P=(u+2v)(u^2+4uv+4)(u^4-6u^2+8uv+24).
$$
For a direct positivity certificate, expand $27v^2 P-H^3$ in
powers of $v-1$. The coefficients in ascending order are
$$
\begin{aligned}
 &(u-1)^2(u+2)^5((u-4)^2+18),\\
 &6(u+2)^3(9u^4+19u^3+96u(2-u)+6u+68),\\
 &3(u+2)(9u^6+144u^5+126u^4+792u^2(2-u)+256u^2+5536u+544),\\
 &2(81u^6+432u^5+270u^2(2-u)(2+u)+9288u^2+13824u+544),\\
 &216u(u^4+40u+32),\qquad 1728u^2 .
\end{aligned}
$$
All are nonnegative. The first two show that equality requires
$u=v=1$. No optimization at fixed $b+c$ is needed. Also
$$
 \frac{u}{\sqrt A}=\frac2{\sqrt K}\ge1+\frac{4-K}8
     \ge 1+\frac{X+(1-b)+(1-c)}8 .
$$
The first inequality follows from $(\sqrt K-2)^2(\sqrt K+4)\ge0$.
As $1/(mv^2)\ge1/(mv^3)=8bc/(b+c)^3=:w$, we obtain
$$
 r_{bc}\ \ge\ \frac4{27}\frac{u}{mv^2}
 \ \ge\ \frac4{27}\sqrt A\left(1+\frac{X+1-b+1-c}8\right) w .       \tag{2}
$$
Dropping $w$ on the right is unsafe. For example take $b=2^{-10}$,
$c=1$, $u=2^{-10}$, $r=u\sqrt{bc}$ and
$A=r^2(b+c+r)/(4bc-r^2)$. The log derivative gives
$r_{bc}^2/A<(4/27)^2$ by rational substitution.

## 4. Boundary integrals and the sharp limit

Write $\Delta$ for the rectangular increment over
$[B,1]\times[C,1]$ at fixed $A$. Then $\mathcal B_2=\Delta r$.
Initially take $B,C>0$. Since $w=\partial_{bc}(4bc/(b+c))$,
$$
 \int_B^1\!\int_C^1 w\,dc\,db
 =2YZ\,\frac{2BC+B+C}{(B+C)(1+B)(1+C)}\ge YZ.
$$
The numerator after subtracting $YZ$ over the same denominator
contains $B(1-B)+C(1-C)+BC(2-B-C)\ge0$. Also $w\ge bc$, so
the integral of $(1-b)w$ is at least
$$
 YZ\,Y(1/2-Y/3)(1-Z/2)\ge YZ\,Y/12 .
$$
Exchange $b,c$ for the other term. Integrating (2) proves the
lower half of (1) without a lower cutoff on the aspect ratio.

For an integrable upper bound put $S=A+b+c$. The log derivative
formula simplifies to
$$
 r_{bc}=\frac{r K(2AS+6bc+4Sr+3r^2)}{bc(2S+3r)^3}.
$$
Here $2AS+6bc\le2S^2$ since $3bc\le S(b+c)$, and
$(2S+3r)^3-4K(2S^2+4Sr+3r^2)=12S^2r+26Sr^2+15r^3$.
Thus $r_{bc}\le r/(4bc)\le\sqrt A/(2\sqrt{bc(b+c)})$.
With $b=B+Yt,c=C+Zs$ the mean of the last kernel divided
by $\sqrt A$ is bounded by its mean at $b=t,c=s$. Over the unit
square the substitution $t=l^2,s=j^2$ gives
$$
 2\int_0^1\!\!\int_0^1\frac{dj\,dl}{\sqrt{l^2+j^2}}
 =4\int_0^1\frac{dh}{\sqrt{1+h^2}}=4\log(1+\sqrt2)<4
$$
by splitting at $j=l$ and taking $j=lh$ on one triangle.
The continuous extension of $4bc/(b+c)$ at $(0,0)$ is zero,
with rectangle increment two there. The kernel estimate and
continuity of the ordered top allow both lower limits to vanish,
including together. At $A=0$ use the rank calculation directly.
In particular no atom is lost at a corner. For fixed $b,c>0$,
$r/\sqrt A\to2\sqrt{bc/(b+c)}$ as $A\downarrow0$, with zero on
either axis. Even with $b,c$ moving to the origin this quotient
is bounded by $2\sqrt{\min(b,c)}$.

Independently, take $A=1$ and $B=C=1-e$ with $e\downarrow0$.
The two coincident coordinates reduce each top to a quadratic.
For $p=r(1,1-e,1-e)$ and $l=r(1,1,1-e)$ use
$$
 p^2+p=2(1-e),\qquad l^2+(1-e)l=2(1-e).
$$
The positive solutions near one give
$$
 p=1-2e/3-4e^2/27-16e^3/243+O(e^4),\quad
 l=1-e/3-4e^2/27-20e^3/243+O(e^4).
$$
Thus $(p+1-2l)/e^2=4/27+8e/81+O(e^2)$. In particular the
lower constant cannot increase even on the union of periodic grids,
where one can take $e=\sin^2(\pi/N)$. Conversely (1) forces
$X,Y,Z\to0$ on every sequence approaching the infimum with $W>0$.
For sufficiency, the average of $r_{bc}$ over the shrinking
rectangle tends to $r_{bc}(1,1,1)=4/27$ by continuity and
$\sqrt A\to1$. This covers arbitrarily unequal rates of approach.

For period $N\ge5$ the transverse zero planes contribute
$2N^2-N$ points by inclusion-exclusion. Only even periods admit
the common pi plane, adding $(N-1)^2$ further points. On odd
periods the least $|\cos(x/2)|$ is $\sin(\pi/(2N))$ and each
nonzero transverse sine in absolute value is at least $\sin(\pi/N)$.
This recovers the earlier grid estimate with no new physical states.

## 5. Reopening the common seam

Set $A=0$, $d=q-1\in[0,1)$ and $\gamma=1-d^2=q(2-q)$.
After subtracting $qI$ the common direction gives zero.
On the other two coordinates the trace is $-d(b+c)$ and
determinant $-\gamma bc$. For $b,c>0$ the top $R$ is positive
and satisfies $R^2+d(b+c)R=\gamma bc$. It extends by zero
when $bc=0$, also when $d=0$ makes the whole block zero there.
Euler homogeneity gives $R_{bc}=-b R_{bb}/c$.
Set $D=2R+d(b+c)$. Then $DR_b=\gamma c-dR$,
$DR_{bb}=-2R_b(R_b+d)$ and
$D^2 R_b(R_b+d)=\gamma c^2$ by the quadratic. Hence
$$
 R_{bc}=\frac{2\gamma bc}{D^3}\ge\frac{\gamma}4 w,
 \qquad D^2=(b+c)^2-\gamma(b-c)^2.
$$
Integration recovers $\mathcal B_q\ge\gamma YZ/4$.
At $q\uparrow2$, $R/(1-d)=(1+d)bc/(R+d(b+c))\to2bc/(b+c)$
for positive arguments, and the quotient is zero on either axis.
Taking the four terms gives the fraction in Section 4 times $YZ$,
or one when $B=C=0$. In particular it is at least $YZ/2$.
This is a reference result on the plane. It imposes no joint
limit on $x$ and $q$ approaching their endpoints.

## 6. The physical coefficient from the symmetric transfer

We use the [momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/dec14af167f94e5e4a6d50b32887653d2b35ce0f/notes/momentum-audit.md)
for the free Haar spectrum, analytic coordinate map, three-band
identification and thermodynamic limit. We use Section 1 of the
[curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/dec14af167f94e5e4a6d50b32887653d2b35ce0f/notes/curvature-audit.md)
for the uniform graph disk. These are shared inputs. None is
needed for (1).

Work with four-dimensional Euclidean dynamical SU(2) Wilson links,
periodic cubic space $N\ge5$, all representations on the invariant
row, probability product Haar measure and no gauge fixing. Time
is two-sided and stationary, reflected at zero. Spacing $\ell>0$,
time step $a>0$, physical momentum $p/\ell$, delay $na$ and
$\hbar=1$ are fixed in the original units. Use the sum $U$ of
fundamental spatial half traces. For the probability temporal
convolution $A_t$ proportional linkwise to $\exp(t U_1\cdot U_2)$
in unit quaternions, take $K_s=e^{sU/2}A_t e^{sU/2}$ and the
actual positive Haar-unit Perron vector $\Omega_s$ of eigenvalue
$\Lambda_s$. The stationary action is
$K_s(\Omega_s f)/(\Lambda_s\Omega_s)$ in density $\Omega_s^2$.
Take $0<s\le2^{-62}$ and $0<t\le13/10$.
Write $k=I_2(t)/I_1(t)$, $j=I_3(t)/I_1(t)$, $v=k^2$,
$b_0=v^2$ and $d_0(z)=z/(1-z)$.

At fixed volume first expand the **symmetric** transfer on the
whole free square eigenspace of eigenvalue $b_0$. Write $P$ for
its projection. The linear compression vanishes. In the quadratic
graph equation the direct coefficient
$(U^2A_t+2UA_t U+A_t U^2)/8$ and the two linear terms joined by
the complementary inverse $(b_0-A_t)^{-1}$ give, after division by
$b_0$, the following weight for an intermediate eigenvalue $r'$:
$$
 \frac{b_0+r'}{4b_0}+\frac{(b_0+r')^2}{4b_0(b_0-r')}
 =\frac{b_0+r'}{2(b_0-r')}=:H(r').
$$
The inverse acts only off $P$. This calculation uses no selected
eigenline. Constant, linear and quadratic terms are unchanged by
an analytic change of band coordinates equal to the identity at
zero, since the constant is scalar and the linear term zero.
Perron division changes the quadratic term by a common scalar.
For odd orders one and three, link sign changes force the odd
faces among the two exterior traces and at most three insertions
to form a closed binary surface. Project onto a coordinate plane
modulo two. Any nonempty closed projection would cost $N^2$
faces, so each normal occurs an even number of times, impossible
for an odd total. Free resolvents and paired intermediate square
projections preserve this test. The vacuum obeys it without
exterior faces. The analytic change to the normalized graph
has no linear term by the same three-face test, including the
zero character as in Section 6 of the momentum audit.

For distinct squares link parity forces one insertion of each
square. Indeed a nonempty closed set of at most four distinct
squares is impossible since each of the four edges of one needs
a different partner. One order passes through the vacuum
(the doubled traces have no other common component).
For disjoint supports the other order has multiplier $b_0^2$
and $H(1)+H(b_0^2)=0$. On a shared link the product of the
two full traces has unit squared norm. Its conditional mean
on that Haar link is the dot product of two independent unit
quaternions and has squared norm $1/4$. The traceless quadratic
therefore has weight $3/4$. The other six links give $k^6$,
with a further $j$ on the traceless component. Including the
two half-trace factors gives
$$
 A_2=\frac14\{H(1)+H(b_0 v)/4+3H(b_0 vj)/4\}
 =\frac{d_0(v)+3d_0(vj)-4d_0(v^2)}{16}.
$$
Here $t/5\le k\le t/4$ and $v<1/9$ give
$A_2\ge v(1-3v)/(16(1-v^2))\ge t^2/600$.

For normal $i$ the four parallel neighbors give
$2\sum_{l\ne i}\cos p_l$ and the four neighbors of normal $j'\ne i$
give $4c_i c_{j'}$ from the signed half offsets. This is
$J=4(cc^t+2\,\mathrm{diag}(X,Y,Z)-TI)$. The two Fourier
normalizations $N^{-3/2}$ cancel the translation count.
Consequently the graph $G$ of the centered rates divided by
$b_0$ has quadratic term $gI+A_2 J$ with $g$ independent of
momentum. This includes zero momentum. The common terms cancel
in the bracket after the actual Perron normalization.

## 7. A rate estimate before taking logs

Let $\delta=28/251$, $\epsilon=2^{17}s\le2^{-45}$.
On the complex disk of radius $2^{-17}$ the full graph obeys
$\|G-I\|_\infty\le\delta$ in maximum absolute row sum. Indeed
the contour inputs $d_*=1/45$ and $\eta=32/283$ give
$4d_*(1+\eta)/(1-\eta)=\delta$. Fourier selection cannot increase
that norm. Thus at physical momenta $G-I=s^2(gI+A_2J)+E$,
$$
 \|E\|_\infty\le\delta\epsilon^4/(1-\epsilon),\qquad
 \|G-I\|_\infty\le\delta\epsilon^2/(1-\epsilon)
$$
by Cauchy. The directed error need not be Hermitian. In a unitary
Schur basis of $G-I$, its eigenvalues are real by physical
similarity. The Hermitian core differs from their diagonal by
minus the diagonal and lower entries of the transformed error,
with the lower entries reflected into the upper triangle.
Its Frobenius distance is at most $\sqrt2\|E\|_F\le
\sqrt6\|E\|_\infty$. The variational principle now compares the
ordered maxima without an internal gap divisor.

For the largest eigenvalue $z$ of $G-I$, $|z|\le\delta$ and
$|\log(1+z)-z|\le z^2/(2(1-\delta))$.
The least centered energy is $E_1=-\log(b_0(1+z))/a$.
With $\alpha=s^2 A_2$ and $D_*=-a[E_1]$, summing four errors gives
$$
 \boxed{|D_*-4\alpha\mathcal B_2|\le
 \frac98\frac{\epsilon^4}{1-\epsilon}.}                          \tag{3}
$$
Indeed $4(\sqrt6\delta+\delta^2/(2(1-\delta)(1-2^{-45})))<9/8$
using $\sqrt6<49/20$. This improves the previous multiplier
$21\cdot28/223$. Uniformity and the prior fixed-coupling limit
transfer (3) to the thermodynamic symbol along physical grids.
With $\beta=s^4/256$ the reference parameter is
$q=2\alpha/(\alpha+\beta(1-5s^2/12+5s^4/48)+8\beta^2)$.
The coefficient multiplying $\beta$ is bounded below by $1/2$.
Hence $q\to2$ forces $s^4/\alpha\to0$, and
$D_* /(4\alpha)\to\mathcal B_2$ uniformly in volume and momentum.
At fixed positive $t$ this is the limit $s\downarrow0$.
The estimate is absolute. On $x=\pi$ the second spatial order
vanishes. The reference reopening and physical fourth order compete
there. Only the two trivial planes force exact cancellation by
the bracket identity. No general sign on the common plane at
positive $s$ follows from this audit.

## 8. Adverse controls and limits

The companion program uses integer rank-one tests, synthetic
exact roots, two independent quadratic recursions, period counts,
seam and symmetric-transfer checks. At $e=2^{-56}$, resolving the
cubic correction to within $e$ after division by $e^3$ requires
control at scale $e^4$. An initial 210-bit enclosure was too wide.
The final 256-bit test retains the same tolerance. A first mesh
also missed the failure of an unweighted pointwise bound.
Adding $u=2^{-10}$ exposes it without changing the target.
The seven Lean statements cover the form, polynomial inequality,
tangent, moment, quadratic residuals and symmetric weight only.
The synthetic tests and formal identities do not establish
the integral or the analytic graph assumptions by themselves.
No microscopic TECT derivation, removal of the regulator or
continuum Yang-Mills mass gap is inferred.
