# A determinant audit of the two limiting Wilson minimizers

## Question and result

This is a second internal calculation of the [sharp comparison](https://github.com/TECT-OpenPhysics/TECT-YM/blob/4138f45c14c5f6d591db51ea9c4066e90107e943/notes/ray-optimum.md).
The target was known. We take the [uniform joint limit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/532fc1b48d08e0313b22d503c9ea6e86ff6469c8/notes/ray-audit.md)
as an analytic input. We share the parametrization by single losses
and a square inequality, but use a new determinant test, different
bounds at the two contacts and a separate rational implementation.
No previous box, derivative or sign certificate is needed.

Take the four-dimensional Euclidean SU(2) Wilson theory with all
representations on the gauge invariant Haar row, periodic spatial
side $N\ge6$, stationary reflected two-sided time and no gauge fixing.
Keep the true transfer divided by its Perron eigenvalue and the
original centered plaquette band. Use $\hbar=1$, time $na_t$ and
physical momentum $(x,y,z_{\rm ang})/\ell$ with $a_t,\ell>0$ fixed.
Let $X,Y,Z$ be squared half-angle sines in this order. For any
function of them put $[f]=f(X,Y,Z)+f(X,0,0)-f(X,Y,0)-f(X,0,Z)$.
For the least band energy $E$ the dimensionless saving is
$R=-a_t[E]/(YZ(\alpha\sqrt{1-X}+\beta))$ for $YZ>0$, with the
same shared-link and cube coefficients as in the joint limit.
Explicitly, $\nu=(I_2(t)/I_1(t))^2$, $j=I_3(t)/I_1(t)$,
$d(v)=v/(1-v)$, $\alpha=s^2(d(\nu)+3d(\nu j)-4d(\nu^2))/16$
and $\beta=s^4/256$.

Take $0<s\le2^{-62}$, $0<t\le13/10$, $s,t\downarrow0$ and
$s/t\to r\in(0,1)$. Uniformly over physical momenta and volumes,
including the thermodynamic symbol, the input gives $R=H+o(1)$,
where
$$
 q=2/(1+r^2),\quad W=1-q/2+(q/2)\sqrt{1-X},\qquad
 H=4[f]/(WYZ),\quad
 f=\lambda_{\max}(cc^\top+q\,\mathrm{diag}(X,Y,Z)),
 \quad c_i=\sqrt{1-X_i},\quad (X_1,X_2,X_3)=(X,Y,Z).
$$
The extension of $H$ to the axes is continuous for fixed $q$.
Signs of the half cosines only conjugate the matrix.

For $1<q<2$ let $m=\min(q-1,2q(3-q)/27)$. We obtain the
additional, nonoptimal stability estimate
$$
 \boxed{ H\ \ge\ 4m(1+X/48). }                              \tag{1}
$$
In particular, a nonzero common angle has a quantitative excess.
The only possible global minimizers on the extended cube are
$(0,0,0)$ and $(0,1,1)$ in sine squares. The first wins below
$r_c=\sqrt{(\sqrt{73}-2)/9}$, the second above, and both at equality.
The proof of strictness on $X=0$ is essential for this conclusion.

## 1. Which root is physical?

Set $x_i=1-X_i$. With spectral parameter $q+v$, the characteristic
polynomial is
$$
 P(v)=v^3+(q-1)e_1v^2+q(q-2)e_2v+q^2(q-3)e_3,
$$
where $e_j$ are elementary symmetric polynomials in the $x_i$.
Expansion of the determinant gives
$P(v)/\prod_i(v+qx_i)=1-\sum_i x_i/(v+qx_i)$ for $v>0$.
With at least two active $x_i$ the right side increases from
a negative number to 1. The unique positive root gives the top.
With fewer than two, the top equals $q$. For example at
$(X,Y,Z)=(0,1,1)$, following the remaining active diagonal 1
would give $H=0$ instead of $1/2$ at $q=9/8$.

Write $t_0=f(X,0,0)=2+k$, $z=t_0-q$, $D=t_0-qk$, $\delta=1-k$.
The base equation gives $0\le k\le1$,
$1-X=kz/D$ and $X=t_0\delta/D\le3\delta$.
Define
$$
 p=D/t_0,\quad g=qk\delta/(t_0z),\quad
 w=1/2+q/(4D)-(2-q)k/(4z),\quad M=m(w+\delta/16).
$$
The inequality $2\sqrt{k/(zD)}\le k/z+1/D$ gives $W/z\le w$.
Also
$$
 1-z(w+\delta/16)=\delta(q/4-z/16)+q(1-z/D)/4\ge0
$$
since $D-z=q\delta$ and $z\le2$. Thus $zM\le m$ and
$zM\ge mW(1+X/48)$ because $z\ge W$ is sufficient here and
follows from $w\le1$. The latter bound uses $D\ge1$, $q\le2$.

## 2. Global control of the last single loss

Use $a,b,d_*$ for the losses from $t_0$, divided by $z$, on
turning on $Y$, $Z$, or both. A single loss increases with the
increment since $x_i/(v+qx_i)$ increases in $x_i$ at $v>0$.
Extend by continuity.
Its endpoint at unit increment will be denoted by $l$.
The two remaining coordinates there have squared cosines $1-X,1$.
The excess $v_*=z(1-l)$ is the nonnegative root of
$$
 B(v)=v^2+(q-1)(1+kz/D)v-q(2-q)kz/D.
$$
This also works at $k=0$. We claim $2l-1\ge M$.
For $q\le3/2$ test at $v=(z-q+1)/2\ge0$. Direct expansion gives
$$
 4D B(v)=\delta((3/2-q)(k^2+3k+4)+k\delta/2)\ge0 .
$$
Thus $z(2l-1)=z-2v_*\ge q-1\ge zM$. For $q\ge3/2$, set $j_0=q-3/2$. Then
$$
 4D B(z/3)=\frac{4z}9(4kj_0^2+2(k+1)(k+2)j_0+(4-k)\delta)\ge0.
$$
Here $2l-1\ge1/3>M$ since $M\le17/96$.

This settles $Y=Z=1$, where $d_*=1$. If $X=1$ and, say,
$Z=1$, then $b=d_*=1$.
**[Correction, 1 January 2027](normalization.md).** The earlier version
reversed the inequality. The single-loss formula at $k=0$ gives
$Y/2\le a\le Y$, also by continuity at $Y=1$. Here $M\le17/96<1/2$.
Thus $a+b-d_*\ge MYZ$, strictly for $Y>0$ in this last case.
These cover all joint tops equal to $q$ with positive increments.

## 3. Test away from the physical root

Now at least two cosines are active and $a,b,d_*<1$. Define
$$
 V_a=1-pa,\quad u_a=\frac{V_a}{V_a+g},\quad
 J_a=qa+(1-a)u_a,\quad R_a=(t_0-za)/J_a,\quad L_a=1-za/u_a .
$$
Use the same definitions at $b$. For $v=z(1-s')>0$ set
$$
 F(s')=-\frac{(q+v)P(v)}{z\prod_i(v+qx_i)}
 =s'\left(1+\frac g{1-ps'}\right)
 -\frac{Y(1-s')}{v+q(1-Y)}-\frac{Z(1-s')}{v+q(1-Z)}.
$$
The second form follows by subtracting the base equation at $v=z$
after multiplying the determinant ratio by $q+v$. Every fraction
being subtracted is nonincreasing. Thus $F'\ge1$.
Solving the single equation $F(a)=0$ with $Z=0$ gives
$$
 Y=aR_a,\quad 1-Y=(1-a)u_a L_a/J_a .
$$
In particular $L_a\ge0$. At $k=0$ the single formula gives
$1\le R_a=(2-(2-q)a)/(1+(q-1)a)\le2$ as used above.

By exchange take $a\le b$. Put
$$
 N=MR_aR_b,\quad P_a=1-aN,\quad P_b=1-bN,\quad
 h=a+b-abN,\quad U=1-ph.
$$
The tests below certify both $P$ factors positive, giving
$h=a+bP_a=b+aP_b$. If $h\ge1$ then $d_*<h$. For $h<1$ define
$$
 D_a=z(1-h)J_a/L_a+q(1-a)u_a,\quad
 B_0=p(P_a/V_a+P_b/V_b)-N,
$$
$$
 S=\frac{F(h)}{qab}
 =\frac{P_a}{D_a}+\frac{P_b}{D_b}-\frac Nq+\frac{gB_0}{qU}.       \tag{2}
$$
Set $1/D_a=0$ if $L_a=0$. To verify (2), subtract the two single
equations. The change of $s'g/(1-ps')$ after subtracting the
singles contributes $abgB_0/U$. For the $Y$ term the difference
is $qY(1-Y)(h-a)/((t_0-za-qY)(t_0-zh-qY))$.
Use $(1-Y)/(t_0-za-qY)=L_a/(t_0-za)$ and $h-a=bP_a$
to obtain $qabP_a/D_a$. The other term is symmetric.
All divisions by $ab$ are made symbolically before taking axis limits.

There is an alternative bound valid throughout the ordered region.
The map $a\mapsto za/u_a$ has derivative at least $z$. It equals
1 at $l$ for $k>0$ by the single equation. For $k=0$ use
$l=1$ and the one-sided value $z\le1$. Hence
$z(l-a)\le L_a$, also for $b$. By Section 2,
$$
 z(1-h)\le z((l-a)+(l-b))\le L_a+L_b\le2L_a .
$$
Thus $L_a>0$ if $h<1$ and $D_a\le2J_a+q(1-a)u_a$.
This estimate uses no division by the spacing of two eigenvalues.

## 4. Finite differences at the origin

We give details of the local proof to expose cancellation and
all interval directions. In the box $0\le a,b,\delta\le e=1/32$
we may increase $m$ to $2q(3-q)/27$ for the comparison.
This increases the target lower bound and only changes $M,N,h$
and their descendants. The seam estimate is not used in this box.
Define $T_a=R_a/3$, $T_b=R_b/3$ and $W_0=(3-q)(w+\delta/16)$.
Then $N=(2q/3)W_0T_aT_b$ with
$$
 W_0-1=\delta\left(\frac{(2-q)^2/z-q(q-1)/D}{4}
                             +\frac{3-q}{16}\right),
$$
$$
 T_a-1=\frac{(1-a)(1-u_a)-\delta/3-(q-1+z/3)a}{J_a}.
$$
Write $[q_-,q_+]$ for a parameter interval, $z_-=3-e-q_+$,
$z_+=3-q_-$. All bounds below are evaluated with rational endpoints.
Let $g_-,g_+$ bound $g/\delta$ using
$k/z\in[(1-e)/(3-e-q_-),1/(3-q_+)]$, $2+k\in[3-e,3]$.
Use
$$
 \ell_0=g_-/(1+eg_+),\qquad
 H_0=g_+/(1-(1-q_-(1-e)/(3-e))e).
$$
Then $\ell_0\delta\le1-u_a\le H_0\delta$ by
$1-u_a=g/(V_a+g)$. Put
$$
 u=1-eH_0,\ L=1-z_+e/u,\ J=1+(q_+-1)e,\quad
 R=(3-e-z_+e)/(3J),\ T=1/u .
$$
These give $u_a\in[u,1]$, $L_a\in[L,1]$, $J_a\in[u,J]$,
$T_a\in[R,T]$. Denote the upper product with an interval by
$C(c;l,h)=\max(cl,ch)$. Take an upper bound $w_0$ on the
coefficient of $\delta$ in $W_0-1$ by using $q_-,z_-$,
$D_+=2-(q_--1)(1-e)$ and $(3-q_-)/16$.
Then $W_0\in[W_-,W_+]$ with
$W_-=1-eq_+(q_+-1)/(4(3-q_+))$, $W_+=1+e\max(w_0,0)$.
Set
$$
 c_R=C(H_0-1/3;1/J,1/u),\quad x_R=(q_--1+z_-/3)/J,
$$
$$
 c_N=w_0+C(c_R;RW_-,TW_+)+C(c_R;W_-,W_+),\quad
 x_N=x_R RW_- .
$$
Expanding $W_0T_aT_b-1=(W_0-1)+W_0(T_a-1)T_b+W_0(T_b-1)$
gives the upper bound $c_N\delta-x_N(a+b)$.
Also $N\le N_+=2q_+ T^2 W_+/3$, $P_a,P_b\ge P_-=1-eN_+>0$
and $h\le2e$.

For the two denominators use
$$
 D_a-3=-\delta-(z+q)(1-a)(1-u_a)+(z(q-1)-q)a
        +zJ_a a (z/u_a-1)/L_a - zJ_a bP_a/L_a.
$$
This follows by expanding $1-h=1-a-bP_a$.
Thus $D_a-3\le d_c\delta+d_xa+d_b b$ with
$$
 d_c=-1-(q_-+z_-)(1-e)\ell_0,\quad d_b=-z_-P_-u,
\quad d_x=-q_-+z_+(q_+-1)+C(z_+/u-1;z_-u,z_+J/L).
$$
Take $D_-=z_-(1-2e)u+q_-(1-e)u$ and $D_+=z_+J/L+q_+$
as denominator bounds here. Put $B_-=2(1-q_+/3)P_--N_+$.
Finally use $P_a/D_a-1/3=-(D_a-3+3aN)/(3D_a)$ and its exchange.
Equation (2) gives $S\ge s_c\delta+s_x(a+b)$ with
$$
 s_c=-2d_c/(3D_+)-2c_N/3+
 \min\{g_-B_-/q_+,g_+B_-/(q_-(1-2e))\},
$$
$$
 s_x=-C(d_x+3N_+;1/D_+,1/D_-)/3-d_b/(3D_+)+2x_N/3 .
$$
The function `tangent` confirms $s_c>1/25$, $s_x>9/50$
on 16 equal intervals covering $[1,2]$. This avoids numerical
differentiation and uses no interval derivatives.

## 5. Independent rational subdivision

The [program](../checks/optimum_audit.py) starts with
$[1,2]\times[0,1]^3$ in $(q,k,a,b)$. The proof uses $1<q<2$
and the single losses below 1. All boxes are closed. Bisect the
coordinate with the greatest width after weighting by $(3,4,5,6)$,
breaking ties by the first index. Intersect the bound tests with
$a\le b$ by tightening the upper bound for $a$ and the lower
bound for $b$. This does not change the parent used for subdivision.
The recursion must terminate by signs or exclusions, never by a
resolution cutoff. At depth 48 an unresolved test would fail.

Here are the implementation rules outside Section 4.

* Enclose $1-p=qk/(2+k)$ and $k/z$ by their increasing endpoints.
  Use bounds 0 or 1 at an undefined corner for $k/z$. Enclose
  $g=q(k/z)\delta/(2+k)$ and $w$ by endpoint arithmetic.
  For $m$ take the lesser of the upper bounds, maximizing the
  parabola at the closest point of the interval to $3/2$.
* For $i=a,b$ bound $V_i$ by $1-p\,i$, then $u_i$ by monotonicity
  in $V_i$ and $g$, with lower bound zero if $V_i$ can vanish.
  For fixed $u_i$, $J_i=qi+(1-i)u_i$ is increasing in $i$.
  Exclude if $u_i<zi$ throughout. A zero lower bound on $J_i$
  otherwise requires subdivision.
* Upper bounds on $R_i=(t_0-zi)/J_i$ give $N_+$ and lower
  bounds on $P_i$. Require those bounds positive. Use the larger
  lower bound on $h$ from $a+bP_a$ and $b+aP_b$. If this is at
  least 1, stop. Otherwise bound $1-h$ above accordingly and use
  $h\le\min(1,a+b)$ on the remaining portion.
* Bound $B_0$ below by using upper $V_i$ and lower $P_i,p$.
  For $1/D_a$ use zero unless $u_a-za$ is bounded below by
  a positive number. In that case bound
  $u_a(z(1-h)J_a/(u_a-za)+q(1-a))$ above. Exchange for the
  other summand. Alternatively keep just $P_a/D_a$ with the
  ordered estimate of Section 3. Subtract an upper bound on $N/q$.
* Test the resulting lower bound for $qUS$ by multiplying
  the lower bound on $B_0$ by $g$ and the lower bound on
  $P_a/D_a+P_b/D_b-N/q$ by $qU$. Use the smaller endpoint
  product in each case. Nonnegative first bracket and strictly
  positive second bracket also suffice since $qU>0$.

The tree has 32,695 leaves of maximum depth 35. Of these,
32,116 pass directly and 147 use the ordered bound. There are
226 exclusions by order, 61 by feasibility, 117 by $h\ge1$
and 28 uses of the local estimate. Summing the dyadic volumes
checks the split bookkeeping. The sign inequalities carry the
proof. In 180 additional rational tests the residual is compared
to the expanded cubic divided by the three spectral factors.
These tests would detect a sign or scale error at those points.
They do not replace the covering argument.

## 6. Recovering equality and taking the infimum

For $YZ>0$, $d_*<1$, the certificate proves $h>d_*$ and
$[f]=z(a+b-d_*)>zMYZ$. If $YZ=0$ and the joint top exceeds
$q$, then $h=d_*<1$ on that axis. By the mean value theorem
and (2), approaching through nonzero increments gives
$$
 \frac{[f]}{zYZ}-M=\frac{q S}{R_a R_b F'(\xi)}
$$
for some $\xi$ between $d_*$ and $h$. The right side has a
strictly positive limit except at $k=1,a=b=0$, since
$F'(d_*)$ is finite and positive. Apply the local estimate
with its own larger target where appropriate. At $X=1$ and
$\{Y,Z\}=\{0,1\}$ use the continuous extension supplied by the
joint limit, or approach along $X=Z=1$. There $b=d_*=1$,
$a/Y\to1/2$, $W=(2-q)/2$ and $H\to4$.

At $X=0$, $z=3-q$ and $g=0$. At the origin $R_a=R_b=3$,
$D_a=D_b=3$, $F'=1$ and $S=0$ with the increased target
$M=2q/27$. Thus $H(0,0,0)=8q(3-q)/27$. At $(0,1,1)$
the four tops $q,3,2,2$ give $4(q-1)$. Section 2 covers all
other missing cosines and (1) excludes all $X>0$ from equality
with $4m$. For the corner minus the origin the sign is that of
$23-12r^2-27r^4=(73-(9r^2+2)^2)/3$. Its unique zero in
$(0,1)$ is between $0.85270834$ and $0.85270835$.

Consequently the limiting infimum is
$$
 4m=\min\left\{\frac{16(1+3r^2)}{27(1+r^2)^2},
                    \frac{4(1-r^2)}{1+r^2}\right\}.
$$
The origin is reached through nonzero increments. The double
seam is present at even periods. On any growing grid use the
nearest allowable angles, e.g. $2\pi/N$ for small increments
and $\pi-\pi/N$ for an odd seam. Uniform convergence and
continuity give the same infimum limit on the continuous torus,
the grid union and each growing sequence. Compactness also forces
and suffices for the distance of an optimal sequence to the
listed set to tend to zero. At the switch sequences may alternate.
In particular if $R\le4m+\eta$ and the uniform comparison error
is at most $\epsilon$, then $X\le12(\eta+\epsilon)/m$.

This gives no claim of exact minimizers on every fixed grid or
at fixed nonzero couplings, no uniform rate as $r$ approaches
an endpoint, no microscopic TECT identification and no continuum
Yang-Mills theorem. The constant in (1) was chosen during this
audit and is not asserted optimal. The [ten Lean lemmas](../checks/PlaquetteOptimumAudit.lean)
check scalar algebra. The full sign proof, the implementation and
the shared Wilson convergence assumptions still require external
mathematical review.
