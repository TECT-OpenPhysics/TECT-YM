# Adding transverse momentum at a common longitudinal momentum

## 1. A result on all momenta and a limitation in coupling

Use the same dynamical SU(2) Wilson transfer as in the
[marginal audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/bffbb9116d0f4414ebab139ddc94344c130d38bf/notes/marginal-audit.md).
Take four Euclidean dimensions, periodic spatial side $N\ge5$,
two-sided stationary time reflected at zero, fixed spacings $\ell,a>0$,
physical momentum $(x,y,z)/\ell$, time $na$ and $\hbar=1$.
We use the gauge-invariant row with all representations, normalized
product Haar measure and no gauge fixing. Write $E$ for the least
centered energy at each physical grid momentum or for its limiting
thermodynamic dispersion. Put
$$
 (X,Y,Z)=(\sin^2(x/2),\sin^2(y/2),\sin^2(z/2)),\qquad
 [f]=f(x,y,z)+f(x,0,0)-f(x,y,0)-f(x,0,z).
$$
Here subscripts $x,xy,xz,xyz$ specify the retained components.

Take $0<s\le2^{-62}$ and $0<t\le13/10$. With the coefficients
below, for **$h\le1/4$**, all these momenta and all permutations,
$$
 D=-a[E]=a\{(E_{xz}-E_x)-(E_{xyz}-E_{xy})\}
 >15wYZ\qquad (YZ>0).                                      \tag{1}
$$
At $YZ=0$ there is exact equality of the two costs. The subrange
includes $0<t\le s/8$. This compares two changes, without assuming
either change is positive. The earlier comparison from zero alone
does not order them. Subtracting two lower bounds would be invalid.

We give a separate test for the rest of the original box. The
reference symbol has the correct weak sign throughout. The existing
aggregate error estimate alone cannot decide the full physical
claim. Section 6 gives an explicit failure of that inference, with
no claim of a Wilson counterexample.

### Imported physical and analytic inputs

We use Sections 1, 2, 4, 6 and 7 of the marginal audit, including
its references for localization, the physical band, weighted Fourier
errors and the double seam. For $M=\exp(s\sum_f P_f/2)$ with $P_f$
the spatial fundamental half trace, $K=MA_tM$ uses the normalized
temporal kernel proportional per link to $\exp(t U\cdot V)$ in
unit quaternions. With the positive Haar-unit Perron vector $\Omega$
and eigenvalue $\Lambda$, the stationary map is
$K(\Omega f)/(\Lambda\Omega)$. Thus centering in the stationary row
of density $\Omega^2$ corresponds to orthogonality to $\Omega$.
Keep the actual $\Lambda$ in every rate. For modified Bessel
functions set $k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$ and
$$
 r=e^{-aE}/k^4,\qquad
 D=\log\frac{r_{xyz}r_x}{r_{xy}r_{xz}},\qquad
 \alpha=\frac{s^2}{16}\left(\frac v{1-v}+\frac{3vj}{1-vj}
                              -\frac{4v^2}{1-v^2}\right).
$$
The factor multiplying the joint rate is $r_x$. Define
$$
 \beta=(s/4)^4,\quad w=\beta^2,\quad
 L=\alpha+\beta(1-5s^2/12+5s^4/48)+8w,\quad
 h=\alpha/L,\quad S=\alpha+w,\quad \epsilon=w/L .
$$
We have $t^2s^2/600\le\alpha\le t^2s^2/48$, $0<h<1$,
$S\le L<10^{-37}$, $\epsilon<10^{-75}$ and $L^2\le3S$.
For $t\le s/8$ we have $\alpha\le\beta/12$ and
$L-\alpha>0.99\beta$, sufficient for (1).

Let $T=X+Y+Z$, $C=3-T$, $X_i=X,Y,Z$, $c_i=\sqrt{1-X_i}$.
Write $u$ for the symmetric top of $H$ and $\lambda$ for the
spectral abscissa of the possibly directed matrix $F$ where
$$
 H=cc^t+h(2\operatorname{diag}(X_i)-TI),\quad
 F=H+G,\quad G=-4\epsilon Tcc^t+W,\qquad r=\rho+4L\lambda.
$$
Here $|\rho-1|<2\cdot10^{-27}$. The three divided rates lie in
$[l,b]=[127/128,129/128]$ above the remaining centered rates
bounded by $73/128$ in these units. No branch is tracked across a
crossing. The absolute Fourier row sum of $4LW$ with fourth weight
$\max(1,\|\delta\|_\infty^4)$ is bounded by $\mu S$,
$\mu=2\cdot10^{-11}$. We keep the doubled center displacements
$2n+e_i-e_j$, splitting shortest ties. Reciprocal shifts conjugate
by signs, and the two $N^{-3/2}$ factors cancel the origin sum.
Active links are positive and missing cosines remove both directions.
Symmetric upper and lower entry envelopes bound the top by comparison
after a common scalar shift. These facts include odd periods.

## 2. Loss from a common base

Set $q=2h$ and $f=u+hT$, so $[f]=[u]$. Write
$$
 A=f_x,\quad b_0=A-qX,\quad B=qX(1-X),\quad
 d_y=A-f_{xy},\quad d_z=A-f_{xz}.
$$
We have $2\le A\le3$ by compression and the secular test at three.
All the shifted tops are at least $q$. Indeed if every $X_i<1$,
the secular sum $\sum_i(1-X_i)/(z-qX_i)$ at $z=q$ is $3/q>1$.
A missing cosine instead gives the isolated eigenvalue $q$.

First work with $X,Y,Z<1$. Multiplying the secular equation by
the trial parameter $z=A-d$ and using $A=3-X+B/b_0$ gives
$$
 \phi(d)=d+\frac{Bd}{b_0(b_0-d)},\qquad
 g_v(d)=v\frac{A-q-d}{A-qv-d},\qquad
 z\left(\sum_i\frac{1-X_i}{z-qX_i}-1\right)
 =\phi(d)-g_Y(d)-g_Z(d).                                    \tag{2}
$$
For a single increment $\phi(d_y)=g_Y(d_y)$, and similarly for
$Z$. Since the roots exceed $q$, $0\le d_y\le Y$ and
$0\le d_z\le Z$. On the common domain $\phi$ is increasing and
convex with $\phi(0)=0$ and $g_v$ is nonincreasing.

Try $d=d_y+d_z$. If $A-d\le q$ the joint top is already large
enough. Otherwise $\phi(d)\ge\phi(d_y)+\phi(d_z)$ by integrating
its increasing derivative. The right side of (2) is nonnegative,
so the trial parameter is below or at the joint top. Continuity
of symmetric tops gives **$[u]\ge0$ on the entire closed cube
for every $0<h<1$**. This comparison retains the common pole
rather than counting it twice.

## 3. A quantitative reserve when $h\le1/4$

Write $R=2-Y-Z$, $J_0=R+X(1-X)$. For $q\le1/2$ the two plane
tops are at least one. Hence $g_Y(d_y)\ge Y/2$ and
$\phi(d_y)\le(7/6)d_y$ by $B\le1/8$, $b_0\ge3/2$ and
$b_0-d_y\ge1/2$. Thus $d_y\ge0.4Y$, $d_z\ge0.4Z$.
Take $\eta=hYZJ_0/100$ and try $d=d_y+d_z-\eta$.
Then $d_y-\eta\ge0.39Y$ and $d_z-\eta\ge0.39Z$.
If $A-d\le q$ we are done. Otherwise
$$
 \phi'(d_y)\le1.5,\quad \phi''(v)\ge2B/27\ (0\le v\le d),
 \qquad -g_Y'(v)\ge qY(1-Y)/9\ (d_y\le v\le d).
$$
Integrate the curvature over the rectangle of sides $d_y-\eta,d_z$,
then charge the reduction of $d_y$ by $\eta$. In (2) this gives
a residual at least
$$
 -1.5\eta+\frac{2B}{27}(0.39Y)(0.4Z)
                 +\frac{0.39q}{9}YZ R\ \ge0 .
$$
The same continuity argument yields
$$
 [u]\ge hYZJ_0/100.                                           \tag{3}
$$

## 4. Paying for the logarithm and small increments

Use the pointwise expansion of the marginal audit,
$$
 \log r=\log\rho+4Lu/\rho-16wTC/\rho-8wC^2/\rho^2+\mathcal R,
 \qquad |\mathcal R|\le6.1\cdot10^{-11}S .
$$
Since $[T^2]=2YZ$, the explicit correction is
$16(1-(1/\rho-1)^2)wYZ$. In particular, throughout the **original**
coupling box we have the computable sufficient test
$$
 D\ge 4L[u]/\rho+15.9wYZ-2.5\cdot10^{-10}S.                  \tag{4}
$$
At $x=0$ the preceding marginal audit already handles the full box.

Now assume $h\le1/4$. If $\min(Y,Z)\le0.001$, throughout the
angular rectangle from $(0,0)$ to $(y,z)$ at fixed $x$,
$C-q\max_i X_i\ge0.499$. A pointwise subtraction could lose
the sign here. We detail the smaller-radius variant of the
weighted Taylor estimate of Section 4 of the marginal audit.

Keep factorial Taylor coefficients through degree two separately
in the two moving angles and sum operator norms with weights
$0.04^{i+j}$. For $H(h')+z'K_1+v'W$, with $K_1=-4Tcc^t$,
$0\le h'\le h$, $0\le z'\le\epsilon$, $0\le v'\le1$, use a
circle of radius $0.245$ around the center top of $H(h')$.
The reference separation follows by testing $c$ and restricting
to its perpendicular. The nonconstant reference terms cost
$3p+p^2/4$, $p=0.04+0.04^2/2$, by the pure and mixed cosine
bounds. The full extra perturbation costs below $0.001$ as the
norms of $K_1$, $2\operatorname{diag}(X_i)-TI$, $4LW$ are at most
$42,4,2.1\mu S$. Thus the resolvent costs below ten and the
projection below $2.5$. This argument uses a local contour at
each center and derivatives of order at most four.

The trace integral in $v'$ costs $3(2.5)(2.1)\mu S$ in rate
units. The mixed change in $h',z'$ costs at most
$4(3)(0.245)10^2(4)(42)wh$ by differentiating the projection.
At $h'=v'=0$ the top is $(1-4z'T)C$. Since $wh=\epsilon\alpha$
the mixed cost is below $10^{-68}S$. The projection bound is
unchanged, so the same norm estimates $\|r-\rho\|\le130L$,
$\|r-\rho-4LC\|<400S$ and $|L^2-w|\le2L\alpha+3s^2w$
bound the remaining quadratic and higher log errors by
$10^{-28}S$. Extracting the $(2,2)$ coefficient thus costs
less than $0.00013 S$. Integrate twice in each angle using
separate evenness and $y^2z^2\le\pi^4 YZ$. It follows that
$|[\mathcal R]|<0.013 SYZ$ for $YZ>0$. Since $J_0\ge0.999$,
(3) proves (1).

Otherwise use (4). If $YZJ_0\ge7\cdot10^{-9}$, the reserve
$0.039\alpha YZJ_0$ pays the $\alpha$ error and $0.9 wYZ$
pays the $w$ error. In the remaining case $YZ>10^{-6}$ first
gives $R<0.007$, then $YZ>0.993$, $R<8\cdot10^{-9}$ and
either $X<10^{-8}$ or $1-X<10^{-8}$. If $\alpha\le10^8 w$
the entire absolute error is below $0.026w$. We can therefore
assume $\epsilon<10^{-8}h$, $L/h<3\cdot10^{-8}$ below.

## 5. Both end regions of the common momentum

Write $d_*=10^{-5}$. As in Section 6 of the marginal audit,
the diagonal and factored link errors cost at most $d_* h$,
and diagonal changes from endpoints and link changes from zero
cost at most $d_*h$ per unit squared-sine change. In particular
$|\lambda-u|\le3d_*h$.

For $1-X<10^{-8}$ we have $C<2\cdot10^{-8}$.
The joint top is at least $C-h(1+C)-3d_*h$ by testing $c$
or the endpoint diagonal. The common axial top is at least
$2-h+(1+h)(1-X)-3d_*h$. Each plane top is bounded above by
$1-2h+(1+5h)((1-X)+(1-Y))+3d_*h$ or the version with $Z$:
the plane shifted root is at least one and its secular denominators
are at least $1/2$. Consequently $[\lambda]\ge2h-10hC-12d_*h$.
The log costs at most $4000L^2$ beyond $4L[\lambda]/\rho$,
giving (1) with room to spare.

For $X<10^{-8}$ let $p'=1-Y$, $q'=1-Z$. Use Section 7 of the
marginal audit with $o=r(0)$, axial seam active pair rate $A_0$
and **fixed** singleton rate $c_0$ at $(0,\pi,\pi)$, even if
that diagonal loses. Its hypotheses hold since $h\le1/4$,
$R<2\cdot10^{-8}$, $X<3\cdot10^{-8}$ and $\alpha>10^8w$.
For odd grids proximity forces $N>7000$ and the cited transport
acts on the fixed entries before ordering. No missing angle
is assigned a physical state. With $m=1+2.2h+2.2h^2$,
$n=m+h/2$, $j_*=1-h/100$ these imported estimates read
$$
 oc_0-A_0^2>15.9w,\quad 0<o-A_0<30L,\qquad
 r_{xy}\le A_0+4L(mp'-j_* X),\quad
 r_{xz}\le A_0+4L(mq'-j_* X),
$$
$$
 r_{xyz}\ge c_0+4L(nR-iX),\qquad i=1-h+d_*h.
$$
In addition $r_x\ge o-4L k_* X$, $k_*=1+h/3+10d_*h$.
Indeed test a symmetric lower envelope on $c/\sqrt{3-X}$.
The reference quotient is
$3-X-hX+2hX(1-X)/(3-X)$. Each error entry changes from
zero by at most $d_*hX$. The origin error has constant diagonal
and constant off-diagonal by permutation symmetry. The change
of its quotient is at most $3d_*hX$ since
$3-(2+\sqrt{1-X})^2/(3-X)=2(1-\sqrt{1-X})^2/(3-X)$.
Together with $4hX^2/(3(3-X))$ these costs fit the stated slack.

All lower and upper factors are positive. Multiplying now gives
$$
 r_x r_{xyz}-r_{xy}r_{xz}\ge oc_0-A_0^2+
 4L\{(on-A_0m)R+(2A_0j_*-oi-c_0 k_*)X\}
 -16L^2(k_*nXR+m^2p'q'+j_*^2 X^2).
$$
The first coefficient is at least $oh/2$. Since $|o-c_0|<30L$
by the entry bounds and $2j_*-i-k_*>0.646h$, the second exceeds
$0.63h$. The three quadratic losses together cost below
$16L^2(15R+X)$ as $m,n<3$, $k_*<2$. Thus the product exceeds
$15.9w$. The log difference exceeds $15.9w/b^2>15wYZ$.
This proves (1) without dividing by a small separation.

## 6. Why the original full coupling box remains open

At $X=Y=Z=1$ the reference shifted tops are $q,2,\max(1,q)$
for the triple, axis and either plane. Hence $[u]=2\min(h,1-h)$.
For fixed positive $t$ and $s$ tending to zero, $4L[u]$ is then
$8(L-\alpha)$ of spatial order four while the inherited aggregate
budget in (4) allows an error of spatial order two. A fourth-order
calculation must also retain the logarithmic quadratic correction.
For example if $q>1$, the three reference values of $u$ are
$-h,2-h,0$ and their square contrast is $h^2+(2-h)^2$.

To isolate what fails, use the same $s=2^{-62},t=1$, replace
$\rho$ by one, and retain the explicit $-4\epsilon Tcc^t$.
Compare zero remainder with adding the scalar rate matrix
$$
 4LW=-20\beta(XY+YZ+ZX) I .
$$
This synthetic choice respects reflection, permutations, reciprocal
shifts, missing links and the aggregate fourth weight: each product
has Fourier absolute sum one at displacements of size at most one,
and $60\beta<\mu S$. Both symbols stay in the rate window by
$L<10^{-37}$. At these four corners only the axial active pair
receives the explicit correction $-32w$, and it wins since
$2(1-h)>8\epsilon$. With scalar coefficient $m'=0$ or $20$ the
three rates are exactly
$$
 r_{xyz}=1-4\alpha-3m'\beta,\quad
 r_x=1+8L-4\alpha-32w,\quad r_{xy}=r_{xz}=1-m'\beta .
$$
The contrast of rates is $8(L-\alpha)-32w-m'\beta$.
The extra product term is
$-(4\alpha+3m'\beta)(8L-4\alpha-32w)-(m'\beta)^2$.
It is negative with magnitude below $3\beta$ by
$\alpha\le s^2/48$ and $0.99\beta<L-\alpha<1.01\beta$.
Thus the signs are opposite. These are tests of the information
in the aggregate bound alone. The constructed remainders are
not asserted to arise from Wilson integration. In particular
this argument supplies no physical reversal.

Resolving the remaining range needs finer input, starting with
the actual spatial fourth-order entries at positive temporal
coupling and the competing axial and plane blocks. A decision
there alone would still need uniform transport away from the seam.
The finite rational checks and six Lean identities are auxiliary.
They do not certify the analytic inputs or supply independent
external review. The earlier fixed-spacing gap, effective mass,
spectral separation and centered contraction are unchanged.
We infer no microscopic TECT dynamics, particle binding or
continuum Yang-Mills construction or mass gap.
