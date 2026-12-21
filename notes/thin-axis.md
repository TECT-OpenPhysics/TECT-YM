# Strict two-axis energy saving on the entire Wilson momentum plane

## 1. Sign and scope

Take the four-dimensional Euclidean SU(2) Wilson model with dynamical
links on periodic spatial cubes of side $N\ge5$, or its thermodynamic
physical symbol. Use the full gauge invariant row with product
probability Haar measure, no spin cutoff or gauge fixing, two-sided
stationary time with reflection at zero, and fixed positive spacings
$a,\ell$. Keep the couplings $0<s\le2^{-62}$ and $0<t\le13/10$
fixed. At finite volume use physical grid angles only. Let $x,y$ be
principal angles on any two different coordinate axes, third component
zero, and $E(x,y)$ the least energy on the vacuum complement at
physical momentum $(x,y,0)/\ell$. Define
$$
 X=\sin^2(x/2),\quad Y=\sin^2(y/2),\quad T=X+Y,\quad R=2-T,
 \qquad w=(s/4)^8,
$$
$$
 \mathcal D=a\{E(x,0)+E(0,y)-E(0,0)-E(x,y)\}.
$$
With the positive shared-link coefficient $\alpha$ below, we obtain
$$
 \boxed{\mathcal D>XY\{15w+\alpha R/5\}\quad (XY>0).}          \tag{1}
$$
If $XY=0$ the definition gives equality to zero. Thus the two
coordinate circles are the whole zero set. In particular after
dividing by $XY$ the lower bound is uniform in volume and remains
positive up to an axis at fixed couplings. This does not assert the
existence of a derivative at a band crossing.

The new step is a comparison in a thin strip against the **actual**
axial top, without a uniform gap between the first and second roots.
After exchanging axes suppose $X\le Y$. Define $h,L$ in Section 2.
On the part
$$
 0<X\le10^{-5},\qquad Y\ge2/3,\qquad h\ge1/2                 \tag{2}
$$
we prove the additional estimate $\mathcal D>0.29LX$.
The other cases follow from earlier bounds, including stronger
estimates at the double seam. The result describes a single
excitation at four momenta and keeps the original time $na$.

## 2. Physical rates and prior inputs

Let $M=\exp(s\sum_f P_f/2)$ with $P_f$ a spatial plaquette half
trace. The transfer is $K=M A_t M$ with the product of normalized
temporal kernels proportional to $\exp(t X_e\cdot Y_e)$ on unit
quaternions. If $\Omega$ is its Haar-unit Perron vector, the map
$f\mapsto\Omega f$ takes the stationary transition with density
$\Omega^2$ to $K/\lambda_0(K)$ and its centered part to
$\Omega^\perp$. Retain that denominator at every volume. Write
$k=I_2(t)/I_1(t)$, $v=k^2$ and $j=I_3(t)/I_1(t)$, where $I_i$ are
modified Bessel functions. Set
$$
 \alpha={s^2\over16}\left({v\over1-v}+{3vj\over1-vj}
                         -{4v^2\over1-v^2}\right),\quad
 L=\alpha+(s/4)^4(1-5s^2/12+5s^4/48)+8w,
 \quad h=\alpha/L,\quad \epsilon=w/L,\quad S=\alpha+w .
$$
Use the [two-axis audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/c0feae0d4f586b15165b305bd9cd689c62e46a57/notes/two-axis-audit.md),
the [weighted row estimate](https://github.com/TECT-OpenPhysics/TECT-YM/blob/c0feae0d4f586b15165b305bd9cd689c62e46a57/notes/mixed-audit.md)
and the [near-seam audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/c0feae0d4f586b15165b305bd9cd689c62e46a57/notes/near-audit.md).
We use their physical graph identification, coefficient localization
and the following estimates. We have
$t^2s^2/600\le\alpha\le t^2s^2/48$, $0<h<1$, $S\le L<10^{-37}$
and $\epsilon<10^{-75}$. Put $c=\sqrt{1-X}$, $u=\sqrt{1-Y}$,
$U=(c,u,1)^t$ and $Z=\operatorname{diag}(X,Y,0)$. In the face
center coordinates the three-component graph is
$$
 B=\rho I+4LF,\qquad F=H+G,\qquad H=UU^t+h(2Z-TI),
 \qquad G=-4\epsilon T UU^t+W.                               \tag{3}
$$
Here $\rho$ is common to the four momenta. For each row of $W$
the sum over all columns and displacements $\Delta$ of absolute
Fourier coefficients weighted by $\max(1,\|\Delta\|_\infty^4)$
is at most $\mu S/(4L)$, $\mu=2\cdot10^{-11}$. Transposed entries
need not be equal. All three roots of $B$ at physical angles are
real in $[l,b]=[127/128,129/128]$ and represent the three upper
centered rates divided by $k^4$. The other rates are at most
$73k^4/128$. Denote the largest divided rates at zero, the small
axis, the large axis and their joint point by $o,r_x,r_y,r$.
Then
$$
 E(x,y)=-\log(k^4r)/a,\qquad D=or-r_xr_y,\qquad
 \mathcal D=\log{or\over r_xr_y}\ge D/b^2\quad(D>0).
$$
The inequality integrates the reciprocal between the two products.
The physical product difference is $k^8 D$.

Here are the imported bounds used to finish the plane:
$$
 \begin{aligned}
 \mathcal D &> XY(0.235\alpha R+15.9w)-2\cdot10^{-10}S,\\
 \mathcal D &> XY(0.235\alpha R+15.9w-0.00014S)
       &&(XY>0,\ 3-T-2hY\ge0.98),\\
 \mathcal D &> 15w+0.22\alpha R &&(R\le10^{-4}).
 \end{aligned}                                                \tag{4}
$$
The first two use the ordering $X\le Y$ for the second condition.
An absolute rate error independent of $X$ would mask the gain in
(2) as $X$ approaches zero.

## 3. Preserve the axial value exactly

In this section $0\le X\le10^{-5}$ and $0\le Y\le1$.
Use $d=10^{-8}$. For a diagonal put $m_{ii}=1$. For an off-diagonal
put $m_{ij}=u$ if the second coordinate occurs among $i,j$, and
$m_{ij}=1$ otherwise. The following bounds are simultaneous:
$$
 |G_{ij}(x,y)|\le d m_{ij},\qquad
 |G_{ij}(x,y)-G_{ij}(0,y)|\le dX m_{ij}.                      \tag{5}
$$
Indeed the reflected shortest lifts of $n+(e_i-e_j)/2$ give
products of cosines. Equal shortest choices are averaged separately
in every tied coordinate, including odd-period half ties. Each lift
has the same grid character. A reciprocal shift conjugates by the
diagonal center signs. For a half frequency in the second coordinate
the cosine carries a bound $2|\Delta_2|u$ by the odd multiple
identity, valid also at $u=0$. For the first coordinate
$|1-\cos(\Delta_1 x)|\le\pi^2\Delta_1^2 X/2$ since
$x^2\le\pi^2 X$. The combined cost is at most ten times the weight,
including the cases with an integer second frequency. The explicit
term in (3) costs at most $8\epsilon m_{ij}$ in value and
$12\epsilon X m_{ij}$ in change since $1-c\le X$ and $1-c^2=X$.
Now $10\mu/4+12\epsilon<d$. There is no inverse grid step.

Use a real symmetric matrix $J$ with the same diagonal as $F$ and
$J_{ij}=\sqrt{F_{ij}F_{ji}}$ off the diagonal. The entries in the
radicand are nonnegative by (5) and $c\ge0.999$. The spectral
abscissa of $F$ is at least $\lambda_{\max}(J)$. To see this,
in $\det(zI-F)$ the diagonal and two-cycle terms are identical to
those for $J$. The two oriented three-cycle products $P,Q$ enter
with a minus sign. For $J$ their sum is $2\sqrt{PQ}$, so
$$
 \det(zI-F)=\det(zI-J)-(\sqrt P-\sqrt Q)^2 .
$$
At the largest root of $J$ the left side is nonpositive and it
eventually becomes positive. At $x=0$ exchange of the first and
third labels fixes the momentum and commutes with $F$. The two
cycle products then coincide even when links vanish. Thus $J(0,y)$
and $F(0,y)$ have identical characteristic polynomials. This exact
equality removes any fixed cost for estimating the large-axis rate.

Write $J_0=J(0,y)$. In operator norm,
$$
 \|J-J_0-XV\|_2\le0.001X,\qquad
 V=\begin{pmatrix}
 h-1&-u/2&-1/2\\
 -u/2&-h&0\\
 -1/2&0&-h
 \end{pmatrix}.                                               \tag{6}
$$
For a pair with $m_{ij}=0$ both directed entries vanish identically.
Otherwise factor out $m_{ij}$ before taking their geometric mean.
The two remaining entries are both within $d$ of a common factor
$c$ or $1$. Along the straight segment joining the two endpoint
pairs the common factor stays in $[1-10^{-5},1]$. Each partial
derivative of $\sqrt{AB}$ differs from $1/2$ by at most $2d$ by
bounding the ratios $A/B,B/A$. By (5) each normalized change is the
common change plus an error at most $dX$. Hence the geometric mean
changes by the common change within $10dX$. This bound also holds
after restoring $m_{ij}$. Finally
$|c-1+X/2|=X^2/(2(1+c)^2)\le10^{-5}X$. The maximum absolute row
sum of the symmetric remainder is at most $3(10^{-5}+10d)X$.
The interpolation in this estimate is between two pairs of numbers.
It introduces no off-grid state.

## 4. Compare losses without tracking the winning root

Work now in (2). Write $\lambda_0,\lambda_x,\lambda_y,\lambda$
for the spectral abscissae of $F$ at the four momenta in the same
order as $o,r_x,r_y,r$ (the subscript zero here denotes momentum).
These are related by the same positive affine map (3).
Set $\gamma=1+h/3$.

**Loss on the small axis.** At the origin permutation symmetry
gives a common diagonal and a common off-diagonal $g$ with
$|g-1|\le d$ and common row sum $\lambda_0$. Use the positive vector
$z=(1+qX,1,1)^t$, where $q=2h/3-1/2$ and $|q|\le1/6$. At $y=0$,
(5) and the square-root estimate on $c$ give
$$
 F(x,0)=F(0,0)+XV|_{u=1}+E_1,\qquad
 \|E_1\|_\infty\le3(10^{-5}+d)X .
$$
The coefficients of $X$ in $(F(x,0)-\lambda_0 I)z$ before $E_1$
are $h-2-2gq$ and $-h-1/2+gq$ twice. For $g=1$ both equal
$-\gamma$. In $(F(x,0)-(\lambda_0-\gamma X)I)z$ the changes due
to $g-1$ cost at most $2d|q|X$, the quadratic terms cost at most
$(2+\gamma)|q|X^2$, and $E_1$ costs at most
$3(10^{-5}+d)X(1+|q|X)$. Their sum is less than $0.001X\min_i z_i$.
Shifting by a scalar makes $F$ nonnegative, so conjugation by the
diagonal of $z$ and the row bound give
$$
 \lambda_0-\lambda_x\ge(\gamma-0.001)X .                       \tag{7}
$$

**Loss when the large momentum is present.** The largest eigenvalue
of $J_0$ has a nonnegative eigenvector by shifting and taking absolute
values in the symmetric variational principle. Adding the exchanged
vector and normalizing gives a top vector $(a_1,a_2,a_1)^t$ with
$2a_1^2+a_2^2=1$. This works also at multiplicity and if $u=0$.
By (6) and the exact axial match,
$$
 \lambda_y-\lambda
 \le X\{2a_1^2+ua_1a_2+h a_2^2+0.001\}.
$$
The difference between $\gamma$ and the three terms preceding
$0.001$ is
$$
 t_*a_1^2+(1-t_*)a_2^2-u a_1a_2,\qquad t_*=2h/3 .
$$
This is at least $0.08(2a_1^2+a_2^2)$. Indeed after subtracting
this amount its first diagonal is $t_*-0.16>0$ and its determinant
satisfies
$$
 (t_*-0.16)(1-t_*-0.08)-u^2/4
 \ge413/22500>0.01.
$$
The minimum bound follows from $u^2\le1/3$ and concavity on
$1/3\le t_*\le2/3$, checking both endpoints. In particular
$$
 \lambda_y-\lambda\le(\gamma-0.079)X .                        \tag{8}
$$
No continuity or derivative of the maximizing eigenvector, and
no division by a difference of eigenvalues, has been used.

**Restore the product.** The reference has row sums at most three
since $2Z_{ii}-T\le1-U_i^2$, and diagonals at least $-2$.
By (5) and an off-diagonal nonnegative shift the abscissae lie
between $-2-3d$ and $3+3d$. In particular $|o-r_y|<30L$.
Using (7) and (8) with their true prefactors gives
$$
 \begin{aligned}
 D &=r_y(o-r_x)-o(r_y-r)\\
   &\ge4LX\{0.078o+(r_y-o)(\gamma-0.001)\}\\
   &\ge4LX\{0.078l-30L(4/3)\}>0.29 b^2 LX .
 \end{aligned}
$$
This proves the stated strip estimate. Since $R\le4/3$,
$Y\le1$, $\alpha\le L$ and $w/L<10^{-75}$, it implies (1) there.
The cancellation would be lost by paying a fixed independent
absolute error at the two ends of either comparison.

## 5. Exhaustion of the plane

Order $0<X\le Y\le1$. The case $XY=0$ was settled directly.
We use the identity $R=1-XY+(1-X)(1-Y)$.

* For $R\le10^{-4}$ the last line of (4) implies (1). The sharper
  exact-seam and triple bounds remain available.
* For $R>10^{-4}$ and $XY\ge1/4$ the first line of (4) suffices.
  After factoring out $XY$, the loss in the coefficient of
  $\alpha R$ is at most $2\cdot10^{-10}/(XYR)\le8\cdot10^{-6}$
  and that of $w$ is at most $8\cdot10^{-10}$.
* For $XY<1/4$ we have $R>3/4$. When $3-T-2hY\ge0.98$ the second
  line of (4) suffices since $0.235-0.00014/(3/4)>0.2$ and
  $15.9-0.00014>15$.
* Otherwise $X+(1+2h)Y>2.02$. This forces $Y>1/2$ since $X\le Y$
  and $h\le1$. If $X>10^{-5}$ then $XY>5\cdot10^{-6}$ and
  $R>3/4$. The first line of (4) loses less than $0.000054$
  in the coefficient of $\alpha R$ and at most $0.00004$ in that
  of $w$ after factoring out $XY$. If $X\le10^{-5}$, either
  $h\le1/2$ or $Y\le2/3$ would give $X+(1+2h)Y\le2.00001$.
  Thus exactly the needed strip is covered by (2).

All bounds use actual characters and the same finite-volume Perron
denominator. The argument applies directly to the limiting graph
by the prior coefficient stabilization, summable Fourier bounds
and ordered physical root identification. In particular strictness
at a fixed nonzero pair in the limit follows with the same numerical
slack. A sequence approaching an axis can have saving tending to
zero, consistently with (1). A sequence of couplings approaching
zero need not retain a common positive margin.

## 6. Tests and remaining questions

The rational program checks the covering constants, the two endpoint
determinants, directed-cycle identities, reflected Chebyshev phases,
synthetic asymmetric increments and vectors with zero components.
The deliberately fixed-error test reverses the sign of a synthetic
comparison at a sufficiently small angle. It is not a counterexample
in the Wilson model. Six Lean declarations verify only scalar steps.
The physical graph, analytic row estimates, and previous log and
seam bounds are shared inputs. This proof awaits an independent
mathematical audit and external review.

The result concerns increments from zero in two orthogonal
directions on the coordinate planes. It does not settle increments
at a general base momentum, a three-coordinate inequality,
two-particle binding, microscopic TECT emergence, removal of the
regulator or a continuum Yang-Mills mass gap.
