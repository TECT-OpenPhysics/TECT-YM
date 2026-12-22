# Adding a third momentum to a Wilson excitation

## 1. Marginal cost at fixed spacing

Let $E(p)$ be the lowest centered energy at lattice angles $p=(x,y,z)$,
physical momentum $p/\ell$. Set $r_{12}=r(x,y,0)$, $r_3=r(0,0,z)$,
$X_i=\sin^2(p_i/2)$, $(X_1,X_2,X_3)=(X,Y,Z)$ and
$$
 U_0=X+Y,\qquad P=ZU_0,\qquad Q=ZX(2-Z-X)+ZY(2-Z-Y).
$$
We obtain, for $P>0$,
$$
 D=a\{E(0,0,z)-E(0)-E(p)+E(x,y,0)\}
 \quad\boxed{>10wP},\qquad w=(s/4)^8.                       \tag{1}
$$
For $P=0$ there is exact equality of the costs. All axes can be
permuted. The [previous sum comparison](https://github.com/TECT-OpenPhysics/TECT-YM/blob/5ab34e40ece9c9e95164dd27ffa7915e68306c08/notes/cube-audit.md)
alone does not order two different savings. We compare them directly.
This concerns the lower envelope, allowing a change of maximizing
transfer branch. It implies neither a sign for the increment itself
nor monotonicity in a pre-existing component.

Use dynamical SU(2) Wilson theory in four Euclidean dimensions,
full gauge-invariant product probability Haar row, all spins,
no gauge fixing, periodic spatial side $N\ge5$, two-sided stationary
time reflected at zero and the physical thermodynamic symbol.
Keep $0<s\le2^{-62}$, $0<t\le13/10$, $a,\ell>0$ fixed, with
$\hbar=1$ and time $na$. Use grid characters only at finite volume.

For spatial fundamental half traces let $M=\exp(s\sum_f P_f/2)$.
The product temporal kernel $A_t$ uses the normalized quaternion
density proportional to $\exp(t X_e\cdot Y_e)$ on each link.
Let $K=M A_t M$ and $\Omega$ be its Haar-unit positive Perron vector.
Multiplication by $\Omega$ takes the stationary row with density
$\Omega^2$ unitarily to the Haar row and intertwines its transition
with $K/\lambda_0(K)$. The constant becomes precisely the Perron line.
Equivalently, normalize $MKM^{-1}$ by its output integral on densities
of integral one. The derivative at the normalized $M\Omega$ is the
same divided operator modulo that line, since differentiating the
denominator produces only a vector on the line. Orthogonal
representatives after undoing $M$ recover the centered operator.
No condition number of $M$ enters. With $k=I_2(t)/I_1(t)$, set
$r=e^{-a E}/k^4$, $o=r(0)$, and
$[f]=f(p)+f(0)-f(x,y,0)-f(0,0,z)$. Thus
$$
 D=[\log r]=\log\frac{o r}{r_{12}r_3}.
$$
Only the common scale cancels. We retain the origin rate once.

## 2. Inputs retained and phase checks

Let $v=k^2$, $j=I_3(t)/I_1(t)$ for modified Bessel functions and put
$$
 \alpha={s^2\over16}\left({v\over1-v}+{3vj\over1-vj}
                       -{4v^2\over1-v^2}\right),\quad
 L=\alpha+(s/4)^4(1-5s^2/12+5s^4/48)+8w,\quad
 h=\alpha/L,\quad \epsilon=w/L,\quad S=\alpha+w .
$$
We use the [physical band](https://github.com/TECT-OpenPhysics/TECT-YM/blob/5ab34e40ece9c9e95164dd27ffa7915e68306c08/notes/global-audit.md)
and [weighted Fourier estimates](https://github.com/TECT-OpenPhysics/TECT-YM/blob/5ab34e40ece9c9e95164dd27ffa7915e68306c08/notes/mixed-audit.md).
The three centered graph roots are real, divided by $k^4$ and
in $[l,b]=[127/128,129/128]$. All other centered rates are at most
$73k^4/128$. The largest graph root gives $r$. We import
$t^2s^2/600\le\alpha\le t^2s^2/48$, $|o-1|<10^{-27}$ and the
row estimate below. Consequently $0<h<1$, $\epsilon<10^{-75}$,
$S\le L<10^{-37}$, $L^2\le3S$ and $|L^2-w|\le2L\alpha+3s^2w$
by squaring $L-\alpha$.

Set $T=X+Y+Z$, $C=3-T$, $c_i=\cos(p_i/2)$ and
$A=2\operatorname{diag}(X_i)-TI$. An entry from normal $i$ to
$j$ has doubled displacement $2n+e_i-e_j$. The two character
normalizations $N^{-3/2}$ cancel the origin count. Average both
shortest lifts at a tie separately per coordinate. Their characters
agree on the grid, also for odd $N$. Reflection preserves the half
trace. Thus each entry uses cosine products, with a reciprocal shift
conjugating the symbol by signs. There is no extra multiplicity at
a missing or self-opposite angle.

The four shared parallel steps give $4(1-T+X_i)$ and perpendicular
half-steps give $4c_ic_j$. Cube steps give $U=4cc^t-2I$. For the
double cube the return count is ten per normal, hence
$U^tU-10I=(32-16T)cc^t-6I$. Collecting these terms gives
$$
 B=\rho I+4LF,\qquad F=H_h+G,\quad H_h=cc^t+hA,\quad
 G=\epsilon K_1+W,\quad K_1=-4Tcc^t .
$$
After subtraction of the true equal-face scalar, the absolute
Fourier sum per row of $4LW$ weighted by
$\max(1,\|\delta\|_\infty^4)$ is bounded by $\mu S$,
$\mu=2\cdot10^{-11}$. Evaluating the symmetric row at zero
gives $|\rho-1|<2\cdot10^{-27}$. Write $\lambda$ for the spectral
abscissa of $F$, with $\lambda_0,\lambda_i$ its zero and axial
values. In these coordinates $r=\rho+4L\lambda$.

A half frequency retains $c_i$ at cost $2|\delta_i|$ by the
odd sine multiple bound, including exact vanishing at the seam.
Two such costs use at most four weights. In particular all
off-diagonals of $F$ are nonnegative. A real diagonal shift to
nonnegative matrices permits order comparison by powers and removal
of the shift. Taking opposite entries both equal to their minimum
or both equal to their maximum gives symmetric bounds. It follows
that $\lambda$ differs from the symmetric reference top without
$W$ by at most $3\mu S/(4L)$, using the row norm of the difference
of each symmetric bound. No variational principle is applied to
a nonsymmetric graph. The diagonal lower and row upper bounds for
$H_h$ are $-3,3$ since $A_{ii}\le X_i$. Thus rates at any two
points under consideration differ by less than $30L$.

Below, references to the audit mean the linked sum comparison.
The new argument uses its local estimates before taking contrasts.
Write $d_0=10^{-8}$. The error $G$ costs at most $d_0$ per diagonal
and $d_0 c_ic_j$ per off-diagonal, so the top differs from that of
$H_h$ by at most $3d_0$. When adding $Z\le10^{-6}$, changes in $G$
cost at most $d_0Z$ per entry with all unchanged half-angle factors
retained. Indeed $|1-\cos(\delta_3z)|\le5\delta_3^2 Z$ and retaining
the other factors costs at most twenty fourth weights in total,
including the change estimate. The explicit term costs at most
$16\epsilon Z$ after these factors. The same holds on any small axis.

## 3. Grouped reference roots and the logarithm

Write $u$ for the reference top. For $u+hT$ denote the joint, plane
and last-axis values by $z_*,a_*,b_*$ respectively. In the interior
each exceeds the largest diagonal pole of its shifted problem. Its
secular equation, written for the joint point, is
$$
 1=\sum_i\frac{1-X_i}{z_*-2hX_i},\qquad
 z_*=C+\sum_i\frac{2hX_i(1-X_i)}{z_*-2hX_i}.
$$
All three roots are at most three by the first equation evaluated
at three. Put $d_A=3-a_*$, $d_B=3-b_*$. For the plane, evaluate
the first sum $f$ at $v_*=3-U_0/6\ge8/3$. Then
$$
 v_*(1-f(v_*))=-U_0/6+
 \sum_{i=1,2}X_i\frac{v_*-2h}{v_*-2hX_i}\ge U_0/12.
$$
Thus $d_A\ge U_0/6$. The axial equation gives
$b_*^2-(3-Z+2hZ)b_*+4hZ=0$, so
$d_B=(1-2h+4h/b_*)Z\ge(1-2h/3)Z$.

Subtract the second equations for the two groups. With
$g_1=g_2=a_*,g_3=b_*$ and $t_1=t_2=d_B,t_3=d_A$ this yields
$$
 D_*=[u]=z_*+3-a_*-b_*=\sum_i \beta_i(t_i-D_*),\qquad
 \beta_i=\frac{2hX_i(1-X_i)}{(z_*-2hX_i)(g_i-2hX_i)}
 \ge\beta_i^0=\frac{2hX_i(1-X_i)}9.
$$
In particular $D_*\ge0$. Since $Q\le2P\le\min(4Z,2U_0)$,
each $t_i\ge Q/12$. If $D_*<Q/12$, lower all weights on the
right to $\beta_i^0$. Their sum is at most $1/6$, and
$\sum\beta_i^0 t_i\ge hQ/27$ by expanding $Q$.
In both cases $D_*\ge2hQ/63$. Continuity of symmetric tops
extends this estimate to all poles, without selecting a branch.

Section 4 of the audit gives the pointwise expansion
$$
 \log r=\log\rho+4Lu/\rho-16wTC/\rho-8wC^2/\rho^2+\mathcal R.
$$
The error costs at most $6.1\cdot10^{-11}S$ per point. When
$C-2h\max_i X_i\ge0.98$ the same section bounds the ordinary
Taylor coefficient of order $(2,2)$ in any two angles by
$10^{-7}S$ throughout the box to zero. Use the $x,z$ rectangle
at fixed $y$ and the $y,z$ rectangle at $x=0$. The common edges
cancel. Evenness, two integrations per variable and
$p_i^2\le\pi^2 X_i$ give an error below $10^{-5}SP$.
As $[T^2]=2P$, the explicit contribution is
$16(1-(1/\rho-1)^2)wP$. Hence
$$
 D\ge0.126\alpha Q+15.9wP-
 \begin{cases}
 10^{-5}SP & C-2h\max_i X_i\ge0.98,\\
 2.5\cdot10^{-10}S & \text{always}.
 \end{cases}                                                \tag{2}
$$

## 4. Two different small increments

For $U_0\le10^{-6}$ or $Z\le10^{-6}$, $Q\ge0.999P$.
Use the first line of (2) whenever available. Suppose it is
unavailable. Write $\gamma=1+h/3$ and $\lambda_{12}$ for the
plane top. In comparing two losses of $\lambda$ the corresponding
log losses have factors $4L/r'$ with intermediate rates in $[l,b]$
of spread below $30L$. In particular a lower bound $A_1 V$ on
the first loss and upper bound $A_2 V$ on the second, with
$0\le A_2\le A_1\le2$, give
$D/(4LV)\ge(A_1-A_2)/b-60L/l^2$.

### Small plane momentum

If $U_0\le10^{-6}$ the failed test forces $Z>2/3,h>1/2$.
Section 5 of the audit gives $\lambda_3-\lambda\le
(\gamma-0.089)U_0$ by a symmetric lower comparison exact on the axis.
For the plane use the symmetric upper envelope from Section 2.
At zero all opposite entries agree by permutation symmetry, the
top vector is $e=(1,1,1)^t/\sqrt3$ and the gap exceeds $2.99$.
The change in the envelope is $XV_1+YV_2$ up to norm
$10^{-4}U_0$. Here $V_i$ has diagonal $h-1$ at $i$, $-h$
elsewhere and off-diagonal $-1/2$ only on links touching $i$.
Indeed the square roots cost at most $3U_0^2$ per entry beyond
linear order, and the error changes cost at most $d_0 U_0$.
We have $\|V_i\|\le2$, $e^t V_i e=-\gamma$. For a unit vector
with perpendicular part of norm $v'$ the possible excess above
the linear expectation, excluding the norm error, is at most
$-2(v')^2+4U_0v'\le2U_0^2$ by expansion. Thus
$\lambda_0-\lambda_{12}\ge(\gamma-0.001)U_0$ and
$D>0.34L U_0$.

### Small third momentum and a possibly tied plane

If $Z\le10^{-6}$ the failed test forces $U_0>0.67,h>0.009$,
since $\max X_i\le\max(U_0,Z)$ and $U_0\le2$. Take any winning
irreducible block of the plane matrix $F^0$. It remains a block
of $F$ after the increment, since the support is determined by
the nonzero $c_i$. Let $w_i',v_i'$ be positive left and right top
vectors on that block with inner product one. Set
$\pi_i=w_i'v_i'$, $q_{ij}=w_i' F^0_{ij}v_j'$ for $i\ne j$,
extending by zero. Outflow and inflow at $i$ both equal
$\pi_i(\lambda_{12}-F^0_{ii})$.

For the new block top vector let $s_i'$ denote its entry divided
by $v_i'$. Average the new row ratios against $\pi$, subtract
the old ones and apply $t-1\ge\log t$ to each positive link
ratio times $s_j'/s_i'$. All vector logarithms cancel by balance.
As the joint winner can only do better,
$$
 \lambda-\lambda_{12}\ge\sum_i\pi_i(F_{ii}-F^0_{ii})
             +\sum_{q_{ij}>0}q_{ij}\log(F_{ij}/F^0_{ij}).
$$
This also holds for a singleton. On links touching three the log
ratio is at least $-(1/2+10^{-6})Z$, on the others at least
$-10^{-6}Z$, by Section 2, division by the retained factors and
$\log(1-u)\ge-u/(1-u)$. Put $A'= \lambda_{12}+hU_0$.
The total flow is below four since $A'\le3+3d_0$ and the
shifted diagonals are at least $-d_0$. The links touching three
carry twice its outflow. The diagonal losses per $Z$ are
$h,h,1-h$ within $d_0$, so
$$
 (\lambda_{12}-\lambda)/Z\le h+(A'-2h)\pi_3+10^{-5}.          \tag{3}
$$

If $\pi_3=0$ or $A'\le2h$ this suffices. Otherwise the block
contains the whole active clique. Write $R_i=A'-2hX_i-G_{ii}^0$
with plane values $X_3=0,c_3=1$. On the clique
$R_i v_i'$ lies between $(1\pm d_0)c_i\sum_j c_j v_j'$,
and likewise on the left. Thus $R_i>0$,
$\sum c_i^2/R_i\ge1/(1+d_0)$, and $A'\ge1-d_0$.
Dividing the product bound for the third entries by the lower
bound on the sum of products gives
$$
 \pi_3\le\left(\frac{1+d_0}{1-d_0}\right)^2
 \frac{(A'+d_0)(1+d_0)}{(A'-d_0)^2}
 \le(1+10^{-6})/A'.
$$
Here $A'\le3-U_0/6+3d_0<3-0.11$. Consequently the saving in
(3) from $\gamma$ is at least
$2h(1/A'-1/3)-11\cdot10^{-6}>0.00020$ in this last case,
and at least $1/3-10^{-5}$ in the preceding cases. Section 5
of the audit gives $\lambda_0-\lambda_3\ge(\gamma-20d_0)Z$.
Hence $D>0.0006LZ$. Both small-increment bounds imply (1)
since $\epsilon<10^{-75}$. No derivative through a tie was used.

## 5. Localization and the triple seam

Suppose $U_0,Z>10^{-6}$ and order only $X\le Y$.
If both $U_0,Z\le0.4$, the first line of (2) works with
$Q\ge1.2P$. Else $P>4\cdot10^{-7}$. If $Q\ge10^{-8}$
the second line proves (1). Otherwise $YZ>P/2$ or $YZ=P/2$.
Put $p'=1-Y,q'=1-Z,R=p'+q'$. Then $YZR\le Q$, whence
$R<0.05$, $YZ>0.94$ and in turn $R<2\cdot10^{-8}$.
Also $0.94 X(1-X)\le Q$, so either $X<3\cdot10^{-8}$
or $1-X<3\cdot10^{-8}$. For $\alpha\le10^8w$ the second
line of (2) already works. In the remaining corners
$$
 \epsilon<10^{-8}h,\qquad L/h<3\cdot10^{-8}
$$
by Section 2. Use $d=10^{-5}$. The bounds on $G$ in Section 2
now hold with $dh$ in place of $d_0$. Diagonal changes from a
corner cost at most $dh$ times the sum of changes of $X_i$,
as do pair-block changes from an axial seam when the other
coordinate starts at zero. Indeed an integer frequency at
either endpoint costs at most twice its squared frequency per
unit change and a half frequency at zero costs at most five
times its squared frequency. The explicit term costs at most
$16\epsilon$ per unit for these entries.

For $h\le0.53$ we use the axial estimate of Section 7 of the
audit. At $(0,\pi,0)$ the active pair has row sum $A_F$ within
$2dh$ of $2-h$, and
$$
 \lambda_3\le A_F+m q',\qquad m=1+2.2h+2.2h^2 .
$$
Permutation symmetry identifies the axial seams. For any $h$,
a rate comparison in linear units has log error
$|D-4L[\lambda]/\rho|<4000 L^2$ by $|\lambda|\le3+3dh$
and Taylor's inequality.

First let $1-X<3\cdot10^{-8}$, so $C<5\cdot10^{-8}$.
We have $\lambda\ge C-h(1+C)-3dh$ by $\|A+I\|\le C$,
and $\lambda_0\ge3-3dh$. If $h\le1/4$, $a_*\ge1$ by
the third diagonal and the secular identity gives
$a_*\le1+(2-X-Y)(1+4h)$, since $a_*-2hX_i\ge1/2$.
Therefore
$$
 \lambda_{12}\le1-2h+(1+5h)(2-X-Y)+3dh,\qquad
 [\lambda]\ge2h-6hC-11dh>1.99h .
$$
For $h>1/4$, $\lambda_{12}\le\max(1-2h,0)+0.001$ and
$\lambda_3\le2-h+0.001$ by comparison with their seam matrices.
Indeed the rank-one change is bounded by the sum of the vector
norms times the norm of their difference, at most
$3\sqrt{5\cdot10^{-8}}$, the diagonal change by
$3(5\cdot10^{-8})$ and the envelope error by $3dh$.
This gives $[\lambda]>0.49$.

If $X<3\cdot10^{-8}$ and $h>0.53$, the same norm comparison
at the single-axis seam gives $\lambda_{12},\lambda_3\le
2-h+0.001$. The second diagonal gives $\lambda\ge-X-dh$.
Thus $[\lambda]>0.05$. In all these cases the log error is
less than $0.00012\alpha$, and (1) follows.

## 6. Double seam with a tilted pair

It remains to treat $X<3\cdot10^{-8},h\le0.53$. Write
$$
 C_F=1-2h+G_{11}(0,\pi,\pi),\qquad
 c_0=\rho+4LC_F,\quad A_0=\rho+4LA_F,\qquad n=m+h/2 .
$$
We use two estimates proved in Section 7 of the audit before
its last product comparison:
$$
 o c_0-A_0^2>15.9w,\quad 0<o-A_0<30L,\qquad
 \lambda\ge C_F-(1-h+dh)X+nR.                               \tag{4}
$$
The first uses the fixed singleton even when it loses. In this
range $t\le2s$ by the lower bound for $\alpha$. For odd periods
$1/N\le\sin(\pi/(2N))\le\sqrt R$ forces $N>7000$. As in that
audit, the coefficients through order sixteen of the fixed rows
have span at most seventeen and agree with an even period,
with the tail difference below $10^{-75}w$ per rate. Only
fixed coefficients are transferred. The second bound uses the
nonnegative lower vector with entries
$(\sqrt{1-X},b_-\sqrt{p'},b_-\sqrt{q'})$,
$b_-=1+1.8h+2.2h^2$, including exact zero entries.

We need a plane upper estimate accurate even for $h\ll X$.
Set $J=1-h/100$, $b_+=1+1.15h+2.2h^2$ and use the test vector
$$
 (\sqrt{1-X}(1+hX),\ b_+\sqrt{p'},\ 1)^t .
$$
Write $b_0$ for the common pair off-diagonal at the seam,
$|b_0-1|\le dh$. The plane pair links are
$\sqrt{1-X} b_0$ within $2dh(X+p')$ by Section 5.
After dividing by the respective entries the first and third
rows exceed $A_F$ by at most the following expressions, each
with an additional $10dh(X+p')$:
$$
 \begin{aligned}
 &(h-1)X+hp'+b_0((1+hX)^{-1}-1)+b_+p'/(1+hX),\\
 &-hX+hp'+b_0((1-X)(1+hX)-1)+b_+p'.
 \end{aligned}
$$
Indeed the links to the isolated index cost at most
$(1+dh)c_i\sqrt{p'}$ and $b_+<2.3$. Both expressions with
errors are at most $-JX+mp'$ using
$(1+hX)^{-1}\ge1-hX$ in the negative term
$-b_0 hX/(1+hX)$ and $m-h-b_+=0.05h$.
Using the unmodified square root in the first entry instead
would lose the required order $hX$.

For $p'>0$ the isolated row after division by $\sqrt{p'}$
is at most
$$
 b_+\{h+(1-h)p'-hX+dh\}+(1+dh)\{(1-X)(1+hX)+1\}.
$$
Subtract this from $b_+(A_F+mp'-JX)$. The constant is at least
$b_+(2-2h-3dh)-2(1+dh)>0.15h$ since
$b_+(1-h)\ge1+0.08h$ by the concave quadratic after extracting
$h$. The $p'$ coefficient is positive, the $X$ coefficient at
least $-(b_+-1)$ and the quadratic nonnegative. At $p'=0$
the isolated diagonal is below the target separately, since
$2-2h-3dh-X>0$. This proves
$\lambda_{12}\le A_F+mp'-JX$ in all cases by positive row comparison.

Now $o r-r_{12}r_3$ is at least
$$
 o c_0-A_0^2+
 4L\{(on-A_0m)R+(JA_0-o(1-h+dh))X\}-16L^2m^2p'q'.
$$
Here $on-A_0m\ge oh/2$ and $JA_0-o(1-h+dh)>0.9h$ by (4)
and $L/h<3\cdot10^{-8}$. Since $m<3$ and $p'q'\le R$,
the remainder is absorbed. The log difference exceeds
$15.9w/b^2>15.6w$ by the mean value theorem, while
$P\le1+3\cdot10^{-8}$. This completes (1), including the
double seam itself.

## 7. Checks and limits

At the triple seam the bound is $D>20w$ and at a double seam
involving the added component it is $D>10w$. These are
dimensionless savings. Divide by $a$ for the energy comparison.
No spacing limit or uniform lower bound as $s$ tends to zero is
asserted. This argument uses the previous physical band, weighted
tail, log estimates and fixed seam inputs. It does not construct
a continuum theory, derive Wilson dynamics from a microscopic
model, prove binding of particles or change the contraction bound.

The companion Python check uses exact reference brackets and
rational tests of the comparison budgets. Its finite samples do
not prove the continuous inequalities. Six Lean lemmas check
scalar identities or implications, including the unadjusted row
defect and the rate product. They do not formalize the physical
inputs, block argument or theorem. Independent review should
target ties, half phases, and changes of size $hX$.
