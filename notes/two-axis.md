# Two perpendicular momenta in the lowest Wilson band

## 1. What the comparison measures

Let $E(p)$ be the lowest centered energy at each momentum, taking
the lowest value anew if labels exchange. Write $[g]$ for
$g(x,y,0)-g(x,0,0)-g(0,y,0)+g(0,0,0)$. We study the saving
$D=-a[E]$. Positive $D$ means the energy cost of both components
is strictly less than the sum of the two separate costs. The
components belong to **one** excitation. This comparison by itself
does not measure binding of two particles.

Use the four-dimensional Euclidean dynamical SU(2) Wilson model of
the [two-cube calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/2f8e2237f901804b8d28f3774da05964080d299c/notes/mixed-quartic.md).
The spatial cube is periodic with side $N\ge5$. Time is stationary
and two-sided with reflection at zero. Use the complete invariant
row in product probability Haar space, without gauge fixing or a
representation cutoff. Hold fixed
$0<t\le13/10$, $0<s\le2^{-62}$, step duration $a>0$ and spatial
spacing $\ell>0$. Physical time and momentum are $na$ and $p/\ell$.
For the half trace $P_f$, put $M=\exp(s\sum_fP_f/2)$ and $K=M A_t M$
with normalized temporal link kernels proportional to
$\exp(t X\cdot Y)$ on unit quaternions. Center at the true Haar-unit
Perron vector and use $K/\lambda_0(K)$ throughout.

Use $k=I_2(t)/I_1(t)$, $j=I_3(t)/I_1(t)$ and $v=k^2$. Define

$$
 \alpha=\frac{s^2}{4}\left(\frac{v}{4(1-v)}
       +\frac{3vj}{4(1-vj)}-\frac{v^2}{1-v^2}\right),\qquad
 \beta=s^4/256,\quad w=\beta^2,\quad S=\alpha+w,
$$
$$
 \beta_8=\beta(1-5s^2/12+5s^4/48),\qquad
 L=\alpha+\beta_8+8w,\qquad h=\alpha/L .
$$

Here $L$ is a hopping scale. For any two different coordinate axes
take principal angles $x,y$ and set
$X=\sin^2(x/2)$, $Y=\sin^2(y/2)$ and $T=X+Y$.

**Theorem.** On physical characters and in the thermodynamic limit,

$$
 D > XY\{0.19\alpha(2-T)+15.9w\}-4\cdot10^{-9} S.              \tag{1}
$$

If $3-T-2h\max(X,Y)\ge0.98$ and $XY>0$, we have the more
sensitive estimate

$$
 D > XY\{0.19\alpha(2-T)+15.9w-0.006 S\}.                      \tag{2}
$$

The following sufficient regions overlap. All margins are uniform
in the period at fixed inputs.

* For $0<|x|,|y|\le\pi/2$, $D>0.18 SXY$. This includes the first
  nonzero step on each axis at every allowed period.
* Anywhere in the zone with $XY(2-T)\ge3\cdot10^{-8}$, (1) gives
  $D>0$. In particular this covers all nonzero pairs through
  $N=2800$ outside the central square, except the double seam
  $X=Y=1$. Indeed if just one sine square exceeds $1/2$, the other
  is at least $4/N^2$ and $2-T\ge1/2$. If both exceed $1/2$,
  a component off the seam gives $2-T\ge1/N^2$. These follow by
  the sine chord bound, including odd periods. Thus outside the
  square and off the double seam the product is at least $1/(4N^2)$.
* If $\alpha\le1000w$, (2) gives $D>9wXY$ on the entire plane
  for $XY>0$, since then $h<0.01$. At the double seam alone
  $h\ge0.500000001$ also suffices, by Section 5.
* If $XY=0$, the saving vanishes identically. The tests leave
  portions of the plane undecided. A bound that becomes negative
  does not exhibit a negative saving.

## 2. Inputs and reduction to a rank-one perturbation

The inherited momentum, curvature and global minimum arguments
give the physical three-root graph $B$. On the grid the largest
root $r(p)$ gives $E(p)=-\log(k^4 r(p))/a$. This uses similarity
on the quotient by the actual Perron line and the separation from
all other centered rates. Thus $D=[\log r]$. The factor $k^4$
drops out of four already normalized energies. We assume the
previous analytic localization, stabilization and two-cube inputs.
Here are details of the required error budget so its size can be
checked against the [earlier finite controls](https://github.com/TECT-OpenPhysics/TECT-YM/blob/c7a74af9f92bfc1e46a878f168dd265eee0353da/checks/mixed_audit.py).

Take absolute row sums over inputs and displacements before Fourier
transformation, weighting a displacement $u$ by
$\max(1,\|u\|_\infty^4)$. Separate the actual same-face scalar.
Use the shared-link matrix $J$ with diagonal $2\sum_{j\ne i}\cos p_j$
and off-diagonal $d_i d_j$, $d_i=2\cos(p_i/2)$. The cube matrix
is $U=dd^t-2I$ and the two-cube matrix is $V=U^2-10I$.
The remainder $R$ beyond $\alpha J+\beta_8 U+w V$ has weighted
norm below $\delta S$, $\delta=2\cdot10^{-11}$. To recall the
sharpening of the earlier two-cube estimate, use $A=28/251$ and
$q=2^{17}s$. In the divided zero-time coefficient calculation the
one-row normalized partition function starts beyond its constant
at degree six. Its individual coefficients through fourteen have
modulus at most one by single-face series division as in the
two-cube calculation (the same induction uses
$1/i!+\sum_{j=1}^{\lfloor i/2\rfloor}1/(4(2j)!)<1$ for $i\ge2$).
Degree six costs $2^{-10}$. In its logarithm, degrees twelve and
fourteen therefore cost at most two and four respectively by
$1+\binom{12}6 2^{-20}/2$ and $1+\binom{14}6 2^{-10}$.
Root connected faces at the output. A deterministic discovery tree
has twelve slots at its root and eleven after omitting the parent
at each child. Ordered slots determine the embedded cluster even
with winding. With $W=1+zW^{11}$, the count with positive
multiplicities of total degree $n$ is bounded by

$$
 D_n=\sum_{m=1}^n\binom{n-1}{m-1}[z^m]zW^{12}.
$$

The distinct derivatives cost at most $4k'(n-k')\le n^2$ for
output multiplicity $k'$ including full-trace conversion.
Odd terms through spatial degree thirteen are absent by link parity
and the closed-surface bound below area $N^2$. For even spatial
degrees four through twelve use the analytic time change divided
by $t^2$ on the circle of radius $1/4$, or two real bounds above
that radius. The spatial coefficient range is at most degree plus
one. This gives the following three costs, added before Fourier
transformation,

$$
 \sum_{n=12,14}n^2(n-10)D_n(n-1)^4s^{n-2}<6.82\cdot10^{-12}w,
 \qquad 32t^2 A\sum_{i=2}^6(2i+1)^4q^{2i}<1.86\cdot10^{-11}\alpha,
$$
$$
 A\,15^4 q^{14}/(1-2q)<1.7\cdot10^{-32}w.
$$

Use $t^2s^2/600\le\alpha\le t^2s^2/48$. The divided endpoint is
only a coefficient device. The clock stays positive.

Set $c=(\cos(x/2),\cos(y/2),1)^t$, $Z=\operatorname{diag}(X,Y,0)$,
$H_h=cc^t+h(2Z-TI)$ and $K_1=-4Tcc^t$. Algebra gives exactly

$$
 B=\rho I+4L(H_h+\epsilon K_1)+R,\qquad \epsilon=w/L.           \tag{3}
$$

Indeed $V=(8-4T)dd^t-6I$. The constant $\rho$ includes the
same-face scalar and both scalar subtractions. By the inherited
$|r(0)-1|\le Aq^2/(1-q)<10^{-27}$ and permutation symmetry
at zero, $|\rho-1|\le10^{-27}+12L+\delta S<2\cdot10^{-27}$.
Here $L<10^{-37}$, $\beta<10^{-76}$, $S\le L$ and
$\epsilon<10^{-75}$. We keep $\rho$ in the leading terms.

Use center phases with independent equal splitting of shortest-lift
ties. Each coordinate reflection preserves unoriented half traces,
so the symbol is separately even. A reciprocal shift conjugates by
the corresponding diagonal signs, including for tied displacements.
In particular both representatives of a seam have the same
spectrum. The reference hops have maximum displacement two, below
$N/2$. No identifying of opposite characters or averaging of their
energies is needed.

## 3. The reference comparison on the closed square

Let $f$ be the largest eigenvalue of $cc^t+2hZ$ and
$A_X=f(X,0)$, $A_Y=f(0,Y)$ at fixed $h$. Write $P=3-A_X$,
$Q=3-A_Y$, $d=f-A_X-A_Y+3$. For $X,Y<1$ the secular equation is

$$
 \frac{1-X}{f-2hX}+\frac{1-Y}{f-2hY}+\frac1f=1.
$$

The top root lies strictly above the poles and is at most three,
by evaluation at three. Multiplication by $f$ gives
$f=3-T+2h\sum_{u=X,Y}u(1-u)/(f-2hu)$, counting both entries.
On an axis this gives $P=X(1-2h(1-X)/(A_X-2hX))\ge X/3$
since the ratio is $1-2/A_X\le1/3$. Likewise $Q\ge Y/3$.
Subtracting the axial equations gives the exact identity

$$
 (1+b_X+b_Y)d=b_XQ+b_YP,\quad
 b_X=\frac{2h X(1-X)}{(f-2hX)(A_X-2hX)}
$$

and the corresponding $b_Y$. In particular
$b_X\ge2hX(1-X)/9$. Put $d_0=hXY(2-T)/20$.
Then $Q-d_0\ge7Y/30$ and $P-d_0\ge7X/30$, giving
$b_X(Q-d_0)+b_Y(P-d_0)\ge(7/135)hXY(2-T)\ge d_0$.
Consequently $d\ge d_0$ on the **closed** square by continuity of
ordered Hermitian eigenvalues. No division by a seam pole occurs.
The scalar $-hT$ in $H_h$ has zero four-value difference.

## 4. Relative error up to thin axes

Assume $3-T-2h\max(X,Y)\ge0.98$. The same holds throughout the
rectangle to zero and for all $0\le h'\le h$. By the rank-one
min-max bound the top eigenvalue $u_{h'}$ of $H_{h'}$ is separated
by at least this much, since $f\ge3-T$ and the second root is
at most $2h'\max(X,Y)$ before the scalar shift. We need a mixed
derivative estimate for the actual root. No normality of $R$ is used.

At each point use the Taylor polynomial in angle increments through
degree two in **each** variable, multiplying modulo the two pure
cubes. Its norm is the sum of spectral norms of coefficients times
$\sigma^{i+j}$, $\sigma=1/16$. It is submultiplicative. In this norm
each pure angle derivative of positive order of $cc^t$ (through
order two) costs at most one before its Taylor weight. It is
supported on one row and the matching column with all three
entries at most $1/2$ in modulus. The norm of the entrywise
majorant is one. Each mixed derivative has only the two
transposed off-diagonal entries of modulus at most $1/4$.
The pure derivatives of $2Z-TI$ cost at most $1/2$ and its
mixed derivatives vanish. Summing the two geometric series with
positive-degree sum $1/15$ gives $\|cc^t\|\le3+2/15+1/900
<3(16/15)$, $\|T\|\le 2+1/15$ and a nonconstant jet cost
for $H$ of at most $3/15+1/900<4/15$. Also $\|2Z-TI\|\le3$ and $\|K_1\|\le
24(16/15)^2<28$ in this norm. Derivatives of $R$ through total
order four have spectral norm bounded by $\sqrt3\delta S$ by
the row bound. Thus $\|R\|\le\sqrt3(16/15)^2\delta S<2\delta S$.

At fixed point and $h'$ take the circle of radius $0.49$ around
the unperturbed top eigenvalue. The constant resolvent has norm at
most $1/0.49$. For $H_{h'}+z'K_1+R'/(4L)$ with
$0\le z'\le\epsilon$ and $R'$ between zero and $R$, the inverse
on that circle has jet norm at most five by the geometric series,
since $0.49-4/15-28\epsilon-\delta/2>1/5$.
The enclosed simple real eigenvalue continues the top one. On the
physical grid it remains largest since the other spectral disks
stay disjoint from the top disk. Off the grid this is only a local
calculus for the Fourier extension.

Recover the eigenvalue as the circle center plus the normalized
contour integral of the trace of the resolvent times the spectral
variable minus that center (the factor multiplies the trace).
A first variation costs at most $3(0.49)^2 5^2<19$ times the
input norm. A second variation costs at most
$6(0.49)^2 5^3<181$ times the two input norms. These estimates
use the contour fixed locally when differentiating. They hold
uniformly along the indicated paths. In particular $\|u_h\|\le
3+3(0.49)^2 5<7$, using $0\le f-hT\le3$ (test the third
coordinate or use $f\ge2h\max(X,Y)$), and
$\|u_h-u_0\|\le57h$.

At $h'=0$ the derivative in $z'$ is exactly $-4T(3-T)$.
Taking out $R$, expanding once in $z'$ and integrating the
mixed variation from zero to $h$ gives

$$
 r=\rho+4L u_h-16w T(3-T)+e_1,\quad
 \|e_1\|\le38\delta S+
 4w\cdot181\left(3\cdot28h+28^2\epsilon/2\right).
$$

The second cost is below $10^{-65}S$ since $wh=\epsilon\alpha$.
To take the log put $z=r-\rho$. We have $\|z\|\le30L$,
$\|z-4L u_0\|\le400S$, $u_0=3-T$ and
$|L^2-w|\le2L\alpha+3s^2 w$, by the explicit formula for $L$.
Thus $\|z^2-16wu_0^2\|\le400S(30+28)L+
16\cdot49(2L\alpha+3s^2w)$. The log tail from degree three
is bounded by $2(31L)^3$ with $L^2\le3S$. These costs after
division by the corresponding powers of $\rho$ are below
$10^{-28}S$. It follows that

$$
 \log r=\log\rho+4L u_h/\rho
  -16w T(3-T)/\rho-8w(3-T)^2/\rho^2+e_2,\qquad
 \|e_2\|<8\cdot10^{-10}S.                                     \tag{4}
$$

Only the last two explicit terms compete in the limit of negligible
shared contribution. Their combined difference is
$(32/\rho-16/\rho^2)wXY>15.9wXY$ when $XY>0$. Dropping the log
correction would nearly double that contribution. The first
nonconstant term gives $4Ld/\rho\ge0.19\alpha XY(2-T)$.

The error is separately even. Integrate its mixed derivative of
orders two and two over the rectangle with weights
$(|x|-u)(|y|-v)$ on the positive quadrant. Its modulus before
integration is bounded by $4\sigma^{-4}\|e_2\|$. Since
$x^2\le\pi^2 X<10X$ for $x\ne0$, and likewise for $y$,
$|[e_2]|<0.006SXY$ for $XY>0$. This proves (2).
For (1) in this region use instead four pointwise errors, costing
at most $3.2\cdot10^{-9}S$.

## 5. Crossings, seams and the unresolved set

For $h>0.01$ we can dispense with the simple-root assumption.
Here $L<100\alpha$ and $w<10^{-73}\alpha$. Compare (3)
directly to the real symmetric $\rho I+4L H_h$. At each of
the four points the perturbation has spectral norm bounded by
$\eta=\sqrt3\delta S+96w$ since $T\le2$ and $\|cc^t\|\le3$.
During the straight homotopy all eigenvalues stay within $\eta$
of the reference spectrum by the normal resolvent estimate.
Each connected component of these closed disks retains its total
multiplicity by continuity. The component containing the largest
reference value contains at least one final root and at most
three overlapping disks in a chain. The largest physical root
therefore differs from $\rho+4L u_h$ by at most $5\eta$, including
an exact crossing. This argument only requires real roots at the
physical endpoint.

Now $|r-\rho|\le13L$ and
$|\log r-\log\rho-4L u_h/\rho|\le5\eta/\rho+2(14L)^2$.
Four such costs plus $15.9w$ are below $10^{-9}S$. Together
with Section 3 this gives (1) everywhere, since $h\le0.01$
already satisfies the rectangle condition. The same estimate
gives the stronger test $D\ge4Ld/\rho-10^{-9}S$ when $h>0.01$.

At $X=Y=1$ the two axial reference tops before the scalar shift
are both two and $f=\max(1,2h)$. Thus $d=\max(0,2h-1)$.
For $h\ge0.500000001$ the stronger test is positive. At $h=1/2$
the three roots meet in this reference, and below it the leading
difference vanishes. The actual roots need not meet there.
Even in a simple region a bound of order $\delta\alpha$ may
exceed $w$. This explains why this proof leaves a gap near the
double seam. Another loss occurs close to a single axis outside
the rectangle test when a fixed absolute error dominates $XY$.
Neither loss establishes a sign change. A full sign classification
in the remaining set requires further information.

## 6. Limits and evidence

For fixed positive couplings the weighted coefficient bounds and
fixed-degree stabilization on shortest lifts give convergence of
the symbols along any convergent sequence of physical grid
momenta, using the sign conjugation at a seam. Continuity of
polynomial roots as multisets and reality on the physical grids
give the limiting largest root even at crossings. The estimates
above hold for the limit with the same slack by applying the
arguments to the limiting symbol. In particular a branch label
need never be transported through a crossing. The original mixed
Taylor sign, positive effective mass, global gap and centered
$15/16$ contraction retain their earlier fixed-spacing scope.

All strict numerical slacks in (1) and (2) are rounded outwards.
The accompanying finite controls check the rank-one formulas,
crossing and phase conventions, rational budgets, and the
importance of the log term. Six scalar Lean lemmas address only
algebraic steps. This is internal analysis with inherited analytic
inputs. The controls do not verify the full physical graph, its
uniform estimates or the thermodynamic limit. External review
remains open. No microscopic TECT derivation, continuum limit or
continuum Yang-Mills gap is inferred.
