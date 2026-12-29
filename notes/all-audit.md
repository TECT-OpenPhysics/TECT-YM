# A cubic audit of the energy comparison at all common momenta

## 1. Decision and scope

This is a second internal derivation of the
[all-momentum result](https://github.com/TECT-OpenPhysics/TECT-YM/blob/5b02fd230a4eae8df8187a6d2a96d8e9dab155cb/notes/all-common.md).
The target was known. We replace its outer spectral contour and
cut-balance argument by a scalar cubic and cofactors. We give a
different estimate of the leading mixed derivative and identify
all sequences attaining the limiting infimum. The physical inputs
and the earlier inner-strip estimate are shared. The new estimates
need independent review.

Use the four-dimensional Euclidean SU(2) Wilson lattice at fixed
spatial spacing $\ell>0$ and original temporal step $a>0$, in
units $\hbar=1$. The stationary path is two-sided with time
reflection at zero. Use the entire invariant Haar row, without
gauge fixing or a spin cutoff. Space is a periodic cube of side
$N\ge6$, or we use its thermodynamic dispersion. Let $E(x,y,z)$
be the lowest centered plaquette band energy at physical momentum
$(x,y,z)/\ell$. Angles are modulo $2\pi$ and on the physical grid
at finite $N$. Use any common axis. Set
$$
 [g]=g(x,y,z)+g(x,0,0)-g(x,y,0)-g(x,0,z),\qquad D=-a[E],
$$
$$
 u=|\cos(x/2)|,\quad A=u^2,\quad B=\cos^2(y/2),\quad C=\cos^2(z/2),
 \qquad Y=1-B,\quad Z=1-C.
$$
With modified Bessel functions put $k=I_2(t)/I_1(t)$,
$v=k^2$, $j=I_3(t)/I_1(t)$, $d(w)=w/(1-w)$ and
$$
 \alpha=s^2\{d(v)+3d(vj)-4d(v^2)\}/16,\qquad\beta=s^4/256 .
$$
Retain the same temporal and spatial couplings
$$
 0<t\le13/10,\qquad 0<s\le\min(2^{-62},10^{-10}t).             \tag{1}
$$
For $YZ>0$ we obtain
$$
 \boxed{D>YZ(2.85\beta+0.588\alpha u).}                         \tag{2}
$$
This implies the earlier estimate with $2.79,0.58$. At $YZ=0$,
$D=0$ by cancellation. The saving in the cost of adding $z$
when $y$ is present is $D/a$. Neither cost must itself be positive.

At each fixed admissible $t$, as $s\downarrow0$,
$$
 \boxed{\inf_{x,y,z\mid YZ>0}\frac{D}{YZ(\alpha u+\beta)}
        \longrightarrow \frac{16}{27}.}                       \tag{3}
$$
Use either the limiting torus or the union of all physical grids.
Along any sequence under these conditions the ratio tends to
$16/27$ **if and only if all three angles tend to zero** on the
torus. At fixed finite $N$ the limiting infimum is strictly larger.
These claims concern the indicated normalization.

## 2. Inputs and normalization

For full fundamental traces set $M=\exp(s\sum_f\chi_f/4)$,
$K=M A_t M$, with temporal convolution proportional per link to
$\exp(t X\cdot Y)$ in unit quaternions, normalized to probability.
For the positive Haar-unit eigenvector $\Omega$ with eigenvalue
$\Lambda$, multiplication by $\Omega$ sends the transition
$K(\Omega f)/(\Lambda\Omega)$ on density $\Omega^2$ to
$K/\Lambda$. Centering removes its Perron line. In the one-sided
coordinates let $h_*=M\Omega/\langle 1,M\Omega\rangle$. The
derivative of normalization on a variation $w$ of constant
coefficient zero is
$$
 w\longmapsto
 (I-h_*\langle1,\cdot\rangle)MKM^{-1}w/\Lambda .
$$
Indeed the constant component of the unnormalized output at $h_*$
is $\Lambda$. Projection along $h_*$ realizes the quotient by
that line, also at momentum zero. Passing to analytic creator
coordinates preserves the quotient spectrum. There is no change
of time from $na$, and the two factors $N^{-3/2}$ cancel the
translation count in the Fourier matrix.

We use the following inputs from the pinned edition.

* The [momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/5b02fd230a4eae8df8187a6d2a96d8e9dab155cb/notes/momentum-audit.md)
  and [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/5b02fd230a4eae8df8187a6d2a96d8e9dab155cb/notes/curvature-audit.md)
  give the normalized analytic graph $G$ over all square traces,
  division also by $k^4$, deletion for disconnected face variables,
  and the ordered thermodynamic band. Three divided rates lie in
  $[127/128,129/128]$, all other centered rates at most $73/128$.
  The top of $\log G$ is therefore $-aE-4\log k$ at physical points.
* Use the [radius audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/5b02fd230a4eae8df8187a6d2a96d8e9dab155cb/notes/radius-audit.md)
  Sections 2 to 4 and 6 for the nonconstant log polynomial and
  clock bounds, and the [endpoint audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/5b02fd230a4eae8df8187a6d2a96d8e9dab155cb/notes/q2-audit.md)
  Section 6 for the Haar weights and $\alpha\ge s^2t^2/600$.
* Use the [strip audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/5b02fd230a4eae8df8187a6d2a96d8e9dab155cb/notes/strip-audit.md)
  Sections 2 and 3 for the spatial tail input and its formula (3)
  for the inner region. We recombine its two terms independently.
  The audit below does not rederive the Wilson cut sums or the
  inner elimination theorem from the measure.

Write $c=(u,\sqrt B,\sqrt C)^t$, $T=A+B+C$, $L=T-1$,
$D_c=\mathrm{diag}(A,B,C)$, $N_c=cc^t-2D_c$. Put
$J=4(LI+N_c)$, $O=4D_c-2I$, $J_\perp=4(cc^t-D_c)$.
The log polynomial through degree four is
$$
 gI+bJ+\beta(P_o O+P J_\perp+mJ^2).                            \tag{4}
$$
Here $g,b$ are momentum independent, $b=\alpha+O_t(s^4)$,
$1\le P_o<3.01$, $0.78<P<3$, $S=P_o+P\ge2+18v$,
$0<v<1/9$, $|m|\le4.21v^2<0.052$. On the nonzero test angle
$(2\pi/N,0,0)$ one has $J_{23}=4$ and $\|J\|_\infty\le12$.
Comparison with the divided temporal endpoint gives
$4|b-\alpha|\le4\cdot10^{-14}\alpha+16\beta$.
The $O_t$ bound is uniform as well, by the bounded fourth
coefficient in the spatial row norm on that same test.
Consequently
$$
 \beta/\alpha\le 2.35\cdot10^{-20},\quad
 0.999<b/\alpha<1.001,\quad \delta=\beta/b<2.4\cdot10^{-20}.
$$

### Detecting a spurious zero mode

We recover (4) at zero without classifying six-face surfaces.
Work first in anchor coordinates. On real-space square entries
of the normalized graph, link flips by the center commute with
the free map, replace incident face parameters by their negatives
and multiply endpoint traces by their face signs. The independent
parameters may be used near zero at fixed volume. Uniqueness of the
normalized graph and covariance of the square compression transfer
this rule to every coefficient. The active faces with the two marks
have even link count. Projection mod two along each normal is a
closed planar two-chain. It must be empty, since through degree
five there are at most seven faces and a whole plane costs $N^2$.
Hence odd degrees through five vanish, including in the log.

For a degree $n$ graph entry, normalized deletion connects its
active faces to the input by shared links and puts every output
link in their union with the input. A path from the input center
to the output center can thus travel via at most $n+1$ faces,
then the last supporting link. In the shortest periodic **sum**
distance the two end legs each cost $1/2$ and travel between any
two edge midpoints of one square costs at most one. The range is
at most $n+1$. In the log the extra degree-four product has
range at most six. The polynomial on the right of (4) has range
at most two by incidence. The only possible difference is supported
at the trivial character, thus constant in anchor displacement
for each ordered pair of normals. Take displacement $(3,3,3)$.
Each center coordinate differs by at least $5/2$ in shortest
distance, even for $N=6$, so the sum exceeds six. Both entries
vanish. This forces the entire constant difference to vanish.
The argument keeps the normalization subtraction. A small
artificial shift at the trivial character can otherwise dominate
the bracket at tiny $YZ$.

### Matrix and tail

Remove the scalar $g+4bL+\beta(-2P_o+16mL^2)$ and divide by
$4b$. Expanding $N_c^2$ gives $F=N_c+E_*$ with
$$
 (E_*)_{ii}=\delta c_i^2(P_o+4m(2-T))+U_{ii},\quad
 (E_*)_{ij}=\delta c_i c_j(P+4m(T-2+2c_k^2))+U_{ij}
$$
for distinct $i,j,k$. The remainder $U$ starts at degree six
before division. Since $[L^2]=2YZ$, for the ordered top $\lambda$
of $F$ we have
$$
 D=4b[\lambda]+32\beta mYZ .                                   \tag{5}
$$
The interpolation between grid points is only a proof device.
Split shortest ties in each coordinate of the tail, retaining
both phases. A change in a doubled lift by $2N$ preserves each
grid phase, also at odd periods. Reflections give cosines, with
odd half frequencies on the two differing normals off diagonal.
A full reciprocal shift acts by diagonal sign conjugation.

For degree $n\ge6$ the absolute spatial row bound for $U$ summed
with weights $(n/6)^4$ is at most $10^{-10}\delta\sigma$,
$\sigma=(2^{62}s)^2\le1$. Indeed the strip log disk gives
$0.9(18000s)^6/(4b(1-36000s))$, using
$((n+1)/n)^4<2$. The frequency cutoff is $3n/2$ by the sum
range above. Removing both half cosines costs at most
$324(n/6)^2$ by the sine multiple-angle inequality. In particular,
$$
 (1-5\delta)c_i c_j\le F_{ij}\le(1+5\delta)c_i c_j\quad(i\ne j).
$$
An active derivative at $B$ or $C\ge1/2$ costs $3f^2$ at
frequency $f$ since the derivative of the cosine polynomial of
degree $2|f|$ is bounded by $4f^2$ before the square root change.
These estimates preserve asymmetric entries. Use the spectral
abscissa between grid points. It is a continuous real eigenvalue
by shifting to a nonnegative matrix, and agrees with the physical
top on the grid.

## 3. A different leading comparison

Write $r$ for the largest eigenvalue of $N_c$. For $ABC>0$
the diagonal congruence gives one positive and two negative
eigenvalues. Direct expansion gives $r^2K=4ABC$ with $K=T+r$.
If a cosine vanishes, the active block is negative semidefinite
of rank at most one and $r=0$. In the interior the root increases
in each argument, so $r\le1$, $K\le4$ and $r\ge u\sqrt{BC}$.
Differentiating the cubic twice gives
$$
 r_B=\frac{r(K-B)}{B(2T+3r)},\qquad
 r_{BC}=\frac{rK(2AT+6BC+4Tr+3r^2)}{BC(2T+3r)^3}.
$$
In particular $0<r_B\le r/(2B)$, $0<r_{BC}\le r/(4BC)$.
For the last bound use $2AT+6BC\le2T^2$ and expand
$(2T+3r)^3-4K(2T^2+4Tr+3r^2)=12T^2r+26Tr^2+15r^3$.

Put $z=\sqrt{A/K}$, $h=\sqrt{BC}/K$, $p=r/K=2zh$ and
$\nu=(B+C)/(2\sqrt{BC})\ge1$. Then $0<z<1$ and
$h=(1-z^2)/(2(\nu+z))$. For $w=8BC/(B+C)^3$,
$$
 \frac{r_{BC}}{uw}=\frac2{\sqrt K}\frac{\nu^3 f}{(2+p)^3},
 \quad f=2z^2+4z(2-z^2)h+(6-4z^2)h^2 .
$$
Hold $z$ fixed. As $\nu$ increases, $h$ decreases and $\nu h$
increases. Every term of $\nu^3 f$ increases, while the denominator
decreases. Thus the minimum of this factor is at $\nu=1$,
$h=(1-z)/2$. There
$$
 54 f-8(2+p)^3=(z+1)^2(2z-1)^2(2(z-2)^2+9)\ge0.
$$
This one-variable certificate gives the factor $4/27$.
By convexity $2/\sqrt K\ge1+(4-K)/8$, and
$4-K\ge(1-A)+Y+Z$. In integrating over $[B,1]\times[C,1]$
use the running deficits inside the integrand. Since
$w=\partial_{BC}(4BC/(B+C))$, its integral is
$2YZ(2BC+B+C)/((B+C)(1+B)(1+C))\ge YZ$.
The surplus in the numerator after comparison is
$B(1-B)+C(1-C)+BC(2-B-C)$. Also $w\ge BC$ so the integral
with the extra first deficit is at least
$Y^2 Z(1/2-Y/3)(1-Z/2)\ge Y^2 Z/12$. Exchange variables for
the other deficit and extend to the axes by continuity. Hence
$$
 [r]\ge(4/27)uYZ\{1+(1-A)/8+(Y+Z)/96\}.                        \tag{6}
$$
At $(A,B,C)=(1,1,1)$ direct substitution gives $r_{BC}=4/27$.

## 4. A cubic error equation instead of a moving spectral contour

We prove for $u\ge10^{-12}$ that
$$
 |[\lambda-r]|\le33000\delta YZ.                               \tag{7}
$$
First, entrywise $|E_*|\le 5\delta$ so $\|E_*\|_2\le15\delta$.
For a symmetric core bound the spectral abscissa between those
of $N_c\pm5\delta\,{\bf1}{\bf1}^t$ for the upper comparison
and a lower comparison with the off-diagonals clipped at zero.
Indeed both comparison matrices after clipping are symmetric,
ordered entrywise around $F$ and within $15\delta$ in norm of
$N_c$. Shift to nonnegative matrices for monotonicity and use
the variational bound on the two symmetric tops. Thus
$|\lambda-r|\le15\delta$ without any gap. If $B,C\le3/4$ this
pays $960\delta YZ$ for the four terms.

Use both variables for $B,C\ge1/2$ and just $B$ for
$B\ge3/4$, $C\le1/2$, or the exchanged case. At a base point
with $r\ge3000\delta$ retain each active variable through first
order, including the mixed product. Use the sum of the absolute
coefficients weighted by $l^{\rm degree}$ with $l=2/25$.
This truncated Taylor norm is submultiplicative. Denote base
values by $r_0,T_0,K_0$. Then $K_0\ge3/4$ and
$$
 \|r\|\le1.17r_0,\quad
 \|T-T_0\|\le0.16,\quad
 \|(2T+3r)^{-1}\|\le0.71/K_0,\quad
 \|T+3r\|\le2.43K_0 .
$$
The first bound follows from Section 3. For the inverse (even with the smaller constant $1/1.68$) use
$2T_0+3r_0=2K_0+r_0$ and subtract $0.32+0.51r_0$.
For two variables $K_0\ge1$, for one replace $0.32$ by $0.16$.
For the last estimate $r_0/K_0\le1/4$ by
$2zh=z(1-z^2)/(\nu+z)\le z(1-z)$. Thus even
$1+0.16/(3/4)+(3\cdot1.17-1)/4<2.43$ suffices.

Write the characteristic polynomial as
$$
 X^2(T+X)-4ABC+d_2X^2+d_1X+d_0 .
$$
The entries of $N_c$ cost at most $1.17$ in Taylor norm.
Those of $E_*$ cost at most $5\delta$, using
$1.17\cdot4.1+10^{-10}(1+243l)^2<5$ from Section 2.
Consequently
$$
 \|d_2\|\le15\delta,\quad \|d_1\|\le74\delta,\quad
 \|d_0\|\le85\delta r_0 .
$$
For $d_1$ difference the six products of length two. The linear
determinant term is special. The diagonal cofactors vanish and
the other six are $2c_i c_j c_k^2$, each at most $2r_0$ at
the base, with Taylor factor at most $1.17^2$ from the two
active variables. The higher terms cost at most
$18\cdot1.17\cdot25\delta^2+6\cdot125\delta^3$.
With $\delta/r_0\le1/3000$ this proves the last bound. Losing
the factor $r_0$ here would invalidate the comparison.

Solve for the shift $e$ by iteration of
$$
 e\longmapsto-\frac{d_2(r+e)^2+d_1(r+e)+d_0+(T+3r+e)e^2}
                       {r(2T+3r)} .                            \tag{8}
$$
The inverse of $r$ costs at most $(1+2l+3l^2)/r_0$ by the
derivative bounds in Section 3 and the product rule. The combined
reciprocal in (8) thus costs at most $1.18/(1.68r_0 K_0)$,
less than $0.71/(r_0K_0)$. This step pays both factors.
On $\|e\|\le210\delta$ one has $\|e\|/r_0\le0.07$ and
$\|r+e\|\le1.24r_0$. The image divided by $\delta$ costs at most
$$
 0.71(15\cdot1.24^2+(74\cdot1.24+85)4/3+2.5\cdot210\cdot0.07)
 <210.
$$
Its Lipschitz factor is bounded by
$$
 0.71\{(30\cdot1.24+74\cdot4/3)/3000+
           (2\cdot2.43+3\cdot0.07)0.07\}<1/3.
$$
Here $r_0/K_0\le1$, $1/K_0\le4/3$. The scalar fixed point is
the desired shift since the actual top is within $15\delta$.
The scalar equation has nonzero derivative after moving the
image to the left, so implicit differentiation identifies its
Taylor coefficients with the unique truncated fixed point.
No complex extension of the tail in the angles is used.
In particular
$$
 |e_B|\le2625\delta,\qquad |e_{BC}|\le32812.5\delta .            \tag{9}
$$
Only the active derivatives are asserted. In the two-variable
region $r\ge u\sqrt{BC}\ge u/2$ so (9) applies throughout.

## 5. Small roots on an edge

Suppose $B\ge3/4$, $0<C\le1/2$, $r<3000\delta$.
All off-diagonal entries are positive. For the simple Perron
root after shifting, let $P_*$ be its spectral projector.
The adjugate of $\lambda I-F$ is a positive multiple of $P_*$
because the derivative of the characteristic polynomial at the
top is positive. Its off-diagonal entries are
$$
 F_{ij}(\lambda-F_{kk})+F_{ik}F_{kj}.
$$
Here $\lambda>F_{kk}$ by the positive right eigenvector.
Comparing with the reversed expression gives
$(P_*)_{ij}\le ((1+5\delta)/(1-5\delta))^2(P_*)_{ji}
<2(P_*)_{ji}$. Since the rank is one, each squared entry is at
most twice the product of the corresponding diagonal entries.
Thus $\|P_*\|_F\le\sqrt2$ by its unit trace. This estimate
persists arbitrarily close to a collision.

For the second coordinate projection $P_B$, differentiate directly:
$$
 F_B=(P_B F+F P_B)/(2B)+W .
$$
The polynomial factors $c_i c_j$ are exactly accounted for.
Coefficient derivatives cost at most $12|m|\delta$ per entry,
and tail differentiation and subtraction at most
$(243+2)10^{-10}\delta$. Each entry of $W$ costs under
$0.63\delta$. Taking the trace against $P_*$ gives
$|\lambda_B|\le|\lambda|/B+4\delta$, since
$0\le(P_*)_{22}\le1$. Thus
$$
 |e_B|\le(4(3015+3000)/3+4)\delta=8024\delta.
$$
This estimate and (9) cover the entire edge. Integrate along
the sides at $C$ and 1, using $Z\ge1/2$. The bracket is bounded
by $4\cdot8024\delta YZ$, also at $C=0$ by continuity of the
finite difference. Exchange directions for the opposite edge.
Integrate the mixed derivative on the two-variable rectangle.
Together with the four-value bound these cases exhaust the
square and prove (7). The argument avoids choosing a differentiable
eigenvector on a degenerate face.

## 6. Matching the two regions

In the outer region, (5) to (7) give
$$
 D/(YZ)\ge(16/27)bu\{1+(1-A)/8+(Y+Z)/96\}-132002\beta.
$$
Here $32|m|<2$ and $\beta/(\alpha u)\le2.35\cdot10^{-8}$.
Even discarding both extra margins, $0.999(16/27)-
132005\cdot2.35\cdot10^{-8}>0.588$, which proves (2) there.

If $u\le10^{-12}$ the hypotheses of the strip estimate hold
since $\alpha\ge2\cdot10^{12}\beta$. Write $H=BC/(B+C)$
with continuous value zero at the origin, $q=S\delta$ and
$f=qH+\sqrt{q^2H^2+4u^2H}$. Its comparison gives
$$
 |D-4b[f]-32\beta mYZ|
 \le4bYZ\{3\cdot10^7(u+\delta)^2+0.0003\delta\sigma\}
 \le0.00144 bYZ(u+\delta).
$$
We use the full slope available in that expression. On $H>0$
set $w_*=4u^2/(q^2 H)$. Direct differentiation gives
$$
 f_{BC}/H_{BC}=q+q(8+12w_*+3w_*^2)/(8(1+w_*)^{3/2}).
$$
The fraction is at least both 1 and $3\sqrt{w_*}/8$ by squaring.
For the latter comparison the surplus in the squared numerator
is $64+183w_*+165w_*^2+45w_*^3$, for the former it is
$w_*^3(8+9w_*)$. As $H\le1/2$, the second term dominates
$\max(q,1.06u)$. Take weights $0.43$ and $0.57$ and integrate
using $4[H]\ge YZ$ from Section 3. Continuity includes the axes.
This gives $4[f]/(YZ)\ge1.43q+0.57\cdot1.06u$. Retain the
common temporal variable $v$:
$$
 1.43 S+32m\ge 2.86+25.74v-134.72v^2\ge2.86.
$$
Consequently $D/(YZ)>2.85\beta+0.602\alpha u$ throughout the
inner region, sufficient for both (2) and (3). At $u=0$ the
surviving contribution uses the fourth degree. A sign obtained
by discarding that degree would miss this case.

## 7. Which sequences approach the infimum?

At fixed $t>0$ the uniform fourth coefficient gives
$b/\alpha\to1$ and $\beta/\alpha\to0$ as $s\downarrow0$.
The inner ratio is bounded below by $0.602>16/27$. Outside,
$\beta/(\alpha u)\to0$ uniformly. Divide the first display of
Section 6 by $\alpha u+\beta$. It gives the desired lower limit
and forces $1-A,Y,Z\to0$ on every sequence approaching $16/27$.
The conclusions transfer at fixed $s,t$ to the ordered limiting
symbol by grid approximation with the displayed slack. In
particular the bounds for $b/\alpha$ hold uniformly in $N$ and
can be used before passing to the limit, without postulating a
limit for $b$ at a fixed angle. At the interface either applicable
estimate suffices.

Conversely, as all angles approach zero the average of the
continuous function $r_{BC}$ on the shrinking rectangle tends
to $4/27$ by Section 3, regardless of the relative rates.
Equations (5) and (7) bound
$|D/(YZ)-4b[r]/(YZ)|\le132002\beta$ there. This proves the
converse, including moving physical grids. For example use
$x=y=2\pi/N$ and $z=2\pi\lfloor\sqrt N\rfloor/N$ with
$N\to\infty$. The common angle is nonzero at every finite step.
At fixed finite $N$ all allowed outer points have $Y+Z$ bounded
away from zero. At the inner points with $u>0$ the same leading
comparison holds eventually: the proof of (7) uses $u\ge10^{-12}$
only to ensure $u/2\ge3000\delta$ on the mixed rectangle.
At $u=0$ the strip formula has a limit after division by $\beta$
since $[f]=2S\delta[H]$, the clocks depend only on $t$, and
$\sigma\to0$. Thus the minimum of finitely many limiting ratios
exists and is strictly larger than $16/27$. Odd grids have no
extra character at $\pi$.

## 8. Adverse controls and boundaries

The companion program brackets the spectral abscissa by principal
minors, independently of the target's real cubic test. For a matrix
with nonnegative off-diagonals, $x$ is at least the abscissa
exactly when all principal minors of $xI-F$ are nonnegative.
Necessity follows by shifting the principal blocks to nonnegative
matrices and comparing Perron roots. For sufficiency,
$\det((x+h)I-F)$ is a polynomial in $h$ with these sums as
coefficients and leading coefficient one. It cannot vanish at
$h>0$, and the spectral abscissa is a real root. The test includes
a directed cycle with a nonreal pair, a double top, unequal
increments, and a false zero-mode perturbation. At $x=0$ subtracting
a constant of size $\delta$ only at the all-zero mode can reverse
the sign on tiny rectangles. Section 2 rules out precisely such
a fourth-degree modification. The finite controls are synthetic.

The Lean results check scalar algebra and implications. They do
not formalize the spectral, locality or Wilson inputs. The stronger
constants here are sufficient, with no claim of optimality at
positive $s$. The existing centered contraction, band and gap
retain their original fixed-spacing scopes. No experiment, external
peer review, microscopic TECT derivation, regulator removal or
continuum Yang-Mills mass gap follows.
