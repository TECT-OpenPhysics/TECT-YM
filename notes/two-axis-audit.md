# A second proof of the two-axis Wilson energy comparison

## 1. Decision and tests

We tested the [two-axis bounds](https://github.com/TECT-OpenPhysics/TECT-YM/blob/08fd1adb22b420f2cd99a823d65f5af9162a9a03/notes/two-axis.md)
against reciprocal signs, axial poles, loss of a real root at a
crossing, a small shared contribution, and a mixed derivative
error along thin rectangles. The original conclusions survive.
The sharper constants below are additional consequences of this
internal audit. We knew the proposed margins. We share the earlier
physical graph, localization and weighted remainder estimates.

For the lowest centered energy at each physical momentum let
$[g]=g(x,y,0)-g(x,0,0)-g(0,y,0)+g(0,0,0)$. Take principal angles
and any two perpendicular coordinate axes. Define

$$
 D=-a[E],\qquad X=\sin^2(x/2),\quad Y=\sin^2(y/2),\quad
 T=X+Y,\quad P=XY(2-T).
$$

Positive $D$ means a strict saving compared with adding the two
separate increases in energy of one excitation. With the scales
of Section 2 we obtain on the entire plane, including crossings,

$$
 D > 0.235\,\alpha P +15.9\,wXY - 2\cdot10^{-10}S .             \tag{1}
$$

If $XY>0$ and $3-T-2h\max(X,Y)\ge0.98$, we also obtain

$$
 D > XY\{0.235\,\alpha(2-T)+15.9\,w-0.00014 S\}.                \tag{2}
$$

Both costs are uniform in volume. These bounds imply both original
inequalities, including the original absolute error at an axis.
At $XY=0$ the exact answer is zero. Section 7 checks the original
square, periods and seams and gives further sufficient conditions.
A bound too small to imply strictness does not certify a reversal.

## 2. Physical denominator and imported estimates

Use the four-dimensional Euclidean dynamical SU(2) Wilson model,
periodic spatial cubes of side $N\ge5$, stationary two-sided time,
reflection at time zero, and the full gauge-invariant product Haar
row without gauge fixing or a spin cutoff. Time is $na$ and physical
momentum is $p/\ell$. Keep $a,\ell>0$, $0<t\le13/10$ and
$0<s\le2^{-62}$ fixed. Put $M=\exp(s\sum_f P_f/2)$ for fundamental
spatial half traces. The transfer $K=M A_t M$ uses the product of
normalized temporal kernels proportional to $\exp(t X_e\cdot Y_e)$
on unit quaternions. Its positive Haar-unit Perron vector is $\Omega$.

To check the normalization directly, let $C=MKM^{-1}$, and
normalize $v=M\Omega$ to have unit value under the constant
functional $l$. The derivative of $z\mapsto Cz/l(Cz)$ at $v$ is
$(I-vl)C/\lambda_0(K)$. On the quotient by $v$ the discarded term
vanishes. Conjugating back and taking the orthogonal representative
gives $K/\lambda_0(K)$ on $\Omega^\perp$. No bound on the condition
number of the similarity is used. With $k=I_2(t)/I_1(t)$, $j=I_3(t)/I_1(t)$
and $v_2=k^2$ set

$$
 \alpha=\frac{s^2}4\left(\frac{v_2}{4(1-v_2)}
     +\frac{3v_2j}{4(1-v_2j)}-\frac{v_2^2}{1-v_2^2}\right),
 \quad \beta=s^4/256,\quad w=\beta^2,\quad S=\alpha+w,
$$
$$
 \beta_8=\beta(1-5s^2/12+5s^4/48),\quad
 L=\alpha+\beta_8+8w,\quad h=\alpha/L,\quad \epsilon=w/L .
$$

The [global audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/08fd1adb22b420f2cd99a823d65f5af9162a9a03/notes/global-audit.md)
places all three physical rates in $[127,129]k^4/128$, the
remaining centered rates at most $73k^4/128$. The three graph
roots are real on the grid and equal to those upper rates divided
by $k^4$. Hence for the largest graph root $r$ we have
$E=-\log(k^4 r)/a$ and $D=\log(r_{xy}r_{00}/(r_{x0}r_{0y}))$.
This identity retains the physical denominator at all four points.
There is no claim of propagation at $t=0$.

We take the [mixed audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/49d09d496918dc2a5c81e9b28adbfaa1b435f0be/notes/mixed-audit.md)
Sections 4 to 6 as input. After the equal-face scalar and the
three stencils in Section 3, the sum in each row of absolute
coefficients weighted by $\max(1,\|\delta\|_\infty^4)$ is less than
$\mu S$, $\mu=2\cdot10^{-11}$. Also $|r(0)-1|<10^{-27}$ and
$t^2s^2/600\le\alpha\le t^2s^2/48$. In particular $S\le L<10^{-37}$,
$\epsilon<10^{-75}$, $L^2\le3S$ and
$|L^2-w|\le 2L\alpha+3s^2w$. The last estimate follows by expanding
$(L-\alpha)^2$ about $\beta^2$. The audit below checks transfer
of these estimates, without repeating the cluster construction.

## 3. Reconstructing the phases

Use a unit square of normal $i$ with center offset
$o_i=({\bf 1}-e_i)/2$ from its smallest corner. The phase for
a displacement from $i$ to $j$ uses $n+o_j-o_i$ with integral $n$.
The factor $N^{-3/2}$ in each character occurs twice. Summing
the first origin gives $N^3$, hence a single displacement sum.
Changing a lift by $Nm$ leaves every grid phase unchanged. Use
all shortest lifts with independent equal weights at ties. A tie
can occur for a half-integral coordinate at **odd** period. Each
tie reproduces the same character, preserves the absolute bound
and respects the separate reflections. Off-grid these lifts are
only used to estimate derivatives. A reciprocal shift by $2\pi m$
conjugates by the signs $\exp(2\pi i m\cdot o_i)$. Reflection of
a square keeps its half trace, so each entry with a half-integral
coordinate there vanishes at that seam by evenness and the sign
change. Opposite momenta are conjugate, with no factor of two.

For the common-link stencil the four parallel moves give
$2\sum_{j\ne i}\cos p_j$ on the diagonal. Four perpendicular
moves are the independent half steps in $i,j$, giving $d_i d_j$
where $d_i=2\cos(p_i/2)$. In a cube the parallel moves instead
give $2\cos p_i$. Thus the cube stencil is $U=dd^t-2I$.
For a double cube with long direction $i$ the end centers give
$2\cos p_i$ and the side centers of type $j$ give $d_i d_j$.
Multiplication of the two sums with opposite phases and summation
over $i$ removes the common origin. Delete $2+4+4$ returns per
normal to get $U^tU-10I=(8-4T)dd^t-6I$. Every move has sup norm
at most two, strictly below $N/2$. These formulas also count
wrapped moves on the five-site grid.

With $c=d/2$, $Z=\operatorname{diag}(X,Y,0)$, $A=2Z-TI$,
$H_h=cc^t+hA$ and $K_1=-4Tcc^t$, collecting the stencils gives

$$
 B=\rho I+4L(H_h+\epsilon K_1)+R .                              \tag{3}
$$

For example the common-link diagonal is $4(1-T+Z_{ii})$.
The constant $\rho$ contains the cube and box scalar subtractions.
At zero the symmetric vector stays an eigenvector and the reference
split $12L$ exceeds twice the error. Thus
$|\rho-1|<10^{-27}+12L+\mu S<2\cdot10^{-27}$. The Fourier error $R$
can be nonsymmetric.

## 4. A trial value instead of a root expansion

Let $f$ be the largest eigenvalue of $cc^t+2hZ$, so the top of
$H_h$ is $u_h=f-hT$. In the open square $0<X,Y<1$, the top is the
unique root above the poles of

$$
 (1-X)/(f-2hX)+(1-Y)/(f-2hY)+1/f=1 .
$$

This follows by solving for each component of the eigenvector in
terms of its projection on $c$. The left side decreases from infinity
and is at most one at three. The axial top $a_X$ is the larger
root of $a^2-(3+(2h-1)X)a+4hX=0$, by compressing to the first
coordinate and the sum of the other two. It is at most three.
Consequently $p_X=3-a_X=X(1-2h(1-2/a_X))\ge X/3$, and likewise
for $p_Y$.

Multiply one minus the secular sum by the trial variable $z$.
The increasing residual above the poles is

$$
 F(z)=z-3+T-\sum_{q=X,Y}\frac{2h q(1-q)}{z-2hq}.
$$

Take $m=hP/17$ and $z=a_X+a_Y-3+m$. Since
$X(2-X-Y)\le1$, we have $m\le Y/17$ and similarly $m\le X/17$.
Thus $z\le a_X,a_Y$. If $z$ does not exceed the largest pole,
$f\ge z$ already. Otherwise, subtract the two axial residuals at
their exact zeros. The result is

$$
 F(z)=m-\frac{2hX(1-X)(p_Y-m)}{(z-2hX)(a_X-2hX)}
       -\frac{2hY(1-Y)(p_X-m)}{(z-2hY)(a_Y-2hY)} .
$$

Each denominator is positive and at most nine. The two subtractions
total at least $(2/9)(1/3-1/17)hP=m+hP/459$. Hence $F(z)\le0$.
Continuity of the ordered top on the closed square gives
$d_*=[u_h]=[f]\ge hP/17$, without evaluating a pole on its seam.
This implies the earlier $hP/20$ bound. Directly at the double
seam the two axial tops are two and $f=\max(1,2h)$.

## 5. All three roots at a crossing

Let $u'$ denote the top of $H_h+\epsilon K_1$. The unperturbed
rank-one norm is $C_0=3-T$. Testing a top vector of $H_h$ gives
$u'\ge u_h-4\epsilon T C_0$. Conversely let $v'$ maximize the
perturbed real symmetric form. Comparison to $c/\sqrt{C_0}$
gives

$$
 (1-4\epsilon T)(C_0-|c^tv'|^2)\le 4h
$$

since $\|A\|\le2$. Testing $v'$ in $H_h$ shows
$0\le u'-u_h+4\epsilon T C_0\le32\epsilon h/(1-8\epsilon)$.
This estimate is independent of every spectral gap.

Now triangularize the **actual** $B$ by a unitary Schur change of
basis. In this basis write $B=D_0+U_0$ with real diagonal $D_0$
and strictly upper triangular $U_0$. Write $E$ for $R$ in the
same basis. The transformed reference $B-E$ is Hermitian.
Its diagonal difference from $D_0$ consists of $-E_{ii}$ and
its lower entries are $-E_{ij}$ for $i>j$. Its upper entries are
their conjugates. Its squared Frobenius distance from $D_0$ is at
most $2\|E\|_F^2$. By the Hermitian min-max principle **each**
ordered real root differs from its ordered reference value by
at most $\sqrt2\|R\|_F\le\sqrt6\,\mu S$. This compares Hermitian
matrices only, even at a repeated eigenvalue. It also recovers the
older five-radius estimate because $\sqrt6<5\sqrt3$.

In particular
$r=\rho+4Lu_h-16wTC_0+e$, with
$|e|\le\sqrt6\,\mu S+128wh/(1-8\epsilon)$.
Here $wh=\epsilon\alpha$. Section 6 checks the logarithm for
this bound as well as the differentiated one.

## 6. A local polynomial for the error and a complex disk

In the region of (2), every point of the rectangle to zero has
the same gap test for all $0\le h'\le h$. The second root of
$cc^t+2h'Z$ is at most $2h'\max(X,Y)$ by restriction to $c^\perp$.
The largest is at least $3-T$. The scalar shift leaves a gap of
at least $0.98$. This gap is in the divided matrix. The real
physical scale $4L$ has to be restored.

At a real center take complex angle increments of modulus at most
$1/10$ in both coordinates. Keep the trigonometric entries exactly.
Replace **only** $R$ by its Taylor polynomial $\widehat R$ through
degree two in each increment. This avoids assuming a uniform complex
strip for the physical error. At the center all required derivatives
of the isolated root are unchanged. Indeed resolvent inversion and
the simple-root contour formula respect reduction modulo the cubes
of both increments, as does the logarithm at a positive root.
Only evaluations at real characters are used as physical rates.

Write $b_0=0.106>e^{1/10}-1$, by the exponential series.
Each positive pure derivative of $cc^t$ at a real point has norm
at most one. Its absolute majorant has entries $1/2$ along one row
and matching column, zero elsewhere, with eigenvalues $1,-1/2,0$.
A mixed derivative has just two symmetric entries of modulus at
most $1/4$. Pure derivatives of $A$ and $T$ have norm at most
$1/2$, mixed ones vanish. Hence on the two disks

$$
 \|\Delta H_{h'}\|\le3b_0+b_0^2/4<0.321,\quad
 \|A\|<3,\qquad
 \|K_1\|\le4(2+b_0)(3+2b_0+b_0^2/4)<28.
$$

For each derivative of $R$ with both orders at most two the
Frobenius norm is at most $\sqrt3\mu S$, directly from the three
absolute row bounds. Therefore
$\|\widehat R\|\le\sqrt3(1+1/10+1/200)^2\mu S<2.12\mu S$.

Center a circle of radius $0.49$ at the **real** unperturbed top
of $H_{h'}$. For $H_{h'}+z K_1+v\widehat R/(4L)$ on the complex
disks, $0\le z\le\epsilon$, $0\le v\le1$, the resolvent there
costs at most six since
$0.49-0.321-28\epsilon-2.12\mu/4>1/6$. By continuation the
projection $Q$ has rank one and norm at most $0.49\cdot6<3$.
In direction $E$ the eigenvalue derivative is $\operatorname{tr}(QE)$.
Since $Q$ has exactly one nonzero singular value the derivative costs
at most $3\|E\|$, even off the real slice. Differentiating the projection
on the locally fixed circle bounds a second variation by
$3(0.49)6^2\|E\|\|F\|<53\|E\|\|F\|$ for directions $E,F$.
The real centers move continuously along $h'$, and locally the
contour can be kept fixed by the strict margin. Thus the same
simple root is used along the path. On the real physical grid
the separated disk contains the largest root.

At $h'=0$, the rank-one matrix $(1-4zT)cc^t$ has isolated root
$(1-4zT)C_0$ also on these disks, since the transpose is algebraic.
Subtract this increment in $z$ and integrate the mixed variation
in $z,h'$ over the parameter rectangle. Then integrate in $v$.
For the local surrogate of $r$ this gives
$$
 r=\rho+4Lu_h-16wTC_0+e,\qquad
 |e|\le 3(2.12)\mu S+4\cdot53\cdot3\cdot28\,wh .
$$
In particular the last cost is proportional to $\epsilon\alpha$,
with no division by $\alpha$.

Here and in Section 5 let $q=r-\rho$. We have $|u_h|\le3.49$ by
the contour and $0\le u_h\le3$ on the real plane by Section 4.
On the disks $|u_h-C_0|\le9h$ by integrating the first derivative.
On the whole real plane it is at most $2h$ by min-max. Thus
$|q|\le 16L$ and $|q-4LC_0|\le200 S$ using
$|T|\le2.106$, $|C_0|\le3.106$. In either calculation,

$$
 |q^2-16w C_0^2|\le 200 S(16+13)L
        +16(3.106)^2(2L\alpha+3s^2 w).
$$

The log tail costs at most $2(17L)^3$. Together these quadratic
replacement and tail costs after scaling by the powers of $\rho$
are below $10^{-29}S$. Consequently

$$
 \log r=\log\rho+4Lu_h/\rho
 -16wTC_0/\rho-8w C_0^2/\rho^2+\mathcal R .                     \tag{4}
$$

Section 5 gives $|\mathcal R|<5\cdot10^{-11}S$ on the whole real
physical plane. On each complex pair of disks the local calculation
gives $|\mathcal R|<1.3\cdot10^{-10}S$. The contrast of the two
explicit $w$ terms is
$16(1-(1/\rho-1)^2)wXY\ge15.9wXY$. Using the rate alone would
nearly double this term. The $u_h$ gain is at least
$4\alpha P/(17\rho)\ge0.235\alpha P$. Four pointwise errors
now give (1).

For (2), Cauchy applied at each center to the local surrogate gives
$|\partial_x^2\partial_y^2\mathcal R|\le
4\cdot10^4(1.3\cdot10^{-10})S$ for the real error, by the matching
derivatives. Separate evenness gives the double integral against
$(|x|-u)(|y|-v)$ from zero to the two absolute angles. Thus the
factor four cancels. Since $x^2\le\pi^2 X$, $y^2\le\pi^2 Y$,
the total error is below $0.00014SXY$ when $XY>0$.
No inverse power of a grid step appears.

As a separate check of the earlier shorter jet calculation,
at weight $1/16$ the truncated nonconstant norm is at most
$3/15+1/900<4/15$, and the error norm below $2\mu S$.
The corresponding resolvent costs at most five. The earlier
trace bounds $3(0.49)^2 5^2<19$ and $6(0.49)^2 5^3<181$
suffice for its $8\cdot10^{-10} S$ log error. Multiplying by
$100\cdot16^4$ gives less than $0.006 S$ as claimed.

## 7. Periods, seams and scope

* In the central square $0<|x|,|y|\le\pi/2$, the rectangle
  condition holds with left side at least one. Equation (2)
  gives $D>0.234SXY$, hence the previous $0.18SXY$.
  The first nonzero steps $2\pi/N$ are included for every $N\ge5$.
* For $\alpha\le48000w$, $h\le48000\epsilon<0.01$, so (2)
  holds everywhere with $XY>0$ and gives $D>9wXY$.
  This includes the earlier $1000w$ test.
* Since $2-T\le2$, (1) implies strictness for
  $P\ge8.7\cdot10^{-10}$, including the earlier $3\cdot10^{-8}$
  threshold. For $XY>0$ outside the central square, suppose first
  that just one sine square exceeds $1/2$. The other is at least
  $4/N^2$ by the sine chord bound, hence $P\ge1/N^2$.
  When both exceed $1/2$, choose an off-seam component $X$
  if possible and write $z=1-X$. For this component the angular distance
  to the seam is at least $\pi/N$ including odd periods, so
  $1/N^2\le z\le1/2$. At fixed $X$, $P$ is concave in $Y$ and
  its minimum on $[1/2,1]$ is at an endpoint. At $Y=1/2$ it
  is at least $1/8$. At $Y=1$ it is $z(1-z)$, at least
  $(1-1/N^2)/N^2$. Hence the off-seam test includes all pairs
  with $XY>0$ except the double seam through $N=33000$ since
  $(24/25)/33000^2>8.7\cdot10^{-10}$. For odd periods the double
  seam is absent. The previous $N=2800$ also follows directly
  from $1/(4N^2)\ge3\cdot10^{-8}$ there.
* At $(\pi,\pi,0)$, keep $4L d_*/\rho$ in (4). The saving is
  positive for $h\ge1/2+2.6\cdot10^{-11}$, since
  $4L(2h-1)/\rho>2\cdot10^{-10} S$. This includes the earlier
  $0.500000001$. By reflection and exchange the exact matrix is
  diagonal with equal first two entries. The first minus the third
  is $4L(2h-1+8\epsilon)+R_{11}-R_{33}$. Thus every triple crossing
  there satisfies $|h-1/2|\le4\epsilon+\mu S/(4L)<5.01\cdot10^{-12}$.
  Existence at some coupling follows from the earlier global
  audit, or by continuity between $t=s^2$ and $t=1$ using the
  bounds on $\alpha$. This does not prove a unique crossing,
  nor the sign of the energy comparison at that crossing.

All Fourier limits here use the earlier stabilization of each fixed
spatial order and the uniform summable weighted tail. Ordered roots
converge as real ordered multisets along physical grids. The limiting
symbol obeys the same estimates, including the strict numerical slack.
The pointwise bounds hold across reciprocal seams by sign conjugation.
The count of periods is a sufficient finite guarantee, with no failure
asserted at the next integer. Some thin strips and the general double
seam sign remain open. There is no change to the mixed Taylor sign,
fixed-spacing gap, positive effective mass, or centered $15/16$ bound.

The first test implementation rounded even exact rational square
roots up to a dyadic enclosure and compared the upper endpoint
with an exact axial value at the seam. The equality test failed.
The corrected program takes exact rational roots whenever possible
and retains the directed upper enclosure otherwise. The sign test
uses that an upper trial lies strictly below the top whenever the
characteristic determinant there is negative. No tolerance is used at the seam.

The finite checks use integer phase residues, a direct determinant
test at axial trial values, nonsymmetric controls and rational
budgets. Six Lean declarations check scalar steps only. Neither
these checks nor this internal audit are an external review of the
physical graph, convergence estimates or all analytic steps.
There is no microscopic TECT derivation, continuum construction,
continuum mass gap or two-particle binding conclusion.
