# A uniform Wilson energy inequality near the double seam

## 1. Result and scope

The [seam audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/4d1b20841612cefec003110b7d542dca9675b457/notes/seam-audit.md)
bounds the exact physical product at a multiple eigenvalue.
Here we extend the sign to a neighborhood of fixed size, including
departures on just one axis. At an actual triple crossing the
additional lower bound is linear in the size of the departure.

Use dynamical four-dimensional Euclidean SU(2) Wilson links on
periodic spatial cubes with $N\ge5$, or the thermodynamic symbol.
Keep $0<s\le2^{-62}$, $0<t\le13/10$ and both spacings $a,\ell$
positive and fixed. Use stationary two-sided time, reflection at
zero, the full gauge invariant row with product probability Haar
measure, no spin cutoff and no gauge fixing. Physical time is $na$.
Take dimensionless principal angles $x,y$ in any two coordinate
directions, with third component zero. Physical momentum is
$(x,y,0)/\ell$. At finite volume use only physical grid angles.

Let $E$ denote the lowest centered energy at the indicated
momentum. Define
$$
 \mathcal D=a\{E(x,0)+E(0,y)-E(0,0)-E(x,y)\},
 \quad X=\sin^2(x/2),\quad Y=\sin^2(y/2),
$$
$$
 p=1-X,\quad q=1-Y,\quad R=p+q,\quad w=(s/4)^8 .
$$
With the positive shared-link coefficient $\alpha$ of Section 2,
our bounds are
$$
 \boxed{\mathcal D>8w+\alpha R/10\quad (R\le10^{-4})},       \tag{1}
$$
$$
 \boxed{\mathcal D>2w+\alpha R/20\quad (XY\ge1/4)} .          \tag{2}
$$
In particular (2) covers both $|x|,|y|\ge\pi/2$. The smaller
neighborhood includes every point of Euclidean angular distance
at most $0.02$ from the double seam, since
$R=\sum_{v=x,y}\sin^2((\pi-|v|)/2)$. It also satisfies
$R\ge\sum_{v=x,y}(\pi-|v|)^2/\pi^2$.

If the three divided rates at the double seam coincide **at
the same parameters and volume**, there is the additional bound
$$
 \boxed{\mathcal D>75w+3L\sqrt R\quad(R\le10^{-4})}.          \tag{3}
$$
Here $L$ is defined below. This assertion is for even $N$ or
the infinite-volume symbol. An odd grid has no exact seam.
The estimate is a lower bound on the saving, without a claim
of an exact slope in every direction. At the exact seam retain
all earlier product bounds, including the sharper constants of
the audit. No assertion is made of a positive constant uniform
as the couplings approach zero.

## 2. Physical rates and imported estimates

For spatial plaquette half traces $P_f$ set
$M=\exp(s\sum_f P_f/2)$ and $K=M A_t M$, where $A_t$ is the
product of normalized temporal kernels proportional to
$\exp(t X_e\cdot Y_e)$ on unit quaternions. If $\Omega$ is the
positive Haar-unit Perron vector, use $K/\lambda_0(K)$ on
$\Omega^\perp$. Indeed the normalized action of $MKM^{-1}$
with constant functional $l$ and fixed density $v$ of unit
constant entry has derivative
$(I-vl)MKM^{-1}/\lambda_0(K)$. Undoing $M$ and choosing
the orthogonal representative removes precisely the term
along the vacuum. The square-coordinate graph $B$ represents
the three upper centered rates divided by $k^4$, with
$k=I_2(t)/I_1(t)$. Its roots at physical angles are real and
belong to $[l_0,l_1]=[127/128,129/128]$, with the remaining
centered rates at most $73k^4/128$. We use this physical
identification and the following quantitative inputs of the
[two-axis audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/4d1b20841612cefec003110b7d542dca9675b457/notes/two-axis-audit.md)
and [mixed coefficient audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/4d1b20841612cefec003110b7d542dca9675b457/notes/mixed-audit.md).

Let $o,r_x,r_y,r$ denote the largest divided roots at the origin,
the two axial arguments and the joint argument. Then
$$
 D=or-r_x r_y,\qquad \mathcal D=\log(or/(r_x r_y)).
$$
The actual product difference is $k^8D$ and
$\mathcal D\ge D/l_1^2$ when $D>0$. The conversion follows
from integrating $1/v$ between the two products. We never
change the time step.

For $v=k^2$, $j=I_3(t)/I_1(t)$, set
$$
 \alpha=\frac{s^2}{16}\left(\frac v{1-v}
      +\frac{3vj}{1-vj}-\frac{4v^2}{1-v^2}\right),\quad
 \beta=(s/4)^4,\quad \beta_8=\beta(1-5s^2/12+5s^4/48),
$$
$$
 L=\alpha+\beta_8+8w,\quad h=\alpha/L,\quad
 \epsilon=w/L,\quad S=\alpha+w.
$$
We use $t^2s^2/600\le\alpha\le t^2s^2/48$,
$0<h<1$, $L<10^{-37}$, $\epsilon<10^{-75}$ and
$L^2\le 2L\alpha+(1+3s^2)w$ by expanding the square.
Use also the previously established absolute estimate
$$
 \mathcal D>0.235\alpha XY R+15.9 wXY-2\cdot10^{-10}S .        \tag{4}
$$
When $XY\ge1/4$ and $R\ge10^{-4}$ this proves (2) because
$0.235/4-2\cdot10^{-6}>1/20$. For $R\le10^{-4}$,
$XY\ge1-R$. If $\alpha\le48000w$, (4) already gives
$\mathcal D>9w+\alpha R/10$. It remains to prove (1) for
$\alpha>48000w$, where a fixed absolute error of order
$10^{-10}\alpha$ could exceed the signal for arbitrarily
small $R$. The remainder of the argument treats this regime.

## 3. Signs and increments in the three-component graph

For general angles put $U=(\cos(x/2),\cos(y/2),1)^T$,
$T=X+Y$ and $Z=\operatorname{diag}(X,Y,0)$. We use the
Fourier graph in actual face-center coordinates:
$$
 B=\rho I+4L F,\qquad
 F=UU^T+h(2Z-TI)+G,\qquad
 G=-4\epsilon T UU^T+W .                                    \tag{5}
$$
The scalar $\rho$ is common to all four momenta. For each row
the sum of absolute Fourier coefficients of $W$ over columns
and displacements $\delta$, weighted by
$\max(1,\|\delta\|_\infty^4)$, is at most
$\mu S/(4L)$ with $\mu=2\cdot10^{-11}$. This is precisely the
earlier error after the equal-face scalar and the shared-link,
cube and two-cube terms have been removed. No symmetry of $W$
under matrix transposition is assumed.

The displacements for entry $i,j$ have the form
$n+(e_i-e_j)/2$. The two character factors $N^{-3/2}$ cancel
the sum over the first origin. Retain the shortest lifts, averaging
independently at ties, including half-integral ties at odd period.
Every lift gives the same grid character. Individual reflections
preserve each normal, so we can use products of cosines in each
entry. A reciprocal shift conjugates by the signs of the center
offsets. Thus the principal representatives used here preserve
the spectrum at a seam and also at opposite momenta.

Set $\eta=10^{-3}$, $\delta_0=\eta/5$. The following bounds apply:
$$
 |G_{ij}|\le\delta_0 h,\qquad
 |G_{ij}|\le\delta_0 h U_iU_j\quad(i\ne j).                   \tag{6}
$$
For a half-integral frequency $m$,
$|\cos(m x)|\le2|m|\cos(x/2)$ by the integer sine multiple
inequality applied to the distance from $\pi$. Taking both
half factors costs at most four times the weight. Write
$e_*=\mu(1+1/48000)/4$. Then $8/48000+4e_*<\delta_0$
proves (6). In particular all off-diagonal entries of $F$ are
nonnegative, even for the nonsymmetric error. Changing lifts
or deleting an inactive component without the reciprocal signs
could destroy this property.

For the joint point use $a_1=\sqrt p$, $a_2=\sqrt q$ and
$U=(a_1,a_2,1)^T$. Each diagonal $G_{ii}$ differs from its
value at $(\pi,\pi)$ by at most $\eta h R$. On the $x$ axis
each entry of the last two by two block of $G$ differs from
its value at $(\pi,0)$ by at most $\eta h p$. The corresponding
statement holds on the other axis by permutation. Indeed the
frequencies in the changing variables are integers in these
entries, and
$$
 |\cos(m x)-\cos(m\pi)|\le 2m^2\sin^2((\pi-|x|)/2)=2m^2p .
$$
Telescope the products for two axes. In the explicit box term
the change of $T$ costs at most $R$, and that of a diagonal
$U_i^2$ at most $R$, with $T\le2$. Thus $12/48000+5e_*<\eta$
suffices. All these estimates hold for the auxiliary lifted
polynomial as well.

A real matrix with nonnegative off-diagonal entries has a real
largest spectral abscissa by shifting by a scalar to obtain a
nonnegative matrix. For $v\ge0$, $v\ne0$, $Fv\ge z v$ implies
that the abscissa is at least $z$ by iteration after a sufficiently
large shift. For $v>0$, $Fv\le z v$ implies an upper bound by
the row norm after diagonal conjugation. At physical angles the
abscissa gives the largest divided root after undoing (5).
This uses order on three-component vectors only. There is no
claim that the excited eigenfunction is positive in the Haar row.

## 4. The large shared contribution

Use $R\le10^{-4}$ throughout. Suppose $h>13/25$. In the units
of $F$, the zero symmetric value is at least $3-3\delta_0$.
At the joint point the first diagonal of the reference is
$(1-h)p+h q\ge0$. Hence the top is at least $-\delta_0$
by the diagonal lower bound. At the $x$ axis the isolated
reference row sum is $h+(1-h)p+2\sqrt p$, and either other
sum is $2-h+hp+\sqrt p$. Both are at most
$2-h+p+2\sqrt p$. Add $3\delta_0$ for the error and apply
the upper comparison with the all-ones vector. Use the same
bound with $q$ at the other axis. This estimate does not
choose the axial winner. Consequently
$$
 \frac{o+r-r_x-r_y}{4L}
 \ge 2h-1-2\sqrt{2R}-R-10\delta_0>0.006 .
$$
All four abscissae in (5) have modulus below $3.01$:
the reference has row sums at most three by
$2Z_{ii}-T\le Z_{ii}=1-U_i^2$ and
$U_i^2+2U_i+(1-U_i^2)\le3$, and diagonals at least $-2$.
Thus $|o-r_i|<30L$. Using
$D=o(o+r-r_x-r_y)-(o-r_x)(o-r_y)$ yields $D>0.02L$,
which proves (1). The original trial budget used a loose
absolute error and failed its numerical check. The direct
absolute bound (6) uses the exact half-angle factor and
the smaller constant $\delta_0$ separately from $\eta$.

## 5. Preserve the third seam entry even when it loses

Let $h\le13/25$. Then $t\le2s$ because $t>2s$ would imply
$\alpha>1.7\beta$ and $\beta_8+8w<1.01\beta$.
Use $A$ for the last-pair symmetric value of **$B$** at
$(\pi,0)$ and $C$ for its third diagonal at $(\pi,\pi)$.
Use $A_F,C_F$ for the corresponding entries of **$F$**.
At the axial seam the symmetric value wins by exchange
and (6), since $2-h$ exceeds $h$ by at least $0.96$.
At the double seam keep the diagonal $(d,d,C)$ and do
not replace $C$ by the winner in the baseline.
The earlier seam audit, after removing $o(d-C)_+$, gives
$$
 oC-A^2>(16-5\cdot10^{-10})w,\qquad o>A>0                     \tag{7}
$$
at even period and in the limit. In particular the first
estimate still applies when $C$ is strictly below $d$.
The second follows also from the zero and axial row sums.

For odd periods $A,C$ here are interpolation values only.
A physical point of the inner region then requires
$\sqrt R\ge\sin(\pi/(2N))\ge1/N$, so $N\ge100$.
By the [localization and stabilization result](https://github.com/TECT-OpenPhysics/TECT-YM/blob/4d1b20841612cefec003110b7d542dca9675b457/notes/curvature-audit.md),
orders $j\le12$ agree exactly with a sufficiently large even
torus, including in their lifted Fourier sums, since $N>2(j+1)$.
For each of $o,A,C$ the remaining difference is at most
$$
 2(28/251)Q^{13}/(1-Q)<10^{-18}w,\qquad Q=2^{17}s.
$$
The ratio to $w$ increases up to $s=2^{-62}$.
Only fixed rows are used in this comparison. Each value has
modulus below two and the product difference changes by at
most $8\cdot10^{-18}w$. The comparison $o>A>0$ also follows
directly from (5), (6) and the physical zero root. In all cases
$$
 oC-A^2>15.9w .                                               \tag{8}
$$
This transfer does not assign a physical state to any missing
grid point.

## 6. Two polynomial comparison vectors

Define
$$
 b_-=1+1.70h+2h^2,\qquad b_+=1+1.15h+2h^2,\qquad
 m=b_++1.10h,\qquad n=m+0.35h .
$$
The subscripts label lower and upper comparisons for different
momenta. For $0\le h\le13/25$ we have $b_-<2.5$, $b_+<2.2$,
$m<3$ and
$$
 1-b_-(1-2h)\ge0.30h,\qquad b_+(1-h)-1\ge0.05h .
$$
The first left side is $0.30h+1.4h^2+4h^3$. In the second,
factor out $h$ and minimize the concave quadratic
$0.15+0.85h-2h^2$ at the endpoints. These are polynomial
inequalities across $h=1/2$.

**Joint lower bound.** Take
$v_-=(b_-\sqrt p,b_-\sqrt q,1)^T$ and
$\lambda_-=C_F+nR$. In row three, the excess of $Fv_-$
above $C_F$ is at least
$$
 (h-\eta h+b_-(1-\eta h))R\ge nR ,
$$
since $b_-+h-n=0.10h$. In the first row the leading diagonal
is $(1-h)p+hq$, and the off-diagonal entries contain
$\sqrt{pq}$ and $\sqrt p$. After factoring $\sqrt p$
the lower residual against $\lambda_-v_-$ is at least
$$
 1-b_-(1-2h)-\eta h
 -b_-\{2\delta_0 h+(n-1+h)R+\eta h R\}\ge0.
$$
Indeed $C_F\le1-2h+\delta_0 h$ and
$n-1+h=(3.60+2h)h<5h$ for positive $h$.
The second row exchanges $p,q$. If a factor vanishes its row
is exactly satisfied. In particular the $\sqrt{pq}$ term
is retained, as are the two couplings to the third component.
The resulting bound is $r\ge C+4LnR$.

**Axial upper bound.** Take $v_+=(b_+\sqrt p,1,1)^T$,
$\lambda_+=A_F+mp$ at $(x,0)$. The last two rows are bounded
above by
$$
 A_F+(h+2\eta h+b_+(1+\eta h))p\le\lambda_+ .
$$
The first-row residual for $\lambda_+v_+-Fv_+$, after
factoring $\sqrt p$, is at least
$$
 b_+\{2-2h-3\delta_0 h+(m-1+h)p\}-2(1+\eta h)\ge0.
$$
Here $m-1+h\ge0$ and the second polynomial inequality provides
$0.10h$ before charging the errors. If $p=0$, use the exact
axial value established in Section 5, since the upper comparison
then has a zero component. Thus $r_x\le A+4Lmp$, and similarly
$r_y\le A+4Lmq$.

**Recover the rate product.** The axial upper bounds are positive.
Multiplication gives
$$
 D\ge oC-A^2+4L\{0.35oh+(o-A)m\}R-16L^2m^2pq .
$$
Use $4pq\le R^2$ and
$L^2/\alpha\le2L+(1+3s^2)/48000<3/48000$.
The last cost is at most $36L^2R^2$. Hence
$$
 D>15.9w+1.3\alpha R,\qquad \mathcal D>15w+\alpha R .
$$
This proves (1) in the remaining case. The absolute estimate (4)
and the inner result together give (2). No ratio involving
$d-C$ or an axial splitting was taken.

## 7. Linear bound at a triple crossing

At a triple crossing (5) at the seam has first reference
diagonal zero and third reference diagonal $1-2h$.
The general weighted bound on $G$ gives
$|1-2h|\le 8\epsilon+2\mu S/(4L)$ there. Consequently
$\alpha>48000w$ and $h\le13/25$. The preceding axial
estimates apply. At $R=0$ use the stronger exact seam result.
For $R>0$ use the unit direction $(a_1,a_2)/\sqrt R$ to form
$$
 v_*=(a_1/\sqrt R,a_2/\sqrt R,1)^T .
$$
At the seam all three true diagonal entries equal $C_F$.
Each diagonal at the joint point is at least $C_F-\eta h R$:
the reference changes by $(1-h)p+hq$, its exchange and $hR$.
The two links to the last component supply at least
$(1-\eta h)\sqrt R$ times each respective coordinate of
$v_*$, including the third by $p+q=R$. The remaining pair
coupling is nonnegative. Thus
$$
 Fv_*\ge (C_F+0.95\sqrt R)v_* .
$$
The normalization by $\sqrt R$ only specifies a direction.
Equivalently multiply the vector by $\sqrt R$ before comparison.
The case of a vanishing departure along either single axis
is included. In physical graph units this gives
$$
 D\ge oC-A^2+4L\{0.95o\sqrt R-AmR-4Lm^2pq\}
    \ge oC-A^2+3.5L\sqrt R .
$$
Use $m<3$, $\sqrt R\le0.01$, $l_0\le o,A\le l_1$ and
$L<10^{-37}$. The audited crossing estimate
$oC-A^2>(80-6\cdot10^{-10})w$ now proves (3).
All bounds have slack in the thermodynamic limit by the
physical root convergence and coefficient stabilization.
For a crossing of the limiting symbol the same proof uses
the limiting diagonal equality directly. No convergence of
individual eigenvectors or of exact finite crossing locations
is needed.

## 8. Tests and remaining boundary

The first rational budget check tried to majorize the
large-$h$ loss by $2(1.42)/100+10^{-4}+7\eta<0.034$.
This fails since the left side is $0.0355$. We separated
the absolute bound from the increment bound and verified
$2(1.42)/100+2\cdot10^{-4}+10\delta_0<0.034$.
This even allows twice the needed $R$ cost. The failure was
in a proposed sufficient estimate, with no sign reversal.
The program checks exact inequalities on 777 joint trials,
1554 axial trials and 26 rational radial directions, including
vanishing components and nonsymmetric changes. It tests
60678 phase residues. These synthetic controls supplement
the uniform argument. The six Lean results check only scalar
identities and inequalities. The earlier analytic estimates
and the new argument await independent mathematical review.

This extension preserves the centered $15/16$ contraction,
fixed-spacing threshold and effective mass. The remaining
unclassified thin regions can occur near an axis with the
other component large. We have not determined a largest
neighborhood or established a sign over the entire plane.
The statement concerns one centered excitation at four
momenta. It makes no inference about two-particle binding,
microscopic TECT emergence, a continuum limit or a continuum
Yang-Mills mass gap.
