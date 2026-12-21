# A second proof of the Wilson two-axis sign

## 1. Decision

The [whole-plane inequality](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ad67723242a0473bf23d09326247b7098883c4a6/notes/thin-axis.md)
survives this internal adversarial audit. The zero set is exactly
the union of the two axes. We use a diagonal similarity fixed on
one axis, two symmetric bounds after that single similarity, and
two separate physical logarithms. This argument does not need the
moving geometric-mean matrix or the original tilted comparison
vector. We also check those steps directly. The targets were known,
and the earlier analytic inputs in Section 2 are shared.

Use the Euclidean four-dimensional dynamical SU(2) Wilson model.
Keep $0<s\le2^{-62}$ and $0<t\le13/10$, fixed positive spatial
spacing $\ell$ and time step $a$, two-sided stationary time with
reflection at zero, and periodic spatial cubes of side $N\ge5$
or the physical thermodynamic symbol. Use the gauge invariant row
with probability Haar measure, all representations and no gauge
fixing. Take principal angles $x,y$ on any two different axes
with the third component zero. At finite volume only grid angles
are physical. Let $E(x,y)$ be the least energy on the vacuum
complement at momentum $(x,y,0)/\ell$. Write
$$
 \mathcal D=a(E(x,0)+E(0,y)-E(0,0)-E(x,y)),\quad
 X=\sin^2(x/2),\quad Y=\sin^2(y/2),
 \quad T=X+Y,\quad R=2-T,\quad w=(s/4)^8 .
$$
With $\alpha,L,h$ defined below, we obtain
$$
 \boxed{\mathcal D>XY(15w+0.22\alpha R)\quad (XY>0).}           \tag{1}
$$
Exactly at $XY=0$ the two increments cancel. After ordering
$X\le Y$, we also obtain
$$
 \boxed{\mathcal D>0.34 LX\quad
 (0<X\le10^{-5},\ Y\ge2/3,\ h\ge1/2).}                         \tag{2}
$$
The corresponding original coefficients were $0.20$ and $0.29$.
The improvement in (1) multiplies $R$ and therefore vanishes at
the exact double seam. The margins are not claimed to be optimal.

## 2. Inputs and normalization

For the spatial plaquette half traces $P_f$ use $M=\exp(s\sum_f P_f/2)$
and $K=M A_t M$, with normalized temporal product kernels proportional
to $\exp(t X_e\cdot Y_e)$ on quaternions. With $\Omega$ the Haar-unit
positive Perron vector, the stationary one-step kernel is
$K(U,V)\Omega(V)/(\lambda_0(K)\Omega(U))$ against Haar measure.
In the stationary two-point function the factors telescope. Multiplying
both functions by $\Omega$ gives the matrix element of
$(K/\lambda_0(K))^n$ at time $na$. Subtracting the mean projects
away precisely the vacuum. This checks the clock and denominator
before any three-dimensional matrix comparison.

Put $k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$ for the modified
Bessel functions, and
$$
 \alpha={s^2\over16}\left({v\over1-v}+{3vj\over1-vj}
                         -{4v^2\over1-v^2}\right),\quad
 L=\alpha+(s/4)^4(1-5s^2/12+5s^4/48)+8w,
 \quad h=\alpha/L,\quad \epsilon=w/L,\quad S=\alpha+w.
$$
We use the [weighted Fourier estimate](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ad67723242a0473bf23d09326247b7098883c4a6/notes/mixed-audit.md),
the [two-axis estimates](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ad67723242a0473bf23d09326247b7098883c4a6/notes/two-axis-audit.md)
and the [seam neighborhood estimate](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ad67723242a0473bf23d09326247b7098883c4a6/notes/near-audit.md).
In particular $t^2s^2/600\le\alpha\le t^2s^2/48$, $0<h<1$,
$S\le L<10^{-37}$, $\epsilon<10^{-75}$. For $c=\sqrt{1-X}$,
$u=\sqrt{1-Y}$, $U=(c,u,1)^t$, $Z=\operatorname{diag}(X,Y,0)$,
the actual centered graph in face-center coordinates is
$$
 B=\rho I+4LF,\quad F=UU^t+h(2Z-TI)+G,\quad
 G=-4\epsilon T UU^t+W .
$$
The scalar $\rho$ is common to all four angles. Each absolute row
sum of Fourier coefficients of $W$, including all columns and
weighted by $\max(1,\|\Delta\|_\infty^4)$ at displacement $\Delta$,
is at most $\mu S/(4L)$ with $\mu=2\cdot10^{-11}$. All three
physical roots of $B$ are real in $[l,b]=[127/128,129/128]$.
They are the upper three centered rates divided by $k^4$. All
remaining centered rates are at most $73k^4/128$.

Write $\lambda_0^F,\lambda_x,\lambda_y,\lambda$ for the spectral
abscissae of $F$ at zero, the two axes and the joint point,
respectively. Denote their images under $z\mapsto\rho+4Lz$ by
$o,r_x,r_y,r$. Since $E(x,y)=-\log(k^4r)/a$, we have
$$
 \mathcal D=\log(o/r_x)-\log(r_y/r).
$$
The stationary construction and limiting spectral identification are
used at their original scope. No static overlap assumption replaces a
transition rate.

## 3. Balance once, including at a vanishing half angle

Take $0\le X\le C=10^{-5}$ and any $Y$. Put $d=10^{-8}$.
Let $m_{ij}=u$ for an off-diagonal involving index 2 and one otherwise.
With $o_i=({\bf1}-e_i)/2$ a center offset, the displacement
$n+o_j-o_i$ has a half-integer second component precisely for
the marked off-diagonals. The two character factors $N^{-3/2}$
cancel the sum of origins. Average the shortest representatives
at ties independently in every coordinate. Their characters agree
on the grid, including half-integer ties for odd periods. The
permutation and reflection symmetries of the row pass to the graph,
with reciprocal shifts conjugating by offset signs. Each coordinate
can thus be paired with its negative separately, producing cosines.

For an odd integer $j'$ the bound
$|\cos(j'y/2)|\le |j'|u$ follows by taking the sine multiple
at distance $\pi-|y|$ from the seam. The change of a first cosine
is at most $\Delta_1^2 x^2/2\le\pi^2\Delta_1^2 X/2$. Together
these cost at most ten times the fourth weight after retaining
$m_{ij}$, including integer frequencies. For $TUU^t$, the
first-coordinate change costs at most $3Xm_{ij}$ by $1-c\le X$.
It follows that
$$
 |G_{ij}(x,y)|\le d m_{ij},\qquad
 |G_{ij}(x,y)-G_{ij}(0,y)|\le d X m_{ij}.                       \tag{3}
$$
Indeed $4\mu/4+8\epsilon<d$ and $10\mu/4+12\epsilon<d$.
All off-diagonals of $F$ are nonnegative.

At $x=0$, exchange of indices 1 and 3 yields the form
$$
 F_y=\begin{pmatrix}A&uB&D\\uC_1&H&uC_1\\D&uB&A\end{pmatrix}
 \quad\text{with}\quad |B-1|, |C_1-1|\le d .
$$
At $u=0$ the four marked entries vanish by (3) and we set
$B=C_1=1$ directly. Set $s_*=\sqrt{C_1/B}$, $P=\operatorname{diag}(1,s_*,1)$.
Then $J_y=P^{-1}F_yP$ is symmetric with unchanged spectrum including
multiplicities. Both $s_*$ and its reciprocal are within $2d$ of one.
Only numbers bounded away from zero have been used in this ratio.
Keep $P$ fixed as $x$ moves. No division by $u$ is needed in an
error bound, and no band separation is used.

Define the symmetric matrix
$$
 V(u)=\begin{pmatrix}h-1&-u/2&-1/2\\-u/2&-h&0\\-1/2&0&-h\end{pmatrix}.
$$
Since $|c-1+X/2|=X^2/(2(1+c)^2)\le CX$, the unscaled change
$F(x,y)-F_y-XV(u)$ has entries bounded by $(C+d)X$ in modulus.
The change after similarity differs from $XV(u)$ entrywise by
at most $[(1+2d)(C+d)+2d]X\le(C+6d)X$.

In $P^{-1}F(x,y)P$ replace each opposite off-diagonal pair by
its smaller member to get $H_-$, or by its larger to get $H_+$.
After a common scalar shift these are nonnegative matrices bounding
the shifted graph entrywise. The order of powers and the spectral
radius formula, followed by removal of the shift, give
$$
 \lambda_{\max}(H_-)\le\lambda\le\lambda_{\max}(H_+),\qquad
 \|H_\pm-J_y-XV(u)\|_2\le3(C+6d)X<10^{-4}X                    \tag{4}
$$
for $X>0$, with exact equality of the matrices at zero. For the
norm use the symmetric row bound. A fixed error at the axis,
even if very small, would invalidate the relative comparison.

## 4. Two different loss estimates

Assume (2)'s angle and coupling conditions. Put $\gamma=1+h/3$
and $\eta=0.001$.

**Small momentum alone.** Apply (4) with $y=0$. At the origin the
common off-diagonal $g$ satisfies $g\ge1-d$. With
$e=(1,1,1)^t/\sqrt3$, the origin matrix is
$\lambda_0^F I-3g(I-ee^t)$ by permutation symmetry. In particular
$e^tV(1)e=-\gamma$ and $\|V(1)\|_2\le2$. For any real unit
vector $z=\xi e+v$ with $v\perp e$, write $r_*=\|v\|$.
The quadratic form of the upper matrix relative to the origin
top is bounded by
$$
 -\gamma X-\{3g-(2+\gamma)X\}r_*^2+4X r_*+10^{-4}X
 \le -\gamma X+2X^2+10^{-4}X .
$$
Here the brace exceeds two and the last inequality completes a
square. Thus
$$
 \lambda_0^F-\lambda_x\ge(\gamma-\eta)X .                      \tag{5}
$$
This proof takes the supremum over all directions, without choosing
the shifted maximizing vector.

**Small increment at large momentum.** A top unit vector of $J_y$
can be chosen nonnegative by taking absolute values in its quadratic
form. Adding its image under the first-third exchange and normalizing
gives another top vector $(A_1,A_2,A_1)^t$, $2A_1^2+A_2^2=1$.
Multiplicity causes no cancellation because both vectors are
nonnegative. This includes the case $u=0$ with either the isolated
coordinate or the pair active. Use this vector in the lower matrix of
(4). Its loss to first order is
$2A_1^2+uA_1 A_2+h A_2^2$. Subtracting from $\gamma$ leaves
$$
 t_* A_1^2+(1-t_*)A_2^2-uA_1 A_2,\qquad t_*=2h/3.
$$
This exceeds $0.09(2A_1^2+A_2^2)$. Indeed subtract the latter
form. The first diagonal is positive. For $u^2\le1/3$ the
determinant is bounded below by
$$
 (t_*-0.18)(1-t_*-0.09)-1/12\ge229/45000
$$
by concavity on $[1/3,2/3]$ and endpoint evaluation. It follows
that
$$
 \lambda_y-\lambda\le(\gamma-0.09+\eta)X .                     \tag{6}
$$
Only the comparison matrices receive a symmetric variational test.

**Change of logarithm.** The reference has row sums at most
three by $2Z_{ii}-T\le1-U_i^2$ and diagonal entries at least
$-2$. At all four angles (3) bounds the error row by $3d$.
Thus each abscissa lies in $[-2-3d,3+3d]$, by the diagonal
lower and row upper estimates after a common nonnegative shift.
The four divided rates are within $4L(5+6d)<30L$ of each other.

Apply the scalar mean value theorem separately to $\log(o/r_x)$
and $\log(r_y/r)$. Let $\xi_1,\xi_2$ be the corresponding
intermediate divided rates (use the common endpoint at equality).
Both belong to $[l,b]$ and $|\xi_1-\xi_2|<30L$. By (5) and (6),
$$
 {\mathcal D\over4LX}
 \ge {\gamma-\eta\over\xi_1}-{\gamma-0.09+\eta\over\xi_2}
 = {0.09-2\eta\over\xi_2}
   +(\gamma-\eta)(1/\xi_1-1/\xi_2)
 \ge {0.088\over b}-{4\over3}{30L\over l^2}>0.085.
$$
This proves (2). Either sign for the loss in (6) is permitted.
The small comparison is uniform all the way to a tie because it
never uses an inverse difference of roots.

## 5. A different partition of the plane

Let $P_*=XYR$ and assume $0<X\le Y\le1$ by exchange.
The earlier two-axis audit gives
$$
 \mathcal D>0.235\alpha P_*+15.9wXY-2\cdot10^{-10}S,
$$
and under $3-X-Y-2hY\ge0.98$ it also gives
$$
 \mathcal D>XY(0.235\alpha R+15.9w-0.00014S).
$$
Here $0.00014$ bounds the mixed error after integration, since
$10^4\pi^4(1.3\cdot10^{-10})<0.00014$. The factor four in the
mixed second derivative cancels the two integrations of the linear
weights. The term proportional to $w$ already includes the quadratic
log correction. We use these results as inequalities for the
logarithm, not for a rate product.

1. If $R\le10^{-4}$ use the previously audited
   $\mathcal D>15w+0.22\alpha R$ and $XY\le1$.
2. Otherwise, if $P_*\ge2\cdot10^{-8}$, the absolute error costs
   at most $0.01$ in the coefficient of $\alpha P_*$ and at most
   $0.02$ in the coefficient of $wXY$ since $R\le2$.
3. In the remaining case $XY<0.0002$ and
   $R=1-XY+(1-X)(1-Y)>0.999$. The second inequality above
   gives (1) whenever its central condition holds.
4. If that condition fails then $X+(1+2h)Y>2.02$, so $Y>1/2$
   by $X\le Y$ and $h\le1$. Hence
   $X<4\cdot10^{-8}/0.999<10^{-5}$. Either $Y\le2/3$ or
   $h\le1/2$ would give $X+(1+2h)Y\le2.00001$. We are in
   (2). Since $Y\le1$, $R\le4/3$, $\alpha\le L$ and
   $w/L<10^{-75}$, $0.22(4/3)+15\cdot10^{-75}<0.34$
   finishes the proof.

At $XY=0$ the cancellation follows directly from the definition.
Since $w>0$ at every allowed coupling there are no other zeros.
At fixed couplings the same argument applies directly to the
limiting graph by the inherited coefficient stabilization, summable
weighted remainder and physical ordered-root identification.
We do not pass strictness by a bare limit of strict inequalities.
The argument needs no interpolation of an odd torus at a missing
physical seam. No derivative at a crossing or uniform positive
margin as the couplings vanish follows from (1).

## 6. Attacks on the original route

**Moving geometric mean.** For the original matrix with opposite
entries replaced by their geometric mean, every one-cycle and
two-cycle term in the determinant is unchanged. The difference
of the two characteristic polynomials, original minus symmetric,
is $-(\sqrt P-\sqrt Q)^2$ with $P,Q$ the two directed three-cycle
products. Their equality on the axis is also a consequence of the
diagonal similarity in Section 3. The monic polynomial at the
symmetric top is nonpositive, certifying the original lower
comparison even if some entries are zero. To verify the original
increment, first remove the factor $m_{ij}$ in (3) when positive.
The remaining two entries are within $d$ of the same number,
either $1$ or $c$. Along the segment between their endpoint pairs
the common number is at least $1-C$. Each derivative of the mean
is within $2d$ of $1/2$ by the two square-root ratio bounds.
The error relative to the common increment is therefore at most
$10dX$. If $m_{ij}=0$ the entries are exactly zero instead.
This reproduces the claimed row estimate $3(C+10d)X<0.001X$.

**Tilt and product.** For the original positive vector
$(1+qX,1,1)^t$ with $q=2h/3-1/2$, the linear row coefficients
at $g=1$ are $h-2-2q$ and $-h-1/2+q$, both $-\gamma$.
Since $|q|\le1/6$, the sum of the coefficient, quadratic and
row errors after removing $X$ is at most
$$
 2d/6+(2+4/3)C/6+3(C+d)(1+C/6)<0.001(1-C/6).
$$
The original joint slack of $0.08$ follows from the stronger form
in Section 4. With the original constants,
$$
 or-r_xr_y=r_y(o-r_x)-o(r_y-r)
 \ge 4LX(0.078l-30L(4/3))>0.29 b^2 LX.
$$
Integrating the reciprocal between these two positive products
gives the original strip bound. The alternative partition in
Section 5 also recovers the original whole-plane coefficient from
$0.20(4/3)+15\cdot10^{-75}<0.29$ alone.

**A false shortcut.** Consider the synthetic matrix
$$
 \begin{pmatrix}0&4&1\\1&0&1\\1&4&0\end{pmatrix}.
$$
It has the correct exchange symmetry. Its top is
$(1+\sqrt{33})/2$ by the symmetric and antisymmetric directions
of the exchange. Taking the entrywise minimum before balancing
would give only 2. Using the quadratic form of the original matrix
at the constant unit vector gives 4, too large for a lower bound.
Neither shortcut can replace the axial match. This is a test of
reasoning, not a Wilson counterexample.

The rational controls include exact polynomial evaluations, a
reducible top tie, nonzero asymmetric perturbations, reciprocal
ties, zero factors and routing boundaries. The first proof needs
no correction. The six Lean declarations cover scalar implications
only. This internal second derivation shares the prior physical
graph, analytic coefficient bounds and earlier central and seam
comparisons. External mathematical review remains open.
The result covers increments from zero within coordinate planes
at fixed spacing. It implies neither a general base-momentum
inequality nor three-axis subadditivity, two-particle binding,
microscopic TECT emergence or a continuum Yang-Mills gap.
