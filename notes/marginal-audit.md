# Auditing the energy cost of an additional momentum component

## 1. Question and result

The [marginal comparison](https://github.com/TECT-OpenPhysics/TECT-YM/blob/12a6227ab5b9d611e9ca4c0f1731808cb8cd147d/notes/third-axis.md)
has a known target. We rederive it using a trial spectral parameter,
a direct diagonal change of coordinates on one active block, and
two symmetric determinant tests. This is an internal audit with
shared analytic inputs. We find no sign reversal or extra equality.
We also obtain a stronger estimate, exploratory beyond the target.

Use the four-dimensional Euclidean dynamical SU(2) Wilson model.
The full gauge-invariant row uses product probability Haar measure,
all representations, no gauge fixing, periodic spatial side $N\ge5$
and two-sided stationary time reflected at zero. Keep spacings
$\ell,a>0$, $\hbar=1$, spatial coupling $0<s\le2^{-62}$ and
temporal coupling $0<t\le13/10$ fixed. For principal angles
$p=(x,y,z)$ use physical grid momenta $p/\ell$ and the limiting
thermodynamic symbol. Write $E$ for the least centered energy,
$A=(x,y,0)$, $B=(0,0,z)$, $[f]=f(p)+f(0)-f(A)-f(B)$, and put
$$
 (X,Y,Z)=(\sin^2(x/2),\sin^2(y/2),\sin^2(z/2)),\quad U=X+Y,
 \quad P=ZU,\quad Q=ZX(2-Z-X)+ZY(2-Z-Y),\quad w=(s/4)^8 .
$$
For every choice of the added axis we get
$$
 \boxed{D=-a[E]>15wP+0.07\alpha Q\quad(P>0)}.                 \tag{1}
$$
The target was $D>10wP$. At $P=0$ the four terms cancel in pairs.
The bound is uniform in volume. It tends to zero at the equality
sets. No label for an individual eigenstate is carried through
a crossing. The sign of $E(p)-E(A)$ on its own is a different
question.

### Physical normalization

Write $M=\exp(s\sum_f P_f/2)$ with spatial fundamental half traces.
The temporal kernel is the normalized product of densities proportional
to $\exp(t X_e\cdot Y_e)$ on unit quaternions. With this kernel $A_t$
put $K=MA_tM$. If $K\Omega=\Lambda\Omega$ on the positive Haar-unit
Perron line, the stationary transition on the row of density $\Omega^2$
is $f\mapsto K(\Omega f)/(\Lambda\Omega)$. Multiplication by $\Omega$
is isometric onto the Haar row and sends zero mean to the orthogonal
complement of that line. For the normalized density map of $MKM^{-1}$,
differentiation at $M\Omega/\int M\Omega$ subtracts only the component
on that line in the new coordinates. Taking the quotient and undoing
$M$ gives the same divided operator without any estimate involving
the norm of the similarity.

Set $k=I_2(t)/I_1(t)$ for modified Bessel functions and
$r=e^{-aE}/k^4$, $o=r(0)$. Thus
$$
 D=\log\frac{o r(p)}{r(A)r(B)},\qquad
 o r(p)-r(A)r(B)=o[r]-(o-r(A))(o-r(B)).                     \tag{2}
$$
Each rate retains the original $\Lambda$ before taking the contrast.
One origin factor is needed. Using the linear contrast alone can
reverse the sign, for instance with artificial values $o=1$,
$r(A)=r(B)=0.999$, $r(p)=0.9980005$. These are a test of the
inference only. Physical time is still $na$.

## 2. Fixed inputs and controls on phases

Use the [ordered physical band](https://github.com/TECT-OpenPhysics/TECT-YM/blob/12a6227ab5b9d611e9ca4c0f1731808cb8cd147d/notes/global-audit.md)
and [weighted coefficient estimates](https://github.com/TECT-OpenPhysics/TECT-YM/blob/12a6227ab5b9d611e9ca4c0f1731808cb8cd147d/notes/mixed-audit.md).
All three divided rates are real and in $[l,b]=[127/128,129/128]$,
the remaining centered rates before division by $k^4$ are at most
$73k^4/128$. The largest divided rate is $r$. Put $v=k^2$,
$j=I_3(t)/I_1(t)$ and
$$
 \alpha=\frac{s^2}{16}\left(\frac v{1-v}+\frac{3vj}{1-vj}
                     -\frac{4v^2}{1-v^2}\right),\quad
 L=\alpha+(s/4)^4(1-5s^2/12+5s^4/48)+8w,\quad
 h=\alpha/L,\quad \epsilon=w/L,\quad S=\alpha+w .
$$
We use $t^2s^2/600\le\alpha\le t^2s^2/48$ and $|o-1|<10^{-27}$.
They give $0<h<1$, $\epsilon<10^{-75}$, $S\le L<10^{-37}$,
$L^2\le3S$ and $|L^2-w|\le2L\alpha+3s^2w$ by expansion.

Write $X_i=X,Y,Z$ in order, $c_i=\sqrt{1-X_i}$,
$T=U+Z$, $C=3-T$ and $J=2\operatorname{diag}(X_i)-TI$.
The graph in these units has matrix $\rho I+4LF$ with
$$
 F=H+G,\quad H=cc^t+hJ,\quad G=-4\epsilon Tcc^t+W .
$$
Indeed the single cube symbol $4cc^t-2I$ squared, less the ten
returns, is $(32-16T)cc^t-6I$. The equal-face part goes into the
common scalar. The row sum of absolute Fourier coefficients of $4LW$,
weighted by $\max(1,\|\delta\|_\infty^4)$, is bounded by
$\mu S$, $\mu=2\cdot10^{-11}$. The row at zero gives
$|\rho-1|<2\cdot10^{-27}$. Write $\lambda$ for the spectral abscissa
of $F$, so $r=\rho+4L\lambda$.

The two Fourier factors $N^{-3/2}$ cancel the origin sum. For
normals $i,j$ the doubled displacement is $2n+e_i-e_j$.
Changing the lift adds multiples of $2N$ and gives exactly the
same grid character. At a shortest tie split the coefficient
equally over both lifts in each tied coordinate. Reflection gives
cosine products, and a reciprocal shift conjugates by diagonal
signs. This treats odd periods and self-opposite angles without
multiplying the number of states.

Use $e=10^{-8}$. Each diagonal error $G_{ii}$ costs at most $e$,
and $|G_{ij}|\le e c_i c_j$ for $i\ne j$. When adding small
coordinates from zero with sum of squared half-sines $V\le10^{-6}$,
the entry changes of $G$ cost at most $eV$ times all unchanged
off-diagonal half factors. A half frequency costs $2|\delta_i|$
to extract $c_i$ by the odd sine multiple inequality. A moving
cosine changes by at most $5\delta_i^2 X_i$ from zero. Thus
twenty fourth weights suffice. The explicit term costs at most
$16\epsilon V$ after retaining unchanged factors.

In particular every active link is positive, and a missing factor
removes both directions exactly. Shifting by a common scalar allows
entrywise comparison by powers. Replacing both directions of a link
by their smaller or larger value bounds the top by symmetric tops.
Consequently $|\lambda-\lambda_{\max}(H)|\le3e$, and excluding
only $W$ costs at most $3\mu S$ in rate units. Diagonal and row
bounds give $|\lambda|\le3+3e$ and rate spread below $30L$.
The comparisons use no Hermitian assumption on the directed matrix.

## 3. A trial above the required reference bound

Write $u=\lambda_{\max}(H)$ and let $a_*,b_*$ denote $u+hT$
at $A,B$. For interior coordinates the shifted top solves
$$
 f(z)=\sum_i\frac{1-X_i}{z-2hX_i}=1,\qquad
 z(f(z)-1)=C-z+\sum_i\frac{2hX_i(1-X_i)}{z-2hX_i}.
$$
Use zero for inactive coordinates in each separate problem.
At three the sum is at most one. Thus all the shifted tops are
at most three. For the plane test $z=3-U/5\ge2.6$. Then
$$
 z(1-f_A(z))=-U/5+\sum_{i=1,2}X_i\frac{z-2h}{z-2hX_i}
 \ge U(3/13-1/5).
$$
The axial quadratic gives $3-b_*=(1-2h+4h/b_*)Z\ge Z/3$.
Now test the joint root at $z=a_*+b_*-3+\eta$,
$\eta=hQ/28$. If it is at or below the largest pole the lower
bound follows already. Otherwise, writing $g_i=a_*,a_*,b_*$
in order, each $g_i-z$ is at least $Z/3-\eta$ or $U/5-\eta$,
respectively. Both are nonnegative by $Q\le\min(4Z,2U)$.
Subtract the two separate equations from the joint residual.
Since $z\le g_i\le3$, we get
$$
 z(f(z)-1)=-\eta+
 \sum_i\frac{2hX_i(1-X_i)(g_i-z)}
 {(z-2hX_i)(g_i-2hX_i)}
 \ge\frac{2hQ}{45}-(1+1/6)\eta=\frac{hQ}{360}.
$$
Here $Q=Z(X(1-X)+Y(1-Y))+UZ(1-Z)$.
Monotonicity above the poles and continuity of the symmetric top
on the closed cube give $[u]\ge hQ/28$. This avoids replacing
weights of unknown sign in an average at the actual root.

## 4. Logarithmic error with two different budgets

For the pointwise estimate compare the top of $H-4\epsilon Tcc^t$
with $u-4\epsilon TC$. Their difference lies between zero and
$4\epsilon T\cdot6h/(1-12\epsilon)$ by testing the optimizer
against $c/\sqrt C$ and using $\|J\|\le3$. At $C=0$ the perturbation
vanishes. Thus for $q=r-\rho$,
$$
 q=4Lu-16wTC+E_1,\quad
 |E_1|\le3\mu S+288wh/(1-12\epsilon).
$$

To control a vanishing contrast take any two angular increments
through degree two each, with factorials in the Taylor coefficients.
On the box from zero under $C-2h\max_i X_i\ge0.98$ the reference
gap is at least $0.98$, also on lowering $h$, by testing $c$
and restricting to its perpendicular after removing the scalar.
Use the sum of coefficient norms weighted by $0.08^{i+j}$,
with terms of degree above two in either variable dropped.
For $cc^t+h'J+z'K_1+v'W$, $K_1=-4Tcc^t$,
$0\le h'\le h$, $0\le z'\le\epsilon$, $0\le v'\le1$, use a circle
of radius $0.49$ about the unperturbed center top at each $h'$.
With $p'=0.08+0.08^2/2$ the nonconstant reference norm costs
at most $3p'+(p')^2/4$. A pure derivative of $cc^t$ costs at
most one by the row and column of halves, a pure derivative of
$J$ costs $1/2$, and a mixed derivative costs $1/4$.
The full perturbation costs below $0.001$, since the jet norms
of $K_1,J,4LW$ are at most $42,4,2.1\mu S$ respectively by
multiplication and the fourth weight with the row-to-operator
factor $\sqrt3$. The resolvent therefore costs below five by
the geometric series, and the projection below $2.5$. The real
simple branch is only used for estimation between physical angles.

Integrate the trace against $4LW$ in $v'$ for a cost at most
$3(2.5)(2.1)\mu S$. At $h'=0,v'=0$ the top is exactly
$(1-4z'T)C$. Integrating its mixed variation in $h',z'$ via
the differentiated projection costs at most
$4(3)(0.49)5^2(4)(42)wh$ in rate units. The contour can be
held fixed locally for each derivative. This bounds the jet of
$E_1$ without complex continuation of the Fourier tail.
Also $\|u-C\|\le30h$ by the trace derivative. From the trace
of the projection times $H$ we have $\|u\|<30$.
Hence $\|q\|\le130L$, $\|q-4LC\|<400S$ and
$$
 \|q^2-16wC^2\|\le400S(144L)+16(3.1)^2(2L\alpha+3s^2w).
$$
These last loose bounds hold pointwise everywhere too. With
the cubic tail $2(131L)^3$ the resulting log error beyond
$E_1/\rho$ is below $10^{-28}S$. Using $wh=\epsilon\alpha$ gives
$$
 \log r=\log\rho+4Lu/\rho-16wTC/\rho-8wC^2/\rho^2+\mathcal R.
$$
The pointwise cost is below $6.1\cdot10^{-11}S$. Extracting the
$(2,2)$ coefficient with $0.08^{-4}$ costs below $8\cdot10^{-6}S$
in the gap region. Integrate twice per angle using evenness, on
the $y,z$ rectangle at $x$ and the $x,z$ rectangle at $y=0$.
Their sum is exactly the contrast, including the three-variable
terms. The mixed error costs at most $8\cdot10^{-6}\pi^4 SP$.
Since $[T^2]=2P$, the explicit contribution equals
$16(1-(1/\rho-1)^2)wP$. We obtain
$$
 D\ge0.14\alpha Q+15.9wP-
 \begin{cases}
 0.001SP & C-2h\max_i X_i\ge0.98,\\
 2.5\cdot10^{-10}S & \text{everywhere}.
 \end{cases}                                                \tag{3}
$$

## 5. Small increments without a left eigenvector

If $V=\min(U,Z)\le10^{-6}$ then $Q\ge0.999P$ and the first
line of (3) suffices whenever available. Otherwise the failed gap
test implies one of the following:
* $V=U$, with $Z>2/3$ and $h>1/2$.
* $V=Z$, with $U>0.67$ and $h>0.009$.

We compare the loss from adding the small group to the other
group with the loss from adding it to zero. Call the starting
matrix $F^0$, the starting sum $T_0$ and
$A'=\lambda^0+hT_0$. Since at least one coordinate starts at
zero, $A'\ge1-e$. Section 3 gives
$$
 A'\le 3-Z/3+3e\quad(V=U),\qquad
 A'\le 3-U/5+3e\quad(V=Z).
$$
Take the **right** top vector $v$ on any winning block before
the change. This can be an isolated diagonal. The new matrix
has the same support, since every changed cosine remains positive.
On the active clique put $c_i^0$ for the old cosines,
$S_v=\sum c_i^0 v_i$, $X_i^0$ for the old squared sines. Then
$$
 (A'-2hX_i^0-G^0_{ii})v_i=(1+\theta_i)c_i^0 S_v,
 \qquad |\theta_i|\le e.
$$
The diagonal term of the rank-one matrix is included in this sum.
For any moving index $j$, $c_j^0=1$ and $X_j^0=0$.
Consequently the old link ratio
$t_{ij}=F^0_{ij}v_j/v_i$ for $i\ne j$ satisfies
$$
 t_{ij}\le \frac{(1+e)^2}{1-e}\frac{A'+e}{A'-e}\le1+10e.
$$
At the origin each such ratio is within $e$ of one by symmetry.
The sum of all outgoing ratios per row is at most four because
the shifted diagonal is at least $-e$ and $A'\le3+3e$.
The sum on a moving row $i$ is exactly $A'-1-G^0_{ii}$.

For increments $u_i$ in squared sines, zero outside the moving
group, set
$$
 k_*=\min(1,2h/A'),\qquad
 v_i^{\rm test}=v_i\sqrt{1-u_i}(1+k_*u_i).
$$
Use $k_*=2h/3$ instead for the comparison from the origin.
Dividing the new row by its test entry, each old positive ratio
has multiplier
$$
 \frac{(1-u_j)(1+k_* u_j)}{1+k_*u_i}
 =1-k_*u_i-(1-k_*)u_j+O(V^2)
$$
before the error in $G$. The rational remainder is bounded by
$4V^2$ by clearing $1+k_*u_i$. Replacing $G^0_{ij}$ by
$\sqrt{1-u_i}\sqrt{1-u_j}G^0_{ij}$ costs at most $eV$
times the old cosine product, and its actual change at most
$eV$ times that product. Including division by $1-e$ and
the test factors therefore costs at most $3eV$ per multiplier.
The diagonal loss is $hV+(1-2h)u_i$ within $eV$.
Since $4(4V+3e)+20e<2\cdot10^{-5}$, the loss of any row
ratio on the winning block is at most
$$
 hV+(1-k_*)(V-u_i)+(1-2h+k_*(A'-1))u_i+2\cdot10^{-5} V.
$$
At a winning isolated index there is just the diagonal loss
and $u_i=0$. Because $A' k_*\le2h$, the displayed bound is
at most $(h+1-k_*+2\cdot10^{-5})V$. Iterating the shifted
matrix against the positive test vector gives this upper bound
on the loss of the actual top, even when another block takes over.

At zero use both sides of the same estimate with $t_{ij}=1\pm e$
and outgoing sum $2\pm2e$ in the moving rows. With $k_*=2h/3$
this gives a lower bound $(1+h/3-2\cdot10^{-5})V$ on the loss
from zero. A tighter common budget will be useful. The exact
rational multiplier error is at most $2V^2$, since the numerator
after subtracting the linear expression is
$k_*^2 u_i^2+k_*(1-k_*)u_i u_j-k_*u_j^2$.
Thus $4(2V+3e)+20e<10^{-5}$ and both $2\cdot10^{-5}$ errors
can be replaced by $10^{-5}$.

For the nonzero starting group, if $k_*=1$ the difference
$k_*-2h/3$ is at least $1/3$. Otherwise it is
$2h(3-A')/(3A')$. In the first case $V=U$ this gives
$k_*-2h/3-3\cdot10^{-5}>0.048h$. In the second case $V=Z$
it gives $k_*-2h/3-3\cdot10^{-5}>0.039hU$ using
$hU>0.009(0.67)$. For the logs, the mean value denominators
lie in $[l,b]$ and differ by at most $30L$. Replacing one
by the other in these two bounds costs at most $60L/l^2$
in units of $4LV$, covered by the spare $10^{-5}$.
Thus $D>0.18\alpha U$ for the small plane and
$D>0.15\alpha P$ for the small added component.
These imply (1) since $Q\le2P$ and $\epsilon/h<10^{-72}$ here.

### Audit of the original flow

Independently, normalize the old left and right vectors by
$w^t v=1$. Both sums of the directed edge weights
$w_i F^0_{ij}v_j$ at vertex $i$ equal
$w_i v_i(\lambda^0-F^0_{ii})$. Summing the log of a positive
potential ratio against these weights therefore gives zero.
For a small added third component the half-angle loss has log
cost at most $(1/2+10^{-6})Z$ including errors, by
$-\log(1-z)\le z/(1-z)$ and the relative change estimate.
The other edges cost at most $10^{-6}Z$. Summing both directions
of the incident edges gives twice the outgoing sum. Applying
$t-1\ge\log t$ to each perturbed row ratio recovers the old
loss coefficient $h+(A'-2h)w_3v_3+10^{-5}$. On the active
clique the equations for both vectors bound their product on
the third coordinate by
$$
 w_3v_3\le\left(\frac{1+e}{1-e}\right)^2
 \frac{(A'+e)(1+e)}{(A'-e)^2}.
$$
Indeed with $R_i=A'-2hX_i^0-G_{ii}^0$, the product is proportional
to $(c_i^0)^2/R_i^2$ within factors $(1\pm e)^2$ and
$\sum(c_i^0)^2/R_i\ge1/(1+e)$. A missing winning block gives
zero weight outside that block. No detailed balance of individual
directed edges or differentiation of a repeated root is required.

## 6. Routing and the triple corner

Now both $U,Z>10^{-6}$. If $\max(U,Z)\le0.4$, the first line
of (3) works with $Q\ge1.2P$. Else $P>4\cdot10^{-7}$.
The second line works for $Q\ge10^{-8}$ since both
$0.07 Q$ and $0.9P$ exceed $2.5\cdot10^{-10}$.
For the remaining cases order $X\le Y$ and put
$p'=1-Y,q'=1-Z,R=p'+q'$. Then $YZ\ge P/2$ and $YZR\le Q$,
so $R<0.05$, then $YZ>0.94$ and $R<2\cdot10^{-8}$.
Since $Q\ge0.94 X(1-X)$, either $X<3\cdot10^{-8}$ or
$1-X<3\cdot10^{-8}$. If $\alpha\le10^8 w$ the absolute
error in (3) costs below $0.026w$, covered by $0.9 wP$.
Otherwise $\epsilon<10^{-8}h$ and $L/h<3\cdot10^{-8}$.

Take $d=10^{-5}$. We may now replace $e$ by $dh$ in Section 2
since $S/L=h+\epsilon$. Diagonal changes from a corner and
changes in the active pair from an axial seam cost at most
$dh$ times the sum of coordinate changes in squared sines.
Integer frequencies change from either endpoint by at most
twice the frequency squared times this change, half frequencies
in the pair move from zero with factor five. The explicit term
costs at most $16\epsilon$ per unit change. We retain the
unperturbed error at the corner itself. Throughout,
$|D-4L[\lambda]/\rho|\le4000L^2<0.00012\alpha$ by Taylor expansion.

At the triple corner $C<5\cdot10^{-8}$, testing the symmetric
lower comparison gives $\lambda(p)\ge C-h(1+C)-3dh$ and
$\lambda(0)\ge3-3dh$. For $h\le1/4$ the shifted plane top
is at least one and the axial one at least two by their
unchanged directions. In the secular equations the excess
above $3-T$ is at most $4h$ times the sum of deficits $1-X_i$
on the large coordinates, since all denominators exceed or equal
$1/2$. Thus
$$
 \lambda(A)\le1-2h+(1+5h)(2-U)+3dh,\quad
 \lambda(B)\le2-h+(1+5h)q'+3dh.
$$
It follows that $[\lambda]\ge2h-6hC-12dh>1.99h$.
For $h>1/4$, the exact reference seam tops at $A,B$ are
$\max(1-2h,0)$ and $2-h$. Their changes cost at most
$3\sqrt{5\cdot10^{-8}}+3(5\cdot10^{-8})+3dh<0.001$
by the rank-one difference and diagonal bound. Hence
$[\lambda]>0.49$.

At the double corner $X<3\cdot10^{-8}$, if $h>0.53$ both
separate tops are below $2-h+0.001$ by the same estimate.
The second joint diagonal is at least $-X-dh$, giving
$[\lambda]>0.05$. All these bounds prove (1) since $P\le2$,
$Q<10^{-8}$ and $w<10^{-8}\alpha$.

## 7. An independent pair bound at the double corner

Assume now $h\le0.53$ in the last corner. Let $A_F$ be the
common active pair row sum at $(0,\pi,0)$ and put
$$
 C_F=1-2h+G_{11}(0,\pi,\pi),\quad
 A_0=\rho+4LA_F,\quad c_0=\rho+4LC_F .
$$
At the axial seam the isolated diagonal is at most $h+dh$
and $|A_F-(2-h)|\le2dh$. In particular $0<o-A_0<30L$.
At the double seam $C_F$ denotes a fixed diagonal even if it
does not win.

### Transport before ordering the roots

The lower bound on $\alpha$ implies $t\le2s$ since $t>2s$
would give $\alpha>1.7(s/4)^4$ and $L-\alpha<1.01(s/4)^4$.
Use the [seam coefficient calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/12a6227ab5b9d611e9ca4c0f1731808cb8cd147d/notes/seam-audit.md)
for even periods and the limiting symbol. With $\beta=(s/4)^4$
and $u'=t^2/s^2\le4$, its fixed linear contrast $o+c_0-2A_0$
in units of $w$ is $32+64u'+128(u')^2$ within $4\cdot10^{-10}$.
The drift $(o-A_0)/\beta$ is $4+8u'$ within $10^{-18}$.
The companion program re-evaluates both tail budgets at the
largest $s$ after division by the corresponding powers.
Equation (2) subtracts the drift squared. Thus the product
in units of $w$ equals $16+64(u')^2$ within
$4\cdot10^{-10}+2400\cdot10^{-27}+73\cdot10^{-18}$.
Using a winning diagonal in place of the singleton would leave
an uncontrolled positive excess when deriving this lower bound.

For odd $N$, $1/N\le\sin(\pi/(2N))\le\sqrt R$ gives $N>7000$.
A marked cluster of spatial degree $j$ spans at most $j+1$ per
coordinate by [localization](https://github.com/TECT-OpenPhysics/TECT-YM/blob/12a6227ab5b9d611e9ca4c0f1731808cb8cd147d/notes/curvature-audit.md).
Through degree sixteen its lift, marked link incidences, output
positions and shortest displacements coincide with those of a
larger even period. The origin sum, active pair sum and singleton
are fixed linear functionals before any comparison of winners.
For each rate the two tails cost at most
$2(28/251)(2^{17}s)^{17}/(1-2^{17}s)<10^{-75}w$.
Each interpolated value has modulus below two, so product error
is below $8\cdot10^{-75}w$. This proves
$$
 o c_0-A_0^2>15.9w                                             \tag{4}
$$
also for the required interpolating entries. No odd grid acquires
a physical state at a missing angle.

### Plane upper bound without a trial vector

Put $m=1+2.2h+2.2h^2$, $n=m+h/2$, $j_*=1-h/100$.
On indices one and three at the axial seam the pair has diagonal
$a_0$ and off-diagonal $b_0$ with $a_0+b_0=A_F$,
$|b_0-1|\le dh$. At the plane point a symmetric upper envelope
of the pair is bounded above in quadratic form by
$$
 \begin{pmatrix}
 a_0+hp'-(1-h)X & b_0\sqrt{1-X}\\
 b_0\sqrt{1-X} & a_0+hp'-hX
 \end{pmatrix}
 +4dh(X+p')I .
$$
Indeed each link error beyond the scaled old link costs at
most $2dh(X+p')$ and each diagonal error at most $dh(X+p')$.
The squared radical in the top of this two by two matrix minus
$(b_0-X/2)^2$ is
$$
 b_0(1-b_0)X-h(1-h)X^2\le b_0dhX .
$$
Thus the radical costs at most $b_0-X/2+2dhX$.
The pair top lies below or at $A_F+hp'-X+6dh(X+p')$.
The isolated diagonal is at most $h+(1-h)p'-hX+dh$ and
the squared coupling norm is bounded by $(1+dh)^2(2-X)p'$.

Subtract the full symmetric upper matrix from
$(A_F+mp'-j_*X)I$. On the pair the difference is at least
$(m-h-10dh)p'I$. On the isolated direction it is at least
$$
 2-2h-3dh+(h-j_*)X+(m-1+h)p'
 \ge (1-X/2)(2-2h-4dh)>0 .
$$
In fact the surplus excluding the $p'$ term is
$dh+(1/100-2d)hX$. The determinant test now reduces to
$$
 (1-h-2dh)(m-h-10dh)-(1+dh)^2>0.09h.
$$
After extracting $h$ the quadratic is concave and both endpoint
values on $[0,0.53]$ exceed $0.09$. The bound includes $p'=0$
by the separated diagonal test. By setting $X=0$ and permuting
we have verified both estimates
$$
 \lambda(A)\le A_F+mp'-j_*X,\qquad \lambda(B)\le A_F+mq'.
$$
The original vector needs its factor $1+hX$ precisely because
the first pair row with the raw square root loses only $(1-h)X$
in its reference part at $p'=0$. The radical calculation keeps
the compensating second row even when $h$ is much smaller than $X$.

### Joint lower bound

Compress a symmetric lower envelope to the first coordinate and
$(0,\sqrt{p'},\sqrt{q'})/\sqrt R$ for $R>0$.
The first diagonal is at least
$C_F-(1-h+dh)X+(1-d)hR$. The second is at least
$(1-h)R-hX-dh$ since its numerator beyond the last two terms
contains $(1-h)((p')^2+(q')^2)+2(1+h-dh)p'q'$.
The coupling is at least $(1-dh)\sqrt{(1-X)R}$.
Subtract this compression from the target
$(C_F-(1-h+dh)X+nR)I$. The first diagonal is at most
$(n-h+dh)R$. The second is at most
$$
 1-2h+2dh-(1-2h+dh)X+(n-1+h)R\le(1-X)(1-1.999h)
$$
since $(1-X)/1000-d(2-X)-(3.7+2.2h)R>0$.
A nonpositive diagonal already suffices. Otherwise the determinant
is negative by
$$
 (1-1.999h)(n-h+dh)-(1-dh)^2<-0.29h
$$
from the three nonconstant coefficients. Hence the true joint
top is at least $C_F-(1-h+dh)X+nR$, also for $R=0$ directly
by the first diagonal. This avoids division by a spectral splitting.

Returning to (2), the product is bounded below by
$$
 o c_0-A_0^2+4L\{(on-A_0m)R+
 (j_*A_0-o(1-h+dh))X\}-16L^2m^2p'q'.
$$
The coefficients in braces are at least $oh/2$ and $0.9h$
respectively by $o-A_0<30L$ and $L/h<3\cdot10^{-8}$.
As $m<3$ and $p'q'\le R$, the last term is absorbed.
By (4) and the mean value theorem, $D>15.9w/b^2>15.6w$.
In addition the surplus in braces after absorbing the last term
is at least $0.4h(R+X)$, and $Q\le R+2X$. This gives (1)
since $P\le1+3\cdot10^{-8}$. In particular the term proportional
to $\alpha Q$ here comes from the retained drift, not from
bounding $\alpha/w$ above.

## 8. Scope of reproduction

The Python checks use integer tests of a cleared secular polynomial
above the largest pole, exact fractions for row rescalings and
determinant budgets, and congruences of doubled displacements.
They include an intentionally overbroad cosine surrogate and
a synthetic sign change if the rate product is linearized.
The samples check implementations and constants. The continuum
of lattice angles is covered by the argument above. Six Lean
lemmas verify algebraic identities in the product, reference
margin, rescaling and corner estimates. They do not formalize
the spectral, analytic or physical inputs. External review of
both arguments remains open.

We retain the existing fixed-spacing gap, positive effective
mass, band separation and centered contraction hypotheses.
No monotonicity between arbitrary nonzero bases, binding of
particles, microscopic TECT derivation or continuum Yang-Mills
construction or gap is inferred.
