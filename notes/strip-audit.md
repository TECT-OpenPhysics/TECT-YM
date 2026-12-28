# Testing the common pi strip by eliminating an original coordinate

## 1. Decision and scope

We test the [strip theorem](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fa3a970af701ba65c55e59392479d46a4b406008/notes/pi-strip.md)
with its conclusions known. The sign, the weighted error and the
transition formula survive. We eliminate a single original normal
at a trial eigenvalue, keep the induced metric and certify the largest
root of the full cubic. We do not use the pair graph equation or
its derivative estimates from that theorem. The stronger constants
below are internal estimates subject to review.

The model is the four-dimensional Euclidean dynamical SU(2) Wilson
lattice, with spatial period $N\ge6$ in all directions, or its limiting
dispersion. Keep the gauge invariant Haar row with all representations,
no gauge fixing, stationary two-sided time reflected at zero, fixed
spacings $\ell,a>0$, physical momentum $p/\ell$, time $na$ and
$\hbar=1$. The observable sector is the centered plaquette band.
Write $E$ for the least centered energy at the momentum,
$$
 [F]=F(x,y,z)+F(x,0,0)-F(x,y,0)-F(x,0,z),\qquad D=-a[E].
$$
Use $u=|\cos(x/2)|$, $A=u^2$, $B=\cos^2(y/2)$, $C=\cos^2(z/2)$,
$Y=1-B$, $Z=1-C$, $R=B+C$, $H=BC/R$ extended by zero.
For modified Bessel functions set $k=I_2(t)/I_1(t)$, $v=k^2$,
$j=I_3(t)/I_1(t)$, $d(r)=r/(1-r)$ and
$$
 \alpha=s^2(d(v)+3d(vj)-4d(v^2))/16,\qquad
 \beta=s^4/256,\qquad \sigma=(2^{62}s)^2.
$$
As in the target assume
$$
 0<t\le13/10,\quad 0<s\le 2^{-62},\quad
 \alpha\ge 2\cdot10^{12}\beta,\qquad u\le10^{-12}.             \tag{1}
$$
We obtain for every choice of common axis
$$
 \boxed{D>YZ(3.33\,\beta+0.33\,\alpha u)\quad(YZ>0).}           \tag{2}
$$
For $YZ=0$ the four terms cancel in pairs. In energy units the
saving in the cost of adding $z$ is $D/a$. No sign for either
individual cost is required.

## 2. Inputs checked before comparing roots

The physical construction, support estimates and cut identities are
shared with the [momentum](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fa3a970af701ba65c55e59392479d46a4b406008/notes/momentum-audit.md)
and [curvature](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fa3a970af701ba65c55e59392479d46a4b406008/notes/curvature-audit.md)
audits and the [radius](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fa3a970af701ba65c55e59392479d46a4b406008/notes/radius-audit.md)
and [common plane](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fa3a970af701ba65c55e59392479d46a4b406008/notes/common-audit.md)
audits. In particular we assume the free harmonic bounds, the marked
creator field and deletion estimates, the local cut sums through
degree four, the physical band identification and its thermodynamic
limit. This check does not independently prove those inputs.

Take $M=\exp(s\sum_f\chi_f/4)$ for full fundamental traces,
$K=M A_t M$ with temporal probability kernel proportional on each
quaternion link to $\exp(t X\cdot Y)$. Write $\Omega$ for the
positive Haar-unit Perron vector and $\Lambda$ for its eigenvalue.
The stationary operator $f\mapsto K(\Omega f)/(\Lambda\Omega)$
in density $\Omega^2$ is carried by multiplication by $\Omega$
to $K/\Lambda$. In the normalized action of $MKM^{-1}$ at the
vacuum of constant coefficient one, the derivative subtracts the
output mean times that vacuum and divides by $\Lambda$. Each of
the four characters here is nonconstant, so the mean is zero.
Inverting the creator derivative on a square adds no terms because
a proper nonempty forest has no invariant component of full support.
This explains the square coordinates and the denominator separately.
The normalized three-state graph $G$, divided also by $k^4$, has
real rates in $[127/128,129/128]$ with the remaining centered rates
at most $73/128$. Its largest log eigenvalue is $-aE-4\log k$.
Thus $D$ is the bracket of the largest log eigenvalue even at
multiplicity changes.

Let $c=(u,\sqrt B,\sqrt C)^t$, $D_c=\operatorname{diag}(A,B,C)$,
$T=A+R$, $L=T-1$ and $N_c=cc^t-2D_c$. The two Fourier factors
$N^{-3/2}$ remove the translation count. With center offsets
$\sum_{j\ne i}e_j/2$ the shared-link and cube incidences give
$$
 J=4(LI+N_c),\quad O=4D_c-2I,\quad J_\perp=4(cc^t-D_c).
$$
A reciprocal shift changes a normal by a sign fixed by its center,
so the matrix changes by diagonal conjugation. The cut identity
(6) of the common plane audit, with the all-character calculation
in Sections 2 and 3 of the radius audit for nonzero momentum, gives
$$
 \log G=gI+bJ+\beta(P_o O+P J_\perp +mJ^2)+E_6.
$$
The scalar and $b$ include terms through degree four. We keep
$1\le P_o<3.01$, $0.78<P<3$, $S=P_o+P\ge2+18v$,
$|m|\le4.21v^2<0.052$, $0<v<1/9$, $\alpha\ge s^2t^2/600$.
At $(2\pi/N,0,0)$ one has $J_{23}=4$ and
$(J^2)_{23}=48\cos^2(\pi/N)$ by multiplying the incidences.
Comparing the degree-four endpoint estimate (4) of the radius audit
bounds $4|b-\alpha|$ by
$4\cdot10^{-14}\alpha+\beta(4|P-1|+48|m|)$. This works on odd
grids too. In particular $0.999\alpha<b<1.001\alpha$. Set
$$
 \delta=\beta/b,\quad \eta=\delta\sigma,\quad w=u+\delta
 \le 2\cdot10^{-12},\quad q=S\delta,\quad
 f(H)=qH+\sqrt{q^2H^2+4u^2H}.
$$
Our independent error budget will give
$$
 \boxed{|D-4b[f(H)]-32\beta mYZ|
 \le4bYZ(3\cdot10^7w^2+0.0003\eta).}                          \tag{3}
$$

## 3. A fresh spatial tail estimate

For fixed real $t$ use incident radius $Q=6/5$, disk $r=1/18000$
in $s$ and radial speed 384 in the marked field of Section 1 of
the curvature audit. The weight is at least $7/6$. Starting at
$15/128$, the field estimate $4Q^4 e^{8S_*}(4+8D_e)$ keeps the
incident norm $S_*$ below $1/8$ since $96Q^5<384$ and
$48Q^4r<1/128$. At weight one the mark costs at most $3/8$
by $j(6/7)^j\le3$ (decreasing after seven). The field there
costs below 77. The free map to $Q$ costs at most $1/2$ and
after division by $k^4$ at most $Q^4$. The ball of radius $1/64$
is invariant since $77r<1/128$. Cauchy in initial data gives
contraction factor at most $(1+77r\cdot128/13)/2$ and divided
tangent error at most $d_*=77r(128/13)Q^4$.

On the sheet-even sector the free divided complement costs at
most $v<1/9$ by degree at least six. Around one on the circle
of radius $4/9$, the projection change costs at most
$d_* /(4/9-d_*)$. Inverting the square compression and charging
four incident faces to the input gives
$$
 \|G-I\|_\infty\le4d_* /(1-4.5d_*)<0.576,\qquad
 \|\log G\|_\infty<0.9 .
$$
These are absolute spatial row estimates before Fourier evaluation.
A graph coefficient at degree $n$ has range at most $n+1$ by
face deletion. In log products each degree is at least two, so
the range is at most $3n/2$. The cut calculation removes all
odd degrees below six. For $U=E_6/(4b)$ the sum of row bounds
weighted by $(n/6)^4$ is at most
$$
 \frac{0.9(s/r)^6}{4b(1-2s/r)}<10^{-10}\eta.                   \tag{4}
$$
We interpolate only the tail. Split shortest ties over both
signs in each tied coordinate. Integer and half-integer frequencies
then obey the reflection rule also at odd periods. For doubled
displacement $d$ each lift differs by $2N$ times an integer,
hence has the same phase at grid momentum. A tied lift's second
moment must be retained. Interpolation creates no physical states.

Subtract $g+4bL+\beta(-2P_o+16mL^2)$ from the log and divide by
$4b$. The subtracted terms contribute $32\beta mYZ$ to $D$ since
$[L^2]=2YZ$. Using $(N_c^2)_{ii}=T c_i^2$ and
$(N_c^2)_{ij}=c_i c_j(2c_k^2-T)$ for distinct $i,j,k$ gives
the matrix $F$ with
$$
 F_{ii}=c_i^2(-1+\delta a_0)+U_{ii},\quad
 F_{ij}=c_i c_j(1+\delta a_k)+U_{ij},\qquad
 a_0=P_o+4m(2-T),\quad a_k=P+4m(T-2+2c_k^2).
$$
No symmetry of $U$ between opposite directions is assumed.
Let $e$ be the largest physical eigenvalue of $F$ minus $f(H)$.

## 4. Where four point estimates suffice

First set $U=0$. At $R=0$ the largest eigenvalue is zero.
For $R>0$ the unperturbed transverse block is the negative outer
product of $(\sqrt B,-\sqrt C)$ with itself. On its null direction
together with the first axis, compression gives
$$
 K_0=\begin{pmatrix}0&2u\sqrt H\\2u\sqrt H&2qH\end{pmatrix}
$$
up to norm $30w^2$. Indeed the second diagonal is
$2\delta H(S+8mA)$, the first costs at most $2u^2$ and the
off-diagonal error is at most $12u\delta\sqrt H$.
The complementary diagonal is at most $-0.99R$ and its coupling
has length at most $12w\sqrt R$ by $|a_i|<4$ and $R\le2$.
Testing the compression gives the lower bound $f-30w^2$.
For the upper bound use $2ab\le a^2+b^2$ against $0.99R$
to pay another $144w^2/0.99$.

Upon restoring $U$, all eigenvalues along the straight segment
are in disks of radius $\|U\|_2$ about the three unperturbed
roots by the symmetric resolvent bound. Each connected component
retains its multiplicity. The rightmost component extends at most
five radii to the left of the old maximum. The final eigenvalues
are real at physical points, so by (4) and
$\|U\|_2\le\sqrt3\|U\|_\infty$ we obtain
$$
 |e|\le200w^2+10^{-9}\eta .                                   \tag{5}
$$
If $B,C\le3/4$, the bracket thus costs at most 64 times this
bound times $YZ$. This includes the simultaneous three-way limit.

## 5. Eliminate axis 2 at a trial eigenvalue

Use two variables on $B,C\ge1/2$, only $B$ on $B\ge3/4$ and
$0\le C\le1/2$, and exchange $B,C$ as needed. At each point
use the sum of absolute Taylor coefficients at scale $l=1/50$,
retaining each active exponent through one including the mixed
term. This jet norm is submultiplicative by truncation. Bounds
on entries use their maximum unless specified otherwise.

For a frequency $h$ an active derivative costs $3h^2$ by the
Chebyshev polynomial in the half cosine. Thus by (4)
$$
 \|U_{ij}\|\le10^{-10}(1+243l)^2\eta\le 3.5\cdot10^{-9}\eta.
$$
In the one-variable case off-diagonals touching axes 1 or 3 have
respectively factors $u$ or $\sqrt C$, both on 13 and 31.
Indeed $\cos((2k+1)x/2)$ divided by $\cos(x/2)$ is bounded by
$|2k+1|$ by the multiple-angle sine identity. Removing the factors
costs at most $10^{-10}18^2(1+243l)\eta<2\cdot10^{-7}\eta$
for the quotient. These bounds use at most fourth powers of
frequencies. A generic directed error could violate this condition.

Let $P_*$ have columns $e_1$ and $(0,\sqrt C,\sqrt B)^t/\sqrt R$.
For the original coordinate $e_2$ put
$$
 K_1=P_*^t F P_*,\quad V=P_*^t F e_2,\quad W=e_2^t F P_*,\quad
 X=P_*^t e_2,\quad d_2=F_{22}+B.
$$
For a trial $\lambda$ use the exact pencil
$$
 K_2(\lambda)=K_1+
 \frac{(V-\lambda X)(W-\lambda X^t)}{B+\lambda-d_2}.            \tag{6}
$$
Indeed congruence by $(P_*,e_2)$ has squared determinant $B/R$.
Eliminating the last row of this pencil gives
$$
 (B+\lambda-d_2)\det(\lambda I-K_2(\lambda))
       =(B/R)\det(\lambda I-F).
$$
This is elimination of the original coordinate with its induced
metric. Equivalently before normalizing the retained third coordinate
use $(0,p,1)$ with $p=\sqrt{C/B}$. The metric on it is $1+p^2$.
For $D_2=B+\lambda-d_2$ and $F_{23}=Bp+v_1,F_{32}=Bp+v_2$,
$$
 -Bp^2+\lambda p^2+\frac{F_{23}F_{32}}{D_2}
 =p(v_1+v_2)+p^2d_2+
 \frac{(v_1-p(\lambda-d_2))(v_2-p(\lambda-d_2))}{D_2}.
$$
Dropping the extra metric term from the eigenvalue equation
doubles the leading positive shift at $u=0,B=C=1$. Freezing the
denominator in the original Schur complement at zero causes the
same error.

For any trial jet of norm at most $12w$ the reciprocal denominator
costs at most $2/(1-2(l+19w))<2.2$. Here are explicit budgets.
The norm of $\sqrt B$ or $\sqrt C$ is at most 1.02 and that of
$R^{-1/2}$ at most 1.2, with each entry of $P_*$ at most 1.1
by differentiating the ratios ($R\ge1$ with two variables).
Also $\|a_i\|\le4.1$. After removing the unperturbed transverse
block each entry of $F$ costs at most $6w$. The block is killed
on either side by $P_*$ or its transpose as appropriate. Thus
$$
 \|d_2\|\le7w,\quad \|V-\lambda X\|,\|W-\lambda X^t\|\le30w,\quad
 \|K_1-K_0\|\le30w^2+2\cdot10^{-8}\eta.
$$
For the compression use the second diagonal in Section 4,
$\|H\|\le0.55$, $\|\sqrt H\|\le0.76$ and
$4(1.1)^2\cdot3.5\cdot10^{-9}$ for the tail coefficient.
The bounds on $H$ follow from $H_B/H=C/(BR)$,
$H_{BC}/H=2/R^2$ and exchange where applicable, with zero
handled directly. Thus
$$
 \|K_2-K_0\|\le \epsilon=2010w^2+2\cdot10^{-8}\eta
      <3\cdot10^{-8}w .                                       \tag{7}
$$
For one variable the first component of either numerator vector
costs at most $3u$, and the second at most $30w\sqrt C$.
Indeed after extracting $\sqrt C$ its two perturbation terms
cost at most $1.2\cdot6w+1.1\cdot6w$ and the trial term costs
at most $1.2\cdot12w$. In the off-diagonal compression the
polynomial error is $\delta u\sqrt{B/R}\sqrt C(a_2+a_3)$.
The two tail terms retain the factors $u\sqrt C$ by the
quotient bounds. Consequently
$$
 \|(K_2-K_0)_{12,21}\|\le220w u\sqrt C .                       \tag{8}
$$
This bounds either direction, including when both vanish.

## 6. Selecting the top without a small gap

For a real trial in $[-12w,12w]$ the two roots of the matrix
in (6) are
$$
 T_\pm(\lambda)=t_1\pm\sqrt{h_1^2+j_+j_-}
$$
where $t_1,h_1$ are the half trace and half diagonal difference
of $K_2$ and $j_\pm$ its directed off-diagonals. We verify that
both branches contract, then certify which fixed point is the top.

**Two active variables.** Put $G_*=\sqrt{q^2H^2+4u^2H}$ at
the evaluation point. Then $G_*^2\ge\delta^2/4+u^2\ge w^2/5$.
After division by this constant, the leading three entries
$-qH,2u\sqrt H,2u\sqrt H$ have values of modulus at most one
and nonconstant jet norm below 0.09. Indeed $H_B/H,H_C/H\le2$
and $H_{BC}/H\le2$. Interpolate linearly from $K_0$ to (6).
By (7) the normalized radicand has constant at least 0.999
and nonconstant norm below 0.4 since
$2(2\cdot0.09+0.09^2)<0.38$. Its inverse square root costs
below 1.4 by the binomial series. For any change of the input
entries of maximum jet norm $h$, the normalized radical argument
has differential bounded by $4.4h/G_*$. The differential of
either root, restoring scale and the trace, is bounded by $5h$.
This applies also between two different trials. Differencing
the two numerators and the reciprocal denominator in (6) costs
at most
$$
 (2\cdot1.1\cdot30w\cdot2.2+(30w)^2(2.2)^2)
 \|\Delta\lambda\|\le 200w\|\Delta\lambda\|.
$$
Hence the root maps contract even on jets. They map the jet ball
to itself since $\|qH\|\le3.31w$, $G_*\le3.01\delta+1.42u$
and the leading radical norm is at most $1.4G_*$ by the series.
The perturbation costs at most $5\epsilon$. At the fixed points
the jets give the actual derivatives by implicit differentiation
of the scalar equations, including variation of the trial in (6).
For the upper root this yields
$$
 \|e\|\le5\epsilon,\quad |e_B|\le250\epsilon,\quad
 |e_{BC}|\le12500\epsilon.                                    \tag{9}
$$

**One active variable.** The two quotients $j_\pm/(u\sqrt C)$
have leading value $2\sqrt{B/R}\in[1.5,2]$ of nonconstant norm
below 0.1. By (8) their geometric mean differs from that leading
jet by at most $880w$. Along the entry segment each partial
derivative is half the square root of a ratio, of norm below 2
by the binomial series. If $u\sqrt C=0$, both off-diagonals
are zero and we take their geometric mean to be zero. Thus the
radical is the length of $V_*=(h_1,\sqrt{j_+j_-})$. Compared
with $V_0=(-qH,2u\sqrt H)$ the vector difference has length at
most $2\epsilon$ and its derivative vector has length at most
$100\epsilon$. At fixed $B$ the change of either root between
trials is at most five times the maximum entry change by the
same ratio bounds (at values each partial costs below one).
The trial contraction factor is at most $1000w$, and both maps
stay inside the interval by comparison with $qH\pm|V_0|$.

To control the moving fixed point through collisions, freeze the
**error** $z$, $|z|\le5\epsilon$, in the trial $\lambda=f(H)+z$.
Its jet costs below $12w$ since $|V_0'|\le 2|V_0|$ by
$H_B/H\le1/B$ or directly on $C=0$. Use the map
$z\mapsto T_+(f+z)-f$. For fixed $z$ the difference of lengths
has derivative bounded almost everywhere by $100\epsilon+8\epsilon$.
Indeed the change of unit vector times $|V_0|$ costs at most
$2|V_*-V_0|$. This holds also for any subgradient of norm at most
one at zero, and the lengths are absolutely continuous. The trace
error adds $50\epsilon$. The map preserves this error interval,
with Lipschitz constant at most $158\epsilon$ in $B$ and $1000w$
in $z$. Subtracting its two fixed point equations gives a
Lipschitz bound $160\epsilon$ in $B$ for the true error.
This argument never differentiates a chosen eigenvector.

**Multiplicity and ordering.** At each point $T_+\ge T_-$ and
$\lambda-T_\pm(\lambda)$ are strictly increasing. Hence the upper
fixed point is the larger one. If both coincide the product
of the two scalar factors vanishes at least quadratically by
Lipschitz continuity, so both roots count in the cubic. The
third root is $-R+O(w)$ by trace, with error at most
$3\cdot6w+24w$. It lies strictly below the two roots.
This proves the ordering also on the interpolating rectangles.

Integrate (9) twice, or on the single-variable strip use the two
horizontal edges ($C$ and 1) and $Z\ge1/2$, costing at most
$820\epsilon YZ$. Include the exchanged case. Together with
(5), the cost divided by $YZ$ is at most
$$
 \max\{64(200w^2+10^{-9}\eta),12500\epsilon,820\epsilon\}
 \le 3\cdot10^7 w^2+0.0003\eta .
$$
This proves (3).

## 7. Recovering the sign and the limiting coefficient

For positive $B,C$ write $H=1/(B^{-1}+C^{-1})$.
Taking the mixed derivative through this reciprocal gives
$$
 \frac{\partial_B\partial_C f(H)}{H_{BC}}
   = f'(H)+Hf''(H)/2
   = q+q\frac{8+12x_*+3x_*^2}{8(1+x_*)^{3/2}},\qquad
 x_*=\frac{4u^2}{q^2H}.
$$
For $x_*\ge0$ the fraction dominates both 1 and $3\sqrt{x_*}/8$.
Indeed subtracting $64(1+x_*)^3$ from the squared numerator
leaves $x_*^3(8+9x_*)$, and subtracting $9x_*(1+x_*)^3$ leaves
$64+183x_*+165x_*^2+45x_*^3$. The second bound multiplied by
$q$ is at least $u$ because $H\le1/2$. With weights $2/3,1/3$
the mixed derivative thus dominates $(5q/3+u/3)H_{BC}$.
Integrate and pass to the axes by continuity. Directly
$$
 [H]=YZ\,\frac{R+2BC}{2R(1+B)(1+C)}\ge YZ/4.
$$
The difference after clearing the inequality is
$R(1-B)(1-C)+2BC(2-R)$ and the fraction tends to $1/2$ at
the origin. Keep the common $v$ in $S,m$. Then
$$
 5S/3+32m\ge 10/3+30v-134.72v^2\ge10/3 .
$$
The error inside (3) after removing $4bYZ$ is at most
$0.00036w$, even below $0.00072w$. Using the latter for slack
gives
$$
 \frac D{YZ}\ge(10/3-0.00288)\beta+(1/3-0.00288)bu
 >3.33\beta+0.33\alpha u .
$$
This proves (2), and also the target with $bu/4$.

The constants have no period dependence. For the thermodynamic
dispersion use convergence of the ordered band on grids approaching
the momentum from within the strip. The local coefficients stabilize
at fixed degree by the lifted cluster argument of Section 2 of the
curvature audit. The principal endpoint is included by continuity.
For odd $N$ the closest half cosine to zero is $\sin(\pi/(2N))$,
and for even $N$ the smallest nonzero one is $\sin(\pi/N)$.
Most grids contain no off-plane sample within the stated width.

At fixed positive $t$, $b/\alpha=1+O_t(s^2)$ by the degree-four
coefficient expansion, not just by the uniform clock inequalities.
For bounded $\rho=\alpha u/\beta$ the error in (3) is
$O_t(s^2\beta YZ)$ with constant also depending on that bound.
The leading scaled formula has $r=bu/\beta$ in place of $\rho$.
For the substitution set $J_r(H)=SH+\sqrt{S^2 H^2+4r^2H}$.
Then $\partial_r J_r=4r\sqrt H/\sqrt{S^2H+4r^2}$, extended by
zero at $H=0$. It has magnitude at most $2\sqrt H$ and
$H\partial_H$ multiplies it by $2r^2/(S^2H+4r^2)$ for $H>0$.
On $B,C\ge1/2$ the mixed derivative is bounded by compactness.
On $B\ge3/4$ the single derivative is bounded since $H_B/H\le1/B$.
Using the same three rectangles and integrating in $r$ now yields
$$
 D/\beta=4[J_\rho(H)]+32mYZ+O_t(s^2YZ).
$$
At zero ratio the first term is $8S[H]$, as required by the
common plane. No uniform claim as $t$ tends to zero is made.

## 8. Failure tests and limits of the audit

An unweighted error can dominate the signal for small increments.
Without the half factors, two small opposite off-diagonal entries
at a coincident diagonal can even give a negative radicand.
These are failures of weakened arguments. The metric correction
in Section 5 is essential in the alternate elimination.

The companion program uses rational cubic coefficients and a real
root discriminant test. The shifted monic cubic has all nonnegative
coefficients exactly when its real roots are nonpositive, provided
all three roots are real. This gives a bisection test independently
of the target's principal minors. The synthetic directed errors
use different half frequencies on reversed entries. They test the
reduction, not the physical measure. The comparisons include tiny
increments, competitive scales, equality lines and the simultaneous
corner. The phase tests cover odd and even periods separately.

The Lean statements verify finite algebra only. The physical
assumptions and analytic estimates remain subject to external
review. Existing fixed-spacing contraction, band separation, mass
and curvature results retain their previous scopes. No further
momentum width, microscopic TECT origin, continuum limit or
continuum Yang-Mills mass gap follows.
