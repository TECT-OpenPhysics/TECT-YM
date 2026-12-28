# The physical fourth coefficient on the whole common pi plane

## 1. Result and conventions

For the least centered energy define
$$
 [f]=f(\pi,y,z)+f(\pi,0,0)-f(\pi,y,0)-f(\pi,0,z),\qquad
 D=-a[E]=a\{(E_{\pi,0,z}-E_{\pi,0,0})-(E_{\pi,y,z}-E_{\pi,y,0})\}.
$$
Thus a positive sign means a lower cost of adding the third component
in the presence of the second. The individual costs need not be positive.
Take $B=\cos^2(y/2)$, $C=\cos^2(z/2)$, $R=B+C$, $Y=1-B$, $Z=1-C$.
All angles are modulo $2\pi$. Set
$$
 F(B,C)=\begin{cases}
 (2BC+R)/(R(1+B)(1+C)),&R>0,\\
 1,&R=0.
 \end{cases}
$$
For fixed $0<t\le13/10$ and $s\downarrow0$ the answer is
$$
 \boxed{D=s^4 YZ\left(\frac{S(t)}{64}F(B,C)+\frac{m(t)}8\right)
             +O_t(s^6 YZ).}                                    \tag{1}
$$
The coefficient in parentheses exceeds $1/64$. Both the order two
cancellation and the order four result hold on the entire plane.
The coefficient for the physical saving is the displayed coefficient
divided by $a$. Reversing the order of the two costs reverses its sign.

Use four-dimensional Euclidean dynamical SU(2) Wilson theory, periodic
spatial side $N\ge5$ where the character exists (thus even $N\ge6$),
and the thermodynamic symbol. Keep the fixed spatial spacing $\ell>0$,
time step $a>0$, momentum $p/\ell$, time $na$ and $\hbar=1$.
Use stationary two-sided time reflected at zero, the full gauge-invariant
probability Haar row, all spins and no gauge fixing. For full fundamental
traces let $M=\exp(s\sum_f\chi_f/4)$ and $K=M A_t M$, with product
temporal density proportional per unit-quaternion link to $\exp(t U\cdot V)$.
The positive Haar-unit Perron function $\Omega$ and the actual eigenvalue
$\Lambda$ give the transition $K(\Omega f)/(\Lambda\Omega)$ in density
$\Omega^2$. Put $k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$ for
modified Bessel functions, $r=e^{-aE}/k^4$. Then $D=[\log r]$.
Neither the time step nor the Perron denominator is rescaled.

Write $\alpha=s^2 A_2$, $\beta=s^4/256$, $w=\beta^2$,
$L=\alpha+\beta(1-5s^2/12+5s^4/48)+8w$ and $h=\alpha/L$.
Here and below $0<s\le 2^{-62}$. A quantitative uniform remainder for
$\alpha\ge10^5\beta$, with $\sigma=(2^{62}s)^2$, is
$$
 |D-\beta YZ(4SF+32m)|\le
 YZ(60000\beta^2/\alpha+0.1\beta\sigma).                        \tag{2}
$$
In particular the saving is strictly positive whenever $YZ>0$.
Over the original coupling box we obtain the following sufficient
bounds, including the range where the fixed-$t$ approximation is poor.
$$
 D>YZ\begin{cases}
 3\beta,&\alpha\ge10^5\beta,\\
 0.8\beta,&\alpha<10^5\beta,\ h>1/4,\\
 15w,&h\le1/4 .
 \end{cases}                                                    \tag{3}
$$
The last line is imported from the
[shared comparison](https://github.com/TECT-OpenPhysics/TECT-YM/blob/1db1485ae4a381f12f41c435f298974e31c8e077/notes/shifted-cost.md).
At $YZ=0$ the four terms cancel exactly. No physical grid point with
common component $\pi$ is inferred on odd periods.

## 2. Temporal factors and input matrix

Use $d_0(u)=u/(1-u)$, $e_0(u)=u/(1-u)^2$,
$$
 A_2=(d_0(v)+3d_0(vj)-4d_0(v^2))/16,\qquad
 B_2=(e_0(v)+3e_0(vj)-4e_0(v^2))/16 .
$$
For a set $I$ of shared links indexed by the three bits $fg,fl,gl$
of distinct pairs of faces, let $J_0\subseteq I$ mark singlets. For
$n=|I|$, $l=|J_0|$, use mass $(1/4)^l(3/4)^{n-l}$ per subset for
$n\le2$, and $(6,3,0,1)_l/16$ for $n=3$ starting at zero. Let $z_i$
be $v$ on $J_0$, $vj$ on $I\setminus J_0$ and $v^2$ elsewhere.
$$
 U_I=\frac1{16}\mathbb E\left[d_0(v^{4-n}j^{n-l})
 (1+d_0(z_{fg})+d_0(z_{fl}))(1+d_0(z_{fg})+d_0(z_{gl}))\right],
$$
$$
 H=U_{011}-U_{010}-U_{001}+U_{000},\qquad
 V=U_{111}-U_{110}-U_{101}+U_{100},
$$
$$
 P_o=\frac{(1+v)^4(1+8v+v^2)}{(1-v^2)^3},\qquad
 P_a=\frac{1+8v+26v^2+36v^3+26v^4+8v^5+v^6}{(1-v^2)^3},
$$
$$
 P=P_a+512(V-H),\qquad S=P_o+P,\qquad
 m=256(H+A_2^2/2-A_2 B_2).
$$
These are finite expressions at the given temporal coupling.

We use the [momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/1db1485ae4a381f12f41c435f298974e31c8e077/notes/momentum-audit.md)
for the physical stationary band, and Sections 2 to 4 and 6 of the
[radius audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/1db1485ae4a381f12f41c435f298974e31c8e077/notes/radius-audit.md)
for its logarithmic matrix on full square coordinates. The three divided
rates lie in $[127/128,129/128]$ with all others at most $73/128$.
Use the largest log, including multiplicities. All four characters
are nonconstant. Hence normalization subtracts no constant from the
raw vector there. The inverse creator derivative preserves its square
coefficient since disjoint factors on proper forests vanish by a leaf
integral. The normalized graph $G$ therefore uses the same square
coordinates as the raw graph, with its rates divided by $\Lambda$.
A common scalar drops only after the four logs are combined.

In center phases, $c=(0,\cos(y/2),\cos(z/2))^t$,
$D_X=\operatorname{diag}(1,Y,Z)$, $T=1+Y+Z$, and
$$
 J=4(cc^t+2D_X-TI),\qquad O=2I-4D_X,\qquad J_\perp=J-\operatorname{diag}J.
$$
Here the last subtraction removes the diagonal. The input is
$$
 \log G=gI+bJ+\beta(P_o O+P J_\perp+mJ^2)+E_6.                 \tag{4}
$$
The common $g,b$ are polynomials through degree four. Orders one,
three and five vanish by link parity. At second order the disjoint
product and vacuum cancel. At fourth order the two successive shared
links include the middle half in the odd interaction, and the spectral
derivative contributes $-A_2B_2$. Equation (4) already uses the log.
A second scalar log subtraction here would count a term twice.
The incident and opposite cube contributions alone would omit both
$512(V-H)$ and the square term. We use the bounds
$$
 0<j\le v<1/9,\quad A_2\ge t^2/600,\quad
 |b-\alpha|\le10^{-14}\alpha+4\beta,\quad
 1\le P_o<3.01,\quad 0.78<P<3,\quad S\ge2+18v,\quad
 |m|\le4.21v^2<0.052 .
$$

## 3. Degenerate compression and the fourth coefficient

On principal representatives put $u=(0,\sqrt B,-\sqrt C)^t$ and
$\lambda=4(R-1)$. Direct substitution gives
$$
 J=\lambda I-4uu^t,\qquad
 J^2=\lambda^2 I-4(\lambda-4)uu^t .
$$
For $R>0$ the eigenvalue $-4$ is below the double top $\lambda$.
Use both $e_1$ and $(0,\sqrt C,\sqrt B)^t/\sqrt R$ in that top.
The fourth block in units of $\beta$, after dropping $gI+bJ$,
has diagonal entries
$$
 m\lambda^2-2P_o,\qquad m\lambda^2-2P_o+8S BC/R
$$
and zero cross entry. The second wins for $BC>0$, and both stay at
the edge $BC=0$. At $R=0$ the entire matrix through degree four is
scalar, so set $BC/R=0$. Reciprocal shifts conjugate by diagonal
signs and do not change this selection. In particular there is no
selection of a distinguished line at the triple coincidence.

The affine $\lambda$ has zero bracket, and $[\lambda^2]=32YZ$.
For $\phi=2BC/R$, extended by zero, subtraction gives
$$
 [\phi]=\phi+1-2B/(1+B)-2C/(1+C)=YZF .
$$
For $R>0$ the denominator of $F$ minus its numerator is
$B^2+C^2+RBC$, and twice the numerator minus the denominator is
$B(1-B)+C(1-C)+BC(2-R)$. Thus $1/2\le F\le1$, with the continuous
value one at $R=0$. This proves the proposed coefficient since
$4SF+32m\ge4+36v-134.72v^2>4$. At $B=C=0$ it becomes
$$
 \frac{S}{64}+\frac m8
 =\frac{P_o+P_a}{64}+24H+8V+16A_2^2-32A_2B_2 ,
$$
exactly the [triple product coefficient](https://github.com/TECT-OpenPhysics/TECT-YM/blob/1db1485ae4a381f12f41c435f298974e31c8e077/notes/triple-rate.md).
The common product tends to one, so its log has the same first
nonzero coefficient. The $4/27$ bound of the
[endpoint audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/1db1485ae4a381f12f41c435f298974e31c8e077/notes/q2-audit.md)
controls a different, vanishing order on this plane.

## 4. Resolving the symmetric polynomial without a small gap

First use (4) with $\alpha\ge10^5\beta$. Subtract the singleton
$g+b\lambda+\beta(m\lambda^2-2P_o)$ and divide by four. The remaining
two by two core is
$$
 M_0=\begin{pmatrix}-dB&A\sqrt{BC}\\A\sqrt{BC}&-dC\end{pmatrix},
 \quad d=b-\beta P_o+4\beta m(R-2),\quad A=d+\beta S.
$$
Its top $l$ is nonnegative by the determinant, and is also the top
including the zero singleton. It solves
$l^2+dRl=(2d+\beta S)\beta S BC$. With $l_0=2\beta S BC/R$,
$$
 (l-l_0)(l+l_0+dR)=\beta^2 S^2 BC(B-C)^2/R^2.                  \tag{5}
$$
This avoids perturbation by the inverse gap at $R=0$. On real
arguments $0\le l-l_0\le10R\beta^2/\alpha$ by $d\ge0.99\alpha$.
At $R=0$ use continuity.

For a first derivative with $B\ge3/4$ enlarge $B$ to a complex disk
of radius $1/5$, leaving any $C$ fixed. For a mixed derivative when
$B,C\ge1/2$ enlarge both by $1/5$. In these disks $|R|\ge0.55$,
$|B-C|\le1.2$, $|BC|\le1.44$, $|d|\ge0.99\alpha$.
In the formula
$$
 l=dR\left(\sqrt{1+4BC(2\tau+\tau^2)/R^2}-1\right)/2,
 \qquad \tau=\beta S/d ,
$$
the radical argument differs from one by less than $0.003$.
Hence $|l+l_0+dR|\ge0.95\alpha|R|$ and (5) costs at most
$600\beta^2/\alpha$ there. The first and mixed derivatives cost
at most 3000 and 15000 in these units. If $Y,Z\ge1/4$ use four
point values. If $Y<1/4$ and $C\le1/2$ subtract along $B$ at $C$
and at one. Otherwise for $Y<1/4$ use the mixed derivative on the
rectangle. Interchange $B,C$ as necessary. This proves
$|[4(l-l_0)]|\le60000 YZ\beta^2/\alpha$.

For $\alpha<10^5\beta$, $h>1/4$, use instead the radius audit (4),
$$
 \log G=g_0 I+\alpha J+\beta(O+J_\perp)+E_t+E_6,
 \qquad \|E_t\|_\infty\le4\cdot10^{-14}\alpha .
$$
The fourth coefficient difference is bounded in the full spatial
row norm by the temporal Cauchy argument there. The same reduction
uses the singleton $g_0+\alpha\lambda-2\beta$, $d=\alpha-\beta$,
$A=\alpha+\beta$. Now $l=(\sqrt W-dR)/2$ with
$W=d^2(B-C)^2+4A^2BC$. On the open positive quadrant
$$
 \partial_B\partial_C l=2A^2(A^2-d^2)BC/W^{3/2}
 \ \ge\ (A^2-d^2)\partial_B\partial_C\phi/(2A)
$$
by $W\le A^2R^2$ and $\phi_{BC}=4BC/R^3$. Integration and continuity
at the edges give $[4l]\ge4\alpha\beta YZ/A>0.99\beta YZ$ since
$\alpha>0.33\beta$. This includes $d=0$ by continuity. The singleton
has zero bracket. The rest of the proof controls the directed errors
in both reductions.

## 5. Absolute spatial rows and derivatives

Here are details of a strengthened disk estimate to keep the constants
in the relative error small. Use the same creator norm and contour as
Sections 1 and 2 of the [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/1db1485ae4a381f12f41c435f298974e31c8e077/notes/curvature-audit.md).
Only the real temporal input is needed for this improvement. Set
$Q=4/3$, $\rho=2^{-15}$ and radial weight $r_*=Q-2048|s|\ge5/4$.
Start the flow at incident norm at most $15/128$ at $Q$. Up to norm
$1/8$ the marked derivative coefficient $96Q^4-2048/Q$ is negative,
and $48Q^4\rho<1/128$. The radial mark at one costs at most $2/8$.
Thus the field at one costs at most $4e(4+8\cdot2/8)<66$.
The fixed point ball of radius $1/64$ is preserved by
$1/128+66\rho<1/64$, with contraction factor at most
$(1+66(128/13)\rho)/2$ by initial-data Cauchy. For the divided
tangent set $\epsilon=66(128/13)Q^4\rho$. The same projection on
the circle of radius $7/32$ gives the all-square row bound
$$
 \|G-I\|_\infty\le4\epsilon/(1-2\epsilon/(7/32))<0.6,\qquad
 \|\log G\|_\infty\le-\log(0.4)<1 .
$$
This analytic disk only bounds coefficients. Physical band identification
is used in the original small real interval.

Each degree $n$ log coefficient thus has absolute row norm at most
$\rho^{-n}$. The deletion argument gives shortest displacements
at most $n+1$ for the graph, hence at most $3n/2$ for its log since
each positive factor has degree at least two. Lift shortest ties equally
in each coordinate after multiplication. Reflection makes each entry a
sum of products of cosines. Frequencies are integral on the diagonal
and half integral precisely in the two differing normal coordinates
off diagonal. This interpolation is applied to the error alone. Keep
the explicit core for every argument. The sum agrees with the physical
log on the grid, which is all that is needed at finite volume.
In particular row and column one decouple exactly at $x=\pi$.
The two remaining off-diagonal entries vanish at $BC=0$.

For frequency $f$, $\cos(fy)$ is a Chebyshev polynomial in $\sqrt B$
of degree $2|f|$. Its derivative for $B\ge1/2$ costs at most $3f^2$
by the sine multiple inequality. For a half-integral frequency its
value costs at most $2|f|\sqrt B$ by reflection around $\pi$.
Take $\eta=\sigma$ for the first reduction and $\eta=1$ for the
second. Entrywise for $E=E_6$ or $E=E_6+E_t$, respectively, we have
$$
 |E_{ij}|\le2\cdot10^{-8}\beta\eta,\quad
 |\partial_B E_{ij}|\le5\cdot10^{-6}\beta\eta,\quad
 |\partial_{BC} E_{ij}|\le0.001\beta\eta ,                     \tag{6}
$$
where differentiated variables are at least $1/2$. Indeed for $k$
distinct derivatives, $0\le k\le2$, after division by $\beta\eta$ the
tail is bounded by $2^{-26}243^k/(1-2^{-46})$ from degree six and a
geometric ratio using $s/\rho\le2^{-47}$. The other error adds at most
$4\cdot10^{-9}108^k$ from degree four. The same sums with one
half-integral factor give $|E_{23}|,|E_{32}|\le
4\cdot10^{-7}\beta\eta\sqrt C$, and likewise with $B$.
With two such factors they are bounded by
$6\cdot10^{-6}\beta\eta\sqrt{BC}$. These are absolute sums before
any momentum cancellation.

## 6. Directed errors and the maximum over all three roots

Write $e_*=\beta\eta$. In the two by two reduction keep the actual
singleton, subtract it from both diagonals and divide by four.
The perturbation entries are bounded by half the right sides of (6).
The directed off-diagonal entries have the same positive sign for
$BC>0$ by the two-factor bound. Thus replacing them by their geometric
mean preserves both eigenvalues, including by continuity at the edges.
Take the larger of the upper transverse root and zero. The singleton
itself contributes its entry error separately. Let $H_*$ be the resulting
error of the full log maximum relative to the symmetric core.

At every point $|H_*|\le2\cdot10^{-7}e_*$ by the symmetric two by two
comparison, since the geometric mean lies between its factors.
For $B,C\ge1/2$ the transverse root always wins. In the first case
test the perpendicular vector of Section 3 to get $l\ge2\beta S BC/R$.
In the second case $l\ge(A^2-d^2)BC/(AR)$ from the radical.
Both bounds exceed $0.1\beta$.

For precision, use the jet norm
$|f|+0.05(|f_B|+|f_C|)+0.0025|f_{BC}|$ at each such point.
It is submultiplicative by the product rule. Normalize by $A_0=\alpha$
in the first case and $A_0=\alpha+\beta$ in the second. Write the
transverse root as half trace plus $\sqrt{q^2+uv}$ for half diagonal
difference $q$ and the two directed entries $u,v$ in these units.
Interpolate linearly from the core to the perturbed entries.
Each entry perturbation has jet norm at most $1.6\cdot10^{-6}e_*/A_0$.
Along this interpolation each entry has norm below $1.1$ and nonconstant
part below $0.08$, by $|d|,A\le1.001A_0$, slopes at most $0.001A_0$,
and the derivatives of $\sqrt{BC}$ bounded by $1/\sqrt2,1/\sqrt2,1/2$.
The gap variable $q$ has constant part at most $0.26$ in modulus.
Consequently $Q_*=q^2+uv$ has value above $0.24$ and nonconstant
part of norm below $0.25$. The latter follows from
$2(0.26)(0.08)+0.08^2+2(1.01)(0.08)+0.08^2<0.25$.
Its inverse square root has norm below $4.1$ by the quadratic binomial
expansion in the nilpotent part. Differentiating the radical along
the interpolation thus costs at most $4.1(4.4)/2$ times the entry
perturbation norm. Including half trace, the factor four and the
singleton yields $|\partial_{BC}H_*|<0.04e_*$ and
$|\partial_B H_*|<0.002e_*$.

It remains to subtract along $B\ge3/4$ when $C\le1/2$. A uniform
inverse transverse gap would be invalid here. In unscaled units the
core radical is the length of
$w_0=(-d(B-C)/2,A\sqrt{BC})$. It satisfies
$|\partial_B w_0|\le6|w_0|$, since $B-C\ge1/4$ and the slopes vanish
in the second reduction or cost at most $0.001 A_0$ with
$d\ge0.99 A_0$ in the first. Geometric symmetrization perturbs this
vector by at most $3\cdot10^{-8}e_*$ with derivative at most
$10^{-5}e_*$. Indeed for $C>0$ the two entries divided by the common
off-diagonal core differ from one by at most $2\cdot10^{-7}e_*/A_0$
by the one-factor bound. Differentiate their geometric mean using
the two square-root ratios, each within $10^{-6}e_*/A_0$ of one,
and $|\partial_B(A\sqrt{BC})|\le A_0$. At $C=0$ both entries vanish
identically. The length error has derivative at most the vector
error derivative plus $12$ times the vector error, by the elementary
unit-vector difference bound with denominator $|w_0|$. If $w_0=0$
here it vanishes identically along the interval and the same estimate
holds by Lipschitz continuity.

If the singleton takes over, then $l\le3\cdot10^{-8}e_*$.
For frozen $d,A$ the core changes by diagonal congruence, so a top
unit vector $v_*$ gives $\partial_B l=l|(v_*)_1|^2/B$. At ties
use the same bound for one-sided slopes. The first reduction has
the extra derivative of $d$, costing at most
$4\beta|m|\,|(\sqrt B,-\sqrt C)\cdot v_*|^2$.
Here $l\ge\beta S C$ and $|(v_*)_1|\le2\sqrt C$ by the first row
equation. Thus this extra cost is at most $36\beta |m| C$,
again below $3\cdot10^{-8}e_*$. In the second reduction there
is no such term. Combining both choices, half trace and singleton
gives $|\partial_B H_*|<0.001e_*$ almost everywhere on this strip.
All maxima here are absolutely continuous along the integration
interval, including at a switch.

Use the same three rectangle cases as in Section 4. The pointwise
cost is at most $64(2\cdot10^{-7})YZ e_*$ in the first, the two
first derivatives cost at most $2(0.001+0.002)YZ e_*$ in the second,
and the mixed derivative at most $0.04 YZ e_*$ in the third. Hence
$|[H_*]|\le0.1 YZ e_*$. This proves (2) and (3). For fixed positive
$t$ the first reduction eventually applies with $\beta^2/\alpha=
s^6/(256^2 A_2)$. Passing along even physical grids by continuity
of the limiting band gives the same inequalities with weak signs
at the intermediate bounds and the stated strict margins by the
numerical slack. This passage requires no infinite-volume plane
wave eigenvector.

## 7. Checks and boundary

The companion exact arithmetic exercises the clock sums, the full
compressed pencil, phase changes, the three-way tie, the known
corner, rectangular factors, the rationalized remainder, the
weighted row budget and unequal directed entries. The scalar Lean
checks cover only algebraic parts. Neither replaces the analytic
input or independent mathematical review. This is a fixed-spacing
result. It leaves the shrinking neighborhood off the common plane
open for the full physical comparison. The earlier band separation,
positive effective mass and centered $15/16$ contraction are used
or retained at their original scope. No microscopic TECT derivation,
continuum construction or continuum Yang-Mills mass gap follows.
