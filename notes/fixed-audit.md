# Checking the fixed-coupling infimum by implicit derivatives and grid counts

## 1. Result and dependencies

The [fixed-coupling theorem](https://github.com/TECT-OpenPhysics/TECT-YM/blob/6c7ddeeed6153c4d444d7e4deac5e6563be432d3/notes/fixed-infimum.md)
survives a second internal calculation with the target known.
We also obtain a quantitative gap **between values of the ratio**
on each finite grid. It is distinct from a spectral gap.

Keep the four-dimensional Euclidean SU(2) Wilson model and the
full gauge-invariant Haar row without gauge fixing or a spin cutoff.
The spatial periods are $N\ge6$ in each direction of the cube.
The stationary path is two-sided with reflection at time zero.
The spatial spacing $\ell$, time step $a$ and both couplings are
fixed and positive, with $\hbar=1$ and
$$
 0<t\le 13/10,\qquad 0<s\le\min(2^{-62},10^{-10}t).
$$
The lowest centered plaquette band energy at momentum
$(x,y,z)/\ell$ is $E$. Angles are modulo $2\pi$ and use the
physical characters at finite volume. For any common axis write
$$
 [g]=g(x,y,z)-g(x,y,0)-g(x,0,z)+g(x,0,0),\quad D=-a[E],
$$
$$
 (X,Y,Z)=(\sin^2(x/2),\sin^2(y/2),\sin^2(z/2)),\quad
 (A,B,C)=(1-X,1-Y,1-Z),\quad u=\sqrt A,\quad V=X+Y+Z.
$$
Put $k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$ for the
modified Bessel functions, $d(x)=x/(1-x)$,
$\alpha=s^2\{d(v)+3d(vj)-4d(v^2)\}/16$ and $\beta=s^4/256$.
Use only $YZ>0$ for the physical comparison, with
$$
 R=\frac{D}{YZ(\alpha u+\beta)},\quad
 R_*=-\frac{4a}{\alpha+\beta}\partial_y^2\partial_z^2E_\infty(0).
$$
The saved energy is $D/a$. We recover
$$
 |R_*-16/27|<10^{-12},\quad R_\infty-R_*\ge V/400,\quad
 R_N-R_*\ge V/500.                                                \tag{1}
$$
The infimum is $R_*$ both on the limiting torus and over the
union of the grids. A sequence approaches it exactly when all
angles tend to zero. It is unattained. On an individual grid let
$M_N=R_N(0,2\pi/N,2\pi/N)$. We find
$$
 \boxed{R_N-M_N>1/(25N^2)}
 \quad\text{except at }(0,\pm2\pi/N,\pm2\pi/N),                  \tag{2}
$$
with equality to $M_N$ at those four points. The comparison in (2)
is only for fixed $N$, with a common choice of axis.

We share the physical band, the spatial deletion and disk estimates,
the log polynomial through degree five and the error estimates at
large angles with the [cubic audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/6c7ddeeed6153c4d444d7e4deac5e6563be432d3/notes/all-audit.md),
the [strip audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/6c7ddeeed6153c4d444d7e4deac5e6563be432d3/notes/strip-audit.md)
and the [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/6c7ddeeed6153c4d444d7e4deac5e6563be432d3/notes/curvature-audit.md).
We do not assume the location of the minimizers, uniform slope
control, convergence of the divided differences or the earlier
enumeration.

## 2. Normalization and the value on the missing axes

Let $K=M A_t M$, where $M=\exp(s\sum_f\chi_f/4)$ uses full
fundamental traces and $A_t$ is the normalized convolution with
one-link density proportional to $\exp(t U\cdot U')$ for unit
quaternions. If $K\Omega=\Lambda\Omega$ with $\Omega$ Haar-unit
and positive, multiplying by $\Omega$ maps the stationary space
of density $\Omega^2$ isometrically onto the Haar space. It sends
the transition $K(\Omega f)/(\Lambda\Omega)$ to $K/\Lambda$
and the centered space to $\Omega^\perp$. Consequently the
upper log rate on the normalized graph $G$ is $-aE-4\log k$
after the free division by $k^4$. This uses the actual quotient
also at the zero character. The Fourier normalization on both
columns gives $N^{-3}$ against $N^3$ translations. No time
variable changes from $na$.

Write $c=(u,\sqrt B,\sqrt C)^t$, $T=A+B+C$, $L=T-1$,
$D_c=\mathrm{diag}(A,B,C)$, $N_c=cc^t-2D_c$, $J=4(LI+N_c)$.
Use the cubic audit, Section 2, including the exclusion by support
of a separate fourth-order shift at the trivial character:
$$
 \log G=gI+bJ+\beta(P_o(4D_c-2I)+4P(cc^t-D_c)+mJ^2)+E_6 .
$$
The scalar $g$ and $b$ are independent of angle. We retain
$1\le P_o<3.01$, $0.78<P<3$, $|m|<0.052$ and
$$
 w=b/\alpha,\quad \eta=\beta/\alpha,\quad\delta=\beta/b,\quad
 |w-1|<1.1\cdot10^{-14},\quad
 \eta\le2.35\cdot10^{-20},\quad \delta<2.4\cdot10^{-20}
$$
from $\alpha\ge s^2t^2/600$ and
$4|b-\alpha|\le4\cdot10^{-14}\alpha+16\beta$.

Subtract $(g+4bL+\beta(16mL^2-2P_o))I$ and divide by $4b$.
Since $(N_c^2)_{ii}=Tc_i^2$ and
$(N_c^2)_{ij}=c_i c_j(T-2c_i^2-2c_j^2)$ off diagonal, the
result $F$ equals $N_c+E_6/(4b)$ plus entries
$$
 \delta c_i^2(P_o+4m(2-T)),\qquad
 \delta c_i c_j(P+4m(T-2+2c_l^2))
$$
respectively, where $l$ is the remaining index. Calling the upper
root $\lambda$, the only scalar contribution is from $[L^2]=2YZ$.
Thus $D=4b[\lambda]+32\beta mYZ$. A constant on the whole torus
cancels but a change only at the zero character would survive when
$x=0$. Even a subtraction of $10^{-18}$ defeats the synthetic
numerator $(16/27)YZ$ at $Y=Z=10^{-10}$. This is why the zero
character input matters.

Let $r$ be the upper root of $N_c$. We establish analyticity
near zero below. For any such scalar function $f$ in the sine
squares, $[f]/(YZ)$ is the average of $f_{YZ}(X,hY,lZ)$ over
$0\le h,l\le1$. Thus $R$ extends as an average of
$$
 H=\frac{4w\lambda_{YZ}+32\eta m}{u+\eta}.
$$
At zero, $\partial_y^2\partial_z^2 E_\infty(0)$ is one quarter
of the capital-variable mixed derivative, giving exactly the
factor four in $R_*$. On the excluded axes $D=0$.

## 3. A scalar perturbation estimate on a larger domain

For $E_6$ use the absolute spatial row bound $0.9(18000s)^n$
at degree $n\ge6$ from the strip audit, Section 3. Each graph
factor of degree $i\ge2$ travels at most $i+1$ by face deletion.
A log product therefore travels at most $3n/2$ per coordinate.
Interpolate the tail by shortest lifts with equal weights at ties
in every coordinate. A doubled lift $m$ is defined modulo $2N$.
The grid factor $\exp(i\pi j m/N)$ is unchanged by the lift,
while $j\mapsto j+N$ contributes $(-1)^m$, giving diagonal
conjugation from the normal offsets. Both parities of period are
included. Ties at $\pm N$ retain the second moment. Only the
actual characters are physical.

Reflections give products of cosines. On the closed polydisc
$|X|,|Y|,|Z|\le1/10$, each cosine is an average of powers of
$\sqrt{1-X}\pm i\sqrt X$ of integral degree twice its frequency,
or the corresponding expressions on the other axes. The odd
powers of $\sqrt X$ cancel and $\sqrt{1-X}$ is principal.
Each base has modulus below $1.4$. Let
$$
 q=18000\,2^{-62}1.4^9<2^{-40},\qquad
 C_0=\frac{0.9\cdot64\cdot18000^6\,1.4^{54}}{2^{124}(1-q)}<0.008.
$$
The tail from degree $L_0\ge6$ divided by $4b$ has row norm
at most $C_0\delta q^{L_0-6}$, since $s^6/(4b)=64s^2\delta$.
There is strict room for analytic continuation. Each entry of
$F-N_c$ costs at most $5\delta$, using $|T-2+2c_l^2|\le3.5$.
Both matrices differ in Euclidean operator norm from the
all-ones matrix minus $2I$ by at most $d_*=0.34$. Indeed the
entry change of $N_c$ is bounded by $0.1(1+1.05)/1.94$ by
rationalizing the square roots.

Split along the constant unit vector and its orthogonal plane.
Write the four perturbation blocks as $a_0,B_0,C_1,D_0$.
The eigenvalue near one is $1+z$ with
$$
 z=a_0+B_0((3+z)I-D_0)^{-1}C_1 .
$$
On $|z|\le d_*$ the inverse costs at most $1/2$.
To see existence without assuming a fixed point in that disk,
first take $|z|\le1/2$. The inverse still costs at most $1/2$
and $0.34+0.34^2/2<1/2$. The map contracts by at most
$(0.34/2)^2$. Uniform iteration gives a holomorphic root.
The unperturbed matrix is normal, so the Neumann inverse outside
its two $d_*$ disks puts this root within $d_*$ of one and the
other roots near $-2$ (the simple scalar equation has derivative
of modulus below one). For real inputs the root is real by
uniqueness and is the top. For two perturbations at distance $t_0$
in norm the resolvent identity gives
$$
 |\Delta z|\le(1+d_*/2)^2 t_0+(d_*/2)^2|\Delta z|
 \quad\Longrightarrow\quad |\Delta z|\le1.5 t_0 .
$$
This works for nonsymmetric matrices. In particular
$|\lambda-r|\le24\delta$ on the entire polydisc.

## 4. Implicit derivatives, including the repeated index

Write $P_0=4ABC$, $r^2(T+r)=P_0$ from the determinant of
$rI-N_c$. For positive coordinates this gives the unique positive
root. It is increasing in each coordinate since
$(P_0)_i=P_0/i>r^2$ where $i$ in the denominator denotes its
coordinate. It vanishes when one coordinate vanishes. Set
$Q=r(2T+3r)$ and $S=2T+6r$. Differentiate the cubic directly
for $i,j,l\in\{A,B,C\}$:
$$
 Qr_i=(P_0)_i-r^2,\qquad
 Qr_{ij}=(P_0)_{ij}-S r_i r_j-2r(r_i+r_j),
$$
$$
 Qr_{ijl}=(P_0)_{ijl}-6r_i r_j r_l
 -2(r_i r_j+r_i r_l+r_j r_l)
 -S(r_{ij}r_l+r_{il}r_j+r_{jl}r_i)-2r(r_{ij}+r_{il}+r_{jl}).
$$
A repeated derivative of $P_0$ vanishes. In particular at
$A=B=C=1$ the triple $(r_{BC},r_{ABC},r_{BBC})$ is
$(4/27,4/81,-8/81)$. For the leading kernel $H_0=4r_{BC}/u$,
$$
 (H_0)_X=4(r_{BC}/(2A)-r_{ABC})/u,\qquad (H_0)_Y=-4r_{BBC}/u.
$$
An averaged transverse slope has the extra factor $h$ or $l$
of integral $1/2$. The three leading origin slopes are therefore
$8/81,16/81,16/81$. Omitting $1/u$ would give $-16/81$ for the
common slope. These are slopes in the sine squares.

Here are rational open enclosures throughout two real boxes, using
the companion program. The last column also holds for $Z$ by
exchange. Each row covers the entire box by interval operations.

| Upper bound on $X,Y,Z$ | Subdivisions per axis | $H_0$ | $(H_0)_X$ | $(H_0)_Y$ |
|---|---|---|---|---|
| $1/64$ | 12 | $(.580,.622)$ | $(.069,.135)$ | $(.368,.441)$ |
| $1/16$ | 20 | $(.558,.700)$ | $(.027,.211)$ | $(.327,.556)$ |

To reproduce, divide each coordinate into equal closed intervals.
On each cell enclose $r$ by its values at the two ordered corners.
At each corner the arithmetic mean $m_0=T/3$ bounds $r$ above
since $4m_0^3\ge P_0$. If $f$ is the common lower bound on all
three coordinates, $r\ge f$ by monotonicity and homogeneity.
Subtract $(4m_0^3-P_0)/(\xi(2T+3\xi))$ from $m_0$, with
$\xi\in[f,m_0]$ by the mean value theorem. This gives the
outward corner brackets. Use $A\le\sqrt A\le1$ and the ordinary
derivative formulas above with rational endpoints. In particular
the method needs no sign assumption on a third derivative.
A coarse enclosure can include zero merely through overestimation.

For $d_0=1/10-1/16$ Cauchy bounds the mixed derivative of
$\lambda-r$ by $24\delta/d_0^2$ and each further derivative by
$48\delta/d_0^3$. The factor two pays for the repeated index.
In $H-H_0$ the multiplier of $H_0$ is $wu/(u+\eta)-1$ with
absolute value at most $|w-1|+2\eta$ and derivative at most
$2\eta$. Since $u>0.96$ and $H_0$ and its first derivatives
cost below one, a common value bound is
$20(|w-1|+\eta+24\delta/d_0^2)<10^{-12}$.
Adding $20\cdot48\delta/d_0^3$ gives a first derivative bound
below $10^{-9}$. In particular, writing $p=16/27$ and $c_N$
for the continued origin, $|c_N-p|<10^{-12}$. The average obeys
$$
 \begin{array}{ll}
 [0,1/64]^3:& .068<R_X<.136,\quad .183<R_Y,R_Z<.221,\\
 [0,1/16]^3:& R_X>.026,\qquad R_Y,R_Z>.16 .
 \end{array}                                                     \tag{3}
$$
The ordered limiting symbol has the same bounds by Section 6.

## 5. Retaining the surplus away from zero

For $u\ge10^{-12}$ use the cubic audit, Sections 3 to 6:
$$
 R_0=4[r]/(uYZ),\qquad |R-wuR_0/(u+\eta)|\le132002\eta/(u+\eta).
$$
The leading argument there actually gives
$$
 R_0\ge p\left(1+X/8+(Y+Z)/96+J_0\right),\qquad
 J_0=\frac{BY}{(B+C)(1+B)}+\frac{CZ}{(B+C)(1+C)} .               \tag{4}
$$
Indeed in the integral with weight $8BC/(B+C)^3$ the constant
term after division by $YZ$ is
$2(2BC+B+C)/((B+C)(1+B)(1+C))=1+J_0$.
For the other terms keep the lower estimates from the cubic
audit, using positivity and the weight bounded below by $BC$.
At $B=C=0$ it suffices to drop $J_0$ and take limits.

Consider a point outside the larger box, so $V\ge1/16$.
For $u\ge1/2$ the multiplier differs from one by less than
$10^{-12}$ and the additive loss is below $10^{-12}$. With
$J_0$ dropped, the surplus over $c_N$ exceeds $V/400$ since
$p/96-16\cdot4\cdot10^{-12}>1/400$. In addition:
* If $X\ge1/16$, the increment inside the parentheses is at least
  $1/128$.
* If a transverse deficit is at least $5/8$, use $5/768$.
* Otherwise some transverse deficit, say $Y$, exceeds $1/16$
  with $B>3/8$. Since $B/((B+C)(1+B))\ge B/(2(1+B))>1/8$,
  the gain is at least $1/128+1/1536$.

Substitute only the stated lower increments before applying the
multiplier. Even the smallest gives $R-c_N>0.0036$ after all
errors. For $10^{-12}\le u\le1/2$ use $X\ge3/4$ and the
multiplier above $0.999$ to get $R>0.644$. Below that interval
use $D/(YZ)\ge2.85\beta+0.602\alpha u$ from the inner comparison.
It gives $R\ge0.602$ and $R\ge2.85$ at $u=0$.
Both regions clear $V/400$ and $0.0036$ since $V\le3$.
This step avoids differentiating at a crossing. Inside the box,
integrate (3) for $R-c_N\ge V/400$.

## 6. Periodic stabilization and the physical minimum

In the curvature audit, Section 2, the input and its connected
active faces at degree $j$ lift without extra identifications
when $N>2(j+1)$. Their span is at most $j+1$, and output links
lie in that connected union. For $N\ge36$ retain log degrees
$n<L_0=\lfloor N/4\rfloor$. Each factor meets this test and
the sum of the displacements is bounded by $3n/2<N/2$.
Thus the convolution of the lifted factors has no alias. All
these coefficients equal their infinite-grid counterparts.
This includes $b$, since the fixed fourth-degree terms can be
removed before reading an off-diagonal entry of $J$. The spatial
disk bound passes to the stabilized series termwise. By convergence
on physical grids it yields the limiting band near zero.

The operator difference of the two normalized tails costs at most
$6 C_0\delta q^{L_0-6}$. The scalar comparison in Section 3
then costs $9 C_0\delta q^{L_0-6}$. After mixed differentiation
and averaging,
$$
 |R_N-R_\infty|\le8\cdot9 C_0\delta q^{L_0-6}/d_0^2<2^{-N}
 \qquad\text{on }[0,1/16]^3,\quad N\ge36.
$$
Here $40(L_0-6)>N$ even at the last period before each multiple
of four. At larger angles take limits of physical inequalities
using ordered dispersion convergence. This proves the thermodynamic
bound and $c_\infty=R_*$. For any physical argument $V\ge8/N^2$
since $\sin(\pi/N)\ge2/N$. For $N\ge36$,
$2^{-N}<8/(2000N^2)$ by monotone comparison. For smaller periods
use $|c_N-R_*|<2\cdot10^{-12}<8/(2000N^2)$. The loss in either
case is below $V/2000$, yielding (1). Necessity for minimizing
sequences follows from (1). Conversely the requirement $YZ>0$ forces
$N\to\infty$ on any approaching subsequence of grids, and the
local extension and stabilization give convergence regardless
of relative speeds. The points defining $M_N$ show attainability
in the limit.

For $N\ge36$ put $h_N=\sin^2(\pi/N)\le10/N^2<1/64$.
Then $M_N-c_N<.442h_N$ by the first row of (3). Outside the
larger box the surplus over $M_N$ exceeds
$0.0036-4.42/N^2>1/(25N^2)$. Inside, any competing triple
increases at least one sine square by at least $h_N$, leaving
the others no smaller. For the transverse axes use
$\sin^2(2\pi/N)-h_N=(3-4h_N)h_N\ge h_N$ and monotonicity
through the half period. Thus (3) gives an excess above
$.026h_N>1/(25N^2)$. Independent sign flips preserve the rate.
With $g_1=\partial_Y R_\infty(0)=\partial_Z R_\infty(0)$,
analytic Taylor expansion and the exponential estimate yield
$$
 M_N=R_*+2g_1 h_N+O(N^{-4}),\qquad .183<g_1<.221 .
$$
In particular $N^2(M_N-R_*)\to2\pi^2 g_1$. The coefficient uses
the actual limiting ratio, without replacing it by the free one.

## 7. All smaller grids without trigonometric series

For $6\le N\le35$ retain every absolute triple with positive
transverse indices, including both transverse orders. A zero
common cosine uses the inner bound $2.85$. Otherwise
$u\ge\sin(\pi/(2N))\ge1/N$ so $R$ lies between
$(1\pm10^{-12})R_0\pm10^{-12}$ with matched signs.

The companion program computes cosine brackets from path spectra.
At $D_0=2^{72}$ the leading principal determinants for the path
on $N-1$ vertices with off-diagonal weights $D_0$, subtracted
from $2mI$, satisfy
$$
 p_0=1,\quad p_1=2m,\qquad p_{i+1}=2m p_i-D_0^2p_{i-1}.
$$
The sign changes ignoring zeros count eigenvalues strictly above
$2m$. Indeed elimination yields the successive pivot ratios.
At an internal zero its neighbors have opposite signs, preserving
one change under perturbation. At a terminal zero take the
right limit, since the derivative of the last pivot is positive
by the recursion $v_{i+1}=x-D_0^2/v_i$ where defined, extended
at earlier zeros by taking limits (the last two determinants
cannot vanish together). Equivalently use the sine eigenvectors,
whose eigenvalues $2D_0\cos(\pi j/N)$ strictly interlace those
of the preceding path. Thus binary counts bracket each cosine
within $1/D_0$. Handle $0$ and $\pi/2$ exactly.

For each triple enclose $r$ from $[0,1]$ by 36 interval steps
of the map $z\mapsto\sqrt{4ABC/(T+z)}$. It decreases in $z$
and increases in the three coordinates. Its fixed point stays
inside every new interval. The zero-product case is exact.
Integer square roots round outwards, and the program checks
width below $128/D_0$ before differencing. For $[r]$ use the
opposite endpoints on negative terms and on the denominator,
checking positivity. Compare with the upper endpoint at the
candidate including both Wilson allowances. Weight by two per
nonzero index strictly below the half period, one otherwise.
The count is $N(N-1)^2$ at each period. All nonwinners satisfy
(2). This covers small grids without an index cutoff.

Run `fixed_audit.py` with ordinary Python and assertions enabled.
The calculation covers 367580 physical points including 6535 on
the common seam and 120 minimizers over 30 periods. The doubled
lift check separately covers 32953 phase comparisons and 31 ties.
The ten Lean statements verify scalar consequences. Neither the
program nor those statements establish the Wilson inputs or the
analytic argument by themselves.

This internal check finds no failure in the stated theorem.
The extra uniform separation in (2) and the stronger estimates
here await independent scrutiny. We do not infer exact equality
to $16/27$ at positive $s$, an optimal range of couplings, a
larger energy gap or removal of the regulator. The earlier
centered contraction, band and gap retain their fixed-spacing
scope. There is no microscopic TECT identification, experimental
validation, external peer review or continuum Yang-Mills conclusion.
