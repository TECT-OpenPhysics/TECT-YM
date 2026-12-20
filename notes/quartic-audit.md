# A characteristic and Haar audit of the lowest plaquette quartic

## 1. Result and common inputs

We audited the [directional result](https://github.com/TECT-OpenPhysics/TECT-YM/commit/9bb49ecb807cf8528cf1b8cc576f7e41885e3d00)
using a physical spectral pencil, a two by two determinant and a
difference on allowed characters. The sign, the directional ordering
and the sharp Gaussian window survive. We also obtain a sharper
estimate by evaluating the spatial degree-six coefficient at the
divided temporal endpoint. This last refinement and its application
to the mixed coefficient are exploratory extensions of the audit.

Use the stationary four-dimensional Euclidean SU(2) Wilson model.
Space is a periodic cube of period $N\ge5$ before the local limit.
Time is two-sided with reflection about zero. Use the entire invariant
row in product probability Haar space, without fixing gauge or
truncating spins. For the spatial fundamental half traces $P_i(y)$
with normal $i$ let $U=\sum P_i(y)$, $M=\exp(sU/2)$,
$K=M A_t M$, $L=K/\lambda_0(K)$. The free kernel is the product of
normalized one-link densities proportional to $\exp(t X\cdot Y)$
on unit quaternions. Keep $0<t\le13/10$, $0<s\le2^{-62}$ and
fixed positive spatial spacing $\ell$ and time step $a$.
Physical momentum is $p/\ell$, physical time is $\tau=na$.
Set $k=I_2(t)/I_1(t)$, $b=k^4$, $x_0=k^2$, $j_0=I_3(t)/I_1(t)$
using modified Bessel functions. Write

$$
 C_2=3\left(\frac{x_0}{4(1-x_0)}+\frac{3x_0j_0}{4(1-x_0j_0)}
                  -\frac{x_0^2}{1-x_0^2}\right),\qquad
 \alpha=C_2s^2/12,\quad \beta=s^4/256,\quad F=12(\alpha+\beta).
$$

Here are the analytic inputs carried over from the preceding edition.

* The momentum audit, Sections 2 to 7, supplies the centered band,
  the physical overlaps, the limiting measures and the quadratic
  hopping. The three upper eigenvalues on the grids are $b$ times
  the roots of the divided graph matrix $B$, in $[127/128,129/128]$
  after division. All other centered rates are at most $73b/128$.
  The centered contraction is $15/16$. We use $t^2/50\le C_2\le t^2/4$
  and hence $0<F<2^{-124}$.
* The curvature audit, Sections 1 to 6, supplies the invariant graph
  over full square traces in the sheet-even analytic construction,
  its absolute row bounds, coefficient localization, the cube
  clocks and the exponential moment bound. The graph represents
  the whole upper cluster on the physical invariant row at these
  periods. The global audit supplies the unique minimum at zero,
  the gap $\Delta=E_1(0)$, the positive local weight and, together
  with the curvature result, $F/7<D=a\kappa<F/4$.
* The moving saddle audit, Sections 4 to 6, supplies the small-speed
  integral with its boundary and amplitude bounds. These physical
  and analytic inputs are shared. This is an internal mathematical
  audit, with no external validation assumed.

For unit $v$ let
$a(E_1(\rho v)-E_1(0))=D\rho^2/2+E_4(v)\rho^4+O(F\rho^6)$.
Put $L_a=E_4(1,0,0)$ and $L_d=E_4((1,1,1)/\sqrt3)$.
We obtain the following bounds, including for shortest-lift
coefficients at finite volume.

$$
 -F/140<E_4(v)<-F/440,\qquad L_d-L_a>F/460.                     \tag{1}
$$

Define a corrected reference by
$\beta_c=\beta(1-5s^2/12)$, $F_c=12(\alpha+\beta_c)$,
$H=12\alpha/F_c$. In particular $0.99F<F_c\le F$.
For $H\ge10^{-26}$ the coefficient of each $p_i^2p_j^2$, $i<j$,
satisfies $3L_d-L_a<-HF_c/500$. This condition is also sufficient
when imposed on the old fraction $12\alpha/F$, which is smaller.
No sign of that single coefficient is inferred below our test.

## 2. Which determinant describes a physical measurement?

At an allowed momentum let $\Psi$ have three columns obtained by
applying the centered half traces to the Haar-unit Perron vector.
Use $N^{-3/2}$ times the sum with phase at the face center
$y+\sum_{j\ne i}\hat e_j/2$. Let $\Pi$ be the physical orthogonal
projection on the three-dimensional band. Put
$W=\Psi^*\Pi\Psi$, $Z=\Psi^*\Pi (L/b)\Pi\Psi$.
The estimate $\|W-I/4\|\le2^{55}s^2$ ensures invertibility.
The columns $\Pi\Psi W^{-1/2}$ are orthonormal and onto that band.
Thus, with multiplicities,

$$
 \det(zW-Z)/\det W=\det(zI-W^{-1/2}ZW^{-1/2})=\det(zI-B(p)).
$$

The last equality uses the stationary intertwiner with its Perron
component removed. The derivative of normalization is a vacuum
multiple. No estimate of the condition number of this intertwiner
enters. The left side also passes to the limiting physical matrices
by the separated spectral cut. In particular this identity needs
neither a derivative of a finite-grid Gram matrix nor its extension
off that grid. Keep both opposite characters and the sign conjugations
under reciprocal shifts. Their determinants agree where symmetry
requires it, with no doubling of a real self-opposite character.

Let $u=(1,1,1)^T/\sqrt3$, $Q=I-uu^T$ and
$B(0)=ruu^T+r_d Q$. Denote the split by $\gamma=r-r_d$.
Section 4 verifies positivity. Along the first axis the exchange
of transverse labels forces the exact matrix to be

$$
 \begin{pmatrix}m&l&l\\ n'&b'&c\\ n'&c&b'\end{pmatrix}.
$$

The transverse antisymmetric eigenvalue is $b'-c$. In the remaining
plane use $u$ and $(2,-1,-1)^T/\sqrt6$. Write $z=\rho^2$ and let
subscripts 2 and 4 denote coefficients of $z,z^2$, respectively.
The first diagonal entry is the mean row sum $J$ and the second
is $K'$ with $K'(0)=r_d$. The product of the off-diagonal entries is
$2RS/9$ where

$$
 R=m+2l-n'-b'-c,\qquad S=m+2n'-l-b'-c.
$$

They are the row and column contrasts. Each vanishes at zero.
Reflections make all entries even. Substitution in
$(\lambda-J)(\lambda-K')=2RS/9$ gives

$$
 r_2=J_2,\qquad r_{4,a}=J_4+2R_2 S_2/(9\gamma).                 \tag{2}
$$

The other state is retained as a determinant factor and decouples
by symmetry. On the body diagonal all permutations commute with
the graph, so $r_{4,d}=J_4$ there. In arbitrary directions the
coefficient must be affine in $X=\sum_i v_i^4$ on the unit sphere.
Indeed the simple branch is analytic and invariant under signed
permutations, and the two quartic invariants are $\sum p_i^4$ and
$\sum_{i<j}p_i^2p_j^2$. This recovers the whole polynomial from two
characteristic calculations.

Now $aE_1=-\log(b\lambda)$, with $b\lambda$ already divided by the
actual Perron eigenvalue. Comparing the exponential series gives
$r_2=-rD/2$ and

$$
 E_4(v)=-r_4(v)/r+D^2/8,\quad
 E_4(p)=L_a\sum p_i^4+(3L_d-L_a)\sum_{i<j}p_i^2p_j^2.           \tag{3}
$$

Physical quartic units require $\ell^4/a$. Neither a square in (2)
nor omitting the logarithm correction in (3) is justified.

## 3. The extra spatial order at the divided endpoint

The following calculation is used only for Taylor coefficients.
Neither $t=0$ nor $s=0$ is a physical point of (1).

Allow distinct face variables. Conjugation by an independent sign
on one link preserves Haar measure, commutes with the free kernel
and changes the signs of the incident couplings. It preserves exact
supports, gauge invariance and the sheet sector. The unique stationary
solution, tangent, contour and graph over squares therefore transform
covariantly. The square basis changes by the incident signs.
Thus each monomial of spatial degree $j$, together with its two
external squares, uses each link evenly. On projection to any
coordinate plane the binary boundary is zero, so the projected
two-chain is empty or the whole plane. For at most nine occurrences
the latter costs $N^2\ge25$. Every column of parallel squares has
even parity. In particular all odd degrees through seven vanish.

For at most eight occurrences a nonempty set of faces of odd
multiplicity must be a unit cube. If a normal is missing, closure
forces entire strips parallel to that axis. A nonempty transverse
cycle needs at least three strips, costing at least $3N$. Otherwise
the counts by normal can only be $(2,2,2)$ or $(4,2,2)$ up to order.
In the first case each of the four edges of one square must be
matched by a distinct transverse square. Its parallel partner has
the same projection and requires the same four matches. They join
corresponding edges one step apart. In the second case four parallel
squares occupy at most two projected columns. Each can have at most
one same-plane neighbor among the four. At least twelve edges need
transverse matches, but the other four squares can supply at most
eight such edges. This includes seams.

At the divided endpoint the free tangent before division vanishes,
and after division it is square projection. Thus the graph reduces
to the square compression of the derivative of normalized spatial
multiplication at the constant input. A square coordinate is its
Haar coefficient, since each proper part is a forest. Consequently
the graph is the full-trace covariance, i.e. four times the Hessian
in the half-trace couplings of $\log\int e^{\sum s_f P_f}$.

Divide each exponential by its single-face Haar integral.
Every positive-order coefficient has mean zero on a private link.
For all-even terms through total degree eight at most four distinct
squares occur. Each has a private link since any two share at most
one. In the cube case an extra pair on a face outside that cube
also has a private link. Indeed such a square has at least one
edge outside the unit cube skeleton, also on the period-five torus.
Hence the normalized integral starts at degree six, and taking its
log introduces no products through degree eight. The removed
single-face logarithms contribute only scalar diagonals after
homogeneous specialization.

The cube term with six distinct faces has coefficient
$2^{8-12-6}=2^{-10}$ by pairing fundamental edges with outward
orientations. One index sum survives at each vertex. At degree
eight one cube face occurs three times. For $P$ a half trace the
normalized third coefficient is $P^3/6-P/8$, since
$\int P^2=1/4$. Only its fundamental projection contributes by
integration on an edge shared with a linear face. Haar probability
gives $\int P^4=1/8$ (the first coordinate of a uniform unit
quaternion), so that projection is $-P/24$. The mixed part of the
log for a cube $C$ through degree eight is therefore

$$
 2^{-10}\prod_{f\in C}s_f\left(1-\frac1{24}\sum_{f\in C}s_f^2\right).
$$

For derivatives at two **different** faces the multiplicities are
$3,3,1,1,1,1$ as the tripled face varies. This gives
$4\cdot2^{-10}s^4(1-10s^2/24)=\beta_c$ per common cube, the same
for adjacent and opposite faces. Equal external faces give a
translation and rotation invariant scalar at equal couplings.
This scalar is included before estimating the remaining error.

## 4. An error proportional to the shared fraction plus a spatial tail

Write $B=gI+T+Y$ where $g$ includes the scalar terms at orders
zero, two and the divided endpoint orders four and six just specified.
With $c_i=\cos(p_i/2)$,

$$
 T_{ii}=2\alpha\sum_{j\ne i}\cos p_j+2\beta_c\cos p_i,\qquad
 T_{ij}=4(\alpha+\beta_c)c_i c_j\quad(i\ne j).
$$

At positive $t$ the actual cube clocks for six distinct faces
differ between adjacent and opposite faces. They and every
repeated-face correction to the endpoint, including any scalar
change, are paid for in $Y$. For a finite clock check, starting
at one external face grow a subset of the six cube faces by any
nonempty tied group of the four internal labels. Until all four
are added, a new interior cut with $m$ crossing edges receives
$x_0^{m/2-2}/(1-x_0^{m/2-2})$ by summing positive time gaps.
This checks the two slope polynomials of the curvature audit
without adding them to the reference a second time.

Use the largest absolute row sum over all faces, weighting a center
displacement by $\max(1,d^4)$ with $d=\|\delta\|_\infty$.
Take shortest lifts, splitting independent tied coordinates equally.
The lifts agree on characters. Reflection averaging kills odd moments
at ties and preserves even ones. A marked coefficient of degree $j$
has $d\le j+1$ by its connected face chain. The analytic row estimate
is $A_0 R_*^{-j}$ before weighting, $A_0=28/251$, $R_*=2^{-17}$.
For each of degrees four and six the difference from the divided
endpoint costs at most $128t^2$ times this bound. Indeed even
analyticity on $|t|\le1/4$ costs $16t^2/(1-16t^2)$ up to $1/8$,
and two separate bounds suffice thereafter. With $q=s/R_*$,

$$
 |Y|_4\le A_0\left[128t^2(5^4 q^4+7^4 q^6)
                        +\frac{9^4 q^8}{1-2q}\right]
 < e F_c,\qquad e=10^{-11}H+10^{-29}.                          \tag{4}
$$

The tail starts at eight and $(10/9)^4<2$. Divide the first
summand by $t^2s^2/50\le HF_c$, and the second by
$0.99(3s^4/64)<F_c$. Both ratios increase with $s$. At the upper
endpoint they are less than $6.20\cdot10^{-12}$ and
$3.04\cdot10^{-30}$ respectively, by rational calculation.
This estimate also pays for all lower moments and every fourth
partial at real momenta. There is no factor counting grid points.
At zero $Y$ is permutation invariant, so
$|\gamma-F_c|\le2eF_c$ by its row bound.

On the axis the reference has quadratic contrasts
$R_{2,*}=S_{2,*}=(\alpha-3\beta_c)/2$, at most $F_c/8$ in modulus.
Indeed the first row sum changes by
$2\beta_c(\cos\rho-1)+8(\alpha+\beta_c)(\cos(\rho/2)-1)$
and a transverse one by
$2\alpha(\cos\rho-1)+4(\alpha+\beta_c)(\cos(\rho/2)-1)$.
On the diagonal the change in each row sum is
$(8\alpha+6\beta_c)(\cos(\rho/\sqrt3)-1)$.
Taking the fourth coefficients and adding (2) yields

$$
 f_a=\frac{12-12H+32H^2/3}{1728},\qquad
 f_d=\frac{4+4H/3}{1728}
$$

for the two reference fourth rate coefficients divided by $F_c$.
In particular $H=3/4$ cancels the reference coupling between
sectors, without cancelling the quartic.

The axial quadratic error has absolute row sum at most $eF_c/2$.
Thus its row contrast costs $eF_c$, and its column contrast costs
at most the sum over all three rows, $3eF_c/2$.
The axial direct fourth term costs $eF_c/24$. Consequently

$$
 \left|r_{4,a}/F_c-f_a\right|
 \le e/24+\frac{2}{9}\frac{5e/16+3e^2/2+2e/64}{1-2e}<e/8.
$$

Here $2e/64$ pays for replacing the denominator. On the diagonal
the sign average of $(v\cdot\delta)^4$ is bounded by
$(3+6\cdot3)d^4/9=7d^4/3$, hence the error is at most $7e/72<e/8$.
The affine interpolation has nonnegative weights $(3X-1)/2$ and
$3(1-X)/2$, so the bound extends to all directions.

For the two endpoints
$1/432\le f_d<f_a\le1/144$ by convexity of $f_a$ and
$1728(f_a-f_d)=2[16(H-5/8)^2+23/4]/3$.
Since $D^2/(4F_c)<10^{-38}$ and $127/128\le r\le129/128$,
the lower margins for $-E_4/F$ and $(L_d-L_a)/F$ are respectively

$$
 0.99\left[\frac{128}{129}(1/432-e/8)-10^{-38}\right]>1/440,
 \qquad 0.99\frac{128}{129}(23/10368-e/4)>1/460.
$$

The upper bound for $-E_4/F$ is $(128/127)(1/144+e/8)<1/140$.
For the mixed monomial,
$3f_d-f_a=H(1-2H/3)/108\ge H/324$. For $H\ge10^{-26}$,

$$
 -\frac{3L_d-L_a}{F_c}>
 \frac{128}{129}(H/324-e/2)-10^{-38}>H/500.                     \tag{5}
$$

In the limit of very small $H$ the absolute spatial tail in (4)
can exceed the signal in (5). This is the first loss in this
additional sign test. No zero or reversal has been established.
The original assertions in (1) are unaffected.

## 5. A test using only four physical characters

For $N>2(j+1)$ the lifted marked coefficients agree with those at
larger volumes by the connected support argument. For $N\ge17$ put
$m=\lfloor(N-1)/2\rfloor$. The difference of fourth weighted rows
is at most $2A_0(m+1)^4q^m/(1-2q)$. Thus (2) and (3) converge at fixed
couplings. For the Taylor tail we use the original, uncorrected
reference with $\beta$ and exponential error $\sum 2^d|Y_{\rm old}|
\le F/8192$ in every row. On the complex polydisk of radius $1/16$,
the reference changes in operator norm by at most $F/15$ since
the hopping displacements have one-norm one, the mass is at most
$F$, and the matrix is symmetric. The error costs at most
$\sqrt3 F/8192$ since $3/16<\log 2$. The resolvent circle of radius
$F/2$ about the simple zero-momentum reference root stays open by
the Neumann series. The moving root and its actual zero value each
stay within $F/8$ of that reference root by normality there.
Consequently the analytic log difference has modulus at most $F$
using $r\ge127/128$. This argument also works at the limit.

Set $e_j=aE_{1,N}(jp)$ on the grid, $p=\rho v$,
$0<\rho\le1/96$. Compute

$$
 U_N(p)=\frac{28e_0-39e_1+12e_2-e_3}{72\rho^4}.
$$

The even moments of the numerator weights through order eight
are $0,0,72,0,-3528$. Cauchy bounds each log tail after degree
six by $2F(16j\rho)^8$. Therefore

$$
 |U_N(p)-E_{4,N}(v)|\le270\cdot16^8 F\rho^4 .
$$

The errors from subtracting an infinite-volume gap or curvature
are absent. For grid sequences approaching zero with convergent
directions this proves the physical limit, including the factor
nine in $\rho^4$ between the first diagonal and first axis.
A term $(1-\cos Np_1)^2/N^4$ would vanish on the grid while
adding $1/4$ to an axial Taylor coefficient. It violates the
uniform analytic bounds. The difference uses no such interpolation.

## 6. Site sequences and a sharp window

Take infinite volume first. Write
$G=w_i(0)e^{-\Delta\tau-|x|^2/(2Dn)}/(2\pi Dn)^{3/2}$
for the same-normal connected correlation approximation in lattice
sites, with $w_i(0)>2/25$. For any $|x|=o(n)$, the small-speed
saddle has $h=x/(Dn)+O(|x/n|^3)$. In its Legendre transform the
linear variation of the quadratic optimum vanishes. Since the
continued logarithmic generator is
$D|h|^2/2-E_4(h)+O(|h|^6)$, the rate at speed $u'=x/n$ is
$|u'|^2/(2D)+E_4(u')/D^4+O(|u'|^6)$.
The even nonzero amplitude changes relatively by $O(|u'|^2)$.
The moving saddle bound therefore gives eventual positivity and

$$
 \log(C_i(x,n)/G)=-\frac{E_4(x)}{D^4 n^3}
       +O(|x|^6/n^5+|x|^2/n^2+1/n).
$$

At bounded $x/(\sqrt D\, n^{3/4})\to v$ this gives
$\exp[-E_4(v)/D^2]$ for the ratio, strictly above one for $v\ne0$.
At equal scaled length $l>0$ the axis-to-diagonal contrast of
these limiting ratios exceeds $\exp(Fl^4/(460D^2))$.
Use each actual rounded site's Gaussian.

If a sublinear sequence has $|x|\ge c n^{3/4}$ along a subsequence
with $c>0$, the errors relative to $|x|^4/n^3$ are bounded there by
a constant times $|x|^2/n^2+n/|x|^2+n^2/|x|^4=o(1)$.
By (1) the ratio stays above one by a positive margin there,
and diverges when the scaled length tends to infinity. Thus for
**every sublinear site sequence**, even with oscillating directions,
relative convergence to one holds exactly for $|x|=o(n^{3/4})$.
Uniformity on smaller balls follows by the same bound or by choosing
a violating site on a subsequence. Larger nonmonotone radii admit
rounded axial sites on a subsequence at a fixed smaller positive
scaled length. This recovers the exact criterion on balls.

## 7. Verification boundary

The finite controls count exposed edges, project the Haar cubic,
differentiate six insertions, sum tied clock orders, test hostile
matrices and check the rational margins, lifts and stencil.
Six Lean statements cover scalar algebra. These checks do not
establish the analytic hypotheses, classify every infinite-volume
state or provide external review. The fixed-spacing gap, positive
effective mass and contraction enter with their previous scope.
There is no microscopic TECT derivation, normalizable state at
the threshold, regulator-uniform continuum inference or solution
of the continuum Yang-Mills mass-gap problem asserted here.
