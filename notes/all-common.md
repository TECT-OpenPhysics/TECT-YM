# Energy saving for every common momentum at fixed temporal coupling

## 1. Result

In the four-dimensional Euclidean SU(2) Wilson model, fix the
spatial and temporal spacings $\ell,a>0$, with $\hbar=1$.
Take periodic spatial cubes of side $N\ge6$ or the thermodynamic
dispersion. Use the full gauge invariant Haar row, all representations,
no gauge fixing and stationary two-sided time reflected at zero.
Let $E(x,y,z)$ be the least centered energy in the physical momentum
sector $(x,y,z)/\ell$ of the plaquette band. All angles are taken
modulo $2\pi$. At finite volume they must be grid angles.

For any choice of common axis set
$$
 [h]=h(x,y,z)+h(x,0,0)-h(x,y,0)-h(x,0,z),\qquad D=-a[E],
$$
$$
 u=|\cos(x/2)|,\quad A=u^2,\quad B=\cos^2(y/2),\quad C=\cos^2(z/2),
 \qquad Y=1-B,\quad Z=1-C.
$$
For the temporal coupling $t$ and spatial coupling $s$ put
$k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$ using modified
Bessel functions, and $d(r)=r/(1-r)$. Define
$$
 \alpha=\frac{s^2}{16}\{d(v)+3d(vj)-4d(v^2)\},\qquad
 \beta=s^4/256 .
$$
An explicit sufficient condition, independent of all three momenta
and of the volume, is
$$
 0<t\le13/10,\qquad 0<s\le\min(2^{-62},10^{-10}t).               \tag{1}
$$
Under (1) the following holds on the **entire momentum torus**:
$$
 \boxed{D>YZ(2.79\beta+0.58\alpha u)\qquad(YZ>0).}              \tag{2}
$$
At $YZ=0$ one has $D=0$ exactly. Thus the cost of adding $z$
with $y$ already present is strictly smaller than without $y$
when the two increments are nonzero. Their difference in energy
units is $D/a$. This statement does not require either individual
cost to be positive. The stronger earlier estimate in the narrow
strip remains available under its own hypotheses.

There is also a sharp asymptotic statement. For every fixed allowed
$t>0$, in the limiting dispersion,
$$
 \boxed{\lim_{s\downarrow0}\ \inf_{x,y,z\mid YZ>0}
   \frac{D}{YZ(\alpha u+\beta)}=\frac{16}{27}.}                  \tag{3}
$$
The same holds for the infimum over all physical grids $N\ge6$
taken together. We do not assert the sharp limit at each fixed $N$.

## 2. Physical and analytic inputs

For full fundamental traces take $M=\exp(s\sum_f\chi_f/4)$,
$K=M A_t M$ with temporal probability kernel proportional per
quaternion link to $\exp(t X\cdot Y)$. For the positive Haar-unit
Perron vector $\Omega$ and actual eigenvalue $\Lambda$ use
$K(\Omega f)/(\Lambda\Omega)$ in density $\Omega^2$. Multiplication
by $\Omega$ carries this to $K/\Lambda$ and centering removes the
Perron line. The original time is $na$ after $n$ steps.
The Perron denominator is included before extracting the band.
The two Fourier normalizations $N^{-3/2}$ cancel the origin count.

We use the following previously derived inputs at fixed spacing.

* The [momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/6b9a07134f1025f28aa6eb03d1a886e40978b2b7/notes/momentum-audit.md),
  Sections 2 through 6, and the [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/6b9a07134f1025f28aa6eb03d1a886e40978b2b7/notes/curvature-audit.md),
  Sections 1 and 2, give the normalized creator graph $G$, its
  physical identification, deletion of disconnected face variables
  and the thermodynamic band. At each character its three rates
  after division also by $k^4$ are real in $[127/128,129/128]$.
  The other centered rates are at most $73/128$. Thus the largest
  eigenvalue of $\log G$ is $-aE-4\log k$, also at crossings.
* Sections 2 through 4 and 6 of the
  [radius audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/6b9a07134f1025f28aa6eb03d1a886e40978b2b7/notes/radius-audit.md)
  give the log polynomial at nonconstant characters and the
  bounds on its coefficients. The [endpoint audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/6b9a07134f1025f28aa6eb03d1a886e40978b2b7/notes/q2-audit.md)
  supplies the sharp leading comparison, including its sharpness
  sequence, and $\alpha\ge s^2t^2/600$.
* We use the [strip audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/6b9a07134f1025f28aa6eb03d1a886e40978b2b7/notes/strip-audit.md),
  Sections 2 and 3 for the full spatial bounds, and its weighted
  formula (3) and Section 7 for $u\le10^{-12}$. The new argument
  treats the complement and joins the estimates.

In particular with $c=(u,\sqrt B,\sqrt C)^t$ on principal lifts, write
$$
 T=A+B+C,\quad L=T-1,\quad N_c=cc^t-2\operatorname{diag}(A,B,C),
 \quad J=4(LI+N_c),
$$
$$
 O=4\operatorname{diag}(A,B,C)-2I,\qquad
 J_\perp=4(cc^t-\operatorname{diag}(A,B,C)).
$$
Through degree four the log polynomial on nonconstant characters is
$$
 gI+bJ+\beta(P_o O+P J_\perp+m J^2).                            \tag{4}
$$
Here $g,b$ include degrees through four, $b=\alpha+O_t(s^4)$,
$0.999\alpha<b<1.001\alpha$, $1\le P_o<3.01$, $0.78<P<3$,
$S=P_o+P\ge2+18v$, $|m|\le4.21v^2<0.052$, and $v<1/9$.
The estimate for $b$ holds on both parities using the test
$(2\pi/N,0,0)$. Its $O_t(s^4)$ bound is uniform since the
degree-four graph coefficients are bounded in spatial rows
and $J_{23}=4$ at that test momentum. In what follows
$$
 \beta/\alpha\le2.35\cdot10^{-20},\qquad
 \delta=\beta/b<2.4\cdot10^{-20},\qquad \sigma=(2^{62}s)^2\le1 .
$$

## 3. Why the fourth-order formula includes momentum zero

At zero character the subtraction in the derivative of normalization
cannot simply be omitted. We prove (4) at zero using spatial support
of the **normalized** graph. Use independent face parameters for
this argument only. Flipping any link by the center sign commutes
with the free map and sends each incident coupling to its negative.
On exact support coordinates this is the corresponding local change
of variables, since it preserves the constant and the zero-mean
subspace on every link. The stationary map, its derivative, the
contour and graph inversion are equivariant. At the square endpoints
$f,g$ this inserts the two face signs. Thus for a nonzero degree-four
graph monomial each link occurs evenly among its four inserted
faces and the two endpoint faces.

For distinct endpoints there are just two possibilities.

1. The odd-multiplicity faces form the boundary of a cube, by the
   six-face classification in Section 6 of the momentum audit.
   Both endpoints are among them, at max distance at most one.
2. All multiplicities are even. The insertions are $f,g,l,l$
   including possible repeats of the endpoints. The normalized
   deletion rule forces the active faces to be connected to the
   input by shared links. Hence a chain of at most two shared-link
   moves connects the endpoints.

Thus the range is at most two, as it is for the degree-four log
term from the square of the second coefficient. The odd orders
one, three and five vanish by link parity and binary projection
as in the momentum audit. The polynomial (4) itself has range
at most two. Any difference supported only at the zero character
would have constant spatial coefficients for each pair of normals,
by discrete Fourier inversion in the anchor coordinates. For
each pair choose an axis where the center offsets agree and
translate the anchors by three on that axis. The shortest distance
is three even at period six. The coefficient there is zero on
both sides. Hence the constant difference vanishes. This argument
includes the physical vacuum normalization at zero and makes no
claim of equality of unnormalized eigenvectors.

## 4. A relative estimate for the outer region

Subtract $g+4bL+\beta(-2P_o+16mL^2)$ from $\log G$ and divide
by $4b$. The resulting matrix is $F=N_c+E_*$ with
$$
 (E_*)_{ii}=\delta c_i^2(P_o+4m(2-T))+U_{ii},\qquad
 (E_*)_{ij}=\delta c_i c_j(P+4m(T-2+2c_k^2))+U_{ij},
$$
for distinct $i,j,k$. The remaining spatial tail $U$ starts at
degree six before division. Write $r$ for the top of $N_c$ and
$\lambda$ for the top of $F$. Since $[L^2]=2YZ$,
$$
 D=4b[\lambda]+32\beta mYZ .                                   \tag{5}
$$
For $ABC>0$, the leading cubic is
$r^2(T+r)=4ABC$ with one positive root and two negative roots.
With a zero cosine use $r=0$ by the negative rank-one block or
the zero matrix. In particular $r\ge u\sqrt{BC}$ since $T+r\le4$.
The endpoint audit gives
$$
 [r]\ge(4/27)uYZ .                                              \tag{6}
$$

Here is the estimate that allows arbitrarily small increments.
For $u\ge10^{-12}$ we claim
$$
 \boxed{|[\lambda-r]|\le 10^5\delta YZ.}                        \tag{7}
$$
In general a uniform error at four points does not prove this.

Use the symmetric shortest lifts of the **tail only**, splitting
ties independently in each coordinate. They preserve the grid
phases for even and odd periods. Reflections pair each coordinate
into cosines, while reciprocal shifts conjugate the matrix by the
center signs. By (4) of the strip audit the absolute row sum
of the tail with weight $(n/6)^4$ at degree $n$ summed from
six on is below $10^{-10}\delta\sigma$. Frequencies are bounded
by $3n/2$. An entry off the diagonal has odd half frequencies on
its two differing axes. Extracting each half cosine costs at most
twice the frequency by the multiple-angle sine bound. Thus
$|U_{ij}|\le324\cdot10^{-10}\delta c_i c_j$ for $i\ne j$.
All off-diagonals of $F$ are between
$(1-5\delta)c_i c_j$ and $(1+5\delta)c_i c_j$, including zero.

For real interpolated values select the largest real part.
It is a real eigenvalue since a scalar shift makes $F$ nonnegative.
This agrees with the physical top on the grid and varies continuously
even on a reducible face. We have $\|E_*\|_2\le20\delta$.
Along $N_c+\theta E_*$ for $0\le\theta\le1$, the symmetric
resolvent puts the roots in disks of radius $20\delta$ about
the original three eigenvalues. Each connected component of
the disks retains the count of its roots. The component containing
$r$ extends at most five radii below it in real part. Consequently
$$
 |\lambda-r|\le100\delta.                                      \tag{8}
$$
If $B,C\le3/4$, four values suffice since $YZ\ge1/16$.

## 5. A contour adapted to varying rows and columns

At $B,C\ge1/2$ keep both variables. On $B\ge3/4$ and
$C\le1/2$ vary only $B$, and use the exchanged choice on the
other edge. At a point with $r\ge1000\delta$ we claim
$$
 |(\lambda-r)_B|\le3750\delta,\qquad
 |(\lambda-r)_{BC}|\le93750\delta                               \tag{9}
$$
for the derivatives retained. The first rectangle always qualifies
since $r\ge u/2$. The important feature is the absence of any
factor $1/u$ in these two estimates.

At a base point use formal increments $h_i$ in the active variables
with $h_i^2=0$, retaining the mixed product. Take the sum of the
operator norms of the coefficients weighted by $l^{\rm degree}$
with $l=1/25$. This truncated Taylor norm is submultiplicative.
Use a diagonal $Q$ with entries $\sqrt{1+h_i/B_i}$ in the
active slots $B_i=B,C$ and one elsewhere. The varied core is
**exactly** $Q N_c Q$. It is important that the tail has not
been assumed to scale this way. For the varied error write
$V=Q^{-1}E_*(h)Q^{-1}$. We have
$$
 \|Q^{-2}-I\|\le 2l/(1/2-l),\qquad \|V\|\le20\delta .           \tag{10}
$$
Indeed each half cosine costs at most 1.04 in scalar jet norm,
each polynomial coefficient inside parentheses in Section 4
at most 4.1, and each reciprocal diagonal of $Q$ at most 1.1.
For the tail an active derivative of a frequency $f$ costs
$3f^2$ by the Chebyshev polynomial in the half cosine.
Its entry cost is at most
$10^{-10}(1+243l)^2\delta$. In the polynomial part the half cosines become constant after
multiplication by $Q^{-1}$ on both sides. The remaining coefficient
is affine, with value at most 4 and each derivative at most
$12|m|$. Thus its matrix jet costs at most
$3(4+24l|m|)\delta$, using three times the maximum entry for
each monomial separately. For the tail even the sum over all nine entries
costs less than $10^{-6}\delta$ after the reciprocal factors.
This proves (10).

Integrate on $|\zeta-r|=r/2$ with $r$ fixed at the base point.
For $0\le\theta\le1$ use the pencil
$$
 P_\theta=\zeta Q^{-2}-N_c-\theta V.
$$
The unperturbed inverse costs at most $2/r$ since the other two
eigenvalues are nonpositive. The pencil perturbation costs at most
$$
 (3r/2)\,2l/(1/2-l)+20\delta<0.3r,
$$
so $\|P_\theta^{-1}\|\le5/r$. The contour encloses one simple
root, the top by the disk argument and continuity. The Taylor
coefficients computed on this fixed contour are the real
derivatives at the base point. Indeed the resolvent is smooth
on a neighborhood by invertibility on the circle, and the
retained derivatives of the spatial series converge absolutely.
The derivative in $\theta$ of the enclosed eigenvalue is
the integral of $\operatorname{tr}(P_\theta^{-1}V)$ divided by
$2\pi i$ by the simple spectral projection formula and cyclicity.
Integrating in $\theta$ yields
$$
 \|\lambda(h)-r(h)\|
 \le (r/2)\,3(5/r)\,20\delta=150\delta .
$$
This proves (9). Varying $N_c$ additively in the unscaled
resolvent could lose inverse powers of a small $r$. A first
budget using a quarter-radius contour at scale $1/50$ gave
$240000$ for the mixed constant, above the chosen $100000$.
The half-radius calculation above pays the full mixed cost.

## 6. The last edge without an internal gap

Let $B\ge3/4$, $0<C\le1/2$ and $r<1000\delta$ with
$u\ge10^{-12}$. The previous contour need not separate two
roots here. All off-diagonals of $F$ are positive. A scalar shift
gives positive left and right top vectors $w,v_*$ of Euclidean
norm one. We first show
$$
 w^t v_*>1/2 .
$$
Order $w_i/v_{*,i}$ increasingly and put
$K_*=(1+5\delta)/(1-5\delta)$. For any cut between successive
indices the sum of $w_i F_{ij}v_{*,j}$ over outgoing pairs equals
the sum over reversed pairs by the two eigenvector equations.
If the ratios jumped by more than $K_*$, every term directed
from the high side would exceed its reverse by the off-diagonal
bounds. Thus the maximum ratio divided by the minimum is at
most $K_*^2<2$. Their interval contains one by the chosen norms.
This proves the asserted overlap without any lower bound on
an individual component.

Let $P_B$ be the projection onto coordinate 2. At fixed $A,C$
the derivative obeys
$$
 F_B=\frac{P_B F+F P_B}{2B}+W,\qquad \|W\|_2\le100\delta.
$$
The core scales exactly as stated in Section 5. In the polynomial
error the two factors $c_i c_j$ (including the diagonal case)
give the same scaling, leaving only derivatives of the coefficients,
at most $12|m|\delta$ per entry. The differentiated tail costs at
most $243\cdot10^{-10}\delta$ per entry before the two harmless
subtractions. This proves the loose bound on $W$.

The eigenvalue derivative formula therefore gives
$$
 |\lambda_B|\le |\lambda|/B+200\delta,\qquad
 |r_B|\le r/B.
$$
Indeed $0\le w^tP_B v_*\le w^t v_*$, and for $N_c$ use its
unit top eigenvector. By (8), $|\lambda|\le1100\delta$.
Combining with (9) gives the uniform estimate
$|(\lambda-r)_B|\le4000\delta$ in the entire one-variable region.
At $C=0$ pass to the limit in the Lipschitz inequality by continuity
of the spectral abscissa. This avoids any differentiability assertion
about the colliding eigenvalues at zero.

Integrating on $[B,1]\times[C,1]$ when both lower endpoints
are at least $1/2$ proves (7) by (9). If $B\ge3/4,C\le1/2$,
integrate along the two horizontal edges at $C$ and 1.
Since $Z\ge1/2$ the cost is at most $16000\delta YZ$.
Exchange the coordinates as needed and use (8) on the remaining
rectangle. This finishes (7), including the axes by cancellation.

## 7. Joining the two scales

Outside the strip (5) through (7) give
$$
 D/(YZ)\ge (16/27)bu-400002\beta .
$$
Here $32|m|<2$. Since $\beta/(\alpha u)\le2.35\cdot10^{-8}$
and $b\ge0.999\alpha$, the last display strictly exceeds
$0.58\alpha u+2.79\beta$.

Inside the strip one cannot use this subtraction all the way
to $u=0$. Put $H=BC/(B+C)$ with value zero at the origin,
$q=S\delta$ and $f(H)=qH+\sqrt{q^2H^2+4u^2H}$.
The strip audit, formula (3), bounds the error in
$D/(YZ)$ from $4b[f(H)]/(YZ)+32\beta m$ by
$$
 4b\{3\cdot10^7(u+\delta)^2+0.0003\delta\sigma\}
 \le 0.00144 b(u+\delta).
$$
In its Section 7, $f'+Hf''/2$ dominates $q+\max(q,u)$ since
$H\le1/2$. Take weights $2/5,3/5$ on the maximum. Since
$2H_B H_C=H H_{BC}$ and $[H]\ge YZ/4$, integration and
continuity give $4[f(H)]/(YZ)\ge 7q/5+3u/5$.
Retain the common $v$ in the coefficients:
$$
 7S/5+32m\ge14/5+(126/5)v-134.72v^2\ge14/5.
$$
Thus $D/(YZ)>2.79\beta+0.595\alpha u$ throughout the strip.
This proves (2) without a hole between the regions. This allocation
of the margin improves the coefficient of $u$ at the expense of
the constant part. The previous bound with $3.33\beta$ remains
valid in the strip.

## 8. Limits, adverse checks and non-claims

All estimates are uniform in $N$. The inequalities with the
unrounded margins in Section 7 pass to the ordered limiting band
by physical grid approximation. This preserves strictness in (2).
One may approach a boundary from either applicable side. Ties and
odd grids do not supply extra characters. No plane wave in the
infinite-volume physical Hilbert space is required.

To prove (3), divide the outer lower bound by $\alpha u+\beta$.
At fixed positive $t$, $b/\alpha\to1$ uniformly and
$\beta/(\alpha u)\to0$ uniformly on $u\ge10^{-12}$.
On the inner region the normalized bound is at least
$0.595>16/27$. For the reverse inequality take $x=0$ and
$B=C\uparrow1$ with $YZ>0$. The endpoint audit gives
$[r]/(uYZ)\to4/27$ there. Equations (5) and (7) bound the
normalized difference from $4b[r]/(YZ(\alpha u+\beta))$
by $400002\beta/(\alpha+\beta)$ along this sequence. Thus
the upper and lower limits agree. One can use $y=z=2\pi/N$
with $N$ tending to infinity alongside $s\downarrow0$ for the
union of physical grids. This establishes asymptotic sharpness
only for the displayed normalization, without an exchange of
uncontrolled extrema or a claim of equality at positive $s$.

The companion standard library checks include rational enclosures of
ordered cubic roots, synthetic directed tails, equality lines, tiny
increments, opposite phases and the failed preliminary cost test.
These matrices are controls, not Wilson vacuum samples. The Lean
file checks scalar algebra and implications only. The analytic
proof shares the inputs named above and requires independent review.
We neither optimize the coupling condition nor settle all paths
with $s,t$ simultaneously approaching zero. The earlier centered
contraction, band separation and fixed-spacing gap results keep
their scopes. This does not derive Wilson dynamics from microscopic
TECT data or establish a continuum Yang-Mills mass gap.
