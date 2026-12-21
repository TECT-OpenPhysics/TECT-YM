# A second comparison at the Wilson double seam

## Decision, scope and notation

We audited the three bounds in the
[neighborhood proof](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fbc4ff0eb46fd079419f934d97fb2af0c6668d34/notes/near-seam.md).
All three hold under the stated hypotheses. This internal audit
uses symmetric bounds on the nonsymmetric matrix and two determinants.
The original three-component trial vectors are checked separately.
We knew the targets. Shared analytic inputs are identified below.

Take the dynamical four-dimensional Euclidean SU(2) Wilson model with
product probability Haar row, all spins, gauge invariance, no gauge
fixing, spatial period $N\ge5$ or the limiting physical symbol,
two-sided stationary time and reflection about zero. Keep both
spacings $a,\ell>0$ and both couplings $0<s\le2^{-62}$,
$0<t\le13/10$ fixed. Time is $na$. Take principal angles $x,y$
on two different axes, third component zero, physical momentum
$(x,y,0)/\ell$. Only actual grid angles are physical at finite volume.

For the lowest energy on the vacuum complement at the given
momentum define
$$
 \mathcal D=a(E(x,0)+E(0,y)-E(0,0)-E(x,y)),\qquad
 X=\sin^2(x/2),\quad Y=\sin^2(y/2),
$$
$$
 p=1-X,\quad q=1-Y,\quad R=p+q,\quad T=X+Y,\quad
 \beta=(s/4)^4,\quad w=\beta^2.
$$
We obtain the following margins with the positive scales below:
$$
 \begin{array}{ll}
 R\le10^{-4}: & \mathcal D>15w+0.22\alpha R,\\
 XY\ge1/4: & \mathcal D>3.9w+0.058\alpha R,\\
 R\le10^{-4}\text{ at a triple seam}:&
 \mathcal D>78w+3.6L\sqrt R.
 \end{array}                                                   \tag{1}
$$
The last condition means that all three rates agree **at the exact
double seam at this volume and these parameters**, not at the moving
point. This requires an even period or the limiting symbol.
The targets were respectively $8w+0.1\alpha R$, $2w+0.05\alpha R$
and $75w+3L\sqrt R$. The extra margins are consequences of the
estimates, without an optimality claim.

## 1. What is divided out

With spatial half traces $P_f$, let $M=\exp(s\sum_f P_f/2)$,
$K=M A_t M$ for the product of normalized temporal convolution
kernels proportional to $\exp(t X_e\cdot Y_e)$ in quaternion
coordinates. Let $\Omega$ be the Haar-unit positive Perron vector
of $K$. On the physical row the map $f\mapsto\Omega f$ from
$L^2(\Omega^2\,dU)$ is unitary. The stationary transition
$f\mapsto K(\Omega f)/(\lambda_0(K)\Omega)$ therefore gives
$K/\lambda_0(K)$ on the row, and centering removes precisely
$\Omega$. Equivalently, the tangent of the normalized action of
$MKM^{-1}$ on densities of integral one subtracts only the Perron
line after division by $\lambda_0(K)$. Undoing $M$ and choosing
the orthogonal representative identifies the same quotient.
These are exact finite-volume identities. No uniform norm estimate
on $M^{-1}$ enters the comparison.

Let $k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$. Use
$$
 \alpha={s^2\over16}\left({v\over1-v}+{3vj\over1-vj}
                          -{4v^2\over1-v^2}\right),\quad
 L=\alpha+\beta(1-5s^2/12+5s^4/48)+8w,
 \quad h=\alpha/L,\quad \epsilon=w/L,\quad S=\alpha+w .
$$
Use the physical graph and absolute log bound of the
[two-axis audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fbc4ff0eb46fd079419f934d97fb2af0c6668d34/notes/two-axis-audit.md)
and the Fourier remainder of the
[mixed audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fbc4ff0eb46fd079419f934d97fb2af0c6668d34/notes/mixed-audit.md).
In particular $t^2s^2/600\le\alpha\le t^2s^2/48$, $0<h<1$,
$L<10^{-37}$, $\epsilon<10^{-75}$ and
$L^2\le2L\alpha+(1+3s^2)w$. Write the graph
$$
 B=\rho I+4LF,\qquad F=UU^t+h(2Z-TI)+G,\qquad
 U=(\sqrt p,\sqrt q,1)^t,\quad Z=\operatorname{diag}(X,Y,0),
 \quad G=-4\epsilon T UU^t+W .                                \tag{2}
$$
The scalar $\rho$ is common to all four momenta. The absolute
coefficient sum of $W$ in each row, weighted by
$\max(1,\|\Delta\|_\infty^4)$ in the displacement $\Delta$, is at most
$\mu S/(4L)$ with $\mu=2\cdot10^{-11}$. The real physical roots
of $B$ belong to $[l,u]=[127/128,129/128]$ and represent the three
upper centered rates divided by $k^4$. Remaining centered rates
are at most $73k^4/128$. Denote the largest divided roots by
$o,r_x,r_y,r$ at zero, the two separate axes and the joint point.
Then
$$
 D=or-r_xr_y,\qquad
 \mathcal D=\log{or\over r_xr_y}\ge D/u^2\quad(D>0).
$$
Indeed $E=-\log(k^4r)/a$ at the joint point and one integrates
the reciprocal between the two products. The physical product
difference before division is $k^8D$.

The inherited estimate
$\mathcal D>0.235\alpha XY R+15.9wXY-2\cdot10^{-10}S$
gives the second line of (1) for $R\ge10^{-4}$ by charging at most
$2\cdot10^{-6}\alpha R+2\cdot10^{-10}w$. For $R\le10^{-4}$ we
have $XY\ge1-R$. If $\alpha\le48000w$ this gives the first line.
It remains to handle $R\le10^{-4}$ and $\alpha>48000w$.
The triple case will force the latter condition directly.

## 2. Exact reflection and a symmetric comparison

For normal $i$ the center offset is $o_i=({\bf1}-e_i)/2$.
In a Fourier entry the two normalizations $N^{-3/2}$ cancel the
sum of $N^3$ origins. Twice the remaining displacement is
$2n+e_i-e_j$. Reduce each coordinate modulo $2N$, averaging the
two representatives at a tie $\pm N$. Their character ratio on
the grid is $\exp(2\pi i k')=1$ for integer mode $k'$. Such a tie
is odd for odd $N$ and even for even $N$. Single-axis reflection
preserves each plaquette half trace and its normal label. The graph
over these coordinates intertwines reflections by uniqueness.
The symmetric lift therefore gives separate cosines, also for
the error after the equivariant stencils are subtracted. Reciprocal
translations conjugate by the diagonal signs of the offsets.
The two signs of momentum need no extra multiplicity.

With $z=\exp(ix/2)$ and $b$ a positive odd integer,
$$
 z^b+z^{-b}=(z+z^{-1})\sum_{k'=0}^{b-1}(-1)^{k'}z^{b-1-2k'} .
$$
This follows by cancellation even where the first factor is zero.
The bound is $|\cos(bx/2)|\le b\cos(x/2)$ on the principal interval.
For an off-diagonal entry the two odd coordinates thus cost at
most four times the Fourier weight and leave the factor $U_iU_j$.
For integer frequency $m$, the change from the seam is bounded
by $2m^2p$, using $|\sin(mz')|\le |m\sin z'|$ with
$z'=(\pi-|x|)/2$. The same proof works for $q$. In particular the
last two rows and columns on the first axis have **integer**
frequencies in the moving coordinate. A single unsymmetrized odd
tie would allow a spurious nonzero imaginary value at the off-grid
seam.

Put $d=1/4000$, $e=1/2000$ and $e_0=\mu(1+1/48000)/4$.
The term in $W$ costs at most $e_0h$ before phase factors.
Since $8/48000+4e_0<d$ and $12/48000+2e_0<e$, we have
$$
 |G_{ii}|\le dh,\qquad |G_{ij}|\le dh U_iU_j\quad(i\ne j).
$$
A diagonal changes by at most $ehR$ from the double seam. Each
entry of the axial last pair changes by at most $ehp$ from the
axial seam. For the first estimate of change telescope the two
integer cosines and use $|\Delta(TU_i^2)|\le3R$ in the explicit
term. For the second the two relevant components of $U$ stay one.
These estimates include the interpolating polynomial.

Thus the off-diagonal entries of $F$ are nonnegative. Replacing
both entries of each transposed pair by the smaller, or both
by the larger, gives symmetric lower and upper matrices in
entrywise order. Further entrywise bounds preserving nonnegative
off-diagonals are allowed. After a common scalar shift to
nonnegative matrices, powers preserve order and so do spectral
radii by the norm limit. For a nonnegative matrix the spectral
radius is an eigenvalue, hence removing the shift sandwiches the
spectral abscissa. We use the symmetric Rayleigh principle only
on these bounding matrices. No self-adjointness of the original
coordinate graph or simplicity of its top is required.

For $h>0.53$ the origin row sum is at least $3-3d$ and the first
joint diagonal is at least $-d$. The axial row sums are bounded
by $2-h+p+2\sqrt p+3d$ and its $q$ counterpart on the other axis.
Thus $(o+r-r_x-r_y)/(4L)>0.028$ since
$2h-1-R-2\sqrt{2R}-10d>0.028$. Every abscissa has modulus at
most $3.01$ by the diagonal lower bound $-2-d$ and row upper
bound $3+3d$ (use $2Z_{ii}-T\le1-U_i^2$).
Therefore $|o-r_i|<30L$ and
$$
 D=o(o+r-r_x-r_y)-(o-r_x)(o-r_y)
 >4lL(0.028)-900L^2>0.1u^2L.
$$
This implies the first line of (1) since $w<L/48000$.

## 3. Transport of the seam baseline

For $h\le0.53$ we have $t\le2s$, since otherwise
$\alpha>1.7\beta$ and $L-\alpha<1.01\beta$ imply $h>170/271$.
At the first axial seam the two equal coordinates have a symmetric
two by two block by exchange. Let $A_F$ be its common row sum.
The isolated entry is at most $h+dh$, whereas
$A_F\ge2-h-2dh$. The pair wins strictly, and the off-diagonal
entry in the pair is positive. At the double seam write $C_F$
for the third diagonal, whether or not it wins. Use
$A=\rho+4LA_F$ and $C=\rho+4LC_F$.
The [seam audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fbc4ff0eb46fd079419f934d97fb2af0c6668d34/notes/seam-audit.md)
bounds the product **after** subtraction of the positive part
from the two other diagonals. It gives
$oC-A^2>(16-5\cdot10^{-10})w$ on even grids and in the limit.
The weaker assertion about the winning rate alone would not suffice.

For odd $N$, the inner physical condition implies
$1/N\le\sin(\pi/(2N))\le\sqrt R\le1/100$. We compare entries
with an even period larger than $N$. By the
[localization argument](https://github.com/TECT-OpenPhysics/TECT-YM/blob/fbc4ff0eb46fd079419f934d97fb2af0c6668d34/notes/curvature-audit.md)
a connected term of spatial order $b$ including its marked face
spans at most $b+1$ per coordinate. For $1\le b\le16$ the lifted
box is narrower than half either period. Vertices, incident links,
anchored output faces and shortest center offsets agree in both
directions of the lift. Missing sheets can be chosen outside the
box. Hence the **Fourier coefficients** coincide through order
sixteen, including already before evaluation at a missing angle.
At zero use the fixed symmetric row sum for $o$ and at the two
seams the fixed pair sum for $A$ and the single entry for $C$.
The weighted phases have modulus at most one. The two tails of
the ordinary absolute row estimate cost, for each of these values,
$$
 2(28/251)Q^{17}/(1-Q)<10^{-75}w,\qquad Q=2^{17}s .
$$
The ratio is increasing up to $s=2^{-62}$, where $Q=2^{-45}$
and $w=2^{-512}$. The older cutoff at order twelve also gives
the claimed $10^{-18}w$ error. The compared values are below two
in modulus by (2) and the bound on $o$. Thus the product error
is at most $8\cdot10^{-75}w$. The zero row sum and the axial row
sum give $o>A>0$ directly. We may use throughout
$$
 oC-A^2>15.9w,\qquad o>A>0.                                  \tag{3}
$$
On odd periods the two seam values remain interpolation devices.
No physical eigenvalue at either missing angle is assumed.

## 4. Two compressed determinants

Define
$$
 m=1+2.2h+2.2h^2,\qquad n=m+h/2.
$$
Here $m<3$. On the joint graph with $R>0$ compress a symmetric
lower matrix to the direction $(\sqrt p,\sqrt q,0)/\sqrt R$
and the third coordinate. Choose the lower off-diagonals
$(1-dh)U_iU_j$. Its first compressed diagonal is bounded below by
$$
 f={(1-h)(p^2+q^2)+2hpq+2(1-dh)pq\over R}-dh
 \ \ge\ (1-h)R-dh .
$$
The other diagonal is at least $C_F+(1-e)hR$ and the compressed
coupling is $(1-dh)\sqrt R$. Decreasing the two diagonals to the
stated lower bounds can only decrease the top. Subtract this
two by two matrix from $(C_F+nR)I$. Its second diagonal is
$R(1+1.7005h+2.2h^2)>0$, and the first is at most
$$
 1-2h+2dh+(n-1+h)R \le 1-1.999h
$$
by $2d+(3.7+2.2h)R\le0.001$. The determinant is strictly negative:
$$
 (1-1.999h)(1+1.7005h+2.2h^2)-(1-dh)^2\le-0.29h
$$
after removing the factor $R$. Expand in $h$ to check the three
nonconstant coefficients. This ensures a root above the target,
even when the first diagonal of the difference is negative.
Consequently $r\ge C+4LnR$. At $R=0$ retain the third diagonal
directly. A vanishing $p$ or $q$ when $R>0$ simply leaves one
coordinate direction in the compression.

On the first axis take a symmetric upper matrix with isolated
diagonal $h+(1-h)p+dh$ and links $(1+dh)\sqrt p$ to each of
the pair. Use the true pair block at the seam plus $hpI$ and
$ehp$ times the all-ones two by two matrix. This dominates the
pair entrywise by Section 2. The antisymmetric eigenvalue is
below the symmetric pair sum, since the pair coupling is positive.
On the isolated and symmetric directions, subtract the upper
matrix from $(A_F+mp)I$. The first diagonal is at least
$2-2h-3dh+(m-1+h)p\ge 2-2.001h>0$. The second is
$p(1+1.199h+2.2h^2)$ and the squared off-diagonal is
$2(1+dh)^2p$. For $0<h\le0.53$,
$$
 (2-2.001h)(1+1.199h+2.2h^2)-2(1+dh)^2\ge0.20h.
$$
The polynomial after factoring $h$ is concave, and its endpoint
values exceed $0.20$. Thus the difference is positive semidefinite,
also at $p=0$ where the off-diagonal vanishes. This includes the
isolated eigenvalue. It gives $r_x\le A+4Lmp$ and by permutation
$r_y\le A+4Lmq$.

A vector upper comparison that ignored a zero component would fail
even for the direct sum of the scalar 3 and a two by two all-ones
matrix. The vector $(0,1,1)$ gives equality at 2 yet the top is 3.
In contrast our compression gives a lower bound when a component
is discarded, and every direction is tested for the upper bound.

Multiply the positive axial upper estimates and use (3):
$$
 D>15.9w+4L\{oh/2+(o-A)m\}R-16L^2m^2pq .
$$
Since $4pq\le R^2$ and $L^2/\alpha<3/48000$, the last term costs
at most $36L^2R^2$. Thus $\mathcal D>15w+1.9\alpha R$ in this
case. Combining the three cases proves the first two lines of
(1). No inverse eigenvalue difference enters a determinant.

## 5. Triple equality and the old comparison vectors

At actual triple equality the seam diagonals of $F$ coincide.
Equation (2) gives $|1-2h|\le8\epsilon+2\mu S/(4L)$. Since
$S\le L$ and $\epsilon<10^{-75}$, this forces
$0.49<h<0.51$ and $\alpha>48000w$. For $R>0$ take the unit sum
of the two orthonormal directions of Section 4, each with
coefficient $1/\sqrt2$. The three diagonal increments of the
reference are $(1-h)p+hq$, $(1-h)q+hp$ and $hR$, all nonnegative.
Every true diagonal therefore stays above $C_F-ehR$. Keeping
the two links to the last direction and dropping only a
nonnegative term gives the Rayleigh lower bound
$$
 C_F-ehR+(1-dh)\sqrt R\ge C_F+0.99\sqrt R .
$$
This tests $p=0$ or $q=0$ as well. Suppressing both links instead
would yield at most order $R$ above the seam for the reference
at $h=1/2$. The linear term needs the mixing. Recover the product
using the same axial estimate and $A\le u$:
$$
 D\ge oC-A^2+
   4L(0.99o\sqrt R-AmR-4Lm^2pq)
 \ge oC-A^2+3.7L\sqrt R .
$$
Indeed $4(0.99l-3u/100-9\cdot10^{-37})>3.7$.
At $R=0$ use the seam directly. The audited triple baseline
$oC-A^2>(80-6\cdot10^{-10})w$ and division by $u^2$ yield the
last line of (1). This is a lower bound, without identification
of an exact slope.

We also checked the original witnesses on $h\le0.52$.
Write $b_-=1+1.70h+2h^2$, $b_+=1+1.15h+2h^2$,
$m_0=b_++1.10h$ and $n_0=m_0+0.35h$. The slacks
$1-b_-(1-2h)\ge0.30h$ and $2b_+(1-h)-2\ge0.10h$
follow by expansion and the concavity of $0.15+0.85h-2h^2$.
Against $C_F+n_0R$, the first two lower rows with vector
$(b_-\sqrt p,b_-\sqrt q,1)$ lose at most
$h[d+2.5(2d+(5+d)R)]$ after extracting their respective nonzero
half-angle factor. Here the pair term costs $dh$ times its
reference and $n_0-1+h\le5h$. A zero factor gives a zero row
residual by reflection. The last row has surplus at least
$hR(0.10-e-2.5d)$. Such a lower witness needs only a nonzero
nonnegative vector, by iteration after a positive shift.

Against $A_F+m_0p$, the isolated upper row with vector
$(b_+\sqrt p,1,1)$ loses at most $h(2.2\cdot3d+2d)$ after
extracting $\sqrt p$ when positive. Each pair row retains at
least $hp(0.10-2e-2.2d)$. At zero one must use the separate
axial comparison of Section 3, as the original proof does.
The originally rejected large-$h$ cost $0.0355$ still exceeds
$0.034$. Using the original absolute constant $0.0002$ instead
of the increment constant gives $0.0306<0.034$, with
$8/48000+4e_0<0.0002$. The old proof needs no sign correction.

## 6. Boundaries of verification

The inherited coefficient stabilization and summable tails also
apply to the limiting graph, with its physical root identification.
The comparison there uses equality of the limiting diagonals
directly if needed. It requires no sequence of exact finite crossings,
no choice of a continuous winning eigenvector and no exchange with
a long-time limit. Coupling-independent positive margins at zero
coupling are not claimed.

The independent rational controls check lifted characters, odd
polynomial identities, determinant coefficients, both endpoint
budgets, sample principal minors and deliberately defective
comparisons. They include a nonsymmetric example with the active
links removed and restored. Six Lean declarations test scalar
identities and inequalities. Neither these checks nor this second
internal derivation constitutes independent external review.
The analytic graph construction, localization and prior seam
coefficient analysis remain shared inputs. We leave the full
classification of the thin strips near a single axis open.
The fixed-spacing result does not infer two-particle binding,
microscopic TECT emergence or a continuum Yang-Mills mass gap.
