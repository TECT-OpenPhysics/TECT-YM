# The double seam minimizes the Wilson saving at the exact switch

## Result

Fix the common momentum in the **first** coordinate when taking the
four energies in the comparison below. Then vary all three coordinates.
On the exact ray
$$
 u=(\sqrt{73}-2)/9,\quad s=\sqrt{u}\,t,\quad q=2/(1+u),
 \qquad 2q^2+21q-27=0 ,
$$
there are constants $t_0>0$ and $C>0$ independent of volume such that,
for **each fixed** $0<t<t_0$, the unique global minimizer of $R_N$
modulo periods is $(0,\pi,\pi)$. This holds on the thermodynamic
torus and on every even physical grid $N\ge6$, separately. We can
take $t_0$ small enough that $s\le 2^{-62}$. We do not identify
$t_0$ with that earlier cutoff or give a numerical value for it.

Use the Euclidean four-dimensional SU(2) Wilson model on a periodic
spatial cube, full dynamical gauge invariant probability Haar row,
all representations and no gauge fixing. Use stationary two-sided
time reflected at zero. Keep $\hbar=1$, spatial spacing $\ell>0$,
time step $a>0$, physical time $na$ and momentum $p/\ell$. The
spatial and temporal couplings are $s,t$ respectively. Put
$(X,Y,Z)=(\sin^2(p_i/2))_{i=1}^3$, $c_i=\sqrt{1-X_i}$ for these
three coordinates, and
$$
 [g]=g(X,Y,Z)-g(X,Y,0)-g(X,0,Z)+g(X,0,0).
$$
Let $E_N$ be the least centered plaquette band energy and put
$v=(I_2(t)/I_1(t))^2$, $j=I_3(t)/I_1(t)$ using modified Bessel
functions, $d(v)=v/(1-v)$,
$$
 \alpha=s^2(d(v)+3d(vj)-4d(v^2))/16,\quad \beta=s^4/256,\qquad
 R_N=-\frac{a[E_N]}{YZ(\alpha c_1+\beta)}\quad (YZ>0).
$$
Write $R_{\pi,N}=R_N(0,1,1)$ in sine squares. More precisely,
$$
 \boxed{R_N-R_{\pi,N}\ \ge\
 C\min\{t^2+X+Y+Z,\ X+2-Y-Z\}.}                              \tag{1}
$$
We compare with the seam **at the same volume**. The gap to
the origin shrinks like $t^2$. The result does not change the
minimum of the energy itself. An odd grid has no such momentum.

## 1. Inputs and the compact part of the argument

We use three previously derived results, including their analytic
hypotheses. The [joint limit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ad50583b276b42e62d772749ab76342f7c29c578/notes/ray-audit.md), Sections 1, 3 and 5,
starts with the actual symmetric transfer $K=M A_t M$ and its
Haar-unit Perron vector $\Omega$. Multiplication by $\Omega$
identifies the centered stationary operator with the restriction of
$K/\lambda_0(K)$, keeping one original step. In the full three
orientation graph the top log is $-aE_N-4\log(I_2/I_1)$.
Subtracting a scalar affine in $X,Y,Z$ has zero bracket. After
this subtraction and division by $4(\alpha+\beta)$ write the
matrix as $B$ and its spectral abscissa as $F$. Then
$$
 W_t(X)=(\alpha c_1+\beta)/(\alpha+\beta),\qquad
 R_N=4[F]/(YZ W_t).
$$
Both coefficients are positive here. The shortest displacement
interpolation splits ties independently over both signs and
preserves the physical grid. Reciprocal shifts conjugate by
diagonal signs. Reflection through any coordinate produces the
cosine form. Interpolated roots away from a finite grid are only
auxiliary. With $D=\operatorname{diag}(X,Y,Z)$, the input gives
$$
 B\to cc^\top+qD,\quad B_{ii}=1+(q-1)X_i+o(1),\qquad
 B_{ij}=c_ic_j(1+o(1))\quad(i\ne j).
$$
The displayed errors, **after** stripping the factors, tend to
zero uniformly in $C^2$ on the closed cube, also for transposed
entries separately. Indeed at spatial order $n$ the doubled
frequencies sum to at most $3n$, with odd degrees precisely at
the two changing normals. After division the cost through two
derivatives is bounded by $(1+3n)^2 3^{3n}$ against the geometric
row estimates. In particular all off-diagonals are nonnegative
for sufficiently small $t$. We do not assume symmetry of $B$.

With $f=\lambda_{\max}(cc^\top+qD)$, $W=1-q/2+qc_1/2$,
the same input gives uniform convergence of the **divided**
physical comparison to $H=4[f]/(YZ W)$ including approaches
to an exceptional corner. The [limiting optimum](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ad50583b276b42e62d772749ab76342f7c29c578/notes/optimum-audit.md)
gives its continuous extension and
$$
 H\ge 4m(1+X/48),\qquad m=q-1=2q(3-q)/27,
$$
with $H=4m$ only at the origin and the double seam.
Hence off any two fixed open neighborhoods of the contacts,
compactness gives a strictly positive lower bound on
$R_N-R_{\pi,N}$ for all sufficiently small $t$. This also
handles approaches to the excluded axes there. The argument
alone says nothing about competitors converging to a contact.

## 2. A full neighborhood of the origin

The first root is simple at zero with limiting gap three. The
complex estimates of Section 3 of the joint limit on
$|X_i|\le1/16$ give uniform convergence of the matrix there
on the ray. The circle of radius $3/2$ about 3 isolates one
root. Cauchy estimates on a smaller polydisk give convergence
through three derivatives. Consequently the extension
$$
 \widetilde R_N=\frac4{W_t}\int_0^1\int_0^1
 F_{YZ}(X,hY,kZ)\,dh\,dk
$$
converges in $C^1$ to $H$ near zero. This formula is used
locally and does not differentiate physical data on a grid.

The common derivative of $H$ in $X$ is at least $4m/48>1/80$
at the origin. To compute the transverse derivatives, set
exactly $i=1,2$ of the transverse coordinates to $z$ and the
others to zero. Compress the limit to constants in each group.
The upper root solves
$$
 \lambda^2-(3+(q-i)z)\lambda+(3-i)qz=0 .
$$
In $\lambda=3+p_i z+b_i z^2+e_i z^3+\cdots$,
$$
 p_i=i(q/3-1),\quad b_i=q i(3-i)(q-3)/27,\quad
 e_i=b_i(q-i-2p_i)/3 .
$$
Subtracting twice the first restriction from the second leaves
two equal mixed cubic coefficients. Thus
$$
 H_Y(0)=H_Z(0)=2(e_2-2e_1)=4q^2(3-q)/81>1/10 .
$$
Shrinking a fixed box and then the time coupling, all three
derivatives exceed $1/160$ there, uniformly in $N$.

The [signed split](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ad50583b276b42e62d772749ab76342f7c29c578/notes/switch-audit.md), Sections 1 to 3, gives
$$
 \widetilde R_N(0)-R_{\pi,N}
 =\frac{263457-30563\sqrt{73}}{1728}t^2+\epsilon_N,\qquad
 |\epsilon_N|\le(2^{96}+2^{80})t^4 .
$$
Here the earlier origin statement concerns the thermodynamic
derivative. To justify the finite extension, use its same log
expansion (2) before taking limits. Through total degree six
the only nonscalar displacements are one axial step and the
four half-step pairs. There are no tied shortest lifts of these
terms for $N\ge6$. The cut and support counts there hold at
each such period. On $X=0$, $|Y|,|Z|\le1/32$, independently
averaged shortest lifts cost at most $(6/5)^{3n}$ at degree $n$.
Thus the same $2^{81}t^4$ operator remainder in units
$s^2t^2/256$ holds on the finite auxiliary disk. The simple
root costs at most twice that error, extraction costs $32^2$,
and the same denominator and Taylor bounds there give
$2^{96}t^4$. The physical seam error is $2^{80}t^4$.
This transfers the estimate without identifying a finite
derivative with an infinite one. As $t<2^{-61}$ the excess
exceeds $1.3464198t^2$. Integration in the box yields
$$
 R_N-R_{\pi,N}\ge 1.3464198t^2+(X+Y+Z)/160 .                 \tag{2}
$$

## 3. The pair at the double seam

Set $A=1-Y$, $B'=1-Z$, $\sigma=A+B'$, $M=\max(A,B')$.
All estimates below hold on one fixed small box in $X,A,B'$
and for all sufficiently small $t$ independently of volume.

On the line $A=B'=0$, the matrix is diagonal. Exchange gives
two equal transverse entries $d_t(X)$ tending to $q$, and the
first is close to one. The transverse pair wins. The three other
terms of the bracket have simple tops there for $X$ near zero.
At $X=0$ their limiting gaps are $2-q,2-q,3$. The coefficients
of the full characteristic polynomial converge in $C^1$ even
at a missing cosine. In each permutation every moved index
occurs once as row and once as column, contributing $c_i^2$.
The implicit function theorem with the uniform simple gaps
therefore applies to those terms. This and the transverse
diagonal give $C^1$ convergence **along the line**. From the
limiting common derivative bound at the second contact,
$$
 R_N(X,1,1)\ge R_{\pi,N}+X/160 .                              \tag{3}
$$
Use the auxiliary interpolation along the segment when necessary.

For the single subtraction $F(X,1-A,0)$, the limiting two by
two block at $X=0$ on the constant lines is
$$
 \begin{pmatrix}2&\sqrt{2A}\\\sqrt{2A}&q-(q-1)A\end{pmatrix}.
$$
Its upper root has derivative $2/(2-q)<5/2$ in $A$ at zero.
The simple-root argument just given bounds the increase of
this term by $5A/2$ throughout the box. The other subtraction
costs at most $5B'/2$.

For the joint term take $M>0$ and let $i$ denote a transverse
coordinate realizing $M$. Keep the principal block on normals
$1,i$. Denote its diagonals by $a_1,b_i$ and the product of
its off-diagonal entries by $P$. The top of this block is a
lower bound for $F$ by entrywise monotonicity after a common
positive scalar shift, also in the reducible case. We use the
trial value $L=d_t(X)+29M/5$. Since $1.15<q<1.16$, uniform
convergence of the stripped entries and the diagonal derivatives
permits the simultaneous bounds
$$
 0<L-a_1\le33/200,\qquad b_i\ge d_t(X)-17M/100,\qquad
 P\ge 99M/100 .
$$
Indeed $L-a_1$ tends to $q-1$ as the box and $t$ shrink.
The diagonal loss is $(q-1)M+o(1)\sigma$ by integration from
the line, with $\sigma\le2M$. The product is
$(1-X)M(1+o(1))$. The determinant at the trial is at most
$$
 (L-a_1)(L-b_i)-P\le
 \left(\frac{33}{200}\left(\frac{29}5+\frac{17}{100}\right)
 -\frac{99}{100}\right)M=-\frac{99}{20000}M .
$$
Thus the upper root exceeds $L$. This argument avoids any
inverse splitting of the winning pair. It includes an arbitrarily
small departure on only one axis and either choice at a tie.
Discarding normal one would miss the gain even in the limit
on a one-sided departure, where the transverse block alone
has unchanged top $q$.

The joint term gains at least $29\sigma/10$, so the bracket
gains at least $2\sigma/5$. Its value on the line is positive
by (3) and convergence at the seam. Since $0<YZ,W_t\le1$,
$$
 R_N-R_{\pi,N}\ge X/160+\sigma .                              \tag{4}
$$
For $M=0$ this is (3). Together (2), (4) and the compact bound
give (1), for example by taking the minimum of $1/160$ and a
third of the positive compact bound. The second argument of
the minimum in (1) never exceeds three. The positive-coupling
minimizer is therefore exact even though the limiting problem
had two contacts.

## 4. An additional exact plane test

As a separate check of the limiting $X=0$ plane, let $a',b'$
be the single losses $3-f(0,Y,0),3-f(0,0,Z)$ in $[0,1]$.
The single quadratic gives $Y=a'(3-a')/D_{a'}$ with
$D_v=3-q+(q-1)v$, and similarly for $Z$. This map increases
from zero to one since its derivative has numerator
$(3-2v)(3-q)-(q-1)v^2>0$. At the trial
$\lambda=3-a'-b'+(q-1)YZ$ use the characteristic polynomial
$$
 P(\lambda)=\lambda^3-(3+(q-1)(Y+Z))\lambda^2+
 (2q(Y+Z)+(q^2-2q)YZ)\lambda-q^2YZ .
$$
The polynomial $-(D_{a'}D_{b'})^3 P(\lambda)$ vanishes on
either zero loss. Divide by $a'b'$ and expand in the product
Bernstein basis of degrees five and five. The
[exact check](../checks/switch_global.py) interpolates first
on integers zero through six in each variable including $q$
(the cleared polynomial has degree at most six separately).
For each monomial of degree $i$, the Bernstein coefficient
at $h\ge i$ is $\binom hi/\binom5i$, zero below $i$.
Reduce each coefficient modulo $2q^2+21q-27$ and bracket the
positive root between 1.1580028089 and 1.1580028090. Of 36
coefficients, 32 exceed $3/2$ and the zeros are exactly
$(0,0),(4,5),(5,4),(5,5)$. Thus for positive losses except
the double seam, $P(\lambda)<0$ and the top exceeds the trial.
Using 1.15800281 instead gives a negative constant coefficient
$-3(q-3)^4(2q^2+21q-27)$, a rounding artifact.

This finite test alone cannot exclude displaced minimizers at
positive coupling. The [Lean file](../checks/PlaquetteSwitchGlobal.lean)
checks ten scalar implications, including the block margin and
the division step. Neither program verifies the analytic Wilson
inputs or produces a global numerical threshold. This is an
internal argument pending independent review. No detuned ray,
odd-grid optimizer, microscopic TECT identification or continuum
Yang-Mills gap follows.
