# An independent check of the thermodynamic Wilson switch

## Decision and scope

The [switch formula](https://github.com/TECT-OpenPhysics/TECT-YM/blob/464f9bd82a1eddc257148e156d4edda8210dd5d1/notes/switch-curve.md) survives a direct comparison
of the two physical heights. We obtain a smaller error allowance and
quantify the corner in the optimized value. This is a second internal
calculation with a known target and shared analytic inputs.

Use the four-dimensional Euclidean SU(2) Wilson model with all links
dynamical, the full gauge invariant probability Haar row, no gauge
fixing or representation truncation, and stationary two-sided time
reflected at zero. Take the thermodynamic limit of periodic spatial
cubes at fixed spacing $\ell>0$ and time step $a>0$. Time is $na$,
momentum is $p/\ell$, and $\hbar=1$. The spatial and temporal
couplings $s,t$ are positive. Write
$$
 r=s/t,\quad u=r^2\in I=[0.71,0.75],\quad x=t^2,\quad
 v=\sqrt{73},\quad u_c=(v-2)/9,\quad r_c=\sqrt{u_c}.
$$
For the energy $E$ of the lowest centered plaquette band put
$(X,Y,Z)_i=\sin^2(p_i/2)$, $c_i=\cos(p_i/2)$ on $[-\pi,\pi]^3$
and $[f]=f(X,Y,Z)-f(X,Y,0)-f(X,0,Z)+f(X,0,0)$.
With modified Bessel functions at $t$, define
$$
 \nu=(I_2/I_1)^2,\quad j=I_3/I_1,\quad d(z)=z/(1-z),\qquad
 \alpha=s^2(d(\nu)+3d(\nu j)-4d(\nu^2))/16,\quad \beta=s^4/256,
$$
$$
 R=\frac{-a[E]}{YZ(\alpha c_1+\beta)},\qquad YZ>0 .
$$
Compare the origin limit $R_0=-4a\,\partial_{p_2}^2\partial_{p_3}^2
E(0)/(\alpha+\beta)$ with $R_\pi=R(0,\pi,\pi)$ in angle notation.
Each second angle derivative supplies a factor $1/2$. Both heights
are dimensionless. Let $D=R_0-R_\pi$.

For **every** $0<t\le 2^{-62}$ we find $2<D_u<3$ on $I$,
exactly one zero there, and
$$
 \boxed{\left|r_{\rm sw}-r_c+\frac{28324-1259v}{7776v r_c}\,t^2\right|
              \le 2^{90}t^4 .}                                      \tag{1}
$$
The branch is analytic in $x$ at zero. At this zero the derivative
$D_r$ lies in $(4.3,4.4)$ and tends to $4.342088316272\ldots$.
For **sufficiently small** $0<t<t_g\le2^{-62}$, uniformly on $I$,
the infimum over the full domain equals $\min(R_0,R_\pi)$.
Below the switch it is approached only at the origin and is
unattained. At and above the switch the seam is the unique minimizer
modulo periods. At equality the origin is also an optimal limit.
Thus $D_r$ there is the left derivative minus the right derivative
of the infimum in $r$. The global threshold $t_g$ is existential.

## 1. Physical inputs and independent restrictions

We retain the stationary graph and convergence bounds of the
[joint audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/464f9bd82a1eddc257148e156d4edda8210dd5d1/notes/ray-audit.md), the separate incidence coefficients
and counts of the [disk audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/464f9bd82a1eddc257148e156d4edda8210dd5d1/notes/switch-audit.md), and the
[limiting optimizer classification](https://github.com/TECT-OpenPhysics/TECT-YM/blob/464f9bd82a1eddc257148e156d4edda8210dd5d1/notes/optimum-audit.md).
The [fixed-ray check](https://github.com/TECT-OpenPhysics/TECT-YM/blob/464f9bd82a1eddc257148e156d4edda8210dd5d1/notes/optimum-check.md) is a comparison for
the local margins. None of these inputs alone decides uniqueness
at positive coupling as the ratio varies.

At finite volume multiplication by the Haar-unit vacuum $\Omega$
identifies the stationary operator $K(\Omega f)/(\lambda_0\Omega)$
with the symmetric transfer divided by its actual Perron value
$\lambda_0$. In the thermodynamic log graph the largest real part
is $-aE-4\log(I_2/I_1)$. Dropping a common affine scalar in the
sine squares preserves the bracket. Constant terms with lower
spatial or temporal order are removed before division below.
Reflection makes the doubled frequencies odd on precisely the two
changing normals. A period shift conjugates the matrix by a diagonal
sign, so a missing cosine annihilates its incident off-diagonals.
This acts on both members of a crossing.

Here are the regularity checks needed for a moving ratio. The
temporal series is even. At each spatial order $n$ the two marks
leave a closed binary surface by independent link sign changes.
At large period $N$ its dual has trivial periods since a nonzero
period needs $N^2$ occupied edges. A cut in this even-valence graph
has even size. Removing two marks preserves parity. Stabilization
therefore gives even spatial order in the thermodynamic series,
without requiring parity at unbounded order on one fixed torus.
The absolute row bound at bidegree $(n,m)$ is
$(28/223)2^{17n}4^m$. Removing the cosine factors $c_i c_j$ leaves
polynomials by Chebyshev parity. Total doubled frequency at most
$3n$ costs at most $(1+3n)^3 3^{3n}$ through three derivatives
on the closed cube, by coefficient sums in the recurrence.
Thus the stripped series converges with three derivatives after
shrinking the coupling disk. Motion begins at total degree four.
Division by $U=s^2t^2/256$ after $s=\sqrt u\,t$ is regular for
$u$ near $I$ and $x$ near zero. This extension at zero concerns
coefficients only.

In these units the retained incidences through total degree six are
$$
 J=1+(-7/48-u/12)x,\quad O=u+(12u/16-7u^2/24)x,\quad
 A=u+(10u/16-7u^2/24)x .
$$
They enter off-diagonals as $4(J+A)c_i c_j$ and diagonals as
$4(J-O)X_i$ modulo the common affine scalar. The two clock counts
are $4+4+4$ for opposite faces and $3+2+3+2$ for perpendicular
faces. In particular $A$ is additional to $J$. Put $l=J+A$,
$w=2J-O+A$, $M=(\alpha+\beta)/U$ and $m=1+u-7x/48$.
The retained graph is $4(lcc^\top+w\,{\rm diag}(X,Y,Z))$.

Keep $X=0$. Set exactly $i=1,2$ transverse squares equal to $z$
and the rest to zero. On the constant vectors in the two groups
the matrix divided by four has diagonal entries $(3-i)l$ and
$i l(1-z)+wz$, with squared off-diagonal $i(3-i)l^2(1-z)$.
The omitted line is zero or $wz$. The root at $3l$ satisfies
$$
 \lambda^2-(3l+(w-il)z)\lambda+(3-i)lwz=0 .
$$
Its coefficients of $z,z^2$ are $p_i=i(w/3-l)$ and
$b_i=p_i(w-il-p_i)/(3l)$. The mixed term is isolated by
$4(b_2-2b_1)$. Independently at $z=1$ the single top is $2l$,
and the double top is $w$ on **two** lines. Using the remaining
line $l$ would give a zero bracket. The physical pair is exactly
equal by exchange at the seam. This gives the retained heights
$$
 S=\frac{4(b_2-2b_1)}{m}=\frac{8w(3l-w)}{27lm},\qquad
 T=\frac{4(w-2l-2l+3l)}{m}=\frac{4(J-O)}{m}.
$$
Bounds for the replacement of $M$ by $m$ follow below.

## 2. Coefficients from the separate heights

Write $D=D^0+xD^1+\epsilon$, using the constant and linear
terms of $S-T$. With $L=1+u$,
$$
 D^0=\frac{16(1+3u)}{27L^2}-\frac{4(1-u)}L,\qquad
 (D^0)'=\frac{8L+16(1-3u)/27}{L^3}.
$$
Equating the two leading heights gives $(9u+2)^2=73$.
For a dot denoting the $x$ derivative at zero, differentiate the
compressed recurrence before evaluating the tie,
$$
 \dot b_i=\frac{\dot p_i(w-il-p_i)+p_i(\dot w-i\dot l-\dot p_i)
                     -3b_i\dot l}{3l}.
$$
Subtract the derivative of the denominator times the leading
height from each numerator derivative and divide by $L$. At $u_c$
this gives
$$
 \dot S=\frac{68675-8037v}{432},\quad
 \dot T=\frac{11243-1585v}{1728},\quad
 D^1(u_c)=\frac{263457-30563v}{1728}=1.346419867974\ldots .
$$
Freezing $m$ changes **both** individual answers but cancels in
their difference at the tie. Deleting the $12$ and $10$ clock
counts together reverses the sign to $-0.01045639\ldots$.
With $d_*=(D^0)'(u_c)=2.546057116092\ldots$, the downward shift
of $u$ is
$$
 b=D^1(u_c)/d_*=\frac{28324-1259v}{3888v}
 =0.528825476641\ldots .
$$
The downward shift of $r$ is $\kappa=b/(2r_c)=0.3100857858945\ldots$.
The implicit function theorem applies to these simple or
symmetry-fixed contact values at $(u_c,0)$. The derivative at zero
implies local decrease in $x$. No derivative of an ordered pair
off the seam has been taken.

## 3. A uniform error check before scaling the difference

Use complex $u$ disks of radius $1/100$ about every real point of
$I$. Then $|u|\le0.76$ and $|1+u|\ge1.70$. Keep $0<x\le2^{-124}$.
Enlarge the mixed angular disk to $|Y|,|Z|\le1/30$ at $X=0$.
A half step costs at most $\sqrt{31/30}+\sqrt{1/30}<6/5$.
Use $f=(6/5)^3$ there and $f=1$ at the four real corners.

For spatial order $n=2,4,6,8$ set $i=1+n/2$.
In the disk support count grow paired faces with
$a_1=1$, $a_i=1+12(i-1)a_{i-1}$, giving
$\sum_{j<i}12^j j!\binom{i-1}j$. Cube counts start at $b'_3=6$
and grow by $13(i+3)$ for $i=4,5$, with $b'_2=0$. Add ten box
placements at $i=5$. Paired supports use at most $i$ active faces,
the other supports at most $n$. There are $2i$ choices of input.
The sparse log bound $0.32$ with radius $1/(8h)$ for $h$ active
faces and the even temporal tail from $8-n$ give the following
operator cost in units $Ux^2$, including a factor two for conversion
from row norm. At orders at least ten the full geometric sums
use $|s|^8/t^6\le x$ and $(2^{17}f)^2 x<1/4$.
$$
 C(f)=512(0.32)\frac43
 \sum_{i=2}^5 2i\,4^{8-n} f^n(0.76)^{i-2}
 \left[a_i(8i)^n+(b'_i+10\mathbf1_{i=5})(8n)^n\right]
 +1024\frac{28}{223}(2^{17}f)^{10}2^{-124}.
$$
Exact summation gives $C(1)<2^{74}$ and $C((6/5)^3)<2^{81}$.

At corners the retained graph is normal even for complex $u$
because the diagonal and rank-one terms have orthogonal supports.
Here $1.69<|l|<1.77$ and $1.99<|w|<2.01$. The chosen clusters
have separation above $0.8$ in the original units of the graph
divided by $U$. Normal resolvent inclusion and continuation along
the perturbation preserve their ranks. The seam pair remains
one equal diagonal. This costs at most $4\cdot2^{74}x^2$ in the
numerator of $R_\pi$.

Near zero, divide by $4l$. Each cosine changes by at most $0.017$
by the square root series. The distance from the all-ones matrix
is at most $3(2\cdot0.017+0.017^2)+2/30<0.2$ before the tail,
which adds less than $0.001$. On the circle of radius $1.5$
about 3 the projection norm is at most $1.5/(1.5-0.201)<6/5$
all along the perturbation. The trace pairing with a rank-one
projection costs its operator norm even for a nonsymmetric matrix.
Integrate the simple-root derivative, undo the scale, and use
Cauchy in both squares. The mixed numerator costs at most
$(6/5)30^2 2^{81}x^2$.

Since $\alpha/U$ depends on $t$ alone, the Bessel bound of the
disk audit applies throughout the complex ratio disks.
Explicitly $\nu=x(1-x/12+O(x^2))/16$, $j=x/24+O(x^2)$, giving
$-1/12+1/16+3/24-4/16=-7/48$. After leading monomials the
Bessel series differ from one by at most $1/63$ on $|t|\le1/4$
by the coefficient ratios. Thus $|\alpha/U|<4$ on the boundary
and even Cauchy summation gives $|M-m|\le2^{12}x^2$.
Both moduli exceed $1.6$. On $|x|\le1/64$ the retained
$l,m$ have moduli between $1.65$ and $1.8$, $|w|<2.1$,
so $|S|,|T|<32$. Restoring the denominator costs
$32\cdot2^{12}x^2$ per height and Taylor truncation costs
$2\cdot32\cdot64^2 x^2$ each. In total
$$
 \frac{(6/5)30^2 2^{81}+4\cdot2^{74}}{1.6}
   +2(32\cdot2^{12}+64^3)<2^{91}.
$$
Consequently $|\epsilon|\le2^{91}x^2$, $|\epsilon_u|\le
2^{98}x^2$ by Cauchy, $|D^1|\le4096$ and $|(D^1)'|\le409600$.
The derivatives are taken on continued selected roots, with no
complex eigenvalue ordering.

The leading endpoint values have opposite signs, negative on the
left, with magnitudes above $0.03$. The bounds preserve both
signs and give $2<D_u<3$ by the displayed derivative of $D^0$.
Thus there is exactly one switch. Since $|(D^0)''|<100$ on $I$,
at $y=u_c-bx$ the residual costs at most
$(50+409600+2^{91})x^2$. Divide by the lower slope 2. The
square of $r_c-\kappa x$ differs from $y$ by $\kappa^2x^2$,
so the squared-ratio error against this square is less than
$(3/2)2^{90}x^2$. The sum of the positive roots exceeds $1.6$,
proving (1). In particular the switch lies strictly between
$r_c-0.31009x$ and $r_c-0.31008x$. The origin wins the comparison
at $r_c-0.32x$ and the seam at $r_c-0.30x$.

Both $|r_{\rm sw}-r_c|$ and $|u_{\rm sw}-u_c|$ are below $2x$.
Thus the error in $2r_{\rm sw} D_u$ against $2r_cd_*$ is at most
$4(200x+409600x+2^{98}x^2)+12x<10^{-6}$.
Direct radical enclosure gives $4.342088316272<2r_cd_*<
4.342088316273$.

As a last cross-check only, multiply the **exact** $D$ by $27lM/4$.
The retained expression is $27l^2-21lw-2w^2$.
Its constant term is $27u^2+12u-23$ and its linear term is
$(322+634u+1530u^2-756u^3)/48$. The discarded quadratic costs
at most $50x^2$ since $|\dot l|,|\dot w|<1$. The two numerator
errors above multiplied by $27(1.8)/4$ plus this cost are below
$2^{98}x^2$. Cauchy gives a derivative error below $2^{105}x^2$.
The linear coefficient has derivative below 125 in absolute
value on $I$. This independently recovers the target scaled
derivative interval $(50,53)$.

## 4. Can a third momentum win?

Write $B$ for the graph after the affine removal and scaling by
$4(\alpha+\beta)$, $F$ for its spectral abscissa, and
$W_t=(\alpha c_1+\beta)/(\alpha+\beta)$. Then $R=4[F]/(YZ W_t)$.
Set $q=2/(1+u)$ and $g=q-1$, so $1.14<q<1.17$. In the limit,
$B$ becomes $cc^\top+q\,{\rm diag}(X,Y,Z)$ and
$W_t$ tends to $W=1-q/2+qc_1/2$. Call the limiting top $f_q$.
The stripped off-diagonals are $1+O(x)$ and the diagonals
$1+gX_i+O(x)$ through three derivatives uniformly. A scalar
shift makes the real matrix nonnegative. Permutation cycles
pair the square roots in its characteristic polynomial.

**Origin.** The simple branch has gap three at zero in the limit.
Averaging $F_{YZ}$ on the small rectangle gives convergence through
one derivative of the divided quantity. In the two compressed
recurrences set $l=1,w=q$. Write $p=q/3-1$,
$B_2=p(q-1-p)/3=-2q(3-q)/27$. Both quadratic coefficients
equal $B_2$. The cubic coefficients are
$e_1=B_2(q-1-2p)/3$ and $e_2=B_2(q-2-4p)/3$.
The fully equal restriction is exactly $3+(q-3)z$ near zero.
By permutation symmetry the coefficient of $XYZ$ is therefore
$3(e_1-e_2)$, and that of $Y^2Z$ is $(e_2-2e_1)/2$.
Including the weight derivative, the limiting slopes in $X$ and
in either other square are
$$
 12(e_1-e_2)-q B_2=B_2(5q-12)/3>0.29,\qquad
 2(e_2-2e_1)=-2qB_2/3>0.11.
$$
Hence $R-R_0\ge0.25X+0.10(Y+Z)$ in a fixed small box.

**Double seam.** Use the full matrix instead of eliminating a
state. On $Y=Z=1$ write $d_t(X)$ for the equal upper diagonals.
The first diagonal tends to 1 as $t,X\to0$, and $d_t(X)$ tends
to $q$ in the sense of uniform errors. Along the line the limiting
$X$ derivatives of the joint term, each single and base are
$0,q/2-1,q/3-1$. The active constant vectors at tops 2 and 3
give the latter derivatives. Including the weight, the slope at
zero is $4(1-2q/3)+qg>1$.

Let $A'=1-Y$, $B'=1-Z$, $\sigma=A'+B'>0$. Test the nonnegative
vector
$$
 h=((29/5)\sigma,\sqrt{A'},\sqrt{B'})^\top .
$$
We claim $Bh\ge(d_t(X)+(28/5)\sigma)h$ componentwise for small
$t,X,\sigma$, uniformly in their relative sizes. In the first
row, after division by $\sigma$, the limiting surplus is
$1-(29/5)g\ge7/500$. In each transverse row the diagonal loss
is at most $(g+o(1))\sigma$ by integrating the stripped derivatives
from the line. The first column restores $(29/5)(1+o(1))\sigma$
times the corresponding square root. The other entry is
nonnegative and $29/5-g>28/5$. A zero component requires no
division. Iterating after a scalar shift proves the asserted
lower bound on $F$ even for a reducible matrix.

Each single top has limiting departure slope $2/(2-q)<2.45$,
by differentiating $2/\lambda+A'/(\lambda-q+qA')=1$ at
$A'=0$, and likewise for $B'$. The subtracted increases thus
cost at most $2.45\sigma$ in a small box. The line bracket is
positive, $YZ\le1$, $W_t\le1$, and $4(28/5-2.45)>12$.
Integrating the line slope gives $R-R_\pi\ge X+12\sigma$.
This check uses neither a gap between the transverse roots nor a
lower bound on the ratio of the two departures.

**Complement.** For a hypothetical sequence of competitors as
$t\downarrow0$, extract convergent ratios and arguments on the
closed cube. The divided joint limit applies to varying ratios.
At two missing increments the reference top is simple above $q$,
so average the mixed derivative. At just one missing increment
the required single derivative exists except possibly at
$X=Z=1,Y=0$ or its exchange. For clarity, at this exception
the top tends to $q$. For positive cosines take left and right
positive eigenvectors with inner product one, and let $p_i$ be
their componentwise products. The sum of off-diagonal pairings
in row or column 2 is $p_2(F-B_{22})$. Differentiating the
cosine factors and using the stripped derivative bounds gives
$F_Y=p_2(q-F)/(1-Y)+o(1)$ uniformly along the vanishing increment.
Its average tends to zero. Extend to zero cosines by continuity.
The subtracted slope tends to $q/2-1$ and the divided limit is
4, well above both contacts. Thus the limiting classification
excludes the compact complement of the two open boxes with a
strict uniform margin. This argument supplies no explicit $t_g$.

## Verification boundary

The [exact checks](../checks/curve_audit.py) use rational arithmetic
in the quadratic field, sign tests for square roots, negative
controls and the uniform budgets. The [Lean checks](../checks/PlaquetteCurveAudit.lean)
address ten scalar identities and implications. Neither verifies the
construction of the physical graph, the inherited support bounds or
the full compactness proof. External review is open. This concerns a
normalized comparison at fixed spacing. It does not move the minimum
of the energy itself, establish a phase transition, locate a switch
on an individual finite grid, derive TECT dynamics or yield a
continuum Yang-Mills mass gap.
