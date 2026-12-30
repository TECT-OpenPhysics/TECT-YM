# Auditing the joint Wilson limit through the symmetric transfer

## 1. Decision

The [joint limit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/abc0cbe94cd2011dccbc2720e155cb5927a89e2f/notes/coupling-ray.md)
survives this second internal derivation. The target was known.
We also obtain uniform convergence of the **divided** comparison for
each positive finite limiting ratio, even at the exceptional corner,
and locate every sequence with vanishing limiting comparison.

Use four Euclidean dimensions, dynamical SU(2) Wilson links, the
gauge-invariant product probability Haar row, all representations,
no gauge fixing, a periodic spatial cube of side $N\ge6$ or its
thermodynamic dispersion, and stationary two-sided time reflected
at zero. Keep spacings $\ell,a>0$, time $na$, momentum $(x,y,z)/\ell$
and $\hbar=1$. Denote the least centered plaquette band energy by
$E$. Use physical characters at finite volume. Take
$0<s\le2^{-62}$ spatially and $0<t\le13/10$ temporally.
Write $X,Y,Z$ for the squared sines of the three half angles,
$D=\operatorname{diag}(X,Y,Z)$, $c_i=\sqrt{1-X_i}$ with
$(X_1,X_2,X_3)=(X,Y,Z)$, and
$$
 [g]=g(x,y,z)-g(x,y,0)-g(x,0,z)+g(x,0,0).
$$
Use the same bracket on functions of the sine squares. Put
$k=I_2(t)/I_1(t)$, $v=k^2$, $j=I_3(t)/I_1(t)$ using modified
Bessel functions, and $d(z)=z/(1-z)$. Define
$$
 A_2=(d(v)+3d(vj)-4d(v^2))/16,\quad
 \alpha=s^2 A_2,\quad\beta=s^4/256,\quad
 R=\frac{-a[E]}{YZ(\alpha c_1+\beta)},\quad
 R_*=\frac{-4a\,\partial_y^2\partial_z^2 E_\infty(0)}{\alpha+\beta}.
$$
Use $YZ>0$ for $R$. The physical energy saved is $-[E]$.
For $s,t\downarrow0$, $\rho=s/t\to r\in(0,\infty)$, put
$$
 q=\frac2{1+r^2},\qquad f_q=\lambda_{\max}(cc^t+qD),\qquad
 H_q=\frac{4[f_q]}{YZ(1-q/2+(q/2)c_1)} .
$$
We recover the earlier comparison and a uniform strengthening.
$$
 R_*\to L(r)=\frac{16}{27}\frac{1+3r^2}{(1+r^2)^2},\qquad
 \boxed{\sup_{N,\,YZ>0}|R-H_q|\to0}.                           \tag{1}
$$
Include the thermodynamic torus in the supremum. The second
statement is for a fixed limiting $r$, with no claimed uniformity
as $r\downarrow0$. The limiting infimum on the torus, over the union
of physical grids, or on individual grids with $N\to\infty$ is
$\inf H_q$. We find
$$
 \inf H_q>0\quad(0<r<1),\qquad
 \inf H_q=0\quad(1\le r<\infty).
$$
For $r\ge1$, $R\to0$ along such coupling sequences if and only if
$(x,y,z)\to(0,\pi,\pi)$ modulo periods, with the specified common
axis. The corner $(\pi,0,\pi)$ approached with $Y>0$ gives **4**
for $q\ge1$, including the triple collision at $q=1$.
The sign of $R$ at positive couplings cannot be inferred from a
zero limit. At fixed $r$ with $0<r<1$, (1) does imply strict
positivity uniformly in volume for sufficiently small couplings.

## 2. Symmetric transfer and two coefficient tests

Let $\chi_f$ be a full fundamental square trace, $V=\sum_f\chi_f/2$,
$M=\exp(sV/2)$ and $K=M A_t M$. The temporal convolution is
proportional per quaternion link to $\exp(t U\cdot U')$, normalized
to probability. For the positive Haar-unit vector $K\Omega=\Lambda\Omega$,
multiplication by $\Omega$ sends the stationary transition
$K(\Omega g)/(\Lambda\Omega)$ on density $\Omega^2$ to $K/\Lambda$.
Centering removes exactly this line.

Shared analytic inputs are the [momentum audit, Sections 2 to 5](https://github.com/TECT-OpenPhysics/TECT-YM/blob/abc0cbe94cd2011dccbc2720e155cb5927a89e2f/notes/momentum-audit.md)
and [curvature audit, Sections 1 and 2](https://github.com/TECT-OpenPhysics/TECT-YM/blob/abc0cbe94cd2011dccbc2720e155cb5927a89e2f/notes/curvature-audit.md).
We use the free harmonic estimates, isolation of all three divided
rates in $[127/128,129/128]$ with other centered rates at most
$73/128$, the analytic graph $G$ over full square traces in normalized
creator coordinates, its deletion property, stabilization and
thermodynamic identification. The upper log eigenvalue is
$-aE-4\log k$. The even-sheet analytic continuation is auxiliary.
On $|s|\le2^{-17}$ and $|t|\le1/4$, the divided graph is even in
$t$ and $\|G-I\|_\infty\le28/251$ on **all spatial entries**.
We do not assume the target mixed derivative, infimum passage or
reference sign.

### Two insertions at positive temporal coupling

Write $b=k^4$, and let $P$ project onto all full square traces.
At fixed $N,t$ expand the symmetric $K$ directly. Its first
coefficient is $(VA_t+A_tV)/2$, with zero square compression.
The second is $(V^2A_t+A_t V^2)/8+VA_tV/4$.
For an intermediate free multiplier $bx$ outside $P$ the latter
gives $(1+x)/4$ after dividing by $b$. Eliminating the first-order
complement by $(b-A_t)^{-1}$ there gives the second summand in
$$
 W(x)=\frac{1+x}{4}+\frac{(1+x)^2}{4(1-x)}
     =\frac12+d(x).
$$
Here $W$ multiplies the two matrix elements of $V$. No small gap
within $P$ was inverted. The division by $\Lambda$ and the log
affect only the common diagonal at second order, since the free
block is scalar and the first-order compression vanishes. Any
analytic change of graph coordinates equal to identity initially
leaves this quadratic term unchanged.

To see the selection rule, give each face its own coupling.
A center flip on one link changes the signs of incident couplings
and traces. Covariance of the normalized map, graph and log
requires even link counts with the two marks included.
Through degree five the odd faces form a closed binary surface
of at most seven faces. Its dual edges are a closed binary
one-cochain. A nonzero period would meet each of $N^2$ parallel
lines. Otherwise the edges are a cut, by integrating the
cochain from a base point. In each direction at most one slice
can be nonconstant, since a nonconstant periodic square slice
has at least four in-plane cut edges. All constant slices agree
by intersection, leaving at most one exceptional vertex. Thus
the surface is empty or a cube boundary. This excludes all odd
degrees through five also at odd periods.

For distinct marks the two insertions must be those marks.
Squaring one trace gives the vacuum and a spin-one trace.
Only the vacuum overlaps the square of the other trace.
For link-disjoint marks the other order has multiplier $b^2$,
and $W(1/b)+W(b)=0$. Omitting the intermediate vacuum fails
this test. On a shared link write the two traces as $2u\cdot U$
and $2w\cdot U$ with independent Haar private paths. The conditional
mean of their product is $u\cdot w$ of squared norm $1/4$.
The product has squared norm one, with the remaining $3/4$
in the symmetric traceless quadratic representation of the link.
The free multipliers are $k^6$ and $k^6j$. Thus after the
two half traces the per-neighbor coefficient is
$(W(1/b)+W(v)/4+3W(vj)/4)/4=A_2$.

### Four insertions by vacuum deflation

At fixed finite volume in the even-sheet space,
$A_t=|1\rangle\langle1|+bP+o(b)$ in norm. The sheet condition
excludes winding competitors and higher harmonics have vanishing
divided multiplier. Thus
$$
 K=|m\rangle\langle m|+bMPM+o(b),\qquad m=M1.
$$
The actual Perron projection differs from the projection onto
$m$ by $O_N(b)$ at fixed real $s$ near zero, by separation of
$\|m\|^2$ from zero. Compressing the rank-one term on both sides
by the actual orthogonal complement costs $O_N(b^2)$.
The limiting divided block is the Gram operator of the projected
$M\chi_f/\|m\|$. Its Gram matrix is the full trace covariance
in density $e^{sV}/\int e^{sV}$. In the normalized chart the
same matrix occurs entrywise. Indeed the free map on nonconstant
creator inputs tends to zero and its divided derivative to $P$.
The remaining normalized multiplication has derivative on square
input $g$ given in square output $f$ by this covariance. No
products of proper sub-support coordinates contribute, since
a nonempty proper subset of the square is a forest and Haar
integration at a leaf kills the invariant exact-support part.
The graph has identity square compression. This also accounts
for the subtraction at the trivial character. The finite-volume
deflation is a coefficient check only. Uniform errors below use
the analytic graph bound.

In the row partition integral normalize each tilted face by
its own integral. Every positive-degree term on a face then
has zero integral on any one of its links with the others held
fixed. Through total degree six an all-even selection on at
most three distinct faces has a private link. The other possible
selection is the six distinct faces of a cube. Lower mixed terms
are absent, so its coefficient is unchanged in the log partition
function. Orient the cube coherently. Twelve edge integrations
each identify opposite indices at cost $1/2$, leaving one color
sum at each of eight vertices. Differentiating twice for full
trace covariance leaves four half traces and gives
$2^{8-12-4}=1/256$ per cube containing the two marks. The
quadratic endpoint coefficient is scalar, so the matrix log
does not change this fourth-order motion.

## 3. Propagation and a larger derivative disk

In the face-center basis the two Fourier factors $N^{-3/2}$
remove the translation count. The center offset for normal $i$
is $\sum_{j\ne i}e_j/2$. A parallel neighbor across a link
is one tangential step away. An opposite face is one normal
step away. Different normals $i,j$ give the four displacements
$(\pm e_i\pm e_j)/2$ for either incidence. This gives
$$
 J=4(cc^t+2D-\operatorname{tr}(D)I),\qquad C=4cc^t-2I .
$$
Reciprocal shifts conjugate by the corresponding diagonal signs.
At grid points the log graph equals $gI+\alpha J+\beta C+E_t+E_6$
with angle-independent $g$, fourth-degree change $E_t$ from its
temporal endpoint and spatial tail $E_6$ from degree six.
The log series in the absolute spatial row norm costs at most
$m_0=28/223$. Cauchy in $s$, then subtraction of the endpoint
and division by $t^2$ on the temporal circle, give
$$
 \|E_t\|_\infty\le32m_0 2^{68}t^2s^4,\qquad
 \|[s^n]E_6\|_\infty\le m_0 2^{17n}\quad(n\ge6).
$$
At degree $n$ the **sum** of shortest coordinate distances is at
most $3n/2$. Follow a chain of active faces from the input to a
face supporting an output edge. The two end legs cost $1/2$ each
and any two edge midpoints on one face are at sum distance at
most one. Deletion gives range $j+1$ at graph degree $j$, and
every factor in a log word has degree at least two. The triangle
inequality gives the stated bound even across the seam. Split
all shortest ties independently over both signs. Reflection
then gives products of cosines with total doubled frequency
at most $3n$. This interpolation agrees at every physical
character. Stabilization of each degree and the summable tail
give the same estimates in infinite volume.

Put $h=\alpha/(\alpha+\beta)$, $h_0=1/(1+\rho^2)$.
Subtract $g-4\alpha\operatorname{tr}(D)-2\beta$ times the identity
and divide by $4(\alpha+\beta)$. The scalar is affine in sine
squares. Write
$$
 B=cc^t+2hD+U,\quad U=(E_t+E_6)/(4(\alpha+\beta)).
$$
For its spectral abscissa $F$, the exact physical quotient is
$4[F]/(YZ(1-h+hc_1))$. Since the angular second derivative
of the sine square at zero is $1/2$, we get $R_*=4F_{\infty,YZ}(0)$.
For $0<t\le1/4$ the Bessel series and recurrence give
$I_3/I_2\le t/6$, $k=t/(4+tI_3/I_2)$, $j\le v\le t^2/16$.
Thus $|16v/t^2-1|\le t^2/12$ and $|16A_2-v|\le8v^2/(1-v)$.
It follows that $|256A_2/t^2-1|\le t^2$, whence
$1-h\le(16/15)(1-h_0)$ and
$|h-h_0|\le(16/15)(1-h_0)t^2$.

For $|X_i|\le1/16$ a frequency of doubled size $j$ is the
average of $(\sqrt{1-X_i}\pm i\sqrt{X_i})^j$, bounded by
$1.29^j$ and analytic after averaging. Use
$1/(4(\alpha+\beta))=64(1-h)/s^4$ and the geometric ratio
$2^{17}1.29^3s<1/2$. The Euclidean operator norm obeys
$$
 \|U\|_2\le1.74\cdot64m_0(1-h)
 (32\cdot2^{68}1.29^{12}t^2+2\cdot2^{102}1.29^{18}s^2)
 \le(1-h)(3\cdot10^{24}t^2+14\cdot10^{33}s^2).
$$
This is below $0.01$ for $t\le10^{-14}$ and $s\le2^{-62}$.
The core is within $0.33$ of the all-ones matrix by
$|c_i-1|\le1/31$. On the circle about 3 of radius $3/2$ the
rank-one projection along the segment adding $U$ costs at
most $1.5/(1.5-0.34)<1.3$. Differentiating the root along
this segment gives the trace of $U$ times that projection,
bounded by $1.3\|U\|_2$ by rank one. The mixed coefficient
therefore costs at most $16^2$ times this last bound.

## 4. A test using two restrictions

With $Q=2h$ set exactly $m=1,2$ of the transverse sine squares
to $z$ and the other coordinates to zero. In the core, compress
to the normalized constant vector in each group. The omitted
lines have eigenvalues zero or $Qz$, so the branch at 3 is the
upper root of
$$
 \lambda^2-(3+(Q-m)z)\lambda+(3-m)Qz=0 .
$$
Substitution gives the slope $m(Q/3-1)$ and the coefficient of
$z^2$ equal to $Qm(3-m)(Q-3)/27$. Subtract twice the single-axis
coefficient from the two-axis coefficient and multiply by four.
The result is $8Q(3-Q)/27$. Its derivative in $Q$ costs at most
$8/9$. Replacing $2h$ by $2h_0$ and including the preceding
errors yields
$$
 \boxed{|R_*-L(\rho)|\le(1-h_0)(5\cdot10^{27}t^2+2\cdot10^{37}s^2)}
 \qquad(0<t\le10^{-14},\quad0<s\le2^{-62}).                    \tag{2}
$$
This proves the derivative claim with stronger constants. For
$u=r^2$, keeping only the fixed-temporal first correction would
give $(16/27)(1+u)$, exceeding $L(r)$ by
$(16/27)u^2(3+u)/(1+u)^2$. At $r=1$ the derivative limit
coincides with its value at $r=0$. In the original wedge
$s\le10^{-10}t$ the formula is strictly increasing in the ratio
and gives distinct limits. The [fixed-coupling audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/abc0cbe94cd2011dccbc2720e155cb5927a89e2f/notes/fixed-audit.md)
gives the physical infimum $R_*$ there and an error at most
$0.442\pi^2/N^2+2^{-N}$ for an individual grid minimum at
$N\ge36$. This handles the vanishing-ratio edge as well.

## 5. The exceptional corner without an internal gap

On the entire real cube write the off-diagonals of $B$ as
$c_i c_j(1+u_{ij})$. In each such entry the doubled frequencies
are odd exactly on axes $i,j$. Each Chebyshev polynomial in
$c_k$ has the parity of its degree and absolute coefficient sum
at most three to that degree by recurrence. After removing the
two factors, only powers of $1-X_k$ remain. Thus the cost through
two derivatives on the closed cube is at most
$(1+3n)^2 3^{3n}$ per unit of spatial coefficient at degree $n$.
The diagonal errors have the same bound. Section 3 implies
convergence of these errors and $u_{ij}$ to zero in $C^2$,
uniformly in period. In particular $B$ has nonnegative
off-diagonals for sufficiently small couplings. A scalar shift
makes it nonnegative. The spectral abscissa then agrees with the
shifted Perron root after undoing the shift. Continuity gives
uniform convergence to $f_q$ before dividing.

To prove (1) consider any sequence, passing to a convergent
subsequence of arguments. For limiting $YZ>0$ continuity
suffices. If $Y,Z\to0$, the reference top at $(X,0,0)$ is at
least $2>q$ and simple by rank one above the diagonal spectrum.
Convergence of the mixed derivative in $Y,Z$ follows by a
local resolvent circle. Average on the shrinking rectangle.
If only $Y\to0$, a first derivative suffices at the joint and
subtracted points. The reference root at $(X,0,Z)$ exceeds $q$
if two cosines are nonzero, since their secular contributions
at $q$ sum to at least $2/q$. With just the second active, the
root is simple above $q$ when $q<1$. Derivatives are only taken
in the small increments. The case $Z\to0$ is symmetric.

Consider the remaining case $X,Z\to1$, $Y\to0$, $q\ge1$.
Take all cosines positive first. For $0\le y'\le Y$ replacing
$Y$, let $l,v$ be positive left and right vectors at the top,
$l^tv=1$, and $p_i=l_i v_i$. Write $a_i=B_{ii}$ and
$J_{ij}=l_i B_{ij}v_j$ for $i\ne j$. The two eigenvector equations
give
$$
 \sum_{j\ne i}J_{ij}=\sum_{j\ne i}J_{ji}=p_i(F-a_i).
$$
These nonnegative sums are bounded independently of the vectors'
norms. The off-diagonal logarithmic derivatives are
$-(\mathbf1_{i=2}+\mathbf1_{j=2})/(2(1-y'))+o(1)$ uniformly.
Differentiating the eigenvalue, without differentiating the vectors,
gives
$$
 F_{y'}=p_2\left(2h-1-\frac{F-a_2}{1-y'}\right)+o(1)
       =p_2\frac{2h-F}{1-y'}+o(1),
$$
using $a_2=1+(2h-1)y'+o(1)$. Since $F\to q$ and $2h\to q$,
this tends to zero uniformly. Integrate and extend by continuity
to missing cosines before dividing by $Y$. The same identity
holds for the reference matrix with no error. At the subtracted
point $(1,0,0)$ the reference active block has constant top vector
on the last two sites and derivative $q/2-1$. Hence both quotients
tend to $4(1-q/2)/(1-q/2)=4$. This covers the triple crossing
and upgrades a one-sided estimate to equality. Compactness by
subsequences proves the uniform assertion in (1).

## 6. Where can the limiting saving vanish?

Here is a direct comparison by exact finite differences. Write
$A=f_q(X,0,0)$, $a=A-f_q(X,Y,0)$, $b=A-f_q(X,0,Z)$,
$d=A-f_q(X,Y,Z)$, $B_0=qX(1-X)$ and $c_0=A-qX$.
First take $X,Y,Z<1$. Every top exceeds $q$ by the secular
equation. Increasing either increment decreases the top, since
$(1-Y)/(\lambda-qY)$ decreases at fixed $\lambda>q$.
Thus $d\ge a,b\ge0$. Multiplying the secular equation by
$\lambda$ and subtracting the base identity gives
$$
 C(d)d=G_Y(d)+G_Z(d),\quad
 C(d)=1+\frac{B_0}{c_0(c_0-d)},\qquad
 G_Y(d)=Y\frac{A-q-d}{A-qY-d}.
$$
The single losses satisfy $C(a)a=G_Y(a)$ and $C(b)b=G_Z(b)$.
Subtract the joint identity from the sum to obtain
$$
 C(d)(a+b-d)=a(C(d)-C(a))+b(C(d)-C(b))
      +G_Y(a)-G_Y(d)+G_Z(b)-G_Z(d).                            \tag{3}
$$
All terms on the right are nonnegative. In particular
$$
 G_Y(a)-G_Y(d)=
 \frac{qY(1-Y)(d-a)}{(A-qY-a)(A-qY-d)}.
$$
This proves nonnegativity everywhere by continuity. For strictness
at the boundary, take limits of the roots first. If the joint top
exceeds $q$, all denominators stay positive. With $YZ>0$ the
losses $a,b$ are positive and $d>a,b$ by strict decrease of the
secular sum at the joint top. Equality requires $Y=Z=1$ and
$B_0=0$. Only $X=0$, $q<1$ can give a joint top above $q$ there.
At $(0,1,1)$ in sine squares the four tops are
$\max(1,q),2,2,3$, confirming equality when $q\le1$.

If the joint top equals $q$, at most one cosine is nonzero,
since two active coordinates give a secular sum at least $2/q>1$.
With $X=1$, say $Z=1$, the four tops give
$[f_q]=q+2-f_q(1,Y,0)-\max(1,q)$.
Here $f_q(1,Y,0)<2$ for $Y>0$ by the secular test at 2.
A joint top of $q$ requires at most one active cosine, and
if $q<1$ its active diagonal $1+(q-1)Y$ exceeds $q$ unless
$Y=1$. In that last case $[f_q]=q+2-2= q>0$.
For $X<1$ we must have $Y=Z=1$ and $q\ge1$. Write
$P=f_q(X,1,0)=f_q(X,0,1)>q$.
For $q=1$ this strict inequality also holds at $X=0$.
At a top above $q$ the loss equation for a unit increment is
$C(a)a=1$, so $a=A-P$. We need $2a\ge A-q$.
When $0<X<1$, $C(A-q)(A-q)=A-q+X(A-q)/(A-qX)$
since $c_0-(A-q)=q(1-X)$. The base secular equation gives
$A=3-X+qX(1-X)/(A-qX)$, hence
$C(A-q)(A-q)=3-q$.
Since $a<A-q$ and $C$ is increasing, $C(a)(A-q)\le3-q\le2$,
strict if $q>1$ or $0<X<1$. For $X=0$ use $C=1$, $A=3$
directly. Thus $2a\ge A-q$ by $C(a)a=1$, with equality in this
joint-top case precisely at $q=1,X=0$.

Finally the missing axes have strictly positive extended values.
At $Y=0$ and $Z>0$ with joint top above $q$, use (3) divided
by $Y$ and retain the $G_Y$ difference. Its limiting numerator
after division has the positive factor $q b$.
At $Y=Z=0$, $b/Z$ tends to $(A-q)/(A C(0))>0$ and
$(d-a)/Z$ has the same limit by smoothness. Divide (3) by
$YZ$ and again retain that difference. The exceptional corner
was settled in Section 5. The denominator factor $1-q/2+(q/2)c_1$
is bounded below by $1-q/2>0$. Hence $H_q$ extends continuously
to the compact cube and vanishes exactly as claimed. This proves
the strict positive minimum when $q>1$ and the characterization
of minimizing sequences when $q\le1$. Testing any fixed point
with $YZ>0$ by dense physical grids, including odd periods, now
gives all three infimum limits. The minimum of the extension
may lie on an excluded axis. In particular the origin test
gives only an upper bound outside the fixed wedge.

## 7. Verification and boundaries

The exact Python checks compare the symmetric weights, oriented
cube colors, link and cube displacements on periods 6 through 9,
two quadratic radicals, and all principal minors at rational test
points. There are 480 bracket tests. Zero at a corner is checked
analytically too. The Lean file addresses ten algebraic steps.
The Wilson analytic inputs, convergence, strictness and
thermodynamic interpretation require mathematical review.
The exact size of the optimum throughout $10^{-10}<r<1$ remains
open. This internal audit gives no continuum construction, mass
gap in the continuum, new microscopic TECT identification or
physical state at zero coupling.
