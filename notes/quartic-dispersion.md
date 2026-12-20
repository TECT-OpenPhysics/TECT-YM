# The full quartic dispersion of the lowest Wilson plaquette branch

## 1. Statement and scope

In the [preceding edition](https://github.com/TECT-OpenPhysics/TECT-YM/commit/aef5d75eca944c4493330e4929b403611de226ef)
the Gaussian saddle calculation left the directional quartic open.
Here the full quartic is strictly negative in **every** nonzero real
direction. At equal norm it is most negative on the axes and least
negative on the body diagonals. The resulting critical ratio exceeds
one. This determination uses the analytic Wilson inputs specified
below. It is an internal derivation subject to external review.

Use four Euclidean dimensions, dynamical SU(2) links, cubic spatial
period $N\ge5$, stationary two-sided time with reflection $n\mapsto-n$,
and the complete gauge-invariant row with product Haar probability,
all spins and no gauge fixing. Set $0<t\le13/10$ (time coupling),
$0<s\le2^{-62}$ (space coupling), and fix the step $a>0$ and spatial
spacing $\ell>0$. For spatial plaquette fundamental half traces $P_i(x)$,
let $M=\exp[(s/2)\sum_{x,i}P_i(x)]$. The physical transfer is
$K/\lambda_0(K)$ with $K=M A_t M$ and $A_t$ the product of normalized
one-link kernels proportional to $\exp(tX_e\cdot Y_e)$ on unit
quaternions. Center at the true Haar-unit Perron vector in each volume.
The momentum columns use $N^{-3/2}$ and the face centers
$x+\sum_{j\ne i}\hat e_j/2$. The lowest energy is measured from the
vacuum by $-\log(\lambda)/a$ on the normalized rate. In units with
$\hbar=1$ the arguments $p$ are dimensionless, physical momentum is
$p/\ell$, and Euclidean time is $\tau=na$.

For $k=I_2(t)/I_1(t)$, $x_0=k^2$, $b=k^4$ and $j_0=I_3(t)/I_1(t)$,
using modified Bessel functions, put
$$
 C_2=3\left(\frac{x_0}{4(1-x_0)}+\frac{3x_0j_0}{4(1-x_0j_0)}
                -\frac{x_0^2}{1-x_0^2}\right),\quad
 \alpha=\frac{C_2 s^2}{12},\quad \beta=\frac{s^4}{256},\quad
 F=12(\alpha+\beta),\quad h=\frac{\alpha}{\alpha+\beta}.
$$
The momentum and global audits give $t^2/50\le C_2\le t^2/4$.
In particular $0<F<2^{-124}$ and $0<h<1$.

For unit $v$, write $X=\sum_i v_i^4$. At zero the dimensionless
energy difference has the expansion
$$
 a[E_1(\rho v)-E_1(0)]
       =D\rho^2/2+E_4(v)\rho^4+O(F\rho^6),\qquad D=a\kappa .
$$
The full coefficient is given in (4) below by convergent moments,
including a reduced resolvent and the true logarithm. We prove
$$
 \boxed{-F/130<E_4(v)<-F/500,\qquad
 E_4(v_d)-E_4(v_a)>F/600,}                                  \tag{1}
$$
where $v_a=(1,0,0)$ and $v_d=(1,1,1)/\sqrt3$. These bounds also hold
for the finite shortest-lift Taylor coefficients. Their physical
meaning is established by grid differences in Section 6. For physical
momentum the quartic energy coefficient acquires the factor $\ell^4/a$.
In particular (1) does not compare a rest mass with a kinetic mass.

## 2. The fourth differentiated remainder

Here are the inherited inputs from the momentum audit (sections 2 to 7),
curvature audit (sections 1 to 6) and global audit (sections 1 to 5).
The three upper centered rates at each grid momentum are $b$ times
the roots of an analytic graph matrix $B_N$, with divided roots in
$[127/128,129/128]$ and remaining centered rates at most $73b/128$.
The graph comes from the derivative in normalized creator coordinates
at the stationary point. The physical intertwiner removes the Perron
line. In particular $b$ is a scale for the already normalized rates,
not a substitute denominator. Center-sheet evenness in the analytic
construction retains this band on the full physical row at $N\ge5$.
The graph need not be Hermitian. Its eigenvalues on the grids, not
its coordinate lengths, give physical rates. The earlier limiting
physical Gram argument gives the leading weight $w_i(0)>2/25$.
The centered contraction $15/16$, global gap and positive curvature
$F/7<D<F/4$ are retained, with the curvature bounds also at finite $N$.

We suppress $N$ temporarily. With $c_i=\cos(p_i/2)$ write
$$
 B(p)=g I+T(p)+R(p),\quad
 T_{ii}=2\alpha\sum_{j\ne i}\cos p_j+2\beta\cos p_i,\qquad
 T_{ij}=4(\alpha+\beta)c_i c_j\quad (i\ne j).
$$
Here $g$ is independent of momentum. This is the divided temporal
endpoint reference for the cube only. The entire difference at
positive $t$, including repeated faces, belongs to $R$. No time
coupling is set to zero in the physical energy.

For $d=\|\delta\|_\infty$ define $|R|_m$ as the largest over output
labels of the sum over input labels and center displacements $\delta$
of the absolute real-space entries times $\max(1,d^m)$.
Use shortest representatives and split every tie equally in each
tied coordinate. The phase at an allowed grid momentum is unchanged.
Every coordinate reflection fixes the labels and changes the sign
of just that coordinate of the displacement, with the same weight.
Permutations act on both the labels and coordinates.

The curvature audit bounds degree $j\ge1$ in $s$ by
$A_0 R_*^{-j}$ in unweighted absolute row sum, where
$A_0=28/251$, $R_*=2^{-17}$. A marked connected cluster has
$d\le j+1$. Odd degrees through five vanish by face parity. The
degree-four difference from the divided temporal endpoint costs the
factor $128t^2$ by even time analyticity for $t\le1/8$ and separate
bounds otherwise. Thus for $m=2,4$ and $q=s/R_*\le2^{-45}$,
$$
 |R|_m\le A_0\left(128t^2\,5^m q^4+
                    \frac{7^m q^6}{1-2q}\right).
$$
Indeed the successive weight ratios from degree six are at most
$(8/7)^4<2$. Compare the terms separately to $t^2s^2/50$ and
$3s^4/64$, whose sum is at most $F$. The two ratio bounds are
$6400 A_0 5^m 2^{-56}$ and
$64 A_0 7^m 2^{-22}/[3(1-2^{-44})]$. This gives
$$
 |R|_2\le\epsilon F,\quad \epsilon=1/32768,\qquad
 |R|_4\le F/700.                                               \tag{2}
$$
This applies before selecting momentum and does not sum pointwise
errors over $N^3$ fibers. In particular each fourth partial of $R$
has real-momentum row norm at most $F/700$. A unit directional
fourth derivative costs at most $9F/700$ everywhere. At zero we
will use the stronger reflection average.

The shortest-lift matrices converge with these moments. At order $j$
the earlier component argument identifies the lifted coefficients
when $N>2(j+1)$, since the marked cluster has span at most $j+1$.
For $N\ge15$, $m_0=\lfloor(N-1)/2\rfloor$, the fourth-weight
difference with any larger period is at most
$2A_0(m_0+1)^4 q^{m_0}/(1-2q)$. This also controls all lower moments.
A comparison that exploits aliases on the grid alone would not justify
a stronger off-grid order here.

## 3. Exact second and fourth coefficients, including both doublet states

Let $u=(1,1,1)^T/\sqrt3$, $P=uu^T$, $Q=I-P$. At zero
$B(0)=rP+r_dQ$ by permutation symmetry. Set $\gamma=r-r_d$.
The reference splitting is $F$. At zero $R(0)$ is also permutation
invariant, hence normal with spectral radius at most $\epsilon F$.
Consequently $|\gamma-F|\le2\epsilon F$ and $r$ is the actual
symmetric divided rate, $127/128\le r\le129/128$.

Use the full real-space coefficients $B_\delta$ (zero for absent
entries) to define
$$
 A(v)=-\tfrac12\sum_\delta B_\delta(v\cdot\delta)^2,\qquad
 C(v)=\tfrac1{24}\sum_\delta B_\delta(v\cdot\delta)^4.
$$
Reflection makes the pencil $B(\rho v)$ even. Write its simple root
as $r+\rho^2 r_2+\rho^4 r_4+O(\rho^6)$. Normalize its right
eigenvector to have $u$ component one. Its order-two $Q$ component is
$QA(v)u/\gamma$. Comparing the scalar component through fourth order
therefore gives
$$
 r_2=u^TA(v)u,\qquad
 r_4(v)=u^TC(v)u+\frac{u^TA(v)QA(v)u}{\gamma}.                 \tag{3}
$$
Equivalently the Schur complement at the moving eigenvalue has
doublet inverse $\gamma^{-1}Q+O(\rho^2)$ for fixed positive couplings.
The two off-block factors both start at order two. The inverse
correction thus enters only at order six. In an orthonormal basis
of $Q$ the numerator is a sum of two left-right products. Replacing
it by a squared norm would require extra symmetry at nonzero momentum.

By symmetry $r_2=-rD/2$ on the unit sphere. Taking the logarithm
of the actual ratio $b\,r(\rho v)/(b\,r)$ gives
$$
 \boxed{E_4(v)=-\frac{u^TC(v)u}{r}
       -\frac{u^TA(v)QA(v)u}{r\gamma}+\frac{D^2}{8}.}            \tag{4}
$$
For general $p$ use $A(p),C(p)$ and replace the final term by
$D^2|p|^4/8$. This is an all-orders formula in the two couplings.
In particular the $\gamma$ in it is the full splitting. Using
the graph series with (2) and the stabilizing tails gives a
convergent specification rather than a finite hopping truncation.

For explicit scalar coefficients let $L=E_4(v_a)$ and $M_d=E_4(v_d)$.
The complete homogeneous polynomial is
$$
 E_4(p)=L\sum_i p_i^4+(3M_d-L)\sum_{i<j}p_i^2p_j^2.             \tag{5}
$$
Indeed signed permutations leave exactly those two monomials after
symmetrization. On a diagonal the matrix commutes with all
permutations at every small $\rho$, so both couplings to $Q$ vanish
exactly. On an axis the two equal transverse coordinates remove only
the antisymmetric transverse direction. Equation (3) still uses the
whole doublet projection. No uniform lower bound on the mixing
product itself is assumed.

## 4. Computing the reference without assuming an angular sign

Use a subscript $*$ for the reference $gI+T$, and write
$A_*,C_*$ for its second and fourth coefficients. For unit $v$ put
$x_i=v_i^2$, $X=\sum x_i^2\in[1/3,1]$. The off-diagonal entries
of $A_*$ are $-(\alpha+\beta)(x_i+x_j)/2$. The diagonal is
$-\alpha(1-x_i)-\beta x_i$. Subtracting the mean from its row sums gives
$$
 (QA_*u)_i=\frac{\alpha-3\beta}{2\sqrt3}(x_i-1/3),\qquad
 u^TA_*u=-4\alpha/3-\beta.
$$
The pure diagonal fourth contribution is $(2\alpha+\beta)X/36$.
The off-diagonal term for one ordered pair is
$(\alpha+\beta)(x_i^2+6x_i x_j+x_j^2)/96$, before averaging over rows.
Summing these gives
$$
 u^TC_*u=\frac{(2\alpha+\beta)X}{36}
            +\frac{(\alpha+\beta)(3-X)}{144}.
$$
The reference is symmetric. Its feedback numerator is
$(\alpha-3\beta)^2(X-1/3)/12$. Dividing by $F$, and normalizing the
resulting fourth rate coefficient once more by $F$, gives
$$
 \boxed{\frac{r_{4,*}(v)}F=
 \frac{3+(3+4h)X+(4h-3)^2(X-1/3)}{1728}=:f_h(X).}             \tag{6}
$$
The reference feedback cancels at $h=3/4$. This is no cancellation
of the full quartic, nor does it imply that the full feedback vanishes.

As a check on the original positive clock, keep the distinct-face
cube coefficients from the curvature audit, with opposite coefficient
$o$ and adjacent coefficient $l$:
$$
 o=\beta\frac{(1+x_0)^4(1+8x_0+x_0^2)}{(1-x_0^2)^3},\qquad
 l=\beta\frac{1+8x_0+26x_0^2+36x_0^3+26x_0^4+8x_0^5+x_0^6}
 {(1-x_0^2)^3}.
$$
For this alternative reference only, put $o$ on the opposite cube
faces and $l$ on the transverse ones. The projected fourth coefficient
is $(2\alpha+o)X/36+(\alpha+l)(3-X)/144$ and the feedback is
$[(\alpha-l)/2-o]^2(X-1/3)/[36(\alpha+l)]$. This follows from
the same centered row sums with splitting $12(\alpha+l)$.
The two references agree at $o=l=\beta$. Neither reference alone
represents all the positive-clock terms. For the bounds below use
only (6) with (2), so the time correction is charged exactly once.

## 5. A sign certificate uniform in direction, volume and the stated box

At zero average each phase over the independent signs of the
displacement. For unit $v$ its even moments satisfy
$$
 \mathbb E_{\pm}(v\cdot(\pm\delta))^2\le d^2,\quad
 \mathbb E_{\pm}(v\cdot(\pm\delta))^4
   =\sum_i x_i^2\delta_i^4+6\sum_{i<j}x_i x_j\delta_i^2\delta_j^2
   \le(3-2X)d^4\le7d^4/3.
$$
This identity also holds for tied lifts. There is no cancellation of
the even powers at a tie. Thus
$$
 |u^T(C-C_*)u|\le\frac{7F}{72\cdot700},\qquad
 \|A-A_*\|_2\le\sqrt3\,\epsilon F/2<\epsilon F.
$$
Here $u^T(\cdot)u$ is the mean row sum, and $\sqrt3$ changes row
norm to operator norm for a three by three matrix. Since
$|\alpha-3\beta|/2\le F/8$ and $(X-1/3)/3\le2/9$,
$\|QA_*u\|_2=\|u^TA_*Q\|_2<F/16$.
Writing $m=u^TAQA u$, the two independent errors therefore give
$$
 |m-m_*|\le F^2(2\epsilon/16+\epsilon^2),\qquad
 \left|\frac m\gamma-\frac{m_*}F\right|
 \le F\frac{2\epsilon/16+\epsilon^2+2\epsilon/16^2}{1-2\epsilon}.
$$
This explicitly pays for the small denominator. It leaves an error
proportional to $F$ even as the splitting shrinks. In total
$$
 \boxed{\left|r_4(v)/F-f_h(X)\right|
 \le \frac7{72\cdot700}
   +\frac{2\epsilon/16+\epsilon^2+2\epsilon/16^2}{1-2\epsilon}
 <\frac1{6000}.}                                               \tag{7}
$$
Thus $\left|E_4(v)+F f_h(X)/r-D^2/8\right|<F/(6000r)$ with
the actual $D,r$. In particular the direct and mixed polynomial
coefficients in (5) have errors at most $F/(6000r)$ and
$4F/(6000r)$ when the two values are evaluated using this estimate.

The slope of the numerator of (6) is
$3+4h+(4h-3)^2=16(h-5/8)^2+23/4$. The diagonal numerator is
$4+4h/3$ and the axial numerator is
$12-4h/3-(32/3)h(1-h)$. Hence
$$
 \frac1{432}\le f_h(X)\le\frac1{144},\qquad
 f_h(1)-f_h(1/3)\ge\frac{23}{6\cdot1728}.
$$
Use $D^2/8<F^2/128<F/100000$, $127/128\le r\le129/128$ and
$$
 \frac{128}{129}(1/432-1/6000)-1/100000>1/500,\qquad
 \frac{128}{127}(1/144+1/6000)<1/130 .
$$
The logarithm term is identical in all unit directions. Subtracting
the two endpoints costs two errors. The remaining difference in
$E_4(v_d)-E_4(v_a)$ divided by $F$ is greater than
$(128/129)[23/(6\cdot1728)-2/6000]>1/600$. This proves (1).
By (5) the **exact** coefficient is affine in $X$ on the unit sphere.
The strict contrast therefore orders every intermediate value, with
the extremizers given precisely by signed and permuted axes or body
diagonals. This last inference does not differentiate a uniform error.

The mixed monomial coefficient requires a separate check.
The reference difference $3 f_h(1/3)-f_h(1)$ equals
$16h(1-2h/3)/1728$. For $1/12\le h\le1$ its minimum is at
$1/12$ by concavity and endpoint comparison. In this subrange
$$
 -\frac{3M_d-L}{F}>
 \frac{128}{129}\left(\frac{16(1-1/18)}{12\cdot1728}
                        -\frac4{6000}\right)-\frac{2}{100000}
 >\frac{1}{25000}.
$$
This extra sufficient test was made after the directional calculation.
As $h\downarrow0$ the reference difference vanishes and this budget
does not settle the mixed sign on the whole box. In particular
one cannot infer a mixed sign solely from negativity in every
direction. Equations (4) and (5), their error bounds and (1) still
apply there.

## 6. Physical momentum differences and the thermodynamic limit

The previous row estimates and stabilization pass $r,\gamma,A,C$
and hence (4) to the infinite-volume limit at fixed positive couplings.
To check the link to actual measurements, use the exponential row
estimate of the curvature audit, $|R|_{2^d}\le F/8192$ (here the
subscript denotes a weight). On $\max_i|p_i|\le1/16$ the leading
reference phases change by at most $1/15$ since their displacement
one-norm is one. Its row mass is at most $F$. Its change is complex
symmetric with equal absolute column and row bounds. The complex
error has operator norm at most $\sqrt3 F/8192$ by the exponential
weight. Relative to the normal reference at zero the total perturbation
is less than $F/8$. The fixed reference gap $F$ separates one root
throughout the polydisk by the resolvent circle of radius $F/2$.
The root changes from its actual zero value by less than $F/4$,
and the analytic log difference has modulus bounded by $F$
using $r\ge127/128$ and $F<1$. This bound holds also for the limit.
The limiting branch is physical by exact similarity on the grids,
their density and the continuity of the leading rate in the
thermodynamic momentum measures.

For unit $v$ the analytic even function of $\rho$ on that disk thus
has a tail after order four bounded by $2F(16|\rho|)^6$ for
$|\rho|\le1/32$, by a geometric sum. For actual grid momenta
$p=\rho v\ne0$ with $\rho\le1/64$ form
$$
 T_N(p)=\frac{a[E_{1,N}(2p)-4E_{1,N}(p)+3E_{1,N}(0)]}{12\rho^4}.
$$
The constant and quadratic terms cancel exactly, so
$$
 |T_N(p)-E_{4,N}(v)|\le 12\cdot16^6 F\,\rho^2 .
$$
Indeed $(2\cdot2^6+8)/12<12$. This uses only allowed characters,
with no subtraction of a limiting curvature between volumes.
For $p_N\to0$ and $v_N\to v$, $T_N(p_N)\to E_4(v)$ by the uniform
moment convergence and this bound. In particular one can take
$2\pi(1,0,0)/N$ and $2\pi(1,1,1)/N$, dividing by their own lengths
to the fourth power. The diagonal length factor in that denominator
is nine. Arbitrary interpolants that agree only on the grid need not
have these Taylor coefficients. The physical difference limit above
does not depend on choosing such an interpolant.

## 7. Consequence for the same-normal correlation

Take infinite volume first at each fixed displacement and delay.
Use the [moving saddle audit, sections 4 to 6](https://github.com/TECT-OpenPhysics/TECT-YM/blob/aef5d75eca944c4493330e4929b403611de226ef/notes/gaussian-audit.md).
With $G=w_i(0)e^{-\Delta\tau-|x|^2/(2Dn)}/(2\pi Dn)^{3/2}$,
$z=x/(\sqrt D\,n^{3/4})$ and $z\to v\ne0$,
$$
 \frac{C_i(x,n)}G\longrightarrow
 \exp[-E_4(v)/D^2]>\exp[F|v|^4/(500D^2)]>1.
$$
At the same scaled length $l>0$, the axial limiting ratio divided
by the diagonal one exceeds $\exp[Fl^4/(600D^2)]$. This comparison
uses each site's own Gaussian, including any rounding. It is a
directional statement about a relative amplitude, not growth of
the unnormalized correlation.

The earlier logarithmic-window estimate and all $o(n^{3/4})$
uniform windows are preserved. Conversely, for any sequence of
nonnegative ball radii that is not $o(n^{3/4})$, a subsequence of
the balls contains rounded axial points of a fixed smaller positive
scaled length. The ratio there fails to tend to one. Thus **uniform
pure Gaussian relative convergence on balls holds exactly for radii
$o(n^{3/4})$**, at the fixed model in question.

One can also test sequences strictly between the critical and linear
scales. For $|x|/n\to0$ the exact saddle formula and even expansion of
its rate give
$$
 \log(C_i/G)=-\frac{E_4(x)}{D^4 n^3}
  +O\left(\frac{|x|^6}{n^5}+\frac{|x|^2}{n^2}+\frac1n\right).
$$
The first error comes from the rate, the second from the amplitude
and the last from the saddle integral. If $|x|/n^{3/4}\to\infty$
and $|x|/n\to0$, each is little-oh of the positive leading term
by (1). The ratio therefore tends to infinity. This step uses the
small-speed formula, not a bounded-$z$ approximation outside its range.

## 8. Verification boundary

The rational checks reconstruct the reference from signed center
displacements, compare the doublet formula with a characteristic
determinant, reinsert the two cube clocks, and test nonsymmetric
matrices with unequal left and right factors. They include vanishing
reference mixing, shortest-lift ties and a physical difference
polynomial. Six Lean lemmas check algebraic steps only. The
spatial coefficient estimates, physical spectral identification,
analytic convergence and saddle analysis remain shared mathematical
inputs or arguments requiring review. We do not claim a closed
elementary formula in the couplings, a nonzero feedback in every
direction, or bounds independent of a changing regulator. Neither
a microscopic TECT derivation, a real-time propagation law nor
a continuum Yang-Mills mass gap follows.
