# A finite spatial torus test of a mixed Wilson energy response

This comparison uses the original cubic lattice. The two measured separations
can be fixed at 14 and 15 steps. The side length in one sufficient construction
grows only logarithmically in inverse coupling. It requires exact stationary
correlations. The first grid radius by itself introduces a bias of the opposite
sign to the coupling shift.

## Setting and claim

Take four-dimensional Euclidean SU(2) Wilson theory, all spins, normalized
product Haar rows, periodic spatial cube of even side $N$, spacing $\ell>0$,
stationary two-sided time reflected at zero, step $a>0$ and $\hbar=1$.
Use the gauge invariant physical row without gauge fixing. All links are
dynamical. The angles $p$ represent physical momentum $p/\ell$. Set
$$
 0<t\le 2^{-62},\quad s=t\sqrt u,\quad I=[0.71,0.75],\quad u\in I,
 \quad x=t^2,\quad r=\sqrt u .
$$
For any function of angle let
$\delta_v f=f(0,v,v)-f(0,v,0)-f(0,0,v)+f(0)$.
The target is the equality
$$
 4\partial_2^2\partial_3^2 E_\infty(0)=\delta_\pi E_\infty
$$
on the lowest visible plaquette branch. Here $E$ is the physical energy.
The origin derivative is in dimensionless angles. Its estimator uses
$16\delta_v E/v^4$, since $[p_2^2p_3^2]E=\partial_2^2\partial_3^2E(0)/4$.
An estimator with factor four would miss the target by a factor of four.

At each momentum let $C_n$ be the three-normal centered plaquette correlation
matrix at time $na$. Use the largest generalized eigenvalue of
$(C_{n+1}, C_n)$ and put $f_n$ equal to its logarithm. Define
$$
 h=2\pi/N,\quad w_j=2(-1)^{j-1}\binom{2m}{m-j}/\binom{2m}m,\qquad
 H=\sum_{j=1}^m w_j\,\frac{16\,\delta_{jh} f_n}{(jh)^4}-\delta_\pi f_n.
$$
No fitted coupling or derivative is needed to define $H$. Choose
$k=\lceil\log_2(1/t)\rceil$, $m=3k+16$, $N=64m$, $n=14$.
Then $H=0$ has a solution in $I$ and **every** solution there satisfies
$$
 |r-r_c+\kappa t^2|\le(2^{90}+1)t^4,\qquad
 r_c=\sqrt{(\sqrt{73}-2)/9},\qquad
 \kappa=\frac{28324-1259\sqrt{73}}{7776\sqrt{73}\,r_c}.
$$
In particular the shift is downwards. The recovered value differs from the
thermodynamic contact ratio by at most $t^4$. This is an operational
approximation to the derivative identity. A fixed finite mesh has no
intrinsic momentum derivative. Existence and enclosure do not require a
unique crossing of the finite pencil.

## Sources and scope

The [variational method](https://arxiv.org/pdf/0902.1265#page=2) of Blossier
et al., Eqs. (1.2) and (2.1), suggests using the maximum and the spectral
sum. Their displayed nondegeneracy is not imposed. We prove the estimate
directly below. Searches for lattice variational energies, anisotropic
strong-coupling dispersion and zero-momentum derivatives found no matching
finite contact theorem for use here. No priority claim follows.

The following six earlier calculations were replayed, including their
exact run comparisons. We checked the following inputs against the
stated boundary law, sector, volume and angle conventions.

* [Momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0adfec42f0e1227c344bf16de6d31d93a494b8d3/notes/momentum-audit.md), Sections 2–5, for the
  physical intertwiner, three-dimensional band, free complementary cost,
  linear tangent bound, band Gram matrix and spatial covariance sum.
* [Joint audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0adfec42f0e1227c344bf16de6d31d93a494b8d3/notes/joint-audit.md), Section 2, for lifting a marked
  connected set through degree $N-3$ at grid characters. Its zero-mode
  scalar estimate alone would not control the mixed difference.
* [Ray audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0adfec42f0e1227c344bf16de6d31d93a494b8d3/notes/ray-audit.md), Section 3, for the absolute log
  series, and [six-link audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0adfec42f0e1227c344bf16de6d31d93a494b8d3/notes/switch-audit.md), Sections 1 and 3,
  for the two different clock multiplicities and the supporting counts.
* [Contact audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0adfec42f0e1227c344bf16de6d31d93a494b8d3/notes/curve-audit.md), Sections 1–3, for the complex
  angular bounds and scalar remainder. We check the ratio shift separately.
  The [angle comparison](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0adfec42f0e1227c344bf16de6d31d93a494b8d3/notes/normalization.md) specifies the target.
  Its optimizer theorem and the earlier corrected edge step are unnecessary.

## Verification

### Finite correlation matrix

For fundamental half traces $P_i(y)$ and $V=N^3$, the columns are
$$
 \Psi_i=V^{-1/2}\sum_y e^{ip\cdot(y+d_i)}
 (P_i(y)-\langle\Omega,P_i(y)\Omega\rangle)\Omega,\qquad
 d_i=\tfrac12\sum_{j\ne i} e_j,\qquad C_n=\Psi^* L^n\Psi .
$$
Here $\Omega$ is the finite Haar-unit Perron vector and
$L=K/\lambda_0(K)$ with the symmetric spatial half weights on both sides
of the normalized temporal convolution. The stationary kernel is conjugate
to $L$ by multiplication by $\Omega$. The conjugate source supplies the
opposite momentum. Each displacement occurs $V$ times. Reciprocal shifts
only conjugate both matrices by the same signs. A finite strip with these
two vacuum boundaries gives the stated matrix exactly. A periodic time
trace or centering by a limiting mean would require a separate estimate.

Write $b=(I_2(t)/I_1(t))^4$. In the sheet-even sector the free multipliers
off the three squares, after removal of the constant and division by $b$,
are at most $(t/4)^2$ by degree at least six. In the support norm the
divided tangent differs from the free operator by at most
$216(64/5)(4/3)^4s=(131072/15)s$. Supportwise diagonalization bounds the
resolvent by reciprocal distance. Thus the lower spectrum divided by
the largest centered rate $\rho$ is bounded by
$$
 d=(2^{14}t),\qquad
 ((t/4)^2+(131072/15)s)/(127/128)\le d.
$$
The norm is used for spectral inclusion at fixed volume, never for physical
projection weights. In particular the fixed point tangent intertwiner
projects out the derivative parallel to $\Omega$ after undoing the half
weight. Its scalar denominator is exactly $\lambda_0$. The three physical
rates are in $b[127/128,129/128]$ and the sources are sheet-even.

For the whole upper band projection $P$, the three singular values of
$P\Psi$ squared exceed $6/25$ since
$\|\Psi^*P\Psi-I/4\|\le2^{55}s^2$. The static covariance bound per entry
is $8/(\sqrt{12}(1-(12s+2t)/\sqrt{12}))$. Hence $\|\Psi\|^2<16$.
These imply strict positivity of $C_n$. Choose a unit top vector $v$
and solve $P\Psi z=v$ with $\|z\|^2\le25/6$. Positivity now gives
$$
 \frac{\rho}{1+128d^n}\le
 \frac{z^*C_{n+1}z}{z^*C_nz}\le\max_{y\ne0}
 \frac{y^*C_{n+1}y}{y^*C_ny}\le\rho .
$$
Indeed the complementary contribution to the denominator is at most
$16(25/6)(d\rho)^n$ and the numerator contains $\rho^{n+1}$.
Thus $|f_n+aE_N|\le128d^n$ with no reciprocal splitting inside the band.
A single column can miss a top line. At $s=0$ the exact check is
$C_n=b^n I/4$ by orthogonal full square traces. All three rates then
coincide and the mixed contrast vanishes.

### Grid versus infinite volume

Let $B=\alpha+\beta$ as in the contact audit. Equivalently, put
$\nu=(I_2/I_1)^2$, $j_0=I_3/I_1$, $D_0(z)=z/(1-z)$, and
$B=s^2(D_0(\nu)+3D_0(\nu j_0)-4D_0(\nu^2))/16+s^4/256$.
There $B/(s^2t^2/256)>1.6$, whence $B>t^4/512$.
This common positive factor is used only in estimating errors.

The finite and limiting three by three log graphs divided out by the
same free rate $b$ agree through spatial degree $N-3$ at every grid
momentum. Indeed a contributing marked link-connected cluster at degree
$j$ fits in spans at most $j+1$, so its lift is unambiguous through
$N-3$. The phase of any other lift differs by $e^{ip\cdot Nz}=1$ for
integer $z$. Products in the log preserve this equality on the grid.
Summing both tails with the row bound $28/223$ gives Euclidean norm
difference at most $e_N=(2^{17}t)^{N-2}$, since
$4(28/223)/(1-2^{17}t)<1$.

For even $N\ge18$ this small norm gives an energy estimate at all our
points, despite the nonsymmetric graph. For clarity use the units
$U=s^2t^2/256$ after removing the *same* limiting scalar affine in the
sine squares from both symbols. The retained graph is
$4(lcc^\top+w\,\mathrm{diag}(\sin^2(p_i/2)))$, $c_i=\cos(p_i/2)$,
$$
 J=1+(-7/48-u/12)x,\quad O=u+(12u/16-7u^2/24)x,\quad
 A=u+(10u/16-7u^2/24)x,\quad l=J+A,\quad w=2J-O+A .
$$
The two counts are $4+4+4$ and $3+2+3+2$. The temporal correction
$-1/12+1/16+3/24-4/16=-7/48$ keeps the subtracted vacuum term.
The limiting errors are at most $2^{81}t^4$ near zero on the complex
disk $|Y|,|Z|\le1/30$ in the transverse sine squares, and $2^{74}t^4$
at corners. The additional real-grid perturbation is at most $e_N/U$,
less than $0.001$ by $t\le2^{-62}$ and $N\ge18$.

On this disk the retained graph divided by $4l$ is within $0.2$ of
the all-ones matrix. The circle of radius $1.5$ around 3 keeps the
top projection norm below 2 along the full real-grid interpolation.
At the single and double boundary use respectively the constant line
of the two remaining normals and the two equal missing-cosine lines.
The retained matrix is normal with top cluster gap above $0.8$ in
$U$ units. At the double boundary reflections kill all off-diagonals
and exchange keeps the two diagonals equal on the grid too. A circle of
radius $0.3$ about each selected top thus bounds the projection norm by
2. Integrating the trace of the perturbation against the projection,
divided by its rank, yields $a|E_N-E_\infty|\le 4e_N$. This argument
controls the selected cluster, never a split eigenvector at a collision.

### Angle bias and removal

Write $f=-aE_\infty$. The function
$G(v^2)=16\delta_v f/(Bv^4)$ extends analytically to $|v|\le1/4$.
Indeed $|\sin(v/2)|^2\le (1/8)^2(8/7)^2<1/30$ there. After the affine
subtraction the limiting top divided by $B$ has modulus below 32
by the same contour. Every scalar removed cancels in the mixed
difference. Evenness and the two missing-axis cancellations remove the
four powers. On $|v|=1/4$ this gives $|G|\le 2^{20}$.

To see the sign of the mesh error, at $t=0$ use only the continued
coefficients. Put $q=2/(1+u)$. With $i=1,2$ equal nonzero sine squares
$z$ the selected root after scaling by $4B$ satisfies
$\lambda^2-(3+(q-i)z)\lambda+(3-i)qz=0$.
The series at 3 has coefficients $p_i=i(q/3-1)$,
$b_i=p_i(q-i-p_i)/3$, $c_i=b_i(q-i-2p_i)/3$.
Since $c_2-2c_1=(q/3)(b_2-2b_1)$, substitution of
$z=\sin^2(v/2)=v^2/4-v^4/48+O(v^6)$ gives
$$
 G(h^2)-G(0)=S_0(q-2)h^2/12+O(t^2h^2+h^4),
 \quad S_0=8q(3-q)/27 .
$$
The coefficient error follows by analytic continuation and the
uniform disk bound. Here and below $G$ takes squared angles.

Interpolation at zero from nodes $j^2 h^2$ gives exactly the weights
above by multiplying the Lagrange factors. For $m=2$ these are
$4/3,-1/3$. They sum to one, annihilate powers 1 through $m-1$
and have total absolute value at most $2m$. For $mh\le1/8$, Cauchy's
geometric tail and the finite energy estimates imply
$$
 |H/B-D|\le 2m\,2^{20}(4/3)4^{-m}
 +4(32m h^{-4}+1)512t^{-4}(128d^n+4e_N),\qquad
 D=G(0)-\delta_\pi f/B .
$$
This bound permits correlated errors between all entries. For the stated
choice $e_N\le d^{14}$ and the second term is bounded by
$2^{13}mN^4\,2^{196} t^{10}$. Each term is below $t^4/2$.
For the first compare to $2^{-4k}/2$ using $t\ge2^{-k}$.
For the second divide by $t^4$ and check $k=62$ at $t=2^{-62}$.
For $k>62$ use $t\le2^{1-k}$, check the first step separately and
then the factor $(1+3/m)^5/64<1$ per step.

### Crossing check

With $M=B/U$, the two retained heights are
$8w(3l-w)/(27lM)$ and $4(w-l)/M$. In the first use the quadratic
root with scale $l$ and $q=w/l$. In the second the boundary values
before differencing are $4w,8l,8l,12l$ in $U$ units. Thus the
retained difference times $27lM/4$ is $27l^2-21lw-2w^2$.
Expansion gives
$$
 27u^2+12u-23+x(322+634u+1530u^2-756u^3)/48+O(x^2).
$$
At its positive leading root $u_c=r_c^2$, division of the linear
coefficient by $(54u_c+12)2r_c$ gives the stated $\kappa$.
The contact audit bounds the thermodynamic root error by $2^{90}t^4$.
In detail, its separate-height remainder is at most $2^{91}x^2$,
the linear term derivative costs at most 409600, and the leading
second derivative costs at most 100. At the first-order trial
displacement of magnitude below $x$ the residual is at most
$(2^{91}+409600+50)x^2$. Use $2<D_u<3$ and the sum of positive
square roots above 1.6, including the squared trial correction.
The endpoint signs have margins above $0.01$. The finite pencil is
continuous in $u$ by the simple positive vacuum, positive denominator
and variational maximum. Thus the intermediate value theorem applies
and every zero is within $t^4/2$ in $u$ and within $t^4$ in $r$.
At the exact infinite crossing the finite residual satisfies
$|H|\le Bt^4$, without requiring it to vanish.

For a single radius the same estimate with the angle error replaced
by its explicit leading term gives, when $Nt\to L\in(0,\infty)$,
$$
 r_{\rm one}=r_c-\kappa t^2+\gamma/N^2+o(t^2),\qquad
 \gamma=\frac{4\pi^2 S_0(2-q)}{12\,2r_c (D^0)'(u_c)}
 \ \in (0.40319513,0.40319514).
$$
Evaluate $q,S_0$ at $u_c$, with $D^0=S_0-4(q-1)$.
Indeed the other error is $O(N^4t^{10})=o(t^2)$ and the derivative
of the leading difference is nonzero. Endpoint signs persist. Every
zero tends to $u_c$ by uniform convergence, giving the expansion by
the mean value theorem. At $L=1$ the apparent shift is positive and
at $L=2$ negative. Two radii already remove this particular bias.

## Adopted results

The generalized quotient uses the entire visible band. Its proof only
needs an outer gap and physical Gram bound. The finite interpolation
and temporal-coupling-dependent suppression of lower rates give an explicit
error for a fixed pair of physical delays. Here $t$ is a temporal
coupling, not a temperature. At $t=2^{-62}$ the construction uses 202
radii and side 12928. These are sufficient values, not minimal ones.

## Limits and pending checks

The [exact program](../checks/finite_response.py) checks the stencil,
a synthetic mixed spectral pencil, a free multiplier enclosure,
constants and both displacements. The [Lean checks](../checks/PlaquetteFiniteResponse.lean)
address nine scalar steps. No interacting field ensemble was sampled.
Independence is limited to the extraction proof and coefficient checks.
The analytic Wilson bounds are inherited internal inputs. An absolute
statistical noise floor can dominate the tiny correlators and their
mixed differences. No claim of practical sample complexity, external
review, finite-grid optimizer uniqueness, phase transition, transfer
to another geometry, microscopic origin, continuum gap or priority is made.
