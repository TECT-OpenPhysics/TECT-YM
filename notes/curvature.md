# Positive curvature and kinetic mass of a Wilson plaquette band

## 1. What is differentiated

At fixed lattice spacing the lowest energy of the three plaquette
modes has a **strict local minimum** at zero momentum. Its Hessian
in lattice momentum is $\kappa I_3$. With $a$ the original time step,
$$
 {F\over7a}<\kappa<{F\over4a},\qquad
 F=C_2(t)s^2+3s^4/64.
$$
In particular the mode has positive finite kinetic mass. This result
uses $0<t\le13/10$ and **positive** $s\le2^{-62}$. No uniform mass
bound as $s$ goes to zero is intended. The proof also gives a derivative
limit from the actual finite grids. Those grids have no intrinsic
infinitesimal derivative.

Use the same four-dimensional Euclidean SU(2) Wilson model, on the
periodic spatial cube of side $N\ge3$, $V=N^3$, two-sided stationary
time and time reflection $n\mapsto-n$. The row is the gauge-invariant
product-Haar space even under all three center sheets. There is no
spin cutoff or gauge fixing. For $N\ge5$ the real band agrees with
the one without the sheet restriction. Use the even sector throughout
the auxiliary analytic continuation. The model has dynamical links.
For spatial plaquette half traces $P_i(x)$ normal to $i$, put
$$
 U=\sum_{x,i}P_i(x),\quad M=e^{sU/2},\quad
 A(X,Y)=z(t)^{-3V}\exp(t\sum_e X_e\cdot Y_e),\quad
 z(t)=\int_{S^3}e^{tq_0}\,dq,\quad K=MAM,\quad L=K/\lambda_0(K).
$$
Use the positive Haar-unit Perron vector $h$ of $K$. At grid momentum
$p\in(2\pi/N)\mathbb Z^3$ modulo reciprocal periods, use the three
columns
$$
 {h\over\sqrt V}\sum_x e^{ip\cdot(x+d_i)}
 (P_i(x)-\langle h,P_i(x)h\rangle),\qquad
 d_i={1\over2}\sum_{j\ne i}\hat e_j .
$$
Use the conjugate phase on the left. Energies use $-\log\rho/a$
for eigenvalues of $L$, with no change of physical delay $na$.

### Inputs and the gap in a value estimate

We use the analytic inputs of the momentum audit,
Sections 2 through 7, including its stationary path prerequisites.
We recall the required bounds.

* With $k=I_2(t)/I_1(t)$, $b=k^4$ and $a_2=I_3(t)/I_1(t)$,
  the centered upper transfer band per character has rank three.
  The rates divided by $b$ are in $[127/128,129/128]$, with the
  rest at most $73/128$. The physical three-source Gram matrix
  differs from $I/4$ in norm by at most $2^{55}s^2$. The full
  stationary centered contraction remains $15/16$.
* At fixed couplings the ordered rates and weights of separated
  clusters have unique limits along every grid sequence tending
  to a given momentum. The limit here is the cyclic space of the
  three Fourier fluctuations. The leading rate is simple near zero
  and the remaining pair is degenerate on the body diagonal there.
* The free-coordinate upper graph matrix $\mathcal B_N(p)$ represents $L/b$
  on the band by similarity at allowed momenta. It need not be
  Hermitian. At the origin its constant line has both right and
  left unit vector $u=(1,1,1)^T/\sqrt3$ by permutation symmetry.
  The other summand has dimension two. The normalized gap at zero
  is at least $3F/4$.

A uniform bound on matrix values would not justify differentiation.
For example $N^{-2}(1-\cos Np_1)$ vanishes on every allowed momentum
and has second derivative one at zero. Even an analytic nonconstant
energy could start with $(1-\cos p_1)^2$. We control the Fourier
coefficients of the actual graph before taking derivatives.

## 2. Spatial range of a Taylor coefficient

Work in real space on all characters together. An exact support
$X$ consists of links on which the tensor has zero mean separately,
with constant factors elsewhere. Denote by $P$ the orthogonal
projection onto all full fundamental square traces. They are
orthonormal. Use the linkwise norm
$$
 S_r(C)=\max_e\sum_{X\ni e} r^{|X|}\|c_X\|_2 .
$$
Both $P$ and its complement have norm at most one, since on each
support they are orthogonal projections. Let $\mathcal A$ be the
free map acting within each support. In the exponential creator
chart the normalized spatial multiplication flow is $\Phi_s$,
with field $Y_U$. Write
$$
 C_*=\Phi_s(\mathcal A C_*),\qquad
 T=\Phi_s'(\mathcal A C_*)\mathcal A/b .
$$
The audit gives, for $R=2^{-17}$, $|s|\le R$, the bounds
$\|\mathcal A\|_{1\to1}\le1/2$,
$\|(I-P)\mathcal A/b\|_{1\to1}\le9/16$ and
$\|T-\mathcal A/b\|_{1\to1}\le1/15$.
They hold also for complex $|t|\le1/4$ by even continuation in the
sheet-even space. All radii in Cauchy estimates can be approached
from inside. With $T=\operatorname{diag}(I,C)+D$ the upper graph
and its restriction are
$$
 X=(I-C)^{-1}(D_{21}+D_{22}X-XD_{11}-XD_{12}X),\qquad
 \mathcal B=I+D_{11}+D_{12}X .
$$
On $\|X\|\le1/2$ in the linkwise norm the map has size at most
$(16/7)(1/15)(3/2)^2<1/2$ and Lipschitz bound
$(16/7)(1/15)3<1$. Thus $\|\mathcal B-I\|\le1/10$ in that norm.
It is the same graph as the earlier character graph. Iteration
from zero commutes with translations and gives identical iterates
upon restriction. We do not use a volume-uniform equivalence of norms.

### A marked input cannot jump

Give faces adjacency when they share a link. A cluster below counts
face insertions, allowing repetitions. Its link union may contain
links absent from the final support.

1. At one field vertex the conjugated multiplication at face $f$
   involves only creators whose supports meet $f$. All other
   creators commute past the multiplication and cancel against
   their inverses. The output support is a subset of the union
   of $f$ and these inputs. Each field vertex costs one power of
   $s$ in the flow, by integrating its differential equation.
   This includes derivatives of the field with one input marked.
   The scalar normalization flow does not enter $Y_U$.
2. A degree $j>0$ coefficient of $C_*$ on a nonempty support is a
   sum of contributions covered by connected clusters of at most
   $j$ faces. At degree zero $C_*=0$. In the fixed point recursion
   the only same-degree unknown on the right is $\mathcal A C_{*,j}$.
   Move it to the left. The inverse of $I-\mathcal A$ acts within
   each support. All other terms follow by adjoining the field face
   to lower-degree clusters touching it. This proves the assertion
   by induction. Equivalently, integrate the formal flow on the unit
   interval with right side $sY_U$.
3. Differentiate the flow in its initial datum with $C_*$ held fixed
   at its actual coupling. The variational equation is linear in the
   marked input. Along its unique marked path the output at each
   vertex is covered by the incoming support and the newly attached
   cluster. An input already covered by a connected cluster therefore
   has an output covered by that cluster enlarged by at most $j$ faces
   at degree $j$. The right factor $\mathcal A/b$ preserves supports.
   This concerns the tangent map, not a derivative of $C_*$ in $s$.
4. The same property propagates through the graph equation.
   Compositions add costs, and $P,I-P,(I-C)^{-1}$ preserve supports.
   Every $D$ begins in positive degree and $X(0)=0$. Thus only lower
   graph coefficients enter the degree $j$ recursion. Feeding in one
   full square leaves a covering cluster of at most $j+1$ faces.
   This argument keeps the marked support even in the quadratic
   graph term. A product of arbitrary uncentered vacuum amplitudes
   would not give this locality statement.

Each face has coordinate width at most one. Lifting a spanning tree
of the cluster starting at the input face shows that any two vertices
can be compared modulo $N$ with coordinate displacement at most
$j+1$. More explicitly, along a chain of touching faces the projected
coordinate intervals overlap consecutively. A single supporting link suffices to bound the
output center. Indeed, the input center is within $1/2$ in sup distance of the first
shared link midpoint, consecutive link midpoints on a face are
within one, and the last link midpoint is within $1/2$ of the output
center. If the final link already belongs to the seed, the bound
still holds. This proves the range $j+1$ without a consistent lift
around a wrapping loop.

### Absolute row bound, including seam ties

For a fixed output face and a fixed degree $j\ge1$, choose input
full-trace coefficients of modulus at most one with phases aligning
that output row. These independent input phases are admissible since
all momenta are retained. The input $S_1$ norm is at most four, the number
of faces through a link. Any one output coefficient is bounded by
its $S_1$ norm. Cauchy on the entire graph thus gives
$$
 \max_f\sum_g |[s^j]\mathcal B_{fg}|\le {4\over10}R^{-j}.
$$
The estimate is on a sum of absolute real-space coefficients.
Applying Cauchy separately to grid values would lose this property.

For output $(0,i)$ and input $(x,l)$ use the shortest coordinate
representatives of $\delta=x+d_l-d_i$ modulo $N$, splitting a tie
equally among all shortest lifts. Sum coefficients against
$e^{ip\cdot\delta}$ to define the interpolating matrix on continuous
momentum. The weights sum to one and match the original phases
exactly on the grid. The lift respects signed coordinate permutations,
inversion, conjugation, and the diagonal signs under $2\pi$ shifts.
In particular the matrix is real for real $p$, even separately in
each momentum coordinate, and has zero first derivative at zero.
This is an interpolation in the graph coordinates, with no assertion
of a finite-row physical eigenstate at off-grid momenta.

For a matrix Fourier sum $B=\sum_\delta B_\delta e^{ip\cdot\delta}$
write
$$
 |B|_w=\max_i\sum_{l,\delta}|(B_\delta)_{il}|w(\|\delta\|_\infty).
$$
Use $w_2(d)=\max(1,d^2)$ and $w_e(d)=2^d$. The estimate just
proved gains only the factors $(j+1)^2$ and $2^{j+1}$ respectively.
The first controls each first and second partial derivative on the
real torus in row norm. The second gives an absolutely bounded
complex extension for $\|\operatorname{Im}p\|_1\le\log 2$, uniform
even for small positive $t$ in these divided graph coordinates.

## 3. Two hopping terms and a differentiated remainder

Put $x=k^2$ and
$$
 C_2=3\left({x\over4(1-x)}+{3xa_2\over4(1-xa_2)}
                -{x^2\over1-x^2}\right)\ge t^2/50,\qquad
 \alpha=C_2s^2/12,\quad \beta=s^4/256 .
$$
Use the audited link-flip rule through degree five. It applies to
the real-space matrix before interpolation since all characters
are present. The shared-link calculation with the intermediate
vacuum gives $\alpha$ per link neighbor. The degree-four term at
the analytic endpoint $t=0$ gives $\beta$ per pair on a common cube.
The diagonal terms at degrees two and endpoint four are scalar by
translation and rotation. The shortest lift leaves these two
stencils unchanged for every $N\ge3$. With $c_i=\cos(p_i/2)$,
$$
 \mathcal B_N(p)=g_N I+\alpha J(p)+\beta H(p)+D_N(p),
$$
$$
 J_{ii}=2\sum_{j\ne i}\cos p_j,\quad H_{ii}=2\cos p_i,\quad
 J_{ij}=H_{ij}=4c_i c_j\quad(i\ne j).
$$
Here $g_N$ includes identity. The remainder includes all changes
of the fourth coefficient with $t$, even the change in its scalar
part. The endpoint is used only for the divided expansion.

The fourth coefficient is even analytic in $t$ on $|t|\le1/4$.
At $t\le1/8$ subtract its value at zero and sum the Cauchy series
with factor $16t^2/(1-16t^2)\le128t^2$. Above $1/8$ the two
absolute bounds cost at most $128t^2$ times the original bound.
The same row argument applies to the difference in either weight.
For $q=s/R\le2^{-45}$ we obtain
$$
 |D_N|_w\le {4\over10}\left(
 128w(5)t^2 q^4+{w(7)q^6\over1-2q}\right).
$$
Indeed $w(j+2)/w(j+1)\le2$ for $j\ge6$. Compare the terms separately
to $t^2s^2/50$ and $3s^4/64$. For $w_2$ the two ratios are at most
$$
 {4\cdot128\cdot25\cdot50\over10}{s^2\over R^4},\qquad
 {4\cdot49\cdot64\over30}{s^2\over R^6(1-2q)} .
$$
At the largest $s$ these are below $2^{-13}$. Replacing $25,49$
by $32,128$ gives ratios below $2^{-11}$. In particular
$$
 \boxed{|D_N|_{w_2}\le 2^{-13}F,\qquad |D_N|_{w_e}\le2^{-11}F.}
$$
Each second matrix partial therefore costs at most $2^{-13}F$ in
row norm and $2^{-12}F$ in Euclidean operator norm. A directional
second derivative in direction $v$ costs at most $\|v\|_1^2$ times
these bounds. These estimates use the original time and full
representation space. No momentum derivative of a bare uniform
value inequality has been taken.

## 4. The six-distinct-face term at positive temporal coupling

The coefficient $1/256$ is exact at the divided endpoint. To
separate the genuine cube contribution also at positive $t$,
temporarily give each spatial face its own variable at fixed volume.
This calculation extracts only the terms with six distinct faces
including the two exterior ones. It does not identify all quartic
words with a cube.

Let $f,g$ be different faces of one cube. The remaining four
insertions have distinct labels, the set $S$. Use the one-sided
kernel $e^{\sum s_i P_i}A$ of the audit. For any subset of distinct
insertions the one-step coefficient has one half trace per face,
with no factorial, by the product exponential. For a nonempty proper
subset $T\subset S$ define
$$
 l(T)=|\partial(\{f\}\cup T)|,\qquad
 v(T)={k^{l(T)-4}\over 1-k^{l(T)-4}} .
$$
The boundary counts links used just once on the cube. For two
or four selected faces its size is six or eight according as the
pair or complementary pair is adjacent or opposite. Three faces
give six if they meet at a corner and eight otherwise. Thus each
proper intermediate cut has at least six open fundamental links.

Consider the coefficient of $\prod_{i\in S}s_i$ from $f$ to $g$.
The upper graph for the one-sided transfer has free projection
equal to identity. At any proper cut the odd-link set has size
$l(T)$, by independent link flips. Neither a vacuum nor a square
projection can occur. This also justifies using this coefficient in
the audited chart. Indeed an intermediate square in a product of
compressed series would have to equal that odd-link set. A vacuum
scalar made of a nonempty subset of the four faces is impossible
by the same parity test. In the chart change with two vacuum
entries, a cut between them would require an empty boundary.
These observations exclude graph normalization products and
commutators with a proper split of the four variables. Terms with
all four variables in a coordinate change cancel against its inverse
because the constant upper matrix is scalar. Division by the
vacuum eigenvalue adds no such mixed term. These arguments take
place before projecting on a momentum.

For detail, in the raw invariant graph equation compare the
coefficient in the column starting at $f$. After moving the
zeroth order to the left, an intermediate complement is solved
by $(b-A)^{-1}$ on that complement. A subtracted product of a
lower graph coefficient and a nonconstant compressed coefficient
has the prohibited square cut just described. Repeating the
recursion therefore orders the four distinct insertions into
nonempty simultaneous blocks. The first input gives $b$,
cancelled by dividing the final answer by $b$. Between blocks
the next free factor and the inverse give $A/(b-A)$.
On a link used twice already, only the constant channel can pass
to the final inner product, since no later face uses that link
and the free multipliers preserve each spin. Each link used once
is fundamental, all others are trivial. Thus the surviving factor
is exactly $v(T)$. The inserted constant projections on completed
links may be removed when computing the remaining Haar contraction
because the remaining factors are independent of those links.
The oriented index sum is $2^8/2^{12}$ for the full traces,
times $2^{-4}$ from the four half traces. This gives $1/256$.

For an ordered partition $(S_1,\ldots,S_m)$ of $S$, write
$T_j=S_1\cup\cdots\cup S_j$. The coefficient per pair is
$$
 {1\over256}\sum_{(S_1,\ldots,S_m)}\prod_{j<m}v(T_j).
$$
There is one partition with a single block and no cut. The two sums
are the following polynomials, using local variables
$u=x/(1-x)$ and $v=x^2/(1-x^2)$.
$$
 \begin{aligned}
 P_{\rm opp}&=1+12u+2v+28u^2+8uv+16u^3+8u^2v,\\
 P_{\rm adj}&=1+8u+6v+15u^2+14uv+7v^2
                   +8u^3+6u^2v+8uv^2+2v^3 .
 \end{aligned}
$$
A short recurrence for the counts starts with $d(\varnothing)=1$.
For nonempty proper $T$ put $d(T)=v(T)\sum_{B\subsetneq T}d(B)$.
The polynomial is $\sum_{B\subsetneq S}d(B)$. Thus both the
partition formula and a subset calculation are available for
checking the integers. Periods from three onward have the same
cube incidences. In particular the two polynomials differ already at order $x$.
For positive $x$ in this box one also has $P_{\rm opp}>P_{\rm adj}$.
The linear difference is $4(u-v)>0$, the quadratic one is
$(u-v)(13u+7v)$ and the cubic one is $(u-v)(8u^2+10uv+2v^2)$.

Let $H_t$ have diagonal $2P_{\rm opp}\cos p_i$ and off-diagonal
$4P_{\rm adj}c_i c_j$. The matrix now has the equivalent expansion
$$
 \mathcal B_N=g_N I+\alpha J+\beta H_t+\widetilde D_N,\qquad
 \widetilde D_N=D_N-\beta(H_t-H).
$$
As $u,v\le t^2/(16(1-(13/40)^2))<1$, each polynomial differs from
one by at most $6t^2$ using the 74 nonconstant terms counted with
multiplicities. Each of the ten neighbors per row has distance at
most one. The additional $w_2$ cost is at most $60t^2\beta$.
It is at most $120t^2\beta$ for $w_e$. In particular these changes
divided by $F$ cost at most $120\cdot50s^2/256<2^{-50}$.
Hence $|\widetilde D_N|_{w_2}\le2^{-12}F$. The distinction between
the two expansions avoids interpreting a comparison term as the
entire coefficient at positive temporal coupling.

## 5. The scalar Hessian and a local analytic branch

Use the endpoint expansion first. Its reference at zero is
$g_N I+\alpha J(0)+\beta H(0)$, a normal matrix with simple
symmetric eigenvalue $r_*$ above its doublet by $F$.
For complex $\max_i|p_i|<1/16$ the sum of imaginary parts in modulus
is below $\log 2$. Each leading displacement has length at most one
in the one-norm. Its phase differs from one by at most
$e^{1/16}-1\le1/15$. The leading row and column changes are
therefore at most $F/15$. The complex error costs at most
$\sqrt3\,2^{-11}F$ in Euclidean norm. The total perturbation is
below $F/8$. By the normal reference resolvent on the circle of
radius $F/2$ around $r_*$ and continuation, precisely one root
$r_N(p)$ lies inside. It is analytic, with $|r_N(p)-r_*|<F/8$.
The other two roots are kept as a cluster. This argument uses no
Hermitian assumption on the graph.

At zero the audited interval gives $127/128\le r_N(0)\le129/128$.
Here $F<1$ since $C_2\le3x/(1-x)$, $x\le(13/40)^2$, and the
spatial coupling is small. Thus $|r_N(p)-r_N(0)|<F/4$ and
$$
 \mathcal E_N(p)=-a^{-1}\log(b r_N(p))
$$
has a single analytic choice real on the real neighborhood.
Its increment from zero has modulus at most $F/a$ by the logarithm
series. On the grid it is exactly the lowest energy in the band,
by the spectral gap and physical similarity. Each coordinate
reflection fixes the normal labels (the half trace is invariant
under orientation reversal), and permutations interchange them.
The use of face centers and symmetric ties is essential here.
The first derivatives of the whole graph symbol vanish at zero.
Mixed second derivatives vanish there as well.

Let $\Pi_S=uu^*$ denote the constant-line projection at the origin.
Since $\mathcal B_N(0)$ commutes with all permutations, it is scalar
on each of the two summands. Its left and right symmetric vectors
coincide. Differentiating the simple root, or taking the trace of
the twice-differentiated eigenvalue equation against $\Pi_S$, gives
$$
 r_N''(0)_{ii}=\operatorname{Tr}(\Pi_S\partial_{ii}\mathcal B_N(0)).
$$
The terms involving the reduced inverse vanish **before** division
by the small inner gap, because $\partial_i\mathcal B_N(0)=0$.
For a fixed axis, the negative second derivatives of the link
diagonals sum to four, and those of the off-diagonals sum to four.
For the cube the two sums are $2P_{\rm opp}$ and $4P_{\rm adj}$.
Division by three gives the exact projected contributions. Thus,
with $\nabla^2\mathcal E_N(0)=\kappa_N I_3$,
$$
 \boxed{ a r_N(0)\kappa_N =
 {8\over3}\alpha+{2P_{\rm opp}+4P_{\rm adj}\over3}\beta+
 \widetilde\epsilon_N,\qquad
 |\widetilde\epsilon_N|\le 2^{-12}F. }
$$
The error follows because $|u^*Bu|$ is bounded by the maximum
absolute row sum. Equivalently, retaining the endpoint coefficient,
$$
 a r_N(0)\kappa_N={2C_2(t)\over9}s^2+{s^4\over128}+\epsilon_N,
 \qquad |\epsilon_N|\le2^{-13}F .
$$
The denominator is the actual normalized rate. Expanding that
denominator would generate further fourth-order terms. Neither
formula asserts that all fourth-order corrections have been evaluated.

A second computation on $p=(\theta,\theta,\theta)$ uses the
constant row sums of the leading symbols. Their drops from zero
are $8(1-\cos\theta)$ and
$(2P_{\rm opp}+4P_{\rm adj})(1-\cos\theta)$, respectively.
The second derivative on this line is three times the axial
derivative by cubic symmetry. This recovers the two factors
without selecting vectors in the doublet.

Since $F=12(\alpha+\beta)$, the endpoint expression without error
lies between $F/6$ and $2F/9$. The physical rate interval implies
$$
 {F\over7a}<
 {128\over129a}(1/6-2^{-13})F
 \le\kappa_N\le {128\over127a}(2/9+2^{-13})F
 <{F\over4a}.
$$
These bounds retain their strict outside margins in the limit.
They also give an error for the **energy** Taylor polynomial at
each fixed volume, since the uniform analytic increment gives a
fourth-order remainder bounded by a constant times $F|p|^4/a$
on a smaller real neighborhood, by Cauchy along radial lines.

## 6. Physical grid limit and kinetic mass

For fixed positive couplings the analytic functions $\mathcal E_N$
are uniformly bounded on the above polydisk by the zero energy
bound and the increment estimate. Every subsequence has a locally
uniformly convergent further subsequence, by Cauchy bounds and
compact exhaustion. For each real interior momentum take actual grid
points approaching it on those volumes. The uniform derivative
bound on smaller polydisks and the previously proved physical
grid limit identify the subsequential function on the whole real
open box. The one-variable identity theorem applied successively
to each coordinate gives uniqueness on the polydisk. Thus the full
sequence converges locally uniformly with all derivatives there.
Denote its limiting energy by $E_1$. In particular
$$
 \lim_{N\to\infty}\nabla^2\mathcal E_N(0)
 =\nabla^2 E_1(0)=\kappa I_3 .
$$
The same result holds for any interpolants of the same grid
energies with a common bounded complex neighborhood. Arbitrary
grid interpolation was excluded in Section 1.

There is a check requiring only the physical finite-volume spectrum.
Let $\Delta_N=2\pi/N$ and let $v$ be a coordinate unit vector or
$(1,1,1)$. For large enough $N$, Taylor expansion on a common disk,
with vanishing odd terms, gives
$$
 {E_{1,N}(\Delta_N v)+E_{1,N}(-\Delta_N v)-2E_{1,N}(0)
   \over |v|^2\Delta_N^2}
 =\kappa_N+O(F\Delta_N^2/a)\longrightarrow \kappa.
$$
Here $E_{1,N}$ denotes actual grid energies. The remainder compares
to $\kappa_N$, with no assumed speed of convergence of $\kappa_N$
itself. The same Taylor estimate on any nonzero grid sequence
$p_N\to0$ gives $2(E_{1,N}(p_N)-E_{1,N}(0))/|p_N|^2\to\kappa$.
This passage avoids multiplying an unknown thermodynamic error
by the square of the volume side.

With $\hbar=1$, spatial lattice spacing $\ell>0$ and physical
momentum $P_{\rm phys}=p/\ell$, the result is
$$
 E_1(p)=E_1(0)+\tfrac12\kappa |p|^2+O(F|p|^4/a),
 \qquad m_{\rm kin}={1\over\ell^2\kappa},\qquad
 \boxed{ {4a\over\ell^2 F}<m_{\rm kin}<{7a\over\ell^2 F}. }
$$
For momentum in lattice units set $\ell=1$. This is a kinetic
mass of the visible band. The normalization $b$ cancels only in
the logarithmic derivative, never in the energy itself. With
$\hbar$ restored the corresponding mass in the dispersion of
$\hbar E_1$ against $\hbar p/\ell$ acquires a factor $\hbar$.
At $s=0$ the band is flat and the finite-mass conclusion is lost.
The limit $t=0$ is not a physical propagation statement.

## 7. Verification boundary

The finite controls test the shortest-lift convention, symmetry,
ordered partitions, range growth, derivative budgets, energy
normalization, a spurious grid interpolant and a quartically flat
control. The auxiliary Lean results verify algebraic implications
only. The analytic inputs and the new locality argument require
independent mathematical review. This calculation does not give
a global minimum at zero, a relativistic rest mass, a normalizable
plane wave, a microscopic derivation from TECT, a continuum scaling
trajectory or a Yang-Mills mass gap.
