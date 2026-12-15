# An adversarial audit of plaquette curvature

## Scope and decision

The positive kinetic curvature at zero survives a second internal
derivation. At fixed spacing the apparent freedom to interpolate a
finite momentum grid does not change the physical difference limit.
We obtain a quantitative error against the infinite-volume curvature,
including the finite-volume part. For the expansion with the temporal
endpoint stencil the second-moment and exponential errors improve to
$2^{-15}F$ and $2^{-13}F$, respectively. This is a mathematical audit
with shared inputs and known targets. External review remains open.

Use dynamical SU(2) links in four Euclidean dimensions, periodic
spatial side $N\ge3$, volume $V=N^3$, two-sided stationary time with
reflection $n\mapsto-n$, step $a>0$ and spatial spacing $\ell>0$.
The gauge-invariant row has product probability Haar measure, all
spins, no gauge fixing, and is even under the three center sheets.
Remove the vacuum line. The real band also works without the sheets
from period five. Keep the sheets for analytic continuation. Fix
$0<t\le13/10$ and $0<s\le2^{-62}$. For half traces $P_i(x)$ of
spatial squares normal to $i$, put
$$
 U=\sum_{x,i}P_i(x),\quad M=e^{sU/2},\quad
 A(X,Y)={\exp(t\sum_e X_e\cdot Y_e)\over z(t)^{3V}},
 \qquad z(t)=\int_{S^3}e^{tq_0}\,dq .
$$
Use $K=MAM$, $L=K/\lambda_0(K)$ and its positive Haar-unit
Perron function $h$. The three columns at $p\in(2\pi/N)\mathbb Z^3$
are
$$
 V^{-1/2}h\sum_x e^{ip\cdot(x+d_i)}
 (P_i(x)-\langle h,P_i(x)h\rangle),\qquad
 d_i=\tfrac12\sum_{l\ne i}\hat e_l .
$$
Conjugate the left column. Time is $na$. Write
$k=I_2(t)/I_1(t)$, $x=k^2$, $b=k^4$, $a_2=I_3(t)/I_1(t)$,
$$
 C_2=3\left({x\over4(1-x)}+{3xa_2\over4(1-xa_2)}
                      -{x^2\over1-x^2}\right),\quad
 \alpha=C_2s^2/12,\quad\beta=s^4/256,\quad F=12(\alpha+\beta).
$$
Here $t/5\le k\le t/4$, $x<1/9$ and
$C_2/3\ge x(1-3x)/(4(1-x^2))\ge x/6$. In particular
$F\ge t^2s^2/50+3s^4/64$ and $F<1$.

We use the momentum audit, Sections 2 through 7, for the harmonic
spectrum, the stationary input, physical weights, free link
coefficient, low-order cancellations and identification of the
limiting cyclic space. The earlier $15/16$ centered contraction
and the rank-three band per momentum with rates divided by $b$
in $[127/128,129/128]$ and rest at most $73/128$ are unchanged.
The physical band Gram error from $I/4$ is at most $2^{55}s^2$.
The existing nonconstant dispersion and diagonal doublet are retained.
The tests below do not rely on the curvature sign or convergence of
its derivatives as an input.

## 1. A contour in the full spatial norm

Give each face a multiplier $w_f$ with $|w_f|\le1$ in $U$. This
is only a device for extracting spatial coefficients. Use the
exact-support coordinates $E(C)=\exp(\sum_X |c_X\rangle\langle1_X|)1$
where each nonempty $c_X$ has zero Haar mean in every active link
and each creator is extended by identity outside $X$. The constant
entry is one. Disjoint creators multiply as tensors and intersecting
ones have zero product. Factorization of the free kernel gives the
supportwise map $\mathcal A$ in these coordinates. Multiplication
by the spatial exponential followed by division by its constant entry
gives a flow $\Phi_s$. Write
$$
 S_e(r)=\sum_{X\ni e}r^{|X|}\|c_X\|_2,\quad S(r)=\max_e S_e(r),
 \quad D_e=r\partial_r S_e(r),\quad Q=4/3,\quad R=2^{-17}.
$$

Here is a bound with the smaller incident factor retained. Conjugate
one face multiplication by the creator exponential. Creators avoiding
the four face links cancel. At either side the sum of weights meeting
the face is at most $4S$. A link outside the face hit on both sides
kills the term by the zero mean. Otherwise the exterior support is
fixed. Splitting the result into at most sixteen orthogonal subsets on
the face costs at most four in the sum of norms. The radial weight
costs at most $r^4$ in addition to those of the creators. For an
output through $e$ either the face contains $e$ (four choices) or
a creator containing $e$ meets that face (at most $4|X|$ choices,
on either side). Marking that creator cancels its factorial index.
The identity component drops from the normalized vector field $Y$.
For $r\ge1$ this gives
$$
 S_e(r;Y)\le 4r^4 e^{8S}(4+8D_e).
$$
No translation symmetry or count of momenta is used. On the ray of
length $v\le R$ take $r=Q-4096v\ge5/4$. Up to $S=1/8$ each maximizing
link has upper derivative bounded by
$48Q^4+(96Q^4-4096/Q)D_e\le48Q^4$.
The second coefficient is negative. Starting at $S(Q)\le3/32$
keeps $S<1/8$ since $48Q^4R<1/32$. At radius one the derivative
mark costs at most $2/8$ by $m(4/5)^m\le2$. Thus $S(1;Y)\le72$.
The polynomial flow at each finite volume is analytic inside these
bounds. Cauchy in the initial data with margin $5/64$ gives
$\|\Phi_s'-I\|_{Q\to1}\le72(64/5)|s|$ at inputs of size at most
$1/64$.

For real $t$ and also for the even continuation on $|t|\le1/4$,
the harmonic input gives $\|\mathcal A\|_{1\to Q}\le1/2$,
$\|\mathcal A/b\|_{1\to Q}\le Q^4$ and complement spectrum in
$|z|\le9/16$ after division. These are supportwise bounds. The
free divided map on full square traces is identity. The stationary
map $\Phi_s\mathcal A$ carries the $1/64$ ball into itself by
$1/128+72R<1/64$ and is a contraction there. At its fixed point
$C_*$ the divided tangent
$T=\Phi_s'(\mathcal A C_*)\mathcal A/b$ obeys
$$
 \|T-\mathcal A/b\|_{1\to1}\le 72(64/5)Q^4R=1/45=:d .
$$
At $t=0$ use only the divided continuation. For real physical
parameters the normalized fixed point satisfies $E(C_*)=cMh$,
$c^{-1}=\langle1,Mh\rangle$, by Perron iteration of $MKM^{-1}$.
Differentiating the normalized action and applying
$c^{-1}(I-|h\rangle\langle h|)M^{-1}E'(C_*)$ as intertwiner gives
exactly $L/b$ on the physical complement. The missing term is
parallel to $h$. To invert on $y\perp h$, subtract from $cMy$
its constant entry times $E(C_*)$ before applying $E'(C_*)^{-1}$.
This verifies the denominator without a volume-uniform bound on
the similarity itself.

Let $P$ project onto the orthonormal full square traces, and
$\Pi$ be the projection of $T$ inside $|z-1|=7/32$. The free
resolvent costs at most $32/7$ by supportwise orthogonal
diagonalization, including at complex $t$. Its Neumann expansion gives
$$
 \|\Pi-P\|\le d/(7/32-d)=32/283=:\eta,\quad
 W=\Pi P(P\Pi P)^{-1},\quad \|W\|\le(1+\eta)/(1-\eta).
$$
The inverse acts on $P$. The contour continues the full square
space, $PW=I$ there, and the graph is unique over these coordinates.
This reproduces the earlier upper graph independently of its
quadratic recursion. Its matrix $B=PTW$ satisfies
$B-I=P(T-\mathcal A/b)W$. For a general list of square coefficients
of max modulus one the input norm is at most four, since each link
touches four squares. Extraction of one coefficient costs one.
Consequently in the max absolute row norm, on **all** faces,
$$
 \|B-I\|_\infty\le 4d(1+\eta)/(1-\eta)=28/251=:A_0,\qquad
 \|[s^j]B\|_\infty\le A_0 R^{-j}\quad(j\ge1).
$$
Cauchy acts on this matrix norm. There is no sum of separate
one-momentum error estimates.

## 2. Deleting faces, lifting clusters and stabilizing coefficients

Fix an input square $g$. Extract any monomial of degree $j$ in the
individual face couplings. Set all unused variables to zero. Divide
the active faces and $g$ into components by common **links**, treating
$g$ as an additional marked face even if its coupling is zero.

* The free link evolution and the tilted multiplication factor across
  the disjoint link unions. This is an identity on the product row
  before restriction to invariants. Normalized tensor products have
  additive creator logarithms. Iterating the stationary map from zero
  thus gives a sum of component coordinates. Each component is
  invariant by gauge transformations and the sheet flips, since its
  generators are individual traces. Shared vertices impose no
  integration coupling in this construction.
* Vary only the coordinates supported in the marked component, leaving
  the other components at their fixed points. Exponentiation still
  gives a product. Its normalized image factors in exactly the same
  way. Hence the tangent on these coordinates stays there and is
  independent of every remote coupling. This subspace is invariant
  also under the free resolvent and $P$. The Neumann expansion and
  the inverse of $P\Pi P$ on squares, expanded around identity, keep
  the same restriction. Every square supported on that link union
  must be included even if its face coupling was switched off.
* Therefore a nonzero monomial has all its active faces connected to
  $g$, and all four edges of its output are in their union with $g$.
  A repeated face uses degree without adding range. This argument
  proves the same propagation rule for a localized initial tangent
  supported in a connected seed, with the seed carried along.
  It bypasses a possible normalization term joining two components.

A chain of at most $j+1$ touching faces can be lifted one link at
a time. The coordinate intervals overlap and each has width at most
one. A path from the input center through shared edge midpoints to
a supporting output link, then to the output center, uses two end
distances at most $1/2$ and at most $j$ whole units in max norm.
This bounds the shortest max displacement by $j+1$, including when
the cluster wraps. At a tie split the coefficient equally between
both signs in each tied coordinate, taking the product for several
ties. In particular keep the second moment of a tie, even though
its first moment vanishes. The resulting Fourier sum $B_N(p)$ uses
the input center minus output center. On the grid every lift gives
the same phase. Reciprocal shifts give diagonal sign conjugations,
and signed coordinate permutations carry the weighted list to the
corresponding list. Each coordinate reflection fixes the normal
labels. Thus the symbol is separately even, with zero first and
mixed second derivatives at zero. No arbitrary choice of seam
orientation is involved.

There is a further comparison for $N>2(j+1)$. Root a spanning tree
of faces at $g$ and lift its common links. In any coordinate the
total span of the union of lifted intervals is at most $j+1$.
Thus no second identification of vertices or links modulo $N$ is
possible. In particular a non-tree shared link agrees with its
previous lift. A square supported on this union also lifts to an
ordinary square, since adjacent vertices of that square cannot
differ by $N-1$ in this box. Its center has the unique shortest
displacement. Conversely every such marked cluster upstairs projects
injectively with unchanged incidences. The correspondence respects
powers, normal labels and the anchored translation. The component
calculation just proved uses identical Haar integrals, free maps
and projections on these links. One can choose a sheet in each
direction missing the box. Parallel sheets agree on invariant
states by a center gauge transformation in the intervening slab.
Hence there is no extra sheet constraint locally. The same applies
to the isolated support inverses. The coefficients in the lifted
Fourier sums at this order are **identical** for all these volumes.
No sum over translates remains for a fixed column, and translation
of each output back to the origin gives the identical row statement.

## 3. The two fourth-order coefficients from physical time

Keep the six faces of a single cube distinct. Observe full traces
at $f$ at time zero and at $g\ne f$ at time $n$. Turn on independent
spatial variables only on the other four faces. Extract the product
of all four variables in the **connected** covariance. Work first
at fixed finite volume and fixed $t>0$.

### Why the slope measures the graph entry

Near zero independent variables, resolve the symmetric transfer on
its vacuum, its whole square band and the rest. The stationary path
can be obtained by tilting free rows in a finite window with full
weights and sending both ends to infinity. Indeed the end vectors
are $M1$ and the isolated vacuum contour gives locally uniform
convergence of normalized expectations on a small complex
neighborhood at this volume. This permits differentiating the
window limit. The connected subtraction removes the vacuum exactly.
After dividing by $b^n$, the rest of the spectrum contributes
exponentially little even to the coefficient, by a contour of
radius strictly below one for the divided lower spectrum and
Cauchy in the four variables. These radii need not be uniform in
volume. For analytic continuation use the bilinear pairing.

The remaining matrix element has the form
$D_g B^n C_f$ in the graph of Section 1. Here the analytic endpoint
maps include the physical projection and the change of coordinates.
At zero they are the square row and column of unit full traces.
An independent sign flip of a spatial link on every time slice
conjugates the transfer to the one with the incident face variables
negated. The free maps, normalized coordinates, tangent, contour
and physical endpoint maps are equivariant under these changes,
with a sign for each exterior trace that uses that link. For
example the normalized Perron line is carried to the new one by
uniqueness. Thus any coefficient joining two square labels must
have binary face boundary equal to the XOR of their boundaries.
This test holds in a product after cancellation of internal labels.

Starting from $f$, after any nonempty proper subset of the four
insertions the boundary has six or eight links, never four or zero.
For two selected faces it has six for neighbors and eight otherwise.
Three faces give six at a corner and eight if an opposite pair
is included. Use the complementary pair for four selected faces.
Consequently no proper nonempty split can pass through a square.
A single endpoint can take the full monomial, giving a constant in
$n$. Otherwise it must lie in exactly one of the $n$ copies of $B$,
all other factors being at degree zero. This proves that the slope
after division by $b^n$ is the required coefficient $B_{gf}$.
The argument retains the actual normalized vacuum. No contribution
from the derivative of a discarded denominator is being assumed zero.

### A Haar integral using five independent quaternions

In the free window the derivative is the joint cumulant of the six
traces, summed over the four integer times. Each insertion has a
factor $1/2$. They are distinctly labeled even at equal times.
Any nonempty proper subset has nonempty binary boundary, so every
proper submoment vanishes by flipping a whole link path. The
cumulant equals the moment. For face times $h_i$ each of the twelve
links occurs at exactly two times. Conditioning between them
transports a fundamental entry by $k^{|h_i-h_j|}$, including its
conjugate. Independent link paths leave the equal-time Haar integral
times the product over neighboring faces.

For an independent calculation of that integral, use normalized
half traces first. By changes of Haar variables along a spanning
tree of the cube, the seven tree links become identity with five
independent Haar chords left. This is an integration identity on
one cube. Take the tree obtained by clearing the lowest set bit of
each nonzero binary vertex. Label the chords on edges
$(1,3),(1,5),(2,6),(3,7),(5,7)$ by $A,B,C,D,E$, respectively.
Writing $[q]=\operatorname{Re}q$, the product is
$$
 [A][B][C][ADE^{-1}B^{-1}][DC^{-1}][E].
$$
The identity $\int[q]q^{\pm1}\,dq=1/4$ collapses $A,B,E$ and
then $C$, leaving $4^{-4}\int[D]^2\,dD=4^{-5}$.
Converting the external pair to full traces gives $1/256$.
The finite replay independently multiplies the quaternion words on
the four basis directions per chord. Each chord occurs twice, so
the second moment $I_4/4$ makes this quadrature exact.

### The full clock sum, including overhangs

Set $h_f=0,h_g=n$ and give the other four faces any integer heights.
The divided time factor is $x^e$ with
$$
 e=\tfrac12\left(\sum_{i\sim j}|h_i-h_j|-4n\right)
$$
where each of the twelve pairs is counted once. In this formula the
face heights are integers and unrelated to the Perron vector. Across a unit
time cut inside $[0,n]$ subtract four crossing edges, outside
subtract none. Thus the two extreme portions inside with only
one external face on one side contribute zero. Between the first
and last internal heights the excess per unit is one or two inside
the interval. Outside, every nonempty cut costs at least two.
All heights are summable at fixed $n$.

For clarity, let $D$ be the span of the four internal heights,
$H_-=\max(0,-\min h_{\rm int})$ and
$H_+=\max(0,\max h_{\rm int}-n)$. Then
$e\ge D$ and $e\ge2(H_-+H_+)$. At fixed $D$ there are at most
$(D+1)^4$ shapes after setting the smallest height to zero.
For translations with overhang, assign each to a side with positive
overhang. On that side each positive length fixes the translation.
Their total for each shape is bounded by
$2x^{D/2}\sum_{l\ge1}x^l$, uniformly in $n$. They change no slope.
For a shape inside the interval there are $(n+1-D)_+$ translations
of identical cost. After division by $n$ dominated convergence gives
one copy per shape in the limit. This argument treats unequal
times, simultaneous insertions and insertions on the observed rows.

To sum the shapes, group the heights by their distinct values.
Between groups each positive length contributes a geometric series
$x/(1-x)$ or $x^2/(1-x^2)$. There are at most three lengths.
Thus the generating function times $(1-x^2)^3$ is a polynomial
of degree at most six. Its coefficients can be determined **without**
listing ordered partitions. For power $j\le6$ take the four internal
heights from $0$ through $j$ with minimum zero, put $n=j$, compute
the twelve differences above and count $e=j$. The span bound proves
this finite procedure is exhaustive. The counts are

| external pair / power | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---:|---:|---:|---:|---:|---:|---:|
| opposite | 1 | 12 | 42 | 92 | 162 | 252 | 362 |
| adjacent | 1 | 8 | 29 | 60 | 110 | 164 | 245 |

Multiplying out gives
$$
 P_o={(1+x)^4(1+8x+x^2)\over(1-x^2)^3},\qquad
 P_a={1+8x+26x^2+36x^3+26x^4+8x^5+x^6\over(1-x^2)^3}.
$$
The numerator difference is $x(4+13x+20x^2+13x^3+4x^4)>0$.
These are the two curvature-note polynomials after substitution.
The exact contributions per external pair are $\beta P_o$ and
$\beta P_a$. They give only the six-distinct-face part at positive
$t$. Words with repeated faces and terms in the energy normalization
are not included in these two expressions.

## 4. Error after differentiating

Return to homogeneous spatial coupling. For a symbol use the maximum
over output normals of the sum over input normals and lifted
displacements of absolute entries times $w(d)$ with
$d=\|\delta\|_\infty$. Denote this norm by $|\cdot|_w$.
The two weights are $w_2=\max(1,d^2)$ and $w_e=2^d$.
Use the low-order inputs of the momentum audit. Through order five
a closed binary set of at most seven distinct faces is empty or a
cube, so the odd orders vanish. The shared link has singlet and
adjoint weights $1/4,3/4$, with intermediate multipliers
$k^6,k^6a_2$. The vacuum term cancels the disjoint contribution.
The remaining cost is $C_2/12$ per link neighbor. At the divided
temporal endpoint only a common cube can give a mixed fourth-order
entry, with the equal-time factor above. Thus with $c_i=\cos(p_i/2)$
$$
 B_N=g_N I+\alpha J+\beta H+D_N,\qquad
 J_{ii}=2\sum_{l\ne i}\cos p_l,\quad H_{ii}=2\cos p_i,\quad
 J_{il}=H_{il}=4c_i c_l\quad(i\ne l).
$$
The scalar $g_N$ includes the identity and the on-site second and
endpoint fourth orders. All stencil vectors have one-norm one,
and are strictly shorter than any periodic alternative even for
$N=3$. The remainder includes the entire change of the fourth
coefficient away from the temporal endpoint.

Set $q=s/R\le2^{-45}$. Even analyticity in $t$ within $1/4$
gives for $t\le1/8$ a difference factor
$16t^2/(1-16t^2)$ by Cauchy. For $t>1/8$ two separate bounds
cost at most $128t^2$ times the common coefficient bound. Degree
$j$ has weight cost $w(j+1)$ and successive ratios from six onward
are at most two. Hence
$$
 |D_N|_w\le A_0\left(128 t^2 w(5) q^4+
                        {w(7) q^6\over1-2q}\right).
$$
Divide the first term by $t^2s^2/50$ and the second by $3s^4/64$.
The resulting factors are at most
$A_0\,6400 w(5)2^{-56}$ and
$A_0\,64 w(7)2^{-22}/(3(1-2^{-44}))$.
For $(w(5),w(7))=(25,49)$ both are below $2^{-15}$, and for
$(32,128)$ both are below $2^{-13}$. In particular
$$
 |D_N|_{w_2}\le F/32768,\qquad |D_N|_{w_e}\le F/8192 .
$$
Each real second partial is bounded by the first estimate in row
norm. A directional second derivative costs an additional
$\|v\|_1^2$. The second estimate yields absolute convergence
for $\|\operatorname{Im}p\|_1\le\log 2$. None of the constants
grows with the number of sites. For the alternative fourth-order
stencil replace $H_{ii}$ by $P_o H_{ii}$ and $H_{il}$ by $P_a H_{il}$.
The two time sums differ from one by at most $6t^2$ each.
Indeed there are $1+14+36+24$ ordered groupings of four labels,
each nonconstant product bounded by $x/(1-x)$.
The added second-moment error is at most $60t^2\beta<2^{-15}F$.
Thus that version has error at most $2^{-14}F$.

## 5. A real scalar reduction and a physical error estimate

First use the endpoint stencil. Write $r_N$ for the top root near
zero and $u=(1,1,1)^T/\sqrt3$. At zero the matrix commutes with all
permutations, so it is normal and has the orthogonal decomposition
$\mathbb C u\oplus u^\perp$. The two reference eigenvalues differ
by $F$. The remainder leaves a gap at least $3F/4$. At grid zero
$127/128\le r_N(0)\le129/128$. At general momentum the graph
need not be Hermitian.

For real $p$, $w=|p|^2\le1/64$ in Euclidean norm, put
$Z=B_N(p)-B_N(0)$. Pair opposite displacements and use
$1-\cos z\le z^2/2$ on real arguments. The leading row mass is
$12\alpha+10\beta\le F$, the leading changes are symmetric,
and the remaining row cost is at most $3w F/(2\cdot32768)$.
Passing from row to Euclidean operator norm costs at most $\sqrt3$
on the error. Hence $\|Z\|_2\le Fw$. Normal resolvent comparison at
zero isolates one real simple root at distance at most $Fw$ from
$r_N(0)$. In the constant-line decomposition the doublet block at
that root has inverse distance bound
$1/(3F/4-2Fw)<2/F$ by a Neumann series. Taking its Schur complement,
$$
 |r_N(p)-r_N(0)-u^*Zu|\le 2 Fw^2 .
$$
This treats both doublet coordinates together. There is no inverse
gap multiplying a linear term.

The fourth-moment row cost of the remainder is at most
$256F/8192$ since $d^4\le256\cdot 2^d$ (use the fourth term of
the exponential and $\log 2>2/3$). Thus the fourth-order remainder
of $u^*Zu$ after its quadratic part costs at most
$(1+9\cdot256/8192)Fw^2/24<Fw^2/8$.
The projected moment is isotropic by signed permutations.
Let $H_N$ be the axial second moment in the constant line, so the
quadratic change of the root is $-H_N w/2$. For one axis, the three
rows together give four unit contributions from coplanar links
and sixteen quarter contributions from transverse links. The cube
has two unit contributions from opposite faces and sixteen quarter
contributions from adjacent faces. Division by three yields
$$
 H_N={8\alpha\over3}+2\beta+\varepsilon_N
 ={2 C_2s^2\over9}+{s^4\over128}+\varepsilon_N,\qquad
 |\varepsilon_N|\le 2^{-15}F .
$$
Equivalently replace $2\beta$ by
$\beta(2P_o+4P_a)/3$ and allow $2^{-14}F$ error.
With $\mathcal E_N(p)=-\log(b r_N(p))/a$,
$$
 \nabla^2\mathcal E_N(0)=\kappa_N I,\qquad
 a\kappa_N=H_N/r_N(0),\qquad
 {F\over7a}<\kappa_N<{F\over4a}.
$$
Indeed $H_N/F$ lies between $1/6-2^{-15}$ and $2/9+2^{-15}$.
The rate in the denominator is the actual divided Perron-normalized
rate. The free scale cancels from the difference. With
$z=(r_N(p)-r_N(0))/r_N(0)$, use $|z|\le128Fw/127$ and
$|\log(1+z)-z|\le |z|^2/(1-|z|)$ to obtain
$$
 \left|a(\mathcal E_N(p)-\mathcal E_N(0))-a\kappa_N w/2\right|
 \le 16 F w^2 .
$$
In fact the root error costs less than $3Fw^2$ before division.
The loose constant here simplifies comparison in physical units.

## 6. Comparing two limits without differentiating sampled data

For $N\ge15$ put $m=\lfloor(N-1)/2\rfloor$ and define
$$
 \delta_N={2 A_0(m+1)^2 q^m\over1-2q}.
$$
Compare $N$ to any larger period. Through degree $m-1$ the lifted
matrices coincide by Section 2. Summing the remaining two tails
with $w_2$ bounds their difference by $\delta_N$. In particular
both $H_N$ and $r_N(0)$ have differences at most $\delta_N$,
the latter by the constant-line identity. They have limits $H,r$.
Since $0<H/r\le F/4<1/4$, division yields
$$
 \left|a\kappa_N-H/r\right|\le
 {128\over127}(1+1/4)\delta_N <2\delta_N .
$$
The same comparison with $w_e$ costs at most
$2 A_0\,2^{m+1}q^m/(1-2q)$ and gives uniform analytic convergence
on smaller strips. On the complex polydisk $\max |p_i|<1/16$
the leading phases change from one by at most $1/15$ since their
displacements have one-norm one. From the normal endpoint reference
at zero the total operator change is below
$F/15+\sqrt3\,2^{-13}F<F/8$. The limiting reference has the same
gap $F$. On compact smaller polydisks a common circle around its
symmetric eigenvalue with radius $F/2$ therefore isolates one root
for all sufficiently large volumes. The contour integral of the
resolvent times the spectral parameter and the trace give uniform
convergence of that root. The real branch of the log continues
there, since $r_N(0)\ge127/128$ and its change is less than $F/4$.
Cauchy yields local convergence of all derivatives. Along physical
grids the limit agrees with the lowest visible energy $E_1$ from
the momentum audit, by continuity and the exact grid similarity.
Thus $\kappa=H/(ar)$ is its Hessian coefficient.

Independently the real Schur estimate applies **on** each allowed
grid with no comparison of interpolated energies across volumes.
For every nonzero physical grid point with $|p|\le1/8$,
$$
 \boxed{\left|{2a(E_{1,N}(p)-E_{1,N}(0))\over |p|^2}
                    -a\kappa\right|
        \le 32 F |p|^2+2\delta_N \qquad(N\ge15).}
$$
Equivalently average the two opposite grid energies before taking
the difference. Axial and diagonal differences have the same
limit, as does every sequence of nonzero grid points tending to
zero. This quantitative bound does not divide an unknown
finite-volume error by $|p|^2$. A grid alone cannot fix derivatives
of arbitrary interpolants. Adding $(1-\cos Np_1)/N^2$ changes the
curvature by one without affecting the grid, and fails the common
strip bound.

In units $\hbar=1$ the physical momentum is $p/\ell$. The strict
outer margins persist in the limit, so
$$
 \nabla^2 E_1(0)=\kappa I,\quad {F\over7a}<\kappa<{F\over4a},
 \qquad {4a\over\ell^2 F}<m_{\rm kin}={1\over\ell^2\kappa}
                       <{7a\over\ell^2 F}.
$$
The factor of $\hbar$ in the mass is restored when energy is
$\hbar E_1$ and momentum is $\hbar p/\ell$. The result is local
in momentum and at fixed positive couplings. At $s=0$ the free
band is flat. At $t=0$ the centered transfer has no propagating
mode. No global minimum, relativistic rest mass, normalizable
infinite-row plane wave, microscopic origin in TECT, continuum
trajectory or Yang-Mills mass gap is inferred.

## 7. What was checked

The standalone verifier generates the periodic link graph for
periods three through nine, walks connected face sets through
four faces, includes all outputs supported on their edges and
checks tied lifts and reflection signs. The independent cube tests
use five quaternion variables, direct integer heights through power
eight, and both time tails through power six. They compare exact
rational budgets and normalization controls. The six auxiliary
Lean implications cover contour arithmetic, the rational functions
and their difference, the rate quotient and grid error. These
finite tests cannot prove the infinite-spin flow, factorization,
spectral contours, analytic continuation or thermodynamic limit.
Those arguments and the stated upstream inputs remain subject to
independent mathematical review.
