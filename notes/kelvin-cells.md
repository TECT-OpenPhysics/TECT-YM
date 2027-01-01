# Square and hexagonal loops on a periodic Kelvin lattice

Here the **spatial graph itself** consists of edges of regular truncated
octahedra. Time is a separate discrete direction. Using a polyhedron to
index directions on a cubic graph would leave the incidence counts unchanged.
We compare both spatial graphs with a common convention for the action.
The comparison has no microscopic input.

## Sources and scope

* [Nahum and Chalker](https://arxiv.org/pdf/1112.4818#page=6), Fig. 3 and
  Eq. (13), use the BCC Voronoi skeleton, called tetrakaidekahedral.
  We checked the four incident edges per vertex and three cells per edge
  by reconstruction below. Their phase links and site variables differ.
  Even the face factor $1+U+\bar U$ can be negative at $U=-1$.
* [Oeckl](https://arxiv.org/pdf/hep-th/0110259#page=26), Section 4.1,
  Eqs. (4.1) and (4.2), gives the compact group construction by ordered
  face products and Haar integration. Conjugation and inversion invariance
  suffice for the face action here. We verify the transfer and bounds below.
* Searches using Kelvin, tetrakaidekahedral, truncated octahedron,
  bitruncated cubic, BCC dual, Wilson and SU(2) locate related models.
  They do not establish priority. We do not import spectral estimates
  from any of them. For example, the
  [triamond construction](https://arxiv.org/pdf/2401.14570#page=5)
  has valence three and uses ten-link loops.

## Verification

Write the coordinates in units of one quarter of a conventional spatial
period length $\ell>0$. Reduce modulo $4n$ in each component. Kelvin
centers are $4\mathbb Z^3$ and its translate by $(2,2,2)$. The centered
Voronoi cell has $|x_i|\le2$ and $\sum|x_i|\le3$. These planes bisect
the six axial and eight diagonal neighbor vectors. Their intersection
has vertices the signed permutations of $(0,1,2)$, all of norm $\sqrt5$.
Other centers are at least $\sqrt{32}$ away, so add no cuts. At each
vertex the four equidistant centers form a tetrahedron with two opposite
axial pairs. Each triple includes one axial pair and two diagonal pairs.
Hence an edge sees one square and two hexagons. A cell has 24 vertices,
36 edges and 14 faces. Divide by multiplicities 4, 3 and 2. The resulting
counts per conventional volume are

| graph | vertices | edges | squares | hexagons | cells |
|---|---:|---:|---:|---:|---:|
| Kelvin | 12 | 24 | 6 | 8 | 2 |
| cubic | 1 | 3 | 3 | 0 | 1 |

Our [standalone program](../checks/kelvin_cells.py) glues oriented shells
and reconstructs the Kelvin faces and edges separately by nearest-center
pairs and triples **before** wrapping center labels. It allows $n\ge2$
for Kelvin and $n\ge3$ for cubes. The endpoint pair alone cannot encode
parallel links on the two-period cube. It checks mod-two boundary ranks,
flat independent center cuts, reversal, based covariance, time-dependent
gauge changes, incomplete data and damaged shells. The tested Betti numbers
are $(1,3,3,1)$. Checking only the Euler sum would miss a lost winding.

### Wilson row and physical time

Take the Euclidean $(3+1)$-dimensional lattice with product probability
Haar on independent SU(2) links, inverse on reversal and no spin cutoff.
At each vertex project by Haar averaging its gauge action on the product
row $L^2$. Call this orthogonal projector $P$. For a face $f$ let $W_f$
be half the fundamental trace of its oriented holonomy. Set
$$
 S(U)=\sum_f s_{|f|}(1-W_f(U)),\qquad M(U)=\exp(-S(U)/2).
$$
Only present weights are used. All spatial weights are finite and
nonnegative, and $0<t<\infty$ is the coefficient of each time strip.
All are dimensionless inputs. Under $U_{ab}\mapsto g_a U_{ab}g_b^{-1}$,
a strip uses $U_{ab}V_b(U'_{ab})^{-1}V_a^{-1}$ with
$V_a\mapsto g_a V_a(g'_a)^{-1}$. Only a conjugation at the start
survives. A single negative link among unit links costs
$2(s_4+2s_6)$ on Kelvin and $8s_4$ on the cube, plus $2t$ for each
adjacent time strip with other links trivial. A closed center cut costs
zero spatially. Adjoint transports see no sign in either test.

Let $T$ be the product over links of convolution by
$k(q)=e^{tW(q)}/Z$, $Z=\int e^{tW(q)}dq$. Dropping the strip constants
multiplies both the operator and its Perron value by the same factor.
Integrating vertical links gives $K=MPTPM$ because $T$ commutes with
the gauge group and $P^2=P$. On invariant functions $K=MTM$.
The scalar kernel is invariant under inversion. The power series of
$\exp(t\chi_{1/2}/2)$ is a positive sum of characters of tensor powers,
each irreducible appearing at some order. Character orthogonality makes
every convolution multiplier strictly positive. Thus $K$ is positive
definite on the physical row. For reflection at an integer time, the
two halves conditionally integrate to a squared norm. For reflection
across a single step they give the positive form of $K$. This proves
time reflection positivity for finite cylinder observables in the
stationary law, using the same reflected endpoint weights.

The continuous kernel is everywhere positive on a finite compact row.
Compact self-adjointness gives a maximal eigenvector. Replacing a
sign-changing real maximizer by its absolute value strictly improves the
quotient, and applying the kernel gives strict positivity everywhere.
Orthogonality then excludes a second top line. Write $\Omega$ for the
positive Haar-unit vector, $\lambda_0$ for its eigenvalue and $L=K/\lambda_0$.
The stationary transition density is $L(U,U')\Omega(U')/\Omega(U)$
against row Haar, with invariant density $\Omega^2$. The centered
correlation at delay $ma$ is
$\langle (W_f-\langle W_f\rangle)\Omega,L^m(W_f-\langle W_f\rangle)\Omega\rangle$
with step duration $a>0$ and $\hbar=1$. The finite physical spectrum
away from the vacuum has norm below one. This compactness proof gives
no uniform norm estimate.

### A uniform comparison without diagonalizing

For an edge put
$$
 B=2t+\begin{cases}s_4+2s_6 &\text{Kelvin},\\4s_4 &\text{cube}.\end{cases}
$$
Condition within a stationary slab of at least three rows, with Perron
vectors on its ends. Keep the vertical variables, all other links and
the neighboring rows fixed. One interior spatial link has density
proportional to the exponential of the sum of incident weighted half
traces. Each lies in $[-1,1]$ before weighting. The conditional density
is at least $e^{-2B}$ against Haar, independently of the volume and
the endpoint vectors. A simple face involving this edge once has Haar
mean zero and second moment $1/4$ in that variable by left and right
invariance and the four equivalent coordinates on the unit three-sphere.
Consequently for either polygon
$$
 \mathrm{Var}(W_f)\ge e^{-2B}/4,\qquad
 \mathbb E[(W_f(a)-W_f(0))^2]\ge e^{-2B}/4 .
$$
Indeed one may subtract any quantity independent of the chosen link
under this conditioning, including the other time value. Use row zero
as an interior row. The second expression is twice the difference of
connected correlations at zero and one step. These bounds do not
assume a gap.

Take two simple faces based at a common vertex with a private edge
each, and write $A,D$ for their based products. Their two-edge
conditional density is bounded below by $e^{-4B}$ even if another
term touches both edges. Under the comparison Haar law the products
are independent Haar. Averaging $ADA^{-1}$ over $A$ gives $W(D)I$.
Thus
$$
 \mathbb E[1-W(ADA^{-1}D^{-1})]\ge (3/4)e^{-4B}.
$$
This separates commuting transports from the full Wilson law with
an explicit local test. It does not determine that law.

### Exact uncoupled spatial check

When all spatial weights vanish the vacuum is constant and $\lambda_0=1$.
At each used edge convolution multiplies the fundamental matrix by
$b=Z'/Z\in(0,1)$. Pairing $x$ with $-x$ proves positivity of the
numerator. Distinct faces are orthogonal by a private edge. Thus
$$
 C_{fg}(ma)=\delta_{fg}\,b^{m|f|}/4,\qquad
 \mathbb E[(W_f(a)-W_f(0))^2]=(1-b^{|f|})/2 .
$$
For the same $t,a$ the hexagon to square ratio of **normalized one-step
correlations** is $b^2$. The corresponding energy ratio is $6/4$
in this limit alone. For the scalar Haar weight proportional to
$\sqrt{1-x^2}$, integration by parts gives
$\mu_j=(j-1)\mu_{j-2}/(j+2)$ for $j\ge2$. The program checks the
Taylor coefficients of $Z'/Z$ through degree 11, and the two-variable
Haar identities by a signed coordinate-axis rule exact through degree
two in each quaternion. This quadrature is insufficient for an
exponential weight.

## Adopted results

The geometry and the compact-group action template are established
methods. The comparison above supplies matching conventions, explicit
local tests, and an independently constructed small-volume implementation
on the same spatial and temporal observables. All tests are internal.
A choice of equal coefficients compares combinatorics at fixed parameters.
It does not calibrate physical areas or the propagation speed.

## Limits and pending checks

No preferred geometric weights, cell formation, microscopic gauge law,
positive-coupling dispersion, infinite-volume construction or continuum
limit is inferred. The cubic contraction constant and its momentum
results have not been transferred. No external review or priority claim
is implied.
