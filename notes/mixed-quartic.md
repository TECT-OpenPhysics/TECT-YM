# The sign of the mixed Wilson quartic from two adjacent cubes

## 1. Statement

The [preceding audit](https://github.com/TECT-OpenPhysics/TECT-YM/commit/7ca289bac571aca662c696d41ded7b077557f159)
left open the sign of the coefficient of $p_i^2p_j^2$ for an
arbitrarily small shared-link contribution. We obtain a strict
negative sign throughout the same open-at-zero box, with no
condition on the ratio of the two couplings. The key comparison
is between an extended surface and the logarithm of a physical
rate. Their contributions at spatial degree eight have opposite
signs and different magnitudes.

Use the four-dimensional Euclidean SU(2) Wilson model with dynamical
links, periodic cubic spatial period $N\ge5$, two-sided stationary
time and reflection $n\mapsto-n$. The row is the complete gauge
invariant subspace of product probability Haar space, without gauge
fixing or a spin cutoff. Let $P_f$ be the spatial fundamental half
trace, $M=\exp(s\sum_f P_f/2)$ and $K=M A_t M$ with normalized
one-link factors proportional to $\exp(tX\cdot Y)$ on unit
quaternions in $A_t$. Center at the Haar-unit Perron vector and
use $K/\lambda_0(K)$. Take

$$
 0<s\le 2^{-62},\qquad 0<t\le 13/10,\qquad a,\ell>0
$$

fixed. Time is $\tau=na$, physical momentum is $p/\ell$ and $p$ is
dimensionless. With $k=I_2(t)/I_1(t)$, $x=k^2$, $j=I_3(t)/I_1(t)$
from the modified Bessel functions, write

$$
 C_2=3\left(\frac{x}{4(1-x)}+\frac{3xj}{4(1-xj)}
                          -\frac{x^2}{1-x^2}\right),\quad
 \alpha=C_2s^2/12,\quad \beta=s^4/256,\quad w=\beta^2=s^8/65536.
$$

The new reference parameters are

$$
 \beta_8=\beta(1-5s^2/12+5s^4/48),\quad
 B_c=\beta_8+8w,\quad G=12(\alpha+B_c),\quad h=\alpha/(\alpha+B_c).
$$

Write the leading centered energy near the origin as

$$
 a[E_1(p)-E_1(0)]=D|p|^2/2+
 L_a\sum_i p_i^4 + C_{\rm mix}\sum_{i<j}p_i^2p_j^2+O(|p|^6).
$$

Here $L_a$ is the axial fourth coefficient, and $C_{\rm mix}=3L_d-L_a$
with $L_d$ the fourth coefficient on a **unit** body diagonal.
Equivalently $C_{\rm mix}=\partial_1^2\partial_2^2(aE_1)(0)/4$.
We prove

$$
 \boxed{\left|-C_{\rm mix}-
    \left[\frac{\alpha}{9}(1-2h/3)+w\right]\right|
        <10^{-5}(\alpha+w).}                                      \tag{1}
$$

In particular $C_{\rm mix}<-\alpha/28-99999w/100000<0$.
The physical coefficient is $\ell^4 C_{\rm mix}/a$. The margin
is volume uniform and depends on the couplings. It need not stay
positive in magnitude when the couplings vanish.

The same estimate holds for finite shortest-lift coefficients.
The previous physical grid limit and the infinite-volume statement
are discussed in Section 6. This is an internal analytic extension
with the following shared inputs from the preceding edition.

* The momentum and curvature audits give the divided three-dimensional
  graph $B_N(p)$ on full square trace coordinates. On the grids
  its roots times $k^4$ are the physical upper centered rates after
  Perron normalization. At zero write $r$ for the symmetric root,
  $\gamma$ for its split from the doublet, and $r_2,r_4$ for the
  quadratic and fourth coefficients of its continuation on a unit
  ray. We use $t^2/50\le C_2\le t^2/4$ and the shared-link symbol
  from those audits.
* We use the absolute row Cauchy and support estimates of the
  curvature audit, Sections 1 and 2, including even continuation
  on $|t|\le1/4$. In the divided continuation at zero the graph
  is four times the Hessian in individual half-trace couplings
  of the single-row log partition function. This follows from
  the square compression of the normalized spatial derivative,
  as in the characteristic and Haar audit, Section 3.
* We use the latter audit's physical determinant and full
  left-right feedback in Section 2, and its convergence of four
  derivatives and physical differences in Section 5. The analytic
  endpoint computes Taylor coefficients only. The physical
  coupling remains strictly positive.

## 2. Binary surfaces through ten face occurrences

Spatial order eight in a graph entry has eight insertions and two
exterior faces. Flipping a single link on the whole time path
conjugates the spatial multipliers by the incident signs. The
stationary coordinates, tangent and unique graph transform with
the two exterior signs. Consequently the faces of odd multiplicity
form a closed binary two-chain. At orders up to ten in the graph
there are at most twelve occurrences. Projecting onto each coordinate
plane, a closed binary two-chain projects to zero or an entire
plane. The latter needs $N^2\ge25$ faces. Thus each projected
column contains an even number of parallel faces. Odd graph
orders through nine vanish.

For **at most ten occurrences** the odd set is empty, the boundary
of a unit cube, or the boundary of two cubes sharing one face
(a box of dimensions $2,1,1$). Here is a proof including the seams.

If one normal is absent and the set is nonempty, the boundary
equations propagate every remaining strip through all $N$ layers
parallel to that missing axis. The transverse cycle needs at least
three strips, too many faces. Otherwise let $a_1\ge a_2\ge a_3$
be the three positive even counts. The largest group occupies at
most $a_1/2$ projected columns. In one layer each of its faces has
at most $a_1/2-1$ parallel neighbors. Each transverse face can supply
at most two edges to the exposed parallel boundary, so

$$
 a_1(4-(a_1/2-1))\le 2(a_2+a_3).
$$

Only $(2,2,2)$ and $(4,4,2)$ survive. For two faces of each
normal, the parallel copies must meet the same four distinct
transverse faces along their corresponding edges. They are one
step apart and form a cube with those faces.

For $(4,4,2)$ the inequality is saturated. Choose the first
normal as axis 1. The four parallel faces occupy two columns and
form one adjacent pair in each of two layers, with identical
projections. Each layer has a six-edge rectangular perimeter.
Each of the six transverse faces must match two exposed edges.
These edges have the same projection and occur on consecutive
layers. Thus the layers are one step apart and each transverse
face is exactly the connector of the corresponding pair of
edges. This is the asserted box. No choice of periodic seam
changes a one-step connector or identifies the ends of a two-step
side for $N\ge5$.

Accordingly the possible multiplicities at order eight are five
pairs, one cube plus two pairs, or the ten distinct box faces.
Pairs may coincide with each other or with odd faces. The marked
support rule retains only link-connected contributions, with the
output supported on the marked union. At positive $t$ we will
bound the entire change of coefficients, including repeated
insertions, without assuming single-time independence.

## 3. Haar evaluation at the divided endpoint

Normalize each exponential by its own Haar integral $z(s_f)$.
Every coefficient of positive degree of $\exp(s_f P_f)/z(s_f)$ has zero
conditional mean over any one private link. A nonempty all-even
term through degree ten uses at most five distinct faces.
If none has a private link, there must be exactly five and
each face must meet each of the other four along different edges.
Take the two faces meeting opposite edges of the first one.
Their extensions outside the first square lie on opposite sides
or in separate perpendicular planes, so they cannot share an
edge, even across a periodic seam at $N\ge5$. This excludes that case.
For the cube plus two pairs, any exterior face can share at most one
edge with a unit cube skeleton. Indeed two such edges would force
the unit face into the cube boundary. It can share at most one
more with another exterior face, leaving a private link.
Thus only insertions on the same cube survive in that case.

The normalized integral starts with degree six. Its logarithm
has the same nonconstant terms through degree ten. The removed
single-face logarithms contribute only equal-face entries of the
Hessian. These and all equal-face entries at homogeneous couplings
are momentum-independent scalars by symmetry.

For one half trace, Haar moments are
$\mathbb E P^{2m}=\binom{2m}{m}/[(m+1)4^m]$, by the first
coordinate on the unit three-sphere. The coefficient along $P$
of the normalized single-face factor is

$$
 f(y)=\frac{\mathbb E[P e^{yP}]}{\mathbb E[P^2]\,z(y)}
      =y-y^3/24+y^5/384+O(y^7).
$$

On a cube at these orders at most two faces have higher odd
powers. Each shares an edge with a face that occurs once. Integration
on this edge kills every nonfundamental representation of the
higher face by Haar orthogonality. Thus even for adjacent tripled
faces only the fundamental projections are used. A closed
oriented box surface with $v$ vertices, $e$ links and $m$ faces
of linear half traces has integral $2^{v-e-m}$. On each edge
the two opposite fundamental entries contract with a factor
$1/2$. All corner indices at a vertex form one cycle, leaving
one free two-valued index, including at the subdivision vertices
of a long side. The cube has counts $(8,12,6)$ and the larger
box has $(12,20,10)$.

The mixed log partition terms through total degree ten therefore
come from $2^{-10}\prod_{f\in C}f(s_f)$ per cube and
$2^{-18}\prod_{f\in T}s_f$ per two-cube box, truncated at that
degree. Differentiate at two **distinct** faces before setting
all variables equal and multiply by four to convert to full
traces. For a common cube the answer is
$4\cdot2^{-10} f'(s)^2 f(s)^4$ through degree eight.
The single fifth power carries multiplicity $2\cdot5+4=14$.
The two cubic powers carry multiplicity $9+8\cdot3+6=39$.
Thus $14/384+39/24^2=5/48$, giving exactly $\beta_8$.
For a common two-cube box the answer is
$4\cdot2^{-18}s^8=w$. These are coefficients per unordered
geometric surface and fixed ordered exterior pair. There is no
additional factor two for the choice of a first cube.

## 4. The extra surface and the small denominator

Let $J$ join distinct unit faces sharing a link and $U$ join
distinct faces of a common cube, with multiplicities. In the
face-center convention put $d_i=2\cos(p_i/2)$. The symbols are

$$
 U=dd^T-2I,\qquad J_{ii}=2\sum_{j\ne i}\cos p_j,\qquad
 J_{ij}=d_i d_j\quad (i\ne j).
$$

For the two-cube surface the distinct-face incidence matrix is

$$
 V=U^2-10I.                                                     \tag{2}
$$

Indeed a two-step walk from $f$ to $g\ne f$ with different cubes
uses their common internal face. It counts a box with the two
exterior faces in different halves exactly once. With the same
cube at both steps the intermediate face is any of its other
four faces. Attaching a second cube across that face gives exactly
the boxes with $f,g$ in the same half. The diagonal has ten
return paths which must be removed. The row sum becomes 90.
The displacement of a path has max norm at most two, strictly
below $N/2$ even for $N=5$. Thus the polynomial identity also
holds for the continuous shortest-lift symbols, without wrapping
a fourth derivative across a seam.

Use the following reference and remainder, absorbing all equal-face
entries in the scalar $g$:

$$
 B=gI+\alpha J+\beta_8 U+wV+Y
  =gI+\alpha J+B_c U+w\,W+Y,\qquad
 W=V-8U=10I+(d^Td-12)dd^T .
$$

At zero $W=10I$, hence the reference split is $G$.
For $u=(1,1,1)^T/\sqrt3$ and $Q=I-uu^T$, the order-two term
of $W$ is $-12|p|^2uu^T$. In particular it has no off-block
coupling. Since both $d^Td$ and $(u^Td)^2$ start with $12-|p|^2$
and the quartic in $d^Td$ is $\sum p_i^4/12$, we have

$$
 u^TWu=10-12|p|^2+|p|^4+\sum_i p_i^4+O(|p|^6).
$$

For clarity, write $A,C$ for the quadratic and fourth Taylor
matrices. The simple root has
$r_2=u^TAu$, $r_4=u^TCu+u^TAQAu/\gamma$.
On the axis this last numerator is $2RS/9$ for the quadratic
row and column contrasts between the first and a transverse
label. At the reference $R=S=(\alpha-3B_c)/2$. On the diagonal
both vanish by permutation symmetry. For $\alpha J+B_c U$
alone the axial and diagonal fourth rates divided by $G$ are

$$
 (12-12h+32h^2/3)/1728,\qquad (4+4h/3)/1728
$$

by the preceding audit's two cosine sums with $\beta_c$ replaced
by $B_c$. The added $wW$ changes neither contrast nor split.
Consequently the reference values, with $m=3r_{4,d}-r_{4,a}$, are

$$
 r_{2,*}=-4\alpha/3-\beta_8-20w,\qquad
 m_*=\frac{\alpha}{9}(1-2h/3)+2w.                              \tag{3}
$$

This uses the whole doublet. Replacing the product of two
contrasts by a square in the true graph would require extra
symmetry. Neglecting the $8w$ in the split would also change
the feedback at the order under test.

## 5. Why the next orders cannot dominate

Let $A_0=28/251$, $R_*=2^{-17}$ and $q=s/R_*\le2^{-45}$.
Use maximum absolute row sums over all faces with weight
$\max(1,\|\delta\|_\infty^4)$ on face-center displacements.
Shortest lifts split each tie equally and independently. The
inherited unweighted coefficient bound is $A_0 R_*^{-j}$ and
the range at order $j$ is at most $j+1$. Simply starting the
tail at ten gives a bound greater than $10^{21}w$ at the upper
spatial coupling. We need one more estimate, **without** having
to classify the next order exactly.

### Degree ten at the divided endpoint

Take the degree-twelve part of the single-row log partition
function before its two derivatives. We need only monomials
with at least two distinct faces. Remove the single-face
logarithms as before and call the remaining normalized integral
$1+Z$. Every positive-degree coefficient of a single normalized
exponential is bounded in absolute value by one pointwise. To see this, the constant and
linear terms are bounded by one. In the division recurrence at
degree $m\ge2$ the cost is at most
$1/m!+\sum_{k=1}^{\lfloor m/2\rfloor}1/(4(2k)!)<1$
since $\mathbb E P^{2k}\le1/4$. Thus each individual monomial of
$Z$ has coefficient of modulus at most one. It starts at degree
six with the cube terms of coefficient $2^{-10}$. At degree
twelve $\log(1+Z)$ costs at most $1+\binom{12}{6}2^{-20}/2<2$
per monomial, accounting also for $-Z^2/2$. Labeling occurrences
only overcounts decompositions.

A nonzero log monomial has link-connected support. Otherwise
deleting unused couplings makes the Haar integral a product
and its logarithm additive. For a fixed output face and $m$
distinct faces, the number of connected sets is at most
$48^{m-1}$. A rooted ordered spanning tree has at most
$4^{m-1}$ shapes by its balanced walk, and each successive face
has at most twelve choices across four links. The positive
multiplicities summing to twelve have $\binom{11}{m-1}$ choices.
Summing gives $49^{11}$. For a fixed first derivative the sum of
second derivative multiplicities over input faces is at most
$12\cdot11$. The weighted degree-ten endpoint contribution is
therefore bounded by

$$
 T_0=4\cdot12\cdot11\cdot2\cdot49^{11}\cdot11^4 s^{10}.
$$

This rooted count is independent of volume, including for
clusters that wind. It is applied to the endpoint covariance
only, with no independence assumption on the physical path.

### Positive time and the tail

For $j=4,6,8,10$ the full change from the endpoint is bounded
by $128t^2 A_0R_*^{-j}$ before weighting. On $t\le1/8$ use
even analytic continuation on $|t|\le1/4$ and the geometric
factor $16t^2/(1-16t^2)$. Above $1/8$ use two separate bounds.
The quadratic shared-link coefficient already has its positive
time value. Odd order eleven vanishes as well, since thirteen
occurrences still project below $N^2$. Thus

$$
 |Y|_4\le T_0+128t^2 A_0\sum_{j=4,6,8,10}(j+1)^4q^j+
                   \frac{A_0 13^4 q^{12}}{1-2q}
       <\delta(\alpha+w),\qquad \delta=13\cdot10^{-6}.          \tag{4}
$$

Here the sum is over the four listed even indices and
$(14/13)^4<2$. Divide the time term by $t^2s^2/600\le\alpha$
and the other terms by $w$. These ratios are increasing in $s$.
At $s=2^{-62}$ the time ratio is below $10^{-10}$, the endpoint
ratio below $1.87\cdot10^{-7}$ and the last tail ratio below
$1.187\cdot10^{-5}$. These tests are rational.

### Restoring the true split

Set $e=\delta(\alpha+w)/G\le\delta/11$, since
$\beta_8\ge0.99\beta$ and $w\le\beta$. At zero permutation
symmetry gives $|\gamma-G|\le2eG$. The error in the unit
quadratic coefficient is at most $eG/2$ by reflection averaging.
The two axial contrast errors are at most $eG$ and $3eG/2$
respectively. The reference contrasts are bounded by $G/8$.
The feedback and the direct fourth moment together therefore
give

$$
 |r_{4,a}-r_{4,a,*}|/G
 \le e/24+\frac{2}{9}\frac{5e/16+3e^2/2+2e/64}{1-2e}<e/8 .
$$

The $2e/64$ term is the cost of using the actual denominator.
On the diagonal the fourth sign average costs at most $7/3$
times the weight by expanding the fourth power. Both contrasts
vanish. Hence the diagonal error is at most $7eG/72<eG/8$.
It follows that $|m-m_*|<\delta(\alpha+w)/2$.

## 6. Logarithm, sign and physical limit

The true rate is $k^4 r(p)$, an eigenvalue of $K/\lambda_0(K)$.
Taking the energy difference cancels $k^4$. For unit directions
the log contributes $r_2^2/(2r^2)$ at fourth order. Thus

$$
 -C_{\rm mix}=m/r-r_2^2/r^2 .                                  \tag{5}
$$

In particular the $2w$ in (3) competes with **one** $w$ at
vanishing shared fraction. Dropping the extended surface would
give the wrong sign in the divided endpoint test.

For explicit margins put $\eta=10^{-27}$. The graph starts at
identity with zero linear term, so $|r-1|\le A_0q^2/(1-q)<\eta$.
Using (3) and (4),

$$
 |r_2+\beta|\le2\alpha+10^{-30}\beta,\qquad
 |r_2^2-w|<\eta(\alpha+w).
$$

Indeed $5s^2/12+(20+\delta/2)\beta<10^{-30}$, and multiplication
by $|r_2-\beta|\le3(\alpha+\beta)$ costs at most
$(6\alpha+9\beta+3\cdot10^{-30})(\alpha+w)$, using
$\alpha\le t^2s^2/48$. Since $m_*\le2(\alpha+w)$, the total
error of (5) relative to $m_*-w$, divided by $\alpha+w$, is below

$$
 \frac{\delta}{2(1-\eta)}+\frac{2\eta}{1-\eta}
                 +\frac{4\eta}{(1-\eta)^2}<10^{-5}.
$$

This proves (1). The stated sign margin follows because $1-2h/3\ge1/3$ and $1/27-10^{-5}>1/28$.
All error inequalities have slack independent of period. At fixed
couplings the previous fourth weighted stabilization applies to
the full graph, and the physical-grid combination with weights
$(28,-39,12,-1)$ on $0,p,2p,3p$ divided by $72|p|^4$ for
dimensionless energies recovers the axis and diagonal limits.
It follows that the same strict bound holds for the limiting
physical dispersion. No freely chosen off-grid interpolation
is needed.

The earlier all-direction bounds, strict axial contrast, positive
effective mass, global fixed-spacing gap, sharp Gaussian distance
and centered $15/16$ contraction retain their original hypotheses.
The result is about the angular shape near zero at fixed spacings.
There is no microscopic TECT derivation, change of regulator,
relativistic identification or continuum mass-gap inference.

## 7. Scope of the checks

The rational controls differentiate the six Haar series, enumerate
the two-cube boundaries with seams at periods five to seven and
compare their incidence rows with (2). They reconstruct the Taylor
matrices from actual center displacements and check the competing
scales and error constants. Six Lean declarations check algebra
including the projection, multiplicities and sign implication.
They do not formalize the infinite-dimensional graph estimates,
the general surface classification or the limiting transfer.
Independent mathematical review of the extension remains open.
