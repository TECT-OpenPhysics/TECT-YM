# Variance audit for a Wilson sheet

This companion to [Wilson time composition](wilson-sewing.md) proves
the one-step estimate used in (A). It gives a discrete conditional
averaging argument and two rational tests of the local density bounds.
It is an internal mathematical check. External review remains open.

## 1. Inputs and proof strategy

Use the row, sheet flip, normalized layer and endpoints of the main note.
Here l denotes the initial top vector, d the terminal one, and K and G
label the two coupling rectangles. All displayed decimal bounds are
rational numbers. Within the sheet, a gradient is taken in the unit
round metric on each copy of the three-sphere. A variance constant C
means Var(F) <= C times the integrated squared product gradient.

The proof first bounds this constant at fixed exterior. A derivative
in the current slice then measures the influence of the next slice.
Finally we average over the exterior using the odd symmetry. Sections
3 and 4 treat the large sizes. Section 5 includes the direct estimate
for all remaining periods and the lower bound on the winding norm.

## 2. The conditional sheet

To audit the endpoint reduction, add open time layers on the left
and right with coefficients of l and d respectively, starting and
ending with 1. At any fixed finite size and path, L_l^m 1 and L_d^m 1
converge in Haar L^2 to l<l,1> and d<d,1>. The strictly positive
continuous kernels are compact, positive semidefinite and have simple
Perron tops. This includes the rank-one temporal-zero endpoint. Products
with bounded insertions converge, and the limiting scalar common to
the numerator and denominator is positive. No uniform speed of
convergence or uniform lower bound on that scalar is used.

Now condition the finite extended integral on every link except the
x-directed links at x=0. In the given K kernel the time bonds couple
only identical link labels on adjacent slices. This is the ordinary
integral of unprojected K on physical functions, with no new choice
of link variables. In particular no fixed representatives of gauge
orbits are substituted. At a touching spatial face the two sheet
variables x,y have factor

    Re(x a y^(-1) b^(-1)) = x dot (b y a^(-1)),

in unit-quaternion notation with a,b fixed exterior links. This is
bilinear with an orthogonal coefficient. Inversion or cyclic change
of the word leaves the real trace fixed. The transverse grid gives
four incidences counting multiplicities. The temporal sides contribute
their original t coefficients. The two incident spatial halves at
a slice add to (s_left+s_right)/2, including a zero missing half.
Every simultaneous flip of this entire sheet history fixes its law
at fixed exterior. Both conditional odd means are exactly zero.

If one conditions the unextended path while
retaining arbitrary terminal eigenfunctions as if they were linear
fields, the spin law would lack a justification. The free
extensions remove this issue. Period one has self incidence, period
two has parallel bonds. Only simple transverse graphs are used in
the color argument. Conditioning on a cut or on a time boundary
fixes incident bonds, leaving linear fields bounded by the respective
sum of the missing caps. Zero fields and shortening of boundary
fields are included.

We need a variance estimate also on time subintervals or
rectangular subgraphs with arbitrary frozen neighboring spins.
They add linear fields with lengths at most the sums of the
missing bond caps. The estimate allows shortening these fields,
as in boundary interpolation. For each edge in time choose its
type K or G from the main note, padding a missing side with either type.
Write S_a,T_a for the two upper endpoints of type a. At a site
between types a,b set

    j_ab=(S_a+S_b)/2,    A_ab=4 j_ab+T_a+T_b <= 3.756.

These are caps, including possible frozen neighbors. A time
neighbor through type a has total cap at most max_d A_ad.
A spatial neighbor has the same type pair as the site.
All assertions about the interior graph below use simple
nearest-neighbor bonds. Periods one and two are handled
directly by the sheet bound in Section 5.

## 3. Independent bounds for the one-color marginal

### Local facts and the possible factor-of-two error

For normalized spherical Haar and a field vector h in R^4 the
partition function at x=|h|^2 is

    Z_s(x)=sum_(k>=0) c_k x^k,   c_k=1/(4^k k! (k+1)!).

For example the even moments of one coordinate follow by integration
of (1-u^2)^(1/2) on [-1,1]. Their successive ratio is
(2k+1)/(2k+4). Dividing by (2k)! gives this series.
Z_s'/Z_s is the weighted mean of 1/(4(k+2)) with weights c_k x^k.
Differentiating with respect to log x gives the covariance of an
increasing and a decreasing sequence, hence a nonpositive derivative.
With f=log Z_s, the vector-field Hessian is 2 f' I+4 f'' h h^T.
It is covariance by differentiation, positive semidefinite and bounded
above by 2 f'(0) I=I/4. This is separate from a functional constant.

We next prove a Poincare bound uniform in the field.
On the sphere write h along the pole, H=|h|, u=cos theta,
b=2 cot theta-H sin theta and use angular degree j on S^2.
On a mode j>=1 substitute sin(theta)^j exp(-c H u) into
D^2+bD-j(j+1)/sin(theta)^2. Dividing by the test function gives

    -j(j+2)+((2j+3)c-j) H u - c(1-c) H^2 sin(theta)^2.

Taking c=j/(2j+3) bounds the negative operator below by 3 via
the positive test-function identity. For a nonconstant radial
eigenmode differentiate the equation. On the derivative the operator
is D^2+bD+b'. The test sin(theta) exp(-c H u) gives the quotient
-3+(5c-2)H u-c(1-c) H^2 sin(theta)^2. Set c=2/5. The weighted
boundary terms vanish since regular degree j modes vanish to order
at least j, radial derivatives vanish at the poles and the density
contains sin(theta)^2. At fixed H the smooth weighted sphere has
the ordinary discrete elliptic mode decomposition. Removing the
constant yields the Poincare constant 1/3, including H=0.

### A polynomial proof for the entire field range

Suppose the free graph is bipartite, colored by parity of the sum
of the two transverse coordinates and time. White spins are conditionally
independent given the black spins. Integrating them gives the following
contribution to the black log density, in addition to its linear fields.

    sum_(w white) f(|b_w + sum_(i black) J_wi O_wi q_i|^2).

Here b_w is the field from frozen neighbors, q_i a unit quaternion,
J_wi the actual coupling and O_wi an orthogonal map. Holding all but
one black variable fixed leaves terms f(|b+J O q|^2). For a single
term, any affine function of the squared argument is a linear tilt
plus a constant. We need to bound the multiplicative change in density
when the affine part is removed. The table gives a bond cap j, a cap H
on the remaining field, a tangent fraction and a proposed ratio R.

| edge | cap j on J | cap H on h | tangent fraction | R |
|---|---:|---:|---:|---:|
| tK | 1.3 | 2.456 | .455 | 1.0541 |
| tG | .4 | 3.278 | .485 | 1.007 |
| sKK | .289 | 3.467 | .490 | 1.0039 |
| sKG | .4945 | 3.1835 | .480 | 1.0105 |
| sGG | .7 | 2.9 | .475 | 1.0192 |

For a time edge of type a the background cap is max_d A_ad-T_a.
For a spatial edge it is A_ab-j_ab. Subtract the designated
bond cap from the sum of caps, regardless of its actual strength.

The labels t and s refer to temporal and spatial incidences. The
candidate cap concerns a single white neighbor of the black site.
The argument is affine on the
unit sphere. For J<=j, h=|b|<=H, put A=H-j and a=max(0,h-j).
All five rows have H>j. The argument lies between

    L=a^2,   U=(a+2j)^2,   0<=a<=A.

We certify the five multiplicative caps above without
subdividing this range. Replace Z_s temporarily by the degree
ten polynomial P with the same initial coefficients. For
0<=x<=16, P>=1 and

    P(x)<=Z_s(x)<=P(x)(1+delta),
    delta = 4^11/(11! 12!) / (1-4/(12*13)).

All omitted terms are positive and consecutive ratios decrease.
Log P remains concave: the same weighted ratio sequence ends
with a zero at degree ten. Use the secant of log P as the
affine part. This is allowed even though it differs from the
secant of f. At X=L+t(U-L) use the corresponding tangent
fraction t in the table. For Y=L,U the tangent
excess at Y is

    g_Y = log(P(X)/P(Y)) + (Y-X) P'(X)/P(X).

Concavity bounds the whole residual between zero and
max_Y g_Y + log(1+delta). No polynomial approximation of a
probability law is made in the transfer.

The independent test proves that each g_Y is increasing in a.
Write X0=P(X), X1=P'(X), X2=P''(X), Y0=P(Y), Y1=P'(Y).
After multiplying the derivative by the positive X0^2 Y0 one
gets the polynomial

    N=Y' (X1 Y0-Y1 X0) X0 + (Y-X) X' (X2 X0-X1^2) Y0.           (B)

Let b be the actual degree of N. All coefficients of

    (1+u)^b N(A u/(1+u))

are strictly positive for both endpoint polynomials in each of
the five rows, checked over the rationals. This proves the sign
on [0,A) and at A by the leading coefficient. At the sole worst
endpoint a=A the logarithms are enclosed using

    w=(x-1)/(x+1),
    log x = 2 sum_(k=0..11) w^(2k+1)/(2k+1) + remainder,
    |remainder| <= 2 |w|^25/(25(1-w^2)).

The ten upper bounds satisfy g_Y < log(R/(1+delta)). The
smallest certified lower margin exceeds .00023. This checks
the required density range without any subdivision.

### Second test using enlarged intervals

For a separate rational check, partition [0,H-j] into 256 equal
closed cells [l,r]. Enlarge the argument interval of each cell to
[u,v]=[l^2,(r+2j)^2]. This includes the low-field case h<=j in
the first cell. For X=u+t(v-u), the tangent to f lies above f.
The tangent minus the secant is affine, so it suffices to check
both Y=u,v against

    log(Z_s(X)/Z_s(Y)) + (Y-X) f'(X) <= log R.

For the true slope use the enclosure

    P'(X)/(P(X)+delta) <= f'(X)
      <= [sum_(k=0..10) c_k X^k/(4(k+2))] / P(X).

The right end retains the degree ten weighted term, since
omitting smaller tail ratios can only increase the mean.
Use the lower slope on the left and upper slope on the right.
The logarithmic check passes at both endpoints of each
cell. Moving the tK tangent to the midpoint fails the proposed
cap test. This hostile case rejects that altered certificate
only.

### Mixed rows

A multiplicative range ratio R costs R, without squaring,
in a Poincare comparison. Minimize variance over constants
and compare the two gradient measures with the inverse lower
density. Thus p_i=R_ta R_tb R_sab^4 / 3, padding missing bonds by their caps. For distinct
black sites the mixed derivative matrix has entry bound

    b_ij=(1/4) sum_w J_iw J_jw,     b_ii=0,

from the vector-field Hessian. The bound uses the same
white neighbor w and both incidences. A diagonal return
is already accounted for in the single-site tilt. For a site
between steps a,b enumerate the two previous and two following
step labels including a,b. For each of the six possible exits,
delete the reverse direction from the next star before summing.
This gives 16 words over K and G,
including configurations with both types of neighbors. In each word
the middle letters a,b designate the two time bonds at the site.
For each exit multiply its cap by the total remaining cap at its
neighbor. One quarter of the sum bounds the mixed derivative row.
The local constant p_i and this row bound must use the same word.

The largest weighted load p_i sum_j b_ij is at KGKK and KKGK
in this four-letter convention, below .997. Each p_i<=.38.
Using independent maxima for p and the row sum, or permitting
an immediate return, makes the numerical contraction test fail.
Deleting sites only decreases the three-vertex sum. Use the
same original incident bounds for the frozen linear fields.

## 4. A discrete proof of the global variance estimate

Here the audit uses a discrete average of conditional projections
and the best finite Poincare constant. This avoids differentiating
a continuous heat-bath semigroup or passing to its long-time limit.

On the black marginal let E_i average just site i conditionally,
m the number of black sites, d=1/m, J=d sum_i E_i. If m=0
only the independent conditional white estimate is needed. For a
smooth F let a_i=||grad_i F||_2 and b_j=||grad_j JF||_2.
For i different from j the derivative of E_i is the conditional
mean of the derivative plus covariance with the score at j.
The conditional root variance of F is bounded by sqrt(p_i)
times its conditional gradient norm in i. For the derivative
of the log density in a fixed unit tangent at j the conditional
root variance is at most sqrt(p_i) b_ij, using the mixed bound.
The maximizing unit vector may be selected at the other fixed
variables, independently of the integrated site. Jensen for the
direct derivative and the triangle inequality yield

    b_j <= (1-d) a_j + d sum_(i!=j) b_ij p_i a_i
         = sum_i H_ji p_i a_i.

This uses b_j for the new gradient and b_ij for the influence.
The diagonal of H is (1-d)/p_j and the off-diagonal is d b_ij.
The matrix is symmetric, nonnegative, and its row sums against
p are <=q=1-.003d. Weighted Cauchy-Schwarz first in each row
and then symmetry prove

    E(JF) <= q^2 E(F),    E(F)=sum_i p_i a_i^2.

This is the finite weighted scan_gradient theorem in the
[Lean file](../checks/WilsonSewingAudit.lean). In particular the p factors are on the input index
of the influence term. There is no unweighted maximum of p
multiplied into a worst row of another type.

For any self-adjoint Markov average J of such orthogonal
projections there is an exact identity

    Var(F)-Var(JF)
      = 2 <F,(I-J)F> - ||(I-J)F||^2 <= 2 d E(F).

Indeed <F,(I-E_i)F> is the mean conditional variance in i.
Let C_b be the supremum of Var(F)/E(F) at this fixed graph
and fields over nonconstant smooth F. It is finite by density
comparison on the compact finite product, since p_i>0.
Conditional averaging preserves smoothness. By the preceding
identity and the estimated energy of JF,

    C_b <= 2d + (1-.003d)^2 C_b,
    .38 C_b <= .38 * 2 / (.003 (2-.003)) < 127.

Since every p_i is at most .38, the unweighted black constant is at most 127.

### Lift to both colors

Use total variance given the black sites. White spins are
conditionally independent linear tilts, so the conditional
term costs at most one third of the white gradient energy.
For a simultaneous unit black tangent v the score is a sum
of conditionally independent white linear forms with coefficient
vectors sum_i J_wi O_wi v_i. Its conditional variance is at most
3.756^2/4. Take the l^2 norm of the vector of lengths using
the row and column caps of the nonnegative bond matrix.
Conditional Cauchy-Schwarz with F bounds the covariance part
of the gradient by 3.756/sqrt(12) times the conditional white
gradient norm. Combine it with the direct conditional derivative
in the black directions. Squaring the combined bound by
Cauchy-Schwarz on two components gives the full constant

    1/3 + 127 (1+3.756^2/12) <= 300.

This calculation includes the conditional fluctuation of F.
Dropping that term would be invalid even for a single white spin.

### Odd periodic sizes

In one transverse direction of odd length a closing bond joins
equal colors. Both offending wraps must be dealt with. For each
choice of a row and a column condition on their union for every
time. Its complement is an open transverse rectangle with the
same conditional caps. The cross-cut bonds are entirely spatial.
For a unit cut tangent the score as a function of the interior
has gradient norm <=4(.7)<3 since the crossing matrix has that
row and column bound. Cut-only contributions have zero covariance.
By the full conditional estimate the score variance is <=300*3^2.
Applying the interior Poincare bound also to F gives for the
conditional projection H_b the energy comparison

    ||grad H_b F||_2^2 <= (1+(3*300)^2) ||grad F||_2^2.

This estimate alone would fail. For H the average over translated
cuts, at each specific site only 2N-1 of the N^2 cuts give a
nonzero derivative. Jensen on that subset, followed by summing
over the sites, yields the factor (2N-1)/N^2 exactly once. Thus
the energy of HF is <= half the original for N>=4(1+(3*300)^2).

At that fixed size let C_all be the best unweighted constant,
finite by the same compactness comparison. The projection
identity now gives

    Var(F)-Var(HF) <= 2*300 ||grad F||_2^2,
    C_all <= 600 + C_all/2.

Hence C_all<=1200. No limit is taken using the crude initial
constant. Even N>=4 already has the bipartite estimate. All
these arguments allow arbitrary temporal length, including a
single interior time. The test code checks both the failure
of naive odd coloring and the translated cut incidences.

## 5. Time propagation and actual marginal normalization

Use the frozen exterior with the free extensions of Section 2.
For a step from X to Y condition the entire future, including Y,
on X. For u(X)=E[g(Y)|X] differentiation in any unit tangent v
gives the covariance with the score t sum_e v_e dot Y_e.
Centering this score subtracts a constant in the future variables.
Its squared gradient norm there is <=t^2. In particular there
is no factor equal to the number of sheet links. By the future
variance estimate for C=1200,

    |grad u(X)|^2 <= C t^2 Var(g(Y)|X).

Taking expectation and applying the whole-history variance bound
to u(X) gives w<=C^2 t^2(V-w) with w=Var(u), V=Var(g).
The subtraction is the law of total variance. Replacing V-w
by V before absorption would lose the strict contraction.
This yields w <= (2433600/2433601) V at the worst t.
Duality and density give a centered L^2 estimate for arbitrary
row functions. It holds for every frozen exterior and for
prescribed end fields. Under end fields one must center, since
sheet symmetry may then be lost.

On the extended open path, odd functions have zero conditional
mean at fixed exterior. Taking the exterior expectation of the
conditional covariance and applying Cauchy-Schwarz gives the
same one-step bound in the true adjacent marginal norms.
The convergence in Section 2 applies to the two squared norms
and to the inserted product, so this passes to Perron endpoints.
There is no remaining covariance of the conditional means.
A sheet-even observable can retain a common exterior bit even
under conditionally independent sheet spins. This shows exactly
why the argument cannot claim decay in the entire even complement.

### Direct check of the denominator and directions

Write L_i(x,y) for the positive symmetric one-step kernel.
For a cut at i let u_i be the unnormalized left message with
u_0=l and v_i the right message with v_n=d. Then
u_(i+1)=L_i u_i and v_i=L_i v_(i+1). The joint density of
the two neighboring rows is

    u_i(x) L_i(x,y) v_(i+1)(y) / Z.

Integrating in either order gives u_i v_i/Z and
u_(i+1) v_(i+1)/Z. In particular the backward test operator
is B_i g=L_i(v_(i+1) g)/v_i. Its adjoint in the two marginal
spaces is B_i^* f=L_i(u_i f)/u_(i+1). The indexing of both
messages is forced by the joint density. Evenness and gauge
invariance of the messages imply the required intertwinings.
The path is Markov by its nearest-slice factorization. The
odd norm estimate therefore multiplies, proving (A) for the
sizes treated so far. Complex functions follow by applying
the real operator estimate to both parts.

For a remaining small graph, at fixed output compare the two
kernel values at inputs y and Sy. The absolute difference divided by the sum
is bounded by tanh(t times sheet size) because their log ratio
has absolute value <=2t times that size. More explicitly use
|k-k'|/(k+k')=tanh(|log k-log k'|/2). Pair the odd input against
these values, retain the even right message and apply conditional
Jensen. This is a contraction between the very same marginals.
It covers N=1,2 and the remaining odd sizes. At t=0 the odd
factor is zero. At n=0 Cauchy-Schwarz gives the identity bound.
The resulting common rate is exactly

    max(1560/sqrt(2433601), tanh(1.3 * 3240004^2)) < 1.

This symbolic maximum is practically indistinguishable from one
in standard floating point. Its role here is to prove strict contraction.

### Endpoint lower norm by an open-time cut

On the finite open extension insert the site gauge projection P
on every layer, which is legitimate since the end vectors 1
and the insertion are gauge invariant. Expanding P gives the
time links of the open integral. Spatial half multipliers add
on each slice, including single halves at the ends. Every
coefficient is nonnegative and the same in all x slices.

Read the integral in x only for this equal-time computation.
The transverse graph now has an open edge in the original time
direction at each actual time step and periodic y,z. Pairing
the x-crossing plaquettes yields the corresponding one-link
convolutions. If a coefficient is b, the expansion of
exp(b Tr(U)/2) in tensor powers of the fundamental has terms
(b/2)^j/j! with trace norm contribution b^j/j!. Thus the tensor
product is positive trace class, also at b=0. The within-slice
half multipliers preserve positivity by sandwiching. Call this
operator G_x. It commutes with the transverse gauge action U(g).
Inserting the adjoint character of the straight winding replaces
the transverse gauge average by

    R=integral U(g) tensor Ad(g_v) dg

at the marked transverse site v. Indeed each crossing contraction
has word X_e g_end Y_e^(-1) g_start^(-1), and the trace of the
successive adjoint matrices is the character of the ordered x
holonomy. The last slice closes the indices even at period one.
R is an orthogonal projection commuting with G_x tensor 1.
The adjoint numerator is a positive scalar times the nonnegative
trace of [R(G_x tensor 1)]^N. Uniform convergence of the finite
tensor-power kernels and absolute trace-norm summability justify
the diagonal integral for the small periods as well.

Pass to the Perron limit in the original time direction as in
Section 2. By 4 W^2=1+chi_adj, each c_i=||W||_(pi_i) lies in
[1/2,1]. This uses the same endpoint law as the two-row estimate.

Consequently the forward norm in boundary units has local price
<=r_* c_i/c_(i+1). The telescoped cap is 2 with no excess
factor in the normalized response, as in Section 4 of the main note.
For tau=sum a_i, 0<a_i<=a_max, (A) gives the original time
rate -log(r_*)/a_max. Long separation requires tau tending to
infinity. A count of steps at decreasing spacings alone is
insufficient.
