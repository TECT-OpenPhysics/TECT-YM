# Reproducing the public checks

## Python

From the repository root, run all eighty-five commands. They were tested with
CPython 3.12.9. The scripts use the standard library, write no result
files and exit unsuccessfully on an inconsistency.

```sh
python -B checks/historical_examples.py
python -B checks/wilson_audit.py
python -B checks/even_plaquette.py
python -B checks/centered_audit.py
python -B checks/plaquette_limit.py
python -B checks/zero_momentum.py
python -B checks/fluctuation_audit.py
python -B checks/plaquette_band.py
python -B checks/band_audit.py
python -B checks/plane_splitting.py
python -B checks/splitting_audit.py
python -B checks/momentum_band.py
python -B checks/momentum_audit.py
python -B checks/curvature.py
python -B checks/curvature_audit.py
python -B checks/global_minimum.py
python -B checks/global_audit.py
python -B checks/joint_limit.py
python -B checks/joint_audit.py
python -B checks/spatial_kernel.py
python -B checks/spatial_audit.py
python -B checks/gaussian_window.py
python -B checks/gaussian_audit.py
python -B checks/quartic_dispersion.py
python -B checks/quartic_audit.py
python -B checks/mixed_quartic.py
python -B checks/mixed_audit.py
python -B checks/two_axis.py
python -B checks/two_axis_audit.py
python -B checks/double_seam.py
python -B checks/seam_audit.py
python -B checks/near_seam.py
python -B checks/near_audit.py
python -B checks/thin_axis.py
python -B checks/plane_audit.py
python -B checks/three_axis.py
python -B checks/cube_audit.py
python -B checks/third_axis.py
python -B checks/marginal_audit.py
python -B checks/shifted_cost.py
python -B checks/triple_rate.py
python -B checks/triple_audit.py
python -B checks/triple_radius.py
python -B checks/radius_audit.py
python -B checks/q2_equality.py
python -B checks/q2_audit.py
python -B checks/common_seam.py
python -B checks/common_audit.py
python -B checks/pi_strip.py
python -B checks/strip_audit.py
python -B checks/all_common.py
python -B checks/all_audit.py
python -B checks/fixed_infimum.py
python -B checks/fixed_audit.py
python -B checks/first_shift.py
python -B checks/shift_audit.py
python -B checks/coupling_ray.py
python -B checks/ray_audit.py
python -B checks/ray_optimum.py
python -B checks/optimum_audit.py
python -B checks/switch_shift.py
python -B checks/switch_audit.py
python -B checks/switch_global.py
python -B checks/optimum_check.py
python -B checks/switch_curve.py
python -B checks/curve_audit.py
python -B checks/wilson_reuse.py
python -B checks/normalization.py
python -B checks/finite_response.py
python -B checks/kelvin_cells.py
python -B checks/wilson_moments.py
python -B checks/wilson_three_loops.py
python -B checks/kelvin_transfer.py
python -B checks/kelvin_audit.py
python -B checks/quotient_loops.py
python -B checks/near_plane.py
python -B checks/loop_onset.py
python -B checks/boundary_data.py
python -B checks/face_time.py
python -B checks/peak_law.py
python -B checks/kelvin_motion.py
python -B checks/kelvin_symbol.py
python -B checks/fixed_cells.py
python -B checks/kelvin_return.py
python -B checks/native_cells.py
```

The first script runs six groups of small examples, in the order of
the [historical notes](../HISTORY.md). Look for PASS on heat, blocking,
symmetry, twist, bands and directions. These examples test formulas
and counterexamples. The proofs of the general statements are analytic.

The second script computes its results before reading
[expected.json](expected.json). It compares the resulting object to
that reference. It should print

```text
PASS 3728 checks, 16 coupling words, 580 coefficients, 2560 hull endpoints
Worst words: KGKK, KKGK
Large-size squared factor: 2433600/2433601
```

| Function | Object being tested |
| --- | --- |
| `audit_secant`, `replay_tangent` | Five density caps, two endpoints each, polynomial signs and rational enclosures of logarithms |
| `caps`, `bounds` | Four adjacent layer labels and the exclusion of immediate returns |
| `conditioned_geometry` | Small periodic cuts and sample quaternion identities |
| `scalar_chain` | Constants from the weighted conditional update to the one-step estimate |
| `law_tests` | Positive four-state examples for 31 words, including a wrong backward index, a dropped denominator and a stationary substitution |

The check count refers to named tests in this script. It does not count
each branch of the enumeration. The four-state examples test message
algebra and cannot stand in for integration over continuous links.
The large-size squared factor is one part of the symbolic maximum
in the [theorem](../notes/wilson-sewing.md).

The third script checks the [centered path estimate](../notes/even-plaquette.md).
It prints JSON to standard output. The lower enclosure for the weighted
margin is `41/60000`. The upper enclosure for the prefactor is
`1352000000/535501`, below 2600. The fourth and eighth powers in
the exterior moment sum have coefficients `3/256` and `1/256`
before the common factor and the additional nonnegative variance.

It also enumerates periodic faces for sizes one through six, checks
256 quaternion orientation cases, tests multilinear temporal identities
and multiplies back a 19-row comparison inverse column. The separate
four-state calculation tests the total covariance identity only.
No finite example proves the uniform tilted-sphere inequalities,
the Perron limit, the resolvent argument or the perturbation remainder.
These require mathematical review.

The fourth script accompanies the [direct transfer audit](../notes/centered-transfer-audit.md).
It uses no earlier check or output as input. The JSON reports 3,905
ordered sequences of layers, 132 angular and radial tests and 256
two-state laws. The scalar comparison gives the short factor
`240/241` and exponential prefactor `31/16`. The positive lower
enclosure `2053/3000000` uses a tighter radical enclosure than
the third script. The real trace tensor is generated from complex
two-by-two matrices on basis elements with exactly represented entries.
The identity and Haar mixture tests a moment formula only. It supplies
no numerical Wilson data.

The fifth script tests the [plaquette limit](../notes/plaquette-limit.md).
Its JSON reports 4,096 signed-basis samples for low-degree Haar
identities, 36 finite tensor comparisons, 264 spectral inequalities
and nine first-exit tests. It also gives a Markov control in which
discarding information changes the two-step probability from 27/50
to 107/200. The finite tensor model and the compressed process test
algebraic steps only. They do not simulate the Wilson path or
establish uniqueness of an infinite-volume law.

The sixth script tests the [zero-momentum estimate](../notes/zero-momentum.md).
It checks walks through length six on periods two through six, with
at most five overlapping faces including the face itself. Six groups
of 4,096 inputs check low-degree noise moments by signed-axis cubature.
The script also checks 1,548 scalar moment inequalities and demonstrates
which pairing fails when the test reads the first row. The finite
conditional example tests the algebra only. The Gaussian identity
uses the continuous moment formula in the note.

The seventh script accompanies the [fluctuation audit](../notes/fluctuation-audit.md).
It checks periods two through seven, a finite transport problem,
the coefficients 4, 24, 64, 64 of a single face noise variance,
1,728 pairs of Gaussian and Poisson likelihood calculations and
81 quadratic forms. An eight-point example has a manufactured
Perron eigenvalue of 715/34 and link denominator of 17/16. The
finite examples check normalization and possible failures only.
The full continuous-law proof is in the note.

The eighth script checks the [upper band](../notes/plaquette-band.md).
It enumerates short cycles and pairs of winding digons for periods
two to six. The translation ranks are 12, 3, 3, 3, 3. The rational
separation in units of the free multiplier is 27/64. In a four-link
binary model the Perron factor is 419903/419823 and the visible
ratio is 5103/419903. Nine moments test the observable derivative.
The script also checks vanishing weights and grid moment bounds.
The binary example tests algebra only. The SU(2) proof keeps all spins.

The ninth script accompanies the [band audit](../notes/plaquette-band-audit.md).
Look for 1,089 tensor multiplicities and ranks 12, 3, 3, 3, 3 at
periods two through six. It compares local and full conjugations
in a finite alphabet and checks two complementary invariant graphs.
In a three-state example it compares 13 moments. The true weight is
4/5 and the wrong coordinate metric gives 2978/18225. The estimates
give a floor of 32767/131072 for the Wilson argument. The 512 limit
tests include merging and disappearing atoms. Only the analytic
argument establishes the results for arbitrary periods and delays.

The tenth script accompanies [plane splitting](../notes/plane-splitting.md).
For periods three through seven it completes short surfaces through a
seed face in each orientation and compares the sets with geometric
cube boundaries. Direct index contraction gives a fourth coefficient
of 3/64. Twelve rational comparisons test the two kernel expansions.
Check the analytic bounds with radius 1/262144 and relative errors
at most 1/1099511627776 and 1/1536 against the two positive terms.
Eighteen amplitude examples test the normalized tail inequality.
The checks use exact arithmetic. The infinite family and the analytic
continuation require the argument in the note.

The eleventh script checks the [connected response](../notes/splitting-audit.md).
It enumerates horizontal boundary maps for periods two to four and
uses a five-link quaternion quadrature after gauge fixing a tree.
Expect cube integral 1/1024, 192 finite windows, radius 1/131072,
perturbation 1/15 and 20 amplitude examples. The exact error comparison
is at most 1/393216, rounded up to a dyadic bound in the proof.
The two-sided path, analytic continuation and infinite-space limit
require the argument in the note.

The twelfth script checks the [momentum band](../notes/momentum-band.md).
It counts signed phase transformations at periods three to six and
verifies the twelve link neighbors and ten cube neighbors at periods
three to eight. Check for the weight bound 32767/131072, diagonal
margin 4095/65536, 36 cutoff tests and three crossing examples.
These are finite controls on the analytic argument.

The thirteenth script tests the [momentum audit](../notes/momentum-audit.md).
Use ordinary Python with assertions enabled. At periods three through
seven it evaluates 13,950 entries of the two symbols over a prime
field and checks stabilizer compositions. Each seed belongs to two
closed surfaces of size at most seven. Expect color factor 1/1024,
channel weights 1/4 and 3/4, four metric rejections, 30 filter
checks and diagonal margin 16383/262144. All outputs are finite
controls. The analytic norm and the limit require the accompanying proof.

The fourteenth script tests the [curvature calculation](../notes/curvature.md).
For periods three through eight, the output includes 34,410 range
checks and 2,493 tied displacements in total. It compares ordered
partitions with a subset recursion, with 75 terms for each pair.
The coefficient arrays list monomials by ascending total degree,
then ascending exponent of the eight-link variable. The lower and
upper scaled curvature margins are 4093/24768 and 16393/73152.
The 24 finite similarity examples test algebra only. The infinite
spin space, graph range proof and grid limit need analytic review.

The fifteenth script tests the [curvature audit](../notes/curvature-audit.md).
It generates 16,071 rooted sets for periods three through nine and
checks 1,137 tied displacements for a fixed root. The separate
Haar sum has 1,024 assignments. Integer insertion heights give
numerators [1,12,39,56,39,12,1] and [1,8,26,36,26,8,1] for
opposite and adjacent faces in ascending powers. Both share the
denominator $(1-x^2)^3$. Time tails are tested through power six.
The two scaled row error bounds are 1/32768 and 1/8192.

The sixteenth script tests the [global comparison](../notes/global-minimum.md).
The exact controls include 875 reference matrices with 575 repeated
diagonal cases, 7,000 lift actions, 1,152 perturbed rows and 2,016
momentum indices from periods three through nine. The scaled lower
bounds are 509/3072 for the rate against the sine sum and 1/64 for
energy against squared distance. Synthetic coefficients probe
crossings. The operator and infinite-volume arguments need separate
mathematical review.

The seventeenth script tests the [global audit](../notes/global-audit.md).
It checks 1,080 symbols, 8,640 reciprocal shifts, 864 asymmetric
perturbations, 192 cosine modes, 10 edge signs and 1,780 residue
pairs. The script verifies scalar margins and the conversion of
the threshold volume to the time coefficient. The operator and
measure arguments require mathematical review.

The eighteenth script tests the [joint limit](../notes/joint-limit.md).
It checks shift estimates for 115 periods, 53,261 character indices
and 72 synthetic weight cases. Nine pairs of dual Gaussian sums
and six synthetic bands are floating-point diagnostics. These
checks do not establish the uniform analytic estimates.

The nineteenth script tests the [joint audit](../notes/joint-audit.md).
There are 6,232 coordinate checks, 5,928 aliases, 384 filter cases,
24 finite correction sums and 18 floating heat-kernel diagnostics.
The analytic input, spectral estimates and limiting arguments
require independent mathematical review.

The twentieth script tests the [spatial result](../notes/spatial-kernel.md).
Expect 266 inverse tests, 51,528 center aliases, 192 exact torus
offsets and 128 correction offsets. The 690 shifted-image and 51,999
contrast comparisons use floating arithmetic. These synthetic checks
do not establish the spectral estimates or the infinite sums.

The twenty-first script tests the [spatial audit](../notes/spatial-audit.md).
Expect 200 ordered inversions, 57,560 shifted pairs, 5,760 link unions,
1,925 image counts and 480 signed moment cases. There are 9,840
dual and 30 step diagnostics using floating arithmetic. These are
finite controls. The operator inequalities and infinite sums
require independent review.

The twenty-second script tests the [Gaussian law](../notes/gaussian-window.md).
Expect 720 depth budgets, 85 moment checks, 324 series coefficients
and 324 exact walk probabilities. The 18 window and 12 boundary tests
are numerical diagnostics on a separate scalar walk. They do not
evaluate the Wilson quartic coefficient or certify the contour move.

The twenty-third script tests the [moving saddle audit](../notes/gaussian-audit.md).
Expect 865 character checks, 384 remainder budgets, 375 polynomial
comparisons, 36 inversion coefficients, 72 rounding checks and 1983
exact path probabilities. The three lists give floating discrepancies
for synthetic common-clock walks. At the largest test size the maximum
critical log discrepancy changes from 0.0137007 to 0.0013628 when
the exploratory correction is included. These are diagnostics only.

The twenty-fourth script tests the [quartic calculation](../notes/quartic-dispersion.md).
Expect 252 reference moment comparisons, 36 cube clock tests, 81
nonnormal controls and 29116 lift checks. The exact rational bounds
include a fourth weighted error of $F/700$ and a fourth rate
coefficient error of $F/6000$. The finite checks do not establish
the analytic row bounds, the physical spectrum or the saddle estimates.

The twenty-fifth script tests the [characteristic and Haar audit](../notes/quartic-audit.md).
Expect a cubic projection of $-1/24$, a common correction of $-5/12$
on all 15 pairs, 186021 short-period configurations, eight clock tests,
486 synthetic pencils (284 reject a squared coupling) and 2632
lift representatives. The fourth-order stencil has even moments
0, 0, 72, 0 and -3528. These algebra and counting tests use no
Wilson measurement or private input.

The twenty-sixth script tests the [two-cube formula](../notes/mixed-quartic.md).
Expect 2052 boxes, 2052 incidence rows, ten rate comparisons and
the cube series factors 1, $-5/12$ and $5/48$. The per-box weight
before the eighth power of the coupling is $1/65536$.
The script tests the rational margins. The finite counts do not
prove the general classification or the physical assumptions.

The twenty-seventh script accompanies the
[internal audit](../notes/mixed-audit.md) of the
[mixed sign](../notes/mixed-quartic.md). It tests 32130 periodic
masks after reduction to at most two coordinate values per axis.
The count includes repetitions. It recovers the two-cube Haar
factor $1/65536$ and matches 270 ordered displacements over three
output normals after subtracting 30 returns. Of 486 synthetic
determinants, 304 detect a squared contrast and 444 detect a
missing logarithm. These are tests of failure modes.

The program also checks the old degree-ten and tail margins.
For the alternative count, a rooted face has twelve neighbor
slots and descendants have eleven after removing the parent.
The optional slot series solves $T=1+zT^{11}$. Combining the
coefficients of $zT^{12}$ with positive face multiplicities
gives 523601437974595 and 364012716969383897 as upper counts
at total degrees twelve and fourteen. The extra rational margins
and mixed difference tests are exploratory. The code assumes
the general slice reduction, the stationary graph, localization,
analyticity, the physical projection and convergence estimates.
The tests cannot prove those inputs.

The twenty-eighth script checks the [two-axis bound](../notes/two-axis.md).
For the reference matrix it encloses 2541 largest roots by integer
positive-definiteness tests, including 21 double-seam cases. Following
the third coordinate alone loses the largest value in ten of them.
It checks 576 phase entries, the logarithm and rational bounds for
the derivative and crossing errors. These tests use synthetic inputs
and the stated analytic constants. They do not compute the exact
physical spectrum or prove the graph and thermodynamic limits.

The twenty-ninth script accompanies the [two-axis audit](../notes/two-axis-audit.md).
It checks 16740 phase residues and includes half-integral ties at
odd periods. The trial test has 1763 negative determinants above
the poles, 118 cases at or below a pole and 19 double seams.
The program tests 19683 triangular norm budgets and the rational
margins for the periods, derivatives and crossing. The larger
period range follows from a bound, without an exhaustive grid scan.
The inputs include the weighted Fourier remainder, reality of the
physical rates and spectral separation from the lower band.

The thirtieth script checks [the double seam](../notes/double-seam.md).
It counts 48 splits at each of sizes one and five. The contrast
coefficients are 32, 64 and 128. The rate product after subtraction
has coefficients 16, 0 and 64. The program bounds the residual
constants with rational arithmetic. The proof of the physical
projection, Haar integrations and convergence is analytic.

The thirty-first script tests the [seam audit](../notes/seam-audit.md).
It builds the periodic graph from vertices, checks repeated marks,
tests 64 quaternion pairs, counts both disk placements and verifies
the rational bounds. The calculation uses exact moments through
degree two per integrated variable. The analytic arguments include
the graph continuation and volume-uniform coefficient estimates.

The thirty-second script tests the [neighborhood proof](../notes/near-seam.md).
It checks rational error budgets, period residues, joint and
axial comparisons and crossing directions. The sampled matrices
are synthetic. The phase inequalities, analytic graph estimates
and volume-uniform conclusion require the argument in the note.

The thirty-third script tests the [second comparison](../notes/near-audit.md).
It checks phase pairs, integer lifts, rational determinant margins,
principal minors, a missing direction and the loss of the radial
gain when both active links are suppressed. The synthetic examples
test reasoning about the matrices. The Wilson graph and its uniform
estimates are analytic inputs.

The thirty-fourth script checks the [full two-axis sign](../notes/thin-axis.md).
It uses rational Chebyshev phases, directed-cycle products, asymmetric
increments and endpoint determinant tests. The numerical cases are
synthetic. The physical graph, its Fourier remainder and uniform
comparison require the analytic argument.

The thirty-fifth script checks the [plane audit](../notes/plane-audit.md).
It tests axial similarity, characteristic polynomials, a disconnected
top tie, Fourier residues and the new partition. The matrices are
synthetic. The proof supplies the analytic estimates and identifies
which inputs are shared.

The thirty-sixth script checks the [three-axis comparison](../notes/three-axis.md).
It exercises the two corner regimes, rational budgets, the secular
polynomial at its poles and phase parity on odd and even periods.
The complete coverage argument and physical inputs are analytic.

The thirty-seventh script checks the [cube audit](../notes/cube-audit.md).
It tests 1080 reference spectra by integer bisection, 9720 walks
against their reverses, both directed comparisons and 1820 cases
in the partition. It also detects the omission of a mixed slice.
The program uses exact integers and fractions.

The thirty-eighth script checks the [third-axis comparison](../notes/third-axis.md).
It tests 1080 reference matrices by integer bisection, 6561
balanced flows, 768 tilted row bounds and 245 routing cases.
The finite samples use exact integers and fractions.

The thirty-ninth script checks the [marginal audit](../notes/marginal-audit.md).
It brackets 4096 reference cases, tests 150 rescalings and 640
determinant cases, and checks 926 lifts, including 38 shortest
ties. The sign test for an omitted rate product is synthetic.

The fortieth script checks the [shared momentum comparison](../notes/shifted-cost.md).
It brackets 7986 reference cases including 1386 zero increments,
checks 3294 positive reserves and tests the analytic budgets.
The two synthetic signs do not decide the Wilson sign.

The forty-first script checks the [triple seam](../notes/triple-rate.md).
It tests 11520 word and cut combinations, 62208 oriented neighbors,
the joint singlet law by quaternion quadrature, seven rational
clock points and bounds for the coefficient, split and tail.

The forty-second script tests the [log-rate audit](../notes/triple-audit.md).
It evaluates 60 harmonic controls and 144 periodic rows, the
corner label constraints and the improved coefficient margins.

The forty-third script tests the [radius proof](../notes/triple-radius.md).
It checks the two plane bounds, fourth-order budgets, 352 matrix
controls, the crossing error allowance and the first grid sizes.

The forty-fourth script checks the [radius audit](../notes/radius-audit.md).
It counts 6480 two-step paths and 120 cube orders, tests the
corner law and checks the absolute loss and crossing estimates.

The forty-fifth script tests the [endpoint classification](../notes/q2-equality.md).
It uses signed determinants and rational root enclosures, checks
the sharp limit and samples both odd and even periods.

The forty-sixth script checks the [endpoint audit](../notes/q2-audit.md).
It uses rank-one tests with integer bounds, exact derivatives at
prescribed roots, two series, both period parities and symmetric
transfer weights. It uses only the standard library.

The forty-seventh script checks the [common plane](../notes/common-seam.md)
with exact fractions, integer square roots and both half-angle signs.
It tests algebraic identities, coefficient bounds and the directed
perturbation budget using only the standard library.

The forty-eighth script checks the [common plane audit](../notes/common-audit.md).
It enumerates periodic neighbors, cuts and repeated words, and tests
the determinant and derivative estimates using the standard library.

The forty-ninth script checks the [strip](../notes/pi-strip.md).
It encloses the largest polynomial eigenvalue by principal minors
using standard library rational arithmetic. Expect 980 comparisons,
720 strict and 260 with a zero increment.

The fiftieth script checks the [strip audit](../notes/strip-audit.md).
It uses rational cubic coefficients and tests directed errors,
phase lifts and adverse simplifications. Expect 1960 cases,
1440 strict and 520 with a zero increment.

The fifty-first script checks the [full comparison](../notes/all-common.md).
Expect 3528 rational cubic tests with 2592 strict cases and 936
equalities, plus 36 periodic support checks. It includes directed
tails and tiny increments. The analytic mixed derivative estimate
and the transfer to the physical band require separate review.

The fifty-second script tests the [cubic audit](../notes/all-audit.md).
Expect 1792 strict comparisons and 476 equalities with 360-bit
rational brackets, 315 leading checks and 12861 periodic phase tests.
The artificial zero-mode modification is a sensitivity test.

The fifty-third script checks the [fixed-coupling result](../notes/fixed-infimum.md).
Expect 250 periods and 123932 retained competitors with 88-bit
rational enclosures for the leading calculation. The analytic
tail and its Wilson interpretation remain mathematical inputs.

The fifty-fourth script checks the [fixed-coupling audit](../notes/fixed-audit.md).
Expect 367580 points counting signs, 6535 on the common seam,
120 minimizers, 32953 phase checks and 31 ties. It also encloses
implicit derivatives by interval subdivision. Run with assertions enabled.

The fifty-fifth script checks the [first correction](../notes/first-shift.md).
Expect 512 boxes, 27 comparisons and a lower endpoint of 986361 in
millionths for the coefficient factor F. The program uses rational
endpoints with no Bessel sampling. Run with assertions enabled.

The fifty-sixth script tests the [symmetric transfer audit](../notes/shift-audit.md).
Expect eight cut masks, 70 cut triples and mixed derivatives
16/27, 8/27, 8/9 and 640/9. The bounds include the series tails.
The initial incidence bins missed disjoint pairs with three or
four common neighbors. The script checks all 144 two-step paths
from one face on periods 6, 7 and 9. Run with assertions enabled.

The fifty-seventh script checks the [joint limit](../notes/coupling-ray.md).
Compare the three-state determinant and complementary projection.
Expect seven Bessel enclosures, five positive ratios and different
origin and corner tests at equal couplings. Run with assertions enabled.

The fifty-eighth script checks the [joint limit audit](../notes/ray-audit.md).
Expect the cube coefficient 1/256, phase ties on periods 6 through 9
and 480 reference comparisons with three zeros at the same angular
corner for three different ratios. Run with assertions enabled.

The fifty-ninth script verifies the [limiting comparison](../notes/ray-optimum.md)
by a rational cover of 65,386 leaves with 32 derivative boxes near
the origin. It also tests the failed weakening of a moving denominator.
Run with assertions enabled. The interval proof covers the stated scalar
inequality. Its connection to the Wilson operator requires the analytic
argument in the note and the preceding joint limit audit.

The sixtieth script checks the [determinant audit](../notes/optimum-audit.md).
Expect 180 cubic identity tests, 16 slope intervals and 32,695 leaves.
It uses a new partition and finite differences. Run with assertions
enabled. The algebraic reduction and the Wilson convergence estimate
require separate review.

The sixty-first script checks the [first finite split](../notes/switch-shift.md).
Run with assertions enabled. Expect cut slopes $-4/3,12,10,0$,
a log cube correction of $-7/24$ and the difference coefficient
between $-1.3465$ and $-1.3464$. The field pairs encode the constant
and the multiplier of $\sqrt{73}$. The graph estimates are analytic inputs.

The sixty-second script tests the [split by two rows](../notes/switch-audit.md).
Use assertions. Expect the repeated link slope $-4/3$, opposite count
12, adjacent counts 8 and 10 before and after the repeated corners,
and the same difference coefficient as in the preceding script.
The two error powers are 80 and 96. The finite checks do not prove
the full physical identification or the analytic input estimates.

The sixty-third script checks the [global comparison](../notes/switch-global.md).
Keep assertions enabled. Expect 32 positive Bernstein coefficients,
four zeros and a two by two determinant margin of 99/20000.
No code here establishes the Wilson analytic inputs or an explicit
positive-coupling cutoff for the global comparison.

The sixty-fourth script checks the [Schur calculation](../notes/optimum-check.md).
Keep assertions enabled. Expect 1,176 phase cases with 76 ties,
32 positive polynomial coefficients and leading transverse slopes
near 15.815 and 18.131 at the one-axis and balanced endpoints.
The infinite-dimensional analytic inputs require separate review.

The sixty-fifth script checks the [switch curve](../notes/switch-curve.md).
Use assertions. Expect the downward ratio coefficient between
0.3100857858945 and 0.3100857858946, the squared-ratio coefficient
near 0.52882548 and error powers 98 and 94. These are finite checks
of the displayed budgets and do not establish the global cutoff.

The sixty-sixth script tests the [contact audit](../notes/curve-audit.md).
Expect rational enclosures for the two height corrections, a limiting
slope jump near 4.342088316272 and ratio error power 90. Omitting both
clock counts reverses the leading sign. Use assertions throughout.

The sixty-seventh program is the [prior result comparison](../notes/wilson-reuse.md).
It uses exact fractions. Expect motion vectors (2, 0, -1) and (7, 11, 1),
then 7/3, 22/3, -1/27 and -1/36. The finite projection should pass.
No analytic estimate is supplied by these coefficient checks.

The sixty-eighth program tests [normalization](../notes/normalization.md).
Expect 18,141 leaves of maximum depth 33 and 180 determinant evaluations.
It also checks a counterexample to the old single-loss inequality.
It does not check the analytic construction of the physical band.

The sixty-ninth program checks the [finite response](../notes/finite-response.md).
Expect 202 radii, side 12928 and delays 14 and 15 in the sufficient
example. The spectral pencil test is synthetic. The seventieth builds
[periodic spatial cells](../notes/kelvin-cells.md) on two cubic and
three Kelvin grids. Expect mod-two Betti numbers (1,3,3,1), independent
Haar squared increment 1/2 and mean commutator half trace 1/4.
These outputs check finite identities. The conditional estimates and
the operator arguments require mathematical review.

The seventy-first program checks the [one-face test](../notes/wilson-moments.md)
with exact fractions. Expect 792 Haar coefficient comparisons, 390
tilt bounds, 56 cyclic character tests and examples of sufficient orders.
The examples do not prove the general inequalities. There is no new
Lean formalization for this note.

The seventy-second program checks the [three-loop comparison](../notes/wilson-three-loops.md).
Keep kelvin_cells.py and wilson_moments.py in the same folder. Expect
five periodic grids, 784 phase pairs, 528 projection terms and Haar
moments through order six for the determinant. The first moment is 3/8.
At incident bound 4/5 the separate marginal certificate gives 373/1875.
These checks support the calculations. The general inequalities require
analytic review. This addition includes no new Lean lemmas.

The seventy-third program supports the [time refinement proof](../notes/kelvin-transfer.md).
Keep kelvin_cells.py in the same folder. Expect five periodic grids,
288 Bessel coefficient checks, 104 weighted finite rows, 100 binary
bridge controls and a rounded spatial influence bound of 924/925.
The variance, determinant and marginal lower bounds are respectively
121/576, 14641/55296 and 1/9. This finite computation does not check
the infinite-volume or continuous-time proof. No Lean file is added.

The seventy-fourth program checks parts of the [temporal and spectral audit](../notes/kelvin-audit.md).
Keep kelvin_cells.py in the same folder. Expect seven periodic graphs,
225 changes in a finite conditional law, 513 strip comparisons,
3311 representation channels and 68 pencil evaluations. The Kelvin
coefficient is 23/4500. Infinite-volume and operator conclusions
require analytic review. No new Lean file is included.

The seventy-fifth program tests the [cell and gauge comparison](../notes/quotient-loops.md).
Expect incidence ranks 5 and 4, six vanishing local anomaly sums
for the assigned charges, four weak doublets, 3,600 weak phase
checks and color contrasts 3/2 and 0 with identical short traces.
Only the Python standard library is required. The Haar inequalities
are analytic. No new Lean declaration is included.

The seventy-sixth program checks [density and transport](../notes/near-plane.md).
Expect one-box counts 12, 24 and 14, folded ranks 1, 2 and 4
with the half shift and three, two and one mirrors, a square
crossing fraction near 0.224 and mean two-segment length near
3.379 in edge units. Six polar comparisons use floating point.
The quaternion and counting tests are exact. Only the Python
standard library is used. The stability assumptions, analytic
estimates and law comparisons have no new Lean proof.

The seventy-seventh program checks [the onset of loop order](../notes/loop-onset.md).
Expect a factor 1/64 for the squared response gap in the equal-sign
case, 125 exact tangent tests, 12 floating-point polar samples and
Haar variance 1/16. Signed derivatives are compared by real-space
and Fourier formulas for all eight carriers. Only the Python standard
library is used. The estimates for smooth evolution and the probability
law are analytic. No new Lean declarations are included.

The seventy-eighth program checks [boundary data](../notes/boundary-data.md)
and imports the adjacent loop program. Expect ranks 4, 12 and 15
on homogeneous quartics, four endpoint classes, four independent
grid projections and 12 numerical polar checks. The Laurent sums
also test the first frequency classes and high cutoffs. Use Python
3.11+ with the standard library. The analytic implications of the
conditional velocity, cutoff tail and time expansion have no new
Lean proof.

The seventy-ninth program checks [time prediction and three
loops](../notes/face-time.md) with the two preceding programs
and Python 3.11+ standard library. Expect 2880 for the unit cubic
test, eight mixed polar checks, 6,561 tangent triples, 32 oriented
checks, both unrestricted signs and a strict finite comparison.
The time regularity, all-order argument and conditional probability
proof have no new formal verification.

The eightieth program tests [peak incidence and neighboring
loops](../notes/peak-law.md). It needs the earlier face and loop
programs. Expect jet ranks 8, 7, 8, 11, 12, a signed determinant
coefficient of -3328/625, 12 alias tests, eight scalar-phase comparisons, a cubic limit of
128 sin(pi/8)/pi^2 and 64 opposite rotations.

The eighty-first tests [Kelvin band motion](../notes/kelvin-motion.md)
with the earlier cell module. Expect 48, 162 and 384 squares on
the three tori, hopping -29/5728320 and curvature 29/954720 in
dimensionless energy units after removing the coupling factors.
Both require only the Python 3.11+ standard library. These finite
calculations do not formalize the new probability, analytic
perturbation or infinite-volume arguments.

The eighty-second program tests the [sharp Kelvin momentum
bound](../notes/kelvin-symbol.md). Expect hopping -29/5728320,
32 vertex checks, 6030 sampled leading row comparisons and
seam blocks of sizes 1, 1, 2, 2 on the double seam.

The eighty-third tests the [fixed-scale observation law](../notes/fixed-cells.md).
Expect a relative drop of 1632/40003 in the example and a free
Wilson mean variation rate of 2 in units with tau equal to one.
Both new programs run independently using Python 3.11+ and the
standard library. They do not formalize the analytic proofs.

The eighty-fourth program checks the [local Kelvin square
return](../notes/kelvin-return.md). Expect a relative coefficient
of -1/15, a size weight floor per squared coupling of 1/15360
and twelve numerical comparisons of the Poisson conventions.

The eighty-fifth checks [native grid readings](../notes/native-cells.md).
Expect a difference count of nine on the native square, the
slice power 63/2 before the derivative bound and a 1/8 exponent
in the Wilson test. Both programs use the Python 3.11+ standard
library. They do not formalize the analytic estimates.

## Lean

[WilsonSewingAudit](WilsonSewingAudit.lean),
[CenteredTransferAudit](CenteredTransferAudit.lean),
[PlaquetteLimit](PlaquetteLimit.lean),
[ZeroMomentum](ZeroMomentum.lean),
[FluctuationAudit](FluctuationAudit.lean),
[PlaquetteBand](PlaquetteBand.lean),
[BandAudit](BandAudit.lean),
[PlaneSplitting](PlaneSplitting.lean),
[SplittingAudit](SplittingAudit.lean),
[MomentumBand](MomentumBand.lean),
[MomentumAudit](MomentumAudit.lean),
[PlaquetteCurvature](PlaquetteCurvature.lean),
[PlaquetteCurvatureAudit](PlaquetteCurvatureAudit.lean),
[PlaquetteGlobalMinimum](PlaquetteGlobalMinimum.lean),
[PlaquetteGlobalAudit](PlaquetteGlobalAudit.lean),
[PlaquetteJointLimit](PlaquetteJointLimit.lean),
[PlaquetteJointAudit](PlaquetteJointAudit.lean),
[PlaquetteSpatialKernel](PlaquetteSpatialKernel.lean),
[PlaquetteSpatialAudit](PlaquetteSpatialAudit.lean),
[PlaquetteGaussianWindow](PlaquetteGaussianWindow.lean),
[PlaquetteGaussianAudit](PlaquetteGaussianAudit.lean),
[PlaquetteQuartic](PlaquetteQuartic.lean),
[PlaquetteQuarticAudit](PlaquetteQuarticAudit.lean),
[PlaquetteMixedQuartic](PlaquetteMixedQuartic.lean),
[PlaquetteMixedAudit](PlaquetteMixedAudit.lean),
[PlaquetteTwoAxis](PlaquetteTwoAxis.lean),
[PlaquetteTwoAxisAudit](PlaquetteTwoAxisAudit.lean),
[PlaquetteDoubleSeam](PlaquetteDoubleSeam.lean),
[PlaquetteSeamAudit](PlaquetteSeamAudit.lean),
[PlaquetteNearSeam](PlaquetteNearSeam.lean),
[PlaquetteNearAudit](PlaquetteNearAudit.lean),
[PlaquetteThinAxis](PlaquetteThinAxis.lean),
[PlaquettePlaneAudit](PlaquettePlaneAudit.lean),
[PlaquetteThreeAxis](PlaquetteThreeAxis.lean),
[PlaquetteCubeAudit](PlaquetteCubeAudit.lean),
[PlaquetteThirdAxis](PlaquetteThirdAxis.lean),
[PlaquetteMarginalAudit](PlaquetteMarginalAudit.lean),
[PlaquetteShiftedCost](PlaquetteShiftedCost.lean),
[PlaquetteTripleRate](PlaquetteTripleRate.lean),
[PlaquetteTripleAudit](PlaquetteTripleAudit.lean),
[PlaquetteTripleRadius](PlaquetteTripleRadius.lean),
[PlaquetteRadiusAudit](PlaquetteRadiusAudit.lean),
[PlaquetteQTwoEquality](PlaquetteQTwoEquality.lean),
[PlaquetteQTwoAudit](PlaquetteQTwoAudit.lean),
[PlaquetteCommonSeam](PlaquetteCommonSeam.lean),
[PlaquetteCommonAudit](PlaquetteCommonAudit.lean),
[PlaquettePiStrip](PlaquettePiStrip.lean),
[PlaquetteStripAudit](PlaquetteStripAudit.lean),
[PlaquetteAllCommon](PlaquetteAllCommon.lean),
[PlaquetteAllAudit](PlaquetteAllAudit.lean),
[PlaquetteFixedInfimum](PlaquetteFixedInfimum.lean),
[PlaquetteFixedAudit](PlaquetteFixedAudit.lean),
[PlaquetteFirstShift](PlaquetteFirstShift.lean),
[PlaquetteShiftAudit](PlaquetteShiftAudit.lean),
[PlaquetteCouplingRay](PlaquetteCouplingRay.lean),
[PlaquetteRayAudit](PlaquetteRayAudit.lean),
[PlaquetteRayOptimum](PlaquetteRayOptimum.lean),
[PlaquetteOptimumAudit](PlaquetteOptimumAudit.lean),
[PlaquetteSwitchShift](PlaquetteSwitchShift.lean),
[PlaquetteSwitchAudit](PlaquetteSwitchAudit.lean),
[PlaquetteSwitchGlobal](PlaquetteSwitchGlobal.lean),
[PlaquetteOptimumCheck](PlaquetteOptimumCheck.lean),
[PlaquetteSwitchCurve](PlaquetteSwitchCurve.lean),
[PlaquetteCurveAudit](PlaquetteCurveAudit.lean),
[PlaquetteNormalization](PlaquetteNormalization.lean) and
[PlaquetteFiniteResponse](PlaquetteFiniteResponse.lean) import Mathlib only. The
tested combination is Lean **4.32.1** and Mathlib revision
`520045ab14e26149ee970e2e617ca04b09bde5d6`. Use an external
Mathlib checkout at that revision with its toolchain and dependencies
prepared. For example, from the public repository root in a POSIX shell
with Git and elan available, the following uses a new sibling directory.

```sh
proof="$PWD/checks/WilsonSewingAudit.lean"
centered="$PWD/checks/CenteredTransferAudit.lean"
plaquette="$PWD/checks/PlaquetteLimit.lean"
zero="$PWD/checks/ZeroMomentum.lean"
fluctuation="$PWD/checks/FluctuationAudit.lean"
band="$PWD/checks/PlaquetteBand.lean"
band_audit="$PWD/checks/BandAudit.lean"
splitting="$PWD/checks/PlaneSplitting.lean"
split_audit="$PWD/checks/SplittingAudit.lean"
momentum="$PWD/checks/MomentumBand.lean"
momentum_audit="$PWD/checks/MomentumAudit.lean"
curvature="$PWD/checks/PlaquetteCurvature.lean"
curvature_audit="$PWD/checks/PlaquetteCurvatureAudit.lean"
global_minimum="$PWD/checks/PlaquetteGlobalMinimum.lean"
global_audit="$PWD/checks/PlaquetteGlobalAudit.lean"
joint_limit="$PWD/checks/PlaquetteJointLimit.lean"
joint_audit="$PWD/checks/PlaquetteJointAudit.lean"
spatial_kernel="$PWD/checks/PlaquetteSpatialKernel.lean"
spatial_audit="$PWD/checks/PlaquetteSpatialAudit.lean"
gaussian_window="$PWD/checks/PlaquetteGaussianWindow.lean"
gaussian_audit="$PWD/checks/PlaquetteGaussianAudit.lean"
quartic="$PWD/checks/PlaquetteQuartic.lean"
quartic_audit="$PWD/checks/PlaquetteQuarticAudit.lean"
mixed_quartic="$PWD/checks/PlaquetteMixedQuartic.lean"
mixed_audit="$PWD/checks/PlaquetteMixedAudit.lean"
two_axis="$PWD/checks/PlaquetteTwoAxis.lean"
two_axis_audit="$PWD/checks/PlaquetteTwoAxisAudit.lean"
double_seam="$PWD/checks/PlaquetteDoubleSeam.lean"
seam_audit="$PWD/checks/PlaquetteSeamAudit.lean"
near_seam="$PWD/checks/PlaquetteNearSeam.lean"
near_audit="$PWD/checks/PlaquetteNearAudit.lean"
thin_axis="$PWD/checks/PlaquetteThinAxis.lean"
plane_audit="$PWD/checks/PlaquettePlaneAudit.lean"
three_axis="$PWD/checks/PlaquetteThreeAxis.lean"
cube_audit="$PWD/checks/PlaquetteCubeAudit.lean"
third_axis="$PWD/checks/PlaquetteThirdAxis.lean"
marginal_audit="$PWD/checks/PlaquetteMarginalAudit.lean"
shifted_cost="$PWD/checks/PlaquetteShiftedCost.lean"
triple_rate="$PWD/checks/PlaquetteTripleRate.lean"
triple_audit="$PWD/checks/PlaquetteTripleAudit.lean"
triple_radius="$PWD/checks/PlaquetteTripleRadius.lean"
radius_audit="$PWD/checks/PlaquetteRadiusAudit.lean"
q2_equality="$PWD/checks/PlaquetteQTwoEquality.lean"
q2_audit="$PWD/checks/PlaquetteQTwoAudit.lean"
common_seam="$PWD/checks/PlaquetteCommonSeam.lean"
common_audit="$PWD/checks/PlaquetteCommonAudit.lean"
pi_strip="$PWD/checks/PlaquettePiStrip.lean"
strip_audit="$PWD/checks/PlaquetteStripAudit.lean"
all_common="$PWD/checks/PlaquetteAllCommon.lean"
all_audit="$PWD/checks/PlaquetteAllAudit.lean"
fixed_infimum="$PWD/checks/PlaquetteFixedInfimum.lean"
fixed_audit="$PWD/checks/PlaquetteFixedAudit.lean"
first_shift="$PWD/checks/PlaquetteFirstShift.lean"
shift_audit="$PWD/checks/PlaquetteShiftAudit.lean"
coupling_ray="$PWD/checks/PlaquetteCouplingRay.lean"
ray_audit="$PWD/checks/PlaquetteRayAudit.lean"
ray_optimum="$PWD/checks/PlaquetteRayOptimum.lean"
optimum_audit="$PWD/checks/PlaquetteOptimumAudit.lean"
switch_shift="$PWD/checks/PlaquetteSwitchShift.lean"
switch_audit="$PWD/checks/PlaquetteSwitchAudit.lean"
switch_global="$PWD/checks/PlaquetteSwitchGlobal.lean"
optimum_check="$PWD/checks/PlaquetteOptimumCheck.lean"
switch_curve="$PWD/checks/PlaquetteSwitchCurve.lean"
curve_audit="$PWD/checks/PlaquetteCurveAudit.lean"
normalization="$PWD/checks/PlaquetteNormalization.lean"
response="$PWD/checks/PlaquetteFiniteResponse.lean"
git clone https://github.com/leanprover-community/mathlib4.git ../mathlib4-tect-ym
cd ../mathlib4-tect-ym
git checkout --detach 520045ab14e26149ee970e2e617ca04b09bde5d6
lake exe cache get
lake env lean "$proof"
lake env lean "$centered"
lake env lean "$plaquette"
lake env lean "$zero"
lake env lean "$fluctuation"
lake env lean "$band"
lake env lean "$band_audit"
lake env lean "$splitting"
lake env lean "$split_audit"
lake env lean "$momentum"
lake env lean "$momentum_audit"
lake env lean "$curvature"
lake env lean "$curvature_audit"
lake env lean "$global_minimum"
lake env lean "$global_audit"
lake env lean "$joint_limit"
lake env lean "$joint_audit"
lake env lean "$spatial_kernel"
lake env lean "$spatial_audit"
lake env lean "$gaussian_window"
lake env lean "$gaussian_audit"
lake env lean "$quartic"
lake env lean "$quartic_audit"
lake env lean "$mixed_quartic"
lake env lean "$mixed_audit"
lake env lean "$two_axis"
lake env lean "$two_axis_audit"
lake env lean "$double_seam"
lake env lean "$seam_audit"
lake env lean "$near_seam"
lake env lean "$near_audit"
lake env lean "$thin_axis"
lake env lean "$plane_audit"
lake env lean "$three_axis"
lake env lean "$cube_audit"
lake env lean "$third_axis"
lake env lean "$marginal_audit"
lake env lean "$shifted_cost"
lake env lean "$triple_rate"
lake env lean "$triple_audit"
lake env lean "$triple_radius"
lake env lean "$radius_audit"
lake env lean "$q2_equality"
lake env lean "$q2_audit"
lake env lean "$common_seam"
lake env lean "$common_audit"
lake env lean "$pi_strip"
lake env lean "$strip_audit"
lake env lean "$all_common"
lake env lean "$all_audit"
lake env lean "$fixed_infimum"
lake env lean "$fixed_audit"
lake env lean "$first_shift"
lake env lean "$shift_audit"
lake env lean "$coupling_ray"
lake env lean "$ray_audit"
lake env lean "$ray_optimum"
lake env lean "$optimum_audit"
lake env lean "$switch_shift"
lake env lean "$switch_audit"
lake env lean "$switch_global"
lake env lean "$optimum_check"
lake env lean "$switch_curve"
lake env lean "$curve_audit"
lake env lean "$normalization"
lake env lean "$response"
```

With a prepared checkout, use the final sixty-six commands with
absolute paths to the proofs. Successful elaboration returns exit code
zero. To inspect the axioms of all sixty-six sets of declarations from that checkout,

```sh
{ cat "$proof"
  for name in row_square scan_gradient finite_bootstrap lifted translated_cut cross_score
  do
    echo "#print axioms TectYM.WilsonSewingAudit.$name"
  done
} | lake env lean --stdin
{ cat "$centered"
  for name in margin step compare envelope growth singular
  do
    echo "#print axioms TectYM.CenteredTransferAudit.$name"
  done
} | lake env lean --stdin
{ cat "$plaquette"
  for name in haar_center spatial_margin local_ratio spectral_window moment_floor momentum
  do
    echo "#print axioms TectYM.PlaquetteLimit.$name"
  done
} | lake env lean --stdin
{ cat "$zero"
  for name in packing two_staples noise_sum witness window time_floor
  do
    echo "#print axioms TectYM.ZeroMomentum.$name"
  done
} | lake env lean --stdin
{ cat "$fluctuation"
  for name in replacement colors signed_rates subset_loss quotient_shift affine_minorant
  do
    echo "#print axioms TectYM.FluctuationAudit.$name"
  done
} | lake env lean --stdin
{ cat "$band"
  for name in harmonic radius_loss fixed_control band_gap cauchy_weight visible_top
  do
    echo "#print axioms TectYM.PlaquetteBand.$name"
  done
} | lake env lean --stdin
{ cat "$band_audit"
  for name in doublet local_sum graph second_derivative two_moments ratio_defect
  do
    echo "#print axioms TectYM.BandAudit.$name"
  done
} | lake env lean --stdin
{ cat "$splitting"
  for name in vacuum_cancel shared_pair positive_term complementary_graphs remainder amplitude
  do
    echo "#print axioms TectYM.PlaneSplitting.$name"
  done
} | lake env lean --stdin
{ cat "$split_audit"
  for name in symmetric_cost response lower cube contour relative
  do
    echo "#print axioms TectYM.SplittingAudit.$name"
  done
} | lake env lean --stdin
{ cat "$momentum"
  for name in character_cost band_gap weight momentum_gap diagonal survives
  do
    echo "#print axioms TectYM.MomentumBand.$name"
  done
} | lake env lean --stdin
{ cat "$momentum_audit"
  for name in right_cost dual projection_corner weight_loss small_tail energy_drop
  do
    echo "#print axioms TectYM.MomentumAudit.$name"
  done
} | lake env lean --stdin
{ cat "$curvature"
  for name in split_tail cube_difference diagonal_check curvature_budget rate_division kinetic
  do
    echo "#print axioms TectYM.PlaquetteCurvature.$name"
  done
} | lake env lean --stdin
{ cat "$curvature_audit"
  for name in contour_budget height_difference opposite_sum adjacent_sum quotient_error grid_comparison
  do
    echo "#print axioms TectYM.PlaquetteCurvatureAudit.$name"
  done
} | lake env lean --stdin
{ cat "$global_minimum"
  for name in face_loss signed_defect row_bound log_margin seam_block overlap_bound
  do
    echo "#print axioms TectYM.PlaquetteGlobalMinimum.$name"
  done
} | lake env lean --stdin
{ cat "$global_audit"
  for name in second_minor stiffness pair_slack form_margin physical_margin window_factor
  do
    echo "#print axioms TectYM.PlaquetteGlobalAudit.$name"
  done
} | lake env lean --stdin
{ cat "$joint_limit"
  for name in log_loss shift_factor scaled_quartic correction_remainder first_shell scale_volume
  do
    echo "#print axioms TectYM.PlaquetteJointLimit.$name"
  done
} | lake env lean --stdin
{ cat "$joint_audit"
  for name in short_step majority_margin filtered_rate grid_absorption cubic_average gaussian_limit
  do
    echo "#print axioms TectYM.PlaquetteJointAudit.$name"
  done
} | lake env lean --stdin
{ cat "$spatial_kernel"
  for name in same_normal grid_alias phase_sum contrast_sum contrast_floor image_scale
  do
    echo "#print axioms TectYM.PlaquetteSpatialKernel.$name"
  done
} | lake env lean --stdin
{ cat "$spatial_audit"
  for name in strict_peak two_insertions pure_fourth mixed_fourth positive_tail first_pair
  do
    echo "#print axioms TectYM.PlaquetteSpatialAudit.$name"
  done
} | lake env lean --stdin
{ cat "$gaussian_window"
  for name in relative_error positive_signal depth_budget first_product gaussian_shift quartic_gain
  do
    echo "#print axioms TectYM.PlaquetteGaussianWindow.$name"
  done
} | lake env lean --stdin
{ cat "$gaussian_audit"
  for name in perron_power contour_margin saddle_square saddle_six pure_trace mixed_trace
  do
    echo "#print axioms TectYM.PlaquetteGaussianAudit.$name"
  done
} | lake env lean --stdin
{ cat "$quartic"
  for name in doublet variance angular_slope mixing_error negative_quartic grid_difference
  do
    echo "#print axioms TectYM.PlaquetteQuartic.$name"
  done
} | lake env lean --stdin
{ cat "$quartic_audit"
  for name in axis_product axis_feedback cubic_projection clock_log stencil mixed_margin
  do
    echo "#print axioms TectYM.PlaquetteQuarticAudit.$name"
  done
} | lake env lean --stdin
{ cat "$mixed_quartic"
  for name in quintic_projection cube_multiplicity incidence_square mixed_log mixed_contrast strict_sign
  do
    echo "#print axioms TectYM.PlaquetteMixedQuartic.$name"
  done
} | lake env lean --stdin
{ cat "$mixed_audit"
  for name in cut_count haar_recursion box_factor cross_feedback reference log_bound
  do
    echo "#print axioms TectYM.PlaquetteMixedAudit.$name"
  done
} | lake env lean --stdin
{ cat "$two_axis"
  for name in secular_subtract lower_barrier shared_margin logarithm full_plane central_square
  do
    echo "#print axioms TectYM.PlaquetteTwoAxis.$name"
  done
} | lake env lean --stdin
{ cat "$two_axis_audit"
  for name in axial_factor trial_slack trial_gain schur_budget log_cancellation finite_barrier
  do
    echo "#print axioms TectYM.PlaquetteTwoAxisAudit.$name"
  done
} | lake env lean --stdin
{ cat "$double_seam"
  for name in parity seam_product time_feedback product_lead margin ordered
  do
    echo "#print axioms TectYM.PlaquetteDoubleSeam.$name"
  done
} | lake env lean --stdin
{ cat "$seam_audit"
  for name in quotient graph_feedback disconnected crossing_margin product_error large_clock
  do
    echo "#print axioms TectYM.PlaquetteSeamAudit.$name"
  done
} | lake env lean --stdin
{ cat "$near_seam"
  for name in rate_identity lower_slack upper_slack product_increment radial cone_budget
  do
    echo "#print axioms TectYM.PlaquetteNearSeam.$name"
  done
} | lake env lean --stdin
{ cat "$near_audit"
  for name in lower_det upper_det compress zero_axis radial product
  do
    echo "#print axioms TectYM.PlaquetteNearAudit.$name"
  done
} | lake env lean --stdin
{ cat "$thin_axis"
  for name in tilt joint_loss square_margin certificate product coverage
  do
    echo "#print axioms TectYM.PlaquetteThinAxis.$name"
  done
} | lake env lean --stdin
{ cat "$plane_audit"
  for name in cycle_difference exchange_balance upper_cost joint_margin log_budget thin_route
  do
    echo "#print axioms TectYM.PlaquettePlaneAudit.$name"
  done
} | lake env lean --stdin
{ cat "$three_axis"
  for name in lower_det upper_det pair_weight square_contrast joint_diagonal rate_product
  do
    echo "#print axioms TectYM.PlaquetteThreeAxis.$name"
  done
} | lake env lean --stdin
{ cat "$cube_audit"
  for name in root_balance anchor_floor reverse_paths lower_row upper_row double_weights
  do
    echo "#print axioms TectYM.PlaquetteCubeAudit.$name"
  done
} | lake env lean --stdin
{ cat "$third_axis"
  for name in group_balance group_floor balanced_flow stationary_loss tilt product
  do
    echo "#print axioms TectYM.PlaquetteThirdAxis.$name"
  done
} | lake env lean --stdin
{ cat "$marginal_audit"
  for name in contrast trial_margin rescale pair_square isolated lower_budget
  do
    echo "#print axioms TectYM.PlaquetteMarginalAudit.$name"
  done
} | lake env lean --stdin
{ cat "$shifted_cost"
  for name in shared_product common_pole decreasing_term square_contrast seam_expansion corner_product
  do
    echo "#print axioms TectYM.PlaquetteShiftedCost.$name"
  done
} | lake env lean --stdin
{ cat "$triple_rate"
  for name in central_cut no_middle feedback product_drift two_paths chain_lower
  do
    echo "#print axioms TectYM.PlaquetteTripleRate.$name"
  done
} | lake env lean --stdin
{ cat "$triple_audit"
  for name in transformed_derivative clock_word double_difference log_contrast corner_total other_block
  do
    echo "#print axioms TectYM.PlaquetteTripleAudit.$name"
  done
} | lake env lean --stdin
{ cat "$triple_radius"
  for name in plane_gap contrast_gain rank_reduction log_feedback seam_coefficient final_margin
  do
    echo "#print axioms TectYM.PlaquetteTripleRadius.$name"
  done
} | lake env lean --stdin
{ cat "$radius_audit"
  for name in disk_price plane_test pole_price direct_saving feedback absolute_loss
  do
    echo "#print axioms TectYM.PlaquetteRadiusAudit.$name"
  done
} | lake env lean --stdin
{ cat "$q2_equality"
  for name in characteristic mixed_numerator balanced_factor sharp_constant rectangle seam_discriminant
  do
    echo "#print axioms TectYM.PlaquetteQTwoEquality.$name"
  done
} | lake env lean --stdin
{ cat "$q2_audit"
  for name in congruence_form imbalance tangent moment diagonal_series single_series symmetric_weight
  do
    echo "#print axioms TectYM.PlaquetteQTwoAudit.$name"
  done
} | lake env lean --stdin
{ cat "$common_seam"
  for name in double_projection square_bracket harmonic_rectangle range_lower range_upper rationalized radical_numerator corner coefficient_margin
  do
    echo "#print axioms TectYM.PlaquetteCommonSeam.$name"
  done
} | lake env lean --stdin
{ cat "$common_audit"
  for name in second_cut mass_log middle_balance root_identity error_identity coalescence bracket_factor log_terms reserve
  do
    echo "#print axioms TectYM.PlaquetteCommonAudit.$name"
  done
} | lake env lean --stdin
{ cat "$pi_strip"
  for name in scalar_part compression harmonic reserve_polynomial chain slope curvature pair_root margin
  do
    echo "#print axioms TectYM.PlaquettePiStrip.$name"
  done
} | lake env lean --stdin
{ cat "$strip_audit"
  for name in pivot_det metric feedback determinant reciprocal slope_poly slope_large retained saving
  do
    echo "#print axioms TectYM.PlaquetteStripAudit.$name"
  done
} | lake env lean --stdin
{ cat "$all_common"
  for name in lead_cubic scalar_bracket relative_pencil variation two_edges inner_coefficient inner outer scale
  do
    echo "#print axioms TectYM.PlaquetteAllCommon.$name"
  done
} | lake env lean --stdin
{ cat "$all_audit"
  for name in balanced numerator increment residual minor cofactor imbalance radical clock inner outer
  do
    echo "#print axioms TectYM.PlaquetteAllAudit.$name"
  done
} | lake env lean --stdin
{ cat "$fixed_infimum"
  for name in normalization originSlopes commonSlope transverseSlope outerSurplus stripSurplus gridPassage largePeriod discard excludeAway
  do
    echo "#print axioms PlaquetteFixedInfimum.$name"
  done
} | lake env lean --stdin
{ cat "$fixed_audit"
  for name in meanStart scalarFeedback derivativeSigns rectangleIdentity transverseGain localPassage distantCompetitor localCompetitor slopeAfterAverage tinyShift
  do
    echo "#print axioms PlaquetteFixedAudit.$name"
  done
} | lake env lean --stdin
{ cat "$first_shift"
  for name in jointCut isolatedThird centered twoFaceNorm commonLinkNorm cubicDifference feedback squareDerivative subtractDenominator transfer
  do
    echo "#print axioms PlaquetteFirstShift.$name"
  done
} | lake env lean --stdin
{ cat "$shift_audit"
  for name in maskSum restoreLog projector recouple sharedGram countNeighbors cancelVolume determinantResponse conversion signRange
  do
    echo "#print axioms PlaquetteShiftAudit.$name"
  done
} | lake env lean --stdin
{ cat "$coupling_ray"
  for name in normalize shareError mixedRoot mixing angle rayValue shift truncation compareRays corner
  do
    echo "#print axioms PlaquetteCouplingRay.$name"
  done
} | lake env lean --stdin
{ cat "$ray_audit"
  for name in symmetricWeight vacuum projectCube planeSlope planeSecond polarize flux lossSplit strictLoss corner
  do
    echo "#print axioms PlaquetteRayAudit.$name"
  done
} | lake env lean --stdin
{ cat "$ray_optimum"
  for name in switch uniqueRoot scale contact invertLoss slack increments edgeBound edgeMaximum strictCorner
  do
    echo "#print axioms PlaquetteRayOptimum.$name"
  done
} | lake env lean --stdin
{ cat "$optimum_audit"
  for name in cubic edgeLow edgeHigh margin slack factor difference product strong switch
  do
    echo "#print axioms PlaquetteOptimumAudit.$name"
  done
} | lake env lean --stdin
{ cat "$switch_shift"
  for name in temporal cumulant loggedCube cut rate exchange difference response denominator ordering
  do
    echo "#print axioms PlaquetteSwitchShift.$name"
  done
} | lake env lean --stdin
{ cat "$switch_audit"
  for name in pair corner logDisk cubic mixed numerator tie slope uniform separation
  do
    echo "#print axioms PlaquetteSwitchAudit.$name"
  done
} | lake env lean --stdin
{ cat "$switch_global"
  for name in tie cubicSlope originGain singleCost pairTrial quadraticTest bestAxis bracketGain divide originSplit
  do
    echo "#print axioms PlaquetteSwitchGlobal.$name"
  done
} | lake env lean --stdin
{ cat "$optimum_check"
  for name in common transverse switchDifference reduction angular direction balanced restoring origin uniform
  do
    echo "#print axioms PlaquetteOptimumCheck.$name"
  done
} | lake env lean --stdin
{ cat "$switch_curve"
  for name in incidence numerator polynomial tie correction slope shift residual convert selection
  do
    echo "#print axioms PlaquetteSwitchCurve.$name"
  done
} | lake env lean --stdin
{ cat "$curve_audit"
  for name in compression recurrence extract seam normalized tieSlope cubic transverse move convert
  do
    echo "#print axioms PlaquetteCurveAudit.$name"
  done
} | lake env lean --stdin
{ cat "$normalization"
  for name in endpoint lastLoss pointwise seamFactor chordSlope transverseOrder contact sameLeading otherCompetitor missingCosines
  do
    echo "#print axioms PlaquetteNormalization.$name"
  done
} | lake env lean --stdin
{ cat "$response"
  for name in powerLoss pencil fourLog angle twoRadii fourMotion cubicMotion movingRoot rootError
  do
    echo "#print axioms PlaquetteFiniteResponse.$name"
  done
} | lake env lean --stdin
```

The projection corner in the momentum audit uses no axioms.
The spatial identities `same_normal` and `grid_alias` use only `propext`.
The mixed audit cut_count uses only propext and Quot.sound.
The expected list for every other declaration is
`[propext, Classical.choice, Quot.sound]`. The earlier six establish a weighted
row inequality, a finite scan estimate and four scalar implications.
The conditional gradient inequality, spectral facts, compactness and
measure-theoretic reductions in the [audit](../notes/variance-audit.md)
remain analytic inputs. The second six cover a radical margin, two
recurrences in one identity, their comparison by induction, the
closed formula, its growth and the cancellation of positive gradient
norms. The analytic derivation of the recurrences and the limiting
argument require separate verification. The third six cover a Haar
centering inequality, the spatial margin, paired ratio, spectral window,
moment positivity and momentum scaling. They take the local inequalities
and spectral assumptions as inputs. The Gibbs limit and the Markov
property are analytic. The fourth six check packing, two staples, the
noise sum, the witness inequality, window weight and moment floor.
The spatial estimate, conditional law and limiting construction
require mathematical review. The fifth six check the scalar replacement
inequality, coloring bound, Poisson rates, noise comparison, null-space
estimate and spectral minorant. They do not formalize the probability
laws or construct the quotient. The sixth six check a harmonic
inequality, radius loss, contraction bound, separation, a Cauchy
estimate and branch visibility. Harmonic analysis, the operator
coordinates, resolvent, Perron identity and limit arguments remain
analytic. The seventh set covers the doublet ratio, local sum, graph
bounds, stationary second derivative, two-moment witness and ratio
defect. They take the operator bounds as hypotheses. The earlier
PlaquetteBand file gives two unused-variable warnings.
The eighth set covers vacuum cancellation, shared-pair algebra,
the coefficient sign, graph constants, relative error and the
amplitude ratio. The vacuum cancellation proof reports one
unused-variable warning. The graph construction and Wilson
integrals remain analytic. The ninth set covers the symmetric cost,
the connected response identity, a sign bound, the cube prefactor,
contour constants and relative error. It assumes the infinite sums
and operator estimates proved in the accompanying note. The tenth
set checks scalar character costs, the outer gap, the weight test,
the inner gap and two diagonal inequalities. The Fourier chart,
projection and limiting dispersion arguments remain analytic.
The eleventh set checks the right transfer cost, the quotient rule
algebra, the differentiated idempotent, the quadratic weight error,
tail conversion and the two-error comparison. The twelfth set checks
tail addition, the two cube polynomials, the diagonal identity,
curvature margins, rate division and mass bounds. The thirteenth
set checks the full-row contour constant, generating functions,
the rate denominator and the grid error. The fourteenth set tests
the cosine loss, sign correction, rate and energy margins, a seam
determinant and an overlap implication. The fifteenth set covers
a principal minor, two form inequalities, the scaled margins and
the window-to-time coefficient. The sixteenth set covers
logarithm control, exponent and quartic scaling, a remainder
identity, the nearest shell and the volume factor. The seventeenth
set covers a periodic step, binomial and product inequalities,
the grid bound and correction algebra. The eighteenth set covers
phase cancellation, lattice aliases, two finite sum bounds,
a contrast implication and coefficient scaling. The nineteenth
set covers signed strictness, the center offset, polynomial identities
and two lower-bound implications. The twentieth set covers
relative comparisons, depth, the series product, the complex
translation identity and a quartic bound. The twenty-first set checks
the Perron power, contour margin, quadratic and sixth-order identities,
and pure and mixed traces. The twenty-second set checks the doublet sum,
centered squares, the angular slope, left-right errors, the sign margin
and a grid difference. The twenty-third set checks contrast identities,
the Haar projection factor, the logarithm, the four-point difference
and a mixed sign margin. The twenty-fourth set covers the fifth-order
projection, repeated faces, the incidence polynomial, logarithm algebra,
the directional contrast and the sign implication. The twenty-fifth set
checks a cut inequality, the radial recursion, a box identity, the
crossed product, the reference numerator and a sign implication.
The twenty-sixth set covers subtraction of the secular equations,
two lower bounds, the logarithm and two sign implications.
The twenty-seventh checks the axial polynomial, trial margins,
a triangular norm bound, log cancellation and a period inequality.
The twenty-eighth checks the parity factor, the exact ordered product,
feedback, the polynomial and two margin implications.
The twenty-ninth checks the tangent identity, feedback, vacuum
cancellation, crossing and drift budgets and a large-clock estimate.
The thirtieth checks two product identities, the lower and upper
polynomial margins, the radial inequality and the crossing budget.
The thirty-first checks both determinant margins, a compression
identity, a zero-coupling implication and two algebraic identities.
The thirty-second checks the tilt, loss identity, determinant margin,
completion of a square, product identity and a coverage implication.
The thirty-third checks scalar steps for cycle balance, similarity,
the two loss bounds, logarithmic comparison and strip coverage.
The thirty-fourth checks two corner determinant inequalities,
the pair weights, a diagonal identity and the rate product.
The thirty-fifth checks the root identity, its scalar lower bound,
path reversal, two row comparisons and corner weights.
The thirty-sixth checks the grouped balance and floor, potential
cancellation, stationary loss identity, the original row defect
and a product identity.
The thirty-seventh checks the rate product, a trial margin,
the rescaling identity, the pair radical and two corner budgets.
The thirty-eighth checks the common rate product, common pole,
decreasing term, square contrast and both corner expansions.
The thirty-ninth checks two cut identities, feedback, product drift,
the combination of two path types and a lower bound.
The fortieth checks the transformed denominator, clock polynomial,
mixed difference, log contrast and both product formulas.
The forty-first checks the plane gap, contrast, rank reduction,
log feedback, seam coefficient and final margin.
The forty-second tests the two-coordinate estimate, plane determinant,
pole identity, direct saving, feedback and absolute loss.
The forty-third tests the characteristic polynomial, derivative
numerators, balanced factor, sharp inequality and rectangle identity.
The forty-fourth checks the form, the imbalance inequality, two
scalar bounds, two series residuals and the symmetric weight.
The forty-fifth checks the compression, two differences, two
inequalities, two quadratic identities, the corner and the sign.
The forty-sixth checks the signed cuts, mass logarithm,
determinant, root identities, brackets and a margin.
The forty-seventh checks compression, mixed differences,
the radical, its slope and curvature bounds and a margin.
The forty-eighth checks the elimination, metric, determinant,
reciprocal, two slope bounds, harmonic difference and saving.
The forty-ninth checks the cubic, scalar difference, two pencil
identities, edge combination, inner and outer bounds and scale.
The fiftieth checks the balanced and unequal cases, rectangle
increment, cubic residual, minors, rank-one bound, radical,
temporal inequality and the two margins.
The fifty-first checks normalization, origin slopes, intervals
for derivatives, global separation and grid comparisons.
The fifty-second checks the mean bound identity, feedback, signs,
the rectangle surplus, slopes, passage and finite comparisons.
The fifty-third checks the cut identities, Gram factors, cancellation,
derivative factor, denominator subtraction and final sign transfer.
The fifty-fourth checks mass and log terms, projections, path counts,
cancellation, response and scalar bounds.
The fifty-fifth checks normalization, the two mixed derivatives,
angle conversion, ratio dependence and the corner comparison.
The fifty-sixth checks the symmetric weight and cancellation, cube
factor, quadratic restrictions, loss inequalities and corner value.
The fifty-seventh checks the switch, square bound, contact identity,
inversion, slack and edge estimates of the sharp comparison.
The fifty-eighth checks the cubic, two edge tests, margin, slack,
finite differences and switch in the determinant audit.
The fifty-ninth checks temporal and log terms, the exchange
identity, cancellation and strict ordering of the first finite split.
The sixtieth checks local weights, determinant coefficients, the
common value and the improved comparison under the error hypotheses.
The sixty-first checks local slopes, a trial below the larger root,
the bracket gain and the normalized lower bound under scalar hypotheses.
The sixty-second checks identities for the slopes, Schur reduction,
direction bounds and scalar comparisons.
The sixty-third checks the retained polynomial, the radical and
scalar implications for the switch displacement and selection.
The sixty-fourth checks the contact recurrence, derivative algebra,
comparison margins and the square root conversion.
The sixty-fifth checks the endpoint, ordered loss, metric comparisons,
slopes, tie polynomial, first shift and corrected edge.
The sixty-sixth checks the scalar losses, the pencil inequality,
the stencil and motion algebra and the scalar root error.
Infinite-dimensional
analytic arguments remain subject to mathematical review.

[Back to TECT-YM](../README.md)
