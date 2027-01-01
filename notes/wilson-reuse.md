# Interim review of Wilson lattice results and earlier work

**1 January 2027.** The most direct overlap with earlier work is the
isotropic dispersion calculation. The highest priority for a spectral
claim is to compare precise hypotheses on the full state space.
The two-coupling optimization remains a separate comparison question.
These judgments concern fixed lattice spacings. No priority is claimed.

## What was reviewed

The following map uses the published arguments and their corrections.
It compares the scope of the results. The executable verification in
this review covers only the identities below. Earlier analytic estimates
remain subject to independent review. A reference read only in abstract
form identifies related work and supplies no premise.

| Stage | Project result and evidence | Comparison and remaining question |
| --- | --- | --- |
| Fixed background | [Heat representation](../evidence/heat-and-reflection.md). The inverse shifted square fails a necessary sign test for a positive heat mixture on the full half-line. | For a positive shift it increases at zero. At zero shift it is concave there. These are elementary checks. A replacement resolvent changes the hypothesis. |
| Physical sectors | [Twist correction](../evidence/twist-correction.md) and [winding bands](../evidence/winding-bands.md). Projection precedes the logarithm. Keep motion within a degenerate band. | The Fourier identity below is established prior work. It gives no bound on survival in a winding band. |
| Path estimates | [Wilson paths](wilson-sewing.md) and [centered transfer](centered-transfer-audit.md). Within the original box $0\le s\le0.7$, $0\le t\le1.3$, the centered norm bound $15/16$ for $N\ge2$ requires $6s+t\le1.729$ here. | [Lüscher, Proposition 1](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf#page=7) concerns transfer positivity. That property alone supplies no such numerical bound. [Kelvin labels](../evidence/kelvin-and-refinement.md) organize turns on the original graph. They give no microscopic derivation. |
| Vacuum and fluctuations | [Local limit](plaquette-limit.md) and [normalized sum](fluctuation-audit.md). The latter uses the inverse square root of spatial volume. | [Osterwalder and Seiler](https://www.sciencedirect.com/science/article/pii/0003491678900398) give a strong-coupling precedent. Abstract only. Compare the limiting state, observable and positive spectral weight separately. |
| Lowest energy | [Stationary threshold](global-audit.md). For the infinite-volume conclusion the starting cubes have $N\ge5$, $0<s\le2^{-62}$, $0<t\le1.3$. A minimum at zero momentum need not give a normalizable threshold vector. | [Schor 1983](https://www.sciencedirect.com/science/article/pii/0550321383906090) and the 1984 work below are precedents for isolated states. Abstracts only. Check the sector, isolation above the branch and exclusion of states below it separately. |
| Space and time | [Joint limit](joint-audit.md) and [relative error](gaussian-audit.md) distinguish fixed $n/N^2$ from large displacements at infinite volume. | [Seo and Ukawa](https://www.sciencedirect.com/science/article/pii/0370269382903550) studied off-axis plaquettes. Abstract only. Match scaling, overlap, periodic images and relative errors before using any estimate. |
| Dispersion and comparison | [Momentum dependence](momentum-audit.md) and [the moving optimum](curve-audit.md). The normalized mixed energy difference compares a limiting value near zero with a value at $(0,\pi,\pi)$. | [Kimura and Ukawa](https://www.sciencedirect.com/science/article/abs/pii/0550321382900815) are an earlier dispersion reference, checked in abstract only. The explicit comparison here uses Münster. The switch is in an optimum of a normalized quantity. It does not locate a new vacuum or a thermodynamic phase transition. |

For the switch, the squared coupling ratio lies in $[0.71,0.75]$.
The crossing of the two values has an explicit small-coupling bound.
Identifying their minimum with the full infimum still uses an
existential smallness threshold. Neither a finite momentum grid nor a
different denominator is covered automatically. The most useful next
check is to compare the exact state space and coupling hypotheses in
the 1984 spectrum result before treating any spectral step as new.

The [continuum problem](https://www.claymath.org/wp-content/uploads/2022/06/yangmills.pdf#page=6)
requires a quantum theory on four-dimensional Euclidean space.
Infinite spatial volume at fixed positive spacings leaves a regulator
in place. Derivation of the Wilson measure and dynamics from TECT
also remains open.

## An isotropic test of the dispersion calculation

A known strong-coupling series gives a useful test of the momentum
calculation. Four scalar coefficients agree. The comparison needs
the momentum-dependent scalar on the three-dimensional orientation
space, even though it cancels from some mixed differences.

## Sources and scope

* G. Münster, *Nuclear Physics B* **256** (1985), 67–76,
  [Eqs. (26)–(28), (35)–(37) and Table 1](https://www-library.desy.de/preparch/desy/postpr/1985/desy85-007.pdf#page=6).
  Compare the SU(2) column and the three-state matrix only at
  orders four and six in the character parameter.
* J. Langelage, G. Münster and O. Philipsen,
  [Eqs. (1) and (16)](https://arxiv.org/pdf/0805.1163#page=8).
  Use only the local Wilson character convention.
* P. de Forcrand and L. von Smekal,
  [Eq. (10)](https://arxiv.org/pdf/hep-lat/0107018#page=3).
  A separate finite check below concerns the binary Fourier transform.
* The [disk calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ac4098bfc493d89b9e27dacf8e5c07f7b83ce4d7/notes/switch-audit.md)
  in Sections 1–2 supplies the local weights. Section 2 of the
  [two-coupling calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ac4098bfc493d89b9e27dacf8e5c07f7b83ce4d7/notes/switch-curve.md)
  specifies their separate bidegrees. We take those weights as inputs.

The Euclidean four-dimensional hypercubic lattice has a cubic spatial
slice. Keep dynamical SU(2) links, the gauge-invariant Haar space,
all representations and no gauge fixing. Use periodic spatial cubes
with the stationary, time-reflection invariant path and take the
thermodynamic symbol. The centered spatial plaquette is a fundamental
half trace. With fixed spatial spacing $\ell$ and time step $a$,
physical time is $na$, momentum is $p/\ell$ and $\hbar=1$.
For an eigenvalue $r$ of the transfer divided by its actual Perron
value, $aE=-\log r$. We compare the dispersion in lattice units.
Only momentum-independent scalar multiples of the identity may be
discarded here.

## Verification

Set the bare spatial and temporal coefficients $s=t=\beta$ in the
homogeneous motion polynomials. For the conventional SU(2) action
$\beta=4/g_0^2$. Denote the spin-half character parameter by $z$.
It is distinct from the ratio $(s/t)^2$ and the bare variable $s/4$.
Dividing the modified Bessel series term by term gives
$$
 z=I_2(\beta)/I_1(\beta)
 =\beta/4-\beta^3/96+\beta^5/1536-\beta^7/23040+O(\beta^9).
$$
This reproduces the character check without a thermal mass input.

Let $X_i=\sin^2(p_i/2)$, $c_i=\cos(p_i/2)$, $P=4\sum_i X_i$.
Use $A_{ij}=4c_i c_j$ for $i\ne j$, $A_{ii}=0$ and diagonal
$B_{ii}=2-4X_i$. The adjacent-face matrix has diagonal
$4-P+4X_i$ and the same off-diagonal as $A$. Hence the adjacent,
opposite and additional perpendicular matrices are
$$
 J=A-B-PI+6I,\qquad O=B,\qquad J_\perp=A.
$$
This retains the sign conjugation when an angle shifts by $2\pi$.
In units $U=(\beta/4)^4$, the three weights in this order start at
one. Their coefficients of $\beta^2$ are
$$
 j=-7/48-1/12=-11/48,\quad
 o=12/16-7/24=11/24,\quad b=10/16-7/24=1/3 .
$$
Thus the log transfer has leading vector $(2,0,-1)$ in the basis
$(A,B,PI)$ and next vector $(j+b,o-j,-j)=(5/48,11/16,11/48)$.
Since $U=z^4(1+\beta^2/6+O(\beta^4))$ and
$\beta^2=16z^2+O(z^4)$, the motion part through degree six is
$$
 z^4(CA+MB+DPI),\qquad
 C=2+7z^2,\quad M=11z^2,\quad D=-1+z^2.
$$
The energy has the opposite sign. This matches the indicated part of
Münster's Eq. (28).

For the scalar branch put $p=(p_1,0,0)$. Remove $2M I$ and treat
$DPI$ separately. In the basis of the first orientation and the
normalized sum of the other two the diagonal is $(-MP,4C)$ and
the squared off-diagonal is $32C^2(1-P/4)$. The upper root satisfies
$$
 (\lambda+MP)(\lambda-4C)-32 C^2(1-P/4)=0,\qquad
 \lambda=8C+qP+wP^2+O(P^3).
$$
It follows that $q=-(M+2C)/3$ and $w=-q(q+M)/(12C)$.
For equal squared half sines the symmetric root is affine in $P$,
so there is no independent $P^2$ term through degree six. In the
convention $fP+g(P^2-3\sum_i(4X_i)^2)$ the axis gives $-2gP^2$
for the quartic part. Therefore $f/z^4=-q-D$ and $g/z^4=w/2$
through the linear term in $z^2$. The coefficients reproduce Table 1.

| Coefficient | $f_4$ | $f_6$ | $g_4$ | $g_6$ |
| --- | --- | --- | --- | --- |
| Recovered | $7/3$ | $22/3$ | $-1/27$ | $-1/36$ |

For the separate twist check let $Z(k)$ be unnormalized trace
weights with binary temporal twists $k$ and zero magnetic twist.
Take the unnormalized flux sectors
$W(e)=2^{-3}\sum_k(-1)^{e\cdot k}Z(k)$, whose ratios to the
zero sector give the convention of Eq. (10). Summing over the two
spectator fluxes kills all twists with a nonzero spectator bit.
The two sums for bit $i$ are $(T+U_i)/2$ and $(T-U_i)/2$ with
$T=Z(0)$ and $U_i$ the single-axis twist. The resulting odd/even
ratio is $(T-U_i)/(T+U_i)$, generally different from $U_i/T$.
A logarithm must follow the projection. The finite identity imports
no infinite-volume or thermal estimate.

Run [the fraction check](../checks/wilson_reuse.py) with Python 3 and
assertions enabled. It divides the Bessel series, evaluates the
basis change and axial recurrence, and checks all eight binary
characters. Wrong sign, missing scalar motion, omitted clock paths
and skipped variable conversion are negative controls.

## Adopted results

Use the character expansion and finite projector identity within the
conventions above. Use the four published coefficients and the
three-state motion vectors as regression tests. The published
numbers enter the program only as comparison targets. The agreement
tests the combination of input weights. It cannot verify each path
weight in isolation.

## Limits and pending checks

The polynomial $s^2t^2(s^2-t^2)$ vanishes on the entire isotropic
line. Even exact agreement there leaves a two-variable ambiguity.
Here $(s/t)^2=1$ lies outside the [contact comparison](https://github.com/TECT-OpenPhysics/TECT-YM/blob/ac4098bfc493d89b9e27dacf8e5c07f7b83ce4d7/notes/curve-audit.md)
window $[0.71,0.75]$. We evaluated formal coefficients only.
No error estimate from that window has been applied at one.

Earlier work also discusses spectral isolation. The
[abstract of Schor's 1984 article](https://inspirehep.net/literature/189976)
is a lead only. No such theorem is used here. This check supplies no
rest energy, order-eight match, uniform analytic remainder, optimizer
switch, global spectral bound, microscopic derivation from TECT,
continuum mass gap or claim of priority. No external review is implied.
