# An independent log-rate test at the triple seam

## 1. Verdict and scope

The [known fourth-order target](https://github.com/TECT-OpenPhysics/TECT-YM/blob/4ff0283d74b6455d108b7bd8aa57b2bdf9c24b8a/notes/triple-rate.md)
survives this internal audit. We obtain its coefficient from a
different eigenvalue equation with no even interaction vertices.
We also test both double-seam candidates without importing a
previous energy inequality. The extra margins below are exploratory.

Use four-dimensional Euclidean dynamical SU(2) Wilson links, the full
gauge-invariant row over product probability Haar measure, all spins,
no gauge fixing, and a stationary two-sided time direction reflected
at zero. Take even spatial periods $N\ge6$ and the limiting dispersion
along even grids. The exact triple seam does not occur on odd grids.
Keep spacings $\ell,a>0$, time $na$, physical momentum $p/\ell$ and
$\hbar=1$. The couplings satisfy
$$
 0<s\le 2^{-62},\qquad 0<t\le13/10.
$$
Let $k=I_2(t)/I_1(t)$, $x=k^2$, $j=I_3(t)/I_1(t)$,
$b=x^2$, $\beta=(s/4)^4$, $w=\beta^2$. For the least centered
energy put $r(p)=\exp(-aE(p))/b$. Write $T=r(\pi,\pi,\pi)$,
$A=r(\pi,0,0)$, $D=r(\pi,\pi,0)$ and $\mathcal P=TA-D^2$.

For fixed positive $t$ and $2s<t$ we recover
$$
 \mathcal P=s^4 C(t)+R,\qquad
 C(t)>\frac1{32}+\frac{11}{32}x+0.46x^2,\qquad
 |R|<1.25\cdot10^{-7}s^4.                                      \tag{1}
$$
The residual is of order six, with its explicit bound in Section 6.
The physical product difference has fourth coefficient $k^8 C(t)$.
The energy saving $2E(\pi,\pi,0)-E(\pi,\pi,\pi)-E(\pi,0,0)$
has fourth coefficient $C(t)/a$. For the **whole** box at this
point we find, with $\alpha=s^2 A_2$ defined below,
$$
 \boxed{\mathcal P>\min(7.99\beta,\ 7.9\alpha+15.7w)>0.}          \tag{2}
$$
The minimum matters when the couplings shrink together. No
fixed-line expansion across a change of winner is assumed.

We share the free harmonics and physical band identification of the
[momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/4ff0283d74b6455d108b7bd8aa57b2bdf9c24b8a/notes/momentum-audit.md),
the analytic graph and coefficient stabilization of the
[curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/4ff0283d74b6455d108b7bd8aa57b2bdf9c24b8a/notes/curvature-audit.md)
and the Fourier error bound of the
[mixed audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/4ff0283d74b6455d108b7bd8aa57b2bdf9c24b8a/notes/mixed-audit.md).
The last error bound is needed below for selecting lines and testing
the other double block. We do not use its error in place of the
fourth-order computation.

## 2. A different spectral equation

Let $\chi_f$ be a full plaquette trace and $U=\sum_f\chi_f/2$.
The temporal operator $A_t$ has normalized kernel proportional to
$\exp(t X\cdot Y)$ per link on unit quaternions. The physical transfer
is $K=M A_t M$ with $M=\exp(sU/2)$. Its positive Haar-unit Perron
vector $\Omega$ and eigenvalue $\Lambda$ give stationary transition
$K(\Omega f)/(\Lambda\Omega)$ in the row of density $\Omega^2$.
Multiplication by $\Omega$ takes the centered row onto the complement
of the Perron line. Thus the scalar to subtract in a divided log rate
is exactly $\log\Lambda$.

At fixed finite volume let $B=A_t/b$, and let $P$ project onto all
square traces in the sector even under each center sheet. At zero
spatial coupling the eigenvalue of $B$ on $P$ is one. On $Q=1-P$
the vacuum has value $1/b$ and the remaining multipliers are at
most $x<1/9$. These follow from the link eigenvalues
$I_{n+1}/I_1$ at twice spin $n$, the bivalent singlet rule and the
free gap. The full physical band theorem puts all three divided
rates at each momentum in $[127/128,129/128]$ with every other
centered rate at most $73/128$, including the other sheet sectors.
We need only finite-volume similarity for computing coefficients.

The raw eigenvalue equation for $M K M^{-1}/b$ is
$e^{sU}Bv=e^y v$. Introduce $w'=(e^y+B)v/2$ and
$$
 V=2\tanh(sU/2)=sU-s^3 U^3/12+O(s^5),\qquad
 h_y(z)=\frac{e^y+z}{2(e^y-z)}.
$$
Then $Vw'=(e^y-B)v$. Writing $L_y=Q h_y(B)Q$ on the complement,
we have $Qw'=L_y Vw'$ and
$$
 2\tanh(y/2)Pw'=P V(I-L_yV)^{-1}Pw'.
$$
All inversions are local at fixed $t,N$. In particular the vacuum
has been retained and $L_y$ is zero on the entire square space.
Use $h=h_0$, $d(z)=z/(1-z)$ and $e(z)=z/(1-z)^2$. The identities
$$
 h(z)=1/2+d(z),\qquad \partial_y h_y(z)|_0=1/4-h(z)^2=-e(z)
$$
fix both the sign and the square in the denominator.

Work before Fourier compression. Each free projection and cut
commutes with independent spatial link sign flips. The odd faces
in a word, including both exterior marks, have no binary boundary.
Through seven occurrences they are empty or one cube. To see this,
dual edge marks have zero elementary circulation. A nonzero period
requires at least $N^2$ edges by translation of parallel periods.
Otherwise they are a cut of a binary vertex coloring. Every
nonconstant coordinate slice costs at least four internal edges,
so at most one slice in each direction is nonconstant. All constant
slices have the same color by intersection through another axis.
The other color fits in a single vertex. This also eliminates odd
degrees through five.

Now $y=O(s^2)$ and $2\tanh(y/2)=y+O(s^6)$.
On a symmetry line the quadratic coefficient is
$S=P U L_0 U P$ and the quartic coefficient is
$$
 Y_4=P\{U L_0 U L_0 U L_0 U-(U^3 L_0 U+U L_0 U^3)/12\}P
       + S' S,\qquad S'=P U L'_0 U P.                         \tag{3}
$$
The product of the last two operators is evaluated on that line. In deriving (3), $2\tanh(y/2)-y=O(s^6)$
and the shift of $L_y$ in a quartic term costs at least degree six.
The fixed characters used below have no unresolved matrix rotations.
For log rates the Perron subtraction cancels exactly in both
comparisons, independent of its volume dependence.

### Quadratic values and derivative

Different exterior faces require both faces as insertions. The
ordering with a doubled face at each end meets only in the vacuum.
The other ordering gives $h(b)$ if the links are disjoint.
Indeed $h(1/b)=-h(b)$. On a common link the replacement is
$(h(x)+3h(xj))/4$ by the singlet and spin-one weights below.
The derivative does not share the vacuum cancellation. The uniform
background off the diagonal reduces to a scalar at every nonzero
character, since the all-ones matrix kills those characters.
Consequently on the lines of interest
$$
 S=uI+A_2J,\qquad S'=vI-B_2J,\qquad
 A_2=\frac{d(x)+3d(xj)-4d(b)}{16},\quad
 B_2=\frac{e(x)+3e(xj)-4e(b)}{16}.
$$
Here $J$ sums the twelve neighbors sharing a link.
No bound on the scalars $u,v$ is needed.

## 3. Phase, line and path tests

Use centers displaced by $\sum_{l\ne i}e_l/2$ for normal $i$.
Two factors $N^{-3/2}$ cancel the origin sum. Reciprocally shifting
a principal angle conjugates by the center signs. At angle $\pi$,
reflection kills links between its normal and the other two.
The first normal at the axis is isolated, and the other two give
the symmetric and antisymmetric lines by exchange. At the double
seam the first two normals have the same diagonal value and at
the triple seam all three coincide. The argument also applies to
a directed graph over square coordinates.

Write $A_s,A_i,A_a$ for the three axial candidates in symmetric,
isolated and antisymmetric order, $D_1$ for either of the first
two double entries and $D_3$ for the remaining one. Use
$\Delta Y=Y_T+Y_{A_s}-2Y_{D_1}$ and
$\nabla Y=Y_{A_s}-Y_{A_i}$ for fixed-line comparisons.
The four parallel steps give $J_{ii}=2\sum_{l\ne i}\cos p_l$.
The perpendicular steps $J_\perp$ have off-diagonal entries
$4\cos(p_i/2)\cos(p_l/2)$. Opposite cube displacement $O$ is
diagonal with $O_{ii}=2\cos p_i$.

| line | $J$ | $J_\perp$ | $O$ |
|---|---:|---:|---:|
| $T$ | -4 | 0 | -2 |
| $A_s$ | 4 | 4 | 2 |
| $A_i$ | 4 | 0 | -2 |
| $A_a$ | -4 | -4 | 2 |
| $D_1$ | 0 | 0 | -2 |
| $D_3$ | -4 | 0 | 2 |

Thus $\Delta S=\nabla S=0$, $\Delta(S'S)=-32 A_2 B_2$
and $\nabla(S'S)=0$. In particular no extra rate product drift
may be subtracted from (3). The log ratio starts at degree four
and the denominator product starts at one. Its fourth coefficient
therefore equals that of the divided product difference itself.

## 4. Cube and repeated-face checks

### Distinct faces

For the six distinct faces of a cube, after one to three insertions
the boundary of the processed patch has six or eight edges. A link
already traversed twice must be in the singlet because no later
face will use it. The Haar product including the four insertion
halves is $1/256$. For example orient the sphere consistently.
Each of the twelve link integrals pairs a fundamental with its
conjugate and supplies $1/2$. Each of eight independent vertex
index loops gives two, and four half traces contribute $2^{-4}$.

For a particular order let $l,m,r$ be $h(x)$ or $h(x^2)$ at
the three cuts. Formula (3) gives the weight
$lmr-(l+r)/12$, including the two cubic vertices. If the three
boundary exponents are written as a string of ones and twos,
the counts are

| pair | 111 | 121 | 122 | 221 | 222 |
|---|---:|---:|---:|---:|---:|
| opposite | 16 | 8 | 0 | 0 | 0 |
| adjacent | 8 | 6 | 4 | 4 | 2 |

For a patch with $n$ selected faces and $i$ internal adjacencies
the exponent is $2n-i-2$. The companion check counts all $4!$
orders per pair. With $u=h(x)$ and $v=h(x^2)$, for example,
the opposite sum is $16u^3+8u^2v-4u$. Expanding both rows gives
$$
 P_o=\frac{(1+x)^4(1+8x+x^2)}{(1-x^2)^3},\qquad
 P_a=\frac{1+8x+26x^2+36x^3+26x^4+8x^5+x^6}{(1-x^2)^3}.
$$
Both comparisons take $(P_o+P_a)/64$. This computation sums
only odd vertices and provides an alternative to counting blocks
of the exponential.

### Three faces and the middle projection

Repeated words have empty odd set. Equal exterior faces contribute
a scalar by cubic symmetry. With distinct exterior faces $f,g$
and no other face, the graph value depends only on whether they
share a link. Each face has a private path, and their possible
common link can be identified by cyclically reordering or reversing
the traces. The free operators act link by link by representation
label. Within the invariant sheet-even space the removed square
projection equals projection onto four occupied fundamental links,
since an invariant four-link circuit here is a square. Thus private
link relabeling introduces no distinction between coplanar and
perpendicular neighbors. All such contributions are a combination
of identity, the all-ones matrix and $J$, hence both tests kill them.

The remaining multiset of insertions is $f,g,q,q$ for a third
face $q$. For each fixed adjacency of $f,g$ retain only the mixed
difference in the two adjacency bits $fq,gq$. Each constant and
linear term summed over $q\ne f,g$ depends just on the first
adjacency, since both degrees are twelve. For now use distinct
shared links. If three faces share the very same link, correcting
the assigned corner value costs an identical value per neighboring
pair, hence only a multiple of $J$. This holds since there are
two further faces on that link and the three private staples have
identical free laws under inversion.

Both cubic terms in (3) have just one cut. If the pair at the cut
is distinct, integration of the omitted squared face over a private
link gives one. For an equal pair only its constant survives on a
private link. Either contribution depends on at most one incidence.
Hence their mixed difference is zero.

For the four linear vertices of (3), split after two insertions.
Eight of the twelve words have only one odd face on the left
including the input. The right side has the same odd face and
a different doubled face. A private link of the doubled face can
be projected to its constant part, since the other side does not
use it and this projection commutes with the middle cut. On a
doubled outside pair the adjoint trace then vanishes. On a distinct
outside pair with a common link, the singlet projection followed by
multiplication by the repeated trace and this private integration
leaves $1/4$ times the odd trace. Indeed integrating the common
link first gives a merged trace times $1/2$, then the private
integration supplies another $1/2$ and cancels the remaining
staple. Equivalently, with the common matrix $U'$ and private
staples $B,C$ the two traces are $\chi(BU'),\chi(CU')$.
The common mean is $\chi(BC^{-1})/2$ and pairing this with
$\chi(BU')$ in $B$ gives $\chi(CU')/4$. The other channel
gives the complementary $3/4$. A private integration acts as
Haar integration of $B$ even if its other links are held fixed.
The disjoint case gives one. What remains is a square trace,
killed by $L_0$. This test would fail for a cut taken on just
one of the three upper states.

The four surviving words are $gqfq,gqqf,qgfq,qgqf$.
Their two outer pairs have independent choices of labels
$(fg,fq)$ on the left and $(fg,gq)$ on the right, meaning a
Cartesian product of choices, not independent representation
samples. Each pair shares at most one link. The third face does
not use this pair's shared link, so its mean and complementary
projections commute with multiplication by the third trace.
The middle state can thus be evaluated with the same labels
on both sides, including when the outer pair is repeated.

### A separate Haar test

Let $S\subseteq\{fg,fq,gq\}$ be the shared links and $L\subseteq S$
the exact set of singlets on the product of three traces. For
$R\subseteq S$ first find the probability that every link in $R$
is a singlet. It is the squared norm after integration over $R$.
In the two copies of this norm the links in $R$ have independent
Haar variables. All others are identified. Each link variable occurs
exactly twice in the combined integrand, so
averaging over the four positive coordinate units gives the same
quadratic integral as Haar. No assertion of exact integration of
linear or quartic functions by this rule is needed.

After pairing the private variables of each face, the two remaining
quaternion words on it must agree up to sign as basis directions.
Modulo sign the four units form a two-bit vector space. Inversion
does not change the label. The differences of the two copies of
each projected link are independent uniform two-bit labels.
Their sum at each face must vanish. On a forest this forces every
difference to vanish by removing leaves, giving $4^{-|R|}$.
In this case all signs give a positive product since paired basis
units coincide. The three private integrations supply one each
when the labels agree, since a single full trace has second
moment one. When $R$ is the triangle the three differences
must be equal. The sign constraint also gives positive product:
at the common vertex orient each pair of incident matrices as
$U_i^{-1}U_j$. A common change of their labels is common left
multiplication up to individual signs. These signs occur twice
around the triangle. Equivalently imposing singlets on two
links at a trivalent vertex forces a singlet on the last by
gauge invariance. Thus the triple probability is $1/16$.

Inclusion and exclusion gives exact mass
$p_S(L)=(1/4)^{|L|}(3/4)^{|S|-|L|}$ for a forest.
At the triangle the mass **per specified subset** of size
$0,1,2,3$ is respectively $(6,3,0,1)/16$. Independence would
give $1/64$ to the triple and change even the term linear in $x$.

### Comparison of the two response formulas

Put $m=|S|$, $y_L=x^{4-m}j^{m-|L|}$. The middle has $12-2m$
fundamental edges and $m-|L|$ spin-one edges, so $y_L$ is its
multiplier divided by $b$. Put $z_i=x$ on $L$, $xj$ on $S\setminus L$,
and $b$ elsewhere. The four-word answer before the mixed difference is
$$
 G_S=\frac1{16}\sum_L p_S(L) h(y_L)
 (h(z_{fg})+h(z_{fq}))(h(z_{fg})+h(z_{gq})).
$$
Let $F_S$ be the same expression replacing **only** $h(y_L)$
by $d(y_L)$. This recovers the earlier $F_S$ because the two
outer half constants add to one in each factor. At fixed $fg$
the mixed difference of $G_S-F_S$ sees just
$h(z_{fq})h(z_{gq})/32$. The two marginal channels here are
pairwise independent even on the triangle: both singlets have
probability $1/16$ and each alone has probability $1/4$.
Consequently the mixed difference is $(4A_2)^2/32=A_2^2/2$.
Writing bits in order $fg,fq,gq$, put
$$
 H=F_{011}-F_{010}-F_{001}+F_{000},\qquad
 V_c=F_{111}-F_{110}-F_{101}+F_{100}.
$$
The path values are therefore $H+A_2^2/2$ and $V_c+A_2^2/2$.
This half is essential. In an expansion of the rate itself the
uncut-middle excess is $A_2^2$, followed by a negative product
correction. In the log calculation those two effects are combined.

The multiplicity is $J^2$ up to returns. For neighboring ends
there are two further neighbors on the common link and two extra
corner paths only when the ends are perpendicular. One can see
this by taking the link vertical. Other vertical edges are either
at transverse distance two or coincide with the common link.
A third square off that link must use horizontal segments meeting
at an endpoint, which requires perpendicular directions. The two
endpoint choices then specify the two squares. No configuration
wraps into a new one at even $N\ge6$. Hence the extra term is
$2(V_c-H)J_\perp$ modulo scalars and $J$. The phase test in the
companion program independently sums lifted two-step paths.

Since $\Delta(J^2)=32$, $\nabla(J^2)=0$ and both tests take
$J_\perp$ to four, we find
$$
 \boxed{C(t)=(P_o+P_a)/64+24H+8V_c+16 A_2^2-32 A_2 B_2},
 \qquad
 C_s=(P_o+P_a)/64+8(V_c-H).
$$
Here $C_s$ is the fourth coefficient of $A_s-A_i$. This derives
both expressions before taking a maximum. Dropping the spectral
derivative would change $C(t)$ by $32A_2 B_2$.

## 5. Sharper bounds from the corner

The following improvements go beyond the target. Put $z=1/9$.
By the free estimates $0<j\le x<z$ and $A_2>0$.
For $m=0,1,2$ define
$$
 u_m=\frac{25}{256}\frac{z^{2-m}}{3^m(1-z^{4-m})},\quad
 p=\frac{1/(1-z)+3z/(1-z^2)}{16},\quad
 q=\frac{1/(1-z)^2+3z/(1-z^2)^2}{16}.
$$
The two outer factors of $F_S$ are bounded by $5/4$ each.
For a forest the mean of $j^{m-|L|}$ is $((1+3j)/4)^m$.
Thus $0\le F_S\le u_m x^2$. At the corner the triple singlet
alone gives $F_{111}\ge x/256$. Also $A_2\le px$ and $B_2\le qx$.
The cube sum is at least $(2+20x+71x^2)/64$ after division by
64, by its positive series. We obtain
$$
 C(t)>\frac1{32}+\frac{11x}{32}
   +\left(\frac{71}{64}-48u_1-16u_2-32pq\right)x^2,
$$
$$
 C_s>\frac1{32}+\frac{11x}{32}
   +\left(\frac{71}{64}-8(3u_2+u_0)\right)x^2.
$$
The parentheses exceed $0.46$ and $0.83$, respectively.
In particular the two original lower bounds survive.
At the formal divided endpoint $x=0$ both coefficients tend to
$1/32$. The first correction is $11x/32$ since the other triangle
channels cost $O(xj)$ or smaller and $j\le x$. Zero temporal
coupling itself does not have a positive physical centered rate.

## 6. Tails, switching and limits

Return to the physical graph over square coordinates, which has
the same rates by similarity on each symmetry line. This step is
necessary because the finite-volume log expansion was not normed
uniformly. By the curvature audit the analytic graph minus identity
has row bound $K_0=28/251$ on $|s|\le2^{-17}$, before selecting
a momentum. A line coefficient of degree $n>0$ costs at most
$K_0 2^{17n}$ by Cauchy, testing at a row of maximal vector modulus.
At $Q=2^{17}s\le2^{-45}$ the contribution from every positive
degree starts at degree two. In a product coefficient of degree
$n\ge6$ there are at most $n-3$ interior pairs since neither
factor can contribute degree one. Degrees one, three and five
vanish for the normalized rates by parity, including the vacuum
division. The tails of the fixed product contrast and axial split
are bounded respectively by
$$
 2Q^6\left(\frac{2K_0+3K_0^2}{1-Q}
    +\frac{K_0^2 Q}{(1-Q)^2}\right)<1.25\cdot10^{-7}s^4,
 \qquad
 \frac{2K_0 Q^6}{1-Q}<5.4\cdot10^{-8}s^4 .
$$
Here $Q^6/s^4\le2^{-22}$. In particular $A_s>A_i$ throughout
and $T A_s-D_1^2>7.99\beta$ even if $D_1$ loses.

For the remaining candidates use only the weighted Fourier input
from the mixed audit. Let $\gamma=\beta(1-5s^2/12+5s^4/48)$ and
$U_c=O+J_\perp$. Up to a common scalar the fixed rates agree with
$$
 \alpha J+\gamma U_c+w(U_c^2-10I)
$$
to within $\delta=2\cdot10^{-11}(\alpha+w)$ per line.
This follows by testing the Fourier row bound on the same lines.
Here $0.99\beta<\gamma\le\beta$, $\beta\le2^{-256}$.
The reference split $A_s-A_a$ is
$8\alpha+8\gamma+32w>2\delta$, so $A=A_s$.
For $t>2s$, $\alpha\ge t^2s^2/600>1.7\beta$ gives the reference
difference $D_1-D_3=4(\alpha-\gamma)>2\delta$.
Thus the fixed-line coefficient indeed applies to (1).

To test the other line even at a crossing, let $r_*$ be the
reference value of $D_3$ including the scalar. Its triple and
symmetric axial companions are
$r_*-4\gamma$ and $r_*+8\alpha+4\gamma+32w$.
All reference values have magnitude less than two and
$r_*>127/128$ by the positive-degree bound
$|r-1|\le K_0 Q^2/(1-Q)$ and the error $\delta$.
The two products together cost at most $8\delta$ in errors.
Therefore
$$
 T A_s-D_3^2\ge r_*(8\alpha+32w)
       -4\gamma(8\alpha+4\gamma+32w)-8\delta
 >7.9\alpha+15.7w .
$$
This uses $\gamma^2\le w$ and the small upper bound on $\beta$.
Taking the minimum of the two actual product differences proves
(2), without inferring a sign from separately bounded costs or
locating the switch. All estimates survive the limiting physical
symbol by coefficient stabilization and summable uniform tails.
The limiting seam is reached along even grids. The common
thermodynamic symbol identifies the same value along other
approaching physical momenta without adding a missing finite state.

## 7. Audit boundary

The finite controls use rational arguments (including samples
in the triangle $0\le j\le x\le1/9$ beyond the physical curve), a separate parity count
for joint label projections and direct Fourier sums on periodic
grids. The six Lean statements cover scalar algebra only. Neither
check formally verifies Haar representation theory, analytic
continuation or the infinite-volume construction. This is an
internal check with shared inputs and a known answer. External
review remains open. The earlier aggregate-error obstruction
remains valid without the new coefficient information. No general
off-seam extension, microscopic TECT derivation or continuum
Yang-Mills mass gap follows.
