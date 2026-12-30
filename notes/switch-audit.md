# A six-link test of the first Wilson split

## Verdict and domain

We recover the two signed shifts in the
[target](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0f5d655f6cd33f0f0f06ada8f82dc6265ba4b785/notes/switch-shift.md) by a different calculation. Instead of
summing the time orderings of four spatial insertions, insert the
whole degree-six projection once between two independent tilted
Haar rows. A three-variable determinant then tests the comparison
without first identifying the perturbed eigenvector.

Keep the Euclidean four-dimensional SU(2) Wilson theory with dynamical
links, the full gauge invariant probability Haar row, no gauge fixing
and no spin cutoff. Use a periodic spatial cube and the stationary
two-sided time law reflected at zero. The spacing $\ell>0$ and step
duration $a>0$ are fixed, time is $na$, momentum is $p/\ell$ and
$\hbar=1$. Let $E$ be the lowest centered plaquette band energy. Write
$$
 u=(\sqrt{73}-2)/9,\qquad s=\sqrt u\,t,\qquad
 0<s\le 2^{-62},\quad x=t^2,\quad z=s/4.
$$
Here $s,t$ are the spatial and temporal couplings. With Bessel functions
at $t$, use
$$
 k=I_2/I_1,\quad v=k^2,\quad j=I_3/I_1,\quad D(y)=y/(1-y),
 \qquad \alpha=s^2(D(v)+3D(vj)-4D(v^2))/16,\quad\beta=z^4 .
$$
For even $N\ge6$ or its thermodynamic symbol define
$$
 R_{\pi,N}=-a\frac{E_N(0,\pi,\pi)+E_N(0)-E_N(0,\pi,0)-E_N(0,0,\pi)}
 {\alpha+\beta},\quad
 R_*=-\frac{4a}{\alpha+\beta}\partial_2^2\partial_3^2 E_\infty(0).
$$
The derivative is always thermodynamic. Odd grids have no exact seam.
With $H=4(2/(1+u)-1)$ the result is
$$
 R_{\pi,N}=H+\frac{11243-1585\sqrt{73}}{1728}x+e_\pi,\qquad
 R_*=H+\frac{68675-8037\sqrt{73}}{432}x+e_*,                 \tag{1}
$$
$$
 |e_\pi|\le2^{80}x^2,\quad |e_*|\le2^{96}x^2,\qquad
 \boxed{R_*-R_{\pi,N}>1.3464198\,t^2}.
$$
The leading difference is unchanged. The separate error budgets
improve the earlier common $2^{100}x^2$ allowance.

## 1. Recover the clock term by a spatial disk calculation

We share the physical spectral identification, free spectrum,
localization and absolute row bounds in the [joint audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0f5d655f6cd33f0f0f06ada8f82dc6265ba4b785/notes/ray-audit.md)
and the [curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0f5d655f6cd33f0f0f06ada8f82dc6265ba4b785/notes/curvature-audit.md). We use the stationary
coordinate method of the [seam audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0f5d655f6cd33f0f0f06ada8f82dc6265ba4b785/notes/seam-audit.md). No sign or
fourth-order temporal slope from the target is an input.

Put $M=\exp(\sum_f s_f\chi_f/4)$ for full fundamental traces and
$K=M A_t M$ with normalized quaternion kernel proportional per link
to $\exp(tU\cdot U')$. Multiplication by the positive Haar-unit
Perron vector sends the stationary centered transition to
$K/\lambda_0(K)$ on its orthogonal complement. To keep track of
the subtraction, write multiplication by $M^2/\int M^2$ in constant
and mean-zero coordinates as $(1,m^\top;m,G)$ and put $C=G-mm^\top$.
With $b=k^4$, write $A_t=bF$ on the nonconstant sheet-even sector.
In this sector
$$
 F=P+vQ+O_N(v^2)
$$
at fixed volume, where $P$ is the full square space. $Q$ consists of
the unit full traces of simple six-link circuits. Indeed odd labels
must close at each vertex. An all-even nonempty network without a leaf
costs at least eight degrees. Four odd edges make a square, which
allows neither a single chord nor a change of label on only one edge.
Six odd edges form a simple circuit, since a repeated vertex would
require two circuits. A straight six-step winding at period six fails
the sheet condition. Higher degrees are even and start at eight.

With constant component fixed to one, the nonconstant coordinate
$h$ evolves by $(m+bGFh)/(1+bm^\top Fh)$. At its fixed point,
$h=m+O_N(b)$ and the exact tangent divided by $b$ is
$(G-hm^\top)F/(1+bm^\top Fh)$. Indeed the fixed density is proportional
to $M\Omega$ for the actual Perron vector $\Omega$. Undoing $M$ and
projecting away $\Omega$ removes the derivative along the normalization
line. This chart agrees on square coordinates with the localized
graph because proper nonempty sub-supports of a square are forests.
Their invariant exact-support terms vanish at a leaf.

Writing $C_0=C_{PP}$, the graph over squares at $v=0$ has $Q$ component
$C_{QP}C_0^{-1}$ by invariance. Its square matrix is therefore
$$
 B=C_0+v\,C_{PQ}C_{QP}C_0^{-1}+O_N(v^2).
$$
This is only coefficient extraction. We do **not** use this error
uniformly in volume or to discard $s^2v^2$. The latter term is
computed separately below. The upper log rate of $B$ is
$-aE-4\log k$. Zero temporal coupling is only an analytic endpoint.

### Counting the two rows

Let $J$ join distinct faces sharing an edge, $O$ opposite cube faces
and $J_\perp$ the normal-changing part of $J$. Set $W=O+J_\perp$.
For a six-loop $L$, $C_{fL}=2\partial_{s_f}\langle\chi_L\rangle$.
A fundamental disk with $m'$ faces has expectation contribution
$2\prod_i k_0(s_i)$ where
$$
 k_0(y)=\partial_y\log\int e^{y\chi/2}
       =y/4-y^3/96+O(y^5)
       =z_y(1-2z_y^2/3)+O(z_y^5),\quad z_y=y/4.
$$
The half-trace moments $1/4,1/8$ give the cubic correction.
Indeed the normalized face density has fundamental coefficient
$2k_0$. Orient the disk and cap it by the reversed trace.
Every shared edge gives $1/2$ and every vertex index gives two,
so the integral before face coefficients is $2^{1-m'}$.
One marked derivative has leading weight $z^{m'-1}$.
On a two-face disk the exact relative correction through $z^2$ is
$-(3+1)2/3=-8/3$ from one differentiated and one undifferentiated
factor. The one-row partition after individual face normalization
first changes at six occurrences and cannot enter this calculation.

Here is the completeness check for $C_{PQ}C_{QP}$ through $z^4$.
Include the two marks before counting, so there are at most six
occurrences. Both rows have the same odd boundary by independent
link flips. Each needs at least two occurrences. Their symmetric
difference is empty or a cube by the cut test in Section 3 below.

* In the empty case there are at most three distinct faces.
  Each has a private edge, forcing any active face into the boundary
  and hence into both rows with odd parity. Integration on a private
  edge away from the loop removes the entire normalized factor,
  also after differentiation. Two faces must touch. Three require
  three different cancellations, giving one cube corner. Three on
  the same edge cannot supply them. At a corner the three shared
  links meet at one vertex. Each perpendicular marked pair has two
  such corners at the ends of its common edge. A coplanar pair has
  none. Thus the repeated two-face filling contributes
  $z^2(1-16z^2/3)J$ off the diagonal. Repeating a corner contributes
  $2z^4J_\perp$.
* For cube parity all six faces occur once. Choose the patch
  containing the first mark and excluding the second. For patch
  sizes $2,3,4$ the numbers giving six boundary edges are
  $(4,4,4)$ for opposite marks and $(3,2,3)$ for adjacent marks.
  At size two one chooses a neighbor of the first mark. Size four
  is complementary. Size three requires one face from each parallel
  pair. Both fillings are disks, including the complement of a
  neighboring pair. The weights multiply to $z^4$. These counts
  include both time directions, with no further factor two.

For $C_0$, distinct marks come from differentiating the log row
partition. Through eight occurrences an even set uses at most four
faces and has a private edge. An outside pair on a cube also has
a private edge. On the cube, shared-edge orthogonality forces one
common representation, necessarily fundamental at this order.
The sphere weight is $4\prod k_0(s_i)$ by the same index count.
Thus off the diagonal $C_0=z^4(1-20z^2/3)W$ through degree six.
Its scalar diagonal is $1-2z^2+O(z^4)$ from $4k_0'(s)$.
Terms on the diagonal are independent of position and orientation.

In $\log B$ the $v$ derivative through degree four divides the
two-row product by the diagonal **twice**, once in the graph and
once in the log. Noncommuting terms need an off-diagonal $C_0$
of degree four times a product of degree at least two. Consequently
the $vz^4$ coefficient modulo a constant scalar is
$$
 (-16/3+4)J+12O+(8+2)J_\perp .
$$
At $v=0$ the log divides the motion only once. Its relative
correction is $(-20/3+2)z^2=-7s^2/24$.
There is no independent two-step chain at these orders.

### The term with two spatial insertions

At fixed $t>0$, expand the symmetric transfer with
$V=\sum\chi_f/2$ and $M=\exp(sV/2)$. For a free intermediate
multiplier $b r$ the two insertions on one step contribute
$(1+r)/4$ and elimination off the square space contributes
$(1+r)^2/(4(1-r))$, with $V$ on each side. Their sum is
$1/2+D(r)$. For distinct marks parity forces the two insertions
to be those marks. One ordering has the vacuum as common
intermediate state. Its weight cancels the disjoint product
exactly since $D(1/b)+D(b)=-1$. For a shared link the two
traces are $2a_i\cdot U$ with independent Haar staples.
Their product has norm one and its link average $a_1\cdot a_2$
has squared norm $1/4$. The rest lies in degree two on that link.
The two ratios are $v,vj$. Including the factors $1/2$ in $V$
gives precisely $\alpha J$. Passing to the log and normalizing
by the true Perron value changes only a scalar at this order.

In units $U_0=s^2t^2/256$, $\beta/U_0=u$ and
$\alpha/U_0=1+dx+O(x^2)$. The Bessel series give
$v=(x/16)(1-x/12+O(x^2))$ and $j=x/24+O(x^2)$, so
$d=-1/12+1/16+3/24-4/16=-7/48$. Together with the disk
calculation this exhausts total degree six. Up to a constant
scalar, the log divided by $U_0$ is
$$
 a_1 J+a_2 O+a_3 J_\perp+\mathcal E,\qquad
 a_1=1+(d-u/12)x,\quad a_2=u+(12u/16-7u^2/24)x,\quad
 a_3=u+(10u/16-7u^2/24)x.                                    \tag{2}
$$

## 2. The ordered determinant

In face-center coordinates put $X_i=\sin^2(p_i/2)$, $Y=X_2$,
$Z=X_3$, $c_i=\cos(p_i/2)$. The pair of $N^{-3/2}$ factors
cancels the translation count. The diagonal symbols of $J,O$
are $4-4\sum_{j'\ne i}X_{j'}$ and $2-4X_i$. The off-diagonal
symbol of $J_\perp$ and $J$ is $4c_i c_j$ from four displacements
$(\pm e_i\pm e_j)/2$. A $2\pi$ shift conjugates by a diagonal
sign. At a seam, reflection and this sign force all entries
joining the seam normal to other normals to vanish. At the double
seam the two equal diagonal entries are exchanged by symmetry.

Write $l=a_1+a_3$, $w=2a_1-a_2+a_3$, $D_0=1+u+dx$.
Remove an affine scalar in the $X_i$ from (2). It has zero
bracket and mixed coefficient. At $X_1=0$ the polynomial part
is $4(lcc^\top+w\,\mathrm{diag}(0,Y,Z))$. At zero, one seam and
two seams the three spectra after division by four are
$(3l,0,0),(2l,w,0),(l,w,w)$. Here $1.72<l<1.74$ and
$1.99<w<2.01$, so the pair wins at the double seam. We never
divide by a gap within it.

For the origin calculation take the full determinant in the
variable $\lambda$ after division by four:
$$
 \lambda^3-(3l+(w-l)(Y+Z))\lambda^2+
 (2lw(Y+Z)+(w^2-2lw)YZ)\lambda-lw^2YZ .
$$
At $Y=Z=0$ the derivative at the top is $9l^2$.
The two linear coefficients of the root are $w/3-l$.
Substitution into the mixed equation gives
$27l[\lambda]_{YZ}=2w(3l-w)$ where the subscript means
coefficient extraction. This keeps the changing eigenline.
Each physical second angle derivative of a sine square contributes
$1/2$, canceling the factor four in the definition of $R_*$.

With the linearized physical denominator, the two responses are
$$
 S=4(w-l)/D_0,\qquad T=8w(3l-w)/(27lD_0),\qquad
 S-T=4(2w^2+21lw-27l^2)/(27lD_0).
$$
The numerator vanishes at $x=0$ by $27u^2+12u=23$.
Extracting the $x$ coefficients in $S,T$ gives (1). The
[disk and determinant check](../checks/switch_audit.py) does this
directly with the unshifted three by three matrix in
$\mathbb Q[u,x,Y,Z]/(27u^2+12u-23,x^2,Y^2,Z^2)$.
It uses the positive root for $u$ and two Newton corrections
in the angle ideal, whose cube vanishes. The first difference is
$$
 [x]\, (S-T)=(30563\sqrt{73}-263457)/1728
 \in(-1.34641987,-1.34641986).
$$
Removing both temporal cube and corner terms gives a coefficient
in $(0.010,0.011)$. Dropping the repeated corner alone, the log
correction or the two inverse factors also changes the answer.
Freezing the normalized denominator at $1+u$ leaves the first
difference unchanged but gives a false negative origin slope.
These are adverse controls, not alternate Wilson predictions.

## 3. Separate, volume-independent error estimates

We bound the omitted series in (2) in Euclidean operator norm by
$2^{74}x^2$ at the physical corners and $2^{81}x^2$ near the
thermodynamic origin on $X_1=0$, $|Y|,|Z|\le1/32$.

### Connectivity and the cost per support

Global inputs from the [joint audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/0f5d655f6cd33f0f0f06ada8f82dc6265ba4b785/notes/ray-audit.md) are even
clock continuation and the absolute log row bound $28/223$ on
$|s|\le2^{-17}, |t|\le1/4$. We also use marked-component
deletion. With only the active face couplings retained, the
normalized iteration factors on link-disjoint components.
An input variation stays on its component through the tangent,
projection and graph inverse. Every output link is covered by
that component including the input. Concatenating graph entries
in the log preserves this assertion. Thus every active face
is connected to a fixed mark. Independent link flips give even
link counts after including the input and output marks, since
intermediate marks occur twice.

The odd faces define closed dual binary edge data. A nonzero
period needs at least $N^2$ edges by translation of the period
lines. Through eleven occurrences this is impossible, hence the
edges are the cut of a vertex coloring. Even valence makes
the cut even, excluding odd spatial orders through nine.
With at most ten cut edges, each coordinate family has at most
two nonconstant slices, since a nonconstant cyclic two-dimensional
slice costs at least four internal edges. The constant slices
agree by intersection. The other color lies within two values
per axis. Three points would meet at least seven coordinate
lines (three pairwise alignments would force collinearity),
costing at least fourteen cuts. Thus there is only one flipped
site or a neighboring pair in a nonempty cut, giving the cube
or the ten-face box. This applies also to periodic contacts.

For spatial degree $j'=2,4,6,8$ put $n=j'+2=2r$. At fixed
output, bound the counts before distinguishing the input by
$$
 A_r=\sum_{i=0}^{r-1}12^i i!\binom{r-1}{i},\quad
 B_r=\mathbf1_{r\ge3}(r+3)\prod_{i=0}^{r-4}13(6+i)
       +10\mathbf1_{r=5}.
$$
For $A_r$ grow distinct faces with twelve neighbors per face,
then distribute the pairs. For $B_r$ grow the extra pairs from a
cube with self-contacts allowed, then translate a chosen face
to the output. A fixed mark belongs to at most ten box surfaces
(two end positions and eight side positions). Allow $n$ choices
of the input, including equal marks. The key saving is that in
the paired sector there are **at most $r$ active faces**, even
when the spatial order is $2r-2$.

For clarity we check the sparse norm used here. With $h'$ distinct
active faces use radius $1/(8h')$ on each. The multiplication
exponent is bounded by $1/8$ and its linear part has zero mean.
The exponential tail beyond linear costs at most
$\epsilon=1/(128(1-1/24))$, so $\|m\|,\|G-I\|$ cost at most
$(1/8+2\epsilon)/(1-\epsilon)<0.145$. On the temporal disk the
free estimates $|k|\ge|t|/5$ and degree-$i$ multiplier at most
$(|t|/3)^i$ give $|b|\le12^{-4}$ and
$\|F-P\|\le625/(729\cdot16)<0.054$.
The fixed point ball of radius $1/5$ is invariant, with denominator
at least $1-0.145/(5\cdot12^4)$ in modulus. The derivative of the
iteration has norm less than $0.18+1$ after division by $b$,
by the above bounds in the whole ball. In particular it is a
contraction before division. The divided tangent differs from
$F$ by less than $0.18$. The graph iteration on the ball of
radius $0.4$ has inverse top-block cost at most $1/g$,
$g=1-0.18(1+0.4)$. Its image costs at most
$(0.18+0.234\cdot0.4)/g<0.4$, and subtraction with the same
right factor gives Lipschitz constant at most
$(0.234+0.18\cdot0.4)/g<1$. Hence $\|B-I\|<0.26$ and
$\|\log B\|<0.32$. Uniqueness near zero and the unchanged square
coordinates give the same Taylor entries as the global graph.
An individual monomial at temporal degree $m'$ therefore costs
at most $0.32(8h')^{j'}4^{m'}$, without a volume factor.

### From entries to physical values

Choose $f=1$ at real corners and $f=(6/5)^3$ in the small
complex disk. Each log word of degree $j'$ has shortest total
displacement at most $3j'/2$. Indeed one graph factor of degree
$i\ge2$ costs two half steps and at most $i$ unit steps between
edge midpoints on the active faces. At shortest ties average the
signs independently. Reflections then yield cosine products with
total doubled frequency at most $3j'$. A doubled frequency unit
costs at most $\sqrt{33/32}+\sqrt{1/32}<6/5$ by the half-angle
formula, and the sign average is analytic in the sine squares.
The original grid phases are unchanged. Fixed-degree stabilization
on larger tori and absolute convergence give the same bound for the
thermodynamic symbol. Only that symbol is differentiated.

At spatial degree $j'\le8$ start the even temporal sum at
$8-j'$. Dividing by $U_0 x^2$ leaves $256 u^{j'/2-1}$.
The geometric factor costs at most $4/3$. For $j'\ge10$ use
$s^8/t^6\le s^2$ and the global bound. Row norm to Euclidean
norm costs at most two for these three orientations. Altogether
$\|\mathcal E\|/x^2$ is bounded by
$$
 512\cdot0.32\cdot\frac43
 \sum_{j'=2,4,6,8} n\,4^{8-j'} f^{j'} (0.728)^{j'/2-1}
 \big(A_r(8r)^{j'}+B_r(8j')^{j'}\big)
 +1024\frac{28}{223}(2^{17}f)^{10}2^{-124}.
$$
The exact rational checks give the two powers claimed above.

The polynomial matrix is symmetric at real corners and its
winning cluster has gap greater than $0.4$ to the other roots.
The normal resolvent locates the spectrum of the perturbed matrix
within its perturbation norm and homotopy preserves the cluster
ranks. The actual logs are real. The seam bracket therefore costs
at most $4\cdot 2^{74}x^2$. At the origin divide the polynomial
by $4l$ after removing the affine scalar. It is within $1/5$ of
the all-ones matrix, since $|\sqrt{1-Y}-1|\le1/60$ and similarly
for $Z$. The added norm is below $1/1000$. The circle of radius
$3/2$ about 3 has projection norm below two along the segment
adding the error. Differentiate the simple eigenvalue along
this segment and bound the trace pairing by rank one. After
undoing the scaling its displacement is at most $2\cdot2^{81}x^2$.
Cauchy adds $32^2$ for the mixed coefficient.

Finally, the normalized Bessel power series after their leading
monomials differ from one by at most $1/63$ on $|t|\le1/4$.
This follows from the successive coefficient ratios. On the
circle $|k|\le64/(62\cdot16)$, $|j|\le64/(62\cdot384)$, hence
$|\alpha/U_0|<4$ and the singularity at zero is removable.
Even Cauchy summation gives
$|(\alpha+\beta)/U_0-D_0|\le2^{12}x^2$. Both denominators
exceed one on the ray. On $|x|\le1/64$, $|a_i'(x)|<1$,
$1.68<|l|,|D_0|<1.77$ and $|w|<2.1$, so $|S|,|T|<64$.
Denominator restoration costs at most $64\cdot2^{12}x^2$ each
and the rational Taylor remainder costs less than $2^{20}x^2$.
Together these allowances give (1). Since $t<2^{-61}$, the
difference error is at most $2^{-25}t^2$, proving the margin.

## 4. Scope of verification

The [checker](../checks/switch_audit.py) evaluates the two-row
counts, tests periodic representatives at sides six and eight,
uses exact arithmetic for the determinant and checks the error
allowances. The [Lean checks](../checks/PlaquetteSwitchAudit.lean)
verify ten scalar implications. These checks do not formalize the
analytic graph or its physical identification. This internal
rederivation had a known target and uses common analytic inputs.
External review is open. It rules out the origin as the global
infimum of this normalized comparison on the exact ray. It does
not prove global optimality of the double seam at positive
couplings, prescribe a shifted switch or cover unspecified
detuning. It does not change the minimum of the energy itself
or imply microscopic TECT emergence or a continuum mass gap.
