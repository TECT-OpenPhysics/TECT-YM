# A second derivation on the common pi plane

## Scope and verdict

We test the [physical plane result](https://github.com/TECT-OpenPhysics/TECT-YM/blob/7d2ba1557973cc79a81af03c92c43e63dec72eeb/notes/common-seam.md)
with its target known. The fourth coefficient, weighted remainder and
finite sign survive. We use a symmetric generalized eigenvalue problem,
a different intermediate-state accounting and a determinant test of
the actual active block. This is internal work. The tighter constants
below are exploratory.

Use four-dimensional Euclidean dynamical SU(2) Wilson links with
probability Haar measure on the gauge-invariant row, all spins and
no gauge fixing. Take periodic spatial cubes of even side $N\ge6$,
or the thermodynamic dispersion, stationary two-sided time reflected
at zero, fixed spacings $\ell,a>0$, momentum $p/\ell$, time $na$
and $\hbar=1$. The plane is absent on odd physical grids. Let
$0<t\le13/10$, $0<s\le2^{-62}$. Put
$$
 [f]=f(\pi,y,z)+f(\pi,0,0)-f(\pi,y,0)-f(\pi,0,z),\qquad
 D=-a[E],\quad B=\cos^2(y/2),\quad C=\cos^2(z/2),
$$
$$
 R=B+C,\quad Y=1-B,\quad Z=1-C,\quad T=3-R,\quad
 F=\frac{R+2BC}{R(1+B)(1+C)},\qquad F(0,0)=1.
$$
Here $E$ is the least centered energy. A positive $D$ means the cost
of adding $z$ is lower with $y$ present. With the clocks derived below,
$\alpha=s^2 A_2$, $\beta=s^4/256$, $w=\beta^2$,
$L=\alpha+\beta(1-5s^2/12+5s^4/48)+8w$, $h=\alpha/L$ and
$\sigma=(2^{62}s)^2$, we find for $\alpha\ge10^5\beta$
$$
 \boxed{|D-\beta YZ(4SF+32m)|\le
          YZ(10000\beta^2/\alpha+0.01\beta\sigma).}             \tag{1}
$$
The fixed positive $t$ coefficient of $s^4$ in the saving in energy
units is $YZ(SF/64+m/8)/a$. For $YZ>0$ our checks give
$$
 D>YZ\begin{cases}
 3.88\beta,&\alpha\ge10^5\beta,\\
 0.98\beta,&\alpha<10^5\beta,\ h>1/4,\\
 15.5w+2.6\alpha,&h\le1/4 .
 \end{cases}                                                     \tag{2}
$$
There is exact cancellation for $YZ=0$. We do not infer any uniform
positive gap in momentum or use a physical endpoint at $t=0$.

## 1. Symmetric pencil and normalization

Set $U=\sum_f\chi_f/2$ for full fundamental traces, $M=e^{sU/2}$,
$K=M A_t M$, with normalized temporal product kernel proportional
per quaternion link to $\exp(t X\cdot Y)$. For the positive Haar-unit
Perron vector $\Omega$ and eigenvalue $\Lambda$, the stationary
transition $K(\Omega f)/(\Lambda\Omega)$ acts in density $\Omega^2$.
Multiplication by $\Omega$ takes its centered part to the physical
orthogonal complement. Put $k=I_2(t)/I_1(t)$, $v=k^2$,
$j=I_3(t)/I_1(t)$, $\kappa=k^4$, $B_0=A_t/\kappa$ and
$r=e^{-aE}/\kappa$, using modified Bessel functions. Then
$D=[\log r]$. We keep $\Lambda$ inside the rates.

Shared inputs are Sections 2 to 7 of the
[momentum audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/7d2ba1557973cc79a81af03c92c43e63dec72eeb/notes/momentum-audit.md)
and Sections 1 and 2 of the
[curvature audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/7d2ba1557973cc79a81af03c92c43e63dec72eeb/notes/curvature-audit.md).
We use their free harmonic estimates, creator chart, local propagation,
identification of the normalized graph and thermodynamic band. The
three divided rates lie between $127/128$ and $129/128$, and the rest
are at most $73/128$. Use the sheet-even sector for extraction. The
three rates give the top also on the entire centered row. No additional
internal gap is assumed.

For a raw symmetric eigenvector $K\psi=\kappa z\psi$, write $u=M\psi$.
Both forms of the pencil $B_0u=z e^{-sU}u$ are self-adjoint and the
mass form is positive. With $P$ projecting on all orthonormal full
square traces, $Q=I-P$, use
$$
 \xi=1-1/z,\qquad V=1-e^{-sU},\qquad
 C_\xi=Q(I-(1-\xi)B_0)^{-1}Q
$$
with inverse only in $Q$. The vacuum is in $Q$. Direct elimination gives
$$
 \xi Pu=PV(I-C_\xi V)^{-1}Pu .                                 \tag{3}
$$
The series here is local at zero for fixed volume and $t$. Each
nonempty block of length $b$ carries $(-1)^{b+1}/b!$. An allowed
cut of ratio $x$ carries $c(x)=1/(1-x)$ with derivative
$-e(x)=-x/(1-x)^2$. A removed square carries zero even though
$c(x)$ itself would be singular.

At every character used here, $\int u=0$ by translation. Differentiating
normalization thus retains $u$ up to a common factor. The inverse
creator derivative has no product correction on a square, because
each proper nonempty subforest has a leaf and cannot support a
zero-mean invariant. Therefore $Pu$ are exactly the graph coordinates
up to that factor. The projected vectors span by continuity of the
whole free projection at fixed volume. Substitution of the eigenvalue
in (3) acts on the right of each coefficient, also at coincident roots.
Let $T_2(\xi),T_4(\xi)$ denote its right side coefficients and
$T_i=T_i(0)$. Since $\log z=-\log(1-\xi)$, for the normalized graph
$$
 \log G=-(\log\Lambda)I+s^2T_2+
 s^4(T_4+T_2'(0)T_2+T_2^2/2)+O_{N,t}(s^6).                    \tag{4}
$$
This sign of the square term is specific to the mass parameter.
The real interval estimates below are made after normalization.

For parity, link sign changes commute with every intervening free
projection. Odd-multiplicity faces including the two marks must be
a binary cycle. Its dual closed cochain with nonzero period would
use at least $N^2$ faces by disjoint parallel loops. Otherwise it
is a two-color cut. With at most seven faces at most one slice
per direction is nonconstant, since each such slice uses at least
four in-plane edges. The constant slices have a common color by
intersection. The other color fits on a single vertex. This leaves
only the empty set or a cube boundary. This also tests the vacuum
with no marks, and removes degrees one, three and five.

## 2. Reconstructing the clocks by cuts

Write $d_0(x)=c(x)-1$ and define
$$
 A_2=(d_0(v)+3d_0(vj)-4d_0(v^2))/16,\qquad
 B_2=(e(v)+3e(vj)-4e(v^2))/16.
$$
For two distinct disjoint marks the uncut sum and the two cut orders
give $(-1+c(v^2)+c(1/v^2))/4=0$. Dropping the vacuum first fails
this test. For a common link replace $c(v^2)$ by the mean at $v,vj$
with weights $1/4,3/4$ by fundamental orthogonality. Hence $T_2$
and $T_2'(0)$ equal $A_2 J$ and $-B_2 J$ modulo common scalars on
nonconstant characters. The derivative of the disjoint background
need not vanish. It reduces to a scalar there because the all-ones
matrix vanishes. $J$ counts one shared link.

For four insertions and three possible cuts with values $a,b,c$,
summing the eight cut masks in (3) gives
$$
 -1/24+(a+c)/6-ac/2 + b(a-1/2)(c-1/2).                        \tag{5}
$$
For six distinct faces the closed cube gives $2^{8-12-4}=1/256$
by consistent orientation, one factor $1/2$ per link, eight closed
index sums and four half traces. Only singlets on already used
twice-occurring links can finish. Index each cut by 1 or 2 for six
or eight open fundamental edges, giving $c(v)$ or $c(v^2)$.
Counting the boundary after each prefix of an ordering gives

| Cut indices | Opposite ends | Adjacent ends |
|---|---:|---:|
| 111 | 16 | 8 |
| 121 | 8 | 6 |
| 221 | 0 | 4 |
| 122 | 0 | 4 |
| 222 | 0 | 2 |

Indeed a set of $l$ faces with $i$ adjacent pairs has $4l-2i$
boundary links. Substitution in (5) gives
$$
 P_o=\frac{(1+v)^4(1+8v+v^2)}{(1-v^2)^3},\quad
 P_a=\frac{1+8v+26v^2+36v^3+26v^4+8v^5+v^6}{(1-v^2)^3}.
$$

For repeated faces, identical exterior marks give a scalar. Two
distinct faces give only a constant background and a link step
since private staples can be relabeled or reversed. This remains
valid with the square cut removed by selecting the four fundamental
links on the invariant subspace. For distinct marks $f,g$ and third
face $l$ the multiset is $f,g,l,l$. Take a mixed difference over
the two incidences $fl,gl$ holding $fg$ fixed. Lower incidence
terms sum to functions of $fg$ only since every degree is twelve.
For three different shared links the singlet law is as follows.
Use bits $fg,fl,gl$ for shared set $I$ and let $J_0\subseteq I$
denote singlets, allowing equality. For $n=|I|,i=|J_0|$, each subset
has mass $3^{n-i}/4^n$ for $n\le2$, or $(6,3,0,1)_i/16$ for $n=3$.
One projection merges two full traces with factor $1/2$, leaving
norm one before this factor by a private link. Two give squared
mass $1/16$ by another merger. At a corner two singlets force
the third by the invariant at the common vertex, giving the law
by inclusion and exclusion. Three independent labels are incorrect.

The first three terms of (5) have no middle cut. Outside pair
projections reduce by integrating a private link of the repeated
face, giving the same singlet and spin-one fractions. A doubled
outside pair leaves just the vacuum. When the same pair $fg$
is on both sides its joint average depends only on $fg$ because
the private squared third trace integrates to one. Thus just the
two words beginning and ending with $l$ contribute to the mixed
difference, giving $-2(4A_2)^2/32=-A_2^2$.

Of the twelve words, eight leave only one odd face at the middle.
The additional repeated face in each half is absent in the other
half. Project its private links to constants, commuting this
projection with the middle cut. The outside contraction leaves
a square, killed by $C_0$. The other four words have all three
faces on each side, with left choices $fg,fl$ and right choices
$fg,gl$. Put $z_i=v$ on singlets, $vj$ on other shared edges,
$v^2$ elsewhere, and
$$
 U_I=\frac1{16}\mathbb E\left[
 d_0(v^{4-n}j^{n-i})
 (1+d_0(z_{fg})+d_0(z_{fl}))(1+d_0(z_{fg})+d_0(z_{gl}))\right].
$$
The surviving middle ratio counts $12-2n$ private fundamentals
and $n-i$ spin-one labels. The middle factor is **one plus**
$d_0$ in (5). The unit part gives mixed contribution
$(4A_2)^2/16=A_2^2$ by pairwise independence, canceling the
no-middle term. The remainder gives
$$
 H=U_{011}-U_{010}-U_{001}+U_{000},\quad
 V_c=U_{111}-U_{110}-U_{101}+U_{100}.
$$
In summing over $l$, the baseline two-step count is $J^2$ modulo
returns. Neighboring marks have two other faces on the same link,
whose correction is a single multiple of $J$ by private staples.
The only other common neighbors occur for perpendicular marks,
one at either end of the link. This adds $2(V_c-H)J_\perp$,
where $J_\perp$ keeps just changes of normal. No support here
identifies different unit steps for $N\ge6$. With (4) the result is
$$
 \log G=gI+bJ+\beta(P_o O+P J_\perp+mJ^2)+E_6,\quad
 P=P_a+512(V_c-H),\quad S=P_o+P,\quad
 m=256(H+A_2^2/2-A_2B_2).                                      \tag{6}
$$
Here $g,b$ retain degrees through four, and $O$ counts opposite
steps. In particular the $A_2^2/2$ in the final answer comes
from the mass logarithm in this derivation.

We retain the elementary clock estimates from Section 6 of the
[radius audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/7d2ba1557973cc79a81af03c92c43e63dec72eeb/notes/radius-audit.md).
They use $0<j\le v<1/9$, $A_2\ge t^2/600$ and give
$1\le P_o<3.01$, $0.78<P<3$, $S\ge2+18v$, $|m|\le4.21v^2<0.052$.
For clarity the fourth log coefficient difference from its divided
temporal endpoint costs at most $32(28/223)2^{68}t^2s^4$
in absolute spatial rows by temporal evenness and the two disk
bounds there. This is below $4\cdot10^{-14}\alpha$. The endpoint
core is $g_0 I+\alpha J+\beta(O+J_\perp)$ with a common scalar.
Comparing entry 23 at $(\pi,0,0)$, where $J_{23}=4$ and
$(J^2)_{23}=0$, gives $|b-\alpha|\le10^{-14}\alpha+2\beta$.
The endpoint is only a coefficient device.

## 3. Phase and rank tests

With normal $i$ center shift $\sum_{j\ne i}e_j/2$ and the two
$N^{-3/2}$ factors, the translation sum leaves one copy of each
displacement. Reflection pairs give cosines. Reciprocal shifts
conjugate by diagonal signs. The diagonal of $J$ sums the two
in-plane pairs of steps, and each off-diagonal is the product of
the two doubled half cosines. Thus on the principal plane
$$
 J=4\begin{pmatrix}R-1&0&0\\0&C-1&\sqrt{BC}\\0&\sqrt{BC}&B-1\end{pmatrix},
 \qquad O=\operatorname{diag}(-2,4B-2,4C-2).
$$
The transverse trace and determinant give roots $-4$ and
$\lambda=4(R-1)$. The singleton has the latter value. For
$R>0$ the upper transverse unit vector is $(\sqrt C,\sqrt B)/\sqrt R$.
Its fourth excess above the singleton is $8\beta S BC/R$.
At $BC=0$ both are retained, and at $R=0$ the matrix is scalar.
With $\phi=2BC/R$, extended by zero, direct subtraction yields
$[\lambda]=0$, $[\lambda^2]=32YZ$, $[\phi]=YZF$.
The inequalities $1/2\le F\le1$ follow respectively from
$B(1-B)+C(1-C)+BC(2-R)\ge0$ and $B^2+C^2+RBC\ge0$.
Thus $4SF+32m\ge4+36v-134.72v^2>4$. At $B=C=0$ this recovers
$(P_o+P_a)/64+24H+8V_c+16A_2^2-32A_2B_2$ in dimensionless units.

## 4. A second spatial error budget

Use the creator flow and local deletion inputs cited in Section 1.
For real admissible $t$ choose incident radius $Q_*=5/4$,
disk $\rho_*=3/65536$ and radial decrease $384|s|$. The weight
stays above $39/32$. With incident input $15/128$, the marked
field estimate $4r^4 e^{8S_*}(4+8D_e)$ in the curvature audit
keeps $S_*<1/8$ by $96Q_*^4<384/Q_*$ and
$48Q_*^4\rho_*<1/128$. At weight one the mark costs at most
$2/8$ since $n(32/39)^n\le2$. Hence field cost is below 66.
The stationary ball of radius $1/64$ is invariant by
$1/128+66\rho_*<1/64$, and initial-data Cauchy gives contraction
factor at most $(1+66(128/13)\rho_*)/2$.

Use the **real** free complement bound $v<1/9$ on the sheet-even
sector. The free divided map from weight one to $Q_*$ costs
$Q_*^4$ by the degree bound and $k Q_*<1$. Thus on the circle
of radius $4/9$ about one the free resolvent costs at most $9/4$.
With $d_*=66(128/13)Q_*^4\rho_*$ the projection change costs at
most $d_* /(4/9-d_*)$ by the geometric series. Inverting its square
compression and allowing four incident input faces gives
$$
 \|G-I\|_\infty\le4d_* /(1-4.5d_*)<0.432,\qquad
 \|\log G\|_\infty<0.6.
$$
These bounds are in full absolute spatial rows. The larger disk is
used only for spatial coefficients. Uniform control of an extensive
raw eigenvalue or similarity is unnecessary.

Lift shortest displacements, splitting all ties symmetrically.
The support bound at degree $n$ is $n+1$ for a graph term, hence
$3n/2$ for its log since degree one vanishes. The degree-six and
higher terms cost at most $10^{-9}\beta\sigma$ in rows, using
$0.6(s/\rho_*)^6$ and a geometric ratio bounded by
$2s/\rho_*$ even after weighting by $n^4$. Use (6) for
$\alpha\ge10^5\beta$ with $e_*=\beta\sigma$. Below the threshold
with $h>1/4$ use the temporal endpoint core of Section 2, adding
at most $4\cdot10^{-9}\beta$ at degree four and setting $e_*=\beta$.
Interpolate just these errors by cosine sums. Separate reflection
and permutation symmetry survive shortest ties. At finite volume
we need agreement only on physical characters.

For the combined entry error $E$ the value, one derivative, and
mixed derivative in $B,C$ cost respectively
$$
 (5\cdot10^{-9},\ 7\cdot10^{-7},\ 0.00011)e_* .                 \tag{7}
$$
Each differentiated coordinate is at least $1/2$. Indeed frequency
$f$ costs $3f^2$ per such derivative by the Chebyshev polynomial
in the half cosine. Apply $10^{-9}243^i+4\cdot10^{-9}108^i$
for $i=0,1,2$. The diagonal has integer frequencies and its
derivative anywhere costs $2f^2$ by the polynomial in $2B-1$.
The off-diagonal has half frequencies in the two differing
coordinates, costing $2|f|$ per extracted half cosine.
All entries touching normal one off the diagonal therefore vanish.
Interchanging normal one and two at $B=0$ equates their diagonals.
The same holds for one and three at $C=0$. This proves
$$
 |E_{22}-E_{11}|\le 10^{-6} B e_*,\quad
 |E_{33}-E_{11}|\le 10^{-6} C e_*,\quad
 |E_{23}|,|E_{32}|\le10^{-6}\sqrt{BC}\,e_*                     \tag{8}
$$
by $2(81+4\cdot36)10^{-9}$ for the difference in a single
diagonal from its endpoint, twice this for a diagonal difference, and $4(81+4\cdot36)10^{-9}$ for the
product of the two half factors.

## 5. Excluding a hidden change of maximizing block

Subtract the singleton and divide by four. The core transverse
matrix has diagonal $-dB,-dC$ and off-diagonal $A\sqrt{BC}$.
The two choices are
$$
 (d,A,A_0)=
 \begin{cases}
 (b-\beta P_o+4\beta m(R-2),d+\beta S,\alpha),&\alpha\ge10^5\beta,\\
 (\alpha-\beta,\alpha+\beta,\alpha+\beta),&\text{otherwise with }h>1/4 .
 \end{cases}
$$
Read the first row as defining $d$ first. By (8) the full determinant
is $BC$ times
$$
 (-d+p)(-d+q)-(A+u)(A+v'),\qquad
 |p|,|q|,|u|,|v'|\le 3\cdot10^{-7} e_* .
$$
Here $|d|,A\le1.001A_0$ and $A\ge0.999 A_0$. In the first case
$d\ge0.99\alpha$. In the second $\alpha>0.33\beta$ follows from
$h>1/4$. Consequently $A^2-d^2>0.99 A_0\beta$ in either case.
The perturbation of the factored determinant costs less than
$2\cdot10^{-6} A_0 e_*$. Therefore the actual transverse block
strictly beats the singleton throughout $BC>0$ for $h>1/4$.
This conclusion concerns the value of the maximum, without a
uniform lower bound on its separation. At $BC=0$ a transverse
entry equals the singleton and the other may win. At the origin
of the $B,C$ square all three coincide. Continuity of the chosen
interpolation suffices for boundary estimates.

Let $H_*$ denote the change of the full top log from its core,
including the singleton correction. Positive directed off-diagonals
can be replaced by their geometric mean without changing the roots.
By (7) the symmetric norm comparison gives $|H_*|\le3\cdot10^{-8}e_*$.
For $B,C\ge1/2$ normalize the transverse block by $A_0$. Use
half trace plus $\sqrt Q$, $Q=q_0^2+uv$, where $q_0$ is half
the diagonal difference and $u,v$ the directed off-diagonals.
Along the straight segment of entry perturbations, values, first
and mixed derivatives of entries cost at most $1.01,1.01,0.6$.
These follow from slopes of $d,A$ at most $0.001 A_0$ and the
derivatives of $\sqrt{BC}$. Entry variations cost at most
$(2.5\cdot10^{-9},3.5\cdot10^{-7},0.000055)e_*/A_0$.
The product rule gives
$$
 Q>0.24,\quad |Q_B|,|Q_C|\le4.1,\quad |Q_{BC}|\le7,\quad
 (|\dot Q|,|\dot Q_B|,|\dot Q_{BC}|)\le
 (1.1\cdot10^{-8},1.5\cdot10^{-6},0.00023)e_*/A_0
$$
and likewise for $C$. A dot is the segment derivative. The first
three derivatives of the square root cost at most $1.03,2.2,14$.
Apply the chain rule to $\dot Q/(2\sqrt Q)$, restore half trace,
the factor four and singleton. Integration gives
$|(H_*)_{BC}|<0.002 e_*$ and $|(H_*)_B|<0.00002 e_*$.

On $B\ge3/4$, $C\le1/2$, take $C>0$ first. The core radical is
the length of $w_0=(-d(B-C)/2,A\sqrt{BC})$, with
$|\partial_B w_0|\le6|w_0|$ by $B-C\ge1/4$ and the stated slopes.
The symmetrized perturbation $p_0$ of this vector has size below
$6\cdot10^{-9} e_*$ and derivative below $2\cdot10^{-6} e_*$.
Indeed (8) bounds each relative off-diagonal error by
$4\cdot10^{-7}e_*/A_0$. In differentiating the geometric mean,
each square-root ratio differs from one by at most
$10^{-6}e_*/A_0$ and the core derivative costs at most $A_0$.
Differentiating the length difference therefore costs at most
$|p_0'|+12|p_0|$ by subtracting unit vectors with base denominator
$|w_0|$. Thus $|(H_*)_B|<0.00002e_*$ also here. Pass **differences**
to $C=0$ by continuity, without differentiating a multiple root.

For $Y,Z\ge1/4$ charge four values. For $Y<1/4$, $C\le1/2$
subtract along $B$ at $C$ and one. Otherwise when $Y<1/4$
integrate the mixed derivative. Exchange coordinates as needed.
This gives $|[H_*]|\le0.01 YZ e_*$.

## 6. Removing the remaining polynomial error

Let $l$ be the positive transverse core root after singleton
subtraction and division by four, extended by continuity. In the
first case let $t_*=\beta S$, $l_0=2t_*BC/R$. Substitution yields
$$
 (l-l_0)(l+l_0+dR)=t_*^2 BC(B-C)^2/R^2 .
$$
The real pointwise cost is at most $10R\beta^2/\alpha$, including
zero by continuity. For the first derivative on $B\ge3/4$ allow
$B$ a complex disk of radius $1/5$. For the mixed derivative on
$B,C\ge1/2$ allow both disks. Each moving variable has real part
at least $\sqrt{1-0.4^2}$ times its modulus by the tangent to its
disk from zero. Thus
$$
 |BC|/|R|^2\le1/(4(1-0.4^2))<0.30,\quad |R|\ge0.55,\quad
 |B-C|\le1.2,\quad |d|\ge0.99\alpha .
$$
The square root for $2l/(dR)+1$ has argument
$1+4BC(2t_*/d+(t_*/d)^2)/R^2$ within $0.001$ of one.
Hence $|l+l_0+dR|\ge0.95\alpha|R|$ and the cost on the disks
is below $30\beta^2/\alpha$. Cauchy gives 150 and 750 for first
and mixed derivatives in these units. The three rectangle cases
above cost at most $\max(64\cdot80,16\cdot150,4\cdot750)<10000$
for $[4(l-l_0)]/YZ$. The singleton contributes $32\beta m YZ$
since the scalar and affine terms cancel. This proves (1) and the
first line of (2).

In the second case put $W=d^2(B-C)^2+4A^2BC$.
The core root is $(\sqrt W-dR)/2$. For $B,C>0$ its mixed
derivative is $2A^2(A^2-d^2)BC/W^{3/2}$. Since
$W\le A^2R^2$ this dominates $(A^2-d^2)\phi_{BC}/(2A)$.
Integrate on positive rectangles and then pass to the edges.
Thus $[4l]\ge4\alpha\beta YZ/A>0.99\beta YZ$.
The affine singleton drops, proving the second line of (2).

## 7. Test when the temporal scale is small

Here $h\le1/4$. To avoid using the earlier sign, take only the
weighted rate matrix of Section 2 of the
[marginal audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/7d2ba1557973cc79a81af03c92c43e63dec72eeb/notes/marginal-audit.md).
Write $c=(0,\sqrt B,\sqrt C)^t$, $J_0=2\operatorname{diag}(1,Y,Z)-TI$,
$H=cc^t+hJ_0$, $K_1=-4Tcc^t$, $S_0=\alpha+w$, $\epsilon=w/L$.
The divided rate is the top of
$\rho I+4L(H+\epsilon K_1+W_0)$ with $|\rho-1|<2\cdot10^{-27}$.
The fourth-weight absolute row norm of $4LW_0$ is at most
$\mu S_0$, $\mu=2\cdot10^{-11}$. Also $L<10^{-37}$,
$L^2\le3S_0$, $|L^2-w|\le2L\alpha+3s^2 w$ and
$\epsilon<10^{-75}$. These higher order inputs are essential here.

Let $u$ be the top of $H$. After subtracting $h(2-T)$ it equals
the core root in Section 6 with $A=1$, $d=2h-1$. Thus
$[u]\ge h(1-h)YZ$ by the same integrated derivative. Put $q=r-\rho$.
We recheck the log subtraction
$$
 \log r=\log\rho+4Lu/\rho-16wTR/\rho-8wR^2/\rho^2+\mathcal E.
$$
Pointwise the error of $q$ from $4Lu-16wTR$ is at most
$3\mu S_0+288wh/(1-12\epsilon)$. Indeed active off-diagonals
stay positive by extracting the two half cosines from the fourth
weight. Symmetric entry envelopes charge the $W_0$ term. For
$cc^t(1-4zT)+hJ_0$, $0\le z\le\epsilon$, the optimizer loses at
most $6h/(1-12\epsilon)$ in its $cc^t$ quotient against the vector
$c/\sqrt R$ by $\|J_0\|\le3$. Integrate in $z$, treating $R=0$
separately.

When $\min(Y,Z)<1/4$, use angular Taylor coefficients through
degree two separately, weighted by $0.02^{i+j}$ in summed spectral
norm. Along the rectangle $R\ge3/4$, and along $0\le h'\le h$
the reference gap is at least $R-2h'\ge1/4$ by a test on $c$
and restriction to its perpendicular. On the circle of radius
$0.12$ about the reference top, nonconstant terms cost at most
$3p+p^2/4$ with $p=0.02+0.02^2/2$ by pure and mixed derivatives
of the cosine entries. Throughout $H(h')+zK_1+v' W_0$,
$0\le v'\le1$, other terms cost below $0.001$ by
$\|K_1\|\le42$, $\|J_0\|\le4$, $\|4LW_0\|\le2.1\mu S_0$
in this norm. These follow by multiplication and the fourth weight
with row-to-operator factor $\sqrt3$. The resolvent costs below
18 and projection below 2.2 by geometric expansion. Integrating
the trace derivative in $v'$ thus costs $3(2.2)(2.1)\mu S_0$ in
rate units. At $v'=h'=0$ the active top is $(1-4zT)R$. Integrating
the mixed $h',z$ derivative by differentiating the projection costs
at most $4(3)(0.12)18^2(4)(42)wh$. Here $wh=\epsilon\alpha$.
This controls the error in $q$ also in the Taylor norm.

In either norm $|u|\le30$, $|u-R|\le30h$ by the trace and its
derivative, and $|R|\le3.1$. Hence $|q|\le130L$,
$|q-4LR|\le400S_0$. The quadratic error is bounded by
$400S_0(144L)+16(3.1)^2(2L\alpha+3s^2w)$ before the log prefactor.
With cubic cost $2(131L)^3$ the extra error is below $10^{-28}S_0$.
Thus $|\mathcal E|\le6.1\cdot10^{-11}S_0$ pointwise and the
Taylor norm is below $3\cdot10^{-10}S_0$. In the small increment
case integrate twice per angle by separate evenness. The factorials
cancel and $y^2 z^2\le\pi^4 YZ$. This costs at most
$3\cdot10^{-10}\pi^4 YZ S_0/(0.02)^4<0.19 YZ S_0$.
Else four point values suffice with still smaller loss.
The explicit quadratic correction has bracket
$16(1-(1/\rho-1)^2)wYZ$. Together with $4L[u]/\rho$ this proves
the last line of (2), including the regime where $\alpha/w$ is tiny.

## 8. What the checks establish

All constants used for passing to the thermodynamic symbol have slack
and are independent of volume. Approximate each angle on even grids
and use convergence of the ordered physical band. The estimates
concern spectral values and require no normalizable plane wave.
At fixed $t>0$ eventually $\alpha\ge10^5\beta$ and both errors in
(1) are $O_t(s^6 YZ)$. Interchanging that expansion with arbitrary
$t\downarrow0$ is unwarranted.

The companion tests enumerate cut patterns and local neighbors,
compare the mass and logarithmic sums, and stress small directed
determinants, very unequal momenta and budgets. The Lean file
checks scalar identities and an inequality. Neither is a formal
proof of the analytic inputs. This audit leaves the prior
fixed-spacing centered contraction, physical band and effective
mass at their existing scope. The shrinking off-plane region still
requires a joint comparison. No microscopic TECT derivation,
continuum extrapolation, continuum Yang-Mills mass gap or outside
review is claimed.
