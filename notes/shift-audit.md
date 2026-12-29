# A symmetric transfer check of the first shift

## 1. Result and shared inputs

This is a second internal derivation with a known
[target](https://github.com/TECT-OpenPhysics/TECT-YM/blob/b4e88b987af927c9bc905675076635a605c3aa8f/notes/first-shift.md).
We use the symmetric exponential mass form, two independent copies
of the common link for projection, and characteristic polynomials.
The sign test uses series with exact tails and Bernstein coefficients.

Keep the four-dimensional Euclidean SU(2) Wilson theory on the
full gauge-invariant Haar row, no representation cutoff, spatial
periods $N\ge6$ on cubes and the stationary two-sided path reflected
at zero. Keep positive spacings $\ell,a$ and $\hbar=1$. The box is
$$
 0<t\le 13/10,\qquad 0<s\le\min(2^{-62},10^{-10}t).
$$
Write $E(x,y,z)$ for the least centered plaquette band energy
at momentum $(x,y,z)/\ell$. Angles are modulo $2\pi$.
With $X,Y,Z$ the respective squared sines of the half angles and
$[E]=E(x,y,z)-E(x,y,0)-E(x,0,z)+E(x,0,0)$, take
$$
 R=\frac{-a[E]}{YZ(\alpha\sqrt{1-X}+\beta)},\qquad YZ>0.
$$
For modified Bessel functions at $t$ put
$$
 k=I_2/I_1,\quad v=k^2,\quad j=I_3/I_1,\quad h=I_4/I_2,\quad
 \rho=j/v,\quad H(x)=1/(1-x)-1/2,
$$
$$
 A_2=\{H(v)+3H(vj)-4H(v^2)\}/16,\quad
 \alpha=s^2 A_2,\quad \beta=s^4/256,\quad \eta=\beta/\alpha.
$$
We share the [fixed-coupling theorem and audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/b4e88b987af927c9bc905675076635a605c3aa8f/notes/fixed-audit.md)
for the location and value of the infimum over the limiting
torus and also over the union of physical grids,
$$
 R_*=-4a\,\partial_y^2\partial_z^2 E_\infty(0)/(\alpha+\beta).
$$
No individual finite grid attains it. Shared analytic inputs are
the normalized graph on square coordinates, isolation of all three
rates, local deletion, the absolute log row bound and convergence
to the thermodynamic symbol as specified there and in
[the full comparison audit, Section 2](https://github.com/TECT-OpenPhysics/TECT-YM/blob/b4e88b987af927c9bc905675076635a605c3aa8f/notes/all-audit.md).
We use $A_2\ge t^2/600$, $0<j\le v<1/9$ from those inputs,
and $0<h<1$ from $I_2-I_4=6I_3/t$. Thus $\eta\le2.35\cdot10^{-20}$.

With $p=16/27$, we recover at fixed $t$
$$
 R_*=p+\frac{s^2 F(t)}{432A_2}+O_t(s^4).
$$
Our enclosures strengthen the estimates to
$$
 \boxed{19.66\,v<F(t)-1<35.84\,v,\qquad
            0.591\,\eta<R_*-p<2.96\,\eta.}                     \tag{1}
$$
The range of couplings has not changed. Below $B_J$ denotes
the coefficient multiplying $\beta J$ in the specified matrix
basis, equal to $16b$ in the target. We also find
$-1.34v<B_J<-0.62v$. This sign in a matrix decomposition is
distinct from the sign of the total physical correction.

## 2. Start from the symmetric transfer

Use normalized temporal convolution $A_t$ with one-link density
proportional to $\exp(t q\cdot q')$ for unit quaternions. For full
fundamental square traces $F_f$, let $U=\sum_f F_f/2$,
$M=e^{sU/2}$, $K=M A_t M$ and $K\Omega=\Lambda\Omega$
with positive Haar-unit $\Omega$. Multiplication by $\Omega$
takes the stationary transition $K(\Omega f)/(\Lambda\Omega)$
on density $\Omega^2$ to $K/\Lambda$. The centered space goes
to $\Omega^\perp$. The selected log rate on the graph $G$
after division by $k^4$ is $-aE-4\log k$. Times remain $na$.

At finite volume, $K\psi=k^4 z\psi$ gives the two self-adjoint
forms $B_0 u=z e^{-sU}u$ with $B_0=A_t/k^4$, $u=M\psi$.
The mass form is positive. In the sheet-even sector take $\Pi$
onto the full square traces, $Q=I-\Pi$, and write
$$
 \xi=1-1/z,\quad V=1-e^{-sU},\quad
 C_\xi=Q(I-(1-\xi)B_0)^{-1}Q .
$$
Invert only in $Q$, retaining the vacuum. Since $B_0\Pi=\Pi$,
block elimination gives
$$
 \xi\Pi u=\Pi V(I-C_\xi V)^{-1}\Pi u.
$$
Use this at nonconstant characters, as in the
[mass calculation, Section 1](https://github.com/TECT-OpenPhysics/TECT-YM/blob/b4e88b987af927c9bc905675076635a605c3aa8f/notes/common-audit.md).
Translation kills the constant component of $u$ there. Conversion
to the normalized creator graph does not change the square
coordinates up to a common factor, since a proper nonempty
subforest of a square carries no mean-zero invariant. The whole
perturbed band projects invertibly near zero at fixed $N,t$.
Substitute $\xi$ on the right on a spanning family, so degeneracy
does not require a choice of individual lines.

Independent link sign flips require an even total count on
each link including both marks. The odd-multiplicity faces
through seven occurrences are empty or a unit cube boundary.
Indeed a nonzero dual period requires at least $N^2$ edges.
A dual cut with at most seven edges has at most one nonconstant
slice in each direction, since each costs at least four in-plane
edges. Constant slices agree by intersection, leaving at most
one exceptional site. This also removes odd degrees through five.

Let $T_i(\xi)$ denote the coefficients on the right, evaluated
at zero when the argument is missing. From $-\log(1-\xi)$ we get
$$
 \log G+(\log\Lambda)I=s^2T_2+
 s^4(T_4+T'_2T_2+T_2^2/2)+O_{N,t}(s^6).                       \tag{2}
$$
A cut of free ratio $x$ has value $1/(1-x)$ and derivative
$-(H(x)^2-1/4)$. A removed square has cut value zero.
The outer cuts cannot be squares by parity. For the three cut
values $a_1,b_1,c_1$ in order, a block of length $r$ has
weight $(-1)^{r+1}/r!$. All eight ways of placing cuts give
$$
 -1/24+(a_1+c_1)/6+b_1/4-(a_1b_1+a_1c_1+b_1c_1)/2+a_1b_1c_1.
$$
Put $A=a_1-1/2$, $C=c_1-1/2$. This equals
$(b_1-1/2)AC-(A+C)/12$. If the middle state is a removed
square the first term is $-AC/2$, exactly canceled by $T_2^2/2$ after inserting the square
resolution of identity. Hence the complete weight apart from
$T'_2T_2$ is
$$
 A H_{\rm mid} C-(A+C)/12,                                   \tag{3}
$$
where $H_{\rm mid}=0$ on squares. This uses the whole projected
square space. Even if the cuts on a shared link do not commute,
the equality holds with the ordered projections between the
insertions. Dropping either square term fails this identity.

## 3. Independent link projection and path enumeration

Use full traces on the four insertions, multiplying by $1/16$
at the end. For functions of the common link $q$, the degree-one
orthogonal projector has kernel $4q\cdot q'$ by coordinate
orthogonality on $S^3$. The remaining part of an odd cubic is
degree three by the symmetric traceless tensor decomposition.
For independent links write $x=q\cdot q'$. Then
$\mathbb E x^2=1/4$, $\mathbb E x^4=1/8$ by rotational invariance
(or integration against $2\sqrt{1-x^2}/\pi$). A private staple
$a_i$ is uniform, and $F_i(q)=2a_i\cdot q$ after orienting the
trace. Its two-copy contraction is $x$, and the contraction of
$F_i^2-1$ is $(4x^2-1)/3$ by the fourth spherical moment.

For three different staples the product $T=F_1F_2F_3$ therefore
has degree-one mass $4\mathbb E x^4=1/2$. For
$V_0=(F_1^2-1)F_2$ that mass is
$4\mathbb E[x^2(4x^2-1)]/3=1/3$. Both total squared norms are
one. This derivation needs no harmonic coefficients from the target.

**Two end faces.** Put $S=H(v)$, $l=H(vj)$, $K_0=H(v^2)$,
$D=H(j^4/v^2)$, $M_0=(S+3l)/4$, $u_0=M_0-K_0$ and
$e_0=(S^2+3l^2)/4-K_0^2$. Vacuum and adjoint loop use $-K_0,D$.
For distinct adjacent faces the singlet in $F_1F_2$ is
$a_1\cdot a_2$ with mass $1/4$. Multiplying by $F_1$ and
removing the square $F_2$ gives
$W=F_1(a_1\cdot a_2)-F_2/4$. Its norm squared is $3/16$
and $\langle W,V_0\rangle=1/4$ by contracting the second staple
first and using $\int F_1^4=2$. It has degree one on $q$.
Equality in Cauchy-Schwarz with the projected $V_0$ shows
$W=(3/4)\Pi_1 V_0$. This gives the outer multiplier
$B_1=3S/4+l/4$ in degree one and $l$ in degree three.

Between marks $f,g$ consider the four orderings of $f,f,f,g$.
The two beginning with $ff$ have only a square in common between
the halves. Indeed projecting the doubled $g$ onto its private
constants leaves $f$. In the other two the middle non-square
is $V_0$. The left multiplier is respectively $D$ or the product
multiplier, the right always the product multiplier. The three
private adjoint links and the remaining fundamentals give
$j^3,j^3h$ in the two channels. Thus the middle contribution is
$$
 W_1=(D+B_1)B_1 H(j^3)/3+2(D+l)l H(j^3h)/3 .
$$
For disjoint ends it is $W_0=(D+K_0)K_0 H(j^4)$.
The four outer sums of (3) together are
$3(-K_0+D)+8M_0-2K_0$ before the factor $-1/12$.
Here the product paired against $F_f^3 F_g$ gives $2M_0$
since the singlet pairs to $1/2$. Including reversed multiplicities
gives $2(W_1-W_0-2u_0/3)$ in the neighbor minus disjoint difference.

**Third face.** For the 12 words with inserts $f,g,l_0,l_0$
use incidence bits of values $1,2,4$ for $fg,fl_0,gl_0$.
Call the full sum of (3) $T_i$ at mask $i$, using $T_8$ for
three faces on one link. These local $T_i$ are unrelated to the
operator coefficients in (2). Eight words have only a square
common to the halves. Projecting the private links of the extra
doubled face onto constants commutes with the middle cut and
leaves a multiple of the odd square. The other four words have
all three traces on each side. The left pair is $fg$ or $fl_0$,
the right pair $fg$ or $gl_0$. In particular one word can use
the same pair twice. The outer-only terms sum to
$(K_0-\mathbb E(x_1+x_2+x_3))/2$ in bit order. The first
insert is $f,g,l_0$ with counts $3,3,6$ and the last reverses
the roles of $f,g$. This count includes the eight removed middles.

On distinct shared links assign $x_i=K_0$ to absent, $S$ to
singlet and $l$ to adjoint. The latter two have marginal masses
$1/4,3/4$. Each specified pair of singlets has joint mass $1/16$
by two trace mergers, each contributing $1/2$ in amplitude.
At a corner any two force the third by invariance at the vertex.
Inclusion-exclusion determines the full distribution. The outer
pair projections can be commuted past the remaining private
trace on their link. With $n$ incidences and $m_0$ singlets
the four middle terms thus sum to
$$
 \mathbb E\{H(v^{4-n}j^{n-m_0})(x_1+x_2)(x_1+x_3)\}.
$$
This uses $12-2n$ private fundamentals.

For one common link the three singlet vectors
$U_{ij}=(a_i\cdot a_j)F_k$, with $k$ remaining, lie in degree
one and each pairs to $1/4$ with the full product. Their Gram
entries are $1/4$ on the diagonal and $1/16$ otherwise by
successive second moments. The four pairings use the same
projector once and distinct projectors three times. Thus the
singlet-singlet entry in their sum is $7/16$. Each row and column
sum in the degree-one table equals one (four times $1/4$ for
singlets, with total four times $1/2$). The table is
$$
 \frac1{16}\begin{pmatrix}7&9\\9&7\end{pmatrix}.
$$
Degree three has only the adjoint-adjoint entry, equal to two.
The nine private links and the remaining degree-one or degree-three
factor give the middle sum
$$
 (7S^2+18Sl+7l^2)H(v^3)/16+2l^2H(v^3h).
$$
The outer-only sum here uses all three means $M_0$.
Relative to the centered tables in the target these full $T_i$
retain $(\mathbb E x_1+K_0-1)/2$. It must be retained through
the volume cancellation.

## 4. Count paths and cancel the volume term

Let $J$ count distinct neighbors sharing an edge, $J_\perp$ its
normal-changing part and $O$ the two opposite faces. Equal marks
contribute only to a constant scalar. Write $n_f=3N^3$.
The two-insert mass sum has uncut weight $-1/2$ in each order.
Off diagonal the vacuum and a disjoint product cancel. The
neighbor excess is $u_0$. On the diagonal the squared trace is
vacuum plus adjoint, both of unit squared norm. Its cut gives
$D-K_0$ after the uncut weight, and the other $n_f-1$ choices
give $(n_f-1)K_0+12u_0$. The derivative of the disjoint
off-diagonal is $-2(K_0^2-1/4)$ before the common factor.
Subtracting this times the all-ones matrix also changes the
diagonal. On nonconstant characters we get
$$
 4T_2=(D+(n_f-2)K_0+12u_0)I+u_0J,\qquad
 -4T'_2=(D^2-1/4+(n_f-2)(K_0^2-1/4)+12e_0)I+e_0J .
$$

Among third faces touching neither end, take a product cut
$x=H(z)$ at the ends. The full contribution for this channel
is $H(zv^2)(x+K_0)^2-(x+K_0)/2$. Use
$H(zv^2)(x+K_0)=xK_0+1/4$. Subtraction of the disjoint case and
averaging yield
$$
 T_1-T_0=(K_0^2-1/4)u_0+K_0e_0.
$$
Taking this as the baseline for all $n_f-2$ choices cancels
the entire extensive $J$ term in $16T'_2T_2$.
Ignoring the disjoint derivative would leave an extra
$-2(K_0^2-1/4)u_0$ in the neighbor coefficient.

For disjoint ends each has twelve neighbors. The joint correction
per common neighbor is $H_c=T_6-T_2-T_4+T_0$, where the subscripts
now denote the third-face tables. Count all such paths with $J^2$,
up to a scalar return. For adjacent coplanar ends exactly two of
the eleven available neighbors on each side are common, both on
the shared link. This gives 18 single incidences and two common
ones. For perpendicular ends there are two additional common
neighbors at the two ends of the edge, replacing four singles.
Indeed any additional square must join one edge of each mark.
Parallel outer edges cannot be opposite edges of a single square,
so the joining edges meet at a vertex. Periods at least six give
the same local incidences. Put $V_c=T_7-T_3-T_5+T_1$. The
nonconstant repeated-face contribution in units of $\beta$ is
$$
 B_J J + 32(V_c-H_c)J_\perp+mJ^2,\qquad m=16(H_c-u_0e_0),
$$
$$
 \begin{aligned}
 B_J/16={}&2(W_1-W_0-2u_0/3)+18(T_3-T_1)+2(T_8-T_1)\\
           &-24(T_2-T_0)-2H_c-(D^2-1/4)u_0-De_0-24u_0 e_0 .
 \end{aligned}
$$
Here $T_3=T_5$, $T_2=T_4$ by interchanging the marks.
This is exactly the shared-link coefficient in the target after
restoring its background. The conversion is $256/16$.

For six distinct faces orient the cube boundary consistently.
Contraction of twelve links with eight index loops gives
$2^{8-12-4}=1/256$ including the half traces. Only singlets on
finished edges can close. In each of 24 orders, a prefix of
$r$ faces including the first mark with $i$ adjacent pairs leaves
$4r-2i$ open edges. Use $v$ for six and $v^2$ for eight. The
following counts index those cuts by 1 and 2.

| Cut sequence | Opposite | Adjacent |
|---|---:|---:|
| 111 | 16 | 8 |
| 121 | 8 | 6 |
| 122 | 0 | 4 |
| 221 | 0 | 4 |
| 222 | 0 | 2 |

Summing (3) gives $P_o,P_a$ respectively. Consequently
$$
 \log G=gI+\alpha J+\beta(B_JJ+P_oO+P J_\perp+mJ^2)+E_6,\qquad
 P=P_a+32(V_c-H_c) .                                           \tag{4}
$$
The scalar $g$ includes the actual vacuum division. At zero
momentum use the shared normalized deletion input. Through
degree five the log has spatial sum range at most six, while
the displayed incidence polynomial travels at most two.
A difference confined to the zero character would be constant
in anchor displacement. At $(3,3,3)$ every center displacement
has shortest sum distance at least $15/2$, including $N=6$.
Both kernels vanish there. This excludes the exceptional shift.

## 5. Mixed derivative from a determinant

Put $d_i=1-X_i$, $c_i=\sqrt{d_i}$, $D_c=\mathrm{diag}(d_i)$,
$T=\sum d_i$, $N_c=cc^t-2D_c$. Center offsets and the two
$N^{-3/2}$ normalizations give $J=4((T-1)I+N_c)$,
$O=4D_c-2I$ and $J_\perp=4(N_c+D_c)$. Period shifts conjugate
all three by the same signs. Work only near the origin.
For the top root $r$ of $N_c+\theta D_c$, put $q=2-\theta$
and let $e_i$ be the elementary symmetric functions of the $d_i$.
Expanding the determinant gives
$$
 r^3+(q-1)Tr^2+q(q-2)e_2r+q^2(q-3)e_3=0.
$$
At $\theta=0$, implicit differentiation in $\theta$ yields
$w=(Tr+2e_2)/(3r+2T)$. At $X=0$ set $Y^2=Z^2=0$ for the
coefficient calculation. Then
$$
 r=1-(Y+Z)/3+4YZ/27,\quad
 w=1-(Y+Z)/3+2YZ/27 .
$$
Indeed $9r_{YZ}+12/9+4/3=4$ and
$9w_{YZ}+2+3r_{YZ}=3r_{YZ}+2/3+2$.
Freezing the eigenline gives zero instead of $2/27$.
For $\mu=4(T-1+r)$ the four mixed derivatives of the
first-order responses to $J,O,J_\perp,J^2$ are those of
$\mu,4w-2,4(r+w),\mu^2$, respectively. They equal
$$
 p,\quad p/2,\quad 3p/2,\quad 120p .
$$
The independent program expands the full three-by-three
determinant modulo $Y^2,Z^2,\theta^2$, with simple-root
derivative 144 for $J$. Since two ordinary angle derivatives
per axis contribute $1/4$ together, (4) gives
$$
 R_*-p=\frac{\eta}{1+\eta}(p F+\epsilon),\qquad
 F=B_J+P_o/2+3P/2+120m-1 .
$$
The denominator contributes the minus one.

## 6. Sign certificate and analytic error

The program `checks/shift_audit.py` uses no imported result
tables. Expand the cut sums as rational combinations of products
of $H(v^i\rho^j h^k)$, $i>0$. The vacuum has already been
reduced by $H(v^{-2})=-H(v^2)$. Combine identical products.
Truncate at degree ten in $v$ using $H(x)=1/2+\sum_{n\ge1}x^n$.
For each product before applying its signed coefficient, the
absolute remainder is bounded by its exact value at $(1/9,1,1)$
minus its truncation there. All monomials have nonnegative
coefficients. For $B_J/v$ and $(F-1)/v$ the combined constant
term vanishes, and the bound on the divided tail is nine times
the undivided bound by the same positive series argument.
No lower cutoff on $v$ is used.

Transform the polynomial in $(9v,\rho,h)$ to the tensor Bernstein
basis on the unit cube. For degree $n$ in an axis, the coefficient
of index $i$ for the monomial of degree $j$ is
$\binom{i}{j}/\binom{n}{j}$ for $i\ge j$ and zero otherwise,
by the binomial theorem. The basis sums to one and is nonnegative.
Taking the extreme coefficients, including zero for missing
entries, and adding the absolute tails gives the following outward
bounds in millionths. Tail allowances are already included.

| Quantity | Lower | Upper | Tail at most |
|---|---:|---:|---:|
| $B_J/v$ | -1333343 | -628750 | 10 |
| $P_o$ | 999999 | 3007813 | 1 |
| $P$ | 999999 | 2671204 | 1 |
| $m$ | -1 | 5063 | 1 |
| $(F-1)/v$ | 19666614 | 35837624 | 53 |

The last row gives $1<F<4.99$ and the coefficient part of (1).
The formal expansion starts with $F=1+(59/3)v+O(v^2)$
uniformly in the other two algebraic variables. There is no
physical assertion at $t=0$.

For the analytic remainder subtract $(g+4\alpha(T-1))I$ in (4)
and divide by $4\alpha$. The resulting matrix is
$$
 N_c+\eta L+E_6/(4\alpha),\quad
 4L=B_J J+P_oO+P J_\perp+mJ^2.
$$
On $|X_i|\le1/192$, rationalizing the square roots gives
$|c_i-1|\le (1/192)/(1+\sqrt{191/192})$. Entry bounds then
give $\|N_c-N_c(0)\|_2<0.02$. The absolute row and column
sums of $J,O,J_\perp$ are bounded by $13,3,9$, so $\|L\|_2<10$.
For complex $|z|\le1/96$ the matrix $N_c+z L$ is within
$0.13$ of the normal matrix $N_c(0)$ with spectrum $1,-2,-2$.
The resolvent Neumann series on the circle of radius $1.5$
about one keeps the spectral projection rank one by continuity.
The simple root is holomorphic and within $0.13$ of one.
Cauchy in $z$ bounds its tail beyond order one at $\eta$ by
$0.26\cdot96^2\eta^2$.

For the log remainder use the shared spatial absolute row
estimate $0.9(18000s)^n$ in degree $n\ge6$. Each graph factor
of degree $i\ge2$ has range at most $i+1$, so the log product
travels at most $3n/2$ per coordinate. Average tied shortest
lifts. This keeps their physical phases and both period parities.
Reflections give cosines. Each is the average of powers of
$\sqrt{1-X_i}\pm i\sqrt{X_i}$ of degree twice its frequency.
Odd square-root powers in $X_i$ cancel. Each base is bounded by
$\sqrt{193/192}+\sqrt{1/192}<1.075$. Thus with
$\sigma=(2^{62}s)^2$ and $q_0=18000\cdot1.075^9\,2^{-62}$,
$$
 C_0=\frac{0.9\cdot64\cdot18000^6\cdot1.075^{54}}
             {2^{124}(1-q_0)}<4.58\cdot10^{-9},\qquad
 \|E_6/(4\alpha)\|_2\le 1.74 C_0\eta\sigma .
$$
Here $s^6/(4\alpha)=64s^2\eta$. The absolute row bound carries
through the Fourier sum, so the factor $\sqrt3<1.74$ suffices
by the Frobenius norm. The estimates pass to the limiting symbol
by local convergence with summable tails.

Along the straight path adding this last error at $z=\eta$,
the distance to $N_c(0)$ stays below $0.03$. The rank-one
projection has norm at most $1.5/(1.5-0.03)<1.04$ by the
circle integral. The eigenvalue derivative is the trace of
that projection times the perturbation. Its absolute value
is bounded by the same factor times the perturbation norm
since rank one makes the trace and operator norms of the
projection equal. This argument allows nonsymmetric matrices.
Mixed Cauchy differentiation costs $192^2$, and the conversion
to $\epsilon$ costs $4/\eta$. It follows that
$$
 |\epsilon|\le 4\cdot192^2(1.04\cdot1.74 C_0\sigma+
               0.26\cdot96^2\eta)
 <0.0013\sigma+400000000\eta<0.00131 .
$$
This proves the ratio bounds in (1). Both $\sigma,\eta$ are
$O_t(s^2)$ at fixed positive $t$, and $p/256=1/432$.

## 7. Adverse tests and limits

The direct incidence test initially allocated bins for at most
two common neighbors away from the shared edge. Disjoint ends
can have three or four. On each of periods 6, 7 and 9, for a
fixed start the disjoint counts with one through four common
neighbors are $28,4,16,2$. Including the four coplanar neighbors,
eight perpendicular neighbors and twelve returns gives
$28+8+48+8+8+32+12=144$ ordered paths. The revised check
uses unrestricted counts. The matrix $J^2$ already counts all
these paths. No change in the target is required.

The checks also keep the square projection, disjoint derivative
and changing eigenline visible. The bounds on the signed terms
and the smaller remainder are additional internal estimates.
The Python test covers finite cut algebra, determinant arithmetic,
incidence and enclosure calculations. The ten Lean statements
in `PlaquetteShiftAudit.lean` check selected scalar steps.
Neither certifies the analytic Wilson inputs. External review
is open. This result supplies no microscopic TECT derivation,
continuum construction or continuum Yang-Mills mass gap.
