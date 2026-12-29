# The first shift of the optimal normalized energy saving

## 1. Result

Use the [fixed-coupling audit](https://github.com/TECT-OpenPhysics/TECT-YM/blob/d9f12618e7d6fa67cfdef67113bc802250b07e7e/notes/fixed-audit.md),
Sections 1 to 3 and its infimum theorem. Keep the four-dimensional
Euclidean SU(2) Wilson model on periodic spatial cubes of side $N\ge6$,
the full gauge-invariant Haar row, the stationary two-sided path,
fixed spacings $\ell,a>0$, $\hbar=1$ and
$$
 0<t\le13/10,\qquad 0<s\le\min(2^{-62},10^{-10}t).
$$
Here $t$ is the temporal coupling and $s$ is the spatial coupling.
For lattice angles $x,y,z$ modulo $2\pi$ put $(X,Y,Z)=(\sin^2(x/2),\sin^2(y/2),\sin^2(z/2))$. With $E$ the least centered plaquette
band energy at momentum $(x,y,z)/\ell$, set
$$
 D=-a(E(x,y,z)-E(x,y,0)-E(x,0,z)+E(x,0,0)).
$$
Then $D/a$ is the energy saved on adding $z$ with $y$ present.
Use modified Bessel functions at $t$ and write
$$
 k=I_2/I_1,\quad v=k^2,\quad j=I_3/I_1,\quad h=I_4/I_2,\quad
 d(z)=z/(1-z),\quad A_2=(d(v)+3d(vj)-4d(v^2))/16,
$$
$$
 \alpha=s^2 A_2,\qquad \beta=s^4/256,\qquad \eta=\beta/\alpha.
$$
The prior result identifies the infimum of
$R=D/(YZ(\alpha\sqrt{1-X}+\beta))$ on $YZ>0$, both in the
thermodynamic limit and over the union of physical grids, as
$$
 R_*=-4a\,\partial_y^2\partial_z^2E_\infty(0)/(\alpha+\beta).
$$
An individual grid has a higher minimum. Put $p=16/27$.
We obtain, with $F(t)$ given in Section 5,
$$
 \boxed{R_*=p+\frac{s^2}{432 A_2}F(t)+O_t(s^4),\qquad
             0.98<F(t)<6.}                                      \tag{1}
$$
In fact throughout the specified box
$$
 \boxed{0.57\,\eta<R_*-p<3.6\,\eta.}                             \tag{2}
$$
Thus the positive sign holds also at fixed nonzero $s$ in this range.
The estimate is dimensionless. It gives no new coupling range.
The coefficient in (1) is for fixed $t$ and can grow as $t$ decreases.

## 2. Logarithm and the volume cancellation to be checked

Write $U=\sum_f\chi_f/2$ with full fundamental square traces,
$M=\exp(sU/2)$ and $K=M A_t M$. The normalized temporal product
convolution $A_t$ has single-link density proportional to
$\exp(t q\cdot q')$ on unit quaternions. For the Haar-unit positive
Perron vector $K\Omega=\Lambda\Omega$, multiplication by $\Omega$
takes the stationary transition $K(\Omega f)/(\Lambda\Omega)$ in
density $\Omega^2$ to $K/\Lambda$. The selected log rate on the
centered graph $G$ after division also by $k^4$ is $-aE-4\log k$.
Time is $na$ after $n$ steps.

We use the [odd pencil](https://github.com/TECT-OpenPhysics/TECT-YM/blob/d9f12618e7d6fa67cfdef67113bc802250b07e7e/notes/radius-audit.md),
Sections 2 and 3, on nonconstant characters. For
$B=A_t/k^4$, let $\Pi$ project on the orthonormal square traces in
the sheet-even sector. On its complement, including the vacuum,
put $C=H(B)$ with $H(z)=(1+z)/(2(1-z))$, and
$C'=-(H(B)^2-1/4)$. Extend both by zero on squares.
At fixed $N,t$ the raw log in square coordinates is
$$
 \log G+(\log\Lambda)I=s^2 S+s^4\left\{
 \Pi[UCUCUCU-(U^3CU+UCU^3)/12]\Pi+S'S\right\}+O_{N,t}(s^6),
 \quad S=\Pi UCU\Pi,\quad S'=\Pi UC'U\Pi .                     \tag{3}
$$
Indeed the odd vertices are $2\tanh(sU/2)$, and the cut at log
rate $y$ uses $H(e^{-y}B)$. This accounts for the derivative
feedback $S'S$. Subtracting a further half square of $S$ would
change the answer. The binary closed-face test through seven
occurrences leaves just even multiplicities or one cube.
We use the [zero-character argument](https://github.com/TECT-OpenPhysics/TECT-YM/blob/d9f12618e7d6fa67cfdef67113bc802250b07e7e/notes/all-audit.md),
Section 2, to transfer the polynomial to the normalized graph
including the origin by locality. We do not apply a nonconstant
character identity directly to the vacuum character.

Let $J$ count shared links between distinct faces, $J_\perp$ its
part changing the normal and $O$ the opposite face of a cube
in either direction. Abbreviate
$$
 S_0=H(v),\quad l=H(vj),\quad K_0=H(v^2),\quad D_0=H(j^4/v^2),
 \quad L=S_0-l,\quad M_0=(S_0+3l)/4,
$$
$$
 u=M_0-K_0=4A_2,\qquad e=(S_0^2+3l^2)/4-K_0^2 .
$$
There are $n_f=3N^3$ faces. A doubled mark splits into the vacuum
and the adjoint loop with unit squared norms, so the cut sum is
$-K_0+D_0$. Distinct marks give the vacuum path and a product path.
The product uses $K_0$ for disjoint marks and $M_0$ for neighbors.
There are twelve neighbors. The disjoint sum vanishes but its
derivative before the insertion factor is $-2(K_0^2-1/4)$.
Subtract this constant times the all-ones matrix from the derivative
before retaining the diagonal. On nonconstant characters this gives
$$
 4S=(D_0+(n_f-2)K_0+12u)I+uJ,
$$
$$
 -4S'=(D_0^2-1/4+(n_f-2)(K_0^2-1/4)+12e)I+eJ.
$$
Consequently $16 S'S$ supplies $-ueJ^2$ and the coefficient
$$
 -(D_0^2-1/4)u-D_0e-24ue-(n_f-2)((K_0^2-1/4)u+K_0e)           \tag{4}
$$
of $J$. We next compute with the same factor 16 on four insertions,
thus using full traces throughout. Equal endpoints give only a
constant scalar.

## 3. Two distinct faces

For distinct marks $f,g$, first take the four inserts $f,f,f,g$.
If the two initial inserts are $f,f$, projection on the private
links of $g$ in the opposite half leaves just the square $f$,
killed in the middle. The surviving orders are $fgff,gfff$.
For neighboring faces write their traces as $F_f=2a_1\cdot q$,
$F_g=2a_2\cdot q$ with independent unit quaternion staples and
shared quaternion $q$. Put
$$
 V=(F_f^2-1)F_g,\qquad W=F_f(a_1\cdot a_2)-F_g/4 .
$$
After removing $F_g$ the two possible left vectors are $D_0 V$
and $lV+L W$. The right vector in both orders is $lV+L W$.
Indeed the singlet on the shared link in $F_f F_g$ is $a_1\cdot a_2$.
Averaging $F_f(a_1\cdot a_2)$ over $a_1$ gives $F_g/4$.

The squared norms of $V,W$ are $1,3/16$ and their inner product
is $1/4$. These follow by fixing $q$ and using the second and
fourth spherical moments. The degree-one component of $V$ on
$q$ is $4W/3$. To see this homogenize $V$ with $-|q|^2 F_g$ in
place of $-F_g$. Its Laplacian is $16W$ and
$\Delta(|q|^2 W)=12W$. Thus the two squared masses of $V$ are
$1/3,2/3$. The three private links of $f$ carry the adjoint since
the dependence on the staple is traceless quadratic, and those
of $g$ are fundamental. With $b_1=l+3L/4$, the sum and its
disjoint counterpart are
$$
 W_1=(D_0 b_1+b_1^2)H(j^3)/3+
       2(D_0l+l^2)H(j^3h)/3,\qquad
 W_0=(D_0K_0+K_0^2)H(j^4).
$$
The degree-three link carries $I_4/I_1=kh$. For disjoint faces
removing $F_g$ leaves just the product of the adjoint loop and
the fundamental square.

For the one-cut terms in (3), the first insert is $f$ three
times giving $-K_0+D_0$ each, or $g$ once giving $2M_0$.
At the other end the last insert is $f$ three times giving
$2M_0$ each, or $g$ once giving $-2K_0$. Here
$\langle F_f^3 F_g,a_1\cdot a_2\rangle=1/2$ and
$\int F_f^4 F_g^2=2$. Subtracting the disjoint case and including
the interchanged multiset therefore gives
$$
 B_2^{\rm faces}=2(W_1-W_0-2u/3).
$$

## 4. Three distinct faces

The inserts are $f,g,l_0,l_0$ with third face $l_0$. Index the
incidences $fg,fl_0,gl_0$ by bits of value $1,2,4$. Denote the
result for mask $i$ by $T_i$ after the subtraction described below.
First suppose all shared links are different. Each present link
has a singlet or adjoint. For $n$ present links each specified
subset of $b$ singlets has mass $3^{n-b}/4^n$ for $n\le2$, and
$(6,3,0,1)_b/16$ for $n=3$. The latter case is a cube corner.
One trace merger gives squared mass $1/4$, two give $1/16$,
and the invariant at the corner forces the third singlet given
two. This is the joint law of the
[cut calculation](https://github.com/TECT-OpenPhysics/TECT-YM/blob/d9f12618e7d6fa67cfdef67113bc802250b07e7e/notes/common-audit.md),
Section 2.

Let $x_1,x_2,x_3$ in bit order be $S_0$ for a singlet, $l$ for
an adjoint and $K_0$ on an absent link. The middle free ratio
is $r=v^{4-n}j^{n-b}$. Eight of twelve words have a repeated
face in one half absent in the other. Project its private links
onto constants, commuting with the middle cut. The outside
contraction leaves only the odd square and the cut kills it.
The other four words choose the left pair from $fg,fl_0$ and
the right from $fg,gl_0$. The one-cut vertices count first
inserts $f,g,l_0$ with multiplicities $3,3,6$ giving the mean
of $-K_0,x_1,x_2$ respectively. Last inserts interchange $f,g$
and use $x_3$ for $l_0$. In a doubled outside pair the remaining
private squared trace integrates to one. The sum is therefore
$$
 \mathbb E[H(r)(x_1+x_2)(x_1+x_3)+(K_0-x_1-x_2-x_3)/2].
$$
Subtract $(\mathbb E x_1+K_0-1)/2$, which depends only on the
end incidence. With $y_i=x_i-1/2$ the result is
$$
 T_i=\mathbb E[(y_1+y_2)(y_1+y_3)/2+
                    d(r)(x_1+x_2)(x_1+x_3)] .
$$

**Three faces on one link.** The same private contractions apply,
but three pair labels on this single link cannot be projected
independently. With $F_i=2a_i\cdot q$ for the three independent
staples put $T'=F_1F_2F_3$ and $U_{ij}=(a_i\cdot a_j)F_k$
for the remaining $k$. The Gram matrix of the $U$ has diagonal
$1/4$ and off-diagonal $1/16$. Each pairs with $T'$ to $1/4$.
Indeed conditioning on $q$ and contracting each independent
staple uses $\mathbb E a_i a_i^t=I/4$. The degree-one part of
$T'$ is $(2/3)\sum U_{ij}$ by the Laplacian, of squared norm
$1/2$. The remaining cubic has squared norm $1/2$.
Left and right sums are $2lT'+L(U_{12}+U_{13})$ and
$2lT'+L(U_{12}+U_{23})$. Nine private fundamentals give middle
ratios $v^3,v^3h$ with the common link included. After subtracting
the same background the result, writing $w=l-1/2$, is
$$
 T_*=(4w^2+2wL+7L^2/16)/2+
       (2l^2+2lL+7L^2/16)d(v^3)+2l^2d(v^3 h).
$$

**Counting and cancellation.** Define
$$
 H_c=T_6-2T_2+T_0,\qquad V_c=T_7-2T_3+T_1 .
$$
For the constant-in-third-incidence part there are $n_f-2$
choices. The difference between neighboring and disjoint ends
after restoring the subtracted background is exactly
$$
 T_1-T_0+u/2=(K_0^2-1/4)u+K_0 e .
$$
For example when the end cut is $x_1=H(z)$ the middle ratio is
$zv^2$. Use $H(zv^2)(x_1+K_0)=x_1 K_0+1/4$ before averaging
and subtracting the disjoint value. This cancels the entire
extensive term in (4).

The two linear incidences have $11+11$ choices at neighboring
ends and $12+12$ at disjoint ends. The joint incidence gives
$H_c J^2$ up to a scalar, corrected at neighboring ends.
There are two other faces through their shared link, and only
for perpendicular ends two further faces, one at each endpoint
of the link. Indeed the latter must contain one edge from each
end face meeting there. The opposite parallel edges cannot
both lie on a third square. The count is unchanged at $N=6$.
Thus replace $H_c$ by $T_*-2T_3+T_1$ on the two same-link
paths and by $V_c$ on the two corner paths.

## 5. The full coefficient and the varying eigenline

Collecting terms yields
$$
 b=B_2^{\rm faces}+22(T_3-T_1)-24(T_2-T_0)
       +2(T_*-2T_3+T_1-H_c)-(D_0^2-1/4)u-D_0e-24ue .
$$
Use the cube clocks from Section 3 of the odd pencil,
$$
 P_o=\frac{(1+v)^4(1+8v+v^2)}{(1-v^2)^3},\qquad
 P_a=\frac{1+8v+26v^2+36v^3+26v^4+8v^5+v^6}{(1-v^2)^3},
$$
$$
 P=P_a+32(V_c-H_c),\qquad m=16(H_c-ue).
$$
The factor 16 converting our repeated terms to units of $\beta$
is $256/16$. With an angle-independent scalar $g$,
$$
 \log G=gI+\alpha J+\beta(16bJ+P_o O+P J_\perp+mJ^2)+E_6 .      \tag{5}
$$
In particular the **full** coefficient of $J$ called $b$ in the
fixed-coupling audit is $\alpha+16\beta b$ in this note.

Let $d_i=1-X_i$, $c_i=\sqrt{d_i}$, $D_c=\mathrm{diag}(d_i)$,
$T=\sum d_i$ and $N_c=cc^t-2D_c$. With half-face phase offsets
the matrices are
$$
 J=4((T-1)I+N_c),\quad O=4D_c-2I,\quad J_\perp=4(N_c+D_c).
$$
The two Fourier factors $N^{-3/2}$ cancel the translation count.
Period shifts conjugate all matrices by the same signs and
shortest lift ties are averaged in the continuation only.

Near zero let $r$ be the simple upper root of $N_c$. The identity
$r^2(T+r)=4d_1d_2d_3$ gives $r=1$, $r_Y=r_Z=-1/3$ and
$r_{YZ}=4/27$ at zero. For example the mixed equation is
$9r_{YZ}+12/9+4/3=4$. The upper eigenvalue of $J$ is
$\mu=4(T-1+r)$. Thus
$$
 \mu=12,\qquad \mu_Y=\mu_Z=-16/3,\qquad
 \mu_{YZ}=p,\qquad (\mu^2)_{YZ}=24p+2(16/3)^2=120p .
$$
For the term linear in $\beta$ take the expectation on the
upper eigenline of $N_c$ at **each** momentum. Its normalized
squared coordinates $w_i$ are proportional to $d_i/(r+2d_i)^2$.
At zero the unnormalized logarithmic $Z$ derivatives are
$2/9+\mathbf1_{i=3}/3$. This gives $(w_2)_Z=(w_3)_Y=-1/27$.
Consequently $(\sum w_i d_i)_{YZ}=2/27$.
The mixed derivatives of the expectations of $O,J_\perp$
are $p/2,3p/2$ respectively. Freezing the eigenline would
lose both weight derivatives.

The capital-variable mixed derivative of the selected log at
zero divided by $\alpha+\beta$ gives $R_*$. The angle derivatives
supply a factor $1/4$ in the energy formula. It follows that
$$
 F(t)=16b+P_o/2+3P/2+120m-1,\qquad
 R_*-p=\frac{\eta}{1+\eta}\{p F(t)+\epsilon\}.                  \tag{6}
$$
The minus one comes from the exact denominator. It is present
even if every higher Wilson term is dropped.

## 6. Sign and remainder

Use $0<j\le v<1/9$, $A_2\ge t^2/600$ as in the odd pencil,
and $0<h<1$ from $I_2-I_4=6I_3/t$.
Here is a reproducible rational interval certificate. Divide
$[0,1/9]$ into 64 equal intervals for $v$ and $[0,1]$ into
eight for $\rho=j/v$. In each box use $j=v\rho$,
$j^4/v^2=v^2\rho^4$, $h\in[0,1]$ without subdivision. Compute
the centered formulas of Sections 2 to 5 with rational endpoints,
four-product multiplication and reciprocal of strictly positive
intervals. The public program `checks/first_shift.py` gives
$$
 0.98<F<6,\quad |16b|<0.44,\quad |m|<0.01,\quad
 1\le P_o<3.01,\quad |P|<2.7 .
$$
In particular, no Bessel samples or fitted constants enter the
sign check. At the algebraic endpoint $v=0$ the formula gives
$F=1$, with no assertion of a physical rate there.

For the analytic error, write $Q=(16bJ+P_oO+P J_\perp+mJ^2)/4$.
After removing $gI+4\alpha(T-1)I$ and dividing by $4\alpha$ the
matrix is $N_c+\eta Q+E_6/(4\alpha)$. Work on the closed
polydisc $|X_i|\le1/128$. Rationalizing each square root gives
$|c_i-1|\le(1/128)/(1+\sqrt{127/128})$. Thus $N_c$ differs by
less than $0.03$ in operator norm from the all-ones matrix minus
$2I$. Absolute row and column sums give norms at most $13,3,9$
for $J,O,J_\perp$ respectively, hence $\|Q\|<11$.
For complex $|z|\le1/64$ the continuation $N_c+zQ$ stays
within $0.34$ of the central matrix. The scalar Schur contraction
of the fixed-coupling audit, Section 3, gives a holomorphic root
within $0.34$ of one, Lipschitz with constant $1.5$ in matrix
norm even for nonsymmetric perturbations in this ball. Cauchy
in $z$ bounds its tail after the linear term by $2\cdot64^2\eta^2$
since $\eta\le2.35\cdot10^{-20}$.

The inherited absolute row bound at degree $n\ge6$ is
$0.9(18000s)^n$, with frequency at most $3n/2$ per coordinate
after shortest lifting. Each base $\sqrt{1-X_i}\pm i\sqrt{X_i}$
has modulus below $1.1$ and the odd powers cancel by reflection.
Put $\sigma=(2^{62}s)^2$ and
$$
 q=18000\cdot1.1^9\,2^{-62}<10^{-13},\qquad
 C_0=\frac{0.9\cdot64\cdot18000^6\,1.1^{54}}{2^{124}(1-q)}
 <1.59\cdot10^{-8}.
$$
Since $s^6/(4\alpha)=64s^2\eta$, we have
$\|E_6/(4\alpha)\|\le3 C_0\eta\sigma$ in operator norm. The
factor three allows conversion from entry bounds. This stays
in the same ball. The bounds pass to the limiting symbol by
the local convergence used in the fixed-coupling audit.
Mixed Cauchy differentiation costs $128^2$ and restoring the
scale in (6) costs $4/\eta$. Therefore
$$
 |\epsilon|\le18\cdot128^2 C_0\sigma+
                 8\cdot128^2\cdot64^2\eta
 <0.005\sigma+540000000\eta .
$$
This proves (2). For fixed $t$, both $\sigma$ and $\eta$ are
$O_t(s^2)$ and $p/256=1/432$, proving (1).

## 7. Evidence boundary

The rational checks include the common-link Haar moments,
centered versus raw formulas, incidence counts, enclosures and
error budget. The Lean statements in `PlaquetteFirstShift.lean`
cover scalar identities and the last sign transfer. The graph,
cut enumeration, analytic estimates and physical identification
remain mathematical arguments. Independent recomputation of the
same-link contractions and the coefficient of $J$ from a different
pencil would test the new input. This fixed-spacing result gives
no TECT microscopic derivation, continuum limit or continuum
Yang-Mills mass gap.
