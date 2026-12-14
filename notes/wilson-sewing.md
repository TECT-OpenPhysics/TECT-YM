# Wilson time composition with the full path denominator

**Scope.** This note treats open time paths on a fixed spatial torus. The
coefficients can change at every step. We state the result for bounded
functions and use the norm of each function in its own path marginal.
The [variance audit](variance-audit.md) gives the analytic estimates,
including a second check on the numerical inequalities.

## 1. A physical step

Take four Euclidean dimensions and a periodic cubic spatial lattice of side
$N$ sites, $N\ge1$, with spacing $a=2^{-k}$, $k\ge0$. Use one positively
oriented edge per direction at every site, with inverse holonomy for the
reverse direction. Write $E$ for the edge set and $\mathcal P$ for the
elementary spatial plaquettes, one per site and unordered direction pair.
Keep these incidence conventions even for periods one and two.

A row $U$ consists of continuous dynamical $\mathrm{SU}(2)$ link variables
with product probability Haar measure. The physical Hilbert space is the
fixed subspace of $L^2$ for site gauge transformations
$U_{xy}\mapsto g_x U_{xy} g_y^{-1}$. Write $P$ for averaging over those
transformations. No gauge fixing, ghost fields or representation cutoff
are used. Let $S$ change the sign of all positive $x$ links starting at
$x=0$. It commutes with the gauge action and fixes each plaquette trace.
An odd function satisfies $F(SU)=-F(U)$. In particular, take the winding

$$
W(U)=\tfrac12\operatorname{Re}\operatorname{Tr}
\left(\prod_{x=0}^{N-1} U_{(x,0,0),x}\right).
$$

Put $r(g)=\operatorname{Re}\operatorname{Tr}(g)/2$,
$V(U)=\sum_{p\in\mathcal P}r(U_p)$ and
$z(t)=\int \exp(t r(g))\,dg$. The symmetric Wilson layer on the physical
space uses the restriction of the following integral operator.

$$
\begin{aligned}
A_t(U',U)&=z(t)^{-|E|}\prod_{e\in E}\exp(t\,r(U'_e U_e^{-1})),\\
M_s(U)&=\exp(sV(U)/2),\qquad K_{s,t}=M_s A_t M_s,\\
T_{s,t}&=\exp(-s|\mathcal P|)\, z(t)^{|E|}K_{s,t},
\qquad L_{s,t}=K_{s,t}/\lambda_0(K_{s,t}).
\end{aligned}
$$

Here $M_s$ acts by multiplication. The scalar in $T$ comes from the
spatial potential $\sum_p(1-r(U_p))$ and the chosen temporal normalization.
It cancels from $T/\lambda_0(T)$. A further constant per layer cancels
from the path ratio as well. Each layer commutes with $P$ and $S$. Its
kernel is continuous and strictly positive on a compact space. The
tensor-power expansion of $\exp(t r)$ has nonnegative character
coefficients for $t\ge0$, so the operator is positive semidefinite.
The top eigenvector is simple and can be chosen strictly positive by
positivity improvement. Uniqueness makes this vector physical and even.

Time composition integrates a single shared configuration at each
intermediate row. Inserting $P$ there acts as identity on the physical
space. A map sending one positive unit top vector to a different one
would change this rule. Holding the spatial graph fixed throughout the
path is essential.

## 2. Statement

At each step, and independently for each endpoint vector, choose a
parameter pair from the union of the two closed rectangles

$$
\mathcal K=[0,0.289]\times[0,1.3],\qquad
\mathcal G=[0,0.7]\times[0,0.4].
$$

The coordinate order is spatial $s$, temporal $t$. Let $\ell,d$ be the
two positive unit top vectors and let $Y=L_{n-1}\cdots L_0$. Write
$Z=\langle d,Y\ell\rangle$. Normalize the product of the two endpoint
densities and the $n$ kernels against product Haar by this same $Z$.
Denote its row marginals by $\pi_i$. For bounded physical odd $F,G$,

$$
\left|\frac{\langle dG,Y(\ell F)\rangle}{Z}\right|
\le r_{*}^n \|F\|_{L^2(\pi_0)}\|G\|_{L^2(\pi_n)}. \tag{A}
$$

The inner product conjugates the final insertion. Simultaneous sheet
flip gives zero means. The estimate therefore bounds a connected
correlation. The uniform factor can be taken as

$$
r_{*}=\max\left\{\frac{1560}{\sqrt{2433601}},
\tanh(1.3\cdot 3240004^2)\right\}<1.
$$

Keep the second term symbolic. Floating-point evaluation can round it
to one. The estimate gives a very weak rate and provides no numerical
mass prediction. For $W$, the [open-time sign argument](variance-audit.md#endpoint-lower-norm-by-an-open-time-cut)
also gives $1/2\le c_i=\|W\|_{L^2(\pi_i)}\le1$.

## 3. Why the denominator matters

At fixed couplings with matching endpoints, $Z=1$. For varying
couplings even strictly positive steps can give exponentially small $Z$.

Fix $N=3$, a common $0<t\le1.3$ and distinct $s_B,s_H$ in $(0,0.289]$.
Call the normalized operators $B,H$. For a positive scalar $b$,

$$
H=bJBJ,\qquad J(U)=\exp((s_H-s_B)V(U)/2).
$$

Varying one link at the identity shows that $J$ is nonconstant. If $h$
were a common positive top vector, then $J(x)B(Jh)(x)/h(x)$ would be
constant. The second factor is an average of $J$ against an everywhere
positive probability kernel. At a maximizer of $J$ this expression
strictly exceeds $(\max J)(\min J)$, while at a minimizer it is strictly
smaller. Thus the two top lines differ.

Compactness and positive semidefiniteness now give $\|BH\|<1$. A norm-one
maximizer would have to be on the top line of $H$ and its image on the
top line of $B$. Take $Y=(BH)^m B$ and both endpoints equal to $h_B$.
Then $0<Z\le\|BH\|^m$. Meanwhile $\langle h_B W,Y(h_B W)\rangle>0$
for every finite $m$. The word is a palindrome with a positive injective
middle factor. Every irreducible of $\mathrm{SU}(2)$ occurs in a tensor
power of the fundamental, so positive $t$ gives injective convolution.
The spatial multipliers are invertible. This proves the strict inequality
and rules out a path-independent upper bound on $1/Z$ even in the
presence of a nonzero winding signal.

## 4. Proof in path marginals

Start the forward message at $u_0=\ell$ and the backward message at
$v_n=d$. Set $u_{i+1}=L_i u_i$ and $v_i=L_i v_{i+1}$. Then

$$
d\pi_i=Z^{-1}u_i v_i\,dU,\qquad
B_i g=\frac{L_i(v_{i+1}g)}{v_i}.
$$

The two-row joint density shows that $B_i$ is conditional expectation of
the next row given the present one. It preserves parity and physical
functions. Internal messages cancel on composition, giving exactly the
ratio in (A).

The [variance audit](variance-audit.md) proves the one-step bound between
these actual marginal spaces. Its main steps are to extend the endpoints
with open Wilson layers, freeze the exterior of the sheet, integrate one
color of the resulting spin system, and control the conditional variance.
Oddness cancels conditional means even at fixed exterior. Multiplication of
the one-step bounds and Cauchy-Schwarz give (A). At $n=0$ the bound is
Cauchy-Schwarz alone. At $t_i=0$ the odd correlation vanishes.

For the forward adjoints in units $\|\cdot\|_{L^2(\pi_i)}/c_i$, the
local bound is $r_{*} c_i/c_{i+1}$. The endpoint ratio telescopes to at
most two. In particular, with $R_n$ denoting the ratio in (A),

$$
|R_n(W,W)|/c_n^2\le 2r_{*}^n.
$$

This calculation leaves no extra multiplicative error per step. If
$\tau=\sum_i a_i$ with $0<a_i\le a_{\max}$, then
$r_{*}^n\le\exp(-\mu\tau)$ with $\mu=-\log(r_{*})/a_{\max}$. For a fixed
dyadic spacing one may use $a_i=a$ throughout. A growing step count
alone need not give large physical time.

## 5. Limits of the argument

The constants hold uniformly over the stated finite graphs and spacings.
The argument supplies no law joining different graphs in a single
physical time path. A time reversal reverses the order of the coefficients,
and a varying path need not have time reflection symmetry. An even
observable can keep a nonzero conditional mean after the exterior is
fixed. The [roadmap](../ROADMAP.md) records the resulting open questions.
