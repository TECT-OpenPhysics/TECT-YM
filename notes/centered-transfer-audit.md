# A direct audit of the centered Wilson transfer

## Result and limits

For continuous SU(2) take a periodic spatial cube of integer period
$N\ge2$, in four Euclidean dimensions with open time. Each path uses one
graph throughout. Use normalized product Haar on all positive row links,
$r(q)=\mathrm{Re\,Tr}(q)/2$ and $V$ the sum of $r$ on all elementary
spatial faces, once per base point and unordered plane. The layer is

$$
K_i(y,x)=\exp[s_i(V(y)+V(x))/2]
 \prod_e \frac{\exp(t_i y_e\cdot x_e)}{z(t_i)},\qquad
L_i=K_i/\lambda_0(K_i),
$$

where the dot product is the real quaternion inner product and $z$
is the one-link Haar integral of the temporal exponential. Every layer
and the kernels defining the two unit positive Perron endpoints $l,d$
satisfy

$$
0\le s_i\le 7/10,\quad 0\le t_i\le T=13/10,\quad
6s_i+t_i\le H=1729/1000.
$$

Use $l(U_0)d(U_n)\prod_i L_i(U_{i+1},U_i)$ divided by
$\langle d,L_{n-1}\cdots L_0 l\rangle$. The conclusions below apply
also after fixing the history outside the x links based at $x=0$
on rows $0,\ldots,n$ in this representative. Use each law's own
marginals and centering. Let $\rho_n$ be the supremum of the absolute
correlation coefficient of two square-integrable endpoint functions,
with value zero if one endpoint is deterministic. Put $r_*=15/16$.

1. For constant layers and their own Perron endpoints, the full
   normalized transfer on the orthogonal complement of the Perron
   function has norm at most $r_*$. This is a direct one-step proof.
2. For changing layers, even with different allowed boundary kernels,

$$
\boxed{\rho_n\le \frac{(1+r_*)r_*^n}{1+r_*^{2n+1}}
\le\min\{(240/241)^n,\ (31/16)(15/16)^n\}.}
$$

The first bound also holds for each fixed exterior. The corresponding
exterior covariance bound is $2b/(1+b)$ times the unconditioned
standard deviations, with $b$ the boxed fraction. These estimates
strengthen the earlier short and long path bounds on the same region.
The stationary conclusion concerns the unpinned operator. We do not
infer a one-step $15/16$ contraction for every changing path.

The proof uses the two local sphere inequalities from the earlier
argument, checked again below. It replaces the conjugated covariance
inverse, two endpoint smoothings and large-power extraction by
derivatives of a conditional mean, a scalar recurrence, and the two
singular functions of the normalized endpoint law. This is a second
internal derivation. No external review or continuum statement is implied.

## 1. Local inputs under attack

A link on the cubic torus occurs four times, once on each side in
each of two planes. The four links of an individual face are distinct
even at period two. Two different faces can still use the same pair.
The row potential has weight $(s_-+s_+)/2$. Thus the sum of absolute
mixed derivative bounds within a row is at most $6(s_-+s_+)$ per link.
Each incident temporal edge contributes $t_\pm$ on a matching link.
Fixing links deletes response variables while preserving their fields.
Left and right quaternion multiplication by units and conjugation are
orthogonal. A tangent derivative of a term at a different link has
linear coefficient at the averaged link bounded by the term's weight.

For one free link write $\nu_h\propto e^{h\cdot q}d q$ on the unit
round three-sphere. We need two distinct inequalities

$$
\mathrm{Var}_{\nu_h}(f)\le \frac13\int|\nabla f|^2\,d\nu_h,\qquad
\mathrm{Var}_{\nu_h}(u\cdot q)\le |u|^2/4.
$$

For the second, set $x=|h|^2$ and expand the partition function $Z$
in $x$. Integrating even powers against the first coordinate density
proportional to $\sqrt{1-v^2}$ gives
$c_j=1/(4^j j!(j+1)!)$. Use $d_j=(j+1)c_{j+1}/c_j=1/(4(j+2))$.
The numerator $Z''Z-(Z')^2$ of log curvature equals

$$
\tfrac12\sum_{i+j>0} (i-j)(d_i-d_j)c_i c_j x^{i+j-1}\le0.
$$

Indeed $Z'=\sum d_i c_i x^i$ and differentiating this representation
and multiplying out gives the formula. The Hessian of $\log Z$ in
$h$ is therefore bounded by $2d_0 I=I/4$, with equality at zero.

For the first, write $x=\cos\theta$ only in this paragraph, field
length $u$, and split off harmonics of degree $j$ on the transverse
two-sphere. The operator on the meridian is

$$
A_j=(1-x^2)\partial_{xx}+[u(1-x^2)-3x]\partial_x
 -j(j+1)/(1-x^2).
$$

For $j\ge1$, divide the test function by
$g=(1-x^2)^{j/2}e^{-\beta ux}$.
The potential in the resulting square completion is

$$
-A_jg/g=j(j+2)+[(j-(2j+3)\beta)]ux
             +\beta(1-\beta)u^2(1-x^2).
$$

Choose $\beta=j/(2j+3)$. For the radial sector differentiate the
eigenvalue equation **in x**. The equation for $f_x$ now has operator

$$
(1-x^2)\partial_{xx}+[u(1-x^2)-5x]\partial_x-3-2ux
$$

symmetric with density proportional to $(1-x^2)^{3/2}e^{ux}$.
Use $g=e^{-2ux/5}$, giving potential $3+6u^2(1-x^2)/25$.
For either operator $A$ the difference between its negative quadratic
form and the integrated potential times $|v|^2$ is the integral of
$(1-x^2)g^2|(v/g)'|^2$ against its symmetric density.
The angular density is $(1-x^2)^{1/2}e^{ux}$. Smooth eigenmodes have
the indicated power at the endpoints, and a smooth radial mode has
bounded x derivatives there. The boundary terms vanish. A nonconstant
radial eigenfunction has nonzero derivative. Compact elliptic spectral
decomposition therefore gives the claimed bound in every mode.

## 2. Move the boundary before averaging the interior

Initially use only a finite open strip with any fixed pins, and
a fixed row at time zero. Later we take free tails. For a row
function $f$ at time $n$ let $S f$ denote its conditional mean at zero.
Use the half strip to the right, retaining any layers beyond $n$.
Layers to the left cancel exactly at fixed row zero. The proof to
the left is identical with the order reversed.

Let $M$ be the number of free links in the half strip, $p=1/M$,
$P_i$ the conditional average over free link $i$ and $J=p\sum_i P_i$.
Cases with $M=0$ are trivial. Use the norm of the partial gradient in
the conditional $L^2$ law at fixed boundary, denoted $a_i(g)$. Define
$B_{ij}$ off diagonal as the sum of common term weights divided by
$\sqrt{12}$, with zero diagonal. Use the same convention for
$B_{0I}$ between free boundary coordinates and interior coordinates.
The boundary coordinates vary as parameters, never as update sites.

For any unit tangent at another variable, differentiating $P_i$ gives
the average of the derivative plus covariance with a linear score.
The two local inequalities bound this covariance by the mixed weight
times the square root of the conditional gradient second moment
divided by $\sqrt{12}$. Take the tangent supremum before the outer
norm. Jensen and the triangle inequality give the componentwise bounds

$$
a(Jg)\le D a(g),\quad D=(1-p)I+pB,\qquad
a_0(Jg)\le a_0(g)+pB_{0I}a(g).
$$

Here $a_0$ is the vector of boundary derivative norms under the same
interior law. Updating a link kills its own derivative. The sum bound
gives $\|B\|_2\le 2H/\sqrt{12}<1$ by symmetry, so $D^k\to0$.
For $g=J^k f$, the interior gradients vanish in the limit. A finite
Poincare constant at fixed strip and fixed boundary follows by bounded
density comparison with product Haar. Thus $g\to S f$ in conditional
$L^2$ because its mean is unchanged.

There is a potential error in simply differentiating this limit.
Instead differentiate $\mathbb E[g\mid U_0]=S f$ at each **finite**
$k$. The derivative is the averaged boundary derivative plus a
covariance with the boundary score. The latter tends to zero by
the conditional $L^2$ convergence and finite score variance at this
fixed system. Since $a_0(f)=0$, summing the derivative recursion gives

$$
 (|\nabla_{0,e} S f|)_e\ \le\
 B_{0I}(I-B)^{-1}a(f).
$$

The factor $1/\sqrt{12}$ on the boundary edge is essential. It comes
from updating an interior link against its local linear score, without
a whole-row Poincare bound. All estimates so far hold for smooth inputs.

## 3. A scalar comparison with a free final end

Put $\delta=\sqrt{12}-2H$. For a fixed nonnegative boundary vector
$w$, propagate it inward by
$y=(I-B)^{-1} B_{0I}^T w$, which is nonnegative by the Neumann series.
By symmetry this is the transpose of the map just obtained. Put
$x_i=\|y_i\|_2$ for its time blocks, $x_0=\|w\|_2$.
At the last time $m\ge n$ set $t_m=0$. A missing incident layer
has $s=t=0$. The spatial block norm is at most
$6(s_{i-1}+s_i)/\sqrt{12}$ by the same row count. Each off-row
block is a restricted matching with norm at most $t_i/\sqrt{12}$.
The triangle inequality now implies

$$
(\delta+t_{i-1}+t_i)x_i\le t_{i-1}x_{i-1}+t_i x_{i+1},
\qquad 1\le i\le m.
$$

In particular the cut retains $t_0$ in the diagonal, and the outgoing
flux at the far end is zero. If any intervening $t_i=0$, factorization
gives independence across it. Otherwise define
$I_i=t_{i-1}(x_{i-1}-x_i)$. Then
$I_i\ge I_{i+1}+\delta x_i$ with $I_{m+1}=0$. All fluxes are
nonnegative. This includes zero-weight edges beyond the observation.

Normalize backwards from $x_n>0$, with
$v_k=x_{n-k}/x_n$, $j_k=I_{n-k+1}/(T x_n)$ for $0\le k\le n$.
We have $v_0=1$, $j_0\ge0$. The case $x_n=0$ needs no estimate.
Because

$$
\delta/T>1/240=r_*+1/r_*-2,
$$

the backward recursions are bounded below by

$$
j_{k+1}\ge j_k+v_k/240,\qquad v_{k+1}\ge v_k+j_{k+1}.
$$

Decreasing $j_0$ to zero in the comparison is safe by positivity
(equivalently replace every $j_k$ by $j_k-j_0$).
Starting at $(1,0)$, equality gives

$$
G_k=\frac{r_*^{-k}+r_*^{k+1}}{1+r_*},\qquad
D_k=G_k-G_{k-1}\ (k\ge1),\quad D_0=0.
$$

Substitution gives $D_{k+1}=D_k+G_k/240$ and
$G_{k+1}=G_k+D_{k+1}$. Induction yields $x_n\le x_0/G_n$.
This avoids a false shortcut: a bare geometric decay ansatz need not
be a supersolution at a free final boundary or across a decreasing bond.

Dualizing against all nonnegative unit vectors $w$ and integrating
the pointwise estimate over the boundary gives

$$
\|\nabla S f\|_{L^2(\pi_0)}
\le G_n^{-1}\|\nabla f\|_{L^2(\pi_n)} .
$$

The $\pi_i$ are actual marginals. The squared conditional norms
integrate to the corresponding marginal squares. The proof contains
no sum over unboundedly many copies of a fixed derivative estimate.

## 4. Singular functions, Perron limits and the stationary check

On each finite strip the joint endpoint density divided by its two
marginal densities is smooth and bounded on the free endpoint variables.
On the centered spaces the conditional operator is compact, its adjoint
is the reverse conditional mean, and both smooth their inputs. If
the norm $z$ is positive, take normalized centered singular functions
$f,g$ satisfying $S f=z g$, $S^*g=z f$. Their gradient norms are
positive by connectedness and positivity of the densities. Applying
the last inequality in both directions and multiplying cancels those
norms. This gives $z\le1/G_n$. Real kernels give the same complex
operator norm. Also $G_{k+1}\ge(241/240)G_k$ since $D_k\ge0$.

To reach the actual law, add open tails consisting of powers of the
respective boundary kernels, keeping every auxiliary link free even
when the observed exterior is fixed. The positive continuous compact
symmetric kernels have simple strictly dominant Perron eigenvalues.
Indeed a maximizer in modulus can be replaced by its absolute value,
and strict positivity forces a constant sign for a real extremizer.
Two orthogonal top functions or an eigenvalue at the negative spectral
radius are thereby excluded. The Perron functions are smooth and
strictly positive by the eigenfunction equation. At each fixed finite
graph the normalized powers applied to one converge to a positive
multiple of the Perron function in $L^2$ and uniformly by one further
application. Consequently the observed densities divided by the true
normalizer converge uniformly for each fixed path and exterior.
Pass a covariance bound on smooth functions through this limit and
then use density. The constants were independent of the lengths of
both tails. There is no volume-uniform estimate of the bare denominator
in this argument. Simultaneous site transformations commute with each
kernel, so the Perron function is invariant. The invariant physical
restriction keeps the same matrix elements. One must not insert a
gauge projection into a law conditioned on a noninvariant exterior.

For the **one-step stationary audit** take all coefficients constant,
with the same Perron function $h$ at both ends. For $t>0$ retain the
full future length $m$ even when estimating just row 1. The scalar
system of Section 3 is dominated by the equality problem with
$\delta$ decreased to $t/240$ and the same boundary value $x_0$.
Its solution is

$$
u_i=x_0 G_{m-i}/G_m\quad(0\le i\le m).
$$

Indeed the recurrence holds at interior sites and
$G_1=(241/240)G_0$ gives the free terminal condition. At any strictly
positive maximum of $x_i-u_i$ the positive diagonal surplus would
contradict the subsolution inequality, including at the terminal
site. Hence $x_1\le x_0G_{m-1}/G_m$. Use the same comparison in
reverse with an equally long past. The one-step singular value bound
is $G_{m-1}/G_m$, tending to $r_*$ as $m\to\infty$. At $t=0$ the
kernel has rank one. No long-distance correlation estimate or
interchange of large graph and long path limits is needed.

The stationary marginal is $h^2 dU$. Its conditional mean on a row
is exactly $h^{-1} L(h f)$. Multiplication by $h$ is unitary from
this weighted space onto Haar space and sends the centered part onto
$h^\perp$. This proves the stated operator bound on the entire space
without a representation cutoff, diagonal approximation or omission
of within-band motion. In fact the temporal exponential is positive
semidefinite by its tensor-power series in $x\cdot y$ with nonnegative
coefficients. Products of these kernels and multiplication on both
sides by the same positive factor preserve that property. Thus a
nonzero excited eigenvalue has negative log ratio at least
$\log(16/15)$ in lattice steps. In physical units divide by the
original constant step duration. For variable durations bounded by
$a_{\max}$, retain $\tau=\sum_i a_i$ and use
$r_*^n\le\exp(-\log(16/15)\tau/a_{\max})$ with the prefactor above.
There is no construction of a limiting state or physical continuum
mass from this finite-regulator statement.

## 5. Checks on the earlier proof and a failed strengthening

The original covariance proof needs two extra estimates. Its cut
quadratic form bound follows by subtracting the diagonal row sums
of $\sqrt{12}(I-B)$, leaving a sum of nonnegative weighted difference
squares. Every free link adjacent to a fixed row loses the matching
neighbor but retains the temporal weight in the field. This gives
the first-row denominator $\delta+t$. The score at a fixed neighboring
row has coefficient norm at most $t$ in a unit tangent of the complete
row. Replacing that tangent by a separate unit vector at each edge
would invalidate uniformity. Conditional variance and total variance
give the short-step square bound with numerator $4T^2/3$ and denominator
$\delta(\delta+T)+4T^2/3$.

Exponential conjugation with increasing weights multiplies each
temporal edge in the symmetric part by $(r_*+1/r_*)/2$. The inverse
block in the later row and earlier column gains $r_*^d$ on undoing
the weights. The surplus remains $\delta-T/240$. Conditioning the two
end functions on the next inward rows preserves the covariance by
Markov separation even when those rows coincide. The old prefactor
is bounded by $(4T^2/3)/[(\delta-T/240)(\delta+T)]$. Both rational
comparisons survive, but are unnecessary for the direct proof.
For example, at $t_0=T$ the one-edge scalar equality with free end
has response $T/(T+\delta)>15/16$. This refutes the attempted
one-step comparison on a general free end. It is not a Wilson
counterexample. Also $r=14/15$ fails the same worst-case surplus
test. Neither observation determines the optimal physical constant.

At period one the distinct-link proof fails. The earlier separate
bound still follows since the matching exponent has range at most
$6t$ over at most three pairs. Two conditional rows have likelihood
ratio with maximum divided by minimum at most $e^{12t}$ after
cancelling common factors. For ratios in $[a,b]$ with mean one,
the chord bound on the positive part above one gives total variation
at most $(b-1)(1-a)/(b-a)$ for $a<b$. At fixed $b/a$ this is maximal
at $ab=1$, yielding $\tanh(3t)$. Applying the oscillation bound to
the forward and reverse kernels on a continuous centered eigenfunction
of their product gives the squared norm bound. The constant ratio
case is immediate. This argument supplies no period-one $15/16$ claim.

For any fixed exterior law with the same correlation bound $b$ as
the full law, split the two endpoint functions into conditional means
and residuals. In units of their full standard deviations let $p,q$
be the two mean norms after full centering. The exterior contribution
has absolute value at most $pq$ and, by subtraction and conditional
Cauchy-Schwarz, at most $b(1+\sqrt{1-p^2}\sqrt{1-q^2})\le b(2-pq)$.
Their minimum is bounded by $2b/(1+b)$. Zero variances are trivial.

## 6. The period-two counterexample checked by link chains

Take the period-two xy face, temporal layers $(0,t)$ with $t>0$,
and both boundary kernels $(\epsilon,0)$. At zero perturbation all
link chains are independent. Write $k=(z'(t)/z(t))^n$. The convolution
maps the first coordinate modes to that scalar times themselves over
the path by rotation symmetry. Write $a,b$ for the two y links of
the face and $a',b'$ for the other y links on its translate. Use
indices 0 and 1 for the two endpoints.

For each of the two independent chains of sheet links the paired
quaternion components have second moment $\delta_{ij}/4$ at the
same end and $k\delta_{ij}/4$ across ends. A single sheet occurrence
integrates to zero. Thus the perturbing face must use the same two
sheet links. There are just two such faces. Inverting the translated
loop puts its x links in the original order and inverts both y
factors. Contracting both sheet coordinates in the two real traces
gives a factor $1/4$ times the product of the two exterior dot
products, with an extra $k^2$ across ends. The check below contracts
the original ordered quaternion tensors directly.

Let $X=r(a_0a_1^{-1})r(b_0b_1^{-1})/4$ and
$Y_{ij}=r(a_i a'_j)r(b_i b'_j)/4$. The boundary derivative inserts
$V/2$ at each end by the rank-one Perron formula. At zero the
conditional mean of the observed trace vanishes identically.
The same-face same-end product $1/4$ disappears under full centering.
The centered derivative at end $i$ is consequently
$(Y_{ii}+k^2Y_{ij}+k^2(X-k^2/4))/2$ with $j=1-i$.
The X term is orthogonal to the Y terms by a primed chain sign flip.
There are two unprimed chains spanning the two observations.
The two primed chains span the ends only if their chosen indices
differ. Together with the sheet factors the four Y products have
powers $4,4,4,8$ and individual coefficient $1/256$ before the
two boundary halves.

We can evaluate the previously unevaluated variance as well.
Let $\eta=(4z''(t)/z(t)-1)/3$. For one step the conditional second
moment matrix given $x$ is $I/4+\eta(xx^T-I/4)$ by axial symmetry,
unit trace and its component along $x$. Iteration gives
$A=\mathbb E[r(a_0a_1^{-1})^2]=(1+3\eta^n)/4$.
Independence gives $\mathrm{Var}(X)=(A^2-k^4)/16$.
The exterior covariance therefore has expansion

$$
\epsilon^2\left[\frac{3k^4+k^8}{1024}
             +\frac{k^4(A^2-k^4)}{64}\right]+O(\epsilon^3).
$$

The bracket is positive by $k>0$ and $A\ge k^2$. Both centered
means vanish at zero, so the variation of the exterior distribution
does not enter this coefficient. Analytic dependence with a uniform
remainder over the exterior follows at fixed path by compactness and
positive normalizers. There is no claim of a common radius as $n$
increases.

## Verification scope

The companion exact Python checks use fresh calculations with no
earlier implementation as input. Finite tests challenge the analytic
reductions but do not prove statements about every graph. The six
Lean lemmas check the scalar margin, recurrence, induction, envelope,
growth and cancellation for singular functions. The local analytic
bounds, differentiation, graph comparison, Perron limit and Wilson
moment argument remain mathematical inputs to that formal layer.
The result supplies no microscopic TECT dynamics, changing-graph
evolution, weak-coupling limit or continuum Yang-Mills mass gap.
