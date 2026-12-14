# Coarse variables and decay under a heavy-field hypothesis

These estimates concern prescribed orthogonal transports on finite
periodic Euclidean lattices. They separate preservation of the field
norm from preservation of the action.

## Covariant blocking

Partition a four-dimensional fine lattice into disjoint blocks
$2X+\{0,1\}^4$. Use counting inner products. Let $T_{X,r}$ transport a
field value from $2X+r$ to $2X$ along a fixed coordinate path. Define

$$
(P_A f)(X)=\frac14\sum_{r\in\{0,1\}^4} T_{X,r} f(2X+r).
$$

The adjoint places $T_{X,r}^*v(X)/4$ at $2X+r$. Each of the sixteen
terms of $P_A P_A^*$ contributes $I/16$. Disjoint blocks give zero
off-diagonal terms. Thus $P_A P_A^*=I$. Interior gauge matrices
cancel in each ordered path, so the coarse variable transforms at
the anchor. The exact covariance of blocked centered fields is
$P_A C_A P_A^*$. Identifying this expression with a particular
nearest-neighbor resolvent at spacing $2a$ would require an additional
closure argument.

## A direct estimate for the shifted square

There is a second way to estimate the original covariance under an
extra hypothesis. In $d_s$ lattice directions write $S_U$ for the
sum of forward and backward transported shifts. Each shift is unitary.
Put $B_U=Y(\Delta_U-cI)^2$ with $Y>0$, $c\ge0$. Define

$$
\kappa_1(a)=Y\left(|2d_s a^{-2}-c|+2d_s a^{-2}\right)^2,
\qquad \theta=\kappa_1(a)/M,\quad M>0.
$$

The row sum of block norms is submultiplicative. Since
$\Delta_U-cI=(2d_s a^{-2}-c)I-a^{-2}S_U$, this gives
$\|B_U\|_{\rm row}\le\kappa_1(a)$. Each factor moves at most two
nearest-neighbor steps. If $\theta<1$, expand
$(M I+B_U)^{-1}=M^{-1}\sum_{j\ge0}(-B_U/M)^j$.
At graph distance $D$, the first possible term has
$j=\lceil D/2\rceil$. Consequently

$$
\|(M I+B_U)^{-1}(x,y)\|_{\rm op}
\le\frac{\theta^{\lceil D/2\rceil}}{M(1-\theta)}.
$$

The bound holds uniformly in the chosen background and volume under the
displayed condition. At fixed $M,Y,c$ the majorant grows as the spacing
decreases. The estimate alone gives no uniform continuum regime. The
alternating expansion is compatible with the [heat-mixture obstruction](heat-and-reflection.md).

## A local obstacle to global convexity

On a single $\mathrm{SU}(2)$ plaquette restrict the Wilson potential to a
unit-speed group geodesic with angle $\alpha$. It becomes
$\beta(1-\cos\alpha)$, with second derivative $\beta\cos\alpha$.
For positive $\beta$ it has negative curvature near the antipode.
A small-field convexity argument must therefore control its complement
before it can be used on all group configurations.

[Research history](../HISTORY.md) · [Next topic](symmetry-and-compression.md)
