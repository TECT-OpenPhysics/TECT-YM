# Fixed backgrounds, heat kernels and a failed representation

**Question.** Can one pass from a positive shifted-square precision to a
positive mixture of heat operators for the same covariant Laplacian?
This was the first test of the proposed bridge. Three different
positivity statements occur even on a finite lattice.

## The site operator

Start with a periodic Euclidean four-dimensional lattice. The initial
example used two sites per direction and spacing $a=1/2$. Give each
positive link a fixed adjoint transport $R_\mu(x)\in SO(3)$ from its
far endpoint to its near endpoint. Use the counting inner product times
$a^4$ on sites and on oriented edges. Set

$$
(D_A f)_\mu(x)=a^{-1}(R_\mu(x) f(x+\hat\mu)-f(x)),
\qquad \Delta_A=D_A^*D_A.
$$

Under a change of orthonormal gauge frames at the sites, a covariant
difference transforms at its near endpoint. The two Laplacians are
therefore orthogonally conjugate. The identity
$\langle f,\Delta_A f\rangle=\|D_A f\|^2$ proves nonnegativity.
For $M,Y>0$ and $c\ge0$ the precision
$M I+Y(\Delta_A-cI)^2$ is bounded below by $M I$.

## The obstruction

Consider the scalar function $f(\lambda)=1/(M+Y(\lambda-c)^2)$ on
the entire nonnegative axis. A positive mixture of
$\exp(-t\lambda)$ is decreasing in the weak sense and convex, since
each integrand has both properties. If $c>0$,

$$
f'(0)=\frac{2Yc}{(M+Yc^2)^2}>0.
$$

If $c=0$, then $f''(0)=-2Y/M^2<0$. Either case contradicts a necessary
condition. This rules out a representation on the full axis for the same
generator. Interpolation on a particular finite set of eigenvalues is a
separate question.

## A replacement with a positive heat integral

For $\mu^2>0$ the spectral theorem gives the different covariance

$$
C_A=(\Delta_A+\mu^2 I)^{-1}
=\int_0^\infty e^{-\mu^2 t}e^{-t\Delta_A}\,dt.
$$

This replacement preserves gauge covariance. To see a bound uniform
in the background, write $\Delta_A=(2dI-\mathcal A_A)/a^2$ with
$d=4$ and transported nearest-neighbor adjacency $\mathcal A_A$.
In the exponential series of $\mathcal A_A$, each path contributes
an orthogonal product. Taking the block norm term by term bounds the
heat kernel by the scalar random-walk kernel on the same periodic graph.
The scalar kernel has row and column sums one. Integration gives

$$
\sup_x\sum_y\|C_A(x,y)\|_{\rm op}\le\mu^{-2},
\qquad \sup_y\sum_x\|C_A(x,y)\|_{\rm op}\le\mu^{-2}.
$$

## A narrow reflection test

Take the trivial background, two periodic time slices of spacing $a_t$
and spatial side two. Reflect time by $t\mapsto1-t$ and test real
linear fields supported at time one. For a spatial mode of eigenvalue
$\lambda$, put $b=\lambda+\mu^2>0$. The two time modes have resolvent
eigenvalues $1/b$ and $1/(b+4/a_t^2)$. The cross-slice matrix entry is

$$
\tfrac12\big(b^{-1}-(b+4/a_t^2)^{-1}\big)>0.
$$

Summing over modes gives the claimed linear reflection form. General
backgrounds and an interacting observable algebra require further work.

## What changes for one-forms

Choose an anchor for each cell. In the incidence formula for
$d_A^{(p)}$, transport each face value along a prescribed path to the
cell anchor before summing with incidence signs. With positive cell
weights, the one-form operator is

$$
\Delta_{1,A}=d_A^{(0)}d_A^{(0)*}+d_A^{(1)*}d_A^{(1)}.
$$

Its quadratic form is a sum of squared norms. The two terms transform
by the same change of frame at each edge anchor. This argument needs no
identity $d_A^{(1)}d_A^{(0)}=0$ in a curved background. Integrating over
dynamical connections, defining a physical sector and taking a continuum
limit all require additional arguments.

[Research history](../HISTORY.md) · [Next topic](blocking-and-decay.md)
