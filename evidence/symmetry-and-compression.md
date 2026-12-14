# Invariant observables and compressed transfers

The early work on auxiliary fields raised two separate questions. Which
observables survive a symmetry average? Which operator estimates survive a
change of sector? The following finite statements give sufficient conditions.

## Orbit averaging and information loss

Let a finite group act by permutations on a finite set. Give the set a
strictly positive probability $p$ and write
$\widehat p(x)=|G|^{-1}\sum_g p(g^{-1}x)$. Changing variables in each
summand shows that $\widehat p$ is invariant, has total mass one and
preserves the expectation of every invariant observable.

For a strictly positive invariant probability $q$, use relative entropy
$D(p\|q)=\sum_x p(x)\log(p(x)/q(x))$. Splitting the logarithm gives

$$
D(p\|q)=D(p\|\widehat p)+D(\widehat p\|q).
$$

Indeed $\log(\widehat p/q)$ is invariant, so its expectation under $p$
equals its expectation under $\widehat p$. This identifies the minimizer
over invariant probabilities and the precise cost of averaging. The
calculation says nothing about noninvariant marks, which can change
even when all invariant expectations agree.

## A conditional contraction estimate

On a common Hilbert space let $Q$ be an orthogonal projection and let
$K=(1-\epsilon)K_0+\epsilon J$, where $0\le\epsilon\le1$.
Assume $\|QK_0Q\|\le\rho$ and $\|QJQ\|\le\eta$. Then

$$
\|QKQ\|\le (1-\epsilon)\rho+\epsilon\eta.
$$

This follows by compressing the identity and applying the triangle
inequality. If $\rho\le1$, $\eta\le\eta_0<1$ and
$\epsilon\ge\epsilon_0>0$, a common factor is
$1-\epsilon_0(1-\eta_0)<1$. The lower bound on the mixing weight matters.
Take $K_0=I$ and $QJQ=0$ with $Q$ nonzero. Sending $\epsilon$ to zero
then makes the compressed norm tend to one.

## How a boundary enters

For steps acting between specified spaces suppose the norm bound in
boundary units is $r_i(c_i/c_{i+1})(1+e_i)$, with positive $c_i$ and
$e_i\ge0$. If $r_i\le r<1$, $c_0/c_n\le B$ and
$\sum_i e_i\le A$, submultiplicativity gives a bound $B e^A r^n$.
The endpoint factors telescope and $1+e_i\le e^{e_i}$.
Uniform estimates for each individual boundary ratio alone can still
accumulate an exponential loss.

These are conditional operator implications. A physical application
has to supply the spaces, norm bounds and actual normalization.
The [Wilson path argument](../notes/wilson-sewing.md) supplies those
data in the stated odd sector by using its two marginal messages.

[Research history](../HISTORY.md) · [Next topic](twist-correction.md)
