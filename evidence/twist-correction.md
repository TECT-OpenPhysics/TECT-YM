# A correction to the projected trace argument

**What changed in September.** An earlier inference treated a difference
of logarithms of twisted traces as a difference of logarithms of sector
weights. Projection takes place before the logarithm. This changes which
small quantity needs to be estimated.

## Four traces

Use a fixed finite spatial Wilson graph, a positive temporal coefficient,
the site average $P$, the closed center flip $S$ and a positive trace-class
transfer $K$ commuting with both. For $m\ge1$ write

$$
T=\operatorname{Tr}(PK^m),\quad U=\operatorname{Tr}(PSK^m),\qquad
Z_e=(T+U)/2,\quad Z_o=(T-U)/2.
$$

For the [Wilson kernel](../notes/wilson-sewing.md), the twisted closing
integral is positive because the kernel is strictly positive, including
after gauge averaging. Injectivity at positive temporal coupling and the
nonzero odd winding give $Z_o>0$. Thus $0<U<T$. With
$F=\log(T/U)$ the exact ratio is

$$
q=\frac{Z_o}{Z_e}=\frac{T-U}{T+U}=\tanh(F/2).
$$

If $\log T=L_0+L_1$ and $\log U=L_0-L_1$, the common factor $e^{L_0}$
does cancel. The two residual factors are $\cosh L_1$ and $\sinh L_1$.

## A test that detects the wrong normalization

Compare two laws with $(T_0,U_0)=(5,3)$ and $(T_1,U_1)=(3,1)$.
The sector ratios are $1/4$ and $1/2$, so their quotient is $2$.
For $\delta=F_1-F_0$ the alternative expression $e^{-\delta}$
would give $5/9$. These are positive two-sector test data.
For example, take $P=I$, $S=\operatorname{diag}(1,-1)$ and $m=1$
with diagonal transfer entries $Z_e,Z_o$.

In general $d\log q/dF=1/\sinh F$ diverges as $F$ tends to zero.
Consequently an additive error bound on the twist logarithm can
give poor relative control of a small odd sector.

## What a long-time trace can recover

At fixed graph the $m$-th root of the trace of a nonzero positive
trace-class operator raised to the $m$-th power tends to its norm.
Indeed the trace is bounded below by the top eigenvalue to power $m$
and above by that eigenvalue to power $m-1$ times the one-step trace.
Applying this in each sector yields the odd-to-even top ratio.
The even top is the actual Perron eigenvalue. A bound uniform over a
family of graphs needs more than this pointwise limit.

[Research history](../HISTORY.md) · [Next topic](winding-bands.md)
