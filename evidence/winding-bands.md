# Cycle overlap and motion within a winding band

The October and November calculations studied a periodic cubic spatial
row of the four-dimensional Euclidean $\mathrm{SU}(2)$ Wilson model.
They retain the continuous link space. This selection gives the exact
cycle overlap identity and the algebra behind a time-dependent coefficient.
It specifies the spectral and geometric inputs required for the latter.

## October — a cycle selector

Decompose physical odd functions by their parities under individual link
center flips. At a site the gauge transformation by the center forces
the odd incident edges to have even degree. Each such edge set $\ell$
therefore decomposes into cycles. Odd intersection with the chosen
sheet guarantees at least one simple odd cycle. Let $C(\ell)$ be the set
of all simple odd cycles contained in $\ell$ and put

$$
c_\gamma(\ell)=\frac{\mathbf 1_{\gamma\in C(\ell)}}{\sqrt{|C(\ell)|}}.
$$

Write $\Pi_\ell$ for the block projection and let $L_\gamma$ act by
$c_\gamma(\ell)$ on the whole block. Then $\sum_\gamma L_\gamma^2=I$.
For any bounded operator $T$ on this sector,

$$
\Pi_{\ell'}\left(\sum_\gamma L_\gamma T L_\gamma\right)\Pi_\ell
=\frac{|C(\ell')\cap C(\ell)|}{\sqrt{|C(\ell')||C(\ell)|}}\,
\Pi_{\ell'} T\Pi_\ell.
$$

The scalar is the inner product $\alpha$ of two unit selector vectors.
Multiplication by a plaquette half trace $r_p$ toggles the boundary
parity, giving $\ell'=\ell\mathbin{\triangle}\partial p$. For a vector $f$
in block $\ell$, summing the squared commutator norms therefore gives
$2(1-\alpha)\|r_p f\|^2$. The formula retains the full operator within
each block.

## November — why an expansion can grow with time

For $N\ge9$ and positive temporal coupling, consider the free band of
straight windings, indexed by the transverse $N\times N$ torus. The
leakage projection selects cochains containing at least three edge-disjoint
odd cycles, allowing shared vertices. In a translation-invariant isolated
band let $A$ be the transverse nearest-neighbor adjacency and $\tau$
the normalized band trace. Let $D$ be the seed weight, $E$ the logarithm
of band propagation with its scalar part removed, and $R$ the compressed
leakage projection. These operators commute because the transverse
translation representation has multiplicity one in momentum space.

The following computation is **conditional** on analytic expansions at
fixed $N$ and fixed temporal coupling. It isolates a consequence of the
leading hopping and leakage matrices. Their full Wilson derivation and
the estimates outside the band are outside this selection.

$$
\begin{aligned}
D(0)&=I,\\
E(s)&=h s^N A+O(s^{N+1}),\\
R(s)&=s^{2N}B+O(s^{2N+1}),\quad
B=dI+c^2(A^2-4I),\quad h,c>0.
\end{aligned}
$$

For the band leakage ratio

$$
p_m(s)=\frac{\tau(D(s)\exp(2mE(s))R(s))}
             {\tau(D(s)\exp(2mE(s)))},
$$

the quadratic term in $m$ at degree $4N$ must use two leading factors
of $E$ and the leading factor of $R$. Seed corrections would increase
the degree. Since $\tau(A)=0$, expansion of the denominator gives

$$
2m^2h^2\left(\tau(A^2B)-\tau(A^2)\tau(B)\right).
$$

Short walks do not wrap. There are four returning two-step walks
and 36 returning four-step walks, consisting of 12 along one axis
and 24 using both axes. Hence $\tau(A^2)=4$ and $\tau(A^4)=36$.
The scalar $d$ cancels, leaving $40m^2 h^2 c^2$.
The coefficient grows with $m$ even though leakage at fixed real
coupling is bounded by one. Keeping the exact band powers avoids a
uniform-in-time Taylor estimate that would discard this motion.

[Research history](../HISTORY.md) · [Next topic](kelvin-and-refinement.md)
