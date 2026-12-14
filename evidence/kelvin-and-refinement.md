# Kelvin directions and compatible Haar projections

Two different pieces of geometry enter the December estimates. One
indexes which Wilson plaquettes share links. The other compares functions
on different spatial tori. Both keep the original cubic lattice.

The Kelvin and Weaire–Phelan analogies organize directions and
inequivalent local blocks. They supply no derivation of these structures
from microscopic TECT dynamics and no evidence that either geometry
emerges as a physical lattice.

## Local directions

At a vertex let $u,v$ be perpendicular signed coordinate directions.
There are six choices for $u$ and four for $v$. The points $2u+v$
form the vertices of a truncated octahedron. At distance $\sqrt{2}$
one may swap $u,v$, or keep $u$ and replace $v$ by either sign of the
third axis. Every vertex has degree three. There are twelve swap edges
and 24 other edges.

Fixing $u$ gives a square indexing the four staples of a link.
For a signed triple of distinct axes, a hexagon is

$$
(u,v),(v,u),(v,w),(w,v),(w,u),(u,w).
$$

Each vertex belongs to one of six squares and two of eight hexagons.
Several flags can describe a plaquette. The action still counts every
Wilson square once.

## A shared angular variable

Represent $\mathrm{SU}(2)$ by unit quaternions and use
$x\cdot y=\operatorname{Re}(xy^*)$. Let $e,f,g$ be the three
outgoing links, and $A,B,C$ the two-edge paths connecting their tips
in cyclic order. The adjacent real traces are

$$
\operatorname{Re}(eAf^*),\quad
\operatorname{Re}(fBg^*),\quad
\operatorname{Re}(gCe^*).
$$

The two axes seen when integrating $e$ are $fA^*$ and $gC$.
Their inner product is $f\cdot(gCA)$. The two relevant axes at
$f$ are now $gCA$ and $gB^*$. Their inner product is
$\operatorname{Re}(CAB)$ by cyclicity of the real part. This last
quantity depends only on the outer six links. Estimating each
plaquette separately would discard this relation. The identity
illustrates the role of the direction blocks. Quantitative stationary
leakage estimates also require spectral cutoffs and bounds on the
remaining blocks, which are outside this selection.

## Comparing resolutions

Let $M=dN$ with integer $d\ge1$. Replace each coarse positive link by
the ordered product of $d$ fine links along its coordinate line, starting
at the dilated coarse vertex. Denote the configuration map by $p$ and
pull back by $If=f\circ p$. The products use disjoint sets of fine edges,
including segments at the periodic seam. Independent probability Haar
links have a Haar product. Thus $I$ is an isometry.

The interior gauge matrices cancel along each segment. The endpoint
gauges have exactly the coarse product Haar law. An $x$ segment contains
one fine link starting at $x=0$ precisely when its coarse starting
coordinate is zero. Consequently, with $P$ the gauge average,
$S$ the sheet flip and $Q=(1-S)/2$,

$$
P_M I=I P_N,\qquad Q_M I=I Q_N,\qquad I W_N=W_M.
$$

Concatenation makes the isometries compatible under nested subdivision.
Any two finite periods admit a common multiple, and the factorial
sequence contains a multiple of every period. Completing the nested
union gives a common Hilbert space with compatible projections.

## A counterexample for time evolution

At spatial coupling zero and temporal coupling $t>0$, the normalized
transfer is a product of central one-link convolutions. On the
fundamental representation each convolution acts by the scalar

$$
\kappa(t)=\frac{\int r(g)\exp(t r(g))\,dg}{\int\exp(t r(g))\,dg},
\qquad r(g)=\tfrac12\operatorname{Re}\operatorname{Tr}(g).
$$

Pairing $g$ with $-g$ shows strict positivity. Full Haar support gives
$\kappa(t)<1$. Each edge of a straight winding appears once, hence
the eigenvalues are $\kappa(t)^N$ and $\kappa(t)^M$. For $M>N$ these
differ even though the windings correspond exactly. This is why the
[physical path estimate](../notes/wilson-sewing.md) keeps one graph for
the duration of each chain.

[Research history](../HISTORY.md) · [Reproduction guide](../checks/README.md)
