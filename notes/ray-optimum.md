# Sharp Wilson comparison below equal couplings

## 1. Result

Keep the [joint limit and its hypotheses](https://github.com/TECT-OpenPhysics/TECT-YM/blob/532fc1b48d08e0313b22d503c9ea6e86ff6469c8/notes/ray-audit.md).
In four Euclidean dimensions take the dynamical SU(2) Wilson model
on periodic spatial cubes of side $N\ge6$ and stationary two-sided
time, or the thermodynamic dispersion. Use the gauge invariant
probability Haar row, all representations, the actual positive
Perron line and the transfer divided by its Perron eigenvalue.
There is no gauge fixing. Write $E$ for the lowest centered
plaquette band energy, $a_t>0$ for the time step, $\ell>0$ for
the spatial spacing and $\hbar=1$. Keep time $na_t$, momentum
$(x,y,z)/\ell$, and physical grid characters in finite volume.

For the common angle $x$ write
$$
 [F]=F(x,y,z)+F(x,0,0)-F(x,y,0)-F(x,0,z).
$$
Use $X,Y,Z$ for the three squared half-angle sines and the same
bracket for functions of them. Take spatial $0<s\le2^{-62}$,
temporal $0<t\le13/10$. To specify the dimensionless comparison,
put $\nu=(I_2(t)/I_1(t))^2$, $j=I_3(t)/I_1(t)$ with modified
Bessel functions, $d_0(v)=v/(1-v)$ and
$$
 \alpha=s^2(d_0(\nu)+3d_0(\nu j)-4d_0(\nu^2))/16,\qquad
 \beta=s^4/256,\quad
 R=\frac{-a_t[E]}{YZ(\alpha\sqrt{1-X}+\beta)}\quad(YZ>0).
$$
As $s,t\downarrow0$ with $s/t\to r\in(0,1)$, the sharp limit is
$$
 \boxed{\lim_{s,t\downarrow0,\ s/t\to r}\;\inf_{YZ>0} R =
 \min\left\{\frac{16(1+3r^2)}{27(1+r^2)^2},
             \frac{4(1-r^2)}{1+r^2}\right\}.}                 \tag{1}
$$
Here the outer operation is a limit of infima. Use the
thermodynamic torus, the union of all grids, or individual
grids along any $N\to\infty$. On the continuous extension of
the limiting comparison the only minimizers modulo periods are

* the origin for $0<r<r_c$,
* the origin and $(0,\pi,\pi)$ at $r=r_c$,
* $(0,\pi,\pi)$ for $r_c<r<1$,

where $r_c=\sqrt{(\sqrt{73}-2)/9}$. In particular the origin
gives an infimum through shrinking nonzero increments. In the
last two cases the other minimizing point belongs to every even
grid. A fixed odd grid need not realize (1).

The [joint audit, Sections 1 and 5](https://github.com/TECT-OpenPhysics/TECT-YM/blob/532fc1b48d08e0313b22d503c9ea6e86ff6469c8/notes/ray-audit.md)
supplies uniform convergence to the continuous extension of
$$
 H_q=\frac{4[f]}{YZW},\quad q=\frac2{1+r^2}\in(1,2),\quad
 W=1-q/2+(q/2)\sqrt{1-X},\quad
 f=\lambda_{\max}(cc^\top+q\,\mathrm{diag}(X,Y,Z)),
 \quad c=(\sqrt{1-X},\sqrt{1-Y},\sqrt{1-Z})^\top .
$$
Period changes only conjugate the symbol by diagonal signs.
The origin value is $8q(3-q)/27$ by the mixed derivative there.
At $(X,Y,Z)=(0,1,1)$ the tops are $q,3,2,2$ in bracket order,
giving $4(q-1)$. Subtraction of the first value from the second
has the sign of $23-12r^2-27r^4$, with exactly one positive root
in $r$ between $0.852708$ and $0.852709$. It remains to show
$$
 [f]\ge mWYZ,\qquad m=\min\{q-1,2q(3-q)/27\},               \tag{2}
$$
and exclude further ties. The proof below uses rational interval
arithmetic for one sign test. The [complete checker](../checks/ray_optimum.py)
reconstructs its partition without any numerical eigenvalue solver.

## 2. A scalar comparison preserving the moving denominator

Write $A=f(X,0,0)=2+k$, $z_0=A-q$, $D=A-qk$. In the rest
of the proof $z_0$ is a scalar distance and $a,b$ are losses.
The base secular equation is $(1-X)/(A-qX)+2/A=1$.
The top ranges from 2 to 3 by the secular test at 2 and 3
and by continuity. Hence $0\le k\le1$ and
$$
 X=A(1-k)/D,\quad 1-X=kz_0/D,\quad
 p=z_0/(A-qX)=D/A,\quad u=k/z_0,\quad
 g=qX(1-X)/(A-qX)^2=uq(1-k)/A.
$$
It suffices to prove the stronger $a+b-d\ge MYZ$ where
$$
 (a,b,d)=\frac1{z_0}
 (A-f(X,Y,0), A-f(X,0,Z), A-f(X,Y,Z)),\quad
 M=mw,\quad w=\tfrac12-\tfrac{2-q}{4}u+\tfrac q{4D}.
$$
Indeed $W/z_0=(1-u)/2+(q/2)\sqrt{u/D}\le w$ by the square
inequality. Also $z_0w=1-q/2+(q/4)(k+z_0/D)\le1$ since
$D-z_0=q(1-k)$, strictly below 1 if $k<1$. We have $w\le1$.

First suppose at least two cosines are nonzero. The secular
sum at $q$ is at least $2/q>1$, so all four tops exceed $q$.
Monotonicity at fixed spectral parameter above $q$ gives
$0\le a,b\le d<1$. Multiplying the secular equation by its
root, subtracting the base equation and dividing by $z_0$ gives
$$
 F(d)=0,\quad F(v)=vC(v)-G_Y(v)-G_Z(v),\qquad
 C(v)=1+\frac g{1-pv},\quad G_Y(v)=\frac{Y(1-v)}{A-z_0v-qY}.
$$
On $[0,1)$ the function $F$ increases strictly, since each
$G$ is nonincreasing. For a single loss $aC(a)=G_Y(a)$.
Inverting gives, with the continuous convention at zero,
$$
 T_a=\frac{qa+(1-a)/C(a)}{A-z_0a},\qquad Y=a/T_a,\qquad
 L_a=1-z_0aC(a),\qquad
 \frac{1-Y}{A-z_0a-qY}=\frac{L_a}{A-z_0a}.
$$
Thus $L_a\ge0$ and
$1-Y=L_a(1-a)/(1-a+qaC(a))\le L_a(1-a)$.
Interchange $(a,Y)$ and $(b,Z)$ for the other loss.

Set $h=a+b-MYZ$, $P_a=T_b-MY$, $P_b=T_a-MZ$.
We will verify $P_a,P_b>0$ on the required boxes, so
$h-a=ZP_a$, $h-b=YP_b$. If $h\ge1$ the result is strict
for positive increments. Otherwise put $U=1-ph>0$. Then
$$
 \frac{UF(h)}{YZ}=\mathcal S=g\,B+qU\,J,                    \tag{3}
$$
$$
 B=p\sum\frac{P_a T_a}{1-pa}-M,\qquad
 J=\sum\frac{P_a L_a}{(A-z_0a)(A-z_0h-qY)}-M/q .
$$
Both sums include the exchanged term. Indeed, subtract the
single equations from $F(h)$. The differences
$a(C(h)-C(a))$ and $G_Y(a)-G_Y(h)$ contribute respectively
$agp(h-a)/((1-pa)U)$ and
$qY(1-Y)(h-a)/((A-z_0a-qY)(A-z_0h-qY))$.
The remaining term is $-MYZ C(h)$. Thus $\mathcal S>0$
implies $d<h$ without differentiating a crossing eigenvalue.

There is a useful failed control. At $q=23/20$, $k=1$,
$a=1/z_0$, $b=1/2$ the first increment is 1 and
$Z=b/T_b\in(0,1)$. Replacing $h$ in the final moving denominator
of each summand by its own single loss weakens the estimate.
For $\mathcal S/U$ this gives $-311841/5097860$ while the
retained expression gives $18146/193473$. This failure concerns
the estimate only.

## 3. Rational covering certificate for (3)

The variables are $(q,k,b,a)$ with $a\le b$ by symmetry. Cover
$[1,2]\times[0,1]^3$, testing feasibility only as needed.
The physical sign proof uses $1<q<2$, $a,b<1$ here. The closure
in the checker allows arbitrarily small distances to these bounds.
Every split bisects a longest side. The child boxes share the cut.
An undecided box at depth 56 raises an error. No tests use
floating point arithmetic.

### Near the origin

On $k\ge63/64$, $0\le a,b\le1/64$ use the larger
$M=2q(3-q)w/27$ throughout (3) and in $h$. This suffices
by the direction of the desired comparison. At $k=1,a=b=0$
one has $w=1/(3-q)$, $T_a=T_b=1/3$, $g=0$, $U=1$ and
$\mathcal S=0$ for every $q$. The function `small` checks 32
equal closed $q$ intervals on $[1,2]$. On each box $h<1$,
$P_a,P_b>0$, every divisor is positive, and
$$
 \partial_k\mathcal S<-1/100,\qquad
 \partial_a\mathcal S,\partial_b\mathcal S>1/125 .
$$
It encloses values and two partials by rational interval
addition, subtraction, all four product endpoints and division
by positive intervals. It applies the product rule and
$(f/g)'=(f'-(f/g)g')/g$. The third partial follows by exchange
on the same square. Integration along coordinate segments from
$(1,0,0)$ proves strict positivity except there. This argument
does not require the intermediate points to be physical losses.

### General boxes

Here are the bound directions used by `classify`. Subscripts
$-,+$ denote lower and upper endpoints. For $z_0$ use
$2+k_- -q_+$ and $2+k_+ -q_-$. The quantity $p=1-qk/(2+k)$
decreases in both variables and $u=k/(k+2-q)$ increases in
both. Use 0 and 1 for any undefined lower and upper bounds on
$u$. Bound $g=uq(1-k)/(2+k)$ by interval products and
$$
 w_+=1/2-(2-q_+)u_-/4+q_+/(4(2-(q_+-1)k_+)),\qquad
 (M/q)_+=w_+\min\{1-1/q_+,2(3-q_-)/27\}.
$$
Take $M_+=q_+(M/q)_+$. Enclose $C(a)$ by monotonicity in
$g,p,a$ using infinity if the upper denominator can vanish.
Discard when $z_{0,-}a_- C_->1$. Use the nonnegative lower
bound $\max(0,1-z_{0,+}a_+ C_+)$ for $L_a$ (zero if unbounded).
For $A-z_0a$ take bounds
$\max(q_-,2+k_--z_{0,+}a_+)$ and $2+k_+-z_{0,-}a_-$.
In $T_a$ its numerator, with $C$ held fixed, is increasing
in $a$ since $q\ge1\ge1/C$. Use $1/\infty=0$ and enclose
$Y=a/T_a$ with the cap 1. The exchanged bounds give $Z$.
Only use the remaining checks if both $P$ lower bounds are
positive. A lower bound on $h$ is then
$\max(a_-,b_-,a_-+b_- -M_+Y_+Z_+)$.
If it reaches 1, this box is done.

On the remaining part $h<1$ use $h_+=\min(1,a_++b_+)$.
For $B,J$ bound positive numerators below and denominators
above, in particular
$$
 A-z_0 h-qY=z_0(1-h)+q(1-Y)
 \le z_{0,+}(1-h_-)+q_+(1-Y_-).
$$
Call the lower bounds $B_-,J_-$. If $B_-\ge0$ and $J_->0$
then (3) is positive even when the enclosing interval for $U$
touches zero. Otherwise multiply each lower bound by the
lower endpoint of its nonnegative multiplier when that bound
is nonnegative, and by the upper endpoint when negative.
Require a strictly positive sum.

A second test avoids loss at $h\approx1$, $Y,Z\approx1$.
When the box certifies
$$
 \frac{qk}{A}\left(\frac a{1-pa}+\frac b{1-pb}\right)\le1,
$$
we have
$$
 z_0(1-h)=k-q+z_0MYZ+L_a+L_b+
 (1-k)\frac{qk}{A}\left(\frac a{1-pa}+\frac b{1-pb}\right)
 \le L_a+L_b                                              \tag{4}
$$
by $z_0M\le q-1$. If $L_a$ is the larger slack, it is
positive since $h<1$ and the moving denominator is at most
$(2+q(1-a))L_a$. Keep just that summand in $J$.
Use the lesser of the two possible lower bounds on
$P_a/((A-z_0a)(2+q(1-a)))$ and its exchange before subtracting
$(M/q)_+$. Repeat the sign test. This uses neither a positive
distance from the seam nor a gap between the ordered levels.

### Replay

Run `python -I -B checks/ray_optimum.py` from the public root.
The proof tree has 65,386 leaves, maximum depth 38.

| Reason to stop | Leaves |
|---|---:|
| Direct residual | 59,926 |
| Exchange order excludes the box | 4,890 |
| Larger slack in (4) | 290 |
| Comparison loss at least 1 | 129 |
| Infeasible loss | 96 |
| Origin derivative certificate | 55 |

The binary recursion itself covers the domain. The check that
the dyadic volumes sum to 1 and the expected counts are regression
controls. The sign tests must succeed independently of the counts.

## 4. Missing faces, strictness and optimal sequences

For $YZ=0$ with joint top above $q$ we have $h=d<1$.
Use the same formulas in a neighborhood. For nonzero increments
the mean value theorem gives
$$
 \frac{a+b-d}{YZ}-M=\frac{\mathcal S}{U F'(\xi)},\qquad
 \xi\text{ between }d\text{ and }h .
$$
The derivative tends to the finite positive derivative at the
common point, so strictness extends wherever the residual is
strict, including on the axes. In the small box apply this with
its larger $M$. At the origin use the stated exact mixed derivative.
At $X=1$, one of $Y,Z$ zero and the other 1 the continuous value
is 4 by the joint audit, strictly larger than $4m$.

It remains to check $YZ>0$ with at most one active cosine.
Here $f=q$ since $q>1$, and $d=1$. If $X=1$ and say $Z=1$
then $b=1$. For $0<Y<1$ the single inversion at $k=0$
gives $T_a=(1+(q-1)a)/(2-(2-q)a)\le1$ since $a\le1$.
**[Correction, 1 January 2027](normalization.md).** The earlier version
reversed this inference. Since $T_a\ge1/2$ and $a=YT_a$,
$Y/2\le a\le Y$. Hence $a>MY$ as $M\le1/6$. The same conclusion
holds at $Y=1$.

Otherwise $X<1$, $Y=Z=1$ and $k>0$. The equal single losses
$a=b<1$ satisfy $z_0a C(a)=1$. For $q\ge3/2$,
$z_0 C(1)=3-q$ by substitution, so $a\ge1/(3-q)$ and
$2a-1\ge1/3>M$ since $m\le1/6$. For $q\le3/2$ put
$v=A/(A+qk)$. Then
$$
 z_0v C(v)=\frac{z_0 A}{A+qk}+\frac{1-k}{2}\ge1
$$
because
$$
 2z_0 A-(1+k)(A+qk)
 =(3/2-q)(4+3k+k^2)+k(1-k)/2\ge0 .
$$
Therefore $a\le v$, equivalently $2qka/(A(1-pa))\le1$.
Apply (4) with both slacks zero. It gives $h\ge1$, strictly
if $k<1$ since $z_0w<1$ and $m>0$. For $k=1$ the four
tops already give the second candidate exactly. This exhausts
the closed cube.

Uniform convergence now transfers the infimum. To attain the
origin value in a limit use nonzero increments tending to zero.
For the corner use nearest grid angles. For each fixed limiting
$r$ compactness shows more. A sequence achieves the sharp limit
if and only if its angular distance to the listed minimizing set
tends to zero. At the switch it may alternate between the two.
This conclusion concerns the limiting comparison. It does not
determine which point wins at fixed positive couplings close to
the switch or give a rate uniform as $r$ tends to either endpoint.

The [Lean file](../checks/PlaquetteRayOptimum.lean) checks ten
scalar steps. The interval implementation, analytic reduction,
and inherited physical transfer estimates remain subject to
independent review. No microscopic TECT derivation, physical
zero-coupling state or continuum Yang-Mills conclusion follows.
