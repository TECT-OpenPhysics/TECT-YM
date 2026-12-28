"""Independent algebra and ordered-root tests for the common strip."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import isqrt, lcm
import json

DEN = 2**300
I = range(3)
ONE = Q(1)
ZERO = Q(0)


def sqrt_floor(x):
    return Q(isqrt(x.numerator*DEN**2//x.denominator), DEN)


def cubic(M):
    a, b, c = M[0]
    d, e, f = M[1]
    g, h, i = M[2]
    return (a+e+i, a*e+a*i+e*i-b*d-c*g-f*h,
            a*e*i+b*f*g+c*d*h-c*e*g-b*d*i-a*f*h)


def top(M):
    # All shifted polynomial coefficients are nonnegative exactly when
    # the real roots of this cubic are nonpositive.
    tr, pair, det = cubic(M)
    assert (tr*tr*pair*pair-4*pair**3-4*tr**3*det
            -27*det*det+18*tr*pair*det) >= 0
    t, p, d = tr*DEN, pair*DEN**2, det*DEN**3
    unit = lcm(t.denominator, p.denominator, d.denominator)
    t, p, d = [int(z*unit) for z in (t, p, d)]

    def above(x):
        return (3*unit*x >= t and (3*x*unit-2*t)*x+p >= 0 and
                ((x*unit-t)*x+p)*x-d >= 0)

    lo, hi = -8*DEN, 8*DEN
    assert not above(lo) and above(hi)
    while hi > lo+1:
        mid = (lo+hi)//2
        if above(mid):
            hi = mid
        else:
            lo = mid
    assert not above(lo) and above(hi)
    return Q(hi, DEN)


def odd(x):
    return 4*x**3-3*x


def entries(c, delta, po, p, m, directed):
    # Half frequencies 3/2 and 1/2, in different orders in opposite entries.
    sq = [x*x for x in c]
    T = sum(sq)
    tail = directed*delta/Q(10**11)
    mat = []
    for i in I:
        row = []
        for j in I:
            if i == j:
                v = sq[i]*(-1+delta*(po+4*m*(2-T)))
                v += tail*(2*sq[i]-1)
            else:
                v = c[i]*c[j]*(1+delta*(p+4*m*(T-2+2*sq[3-i-j])))
                v += tail*odd(c[i])*c[j]
            row.append(v)
        mat.append(row)
    return mat


def check_pencil(M, b, c, delta):
    # Schur elimination in unnormalized coordinates (1,0,0), (0,c/b,1).
    t = 3*delta
    p = c/b
    d = t-M[1][1]
    assert d > 0
    a = M[0][0]-t+M[0][1]*M[1][0]/d
    e = M[0][2]+p*M[0][1]+M[0][1]*(M[1][2]-p*d)/d
    f = M[2][0]+p*M[1][0]+(M[2][1]-p*d)*M[1][0]/d
    h = (M[2][2]+p*(M[1][2]+M[2][1])-p*p*d-t
         +(M[2][1]-p*d)*(M[1][2]-p*d)/d)
    tr, pair, det = cubic(M)
    assert d*(a*h-e*f) == t**3-tr*t**2+pair*t-det


@lru_cache(None)
def point(u, b, c, delta, po, p, m, directed):
    M = entries((u, b, c), delta, po, p, m, directed)
    if b:
        check_pencil(M, b, c, delta)
    assert cubic(M) == cubic(entries((-u, -b, c), delta, po, p, m, directed))
    B, C = b*b, c*c
    H = 1/(1/B+1/C) if B*C else ZERO
    qh = delta*(po+p)*H
    leading = qh+sqrt_floor(qh**2+4*u*u*H)
    ordered = top(M)
    # Scalar restoration in units of 4b.
    scalar = 4*delta*m*(u*u+B+C-1)**2
    return (ordered+scalar, leading, scalar,
            any(M[i][j] != M[j][i] for i in I for j in I))


def estimates():
    Q0, disk = Q(6, 5), Q(1, 18000)
    assert Q0-384*disk > Q(7, 6)
    assert 48*Q0**4*disk < Q(1, 128) and 96*Q0**5 < 384
    assert 4*Q(272, 100)*7 < 77 and 77*disk < Q(1, 128)
    assert 1+77*disk*128/13 < 2
    assert all(n*Q(6, 7)**n <= 3 for n in range(1, 9))
    d = 77*disk*128/13*Q0**4
    assert 4*d/(1-Q(9, 2)*d) < Q(576, 1000)
    assert Q(424, 1000)*(1+Q(9, 10)+Q(9, 10)**2/2+Q(9, 10)**3/6) > 1
    assert Q(9, 10)*64/disk**6/2**124/(1-2/disk/2**62) < Q(1, 10**10)
    l = Q(1, 50)
    assert (1+243*l)**2/10**10 < Q(35, 10**10)
    assert 324*(1+243*l)/10**10 < Q(2, 10**7)
    w = Q(2, 10**12)
    assert 2/(1-2*(l+19*w)) < Q(22, 10)
    assert 2*Q(11, 10)*7+12*Q(11, 10) < 30
    assert 30+30**2*Q(22, 10) <= 2010
    assert 4*Q(11, 10)**2*Q(35, 10**10) < Q(2, 10**8)
    assert 12500*2010 < 3*10**7 and 12500*Q(2, 10**8) < Q(3, 10000)
    assert 3*10**7*w+Q(3, 10000) <= Q(72, 100000)
    assert Q(10, 3)-4*Q(72, 100000) > Q(333, 100)
    assert (Q(1, 3)-4*Q(72, 100000))*Q(999, 1000) > Q(33, 100)
    # Negative controls. Omitting the metric doubles the first shift
    # at B=C=1. Without an edge factor the radical can be negative.
    delta = Q(1, 10**13)
    assert 4*delta-2*delta > 2010*delta**2+Q(2, 10**8)*delta
    assert (delta/10**12)*(-delta/10**12) < 0
    # Squared extreme weights in the old plane need the mixed error.
    assert delta/10**11 > delta*Q(1, 10**18)


def phases():
    count = ties = 0
    for n in (6, 7, 8, 9, 11, 12):
        for i, j, axis, shift in product(I, I, I, range(n)):
            # Twice the center difference in one coordinate.
            a = 2*shift+int(axis != i)-int(axis != j)
            x = (a+n) % (2*n)-n
            lifts = (x, -x) if x == -n else (x,)
            for k in range(n):
                assert all((h*k-a*k) % (2*n) == 0 for h in lifts)
                assert all((-1)**h == (-1)**((axis == i)+(axis == j)) for h in lifts)
                count += 1
            if len(lifts) == 2:
                assert sum(lifts) == 0 and sum(a*a for a in lifts) == 2*n*n
                ties += 1
    assert ties > 0
    return count, ties


def run():
    estimates()
    phase, ties = phases()
    stats = dict(cases=0, equality=0, strict=0, asymmetric=0, tiny=0,
                 simultaneous=0, edge=0, competition=0)
    grid = [ZERO, Q(1, 10**18), Q(1, 2), Q(4, 5), Q(9, 10),
            1-Q(1, 10**12), ONE]
    # Adverse clock combinations obey the bounds, with no fitting.
    clocks = [(ONE, ONE, ZERO), (Q(3), Q(11, 10), -Q(51, 1000))]
    for delta, (po, p, m), sign in product([Q(1, 10**13), Q(1, 10**27)],
                                          clocks, (-1, 1)):
        for u, b, c in product([ZERO, delta/3, delta, 7*delta, Q(1, 10**12)],
                               grid, grid):
            vals = [point(u, x, y, delta, po, p, m, sign)
                    for x, y in [(b, c), (ONE, ONE), (b, ONE), (ONE, c)]]
            actual, leading, scalar = [a+d-e-f for a, d, e, f in list(zip(*vals))[:3]]
            weight = (1-b*b)*(1-c*c)
            assert scalar == 8*delta*m*weight
            if weight:
                loss = Q(4, DEN)
                assert actual-loss > weight*(333*delta+33*u)/400
                budget = 3*10**7*(u+delta)**2+Q(3, 10000)*delta
                assert abs(actual-leading-scalar)+2*loss <= weight*budget
                stats['strict'] += 1
                stats['tiny'] += int(weight < Q(1, 10**21))
            else:
                assert actual == leading == 0
                stats['equality'] += 1
            stats['asymmetric'] += int(vals[0][-1])
            stats['competition'] += int(u == delta)
            stats['edge'] += int(b*c == 0)
            stats['simultaneous'] += int(u == b == c == 0)
            stats['cases'] += 1
    assert stats['cases'] == stats['strict']+stats['equality']
    assert all(stats.values())
    return dict(scope="Synthetic directed matrices and exact scalar controls",
                counts=stats, phase_checks=phase, tied_lifts=ties,
                enclosure_bits=DEN.bit_length()-1, status="PASS")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
