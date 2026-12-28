"""Full common-momentum controls. Cubic enclosure adapted from strip_audit."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import lcm
import json

DEN = 2**352
I = range(3)
ONE = Q(1)
ZERO = Q(0)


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


def lead(u, b, c):
    A, B, C = u*u, b*b, c*c
    n = entries((u, b, c), ZERO, ONE, ONE, ZERO, 0)
    assert cubic(n) == (-A-B-C, ZERO, 4*A*B*C)
    return top(n)


@lru_cache(None)
def point(u, b, c, delta, po, p, m, sign):
    M = entries((u, b, c), delta, po, p, m, sign)
    assert cubic(M) == cubic(entries((-u, b, -c), delta, po, p, m, sign))
    T = u*u+b*b+c*c
    scalar = 4*delta*m*(T-1)**2
    return (top(M), lead(u, b, c), scalar,
            any(M[i][j] != M[j][i] for i in I for j in I))


def budget():
    d = Q(600, 256)*Q(1, 10**10)**2
    assert d <= Q(235, 10**22)
    e = d/Q(999, 1000)
    assert e < Q(24, 10**21)
    assert e/(Q(1, 10**12)/2) < Q(1, 10**7)
    assert Q(16, 27)*Q(999, 1000)-400005*d*10**12 > Q(58, 100)
    assert Q(14, 5)-Q(144, 100000) > Q(279, 100)
    assert Q(999, 1000)*(Q(3, 5)-Q(144, 100000)) > Q(595, 1000)
    assert Q(9, 10)*64*18000**6/2**124/(1-Q(36000, 2**62)) < Q(1, 10**10)
    # A tighter reciprocal pencil estimate pays the mixed jet.
    l = Q(1, 25)
    assert 3*(1+243*l)**2/10**10 < Q(1, 10**6)
    assert 3*Q(11, 10)**2*(Q(41, 10)*Q(104, 100)**2+Q(1, 10**6)) < 20
    assert 2*l/(Q(1, 2)-l)*Q(3, 2)+20*Q(1, 1000) < Q(3, 10)
    assert Q(1, 1)/(Q(1, 2)-Q(3, 10)) == 5
    assert 3*Q(1, 2)*5*20/l**2 <= 100000
    # The initial quarter-gap contour at scale 1/50 was too costly.
    assert 3*Q(1, 4)*8*16*50**2 > 100000
    assert Q(1100+1000)*4/3+200 <= 4000
    assert 2*4000*2 <= 100000
    assert 64*100 < 100000
    assert Q(595, 1000) > Q(16, 27)
    assert 3*(4+24*l*Q(52,1000))+Q(1,10**6) < 20
    assert 9*Q(11, 10)**2*(1+243*l)**2/10**10 < Q(1, 10**6)
    x = 1-Q(1, 10**10)
    approx = 4*(lead(ONE,x,x)+1-2*lead(ONE,x,ONE))/(1-x*x)**2
    assert abs(approx-Q(16,27))+Q(12,DEN)/(1-x*x)**2 < Q(1,10**8)
    # An unweighted error cannot by itself establish the desired sign.
    assert (1-(1-Q(1, 10**14))**2)**2 < d/100
    # At fixed A=B=1 and C=0 the leading top is double.
    assert lead(ONE, ONE, ZERO) == 0


def support_checks():
    # Check the missing Fourier coefficient test with actual periodic links.
    checked = 0
    for n in range(6, 10):
        faces, incident = {}, {}
        for i, a in product(I, product(range(n), repeat=3)):
            f = (i, a)
            faces[f] = set()
            for j, k in [(r, 3-i-r) for r in I if r != i]:
                for offset in (0, 1):
                    link = (j, tuple((a[p]+offset*(p == k)) % n for p in I))
                    faces[f].add(link)
                    incident.setdefault(link, set()).add(f)
        assert all(len(v) == 4 for v in incident.values())

        def closed(f):
            return set.union(*(incident[e] for e in faces[f]))

        for i in I:
            f = (i, (0, 0, 0))
            assert len(closed(f)) == 13
            reachable = set.union(*(closed(g) for g in closed(f)))
            for j, a in reachable:
                for p in I:
                    v = (2*a[p]+(p != j)-(p != i)) % (2*n)
                    assert min(v, 2*n-v) <= 4
            for j in I:
                axis = next(p for p in I if (p != i) == (p != j))
                far = tuple(3*(p == axis) for p in I)
                assert (j, far) not in reachable
                checked += 1
    return checked


def run():
    budget()
    stats = dict(cases=0, strict=0, equality=0, asymmetric=0, inner=0,
                 outer=0, small_pair=0, small_edge=0, zero_common=0)
    grid = [ZERO, Q(1, 10**21), Q(1, 4), Q(3, 4), Q(9, 10),
            1-Q(1, 10**14), ONE]
    us = [ZERO, Q(1, 10**21), Q(1, 10**12), Q(1001, 10**15),
          Q(1, 10**8), Q(1, 100), Q(2, 3), 1-Q(1, 10**15), ONE]
    # Representative clocks and directed errors, not measured Wilson data.
    clocks = [(ONE, ONE, ZERO), (Q(3), Q(11, 10), -Q(51, 1000))]
    for delta, (po, p, m), sign in product([Q(2, 10**20), Q(1, 10**39)],
                                          clocks, (-1, 1)):
        for u, b, c in product(us, grid, grid):
            args = (delta, po, p, m, sign)
            vals = [point(u, x, y, *args) for x, y in
                    [(b, c), (ONE, ONE), (b, ONE), (ONE, c)]]
            value, r, scalar = [a+d-e-f for a, d, e, f in list(zip(*vals))[:3]]
            Y, Z = 1-b*b, 1-c*c
            W = Y*Z
            assert scalar == 8*delta*m*W
            loss = Q(4, DEN)
            if W:
                assert r+loss >= Q(4, 27)*u*W
                assert 4*(value+scalar-loss) > W*(279*delta+58*u)/100
                if u >= Q(1, 10**12):
                    assert abs(value-r)+2*loss <= 100000*delta*W
                stats['strict'] += 1
                stats['small_pair'] += int(max(Y, Z) < Q(1, 10**12))
                stats['small_edge'] += int(min(Y, Z) < Q(1, 10**12) and b*c == 0)
            else:
                assert value == r == scalar == 0
                stats['equality'] += 1
            stats['asymmetric'] += int(vals[0][-1])
            stats['inner' if u <= Q(1, 10**12) else 'outer'] += 1
            stats['zero_common'] += int(u == 1)
            stats['cases'] += 1
    assert stats['cases'] == stats['strict']+stats['equality']
    assert all(stats.values())
    return dict(scope="Finite directed tests of the global comparison",
                counts=stats, support_checks=support_checks(),
                enclosure_bits=DEN.bit_length()-1, status="PASS")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
