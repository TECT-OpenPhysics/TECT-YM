"""Rational certificate for derivatives and small periodic grids."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
import json


class box:
    def __init__(self, lo, hi):
        self.lo, self.hi = F(lo), F(hi)
        assert self.lo <= self.hi

    def __add__(self, v):
        if isinstance(v, box):
            return box(self.lo+v.lo, self.hi+v.hi)
        return box(self.lo+v, self.hi+v)

    __radd__ = __add__

    def __neg__(self):
        return box(-self.hi, -self.lo)

    def __sub__(self, v):
        return self+(-v)

    def __rsub__(self, v):
        return (-self)+v

    def __mul__(self, v):
        if isinstance(v, box):
            t = (self.lo*v.lo, self.lo*v.hi, self.hi*v.lo, self.hi*v.hi)
        else:
            t = (self.lo*v, self.hi*v)
        return box(min(t), max(t))

    __rmul__ = __mul__

    def __truediv__(self, v):
        if isinstance(v, box):
            assert v.lo > 0
            return self*box(1/v.hi, 1/v.lo)
        return self*F(1, v)


def jet(x, f):
    # Ordinary partials with repeated indices, no factorial scaling.
    t = sum(x)
    # The root increases in all coordinates. T/3 is an upper bound.
    def enclose(v):
        t0 = sum(v)
        m = t0/3
        diff = m*m*(t0+m)-4*v[0]*v[1]*v[2]
        assert diff >= 0
        return m-box(diff, diff)/(box(f, m)*(2*t0+3*box(f, m)))

    r = box(enclose([z.lo for z in x]).lo, enclose([z.hi for z in x]).hi)
    den = r*(2*t+3*r)
    second = 2*t+6*r
    first = [(4*x[i-1]*x[i-2]-r*r)/den for i in range(3)]

    def pair(i, j):
        prod = 0 if i == j else 4*x[3-i-j]
        return (prod-second*first[i]*first[j]-2*r*(first[i]+first[j]))/den

    def third(i, j, k):
        p, q, h = first[i], first[j], first[k]
        pq, ph, qh = pair(i, j), pair(i, k), pair(j, k)
        prod = 4 if len({i, j, k}) == 3 else 0
        return (prod-6*p*q*h-2*(p*q+p*h+q*h)
                -second*(pq*h+ph*q+qh*p)-2*r*(pq+ph+qh))/den

    return pair(1, 2), third(0, 1, 2), third(1, 1, 2)


def partition(n, scale):
    parts = [box(1-F(j+1, scale*n), 1-F(j, scale*n)) for j in range(n)]
    ranges = [[], [], []]
    for x in product(parts, repeat=3):
        a = x[0]
        u = box(a.lo, 1)
        h, i, j = jet(x, 1-F(1, scale))
        for arr, val in zip(ranges, (4*h/u, 4*(h/(2*a)-i)/u, -4*j/u)):
            arr.append(val)
    return [(min(v.lo for v in row), max(v.hi for v in row)) for row in ranges]


def analysis():
    # Repeated partials at the origin, then directed enclosures.
    p = F(16, 27)
    h, i, j = jet([box(1, 1)]*3, 1)
    assert h.lo == h.hi == F(4, 27)
    assert i.lo == i.hi == F(4, 81)
    assert j.lo == j.hi == -F(8, 81)
    assert 4*(h.lo/2-i.lo) == F(8, 81) and -2*j.lo == F(16, 81)
    assert -4*i.lo < 0
    for n, scale, limits in ((12, 64, ((580, 622), (69, 135), (368, 441))),
                             (20, 16, ((558, 700), (27, 211), (327, 556)))):
        for (lo, hi), (a, b) in zip(partition(n, scale), limits):
            assert a < 1000*lo <= 1000*hi < b

    # Complex polydisc and scalar Schur complement.
    rho = F(1, 10)
    eta = F(235, 10**22)
    delta = F(24, 10**21)
    werr = F(11, 10**15)
    assert F(600, 256*10**20) < eta
    assert F(1, 10**14)+4*eta < werr and eta/(1-werr) < delta
    assert F(94, 100)**2 < 1-rho and F(105, 100)**2 > 1+rho
    assert F(35, 100)**2 > rho
    m = F(7, 5)
    q = F(18000, 2**62)*m**9
    c = F(9, 10)*64*18000**6*m**54/2**124/(1-q)
    assert q < F(1, 10**13) < F(1, 2**40) and c < F(8, 1000)
    assert (1+rho)*(F(301, 100)+4*F(52, 1000)*(3+5*rho))+c < 5
    rad = F(34, 100)
    assert 3*rho*(1+F(105, 100))/F(194, 100)+15*delta < rad
    assert 3-2*rad > 2
    assert (1+rad/2)**2 / (1-(rad/2)**2) < F(3, 2)
    d = rho-F(1, 16)
    assert 20*(werr+eta+24*delta/d**2) < F(1, 10**12)
    assert 20*(werr+eta+24*delta/d**2+48*delta/d**3) < F(1, 10**9)
    assert 8*9*c*delta/d**2 < 1
    assert 40*(36//4-6) > 36+3
    assert F(8, 2000*36**2) > F(1, 2**36)
    assert F(8, 2000*35**2) > F(2, 10**12)

    # Large period and away-from-origin checks.
    assert (1-werr)/(1+eta*10**12) > F(999, 1000)
    assert p*(1+F(3, 32))*F(999, 1000)-132002*eta*10**12 > F(644, 1000)
    assert p+F(1, 10**12)+F(3, 400) < F(602, 1000)
    assert werr+35*eta < EPS and 132002*35*eta < EPS
    assert p/96-F(4, 10**12)*16 > F(1, 400)
    assert F(3, 8)/(2*(1+F(3, 8))) > F(1, 8)
    away = F(36, 10000)
    assert p*min(F(1, 128), F(1, 128)+F(1, 1536), F(5, 768))-4*EPS > away
    assert F(10, 36**2) < F(1, 64)
    assert away*36**2-F(442, 1000)*10 > F(1, 25)
    assert 4*F(26, 1000) > F(1, 25)
    # A fictitious shift at the all-zero character is amplified by 1/(YZ).
    y = F(1, 10**10)
    assert p*y*y-F(1, 10**18) < 0


BITS = 72
D = 1 << BITS
EPS = F(1, 10**12)


def path_count(n, m):
    # Sturm count at 2m/D for the path with n-1 vertices.
    s, t, changes, sign = 1, 2*m, 0, 1
    for _ in range(1, n):
        if t:
            changes += (t*sign < 0)
            sign = 1 if t > 0 else -1
        s, t = t, 2*m*t-D*D*s
    return changes


def cosines(n):
    pairs = [(D, D)]
    for j in range(1, (n+1)//2):
        lo, hi = 0, D
        while hi-lo > 1:
            mid = (lo+hi)//2
            if path_count(n, mid) >= j:
                lo = mid
            else:
                hi = mid
        assert path_count(n, lo) >= j > path_count(n, hi)
        assert lo > 0
        pairs.append((lo, hi))
    if n % 2 == 0:
        pairs.append((0, 0))
    assert len(pairs) == n//2+1
    return pairs


def band(x, y, z):
    # Simultaneous lower and upper images of the decreasing square root map.
    a, b, c = x[0]**2, y[0]**2, z[0]**2
    h, j, k = x[1]**2, y[1]**2, z[1]**2
    if not h*j*k:
        return 0, 0
    lo, hi = 0, D
    for _ in range(36):
        lo, hi = (isqrt(4*a*b*c//(D*D*(a+b+c+hi*D))),
                  isqrt(4*h*j*k//(D*D*(h+j+k+lo*D)))+1)
    assert 0 <= lo <= hi and hi-lo < 128
    return lo, hi


def grid(n):
    co = cosines(n)
    indices = range(len(co))
    roots = {(i, j, k): band(co[i], co[j], co[k])
             for i, j, k in product(indices, repeat=3)}

    def endpoint(i, j, k, upper):
        pos, neg = int(upper), int(not upper)
        num = (roots[i, j, k][pos]-roots[i, j, 0][neg]
               -roots[i, 0, k][neg]+roots[i, 0, 0][pos])
        den = co[i][neg]*(D**2-co[j][pos]**2)*(D**2-co[k][pos]**2)
        assert num > 0 and den > 0
        return F(4*num*D**4, den)

    cap = (1+EPS)*endpoint(0, 1, 1, True)+EPS
    assert cap < 1
    ties = total = winners = 0
    for i, j, k in product(indices, repeat=3):
        if j == 0 or k == 0:
            continue
        multiplicity = 1
        for a in (i, j, k):
            if a and 2*a != n:
                multiplicity *= 2
        total += multiplicity
        if (i, j, k) == (0, 1, 1):
            winners += multiplicity
            continue
        if 2*i == n:
            low = F(285, 100)
            ties += multiplicity
        else:
            low = (1-EPS)*endpoint(i, j, k, False)-EPS
        assert n*n*(low-cap) > F(1, 25), (n, i, j, k)
    assert total == n*(n-1)**2 and winners == 4
    assert ties == ((n-1)**2 if n % 2 == 0 else 0)
    return total, ties, winners


def lifts():
    ties = count = 0
    for n in range(6, 37):
        for x in range(2*n):
            values = [v for v in (x, x-2*n) if abs(v) <= n]
            assert len(values) == 1+(x == n)
            if x == n:
                assert sum(values) == 0 and sum(v*v for v in values) == 2*n*n
                ties += 1
            for j in range(n):
                for v in values:
                    assert ((j+n)*v-j*x-n*(x % 2)) % (2*n) == 0
                    count += 1
    return count, ties


if __name__ == '__main__':
    analysis()
    grids = [grid(n) for n in range(6, 36)]
    total, seam, winners = map(sum, zip(*grids))
    phases, ties = lifts()
    print(json.dumps(dict(status='PASS', periods=len(grids), bits=BITS,
                          physical_points=total, common_seam_points=seam,
                          winners=winners, phase_checks=phases, tied_lifts=ties,
                          scope='Scalar bounds, implicit derivatives and finite grids'),
                     indent=2, sort_keys=True))
