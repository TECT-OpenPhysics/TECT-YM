"""Exact finite controls for the q=2 reference contrast. No external packages."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt
import json


BOUND = F(4, 27)
SCALE = 1 << 96


def cubic(a, b, c, r):
    return r*r*(a+b+c+r)-4*a*b*c


@lru_cache(None)
def root(a, b, c):
    if not a*b*c:
        return F(0), F(0)
    lo, hi = 0, 2*SCALE
    while hi-lo > 1:
        j = (hi+lo)//2
        if cubic(a, b, c, F(j, SCALE)) < 0:
            lo = j
        else:
            hi = j
    x, y = F(lo, SCALE), F(hi, SCALE)
    assert cubic(a, b, c, x) <= 0 <= cubic(a, b, c, y)
    return x, y


def rect(fun, b, c):
    x, y, z, w = fun(b, c), fun(1, 1), fun(b, 1), fun(1, c)
    return x[0]+y[0]-z[1]-w[1], x[1]+y[1]-z[0]-w[0]


def check_polynomials():
    # Direct determinant in signed half cosines. Ties never require root selection.
    grid = [F(-1), F(-1, 2), F(0), F(1, 3), F(1)]
    count = 0
    for x, y, z, r in product(grid, repeat=4):
        a, b, c = x*x, y*y, z*z
        s = a+b+c
        i, j, k = r+a, r+b, r+c
        u, v, w = -x*y, -x*z, -y*z
        det = i*(j*k-w*w) - u*(u*k-v*w) + v*(u*w-v*j)
        assert det == cubic(a, b, c, r)
        assert 16*a*b*c*(s**3-27*a*b*c) >= 0
        h, t = 2*s+3*r, s+r
        p = 2*a*s+6*b*c+4*s*r+3*r*r
        assert c*(h-2*(t-b))*h+((t-b+r)*h-3*r*(t-b))*(t-c) == t*p
        upper = (8*a*a*(b+c)+16*a*(b*b+c*c)+8*a*b*c+8*(b**3+c**3)
                 + r*(12*a*a+32*a*(b+c)+20*(b*b+c*c)+16*b*c)
                 + 26*s*r*r+15*r**3)
        assert h**3-4*t*p == upper
        if r >= 0:
            assert upper >= 0
        count += 1
    return count


def check_balance():
    count = 0
    for i, j in product(range(1, 32), range(1, 17)):
        u, m = F(i, 16), F(j, 16)
        a, r = m*u*u/(2-u), m*u
        if a > 1:
            continue
        s = a+2*m
        h, k = 2*s+3*r, s+r
        p = 2*a*s+6*m*m+4*s*r+3*r*r
        assert cubic(a, m, m, r) == 0
        ratio2 = (r*k*p/(m*m*h**3))**2 * m*m / a
        factor = 4*(u*u-4*u+6)/((4-u)**3*(u+2))
        assert ratio2 == (2-u)/m*factor**2 >= BOUND**2
        assert (ratio2 == BOUND**2) == (a == m == 1)
        count += 1
    # The constant pointwise bound without the weight fails at this exact root.
    b, c, r = F(1, 1024), F(1), F(1, 2**26)
    a = r*r*(r+b+c)/(4*b*c-r*r)
    s = a+b+c
    h, k = 2*s+3*r, s+r
    p = 2*a*s+6*b*c+4*s*r+3*r*r
    assert 0 < a < 1 and cubic(a, b, c, r) == 0
    ratio2 = (r*k*p/(b*c*h**3))**2/a
    assert (BOUND*8*b*c/(b+c)**3)**2 < ratio2 < BOUND**2
    return count


def check_boxes():
    # Root enclosures give strict signs without a floating-point tolerance.
    grid = [F(0), F(1, 1024), F(1, 16), F(1, 4), F(1, 2),
            F(3, 4), F(63, 64), F(1023, 1024), F(1)]
    zeros = total = 0
    for x, b, c in product(grid, repeat=3):
        a = x*x
        fun = lambda u, v: root(a, F(u), F(v))
        lo, hi = rect(fun, b, c)
        weight = x*(1-b)*(1-c)
        if not weight:
            assert lo <= 0 <= hi
            assert x == 0 or b == 1 or c == 1
            zeros += 1
        else:
            assert BOUND*weight < lo <= hi < 4*weight
        total += 1
    # At x angle zero and both transverse angles pi the contrast is one.
    assert cubic(1, 1, 1, 1) == 0
    assert root(1, 0, 0) == root(1, 0, 1) == root(1, 1, 0) == (0, 0)
    for i in [6, 12, 18, 24]:
        e = F(1, 2**i)
        low, high = rect(lambda b, c: root(1, b, c), 1-e, 1-e)
        assert BOUND < low/e**2 <= high/e**2 < BOUND+e
    return total, zeros


def check_seam():
    count = 0
    for b, c in product([F(i, 8) for i in range(9)], repeat=2):
        def half(u, v):
            return 2*F(u)*v/(u+v) if u+v else F(0)
        val = half(b, c)+half(1, 1)-half(b, 1)-half(1, c)
        yz = (1-b)*(1-c)
        formula = yz*(2*b*c+b+c)/((b+c)*(1+b)*(1+c)) if b+c else F(1)
        assert val == formula >= yz/2
        if not yz:
            continue
        for d in [F(0), F(1, 2), F(7, 8), 1-F(1, 2**20)]:
            def top(u, v):
                w = d*d*(u-v)**2+4*u*v
                z = isqrt(int(w*SCALE*SCALE))
                assert z*z <= w*SCALE*SCALE < (z+1)**2
                return ((F(z, SCALE)-d*(u+v))/2, (F(z+1, SCALE)-d*(u+v))/2)
            lo, hi = rect(top, b, c)
            assert lo >= (1-d*d)*yz/4
            if d > F(99, 100):
                assert val-F(1, 10000) < lo/(1-d) <= hi/(1-d) < val+F(1, 10000)
            count += 1
    return count


def check_periods():
    rows = []
    for n in [5, 6, 7, 8, 11, 14, 17, 32]:
        trivial = extra = 0
        for i, j, k in product(range(n), repeat=3):
            # Use integer residues to distinguish pi from the last odd grid point.
            if j == 0 or k == 0:
                trivial += 1
            elif 2*i == n:
                extra += 1
        assert trivial == 2*n*n-n
        assert extra == ((n-1)**2 if n % 2 == 0 else 0)
        rows.append([n, trivial, extra])
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    total, zeros = check_boxes()
    assert 4**2*3**3 < 21**2
    print(json.dumps(dict(determinants=check_polynomials(), balanced=check_balance(),
                          boxes=total, zero_boxes=zeros, seam_tests=check_seam(),
                          periods_trivial_extra=check_periods(), limiting_ratio=str(BOUND),
                          scope="Finite tests for the reference symbol only"),
                     indent=2, sort_keys=True))
