"""Exact auxiliary tests for the common-momentum cost comparison."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json


@lru_cache(None)
def bracket(h, x, y, z):
    """Top of cc^t + 2h diag(X) by integer inertia above the last pole."""
    grid = 1 << 100
    q = 2*h
    poles = [q*v*grid for v in (x, y, z)]
    weights = [(1-v)*grid for v in (x, y, z)]
    assert all(v.denominator == 1 for v in poles + weights)
    a, b, c = map(int, poles)
    i, j, k = map(int, weights)
    lo, hi = max(a, b, c), 3*grid

    def poly(m):
        u, v, w = m-a, m-b, m-c
        return u*v*w - i*v*w - j*u*w - k*u*v

    assert poly(hi) >= 0
    while hi > lo+1:
        m = (hi+lo)//2
        if poly(m) < 0:
            lo = m
        else:
            hi = m
    assert poly(hi) >= 0 and (lo == max(a, b, c) or poly(lo) < 0)
    return F(lo, grid), F(hi, grid)


def reference():
    values = [F(i, 8) for i in range(9)] + [F(1, 2**16), 1-F(1, 2**16)]
    hs = [F(1, 2**16), F(1, 8), F(1, 4), F(1, 2), F(3, 4), 1-F(1, 2**16)]
    total = equality = reserve = 0
    for h, x, y, z in product(hs, values, values, values):
        joint = bracket(h, x, y, z)
        axis = bracket(h, x, 0, 0)
        plane = bracket(h, x, y, 0)
        other = bracket(h, x, 0, z)
        lo = joint[0] + axis[0] - plane[1] - other[1]
        hi = joint[1] + axis[1] - plane[0] - other[0]
        assert hi-lo <= F(4, 2**100)
        if y*z == 0:
            assert lo <= 0 <= hi
            equality += 1
        elif x == 0 and y == z == 1 and h <= F(1, 2):
            assert lo <= 0 <= hi
        else:
            assert lo > 0
        if x == y == z == 1:
            assert lo <= 2*min(h, 1-h) <= hi
        if h <= F(1, 4) and y*z*(2-y-z+x*(1-x)) > 0:
            assert lo >= h*y*z*(2-y-z+x*(1-x))/100
            reserve += 1
        total += 1
    return total, equality, reserve


def margins():
    f = F
    assert f(1, 8)/(f(3, 2)*f(1, 2)) == f(1, 6)
    assert f(3, 7) > f('0.4')
    assert f('0.4') - f(9, 4)/400 > f('0.39')
    assert min(4*f('0.39')*f('0.4')/27, 2*f('0.39')/9) > f('0.015')
    radius = f('0.04')
    p = radius+radius**2/2
    resolvent = 1/(f('0.245')-3*p-p**2/4-f('0.001'))
    assert resolvent < 10 and f('0.245')*resolvent < f('2.5')
    mu = f('2e-11')
    assert 4*3*f('0.245')*10**2*4*42*f('1e-75') < f('1e-68')
    err = (3*f('2.5')*f('2.1')*mu/(1-f('2e-27'))+f('1e-68')+f('1e-28'))/radius**4
    assert err < f('0.00013')
    assert f('0.00013')*f(22, 7)**4 < f('0.013') < f('0.039')*f('0.999')
    assert f('0.039')*f('7e-9') > f('2.5e-10')
    assert f('7e-9')/f('0.993') < f('8e-9') < f('1e-8')*(1-f('1e-8'))
    assert f('2.5e-10')*(10**8+1) < f('0.026')
    d = f('1e-5')
    assert f(2, 3)-f('0.02')-11*d > f('0.646')
    assert f('0.646')*f(127, 128)-120*f('3e-8') > f('0.63')
    assert 4*15*f('3e-8') < f(127, 256)
    assert f('15.9')/f(129, 128)**2 > 15
    assert f(256, 48*64) == f(1, 12)
    assert f(1, 12)/(f(1, 12)+f('0.99')) < f(1, 4)


def obstruction():
    """Bound the synthetic seam signs over the input interval for alpha."""
    s = F(1, 2**62)
    beta = (s/4)**4
    w = beta**2
    lower, upper = s*s/600, s*s/48
    delta = beta*(1-5*s*s/12+5*s**4/48)+8*w
    assert F('0.99')*beta < delta < F('1.01')*beta < lower
    assert 2*delta > 8*w
    assert 60*beta < F('2e-11')*lower
    signs = []
    for m in (0, 20):
        linear = 8*delta-32*w-m*beta
        loss = (4*upper+3*m*beta)*(4*upper+8*delta-32*w)+(m*beta)**2
        assert 0 < loss < 3*beta
        if m == 0:
            assert linear-loss > 0
        else:
            assert linear < 0
        for alpha in (lower, upper):
            axis = 1+4*alpha+8*delta-32*w
            plane = 1-m*beta
            triple = 1-4*alpha-3*m*beta
            assert F(127, 128) < min(axis, plane, triple)
            assert max(axis, plane, triple) < F(129, 128)
            assert linear-loss <= axis*triple-plane**2 < linear
        signs.append(1 if linear > loss else -1)
    return signs


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    total, equality, reserve = reference()
    margins()
    signs = obstruction()
    print(json.dumps(dict(reference_cases=total, zero_increment=equality,
                          positive_reserve=reserve, synthetic_signs=signs,
                          status="PASS"), indent=2, sort_keys=True))
