"""Exact controls for the third-axis marginal energy comparison. Python 3.11+."""
from fractions import Fraction as F
from itertools import product
import json

if not __debug__:
    raise RuntimeError("Assertions required")

I = range(3)
D, E = F("1e-5"), F("1e-8")
LO, HI = F(127, 128), F(129, 128)


def top(c, h):
    # Integer Sylvester tests for qI-H, no secular equation or root labels.
    den = h.denominator*100**2
    x = [100**2-u*u for u in c]
    m = [[c[i]*c[j]*h.denominator + (i == j)*h.numerator*(2*x[i]-sum(x))
          for j in I] for i in I]
    a, b, g = m[0]
    _, e, f = m[1]
    k = m[2][2]
    scale = 2**140
    b, f, g = b*scale, f*scale, g*scale
    lo, hi = -4*scale, 4*scale
    while hi-lo > 1:
        q = (hi+lo)//2
        u, v, w = [q*den-scale*t for t in (a, e, k)]
        uv = u*v-b*b
        if u > 0 and uv > 0 and uv*w-u*f*f-v*g*g-2*b*f*g > 0:
            hi = q
        else:
            lo = q
    return F(lo, scale), F(hi, scale)


def reference():
    counts = dict(zero=0, positive_floor=0, pole_control=0)
    for h in map(F, ("1e-20", "0.2", "0.5", "0.53", "0.999999999999999999")):
        roots = {c: top(c, h) for c in product((0, 1, 28, 64, 99, 100), repeat=3)}
        for (i, j, k), (lo, hi) in roots.items():
            x, y, z = [1-F(v, 100)**2 for v in (i, j, k)]
            u, v = roots[i, j, 100]
            m, n = roots[100, 100, k]
            tol = F(1, 2**140)
            assert 3-v-h*(x+y)+tol >= (x+y)/6
            assert 3-n-h*z+tol >= (1-2*h/3)*z
            q = z*(x*(2-z-x)+y*(2-z-y))
            low = lo+3-v-n
            if not z*(x+y):
                assert low <= 0 <= hi+3-u-m
                counts["zero"] += 1
            elif q:
                assert low > 2*h*q/63
                counts["positive_floor"] += 1
            else:
                assert low+2*tol >= 0
                counts["pole_control"] += 1
    assert all(counts.values())
    return counts


def flow():
    # Two opposed cycles with unequal symmetric traffic on the three edges.
    tests = asymmetric = 0
    for a, b, c, s, t in product(range(3), repeat=5):
        q = ((0, a+s, b+t), (a+t, 0, c+s), (b+s, c+t, 0))
        for pot in product((-2, 0, 3), repeat=3):
            assert sum(q[i][j]*(pot[j]-pot[i]) for i in I for j in I) == 0
            tests += 1
            asymmetric += (s != t)
    r = 1-E
    assert ((1+E)/(1-E))**2*(1+E)*(1+E/r)/(1-E/r)**2 < 1+F("1e-6")
    z = F("1e-6")
    off = (1/(2-z)+E)/(1-E)
    # 1/(1+sqrt(1-z)) <= 1/(2-z)
    assert off/(1-z*off) < F(".500001")
    saving = 2*F(".009")*F(".11")/9 - 11*z
    assert saving > F(".00020")
    assert 4*((saving-20*E)/HI-60*F("1e-37")/LO**2) > F(".0006")
    return dict(balanced=tests, directed=asymmetric)


def seams():
    tests = 0
    for h in map(F, ("1e-45", "1e-12", "0.13", "0.25", "0.5", "0.53")):
        m = 1+F("2.2")*h*(1+h)
        b = 1+F("1.15")*h+F("2.2")*h*h
        j = 1-h/100
        assert b*(2-2*h-3*D*h)-2*(1+D*h) > F(".15")*h
        for x, p, q in product(map(F, ("0", "1e-34", "1e-10", "1e-8")), repeat=3):
            for sign in (-1, 1):
                edge = 1+sign*D*h
                first = (h-1)*x+h*p-edge*h*x/(1+h*x)+b*p/(1+h*x)
                third = -h*x+h*p+edge*((1-x)*(1+h*x)-1)+b*p
                assert max(first, third)+10*D*h*(x+p) <= m*p-j*x
                isolated = b*(h+(1-h)*p-h*x+D*h)+(1+D*h)*((1-x)*(1+h*x)+1)
                assert isolated <= b*(2-h-2*D*h+m*p-j*x)
                assert (F(".99")-D)*LO*h-30*F("3e-8")*h > F(".9")*h
                assert LO*h*(p+q)/2 >= 4*F("3e-8")*h*m*m*p*q
                tests += 1
    assert F("15.9")/HI**2 > F("15.6") > 10*(1+F("3e-8"))
    return tests


def routing():
    checks = 0
    pool = tuple(map(F, ("0", "1e-24", "1e-6", ".4", ".68", ".999", ".999999999", "1")))
    for x, y, z in product(pool, repeat=3):
        if x > y or not z*(x+y):
            continue
        p = z*(x+y)
        q = z*(x*(2-z-x)+y*(2-z-y))
        assert 0 <= q <= min(4*z, 2*(x+y))
        if min(z, x+y) <= F("1e-6"):
            assert q >= F(".999")*p
        elif max(z, x+y) <= F(".4"):
            assert q >= F("1.2")*p and 3-x-y-z-2*max(x,y,z) >= 1
        elif q < E:
            assert y*z > F(".94") and 2-y-z < 2*E and min(x, 1-x) < 3*E
        else:
            assert min(F(".126")*q, F("5.9")*p) > F("2.5e-10")
        checks += 1
    # An artificial energy with positive total savings and negative marginal saving.
    x = y = F(1)
    z = F(1, 4)
    separate, plane, joint = x+y+z, x+y-1, x+y+z-F(1, 2)
    assert separate > joint > plane+z
    return checks


if __name__ == "__main__":
    print(json.dumps(dict(reference=reference(), flow=flow(), seam_rows=seams(),
                          routing=routing(), status="PASS"), indent=2, sort_keys=True))
