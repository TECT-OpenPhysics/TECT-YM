"""Exact controls for the three-axis energy audit. Python 3.11+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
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
    tests = gaps = zeros = 0
    for h in (F("1e-20"), F(1, 5), F(1, 2), F(".53"), 1-F("1e-18")):
        cache = {}
        for c in product((0, 1, 28, 64, 99, 100), repeat=3):
            x = [1-F(v, 100)**2 for v in c]
            q = sum(v*(1-v)*(sum(x)-v) for v in x)
            if c not in cache:
                cache[c] = top(c, h)
            axes = []
            for i in I:
                axis = tuple(c[j] if i == j else 100 for j in I)
                if axis not in cache:
                    cache[axis] = top(axis, h)
                axes.append(cache[axis])
            lower = 6+cache[c][0]-sum(v[1] for v in axes)
            upper = 6+cache[c][1]-sum(v[0] for v in axes)
            if sum(v != 0 for v in x) <= 1:
                assert lower <= 0 <= upper
                zeros += 1
            elif q:
                assert lower > F(4, 63)*h*q
                gaps += 1
            else:
                assert upper >= 0 and lower >= -F(4, 2**140)
            tests += 1
    return dict(cases=tests, positive_weight=gaps, axes=zeros)


def jets():
    b = {}
    bounds = [["1.005", "3.11", "11.18"], ["3.11", "19.79", "102.60"],
              ["11.18", "102.60", "682.10"]]
    for i, j in product(I, repeat=2):
        cost = F(".49")*int(i+j == 0)
        for u, v in product(range(i+1), range(j+1)):
            if u+v:
                cost += b[i-u, j-v]*F("1.51" if u*v == 0 else ".26")/2**((u == 2)+(v == 2))
        b[i, j] = F("2.05")*cost
        assert b[i, j] <= F(bounds[i][j])
    conv = sum(v/2**((i == 0)+(j == 0)) for (i, j), v in b.items())
    mu, eps, L, s = F("2e-11"), F("1e-75"), F("1e-37"), F(1, 2**62)
    delta = 3*F(".105")+F(".105")**2/4+F(".001")
    assert F("2.05")/(1-F("2.05")*delta) < 6
    assert F(1, 1)/(F(".49")-41*eps-mu) < F("2.05")
    assert conv < 922 and F("1.74")**2 > 3
    # A preliminary 1.74 upper bound for sqrt(3) was too coarse here.
    assert 3*(1+F(".105"))**4 < F("2.12")**2 < F("1.74")**2*(1+F(".105"))**4
    assert F(".49")*6 < 3 and 3*F(".49")*36 < 53
    assert 3+27*F(".321") < 12
    assert 4*36+16*F("3.106")**2+1 < 400
    sq = 400*74*L+16*F("3.106")**2*(2*L+3*s*s)
    assert 2*sq+6*61**3*L < F("1e-29")
    rho = 1-F("2e-27")
    assert (3*mu+288*eps/(1-12*eps))/rho+F("1e-29") < F("6.1e-11")
    assert ((3*F("1.74")*conv*mu+10000*4*53*4*41*eps)/rho
            + 10000*F("1e-29")) < F("1e-7")
    assert F(22, 7)**4*F("1e-7") < F(".0001")
    assert 16*(1-(1/rho-1)**2) > F("15.9")
    assert F(16, 63)/(2-rho) > F(".253")
    assert 6*F("6.1e-11") < F("4e-10")
    # Three mixed slices. In particular the all-positive powers cannot disappear.
    n = 0
    for i, j, k in product(range(5), repeat=3):
        def val(a, t, c):
            return a**i*t**j*c**k
        def diff(z):
            return val(2, 3, z)-val(2, 0, z)-val(0, 3, z)+val(0, 0, z)
        at_zero = val(0, 0, 0)
        lhs = val(2, 3, 5)+2*at_zero-val(2, 0, 0)-val(0, 3, 0)-val(0, 0, 5)
        other = val(2, 0, 5)+val(0, 3, 5)-val(2, 0, 0)-val(0, 3, 0)-2*val(0, 0, 5)+2*at_zero
        assert lhs == diff(5)+other
        if min(i, j, k) > 0:
            assert diff(0)+other != lhs
            n += 1
    return dict(convolution=str(conv), omitted_terms_detected=n)


def corners():
    h_max = F(".53")
    assert min(F(".15")+F("1.05")*h-F("2.2")*h*h for h in (0, h_max)) > F(".08")
    assert 1+F("2.2")*h_max*(1+h_max) < 3
    assert 3*D+5*2*E < F(".001")
    assert F("1.3")*F(".99")**2-2*HI*30*3*E-HI**2*D > F("1.2")
    assert F("15.9")*LO/HI**3 > F("15.4") > 15*(1+6*E)
    assert (2*LO**2-36*HI*3*E*2*E)/HI**3 > F("1.8")
    assert 4*F("1.2")/HI**3 > F("4.5")
    assert 2*F(28, 251)*F(1, 2**45)**17/(1-F(1, 2**45)) < F("1e-75")/2**512
    assert F(1, 7000)**2 > 2*E
    # Test actual directed rows at extremal allowed coefficients, including zeros.
    n = vanished = 0
    for h in (F("1e-40"), F(".23"), F(".49"), F(".50"), F(".53")):
        m = 1+F("2.2")*h*(1+h)
        t = m+h/2
        bp = 1+F("1.15")*h+F("2.2")*h*h
        bm = 1+F("1.8")*h+F("2.2")*h*h
        assert 1-D*h-bm*(1-2*h) > F(".19")*h
        assert bp*(1-h) >= 1+F(".08")*h
        assert ((1-F("1.999")*h)*(1+F("1.70001")*h+F("2.2")*h*h)
                -(1-D*h)**2 <= -F(".29")*h)
        assert ((2-F("2.001")*h)*(1+F("1.199")*h+F("2.2")*h*h)
                -2*(1+D*h)**2 >= F(".20")*h)
        for v in (F(0), F("1e-25"), E, 5*E):
            axis = 2-h-2*D*h
            assert axis+m*v >= axis+(h+2*D*h)*v+bp*(1+D*h)*v
            assert (axis+m*v-(h+(1-h)*v+D*h))*bp >= 2*(1+D*h)
        for x, p, q, k in product((F(0), F("1e-40"), 3*E),
                                   (F(0), F("1e-35"), E), (F(0), E), (-1, 1)):
            r = p+q
            c = 1-2*h+k*D*h
            goal = c-(1-h+D*h)*x+t*r
            assert c-(1-h+D*h)*x+(1-D)*h*r+bm*(1-D*h)*r >= goal
            for u, v in ((p, q), (q, p)):
                if not u:
                    vanished += 1
                    continue
                diag = u+h*(v-u-x)-D*h
                assert (1-D*h)*(1-x+bm*v)+bm*diag > bm*goal
            n += 1
    return dict(directed_tests=n, zero_factors=vanished)


def routes():
    pts = [F(k) for k in ("0", "1e-21", "1e-8", "1e-6", ".000002", ".4",
                           ".41", ".67", ".9", ".99999", ".999999999", "1")]
    cases = Counter()
    assert min((t-F(".18"))*(F(".91")-t)-F(1, 12)
               for t in (F(1, 3), F(2, 3))) == F(229, 45000)
    assert F(".088")/HI-F(4, 3)*30*F("1e-37")/LO**2 > F(".085")
    assert 3*(6*F("1e-6")+6*E) < F(".0001")
    assert F(".053")*E > F("4e-10") and F(".9")*40*E > F("4e-10")
    assert F("4e-10")*(1+1/E) < F(".041")
    for x, y, z in combinations_with_replacement(pts, 3):
        p = x*y+y*z+z*x
        q = x*y*(2-x-y)+y*z*(2-y-z)+z*x*(2-z-x)
        assert q <= 2*(x+y)
        for h in (E, F(".5"), F(".53"), F(".55"), 1-E):
            if not p:
                key = "axis"
            elif z <= F(".4") or y <= 100*E:
                if 3-x-y-z-2*h*z >= F(".98"):
                    assert F(".053")*q >= F(".0001")*p
                    key = "jets"
                else:
                    assert h >= F(".5") and z >= F(2, 3) and y <= 100*E
                    assert F(".34")*(x+y) > 15*F("1e-75")*p+F(".20")*q
                    key = "slopes"
            elif q >= E:
                assert min(F(".053")*q, F(".9")*p) > F("4e-10")
                key = "absolute"
            else:
                assert 2-y-z < 2*E and p > F(".95")
                if x < 3*E:
                    assert p <= 1+2*x and q <= 2-y-z+2*x
                    key = "double"
                else:
                    assert 3-x-y-z < 5*E
                    key = "triple"
                key += "_small" if h <= F(".53") else "_large"
            cases[key] += 1
    assert len(cases) == 8
    return dict(cases)


def attacks():
    # Products of the links in each direction are rational squares.
    count = strict = 0
    for a, b, c in product((0, 1, 2), repeat=3):
        m = [[1, a*a, c*c], [1, 3, b*b], [1, 1, 2]]
        g = [[1, a, c], [a, 3, b], [c, b, 2]]
        for n in (2, 3, 4, 5):
            gap = 0
            for walk in product(I, repeat=n):
                f = r = s = 1
                for k, j in enumerate(walk):
                    i = walk[k-1]
                    f *= m[i][j]
                    r *= m[j][i]
                    s *= g[i][j]
                assert f*r == s*s and f+r >= 2*s
                gap += f-s
                count += 1
            assert gap >= 0
            strict += int(gap > 0)
    assert strict
    # Plane-only shortcut and a hidden upper eigenvalue.
    def saving(x, y, z):
        return x*y+y*z+z*x-4*x*y*z
    assert saving(1, 1, 0) == saving(1, 0, 1) == saving(0, 1, 1) == 1
    assert saving(1, 1, 1) == -1
    assert [a*b for a, b in zip((3, 2, 2), (0, 1, 1))] == [0, 2, 2] and 3 > 2
    ties = 0
    for n in (5, 6, 99, 100, 7001, 7002):
        for k in (-1, 0, 1, n//2, n-1):
            for m in (-n-1, -n, -n+1, n-1, n, n+1):
                lift = (m+n) % (2*n)-n
                assert ((m-lift)*k) % (2*n) == 0 and (lift-m) % 2 == 0
                if abs(lift) == n:
                    assert ((m+lift)*k) % (2*n) == 0
                    ties += 1
    return dict(walks=count, strict_trace_cases=strict, tied_lifts=ties)


if __name__ == "__main__":
    print(json.dumps(dict(status="PASS", reference=reference(), remainder=jets(),
                          corners=corners(), routes=routes(), attacks=attacks()),
                     sort_keys=True, indent=2))
