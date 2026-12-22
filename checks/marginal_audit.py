"""Exact controls for the marginal comparison. Requires Python 3.11+."""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, prod
import json

if not __debug__:
    raise RuntimeError("Assertions required")

d, e = F("1e-5"), F("1e-8")
l, b = F(127, 128), F(129, 128)


def root(X, h):
    # Largest shifted root by interlacing, including a pole of zero residue.
    # Clear denominators before each integer sign test.
    scale = 10**54
    poles = [int(scale*2*h*x) for x in X]
    weights = [int(scale*(1-x)) for x in X]
    assert all(F(t, scale) == 2*h*x for t, x in zip(poles, X))
    assert all(F(t, scale) == 1-x for t, x in zip(weights, X))
    low, high = max(poles), 3*scale
    while high-low > 1:
        z = (high+low)//2
        u, v, w = [z-p for p in poles]
        if u*v*w < weights[0]*v*w+weights[1]*u*w+weights[2]*u*v:
            low = z
        else:
            high = z
    return F(low, scale), F(high, scale)


def references():
    levels = tuple(map(F, ("0", "1e-12", ".000001", ".36", ".67", ".92", ".999999999999", "1")))
    trials = poles = equal = 0
    for h in map(F, ("0", "1e-18", ".009", ".25", ".5", ".53", ".999999999", "1")):
        table = {v: root(v, h) for v in product(levels, repeat=3)}
        for (x, y, z), (low, high) in table.items():
            a0, a1 = table[x, y, 0]
            b0, b1 = table[0, 0, z]
            q = z*(x*(2-x-z)+y*(2-y-z))
            assert a0 <= 3-(x+y)/5 and b0 <= 3-z/3
            upper = high+3-a0-b0
            lower = low+3-a1-b1
            if not z*(x+y):
                assert lower <= 0 <= upper
                equal += 1
            elif q*h:
                assert lower > h*q/28
                trials += 1
            else:
                assert upper >= 0 and lower >= -F(2, 10**54)
                poles += 1
    return dict(strict=trials, degenerate=poles, equality=equal)


def rows():
    # Exact transformed rows. The other-coordinate loss is multiplied
    # by a normalized link weight between 0 and 1+O(e).
    count = 0
    for a, h, v, sign in product(map(F, (".99999999", "1.25", "2", "2.86", "3")),
                                  map(F, ("0", ".009", ".25", ".53", "1")),
                                  map(F, ("1e-25", "1e-10", "1e-6")), (-1, 1)):
        k = min(1, 2*h/a)
        assert k >= 0
        t = 1+sign*e
        # Check unscaled and scaled link losses with adversarial errors.
        for c in (1-v, 1-v/2):
            adj = 1+(c-1+sign*e*v)/t
            incoming = (1-adj*c*(1+k*v))/v
            outgoing = (1-adj/(c*(1+k*v)))/v
            # c = 1-v is a deliberately too broad surrogate on the incoming edge.
            if c == 1-v:
                assert incoming > 1-k+F(".99")
            else:
                assert abs(incoming-(1-k)) <= 3*v+5*e
            assert abs(outgoing-k) <= 3*v+5*e
        assert h+1-k >= 1-h+k*(a-1)
        count += 1
    assert ((1+e)/(1-e))**2*(1+e/(1-e))/(1-e/(1-e)) < 1+10*e
    assert 2*(F(1, 5)-3*e/F(".67"))/9-F(".00003")/(F(".009")*F(".67")) > F(".039")
    assert 4*F(".039")/b-F("1e-30") > F(".15")
    return count


def determinants():
    # After extraction of h the pair bound is concave, the lower
    # determinant polynomial has negative higher coefficients.
    m1, m2 = F("1.2")-10*d, F("2.2")
    def pair(h):
        return m1-(1+2*d)-2*d+(m2-(1+2*d)*m1-d*d)*h-(1+2*d)*m2*h*h
    assert min(pair(0), pair(F(".53"))) > F(".09")
    r1, r2, c = F("1.7")+d, F("2.2"), F("1.999")
    assert r1-c+2*d < -F(".29") and r2-c*r1-d*d < 0 and -c*r2 < 0
    tests = 0
    small = tuple(map(F, ("0", "1e-35", "1e-16", "1e-8")))
    for h, x, p, q, sg in product(map(F, ("1e-40", ".01", ".25", ".5", ".53")),
                                    small, small, small, (-1, 1)):
        edge = 1+sg*d*h
        rad = edge**2*(1-x)+(1-2*h)**2*x*x/4
        assert rad <= (edge-x/2+2*d*h*x)**2
        j = 1-h/100
        m = 1+F("2.2")*h*(1+h)
        n = m+h/2
        iso = 2-2*h-3*d*h+(h-j)*x+(m-1+h)*p
        assert iso >= (1-x/2)*(2-2*h-4*d*h) > 0
        assert iso*(m-h-10*d*h) > (1+d*h)**2*(2-x)
        r = p+q
        y = 1-2*h+2*d*h-(1-2*h+d*h)*x+(n-1+h)*r
        assert y <= (1-x)*(1-c*h)
        assert y*(n-h+d*h) < (1-x)*(1-d*h)**2
        assert (F(".99")-d)*l-30*F("3e-8") > F(".9")
        tests += 1
    return tests


def phase_and_cost():
    ties = images = 0
    for N in (5, 6, 7, 8, 7001, 7002, 10001, 10002):
        for t in (-1, 0, 1):
            for i in range(-18, 19):
                v = 2*i+t
                z = v % (2*N)
                reps = (z, z-2*N) if z == N else (z if z < N else z-2*N,)
                ties += len(reps) == 2
                for a in reps:
                    assert (a-v) % (2*N) == 0 and (a-t) % 2 == 0
                    if N > 7000:
                        assert a == v
                    images += 1
    s = F(1, 2**62)
    w = (s/4)**8
    Q, A, R = 2**17*s, F(28, 251), 8*s
    assert 2*A*Q**17/(1-Q) < F("1e-75")*w
    def cost(j):
        r = (j+2)//2
        growth = sum(comb(r-1, i)*factorial(i)*12**i for i in range(r))
        cube = (r+3)*prod(13*i for i in range(6, r+3))
        marks = growth+cube+10*(j == 8) if j <= 8 else 49**(j+1)
        return F(".26")*(j+2)*marks*(8*j*s)**j
    err = (sum(cost(j)*R**(10-j) for j in (4, 6, 8))+A*Q**10*R**2)/(1-R**2)
    err += 8*12*11*49**11*s**10 + cost(12) + A*Q**14/(1-Q)
    assert 4*err/w < F("4e-10")
    drift = (cost(4)*R**2/(1-R**2)+cost(6)+cost(8)+A*Q**10/(1-Q))
    assert 2*drift/(s/4)**4+8*F("1e-30") < F("1e-18")
    assert F("15.9")/b**2 > 15*(1+3*e)
    assert ties > 0
    return dict(lifts=images, ties=ties)


def error_control():
    # Weighted jets and product versus the first-order contrast.
    q = F(".08")
    p = q+q*q/2
    cost = 3*p+p*p/4+F(".001")
    res = 1/(F(".49")-cost)
    assert res < 5 and F(".49")*res < F("2.5")
    mu = F("2e-11")
    assert 3*F("2.5")*F("2.1")*mu/q**4 < F("8e-6")
    assert 100*F("8e-6") < F(".001")
    assert F(".14")-F(".001") > F(".07")
    assert (F(".14")-F(".07"))*e > F("2.5e-10")
    assert (F("15.9")-15)*F("4e-7") > F("2.5e-10")
    # Omitting the product of the two losses can reverse the answer.
    a = 1-F(1, 1000)
    r = 2*a-1+F(1, 2000000)
    assert r+1-2*a > 0 > r-a*a
    return "PASS"


if __name__ == "__main__":
    print(json.dumps(dict(reference=references(), rescalings=rows(),
                          determinants=determinants(), phase=phase_and_cost(),
                          errors=error_control(), status="PASS"), sort_keys=True, indent=2))
