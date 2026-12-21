"""Finite controls for the three-axis Wilson sign. Python 3.11+."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations, product
import json

if not __debug__:
    raise RuntimeError("Assertions required")

D, TINY = F(1, 10**5), F(1, 10**8)
LIM = F(53, 100)
LO, HI = F(127, 128), F(129, 128)
I = range(3)


def budgets():
    # Polynomial coefficients after factoring h, in ascending order.
    lo = (F("1.70001")-F("1.999")+2*D,
          F("2.2")-F("1.999")*F("1.70001")-D**2,
          -F("1.999")*F("2.2"))
    hi = (2*F("1.199")-F("2.001")-4*D,
          F("4.4")-F("2.001")*F("1.199")-2*D**2,
          -F("2.001")*F("2.2"))
    assert lo[0] < -F(".29") and max(lo[1:]) < 0
    assert hi[2] < 0 and min(hi[0], sum(t*LIM**i for i, t in enumerate(hi))) > F(".20")
    assert 2*D+(F("3.7")+F("2.2")*LIM)*2*TINY < (1-3*TINY)/1000
    assert 20*D < F(1, 3)-F(".3")
    assert F("15.9")*LO/HI**3 > 14 > 4*3
    assert (F("1.3")-D)*F(".99")**2 > 2*HI*30*3*TINY
    assert LO**2/2 > HI*9*3*TINY*2*TINY
    assert 2*F(1, 9)*(F(1, 3)-F(2, 24)) > F(1, 24)
    b, mu, eps = F(".106"), F(2, 10**11), F(1, 10**75)
    assert 4*(3+b)*(3+2*b+b*b/4) < 41
    assert F(".49")-3*b-b*b/4-41*eps-F("2.12")*mu/4 > F(1, 6)
    assert 3*F("1.105")**4 < F("2.12")**2
    assert F("6.36")*mu+4*53*4*41*eps < 2*F(1, 10**10)
    assert 10000*F(22, 7)**4*2*F(1, 10**10) < F(".0002")
    assert 16*TINY+5*mu*(1+TINY)/4 < D
    assert 3*(6*F(1, 10**6)+6*TINY) < F(".0001")
    assert min((t-F(".18"))*(F(".91")-t)-F(1, 12)
               for t in (F(1, 3), F(2, 3))) == F(229, 45000)
    assert F(".088")/HI-F(4, 3)*30*F(1, 10**37)/LO**2 > F(".085")
    return dict(lower=[str(t) for t in lo], upper=[str(t) for t in hi])


def coverage():
    pts = [F(t) for t in ("0", "1e-17", "1e-8", "1e-6", "1.1e-6", ".27",
                          ".4", ".41", ".67", ".91", ".999", ".99999999",
                          ".999999999", "1")]
    hits = Counter()
    for x, y, z in combinations_with_replacement(pts, 3):
        t = x+y+z
        a = x*y+y*z+z*x
        q = x*y*(2-x-y)+y*z*(2-y-z)+z*x*(2-z-x)
        assert q == sum(u*(1-u)*(t-u) for u in (x, y, z))
        assert t*t-x*x-y*y-z*z == 2*a
        for u in (x, y, z):
            assert q <= 2*(t-u)
        for h in (TINY, F(".5"), LIM, F(".5301"), 1-TINY):
            if x == 0:
                key = "plane" if a else "axis"
            elif z <= F(".4") or y <= 100*TINY:
                if 3-t-2*h*z >= F(".98"):
                    assert q >= F(".999")*a
                    key = "central"
                else:
                    assert y <= 100*TINY and z >= F(2, 3) and h >= F(".5")
                    assert a <= 2*(x+y)
                    key = "thin"
            elif q >= TINY:
                assert min(F(".16")*q, F("11.9")*a) > 4*TINY/100
                key = "absolute"
            else:
                assert a > F(".95") and 2-y-z < 2*TINY
                assert min(x, 1-x) < 3*TINY
                assert F("11.9")*a > 4*TINY*(1+1/TINY)/100
                key = ("double" if x < F(".5") else "triple")
                key += "_small_h" if h <= LIM else "_large_h"
            hits[key] += 1
    assert len(hits) == 9
    return dict(hits)


def determinant(m):
    return sum((1 if (j-i) % 3 == 1 else -1)*m[0][i]*m[1][j]*m[2][k]
               for i, j, k in permutations(I))


def stencils():
    count = ties = zeros = 0
    for c in product((F(0), F(1, 10000), F(3, 5), F(1)), repeat=3):
        x = [1-v*v for v in c]
        t = sum(x)
        u = [[4*c[i]*c[j]-2*(i == j) for j in I] for i in I]
        for i, j in product(I, repeat=2):
            box = sum(u[i][k]*u[k][j] for k in I)-10*(i == j)
            assert box == 4*(8-4*t)*c[i]*c[j]-6*(i == j)
            if i != j and not c[i]*c[j]:
                assert box == u[i][j] == 0
                zeros += 1
        for h in (TINY, F(1, 2), LIM, 1-TINY):
            # Reference after adding hT. Check poles too, without division.
            poles = [2*h*v for v in x]
            for z in poles+[F(0), F(2), F(3)]:
                f = [z-p for p in poles]
                m = [[(i == j)*f[i]-c[i]*c[j] for j in I] for i in I]
                assert determinant(m) == (f[0]*f[1]*f[2] -
                                          sum(c[i]**2*f[i-1]*f[i-2] for i in I))
                count += 1
            if all(v == 0 for v in c) or (h == F(1, 2) and sorted(c) == [0, 0, 1]):
                assert all(poles[i]+c[i]**2 == poles[0]+c[0]**2 for i in I)
                ties += 1
    assert ties and zeros
    return dict(samples=count, triple_ties=ties, missing_links=zeros)


def phases():
    tests = ties = 0
    for n in (5, 6, 7, 8, 101, 102):
        for i, j, axis in product(I, repeat=3):
            for delta in range(-n, n+1):
                twice = 2*delta+(axis == i)-(axis == j)
                lift = (twice+n) % (2*n)-n
                assert (twice-lift) % (2*n) == 0
                assert (-1)**(abs(lift) % 2) == (-1)**((axis != i)+(axis != j))
                if abs(lift) == n:
                    assert (twice+lift) % (2*n) == 0
                    ties += 1
                tests += 1
    assert ties
    return dict(residues=tests, tied_lifts=ties)


if __name__ == "__main__":
    print(json.dumps(dict(status="PASS", budgets=budgets(), coverage=coverage(),
                          phases=phases(), stencils=stencils()), indent=2, sort_keys=True))
