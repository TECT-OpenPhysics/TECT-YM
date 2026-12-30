"""Finite checks of the simultaneous Wilson coupling limit. Run with assertions."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial
import json

if not __debug__:
    raise RuntimeError("enable assertions")


# Q[Y,Z]/(Y^2,Z^2), masks 0,1,2,3. Build the full characteristic determinant.
def constant(t):
    return (F(t), F(0), F(0), F(0))


def add(*args):
    return tuple(map(sum, zip(*args)))


def mul(a, b):
    c = [F(0)] * 4
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            if not i & j:
                c[i | j] += x * y
    return tuple(c)


def scale(t, a):
    return tuple(t*x for x in a)


def determinant(q, z):
    variables = [constant(0), (0, 1, 0, 0), (0, 0, 1, 0)]
    c = [add(constant(1), scale(F(-1, 2), a)) for a in variables]
    rows = [[add(mul(c[i], c[j]), add(scale(q, variables[i]), scale(-1, z))
                 if i == j else constant(0)) for j in range(3)] for i in range(3)]
    result = constant(0)
    for p in permutations(range(3)):
        inv = sum(x > y for i, x in enumerate(p) for y in p[i+1:])
        prod = constant((-1)**inv)
        for i, j in enumerate(p):
            prod = mul(prod, rows[i][j])
        result = add(result, prod)
    return result


def jet(q):
    z = list(constant(3))
    for i in range(1, 4):
        a = determinant(q, z)[i]
        z[i] = 1
        slope = determinant(q, z)[i]-a
        assert slope == -9
        z[i] = -a/slope
    assert determinant(q, z) == constant(0)
    assert z[1] == z[2] == q/3-1 and 9*z[3] == -2*q*z[1]
    # Independent projection on the two-dimensional orthogonal complement.
    def project(i):
        vec = [(-F(1, 2)+(q-F(3, 2))*(i == j)) for j in range(3)]
        return [a-sum(vec)/3 for a in vec]
    indirect = F(2, 9)*sum(a*b for a, b in zip(project(1), project(2)))
    assert z[3] == F(1, 6)+indirect == 2*q*(3-q)/27
    return 4*z[3]


def bessel(n, t):
    def term(k):
        return (t/2)**(n+2*k)/(factorial(k)*factorial(n+k))
    low = sum(term(k) for k in range(7))
    return low, low+term(7)/(1-(t/2)**2/(8*(n+8)))


def envelope(t):
    i, j, k = [bessel(n, t) for n in (1, 2, 3)]
    v = [(j[b]/i[1-b])**2 for b in (0, 1)]
    w = [k[b]/i[1-b] for b in (0, 1)]
    def d(x):
        return x/(1-x)
    def side(b):
        return 16*(d(v[b])+3*d(v[b]*w[b])-4*d(v[1-b]**2))/t**2
    assert 1-t*t < side(0) <= side(1) < 1+t*t


def bounds():
    m, b, op = F(28, 223), F(1075, 1000), F(174, 100)
    assert op**2 > 3 and F(1, 192)+F(1, 192)**2 < (b-1)**2
    assert F(1, 12)+F(8, 16)/(1-F(1, 256)) < 1
    s = F(1, 10**19)
    assert 2**17*b**9*s < F(1, 2) and 3**9*2**17*s < 1
    ct, cs = 2*10**24, 8*10**33
    assert op*64*m*32*2**68*b**36 < ct
    assert op*64*m*2*2**102*b**54 < cs
    assert (ct+cs)*s**2 < F(1, 10000)
    # |sqrt(1-X)-1| <= 1/383 for |X| <= 1/192.
    assert 1-F(1, 192) >= F(191, 192)**2
    dist = 3*(2*F(1, 383)+F(1, 383)**2)+F(2, 192)
    assert dist < F(3, 100)
    assert F(3, 2)/(F(3, 2)-dist-F(1, 10000)) < F(104, 100)
    factor = 4*192**2*F(104, 100)*2
    assert factor*ct+4 < 10**30 and factor*cs < 3*10**39


def main():
    bounds()
    for n in [2, 4, 8, 16, 32, 64, 128]:
        envelope(F(1, 2**n))
    p = jet(F(2))
    assert p == F(16, 27) and jet(F(0)) == 0
    data = {}
    for r in [F(1, 10**11), F(1, 10**10), F(1, 2), F(1), F(2)]:
        u = r*r
        q = 2/(1+u)
        value = jet(q)
        assert value == p*(1+3*u)/(1+u)**2
        assert value-p == p*u*(1-u)/(1+u)**2
        assert p*(1+u)-value == p*u*u*(3+u)/(1+u)**2 > 0
        # At X=0 and Y,Z binary the active rank-one block has top 3-Y-Z.
        tops = [max(F(3-i), q if i else 0) for i in [0, 1, 1, 2]]
        corner = 4*(tops[3]-tops[1]-tops[2]+tops[0])
        assert (corner == 0) == (r >= 1)
        if r >= 1:
            assert corner < value
        data[str(r)] = {"origin": str(value), "origin_shift": str(value-p),
                        "corner_test": str(corner)}
    lo, hi = [F(data[str(F(1, 10**n))]["origin_shift"]) for n in (11, 10)]
    assert 0 < lo < hi and F(59259, 10**25) < hi < F(59260, 10**25)
    assert F(2, 3) != p and jet(F(3, 2)) == F(2, 3)
    print(json.dumps({"jets": data, "bessel_enclosures": 7, "origin_at_q2": str(p),
                      "scope": "Finite scalar checks, no Wilson graph construction"},
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
