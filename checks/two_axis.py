"""Finite controls for the perpendicular Wilson momentum comparison.

Run with Python 3.12 and assertions enabled. All tests use integers or
fractions. The exact eigenvalue enclosures concern the reference matrix.
"""
import json
from fractions import Fraction as F
from itertools import product
from math import comb


def top(i, j, m, n):
    """Bound f for X=i/n, Y=j/n, h=m/(2n) by the strict PSD threshold.

    In n^2 units the diagonal terms are m*i, m*j, 0 and the squared
    coordinates of the rank-one vector are n*(n-i), n*(n-j), n*n.
    Sylvester tests use integer leading minors even at seam poles.
    """
    scale = 1 << 48
    a, b, c = [n*(n-k)*scale for k in (i, j, 0)]
    lo, hi = 0, 6*n*n*scale
    while hi-lo > 1:
        z = (lo+hi)//2
        u, v = z-m*i*scale, z-m*j*scale
        minor = (u-a)*v-u*b
        if u-a > 0 and minor > 0 and minor*z-u*v*c > 0:
            hi = z
        else:
            lo = z
    return F(lo, n*n*scale), F(hi, n*n*scale)


def roots(n=10):
    data = {}
    strict = negative_label = count_seam = 0
    for m, i, j in product(range(2*n+1), range(n+1), range(n+1)):
        x, y, h = F(i, n), F(j, n), F(m, 2*n)
        lo, hi = data[m, i, j] = top(i, j, m, n)
        assert lo <= 3 and hi > 3-x-y
        if i*j == 0:
            continue
        a, b = data[m, i, 0], data[m, 0, j]
        lower = lo-a[1]-b[1]+3
        upper = hi-a[0]-b[0]+3
        target = h*x*y*(2-x-y)/20
        assert upper >= target
        if target > 0:
            assert lower > target
            strict += 1
        if i == j == n:
            assert lo <= max(1, 2*h) < hi
            assert lower <= max(0, 2*h-1) <= upper
            assert a[0] <= 2 < a[1] and b[0] <= 2 < b[1]
            count_seam += 1
            # Continuing the isolated third coordinate misses the top.
            if lo > 1:
                negative_label += 1
    assert negative_label == n and count_seam == 2*n+1
    return dict(enclosures=len(data), strict=strict, seams=count_seam,
                wrong_label=negative_label, denominator=n)


def phase():
    rows = 0
    # Exact half-angle cosines, including both representatives and
    # sign changes under reciprocal translations.
    values = (F(0), F(3, 5), F(4, 5), F(1))
    for x, y, sign, other in product(values, values, (-1, 1), (-1, 1)):
        c = (x, y, F(1))
        signs = (sign, other, 1)
        z = [1-v*v for v in c]
        total = sum(z)
        d = [2*u*v for u, v in zip(c, signs)]
        alpha, beta8, w = F(2, 7), F(3, 11), F(1, 13)
        scale = alpha+beta8+8*w

        def cube(i, j):
            return d[i]*d[j]-2*(i == j)

        for i, j in product(range(3), repeat=2):
            shared = d[i]*d[j] if i != j else sum(
                2*(2*c[k]**2-1) for k in range(3) if k != i)
            box = sum(cube(i, k)*cube(k, j) for k in range(3))-10*(i == j)
            actual = alpha*shared+beta8*cube(i, j)+w*box
            check = 4*(scale-4*w*total)*c[i]*c[j]
            if i == j:
                check += 4*alpha*(2*z[i]-total)-2*beta8-6*w
            assert actual == signs[i]*signs[j]*check
            rows += 1
    return rows


def bounds():
    s, amax = F(1, 2**62), F(13, 10)**2*F(1, 2**124)/48
    beta = s**4/256
    w, lmax = beta**2, amax+beta+8*beta**2
    assert beta < F(1, 10**76) and lmax < F(1, 10**37)
    assert 1-5*s*s/12 > F(99, 100)
    eps = 100*beta/99
    assert eps < F(1, 10**75)
    assert 2*(5*s*s/12+8*beta)+(5*s*s/12+8*beta)**2 < 3*s*s
    delta = F(2, 10**11)
    q, A = s*2**17, F(28, 251)
    endpoint = F(0)
    for n in (12, 14):
        sets = sum(F(12*comb(11*m+1, m-1), 11*m+1)*comb(n-1, m-1)
                   for m in range(1, n+1))
        endpoint += n*n*(n-10)*sets*(n-1)**4*s**(n-2)/w
    tail = A*15**4*q**14/(1-2*q)/w
    clock = 32*A*sum((2*i+1)**4*q**(2*i) for i in range(2, 7))*600/s**2
    assert endpoint < F(682, 10**14) and tail < F(17, 10**33)
    assert clock < F(186, 10**13) and max(endpoint+tail, clock) < delta
    assert A*q*q/(1-q) < F(1, 10**27)
    rho = F(2, 10**27)
    assert (12+delta)*lmax < rho/2
    assert F(7, 135) > F(1, 20)
    radius = F(49, 100)
    assert F(3, 15)+F(1, 900) < F(4, 15)
    assert 24*F(16, 15)**2 < 28 and 3*F(16, 15)**4 < 4
    assert radius-F(4, 15)-28*eps-delta/2 > F(1, 5)
    assert 3*radius**2*25 < 19 and 6*radius**2*125 < 181
    assert 3+3*radius**2*5 < 7
    e1 = 38*delta+4*eps*181*(3*28+28**2//2)
    assert e1-38*delta < F(1, 10**65)
    assert 4*57+4*28+e1 < 400
    # For the bound on z use w <= eps*L, S <= L.
    assert 4*7+4*28*eps+e1 < 30
    e_log = ((400*58*lmax+16*49*(2*lmax+3*s*s))/(2*(1-rho)**2)
             + 2*31**3*3*lmax)
    e2 = F(8, 10**10)
    assert e_log < F(1, 10**28) and e1/(1-rho)+e_log < e2
    assert F(1, 5)/(1+rho) > F(19, 100)
    assert 32/(1+rho)-16/(1-rho)**2 > F(159, 10)
    assert 16**4*100*e2 < F(6, 1000) and 4*e2 < F(4, 10**9)
    assert F(19, 100)-F(6, 1000) > F(18, 100)
    assert 1000*eps < F(1, 100)
    assert F(159, 10)-F(6, 1000)*1001 > 9
    # Ordered-root bound using only the normal reference.
    w_over_s = 100*eps
    eta = F(7, 4)*delta+96*w_over_s
    cost = 4*(5*eta/(1-rho)+2*14**2*100*lmax)+16*w_over_s
    assert 12+5*eta < 13 and cost < F(1, 10**9)
    assert 4*F(2, 10**9)/(1+rho) > cost
    assert F(19, 100)*F(3, 10**8) > F(4, 10**9)
    assert F(1, 4*2800**2) >= F(3, 10**8)
    # Four-value logarithm at rho=1. Wrong corrections change the margin.
    for x, y in product((F(1, 10**9), F(1, 2), F(1)), repeat=2):
        def contrast(k):
            def g(z):
                return -16*z*(3-z)-8*k*(3-z)**2
            return (g(x+y)-g(x)-g(y)+g(0))/(x*y)
        assert [contrast(k) for k in range(3)] == [32, 16, 0]
    return dict(jet=str(e2), relative=str(16**4*100*e2),
                crossing_ceiling="1/1000000000", period=2800)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps(dict(status="PASS", roots=roots(), phase_entries=phase(),
                          budgets=bounds(), scope="Finite controls only"),
                     sort_keys=True, indent=2))
