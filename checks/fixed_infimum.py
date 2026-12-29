"""Rational checks of the fixed-coupling comparison and small grids."""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
import json

ONE = F(1)
BITS = 88
D = 1 << BITS


def bounds():
    k, p = F(63, 64), F(16, 27)
    rho, l = F(1, 32), F(1, 64)
    eta, delta = F(235, 10**22), F(24, 10**21)
    assert F(600, 256)/10**20 < eta
    assert F(1, 10**14)+4*eta < F(11, 10**15)
    assert eta/(1-F(11, 10**15)) < delta
    assert (F(6, 5)-F(1016, 1000))**2 > rho and F(1016, 1000)**2 > 1+rho
    assert F(98, 100)**2 < 1-rho
    assert 3*rho*(1+F(1016, 1000))/F(198, 100) < F(1, 10)
    q = F(18000, 2**62)*F(6, 5)**9
    C = F(9, 10)*64*18000**6*F(6, 5)**54/2**124/(1-q)
    assert q < F(3, 10**14) and C < F(2, 10**6)
    assert (1+rho)*(F(301, 100)+4*F(52, 1000)*(3+5*rho))+C < 5
    assert F(1, 10)+15*delta < F(11, 100)
    assert 3*15/F(89, 100) < 100
    assert 3*6/F(89, 100) < 24 and q < F(1, 2**10)
    assert 4*2*64**2*24*C*delta < 1
    err = 100*delta
    assert 8*err/l**2+4*eta+2*(F(11, 10**15)+eta) < F(1, 10**12)
    # Log derivatives of the leading mixed kernel.
    low = k*(4*k-1)/9
    high = (4-k)/(9*k*k)
    assert low > F(32, 100) and high < F(35, 100)
    upper = (1+high)/(8*k)+(12+18*high)/(27*k*k)-(2+3*low)/3
    lower = (1+low)/8+(12+18*low)*k/27-(2+3*high)/(3*k)
    assert upper < -F(12, 100) and lower > -F(22, 100)
    assert p*k**3 > F(565, 1000) and p/k**5 < F(642, 1000)
    slope_error = 20*(2*err/l**3+err/l**2+eta+F(11, 10**15))
    assert slope_error < F(1, 10**9)
    assert -upper*p*k**3-slope_error > F(6, 100)
    assert -lower*p/k**5+slope_error < F(15, 100)
    assert (F(1, 2)-upper)*p*k**3/2-slope_error > F(17, 100)
    assert (F(1, 2)/k-lower)*p/k**5/2+slope_error < F(24, 100)
    assert p*(1+F(3, 32))*F(999, 1000)-132005*eta*10**12 > F(644, 1000)
    assert p+F(1, 10**12)+F(9, 1000) < F(602, 1000)
    for H in (2, 255):
        assert (F(11, 10**15)+eta*H) < F(1, 10**12)
        assert 132002*eta*H < F(1, 10**12)
    assert p/96-F(6, 1000) > 64*F(4, 10**12)
    assert p/8-F(7, 100) > 64*F(4, 10**12)
    assert F(48, 100)*10/256**2 < F(6, 1000)/64
    assert F(7, 100)*4*5**2 > 5 and F(6, 1000)*4*15**2 > 5
    assert F(1, 255) > F(1, 10**12) and p+F(5, 26**2) < F(602, 1000)
    assert F(8, 2000)/255**2 > F(2, 10**12)
    assert F(8, 2000)/256**2 > F(1, 2**256)
    # Omitting the varying denominator reverses the common slope.
    assert -F(16, 81)+p/2 == F(8, 81)
    # An amplitude bound for a quotient misses rapid local variation.
    w = F(1, 10**18)
    assert F(15, 100)*w*w < w*w*w/(w*w+w*w)


def atan_bounds(n):
    a = [F((-1)**j, (2*j+1)*n**(2*j+1)) for j in range(28)]
    return sum(a), sum(a[:-1])


def pi_bounds():
    a, b = atan_bounds(5)
    c, d = atan_bounds(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    assert 3 < lo < hi and hi**2 < 10 and hi-lo < F(1, D)
    return lo, hi


PI = pi_bounds()


def cosine(j, n):
    if j == 0:
        return D, D
    if 2*j == n:
        return 0, 0
    # Evaluate cos at a rational approximation and pay the input error.
    a = PI[0]*j/n
    t = F(int(a*D), D)
    e = PI[1]*j/n-t
    p = sum((-1)**i*t**(2*i)/factorial(2*i) for i in range(16))
    u, v = p-e, p+e+t**32/factorial(32)
    lo, hi = int(u*D), int(v*D)+1
    assert 0 < lo <= hi <= D and hi-lo <= 4
    return lo, hi


def root(x, y, z):
    # Inputs are cosines in units 1/D. Return floor(D*r).
    a, b, c = x*x, y*y, z*z
    if not a*b*c:
        return 0
    S, R = a+b+c, 4*a*b*c
    lo, hi = 0, D+1
    while hi-lo > 1:
        m = (lo+hi)//2
        if m*m*D**2*(S+m*D) <= R:
            lo = m
        else:
            hi = m
    assert lo*lo*D**2*(S+lo*D) <= R < hi*hi*D**2*(S+hi*D)
    return lo


def grid(n):
    cos = [cosine(j, n) for j in range(min(n//2, 14)+1)]

    @lru_cache(None)
    def band(i, j, k):
        a, b, c = cos[i], cos[j], cos[k]
        return root(a[0], b[0], c[0]), root(a[1], b[1], c[1])+1

    def ratio(i, j, k, upper):
        # Worst signs in the rectangular difference.
        h, l = int(upper), int(not upper)
        num = band(i, j, k)[h]+band(i, 0, 0)[h]-band(i, j, 0)[l]-band(i, 0, k)[l]
        den = cos[i][l]*(D**2-cos[j][h]**2)*(D**2-cos[k][h]**2)
        assert num > 0 and den > 0
        return F(4*num*D**4, den)

    E = F(1, 10**12)
    candidate = (1+E)*ratio(0, 1, 1, True)+E
    assert candidate < min(ONE, F(16, 27)+F(5, n*n))
    if n >= 26:
        assert candidate < F(602, 1000)
    total = 0
    for i in range(min(4, (n-1)//2)+1):
        for j in range(1, len(cos)):
            for k in range(j, len(cos)):
                if (i, j, k) == (0, 1, 1):
                    continue
                val = (1-E)*ratio(i, j, k, False)-E
                assert val > candidate+F(1, 25*n*n), (n, i, j, k)
                total += 1
    return total


if __name__ == '__main__':
    bounds()
    counts = [grid(n) for n in range(6, 256)]
    print(json.dumps(dict(status='PASS', periods=len(counts), bits=BITS,
                          retained_competitors=sum(counts), candidates=len(counts),
                          scope='Rational leading enclosures with analytic Wilson allowances'),
                     indent=2, sort_keys=True))
