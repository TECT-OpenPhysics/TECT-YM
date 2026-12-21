"""Independent finite controls for the two-axis audit. Python 3.12."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
import json


def lifts():
    # Doubled center coordinates. Check ties in every axis, both seam
    # representatives, reflections and translations by a reciprocal period.
    ties = [0, 0]
    tests = 0
    for n in range(5, 13):
        for i, j, axis, corner in product(range(3), range(3), range(3), range(n)):
            oi, oj = int(i != axis), int(j != axis)
            raw = 2*corner+oj-oi
            d = raw % (2*n)
            options = [u for u in (d, d-2*n) if abs(u) <= n]
            reflected = [u for u in range(-n, n+1) if (u+raw) % (2*n) == 0]
            assert sorted(-u for u in options) == reflected
            if len(options) == 2:
                ties[n % 2] += 1
                assert d == n and (oi != oj) == bool(n % 2)
                assert sum(options) == 0
            for k in range(n):
                phase = (k*raw) % (2*n)
                for u in options:
                    assert (k*u) % (2*n) == phase
                    assert ((k+n)*u-phase) % (2*n) == n*(oi != oj)
                    assert (-k*u+phase) % (2*n) == 0
                    if 2*k == n and oi != oj:
                        assert (k*u+k*u) % (2*n) == n
                tests += 1
        # Telescoping sign conjugation in every characteristic monomial.
        for i, j, k, shift in product(range(3), range(3), range(3), range(8)):
            signs = [(-1)**sum((shift >> a) & 1 for a in range(3) if a != b)
                     for b in range(3)]
            assert (signs[i]*signs[j])*(signs[j]*signs[k])*(signs[k]*signs[i]) == 1
    assert all(ties)
    return dict(residues=tests, tied_even=ties[0], tied_odd=ties[1])


def sqrt_upper(a):
    i, j = isqrt(a.numerator), isqrt(a.denominator)
    if i*i == a.numerator and j*j == a.denominator:
        return Q(i, j)
    n = 1 << 90
    z = isqrt(a.numerator*n*n//a.denominator)
    assert Q(z, n)**2 <= a < Q(z+1, n)**2
    return Q(z+1, n)


def axis(x, h):
    b = 3+(2*h-1)*x
    return (b+sqrt_upper(b*b-16*h*x))/2


def secular():
    # An upper enclosure of the trial point still falls below the top.
    # Test the determinant directly without a numerical eigensolver.
    grid = [Q(i, 8) for i in range(1, 9)] + [Q(1, 10**7), 1-Q(1, 10**7)]
    fractions = [Q(i, 16) for i in range(1, 17)] + [Q(1, 2)-Q(1, 10**10),
                 Q(1, 2)+Q(1, 10**10), Q(1, 10**7)]
    pole = negative = seam = 0
    for x, y, h in product(grid, grid, fractions):
        a, b = axis(x, h), axis(y, h)
        if x == y == 1:
            assert a == b == 2
            assert max(1, 2*h)-a-b+3 == max(0, 2*h-1)
            seam += 1
            continue
        z = a+b-3+h*x*y*(2-x-y)/17
        u, v = z-2*h*x, z-2*h*y
        # det(zI-2hZ-cc^t)
        det = u*v*(z-1)-(1-x)*v*z-(1-y)*u*z
        if min(u, v) <= 0:
            pole += 1
        else:
            assert det < 0, (x, y, h)
            negative += 1
    assert pole and negative and seam
    return dict(at_or_below_pole=pole, negative_determinants=negative, seam=seam)


def triangular():
    # Real upper triangular B in a Schur basis, with known diagonal.
    # Lower E determines the Hermitian comparison entries.
    cases = equal = 0
    for diag, low, high in product(product((-1, 0, 1), repeat=3), repeat=3):
        a, b, c = (sum(v*v for v in row) for row in (diag, low, high))
        assert a+2*b <= 2*(a+b+c)
        equal += int(a+2*b == 2*(a+b+c) and b > 0)
        cases += 1
    assert equal > 0
    # Two simple real eigenvalues of a nonsymmetric block with off-diagonal
    # entries 4 and 1. The symmetric part would return 5/2 in place of 2.
    assert 2**2 == 4 and (Q(5, 2))**2 != 4
    return dict(cases=cases, sharp_matrix_norm=equal)


def budgets():
    b = Q(106, 1000)
    # Since k! >= 2^(k-1), sum of positive exponential terms is at most 2/19.
    assert Q(2, 19) < b
    g = Q(49, 100)
    mu, eps, dr = Q(2, 10**11), Q(1, 10**75), Q(2, 10**27)
    lm, s = Q(1, 10**37), Q(1, 2**62)
    assert 3*b+b*b/4 < Q(321, 1000)
    assert 4*(2+b)*(3+2*b+b*b/4) < 28
    scale = Q(212, 100)
    assert 3*Q(221, 200)**4 < scale**2
    assert g-Q(321, 1000)-28*eps-scale*mu/4 > Q(1, 6)
    assert g*6 < 3 and 3*g*36 < 53
    local = 3*scale*mu+4*53*3*28*eps
    assert Q(245, 100)**2 > 6
    whole = Q(245, 100)*mu+128*eps/(1-8*eps)
    assert max(local, whole) < Q(1, 10**9)
    assert 4*(3+g)+16*eps*Q(2106, 1000)*Q(3106, 1000)+local < 16
    assert 4*9+16*Q(2106, 1000)*Q(3106, 1000)+local < 200
    tail = ((200*29*lm+16*Q(3106, 1000)**2*(2*lm+3*s*s))/(2*(1-dr)**2)
            + 2*17**3*3*lm)
    assert tail < Q(1, 10**29)
    assert local/(1-dr)+tail < Q(13, 10**11)
    assert whole/(1-dr)+tail < Q(5, 10**11)
    err, mixed = Q(2, 10**10), Q(14, 10**5)
    assert 100*10**4*Q(13, 10**11) < mixed < Q(6, 1000)
    # Recalculate the original jet and homotopy margins independently.
    assert g-Q(4, 15)-28*eps-mu/2 > Q(1, 5)
    assert 3*g*g*25 < 19 and 6*g*g*125 < 181
    prior = 38*mu+4*eps*181*(3*28+28**2//2)
    old_tail = ((400*58*lm+16*49*(2*lm+3*s*s))/(2*(1-dr)**2)
                + 2*31**3*3*lm)
    assert prior/(1-dr)+old_tail < Q(8, 10**10)
    assert 100*16**4*Q(8, 10**10) < Q(6, 1000)
    assert 4*(5*(Q(7, 4)*mu+9600*eps)/(1-dr)+2*14**2*100*lm)+1590*eps < Q(1, 10**9)
    shared, cube = Q(235, 1000), Q(159, 10)
    assert 4/(17*(1+dr)) > shared and 16*(1-(dr/(1-dr))**2) > cube
    assert shared-mixed > Q(234, 1000) > Q(18, 100)
    assert cube-mixed*48001 > 9 and 48000*eps < Q(1, 100)
    threshold = Q(87, 10**11)
    assert min(shared, cube/2)*threshold > err
    assert Q(24, 25*33000**2) > threshold
    assert Q(1, 4*2800**2) > Q(3, 10**8) > threshold
    assert 8*Q(26, 10**12)/(1+dr) > err
    assert 4*eps+mu/4 < Q(501, 10**14)
    assert Q(2, 9)*(Q(1, 3)-Q(1, 17))-Q(1, 17) == Q(1, 459)
    for r, x, y in product((1/(1-dr), Q(1), 1/(1+dr)),
                            (Q(1, 10**12), Q(1)), (Q(1, 2), Q(1))):
        def delta(n):
            def g0(t):
                return -16*r*t*(3-t)-8*n*r*r*(3-t)**2
            return (g0(x+y)-g0(x)-g0(y)+g0(0))/(x*y)
        assert delta(1) == 16*(1-(r-1)**2) and delta(0) > 31 and delta(2) < 1
    return dict(period=33000, threshold=str(threshold), absolute=str(err),
                mixed=str(mixed), seam_radius=str(Q(501, 10**14)))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps(dict(status="PASS", lifts=lifts(), trial=secular(),
                          schur=triangular(), budgets=budgets(),
                          scope="Finite controls for an internal analytic audit"),
                     sort_keys=True, indent=2))
