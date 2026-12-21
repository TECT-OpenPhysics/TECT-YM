"""Exact controls for the Wilson near-seam comparison. Python 3.11+."""
from fractions import Fraction as F
from itertools import product
import json

if not __debug__:
    raise RuntimeError("Assertions required")


def budgets():
    cap = F(1, 10000)
    split = 48000
    mu = F(2, 10**11)
    err = F(1, 1000)
    eps = F(1, split)
    row = mu*(1+eps)/4
    # Absolute error, relative half-step error, diagonal or pair increments.
    assert 8*eps+row < err/5
    assert 8*eps+4*row < err/5
    assert 12*eps+5*row < err
    assert 8*eps+10*row < err
    assert F(256*4, 600) > F(17, 10)
    assert F(17, 10)/(F(17, 10)+F(101, 100)) > F(13, 25)
    assert 2*F(1, 100) * F(142, 100) + 2*cap+10*err/5 < F(34, 1000)
    assert F(1, 25) - F(34, 1000) >= F(6, 1000)
    # Uniform polynomial slack on [0,13/25].
    h = F(13, 25)
    assert 1+F(17, 10)*h+2*h*h < F(5, 2)
    assert 1+F(23, 20)*h+2*h*h < F(22, 10)
    assert 1+F(225, 100)*h+2*h*h < 3
    assert F(3, 20)+F(85, 100)*h-2*h*h > F(1, 20)
    assert F(3, 10) > F(5, 2)*(5*cap+3*err)+err*(1+F(5, 2)*cap)
    assert F(1, 10) > F(22, 10)*3*err+2*err
    assert F(1, 10) > err*(1+F(5, 2))
    assert 1+F(26, 10)+2*h < 5
    assert F(1, 25) > 2*err/5
    assert 1-h > 3*err

    # The odd-period off-grid reference is used only with N >= 100.
    s = F(1, 2**62)
    w = (s/4)**8
    q = s*2**17
    assert 2*F(28, 251)*q**13/(1-q) < w/10**18
    assert F(1, 99)**2 > cap
    assert 100 > 2*(12+1)
    lo, hi = F(127, 128), F(129, 128)
    assert (16-F(5, 10**10)-F(8, 10**18)) > F(159, 10)
    assert (1+3*s*s)/split+2*F(1, 10**37) < F(3, split)
    assert 1-err-(h+err)/100 > F(95, 100)
    assert F(142, 100)**2 > 2
    assert 4*lo*F(7, 20)-36*cap*F(3, split) > F(13, 10)
    assert F(159, 10)/hi**2 > 15 and F(13, 10)/hi**2 > 1
    assert 4*lo*F(6, 1000)-900*F(1, 10**37) > F(2, 100)
    assert F(2, 100)/hi**2 > 8*eps+cap/10
    assert 4*(lo*F(95, 100)-hi*3*F(1, 100)-9*F(1, 10**37)) > F(35, 10)
    assert F(35, 10)/hi**2 > 3 and (80-F(6, 10**10))/hi**2 > 75
    # Global absolute comparison for tiny alpha and the outer part.
    assert F(159, 10)*(1-cap)-F(2, 10**10)*(split+1) > 9
    assert F(235, 1000)*(1-cap) > F(1, 10)
    outer = F(235, 1000)/4-F(2, 10**10)/cap
    assert outer > F(1, 20) and F(159, 40)-F(2, 10**10) > 2
    return dict(inner_radius_squared=str(cap), shared_split=split,
                outer_alpha="1/20", inner_alpha="1/10",
                crossing_linear=3, auxiliary_tail_over_w="1e-18")


def matrix(h, p, q, sign, axis=False, cross=False):
    # Coordinates are exact square roots of the two squared departures.
    a, b = p, q
    p, q = a*a, b*b
    r = p+q
    u = [a, 1 if axis else b, 1]
    phases = [1-p, 0 if axis else 1-q, 0]
    t = sum(phases)
    result = [[u[i]*u[j]+(i == j)*h*(2*phases[i]-t)
               for j in range(3)] for i in range(3)]
    e = h/1000
    for i, j in product(range(3), repeat=2):
        if i == j:
            if cross:
                result[i][j] -= e*r
            elif axis:
                result[i][j] += e if i == 0 else e*(p-1)
            else:
                result[i][j] += e*(1-r) if i == 2 else -e
        elif axis and {i, j} == {1, 2}:
            result[i][j] += e*(p-1)
        else:
            result[i][j] += sign*e*u[i]*u[j]
    return result


def trial():
    def compare(m, v, target, sense):
        for i, row in enumerate(m):
            residual = sum(x*y for x, y in zip(row, v))-target*v[i]
            assert sense*residual >= 0, (v, target, i)
    hs = [F(1, 10**80), F(1, 10**9), F(1, 10), F(49, 100),
          F(1, 2), F(1, 2)+F(1, 10**25), F(13, 25)]
    grid = [F(i, 1000) for i in range(11)]+[F(1, 10**35)]
    count = axial = cone = zero = 0
    for a, b in product(grid, repeat=2):
        r = a*a+b*b
        if r > F(1, 10000):
            continue
        for h in hs:
            lower = 1+F(17, 10)*h+2*h*h
            upper = 1+F(23, 20)*h+2*h*h
            m = upper+F(11, 10)*h
            c = 1-2*h+h/1000
            goal = c+(m+F(7, 20)*h)*r
            mat = matrix(h, a, b, -1)
            v = [lower*a, lower*b, 1]
            compare(mat, v, goal, 1)
            # Make the graph nonsymmetric with individual positive changes.
            mat[0][2] += h*a/1500
            mat[2][1] += h*b/1700
            compare(mat, v, goal, 1)
            count += 1
            zero += not a or not b
            for step in (a, b):
                z = matrix(h, step, 0, 1, axis=True)
                target = 2-h-2*h/1000+m*step**2
                vec = [upper*step, 1, 1]
                compare(z, vec, target, -1)
                z[0][2] -= h*step/1300
                compare(z, vec, target, -1)
                if not step:
                    assert z[0][0] < target
                axial += 1
        # Pythagorean test at a triple crossing.
        if r:
            from math import isqrt
            i, j = isqrt(r.numerator), isqrt(r.denominator)
            if i*i == r.numerator and j*j == r.denominator:
                radius = F(i, j)
                compare(matrix(F(1, 2), a, b, -1, cross=True),
                        [a/radius, b/radius, 1], F(95, 100)*radius, 1)
                cone += 1
    assert count > 600 and axial == 2*count and cone and zero
    return dict(joint=count, axial=axial, zero_component=zero, cone=cone)


def lifts():
    # With doubled coordinates n, grid phases have residue n*k mod 2N.
    counts = [0, 0, 0]
    for n in (5, 6, 7, 8, 99, 100, 101):
        for v in range(-n, n+1):
            for k in range(n):
                assert (v*k) % (2*n) == ((v+2*n)*k) % (2*n)
                counts[0] += 1
                if abs(v) == n:
                    assert (v*k) % (2*n) == (-v*k) % (2*n)
                    counts[1+n % 2] += 1
    assert all(counts)
    return dict(residues=counts[0], integer_ties=counts[1],
                half_integer_ties=counts[2])


def main():
    print(json.dumps(dict(scope="Finite scalar, phase and comparison tests",
                          status="PASS", bounds=budgets(), phases=lifts(),
                          trials=trial()), sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
