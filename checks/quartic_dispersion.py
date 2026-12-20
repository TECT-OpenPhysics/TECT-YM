"""Rational controls for the Wilson quartic. No fitted constants or sampled data."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import factorial
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def margins():
    s, radius = Q(1, 2**62), Q(1, 2**17)
    q, a = s/radius, Q(28, 251)
    e2, e4 = Q(1, 2**15), Q(1, 700)
    for power, target in [(2, e2), (4, e4)]:
        assert Q(8, 7)**power < 2 and Q(9, 8)**power < 2
        fourth = a*128*50*5**power*s**2/radius**4
        sixth = a*7**power*64*s**2/(3*radius**6*(1-2*q))
        assert max(fourth, sixth) < target
    # Endpoint stencil, including all its differences from the real clock.
    assert Q(8, 7)**4 < 2 and Q(8, 7)**6 > 2  # no automatic extrapolation
    assert Q(3, 24) == Q(1, 8)
    assert (Q(3, 24))**2*Q(2, 9) < Q(1, 16)**2
    mix = (2*e2/16+e2**2+2*e2/16**2)/(1-2*e2)
    direct = 7*e4/72
    tol = Q(1, 6000)
    assert direct+mix < tol
    fmax = (Q(13, 10)**2/4)*s**2+3*s**4/64
    assert fmax < s**2 and fmax/128 < Q(1, 100000)
    low, high = Q(127, 128), Q(129, 128)
    # Extremal coefficients from the algebraic bounds below.
    min_d = Q(4, 1728)
    max_a = Q(12, 1728)
    min_diff = Q(23, 4)*Q(2, 3)/1728
    assert (min_d-tol)/high-Q(1, 100000) > Q(1, 500)
    assert (max_a+tol)/low < Q(1, 130)
    assert (min_diff-2*tol)/high > Q(1, 600)
    # Physical grid comparison by even Cauchy tail.
    assert Q(1, 15)+2*Q(1, 8192) < Q(1, 8)
    assert Q(1, 4)/(low-Q(1, 4)) < 1
    assert (2*2**6+8) < 12*12
    # Hindered and enhanced directions follow from an affine polynomial
    # in sum(v_i^4). The following polynomial identities are checked
    # at three points for degree <= 2.
    for h in [Q(0), Q(1, 2), Q(1)]:
        slope = 3+4*h+(4*h-3)**2
        assert slope == 16*(h-Q(5, 8))**2+Q(23, 4)
        assert 6+4*h+Q(2, 3)*(4*h-3)**2 == 12-Q(4, 3)*h-Q(32, 3)*h*(1-h)
        assert 3+(3+4*h)/3 == 4+4*h/3
        assert (3*(4+4*h/3)-(6+4*h+Q(2, 3)*(4*h-3)**2)
                == 16*h*(1-2*h/3))
    # Exploratory sufficient sign test for the mixed monomial.
    def mixed(h):
        return 16*h*(1-2*h/3)/1728
    assert mixed(Q(1)) > mixed(Q(1, 12)) > mixed(Q(0)) == 0
    assert (mixed(Q(1, 12))-4*tol)/high-Q(2, 100000) > Q(1, 25000)
    assert mixed(Q(1, 100)) < 4*tol
    assert Q(1, 4)*Q(128, 127)/(1-Q(1, 4)*Q(128, 127)) < 1
    return dict(second=str(e2), fourth=str(e4), rate_error=str(tol),
                magnitude_lower="1/500", magnitude_upper="1/130",
                axis_contrast="1/600", mixed_lower_h_ge_1_12="1/25000")


def hops(i, j, a, b):
    if i == j:
        for k in range(3):
            for sign in (-1, 1):
                yield tuple(Q(sign*(l == k)) for l in range(3)), b if k == i else a
    else:
        for x, y in product((-1, 1), repeat=2):
            yield tuple(Q(x*(l == i)+y*(l == j), 2) for l in range(3)), a+b


def matrix(v, a, b, degree):
    def entry(i, j):
        return sum(weight*sum(x*y for x, y in zip(v, shift))**degree
                   for shift, weight in hops(i, j, a, b)) * (
                       Q((-1)**(degree//2), factorial(degree)))
    return [[entry(i, j) for j in range(3)] for i in range(3)]


def mean(m):
    return sum(map(sum, m))/3


def schur(m2, m4, gap):
    h = mean(m2)
    right = [sum(row)-h for row in m2]
    left = [sum(col)-h for col in zip(*m2)]
    feedback = sum(x*y for x, y in zip(left, right))/(3*gap)
    return mean(m4)+feedback, feedback


def det_coeff(gap, m2, m4, z):
    # Coefficient of t^2 in det(lambda I - B), t = momentum squared.
    # lambda = r + mean(m2)*t + z*t^2. The constant matrix is gap*Q.
    val = 0
    for perm in permutations(range(3)):
        inv = sum(perm[i] > perm[j] for i in range(3) for j in range(i+1, 3))
        p = [1, 0, 0]
        for i, j in enumerate(perm):
            c = [gap*((i == j)-Q(1, 3)), mean(m2)*(i == j)-m2[i][j],
                 z*(i == j)-m4[i][j]]
            p = [sum(p[l]*c[k-l] for l in range(k+1)) for k in range(3)]
        val += (-1)**inv*p[2]
    return val


def stencils():
    count = 0
    # Rational unit vectors via stereographic projection, plus integer rays.
    vectors = {(0, 0, 1), (1, 0, 0), (1, 1, 1), (-1, 1, -1), (1, -1, 0)}
    for i, j in product(range(-2, 3), repeat=2):
        f = 1+i*i+j*j
        vectors.add((Q(2*i, f), Q(2*j, f), Q(2-f, f)))
    for h in [Q(i, 8) for i in range(9)]:
        a, b = h/12, (1-h)/12
        # F=1 for normalized algebra only. The original gap scale is restored below.
        for v in sorted(vectors):
            m0, m2, m4 = [matrix(v, a, b, k) for k in (0, 2, 4)]
            assert all(m0[i][j] == Q(1, 3) for i in range(3)
                       for j in range(3) if i != j)
            u, x = sum(k*k for k in v), sum(k**4 for k in v)
            spread = x-Q(u*u, 3)
            assert spread >= 0 and x <= u*u
            assert mean(m2) == -(4*a/3+b)*u
            z, mix = schur(m2, m4, Q(1))
            assert mean(m4) == (3*u*u+(3+4*h)*x)/1728
            assert mix == (4*h-3)**2*spread/1728
            assert (mix == 0) == (spread == 0 or h == Q(3, 4))
            assert det_coeff(Q(1), m2, m4, z) == 0
            assert det_coeff(Q(1), m2, m4, z+1) == 1
            assert Q(4, 1728)*u*u <= z <= Q(12, 1728)*u*u
            count += 1
    return count


def clock():
    # Reinsert both time-dependent cube weights into an independent
    # stencil and test the perpendicular coupling and fourth projection.
    count = 0
    for x in [Q(0), Q(1, 64), Q(1, 12), Q(1, 9)]:
        o = (1+x)**4*(1+8*x+x*x)/(1-x*x)**3
        b = (1+8*x+26*x**2+36*x**3+26*x**4+8*x**5+x**6)/(1-x*x)**3
        assert o >= b >= 1
        for a, v in product((Q(0), Q(3), Q(7, 9)), ((1, 0, 0), (-1, 1, 1), (1, 2, -3))):
            m2, m4 = [matrix(v, a, b, k) for k in (2, 4)]
            for i in range(3):
                m2[i][i] -= (o-b)*v[i]**2
                m4[i][i] += (o-b)*v[i]**4/12
            u, x4 = sum(i**2 for i in v), sum(i**4 for i in v)
            gap = 12*(a+b)
            direct = (2*a+o)*x4/36+(a+b)*(3*u*u-x4)/144
            mixing = ((a-b)/2-o)**2*(x4-Q(u*u, 3))/(3*gap)
            assert (direct+mixing, mixing) == schur(m2, m4, gap)
            assert det_coeff(gap, m2, m4, direct+mixing) == 0
            count += 1
    return count


def hostile():
    count = 0
    # Independent row and column couplings, including a negative product.
    # These are algebraic controls, not extra Wilson matrices.
    for p, q in product((-1, 0, 1), repeat=2):
        for scale in (Q(1, 2**8), Q(1, 2**120), Q(1, 2**232)):
            v = (1, -1, 0)
            m2 = [[scale*(p*x+q*y-1) for y in v] for x in v]
            m4 = matrix(v, scale/12, Q(0), 4)
            z, mix = schur(m2, m4, scale)
            assert mix == 6*p*q*scale
            assert det_coeff(scale, m2, m4, z) == 0
            if p*q < 0:
                assert det_coeff(scale, m2, m4, z-2*mix) != 0
            for r in (Q(127, 128), Q(1), Q(129, 128)):
                # Exponentiate the energy polynomial back to the normalized rate.
                k2 = -mean(m2)/r
                k4 = -z/r+k2**2/2
                assert r*(-k4+k2**2/2) == z
                assert -z/r != k4
                count += 1
    return count


def grid():
    count = 0
    for n in range(5, 121):
        # The tied shortest representatives differ by a period even for half offsets.
        for j in range(-2*n, 2*n+1):
            r = (j+n) % (2*n)-n
            reps = (-n, n) if r == -n else (r,)
            assert all((l-j) % (2*n) == 0 for l in reps)
            assert sum(l**4 for l in reps) == len(reps)*r**4
            count += 1
        if n >= 15:
            m = (n-1)//2
            assert 2*m < n <= 2*(m+1)
            assert Q(m+2, m+1)**4 < 2
        h = Q(1, n)
        # Polynomial stencil with arbitrary constant, quadratic and sixth terms.
        def e(x):
            return 3+5*x**2-7*x**4+13*x**6
        assert (e(2*h)-4*e(h)+3*e(0))/(12*h**4) == -7+65*h**2
    return count


if __name__ == "__main__":
    print(json.dumps(dict(status="PASS", margins=margins(), hops=stencils(),
                          nonnormal=hostile(), lifts=grid(), clock=clock(),
                          scope="Rational checks only, no measured coefficients"),
                     sort_keys=True, indent=2))
