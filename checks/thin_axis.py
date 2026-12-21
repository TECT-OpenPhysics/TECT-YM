"""Wilson two-axis sign. Rational analytic budgets and adverse controls."""
from fractions import Fraction as Q
from itertools import product
from math import isqrt
import json

if not __debug__:
    raise RuntimeError("Assertions required")

CAP = Q(1, 10**5)
D = Q(1, 10**8)
LOW, HIGH = Q(127, 128), Q(129, 128)


def budgets():
    mu = Q(2, 10**11)
    eps = Q(1, 10**75)
    # Reflected coordinates. The quotient on the large half angle
    # and the small-angle difference together cost at most pi^2.
    assert 4*mu/4+8*eps < D
    assert 10*mu/4+12*eps < D
    assert 1-CAP > Q(999, 1000)**2
    assert CAP/(2*(1+Q(999, 1000))**2) < CAP
    # At fixed y the geometric mean has both partials within 2D of 1/2.
    assert (1+4*D)**2*(1-CAP-D) > 1-CAP+D
    assert (1-4*D)**2*(1-CAP+D) < 1-CAP-D
    assert 1+CAP+D < 2
    # Conservative alternative for a ratio near a vanishing large half angle.
    assert (1+4*D)**2*(1-2*D) >= 1+2*D
    assert (1-4*D)**2*(1+2*D) <= 1-2*D
    assert 3*(CAP+10*D) < Q(1, 1000)
    assert 3*D+4*CAP+10*D < Q(1, 1000)
    assert (Q(4, 3)+Q(1, 1000))*CAP < Q(1, 100)
    # The determinant is concave in t. Check both endpoints.
    values = [(t-Q(4, 25))*(1-t-Q(2, 25))-Q(1, 12)
              for t in (Q(1, 3), Q(2, 3))]
    assert min(values) > Q(1, 100)
    # Physical product, including the possible difference of the two prefactors.
    assert 4*(LOW*Q(78, 1000)-(HIGH-LOW)*Q(4, 3)) > HIGH**2/5
    assert 4*(LOW*Q(78, 1000)-30*Q(1, 10**37)*Q(4, 3)) > HIGH**2*Q(29, 100)
    assert 4*(3+3*D+2+3*D) < 30
    # Four disjoint regions after ordering the half-angle squares.
    assert 2+CAP < Q(202, 100)
    assert Q(2, 3)*3+CAP < Q(202, 100)
    assert 1+Q(1, 2)+Q(1, 2) < Q(202, 100)
    assert Q(235, 1000)-Q(14, 10**5)/Q(3, 4) > Q(1, 5)
    assert Q(159, 10)-Q(14, 10**5) > 15
    assert Q(235, 1000)-Q(2, 10**10)/(CAP*Q(1, 2)*Q(3, 4)) > Q(1, 5)
    assert Q(159, 10)-Q(2, 10**10)/(CAP*Q(1, 2)) > 15
    assert Q(235, 1000)-Q(2, 10**10)/(Q(1, 4)*Q(1, 10000)) > Q(1, 5)
    assert Q(159, 10)-Q(2, 10**10)/Q(1, 4) > 15
    assert Q(29, 100) > Q(1, 5)*Q(4, 3)+15*eps
    assert Q(22, 100) > Q(1, 5)
    return dict(determinant_min=str(min(values)), joint_loss_slack="2/25",
                thin_divided_log="29/100", global_alpha="1/5", global_w=15)


def phase():
    # Cosines by Chebyshev recursion with rational half angles.
    checked = zeros = 0
    for a, b in product((Q(1)-Q(1, 10**k) for k in (6, 12, 30)),
                        (Q(0), Q(1, 10**20), Q(1, 4), Q(1, 2))):
        def cosines(x):
            c = [Q(1), x]
            for _ in range(40):
                c.append(2*x*c[-1]-c[-2])
            return c
        cx, cy = cosines(a), cosines(b)
        for i, j in product(range(22), range(22)):
            weight = max(1, Q(max(i, j), 2)**4)
            factor = b if j % 2 else 1
            z = abs(cy[j])
            assert z <= 4*weight*factor
            assert abs(cx[i]-1)*z <= 10*weight*factor*(1-a*a)
            if factor == 0:
                assert z == 0
                zeros += 1
            checked += 1
    return dict(pairs=checked, seam_zeros=zeros)


def root(x):
    a, b = isqrt(x.numerator), isqrt(x.denominator)
    assert a*a == x.numerator and b*b == x.denominator
    return Q(a, b)


def comparisons():
    # Test synthetic increments with a nonzero asymmetric baseline.
    rows = pairs = zeros = 0
    for h, scale, sign in product((Q(51, 100), Q(2, 3), Q(999, 1000), Q(1)),
                                  (6, 12, 40), (-1, 1)):
        c = 1-Q(1, 10**scale)
        x = 1-c*c
        g = 1+sign*D/2
        k = 2*h/3-Q(1, 2)
        w = 1+k*x
        z = 3*g-(1+h/3-Q(1, 1000))*x
        assert (g+(h-1)*x+D*x)*w+2*(g+c-1+D*x) <= z*w
        assert (g+c-1+D*x)*w+2*g-h*x+2*D*x <= z
        rows += 2
        for u, t in product((Q(0), Q(1, 10**30), Q(1, 2), Q(4, 7)),
                            (Q(0), Q(1, 3), Q(1), Q(5), None)):
            a, b = (0, 1) if t is None else (1, t)
            # A rational exact geometric mean via two directed square factors.
            A, B = 1+sign*D/8, 1-sign*D/8
            left, right = A*A, B*B
            assert root(left*right) == A*B
            da = (c-1)+D*x/2
            db = (c-1)-D*x/2
            lb = A*B-x*(Q(1, 2)+Q(1, 10000))
            assert lb > 0 and (left+da)*(right+db) >= lb**2
            cost = (2*a*a+u*a*b+h*b*b)
            assert cost <= (1+h/3-Q(2, 25))*(2*a*a+b*b)
            pairs += 1
            zeros += int(not a or not b or not u)
    assert D > Q(1, 10**40)
    # A fixed perturbation bigger than the gain reverses the test product.
    x = Q(1, 10**40)
    assert (1-x-D)-(1-2*x) < 0 < (1-x)-(1-2*x)
    return dict(axial_rows=rows, joint=pairs, zero_factor=zeros)


def cycles():
    # Two directed cycles vs the geometric symmetrization. At the axis
    # the reciprocal links balance. Off it, the difference is a square.
    matched = strict = 0
    for a, b, c in product((Q(0), Q(2, 3), Q(1), Q(5, 4)), repeat=3):
        for f in (a, a+D):
            g = b
            # Directed square-root weights 12, 21, 23, 32, 13, 31.
            i, j, k, l, m, n = a, b, g, f, c, c
            forward, backward = i*k*n, m*l*j
            diff = forward**2+backward**2-2*(i*j)*(k*l)*(m*n)
            assert diff == (forward-backward)**2
            assert diff >= 0
            if f == a:
                assert diff == 0
                matched += 1
            elif diff > 0:
                strict += 1
    assert matched and strict
    return dict(axis_equal=matched, off_axis_strict=strict)


if __name__ == "__main__":
    print(json.dumps(dict(status="PASS", bounds=budgets(), phase=phase(),
                          comparisons=comparisons(), cycles=cycles()), indent=2, sort_keys=True))
