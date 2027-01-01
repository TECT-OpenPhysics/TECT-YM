"""Offline checks of Wilson conventions and previously published coefficients.

Inputs and table oracles are identified in the accompanying comparison.
Only algebra is checked here. No matrix remainder or physical gap is inferred.
"""
from fractions import Fraction as F
from itertools import product
from math import factorial
import json


def characters():
    # I_k after removing (beta/2)^k / k!, series variable beta^2.
    def series(k, n):
        return F(factorial(k), 4**n*factorial(n)*factorial(n+k))
    c = []
    for n in range(4):
        c.append(series(2, n)/4-sum(c[i]*series(1, n-i) for i in range(n)))
    # Langelage, Munster and Philipsen, Eq. (16), spin one half.
    assert c == [F(1, 4), -F(1, 96), F(1, 1536), -F(1, 23040)]
    return c


def motion(c, *, opposite=12, perpendicular=10, conversion=True):
    # Inputs from the disk calculation before identifying s and t.
    # Link weight from the character series, then the two clock insertions.
    link = 2*c[1]/c[0]+c[0]**2+F(3, 24)-4*c[0]**2
    j = link+(-F(16, 3)+4)/16
    disk = (-F(20, 3)+2)/16
    o, a = F(opposite, 16)+disk, F(perpendicular, 16)+disk
    # Coefficients for log T in the basis (A, B, P I), modulo constants.
    leading = (F(2), F(0), F(-1))
    raw = (j+a, o-j, -j)
    # U=(beta/4)^4, z=I_2/I_1. Ratios below use the variable z^2.
    scale = -4*c[1]/c[0] if conversion else F(0)
    return leading, tuple((w+scale*l)/c[0]**2 for w, l in zip(raw, leading))


def axial(data):
    # The equal-angle branch has zero quadratic term in P at these orders.
    # Recover f and g independently from the axial quadratic equation.
    (c, m, d), (dc, dm, dd) = data
    p, dp = -(m+2*c)/3, -(dm+2*dc)/3
    b = -p*(p+m)/(3*c)
    db = -(dp*(p+m)+p*(dp+dm)+3*dc*b)/(3*c)
    return -p-d, -dp-dd, b/8, db/8


def parity():
    # Orthogonality on the full binary twist cube. Summing over both
    # spectator flux components leaves only two twists with zero spectators.
    group = list(product(range(2), repeat=3))
    def chi(e, k):
        return (-1)**sum(i*j for i, j in zip(e, k))
    for e in group:
        for f in group:
            assert sum(chi(e, k)*chi(f, k) for k in group) == len(group)*(e == f)
    for axis in range(3):
        for bit in range(2):
            for k in group:
                got = F(sum(chi(e, k) for e in group if e[axis] == bit), len(group))
                want = F((-1)**(bit*k[axis]), 2) if sum(k) == k[axis] else F(0)
                assert got == want
    # Counterexample to using normalized twist itself as the odd/even ratio.
    total, twist = 5, 3
    assert F(total-twist, total+twist) != F(twist, total)


def check():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    parity()
    c = characters()
    m = motion(c)
    # Published test oracles only. Munster, Eq. (28), then Table 1, SU(2).
    expected = ((2, 0, -1), (7, 11, 1))
    assert m == expected
    table = (F(7, 3), F(22, 3), -F(1, 27), -F(1, 36))
    values = axial(m)
    assert values == table
    assert motion(c, conversion=False) != expected
    assert motion(c, opposite=0, perpendicular=0) != expected
    assert axial(tuple((a, b, F(0)) for a, b, _ in m)) != table
    assert tuple(-z for z in values) != table
    # An isotropic restriction has a kernel even among even bidegrees.
    def invisible(s, t):
        return s**2*t**2*(s**2-t**2)
    assert invisible(1, 1) == 0 and invisible(1, 2) != 0
    return dict(character_odd_terms=list(map(str, c)),
                log_motion_A_B_PI=[list(map(str, r)) for r in m],
                f4_f6_g4_g6=list(map(str, values)), binary_projection=True,
                isotropic_determines_anisotropic=False,
                scope="Algebraic benchmark only. No uniform remainder or continuum inference.")


if __name__ == "__main__":
    print(json.dumps(check(), indent=2, sort_keys=True))
