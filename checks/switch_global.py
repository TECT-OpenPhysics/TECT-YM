"""Exact finite controls for the Wilson global comparison. Standard library."""
from fractions import Fraction as F
from math import comb, factorial
import json


def polynomial(values):
    """Newton interpolation at consecutive nonnegative integers."""
    row = list(values)
    out = [F(0)] * len(row)
    term = [1]
    for k in range(len(out)):
        for j, n in enumerate(term):
            out[j] += F(row[0] * n, factorial(k))
        term = [a - k*b for a, b in zip([0]+term, term+[0])]
        row = [b-a for a, b in zip(row, row[1:])]
    return out


def determinant(a, b, q):
    da, db = (3-q+(q-1)*v for v in (a, b))
    u, v = a*(3-a), b*(3-b)
    l, y, z = da*db, u*db, v*da
    t = (3-a-b)*l+(q-1)*u*v
    return (t**3 - (3*l+(q-1)*(y+z))*t*t +
            (2*q*(y+z)*l+(q*q-2*q)*y*z)*t - q*q*y*z*l)


def bernstein(q):
    # Separate degrees at most six in each loss before division.
    tab = [polynomial(-determinant(a, b, q) for b in range(7))
           for a in range(7)]
    power = [polynomial(row) for row in zip(*tab)]
    assert not any(power[0]) and not any(row[0] for row in power)
    return [sum(power[i+1][j+1]*F(comb(h, i)*comb(k, j),
                                   comb(5, i)*comb(5, j))
                for i in range(h+1) for j in range(k+1))
            for h in range(6) for k in range(6)]


def switch(q):
    return 2*q*q+21*q-27


lo, hi = F("1.1580028089"), F("1.1580028090")
assert F("1.15") < lo < hi < F("1.16") and switch(lo) < 0 < switch(hi)
# In q the degree is at most six. Reduce modulo the exact switch.
zeros, positive = [], []
extra = bernstein(7)
for n, vals in enumerate(zip(*(bernstein(q) for q in range(7)))):
    p = polynomial(vals)
    assert sum(v*7**i for i, v in enumerate(p)) == extra[n]
    for i in range(6, 1, -1):
        p[i-1] -= p[i]*F(21, 2)
        p[i-2] += p[i]*F(27, 2)
    if p[:2] == [0, 0]:
        zeros.append(divmod(n, 6))
    else:
        positive.append(min(p[0]+p[1]*q for q in (lo, hi)))
assert zeros == [(0, 0), (4, 5), (5, 4), (5, 5)]
assert len(positive) == 32 and min(positive) > F(3, 2)
# Rounding the exact switch upward destroys the zero at the origin.
rounded = F("1.15800281")
assert bernstein(rounded)[0] == -3*(rounded-3)**4*switch(rounded) < 0


def slopes(q):
    def series(m):
        p = ((3-m)*(q/3)*(-1)+q-m)
        b = p*(q-m-p)/3
        c = b*(q-m-2*p)/3
        return b, c
    b, c = series(1)
    e, f = series(2)
    assert 4*(e-2*b) == 8*q*(3-q)/27
    assert 2*(f-2*c) == 4*q*q*(3-q)/81


# Identities of degree at most three.
for i in range(4):
    slopes(F(i))
axis = 4*F("1.15")**2*(3-F("1.16"))/81
common = 4*(F("1.15")-1)/48
assert axis > F(1, 10) and common > 0
assert 2/(2-hi) < F(5, 2)
# A two-row trial stays strictly between the roots. The omitted
# transverse entry is covered by the larger of the two departures.
assert 0 < lo-1 < hi-1 < F(33, 200) < F(17, 100)
slack = F(99, 100) - F(33, 200)*(F(29, 5)+F(17, 100))
assert slack > 0 and 4*(F(29, 10)-F(5, 2)) > 1
assert 2*(hi-1) < 1
# If row one is dropped, the one-sided joint gain test fails.
assert max(1-lo, 0) < F(5, 2)
# Propagate both Taylor allowances at the origin and seam.
sq = F("8.54400374531753")
assert sq*sq < 73 < (sq+F(1, 10**14))**2
difference = (263457-30563*(sq+F(1, 10**14)))/1728
assert difference-(2**80+2**96)*F(1, 2**122) > F("1.3464198")

print(json.dumps(dict(plane_zeros=zeros, positive_count=len(positive),
                      rounded_first_negative=True, common_floor=str(common),
                      transverse_floor=str(axis), trial_slack=str(slack),
                      origin_margin_over_t_squared=">1.3464198",
                      scope="Finite algebra only. No explicit global cutoff."),
                 indent=2, sort_keys=True))
