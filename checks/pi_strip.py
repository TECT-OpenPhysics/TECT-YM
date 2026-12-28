"""Rational controls for a strip next to the common pi plane."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import isqrt, lcm
import json

DEN = 1 << 260
ONE = F(1)


def radical(x):
    return F(isqrt((x.numerator * DEN**2) // x.denominator), DEN)


def upper(matrix):
    # Enclose the largest of all three roots using the seven principal minors.
    a, d, e = matrix[0]
    _, b, f = matrix[1]
    _, _, c = matrix[2]
    unit = lcm(*(t.denominator for t in (a, b, c, d, e, f)))
    a, b, c, d, e, f = (int(t * unit) * DEN for t in (a, b, c, d, e, f))
    dd, ee, ff, triple = d*d, e*e, f*f, 2*d*e*f

    def psd(k):
        x, y, z = k*unit-a, k*unit-b, k*unit-c
        return (min(x, y, z) >= 0 and x*y >= dd and x*z >= ee and
                y*z >= ff and x*y*z >= x*ff+y*ee+z*dd+triple)

    lo, hi = -32*DEN, 32*DEN
    assert not psd(lo) and psd(hi)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if psd(mid):
            hi = mid
        else:
            lo = mid
    assert not psd(lo) and psd(hi)
    return F(lo, DEN)


def core(c, delta, po, p, m):
    # Direct J, O and J_perp construction, in units of 4b.
    dim = range(3)
    sq = [x*x for x in c]
    total = sum(sq)
    j = [[4*((total-1-sq[i]) if i == k else c[i]*c[k])
          for k in dim] for i in dim]
    mat = []
    for i in dim:
        row = []
        for k in dim:
            edge = po*(4*sq[i]-2) if i == k else p*j[i][k]
            pair = sum(j[i][a]*j[a][k] for a in dim)
            val = (j[i][k]+delta*(edge+m*pair))/4
            if i == k:
                expect = total-1+delta*(-po/2+4*m*(total-1)**2)
                expect += sq[i]*(-1+delta*(po+4*m*(2-total)))
            else:
                expect = c[i]*c[k]*(1+delta*(p+4*m*(total-2+2*sq[3-i-k])))
            assert val == expect
            row.append(val)
        mat.append(row)
    return mat


@lru_cache(None)
def point(u, b, c, delta, po, p, m):
    params = (delta, po, p, m)
    mat = core((u, b, c), *params)
    signs = (-1, 1, -1)
    reflected = core((-u, b, -c), *params)
    assert all(reflected[i][k] == signs[i]*signs[k]*mat[i][k]
               for i, k in product(range(3), repeat=2))
    h = (b*c)**2/(b*b+c*c) if b or c else F(0)
    x = delta*(po+p)*h
    form = x+radical(x*x+4*u*u*h)
    return upper(mat), form, h


def controls():
    l = F(1, 100)
    cap = F(2, 10**12)
    rad = F(3, 65536)
    first = F(3, 5)*256/(rad**6*2**124)
    assert first/(1-2/(2**62*rad)) < F(1, 10**9)
    assert (1+243*l)**2/(4*10**9) < F(3, 10**9)
    assert (1+243*l)*18**2/(4*10**9) < F(4, 10**7)
    assert F(7, 5)*(60+180*100*cap+120*(100*cap)**2) < 100
    assert F(7, 5)*(180*cap+240*cap*100*cap) < 1
    assert 6100*cap+F(6, 10**8) < F(1, 10**7)
    assert 50000*6100 < 10**9 and 50000*F(6, 10**8) < F(1, 100)
    assert 10**9*cap+F(1, 100) == F(12, 1000)
    assert 4*(F(3, 4)-8*F(52, 1000)-F(12, 1000)) > 1
    assert 4*(F(1, 12)-F(12, 1000)) > F(1, 4)
    assert F(256, 600)*10**14 > 2*10**12
    # Odd N has nearest half cosine sin(pi/(2N)) between 1/N and 2/N.
    assert F(1, 11) > cap and F(2, 2*10**12+1) < cap/2
    # A uniform pointwise budget alone can exceed the weighted signal.
    assert 4000*cap**2 > (1-(1-F(1, 10**10))**2)**2*cap


def run():
    controls()
    zero = F(0)
    grid = [zero, F(1, 10**20), F(2, 5), F(3, 4), F(9, 10),
            1-F(1, 10**10), ONE]
    clocks = [(ONE, ONE, -F(52, 1000)),
              (F(301, 100), F(3), F(52, 1000))]
    tally = dict(total=0, zero_increment=0, strict=0, seam=0,
                 comparable=0, tiny_increments=0, zero_half_cosine=0)
    for delta, (po, p, m) in product([F(1, 10**13), F(1, 10**25)], clocks):
        for u, b, c in product([zero, delta/10, delta, delta*2, F(1, 10**12)],
                               grid, grid):
            corners = [(b, c), (ONE, ONE), (b, ONE), (ONE, c)]
            vals = [point(u, x, y, delta, po, p, m) for x, y in corners]
            actual, form, harmonic = [a+d-e-f for a, d, e, f in zip(*vals)]
            weight = (1-b*b)*(1-c*c)
            assert harmonic >= weight/4
            w = u+delta
            err = F(4, DEN)
            if weight:
                assert form+err >= weight*(3*delta*(po+p)/8+u/12)
                assert actual-err > weight*(delta+u/4)/4
                assert abs(actual-form-8*delta*m*weight)+2*err <= weight*10**9*w*w
                tally['strict'] += 1
                tally['tiny_increments'] += int(weight < F(1, 10**18))
            else:
                assert actual == form == harmonic == 0
                tally['zero_increment'] += 1
            tally['seam'] += int(not u)
            tally['comparable'] += int(u == delta)
            tally['zero_half_cosine'] += int(not b or not c)
            tally['total'] += 1
    assert tally['total'] == tally['strict']+tally['zero_increment']
    assert all(tally.values())
    return dict(scope="Polynomial ordered roots and scalar bounds only",
                enclosure_bits=DEN.bit_length()-1, counts=tally,
                matrices=point.cache_info().currsize, status="PASS")


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, sort_keys=True))
