"""Independent exact tests for the limiting three-band contrast. Standard library."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
import json


# Largest root via rank-one positive semidefiniteness. The test does not
# evaluate the target cubic or the closed two-direction radical.
# Four root errors must be smaller than e^4 even at e=2^-56.
DEN = 1 << (4*56+32)


@lru_cache(None)
def enclosure(values, q):
    positive = [a for a in values if a]
    if len(positive) <= q:
        assert len(positive) < len(values) or len(positive) == q
        return F(0), F(0)

    def test(n):
        # sum_i a_i/(n/DEN+q*a_i) <= 1, with positive denominators
        p, h = 0, 1
        for a in positive:
            l, m = DEN*a.numerator*q.denominator, n*a.denominator*q.denominator
            den = m + DEN*a.numerator*q.numerator
            p, h = p*den+l*h, h*den
        return p <= h

    lo, hi = 0, 4*DEN
    assert not test(lo) and test(hi)
    while hi-lo > 1:
        j = (hi+lo)//2
        if test(j):
            hi = j
        else:
            lo = j
    assert not test(lo) and test(hi)
    return F(lo, DEN), F(hi, DEN)


def contrast(a, b, c, q=F(2)):
    def top(b, c):
        return enclosure(tuple(sorted((a, b, c))), q)
    p, t, u, v = top(b, c), top(1, 1), top(1, c), top(b, 1)
    return p[0]+t[0]-u[1]-v[1], p[1]+t[1]-u[0]-v[0]


def sharp():
    # For r^2+p(e)*r-2*(1-e)=0 recover Taylor coefficients recursively.
    def coefficients(slope):
        out = [F(1)]
        for j in range(1, 4):
            internal = sum(out[i]*out[j-i] for i in range(1, j))
            out.append((-internal-slope*out[j-1]-2*(j == 1))/3)
        return out

    both, one = coefficients(0), coefficients(-1)
    delta = [both[i]-2*one[i] for i in range(1, 4)]
    assert delta == [0, F(4, 27), F(8, 81)]
    for i in (6, 18, 32, 56):
        e = F(1, 2**i)
        lo, hi = contrast(1, 1-e, 1-e)
        assert delta[2]-e < (lo/e**2-delta[1])/e <= (hi/e**2-delta[1])/e < delta[2]+e
    return delta[1]


def faces(k):
    e = F(1, 2**40)
    mesh = [F(0), e, F(1, 19), F(3, 7), F(4, 5), 1-e, F(1)]
    zeros = 0
    for x, b, c in product(mesh, repeat=3):
        a = x*x
        lo, hi = contrast(a, b, c)
        w = x*(1-b)*(1-c)
        if not w:
            assert lo <= 0 <= hi
            zeros += 1
        else:
            gain = (1-a)/8+(2-b-c)/96
            assert k*w*(1+gain) < lo <= hi < 4*w
    # A transverse pi by itself must not be confused with a common pi.
    assert contrast(1, 0, 0)[0] > 0
    assert contrast(0, 0, 0) == (0, 0)
    assert zeros == len(mesh)**3-(len(mesh)-1)**3
    return len(mesh)**3, zeros


def derivatives(k):
    # Prescribe r and solve for A. Differentiate log(r^2 K) implicitly,
    # independently of the polynomial in the imbalance variable.
    count = fails = 0
    for i, j, l in product(range(6), range(6), (*range(1, 17), F(9, 1024))):
        b, c = F(1, 4**i), F(1, 4**j)
        m, u = F(1, 2**(i+j)), F(l, 9)
        r = m*u
        a = r*r*(b+c+r)/(4*b*c-r*r)
        if a > 1:
            continue
        total = a+b+c+r
        assert r*r*total == 4*a*b*c
        den = 2/r+1/total
        rb, rc = [(1/z-1/total)/den for z in (b, c)]
        mixed = (2*rb*rc/r**2+(1+rb)*(1+rc)/total**2)/den
        v = (b+c)/(2*m)
        h = 16*v+12*u-u**3
        num = (u+2*v)*(u**2+4*u*v+4)*(u**4-6*u*u+8*u*v+24)
        assert m*mixed*h**3 == 4*u*num
        assert m*mixed*v*v >= k*u
        assert mixed**2 <= a/(4*b*c*(b+c))
        assert u*u >= a*(1+(3-a-b-c)/8)**2
        fails += mixed**2 < a*k**2
        count += 1
    assert fails > 0
    return count, fails


def seam():
    count = 0
    mesh = [F(0), F(1, 2**24), F(1, 7), F(1, 2), F(12, 13), 1-F(1, 2**24)]
    for b, c in product(mesh, repeat=2):
        s = b+c
        yz = (1-b)*(1-c)
        lim = yz*(2*b*c+s)/(s*(1+b)*(1+c)) if s else F(1)
        for e in (F(1), F(3, 4), F(1, 17), F(1, 2**64)):
            lo, hi = contrast(0, b, c, 2-e)
            assert lo/e > (2-e)*yz/4
            assert lim-2*e < lo/e <= hi/e < lim+2*e
            count += 1
    return count


def spectral():
    delta, eps = F(28, 251), F(1, 2**45)
    assert F(49, 20)**2 > 6
    rem = 4*(F(49, 20)*delta+delta**2/(2*(1-eps)*(1-delta)))
    assert rem < F(9, 8) < 21*F(28, 223)
    count = 0
    for i, j in product(range(1, 20), range(10)):
        v = F(i, 180)
        b, spin = v*v, F(j, 9)*v

        def symmetric(r):
            return (b+r)/(4*b)+(b+r)**2/(4*b*(b-r))

        def d(z):
            return z/(1-z)

        assert symmetric(1)+symmetric(b*b) == 0
        assert symmetric(b*b) > 0
        hop = (4*symmetric(1)+symmetric(b*v)+3*symmetric(b*v*spin))/16
        assert hop == (d(v)+3*d(v*spin)-4*d(b))/16 >= v/24
        count += 1
    return count


def grids():
    # Count zeros using the vanishing of the factors via residue classes.
    rows = []
    for n in range(5, 23):
        row = [0, 0]
        for i, j, k in product(range(-n, 0), repeat=3):
            if j % n == 0 or k % n == 0:
                row[0] += 1
            elif (2*i) % n == 0 and i % n:
                row[1] += 1
        assert row == [2*n*n-n, (1-n % 2)*(n-1)**2]
        rows.append(row)
    return len(rows)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without optimization")
    optimum = sharp()
    tested, zero = faces(optimum)
    roots, failures = derivatives(optimum)
    print(json.dumps(dict(optimal_lower=str(optimum), rank_one_cases=tested,
                          zero_cases=zero, mixed_roots=roots, rejected_flat_bounds=failures,
                          common_seam_cases=seam(), symmetric_weights=spectral(),
                          grid_counts=grids(), scope="Exact synthetic controls only"),
                     sort_keys=True, indent=2))
