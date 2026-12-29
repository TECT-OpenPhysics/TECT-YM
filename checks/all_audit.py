"""Rational adversarial controls for the all-momentum comparison."""
from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from math import lcm
import json

I = range(3)
D = 1 << 360
O, Z = Q(1), Q(0)


def det(a):
    return sum(a[0][i]*(a[1][(i+1) % 3]*a[2][(i+2) % 3]
                        -a[1][(i+2) % 3]*a[2][(i+1) % 3]) for i in I)


def top(a):
    # M-matrix bisection. Subordinate eigenvalues need not be real.
    assert all(a[i][j] >= 0 for i in I for j in I if i != j)
    den = lcm(*(x.denominator for row in a for x in row))
    m = [[int(x*den)*D for x in row] for row in a]
    (a0, b, c), (d, a1, e), (f, g, a2) = m
    bd, cf, eg, cycles = b*d, c*f, e*g, b*e*f+c*d*g

    def accepts(x):
        X, Y, W = x*den-a0, x*den-a1, x*den-a2
        return (min(X, Y, W) >= 0 and X*Y >= bd and X*W >= cf
                and Y*W >= eg and X*(Y*W-eg)-Y*cf-W*bd >= cycles)

    lo, hi = -6*D, 6*D
    assert not accepts(lo) and accepts(hi)
    while hi-lo > 1:
        k = (hi+lo)//2
        if accepts(k):
            hi = k
        else:
            lo = k
    assert accepts(hi) and not accepts(lo)
    return Q(hi, D)


def test_budget():
    l = Q(2, 25)
    h = 1+2*l+l*l
    assert h <= Q(117, 100)
    # Reciprocal leading derivative. In the one-variable region K>=3/4.
    assert 1+2*l+3*l*l <= Q(118, 100)
    assert Q(118, 100)/(2-max(4*l, 2*l*4/3)) < Q(71, 100)
    assert 1+2*l*4/3+(3*h-1)/4 < 2
    assert 3+Q(1, 100)+4*Q(52, 1000)*(3+4*l) < Q(41, 10)
    assert Q(117, 100)*Q(41, 10)+(1+243*l)**2/10**10 < 5
    e = Q(24, 10**21)
    assert 12*Q(117, 100)*5+6*25*e < 74
    assert 12*Q(117, 100)**2*5+(18*Q(117, 100)*25+6*125*e)/3000 < 85
    t, p, v = Q(71, 100), Q(124, 100), Q(7, 100)
    assert t*(15*p*p+(74*p+85)*4/3+Q(25, 10)*210*v) < 210
    assert t*((30*p+74*4/3)/3000+(2*Q(243, 100)+3*v)*v) < Q(1, 3)
    assert 210/l**2 < 33000
    assert 4*(Q(4, 3)*(3015+3000)+4) < 33000
    assert 18*Q(63, 100)**2 < 4**2
    assert (1+5*e)**2 < 2*(1-5*e)**2
    assert Q(4, 1)*(3*10**7*Q(2, 10**12)+Q(3,10000)) <= Q(144,100000)
    assert Q(9,10)*64*18000**6/2**124/(1-Q(36000,2**62)) < Q(1,10**10)
    assert 64*15 < 33000
    # An artificial zero-mode shift can reverse the bracket at x=0.
    b = 1-Q(1, 10**14)
    values = [point(O, x, y, e, Z, 0)[0]
              for x, y in [(b, b), (b, O), (O, b), (O, O)]]
    bracket = values[0]-values[1]-values[2]+values[3]
    assert Q(4,D) < bracket < e-Q(4,D)
    # A purely pointwise bound could swamp the saving at tiny increments.
    assert (1-(1-Q(1, 10**20))**2)**2 < e
    assert Q(600, 256)/10**20 < Q(235, 10**22)
    assert Q(16, 27)*Q(999, 1000)-132005*Q(235, 10**10) > Q(588, 1000)
    assert Q(3, 4)**2*2 > Q(106, 100)**2
    assert Q(143, 100)*18 > 32*Q(421, 100)/9
    assert Q(286, 100)-Q(144, 100000) > Q(285, 100)
    assert Q(999, 1000)*(Q(57, 100)*Q(106, 100)-Q(144, 100000)) > Q(602, 1000)
    assert Q(602, 1000) > Q(16, 27)
    # Check an intentionally directed three-cycle with a complex pair.
    assert top([[Z, O, Z], [Z, Z, O], [O, Z, Z]]) == 1
    assert top([[Z, Z, Z], [Z, -O, O], [Z, O, -O]]) == 0


def phases():
    far = ties = samples = 0
    for n in range(6, 12):
        assert sum((2*k) % (2*n) == n for k in range(n)) == int(n % 2 == 0)
        for i, j in product(I, repeat=2):
            ds = [6+int(j != a)-int(i != a) for a in I]
            assert sum(min(d, 2*n-d) for d in ds) > 10
            far += 1
            for a, x in product(I, range(n)):
                d = (2*x+int(j != a)-int(i != a)) % (2*n)
                m = min(d, 2*n-d)
                signs = [s for s in {m, -m} if (s-d) % (2*n) == 0]
                assert len(signs) == 1+int(d == n)
                ties += int(len(signs) > 1)
                for s, k in product(signs, range(n)):
                    assert (s*k-d*k) % (2*n) == 0
                    assert (s*(k+n)-d*k) % (2*n) == n*int((a == i) != (a == j))
                    samples += 1
        # Translation by a unit character permutes the modes and adds phase 3.
        counts = [sum((3*k) % n == j for k in range(n)) for j in range(n)]
        assert 3 % n != 0 and counts[3:]+counts[:3] == counts
    return dict(far_pairs=far, tied=ties, phases=samples)


def lead_test():
    total = 0
    for z, v in product([Q(i, 64) for i in range(1, 64)],
                        [O, 1+Q(1, 10**12), Q(3, 2), Q(16), Q(10**10)]):
        h = (1-z*z)/(2*(v+z))
        p = 2*z*h
        f = 2*z*z*(1-p)+6*h*h+4*p-p*p
        margin = 54*v**3*f-8*(2+p)**3
        assert margin >= 0 and (margin == 0) == (2*z == v == 1)
        if v == 1:
            assert margin == (z+1)**2*(2*z-1)**2*(2*(z-2)**2+9)
        total += 1
    return total


@lru_cache(None)
def point(a, b, c, delta, m, direction):
    x = [a, b, c]
    S = sum(t*t for t in x)-1
    J = [[(S-2*x[i]**2 if i == j else 0)+x[i]*x[j] for j in I] for i in I]
    core = [[J[i][j]-(S if i == j else 0) for j in I] for i in I]
    assert det(core) == 4*(a*b*c)**2
    # Build the square term by multiplication before any scalar removal.
    squared = [[sum(J[i][k]*J[k][j] for k in I) for j in I] for i in I]
    F = []
    for i in I:
        row = []
        for j in I:
            q = 3*(x[i]**2-Q(1, 2)) if i == j else Q(5, 4)*x[i]*x[j]
            if i == j:
                tail = 8*x[i]**4-8*x[i]**2+1
            else:
                tail = (16*x[i]**5-20*x[i]**3+5*x[i])*x[j]
            row.append(J[i][j]+delta*(q+4*m*squared[i][j]+direction*tail/10**11))
        F.append(row)
    lead = top(core)
    full = top(F)
    reduced = full-S+delta*(Q(3, 2)-4*m*S**2)
    assert abs(reduced-lead) <= 15*delta+Q(2, D)
    return full, reduced, lead, any(F[i][j] != F[j][i] for i in I for j in I)


def controls():
    inc = [Z, Q(1, 10**32), Q(1, 10**14), Q(2, 5), Q(3, 4),
           Q(7, 8), 1-Q(1, 10**8), 1-Q(1, 10**20), O]
    axes = [Z, Q(1, 10**30), Q(1, 10**12), Q(11, 10**13),
            Q(1, 2000), Q(3, 5), O]
    stats = dict(strict=0, equal=0, directed=0, small_edge=0, mixed=0, crossing=0)
    for delta, direction, a, b, c in product([Q(2, 10**20), Q(1, 10**41)],
                                              [-1, 1], axes, inc, inc):
        m = Q(direction*51, 1000)
        vals = [point(a, j, k, delta, m, direction) for j, k in
                [(b, c), (O, c), (b, O), (O, O)]]
        full, small, leading = [i-j-k+l for i, j, k, l in list(zip(*vals))[:3]]
        W = (1-b*b)*(1-c*c)
        assert full-small == 8*delta*m*W
        stats['directed'] += int(vals[0][3])
        stats['crossing'] += int(a*b*c == 0)
        if W == 0:
            assert full == leading == small == 0
            stats['equal'] += 1
            continue
        stats['strict'] += 1
        stats['small_edge'] += int(min(b, c) == 0 and W < Q(1, 10**14))
        stats['mixed'] += int(min(b, c) > Q(9999, 10000))
        assert 4*(full-Q(4, D)) > W*(Q(285, 100)*delta+Q(588, 1000)*a)
        if a >= Q(1, 10**12):
            assert abs(small-leading)+Q(8, D) < 33000*delta*W
    assert all(stats.values())
    for j in (5, 9, 14):
        # Approach at different speeds in the two transverse directions.
        b, c = 1-Q(1, 10**j), 1-Q(1, 10**(2*j))
        W = (1-b*b)*(1-c*c)
        vals = [point(O, x, y, Q(1, 10**41), Z, 0)[2] for x, y in
                [(b, c), (O, c), (b, O), (O, O)]]
        assert abs(4*(vals[0]-vals[1]-vals[2]+vals[3])/W-Q(16, 27))+Q(16, D)/W < Q(1, 10**j)
    return stats


if __name__ == '__main__':
    test_budget()
    print(json.dumps(dict(status='PASS', scope='Synthetic tests of the cubic audit',
                          bits=D.bit_length()-1, normalized=lead_test(),
                          periodic=phases(), matrices=controls()), sort_keys=True, indent=2))
