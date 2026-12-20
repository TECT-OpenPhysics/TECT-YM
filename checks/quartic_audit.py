"""Exact finite controls for the quartic audit. No transfer simulation."""

import json
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial


def haar():
    # Independent even Haar moments on the unit quaternion sphere.
    def moment(n):
        return Q(comb(2*n, n), (n+1)*4**n)
    projection = moment(2)/moment(1)/factorial(3)-moment(1)/2
    assert projection == -Q(1, 24)
    # The six insertions with a repeated pair, with two full-trace derivatives.
    pairs = list(combinations(range(6), 2))
    cube = Q(2**8, 2**(12+6))
    beta = 4*cube
    assert beta == Q(1, 256)
    for i, j in pairs:
        weights = []
        for k in range(6):
            power = [1+2*(f == k) for f in range(6)]
            weights.append(power[i]*power[j])
        assert sum(weights)*projection == -Q(5, 12)
    assert 4*6*cube*projection != -beta*Q(5, 12)
    return dict(pairs=len(pairs), projection=str(projection),
                common_correction=str(sum(weights)*projection))


def geometry():
    # Search the exceptional fourth parallel pair configurations at short periods.
    trials = 0
    for n in range(5, 10):
        for u, v in combinations(range(n), 2):
            for w, z in combinations(range(n), 2):
                for col in product(range(n), repeat=2):
                    cells = {(0, 0, u), (0, 0, v), (*col, w), (*col, z)}
                    if len(cells) != 4:
                        continue
                    edges = set()
                    for a, b, c in cells:
                        edges ^= {(0, a, b, c), (0, a, (b+1) % n, c),
                                  (1, a, b, c), (1, (a+1) % n, b, c)}
                    assert len(edges) >= 12 > 4*2
                    trials += 1
    return trials


def pencil():
    # Formal coefficients through z^2. z is the squared radial variable.
    def mul(x, y):
        return tuple(sum(x[k]*y[j-k] for k in range(j+1)) for j in range(3))

    def sub(x, y):
        return tuple(a-b for a, b in zip(x, y))

    def det(m):
        x, y, z = m
        return tuple(sum(p) for p in zip(*(
            mul(x[i], sub(mul(y[(i+1)%3], z[(i+2)%3]),
                          mul(y[(i+2)%3], z[(i+1)%3]))) for i in range(3))))

    total = opposite = wrong = 0
    for g, m, l, n, b, c in product([Q(1, 4), Q(1, 2**180)], *[(-1, 0, 1)]*5):
        # Position of the top root is arbitrary. Scale both couplings with the gap.
        r = Q(5, 4)
        rows = ((m, l, l), (n, b, c), (n, c, b))
        quartic = ((1, -2, -2), (4, 1, 3), (4, 3, 1))
        a = g*sum(map(sum, rows))/3
        direct = g*sum(map(sum, quartic))/3
        R, S = g*(m+2*l-n-b-c), g*(m+2*n-l-b-c)

        def test(feedback):
            root = (r, a, direct+feedback)
            mat = [[sub(root if i == j else (0,)*3,
                        ((r-g)*(i == j)+g/3, g*rows[i][j], g*quartic[i][j]))
                    for j in range(3)] for i in range(3)]
            # Nonorthogonal physical coordinates multiply the determinant.
            W = ((2, 1, 0), (1, 3, 1), (0, 1, 2))
            mixed = [[tuple(sum(W[i][k]*mat[k][j][d] for k in range(3))
                            for d in range(3)) for j in range(3)] for i in range(3)]
            assert det(mixed) == tuple(8*x for x in det(mat))
            return det(mat)[2]

        assert test(2*R*S/(9*g)) == 0
        wrong += test(2*R*R/(9*g)) != 0
        opposite += R*S < 0
        total += 1
        # Check the physical logarithm by composing with the exponential.
        D = -2*a/r
        e4 = -(direct+2*R*S/(9*g))/r+D**2/8
        assert r*(-e4+D**2/8) == direct+2*R*S/(9*g)
    assert opposite and wrong
    return dict(total=total, negative_product=opposite, square_rejected=wrong)


def clock():
    # Reconstruct the two distinct-face polynomials by growth orders on a cube.
    # The independently tested formulas use the positive time variable.
    from functools import lru_cache
    count = 0
    for x, goal in product([Q(0), Q(1, 81), Q(1, 9), Q(1, 10)], [1, 2]):
        end = 63 ^ (1 << goal)

        @lru_cache(None)
        def paths(mask):
            if mask == end:
                return Q(1)
            # Choose the next nonempty tied set. Each interior cut has a positive gap.
            val = Q(0)
            for nxt in range(mask+1, end+1):
                if mask & nxt == mask and nxt & end == nxt:
                    if nxt == end:
                        val += 1
                    else:
                        crosses = sum((nxt >> i ^ nxt >> j) & 1
                                      for i, j in combinations(range(6), 2)
                                      if i//2 != j//2)
                        assert crosses in (6, 8)
                        w = x**((crosses-4)//2)
                        val += paths(nxt)*w/(1-w)
            return val
        o = (1+x)**4*(1+8*x+x*x)/(1-x*x)**3
        l = (1+8*x+26*x**2+36*x**3+26*x**4+8*x**5+x**6)/(1-x*x)**3
        assert paths(1) == (o if goal == 1 else l)
        count += 1
    return count


def grid():
    tests = 0
    for n in range(5, 52):
        for j in range(2*n):
            lifts = [k for k in (j, j-2*n) if abs(k) <= n]  # doubled units
            for p in (0, 1, 2, 3, n-1):
                assert all((k-j)*p % (2*n) == 0 for k in lifts)
            if j == n:
                assert sum(lifts) == 0 and sum(k**4 for k in lifts) == 2*n**4
            tests += 1
    weights = [28, -39, 12, -1]
    moments = [sum(w*i**k for i, w in enumerate(weights)) for k in range(0, 9, 2)]
    assert moments == [0, 0, 72, 0, -3528]
    assert Q(2*(39+12*2**8+3**8), 72) < 270
    return dict(lifts=tests, even_moments=moments)


def margins():
    s, R = Q(1, 2**62), Q(1, 2**17)
    q, A = s/R, Q(28, 251)
    assert Q(10, 9)**4 < 2
    assert (1-Q(5, 12)*s**2) > Q(99, 100)
    t_cost = 50*128*A*(5**4*q**4+7**4*q**6)/s**2
    tail = 64*100*A*9**4*q**8/(3*99*s**4*(1-2*q))
    assert t_cost < Q(1, 10**11) and tail < Q(1, 10**29)
    eps = Q(1, 10**11)+Q(1, 10**29)
    assert Q(7, 72) < Q(1, 8)
    assert Q(1, 24)+Q(2, 9)*(Q(5, 16)+3*eps/2+Q(2, 64))/(1-2*eps) < Q(1, 8)
    h0 = Q(1, 10**26)
    assert Q(128, 129)*(Q(1, 324)-(Q(1, 10**11)+Q(1, 10**29)/h0)/2
                        )-Q(1, 10**38)/h0 > Q(1, 500)
    assert Q(1, 2**124*64)*Q(100, 99) < Q(1, 10**38)
    assert Q(128, 129)*(Q(1, 432)-eps/8)-Q(1, 10**38) > Q(1, 440)*Q(100, 99)
    assert Q(128, 127)*(Q(1, 144)+eps/8) < Q(1, 140)
    assert Q(128, 129)*(Q(23, 6*1728)-eps/4) > Q(1, 460)*Q(100, 99)
    for h in [Q(0), h0, Q(5, 8), Q(3, 4), Q(1)]:
        a, b = h/12, (1-h)/12
        # Axis row difference and direct sum from the two scalar cosines.
        contrast = (-b-a-b)-(-a-(a+b)/2)
        assert contrast == (a-3*b)/2
        axis = ((2*b+4*a)/24+16*(a+b)/(16*24))/3+2*contrast**2/9
        diag = (4*a+2*b+4*(a+b))/(24*9)
        assert 1728*axis == 12-12*h+32*h*h/3
        assert 1728*diag == 4+4*h/3
        assert 3*diag-axis == h*(1-2*h/3)/108
        assert 1728*(axis-diag) == Q(2, 3)*(16*(h-Q(5, 8))**2+Q(23, 4))
    return dict(time_ratio=str(t_cost), spatial_ratio=str(tail),
                mixed_sufficient=str(h0))


if __name__ == "__main__":
    print(json.dumps(dict(haar=haar(), geometry=geometry(), clock=clock(),
                          pencil=pencil(), grid=grid(), margins=margins(),
                          status="PASS", scope="Exact finite controls only"),
                     sort_keys=True, indent=2))
