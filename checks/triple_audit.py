"""Exact independent tests of the triple seam using odd interaction vertices."""
from fractions import Fraction as F
from itertools import product, permutations
from collections import Counter, defaultdict
from math import prod
import json


def h(u):
    return (1+u)/(2*(1-u))


def derivative(u):
    return F(1, 4)-h(u)**2


def cube(end, x):
    # Opposite faces have indices differing by the low bit.
    counts = Counter()
    for order in permutations(set(range(6))-{0, end}):
        read = {0}
        powers = []
        for a in order[:3]:
            read.add(a)
            # Count internal edges of the octahedron rather than boundary traces.
            internal = sum(i < j and (i ^ 1) != j for i in read for j in read)
            powers.append(2*len(read)-internal-2)
        assert set(powers) <= {1, 2}
        counts[tuple(powers)] += 1
    assert sum(counts.values()) == 24
    ans = F(0)
    for powers, count in counts.items():
        l, m, r = (h(x**i) for i in powers)
        ans += count*(l*m*r-(l+r)/12)
    return ans


def haar(active):
    # In a squared projector overlap duplicate the projected shared links.
    # Independent private Haar integration pairs each face's two traces.
    # On quaternion units the surviving indices obey a binary XOR equation
    # at each face. Compute the rank by listing differences, with two bits
    # per edge, including the empty graph.
    edges = [(0, 1), (0, 2), (1, 2)]
    enabled = [i for i in range(3) if active[i]]
    moments = {}
    for select in product((0, 1), repeat=len(enabled)):
        chosen = tuple(i for i, bit in zip(enabled, select) if bit)
        total = 0
        for labels in product(range(4), repeat=len(chosen)):
            incident = [0]*3
            for edge, label in zip(chosen, labels):
                for face in edges[edge]:
                    incident[face] ^= label
            total += int(incident == [0]*3)
        moments[frozenset(chosen)] = F(total, 4**len(chosen))
    weights = {}
    for subset in moments:
        weights[subset] = sum((-1)**len(t-subset)*p
                              for t, p in moments.items() if subset <= t)
    assert sum(weights.values()) == 1 and min(weights.values()) >= 0
    for s, p in weights.items():
        if len(enabled) < 3:
            assert p == F(3**(len(enabled)-len(s)), 4**len(enabled))
        else:
            assert p == F([6, 3, 0, 1][len(s)], 16)
    return weights


def model(active, x, j):
    # Half-edge projection by squared amplitudes. The two external singlets
    # produce a 2 by 2 bilinear form in the triple state.
    laws = haar(active)
    coefficient = F(0)
    mean_extra = F(0)
    direct = F(0)
    for s, mass in laws.items():
        ratios = [x if i in s else x*j if bit else x*x
                  for i, bit in enumerate(active)]
        m = sum(active)
        y = x**(4-m)*j**(m-len(s))
        r = [h(u) for u in ratios]
        for left, right in product((0, 1), (0, 2)):
            coefficient += mass*r[left]*h(y)*r[right]/16
            mean_extra += mass*r[left]*r[right]/32
        u, v, w = [z/(1-z) for z in ratios]
        direct += mass*(1+u+v)*(1+u+w)*y/(1-y)/16
    assert coefficient-mean_extra == direct
    return coefficient, direct


def audit(x, j):
    # The two double differences are computed on the actual incidence cube.
    values = {a: model(a, x, j) for a in product((0, 1), repeat=3)}
    a = (h(x)+3*h(x*j)-4*h(x*x))/16
    slope = (derivative(x)+3*derivative(x*j)-4*derivative(x*x))/16

    def mixed(k, n):
        return sum((-1)**(i+l)*values[k, i, l][n] for i, l in product((0, 1), repeat=2))

    p, q = mixed(0, 0), mixed(1, 0)
    chain, tri = mixed(0, 1), mixed(1, 1)
    assert p-chain == q-tri == a*a/2
    opposite, adjacent = cube(1, x), cube(2, x)
    assert opposite*(1-x*x)**3 == (1+x)**4*(1+8*x+x*x)
    assert adjacent*(1-x*x)**3 == 1+8*x+26*x**2+36*x**3+26*x**4+8*x**5+x**6
    direct = (opposite+adjacent)/64 + 24*chain+8*tri+16*a*a+32*a*slope
    sym = (opposite+adjacent)/64 + 8*(q-p)
    assert sym+32*p+32*a*slope == direct
    assert direct >= F(1, 32)+11*x/32+F('0.46')*x*x
    assert sym >= F(1, 32)+11*x/32+F('0.83')*x*x
    if x and j:
        assert a > 0 and slope < 0 and direct != sym+32*p
    return direct


def local_grid(n):
    def shift(point, k):
        return tuple((b+(a == k)) % n for a, b in enumerate(point))

    def square(i, v):
        j, k = (a for a in range(3) if i != a)
        return {(j, v), (k, v), (j, shift(v, k)), (k, shift(v, j))}

    faces = {(i, v): square(i, v) for v in product(range(n), repeat=3)
             for i in range(3)}
    hits = defaultdict(set)
    for f, edges in faces.items():
        for e in edges:
            hits[e].add(f)

    def ns(f):
        return set.union(*(hits[e] for e in faces[f]))-{f}

    def center(f):
        i, v = f
        return tuple(2*r+int(i != j) for j, r in enumerate(v))

    # Test both a translated seam and the origin. Characters are powers of i.
    # Line order: T, axial +, double leading pair, axial isolated, double other, axial -.
    lines = [((1, 1, 1), (1, 0, 0)), ((1, 0, 0), (0, 1, 1)),
             ((1, 1, 0), (1, 0, 0)), ((1, 0, 0), (1, 0, 0)),
             ((1, 1, 0), (0, 0, 1)), ((1, 0, 0), (0, 1, -1))]
    result = []
    for p, v in lines:
        rows = set()
        for origin in ((0, 0, 0), (n-1, n-1, n-1)):
            for i in range(3):
                f = (i, origin)
                acc = [[0, 0] for _ in range(4)]

                def add(k, g):
                    e = sum(m*(b-a) for m, a, b in zip(p, center(f), center(g))) % 4
                    acc[k][e % 2] += (1 if e < 2 else -1)*v[g[0]]

                assert len(ns(f)) == 12
                for q in ns(f):
                    add(0, q)
                    for g in ns(q):
                        add(1, g)
                        if g != f and faces[g] & faces[f]:
                            if faces[f] & faces[g] & faces[q]:
                                add(2, g)
                            else:
                                add(3, g)
                assert all(y == 0 for _, y in acc)
                if v[i]:
                    rows.add(tuple(q[0]*v[i] for q in acc))
                else:
                    assert all(z == 0 for z, _ in acc)
        assert len(rows) == 1
        result.append(rows.pop())
    assert [r[0] for r in result] == [-4, 4, 0, 4, -4, -4]
    assert all(y == a*a and z == 2*a for a, y, z, _ in result)
    assert [r[3] for r in result] == [0, 8, 0, 0, 0, -8]
    return len(lines)*6


def margins():
    x = F(1, 9)
    a = (1/(1-x)+3*x/(1-x*x))/16
    b = (1/(1-x)**2+3*x/(1-x*x)**2)/16
    u = [F(25, 256)*x**(2-i)/(3**i*(1-x**(4-i))) for i in range(3)]
    c = F(71, 64)-48*u[1]-16*u[2]-32*a*b
    split = F(71, 64)-8*(3*u[2]+u[0])
    assert c > F('0.46') and split > F('0.83')
    k, q = F(28, 251), F(1, 2**45)
    tail = 2*(2*k+3*k*k+k*k*q/(1-q))/(1-q)/2**22
    assert tail < F('1.25e-7') and 2*k/(1-q)/2**22 < F('5.4e-8')
    beta = F(1, 2**256)
    mu = F('2e-11')
    assert 8*F(127, 128)-32*beta-8*mu > F('7.9')
    assert 32*F(127, 128)-16-128*beta-8*mu > F('15.7')
    assert F(4*256, 600) > F('1.7')
    assert (F(1, 32)-tail)*256 > F('7.99')
    return dict(positive_quadratic=str(c), split_quadratic=str(split),
                tail_per_s4=str(tail))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    stats = margins()
    for i in range(10):
        for r in range(6):
            audit(F(i, 81), F(i*r, 405))
    assert audit(F(0), F(0)) == F(1, 32)
    stats.update(controls=60, grid_rows=sum(local_grid(n) for n in (6, 8, 10, 16)),
                 mass_numerators=sorted(int(16*v) for v in haar((1, 1, 1)).values()),
                 status="PASS")
    print(json.dumps(stats, sort_keys=True, indent=2))
