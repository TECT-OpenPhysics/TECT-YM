"""Finite checks for lattice momentum curvature. Python standard library."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial
import json

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def ordered_paths(target):
    # Six labels in three opposite pairs. Count boundary by edge XOR.
    faces = range(6)
    edges = [(i, j) for i, j in combinations(faces, 2) if i//2 != j//2]
    masks = [sum(1 << l for l, pair in enumerate(edges) if f in pair)
             for f in faces]
    others = sorted(set(faces)-{0, target})
    out = Counter()
    for b in range(1, 5):
        for word in product(range(b), repeat=4):
            if len(set(word)) != b:
                continue
            used = masks[0]
            powers = [0, 0]
            for block in range(b):
                for f, when in zip(others, word):
                    if when == block:
                        used ^= masks[f]
                if block+1 < b:
                    cut = used.bit_count()
                    assert cut in (6, 8)
                    powers[(cut-6)//2] += 1
            assert used == masks[target]
            out[tuple(powers)] += 1
    return out


def subset_paths(target):
    # Different recursion. Count the same cuts from opposite pairs.
    faces = set(range(6))-{0, target}
    sums = {frozenset(): Counter({(0, 0): 1})}
    for size in range(1, 5):
        for group in combinations(sorted(faces), size):
            S = frozenset(group)
            total = sum((d for t, d in sums.items() if t < S), Counter())
            if size == 4:
                return total
            side = S | {0}
            opposite = sum((2*j in side and 2*j+1 in side) for j in range(3))
            m = len(side)
            cut = 4*m-m*(m-1)+2*opposite
            assert cut in (6, 8)
            sums[S] = Counter({(a+(cut == 6), b+(cut == 8)): n
                               for (a, b), n in total.items()})


def cube():
    reference = {
        "opposite": [1, 12, 2, 28, 8, 0, 16, 8, 0, 0],
        "adjacent": [1, 8, 6, 15, 14, 7, 8, 6, 8, 2],
    }
    out = {}
    for target in range(1, 6):
        p = ordered_paths(target)
        assert p == subset_paths(target) and sum(p.values()) == 75
        kind = "opposite" if target == 1 else "adjacent"
        out[kind] = [p[i-j, j] for i in range(4) for j in range(i+1)]
        assert out[kind] == reference[kind]
    # The product with (u-v) is checked as an integer polynomial.
    diff = Counter()
    for n, row in enumerate(([4], [13, 7], [8, 10, 2])):
        for j, a in enumerate(row):
            diff[n-j+1, j] += a
            diff[n-j, j+1] -= a
    d = ordered_paths(1)
    d.subtract(ordered_paths(2))
    assert all(d[k] == diff[k] for k in d.keys() | diff.keys())
    return out


def short_lifts(a, n):
    # Doubled coordinates. Retain both signs at a half-period.
    x = a % (2*n)
    if x == n:
        return (-n, n)
    return (x if x < n else x-2*n,)


def grid(n):
    axes = range(3)
    points = list(product(range(n), repeat=3))
    def shift(x, i):
        return tuple((a+(i == j)) % n for j, a in enumerate(x))
    def center(f):
        x, i = f
        return tuple(2*a+(j != i) for j, a in enumerate(x))
    faces = {}
    for x, i in product(points, axes):
        j, k = [a for a in axes if a != i]
        faces[x, i] = {(x, j), (x, k), (shift(x, k), j), (shift(x, j), k)}
    cubes = {}
    for x in points:
        for i in axes:
            for f in [(x, i), (shift(x, i), i)]:
                cubes.setdefault(f, set()).add(x)
    reached = ties = 0
    moments = {k: [[0]*3 for _ in axes] for k in ("link", "opposite", "adjacent")}
    for i in axes:
        seed = (0, 0, 0), i
        # Include outputs whose one supporting edge lies in a connected
        # covering cluster, whether or not that face was itself inserted.
        edge_faces = {}
        for f, links in faces.items():
            for e in links:
                edge_faces.setdefault(e, set()).add(f)
        layer = {seed}
        for degree in range(7):
            exposed = set().union(*(faces[f] for f in layer))
            layer = set().union(*(edge_faces[e] for e in exposed))
            for f in layer:
                for a, b in zip(center(f), center(seed)):
                    assert max(map(abs, short_lifts(a-b, n))) <= 2*(degree+1)
                reached += 1
        for f in faces:
            raw = [x-y for x, y in zip(center(f), center(seed))]
            lifts = [short_lifts(v, n) for v in raw]
            assert all(set(short_lifts(-v, n)) == {-x for x in w}
                       for v, w in zip(raw, lifts))
            for v, w in zip(raw, lifts):
                assert all((x-v) % (2*n) == 0 for x in w)
            ties += any(len(v) == 2 for v in lifts)
            if f == seed:
                continue
            groups = []
            if faces[f] & faces[seed]:
                groups.append("link")
            if cubes[f] & cubes[seed]:
                groups.append("opposite" if f[1] == i else "adjacent")
            if groups:
                assert all(len(w) == 1 for w in lifts)
                dx = [w[0] for w in lifts]
                assert sum(map(abs, dx)) == 2
                for k in groups:
                    for a, b in product(axes, repeat=2):
                        moments[k][a][b] += Q(dx[a]*dx[b], 12)
    for kind, rate in zip(("link", "opposite", "adjacent"), (Q(8, 3), Q(2, 3), Q(4, 3))):
        assert moments[kind] == [[rate*(a == b) for b in axes] for a in axes]
    assert ties
    return dict(ties=ties, reached=reached)


def budgets():
    R, s = Q(1, 2**17), Q(1, 2**62)
    q = s/R
    out = {}
    for kind, w, bound in (("second", lambda d: d*d, 13),
                           ("strip", lambda d: 2**d, 11)):
        assert all(w(j+2) <= 2*w(j+1) for j in range(6, 24))
        a = Q(4*128*w(5)*50, 10)*s**2/R**4
        b = Q(4*w(7)*64, 30)*s**2/R**6/(1-2*q)
        assert max(a, b) < Q(1, 2**bound)
        out[kind] = [str(a), str(b)]
    assert Q(74, 16)/(1-Q(13, 40)**2) < 6
    assert Q(120*50, 256)*s*s < Q(1, 2**50)
    assert Q(1, 15)+Q(2, 2**11) < Q(1, 8)
    x = Q(13, 40)**2
    assert 3*x/(1-x)*s*s+Q(3, 64)*s**4 < 1
    low = Q(128, 129)*(Q(1, 6)-Q(1, 2**13))
    high = Q(128, 127)*(Q(2, 9)+Q(1, 2**13))
    assert Q(1, 7) < low < high < Q(1, 4)
    out["scaled_interval"] = [str(low), str(high)]
    for a, length, F in product((Q(1, 3), 2), (Q(1, 7), 3), (Q(1, 25), Q(1, 2**250))):
        for scale in (low, high):
            kappa = scale*F/a
            mass = 1/(length**2*kappa)
            assert 4*a/(length**2*F) < mass < 7*a/(length**2*F)
            assert kappa*length**2 == 1/mass
    return out


def controls():
    # Taylor coefficients in z on an axis and the diagonal.
    # (1-cos z)^2 gives a visible but quartically flat signal.
    def cosine(scale):
        return [Q((-1)**(j//2)*scale**j, factorial(j)) if j % 2 == 0 else Q(0)
                for j in range(5)]
    def mul(x, y):
        return [sum(x[j]*y[k-j] for j in range(k+1)) for k in range(5)]
    inc = [int(i == 0)-v for i, v in enumerate(cosine(1))]
    flat = mul(inc, inc)
    assert flat[:4] == [0]*4 and 24*flat[4] == 6
    for v in ((1, 0, 0), (1, 1, 1), (1, -2, 3)):
        diag = [cosine(z) for z in v]
        half = [cosine(Q(z, 2)) for z in v]
        avg = sum(x*x for x in v)
        link = sum(-4*diag[j][2] for i, j in product(range(3), repeat=2) if i != j)
        opposite = sum(-4*diag[j][2] for j in range(3))
        adj = sum(-8*mul(half[i], half[j])[2] for i, j in product(range(3), repeat=2)
                  if i != j)
        assert (link+adj, opposite, adj) == (8*avg, 2*avg, 4*avg)
    # Sign cancellation of the first derivative in opposite pairs.
    for dx in (Q(1, 2), Q(1)):
        assert dx+(-dx) == 0 and dx*dx+(-dx)**2 == 2*dx**2
    for n in range(3, 20):
        # (1-cos(n z))/n^2 has identical samples to zero and curvature 1.
        assert all((n*m) % n == 0 for m in range(n))
        assert -2*cosine(n)[2]/n**2 == 1 and 2**n > Q(n*n, 2)
    # A nonsymmetric graph may not be treated by the Euclidean Rayleigh
    # quotient away from zero. Test the characteristic equation instead.
    count = 0
    for gap, c, t, mix in product((1, Q(1, 2**120)), (Q(2, 9), Q(1, 6)),
                                  (Q(1, 8), Q(1, 16)), (0, 1, 2)):
        # Two nonorthogonal eigenvectors varying at order t^2.
        l, d = 1-gap*c*t*t, 1-gap
        u, v = mix*t*t, -3*mix*t*t
        a, b, f, g = [(z/(1-u*v)) for z in (l-u*d*v, u*(d-l), v*(l-d), d-l*u*v)]
        assert a+g == l+d and a*g-b*f == l*d and l > d
        assert (b == f) == (mix == 0)
        assert (a+b*v, f+g*v) == (l, v*l)
        assert 2*(1-l)/(t*t) == 2*gap*c
        assert abs(2*(1-a)/t**2-2*gap*c) <= 6*mix**2*gap*t**2
        count += 1
    return count


if __name__ == "__main__":
    print(json.dumps(dict(cube=cube(), periods={n: grid(n) for n in range(3, 9)},
                          budgets=budgets(), controls=controls()),
                     sort_keys=True, indent=2))
