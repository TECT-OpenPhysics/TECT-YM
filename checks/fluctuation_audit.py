"""Independent exact finite controls. No sampling of a Wilson path."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product, combinations
import json


def lattice(n):
    # Enumerate boundaries by walking them. Keep parallel incidences.
    def face(x, i, j):
        edges = []
        a = list(x)
        for k, sign in ((i, 1), (j, 1), (i, -1), (j, -1)):
            if sign < 0:
                a[k] = (a[k]-1) % n
            edges.append((tuple(a), k))
            if sign > 0:
                a[k] = (a[k]+1) % n
        assert tuple(a) == x and len(set(edges)) == 4
        return edges

    def color(x):
        def c(i):
            return 2 if n % 2 and i == n-1 else i % 2
        return (c(x[1])+c(x[2])) % 3

    subsets, pairs = Counter(), Counter()
    xy = defaultdict(list)
    for x in product(range(n), repeat=3):
        for i, j in combinations(range(3), 2):
            f = face(x, i, j)
            for a, b in combinations(f, 2):
                pairs[frozenset((a, b))] += 1
            if i == 0:
                assert color(f[0][0]) != color(f[2][0])
            if (i, j) != (0, 1):
                continue
            for e in f:
                xy[e].append(f)
            for k in range(1, 5):
                for sub in combinations(f, k):
                    subsets[frozenset(sub)] += 1
    degree = Counter()
    for pair, m in pairs.items():
        for e in pair:
            degree[e] += m
    assert len(degree) == 3*n**3 and set(degree.values()) == {12}
    assert max(pairs.values()) == (2 if n == 2 else 1)
    shared = Counter()
    for f, mult in subsets.items():
        assert mult in (1, 2)
        if mult == 2:
            shared[len(f)] += 1
    assert shared[1] == 2*n**3
    assert shared[2] == (n**3 if n == 2 else 0)
    assert not shared[3] and not shared[4]
    for (x, k), (f, g) in xy.items():
        if k == 0:
            assert all(e not in g for e in f if e[1] == 1)
    return dict(shared_links=shared[1], shared_pairs=shared[2],
                colors=sorted(Counter(color(x) for x, k in degree if k == 0).values()))


def response():
    # Distance transport on a two-point space equals moved mass.
    # Finite analogue of replacing a single coordinate in an optimal coupling.
    src, dst = [3, 2], [1, 4]
    costs = []
    for a, b, c, d in product(range(6), repeat=4):
        if [a+b, c+d] == src and [a+c, b+d] == dst:
            costs.append(b+c)
    assert min(costs) == abs(src[0]-dst[0])
    # Solve a weighted influence problem exactly, including two parallel terms.
    nodes = list(product(range(3), repeat=2))
    size = len(nodes)
    B = [[F(0) for _ in nodes] for _ in nodes]
    for i, (x, h) in enumerate(nodes):
        for j, (y, k) in enumerate(nodes):
            if x == y and abs(h-k) == 1:
                B[i][j] = F(1, 8)
            if h == k and abs(x-y) == 1:
                B[i][j] = F(1+int(x+y == 1), 8)
    q = max(map(sum, B))
    assert 0 < q < 1
    aug = [[int(i == j)-B[i][j] for j in range(size)]
           + [F(int(i == j)) for j in range(size)] for i in range(size)]
    for i in range(size):
        pivot = aug[i][i]
        aug[i] = [x/pivot for x in aug[i]]
        for j in range(size):
            if i != j:
                aug[j] = [x-aug[j][i]*y for x, y in zip(aug[j], aug[i])]
    G = [row[size:] for row in aug]
    for i, (x, h) in enumerate(nodes):
        for j in range(size):
            assert G[i][j] >= 0
            assert G[i][j] == int(i == j) + sum(B[i][k]*G[k][j] for k in range(size))
        for b, delay in product(range(4), repeat=2):
            tail = sum(G[i][j] for j, (y, k) in enumerate(nodes)
                       if abs(y-x) >= b and abs(k-h) >= delay)
            assert tail <= q**(b+delay)/(1-q)
    assert G[0][0] > 1 and G[0][1] > B[0][1]  # one-hop truncation fails
    return dict(size=size, row_max=str(q), diagonal=str(G[0][0]))


def conditional():
    # Tilted signed-axis law with a Haar-moment component and maximal
    # opposing contamination. These vectors integrate quadratics exactly.
    axes = [tuple(s*int(i == j) for j in range(4))
            for i, s in product(range(4), (-1, 1))]
    def dot(a, b):
        return sum(x*y for x, y in zip(a, b))
    def weight(a, point, d):
        return d/len(axes) + (1-d)*int(a == point)
    fixed = axes[0]
    for d in (F(1, 17), F(1, 2), F(1)):
        lower = F(0)
        for u in axes:
            w = tuple(a+b for a, b in zip(fixed, u))
            for point in axes:
                mean = sum(weight(v, point, d)*dot(v, w) for v in axes)
                var = sum(weight(v, point, d)*(dot(v, w)-mean)**2 for v in axes)
                assert var >= d*dot(w, w)/4
            lower += weight(u, axes[1], d)*dot(w, w)
        assert lower == 2*d
    assert dot(fixed, axes[1]) == -1
    # Dropping the marginal weights changes a conditional square.
    # g has unequal probabilities. Given g, x,y are iid signs.
    law = {}
    for g, x, y in product((-1, 1), repeat=3):
        a = F(1, 2) if g == 1 else F(-1, 4)
        law[g, x, y] = F(2+g, 4)*(1+a*x)*(1+a*y)/4
    def avg(f):
        return sum(p*f(*k) for k, p in law.items())
    assert sum(law.values()) == 1
    center = avg(lambda g, x, y: x)
    def m(g):
        return (F(1, 2) if g == 1 else F(-1, 4)) - center
    first = avg(lambda g, x, y: (x-center)*(y-center))
    assert first == avg(lambda g, x, y: m(g)**2)
    assert first != (m(1)**2+m(-1)**2)/2
    assert first != avg(lambda g, x, y: (x-center)**2)
    return dict(mean=str(center), first=str(first))


def auxiliary():
    # Compare exponents and the first two noise cumulants, not a truncation
    # of either infinite distribution. Includes zero Poisson intensities.
    unit = [tuple(F(i == j) for j in range(4)) for i in range(4)]
    unit += [tuple(-u for u in v) for v in unit]
    unit += [tuple(F(s, 2) for s in v) for v in product((-1, 1), repeat=4)]
    tested = 0
    for t, x, y in product((F(1, 9), F(1), F(13, 10)), unit, unit):
        dot = sum(a*b for a, b in zip(x, y))
        gaussian = t*sum((a+b)**2 for a, b in zip(x, y))/2
        assert gaussian == t + t*dot
        assert gaussian != t*dot
        norm, exponent = 0, 0
        for a, b in zip(x, y):
            pos = t*(1+a)*(1+b)/2
            neg = t*(1-a)*(1-b)/2
            assert min(pos, neg) >= 0 and (pos-neg)/t-b == a
            norm += (pos+neg)/t**2
            exponent += t-pos-neg
        assert norm == (4+dot)/t <= 5/t
        assert exponent == -t*dot
        tested += 1
    # One link on a finite axis set, t=log(2). Vary B0 so the
    # stationary marginal is nonuniform. Engineer the Perron pair.
    axes = unit[:8]
    def kernel(x, y):
        return F(2)**int(sum(a*b for a, b in zip(x, y)))
    base = {x: i+1 for i, x in enumerate(axes)}
    z = sum(kernel(x, axes[0]) for x in axes)/len(axes)
    row = {x: sum(base[y]*kernel(x, y) for y in axes)/len(axes)/z for x in axes}
    eigen = sum(base[x]*row[x] for x in axes)/len(axes)
    pi = {x: base[x]*row[x]/len(axes)/eigen for x in axes}
    joint = {(x, y): base[x]*base[y]*kernel(x, y)/len(axes)**2/z/eigen
             for x, y in product(axes, repeat=2)}
    assert sum(joint.values()) == 1 and eigen != 1 and z != 1
    assert sum(v*eigen for v in joint.values()) != 1
    assert sum(v*z for v in joint.values()) != 1
    assert all(sum(joint[x, y] for y in axes) == pi[x] for x in axes)
    P = {(x, y): p/pi[x] for (x, y), p in joint.items()}
    assert all(sum(pi[x]*P[x, y] for x in axes) == pi[y] for y in axes)
    two = {(x, y): sum(P[x, w]*P[w, y] for w in axes) for x, y in joint}
    assert P != two
    return dict(cases=tested, z=str(z), perron=str(eigen))


def subset_energy():
    # Quaternion basis labels modulo sign multiply by XOR. Squared real
    # parts count exactly the assignments contributing to each subset.
    energies = []
    for order in range(1, 5):
        counts = Counter()
        for indices in product(range(4), repeat=order):
            target = 0
            for i in indices:
                target ^= i
            counts[target] += 1
        assert set(counts) == set(range(4))
        assert set(counts.values()) == {4**(order-1)}
        energies.append(counts[0]*len(list(combinations(range(4), order))))
    for u in (F(10, 13), F(1), F(5), F(101)):
        noise = 2*sum(v*u**i for i, v in enumerate(energies, 1))
        assert noise == ((1+4*u)**4-1)/2
        assert noise < 2*((1+5*u)**4-1) < 5*(1+4*u)**4
    # Full shared-noise count at identity. For two xy faces sharing two
    # opposite links at period two, the quadratic contraction survives.
    # Both links are reversed in the other face, preserving the scalar part.
    cross = 0
    for a, b in product(range(4), repeat=2):
        scalar = int(a == b)  # Re(e_a conjugate(e_b))
        reversed_scalar = int(a == b)
        cross += scalar*reversed_scalar
    assert cross == 4
    # A reversed non-unit scalar input must be conjugated, not inverted.
    assert sum((F(-2), F(4)))/2 == 1
    assert (F(-1, 2)+F(1, 4))/2 != 1
    return energies


def spectral():
    r = F(15, 16)
    support = [F(0), F(1, 4), r]
    weights = [F(1, 3), F(1, 2), F(1, 6)]
    def m(k):
        return sum(w*x**k for x, w in zip(support, weights))
    def norm(c, delay):
        return sum(a*b*m(i+j+delay) for i, a in enumerate(c)
                   for j, b in enumerate(c))
    count = 0
    for c in product((-1, 0, 1), repeat=4):
        v = norm(c, 0)
        assert 0 <= norm(c, 1) <= r*v
        assert 0 <= norm(c, 2) <= r*r*v
        count += 1
    null = [0, r/4, -(r+F(1, 4)), 1]
    assert norm(null, 0) == norm(null, 2) == 0
    assert m(0) != m(2)  # difference kernel would make shift isometric
    assert all(m(k)**2 <= m(k-1)*m(k+1) for k in range(1, 16))
    p = m(1)/m(0)
    assert sum(w for w, x in zip(weights, support) if 2*x >= p) >= m(0)*p/(2*r-p)
    for j in (2, 4, 16, 256):
        assert p/2-1/F(16*j) < p/2
        edge = max(x for x, w in [(r, F(1, j)), (p, 1-F(1, j))] if w)
        assert edge == r > p
        for k in range(1, 10):
            moment = (r**k+(j-1)*p**k)/j
            assert 0 < moment-p**k <= F(1, j)
    for length in range(1, 9):
        for shift in range(-3, 4):
            points = set(range(length))
            counts = Counter(y+shift-x for x, y in product(points, repeat=2))
            assert sum(counts.values()) == length**2
            for x in range(-12, 13):
                assert counts[x] == max(0, length-abs(shift-x))
    return dict(forms=count, cutoff=str(p/2), delays=15)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print(json.dumps(dict(periods={str(n): lattice(n) for n in range(2, 8)},
                          transport=response(), conditioning=conditional(),
                          auxiliary=auxiliary(), variance=subset_energy(),
                          spectral=spectral()), indent=2, sort_keys=True))
