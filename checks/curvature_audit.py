"""Exact finite controls for the curvature audit. Python 3.12, no data files."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def quaternion(a, b):
    # Signed basis numbers 1,i,j,k represented by 1,2,3,4.
    i, j = abs(a)-1, abs(b)-1
    neg = i != 0 and j != 0 and (i == j or (i-j) % 3 == 1)
    return (-1 if (a*b < 0) != neg else 1) * (1+(i ^ j))


def cube_haar():
    # Tree from a vertex to its parent with the lowest set bit removed.
    tree = {tuple(sorted((v, v & (v-1)))) for v in range(1, 8)}
    words = []
    for normal in (1, 2, 4):
        a, b = sorted({1, 2, 4}-{normal})
        for z in (0, normal):
            w = [z, z+a, z+a+b, z+b, z]
            words.append(list(zip(w, w[1:])))
    def pair(a, b):
        return min(a, b), max(a, b)

    edges = Counter(pair(a, b) for w in words for a, b in w)
    assert len(edges) == 12 and set(edges.values()) == {2}
    chords = sorted(set(edges)-tree)
    assert len(chords) == 5
    supports = [set(pair(a, b) for a, b in w) for w in words]
    for k in range(1, 6):
        for chosen in combinations(supports, k):
            boundary = set()
            for c in chosen:
                boundary ^= c
            assert len(boundary) in ({4} if k in (1, 5) else {6, 8})
    total = 0
    for args in product(range(1, 5), repeat=len(chords)):
        state = dict(zip(chords, args))
        factor = 1
        for w in words:
            r = 1
            for a, b in w:
                q = state.get(pair(a, b), 1)
                r = quaternion(r, q if a < b or q == 1 else -q)
            factor *= (r if abs(r) == 1 else 0)
        total += factor
    # Product of half traces. Convert the two external traces.
    mixed = Q(4*total, 4**len(chords))
    assert mixed == Q(1, 256)
    return dict(samples=4**len(chords), amplitude=str(mixed))


def height_test(target):
    # Direct clocks on the cube adjacency graph. For a fixed delay n,
    # cost is half the total variation over edges minus 2n.
    labels = [0, target]+[i for i in range(6) if i not in (0, target)]
    pairs = [(a, b) for a, b in combinations(range(6), 2)
             if labels[a]//2 != labels[b]//2]

    def cost(n, heights):
        times = (0, n)+heights
        h = sum(abs(times[a]-times[b]) for a, b in pairs)-4*n
        assert h >= 0 and h % 2 == 0
        return h//2

    order = 8
    coeff = [0]*(order+1)
    shapes = 0
    for h in product(range(order+1), repeat=4):
        if min(h):
            continue
        e = cost(order, h)
        assert e >= max(h)
        assert e == cost(order+4, tuple(i+2 for i in h))
        if e <= order:
            coeff[e] += 1
        shapes += 1

    # Each level between internal times has excess exponent one or two.
    # Multiplying the generating function by (1-x^2)^3 gives degree <=6.
    numerator = [sum((-1)**j*comb(3, j)*coeff[i-2*j]
                     for j in range(4) if i >= 2*j) for i in range(order+1)]
    expected = ([1, 12, 39, 56, 39, 12, 1] if target == 1
                else [1, 8, 26, 36, 26, 8, 1])
    assert numerator == expected+[0, 0], numerator

    # Include both infinite tails through a fixed power. An overhang of
    # length h costs at least 2h. Count all absolute insertion positions.
    degree = 6
    counts = []
    outside = []
    for n in range(degree+3):
        row, ext = Counter(), Counter()
        for h in product(range(-degree//2, n+degree//2+1), repeat=4):
            e = cost(n, h)
            assert e >= max(h)-min(h)
            assert e >= 2*(max(0, -min(h))+max(0, max(h)-n))
            if e <= degree:
                row[e] += 1
                if min(h) < 0 or max(h) > n:
                    ext[e] += 1
        counts.append(row)
        outside.append(ext)
    assert outside[-1] == outside[-2] == outside[-3] and outside[-1]
    for n in range(degree, len(counts)-1):
        assert [counts[n+1][i]-counts[n][i] for i in range(degree+1)] == coeff[:degree+1]
    return dict(shapes=shapes, numerator=numerator[:7], slope=coeff,
                outside_at_last_delay=sum(outside[-1].values()))


def add(v, i, step=1):
    return tuple(x+step*(k == i) for k, x in enumerate(v))


def torus(n):
    def wrap(v):
        return tuple(x % n for x in v)

    def center(face):
        v, i = face
        return tuple(2*x+(k != i) for k, x in enumerate(v))

    def axes(d):
        z = d % (2*n)
        return (-n, n) if z == n else (z if z < n else z-2*n,)

    def lifts(f, g):
        raw = tuple(y-x for x, y in zip(center(f), center(g)))
        values = list(product(*(axes(a) for a in raw)))
        assert all(all((u-v) % (2*n) == 0 for u, v in zip(t, raw)) for t in values)
        return values

    links = {}
    inc = defaultdict(set)
    for p in product(range(n), repeat=3):
        for i in range(3):
            j, k = sorted({0, 1, 2}-{i})
            f = (p, i)
            links[f] = {(p, j), (p, k), (wrap(add(p, j)), k), (wrap(add(p, k)), j)}
            for e in links[f]:
                inc[e].add(f)
    assert set(map(len, inc.values())) == {4}
    root = ((0, 0, 0), 0)
    ties = 0
    for g in links:
        w = lifts(root, g)
        assert set(w) == {tuple(-x for x in t) for t in lifts(g, root)}
        if len(w) > 1:
            ties += 1
            for j in range(3):
                if abs(w[0][j]) == n:
                    assert sum(t[j] for t in w) == 0
                    assert sum(t[j]**2 for t in w) == n*n*len(w)
                    assert w[0][j] != 0  # a one-sided tie has a false first moment
        for j in range(3):
            p, i = g
            refl = (add(p, j, (root[1] != j)-(i != j)-2*p[j]), i)
            assert set(lifts(root, (wrap(refl[0]), i))) == {
                add(t, j, -2*t[j]) for t in w}
    # Connected active sets, rooted at one source. Include any output
    # face supported on the link union, whether inserted or not.
    current = {frozenset([root])}
    sizes = []
    radii = []
    for k in range(1, 5):
        sizes.append(len(current))
        nxt, radius = set(), 0
        for group in current:
            edges = set.union(*(links[f] for f in group))
            around = set.union(*(inc[e] for e in edges))
            for f in around:
                if links[f] <= edges:
                    d = max(map(abs, lifts(root, f)[0]))
                    radius = max(radius, d)
                    assert d <= 2*k
                if k < 4 and f not in group:
                    nxt.add(group | {f})
        radii.append(radius)
        current = nxt
    # Direct link incidences and opposite neighbors, all three normals.
    diag = [0, 0, 0]
    for i in range(3):
        f = (root[0], i)
        for g in set.union(*(inc[e] for e in links[f]))-{f}:
            delta, = lifts(f, g)
            diag[0] += delta[0]**2
            if g[1] != i:
                diag[1] += delta[0]**2
        for sign in (-1, 1):
            delta, = lifts(f, (wrap(add(root[0], i, sign)), i))
            diag[2] += delta[0]**2
    assert diag == [32, 16, 8]
    return dict(ties=ties, clusters=sizes, twice_radius=radii)


def margins():
    R, s, Q0 = Q(1, 2**17), Q(1, 2**62), Q(4, 3)
    q = s/R
    assert Q0-4096*R >= Q(5, 4)
    assert 12*Q0**4*8 < 4096/Q0 and 48*Q0**4*R < Q(1, 32)
    d = 72*Q(64, 5)*Q0**4*R
    e = d/(Q(7, 32)-d)
    row = 4*d*(1+e)/(1-e)
    assert d == Q(1, 45) and row == Q(28, 251)
    for w, h, m in [(25, 49, 15), (32, 128, 13)]:
        assert row*128*w*50*s**2/R**4 < Q(1, 2**m)
        assert row*h*64*s**2/(3*R**6*(1-2*q)) < Q(1, 2**m)
    assert Q(24*3**4, 2**4) < 256  # log(2) > 2/3
    assert Q(1, 24)+Q(2*9*256, 24*2**13) < Q(1, 8)
    assert Q(1, 2)+Q(3, 2**15) < 1
    assert Q(1, 15)+Q(2, 2**13) < Q(1, 8)
    assert Q(1, 6)-Q(1, 2**15) > Q(129, 128*7)
    assert Q(2, 9)+Q(1, 2**15) < Q(127, 128*4)
    assert Q(5, 4)*Q(128, 127) < 2
    assert Q(3, 1)*Q(128, 127)+Q(128, 127)**2/(1-Q(128, 127*64)) < 16
    # Differentiating the transfer rate without its denominator fails.
    for step in (Q(1, 17), Q(1, 8), Q(1, 3)):
        a, ell, r, b = Q(5, 7), Q(2, 3), Q(127, 128), Q(1, 256)
        loss = step*b
        hessian = loss/(a*r*b)
        assert hessian == step/(a*r) and hessian != loss/a
        assert 1/(ell**2*hessian) == a*r/(step*ell**2)
    for n in range(15, 120):
        j = (n-3)//2
        assert 2*(j+1) < n <= 2*(j+2)
        # Alias 1-cos(Np) vanishes on the grid, its normalized curvature is 1.
        assert Q(n**2, n*n) == 1 and all(n*k % n == 0 for k in range(n))
    return dict(row=str(row), moment="1/32768", exponential="1/8192")


def main():
    reports = {n: torus(n) for n in range(3, 10)}
    assert reports[8]["clusters"] == reports[9]["clusters"]
    print(json.dumps(dict(periods=reports, haar=cube_haar(), margins=margins(),
                          adjacent=height_test(2), opposite=height_test(1)),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
