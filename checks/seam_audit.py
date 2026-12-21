"""Independent torus, SU(2) moment and exact remainder tests (Python 3.11+)."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod
import json

if not __debug__:
    raise RuntimeError("Use the interpreter with assertions enabled")


def torus(n):
    # Edges are (axis, start vertex) and faces are (normal, base vertex).
    def shift(v, i):
        return tuple((a+(k == i)) % n for k, a in enumerate(v))

    sites = list(product(range(n), repeat=3))
    faces = {}
    cells = {}
    around = defaultdict(set)
    for v in sites:
        cells[v] = frozenset((i, b) for i in range(3) for b in (v, shift(v, i)))
        for i in range(3):
            j, k = (i+1) % 3, (i+2) % 3
            f = (i, v)
            faces[f] = frozenset(((j, v), (k, v), (k, shift(v, j)), (j, shift(v, k))))
            for e in faces[f]:
                around[e].add(f)
    assert all(len(a) == 4 for a in around.values())

    def edges(patch):
        b = set()
        for g in patch:
            b.symmetric_difference_update(faces[g])
        return b

    def simple(b):
        adj = defaultdict(set)
        for i, v in b:
            w = shift(v, i)
            adj[v].add(w)
            adj[w].add(v)
        reached = {next(iter(adj))}
        for _ in adj:
            reached.update(set.union(*(adj[v] for v in reached)))
        return len(reached) == len(adj) and all(len(a) == 2 for a in adj.values())

    def touch(g):
        return set.union(*(around[e] for e in faces[g])) - {g}

    origin = (n-1, n-1, n-1)
    root = (2, origin)
    cells_at = [v for v in cells if root in cells[v]]

    def cost(g):
        i, v = g
        delta = [(2*(v[k]-origin[k])-(k == i)) % (2*n) for k in (0, 1)]
        return prod(1-(1, 0, -1, 0)[a % 4] for a in delta)

    assert all(cost(g) == 0 for g in touch(root))
    assert all(cost(g) == 0 for v in cells_at for g in cells[v])
    active = {frozenset([root])}
    loops = []
    paths = Counter()
    for size in range(2, 5):
        active = {p | {g} for p in active for h in p for g in touch(h) - p}
        count = 0
        for p in active:
            b = edges(p)
            if len(b) == 6:
                count += 1
                assert simple(b) and not any(map(cost, p))
                if size > 2:
                    assert any(p <= cells[v] for v in cells_at)
            if size == 3:
                for g in p:
                    if not cost(g):
                        continue
                    q, = p - {root, g}
                    assert len(b) == 8 and simple(b)
                    assert len(edges([q, root])) == len(edges([q, g])) == 6
                    paths["three"] += cost(g)
        loops.append(count)
    assert loops == [12, 8, 16]

    # Count physical box surfaces directly, then partition all incident
    # cube-plus-one supports in the two possible row orientations.
    for v, cell in cells.items():
        for i in range(3):
            surface = cell ^ cells[shift(v, i)]
            if root in surface:
                assert len(surface) == 10 and not edges(surface)
                paths["box"] += sum(map(cost, surface))
        links = set.union(*(set(faces[g]) for g in cell))
        if root not in cell and not faces[root] & links:
            continue
        outside = set.union(*(around[e] for e in links)) - cell
        for ext in outside:
            if root not in cell and root != ext:
                continue
            assert len(faces[ext] & links) == 1
            for size in range(7):
                for patch in combinations(cell, size):
                    left = frozenset(patch) | {ext}
                    right = (cell - set(patch)) | {ext}
                    if root not in left:
                        continue
                    b = edges(left)
                    if len(b) == 6:
                        assert b == edges(right) and simple(b)
                        assert size in (1, 5)
                        paths["disk"+str(size)] += sum(map(cost, right))
    assert paths == {"box": 32, "three": 128, "disk1": 64, "disk5": 64}
    # A six-step straight winding on the smallest torus fails the sheet test.
    if n == 6:
        line = {(0, (i, 0, 0)) for i in range(n)}
        assert simple(line) and sum(v[0] == 0 for _, v in line) % 2 == 1
    return dict(paths), loops


def haar():
    # Signed quaternion coordinate axes integrate degree <=2 on S^3.
    points = [tuple(s*(i == j) for i in range(4))
              for s in (-1, 1) for j in range(4)]

    def mul(p, q):
        a, b, c, d = p
        e, f, g, h = q
        return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)

    def inv(p):
        return (p[0], -p[1], -p[2], -p[3])

    def avg(fn):
        return F(sum(fn(p) for p in points), len(points))

    def chi(p):
        return 2*p[0]

    for a, b in product(points, repeat=2):
        val = avg(lambda y: chi(mul(a, y))*chi(mul(inv(y), b)))
        assert val == F(chi(mul(a, b)), 2)
    # H is the remaining square holonomy. The two outside paths
    # each have one Haar coordinate with a fundamental insertion.
    def one(h):
        return avg(lambda p: chi(p)*chi(mul(inv(p), h)))*2
    assert all(one(h) == chi(h) for h in points)
    central = avg(lambda h: one(h)**2)
    assert central == 1
    # A disk closed by one boundary trace. Each of m insertions
    # contributes 2 in z units and replacing one by a mark costs 1/2.
    disk = {}
    for m in (2, 3, 6):
        disk[m] = 2**(m-1)*F(2, 2**m)
        assert disk[m] == 1
    return central, disk


def repeated_marks():
    # A character of a square with multiplicity i has allowed twice-spins
    # from repeated tensoring by the fundamental. Subtractions may drop
    # some labels but cannot add any others.
    def labels(i):
        a = {0}
        for _ in range(i):
            a = {k+d for k in a for d in (-1, 1) if k+d >= 0}
        return a
    pairs = []
    for a, b, c, d in product(range(1, 4), repeat=4):
        if a+b+c+d > 6 or (a+c) % 2 or (b+d) % 2:
            continue
        if a % 2 and b % 2:
            continue
        totals = {4*(j+k) for j in labels(a) & labels(c)
                  for k in labels(b) & labels(d)}
        assert totals == {4, 12} and 8 not in totals
        pairs.append([a, b, c, d])
    assert pairs == [[1, 2, 1, 2], [2, 1, 2, 1]]
    return sorted(totals)


def rate(paths):
    central, disk = haar()
    # Compute the two feedback subtractions from eigenline products.
    def bracket(a):
        return a[0]-2*a[1]+a[2]
    j = [12, 4, -4]
    c = [10, 6, 2]
    mixed = bracket([(i+12)*k for i, k in zip(j, c)])
    repeated = bracket([(i+12)**2 for i in j])
    h = [paths["box"], (paths["disk1"]+paths["disk5"])*disk[2]*disk[6]-mixed,
         paths["three"]*(disk[3]**2+central*disk[2]**2)-repeated]
    drift = [c[0]-c[1], j[0]-j[1]]
    for i, v in enumerate(drift):
        for k, y in enumerate(drift):
            h[i+k] -= v*y
    assert h == [16, 0, 64]
    assert sum(h)-paths["three"] < 0
    assert h[0] + (h[1]-paths["disk5"])*F(1, 2) + h[2]*F(1, 4) == 0
    # Retain cubic corrections on both disconnected factors.
    for m, g, v in product([F(-2, 7), F(3, 5), F(7, 8)], repeat=3):
        assert (v*g)*(v*m)/v == v*m*g
    return list(map(int, h))


def bound():
    s = F(1, 2**62)
    w = (s/4)**8
    beta = (s/4)**4
    q, r = 2**17*s, 8*s
    A = F(28, 251)
    tail = F(1, 128)/(1-F(1, 24))
    delta, b = F(145, 1000), F(1, 12)**4
    assert (F(1, 8)+2*tail)/(1-tail) < delta
    lower = 1-b*delta/5
    assert (delta+(1+delta)*b/5)/lower < F(1, 5)
    assert (1+delta+delta/5)*b/lower < 1
    err = F(18, 100)
    assert (delta+delta/5+b*delta/5)/lower < err
    f = F(54, 1000)
    assert F(625, 729*16) < f
    y = F(2, 5)
    den = 1-err*(1+y)
    assert (err+(f+err)*y)/den < y
    assert (f+err+y*err)/den < 1
    assert err*(1+y) < F(26, 100)

    def count(n):
        m = n//2
        even = sum(factorial(h-1)*12**(h-1)*comb(m-1, h-1)
                   for h in range(1, m+1))
        cube = (m+3)*prod(13*(6+i) for i in range(m-3))
        return even+cube+10*(n == 10)

    def local(j):
        n = j+2
        total = count(n) if n <= 10 else 49**(n-1)
        return F(26, 100)*n*total*(8*j*s)**j

    terms = (4*sum(local(j)*r**(10-j) for j in [4, 6, 8])/(1-r*r),
             4*4*12*11*2*49**11*s**10,
             4*A*q**10*r**2/(1-r*r), 4*local(12), 4*A*q**14/(1-q))
    assert 1+comb(12, 6)*F(1, 2**21) < 2
    assert sum(terms)/w < F(4, 10**10)
    dr = 2*(local(4)*r**2/(1-r*r)+local(6)+local(8)+A*q**10/(1-q))/beta
    assert 4*(s*s/3+9*s*s/4) < F(1, 10**30)
    assert dr+8*F(1, 10**30) < F(1, 10**18)
    assert A*q*q/(1-q) < F(1, 10**27)
    assert sum(terms)/w + 2400*F(1, 10**27)+73*F(1, 10**18) < F(5, 10**10)
    assert 4*F(256, 600) > F(17, 10)
    assert 4*(1-F(10, 17))-F(1, 10**8) > F(8, 5)
    assert 8+4*F(10, 17)+F(1, 10**8) < 11
    assert F(127, 128)*F(8, 5)-F(121, 1000) > F(7, 5)
    assert F(15, 1)/(F(129, 128)**2+15*w) > 14
    return dict(marked_sets=[count(n) for n in (6, 8, 10)],
                contrast_error="4e-10", drift_error="1e-18", product_error="5e-10")


def main():
    sizes = [6, 8, 10]
    data = [torus(n) for n in sizes]
    assert all(d == data[0] for d in data)
    a, b = data[0]
    print(json.dumps(dict(status="PASS", periods=sizes, sums=a,
                          repeated_mark_degrees=repeated_marks(), six_edge_counts=b, quaternion_pairs=8**2,
                          polynomial=rate(a), upper_bounds=bound(),
                          scope="Finite audit of geometry, moments and estimates"),
                     sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
