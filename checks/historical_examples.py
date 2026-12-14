"""Small exact examples for the six historical notes. Python standard library."""

from fractions import Fraction as Q
from itertools import permutations, product


def require(condition, case):
    if not condition:
        raise AssertionError(case)


def heat():
    # Difference quotients detect the monotonicity and convexity obstructions.
    def f(x, shift):
        return Q(1, 1 + (x - shift)**2)

    require(f(1, 1) > f(0, 1), "increasing below the shift")
    h = Q(1, 4)
    require(f(0, 0) + f(2*h, 0) < 2*f(h, 0), "convexity violation")
    for b, a in product([Q(1), Q(3, 2)], [Q(1), Q(1, 2)]):
        off = 2/a**2
        determinant = (b+off)**2 - off**2
        cross = off/determinant
        require(cross == (1/b - 1/(b+2*off))/2 > 0, "time reflection")


def blocking():
    # Adjoint half turns in SO(3) along block paths.
    signs = [(x, y, x*y) for x, y in product([-1, 1], repeat=2)] * 4
    for i, j in product(range(3), repeat=2):
        value = sum(Q(g[i]*g[j], 16) * int(i == j) for g in signs)
        require(value == int(i == j), "coisometry")
    # First nonzero two-hop order on a periodic line.
    for n in (7, 10):
        seen, reached = {}, {0}
        for order in range(n):
            for x in reached:
                seen.setdefault(x, order)
            reached = {(x+d) % n for x in reached for d in range(-2, 3)}
        require(all(seen[x] == (min(x, n-x)+1)//2 for x in range(n)), "range two")


def symmetry():
    p = [Q(i, 10) for i in (1, 2, 3, 4)]
    avg = [(x+p[i ^ 1])/2 for i, x in enumerate(p)]
    for obs in ([1, 1, 0, 0], [2, 2, -1, -1]):
        require(sum((x-y)*z for x, y, z in zip(p, avg, obs)) == 0, "invariance")
    require(p[0] != avg[0], "noninvariant mark")
    scales = [Q(1), Q(1, 2), Q(3, 4), Q(1)]
    price = Q(1)
    for a, b in zip(scales, scales[1:]):
        price *= a/b
    require(price == scales[0]/scales[-1], "telescoping")


def twist():
    def ratio(t, u):
        return Q(t-u, t+u)

    projected = ratio(3, 1)/ratio(5, 3)
    twisted = Q(5, 3)/Q(3, 1)
    require(projected == 2 and twisted == Q(5, 9) and projected != twisted,
            "logarithm before projection")


def bands():
    # Overlap of two normalized selectors, each supported on four cycles.
    x = [Q(i < 4, 2) for i in range(6)]
    y = [Q(i >= 2, 2) for i in range(6)]
    affinity = sum(u*v for u, v in zip(x, y))
    require(sum((u-v)**2 for u, v in zip(x, y)) == 2*(1-affinity), "cycle affinity")
    steps = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    for n in (9, 10, 12):
        def moment(k):
            return sum(all(sum(c) % n == 0 for c in zip(*path))
                       for path in product(steps, repeat=k))
        a, b, c, d = (moment(k) for k in range(1, 5))
        require((a, b, c, d) == (0, 4, 0, 36), "transverse walks")
        require(2*(d-b*b) == 40, "quadratic time coefficient")


def directions():
    flags = set(permutations((2, 1, 0)))
    vertices = {tuple(s*x for s, x in zip(signs, v))
                for v in flags for signs in product([-1, 1], repeat=3)}
    def adjacent(x, y):
        return sum((a-b)**2 for a, b in zip(x, y)) == 2
    require(len(vertices) == 24, "Kelvin states")
    require(all(sum(adjacent(x, y) for y in vertices) == 3 for x in vertices), "degree")
    squares = [{v for v in vertices if v[i] == 2*s}
               for i in range(3) for s in (-1, 1)]
    hexagons = [{v for v in vertices if sum(x*s for x, s in zip(v, signs)) == 3}
                for signs in product([-1, 1], repeat=3)]
    for faces, length, count in ((squares, 4, 1), (hexagons, 6, 2)):
        require(all(len(f) == length and all(sum(adjacent(x, y) for y in f) == 2
                    for x in f) for f in faces), "face incidence")
        require(all(sum(x in f for f in faces) == count for x in vertices), "memberships")
    for n, d in product((1, 2, 5), (2, 3)):
        blocks = [range(k*d, (k+1)*d) for k in range(n)]
        require([x for part in blocks for x in part] == list(range(n*d)), "disjoint")
        require([0 in part for part in blocks] == [k == 0 for k in range(n)], "seam")
        require(Q(1, 2)**n != Q(1, 2)**(n*d), "unequal powers")


if __name__ == "__main__":
    for example in (heat, blocking, symmetry, twist, bands, directions):
        example()
        print("PASS", example.__name__)
