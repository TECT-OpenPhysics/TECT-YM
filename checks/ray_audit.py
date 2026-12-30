"""Independent finite tests for the joint ray limit. Use ordinary Python."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def channel(x):
    return (1+x)/4 + (1+x)**2/(4*(1-x))


def symmetric():
    for v in (Q(1, 16), Q(1, 100), Q(1, 10**20)):
        j = 2*v/3
        b = v*v
        assert channel(1/b)+channel(b) == 0 and channel(b) != 0
        actual = (channel(1/b)+channel(v)/4+3*channel(v*j)/4)/4
        d = lambda x: x/(1-x)
        assert actual == (d(v)+3*d(v*j)-4*d(b))/16
    # Haar second moments in four real coordinates.
    singlet = sum(Q(i == j, 4)**2 for i, j in product(range(4), repeat=2))
    assert singlet == Q(1, 4)


def cube():
    # Sum fundamental colors on six oriented cycles after edge contraction.
    faces = []
    for i, side in product(range(3), range(2)):
        j, k = (i+1) % 3, (i+2) % 3
        cycle = []
        for y, z in [(0, 0), (1, 0), (1, 1), (0, 1)]:
            v = [0]*3
            v[i], v[j], v[k] = side, y, z
            cycle.append(tuple(v))
        faces.append(cycle if side else cycle[::-1])
    edges = {}
    for f, cycle in enumerate(faces):
        for a, b in zip(cycle, cycle[1:]+cycle[:1]):
            assert (a, b) not in edges
            edges[a, b] = f
    classes = [{(f, v)} for f, cycle in enumerate(faces) for v in cycle]
    for (a, b), f in edges.items():
        g = edges[b, a]
        for v in [a, b]:
            groups = [s for s in classes if (f, v) in s or (g, v) in s]
            for s in groups:
                classes.remove(s)
            classes.append(set.union(*groups))
    assert len(classes) == 8 and len(edges) == 24
    assert all(len(s) == 3 for s in classes)
    return Q(2**len(classes), 2**(len(edges)//2+4))


def periodic(n):
    def move(v, j):
        return tuple((x+(i == j)) % n for i, x in enumerate(v))
    def square(v, i):
        j, k = (i+1) % 3, (i+2) % 3
        return {(v, j), (v, k), (move(v, j), k), (move(v, k), j)}
    def center(v, i):
        return tuple(2*x+(j != i) for j, x in enumerate(v))
    def lifts(d):
        d %= 2*n
        if d == n:
            return [-n, n]
        return [d if d < n else d-2*n]
    origin = (0, 0, 0)
    g = square(origin, 0)
    cubes = [origin, (n-1, 0, 0)]
    neighbors = [Counter(), Counter()]
    ties = 0
    for v, i in product(product(range(n), repeat=3), range(3)):
        delta = [a-b for a, b in zip(center(v, i), center(origin, 0))]
        for j, x in enumerate(delta):
            for y in lifts(x):
                assert (x-y) % (2*n) == 0
                assert (y % 2) == ((j == 0) != (j == i))
            ties += len(lifts(x))-1
        if i == 0 and v == origin:
            continue
        incidence = (len(g & square(v, i)),
                     sum(v in (w, move(w, i)) for w in cubes))
        for table, count in zip(neighbors, incidence):
            assert count <= 1
            if count:
                table[i, tuple(lifts(x)[0] for x in delta)] += 1
    for a, table in enumerate(neighbors):
        expected = Counter()
        for j in range(3):
            if (j == 0) == bool(a):
                for sign in (-2, 2):
                    expected[0, tuple(sign*(i == j) for i in range(3))] += 1
        for j, u, v in product([1, 2], (-1, 1), (-1, 1)):
            expected[j, tuple(u*(i == 0)+v*(i == j) for i in range(3))] += 1
        assert table == expected
    assert ties > 0
    return ties


def planes(q):
    # The two groups give a 2 by 2 matrix. Expand its radical at zero.
    seconds = []
    for m in [1, 2]:
        a, b, c = 3, q-m, (3-m)*q
        # sqrt(9+(6b-4c)z+b^2 z^2)
        x = (6*b-4*c)/6
        y = (b*b-x*x)/6
        assert (x+b)/2 == m*(q/3-1)
        seconds.append(y/2)
    value = 4*(seconds[1]-2*seconds[0])
    assert value == 8*q*(3-q)/27
    return value


def top(q, xyz):
    # Bisection by all principal minors. Includes repeated largest roots.
    scale = 2**52
    den = q.denominator
    # Coordinates are multiples of 1/4. Scale the matrix by 4*den.
    a = [4*den+(q.numerator-den)*x for x in xyz]
    c = [4-x for x in xyz]
    pair = [den**2*c[(i+1) % 3]*c[(i+2) % 3] for i in range(3)]
    def upper(h):
        v = [h-scale*u for u in a]
        if min(v) < 0:
            return False
        if any(v[(i+1) % 3]*v[(i+2) % 3] < scale**2*pair[i] for i in range(3)):
            return False
        return (v[0]*v[1]*v[2]-scale**2*sum(b*d for b, d in zip(v, pair))
                -2*(scale*den)**3*c[0]*c[1]*c[2]) >= 0
    low, high = 0, 20*den*scale
    assert not upper(low) and upper(high)
    while high-low > 1:
        mid = (low+high)//2
        if upper(mid):
            high = mid
        else:
            low = mid
    return high


def reference():
    count = zeros = 0
    for q in [Q(1, 4), Q(3, 4), Q(1), Q(101, 100), Q(3, 2), Q(199, 100)]:
        roots = {p: top(q, p) for p in product(range(5), repeat=3)}
        for x, y, z in product(range(5), range(1, 5), range(1, 5)):
            diff = roots[x, y, z]+roots[x, 0, 0]-roots[x, y, 0]-roots[x, 0, z]
            if q <= 1 and x == 0 and y == z == 4:
                assert diff == 0
                zeros += 1
            else:
                assert diff > 2
            count += 1
    return count, zeros


def budget():
    # Total doubled length <= 3n. |cos(d arccos sqrt(1-z))|
    # on |z| <= 1/16 is bounded by (129/100)^d.
    b = Q(129, 100)
    assert (b-Q(1, 4))**2 > Q(17, 16)
    s, t = Q(1, 2**62), Q(1, 10**14)
    m = Q(28, 223)
    assert (Q(174, 100))**2 > 3 and 2**17*b**3*s < Q(1, 2)
    c = Q(174, 100)*64*m
    ct, cs = 3*10**24, 14*10**33
    assert c*32*2**68*b**12 < ct and c*2*2**102*b**18 < cs
    assert 3*(2*Q(1, 31)+Q(1, 31)**2)+Q(2, 16) < Q(33, 100)
    assert ct*t*t+cs*s*s < Q(1, 100)
    assert Q(3, 2)/(Q(3, 2)-Q(34, 100)) < Q(13, 10)
    factor = 4*16**2*Q(13, 10)*Q(16, 15)
    assert factor*ct+4 < 5*10**27 and factor*cs < 2*10**37
    assert Q(1, 12)+Q(8, 16)/(1-Q(1, 256)) < 1


def main():
    symmetric()
    coeff = cube()
    assert coeff == Q(1, 256)
    ties = {n: periodic(n) for n in [6, 7, 8, 9]}
    values = {}
    for r in [Q(0), Q(1, 10**10), Q(1, 2), Q(1), Q(2)]:
        u = r*r
        value = planes(2/(1+u))
        assert value == Q(16, 27)*(1+3*u)/(1+u)**2
        if r:
            assert Q(16, 27)*(1+u) > value
        values[str(r)] = str(value)
    assert planes(Q(1)) == planes(Q(2)) and planes(Q(1)) != Q(2, 3)
    budget()
    count, zeros = reference()
    assert (count, zeros) == (480, 3)
    print(json.dumps(dict(cube=str(coeff), ties=ties, origins=values,
                          reference_tests=count, reference_zeros=zeros,
                          scope="Finite checks only, no physical simulation"),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
