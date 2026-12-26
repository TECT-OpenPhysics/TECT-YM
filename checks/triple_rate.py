"""Rational checks for the fixed-clock triple-seam coefficient."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product, permutations
from math import prod, factorial
import json


def d(z):
    return z / (1-z)


def e(z):
    return z / (1-z)**2


def mult(a, b):
    sign = 1 if a*b > 0 else -1
    a, b = abs(a), abs(b)
    if a == 1 or b == 1:
        return sign*a*b
    if a == b:
        return -sign
    return sign*(9-a-b)*(1 if (a, b) in ((2, 3), (3, 4), (4, 2)) else -1)


def corner_masses():
    # Private paths reduce to one Haar variable per face.
    # Quadratic in each variable even after taking a projector pairing.
    pts = range(1, 5)
    p = {}
    for subset in product((0, 1), repeat=3):
        values = Counter()
        for abc in product(pts, repeat=3):
            key = tuple(v for i, v in enumerate(abc) if not subset[i])
            for uvw in product(pts, repeat=3):
                t = 1
                for u, a, b in zip(uvw, abc, abc[1:]+abc[:1]):
                    r = mult(mult(a if a == 1 else -a, b), u)
                    t *= 2*r if abs(r) == 1 else 0
                values[key, uvw] += t
        p[subset] = Q(sum(v*v for v in values.values()), 4**(6+sum(subset)))
    masses = {}
    for subset in sorted(p, key=sum, reverse=True):
        masses[subset] = p[subset] - sum(v for larger, v in masses.items()
                                         if all(i <= j for i, j in zip(subset, larger)))
        assert masses[subset] == Q((6, 3, 0, 1)[sum(subset)], 16)
    assert sum(masses.values()) == 1 and masses[1, 1, 1] != Q(1, 4)**3
    return masses


def face(axis, origin, size):
    def move(p, i):
        return tuple((x + int(k == i)) % size for k, x in enumerate(p))
    a, b = [i for i in range(3) if i != axis]
    return frozenset(((origin, a), (origin, b), (move(origin, a), b),
                      (move(origin, b), a)))


def paths(size):
    faces = {(i, p): face(i, p, size) for i in range(3)
             for p in product(range(size), repeat=3)}
    links = defaultdict(set)
    for f, edges in faces.items():
        for edge in edges:
            links[edge].add(f)

    def neighbors(f):
        return set.union(*(links[o] for o in faces[f])) - {f}

    count = 0
    for f in faces:
        ns = neighbors(f)
        assert len(ns) == 12
        for g in ns:
            qs = ns & neighbors(g)
            same = [q for q in qs if faces[f] & faces[g] & faces[q]]
            assert len(same) == 2
            assert len(qs) - len(same) == 2*int(f[0] != g[0])
            count += 1
    return count


def cube(x, end):
    others = sorted(set(range(6)) - {0, end})
    total = count = 0
    for order in permutations(others):
        for cuts in product((0, 1), repeat=3):
            term = Q(1)
            block = 1
            for k, cut in enumerate(cuts, 1):
                if cut:
                    left = {0, *order[:k]}
                    crossing = sum(i//2 != j//2 for i in left
                                   for j in set(range(6))-left)
                    assert crossing in (6, 8)
                    term *= d(x**(crossing//2-2))/factorial(block)
                    block = 1
                else:
                    block += 1
            total += term/factorial(block)
            count += 1
    assert count == 192
    return total


def clocks(x):
    opposite = (1+x)**4*(1+8*x+x*x)/(1-x*x)**3
    adjacent = (1+8*x+26*x**2+36*x**3+26*x**4+8*x**5+x**6)/(1-x*x)**3
    return opposite, adjacent


EDGES = ('fg', 'fq', 'gq')
WORDS = sorted(set(permutations("fgqq")))


def direct(x, j, flags, triangular):
    # Each cut set is a separate ordered product of exponential blocks.
    active = [i for i, bit in enumerate(flags) if bit]
    vals = [Q(0), Q(0)]
    for mask in product((0, 1), repeat=len(active)):
        weight = triangular[mask] if len(mask) == 3 else prod(
            Q(1 if a else 3, 4) for a in mask)
        ratios = [x*x]*3
        for i, singlet in zip(active, mask):
            ratios[i] = x if singlet else x*j
        mid = x**(4-len(mask))*j**(len(mask)-sum(mask))
        for w in WORDS:
            left = ''.join(sorted('f'+w[0]))
            right = ''.join(sorted('g'+w[-1]))
            triple = len(set(('f',)+w[:2])) == 3
            for a, middle, c in product((0, 1), repeat=3):
                if middle and not triple:
                    continue
                cuts = [0]+[i for i, bit in enumerate((a, middle, c), 1) if bit]+[4]
                part = Q(weight) / (16*prod(factorial(v-u) for u, v in zip(cuts, cuts[1:])))
                if middle:
                    part *= d(mid)
                # With no central cut, marginals of two different pair
                # channels are independent even for the corner distribution.
                for bit, pair in ((a, left), (c, right)):
                    if bit:
                        part *= d(ratios[EDGES.index(pair)]) if pair in EDGES else -1-d(x*x)
                vals[middle] += part
    closed = Q(0)
    for mask in product((0, 1), repeat=len(active)):
        weight = triangular[mask] if len(active) == 3 else Q(3**(len(mask)-sum(mask)), 4**len(mask))
        z = [x*x]*3
        for i, singlet in zip(active, mask):
            z[i] = x if singlet else x*j
        closed += weight*d(x**(4-len(mask))*j**(len(mask)-sum(mask)))*(
            1+d(z[0])+d(z[1]))*(1+d(z[0])+d(z[2]))/16
    assert all(isinstance(v, Q) for v in vals)
    assert closed == vals[1]
    return vals


def contrast(x, j, triangular):
    q = {bits: direct(x, j, bits, triangular) for bits in product((0, 1), repeat=3)}
    a = (d(x)+3*d(x*j)-4*d(x*x))/16
    f = (e(x)+3*e(x*j)-4*e(x*x))/16

    def mixed(i, b):
        return q[b, 1, 1][i]-q[b, 1, 0][i]-q[b, 0, 1][i]+q[b, 0, 0][i]

    assert mixed(0, 0) == mixed(0, 1) == a*a
    h, v = mixed(1, 0), mixed(1, 1)
    o, p = clocks(x)
    c = (o+p)/64+24*h+8*v+16*a*a-32*a*f
    split = (o+p)/64+8*(v-h)
    assert c == 32*(a*a+h-a*f)-16*a*a+split
    assert c > Q('0.023') and split > Q('0.027')
    return c


def bounds():
    x = Q(1, 9)
    u = [Q(25, 256)*d(x**(4-i))/3**i for i in range(3)]
    a = (d(x)+3*d(x*x))/16
    f = (e(x)+3*e(x*x))/16
    lower = Q(1, 32)-48*u[1]-16*u[2]-32*a*f
    split = Q(1, 32)-8*(3*u[2]+u[0])
    assert lower > Q('0.023') and split > Q('0.027')
    s, k = Q(1, 2**62), Q(28, 251)
    r = (2**17)*s
    tail = 2*r**6*((2*k+5*k*k)/(1-r)+k*k*r/(1-r)**2)/s**4
    assert 2*k*r**6/(1-r)/s**4 < tail < Q('2e-7')
    beta = (s/4)**4
    assert Q(4*256, 48) < 22 and (1-5*s*s/12)/3 > Q('0.32')
    assert Q('2e-11')*(22+beta)+10*(5*s*s/12+5*s**4/48)+90*beta < Q('1e-8')
    assert Q(127, 128)*(Q('2.56')-4*Q('1e-8'))-200**2*beta > 2
    return dict(coefficient_floor=str(lower), split_floor=str(split),
                tail_per_s4=str(tail))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    tri = corner_masses()
    out = bounds()
    for i in range(7):
        x = Q(i, 60)
        assert (cube(x, 1), cube(x, 2)) == clocks(x)
    assert len(WORDS) == 12
    for i in (0, 1, 2, 3, 4):
        for j in (0, 1, 2):
            x = Q(i, 36)
            c = contrast(x, x*j/2, tri)
            if not x:
                assert c == Q(1, 32)
    out.update(status="PASS", oriented_neighbors={n: paths(n) for n in (6, 8, 10)},
               clock_points=7, word_cases=15*8*len(WORDS)*8,
               corner_units_over_16=[int(16*tri[m]) for m in sorted(tri)])
    print(json.dumps(out, indent=2, sort_keys=True))
