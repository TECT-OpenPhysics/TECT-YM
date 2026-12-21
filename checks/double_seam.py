"""Finite controls only. Python 3.11+, standard library."""
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from collections import Counter
import json

if not __debug__:
    raise RuntimeError("Assertions required")


def step(p, i, d=1):
    return tuple(v + (i == j)*d for j, v in enumerate(p))


def face(p, i):
    return frozenset((q, j) for j in range(3) if j != i
                     for q in (p, step(p, 3-i-j)))


def cube(p):
    return frozenset(face(q, i) for i in range(3) for q in (p, step(p, i)))


def incident(e):
    p, j = e
    return {face(q, i) for i in range(3) if i != j
            for q in (p, step(p, 3-i-j, -1))}


def moves(f, kind):
    if kind == "J":
        return set.union(*(incident(e) for e in f)) - {f}
    p = min(q for q, j in f)
    i, = set(range(3)) - {j for q, j in f}
    return (cube(p) | cube(step(p, i, -1))) - {f}


def center(f):
    return tuple(sum(p[i]*2+(j == i) for p, j in f)//4 for i in range(3))


def boundary(fs):
    b = frozenset()
    for f in fs:
        b ^= f
    return b


def simple(edges):
    graph = {}
    for p, j in edges:
        q = step(p, j)
        graph.setdefault(p, set()).add(q)
        graph.setdefault(q, set()).add(p)
    reached = {min(graph)}
    for _ in graph:
        reached.update(set.union(*(graph[v] for v in reached)))
    return len(reached) == len(edges) == len(graph) and all(
        len(v) == 2 for v in graph.values())


def phases():
    f = face((0, 0, 0), 2)
    def parity(g):
        a, b, _ = (y-x for x, y in zip(center(f), center(g)))
        return (1-(1, 0, -1, 0)[a % 4])*(1-(1, 0, -1, 0)[b % 4])
    totals = {}
    for word in ("J", "U", "JJ", "JU", "UJ", "UU"):
        counts = Counter()
        for h in moves(f, word[0]):
            for g in (moves(h, word[1]) if len(word) == 2 else [h]):
                cost = parity(g)
                counts[cost] += 1
                if not cost:
                    continue
                assert g != f and not g & f and g not in moves(f, "U")
                if word == "JJ":
                    ring = boundary([f, h, g])
                    assert len(ring) == 8 and simple(ring)
                if word in ("JU", "UJ"):
                    a, b = (f, g) if word == "JU" else (g, f)
                    cells = [cube(p) for p in product(range(-3, 3), repeat=3)
                             if h in cube(p) and b in cube(p)]
                    cell, = cells
                    assert len(a & set().union(*cell)) == 1
                    assert boundary((cell-{h}) | {a}) == (a ^ h)
                    assert simple(a ^ h)
        assert sum(counts.values()) == (12 if word[0] == "J" else 10)*(
            1 if len(word) == 1 else 12 if word[1] == "J" else 10)
        totals[word] = sum(k*v for k, v in counts.items())
    assert totals == dict(J=0, U=0, JJ=128, JU=64, UJ=64, UU=32)
    return totals


def supports():
    f = face((0, 0, 0), 2)
    sets = {frozenset([f])}
    cells = {cube((0, 0, i)) for i in (-1, 0)}
    witnesses = []
    for m in (2, 3, 4):
        sets = {s | {g} for s in sets for h in s
                for g in moves(h, "J") if g not in s}
        seen = 0
        for s in sets:
            if len(boundary(s)) == 6:
                assert simple(boundary(s))
                if m > 2:
                    assert any(s <= c for c in cells)
                seen += 1
        witnesses.append([m, len(sets), seen])
    cell = cube((0, 0, 0))
    edges = set.union(*(set(g) for g in cell))
    splits = Counter()
    for h in set.union(*(incident(e) for e in edges)) - cell:
        assert len(h & edges) == 1
        for m in range(1, 6):
            for sub in combinations(cell, m):
                if len(boundary((*sub, h))) == 6:
                    assert m in (1, 5)
                    splits[m] += 1
    # Twelve edges, two exterior neighbors and two incident cube faces.
    assert splits == {1: 12*2*2, 5: 12*2*2}
    return dict(six_edge=witnesses, outside_splits=dict(splits))


def expansions(h):
    # Coefficients in increasing powers of u, counting both placements.
    linear = [h["UU"], h["JU"]+h["UJ"]-h["JU"],
              h["JJ"]+h["JJ"]-h["JJ"]]
    diff = [10-6, 12-4]
    square = [sum(x*y for i, x in enumerate(diff)
                  for j, y in enumerate(diff) if i+j == k)
              for k in range(3)]
    lead = [x-y for x, y in zip(linear, square)]
    assert lead == [16, 0, 64]
    assert linear[1]-h["JU"]-square[1] == -64
    assert lead[0]+lead[2] == 80
    return dict(contrast=linear, square=square, determinant=lead)


def budget():
    s = F(1, 2**62)
    q = s*2**17
    w = s**8/65536
    A = F(28, 251)
    # exp(1/8)-1 and the tail from two
    v = F(1, 8) + F(1, 128)/(1-F(1, 24))
    assert v < F(134, 1000) and v-F(1, 8) < F(9, 1000)
    assert (v+F(9, 1000))/F(991, 1000) < F(145, 1000)
    delta = F(145, 1000)
    b = F(1, 12)**4
    assert F(625, 729*16) < F(54, 1000)
    a = 1-delta*b/5
    assert (delta+(1+delta)*b/5)/a < F(1, 5)
    assert ((1+delta)*b+b*delta/5)/a < 1
    dist = (delta+delta/5+b*delta/5)/a
    gap = F(45, 100)
    assert dist < F(18, 100)
    eta = dist/(gap-dist)
    assert 1+dist*(1+eta)/(1-eta) < 3

    def count(n):
        return sum(12*comb(11*m+1, m-1)//(11*m+1)*comb(n-1, m-1)
                   for m in range(1, n+1))
    assert count(12) == 523601437974595
    r = 8*s
    local = sum(4*(j+2)*count(j+2)*3*(64*s)**j*r**(10-j)
                for j in (4, 6, 8))/(1-r*r)/w
    rest = 4*A*(q**10*r*r/(1-r*r)+q**12/(1-q))/w
    endpoint = 4*12**2*2*count(12)*11**4*s**10/w
    assert local < F(53, 10000) and rest+endpoint < F(1, 10**8)
    eps = F(1, 10**8)
    assert 2*F(2, 10**11)*5+8*F(1, 10**30)+200*s**2 < eps
    assert local+rest+endpoint+2*10**4*F(1, 10**27)+73*eps < F(1, 100)
    assert F(4, 600)*256 > F(17, 10)
    assert F(4, 5)/F(101, 100)-F(2, 10**10) > F(7, 10)
    assert F(127, 128)**2*F(7, 10) > F(1, 2)
    return dict(local_upper="53/10000", other_upper="1/100000000",
                product_error_upper="1/100", trees=count(10))


def main():
    h = phases()
    print(json.dumps(dict(status="PASS", phases=h, geometry=supports(),
                          expansion=expansions(h), bounds=budget(),
                          scope="Finite geometry and rational identities only"),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
