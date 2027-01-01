"""Exact finite controls for the transfer audit. CPython 3.12, no spin cutoff in the proof."""
from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Assertions required")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kelvin_cells import build


def support(vertices):
    return frozenset(tuple(sorted(e)) for e in zip(vertices, vertices[1:]+vertices[:1]))


def inspect(kind, n):
    mesh = build(kind, n)
    nbr = defaultdict(set)
    for i, j in mesh.edges:
        nbr[i].add(j)
        nbr[j].add(i)
    cycles = defaultdict(set)

    def walk(path):
        v = path[-1]
        if len(path) >= 3 and path[0] in nbr[v]:
            mask = support(path)
            assert len(mask) == len(path)
            cycles[len(path)].add(mask)
        if len(path) < 5:
            for w in nbr[v]:
                if w > path[0] and w not in path:
                    walk(path+[w])
    for v in nbr:
        walk([v])
    kelvin = kind == 'kelvin'
    inventory = {support(list(f)) for f in mesh.faces}
    squares = {f for f in inventory if len(f) == 4}
    assert len(inventory) == len(mesh.faces)
    if kelvin:
        def color(v):
            s = [min(i % 4, -i % 4) for i in v]
            assert sorted(s) == [0, 1, 2]
            return sum(x > y for x, y in combinations(s, 2)) % 2
        assert all(color(i) != color(j) for i, j in mesh.edges)
        assert not cycles[3] and not cycles[5] and cycles[4] == squares
    else:
        assert len(cycles[3]) == (3*n*n if n == 3 else 0)
        assert len(cycles[4]-squares) == (3*n*n if n == 4 else 0)
        assert squares <= cycles[4]
    first = cycles[min(k for k, v in cycles.items() if v)]
    by_link = defaultdict(list)
    for f in first:
        for e in f:
            by_link[e].append(f)
    k = max(map(len, by_link.values()))
    assert k == (1 if kelvin or n == 3 else (5 if n == 4 else 4))
    assert all(first_ & second == {e} for e, fs in by_link.items()
               for first_, second in combinations(fs, 2))
    # Direct parity lookup, no estimate by lengths.
    assert all((a ^ f) not in first for a in first for f in inventory)
    if kelvin or n >= 5:
        def translate(f, u):
            return frozenset(tuple(sorted(tuple((x+4*y) % (4*n) for x, y in zip(v, u))
                                          for v in e)) for e in f)
        left = set(first)
        rank = 0
        shifts = list(product(range(n), repeat=3))
        while left:
            root = min(left, key=sorted)
            orbit = {translate(root, u) for u in shifts}
            assert len(orbit) == n**3 and orbit <= left
            rank += 1
            left -= orbit
        assert rank == (6 if kelvin else 3)
    else:
        rank = None
    return dict(graph=kind, n=n, loops=[len(cycles[i]) for i in (3, 4, 5)],
                rank=len(first), per_momentum=rank, shared=k,
                parity_tests=len(first)*len(inventory))


def heat():
    # Two checks of the all-degree kernel bound. The exact tail starts at j=9.
    z = Q(10, 33)**5
    assert (2*Q(33, 10)-3)**2 < 13
    series = (1+z)/(1-z)**3-1
    partial = sum((j+1)**2*z**j for j in range(1, 9))
    assert 0 < series-partial <= 100*z**9/(1-Q(121, 100)*z)
    eps = Q(1, 90)
    assert series < eps
    twice = Q(12, 300)
    alpha = (1-eps)*(1-twice)/(1+eps)
    b = Q(1, 16)
    assert alpha > 1-b
    lo = (1-eps)**2*(1-twice)
    hi = (1+eps)**2/(1-twice)
    assert max(1-lo, hi-1) < Q(1, 15)
    assert sum(Q(1, factorial(i)) for i in range(5))+Q(6, 5*factorial(5)) < Q(11, 4)
    E = Q(11, 4)
    q = Q(12, 100)*E/(1-b*E)
    assert q == Q(528, 1325) and 2*q < 1
    # Using one power for two halves would give an unjustified bound.
    assert 1-b > (1-b)**2 and b**0 > b
    assert Q(3, 8)*(1-b)**4 == Q(151875, 524288)
    assert (1-b)**2/4 == Q(225, 1024)
    assert (15-16*Q(3, 10))**2 > 102
    # Recompute E p and E p^2 from Chebyshev polynomials via Haar moments.
    polynomial = [12, -52, 16]
    moments = [Q(comb(2*i, i), (i+1)*4**i) for i in range(5)]
    assert sum(c*moments[j] for j, c in enumerate(polynomial)) == 1
    assert sum(c*f*moments[i+j] for i, c in enumerate(polynomial)
               for j, f in enumerate(polynomial)) == 102
    return dict(series=str(series), overlap=str(alpha), weighted=str(q),
                central=[str(lo), str(hi)])


def two_sided():
    # Exact two-ended conditional resampling. Change the field at one
    # interior time. Use forward-backward messages and full enumeration.
    T = ((Q(1, 2), Q(1, 3), Q(1, 6)),
         (Q(1, 3), Q(1, 3), Q(1, 3)),
         (Q(1, 6), Q(1, 3), Q(1, 2)))
    X = range(3)
    fields = [[Q(7+(i+2*j) % 3, 8) for j in X] for i in range(5)]
    def weights(left, right, changes):
        a = [Q(x == left) for x in X]
        for u in changes:
            a = [u[x]*sum(T[y][x]*a[y] for y in X) for x in X]
        return sum(T[y][right]*a[y] for y in X)

    def norm(row):
        return [p/sum(row) for p in row]

    tests = 0
    for left, right in product(X, repeat=2):
        def marginals(U):
            out = [[Q(0)]*3 for _ in U]
            for w in product(X, repeat=len(U)):
                p = T[left][w[0]]*T[w[-1]][right]
                for i, x in enumerate(w):
                    p *= U[i][x]
                    if i:
                        p *= T[w[i-1]][x]
                for i, x in enumerate(w):
                    out[i][x] += p
            assert sum(out[2]) == weights(left, right, U)
            return [norm(row) for row in out]
        original = marginals(fields)
        for j in range(5):
            modified = [list(row) for row in fields]
            modified[j][2] *= Q(11, 10)
            shifted = marginals(modified)
            tv = [sum(abs(x-y) for x, y in zip(a, b))/2 for a, b in zip(original, shifted)]
            # Two-step kernels including one internal field, all pairs
            # of endpoints. Their lower to upper ratio is at least 1/2.
            for u in fields:
                k = [weights(x, y, [u]) for x, y in product(X, repeat=2)]
                assert min(k)*2 >= max(k)
            for i in range(5):
                assert tv[i] <= tv[j]*Q(1, 2)**(abs(i-j)//2)
                tests += 1
        def cut(j):
            a = [weights(left, x, fields[:j]) for x in X]
            b = [weights(x, right, fields[j+1:]) for x in X]
            return [a[x]*b[x] for x in X]
        for j in range(5):
            bare = cut(j)
            assert norm(bare) != original[j]
            assert norm([p*u for p, u in zip(bare, fields[j])]) == original[j]
    return tests


def spectral():
    # Parameters at the endpoint of the budget. Inside it, R and beta
    # shrink linearly and the relative width bound shrinks quadratically.
    R, beta = Q(2, 15), Q(1, 30)
    assert max(Q(16, 300), Q(128, 1000)) + Q(2, 9)*R**2 < R
    assert 2*R/9 < beta and 2*beta < 1
    # The Fourier coefficient cost is 2^(d-1) per half trace.
    # At least four active edges or a triangle of equal colors.
    for j in range(1, 51):
        c = j*(j+2)
        assert (c+9)**2 >= 36*c and (3*c)**2 >= 27*c
    # The gradient of the drift uses both ordered second derivatives.
    assert Q(4**2*5*8, 81) < Q(47, 16)**2
    error = 2*(1+Q(47, 16))*R
    assert error == Q(21, 20)
    density = Q(15, 16)**2
    assert density**5 > Q(1, 2)
    result = []
    for e, h in [(9, 12), (12, 15), (12, 18)]:
        assert e*(1+beta) < h*(1-beta)
        den = 1-beta-e*(1+beta)/h
        spread = beta**2*(1+1/den)
        assert spread < Q(1, 100)
        if h == 18:
            assert spread < Q(1, 160)
        threshold = h*(1-beta)
        assert threshold-e >= Q(5, 2)
        capture = (1-(error/(threshold-e))**2)/(8*(1+Q(1, 100)))
        assert capture > Q(1, 10)
        result.append(dict(e=e, h=h, width=str(spread),
                           next_energy_times_tau=str(threshold/2),
                           capture=str(capture)))
    # For a full character trace (unhalved) Fourier mass is two.
    # Check the d=4 and 6 coefficient operators by the associated
    # permutation on basis vectors, including the trace normalization.
    for d in (4, 6):
        words = set(product(range(2), repeat=d))
        assert {v[1:]+v[:1] for v in words} == words
        assert Q(len(words), 2) == 2**(d-1)
    # Casimir test for products and all Clebsch-Gordan subspaces.
    C = lambda j: j*(j+2)
    channels = 0
    for i, j in product(range(21), repeat=2):
        for k in range(abs(i-j), i+j+1, 2):
            assert (C(k)-C(i)-C(j))**2 <= 4*C(i)*C(j)
            channels += 1
    # A two-state control with conjugate momenta. A rank-one source
    # loses the second state while the two-column pencil resolves both.
    def mul(a, b):
        return [[sum(x*y for x,y in zip(row,col)) for col in zip(*b)] for row in a]
    def det(a):
        return a[0][0]*a[1][1]-a[0][1]*a[1][0]
    pencils = 0
    for k in range(-8, 9):
        u, v = Q(3, 5)+Q(k, 5000), Q(3, 5)-Q(k, 5000)
        a = [[Q(1, 2),Q(1, 5)], [0,Q(2, 3)]]
        at = list(zip(*a))
        mass = mul(at, a)
        z = mul(at, mul([[u, 0],[0, v]], a))
        assert z[0][0] == u*mass[0][0] and det(mass) > 0
        for x in (0, u, v, 1):
            lhs = det([[zi-x*wi for zi, wi in zip(r,s)] for r,s in zip(z,mass)])
            assert lhs == det(mass)*(u-x)*(v-x)
            pencils += 1
    return dict(bands=result, channels=channels, gradient_ratio=str(error),
                pencil_evaluations=pencils)


def fixed():
    # The half-line recurrence versus actual inverses on short strips.
    # Compare two non-identical rows and a missing top neighbor.
    r = Q(15, 16)
    cases = 0
    for n, t in product(range(1, 19), [Q(1, 4), Q(1, 3), Q(2, 5)]):
        c = 1-t*(r+1/r)
        assert c >= 0
        fractions = [Q(0)]
        for i in range(n, 0, -1):
            u = c if i < n else c/2
            fractions.append(t/(1-u-t*fractions[-1]))
        ans = Q(1)
        for k, ratio in enumerate(reversed(fractions[1:]), 1):
            ans *= ratio
            assert ans <= r**k
            cases += 1
    assert (13*Q(1, 16) + Q(13, 10)*(r+1/r))**2 < 12
    # Single-link radial variance via direct log-partition curvature.
    for j in range(1, 30):
        a = lambda n: Q(1, 4**n*factorial(n)*factorial(n+1))
        assert sum(a(i)*a(j+1-i)*(j+1-i)*(j-2*i) for i in range(j+2)) < 0
    return cases


if __name__ == "__main__":
    grids = [inspect(kind, n) for kind, sizes in (("kelvin", (2, 3, 4)),
                                                 ("cube", (3, 4, 5, 6)))
             for n in sizes]
    print(json.dumps(dict(grids=grids, heat=heat(), pins=two_sided(),
                          spectral=spectral(), strip=fixed()), indent=2, sort_keys=True))
