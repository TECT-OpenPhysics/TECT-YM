"""Rational and finite geometry controls. No estimated Wilson parameters."""

import json
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial


def add(x, i, a, n):
    return tuple((v + a*(j == i)) % n for j, v in enumerate(x))


def faces(x, n):
    return {(i, add(x, i, a, n)) for i in range(3) for a in (0, 1)}


def edges(face, n):
    i, x = face
    return {(j, add(x, 3-i-j, a, n)) for j in range(3) if i != j for a in (0, 1)}


def center(face, n):
    i, x = face
    return tuple((2*v+(j != i)) % (2*n) for j, v in enumerate(x))


def geometry():
    count = totals = 0
    for n in (5, 6, 7):
        sites = list(product(range(n), repeat=3))
        cubes = {x: faces(x, n) for x in sites}
        all_faces = set().union(*cubes.values())
        graph = {f: Counter() for f in all_faces}
        origin = (n-1,)*3
        frame = set().union(*(edges(f, n) for f in cubes[origin]))
        assert max(len(edges(f, n) & frame) for f in all_faces-cubes[origin]) == 1
        for boundary in cubes.values():
            for f in boundary:
                graph[f].update(boundary-{f})
        observed = {f: Counter() for f in all_faces}
        for x, i in product(sites, range(3)):
            boundary = cubes[x] ^ cubes[add(x, i, 1, n)]
            assert len(boundary) == 10
            links = Counter(e for f in boundary for e in edges(f, n))
            assert set(links.values()) == {2}
            vertices = {add(v, j, a, n) for j, v in links for a in (0, 1)}
            assert (len(vertices), len(links)) == (12, 20)
            for f in boundary:
                observed[f].update(boundary-{f})
            count += 1
        for f in all_faces:
            square = Counter()
            for g in graph[f]:
                square.update(graph[g])
            assert all(v == 1 for v in graph[f].values())
            square.subtract({f: 10})
            assert square == observed[f] and square.total() == 90
            totals += 1
        # Four parallel squares over at most two projected columns.
        for a, b in combinations(range(n), 2):
            for c, d in combinations(range(n), 2):
                for r, s in ((0, 0), (0, 1), (0, n-1), (1, 1)):
                    layer = {(2, x) for x in ((0, 0, a), (0, 0, b), (r, s, c), (r, s, d))}
                    if len(layer) != 4:
                        continue
                    trace = set()
                    for f in layer:
                        trace ^= edges(f, n)
                    assert len(trace) >= 12
                    if len(trace) == 12:
                        assert (a, b) == (c, d) and r == 0 and s in (1, n-1)
        if n == 5:
            example = (graph, observed, origin, n)
    return dict(dominoes=count, rows=totals), example


def haar():
    def moment(k):
        return Q(comb(2*k, k), 4**k*(k+1))
    # Divide the linear projection series by the single-face integral.
    coeff = []
    for j in range(3):
        num = moment(j+1)/moment(1)/factorial(2*j+1)
        coeff.append(num-sum(coeff[j-k]*moment(k)/factorial(2*k)
                             for k in range(1, j+1)))
    assert coeff == [1, -Q(1, 24), Q(1, 384)]
    cube = 4*Q(2**8, 2**(12+6))
    domino = 4*Q(2**12, 2**(20+10))
    assert domino == cube**2
    for a, b in combinations(range(6), 2):
        # Multiply the six polynomials after differentiating exactly two.
        res = [Q(1), Q(0), Q(0)]
        for i in range(6):
            d = [(1+2*j*(i in (a, b)))*c for j, c in enumerate(coeff)]
            res = [sum(d[k]*res[j-k] for k in range(j+1)) for j in range(3)]
        assert res == [1, -Q(5, 12), Q(5, 48)]
    return dict(cube=str(cube), domino=str(domino), corrected=[str(x) for x in res])


def matrix(g, origin, n, v, k):
    out = [[Q(0) for _ in v] for _ in v]
    for i in range(3):
        f = i, origin
        for h, m in g[f].items():
            y, x = center(h, n), center(f, n)
            dif = [Q((b-a+n) % (2*n)-n, 2) for a, b in zip(x, y)]
            assert max(map(abs, dif)) <= 2
            out[i][h[0]] += m*(-1)**(k//2)*sum(a*b for a, b in zip(v, dif))**k/factorial(k)
    return out


def rates(example):
    graph, double, origin, n = example
    tests = 0
    for a, b, w in [(Q(0), Q(1), Q(1, 100)), (Q(0), Q(1), Q(0)),
                    (Q(1, 10**60), Q(1), Q(1, 10**50)),
                    (Q(3), Q(1), Q(1, 8)), (Q(11), Q(2), Q(1, 23))]:
        results = []
        for v in ((1, 0, 0), (1, 1, 1)):
            def entry(k):
                u = matrix(graph, origin, n, v, k)
                t = matrix(double, origin, n, v, k)
                for i, j in product(range(3), repeat=2):
                    # Shared-link symbol differs from the cube on the diagonal.
                    u[i][j] = (b+a)*u[i][j]+w*t[i][j]
                    if i == j:
                        u[i][j] += 2*a*(-1)**(k//2)*(sum(z**k for z in v)
                                                     -2*v[i]**k)/factorial(k)
                return u
            zero, two, four = map(entry, (0, 2, 4))
            gap = 3*zero[0][1]
            r2 = sum(map(sum, two))/3
            m = sum((sum(row)-r2)**2 for row in two)/3
            r4 = sum(map(sum, four))/3+m/gap
            norm = sum(x*x for x in v)
            results.append(r4/norm**2)
            assert gap == 12*(a+b+8*w)
            assert r2/norm == -b-4*a/3-20*w
            tests += 1
        h = a/(a+b+8*w)
        mixed = 3*results[1]-results[0]
        assert mixed == a/9*(1-2*h/3)+2*w
        if a == 0:
            assert mixed-w == w and mixed-2*w == 0
            assert mixed-2*w-b**2 < 0  # omitting the new term reverses the log test
    return tests


def bounds():
    A, s, t = Q(28, 251), Q(1, 2**62), Q(13, 10)
    q, beta = 2**17*s, s**4/256
    alpha, w = t**2*s**2/48, beta**2
    assert alpha+beta < Q(1, 10**37)
    # Exposed-edge test on possible positive counts.
    triples = []
    for a, b, c in product(range(2, 7, 2), repeat=3):
        if a >= b >= c and a+b+c <= 10:
            if a*(4-(a//2-1)) <= 2*(b+c):
                triples.append((a, b, c))
    assert triples == [(2, 2, 2), (4, 4, 2)]
    # Majorant of coefficients after dividing a single-face exponential.
    u = [Q(1), Q(1)]
    for m in range(2, 13):
        u.append(Q(1, factorial(m))+sum(u[m-2*k]/(4*factorial(2*k))
                                        for k in range(1, m//2+1)))
    assert max(u) <= 1
    assert 1+Q(comb(12, 6), 2*2**20) < 2
    assert 11 < 12*Q(99, 100)
    animals = sum(comb(11, m-1)*48**(m-1) for m in range(1, 13))
    assert animals == 49**11
    endpoint = 4*12*11*2*animals*11**4*s**10/w
    time = 600*128*A*sum((j+1)**4*q**j for j in (4, 6, 8, 10))/s**2
    assert Q(14, 13)**4 < 2
    tail = A*13**4*q**12/((1-2*q)*w)
    assert time < Q(1, 10**10) and endpoint+tail < Q(13, 10**6)
    assert A*11**4*q**10/w > 10**21
    delta = Q(13, 10**6)
    assert 1-5*s*s/12 > Q(99, 100)
    e = delta/11
    assert Q(7, 72) < Q(1, 8)
    assert Q(1, 24)+Q(2, 9)*(Q(5, 16)+3*e/2+Q(2, 64))/(1-2*e) < Q(1, 8)
    tiny = Q(1, 10**27)
    assert A*q*q/(1-q) < tiny
    assert 5*s*s/12+20*beta+delta*beta/2 < Q(1, 10**30)
    assert Q(4, 3)+delta/2 < 2
    # r2+beta bounded by 2 alpha + 10^-30 beta. Divide its squared-rate
    # error by alpha+w before including the logarithmic denominators.
    assert 6*alpha+9*beta+3*Q(1, 10**30) < tiny
    budget = delta/(2*(1-tiny))+2*tiny/(1-tiny)+(tiny+3*tiny)/(1-tiny)**2
    assert budget < Q(1, 10**5) and Q(1, 27)-Q(1, 10**5) > Q(1, 28)
    return dict(normal_counts=triples, time_over_alpha=str(time),
                endpoint_over_w=str(endpoint), tail_over_w=str(tail),
                error_over_sum=str(budget), connected_bound=animals)


if __name__ == "__main__":
    counts, example = geometry()
    print(json.dumps(dict(status="PASS", geometry=counts, rates=rates(example),
                          haar=haar(), bounds=bounds(), scope="Finite controls only"),
                     sort_keys=True, indent=2))
