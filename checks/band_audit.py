"""Exact controls for the internal Wilson upper-band audit. Standard library."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial
import json


def free_counts(n):
    # Columns carry vertex boundary and three cut bits. Equal pair XORs
    # find disconnected supports too, with no choice of paths.
    sites = list(product(range(n), repeat=3))
    index = {v: i for i, v in enumerate(sites)}
    edges = list(product(sites, range(3)))
    cols = []
    for v, i in edges:
        w = tuple((x+(j == i)) % n for j, x in enumerate(v))
        cut = int(v[i] == n-1) << (len(sites)+i)
        cols.append((1 << index[v]) ^ (1 << index[w]) ^ cut)
    assert len(set(cols)) == len(cols) and 0 not in cols
    single = set(cols)
    pairs = defaultdict(list)
    four = set()
    for i, j in combinations(range(len(cols)), 2):
        key = cols[i] ^ cols[j]
        assert key not in single
        for a, b in pairs[key]:
            z = frozenset((a, b, i, j))
            assert len(z) == 4
            four.add(z)
        pairs[key].append((i, j))
    # Independent count of short circuits lost by imposing the cut bits.
    mask = (1 << len(sites))-1
    vertex = [c & mask for c in cols]
    winding = []
    for i in range(3):
        line = [p for p, (v, j) in enumerate(edges)
                if j == i and sum(v) == v[i]]
        syn = 0
        for p in line:
            syn ^= cols[p]
        assert syn == 1 << (len(sites)+i)
        winding.append(len(line))
    assert len(set(vertex)) < len(cols) if n == 2 else len(set(vertex)) == len(cols)
    assert winding == [n]*3

    def translates(z):
        for u in sites:
            yield frozenset(3*index[tuple((a+b) % n for a, b in zip(edges[e][0], u))]
                            + edges[e][1] for e in z)

    sizes = []
    pending = four.copy()
    while pending:
        z = next(iter(pending))
        orbit = set(translates(z))
        assert orbit <= pending
        pending -= orbit
        sizes.append(len(orbit))
    assert sorted(sizes) == ([2]*9 if n == 2 else []) + [n**3]*3
    return dict(supports=len(four), rank=len(sizes), orbit_sizes=sorted(sizes))


def harmonics():
    # Doublet fusion versus reflected walks and exponential coefficients.
    row = [1]
    tested = 0
    for m in range(65):
        assert sum((i+1)*x for i, x in enumerate(row)) == 2**m
        for i, x in enumerate(row):
            if (m-i) % 2:
                assert x == 0
                continue
            l = (m-i)//2
            assert x == comb(m, l)-(comb(m, l-1) if l else 0)
            assert F(x, (i+1)*factorial(m)) == F(1, factorial(l)*factorial(l+i+1))
            tested += 1
        row = [a+b for a, b in zip([0]+row, row[1:]+[0, 0])]
    return tested


def fields():
    # Each local alphabet is the binary pair, in its character basis.
    # Support is by link, not bit. The first tensor has Schmidt rank two.
    links = 7
    basis = [1 << (2*j) for j in range(links)]
    face = sum(basis[:4])
    ab = basis[0]+basis[4]
    terms = [{ab: F(1, 7), 2*ab: F(-1, 9)}]
    for a, b in ((1, 4), (2, 5), (3, 6), (0, 1), (4, 5), (6, 6)):
        terms.append({basis[a] | basis[b]: F(-1, 4+a+b)})

    def support(i):
        return frozenset(j for j in range(links) if i & (3*basis[j]))

    def expo(v, family, sign):
        # Exact application of the product of 1 +/- T_X.
        for term in family:
            region = support(next(iter(term)))
            assert all(support(k) == region for k in term)
            w = defaultdict(F, v)
            for x, value in v.items():
                if support(x).isdisjoint(region):
                    for k, weight in term.items():
                        w[k | x] += sign*value*weight
            v = {x: y for x, y in w.items() if y}
        return v

    def conjugate(family):
        v = expo({0: F(1)}, family, 1)
        return expo({x ^ face: y for x, y in v.items()}, family, -1)

    local = [t for t in terms if support(next(iter(t))) & support(face)]
    result = conjugate(terms)
    assert len(local) < len(terms) and result == conjugate(local[::-1])
    assert result != conjugate(local[1:])
    by_outside = defaultdict(set)
    for x in result:
        by_outside[support(x)-support(face)].add(support(x) & support(face))
    assert all(len(y) <= 16 for y in by_outside.values())
    return dict(terms=len(terms), local=len(local), outputs=len(result))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def plus(x, y, t):
    return [a+t*b for a, b in zip(x, y)]


def divide(x, t):
    return [a/t for a in x]


def metric():
    # Nonconstant rational Perron vector with nontrivial diagonal similarity.
    h = [F(i, 3) for i in (1, 2, 2)]
    u = list(map(F, (2, -1, 0)))
    v = list(map(F, (2, 4, -5)))
    M = list(map(F, (2, 5, 3)))
    g = list(map(F, (-1, 2, 1)))
    rho, tail, lam = F(1, 8), F(1, 32), F(7, 3)
    assert dot(h, h) == 1 and dot(h, u) == dot(h, v) == dot(u, v) == 0

    def mult(x, y):
        return [a*b for a, b in zip(x, y)]

    def proj(x, z):
        return [a*dot(x, z)/dot(z, z) for a in z]

    def L(x):
        return plus(plus(proj(x, h), proj(x, u), rho), proj(x, v), tail)

    def B(x):
        return mult(M, [lam*a for a in L([a/b for a, b in zip(x, M)])])

    def remove(x):
        return plus(x, h, -dot(h, x))

    def unit(x):
        return divide(x, sum(x))

    c = 1/sum(mult(M, h))
    e = unit(mult(M, h))
    assert B(e) == [lam*x for x in e]
    assert all(min(L(row)) > 0 for row in permutations([F(0), F(0), F(1)]))

    def T(z):
        return divide(remove([x/y for x, y in zip(z, M)]), c)

    def inv(y):
        a = [c*x for x in mult(M, y)]
        return plus(a, e, -sum(a))

    def deriv(z):
        a = B(z)
        return divide(plus(a, e, -sum(a)), sum(B(e)))

    def left(z):
        return dot(h, [x/y for x, y in zip(z, M)])

    mean = dot(h, mult(g, h))
    psi = remove(mult(g, h))
    source = plus(mult(g, e), e, -sum(mult(g, e)))
    assert inv(psi) == source and T(source) == psi

    def read(z):
        return (left(mult(g, z))-mean*left(z))/left(e)

    # For the affine chart on the unit-sum plane the projective map
    # is Bz / sum(Bz). Its scalar increment is log(sum(Bz)).
    def alpha(z):
        return left(z)/c

    def beta(z, w):
        return -alpha(z)*alpha(w)

    def df(z):
        return sum(B(z))/lam

    def ddf(z, w):
        return -df(z)*df(w)

    def ddmap(z, w):
        return plus([-x*df(w) for x in deriv(z)], deriv(w), -df(z))

    for z in ([F(1), F(-1), F(0)], [F(0), F(1), F(-1)]):
        assert inv(T(z)) == z and T(deriv(z)) == L(T(z))
        assert read(z) == dot(psi, T(z))
        assert alpha(z) == df(z)+alpha(deriv(z))
        assert beta(z, source) == (ddf(z, source)+alpha(ddmap(z, source))
                                   +beta(deriv(z), deriv(source)))
        dg = sum(mult(g, z))
        dy = plus(plus(mult(g, z), e, -dg), z, -sum(mult(g, e)))
        assert read(z) == dg+beta(z, source)+alpha(dy)
    upper = divide(plus(deriv(source), source, -tail), rho-tail)
    w = dot(psi, proj(psi, u))
    assert read(upper) == w and dot(upper, upper) != w > 0
    assert dot(psi, L(psi)) != dot(psi, L(L(psi)))
    assert read(deriv(source))*lam != dot(psi, L(psi))
    assert read(source) != dot(h, mult(g, mult(g, h)))
    assert (dot(psi, L(psi))-tail*dot(psi, psi))/(rho-tail) == w
    a, z = psi, source
    for delay in range(13):
        assert read(z) == dot(psi, a)
        a, z = L(a), deriv(z)
    return dict(weight=str(w), wrong_metric=str(dot(upper, upper)), moments=delay+1)


def estimates():
    s, H, t = F(1, 2**62), F(1, 2**21), F(13, 10)
    assert (4+t*t/6)/6 < F(3, 4) and t+6*s < F(1729, 1000)
    assert max(t/4, 3*t/16) < F(9, 16)
    radius = F(1, 2**18)
    assert H < radius and 2-8192*radius == F(63, 32)
    field = 3*4*2**4*2
    assert 4*field*radius < F(1, 32) and field*8 < 8192//2
    for ratio in (F(4, 5), F(2, 3)):
        assert max(m*ratio**m for m in range(1, 6)) <= 2
        assert F(6, 5)*ratio < 1
    Q = F(3, 2)
    assert 12*Q**4*2*5 < 640
    slope = 640*64
    assert (1+slope*H)*t/2 < F(3, 4)
    assert 640*H < F(1, 256) and 2560*t/2+640 <= 4096
    assert 4096*H+F(1, 256) < F(1, 128)
    delta = 16*slope
    assert 1+delta*H < 2 and delta*F(1, 2**31) < F(1, 256)
    r = F(1, 32)
    assert F(16, 7)*(1+r)**2/256 < r and F(32, 7)*(1+r)/256 < 1
    assert delta*(1+r) <= 2**20 and F(2**20, 2**31) < F(1, 128)
    assert F(127-73, 128) == F(27, 64)
    alpha = 6*64*4
    beta = 128*(384+alpha*slope*H)/(1-F(9, 16))
    assert alpha == 1536 and beta <= 131072
    assert 12*2*(4+8*F(2, 128)) < 128
    assert 6*256+131072*H*128+alpha*H*128*256 < 2048
    assert 2048*2*640/(H-s) < 2**43
    d = F(73, 128)
    assert (1+d+F(1, 4*2**23))/(1-d) < 4
    floor = F(1, 4)-4*2**43*s
    assert floor > F(6, 25) and F(6, 25)/3 == F(2, 25)
    return dict(upper_error=str(2**20*s), moment_error=str(2**43*s),
                weight_floor=str(floor), beta=str(beta))


def graphs():
    # Prescribe two invariant graphs and recover all four perturbation
    # blocks by conjugation. Both signs and their complements are tested.
    c = F(9, 16)
    for x, y in product((F(-1, 1024), F(1, 2048)), repeat=2):
        up, down = 1+F(1, 4096), c-F(1, 8192)
        det = 1-x*y
        a = (up-down*x*y)/det-1
        b = (down-up)*y/det
        f = (up-down)*x/det
        d = (down-up*x*y)/det-c
        assert abs(a)+abs(b)+abs(f)+abs(d) < F(1, 256)
        assert (1-c)*x == f+d*x-x*a-x*b*x
        assert (1-c)*y == -b-a*y+y*d+y*f*y
        assert up == 1+a+b*x and down == c+d+f*y
        assert (1-c)*x != f+d*x-x*a+x*b*x
    return True


def limits():
    tests = 0
    for j in range(2, 18):
        # Two branches crossing and coalescing, with a separated remainder.
        a, b = 1+F((-1)**j, 128*j), F(1)
        y = max(a, b)
        weights = [F(2, 25), F(4, 25), F(1, 100)]
        def moment(n):
            return dot(weights, [a**n, b**n, F(1, 2)**n])
        for n in range(1, 33):
            v = moment(n)
            assert weights[0] <= v/y**n <= sum(weights)
            assert 0 <= 1-moment(n+1)/(y*v) <= sum(weights)/weights[0]/(n+1)
            x = F(j-1, j)
            assert (n+1)*(1-x)*x**n <= 1-x**(n+1)
            # Normalized amplitude tends to 1/3 at fixed j and to 1 at fixed n.
            normalized = F(1, 3)+F(2, 3)*x**n
            assert 0 < 1-normalized <= F(2*n, 3*j)
            disappearing = F(1, j)+x*F(1, 2)**n
            assert 0 < disappearing-F(1, 2)**n <= F(1, j)
            tests += 1
    return tests


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print(json.dumps(dict(fusion=harmonics(), geometry={str(n): free_counts(n)
                          for n in range(2, 7)}, fields=fields(), metric=metric(),
                          estimates=estimates(), graphs=graphs(), limits=limits()), indent=2, sort_keys=True))
