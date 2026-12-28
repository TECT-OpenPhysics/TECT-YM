"""Exact controls for the independent audit on the common pi plane."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import permutations, combinations, product
from math import factorial, isqrt
import json


def cut_sum(cuts):
    """Build exponential block weights before combining like terms."""
    value = Q()
    for mask in product((0, 1), repeat=3):
        last, term = 0, Q(1)
        for n, bit in enumerate(mask+(1,), 1):
            if bit:
                term *= Q((-1)**(n-last+1), factorial(n-last))
                if n < 4:
                    term *= cuts[n-1]
                last = n
        value += term
    a, b, c = cuts
    assert value == -Q(1, 24)+(a+c)/6-a*c/2+b*(a-Q(1, 2))*(c-Q(1, 2))
    return value


def faces(period):
    edges = defaultdict(set)
    for x in product(range(period), repeat=3):
        for i in range(3):
            for j in set(range(3))-{i}:
                for bit in range(2):
                    p = list(x)
                    p[3-i-j] = (p[3-i-j]+bit) % period
                    edges[x, i].add((tuple(p), j))
    return edges


def geometry(period):
    edge = faces(period)
    incident = defaultdict(set)
    for f, links in edge.items():
        for l in links:
            incident[l].add(f)
    assert {len(group) for group in incident.values()} == {4}
    adj = {f: set.union(*(incident[l] for l in links))-{f}
           for f, links in edge.items()}
    assert {len(group) for group in adj.values()} == {12}
    for f, group in adj.items():
        for g in group:
            shared = edge[f] & edge[g]
            common = adj[f] & adj[g]
            same = [l for l in common if shared & edge[l]]
            assert len(same) == 2
            assert len(common)-len(same) == 2*(f[1] != g[1])
    # Wrap every coordinate and read the actual prefix boundaries.
    x = (period-1,)*3
    cube = [(x, i) for i in range(3)]
    for i in range(3):
        y = list(x)
        y[i] = 0
        cube.append((tuple(y), i))
    f = cube[0]
    patterns = []
    for g in (cube[3], cube[1]):
        hist = Counter()
        for word in permutations(set(cube)-{f, g}):
            links, powers = edge[f].copy(), []
            for l in word:
                links ^= edge[l]
                powers.append((len(links)-4)//2)
            assert links == edge[g]
            hist[tuple(powers[:3])] += 1
        patterns.append(hist)
    assert patterns == [Counter({(1, 1, 1): 16, (1, 2, 1): 8}),
                        Counter({(1, 1, 1): 8, (1, 2, 1): 6, (2, 2, 1): 4,
                                 (1, 2, 2): 4, (2, 2, 2): 2})]
    return patterns, len(edge)*12


def clocks(patterns):
    # Degree at most six after multiplying by (1-v^2)^3.
    words = set(permutations('fgll'))
    assert len(words) == 12
    mid = [w for w in words if len(set(('f',)+w[:2])) == 3]
    assert len(mid) == 4
    assert {w for w in words if w[0] == w[-1]} == set(permutations('fgll')) & {
        tuple('lfgl'), tuple('lgfl')}
    for i in range(1, 8):
        v = Q(i, 64)
        c1, c2 = 1/(1-v), 1/(1-v**2)
        assert c2+1/(1-1/v**2) == 1
        assert c2 != 1
        o, a = [sum(m*cut_sum(tuple(1/(1-v**k) for k in key))
                    for key, m in hist.items()) for hist in patterns]
        assert o*(1-v*v)**3 == (1+v)**4*(1+8*v+v*v)
        assert a*(1-v*v)**3 == sum(n*v**k for k, n in
                                    enumerate((1, 8, 26, 36, 26, 8, 1)))
        for j in (v/3, v):
            gain = (c1+3/(1-v*j)-4*c2)/16
            table, unit, wrong = [], [], []
            for mask in range(8):
                n = mask.bit_count()
                total = extra = bad = mass = Q()
                for bits in range(8):
                    if bits & ~mask:
                        continue
                    l = bits.bit_count()
                    independent = Q(3**(n-l), 4**n)
                    p = (independent if n < 3 else Q((6, 3, 0, 1)[l], 16))
                    mass += p
                    ratios = [v if b & bits else v*j if b & mask else v*v
                              for b in (4, 2, 1)]
                    c = dict(zip(('fg', 'fl', 'gl'), [1/(1-r) for r in ratios]))
                    middle = 1/(1-v**(4-n)*j**(n-l))
                    first = sum((c['f'+s[0]]-Q(1, 2)) *
                                (c['fg' if s[-1] == 'f' else 'gl']-Q(1, 2))
                                for s in mid)/16
                    last = (c['fg']+c['fl']-1)*(c['fg']+c['gl']-1)/16
                    assert first == last
                    total += p*middle*first
                    extra += p*first
                    bad += independent*(middle-1)*last
                assert mass == 1
                table.append(total)
                unit.append(extra)
                wrong.append(bad)
            for k in (0, 4):
                def mix(seq):
                    return seq[k]-seq[k+1]-seq[k+2]+seq[k+3]
                assert mix(unit) == gain**2
                assert (mix(table)-gain**2 == mix(wrong)) == (k == 0)
    return len(words), len(mid)


def stress():
    tiny = Q(1, 2**72)
    vals = [Q(), tiny, Q(1, 9), Q(1, 2), 1-tiny, Q(1)]
    tests = ties = 0
    for B, C in product(vals, repeat=2):
        R = B+C
        phi = 2*B*C/R if R else Q()
        F = (R+2*B*C)/(R*(1+B)*(1+C)) if R else Q(1)
        assert Q(1, 2) <= F <= 1
        assert phi+1-2*B/(1+B)-2*C/(1+C) == (1-B)*(1-C)*F
        for d, A in [(Q(-2, 3), Q(4, 3)), (Q(), Q(2)), (Q(3), Q(5)),
                     (Q(10**5), Q(10**5+2)), (Q(10**26), Q(10**26+2))]:
            for signs in product((-1, 1), repeat=4):
                p, q, u, v = [s*Q('3e-7') for s in signs]
                a, b = (-d+p)*B, (-d+q)*C
                uv = (A+u)*(A+v)*B*C
                det = a*b-uv
                assert (det < 0) == bool(B*C)
                assert (det == 0) == (not B*C)
                # Entirely integer enclosure of the directed quadratic.
                scale = 2**360
                x = ((a-b)**2+4*uv)*scale**2
                lo = isqrt(x.numerator//x.denominator)
                assert lo*lo <= x < (lo+1)**2
                if B*C:
                    assert Q(lo, scale) > abs(a+b)
                else:
                    ties += 1
                    assert a*b == 0
                tests += 1
    # Removing the vanishing factor loses the determinant at arbitrarily small C.
    assert (-1)*(-tiny-Q('1e-12'))-9*tiny > 0
    return tests, ties


def budget():
    q, r = Q(5, 4), Q(3, 65536)
    assert q-384*r > Q(39, 32) and 96*q**4 < 384/q
    assert 48*q**4*r < Q(1, 128) and 66*r < Q(1, 128)
    assert max(n*Q(32, 39)**n for n in range(1, 12)) < 2
    d = 66*Q(128, 13)*q**4*r
    assert 0 < 4*d/(1-Q('4.5')*d) < Q('0.432')
    assert 1+Q('0.6')+Q('0.6')**2/2 > 1/(1-Q('0.432'))
    rat = Q(1, 2**62)/r
    assert Q('0.6')*rat**6*2**256/(1-2*rat) < Q('1e-9')
    caps = [Q(s) for s in ('5e-9', '7e-7', '0.00011')]
    for n, cap in enumerate(caps):
        assert Q('1e-9')*(243**n+4*108**n) <= cap
    two = 4*(81+4*36)*Q('1e-9')
    assert Q('5e-7') < two < Q('1e-6')
    assert (4*Q('1.001')+2*Q('3e-7'))*Q('3e-7') < Q('2e-6')
    e, f, g = (a/2 for a in caps)
    da, db, dc = map(Q, ('1.1e-8', '1.5e-6', '0.00023'))
    assert 4*Q('1.01')*e <= da and 4*Q('1.01')*(e+f) <= db
    assert 4*(Q('1.01')*(g+2*f)+Q('0.6')*e) <= dc
    mixed = (Q('1.03')*dc+Q('2.2')*(Q('8.2')*db+7*da)+14*Q('4.1')**2*da)
    assert 4*(mixed+g)+2*g < Q('0.002')
    assert Q('6.01')**2*Q('0.30')*Q('1.2')**2/(Q('0.95')*Q('0.55')) < 30
    assert max(64*80, 16*150, 4*750) < 10000
    assert 4-Q(10000, 100000)-Q('0.01') > Q('3.88')
    assert Q(132, 133)-Q('0.01') > Q('0.98')
    p = Q('0.02')+Q('0.02')**2/2
    assert 1/(Q('0.12')-3*p-p*p/4-Q('0.001')) < 18
    assert 3*Q('2.2')*Q('2.1')*Q('2e-11') < Q('2.9e-10')
    assert Q('3e-10')*Q(22, 7)**4/Q('0.02')**4 < Q('0.19')
    assert Q('15.99')-Q('0.19') > Q('15.5')
    assert Q('2.99')-Q('0.19') > Q('2.6')
    return dict(disk=str(r), two_diagonal_cost=str(two))


def main():
    if not __debug__:
        raise ValueError("Assertions must be enabled")
    p, n = geometry(6)
    p2, n2 = geometry(8)
    assert p == p2
    words, active = clocks(p)
    tests, edges = stress()
    print(json.dumps(dict(ordered_neighbors=n+n2, words=words, active=active,
                          cut_masks=8, cube_orders=sum(map(lambda h: sum(h.values()), p)),
                          determinant_tests=tests, edge_cases=edges, bounds=budget(),
                          scope="Finite identities and stress cases only"),
                     sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
