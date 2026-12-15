"""Exact checks for periodic Fourier fluctuations and the Wilson band."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb
import json


def fourier(n):
    # Exponents in units pi/n. Include the reciprocal seam.
    points = list(product(range(n), repeat=3))
    shifts = [tuple(int(j != i) for j in range(3)) for i in range(3)]
    def dot(p, x):
        return sum(a*b for a, b in zip(p, x))
    def rotate(x, perm, signs):
        return tuple(signs[j]*x[perm[j]] for j in range(3))
    self_inverse = seam = checks = 0
    for p in points:
        neg = tuple(-a % n for a in p)
        self_inverse += p == neg
        for perm in permutations(range(3)):
            for signs in product((-1, 1), repeat=3):
                raw = rotate(p, perm, signs)
                q = tuple(a % n for a in raw)
                for i, center in enumerate(shifts):
                    target = perm.index(i)
                    y = rotate(center, perm, signs)
                    assert all((a-b) % 2 == 0 for a, b in zip(y, shifts[target]))
                    diff = dot(p, center)-dot(q, y)
                    correction = dot(tuple(a-b for a, b in zip(raw, q)), shifts[target])
                    assert (diff-correction) % (2*n) == 0
                    seam += diff % (2*n) != 0
                    checks += 1
    assert self_inverse == (1 if n % 2 else 8) and seam
    # Character product is convolution. Pairing must use the dual.
    for p in points:
        assert sorted(tuple((a+b) % n for a, b in zip(p, q)) for q in points) == points
    # The free traces give pairwise orthogonal translates. Character
    # idempotents on this regular orbit have trace 1 per orientation.
    assert n**3 * F(1, len(points)) == 1
    return dict(self_inverse=self_inverse, signs=seam, checks=checks)


def neighbors(n):
    # Construct positive links, cubes and centered displacements separately.
    sites = list(product(range(n), repeat=3))
    def add(x, i):
        return tuple((a+(j == i)) % n for j, a in enumerate(x))
    faces = {}
    centers = {}
    for x, i in product(sites, range(3)):
        j, k = sorted({0, 1, 2}-{i})
        faces[x, i] = {(x, j), (x, k), (add(x, j), k), (add(x, k), j)}
        centers[x, i] = tuple(2*a+(d != i) for d, a in enumerate(x))
    cubes = [{(y, i) for i in range(3) for y in (x, add(x, i))} for x in sites]
    zero = (0, 0, 0)
    for i in range(3):
        f = zero, i
        def disp(g):
            return tuple((a-b+n) % (2*n)-n for a, b in zip(centers[g], centers[f]))
        links = Counter()
        for g in faces:
            if f != g:
                shared = len(faces[f] & faces[g])
                assert shared in (0, 1)
                if shared:
                    links[g[1], disp(g)] += 1
        common = Counter((g[1], disp(g)) for cube in cubes if f in cube for g in cube if g != f)
        coplanar, opposite, perpendicular = Counter(), Counter(), Counter()
        for j, sign in product(range(3), (-1, 1)):
            step = tuple(2*sign*(m == j) for m in range(3))
            if j == i:
                opposite[i, step] += 1
            else:
                coplanar[i, step] += 1
                for sign2 in (-1, 1):
                    delta = tuple(sign*(m == j)+sign2*(m == i) for m in range(3))
                    perpendicular[j, delta] += 1
        assert links == coplanar+perpendicular
        assert common == opposite+perpendicular
        assert all(v == 1 for v in (links | common).values())
    # Full-trace Fourier mode has coefficient 1/sqrt(V) on V
    # supports. Divide the incident sum by V before squaring.
    V = len(sites)
    assert F((4*V)**2, V**3) == F(16, V) != 16*V
    return dict(links=links.total(), cube=common.total())


def margins():
    Q, R, S = F(4, 3), F(1, 2**17), F(1, 2**62)
    assert Q-4096*R >= F(5, 4)
    assert 36*Q**4*4 < 456 and 36*Q**4*8 < 4096/Q and 456*R < F(1, 32)
    delta = 216*F(64, 5)*Q**4*R
    assert delta == F(1, 15) and 10/(1-10*delta) == 30
    assert F(16, 7)*delta*F(3, 2)**2 < F(1, 2)
    assert F(32, 7)*delta*F(3, 2) < 1
    assert delta*F(3, 2) == F(1, 10)
    H = F(1, 2**21)
    assert (1+40960*H)*F(13, 20) < F(3, 4)
    assert 128*(384+1536*40960*H)/(1-F(9, 16)) < 131072
    assert 6*256+131072*H*128+1536*H*128*256 < 2048
    assert 2048*2*640/(H-S) < 2**43
    d = F(73, 128)
    assert 1+d+F(1, 4*2**23) <= 4*(1-d)
    low = F(1, 4)-2**45*S
    assert low > F(6, 25)
    assert F(127, 128)-d == F(27, 64)
    assert 2*F(2**68, 10)*64 < 2**73
    assert 1/(10*R**6*(1-S/R)) <= 2**101
    rel = max(128*2**73*S*S, F(64, 3)*2**101*S*S)
    assert rel < F(1, 2**18)
    rad = F(8, 12*8)+F(1, 2**17)
    assert rad < F(1, 8) and 1-2*rad > F(3, 4)
    edge = min(F(8, 12*8), F(6, 12*8))-F(2, 2**17)
    assert edge == F(1, 16)-F(1, 2**16) > 0
    return dict(low=str(low), delta=str(delta), radius=str(rad), diagonal=str(edge))


def cutoff():
    # Choose exp(v)= (17/16)^8 so both exponential estimates are rational.
    lo, hi = F(73, 256), F(127, 256)
    a = F(17, 16)
    r = max((1-lo+lo*a**8)/a**3, (1-hi+hi/a**8)*a**3)
    assert r < 1
    count = 0
    for m in (1, 3, 8, 17, 32, 64):
        for x in (F(), lo/2, lo, hi, F(1, 2), F(129, 256)):
            value = sum(comb(m, j)*x**j*(1-x)**(m-j)
                        for j in range((3*m+7)//8, m+1))
            assert abs(value-int(x >= hi)) <= r**m
            count += 1
    return count


def matrix_controls():
    # In two crossing coordinates and one spectator, choose rational
    # nonorthogonal columns. Reconstruct the band in the Gram metric.
    def mm(A, B):
        return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]
    def tr(A):
        return list(zip(*A))
    def diag(d):
        return [[v*int(i == j) for j in range(len(d))] for i, v in enumerate(d)]
    rot = [[F(3, 5), F(-4, 5), 0], [F(4, 5), F(3, 5), 0], [0, 0, 1]]
    assert mm(tr(rot), rot) == diag([1]*3)
    roots = [F(1, 2)+F(i, 10**9) for i in (-1, 1, 0)]
    Wroot = mm(mm(rot, diag(roots)), tr(rot))
    inv = mm(mm(rot, diag([1/v for v in roots])), tr(rot))
    assert mm(inv, Wroot) == diag([1]*3)
    assert min(v*v for v in roots) > F(6, 25)
    ch = []
    for sign in (-1, 0, 1):
        levels = [1+F(sign, 512), 1-F(sign, 512), F(127, 128)]
        Z = mm(mm(Wroot, diag(levels)), Wroot)
        assert mm(mm(inv, Z), inv) == diag(levels) and Z != diag(levels)
        ch.append([v == max(levels) for v in levels])
    assert ch[0] != ch[-1] and ch[1] == [True, True, False]
    # Wrong same-sign complex pairing gives zero on a four-cycle.
    assert sum(v*v for v in (1, 1j, -1, -1j)) == 0
    assert sum(v.conjugate()*v for v in (1, 1j, -1, -1j)) == 4
    return len(ch)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print(json.dumps(dict(fourier={n: fourier(n) for n in (3, 4, 5, 6)},
                          incidence={n: neighbors(n) for n in range(3, 9)},
                          margins=margins(), cutoff=cutoff(), crossing=matrix_controls()),
                     indent=2, sort_keys=True))
