"""Two-row disk and cubic-determinant checks for the exact switch."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial
import json


def patches(n):
    # Faces and edges are sets of actual periodic vertices.
    vertices = list(product(range(2), repeat=3))
    edges = [frozenset((a, b)) for a, b in combinations(vertices, 2)
             if sum(x != y for x, y in zip(a, b)) == 1]
    faces = [frozenset(e for e in edges if all(v[i] == h for v in e))
             for i in range(3) for h in range(2)]
    assert len(edges) == 12 and all(len(f) == 4 for f in faces)
    counts = Counter()
    for a, b in permutations(range(6), 2):
        for mask in range(64):
            if not (mask >> a & 1) or mask >> b & 1:
                continue
            boundary = set()
            for i in range(6):
                if mask >> i & 1:
                    boundary.symmetric_difference_update(faces[i])
            if len(boundary) == 6:
                counts[a, b, mask.bit_count()] += 1
    assert {k[2] for k in counts} == {2, 3, 4}
    for a, b in permutations(range(6), 2):
        assert tuple(counts[a, b, k] for k in (2, 3, 4)) == (
            (3, 2, 3) if faces[a] & faces[b] else (4, 4, 4))

    def move(point, offset):
        return tuple((x+y) % n for x, y in zip(point, offset))

    def image(face, ofs):
        return frozenset(frozenset(move(v, ofs) for v in e) for e in face)

    # All translated cubes containing a mark, including wrapped copies.
    def check(ofs):
        f = image(faces[0], ofs)
        star = set()
        for corner in product(range(n), repeat=3):
            if corner[1:] != ofs[1:]:
                continue
            cube = [image(face, corner) for face in faces]
            if f in cube:
                star.update(cube)
        assert len(star) == 11
        pair_counts = Counter()
        for g in star - {f}:
            if not f & g:
                continue
            for h in star - {f, g}:
                if len(f ^ g ^ h) == 6:
                    pair_counts[g] += 1
        assert len(pair_counts) == 8 and set(pair_counts.values()) == {2}
        # Include coplanar edge neighbors, which have no corner.
        all_faces = {image(face, p) for p in product(range(n), repeat=3)
                     for face in faces[::2]}
        neighbors = {g for g in all_faces if f != g and f & g}
        assert len(neighbors) == 12
        for g in neighbors:
            assert sum(len(f ^ g ^ h) == 6 for h in neighbors - {g}) == pair_counts[g]
    for ofs in ((0, 0, 0), (n-1,)*3):
        check(ofs)
    return [sum(counts[0, j, i] for i in (2, 3, 4)) for j in (1, 2)]


class Ring:
    # (constant, u) at each square-free monomial of x=t^2, Y, Z.
    # This checker does not differentiate the reduced two-line formula.
    def __init__(self, a):
        self.c = a if isinstance(a, dict) else {0: (F(a), F(0))}

    def __add__(self, other):
        c = dict(self.c)
        for i, (a, b) in R(other).c.items():
            p, q = c.get(i, (0, 0))
            c[i] = p+a, q+b
        return Ring(dict(c))

    __radd__ = __add__

    def __mul__(self, other):
        out = Ring(0)
        for i, (a, b) in self.c.items():
            for j, (p, q) in R(other).c.items():
                if not i & j:
                    out += Ring({i | j: (a*p + F(23, 27)*b*q,
                                         a*q+b*p-F(12, 27)*b*q)})
        return out

    __rmul__ = __mul__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __eq__(self, other):
        return all(a == b == 0 for a, b in (self-other).c.values())

    def invert(self):
        a, b = self.c[0]
        p = a-F(12, 27)*b
        norm = a*p-F(23, 27)*b*b
        v = Ring({0: (p/norm, -b/norm)})
        err = 1-self*v
        r = v*(1+err)*(1+err*err)
        assert self*r == 1
        return r

    def take(self, mask):
        return Ring({i ^ mask: v for i, v in self.c.items() if i & mask == mask})

    def radical(self):
        a, b = self.c[0]
        assert self == a + b*U
        return a-2*b/9, b/9


def R(value):
    return value if isinstance(value, Ring) else Ring(value)


U = Ring({0: (F(0), F(1))})
x, Y, Z = [Ring({i: (F(1), F(0))}) for i in (1, 2, 4)]


def det(matrix):
    ans = Ring(0)
    for order in permutations(range(3)):
        term = Ring((-1)**sum(order[i] > order[j] for i, j in combinations(range(3), 2)))
        for i, j in enumerate(order):
            term *= matrix[i][j]
        ans += term
    return ans


def responses(j, o, p, denom):
    # Actual centered-face matrices, retaining their affine scalar.
    def mat(y, z):
        d = [0, y, z]
        c = [1-a*F(1, 2) if isinstance(a, Ring) else 1-a for a in d]
        return [[(4-4*(sum(d)-a))*j+(2-4*a)*o if i == k
                 else 4*c[i]*c[k]*(j+p) for k in range(3)] for i, a in enumerate(d)]

    def char(m, root):
        return det([[root*(i == k)-m[i][k] for k in range(3)] for i in range(3)])

    tops = []
    for y, z in product(range(2), repeat=2):
        m = mat(y, z)
        if y+z == 0:
            root = sum(m[0])
        elif y+z == 1:
            root = sum(m[0])
            assert root == sum(m[1 if z else 2])
        else:
            root = m[1][1]
            assert root == m[2][2] and all(m[i][k] == 0 for i, k in permutations(range(3), 2))
        assert char(m, root) == 0
        tops.append(root)
    seam = (tops[3]+tops[0]-tops[1]-tops[2])*denom.invert()
    m = mat(Y, Z)
    r = tops[0]
    # Newton on the full determinant in the nilpotent angle ideal.
    for _ in range(2):
        derivative = (char(m, r+1)-char(m, r-1))*F(1, 2)-1
        r -= char(m, r)*derivative.invert()
    assert char(m, r) == 0
    return seam, r.take(6)*denom.invert()


def interval(value, lo, hi):
    a, b = value.radical()
    t = F(854400374531753, 10**14)
    assert t*t < 73 < (t+F(1, 10**14))**2
    assert all(F(lo) < a+b*q < F(hi) for q in (t, t+F(1, 10**14)))
    return [str(a), str(b)]


def test():
    assert 27*U*U + 12*U == 23
    interval(U, '.727', '.728')
    opp, adj = patches(6)
    assert patches(8) == [opp, adj]
    # Normalized fundamental amplitude k0(s) in units of z=s/4.
    m2, m4 = F(1, 4), F(1, 8)
    h = 4**3*(m4-3*m2*m2)/factorial(3)
    diag = 3*h
    end = (3+3+4)*h-diag
    pair = 2*(3+1)*h-2*diag
    corner = adj+2
    assert (pair, opp, corner, end/16) == (-F(4, 3), 12, 10, -F(7, 24))
    # One-link degree-two compression and the intermediate vacuum.
    d = 2*(F(1, 12)-F(1, 8))+F(1, 16)+F(3, 24)-F(4, 16)
    assert d == -F(7, 48)

    def calc(b, c, log=end, normal=d, link=pair):
        j = 1+x*(d+link*U*F(1, 16))
        o, p = [U+x*U*(a+log*U)*F(1, 16) for a in (b, c)]
        return responses(j, o, p, 1+U+normal*x)

    S, T = calc(opp, corner)
    assert S - T == (S-T).take(1)*x
    assert S-S.take(1)*x == 4*(2*(1+U).invert()-1)
    s, t = S.take(1), T.take(1)
    assert s.radical() == (F(11243, 1728), -F(1585, 1728))
    assert t.radical() == (F(68675, 432), -F(8037, 432))
    assert (s-t).radical() == (-F(263457, 1728), F(30563, 1728))
    skip, miss = calc(0, 0)
    fixed, frozen = calc(opp, corner, normal=0)
    assert fixed-frozen == S-T
    interval(frozen.take(1), '-.04', '-.03')
    for args in [(opp, adj), (opp, corner, end+diag), (opp, corner, end, d, pair+2*diag)]:
        a, b = calc(*args)
        assert a-b != S-T
    return dict(disk=[str(pair), opp, adj, corner], seam=interval(s, '-1.331', '-1.330'),
                origin=interval(t, '.015', '.016'),
                gap=interval(s-t, '-1.34641987', '-1.34641986'),
                omitted=interval((skip-miss).take(1), '.010', '.011'))


def bounds():
    # Individual support radii, paired and unpaired sectors kept apart.
    counts = []
    eps, delta = F(1, 128)/(1-F(1, 24)), F(145, 1000)
    assert (F(1, 8)+2*eps)/(1-eps) < delta
    assert F(625, 729*16) < F(54, 1000)
    low = 1-delta*F(1, 5*12**4)
    assert (delta+(1+delta)*F(1, 5*12**4))/low < F(1, 5)
    assert (delta+delta/5+delta*F(1, 5*12**4))/low < F(18, 100)
    a, y, b = F(18, 100), F(2, 5), F(234, 1000)
    g = 1-a*(1+y)
    assert (a+b*y)/g < y and (b+a*y)/g < 1
    assert F(26, 100)+F(26, 100)**2/(2*(1-F(26, 100))) < F(32, 100)
    for r in range(2, 6):
        paired = sum(12**i*factorial(i)*comb(r-1, i) for i in range(r))
        extra = (0 if r < 3 else (r+3)*13**(r-3)*factorial(r+2)//factorial(5))
        counts.append([paired, extra+10*(r == 5)])
    assert [sum(c) for c in counts] == [13, 319, 11815, 597707]
    assert F(33, 32) < F(65, 64)**2 and F(1, 32) < F(9, 50)**2
    assert F(65, 64)+F(9, 50) < F(6, 5)
    assert F(1, 32)/(1+F(31, 32)) < F(1, 60)
    assert 3*(2*F(1, 60)+F(1, 60)**2)+F(2, 32) < F(1, 5)
    assert (1 << 17)*F(6, 5)**3/2**62 < F(1, 2)
    for f, power in ((F(1), 74), (F(6, 5)**3, 81)):
        tail = 2*256*F(28, 223)*(2**17*f)**10*2*F(1, 2**124)
        for j, (p, q) in zip(range(2, 10, 2), counts):
            n = j+2
            w = p*(8*(n//2))**j + q*(8*j)**j
            tail += 2*256*F(32, 100)*F(4, 3)*n*w*f**j*4**(8-j)*F(728, 1000)**(j//2-1)
        assert tail < 2**power
    k, j = F(64, 62*16), F(64, 62*384)
    assert 16*16*(k*k+3*k*k*j+4*k**4)/(1-k*k) < 4
    assert 4*4**4*2 < 2**12
    assert 2*64*64**2 < 2**20
    assert 4*2**74+64*2**12+2**20 < 2**80
    assert 2*32**2*2**81+64*2**12+2**20 < 2**96
    assert (2**96+2**80)*2**25 < 2**122
    assert F('1.34641986')-F(1, 2**25) > F('1.3464198')
    return dict(counts=counts, log_powers=[74, 81], response_powers=[80, 96],
                margin='1.3464198', relative_error_power=-25)


if __name__ == '__main__':
    print(json.dumps(dict(test(), **bounds()), sort_keys=True, indent=2))
