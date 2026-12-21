"""Independent controls for the Wilson plane comparison. Python 3.11+."""
from fractions import Fraction as F
from itertools import product, permutations
import json

D = F(1, 10**8)
C = F(1, 10**5)
E = F(1, 1000)
M = F(9, 100)
TINY = F(1, 10**37)
LO, HI = F(127, 128), F(129, 128)
I = range(3)
if not __debug__:
    raise RuntimeError("Assertions required")


def budgets():
    # Doubled frequencies and diagonal square-root ratio.
    mu = F(2, 10**11)
    eps = F(1, 10**75)
    assert 4*mu/4+8*eps < D and 10*mu/4+12*eps < D
    assert (1+2*D)**2*(1-D) > 1+D
    assert (1-2*D)**2*(1+D) < 1-D
    assert 3*(C+6*D) < F(1, 10000)
    # Separate checks on the geometric interpolation used in the first proof.
    assert (1+4*D)**2*(1-C-D) >= 1-C+D
    assert (1-4*D)**2*(1-C+D) <= 1-C-D
    assert 3*(C+10*D) < E
    assert 2*D/6+(2+F(4, 3))*C/6+3*(C+D)*(1+C/6) < E*(1-C/6)
    # Upper symmetric envelope at zero and determinant lower margin.
    assert 3*(1-D)-(2+F(4, 3))*C > 2
    assert 2*C+F(1, 10000) < E
    endpoints = [(t-2*M)*(1-t-M)-F(1, 12) for t in (F(1, 3), F(2, 3))]
    assert min(endpoints) > F(1, 250)
    # Difference of log increments using intermediate denominators.
    assert 4*(5+6*D) < 30
    assert 4*((M-2*E)/HI-F(4, 3)*30*TINY/LO**2) > F(34, 100)
    assert 4*(LO*F(78, 1000)-F(4, 3)*30*TINY)/HI**2 > F(29, 100)
    # Prior central Cauchy cost and new split by product XYR.
    threshold = F(2, 10**8)
    err = F(2, 10**10)
    assert 100*10**4*F(13, 10**11) < F(14, 100000)
    assert F(235, 1000)-err/threshold > F(22, 100)
    assert F(159, 10)-2*err/threshold > 15
    assert threshold/F(1, 10000) < F(1, 1000)
    assert F(235, 1000)-F(14, 100000)/F(999, 1000) > F(22, 100)
    assert F(159, 10)-F(14, 100000) > 15
    assert 2*threshold/F(999, 1000) < C
    assert C+2 < F(202, 100)
    assert F(22, 100)*F(4, 3)+15*eps < F(34, 100)
    assert F(1, 5)*F(4, 3)+15*eps < F(29, 100)
    return dict(endpoint_slack=str(min(endpoints)), strip="0.34",
                whole_plane_alpha="0.22", whole_plane_w=15)


def determinant(a, z):
    total = 0
    for perm in permutations(I):
        k = sum(perm[i] > perm[j] for i in I for j in I if i < j)
        term = (-1)**k
        for i, j in enumerate(perm):
            term *= z*(i == j)-a[i][j]
        total += term
    return total


def balancing():
    matrices = dets = vanished = tied = 0
    for h, c, u, sig, mode in product(
            (F(1, 2), F(3, 4), 1-D, F(1)),
            (1-F(1, 10**6), 1-F(1, 10**15), 1-F(1, 10**44)),
            (F(0), F(1, 10**55), F(1, 2), F(4, 7)), (-1, 1), range(4)):
        x = 1-c*c
        y = 1-u*u
        a, b = 1+sig*D/8, 1-sig*D/8
        base = [[1-h*y, u*a*a, 1], [u*b*b, u*u+h*y, u*b*b],
                [1, u*a*a, 1-h*y]]
        s = [1, b/a if u else 1, 1]
        mul = lambda i, j: F(s[j], s[i])
        z = [[base[i][j]*mul(i, j) for j in I] for i in I]
        assert all(z[i][j] == z[j][i] for i in I for j in I)
        assert all(abs(mul(i, j)-1) <= 2*D for i in I for j in I)
        for point in (-2, 0, 1, 4):
            assert determinant(base, point) == determinant(z, point)
            dets += 1
        if h == 1 and u == 0:
            assert determinant(base, 1) == 0
            assert all(determinant(base, t) == (t-1)**2*(t+1) for t in (-1, 0, 2))
            tied += 1
        v = [[h-1, -u/2, -F(1, 2)], [-u/2, -h, 0], [-F(1, 2), 0, -h]]
        delta = [[(h-1)*x, u*(c-1), c-1], [u*(c-1), -h*x, 0], [c-1, 0, -h*x]]
        full = []
        for i in I:
            row = []
            for j in I:
                w = u if i != j and 1 in (i, j) else 1
                noise = (-1)**(i+mode*j+mode)*D*x*w
                entry = z[i][j]+mul(i, j)*(delta[i][j]+noise)
                assert abs(entry-z[i][j]-v[i][j]*x) <= (C+6*D)*x
                if i != j:
                    assert entry >= 0
                    if not w:
                        assert entry == 0
                        vanished += 1
                row.append(entry)
            full.append(row)
        for i, j in product(I, repeat=2):
            for bound in (min, max):
                f = bound(full[i][j], full[j][i])
                assert abs(f-z[i][j]-v[i][j]*x) <= (C+6*D)*x
        matrices += 1
    assert tied and vanished
    # Replacing directed pairs by their minimum before balancing loses
    # the exact anchor. A Rayleigh upper estimate can fail in reverse.
    f = [[0, 4, 1], [1, 0, 1], [1, 4, 0]]
    assert determinant(f, 2) < 0
    assert determinant(f, 4) > 0
    # Symmetric part has Rayleigh quotient 4 at (1,1,1).
    assert sum(map(sum, f)) == 12
    return dict(matrices=matrices, characteristic_samples=dets,
                seam_zeros=vanished, top_ties=tied)


def phases():
    checked = ties = 0
    for n in (5, 6, 7, 12, 31, 32, 63, 64, 127, 128):
        for p in range(-n, n+1):
            orbit = {p, -p}
            for k in range(n):
                assert {(q*k) % (2*n) for q in orbit} == {
                    ((q+2*n)*k) % (2*n) for q in orbit}
                if abs(p) == n:
                    assert len({q*k % (2*n) for q in orbit}) == 1
                    ties += 1
                checked += 1
            if p % 2:
                assert {q % 4 for q in orbit} == {1, 3}
    return dict(residues=checked, shortest_ties=ties)


def coverage():
    pts = (F(0), F(1, 10**40), F(1, 10**8), C/2, C, 2*C, F(1, 2),
           F(2, 3), F(3, 4), 1-10*C, 1-5*C, 1-C, F(1))
    hits = dict(axis=0, seam=0, absolute=0, central=0, strip=0)
    for a, b, h in product(pts, pts, (D, F(1, 2), F(2, 3), 1-D, F(1))):
        x, y = sorted((a, b))
        r = 2-x-y
        assert r == 1-x*y+(1-x)*(1-y)
        if not x:
            hits["axis"] += 1
        elif r <= 10*C:
            hits["seam"] += 1
        elif x*y*r >= F(2, 10**8):
            hits["absolute"] += 1
        elif 3-x-y-2*h*y >= F(98, 100):
            assert r > F(999, 1000)
            hits["central"] += 1
        else:
            assert 0 < x <= C and y >= F(2, 3) and h >= F(1, 2)
            hits["strip"] += 1
    assert min(hits.values()) > 0
    return hits


if __name__ == "__main__":
    print(json.dumps(dict(status="PASS", budgets=budgets(), phases=phases(),
                          balance=balancing(), coverage=coverage()), indent=2, sort_keys=True))
