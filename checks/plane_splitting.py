"""Exact finite controls for Wilson plane splitting. Standard library only."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json


def shift(v, axis, n):
    return tuple((x+(i == axis)) % n for i, x in enumerate(v))


def geometry(n):
    # Directed positive links remain distinct across the periodic seam.
    sites = list(product(range(n), repeat=3))
    links = {key: j for j, key in enumerate(product(sites, range(3)))}
    faces, types, square = [], [], {}
    at = defaultdict(list)
    for v in sites:
        for i, j in combinations(range(3), 2):
            edges = ((v, i), (shift(v, i, n), j),
                     (shift(v, j, n), i), (v, j))
            idx = len(faces)
            types.append(3-i-j)
            square[v, 3-i-j] = idx
            m = 0
            for e in edges:
                bit = 1 << links[e]
                at[bit].append(idx)
                m |= bit
            assert m.bit_count() == 4
            faces.append(m)
    assert len(set(faces)) == len(faces)
    assert all(len(f) == 4 for f in at.values())
    for i, f in enumerate(faces):
        counts = [0]*3
        for j, g in enumerate(faces):
            if i == j:
                continue
            assert (f & g).bit_count() <= 1
            counts[types[j]] += int(bool(f & g))
        assert counts == [4, 4, 4]

    # Enumerate all closed subsets of at most seven faces by completing
    # one exposed edge. Any completion must contain a new face at it.
    # A connected minimum closed set can be translated to an origin face.
    seen, closed = set(), set()

    def visit(chosen, boundary):
        if chosen in seen:
            return
        seen.add(chosen)
        if not boundary:
            closed.add(chosen)
            return
        if len(chosen) == 7 or boundary.bit_count() > 4*(7-len(chosen)):
            return
        for j in at[boundary & -boundary]:
            if j not in chosen:
                visit(chosen | {j}, boundary ^ faces[j])

    for i in range(3):
        visit(frozenset([i]), faces[i])
    # Each seed face belongs to two cubes. A cube can contain more
    # than one seed, so compare sets with explicit geometric boundaries.
    # Pair enumeration order is not the normal-axis index.
    assert all(types[i] == k for (_, k), i in square.items())
    assert square[sites[0], 0] != 0
    cubes = {frozenset(square[w, k] for k in range(3) for w in (v, shift(v, k, n)))
             for v in sites}
    assert len(cubes) == n**3 and all(len(z) == 6 for z in cubes)
    assert closed == {z for z in cubes if min(z) < 3}
    return dict(faces=len(faces), anchored=len(closed), cubes=len(cubes))


def cube():
    # Contract doublet indices directly. Each face has four corners.
    # A shared link may be integrated only with opposite traversal.
    edges = defaultdict(list)
    parent = list(range(24))

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    def join(i, j):
        parent[root(j)] = root(i)

    for a, h in product(range(3), range(2)):
        f = 2*a+h
        ring = []
        for i, j in [(0, 0), (1, 0), (1, 1), (0, 1)]:
            v = [0]*3
            v[a], v[(a+1) % 3], v[(a+2) % 3] = h, i, j
            ring.append(tuple(v))
        if not h:
            ring.reverse()
        for m, v in enumerate(ring):
            w = ring[(m+1) % 4]
            edges[tuple(sorted((v, w)))].append((v, w, 4*f+m, 4*f+(m+1) % 4))
    for pair in edges.values():
        (v, w, p, q), (x, y, r, s) = pair
        assert (v, w) == (y, x)
        join(p, s)
        join(q, r)
    loops = len(set(map(root, range(24))))
    val = F(2**loops, 2**len(edges)*2**6)
    assert val == F(1, 1024) and loops == 8
    coeff = val*2*2*4*3
    assert coeff == F(3, 64)
    return str(coeff)


def shared():
    # For q uniform on S^3, E(q_i^4)=1/8 and E(q_i^2 q_j^2)=1/24.
    # These follow from rotational symmetry and (sum q_i^2)^2=1.
    # v,w occur only to degree two each. Signed axes give exact averages.
    axes = [tuple(sign*int(i == d) for i in range(4))
            for d in range(4) for sign in (-1, 1)]
    total = const = F(0)
    for v, w in product(axes, repeat=2):
        same = sum(x*y for x, y in zip(v, w))**2
        const += same
        total += F(16, 8 if same else 24)
    total /= len(axes)**2
    const /= len(axes)**2
    assert total == 1 and const == F(1, 4)
    return const, total-const


def coefficients():
    singlet, triplet = shared()
    cases = 0
    for k, ratio in product((F(1, 2**90), F(1, 64), F(1, 8), F(13, 40)),
                            (F(2, 3), F(7, 10), F(3, 4))):
        x, b, a2 = k*k, k**4, k*k*ratio

        def H(r):
            return F(1, 2)+r/(b-r)

        # Independent perturbation of K=MAM: for a free intermediate r
        # the direct term is (b+r)/4, the excursion (b+r)^2/(4(b-r)).
        def symmetric(r):
            return ((b+r)/4 + (b+r)**2/(4*(b-r)))/b

        for r in (1, b*b, k**6, k**6*a2):
            assert H(r) == symmetric(r)
        assert H(1)+H(b*b) == 0
        assert H(b*b) != 0  # dropping the intermediate vacuum fails
        mix = H(1)+singlet*H(k**6)+triplet*H(k**6*a2)
        exact = 3*(x/(4*(1-x))+3*x*a2/(4*(1-x*a2))-x*x/(1-x*x))
        assert 3*mix == exact >= 3*x/8
        assert (2*mix)-(-mix) == exact
        cases += 1
    return cases


def bounds():
    x = F(13, 40)**2
    assert 4+F(13, 10)**2/6 <= 5 and x/(1-x*x) < F(1, 8)
    assert F(3, 8*25) >= F(1, 128)
    assert F(64, 62)/4 < F(1, 3) and F(62, 64)/4 > F(1, 5)
    w = F(3, 2)
    assert F(5**4, 3**6*16) < F(9, 16)
    assert w**6*F(5**4, 3**6*16) < w**4
    assert w**4*x*x < F(1, 2)
    R, s = F(1, 2**18), F(1, 2**62)
    r = w-8192*R
    assert r == F(47, 32)
    assert 36*w**4*8 < 8192/w and 36*w**4*4 == 729
    assert 729*R < F(1, 16)
    assert max(m/r**m for m in range(1, 4)) < 2 and F(4, 3) < r
    field = 36*(4+8*F(2, 8))
    slope = field/(F(1, 16)-F(1, 64))
    assert field == 216 and slope == 4608
    assert field*R < F(1, 256) and (1+slope*R)/2 < F(3, 4)
    delta = slope*w**4*R
    assert delta < F(9, 100)
    assert F(16, 7)*delta*w*w < F(1, 2) and F(32, 7)*delta*w < 1
    assert 3*delta < F(1, 3)
    c4 = 1/(3*R**4)
    assert c4*16/(1-F(16, 64)) < 2**77
    assert (c4+F(3, 64))*64 < 2**77
    assert 1/(3*R**6*(1-s/R)) < 2**109
    err2 = 2**77*s**2*128
    err4 = 2**109*s**2/F(3, 64)
    assert max(err2, err4) < F(1, 512)
    assert F(128, 129)*F(511, 512) > 0
    return dict(delta=str(delta), relative_quadratic=str(err2),
                relative_quartic=str(err4), radius=str(R))


def amplitudes():
    count = 0
    for s in [F(1, 4), F(1, 16), F(1, 64)]:
        for n in [0, 1, 3, 7, 32, 128]:
            # Sample pure weights with an extra lower atom.
            ratio, low = 1-s*s, F(1, 2)
            ws, wd, r = F(1, 12), F(1, 6), F(1, 128)
            observed = ws+wd*ratio**n+r*low**n
            assert 0 <= observed-ws <= (ws+wd+r)*max(ratio, F(73, 127))**n
            assert ws+wd == F(1, 4)
            count += 1
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print(json.dumps(dict(geometry={str(n): geometry(n) for n in range(3, 8)},
                          cube_coefficient=cube(), pair_checks=coefficients(),
                          bounds=bounds(), amplitudes=amplitudes()),
                     sort_keys=True, indent=2))
