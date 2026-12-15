"""Exact adversarial controls for a fixed-spacing momentum band.

Run without optimization. This tests algebra and finite geometries only.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
from math import comb
import json

if not __debug__:
    raise RuntimeError("Assertions must be enabled")

axes = range(3)
dirs = [tuple(int(i == j) for j in axes) for i in axes]
zero = (0, 0, 0)


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def move(x, i, n):
    return tuple((a+b) % n for a, b in zip(x, dirs[i]))


def phase_checks(n):
    # A doubled grid represents link midpoints, face centers and cube centers.
    # Work over a prime field with a primitive 2n-th root, including sign.
    prime = 2521
    assert all(prime % a for a in range(2, 51)) and (prime-1) % (2*n) == 0
    root = next(x for x in range(2, prime) if pow(x, 2*n, prime) == 1
                and all(pow(x, a, prime) != 1 for a in range(1, 2*n)))
    powers = [pow(root, a, prime) for a in range(2*n)]
    def ev(k):
        return powers[k % (2*n)]
    def char(k):
        return sum(ev(2*k*x) for x in range(n)) % prime
    for k in range(n):
        for l in range(n):
            assert char(k-l) == n*(k == l)
            assert char(k+l) == n*((k+l) % n == 0)
    assert char(2) == 0
    # Stabilizer of a straight wrapping string. Only k=0 survives.
    assert sum(char(k) != 0 for k in range(n)) == 1
    # For translations of a single face, count the support weights at
    # a specified link. For strings use each distinct orbit member once.
    pts = list(product(range(n), repeat=3))
    faces, cubes = {}, defaultdict(list)
    incident = Counter()
    for x in pts:
        for i in axes:
            j, k = [a for a in axes if a != i]
            f = x, i
            faces[f] = {(x, j), (x, k), (move(x, k, n), j), (move(x, j, n), k)}
            incident.update(faces[f])
            cubes[x].append(f)
            below = tuple((a-b) % n for a, b in zip(x, dirs[i]))
            cubes[below].append(f)
    assert set(incident.values()) == {4}
    for x, members in cubes.items():
        # Every edge on a genuine cube belongs to two of its six faces.
        assert set(Counter(e for f in members for e in faces[f]).values()) == {2}
    assert n*n*n == len(pts) and all(len(v) == 6 for v in cubes.values())
    # Unit coefficients, before 1/sqrt(V), on one orbit and on all orbits.
    for i in axes:
        sums = Counter(l for x in pts for l in faces[x, i])
        assert max(sums.values()) == 2
        assert F(sum(sums.values()), len(pts)) == 4
        lines = [{((j, y, z), 0) for j in range(n)} for y, z in product(range(n), repeat=2)]
        assert len(lines)*n == len(pts) and len(set.union(*lines)) == len(pts)
    def center(f):
        x, i = f
        return tuple(2*x[a]+int(a != i) for a in axes)
    cube_sets = {f: {x for x, fs in cubes.items() if f in fs}
                 for f in ((zero, i) for i in axes)}
    linked, boxed = defaultdict(list), defaultdict(list)
    for i in axes:
        f = zero, i
        for g in faces:
            if f == g:
                continue
            delta = tuple(a-b for a, b in zip(center(g), center(f)))
            shared = faces[g] & faces[f]
            common = [x for x in cube_sets[f] if g in cubes[x]]
            assert len(shared) <= 1 and len(common) <= 1
            if shared:
                linked[i, g[1]].append(delta)
            if common:
                boxed[i, g[1]].append(delta)
    # Direct site sums vs. products of incidence transforms. Compare
    # separately, so a change of opposite to coplanar cannot cancel.
    entries = seams = fixed = diagonal_seams = 0
    for p in pts:
        fixed += all(2*a % n == 0 for a in p)
        v = [ev(a)+ev(-a) for a in p]
        links = [[0 if i == j else v[3-i-j] for j in axes] for i in axes]
        for i, j in product(axes, repeat=2):
            for offsets, predicted in (
                (linked[i, j], dot(links[i], links[j])-4*(i == j)),
                (boxed[i, j], v[i]*v[j]-2*(i == j)),
            ):
                assert (sum(ev(dot(p, dx)) for dx in offsets)-predicted) % prime == 0
                entries += 1
        # Actual little group including reciprocal cocycle composition.
        group = []
        for perm in permutations(axes):
            for signs in product((-1, 1), repeat=3):
                raw = tuple(p[perm[a]]*signs[a] for a in axes)
                if any((a-b) % n for a, b in zip(raw, p)):
                    continue
                m = tuple((a-b)//n for a, b in zip(raw, p))
                diag = tuple(1-2*((sum(m)-b) % 2) for b in m)
                for j in axes:
                    xi = center((zero, perm[j]))
                    dst = tuple(xi[perm[a]]*signs[a] for a in axes)
                    assert (ev(dot(p, xi))-diag[j]*ev(dot(p, dst))) % prime == 0
                seams += -1 in diag
                diagonal_seams += perm == (0, 1, 2) and -1 in diag
                # Swapping and negating axes 0,1 at (1,n-1,0)
                # crosses a seam even for odd n.
                if p == (1, n-1, 0) and perm == (1, 0, 2) and signs == (-1, -1, 1):
                    assert diag == (-1, -1, 1)
                group.append((perm, signs, diag))
        lookup = {(a, b): c for a, b, c in group}
        for a, b, c in group:
            for d, e, f in group:
                g = tuple(d[i] for i in a)
                h = tuple(b[i]*e[a[i]] for i in axes)
                assert lookup[g, h] == tuple(c[i]*f[a[i]] for i in axes)
    assert fixed == (8 if n % 2 == 0 else 1)
    assert seams > 0 and (diagonal_seams > 0) == (n % 2 == 0)
    return dict(entries=entries, self_inverse=fixed, signed_stabilizers=seams,
                signed_without_permutation=diagonal_seams)


def surfaces(n):
    # Close the first exposed edge in all possible ways. A closed set
    # of at most seven faces cannot contain two closed components.
    pts = list(product(range(n), repeat=3))
    fs = [(x, i) for x in pts for i in axes]
    link = {e: j for j, e in enumerate(fs)}
    masks = []
    at = defaultdict(list)
    for index, (x, i) in enumerate(fs):
        j, k = [a for a in axes if a != i]
        edges = [(x, j), (x, k), (move(x, k, n), j), (move(x, j, n), k)]
        mask = sum(1 << link[e] for e in edges)
        masks.append(mask)
        for e in edges:
            at[1 << link[e]].append(index)
    expected = set()
    for x in pts:
        cube = sum((1 << link[x, i]) + (1 << link[move(x, i, n), i]) for i in axes)
        if cube & 1:
            expected.add(cube)
    seen, found = set(), set()
    def grow(part, boundary):
        if part in seen:
            return
        seen.add(part)
        if not boundary:
            found.add(part)
            return
        if boundary.bit_count() > 4*(7-part.bit_count()):
            return
        for j in at[boundary & -boundary]:
            if not (part >> j) & 1:
                grow(part | (1 << j), boundary ^ masks[j])
    grow(1, masks[0])
    assert found == expected and len(found) == 2
    return len(found)


def cube():
    # Independently identify corner indices on oriented boundary words.
    sides = defaultdict(list)
    for a, side in product(axes, (0, 1)):
        b, c = (a+1) % 3, (a+2) % 3
        if not side:
            b, c = c, b
        word = []
        for x, y in ((0, 0), (1, 0), (1, 1), (0, 1)):
            p = [0]*3
            p[a], p[b], p[c] = side, x, y
            word.append(tuple(p))
        for j, u in enumerate(word):
            v = word[(j+1) % 4]
            k = 4*(2*a+side)
            sides[tuple(sorted((u, v)))].append((u, v, k+j, k+(j+1) % 4))
    labels = list(range(24))
    for pair in sides.values():
        (x, y, a, b), (v, u, c, d) = pair
        assert x == u and y == v
        for i, j in ((a, d), (b, c)):
            labels = [labels[j] if k == labels[i] else k for k in labels]
    assert len(sides) == 12 and list(Counter(labels).values()) == [3]*8
    integral = F(2**len(set(labels)), 2**len(sides)*2**6)
    assert 4*integral == F(1, 256)
    return str(integral)


def metric():
    # Center an actual tangent in a non-orthogonal coordinate system.
    # The two columns have different scalings and mix under projection.
    h, m = [1, 2, 2], [1, 3, 2]
    c = F(1, dot(h, m))
    right = [c*x*y for x, y in zip(h, m)]
    left = [F(x, 9*y) for x, y in zip(h, m)]
    assert sum(right) == 1 and dot(left, right) == c
    sources = [[2, -1, 0], [-1, 0, 3]]
    def center(g):
        return [x-F(sum(y*y*u for y, u in zip(h, g)), 9) for x in g]
    def pull(g):
        return [(x-dot(right, g))*y for x, y in zip(g, right)]
    def push(v):
        g = [x/y for x, y in zip(v, right)]
        return center(g)
    for g in sources:
        assert push(pull(g)) == center(g)
    bad = 0
    for g, vsrc in product(sources, repeat=2):
        v = pull(vsrc)
        response = dot([a*b for a, b in zip(left, center(g))], v)/c
        physical = sum(F(a*a, 9)*x*y for a, x, y in zip(h, center(g), center(vsrc)))
        assert response == physical
        bad += dot(pull(g), v) != physical
    assert bad == 4
    # Generalized eigenvalue test. A scaled nonorthogonal source matrix
    # changes ordinary trace and determinant but preserves the pencil.
    def det(x):
        return x[0][0]*x[1][1]-x[0][1]*x[1][0]
    sources = [[2, -1], [1, 3]]
    for d in (0, F(1, 16), -F(1, 16)):
        lam = [F(1, 2)-d, F(1, 2)+d]
        def mat(z):
            return [[sum(x[k]*y[k]*(lam[k]-z) for k in (0, 1))
                     for y in sources] for x in sources]
        for z in (0, 1, *lam):
            assert det(mat(z)) == det(sources)**2*(lam[0]-z)*(lam[1]-z)
        assert det(mat(0)) != lam[0]*lam[1]
        if d == 0:
            assert mat(lam[0]) == [[0, 0], [0, 0]]
    # Two approaches to coincidence with different labeled projectors.
    for n in (2, 8, 128):
        a, b = F(1, 2)+F(1, 2*n), F(1, 2)-F(1, 2*n)
        assert a > b and a-b == F(1, n)
        assert [(z-b)/(a-b) for z in (a, b)] != [(z-b)/(a-b) for z in (b, a)]
        assert [(z-b)/(a-b)+(a-z)/(a-b) for z in (a, b)] == [1, 1]
    return bad


def motion():
    # Haar degree-two cubature for the shared link mean and norm.
    # Use the four signed coordinate pairs as independent private paths.
    basis = [tuple(int(a == b)*s for a in range(4))
             for b, s in product(range(4), (1, -1))]
    singlet = total = 0
    for x, y in product(basis, repeat=2):
        vals = [4*dot(x, q)*dot(y, q) for q in basis]
        singlet += F(sum(vals), len(vals))**2
        total += F(sum(v*v for v in vals), len(vals))
    # Average private paths before integrating the fourth power in q.
    singlet /= len(basis)**2
    total /= len(basis)**2
    assert singlet == F(1, 4) and total == 1
    for k, a in product((F(1, 10**5), F(1, 8), F(13, 40)), (0, F(1, 100), F(1, 16))):
        b = k**4
        def right(r):
            return F(1, 2)+r/(b-r)
        def symmetric(r):
            return (b+r)/(4*b)+(b+r)**2/(4*b*(b-r))
        assert right(1)+right(b*b) == 0 and right(b*b) != 0
        for r in (1, b*b, k**6, k**6*a):
            assert right(r) == symmetric(r)
        hop = (right(1)+singlet*right(k**6)+(total-singlet)*right(k**6*a))/4
        x = k*k
        assert 12*hop == 3*(x/(4*(1-x))+3*x*a/(4*(1-x*a))-b/(1-b))
        assert 12*hop >= x/2
    return [str(singlet), str(total-singlet)]


def margins():
    Q, R, w, s = F(4, 3), F(1, 2**17), F(9, 8), F(1, 2**62)
    assert Q-4096*R > F(5, 4) and 456*R < F(1, 32)
    assert 36*Q**4*4 <= 456 and 36*Q**4*8 < 4096/Q
    for x, upper in ((F(4, 5), 2), (F(9, 10), 4), (1/w, 4)):
        # Consecutive terms decrease after m >= x/(1-x).
        assert 33*x < 32 and max(j*x**j for j in range(1, 33)) <= upper
    assert 216*F(64, 5)*Q**4*R == F(1, 15)
    assert (1+216*F(64, 5)*R)/2 < F(3, 4)
    assert F(16, 7*15)*F(3, 2)**2 < F(1, 2)
    assert F(16, 7*15)*3 < 1
    assert 36*w**4*8 < 462 and (432+462)*R < F(1, 128)
    assert 9*F(64, 5)*4/2 <= 231 and 9+231*R*162 < 10
    delta = 462*F(64, 5)*(Q/w)**4*R
    assert delta < F(1, 10) and 1/(1-5*delta) < 2
    weight = 1280*2*462/R**2/(1-s/R)
    assert weight <= 2**55 and weight*s <= 2**43
    assert F(1, 4)-2**55*s**2 > F(6, 25)
    a = 128*50*s**2/(10*R**4)
    b = F(64, 3)*s**2/(10*R**6*(1-s/R))
    assert max(a, b) < F(1, 2**20)
    assert F(1, 12)+F(1, 2**19) < F(1, 8)
    drop = F(1, 16)-2*F(1, 2**19)
    assert drop > F(1, 16)-F(1, 2**16) > 0
    return dict(contour=str(delta), weight_loss=str(2**55*s**2),
                relative=[str(a), str(b)], drop=str(drop))


def filter_tests():
    count = 0
    r = 1-F(27, 128)**2
    for rate in (0, F(73, 128), F(127, 128), 1, F(129, 128)):
        y = rate-F(25, 32)
        assert F(27, 128) <= abs(y) <= F(25, 32)
        poly = 0
        for m in range(129):
            poly += F(comb(2*m, m), 4**m)*(1-y*y)**m
            if m in (0, 1, 4, 16, 64, 128):
                err = abs((1+y*poly)/2-int(y > 0))
                assert err <= r**(m+1)/(2*(1-r))
                count += 1
    return count


if __name__ == "__main__":
    print(json.dumps(dict(geometry={n: phase_checks(n) for n in range(3, 8)},
                          surfaces={n: surfaces(n) for n in range(3, 8)},
                          color=cube(), metric_rejections=metric(),
                          channels=motion(), bounds=margins(), filters=filter_tests()),
                     indent=2, sort_keys=True))
