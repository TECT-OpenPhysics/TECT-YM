"""Finite controls for the zero-momentum plaquette argument. Run without -O."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json


def geometry(n):
    sites = list(product(range(n), repeat=3))

    def shift(x, i):
        return tuple((u + (i == j)) % n for j, u in enumerate(x))

    def face(x, i, j):
        return frozenset(((x, i), (shift(x, i), j), (shift(x, j), i), (x, j)))

    seen = set()
    stars = defaultdict(list)
    paths = defaultdict(Counter)
    observed = {}
    for x in sites:
        for i, j in combinations(range(3), 2):
            f = face(x, i, j)
            assert len(f) == 4 and f not in seen
            seen.add(f)
            if (i, j) == (0, 1):
                observed[f] = x
            for e in f:
                stars[e].append(f)
                paths[e].update(f - {e})
    assert all(len(fs) == 4 for fs in stars.values())
    assert all(sum(c.values()) == 12 for c in paths.values())
    xy = {e: [f for f in fs if f in observed] for e, fs in stars.items()}
    assert all(len(fs) == (2 if e[1] != 2 else 0) for e, fs in xy.items())

    chosen = set()
    for x in sites:
        e = (x, 0)
        a, b = xy[e]
        assert sum(edge[1] == 1 for edge in a - b) == 2
        if all(f.isdisjoint(chosen) for f in stars[e]):
            chosen.add(e)
    assert 5 * len(chosen) >= len(sites)
    assert all(len(f & chosen) <= 1 for f in seen)
    overlaps = [len({g for e in f for g in xy[e]}) for f in observed]
    assert max(overlaps) <= 5
    # Product Haar cross moments vanish for distinct faces. A difference
    # of adjacent translates nevertheless has identically zero torus sum.
    delta = Counter(sites)
    delta.subtract(shift(x, 0) for x in sites)
    assert not any(delta.values())
    v = len(sites)
    assert F(len(observed), 4*v) == F(1, 4)
    assert F(len(observed), 4*v*v) == F(1, 4*v)

    # Unit multiplicities for common faces and both time moves.
    # Aggregate all targets before the row-sum comparison.
    initial = face((0, 0, 0), 0, 1)
    walk = Counter({(e, 0): 1 for e in initial})
    for k in range(7):
        assert sum(walk.values()) == 4 * 14**k
        mass = 0
        new = Counter()
        for (e, h), w in walk.items():
            for target in xy[e]:
                b = max(min(c, n-c) for c in observed[target])
                assert abs(h) + max(b-2, 0) <= k
                mass += w
            if k < 6:
                for j, mult in paths[e].items():
                    new[j, h] += w * mult
                for sign in (-1, 1):
                    new[e, h+sign] += w
        assert mass <= 8 * 14**k
        walk = new
    return {"packing": len(chosen), "overlap": max(overlaps), "volume": v}


def add(x, y, s=1):
    return tuple(a + s*b for a, b in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e)


def conj(x):
    return (x[0], -x[1], -x[2], -x[3])


def plaquette(z):
    a, b, c, d = z
    return mul(mul(a, b), mul(conj(c), conj(d)))[0]


def quaternion_moments():
    axes = [tuple(sign * (i == j) for j in range(4))
            for i in range(4) for sign in (-1, 1)]
    noise = [add(a, a) for a in axes]
    # Cubature only for degree <= 2 in each independent noise vector.
    for i, j in product(range(4), repeat=2):
        assert sum(a[i] for a in noise) == 0
        assert sum(a[i]*a[j] for a in noise) == len(noise)*(i == j)
    for a in axes:
        assert sum(dot(a, b)**2 for b in axes) * 4 == len(axes)
        assert sum(dot(add(a, b), add(a, b)) for b in axes) == 2*len(axes)
    assert mul(axes[3], axes[5]) == axes[7]
    assert mul(axes[5], axes[3]) == axes[6]
    reports = []
    for step in (1, 2):
        # step = 1/sqrt(t). Use noncommuting and scalar cases.
        for x in ((axes[1],)*4, (axes[3], axes[5], axes[3], axes[5]),
                  (axes[1], axes[3], axes[5], axes[1])):
            y = x
            base = [add(a, b) for a, b in zip(x, y)]
            total = raw = squares = count = 0
            for sample in product(noise, repeat=4):
                g = [add(u, r, step) for u, r in zip(base, sample)]
                z = [add(u, b, -1) for u, b in zip(g, y)]
                q = plaquette(z)
                raw += plaquette(g)
                total += q
                squares += (q-plaquette(x))**2
                count += 1
            assert total == count * plaquette(x)
            assert raw == 16 * total
            if plaquette(x):
                assert raw != total
            variance = F(squares, count)
            assert variance <= (1+4*step**2)**4
            reports.append([step, plaquette(x), str(variance), count])
    return reports


def conditional_witness():
    # A finite analogue, not a quadrature for the Wilson path.
    # Rows are iid given g. The coefficient makes E[A|x,y]=x.
    for a in (F(1, 5), F(1, 2), F(4, 5)):
        joint = {(x, y, g): (1+a*g*x)*(1+a*g*y)/8
                 for x, y, g in product((-1, 1), repeat=3)}

        def mean(f):
            return sum(w*f(*k) for k, w in joint.items())

        def test(g, y):
            return (1+a*a)*g/a - y

        assert sum(joint.values()) == 1
        for i, j in product((-1, 1), repeat=2):
            assert mean(lambda x, y, g: (x == i and y == j)*(test(g, y)-x)) == 0
        assert mean(lambda x, y, g: x*y) == a*a
        assert mean(lambda x, y, g: x*test(g, y)) == 1
        assert mean(lambda x, y, g: a*g*test(g, y)) == 1
        assert a*a*mean(lambda x, y, g: test(g, y)**2) >= 1
        # Reading x in the witness breaks the second pairing.
        assert mean(lambda x, y, g: x*x) != mean(lambda x, y, g: a*g*x)
    return True


def spectral():
    r = F(15, 16)
    count = 0
    for v, noise in product((F(1, 10), F(1, 4), F(2)), (5, 25, 125)):
        floor = F(1, 10)
        p = floor/(floor+noise)
        for j in range(21):
            law = [(F(0), v*j/20), (r, v*(20-j)/20)]
            first = sum(x*w for x, w in law)
            if first*(v+noise) < v*v:
                continue
            assert first >= v*p
            assert sum(w for x, w in law if x >= p/2) >= floor*p/(2*r-p)
            for n in range(9):
                moment = sum(x**n*w for x, w in law)
                assert floor*p**n <= moment <= v*r**n
                count += 1
        assert 0*(v+noise) < v*v  # static-only rank-one control
    assert count > 0
    return count


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(dict(geometry={str(n): geometry(n) for n in range(2, 7)},
                          moments=quaternion_moments(), witness=conditional_witness(),
                          spectral=spectral()), sort_keys=True, indent=2))
