"""Exact controls for the plaquette band. No representation cutoff in the proof."""
import itertools as it
import json
from fractions import Fraction as F


def cycles(n):
    # Generate closed trails and disconnected unions separately.
    origin = (0, 0, 0)
    sites = list(it.product(range(n), repeat=3))

    def translate(edges, offset):
        return tuple(sorted((tuple((a+b) % n for a, b in zip(x, offset)), i)
                            for x, i in edges))

    def parity(edges):
        return tuple(sum(i == j and x[i] == n-1 for x, i in edges) % 2
                     for j in range(3))

    found = set()
    digons = set()
    wind = set()
    for length in range(2, 5):
        for word in it.product(it.product(range(3), (-1, 1)), repeat=length):
            x = origin
            edges = set()
            for i, d in word:
                y = tuple((a + d*(j == i)) % n for j, a in enumerate(x))
                edges.add((x if d > 0 else y, i))
                x = y
            if x != origin or len(edges) != length:
                continue
            if length == 2:
                digons.update(translate(edges, a) for a in sites)
            if any(parity(edges)):
                wind.add(length)
                continue
            assert length == 4
            found.update(translate(edges, a) for a in sites)
    squares = len(found)
    assert squares == 3*n**3
    for e, f in it.combinations(digons, 2):
        if not any(parity(e+f)):
            assert set(e).isdisjoint(f)
            found.add(tuple(sorted(e+f)))
    orbits = {min(translate(e, tuple(-b for b in x)) for x, _ in e)
              for e in found}
    assert len(orbits) == (12 if n == 2 else 3)
    assert len(found) == squares + (18 if n == 2 else 0)
    assert min(wind, default=5) == min(n, 5)
    return dict(squares=squares, supports=len(found), rank=len(orbits),
                winding_lengths=sorted(wind))


def bounds():
    t, H, s = F(13, 10), F(1, 2**31), F(1, 2**62)
    assert 6*s+t <= F(1729, 1000)
    k = t/4
    assert (4+t*t/6)/6 < F(3, 4) and 2*k < 1
    assert max(k, 3*k/4) <= (F(3, 4))**2
    q = F(3, 2)
    r = 2-32768*F(1, 2**18)
    assert r == F(15, 8) and H < F(1, 2**18)
    assert max(m*(q/r)**m for m in range(1, 6)) <= 2
    assert F(6, 5)*q/r < 1
    cost = 3*2**4*2**4*2
    assert 8*cost < 32768//2 and 4*cost*F(1, 2**18) < F(1, 32)
    Y = 4096
    assert 48*q**4*2*(4+8*F(2, 16)) <= Y
    d = 64*Y
    assert (1+d*H)*2*k < F(3, 4)
    fixed = 4*Y*H
    assert fixed < F(1, 64) and 2*k*fixed+Y*H <= F(1, 2**16)
    assert F(1, 2**16)+F(1, 256) < F(1, 128)
    err = F(1, 128)
    assert d*H*2**4 <= err
    lower, upper = F(9, 16)+err, 1-err
    gap = upper-lower
    assert gap == F(27, 64) and (1+err)*k**4 < F(15, 16)
    assert F(2, 5) < 1-F(9, 16) and 1/(1-5*err) < 2
    assert 6*64*H*F(2, 64)*4 <= 64*H
    assert 48*2*(4+8*F(2, 128)) < 512
    assert 6+64*H*128*512 <= 8
    loss = 8*256*2*Y*s/(H-s)
    assert loss <= F(1, 8)
    line = [F(1, 3)]*3
    plane = [int(i == 0)-v for i, v in enumerate(line)]
    norms = [sum(x*x for x in u) for u in (line, plane)]
    assert sum(plane) == 0 and sum(norms) == 1
    assert min(norms)*(F(1, 4)-loss) >= F(1, 24)
    return dict(s=str(s), gap_over_b=str(gap), disk=str(H), loss=str(loss),
                components=list(map(str, norms)))


def chart():
    # Four binary links in their Walsh basis. Multiplication by the
    # four-link character exchanges complementary supports.
    m = 4
    size = 2**m
    full = size-1
    one = [F(i == 0) for i in range(size)]

    def create(c, v):
        a = [F(0)]*size
        for i, x in enumerate(c):
            for j, y in enumerate(v):
                if not i & j:
                    a[i | j] += x*y
        return a

    def exponential(c, v):
        assert not c[0]
        a = v[:]
        for j in range(1, m+1):
            v = [x/j for x in create(c, v)]
            a = [x+y for x, y in zip(a, v)]
        assert not any(create(c, v))
        return a

    k = F(1, 3)
    a = [k**i.bit_count() for i in range(size)]

    def scale(v):
        return [x*y for x, y in zip(v, a)]

    def add(x, r, y):
        return [u+r*v for u, v in zip(x, y)]

    trial = [F(i, 64) for i in range(size)]
    assert exponential(scale(trial), one) == scale(exponential(trial, one))
    assert exponential([-x for x in trial], exponential(trial, one)) == one
    # Manufacture an exact nonzero vacuum and solve for the spatial tilt.
    c = [F(0)]*size
    c[-1] = u = F(1, 8)
    tilt = u*(1-a[-1])/(1-a[-1]*u*u)

    def transfer(v):
        w = scale(v)
        return add(w, tilt, w[::-1])

    e = exponential(c, one)
    lam = transfer(e)[0]
    left = scale(e)
    dot = lambda v: sum(x*y for x, y in zip(left, v))
    nc = [-x for x in c]
    assert transfer(e) == [lam*x for x in e] and lam != 1
    for j in range(size):
        v = one[j:]+one[:j]
        assert dot(transfer(v)) == lam*dot(v)

    def field(v):
        z = exponential(nc, v)
        z[0] = F(0)
        return z

    def tangent(v):
        return [x/lam for x in field(transfer(exponential(c, v)))]

    mean = dot(e[::-1])/dot(e)
    v = field(e[::-1])
    w = add(e[::-1], -mean, e)
    edge = a[-1]*(1-tilt**2)/lam**2
    assert tangent(v) == [edge*x for x in v]
    assert 0 < edge < 1 and edge != edge**2
    for n in range(9):
        lift = exponential(c, v)
        obs = (dot(lift[::-1])-mean*dot(lift))/dot(e)
        assert obs == dot(w[::-1])/dot(e) == (1-mean**2)*edge**n
        v = tangent(v)
        w = [x/lam for x in transfer(w)]
    return dict(perron=str(lam), visible=str(edge), delays=n+1)


def adverse():
    x, y = F(1, 4), F(1, 2)
    for j in (2, 4, 16, 64):
        for n in range(1, 12):
            mass = x**n+(y**n-x**n)/j
            assert 0 < mass-x**n <= F(1, j) and mass >= y**n/j
            target = (y**(n+1)-x**(n+1))/((n+1)*(y-x))
            grid = sum((x+(y-x)*i/j)**n for i in range(j))/j
            assert grid < target < grid+(y**n-x**n)/j
    return dict(levels=j, max_delay=n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print(json.dumps(dict(periods={str(n): cycles(n) for n in range(2, 7)},
                          bounds=bounds(), chart=chart(), adverse=adverse()),
                     sort_keys=True, indent=2))
