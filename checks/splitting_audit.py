"""Exact controls for the connected Wilson plane response. Standard library."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
import json


def slices(n):
    # Horizontal boundary map. A vertical slab is a 1-cycle.
    # Enumerate all horizontal sets for small cross sections.
    assert n in (2, 3, 4)
    boundaries = []
    for i, j in product(range(n), repeat=2):
        def edge(a, b, axis):
            return 1 << (2*((a % n)*n + b % n) + axis)
        boundaries.append(edge(i, j, 0) ^ edge(i, j, 1)
                          ^ edge(i+1, j, 1) ^ edge(i, j+1, 0))
    table = [0]
    for mask in boundaries:
        table.extend([v ^ mask for v in table])
    weights = Counter(table)
    assert len(weights) == 2**(n*n-1) and set(weights.values()) == {2}
    assert table[-1] == 0
    # Verify the slab minimum directly using oriented edges mod two.
    adj = [[] for _ in boundaries]
    for i, j in product(range(n), repeat=2):
        v = i*n+j
        for axis, w in enumerate((((i+1) % n)*n+j, i*n+(j+1) % n)):
            adj[v].append((w, 2*v+axis))
            adj[w].append((v, 2*v+axis))

    def cycles(v, root, mask, seen):
        for w, eid in adj[v]:
            if mask >> eid & 1:
                continue
            nxt = mask | 1 << eid
            if w == root:
                yield nxt
            elif w not in seen and nxt.bit_count() < 7:
                yield from cycles(w, root, nxt, seen | {w})

    short = set(cycles(0, 0, 0, {0}))
    assert min(v.bit_count() for v in short) == min(n, 4)
    if n == 2:
        assert len(boundaries) == 4  # A closed horizontal wrapping plane.
        return {"wrapping": len(boundaries)}
    # Two nonzero slabs need two transitions, three cannot fit.
    assert 2*min(v.bit_count() for v in short)+2 > 7
    ends = {}
    for i, z in enumerate(table):
        if z and i.bit_count()+z.bit_count() < 7:
            ends.setdefault(z, []).append(i)
    pairs = {(z, i, j) for z, hs in ends.items() for i, j in product(hs, repeat=2)
             if z.bit_count()+i.bit_count()+j.bit_count() <= 7}
    assert pairs == {(z, 1 << i, 1 << i) for i, z in enumerate(boundaries)}
    return {"cube_count": len(pairs)*n, "min_slab": min(z.bit_count() for z in short)}


# Signed axes 1, i, j, k in quaternion coordinates.
def mul(a, b):
    i, j = abs(a), abs(b)
    sign = 1 if a*b > 0 else -1
    if 1 in (i, j):
        return sign*i*j
    if i == j:
        return -sign
    return sign*(9-i-j)*(1 if (i, j) in ((2, 3), (3, 4), (4, 2)) else -1)


def word(seq):
    q = 1
    for a in seq:
        q = mul(q, a)
    return q


def inv(q):
    return q if abs(q) == 1 else -q


def half(seq):
    q = word(seq)
    return q if abs(q) == 1 else 0


def haar():
    axes = tuple(i for i in range(-4, 5) if i)
    assert all(mul(a, inv(a)) == 1 for a in axes)
    assert all(mul(a, mul(b, c)) == mul(mul(a, b), c)
               for a, b, c in product(axes, repeat=3))
    singlet = total = 0
    for a, c in product(axes, repeat=2):
        vals = [4*half([a, q])*half([inv(q), c]) for q in axes]
        singlet += F(sum(vals), len(axes))**2
        # Integrate the private paths first for the fourth-degree q term.
        total += F(sum(v*v for v in vals), len(axes))
    weights = singlet/64, (total-singlet)/64
    assert weights == (F(1, 4), F(3, 4))
    # Tree gauge on four verticals and three lower sides.
    # Conditional rotations preserve the independent Haar chord law.
    # The remaining five variables occur twice each.
    count = 0
    for d, p, q, r, s in product(axes, repeat=5):
        top = (p, q, r, s)
        bottom = (1, 1, 1, d)
        w = half(bottom)*half(top)
        if w:
            for u, v in zip(bottom, top):
                w *= half([u, inv(v)])
            count += w
    cube = F(count, len(axes)**5)
    assert cube == F(1, 2**10)
    return weights, cube


def direct(n, m, k, a2):
    # Cut the time interval to [-m,n+m]. Use integer lengths of
    # shared steps. Compute the free fourth moment before subtraction.
    b = k**4
    ans = F()
    for u, v in product(range(-m, n+m+1), repeat=2):
        f, g = set(range(*sorted((0, u)))), set(range(*sorted((n, v))))
        overlap = len(f & g)
        length = len(f)+len(g)
        private = k**(3*length)
        shared = k**len(f ^ g)*(1+3*a2**overlap)/4
        joint = private*shared
        disconnected = b**length
        if not overlap:
            assert joint == disconnected
        ans += joint-disconnected
    return ans/b**n


def check_response(weights):
    tested = 0
    for k, a2 in product((F(1, 32), F(1, 5), F(13, 40)), (F(1, 29), F(1, 12))):
        x, b = k**2, k**4
        def H(r):
            return (b+r)/(4*b)+(b+r)**2/(4*b*(b-r))
        assert H(1)+H(b*b) == 0 and H(b*b) != 0
        ws, wt = weights
        slope = ws*x/(1-x)+wt*x*a2/(1-x*a2)-b/(1-b)
        assert slope == H(1)+ws*H(k**6)+wt*H(k**6*a2)
        assert slope != H(1)+wt*H(k**6)+ws*H(k**6*a2)
        assert 3*slope >= x/2
        def W(l):
            return ws*x**l+wt*(x*a2)**l-b**l
        def tail(m):
            return sum(b**j for j in range(1, m+1))
        for n, m in product(range(8), (0, 1, 3, 5)):
            B = tail(m)
            outside = 2*sum(b**l*(1+2*tail(m-l))*W(l) for l in range(1, m+1))
            inside = sum((n+1-l+2*B+(l == n)*B**2)*W(l) for l in range(1, n+1))
            assert direct(n, m, k, a2) == inside+outside
            if m:
                assert outside > 0
            if n == 0 and m == 1:
                assert outside == 2*b*W(1) and outside != 2*W(1)
            tested += 1
    return tested


def bounds(cube):
    Q, radius, s = F(4, 3), F(1, 2**17), F(1, 2**62)
    y, k, j = F(1, 4), F(13, 40), 6
    assert 1-F(1, 63) > 0 and F(62, 64)/4 > F(1, 5)
    assert F(64, 62)/4 < F(1, 3)
    assert 1/(4+F(13, 10)**2/6) >= F(1, 5)
    assert k*k < F(1, 9) and F(1, 50) > F(1, 128)
    assert Q*k < 1 and Q*y/3 < 1 and Q**4*k**4 < F(1, 2)
    assert k**(j-4) < F(9, 16) and 5**4*y**(j-4)/3**j < F(9, 16)
    assert max(Q**j*k**(j-4), 5**4*(Q/3)**j*y**(j-4)) < Q**4
    assert Q-4096*radius >= F(5, 4)
    assert 36*Q**4*8 < 4096/Q and 36*Q**4*4 <= 456
    assert 456*radius < F(1, 32)
    assert max(j*F(4, 5)**j for j in range(1, 7)) < 2
    velocity = 36*(4+8*2*F(1, 8))
    deriv = velocity*radius/(F(3, 32)-F(1, 64))
    assert velocity*radius < F(1, 256) and (1+deriv)/2 < F(3, 4)
    delta = deriv*Q**4
    assert delta == F(1, 15) and 10*delta < 1
    cap = 2*F(1, 10)
    H = cap/radius**4
    quartic = 3*4*2*2*cube
    assert quartic == F(3, 64)
    assert max(H*16/(1-F(1, 4)), (H+quartic)*64) <= 2**73
    assert cap/radius**6/(1-s/radius) <= 2**101
    rel = max(2**73*128*s*s, 2**101*s*s/quartic)
    assert rel <= F(1, 2**18) < F(1, 512)
    return dict(radius=str(radius), perturbation=str(delta),
                quartic=str(quartic), relative=str(rel))


def amplitudes():
    checks = 0
    for h in (2, 5, 12, 20):
        s = F(1, h)
        r = 1-s**2
        for n in (0, 1, h, h*h, h**3):
            a = F(1, 12)+F(1, 6)*r**n
            assert 0 <= a-F(1, 12) <= F(1, 6)/(1+n*s*s)
            assert 0 <= F(1, 4)-a <= n*s*s/6
            checks += 1
        assert (1+F(1, h))**h >= 2  # Rate convergence alone.
    return checks


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    weights, cube = haar()
    print(json.dumps(dict(slices={n: slices(n) for n in (2, 3, 4)},
                          cube=str(cube), weights=list(map(str, weights)),
                          windows=check_response(weights),
                          bounds=bounds(cube), amplitudes=amplitudes()),
                     indent=2, sort_keys=True))
