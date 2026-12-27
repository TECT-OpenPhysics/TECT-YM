"""Finite adversarial controls for the triple-seam radius, standard library only."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations, product
import json


def shift(x, i, n):
    return tuple((t + (i == k)) % n for k, t in enumerate(x))


def edges(f, n):
    x, i = f
    a, b = sorted({0, 1, 2} - {i})
    return {(x, a), (x, b), (shift(x, a, n), b), (shift(x, b, n), a)}


def cube_check():
    x = (5, 5, 5)
    faces = [(y, i) for i in range(3) for y in (x, shift(x, i, 6))]
    z = [F(i, 72) for i in range(7)]
    count = 0
    for g in faces[1:]:
        table = Counter()
        for order in permutations(set(faces) - {faces[0], g}):
            boundary = edges(faces[0], 6)
            ranks = []
            for f in order:
                boundary ^= edges(f, 6)
                ranks.append(len(boundary))
            assert boundary == edges(g, 6)
            assert set(ranks[:3]) <= {6, 8}
            table[tuple((k-4)//2 for k in ranks[:3])] += 1
            count += 1
        for v in z:
            total = 0
            for label, times in table.items():
                a, b, c = [(1+v**k)/(2*(1-v**k)) for k in label]
                total += times*(a*b*c-(a+c)/12)
            target = ((1+v)**4*(1+8*v+v*v) if g[1] == 0 else
                      1+8*v+26*v**2+36*v**3+26*v**4+8*v**5+v**6)
            assert total*(1-v*v)**3 == target
    return count


def characters(n):
    # All lengths are in half-steps. Compare group algebra coefficients mod 2N
    # before evaluating a Fourier transform, including the translated seam.
    by_link = defaultdict(set)
    support = {}
    for x in product(range(n), repeat=3):
        for i in range(3):
            f = (x, i)
            support[f] = edges(f, n)
            for e in support[f]:
                by_link[e].add(f)
    assert all(len(s) == 4 for s in by_link.values())

    def adjacent(f):
        return set.union(*(by_link[e] for e in support[f])) - {f}

    def displacement(f, g):
        return tuple((2*(g[0][k]-f[0][k])+(f[1] == k)-(g[1] == k)) % (2*n)
                     for k in range(3))

    def stencil(i):
        for j in range(3):
            if i == j:
                for k in {0, 1, 2} - {i}:
                    for sign in (-2, 2):
                        yield j, tuple(sign*(l == k) for l in range(3))
            else:
                for a, b in product((-1, 1), repeat=2):
                    yield j, tuple(a*(l == i)+b*(l == j) for l in range(3))

    rows = steps = 0
    for x, i in product([(0, 0, 0), (n-1, n-1, n-1), (0, n-1, 1)], range(3)):
        f = (x, i)
        neighbors = adjacent(f)
        assert len(neighbors) == 12
        direct = Counter()
        corners = Counter()
        for middle in neighbors:
            for g in adjacent(middle):
                delta = displacement(f, g)
                key = (g[1], delta)
                direct[key] += 1
                steps += 1
                for k in range(3):
                    assert delta[k] % 2 == ((i == k) != (g[1] == k))
                if g in neighbors:
                    same = support[f] & support[g] & support[middle]
                    corners[g, bool(same)] += 1
        for g in neighbors:
            assert corners[g, True] == 2
            assert corners[g, False] == 2*(i != g[1])
        expected = Counter((k, tuple((a+b) % (2*n) for a, b in zip(u, v)))
                           for j, u in stencil(i) for k, v in stencil(j))
        assert direct == expected and direct[i, (0, 0, 0)] == len(neighbors)
        assert direct[i, tuple(4*(k == (i+1) % 3) for k in range(3))] == 1
        rows += 1
    return rows, steps


def words():
    words = set(permutations("fgll"))
    remain = {w for w in words if len(set(("f",)+w[:2])) == 3}
    assert {(w[0], w[-1]) for w in remain} == set(product("gl", "fl"))
    assert len(remain) == 4 and len(words - remain) == 8
    # Independent binary labels satisfy conservation at the corner. Obtain
    # joint singlet probabilities first, then the exact-subset law.
    pairs = [(0, 1), (0, 2), (1, 2)]
    probs = {}
    for mask in range(8):
        active = [pairs[i] for i in range(3) if mask & (1 << i)]
        good = 0
        for labels in product(range(4), repeat=len(active)):
            sums = [0, 0, 0]
            for (i, j), x in zip(active, labels):
                sums[i] ^= x
                sums[j] ^= x
            good += not any(sums)
        probs[mask] = F(good, 4**len(active))
    exact = {}
    for i in reversed(range(8)):
        exact[i] = probs[i] - sum(w for k, w in exact.items() if k & i == i)
        assert exact[i] == F([6, 3, 0, 1][i.bit_count()], 16)
    assert probs[7] != probs[1]*probs[2]*probs[4]
    # Omitting the spectral derivative changes a non-scalar two-step entry.
    v, j = F(1, 12), F(1, 24)
    A, B = [sum(y*t/(1-t)**r for y, t in [(1, v), (3, v*j), (-4, v*v)])/16
            for r in (1, 2)]
    assert A*B > 0
    # J^2 has a same-normal displacement by two steps with multiplicity one.
    return dict(surviving_words=len(remain), corner_singlet=probs[7],
                dropped_feedback_per_two_step=A*B)


def estimates():
    d, z = F(28, 223), F(1, 9)
    tail = 256*d/(2**22*(1-F(1, 2**45)))
    price = 32*d*2**68*600*F(1, 2**124)
    assert tail < F("8e-6") and price < F("4e-14")
    assert (4*3)**2*3 < 21**2
    assert 21*(tail + 10**4*price) < F(".001")
    s = F(1, 2**62)
    assert 1-5*s**2/12 > F(".99")
    assert 2*F(".33")/F("1.33") > F(".49")
    det = []
    for q in [F(".49"), F("1.7")]:
        top = (q+2-F(".1"))/2
        first = top-q-(1-q/2)/16
        assert first > 0 and top > 1
        det.append((top-1)*first-F(1, 16))
    assert min(det) == F(1, 100)
    ratio = F(17, 7)
    slope = F(1, 2)-ratio/16
    linear = F(7, 5)-F(1, 8)-ratio*(F(3, 40)+F(3, 8))
    assert slope == F(39, 112) > F(".34") and linear == F(51, 280) > 0
    assert F(7, 5)**2 < 2 and 2*F(1, 16) < F(3, 8)**2
    low = 4*F("1.33")/10-F(".001")
    assert min(low, 8*F(".34")-F(".001")) > F(1, 2)
    a, b, c = [F(25, 256)*z**(2-i)/(3**i*(1-z**(4-i))) for i in range(3)]
    p, t = [((1-z)**(-i)+3*z*(1-z**2)**(-i))/16 for i in (1, 2)]
    top = 25*z*(1+9*z*z+6*z**3)/(4096*(1-z))
    assert 512*(3*c+a) < 18
    assert 1-512*(3*c+a)*z*z > F(".78")
    pa = sum(v*z**i for i, v in enumerate([1, 8, 26, 36, 26, 8, 1]))/(1-z*z)**3
    assert pa + 512*(top+3*b*z*z) < 3
    assert (1+z)**4*(1+8*z+z*z)/(1-z*z)**3 < F("3.01")
    assert 256*max(c+a+p*p/2, 2*b+p*t) < F("4.21")
    assert F("4.21")*z*z < F(".052")
    assert 8+144*F(".052") < 16
    assert 10000*(1-price/4)-4 > 9900
    assert 2-F("6.01")/9900 > F("1.7")
    assert (F("5.67")/4-1-F(1, 16))**2 > F(1, 8)
    assert 3*16+F("5.67")**2 < 81
    high = [4*F(".34")*(2+18*x)-81*F("4.21")*x*x-F(".001") for x in [0, z]]
    assert min(high) > 1
    return dict(plane_determinants=det, pole_slope=slope, linear_reserve=linear,
                low_margin_over_beta=low, high_endpoints_over_beta=high,
                log_tail_over_beta=tail, clock_error_over_alpha=price)


def grids():
    # 3 < pi < 22/7. A coordinate box would not follow from the radial theorem.
    for x in [F(1, 6), F(1, 4)]:
        assert 3*(x-x**3/6)**2 > F(1, 16)
    assert 3*(F(22, 7)/11)**2 < F(1, 4) < 3*(F(3)/9)**2
    assert 2*F(22, 7)/14 < F(1, 2) <= 2*F(3)/12
    return dict(first_even_noncentral=14, first_odd=11)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    periods = [6, 9, 11, 14, 15]
    checks = [characters(n) for n in periods]
    result = dict(periods=periods, rows=sum(r for r, _ in checks),
                  two_step_paths=sum(k for _, k in checks),
                  cube_orders=cube_check(), **words(), **estimates(), **grids(),
                  scope="Finite algebra and phase controls only")
    print(json.dumps(result, indent=2, sort_keys=True, default=str))
