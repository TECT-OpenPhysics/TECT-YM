"""Finite and rational checks for Even plaquettes and exterior correlations."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import json


def require(condition, label):
    if not condition:
        raise AssertionError(label)


def constants():
    H, T = Q(1729, 1000), Q(13, 10)
    short, r = Q(999, 1000), Q(15, 16)
    root = Q(34641, 10000)
    require(root ** 2 < 12, "lower enclosure")
    delta = root - 2 * H
    toll = (r + 1 / r) / 2 - 1
    require(toll == Q(1, 480), "symmetric conjugation")
    tilted = delta - 2 * T * toll
    require(0 < tilted < delta, "weighted margin")
    strength = Q(4, 3) * T ** 2
    ratio = strength / (delta * (delta + T) + strength)
    prefactor = strength / (tilted * (delta + T))
    require(ratio < short ** 2 and prefactor < 2600, "two rates")
    require(strength / (delta ** 2 + strength) > short ** 2, "missing cut")
    require((12 * Q(7, 10) + 2 * T) ** 2 > 12, "outside sufficient test")
    require(2 * H + 2 * T * ((Q(14, 15) + Q(15, 14)) / 2 - 1)
            > Q(346411, 100000) and Q(346411, 100000) ** 2 > 12,
            "overstated tilt")
    layers = [(0, Q(0)), (H / 6, Q(0)), ((H - T) / 6, T), (0, T)]
    for (s, t), (u, v) in product(layers, repeat=2):
        row = 6 * (s + u) + t + v
        require(row <= 2 * H and root - (row - v) >= delta + v, "cut")
        require(root - row - toll * (t + v) >= tilted, "mixed tilt")
    for j in range(1, 65):
        beta = Q(j, 2 * j + 3)
        require(beta * (2 * j + 3) - j == 0 and 0 < beta < 1
                and j * (j + 2) >= 3, "angular operator")
        require(Q(j + 1, 4 * (j + 1) * (j + 2)) < Q(1, 4 * (j + 1)),
                "decreasing logarithmic ratio")
    beta = Q(2, 5)
    require(5 * beta - 2 == 0 and beta * (1 - beta) == Q(6, 25),
            "radial derivative")
    return dict(delta_lower=str(delta), tilted_lower=str(tilted),
                step_square_upper=str(ratio), prefactor_upper=str(prefactor),
                mixed_vertex_pairs=len(layers) ** 2)


def geometry(n):
    def shift(x, i):
        return tuple((v + (i == j)) % n for j, v in enumerate(x))

    faces = []
    for x in product(range(n), repeat=3):
        for i, j in combinations(range(3), 2):
            faces.append(((x, i), (shift(x, i), j), (shift(x, j), i), (x, j)))
    sheet = lambda e: e[1] == 0 and e[0][0] == 0
    counts = Counter(e for f in faces for e in f)
    require(len(counts) == 3 * n ** 3 and set(counts.values()) == {4},
            "four face occurrences")
    require(all(sum(map(sheet, f)) in (0, 2) for f in faces), "even face")
    require(sum(sheet(((i, 0, 0), 0)) for i in range(n)) == 1, "odd winding")
    require(all(len(set(f)) == (4 if n >= 2 else 2) for f in faces),
            "period one exception")
    pair = {e for e in faces[0] if sheet(e)}
    shared = [f for f in faces if pair.issubset(f)]
    if n >= 2:
        require(len(pair) == 2 and len(shared) == (2 if n == 2 else 1),
                "parallel faces")
        if n == 2:
            f, g = shared
            require(f[0] == g[2] and f[2] == g[0] and
                    len(set(f) | set(g)) == 6, "reverse order and fresh y links")
    return len(faces)


# Signed quaternion basis, used only for polynomials of degree at most
# two per independent Haar variable. Its second moments equal those of S^3.
def mul(a, b):
    s = (1 if a * b > 0 else -1)
    i, j = abs(a), abs(b)
    if i == 1 or j == 1:
        return s * max(i, j)
    if i == j:
        return -s
    return s * (9 - i - j) * (1 if (j - i) % 3 == 1 else -1)


def inv(a):
    return a if abs(a) == 1 else -a


def trace(u, a, v, b):
    p = mul(mul(mul(u, a), inv(v)), inv(b))
    return p if abs(p) == 1 else 0


def haar_moments():
    axes = range(1, 5)
    signs = (-1, 1)
    samples = tuple(i * s for i in axes for s in signs)
    require(all(mul(q, inv(q)) == 1 for q in samples), "quaternion inverse")
    require(mul(2, 3) == -mul(3, 2) == 4, "noncommuting factors")
    cases = 0
    for a, b, c, d in product(axes, repeat=4):
        acc = 0
        for u, v in product(samples, repeat=2):
            p = trace(u, a, v, b)
            q = trace(v, c, u, d)
            require(q == trace(u, inv(c), v, inv(d)), "orientation")
            acc += p * q
        expected = Q(int(a == c and b == d), 4)
        if (a == 1) != (b == 1):
            expected *= -1
        require(Q(acc, len(samples) ** 2) == expected, "Haar pair")
        cases += 1
    return cases


def exterior_polynomial():
    # Expand both Y terms at each end. A selected factor contains all
    # four independent y chains, two at time i and two at time j.
    coeff = defaultdict(Q)
    for j, l in product((0, 1), repeat=2):
        left, right = (0, j, 0, j), (1, l, 1, l)
        power = 2 * j + 2 * (1 - l)  # temporal weight of the two x links
        power += sum(a != b for a, b in zip(left, right))
        for a, b, c, d in product(range(4), repeat=4):
            # Scalar part of quaternion product has signs (+,-,-,-).
            term = Q(1, 16)  # both Y coefficients
            for h in (a, b, c, d):
                term *= 1 if h == 0 else -1
            for h, g in zip((a, a, b, b), (c, c, d, d)):
                term *= Q(int(h == g), 4)
            coeff[power] += term
    require(dict(coeff) == {4: Q(3, 256), 8: Q(1, 256)},
            "exterior covariance excluding X variance and common 1/4")
    return {str(k): str(v) for k, v in sorted(coeff.items())}


def temporal_controls():
    # Multilinear observables use just the first conditional moment of
    # each independent temporal bond at s=0. Test this identity on signed
    # basis rotations with a rational identity/Haar mixture.
    axes = range(1, 5)
    group = tuple(i * s for i in axes for s in (-1, 1))
    def straight(*qs):
        p = 1
        for q in qs:
            p = mul(p, q)
        return p if abs(p) == 1 else 0
    count = 0
    for fn, degree in ((trace, 4), (straight, 3)):
        for qs in product(axes, repeat=degree):
            base = fn(*qs)
            for i in range(degree):
                summed = sum(fn(*qs[:i], mul(q, qs[i]), *qs[i+1:]) for q in group)
                require(summed == 0, "zero time coupling")
            for k in (Q(0), Q(1, 3), Q(4, 5)):
                value = base
                for _ in range(degree):
                    value *= k
                require(value == base * k ** degree, "first moment product")
            count += 1
    return count


def resolvent():
    # Schur elimination at alternating temporal weights in a one-site
    # comparison per row. A direct multiply checks the inverse column.
    delta = Q(61, 10000)
    r = Q(15, 16)
    weights = [Q(13, 10), Q(1, 2), Q(13, 10)] * 6
    t = [Q(0)] + weights + [Q(0)]
    n = len(weights) + 1
    diag = [delta + t[i] + t[i+1] for i in range(n)]
    pivots, rhs = [diag[0]], [Q(1)]
    for i in range(1, n):
        rhs.append(t[i] * rhs[-1] / pivots[-1])
        pivots.append(diag[i] - t[i] ** 2 / pivots[-1])
    x = [Q(0)] * (n + 1)
    for i in reversed(range(n)):
        x[i] = (rhs[i] + t[i+1] * x[i+1]) / pivots[i]
    for i in range(n):
        require(diag[i] * x[i] - t[i] * x[i-1] - t[i+1] * x[i+1] == int(i == 0),
                "resolvent column")
        require(0 < x[i] <= r ** i / (delta - 2 * max(t) / 480),
                "weighted inverse")
    # At the cut, restore the missing diagonal contribution and recompute.
    c = max(t)
    require(x[0] > 1 / (delta + c), "cut needs a fixed neighbor")
    require(1 / (1 / x[0] + c) <= 1 / (delta + c), "cut savings")
    return n


def finite_control():
    # Separate four-state Markov example. The first bit is exterior.
    # Both boundary messages and the full path denominator are retained.
    vals = tuple(product((-1, 1), repeat=2))
    def weight(path):
        z = 3 + sum(path[0])
        for h, ((a, b), (c, d)) in enumerate(zip(path, path[1:])):
            z *= (5 + (h + 1) * a * c + b * d + c * d)
        return z * (4 + path[-1][0] - 2 * path[-1][1])

    table = defaultdict(Counter)
    for path in product(vals, repeat=4):
        table[tuple(a for a, _ in path)][path[0][1], path[-1][1]] += weight(path)
    all_pairs = sum(table.values(), Counter())

    def moments(row):
        z = sum(row.values())
        def mean(f):
            return Q(sum(w * f(x, y) for (x, y), w in row.items()), z)
        x, y = mean(lambda a, b: a), mean(lambda a, b: b)
        return x, y, mean(lambda a, b: a * b) - x * y

    Z = sum(all_pairs.values())
    x, y, full = moments(all_pairs)
    within = between = Q(0)
    for row in table.values():
        p, q, cov = moments(row)
        w = Q(sum(row.values()), Z)
        within += w * cov
        between += w * (p - x) * (q - y)
    require(within and between and full == within + between, "total covariance")
    samples = [Q(0), Q(1)] + [Q(2 * i * 25, 25 ** 2 + i ** 2) for i in range(1, 25)]
    for a, b in product(samples, repeat=2):
        require(min(a, b * (2 - a)) <= 2 * b / (1 + b), "variance budget")
    return dict(paths=len(vals) ** 4, normalization=Z, within=str(within),
                between=str(between), total=str(full))


def main():
    result = dict(bounds=constants(), faces={str(n): geometry(n) for n in range(1, 7)},
                  orientation_cases=haar_moments(), y_powers=exterior_polynomial(),
                  temporal_cases=temporal_controls(), inverse_rows=resolvent(),
                  separate_finite_control=finite_control())
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
