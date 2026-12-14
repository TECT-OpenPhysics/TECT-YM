"""Exact adversarial checks for the centered Wilson transfer audit."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
import json


def verify(ok, case):
    if not ok:
        raise ArithmeticError(case)


def angular():
    # Recover the numerator of -Ag/g by multiplying polynomials in x.
    def add(*args):
        out = Counter()
        for a in args:
            out.update(a)
        return {j: v for j, v in out.items() if v}

    def mul(*args):
        out = {0: F(1)}
        for a in args:
            nxt = Counter()
            for j, v in out.items():
                for k, w in a.items():
                    nxt[j + k] += v * w
            out = dict(nxt)
        return out

    def diff(a):
        return {j - 1: v * j for j, v in a.items() if j}

    D = {0: 1, 2: -1}
    minus = {0: -1}
    tests = 0
    for j, u in product(range(33), (F(0), F(1, 7), F(9), F(95, 2))):
        beta = F(j, 2 * j + 3) if j else F(2, 5)
        # g'/g = P/D. Compute -D * Ag/g, using the differentiated
        # radial generator for j=0.
        P = add({1: -j}, mul({0: -beta * u}, D))
        drift = add(mul({0: u}, D), {1: -3 if j else -5})
        V = {0: j * (j + 1)} if j else mul({0: 3, 1: 2 * u}, D)
        lhs = add(mul(minus, diff(P), D), mul(P, diff(D)),
                  mul(minus, P, P), mul(minus, drift, P), V)
        rhs = mul(D, add({0: j * (j + 2) if j else 3},
                         mul({0: beta * (1 - beta) * u ** 2}, D)))
        verify(lhs == rhs, "sphere square completion")
        tests += 1
    coeff = [F(1)]
    for i in range(48):
        coeff.append(coeff[-1] / (4 * (i + 1) * (i + 2)))
    z = dict(enumerate(coeff))
    log_numerator = add(mul(diff(diff(z)), z), mul(minus, diff(z), diff(z)))
    verify(all(v < 0 for v in log_numerator.values()) and 2 * z[1] == F(1, 4),
           "log curvature")
    return tests


def graph():
    out = {}
    for n in range(1, 6):
        hist = defaultdict(Counter)
        for base in product(range(n), repeat=3):
            for i, j in combinations(range(3), 2):
                v, face = list(base), []
                for d, sign in ((i, 1), (j, 1), (i, -1), (j, -1)):
                    if sign < 0:
                        v[d] = (v[d] - 1) % n
                    face.append((tuple(v), d))
                    if sign > 0:
                        v[d] = (v[d] + 1) % n
                verify(tuple(v) == base, "loop closure")
                verify(len(set(face)) == (4 if n > 1 else 2), "repeated occurrence")
                for a, b in combinations(face, 2):
                    hist[a][b] += 1
                    hist[b][a] += 1
        verify(len(hist) == 3 * n ** 3, "row size")
        verify(all(sum(h.values()) == 12 for h in hist.values()), "multiplicity")
        e = ((0, 0, 0), 0)
        verify(bool(hist[e][e]) == (n == 1), "self-incidence")
        if n > 1:
            verify(hist[e][((0, 1, 0), 0)] == (2 if n == 2 else 1), "parallel")
        out[n] = len(hist[e])
    return out


def propagation():
    H, T = F(1729, 1000), F(13, 10)
    # Enclose the radical from both sides without floating point.
    lo, hi = F(3464101, 10**6), F(3464102, 10**6)
    verify(lo**2 < 12 < hi**2, "root enclosure")
    delta = lo - 2 * H
    r = F(15, 16)
    slope = r + 1 / r - 2
    verify(delta > T * slope > 0, "margin")
    verify(T * (F(14, 15) + F(15, 14) - 2) > hi - 2 * H, "faster rate control")
    verify(T > r * (T + hi - 2 * H), "false free-end geometric barrier")
    verify((2 * H) ** 2 > 9, "wrong local constant")
    c = F(4, 3) * T ** 2
    verify(c / (c + delta * (delta + T)) < F(999, 1000) ** 2,
           "old short bound")
    verify(c < 2600 * (delta - T * slope) * (delta + T), "old long bound")
    G = [F(1), 1 + slope]
    for i in range(2, 100):
        G.append((2 + slope) * G[-1] - G[-2])
    for i in range(1, len(G)):
        verify(G[i] * (1 + r) * r**i == 1 + r**(2*i + 1), "envelope")
        verify(G[i] >= (1 + slope) * G[i-1], "monotone comparison")
        verify(G[i-1] > r * G[i], "finite tail does not give exact half-line rate")

    # Forward elimination, then explicit multiplication of the solution.
    layers = ((F(0), F(0)), (H/6, F(0)), (F(0), T),
              ((H - T)/6, T), ((H - T/4)/6, T/4))
    paths = 0
    for length in range(1, 6):
        for word in product(layers, repeat=length):
            s, t = map(list, zip(*word))
            s.append(F(0))
            t.append(F(0))
            d = [lo - 6 * (s[j] + s[j+1]) for j in range(length)]
            rhs, piv = [t[0]], [d[0]]
            for j in range(1, length):
                rhs.append(t[j] * rhs[-1] / piv[-1])
                piv.append(d[j] - t[j] ** 2 / piv[-1])
            sol = [F(1)] + [F(0)] * (length + 1)
            for j in reversed(range(length)):
                sol[j+1] = (rhs[j] + t[j+1] * sol[j+2]) / piv[j]
            for j in range(length):
                verify(t[j] * sol[j] + t[j+1] * sol[j+2] == d[j] * sol[j+1],
                       "original comparison equations")
                verify(0 <= sol[j+1] * G[j+1] <= 1, "all observation depths")
                verify((sol[j+1] == 0) == (0 in t[:j+1]), "broken time edge")
            paths += 1
    return dict(paths=paths, slope=str(slope), surplus_lower=str(delta - T * slope),
                short=str(1/G[1]), envelope=str(1+r))


# Real quaternion trace tensor obtained from complex 2-by-2 matrices.
def multiply(a, b):
    return tuple(sum(a[2*i+k] * b[2*k+j] for k in (0, 1))
                 for i in (0, 1) for j in (0, 1))


def face_tensor():
    # Gaussian integers of modulus zero or one are exact in these operations.
    basis = ((1, 0, 0, 1), (1j, 0, 0, -1j), (0, 1, -1, 0), (0, 1j, 1j, 0))

    def adj(a):
        return tuple(a[j].conjugate() for j in (0, 2, 1, 3))

    out = {}
    for idx in product(range(4), repeat=4):
        u, a, v, b = (basis[i] for i in idx)
        p = multiply(multiply(u, a), multiply(adj(v), adj(b)))
        trace = (p[0] + p[3]) / 2
        verify(trace in (-1, 0, 1), "exact basis trace")
        if trace:
            out[idx] = int(trace.real)
    return out


def period_two():
    # Contract u,v directly in the two oriented faces, including the
    # order swap for the translated face, without a quaternion trace rule.
    c = face_tensor()
    tensors = []
    for reverse in (False, True):
        terms = Counter()
        for (u, a, v, b), f in c.items():
            for (w, h, z, l), g in c.items():
                if (u, v) == ((z, w) if reverse else (w, z)):
                    terms[a, b, h, l] += F(f*g, 16)
        tensors.append({idx: x for idx, x in terms.items() if x})
    same, other = tensors
    verify(all(a == h and b == l and val == F(1, 4)
               for (a, b, h, l), val in same.items()) and len(same) == 16,
           "same-face normalization")
    verify(same != other and len(other) == 16, "orientation-sensitive")
    for (a, b, h, l), val in other.items():
        verify((a, b) == (h, l) and val == F((-1)**((a != 0)+(b != 0)), 4),
               "inverted pair")
    # Build a sparse polynomial of link incidences from the two Y choices.
    terms = Counter()
    for i, j in product((0, 1), repeat=2):
        for row, f in other.items():
            for col, g in other.items():
                if row != col:
                    continue
                edges = [(0, i), (0, i), (1, j), (1, j), (0, 1),
                         (0, 1), (i, j), (i, j)]
                terms[sum(a != b for a, b in edges)] += f*g / 4**4
    verify(terms == {4: F(3, 256), 8: F(1, 256)}, "joint moments")
    # A separate isotropic test law, a mixture of identity and fresh
    # Haar. Its first and second centered multipliers are both w.
    for w in (F(0), F(1, 3), F(5, 6), F(1)):
        for n in range(1, 6):
            k = w**n
            A = k + (1-k) / 4
            verify(A == (1 + 3*w**n) / 4 and A >= k*k, "second moment")
            value = sum(v * k**i for i, v in terms.items()) / 4
            value += k**4 * (A**2 - k**4) / 64
            verify((value > 0) == (k > 0), "positive coefficient")
    return dict(entries=len(c), y_powers={i: str(v) for i, v in terms.items()})


def tails():
    # Finite positive model with known Perron vector (1,2).
    # Pinning the auxiliary site breaks the correct boundary ratio.
    a, b = F(1), F(1)
    for _ in range(8):
        a, b = 2*a + b, a + F(7, 2)*b
    verify(abs(b/a - 2) < F(1, 1000), "integrated tail")
    verify(F(1, 2) != 2 and F(7, 2) != 2, "pinned tail")
    # A two-row family with unequal marginals checks forward and reverse
    # centered coefficients against a direct covariance computation.
    count = 0
    for a, b, c, d in product(range(1, 5), repeat=4):
        f = F(d, c+d) - F(b, a+b)
        g = F(d, b+d) - F(c, a+c)
        exact = F((a*d-b*c)**2, (a+b)*(c+d)*(a+c)*(b+d))
        verify(f*g == exact, "two directions")
        count += 1
    return count


if __name__ == "__main__":
    print(json.dumps(dict(sphere=angular(), neighbors=graph(), time=propagation(),
                          moments=period_two(), adjoints=tails()), indent=2, sort_keys=True))
