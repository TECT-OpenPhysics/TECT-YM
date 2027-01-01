"""Finite checks for the Kelvin and cubic transfer estimates. CPython 3.12."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial as fac, comb
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kelvin_cells import build, boundary, edge


def meshes():
    results = []
    for kind, n in [('kelvin', 2), ('kelvin', 3), ('kelvin', 4),
                    ('cube', 3), ('cube', 4)]:
        m = build(kind, n)
        incident = {e: Counter() for e in m.edges}
        for face in m.faces:
            row = {edge(*pair) for pair in boundary(face)}
            d = len(face)
            assert len(row) == d
            for e in row:
                for f in row - {e}:
                    incident[e][f, d] += 1
        seam = set.union(*(m.seam(i) for i in range(3)))
        assert seam and seam < set(m.edges)
        expected = (3, 10) if kind == 'kelvin' else (12, 0)
        for e, row in incident.items():
            assert all(v == incident[f][e, d] for (f, d), v in row.items())
            by_size = Counter()
            for (f, d), v in row.items():
                by_size[d] += v
            assert (by_size[4], by_size[6]) == expected
            assert sum(row.values()) == len({f for f, d in row})
        results.append(dict(kind=kind, periods=n, edges=len(m.edges),
                            seam=len(seam), coface_weights=expected))
    return results


def sphere():
    # Haar slice moments versus power series. The second pass uses
    # the Riccati equation after clearing the positive denominator.
    size = 24
    c = [Q(comb(2*j, j), 4**j*(j+1)*fac(2*j)) for j in range(size+1)]
    slopes = [(j+1)*c[j+1]/c[j] for j in range(size)]
    assert 2*slopes[0] == Q(1, 4)
    assert all(a > b for a, b in zip(slopes, slopes[1:]))
    for k in range(1, size):
        paired = sum((i-j)*(slopes[i]-slopes[j])*c[i]*c[j]/2
                     for i, j in ((i, k-i) for i in range(k+1)))
        direct = sum(c[i]*c[k+1-i]*((k+1-i)*(k-i)-i*(k+1-i))
                     for i in range(k+2))
        assert direct == paired < 0
    for m in range(1, 13):
        # I_m(t) = t^m A_m(t^2), I_{m+1}(t) = t^(m+1) B_m(t^2).
        a = [Q(1, 2**(m+2*j)*fac(j)*fac(m+j)) for j in range(size)]
        b = [v/(2*(m+j+1)) for j, v in enumerate(a)]
        for k in range(size):
            left = sum((1+2*(j-i))*a[i]*b[j] for i, j in
                       ((i, k-i) for i in range(k+1)))
            right = sum(a[i]*(a[k-i]-(2*m+1)*b[k-i]) for i in range(k+1))
            right -= sum(b[i]*b[k-i-1] for i in range(k))
            assert left == right
        assert sum(Q(2*j+1, 2) for j in range(1, m+1)) == Q(m*(m+2), 2)
    return dict(curvatures=size-1, riccati=size*12, degrees=12)


def constants():
    # Absolute density error from summing multiplicities.
    t_min, length_factor = 1, 6
    upper_length = length_factor+1
    z = (1+Q(3, 2*t_min))**(-length_factor*t_min)
    series = (1+z)/(1-z)**3-1
    partial = sum((j+1)**2*z**j for j in range(1, 20))
    assert 0 < series-partial <= 21**2*z**20/(1-z*Q(22, 21)**2)
    eps = Q(1, 60)
    assert series < eps
    budget = Q(1, 100)
    twice = 2*upper_length*budget/3
    assert twice < 1
    alpha = (1-eps)*(1-twice)/(1+eps)
    b = Q(1, 12)
    assert 1-alpha < b
    exp1 = Q(11, 4)
    assert sum(Q(1, fac(j)) for j in range(6))+Q(1, fac(6))/(1-Q(1, 7)) < exp1
    q = 2*budget*upper_length*exp1/(1-b*exp1)
    assert b*exp1 < 1 and 2*q < 1
    # Expose the failure of this coarse *sufficient test* if doubled.
    assert 2*q*2 >= 1
    lo, hi = (1-eps)**2*(1-twice), (1+eps)**2/(1-twice)
    dev = Q(2, 23)
    assert lo >= 1-dev and hi <= 1+dev
    density = (1-dev)/(1+dev)
    assert density <= alpha**2 and (1-b)**2 <= alpha**2
    # The mean and variance witnesses can use the stronger ratio.
    v = (1-b)**2/4
    joint = (1-b)**4*Q(3, 8)
    assert v == Q(121, 576) and joint == Q(14641, 55296)
    return dict(series=str(series), minorization=str(alpha),
                weighted=str(q), spatial=str(2*q), below=str(lo),
                above=str(hi), variance=str(v), joint=str(joint))


def witness():
    # q(W) = (4W^2-1)(4W^2-12). Compute the full Haar variance.
    moment = [Q(comb(2*i, i), 4**i*(i+1)) for i in range(5)]
    poly = [12, -52, 16]
    mean = sum(c*moment[i] for i, c in enumerate(poly))
    second = sum(c*d*moment[i+j] for i, c in enumerate(poly)
                 for j, d in enumerate(poly))
    assert mean == 1 and second-mean**2 == 101
    assert (23-25*Q(1, 9))**2 > 4*second
    assert 23-25*Q(1, 9) > 0
    # Independent Haar quaternion coordinates. A three-vector has
    # three cross-product components, each with two diagonal squares.
    assert 3*2*moment[1]**2 == Q(3, 8)
    assert sum((4*u-1)*(4*u-12) for u in [0, 0, 1]) == 0
    return dict(mean=int(mean), variance=int(second-mean**2), marginal="1/9")


def boundary_paths():
    # Rational supersolution for free top or interior kill. At equality
    # 2t cosh(mu) = t(r+1/r). Use a rational normalized influence.
    r = Q(15, 16)
    assert r+1/r == Q(481, 240)
    t, c = Q(13, 10), 13*Q(1, 16)
    assert (c + (r+1/r)*t)**2 < 12
    assert (c + (r+1/r)*2)**2 > 12
    for h in range(1, 13):
        for t0 in (Q(1, 3), Q(7, 16)):
            c0 = 1-t0*(r+1/r)
            assert c0 >= 0
            for i in range(1, h+1):
                assert (c0*r**i + t0*(r**(i-1)+(r**(i+1) if i<h else 0))
                        <= r**i)
    # Rational tilt x^L <= 11/4. Compare direct pinned exits and
    # summation over the first spatial move at every time.
    tested = 0
    for length, x in [(1, Q(8, 3)), (2, Q(8, 5)), (6, Q(7, 6)), (11, Q(12, 11))]:
        h = 5*length+1
        b, east = Q(1, 12), Q(7, 100*length)
        response = [b**(k//length) for k in range(h+2)]
        upper = Q(11, 4)
        assert x**length < upper
        for i in range(1, h+1):
            row = sum(east*response[abs(j-i)]*x**abs(j-i) for j in range(1, h+1))
            assert 2*row < 1
            for k in [i, h+1-i]:
                assert response[k]*x**k <= upper
            tested += 1
    return dict(ratio=str(r), line_rows=tested, example_C=str(c))


def bridges():
    # A non-Haar binary chain, exact adversarial messages and both pins.
    # This tests only conditional algebra, never SU(2) physics.
    tests = 0
    kernel = ((Q(3, 4), Q(1, 4)), (Q(1, 4), Q(3, 4)))
    ell = 2
    factors = ((Q(1), Q(21, 20)), (Q(20, 21), Q(1)))
    for left, right in product((0, 1), repeat=2):
        paths = [(left,)+w+(right,) for w in product((0, 1), repeat=5)]
        def mass(w):
            p = Q(1)
            for k in range(len(w)-1):
                p *= kernel[w[k]][w[k+1]]
                if k > 0:
                    p *= factors[k % 2][w[k]]
            return p
        ref = [mass(w) for w in paths]
        ratio = (min(map(min, factors))/max(map(max, factors))
                 * (1-Q(1, 2)**ell)/(1+Q(1, 2)**ell))
        for j in range(1, 6):
            pert = [p*(Q(6, 5) if w[j] else Q(5, 6)) for p, w in zip(ref, paths)]
            def mean(values, i):
                return sum(m*w[i] for m, w in zip(values, paths))/sum(values)
            here = abs(mean(ref, j)-mean(pert, j))
            assert 0 < here <= Q(1, 10)
            for i in range(1, 6):
                delta = abs(mean(ref, i)-mean(pert, i))
                assert delta <= here*(1-ratio)**(abs(j-i)//ell)
                tests += 1
    return tests


if __name__ == "__main__":
    print(json.dumps(dict(grids=meshes(), sphere=sphere(), block=constants(),
                          witness=witness(), boundary=boundary_paths(),
                          binary_checks=bridges()), sort_keys=True, indent=2))
