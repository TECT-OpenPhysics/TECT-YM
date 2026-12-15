"""Independent finite controls for the joint-limit audit. Standard library."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import comb, exp, fsum, pi, sqrt
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def period_tests():
    checks = 0
    alias = 0
    q = Q(1, 2**45)
    for N in range(5, 81):
        # Every pair of lifted vertices in the asserted span.
        for x in range(2-N, N-1):
            assert (x % N == 0) == (x == 0)
            assert (x % N in (1, N-1)) == (abs(x) == 1)
            checks += 1
        assert (1-N) % N == 1 and 1-N != 1
        for h in (0, 1):
            # Twice an integral or half-integral face displacement.
            for dx in range(-2*(N-2)+h, 2*(N-2)+1, 2):
                lift = (dx+N) % (2*N)-N
                if dx != lift:
                    assert all((dx-lift)*j % (2*N) == 0 for j in range(N))
                    alias += 1
        cutoff = N-2
        assert cutoff-1+1 == N-2
        assert q**cutoff < q**((N-1)//2)
        bound = Q(128, 127)*Q(56, 251)*q**cutoff/(1-q)
        if N > 5:
            assert bound == q*prev
        prev = bound
    # Adverse family at n=N^2 and a floor-dependent amplitude correction.
    assert all(Q(n*n, n**2) == 1 for n in range(5, 81))
    assert {Q(n*n, 2) % 1 for n in range(5, 81)} == {0, Q(1, 2)}
    return checks, alias


def boundary_geometry():
    # k is a moment, the time box [-L,k+L] has no periodic edge.
    for N in range(32, 257):
        L = N//8
        assert 4*L+3 < N
        for h in (0, 1, N, N*N):
            for center in (0, h):
                assert min(center+L+1, h+L+1-center) >= L
        assert min(2*L+1-abs(j) for j in range(-L, L+1)) >= L


def mul(f, g):
    out = [Q(0)]*(len(f)+len(g)-1)
    for i, x in enumerate(f):
        for j, y in enumerate(g):
            out[i+j] += x*y
    return out


def majority(d, t):
    # Construct the whole polynomial in the physical rate.
    p = [(1-t)/2, Q(1, 2)]
    r = [1-p[0], -p[1]]
    out = [Q(0)]*(d+1)
    for k in range(d//2+1, d+1):
        a = [Q(comb(d, k))]
        for j in range(d):
            a = mul(a, p if j < k else r)
        out = [x+y for x, y in zip(out, a)]
    return out


def filter_tests():
    cases = 0
    for t, d in product((Q(1, 8), Q(1, 2), Q(7, 8)), (1, 3, 7, 15)):
        poly = majority(d, t)
        assert sum(map(abs, poly)) <= 2**d
        for i in range(33):
            x = Q(i, 32)
            p = (1+x-t)/2
            val = sum(c*x**j for j, c in enumerate(poly))
            expected = sum(comb(d, k)*p**k*(1-p)**(d-k)
                           for k in range(d//2+1, d+1))
            assert val == expected
            if x == t:
                assert val == Q(1, 2)
                continue
            err = val - (x > t)
            assert err**2 <= (1-(x-t)**2)**d
            cases += 1
        # Simultaneously test mass and first moment, with extra hidden levels.
        rates = (Q(0), t/2, (1+t)/2)
        weights = (Q(1, 7), Q(2, 7), Q(4, 7))
        gap = min(t, 1-t)/2
        mom = [sum(w*x**h for w, x in zip(weights, rates)) for h in range(d+2)]
        for j in (0, 1):
            val = sum(c*mom[i+j] for i, c in enumerate(poly))
            assert (val-weights[-1]*rates[-1]**j)**2 <= (1-gap**2)**d
    return cases


def tensor_controls():
    # Algebraic product sums on finite cubes with independently tunable weights.
    cases = 0
    w = Q(2, 17)
    for radius, r in product((1, 2, 4), (Q(1, 2), Q(1, 5))):
        ids = range(-radius, radius+1)
        A = sum(r**(j*j) for j in ids)
        B = sum(j**2*r**(j*j) for j in ids)
        C = sum(j**4*r**(j*j) for j in ids)
        for a, b, c in (((1, 2, 4), 3, -2), ((-1, 0, 0), 0, 1),
                        ((0, 0, 0), 2, 0), ((0, 0, 0), 0, 1)):
            total = 0
            for j in product(ids, repeat=3):
                z = [x*x for x in j]
                mixed = sum(x*y for x, y in combinations(z, 2))
                value = sum(x*y for x, y in zip(a, z))-w*(
                    b*sum(x*x for x in z)+c*mixed)
                total += r**sum(z)*value
            assert total == sum(a)*B*A*A-3*w*(b*C*A*A+c*B*B*A)
            if c == 1 and not any(a):
                assert total != 0  # Omitting the mixed quartic fails.
            cases += 1
    return cases


def heat_tests():
    # Floating diagnostics. Derivatives of the dual heat kernel at zero.
    cases = 0
    for u in (0.004, 0.02, 0.09, 0.22, 0.45, 1.0):
        ids = range(-100, 101)
        g = [(2*pi*j, exp(-2*pi*pi*u*j*j)) for j in ids]
        f = [(j, exp(-j*j/(2*u))/sqrt(2*pi*u)) for j in ids]
        direct = [fsum((x*sqrt(u))**k*y for x, y in g) for k in (0, 2, 4)]
        dual = [fsum(y for x, y in f), fsum((1-x*x/u)*y for x, y in f),
                fsum((3-6*x*x/u+x**4/u**2)*y for x, y in f)]
        for x, y in zip(direct, dual):
            assert abs(x-y) < 3e-12*max(1, abs(x))
            cases += 1
    return cases


def main():
    steps, aliases = period_tests()
    boundary_geometry()
    print(json.dumps(dict(status="PASS", coordinate_tests=steps,
                          lifted_aliases=aliases, majority_tests=filter_tests(),
                          correction_cubes=tensor_controls(),
                          dual_heat_diagnostics=heat_tests(),
                          scope="Rational finite checks and floating diagnostics only"),
                     sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
