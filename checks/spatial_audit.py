"""Synthetic adversarial controls for two-site correlations. Standard library."""
from fractions import Fraction as Q
from itertools import product
from math import cos, exp, fsum, pi, sqrt
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def projector_check():
    # Modular roots avoid any angular tolerance. The asymmetric test
    # distinguishes inversion choices even though physical data are even.
    prime = 241
    assert all(prime % d for d in range(2, 16))
    cases = aliases = 0
    for n in (5, 6, 8, 10, 12, 15, 20, 24):
        root = next(z for z in range(2, prime)
                    if pow(z, 2*n, prime) == 1
                    and all(pow(z, k, prime) != 1 for k in range(1, 2*n)))
        grid = range(-(n//2), n-n//2)
        data = [(v+1)**2+2*v for v in range(n)]
        for half in (0, 1):
            transform = {}
            for j in grid:
                col = [pow(root, j*(2*v+half), prime) for v in range(n)]
                dual = [pow(c, -1, prime) for c in col]
                val = sum(dual[b]*col[z]*data[(z-b) % n]
                          for b, z in product(range(n), repeat=2))
                transform[j] = (val*pow(n, -1, prime)) % prime
                assert transform[j] == sum(v*pow(root, 2*j*x, prime)
                                           for x, v in enumerate(data)) % prime
                for b, z in product(range(n), repeat=2):
                    shifted = pow(root, (j+n)*(2*(z+n)+half), prime)
                    shifted *= pow(root, -(j+n)*(2*b+half), prime)
                    assert shifted % prime == dual[b]*col[z] % prime
                    aliases += 1
            assert transform[0] == sum(data) % prime
            inv = [sum(transform[j]*pow(root, -2*j*x, prime) for j in grid)
                   * pow(n, -1, prime) % prime for x in range(n)]
            assert inv == [v % prime for v in data] and inv[1] != inv[-1]
            cases += n
            if n % 2 == 0:
                assert -n//2 in transform and n//2 not in transform
    return cases, aliases


def geometry():
    offsets = ties = 0
    for n in range(5, 10):
        def step(z, k):
            return tuple((t+(i == k)) % n for i, t in enumerate(z))

        links = {}
        for x in product(range(n), repeat=3):
            for i in range(3):
                a, b = (i+1) % 3, (i+2) % 3
                links[x, i] = {(x, a), (step(x, a), b), (step(x, b), a), (x, b)}
        touching = {}
        for face, edges in links.items():
            assert len(edges) == 4
            for edge in edges:
                touching.setdefault(edge, set()).add(face)
        assert all(len(v) == 4 for v in touching.values())
        for (x, i), edges in links.items():
            origin = links[(0, 0, 0), i]
            if any(x):
                assert len(edges & origin) <= 1
                assert len(set.union(*(touching[e] for e in edges | origin))) <= 26
                offsets += 1
            if i == 0:
                sq = [sum((t+n*v)**2 for t, v in zip(x, m))
                      for m in product((-1, 0, 1), repeat=3)]
                assert sq.count(min(sq)) == 2**sum(2*t == n for t in x)
                ties += 1
    return offsets, ties


def signed_moments():
    count = 0
    for mu, sign, k, d in product((Q(0), Q(1, 5), Q(-3, 4)), (-1, 1),
                                 (Q(1, 8), Q(2, 3)), (Q(1, 5), Q(3, 5))):
        b = Q(1, 2)+(1+sign)**2*mu**2
        assert b >= Q(1, 2)
        # Synthetic positive spectral measures with masses <=4 and
        # first moment at least b*k^4*d^2, testing the Jensen step.
        for m in (b, Q(4)):
            for n in range(1, 11):
                first = m*k**4*(1+d*d)/2
                actual = m*(k**(4*n)+(k**4*d*d)**n)/2
                assert first >= b*k**4*d*d
                assert actual >= first**n/m**(n-1) >= 4*(k**4*d*d/8)**n
                count += 1
    # Nonnegative modes alone allow negative off-origin correlations.
    assert 1+2*(-1) < 0
    return count


def hermite():
    # Differentiate the Gaussian by polynomial recursion, independent
    # of the image coefficient formula.
    polys = [[1]]
    for _ in range(4):
        p = polys[-1]
        q = [0]*(len(p)+1)
        for i, a in enumerate(p):
            if i:
                q[i-1] += i*a
            q[i+1] -= a
        polys.append(q)
    assert polys[2] == [-1, 0, 1] and polys[4] == [3, 0, -6, 0, 1]
    assert [a*b for a in polys[2] for b in polys[2]] == [1, 0, -1, 0, 0, 0, -1, 0, 1]
    return polys


def dual_diagnostics():
    p = hermite()
    count = 0
    for u, n in product((0.015, 0.07, 0.16, 0.4, 0.8), (5, 8, 11)):
        def moments(x):
            y = x/n
            def spec(h):
                return fsum(((2*pi*j)**2*u)**h*exp(-2*pi*pi*u*j*j)*cos(2*pi*j*y)
                            for j in range(-40, 41))

            def image(h):
                def term(z):
                    return sum(a*z**k for k, a in enumerate(p[2*h]))*exp(-z*z/2)
                return (-1)**h*fsum(term((y+m)/sqrt(u)) for m in range(-16, 17))/sqrt(2*pi*u)
            return [[f(h) for h in range(3)] for f in (spec, image)]

        values = [moments(k) for k in range(n)]
        for x in product(range(n), repeat=3):
            def evaluate(side):
                l, m, r = (values[k][side] for k in x)
                mass = l[0]*m[0]*r[0]
                quad = 2*l[1]*m[0]*r[0]-l[0]*m[1]*r[0]-l[0]*m[0]*r[1]
                pure = l[2]*m[0]*r[0]+l[0]*m[2]*r[0]+l[0]*m[0]*r[2]
                mixed = l[1]*m[1]*r[0]+l[1]*m[0]*r[1]+l[0]*m[1]*r[1]
                w, d, b, c = 0.23, 0.71, -0.14, 0.19
                return mass, quad/d-w*(b*pure+c*mixed)/d**2
            direct, shifted = evaluate(0), evaluate(1)
            assert shifted[0] > 0
            for v, z in zip(direct, shifted):
                assert abs(v-z) < 2e-11*max(1, abs(v), abs(z))
            count += 1
    return count


def step_diagnostics():
    # Isolate Taylor remainders on exact Gaussian model modes, with
    # a signed first correction. Compare to the fourth and sixth moments.
    count = 0
    for n, u, ratio in product((6, 9, 14, 32, 75), (0.02, 0.1, 0.23), (0.5, 1.5)):
        steps = int(ratio*n*n)
        row = [(2*pi*j, exp(-2*pi*pi*u*j*j)) for j in range(-30, 31)]
        w = 0.28
        coeff = [(l, v, v*((l*l)*0.03-(l**4)*0.002)) for l, v in row]
        actual = n*n*fsum((w*v+b/steps)*(1-cos(l/n)) for l, v, b in coeff)
        approx = fsum((w*v+b/steps)*l*l/2-w*v*l**4/(24*n*n) for l, v, b in coeff)
        bound = fsum((w*v+abs(b)/steps)*l**6/(720*n**4)
                     +abs(b)*l**4/(24*n*n*steps) for l, v, b in coeff)
        assert abs(actual-approx) <= bound+2e-12
        count += 1
    return count


def main():
    inv, aliases = projector_check()
    unions, ties = geometry()
    print(json.dumps(dict(status="PASS", ordered_inversions=inv, shifted_pairs=aliases,
                          link_unions=unions, image_counts=ties, signed_moments=signed_moments(),
                          dual_diagnostics=dual_diagnostics(), step_diagnostics=step_diagnostics(),
                          scope="Finite synthetic algebra and floating diagnostics only"),
                     sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
