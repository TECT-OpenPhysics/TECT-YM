"""Finite controls for two same-normal plaquettes. Standard library only."""
from fractions import Fraction as Q
from itertools import product, combinations
from math import gcd, cos, exp, fsum, pi, sqrt
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def characters():
    # Exact phase algebra at a primitive N-th root. For a frequency
    # difference h, the geometric sum visits a subgroup with equal counts.
    # Its sum vanishes unless the subgroup is trivial.
    alias = inversion = 0
    for N in range(5, 24):
        grid = range(-(N//2), N-N//2)
        assert len(set(j % N for j in grid)) == N
        assert sum(2*j % N == 0 for j in grid) == 1 + (N % 2 == 0)
        data = [Q(x*x+2*x+1, N*N) for x in range(N)]
        for x in range(N):
            value = Q(0)
            for y in range(N):
                h = y-x
                g = gcd(h, N)
                coeff = [0]*N
                for j in grid:
                    coeff[(h*j) % N] += 1
                assert coeff == [g if k % g == 0 else 0 for k in range(N)]
                if g == N:
                    value += data[y]*coeff[0]
            assert value == N*data[x]
            # The asymmetric vector distinguishes the two transform signs.
            if x == 1:
                assert value != N*data[-x]
            inversion += 1
            for j, d, k, m in product(grid, (0, 1), (-1, 0, 1), (-1, 1)):
                # d is twice the center offset in one coordinate.
                r = (j+k*N)*(2*(x+m*N)+d) - (j+k*N)*d
                assert (r-2*j*x) % (2*N) == 0
                alias += 1
        # Omitting the self-inverse edge mode fails the diagonal count.
        if N % 2 == 0:
            assert sum(1 for j in grid if j != -N//2) == N-1
    return inversion, alias


def cyclic_data():
    # Exact nonseparable even spectra on three-dimensional grids.
    # Take offsets in quarter periods to represent phases by Gaussian integers.
    roots = (1, 0, -1, 0)
    cases = 0
    for N in (8, 12, 16):
        grid = range(-N//2, N//2)
        modes = [(j, 1+sum(t*t for t in j)**2) for j in product(grid, repeat=3)]
        peak = sum(b for _, b in modes)
        for x in product(range(4), repeat=3):
            real = imag = loss = cost = 0
            for j, b in modes:
                k = sum(l*t for l, t in zip(x, j)) % 4
                real += roots[k]*b
                imag += roots[(k+1) % 4]*b
                loss += (1-roots[k])*b
                cost += sum(t*t for t in j)*b
            dist16 = sum(min(l, 4-l)**2 for l in x)
            assert imag == 0 and peak-real == loss
            assert 16*loss <= 20*dist16*cost
            assert (loss == 0) == (dist16 == 0)
            cases += 1
    return cases


def correction():
    # A rational Gaussian surrogate alpha^(j.j), including mixed quartics.
    # Compare a direct sum to a product of spatial derivative moments.
    roots = (1, 0, -1, 0)
    w, a, b, c = Q(2, 9), (1, 2, -3), Q(3, 7), Q(5, 11)
    cases = 0
    for radius, alpha in ((2, Q(1, 2)), (3, Q(1, 3))):
        grid = range(-radius, radius+1)
        def moment(l, h):
            return sum(k**h*alpha**(k*k)*roots[(l*k) % 4] for k in grid)
        for x in product(range(4), repeat=3):
            def tensor(h):
                return moment(x[0], h[0])*moment(x[1], h[1])*moment(x[2], h[2])
            direct = Q(0)
            peak = Q(0)
            for j in product(grid, repeat=3):
                s = sum(k*k for k in j)
                quad = sum(v*k*k for v, k in zip(a, j))
                quartic = b*sum(k**4 for k in j)+c*sum(k*k*l*l for k, l in combinations(j, 2))
                phase = roots[sum(l*k for l, k in zip(x, j)) % 4]
                direct += phase*alpha**s*(quad-w*quartic)
                peak += phase*alpha**s
            assert peak == tensor((0, 0, 0))
            quad = sum(a[l]*tensor([2*(k == l) for k in range(3)]) for l in range(3))
            pure = sum(tensor([4*(k == l) for k in range(3)]) for l in range(3))
            mixed = sum(tensor([2*(k != l) for k in range(3)]) for l in range(3))
            assert direct == quad-w*(b*pure+c*mixed)
            if not any(x):
                s0, s2, s4 = (moment(0, h) for h in (0, 2, 4))
                assert mixed == 3*s2*s2*s0 > 0
                assert direct/peak == sum(a)*s2/s0-3*w*(b*s4/s0+c*(s2/s0)**2)
            cases += 1
    return cases


def shifted_images():
    # Scaled even derivatives (-u)^h d^(2h), h=0,1,2, plus image ties.
    tests = 0
    for u in (0.0125, 0.04, 0.13, 0.4, 1.0):
        for N in (5, 8, 13, 20):
            for x in range(N):
                y = x/N
                spec = [(u*(2*pi*k)**2, exp(-2*pi*pi*u*k*k)*cos(2*pi*k*y))
                        for k in range(-36, 37)]
                images = [((y+m)**2/u, exp(-(y+m)**2/(2*u))/sqrt(2*pi*u))
                          for m in range(-16, 17)]
                for h in range(3):
                    lhs = fsum(z**h*v for z, v in spec)
                    rhs = fsum((1, 1-z, 3-6*z+z*z)[h]*v for z, v in images)
                    assert abs(lhs-rhs) < 3e-12*max(1, abs(rhs))
                    tests += 1
                if 2*x == N:
                    assert images[15] == images[16]
                    assert fsum(v for z, v in images) >= 2*images[16][1]
    return tests


def grid_contrasts():
    # A nearest-site contrast is compared with a spatial moment.
    count = 0
    for u in (0.02, 0.09, 0.2):
        f = [(k, exp(-2*pi*pi*u*k*k)) for k in range(-28, 29)]
        h = fsum(v for k, v in f)
        m2 = fsum(k*k*v for k, v in f)
        m4 = fsum(k**4*v for k, v in f)
        for N in (5, 6, 9, 16, 23):
            values = [fsum(v*cos(2*pi*k*x/N) for k, v in f) for x in range(N)]
            avg = fsum(values)/N
            assert abs(avg-fsum(v for k, v in f if k % N == 0)) < 2e-13
            for x in product(range(N), repeat=3):
                rho2 = sum(min(k, N-k)**2 for k in x)/N**2
                diff = h**3-values[x[0]]*values[x[1]]*values[x[2]]
                assert 16*exp(-2*pi*pi*u)*rho2-2e-13 <= diff
                assert diff <= 2*pi*pi*3*m2*h*h*rho2+2e-13
                count += 1
            delta = N*N*(h-values[1])
            assert abs(delta-2*pi*pi*m2) <= (2*pi)**4*m4/(24*N*N)+2e-12
            assert values[1] < h
    return count


def main():
    inv, aliases = characters()
    print(json.dumps(dict(status="PASS", inverse_tests=inv, center_aliases=aliases,
                          exact_torus_offsets=cyclic_data(), correction_offsets=correction(),
                          image_diagnostics=shifted_images(), contrast_diagnostics=grid_contrasts(),
                          scope="Exact synthetic controls and floating diagnostics only"),
                     sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
