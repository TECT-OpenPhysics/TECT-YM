"""Finite algebra and a non-Wilson lattice control for the Gaussian window."""
from fractions import Fraction as Q
from itertools import product
from math import ceil, comb, exp, factorial, fsum, log, log1p, pi, sqrt
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def budgets():
    count = 0
    for den in range(1, 10):
        for num in range(1, 81):
            a = Q(num, den)
            cost = a*a/2
            depth = ceil(cost)+1
            assert -depth-1+cost <= -2
            assert -depth+cost > -2
            assert (cost-2 < 0) == (a < 2)
            count += 1
    return count


def moments():
    # Successive derivatives after division by a standard Gaussian.
    # Multiply by i^(2k) and compare with a direct complex-shift moment.
    poly = [1]
    count = 0
    for j in range(33):
        if j % 2 == 0:
            for b in (Q(0), Q(1, 3), Q(-2, 5), Q(1), Q(5, 2)):
                deriv = sum(c*b**m for m, c in enumerate(poly))*(-1)**(j//2)
                shift = Q(0)
                for m in range(0, j+1, 2):
                    gm = Q(factorial(m), 2**(m//2)*factorial(m//2))
                    shift += comb(j, m)*gm*(-1)**((j-m)//2)*b**(j-m)
                assert deriv == shift
                if j == 2:
                    assert deriv == 1-b*b
                if j == 4:
                    assert deriv == b**4-6*b*b+3
                count += 1
        new = [0]*(len(poly)+1)
        for k, v in enumerate(poly):
            new[k+1] -= v
            if k:
                new[k-1] += k*v
        poly = new
    return count


def coefficients():
    # Formal series exp(-a*v-b*v^2-c*v^3) in rational arithmetic.
    # Compare the derivative recurrence with the product of three series.
    count = 0
    for a, b, c in product((Q(0), Q(1, 7), Q(-2, 5)), repeat=3):
        k = (0, -a, -b, -c)
        v = [Q(1)]
        for j in range(1, 13):
            v.append(sum(h*k[h]*v[j-h] for h in range(1, min(j, 3)+1))/j)
            terms = [(j-2*r-3*s, r, s) for r in range(j//2+1)
                     for s in range(j//3+1) if 2*r+3*s <= j]
            direct = sum((-a)**l*(-b)**r*(-c)**s /
                         (factorial(l)*factorial(r)*factorial(s)) for l, r, s in terms)
            assert direct == v[j]
            assert max(4*l+6*r+8*s for l, r, s in terms) == 4*j
            count += 1
        # Include the first two nonconstant terms in the physical weight.
        w, p, q = Q(4, 9), Q(3, 5), Q(-2, 7)
        assert w*v[1]+p == p-w*a
        assert w*v[2]+p*v[1]+q == q-p*a+w*(a*a/2-b)
    return count


def walk_checks():
    # Exact symmetric walk with transform cos(p/2)^(2n).
    # Each step has masses 1/4, 1/2, 1/4. No physical data enter.
    count = 0
    for n in range(1, 25):
        law = [Q(comb(2*n, n+x), 4**n) for x in range(-n, n+1)]
        assert sum(law) == 1
        m2, m4 = [sum(q*x**j for x, q in zip(range(-n, n+1), law)) for j in (2, 4)]
        assert m2 == Q(n, 2)
        # e = -log(characteristic function), normalized by the step count.
        assert -(m4-3*m2**2)/(24*n) == Q(1, 96)
        ratio = Q(1)
        for x in range(n+1):
            if x:
                ratio *= Q(n-x+1, n+x)
            assert law[n+x] == law[n]*ratio == law[n-x]
            count += 1
    return count


def diagnostics():
    # For D=1/2 the scaled quartic is 1/24. A direct product evaluation
    # in log units keeps small probabilities in range.
    window = edge = 0
    for n in (4096, 16384, 65536):
        sigma = sqrt(n/2)
        center = fsum(log1p(-1/(2*j)) for j in range(1, n+1))
        def evaluate(x):
            assert 0 <= x <= n
            lr = fsum(log1p((1-2*j)/(n+j)) for j in range(1, x+1))
            y = x/sigma
            return y, exp(fsum([center, lr, log(pi*n)/2, y*y/2]))

        for a in (0, 1, 2, 3, 4, 6):
            y, ratio = evaluate(int(a*sigma*sqrt(log(n))))
            corr = -(y**4-6*y*y+3)/(24*n)
            # Loose independent diagnostics, not Wilson constants.
            assert abs(ratio-1-corr) < (1+y**8)/n**2
            assert abs(ratio-1) < (1+y**4)/n
            window += 1
        for b in (0.5, 1, 1.5, 2):
            y, ratio = evaluate(round(b*sigma*n**0.25))
            assert abs(ratio-exp(-b**4/24)) < 3/sqrt(n)
            if b == 2:
                assert abs(ratio-1) > 0.3
            edge += 1
    return window, edge


def main():
    window, edge = diagnostics()
    print(json.dumps(dict(status="PASS", order_budgets=budgets(), moment_identities=moments(),
                          series_coefficients=coefficients(), walk_probabilities=walk_checks(),
                          window_diagnostics=window, boundary_diagnostics=edge,
                          scope="Finite controls and a separate scalar walk, no Wilson data"),
                     sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
