"""Independent finite controls for the moving saddle. No Wilson measurements."""
from fractions import Fraction as F
from itertools import product
from math import ceil, comb, log, pi, sqrt
from collections import Counter
import json

if not __debug__:
    raise RuntimeError("Enable assertions")


def divide(num, den):
    a = num[:]
    q = [0]*(len(a)-len(den)+1)
    for i in reversed(range(len(q))):
        q[i] = a[i+len(den)-1]
        for j, c in enumerate(den):
            a[i+j] -= c*q[i]
    return q, a[:len(den)-1]


def cyclotomic(n):
    a = [-1]+[0]*(n-1)+[1]
    for k in range(1, n):
        if not n % k:
            a, rem = divide(a, cyclotomic(k))
            assert not any(rem)
    return a


def characters():
    # Exact, asymmetric coefficient extraction in the group ring for
    # each axis. At a primitive Nth root, the full sum of roots is zero.
    checks = 0
    for n in range(5, 15):
        for delta in range(-2*n, 2*n+1):
            g = Counter((k*delta) % n for k in range(n))
            # Reduce at primitive order n using a full cycle of order n/gcd.
            if delta % n:
                h = len(g)
                assert h > 1 and set(g) == set(range(0, n, n//h))
                assert set(g.values()) == {n//h}
            else:
                assert g == {0: n}
            checks += 1
        # Plane-wave and center phases in half lattice units.
        for k in range(n):
            for x in (-1, 0, 2, n+1):
                powers = Counter((k*(2*((b+x) % n)+1)-k*(2*b+1)) % (2*n)
                                 for b in range(n))
                assert powers == {(2*k*x) % (2*n): n}
                checks += 1
        # Non-even test data distinguish the two inverse signs.
        data = [j*j+2*j+3 for j in range(n)]
        for x, value in enumerate(data):
            phases = Counter()
            for j, val in enumerate(data):
                for k in range(n):
                    phases[(k*(j-x)) % n] += val
            # Reduce at a primitive root by the cyclotomic polynomial.
            coeffs = [phases[j] for j in range(n)]
            out = divide(coeffs, cyclotomic(n))[1]
            assert out == [n*value]+[0]*(len(out)-1)
            if x == 1:
                assert out[0] != n*data[-x]
            checks += 1
    return checks


def budgets():
    count = 0
    for k in range(1, 129):
        alpha = F(k, 8)  # A^2/2
        depth = ceil(alpha)+1
        assert alpha-depth-1 <= -2 < alpha-depth
        for h in (F(1, 10), F(1, 3), F(1, 2)):
            # Exact sum of the geometric Cauchy majorant.
            tail = 1/(1-h) - sum(h**m for m in range(depth+1))
            assert 0 < tail <= 2*h**(depth+1)
            count += 1
    return count


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def moments(y):
    # Gaussian integration by parts, using the imaginary unit squared.
    a, b = F(1), -y
    out = [a]
    for k in range(1, 5):
        a, b = b, (-1)**(k+1)*y*b + k*a
        if k % 2:
            out.append(b)
    return out


def polynomial():
    count = 0
    for w, d, b, c in ((F(2, 7), F(5, 9), F(1, 4), F(-3, 7)),
                       (F(3), F(2), F(0), F(2)), (F(1), F(1), F(0), F(0))):
        a = (F(-1, 3), F(5, 11), F(5, 11))
        for y in product(map(F, (-2, -1, 0, 1, 2)), repeat=3):
            z = [v*v for v in y]
            u = [moments(v)[1] for v in y]
            v4 = [moments(v)[2] for v in y]
            pairs = [(0, 1), (0, 2), (1, 2)]
            fourier = dot(a, u)/(w*d) - (
                b*sum(v4)+c*sum(u[i]*u[j] for i, j in pairs))/d**2
            # Evaluate the Laplacian by a fourth-degree exact difference.
            def quartic(v):
                return b*sum(x**4 for x in v)+c*sum(
                    (v[i]*v[j])**2 for i, j in pairs)
            trace = F(0)
            for i in range(3):
                trace += sum(coef*quartic(y[:i]+(y[i]+step,)+y[i+1:])
                             for step, coef in zip(range(-2, 3), (-1, 16, -30, 16, -1)))/12
            center = sum(a)/(w*d)-(9*b+3*c)/d**2
            saddle = center-dot(a, z)/(w*d)+(trace/2-quartic(y))/d**2
            assert saddle == fourier
            if trace:
                assert saddle-trace/(2*d*d) != fourier
            count += 1
    return count


def kernel(n, x, q):
    # Coefficient for a common Bernoulli clock, three conditional
    # lazy walks and a symmetric endpoint mark on the first axis.
    # Iterate exact integer binomials, with common denominator.
    a, b = q.numerator, q.denominator-q.numerator
    k0 = max(0, abs(x[0])-1, abs(x[1]), abs(x[2]))
    steps = [abs(x[0]+j) for j in (-1, 0, 1)]+[abs(x[1]), abs(x[2])]
    nums = [comb(2*k0, k0+j) for j in steps]
    clock = comb(n, k0)*a**k0*(64*b)**(n-k0)
    total = 0
    for k in range(k0, n+1):
        total += clock*(nums[0]+6*nums[1]+nums[2])*nums[3]*nums[4]
        if k == n:
            break
        clock = clock*(n-k)*a//((k+1)*64*b)
        nums = [0 if j > k+1 else 1 if j == k+1 else
                t*(2*k+2)*(2*k+1)//((k+1)**2-j*j)
                for j, t in zip(steps, nums)]
    return F(total, 8*(64*q.denominator)**n)


def walk():
    count = 0
    windows, edges, corrected = [], [], []
    for q in (F(2, 3), F(4, 5), F(8, 9)):
        d = q/2
        b = d*d/8-q/48
        c = d*d/4-q/16
        # Independent small-volume path recursion. No independent
        # three-axis clocks are used.
        law = {(0, 0, 0): 1-q}
        for step in product((-1, 0, 1), repeat=3):
            law[step] = law.get(step, 0)+q*2**step.count(0)/64
        assert sum(law.values()) == 1
        dist = {(j, 0, 0): F(t, 8) for j, t in zip((-1, 0, 1), (1, 6, 1))}
        for n in range(1, 4):
            new = Counter()
            for x, prob in dist.items():
                for step, val in law.items():
                    new[tuple(i+j for i, j in zip(x, step))] += prob*val
            dist = new
            assert sum(dist.values()) == 1
            for x, prob in dist.items():
                assert prob == kernel(n, x, q)
                count += 1
        for direction in ((1, 0, 0), (-1, 1, -1)):
            s = sum(j*j for j in direction)
            fourth = s*b + c*comb(s, 2)
            # Fourth cumulant of one clock step, independent of log expansion.
            var = sum(v*dot(k, direction)**2 for k, v in law.items())
            mu4 = sum(v*dot(k, direction)**4 for k, v in law.items())
            assert var == s*d and (3*var**2-mu4)/24 == fourth
            if q == F(4, 5):
                assert (fourth > 0) == (s == 1)
            if (s == 1 and q == F(2, 3)) or (s == 3 and q == F(8, 9)):
                assert fourth == 0
            mu6 = sum(v*dot(k, direction)**6 for k, v in law.items())
            sixth = (mu6-15*mu4*var+30*var**3)/720
            # On either symmetry ray the quartic gradient is radial.
            gradient2 = 16*fourth**2/s
            q2 = (1/(8*d)+(12*b+4*c)*s/(2*d**2))/(4*d)
            next_term = q2+sixth/(64*d**6)-gradient2/(128*d**7)
            u = [1-j*j/(4*d) for j in direction]
            v4 = [z*z+4*z-2 for z in u]
            corr = -u[0]/(8*d)-(b*sum(v4)+c*(u[0]*u[1]+u[0]*u[2]+u[1]*u[2]))/d**2
            for m in (2, 4, 6):
                n = m**4
                for power in (2, 3):
                    x = tuple(j*m**power//2 for j in direction)
                    prob = kernel(n, x, q)
                    ratio = log(float(prob))+1.5*log(2*pi*d*n)+float(dot(x, x)/(2*d*n))
                    if power == 2:
                        windows.append(abs(n*ratio-float(corr)))
                    else:
                        err = ratio+float(fourth/(16*d**4))
                        edges.append(abs(err))
                        corrected.append(abs(err-float(next_term/m**2)))
    # Report finite discrepancies instead of fitting the asymptotic constants.
    return count, {k: [round(max(data[j::3]), 7) for j in range(3)]
                   for k, data in (("scaled_first_log_error", windows),
                                   ("critical_log_error", edges),
                                   ("corrected_log_error", corrected))}


def sixth_order():
    # Univariate series reversion along a symmetry ray with unit length.
    # Solve for h where D*h - 4*b*h^3 + 6*f*h^5 = D*r.
    count = 0
    for d, b, f in product((F(1, 7), F(2)), (F(-3), F(0), F(5, 7)),
                           (F(-1, 2), F(3))):
        h = [F(0), F(1)]+[F(0)]*5

        def coef(m, k):
            if not m:
                return int(k == 0)
            return sum(h[i]*coef(m-1, k-i) for i in range(1, k+1))

        for k in range(2, 7):
            h[k] = (4*b*coef(3, k)-6*f*coef(5, k))/d
        for k, expected in ((2, d/2), (4, b), (6, 8*b*b/d-f)):
            assert d*h[k-1]-d*coef(2, k)/2+b*coef(4, k)-f*coef(6, k) == expected
            count += 1
    return count


def rounding():
    count = 0
    # D = 4/9, n=m^4. Actual z differs from target by O(m^-3).
    for m, v in product(range(1, 25), (F(1, 7), F(-4, 5), F(3, 2))):
        scale = F(2, 3)*m**3
        z = round(v*scale)/scale
        assert abs(z-v)*scale <= F(1, 2)
        assert abs(z**4-v**4) <= 4*max(abs(z), abs(v))**3*abs(z-v)
        count += 1
    return count


def main():
    k, diag = walk()
    print(json.dumps(dict(status="PASS", characters=characters(), budgets=budgets(), rounding=rounding(),
                          polynomial=polynomial(), exact_walk=k, reversion=sixth_order(),
                          diagnostics_m_2_4_6=diag, scope="Synthetic checks only"),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
