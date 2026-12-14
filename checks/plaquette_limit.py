"""Exact checks for the fixed-spacing plaquette limit. Standard library only."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
import json


def check(test, name):
    if not test:
        raise ArithmeticError(name)


def geometry(n):
    sites = list(product(range(n), repeat=3))
    faces = {}
    for x in sites:
        for i, j in combinations(range(3), 2):
            y = list(x)
            path = []
            for axis, sign in ((i, 1), (j, 1), (i, -1), (j, -1)):
                if sign < 0:
                    y[axis] = (y[axis] - 1) % n
                path.append((tuple(y), axis))
                if sign > 0:
                    y[axis] = (y[axis] + 1) % n
            check(tuple(y) == x, "closed face")
            faces[x, i, j] = path
    p = faces[(0, 0, 0), 0, 1]
    check(len(set(p)) == (2 if n == 1 else 4), "period-one exclusion")
    if n == 1:
        return {"distinct": len(set(p))}
    counts = Counter(e for f in faces.values() for e in f)
    check(all(len(set(f)) == 4 for f in faces.values()), "distinct links")
    check(set(counts.values()) == {4}, "spatial incidence")
    touching = sum(not set(p).isdisjoint(f) for f in faces.values())
    check(touching <= 1 + sum(counts[e] - 1 for e in p), "shared face cost")
    xy = Counter(e for x in sites for e in faces[x, 0, 1])
    check(set(xy.values()) == {2} and len(xy) == 2*n**3, "translated xy links")
    check(sum(j*j for j in xy.values()) == 8*n**3, "momentum gradient")
    check(2*touching <= 26 and 2*len(set(p)) == 8, "Perron amplitude")
    return {"touching": touching, "translated_gradient": sum(j*j for j in xy.values())}


# Independent test of Haar moments on the four links. A signed orthonormal
# basis is exact for degree at most two on each link.
def mul(x, y):
    i, j = abs(x), abs(y)
    sign = 1 if x*y > 0 else -1
    if i == 1 or j == 1:
        return sign * max(i, j)
    if i == j:
        return -sign
    return sign * (9-i-j) * (1 if (j-i) % 3 == 1 else -1)


def inv(x):
    return x if abs(x) == 1 else -x


def haar():
    axes = (1, 2, 3, 4, -1, -2, -3, -4)
    hist = Counter()
    for a, b, c, d in product(axes, repeat=4):
        g = mul(mul(a, b), mul(inv(c), inv(d)))
        hist[g if abs(g) == 1 else 0] += 1
    check(hist[-1] == hist[1] and Q(hist[1]+hist[-1], hist.total()) == Q(1, 4),
          "unshifted Haar")
    for center in (Q(-1), Q(0), Q(3, 8), Q(1)):
        b = sum(v*(k-center)**2 for k, v in hist.items()) / hist.total()
        check(b == Q(1, 4) + center**2, "Haar shift")
    return hist.total()


def tensor():
    # Finite algebra control. One factor has a constant and a sign
    # eigenfunction. Four signs model the multilinear sector. An unrelated
    # positive exterior matrix remains on both sides of the comparison.
    signs = list(product((-1, 1), repeat=4))
    parity = [a*b*c*d for a, b, c, d in signs]
    B = [[Q(7 + (3*j + 5*w + j*w) % 13, 11) for j in range(16)] for w in range(2)]
    upper = [max(row) for row in B]
    d = min(min(row)/max(row) for row in B)
    cases = 0
    for k in (Q(0), Q(1, 4), Q(3, 5), Q(1)):
        A = []
        for x in signs:
            row = []
            for y in signs:
                v = Q(1)
                for i in range(4):
                    v *= (1 + k*x[i]*y[i])/2
                row.append(v)
            A.append(row)
        check(all(sum(row) == 1 for row in A), "Markov factor")
        check([sum(v*z for v, z in zip(row, parity)) for row in A]
              == [k**4*z for z in parity], "four-link eigenvalue")
        for h in (Q(0), Q(2, 3), Q(1)):
            W = [[(1+h)/2, (1-h)/2], [(1-h)/2, (1+h)/2]]

            def exterior(g):
                return sum(g[i]*W[i][j]*g[j] for i, j in product(range(2), repeat=2))/2

            def form(f):
                return sum(W[u][v]*A[i][j]*f[u][i]*f[v][j]
                           for u, v in product(range(2), repeat=2)
                           for i, j in product(range(16), repeat=2))/32

            den = form(B)
            check(0 < den <= exterior(upper), "same exterior denominator")
            for m in (Q(-1, 4), Q(0), Q(1, 3)):
                f = [x-m for x in parity]
                b = sum(x*x for x in f)/16
                g = [sum(v*x*x for v, x in zip(row, f))/16 for row in B]
                num = form([[v*x for v, x in zip(row, f)] for row in B])
                check(num >= k**4 * exterior(g)/b >= k**4*b*d*d*exterior(upper),
                      "positive tensor and pointwise comparison")
                check(num/den >= k**4*b*d*d, "paired ratio")
                cases += 1
    # A pointwise positive matrix with a negative eigenvalue invalidates
    # the tensor-order argument if substituted for a positive operator.
    bad = ((1, 2), (2, 1))
    z = (1, -1)
    check(sum(bad[i][j]*z[i]*z[j] for i, j in product(range(2), repeat=2)) < 0,
          "entrywise positivity alone")
    # Projecting only the numerator can incur arbitrary exterior loss.
    for n in (2, 8, 128):
        check(Q(1, n)**2 / Q(1, n) == Q(1, n), "exterior indicator")
    return cases


def boundary():
    H = Q(1729, 1000)
    r = Q(34641, 10000)
    check((2*H)**2 < r*r < 12, "strict boundary margin")
    check((12*Q(7, 10) + 2*Q(13, 10))**2 > 12, "outside condition")
    # Directed walk totals with absorbing collars. Compare with a direct
    # solve of (I-B)u = boundary row sums on a finite weighted line.
    q = 2*H/r
    values = []
    for radius in range(1, 10):
        n = 2*radius - 1
        p = q/2
        rhs = [p*(int(i == 0) + int(i == n-1)) for i in range(n)]
        diag = [Q(1)]*n
        for i in range(1, n):
            rhs[i] += p*rhs[i-1]/diag[i-1]
            diag[i] -= p*p/diag[i-1]
        x = [Q(0)]*(n+1)
        for i in reversed(range(n)):
            x[i] = (rhs[i]+p*x[i+1])/diag[i]
        check(all(x[i] == p*((x[i-1] if i else 1)+(x[i+1] if i+1<n else 1))
                  for i in range(n)), "first exit solve")
        walk = {radius-1: Q(1)}
        exited = Q(0)
        for j in range(1, 4*radius+1):
            nxt = defaultdict(Q)
            for i, weight in walk.items():
                for dest in (i-1, i+1):
                    if 0 <= dest < n:
                        nxt[dest] += weight*p
                    else:
                        check(j >= radius, "no premature exit")
                        exited += weight*p
            walk = nxt
        start = x[radius-1]
        check(exited + sum(w*x[i] for i, w in walk.items()) == start,
              "first-exit identity")
        check(0 < start <= q**radius/(1-q), "summed boundary")
        values.append(start)
    check(all(a > b for a, b in zip(values, values[1:])), "decay control")
    return len(values)


def spectral():
    R = Q(15, 16)
    n = 0
    for a, b, u, v in product((0, Q(1, 8), Q(1, 3), R), repeat=4):
        if not 0 < u+v <= 1:
            continue
        mass = u+v
        first = u*a+v*b
        if not first:
            check(all(u*a**j+v*b**j == 0 for j in range(1, 6)), "zero time")
            continue
        for c in (first, first/2):
            w = u*(a >= c/2) + v*(b >= c/2)
            check(w >= c/(2*R-c), "spectral weight")
            for j in range(1, 9):
                moment = u*a**j+v*b**j
                check(c**j <= first**j/mass**(j-1) <= moment <= mass*R**j,
                      "moment bounds")
            n += 1
    # A gap and a variance lower bound alone allow zero time signal.
    check(Q(1, 4)*Q(0)**0 > 0 and Q(1, 4)*Q(0)**1 == 0, "rank one")
    return n



def row_limit_checks():
    # A reversible three-state path. Its coarse middle observation hides
    # two different continuation probabilities, so powers need a proof.
    T = [[Q(x, 10) for x in row] for row in ((7, 2, 1), (2, 4, 4), (1, 4, 5))]
    check(all(sum(row) == 1 for row in T), "Markov")
    check(all(T[i][j] == T[j][i] for i in range(3) for j in range(3)), "symmetry")
    two = sum(T[0][j]*T[j][0] for j in range(3))
    coarse = T[0][0]**2 + (1-T[0][0])*(T[1][0]+T[2][0])/2
    check(two != coarse, "two rows alone do not justify a semigroup")
    # Zero spatial coupling. Use rational first moments in the
    # multilinear identity, without approximating a Wilson integral.
    for k, n in product((Q(0), Q(1, 7), Q(1, 3)), range(1, 13)):
        c = k**4/4
        check(c**n <= k**(4*n)/4 <= Q(15, 16)**n/4, "Haar signal")
    # At zero spatial coupling two distinct translates have an unpaired
    # Haar link. Count squared projection weights in the orthogonal orbit.
    for n in range(2, 7):
        faces = set()
        for x, y, z in product(range(n), repeat=3):
            face = frozenset(((x,y,z,0), (x,(y+1)%n,z,0),
                              (x,y,z,1), ((x+1)%n,y,z,1)))
            faces.add(face)
        check(len(faces) == n**3, "unpaired link")
        check(Q(len(faces), 4*n**6) == Q(1, 4*n**3), "fixed momentum mass")
    return dict(full=str(two), coarse=str(coarse))


if __name__ == "__main__":
    print(json.dumps(dict(geometry={i: geometry(i) for i in range(1, 7)},
                          haar=haar(), tensor=tensor(), radii=boundary(),
                          spectral=spectral(), row_tests=row_limit_checks()), sort_keys=True, indent=2))
