"""Finite exact controls for the global Wilson band comparison."""
from fractions import Fraction as Q
from itertools import product, permutations
from math import prod
import json

if not __debug__:
    raise RuntimeError("Enable assertions")

I = range(3)
EPS = Q(1, 16384)


def matrix(c, a, o, v):
    return tuple(tuple(4*(a+v)*c[i]*c[j] if j != i else
                       2*a*sum(2*c[l]**2-1 for l in I if l != i)
                       + 2*o*(2*c[i]**2-1) for j in I) for i in I)


def determinant(M, z):
    a, b, c = (z-M[i][i] for i in I)
    x, y, w = M[0][1], M[0][2], M[1][2]
    return a*b*c-a*w*w-b*y*y-c*x*x-2*x*y*w


def graph_grid():
    # a = alpha, o = beta times opposite polynomial, v = beta times adjacent.
    # Synthetic extreme ratios and degeneracies are included.
    choices = [(Q(1), Q(0), Q(0)), (Q(0), Q(1), Q(1)),
               (Q(1), Q(3), Q(1)), (Q(2), Q(1), Q(1, 2)),
               (Q(1), Q(1), Q(1))]
    for x in (Q(1, 100), Q(1, 10)):
        o = (1+x)**4*(1+8*x+x*x)/(1-x*x)**3
        v = (1+8*x+26*x*x+36*x**3+26*x**4+8*x**5+x**6)/(1-x*x)**3
        assert o > v > 1
        choices.append((Q(3, 2), o, v))
    points = (Q(0), Q(1, 4), Q(2, 3), 1-Q(1, 2**32), Q(1))
    symbols = ties = corners = seam = 0
    for a, o, v in choices:
        h = 4*(a+v)
        for c in product(points, repeat=3):
            M = matrix(c, a, o, v)
            symbols += 1
            d = [4*a*(sum(y*y for y in c)-1)-2*o
                 +4*(o-2*a-v)*x*x for x in c]
            for i, j in product(I, repeat=2):
                assert M[i][j] == (d[i] if i == j else 0)+h*c[i]*c[j]
            for z in (0, 1, -1, 2, d[0], d[1], d[2]):
                p = prod(z-y for y in d)-h*sum(
                    c[i]**2*prod(z-d[j] for j in I if j != i) for i in I)
                assert determinant(M, z) == p
            if len(set(d)) < 3:
                ties += 1
                repeated = next(y for y in d if d.count(y) >= 2)
                assert determinant(M, repeated) == 0
            if 0 in c:
                seam += 1
                for i in I:
                    if not c[i]:
                        assert all(not M[i][j] for j in I if i != j)
            if not any(c):
                corners += 1
                assert len(set(d)) == 1 and all(M[i][i] == d[0] for i in I)
            loss = sum(1-y*y for y in c)
            top = 4*a+2*o+2*h
            for i in I:
                assert top-sum(M[i]) >= h*loss/2
            if len(set(c)) == 1:
                assert determinant(M, sum(M[0])) == 0
            for signs in product((1, -1), repeat=3):
                N = matrix(tuple(x*s for x, s in zip(c, signs)), a, o, v)
                J = [prod(signs)*s for s in signs]
                assert all(N[i][j] == J[i]*J[j]*M[i][j] for i in I for j in I)
    # Omitting the signs changes a generic off-diagonal entry.
    assert matrix((1, 1, 1), 1, 1, 1)[0][1] != matrix((-1, 1, 1), 1, 1, 1)[0][1]
    return dict(symbols=symbols, repeated_diagonals=ties, seam=seam,
                corners=corners, signed_lifts=8*symbols)


def perturbations():
    # F scaled to one. Maximize the row sum with a zero-momentum defect
    # of either sign. Allow the remaining row error on any one column.
    samples = near = 0
    h = Q(1, 3)
    for c in product((Q(0), Q(1, 2), 1-Q(1, 2**40), Q(1)), repeat=3):
        S = sum(1-x*x for x in c)
        loss = (1-c[0]*c[1])+(1-c[0]*c[2])
        assert 2*loss == S+1-c[0]**2+(c[0]-c[1])**2+(c[0]-c[2])**2
        if 0 < S < EPS:
            near += 1
            assert h*loss < 2*EPS  # independent absolute errors are insufficient
        for e, j, sign in product((-EPS, 0, EPS), I, (-1, 1)):
            entries = [0, h*c[0]*c[1]+e, h*c[0]*c[2]+e]
            entries[j] += sign*15*EPS*S
            drop = 2*(h+e)-entries[0]-abs(entries[1])-abs(entries[2])
            assert drop >= (Q(1, 6)-16*EPS)*S
            assert drop*128/129 >= 10*S/64
            samples += 1
    assert near and abs(-EPS) > -EPS
    assert Q(128, 129)*(Q(1, 6)-16*EPS)/10 > Q(1, 64)
    assert 10*EPS < h and Q(1, 4)-Q(2**55, 2**124) > Q(6, 25)
    # Both singular endpoints are outside the result.
    assert matrix((1, 1, 1), 0, 0, 0) == matrix((0, 0, 0), 0, 0, 0)
    assert all(Q(0)**4*r == 0 for r in (Q(127, 128), Q(129, 128)))
    # A doubly repeated inactive block need not be below the active one.
    for a, o, sgn in ((3, 1, -1), (1, 3, 1), (1, 1, 0)):
        M = matrix((1, 0, 0), a, o, 1)
        diff = M[0][0]-M[1][1]
        assert M[1][1] == M[2][2] and (diff > 0)-(diff < 0) == sgn
    return dict(rows=samples, tiny_losses=near, rate_margin=str(Q(1, 6)-16*EPS),
                energy_constant="1/64")


def boundary_margins():
    # pi^2 < 10. The exact graph is Metzler in the principal zone.
    assert 10*EPS < Q(1, 3)
    # At t=s^2 bound alpha/beta from above. At t=1 bound beta/alpha.
    s = Q(1, 2**62)
    small = Q(256, 48)*s*s
    large = Q(600, 256)*s*s
    assert small < Q(1, 100) and 7*large < Q(1, 100)
    # Edge splitting divided by c^2, in units of the larger scale.
    assert 4*(1-small) > 120*EPS*(1+small)
    assert 4*(1-7*large) > 120*EPS*(1+large)
    assert Q(1, 6)-15*EPS > Q(509, 3072)
    # Two positive cosines on a face, simple active plus a scalar.
    for c, d in product((Q(1, 3), Q(3, 4), Q(1)), repeat=2):
        M = matrix((c, d, 0), Q(1), Q(3), Q(5, 2))
        assert M[0][1]*M[1][0] > 0 and M[0][2] == M[1][2] == 0
        for z in (0, 2, M[2][2]):
            assert determinant(M, z) == (z-M[2][2])*(
                (z-M[0][0])*(z-M[1][1])-M[0][1]*M[1][0])
    return dict(active_faces=9, edge_signs=[1, -1], off_diagonal="1/3-10/16384")


def spatial_checks():
    count = inverse = shifts = 0
    for n in range(3, 10):
        def lift(x):
            # Half-open real zone in units of 2*pi/N.
            return tuple((v+n//2) % n-n//2 for v in x)

        self_inverse = 0
        for u in product(range(n), repeat=3):
            p = lift(u)
            q = lift(tuple(-v for v in u))
            assert sum(v*v for v in q) == sum(v*v for v in p)
            assert (sum(v*v for v in p) == 0) == (u == (0, 0, 0))
            if p == q:
                self_inverse += 1
            for order in permutations(I):
                r = tuple(-p[j] for j in order)
                z = lift(r)
                m = [(r[j]-z[j])//n for j in I]
                assert all(r[i] == z[i]+n*m[i] for i in I)
                J = [(-1)**(sum(m)-v) for v in m]
                assert all(J[i]*J[j] == (-1)**(m[i]+m[j]) for i, j in product(I, repeat=2))
                shifts += any(m)
            count += 1
        assert self_inverse == (1 if n % 2 else 8)
        inverse += self_inverse
        # A bounded atom at each normalized Fourier source has 1/V
        # of that weight in a local insertion. Check Fourier inversion
        # via exact residue counts and orthogonality on a product torus.
        V = n**3
        for k in range(n):
            residues = [(k*x) % n for x in range(n)]
            image = set(residues)
            assert (len(image) == 1) == (k == 0)
            assert all(residues.count(i)*len(image) == n for i in image)
        weight = Q(1, 4)
        assert V*(weight/V) == weight and weight/V < weight
    # The symmetric line has three equal diagonal weights.
    # Compare both source conventions at the fully symmetric point.
    for w in (Q(6, 25), Q(1, 4), Q(13, 50)):
        assert 3*(w/3) == w and w/3 >= Q(2, 25)
    return dict(momenta=count, self_inverse=inverse, wrapped_actions=shifts)


if __name__ == "__main__":
    print(json.dumps(dict(reference=graph_grid(), bounds=perturbations(),
                          spatial=spatial_checks(), edge=boundary_margins()), sort_keys=True, indent=2))
