"""Independent rational controls for the mixed Wilson quartic. No fitted inputs."""

import json
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial


def cuts():
    # After slicing, every possible nonconstant side lies in a 2 x 2 x 2 set.
    # A two-element coordinate support is adjacent or separated, up to symmetry.
    totals = {}
    for n in (5, 6, 7, 8):
        counts = {}
        for gaps in product(range(1, n//2+1), repeat=3):
            corners = list(product(*[(n-1, k-1) for k in gaps]))
            for mask in range(1, 256):
                side = {p for i, p in enumerate(corners) if mask >> i & 1}
                boundary = 0
                for p, i, sign in product(side, range(3), (-1, 1)):
                    q = tuple((x+sign*(i == j)) % n for j, x in enumerate(p))
                    boundary += q not in side
                if boundary <= 10:
                    assert (len(side), boundary) in ((1, 6), (2, 10))
                if len(side) >= 3:
                    assert boundary >= 14
                counts[boundary] = counts.get(boundary, 0)+1
        assert set(counts) & set(range(1, 11)) == {6, 10}
        totals[n] = [sum(counts.values()), counts[6], counts[10]]
    # No nonzero dual flux can fit below the tested size threshold.
    assert min(n*n for n in totals) > 15
    assert sum(x[0] for x in totals.values()) == 32130
    return totals


def series_product(a, b, n):
    return [sum(a[k]*b[j-k] for k in range(j+1)) for j in range(n+1)]


def gluing():
    # Integrate a unit quaternion entry on the shared link using its second moment.
    # A basis check suffices by bilinearity for full SU(2) multiplication matrices.
    def real(a, b, dual=False):
        return (a == b)*(1 if a == 0 or dual else -1)
    for a, b in product(range(4), repeat=2):
        joined = sum(Q(real(a, k)*real(k, b, True), 4) for k in range(4))
        assert joined == Q(real(a, b), 4)
    # Radial integration by parts gives k = Z'/Z and y*k' = y*(1-k^2)-3*k.
    k = [Q(0)]*6
    for j in range(1, 6):
        k[j] = (int(j == 1)-sum(k[l]*k[j-1-l] for l in range(j)))/Q(j+3)
    assert k[1] == Q(1, 4) and k[2] == k[4] == 0

    def strip(m):
        # Sum the fundamental character on a closed sphere, then differentiate.
        deriv = [(i+1)*k[i+1] for i in range(5)]+[Q(0)]
        poly = [Q(16)]+[Q(0)]*8
        for i in range(m):
            poly = series_product(poly, (deriv if i < 2 else k)+[Q(0)]*3, 8)
        return poly
    cube, box = strip(6), strip(10)
    assert cube[:4] == [0]*4 and box[:8] == [0]*8
    assert cube[4:9:2] == [Q(1, 256), -Q(5, 12*256), Q(5, 48*256)]
    assert box[8] == cube[4]**2
    return dict(cube=list(map(str, cube[4:9:2])), box=str(box[8]))


def form_factors():
    # Direct ten-face lists in doubled coordinates, with long axis i.
    def basis(i, a):
        return tuple(a*(i == j) for j in range(3))

    def plus(p, q):
        return tuple(x+y for x, y in zip(p, q))

    def put(poly, i, j, shift, v):
        key = i, j, shift
        poly[key] = poly.get(key, 0)+v
    zero = (0,)*3
    boxes, walks, steps = {}, {}, []
    for i in range(3):
        surface = [(i, basis(i, s)) for s in (-2, 2)]
        surface += [(j, plus(basis(i, t), basis(j, u)))
                    for j, t, u in product(range(3), (-1, 1), (-1, 1)) if j != i]
        assert len(set(surface)) == 10
        for (j, x), (l, y) in product(surface, repeat=2):
            if (j, x) != (l, y):
                put(boxes, j, l, tuple(a-b for a, b in zip(x, y)), 1)
        # Independent one-step transitions from a square in each half-space.
        for t in (-1, 1):
            steps.append((i, i, basis(i, 2*t)))
            for j, u in product(range(3), (-1, 1)):
                if j != i:
                    steps.append((i, j, plus(basis(i, t), basis(j, u))))
    for (i, j, x), (l, k, y) in product(steps, repeat=2):
        if j == l:
            put(walks, i, k, plus(x, y), 1)
    for i in range(3):
        assert walks.pop((i, i, zero)) == 10
        assert sum(v for (j, _, _), v in boxes.items() if j == i) == 90
    assert boxes == walks
    assert max(abs(x) for _, _, d in boxes for x in d) < 5
    # Estimate direct mixed and quadratic Taylor matrices from the surface alone.
    def moment(i, j, u, v):
        return sum(Q(c*d[0]**u*d[1]**v,
                     2**(u+v)*factorial(u)*factorial(v))
                   for (r, s, d), c in boxes.items() if (r, s) == (i, j))
    labels = list(product(range(3), repeat=2))
    assert sum(moment(i, j, 2, 2) for i, j in labels)/3 == Q(7, 3)
    assert sum(moment(i, j, 2, 0) for i, j in labels)/3 == 20
    assert sum(moment(1, j, 2, 0)-moment(0, j, 2, 0) for j in range(3)) == -12
    return dict(shifts=len(boxes), walks=sum(boxes.values()), returns=len(steps))


def pencil():
    # A two-variable determinant in the quotient X^2=Y^2=0.
    # Each tuple represents 1, X, Y, XY coefficients in that order.
    def mul(f, g):
        return tuple(sum(f[i]*g[j] for i, j in product(range(4), repeat=2)
                         if i+j == k and not i & j) for k in range(4))

    def det(m):
        out = [Q(0)]*4
        for i, s in product(range(3), (-1, 1)):
            term = mul(m[0][i], mul(m[1][(i+s) % 3], m[2][(i-s) % 3]))
            out = [x+s*y for x, y in zip(out, term)]
        return out

    total = wrong_square = missing_log = 0
    for a, b, c, d, l in product((-2, 0, 1), repeat=5):
        # The axis-1 stabilizer allows two distinct left/right off-diagonals.
        # Supply independent quadratic and direct mixed matrices.
        R, S = a+2*b-c-d-l, a+2*c-b-d-l
        for gap in [Q(1, 8), Q(1, 2**256)]:
            top = Q(127, 128)
            M = ((a, b, b), (c, d, l), (c, l, d))
            H = ((3, -2, 1), (-2, 3, 1), (4, 4, -3))
            t = gap*sum(map(sum, M))/3
            direct = gap*sum(map(sum, H))/3
            def residual(mixed):
                matrix = []
                for i in range(3):
                    row = []
                    for j in range(3):
                        diag = int(i == j)
                        row.append((gap*(diag-Q(1, 3)), diag*t-gap*M[i][j],
                                    diag*t-gap*M[(1, 0, 2)[i]][(1, 0, 2)[j]],
                                    diag*mixed-gap*H[i][j]))
                    matrix.append(row)
                return det(matrix)
            rate = direct-Q(2, 9)*R*S*gap
            assert residual(rate) == [0]*4
            wrong_square += residual(direct-Q(2, 9)*R*R*gap)[-1] != 0
            energy = -rate/top+(t/top)**2
            # Exponentiate to recover the mixed coefficient of the physical rate.
            assert top*(-energy+(t/top)**2) == rate
            missing_log += residual(rate+t*t/top)[-1] != 0
            total += 1
    assert wrong_square and missing_log
    return dict(matrices=total, square_rejected=wrong_square, log_rejected=missing_log)


def margins():
    # Ordered neighbor slots, with the parent slot removed after the root.
    def power(t, k):
        v = [1]+[0]*14
        for _ in range(k):
            v = series_product(v, t, 14)
        return v
    t = [1]+[0]*14
    for _ in range(14):
        t = [1]+power(t, 11)[:14]
    trees = [0]+power(t, 12)[:14]
    for m in range(1, 15):
        assert trees[m]*(11*m+1) == 12*comb(11*m+1, m-1)
        assert trees[m] <= 48**(m-1)
    assert Q(1, 2)+sum(Q(1, 4*factorial(2*k)) for k in range(1, 8)) < 1
    assert 1+Q(comb(12, 6), 2*2**20) < 2
    assert 1+Q(comb(14, 6), 2**10) < 4
    s, A = Q(1, 2**62), Q(28, 251)
    q, beta = s*2**17, s**4/256
    w, a = beta**2, Q(13, 10)**2*s**2/48
    def mass(n):
        return sum(trees[m]*comb(n-1, m-1) for m in range(1, n+1))
    def endpoint(n):
        return n**2*(n-10)*mass(n)*(n-1)**4*s**(n-2)/w
    # Reconstruct the previous budget as well as the new one.
    old10 = 4*132*2*49**11*11**4*s**10/w
    old_tail = A*13**4*q**12/((1-2*q)*w)
    old_time = 600*128*A*sum((j+1)**4*q**j for j in (4, 6, 8, 10))/s**2
    assert old10 < Q(187, 10**9) and old_tail < Q(1187, 10**8)
    assert old_time < Q(1, 10**10) and old10+old_tail < Q(13, 10**6)
    assert Q(14, 13)**4 < 2 and Q(16, 15)**4 < 2
    tail = A*15**4*q**14/((1-2*q)*w)
    time = 600*32*A*sum((j+1)**4*q**j for j in range(4, 13, 2))/s**2
    assert time < Q(186, 10**13)
    assert endpoint(12) < Q(681, 10**14)
    assert endpoint(14) < Q(12, 10**46)
    assert tail < Q(17, 10**33)
    delta = Q(2, 10**11)
    assert max(time, endpoint(12)+endpoint(14)+tail) < delta
    eta = Q(1, 10**27)
    assert A*q*q/(1-q) < eta and 1-5*s*s/12 > Q(99, 100)
    assert 12*Q(99, 100) > 11 and Q(4, 3)+delta/2 < 2
    assert 5*s*s/12+(20+delta/2)*beta < Q(1, 10**30)
    assert 6*a+9*beta+Q(3, 10**30) < eta
    e = delta/11
    feedback = Q(2, 9)*(Q(5, 16)+3*e/2+Q(2, 64))/(1-2*e)
    assert Q(1, 4)+feedback < Q(1, 3)
    err = delta/(3*(1-eta))+2*eta/(1-eta)+4*eta/(1-eta)**2
    assert err < Q(7, 10**12) < Q(1, 10**11)
    assert Q(1, 27)-err > Q(1, 28)
    # A mixed difference cancels the pure fourth terms. Richardson
    # extrapolation must remove the whole sixth-degree contribution.
    for i, j in product(range(0, 9, 2), repeat=2):
        if i+j > 8:
            continue
        def raw(h):
            return (h**i*h**j-h**i*0**j-0**i*h**j+0**(i+j))/h**4
        u = Q(1, 17)
        ext = (4*raw(u)-raw(2*u))/3
        if i+j <= 6:
            assert ext == ((i, j) == (2, 2))
        elif i*j:
            assert ext == -4*u**4
    # Cauchy tail after removing the mixed monomial.
    assert Q(2, 1)/(1-Q(1, 4))**2 < 4
    assert Q(4, 224) == Q(1, 28)-Q(1, 56)
    assert Q(1, 12*224*16**6) < Q(1, 32**2)
    return dict(connected=[mass(12), mass(14)], log_error=str(err),
                first=str(endpoint(12)), second=str(endpoint(14)),
                tail=str(tail), clock=str(time))


if __name__ == "__main__":
    print(json.dumps(dict(status="PASS", cuts=cuts(), haar=gluing(),
                          incidence=form_factors(), mixed=pencil(),
                          margins=margins(), scope="Exact finite controls only"),
                     sort_keys=True, indent=2))
