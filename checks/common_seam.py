"""Exact tests for the fourth Wilson coefficient on the common pi plane.

Use rational harmonic inputs to test algebra. They do not model
specific Bessel ratios or replace the analytic estimates.
"""

import json
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def clock(x, j):
    def d(u):
        return u / (1-u)

    def e(u):
        return d(u) / (1-u)

    a, b = [(f(x)+3*f(x*j)-4*f(x*x))/16 for f in (d, e)]
    table = []
    for mask in range(8):
        n = mask.bit_count()
        total = mass = Q(0)
        for l in range(8):
            if l & ~mask:
                continue
            i = l.bit_count()
            p = (Q(3**(n-i), 4**n) if n < 3
                 else Q((6, 3, 0, 1)[i], 16))
            mass += p
            u, v, w = [d(x if k & l else x*j if k & mask else x*x)
                       for k in (4, 2, 1)]
            total += p*d(x**(4-n)*j**(n-i))*(1+u+v)*(1+u+w)
        assert mass == 1
        table.append(total/16)
    h, v = [sum(t*sign for t, sign in zip(table[i:i+4], (1, -1, -1, 1)))
            for i in (0, 4)]
    o, p = [sum(c*x**k for k, c in enumerate(poly))/(1-x*x)**3
            for poly in ((1, 12, 39, 56, 39, 12, 1),
                         (1, 8, 26, 36, 26, 8, 1))]
    assert o == (1+x)**4 * (1+8*x+x*x)/(1-x*x)**3
    s = o+p+512*(v-h)
    m = 256*(h+a*a/2-a*b)
    assert s/64+m/8 == (o+p)/64+24*h+8*v+16*a*a-32*a*b
    assert a > 0 and s >= 2+18*x and abs(m) <= Q('4.21')*x*x
    return o, s-o, m


def matvec(mat, vec):
    return [sum(a*b for a, b in zip(row, vec)) for row in mat]


def pencil(u, v, o, p, m):
    # Build J as the unsigned link Gram minus the four self incidences.
    L = [[0, 2*v, 2*u], [2*v, 0, 0], [2*u, 0, 0]]
    J = [[sum(a*b for a, b in zip(i, j))-4*(i is j)
          for j in L] for i in L]
    J2 = [matvec(J, row) for row in J]
    c = (0, u, v)
    M = [[m*J2[i][j]+(o*(4*c[i]**2-2) if i == j else 4*p*c[i]*c[j])
          for j in range(3)] for i in range(3)]
    r = u*u+v*v
    lam = 4*(r-1)
    z = (0, v, u)
    assert matvec(J, z) == [lam*a for a in z]
    assert J[0] == [lam, 0, 0]
    assert matvec(J, (0, u, -v)) == [0, -4*u, 4*v]
    line = m*lam**2-2*o
    assert M[0] == [line, 0, 0]
    if not r:
        assert M == [[line*(i == j) for j in range(3)] for i in range(3)]
        return line
    top = sum(a*b for a, b in zip(matvec(M, z), z))/r
    assert top >= line and (top == line) == (u*v == 0)
    assert top-line == 8*(o+p)*(u*v)**2/r
    # Deliberately shift the common polynomial along J.
    b = Q(100000)
    d = b-o+(lam-4)*m
    for i, j in product((1, 2), repeat=2):
        entry = b*J[i][j]+M[i][j]-(b*lam+line)*(i == j)
        assert entry == 4*c[i]*c[j]*(-d if i == j else d+o+p)
    return top


def plane():
    tiny = Q(1, 2**40)
    values = (Q(0), tiny, Q(1, 3), Q(2, 3), 1-tiny, Q(1))
    cnt = ties = zeros = 0
    for x, f in product((tiny, Q(1, 20), Q(1, 9)), (tiny, Q(2, 3), Q(1))):
        o, p, m = clock(x, x*f)
        # Distinct signed half-angle representatives implement phase conjugation.
        grid = {(u, v): pencil(u, v, o, p, m)
                for u, v in product(set(values) | {-k for k in values}, repeat=2)}
        for (u, v), top in grid.items():
            assert top == grid[abs(u), abs(v)]
            B, C = u*u, v*v
            R = B+C
            weight = (1-B)*(1-C)
            ratio = (R+2*B*C)/(R*(1+B)*(1+C)) if R else Q(1)
            assert Q(1, 2) <= ratio <= 1
            delta = top+grid[1, 1]-grid[u, 1]-grid[1, v]
            assert delta == weight*(4*(o+p)*ratio+32*m)
            assert (delta == 0) == (weight == 0)
            if weight:
                assert delta > 4*weight
            cnt += 1
            ties += u*v == 0
            zeros += not weight
    return dict(pencils=cnt, tied_tops=ties, zero_brackets=zeros)


def roots():
    # Enclose the larger root directly from directed entries.
    scale = 2**180

    def top(a, b, u, v):
        x = ((a-b)**2+4*u*v)*scale**2
        r = isqrt(x.numerator//x.denominator)
        assert r*r <= x < (r+1)**2
        return max(0, (a+b+Q(r, scale))/2)

    values = [Q(0), Q(1, 2**32), Q(1, 3), Q(3, 4), Q(1)]
    count = 0
    for u, v, d in product(values, values, (Q(-1, 2), Q(0), Q(1, 2), Q(10**5))):
        B, C = u*u, v*v
        A = d+2
        R = B+C
        l = top(-d*B, -d*C, A*u*v, A*u*v)
        for tau in (Q(1, 10**8), Q(-1, 10**8)):
            actual = top((-d+tau)*B, (-d-tau)*C,
                         (A+tau)*u*v, (A-tau)*u*v)
            assert abs(actual-l) <= 3*abs(tau)
            count += 1
        if d > 1 and R:
            approx = 4*B*C/R
            lhs = (l-approx)*(l+approx+d*R)
            rhs = 4*B*C*(B-C)**2/R**2
            assert abs(lhs-rhs) < Q(1, 2**150)
            assert -Q(1, scale) <= l-approx <= 10*R/d
        if B*C:
            W = d*d*(B-C)**2+4*A*A*B*C
            Wb = 2*d*d*(B-C)+4*A*A*C
            Wc = -2*d*d*(B-C)+4*A*A*B
            assert 2*W*(4*A*A-2*d*d)-Wb*Wc == 16*A*A*(A*A-d*d)*B*C
            assert W <= A*A*R*R
    return count


def estimates():
    r, q = Q(1, 2**15), Q(4, 3)
    assert q-2048*r >= Q(5, 4) and 96*q**4 < 2048/q
    assert 48*q**4*r < Q(1, 128) and 66*r < Q(1, 128)
    eps = 66*Q(128, 13)*q**4*r
    assert 0 < 4*eps/(1-2*eps/Q(7, 32)) < Q('0.6')
    ratio = Q(1, 2**47)
    assert ratio*Q(7, 6)**4 < 2*ratio
    tail = 256*ratio**6*2**248/(1-2*ratio)
    small = Q(4, 10**14)*10**5
    bounds = list(map(Q, ('2e-8', '5e-6', '0.001')))
    for i, b in enumerate(bounds):
        assert tail*(3*9**2)**i+small*(3*6**2)**i < b
    assert 18*tail+12*small < Q('4e-7')
    assert 18**2*tail+12**2*small < Q('6e-6')
    j = Q('0.05')
    jet = (bounds[0]+2*j*bounds[1]+j*j*bounds[2])/2
    assert jet < Q('1.6e-6')
    x = Q('0.25')/Q('0.24')
    assert (1+x/2+3*x**2/8)**2 < Q('0.24')*Q('4.1')**2
    cost = 4*jet*(1+Q('4.1')*Q('2.2'))+2*jet
    assert cost/j**2 < Q('0.04') and cost/j < Q('0.002')
    t = Q('6.01')/(10**5*Q('0.99'))
    assert 4*Q('1.44')*(2*t+t*t)/Q('0.55')**2 < Q('0.003')
    bound = Q('6.01')**2*Q('1.44')*Q('1.2')**2/(Q('0.95')*Q('0.55')**3)
    assert bound < 600
    assert max(4*4*20*16, 4*2*2*5*600, 4*25*600) <= 60000
    assert 4-Q(60000, 10**5)-Q('0.1') > 3
    assert 4*Q(33, 133)-Q('0.1') > Q('0.8')
    return dict(disk=str(r), derivative_caps=list(map(str, bounds)),
                projection_cap=str(4*eps/(1-2*eps/Q(7, 32))))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print(json.dumps(dict(plane=plane(), directed=roots(), estimates=estimates(),
                          scope="Exact algebra and sufficient bounds only"),
                     sort_keys=True, indent=2))
