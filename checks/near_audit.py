"""Exact finite controls for the Wilson near-seam audit, Python 3.11+."""
from fractions import Fraction as F
from itertools import product
import json

if not __debug__:
    raise RuntimeError("Enable assertions")

D, E, H, CAP = F(1, 4000), F(1, 2000), F(53, 100), F(1, 10000)
LO, HI = F(127, 128), F(129, 128)
SPLIT = 48000


def lifts(v, n):
    r = v % (2*n)
    return (-n, n) if r == n else (r if r < n else r-2*n,)


def phases():
    residues = odd = even = reflected = 0
    for n in (*range(5, 20), 35, 99, 100, 101, 127):
        for v in range(2*n):
            a = lifts(v, n)
            assert set(lifts(-v, n)) == {-z for z in a}
            assert all(abs(z) <= n and (z-v) % 2 == 0 for z in a)
            for k in range(n):
                assert {(k*z) % (2*n) for z in a} == {(k*v) % (2*n)}
                residues += 1
            if len(a) == 2:
                odd += n % 2
                even += 1-n % 2
            # i^z + i^-z represents the reflected pair at pi.
            if v % 2:
                for z in a:
                    assert (z-(-z)) % 4 == 2
                    reflected += 1
            # At an odd tie one lift alone does not vanish at pi.
            if v == n and n % 2:
                assert len(a) == 2 and a[0] % 4 != a[1] % 4
                assert (a[0]*1-a[1]*1) % (2*n) == 0
    # Check T_j(c)/c for odd j via alternating Laurent sums.
    identities = 0
    for j in range(1, 131, 2):
        co = {}
        for k in range(j):
            for s in (-1, 1):
                e = j-1-2*k+s
                co[e] = co.get(e, 0)+(-1)**k
        assert {k: v for k, v in co.items() if v} == {-j: 1, j: 1}
        identities += 1
    assert odd and even and reflected
    return dict(grid_residues=residues, odd_ties=odd, even_ties=even,
                reflected_pairs=reflected, odd_quotients=identities)


def transfer():
    # A lift interval [0,j+1] and its adjacent vertices cannot alias.
    boxes = 0
    for j in range(1, 17):
        for n in (100, 101, 127, 128):
            for a, b, e in product(range(j+2), range(j+2), (-1, 0, 1)):
                v = 2*(a-b)+e
                assert lifts(v, n) == (v,)
                assert ((a-b) % n == 1) == (a-b == 1)
                boxes += 1
    s = F(1, 2**62)
    Q = 2**17*s
    w = (s/4)**8
    assert F(1, 99**2) > CAP and 100 > 2*(16+1)
    for j, power in ((12, 18), (16, 75)):
        assert 2*F(28, 251)*Q**(j+1)/(1-Q) < w/10**power
    assert 16-F(5, 10**10)-F(8, 10**75) > F(159, 10)
    return dict(lift_tests=boxes, matched_order=16, entry_tail_over_w="1e-75")


def bounds():
    e = F(2, 10**11)*(1+F(1, SPLIT))/4
    assert 8*F(1, SPLIT)+4*e < D
    assert 12*F(1, SPLIT)+2*e < E
    assert 2*D+(F(37, 10)+F(11, 5)*H)*CAP < F(1, 1000)
    assert 3*D < F(1, 1000)
    assert 1+F(11, 5)*H*(1+H) < 3
    assert F(1024, 600) > F(17, 10) and F(170, 271) > H
    # Coefficient sign proof. Divide the margins by h symbolically.
    lower = (F(1999, 1000)-F(3401, 2000)-2*D,
             D*D+F(1999, 1000)*F(3401, 2000)-F(11, 5),
             F(1999, 1000)*F(11, 5))
    upper = (2*F(1199, 1000)-F(2001, 1000)-4*D,
             F(22, 5)-F(2001, 1000)*F(1199, 1000)-2*D*D,
             -F(2001, 1000)*F(11, 5))
    assert lower[0] > F(29, 100) and min(lower) > 0
    assert upper[2] < 0
    assert min(sum(c*x**i for i, c in enumerate(upper)) for x in (0, H)) > F(1, 5)
    # The old witnesses and the failed common-error budget.
    assert F(15, 100)+F(85, 100)*F(13, 25)-2*F(13, 25)**2 > F(1, 20)
    assert F(284, 10000)+CAP+F(7, 1000) > F(34, 1000)
    assert F(284, 10000)+2*CAP+F(10, 5000) < F(34, 1000)
    h0 = F(13, 25)
    assert 1+F(17, 10)*h0+2*h0**2 < F(5, 2)
    assert 1+F(23, 20)*h0+2*h0**2 < F(11, 5)
    assert F(3, 10) > D+F(5, 2)*(2*D+(5+D)*CAP)
    assert F(1, 10) > F(11, 5)*3*D+2*D
    assert F(1, 10) > 2*E+F(11, 5)*D
    assert F(1, 10) > E+F(5, 2)*D
    # Products and logarithms.
    tiny = F(1, 10**37)
    err = F(2, 10**10)
    assert F(159, 10)*(1-CAP)-err*(SPLIT+1) > 15
    assert F(235, 1000)*(1-CAP) > F(22, 100)
    assert F(235, 4000)-err/CAP > F(58, 1000)
    assert F(159, 40)-err > F(39, 10)
    assert F(142, 100)**2 > 2
    loss = F(284, 10000)+CAP+10*D
    assert 2*H-1-loss > F(28, 1000)
    assert 4*LO*F(28, 1000)-900*tiny > HI**2*F(1, 10)
    assert F(1, 10) > 15*F(1, SPLIT)+F(22, 100)*CAP
    assert F(159, 10) > HI**2*15
    assert 2*LO-36*F(3, SPLIT)*CAP > HI**2*F(19, 10)
    assert 1-D-E/100 > F(99, 100)
    assert 4*(LO*F(99, 100)-3*HI/100-9*tiny) > F(37, 10)
    assert F(37, 10) > HI**2*F(36, 10)
    assert 80-F(6, 10**10) > 78*HI**2
    return dict(inner=["15", "0.22"], outer=["3.9", "0.058"],
                triple=["78", "3.6"], original_loose_budget_rejected=True)


def det(a, b, c):
    return (a[0]*(a[1]*a[2]-b[2]*c[2])
            - b[0]*(c[0]*a[2]-b[2]*c[1])
            + b[1]*(c[0]*c[2]-a[1]*c[1]))


def attack():
    # Active joint compression and all axial principal minors.
    joint = axes = zeros = dropped = 0
    for h, i, j in product((F(1, 10**40), F(1, 20), F(2, 5),
                             F(1, 2), F(13, 25), H), range(11), range(11)):
        if i*i+j*j > 100:
            continue
        p, q = F(i*i, 10**6), F(j*j, 10**6)
        r = p+q
        m = 1+F(11, 5)*h*(1+h)
        n = m+h/2
        if r:
            # Compress the exact extremal pair with diagonal errors.
            f = ((1-h)*(p*p+q*q)+2*h*p*q+2*(1-D*h)*p*q)/r-D*h
            z = 1-2*h+D*h+n*r
            assert (z-f)*(n-(1-E)*h)*r-(1-D*h)**2*r < 0
            joint += 1
            zeros += not (p and q)
            # At equality, deletion of the two active couplings loses the cone.
            assert 2*r < F(99, 100)**2
            assert (1-D*h)**2 > (F(99, 100)+E*h/100)**2
            assert (2*r)**2 < F(99, 100)**2*r
            dropped += 1
        for v in (p, q):
            # Upper envelope with the extremal symmetric seam block.
            A = 2-h-2*D*h
            z = A+m*v
            a = z-h-(1-h)*v-D*h
            b = z-(1-h-D*h)-(1+E)*h*v
            c = -(1-D*h+E*h*v)
            t2 = (1+D*h)**2*v
            assert a > 0 and b > 0 and b*b >= c*c and a*b >= t2
            assert (b-c)*(a*(b+c)-2*t2) >= 0
            if not v:
                assert b+c == 0 and z > h+D*h
            axes += 1
    # A nonnegative upper witness with zero entry misses an isolated winner.
    trap = ((3, 0, 0), (0, 1, 1), (0, 1, 1))
    def mv(w):
        return tuple(sum(x*y for x, y in zip(row, w)) for row in trap)
    assert mv((0, 1, 1)) == (0, 2, 2)
    assert mv((1, 0, 0)) == (3, 0, 0) and 3 > 2
    # Nonsymmetric example with fixed row bounds and exact characteristic signs.
    for sign in (-1, 1):
        h, a, b = F(1, 2), F(3, 500), F(1, 125)
        R = a*a+b*b
        off = [a*b, a, b]
        u = [x*(1+sign*D*h) for x in off]
        v = [x*(1-sign*D*h) for x in off]
        z = F(99, 10000)
        assert det([z-R/2]*3, [-x for x in u], [-x for x in v]) < 0
        assert det([z-R/2]*3, [-u[0], 0, 0], [-v[0], 0, 0]) > 0
    assert joint and zeros and axes and dropped
    return dict(joint=joint, axial=axes, one_zero=zeros, dropped_cone=dropped,
                asymmetric_sign_tests=2)


if __name__ == "__main__":
    print(json.dumps(dict(status="PASS", phases=phases(), transfer=transfer(),
                          margins=bounds(), comparisons=attack()),
                     indent=2, sort_keys=True))
