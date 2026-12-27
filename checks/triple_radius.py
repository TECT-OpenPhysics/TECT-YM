"""Exact scalar budgets and matrix controls for the triple seam radius."""
from fractions import Fraction as F
from itertools import product
import json


def reference():
    R = F(1, 16)
    det = []
    for q in (F(1, 2), F(17, 10)):
        top = (q + 2 - F(1, 40)) / 2
        assert top > max(1, q + R)
        det.append((top - 1) * (top - q - R) - R)
    assert det == [F(313, 3200), F(1, 3200)]
    gains = []
    for q, target in [(F("1.7"), F(".12")), (F("1.999"), F(".25"))]:
        gain = 2 * (1 - R) * (1 - R / (q - 1)**2) - F(3, 2)
        assert gain > target
        gains.append(gain)
    rho = 1 + 2 * F(1, 10**27)
    err = F("2.5e-10")
    direct = 4 / (40 * rho) - err
    middle = (8 * F(".12") / rho - 10000 * err) * F(".99")
    assert direct > F(".09") and direct * F(".99") / F(".75") > F(".1")
    assert middle > F(".9")
    # The coarse loss exceeds the reserve for h sufficiently close to one.
    assert 8 * F(".12") * F(1, 10**13) < err
    return dict(determinants=det, reference_slopes=gains)


def clock():
    z = F(1, 9)
    u0, u1, u2 = (F(25, 256) * z**(2-i) / (3**i * (1-z**(4-i))) for i in range(3))
    p, q = ((1/(1-z)**i + 3*z/(1-z*z)**i)/16 for i in (1, 2))
    po = (1+z)**4 * (1+8*z+z*z) / (1-z*z)**3
    pa = sum(c*z**i for i, c in enumerate([1, 8, 26, 36, 26, 8, 1])) / (1-z*z)**3
    corner = F(25, 256)*z*(1+9*z**2+6*z**3)/(16*(1-z))
    loss = 512*(3*u2+u0)
    assert loss < 18 and 20-loss*z > 18
    assert po < F("3.01") and 1-loss*z*z > F(".78")
    assert pa + 512*(corner+3*u1*z*z) < 3
    m = 256*max(u2+u0+p*p/2, 2*u1+p*q)
    assert m < F("4.21") and F("4.21")*z*z < F(".052")
    return dict(clock_loss_over_v2=loss, square_coefficient_over_v2=m)


def large_h():
    Q = F(1, 2**45)
    assert F(28, 223) < F(".126")
    tail = F(".126")*256/(2**22*(1-Q))
    assert tail < F(".000008")
    assert 3*tail**2 < F(".000014")**2
    assert 4*5*F(".000014") < F(".001")
    eps = F("2e-27")
    rho = 1-eps
    L = F("1e-37")
    position = (4*eps+48*F("1e-75")+F("2e-11"))/rho + (30/rho)**2*L/(1-30*L/rho)
    assert position < F("1e-8")
    assert 4*3 + F(".052")*144 + tail < 20
    ratio = F(".0001")/F(".99")
    assert ratio < F(".000102")
    b = 1 - (F("1e-8")+20*ratio)/4
    assert b > F(".999") and b/ratio > 9000
    assert 2 - F("6.01")/9000 > F("1.999")
    R = F(1, 16)
    assert (F("5.67")/4 - 1 - R)**2 > 2*R
    assert (2+2*R-1)*R >= R and 4*3*R < 4
    assert max(16+F("5.67")**2, 32) < 49
    margins = [2+18*v-49*F("4.21")*v*v-F(".001") for v in (F(0), F(1, 9))]
    assert min(margins) > 1
    return dict(tail_over_beta=tail, large_h_endpoint_margins=margins)


def matrices():
    # Construct J directly from the diagonal cosine and the perpendicular steps.
    # Include exact seam, missing cosines, the boundary and all reciprocal signs.
    total = 0
    b, po, pa = F(9001), F(13, 5), F(7, 5)
    for base in product((F(0), F(1, 8), F(1, 4)), repeat=3):
        if sum(t*t for t in base) > F(1, 16):
            continue
        for signs in product((-1, 1), repeat=3):
            for mask in [(1, 1, 1), (1, 0, 0), (1, 1, 0), (1, 0, 1)]:
                c = [r*(t if k else 1) for r, t, k in zip(signs, base, mask)]
                X = [1-t*t for t in c]
                B = b+pa
                q = 2-(po+pa)/B
                for i, j in product(range(3), repeat=2):
                    diag = int(i == j)
                    off = 4*c[i]*c[j]*(1-diag)
                    opp = (4*c[i]**2-2)*diag
                    J = off + diag*sum(4*c[k]**2-2 for k in range(3) if k != i)
                    sym = c[i]*c[j]+diag*q*X[i]
                    rebuilt = 4*B*sym + (2*po-4*pa-4*b*sum(X))*diag
                    assert b*J+po*opp+pa*off == rebuilt
                    gram = sum((c[v] if i == u else c[u] if i == v else 0) *
                               (c[v] if j == u else c[u] if j == v else 0)
                               for u, v in [(0, 1), (0, 2), (1, 2)])
                    assert J+4*diag == 4*gram
                total += 1
    return dict(full_matrix_controls=total)


def grid():
    # Coarse rational bounds 3 < pi < 22/7 and the sine remainder.
    x = F(1, 6)
    assert 3*(x-x**3/6)**2 > F(1, 16)
    assert 3*(F(22, 7)/11)**2 < F(1, 4) < 3*(F(3)/9)**2
    assert 2*F(22, 7)/14 < F(1, 2) <= 2*F(3)/12
    return dict(first_odd_in_ball=11, first_even_noncentral_in_ball=14)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    results = {"scope": "Finite controls only. No maximality or continuum inference."}
    for check in [reference, clock, large_h, matrices, grid]:
        results.update(check())
    print(json.dumps(results, indent=2, sort_keys=True, default=str))
