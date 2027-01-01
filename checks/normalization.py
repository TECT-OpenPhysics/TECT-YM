"""Normalization test for the Wilson dispersion. Standard library only.

The determinant test builds on optimum_audit.py. The target, contact
factors, endpoint estimate, local box and domain are changed. All interval
bounds below use exact fractions. Analytic Wilson inputs are separate.
"""
from collections import Counter
from fractions import Fraction as F
import json

if not __debug__:
    raise SystemExit("Run with assertions enabled")

eps = F(1, 32)
gain = F(1, 8)
eta = F(1, 16)
lo, hi = F(8, 7), F(200, 171)


def upper(c, low, high):
    assert 0 < low <= high
    return max(c*low, c*high)


def tangent(q, Q):
    """Lower slopes in the distances (1-k) and a+b. No interval derivatives."""
    k = 1-eps
    z, Z = 2+k-Q, 3-q
    g = q*k/(3*(2+k-q))
    G = Q/((2+k)*(3-Q))
    ell = g/(1+G*eps)
    high = G/(1-(1-q*k/(2+k))*eps)
    u = 1-high*eps
    L = 1-Z*eps/u
    J = 1+(Q-1)*eps
    R, T = (3-eps-Z*eps)/(3*J), 1/u
    T0 = T
    T = T0+3*eta*eps*T0*T0
    w = (1+(3-q)*gain)/z
    W, low = 1+eps*w, F(1)
    assert 0 < R <= 1 <= T and 0 < low <= 1 <= W and L > 0
    rc = upper(high-F(1, 3), 1/J, 1/u)
    rx = (q-1+z/3)/J-3*eta*T0*T0
    assert rx > 0 and rc > -1
    nc = w+upper(rc, R*low, T*W)+upper(rc, low, W)
    nx = rx*R*low
    N = 2*Q/3*T*T*W
    P = 1-N*eps
    assert P > 0
    dx = -q+Z*(Q-1)+upper(Z/u-1, z*u, Z*J/L)
    db = -z*P*u
    dc = -1-(q+z)*(1-eps)*ell
    bottom = z*(1-2*eps)*u+q*(1-eps)*u
    top = Z*J/L+Q
    B = 2*(1-Q/3)*P-N
    c_slope = -2*dc/(3*top)-2*nc/3+min(g/Q*B, G/(q*(1-2*eps))*B)
    a_slope = -upper(dx+3*N, 1/top, 1/bottom)/3-db/(3*top)+2*nx/3
    return c_slope, a_slope


def test(q, Q, k, K, a, A, b, B):
    # Capital letters in the signature are upper endpoints.
    if a > B:
        return "symmetry"
    A, b = min(A, B), max(b, a)
    if k >= 1-eps and B <= eps:
        return "slopes"
    t, T = 2+k, 2+K
    z, Z = t-Q, T-q
    e, E = q*k/t, Q*K/T
    g = (k/(t-q) if k else F(0))*q*(1-K)/T
    G = (K/(T-Q) if K else F(1))*Q*(1-k)/t

    def data(x, y):
        v, V = 1-(1-e)*y, 1-(1-E)*x
        low = v/(v+G) if v else F(0)
        high = V/(V+g)
        j, J = q*x+(1-x)*low, Q*y+(1-y)*high
        if high < z*x:
            return False
        if not j:
            return None
        return (T-z*x)/j, V, high, J, low-Z*y

    l, r = data(a, A), data(b, B)
    if l is False or r is False:
        return "excluded"
    if l is None or r is None:
        return None
    # At fixed Y,Z the origin test is largest at +eta.
    # The test relative to the opposite contact is largest at -eta.
    def factors(x, y, row):
        lower_y = x*(t-Z*y)/row[3]
        upper_y = min(1, y*row[0])
        return 1+eta*upper_y, (1-eta*lower_y)/(1-eta)

    u, v = factors(a, A, l)
    w, h = factors(b, B, r)
    M = min((Q-1)*v*h, 2*Q*(3-Q)*u*w/27)*(1+(1-k)*gain)/z
    N = M*l[0]*r[0]
    P, R = 1-A*N, 1-B*N
    if min(P, R) <= 0:
        return None
    H = 1-max(a+b*P, b+a*R)
    if H <= 0:
        return "above"
    first = (1-E)*(P/l[1]+R/r[1])-N
    U = 1-(1-e)*min(A+B, 1)
    V = 1-(1-E)*(1-H)

    def lower(x, row):
        _, _, high, J, slack = row
        if slack <= 0:
            return F(0)
        return 1/(high*(Z*H*J/slack+Q*(1-x)))

    def certified(second):
        if first >= 0 and second > 0:
            return True
        return min(g*first, G*first)+min(q*U*second, Q*V*second) > 0

    if certified(P*lower(a, l)+R*lower(b, r)-N/q):
        return "positive"
    if certified(P/(2*l[3]+l[2]*Q*(1-a))-N/q):
        return "ordered_slack"
    return None


def partition():
    counts = Counter()
    weight = (3, 4, 5, 6)
    maximum = 0

    def walk(cell, depth):
        nonlocal maximum
        verdict = test(*cell)
        if verdict:
            counts[verdict] += 1
            maximum = max(maximum, depth)
            return F(1, 2**depth)
        assert depth < 48, cell
        axis = max(range(4), key=lambda i: weight[i]*(cell[2*i+1]-cell[2*i]))
        j = 2*axis
        mid = (cell[j]+cell[j+1])/2
        left = cell[:j+1]+(mid,)+cell[j+2:]
        right = cell[:j]+(mid,)+cell[j+1:]
        return walk(left, depth+1)+walk(right, depth+1)

    assert walk(tuple(map(F, (lo, hi, 0, 1, 0, 1, 0, 1))), 0) == 1
    return dict(by_reason=counts, leaves=sum(counts.values()), depth=maximum)


def cubic(v, q, x, y, z):
    return (v**3+(q-1)*(x+y+z)*v**2
            +q*(q-2)*(x*y+x*z+y*z)*v+q*q*(q-3)*x*y*z)


def crosscheck():
    # These tests check the off-shell identity, not the domain coverage.
    n = 0
    for q in (lo, F(15, 13), F(7, 6), hi):
        for k in map(F, (0, "1/7", "1/2", "6/7", 1)):
            t = k+2
            z, d = t-q, t-q*k
            x, p, g = k*z/d, d/t, q*k*(1-k)/(t*z)
            assert cubic(z, q, x, 1, 1) == 0

            def one(a):
                u = (1-p*a)/(1-p*a+g)
                j = q*a+(1-a)*u
                r = (t-z*a)/j
                L = 1-z*a/u
                assert cubic(z*(1-a), q, x, 1-a*r, 1) == 0
                return r, j, u, L

            for a in (F(1, 113), F(1, 16), F(1, 4)):
                for b in (F(1, 11), F(1, 5), F(2, 5)):
                    ra, ja, ua, la = one(a)
                    rb, jb, ub, lb = one(b)
                    epsi = (1-2*k)*eta
                    weight = (1+epsi*a*ra)*(1+epsi*b*rb)
                    m = min((q-1)/(1+epsi)**2, 2*q*(3-q)/27)
                    N = m*(1+gain*(1-k))*weight*ra*rb/z
                    h = a+b-a*b*N
                    A, B = 1-a*N, 1-b*N
                    y, zz = 1-a*ra, 1-b*rb
                    assert 0 < min(la, lb, y, zz) and max(y, zz, h) < 1
                    v = z*(1-h)
                    da = v*ja/la+q*(1-a)*ua
                    db = v*jb/lb+q*(1-b)*ub
                    f = p*(A/(1-p*a)+B/(1-p*b))-N
                    normalized = A/da+B/db-N/q+g*f/(q*(1-p*h))
                    raw = cubic(v, q, x, y, zz)
                    den = (v+q*x)*(v+q*y)*(v+q*zz)
                    assert normalized == -(q+v)*raw/(den*z*q*a*b) > 0
                    n += 1
    return n


def compare(u, e):
    return 27*(u*u-1)+4*(1+e)**2*(1+3*u)


def contacts():
    # Bounds in u for the two analytic heights. The input error budgets
    # come from the disk estimates in the previous contact calculation.
    left, right = F(71, 100), F(3, 4)
    assert lo == 2/(1+right) and hi == 2/(1+left)
    assert 4*(F(3, 2)-hi) > 8*(hi-1)*gain/2*(2+2*(hi-1))
    assert (2-hi)/2 > (hi-1)*(1+gain)
    assert 1-2*hi/3 > F(1, 24) and 1-2*lo/3 < F(1, 3)
    assert lo/6 > eta
    assert 4*(1-2*hi/3) > 4*(hi-1)/24
    assert 1-F(29, 5)*(hi-1) > 0 and F(29, 5)-(hi-1) > F(28, 5)
    assert 2/(2-hi) < F('2.45') < F(28, 5)
    assert 1-2*eta > 0
    x = F(1, 2**124)
    s = 16*(1+3*right)/(27*(1+right)**2)
    d = 8/(1+right)**2-(1+eta)**2*16*(3*right-1)/(27*(1+left)**3)
    assert s > F(3, 5) and d > F(12, 5) and 8/(1+left)**2 < F(14, 5)
    assert (F(6, 5)*30**2*2**81+4*2**74)/F('1.6')+2*(32*2**12+64**3) < 2**91
    assert (1+eta)**2*2**91 < 2**92
    assert (1+eta)**2*4096 < 8192
    assert 100*2**92 < 2**99 and 819200*x+2**99*x*x < F(1, 10)
    # The polynomial converts to G via 4/(27(1+u)^2).
    checks = [-compare(left, F(1, 50)), compare(right, -F(1, 50)),
              compare(left, eta), -compare(right, -eta)]
    assert min(checks)*4/(27*(1+right)**2) > F(1, 100)
    assert 8192*x+2**92*x*x < F(1, 100)
    assert 50*4096**2+819200*4096+2**92 < 2**93
    assert 2**92+4096**2 < 2**93
    # Verify limits by monotone rational bisection, no decimal roots as inputs.
    intervals = {}
    for e in [-F(1, 100), F(0), F(1, 100)]:
        a, b = 84000000, 87000000
        test = lambda r: compare(F(r, 10**8)**2, e)
        while b-a > 1:
            j = (a+b)//2
            if test(j) < 0:
                a = j
            else:
                b = j
        assert test(a) < 0 < test(b) and left < F(a, 10**8)**2 < F(b, 10**8)**2 < right
        intervals[str(e)] = [a, b]
    assert intervals["1/100"][1] < intervals["0"][0] < intervals["-1/100"][0]
    # D^1 and the height at the leading tie. The first shift reverses
    # for e=-2x although the limiting crossing does not move.
    vl, vh = F('8.5440037453175'), F('8.5440037453176')
    assert vl**2 < 73 < vh**2
    uv = (vh-2)/9
    dl, dh = [(263457-30563*v)/1728 for v in (vh, vl)]
    assert 1 < dl < dh < 4*4*(1-uv)/(1+uv)
    assert abs(2*x) < F(1, 50)
    return intervals


def main():
    c, a = tangent(lo, hi)
    assert c > F(2, 25) and a > F(1, 8)
    # At the exceptional edge a = Y/R, not Y*R.
    q, loss = F(6, 5), F(1, 2)
    R = (2-(2-q)*loss)/(1+(q-1)*loss)
    y = loss*R
    assert y == F(8, 11) and y/2 <= loss < y
    assert 1 <= R <= 2 and F(17, 96) < F(1, 2)
    assert 2-(2-q)*loss-(1+(q-1)*loss) == 1-loss
    assert 2*(1+(q-1)*loss)-(2-(2-q)*loss) == q*loss
    assert F(1, 3) > eta and F(1, 6) > eta
    assert F(1, 24) > F(1, 48)
    count = crosscheck()
    assert count == 180
    intervals = contacts()
    tree = partition()
    assert tree["leaves"] == 18141 and tree["depth"] == 33
    assert min(tree["by_reason"].values()) > 0 and len(tree["by_reason"]) == 6
    print(json.dumps(dict(**tree, determinant_tests=count,
                          local_lower=["2/25", "1/8"], limiting_gain_X=str(gain/3),
                          metric_interval=["-1/16", "1/16"], ratio_brackets_e8=intervals,
                          shift_reverses_for_minus_two_x=True,
                          corrected_edge=[str(q), str(loss), str(y)],
                          scope="Thermodynamic conclusion for sufficiently small positive t. "
                                "Prior analytic bounds assumed. No continuum claim."),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
