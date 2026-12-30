"""Second certificate for the Wilson comparison. Standard library only."""
from collections import Counter
from fractions import Fraction as F
import json

if not __debug__:
    raise SystemExit("Run with assertions enabled")

eps = F(1, 32)
gain = F(1, 16)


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
    w = ((2-q)**2/z-q*(q-1)/(2-(q-1)*k))/4+Z*gain
    W, low = 1+eps*max(w, 0), 1-eps*Q*(Q-1)/(4*(3-Q))
    assert 0 < R <= 1 <= T and 0 < low <= 1 <= W and L > 0
    rc = upper(high-F(1, 3), 1/J, 1/u)
    rx = (q-1+z/3)/J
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
    w = F(1, 2)+Q/(4*(2-(Q-1)*K))-(2-Q)*(k/(t-q) if k else F(0))/4
    vertex = max(q, min(F(3, 2), Q))
    M = min(Q-1, 2*vertex*(3-vertex)/27)*(w+(1-k)*gain)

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

    assert walk(tuple(map(F, (1, 2, 0, 1, 0, 1, 0, 1))), 0) == 1
    return dict(by_reason=counts, leaves=sum(counts.values()), depth=maximum)


def cubic(v, q, x, y, z):
    return (v**3+(q-1)*(x+y+z)*v**2
            +q*(q-2)*(x*y+x*z+y*z)*v+q*q*(q-3)*x*y*z)


def crosscheck():
    # These tests check the off-shell identity, not the domain coverage.
    n = 0
    for q in (F(9, 8), F(7, 6), F(3, 2), F(31, 16)):
        for k in map(F, (0, "1/7", "1/2", "6/7", 1)):
            t = k+2
            z, d = t-q, t-q*k
            x, p, g = k*z/d, d/t, q*k*(1-k)/(t*z)
            assert cubic(z, q, x, 1, 1) == 0
            w = F(1, 2)+q/(4*d)-(2-q)*k/(4*z)
            m = min(q-1, 2*q*(3-q)/27)*(w+gain*(1-k))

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
                    N = m*ra*rb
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


def main():
    count = crosscheck()
    assert count == 180
    # At q=9/8 the transverse seam beats the origin. At q=6/5 it loses.
    def gap(q):
        return 4*(q-1)-8*q*(3-q)/27

    assert gap(F(9, 8)) < 0 < gap(F(6, 5))
    # At X=0 and Y=Z=1, following the active root 1 in place of q
    # would predict zero. Also check the two sides of the exchange.
    assert 1+3-2-2 == 0 < F(9, 8)+3-2-2

    def order(r):
        return 23-12*r**2-27*r**4

    assert order(F(85270834, 10**8)) > 0 > order(F(85270835, 10**8))
    for i in range(16):
        c, a = tangent(1+F(i, 16), 1+F(i+1, 16))
        assert c > F(1, 25) and a > F(9, 50)
    tree = partition()
    assert tree["leaves"] == 32695 and tree["depth"] == 35
    assert min(tree["by_reason"].values()) > 0 and len(tree["by_reason"]) == 6
    print(json.dumps(dict(**tree, determinant_tests=count, slope_intervals=16,
                          slopes=["1/25", "9/50"], excess=str(gain/3),
                          switch_bracket=["0.85270834", "0.85270835"],
                          wrong_root="zero instead of 1/2 for H at q=9/8"),
                     indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
