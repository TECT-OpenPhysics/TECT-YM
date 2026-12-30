"""Exact covering test for the limiting Wilson comparison. Python 3.10+."""
from collections import Counter
from fractions import Fraction as F
import json

if not __debug__:
    raise RuntimeError("Enable assertions for the proof checks")


class I:
    """Closed rational interval, only divide by positive intervals."""

    def __init__(self, x, y=None):
        self.l = F(x)
        self.h = self.l if y is None else F(y)
        assert self.l <= self.h

    def __add__(self, b):
        return I(self.l + b.l, self.h + b.h)

    def __sub__(self, b):
        return I(self.l - b.h, self.h - b.l)

    def __mul__(self, b):
        v = (self.l*b.l, self.l*b.h, self.h*b.l, self.h*b.h)
        return I(min(v), max(v))

    def __truediv__(self, b):
        assert b.l > 0
        return self * I(1/b.h, 1/b.l)


class Jet:
    """Value and partial derivatives in k and a. Exchange a,b for the third."""

    def __init__(self, v, k=I(0), a=I(0)):
        self.v, self.k, self.a = v, k, a

    def __add__(self, b):
        return Jet(self.v+b.v, self.k+b.k, self.a+b.a)

    def __sub__(self, b):
        return Jet(self.v-b.v, self.k-b.k, self.a-b.a)

    def __mul__(self, b):
        return Jet(self.v*b.v, self.k*b.v+self.v*b.k, self.a*b.v+self.v*b.a)

    def __truediv__(self, b):
        v = self.v/b.v
        return Jet(v, (self.k-v*b.k)/b.v, (self.a-v*b.a)/b.v)


def small(q_interval, delta):
    one, two, three, four, den = (Jet(I(i)) for i in (1, 2, 3, 4, 27))
    q = Jet(q_interval)
    k = Jet(I(1-delta, 1), k=I(1))
    a, b = Jet(I(0, delta), a=I(1)), Jet(I(0, delta))
    A = two+k
    z = A-q
    p = one-q*k/A
    u = k/z
    g = u*q*(one-k)/A
    w = one/two-((two-q)*u)/four+q/(four*(A-q*k))
    M = two*q*(three-q)*w/den

    def single(c):
        C = one+g/(one-p*c)
        T = (q*c+(one-c)/C)/(A-z*c)
        return T, c/T, one-z*c*C

    t, Y, L = single(a)
    v, Z, J = single(b)
    h = a+b-M*Y*Z
    U = one-p*h
    assert (v-M*Y).v.l > 0 and (t-M*Z).v.l > 0 and h.v.h < 1

    def term(c, y, l, own, other):
        return (other-M*y)*(
            g*p*own/(one-p*c)+U*q*l/((A-z*c)*(A-z*h-q*y)))

    return term(a, Y, L, t, v)+term(b, Z, J, v, t)-M*(U+g)


DELTA = F(1, 64)


def classify(q, Q, k, K, b, B, a, A):
    # Lower and upper endpoints of q,k,b,a. Here A is upper a,
    # and H bounds the single denominator 2+k-z*c from above.
    if a > B:
        return "order"
    if k >= 1-DELTA and B <= DELTA:
        return "derivative"
    z, zz = k+2-Q, K+2-q
    p, P = 1-Q*K/(2+K), 1-q*k/(2+k)
    u = k/(k+2-q) if k else F(0)
    U = K/(K+2-Q) if K else F(1)
    g, G = u*q*(1-K)/(2+K), U*Q*(1-k)/(2+k)
    w = F(1, 2)-(2-Q)*u/4+Q/(4*(2-(Q-1)*K))
    # Separate upper bounds for M/q and M.
    m = min(1-1/Q, 2*(3-q)/27)*w
    M = m*Q

    def single(c, C):
        lower = 1+g/(1-p*c)
        if z*c*lower > 1:
            return None
        H = 2+K-z*c
        if P*C < 1:
            upper = 1+G/(1-P*C)
            L = max(0, 1-zz*C*upper)
            t = (q*c+(1-c)/upper)/H
        else:
            L, t = 0, q*c/H
        T = (Q*C+(1-C)/lower)/max(q, 2+k-zz*C)
        return L, H, t, c/T, min(1, C/t) if t else F(1)

    s, t = single(a, A), single(b, B)
    if s is None or t is None:
        return "infeasible"
    L, H, ta, y, Y = s
    J, I0, tb, v, Z = t
    R, S = ta-M*Z, tb-M*Y
    if min(R, S) <= 0:
        return None
    h = max(a, b, a+b-M*Y*Z)
    if h >= 1:
        return "cap"
    d = p*(S*ta/(1-p*a)+R*tb/(1-p*b))-M

    def positive(e):
        if e > 0 and d >= 0:
            return True
        lo, hi = q*(1-P*min(A+B, 1)), Q*(1-p*h)
        return (g if d >= 0 else G)*d+(lo if e >= 0 else hi)*e > 0

    e = (S*L/(H*(zz*(1-h)+Q*(1-y))) +
         R*J/(I0*(zz*(1-h)+Q*(1-v)))-m)
    if positive(e):
        return "direct"
    if P*max(A, B) < 1 and Q*K/(2+K)*(A/(1-P*A)+B/(1-P*B)) <= 1:
        if positive(min(S/(H*(2+Q*(1-a))), R/(I0*(2+Q*(1-b))))-m):
            return "edge"
    return None


def cover():
    counts, depths = Counter(), Counter()
    stack = [(0, list(map(F, (1, 2, 0, 1, 0, 1, 0, 1))))]
    while stack:
        level, box = stack.pop()
        tag = classify(*box)
        if tag:
            counts[tag] += 1
            depths[level] += 1
            continue
        assert level < 56, box
        i = max(range(0, 8, 2), key=lambda j: box[j+1]-box[j])
        left, right = box.copy(), box.copy()
        left[i+1] = right[i] = (box[i]+box[i+1])/2
        stack.extend(((level+1, left), (level+1, right)))
    assert sum(F(n, 2**d) for d, n in depths.items()) == 1
    return dict(leaves=sum(depths.values()), maximum_depth=max(depths),
                certificate_counts=counts)


def controls():
    # k=1, Y=1, b=1/2. Test weakening just the moving denominator.
    q = F(23, 20)
    z = 3-q
    a, b, M = 1/z, F(1, 2), (q-1)/z
    tb = (1+(q-1)*b)/(3-z*b)
    Z = b/tb
    h = a+b-M*Z
    assert b < a < h < 1 and 0 < Z < 1

    def residual(last):
        return (a-M*Z)*q*(1-z*b)/((3-z*b)*(3-z*last-q*Z))-M

    assert residual(b) < 0 < residual(h)
    # For v=r^2 the sign of corner minus origin is that of 23-12v-27v^2.
    def poly(x):
        return 23-12*x*x-27*x**4

    assert poly(F(852708, 10**6)) > 0 > poly(F(852709, 10**6))
    return dict(weakened=str(residual(b)), retained=str(residual(h)),
                ratio_bracket=["0.852708", "0.852709"])


def main():
    n = 32
    boxes = [small(I(1+F(i, n), 1+F(i+1, n)), DELTA) for i in range(n)]
    assert all(r.k.h < -F(1, 100) and r.a.l > F(1, 125) for r in boxes)
    result = dict(controls=controls(), derivative_boxes=n, delta=str(DELTA),
                  k_upper="-1/100", a_b_lower="1/125", **cover())
    assert result["leaves"] == 65386 and result["maximum_depth"] == 38
    assert set(result["certificate_counts"]) == {
        "direct", "order", "derivative", "edge", "cap", "infeasible"}
    print(json.dumps(result, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
