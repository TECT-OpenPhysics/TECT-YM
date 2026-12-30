"""Internal scalar and algebraic controls, with no fitted inputs."""
from fractions import Fraction as F
from itertools import permutations, product
import json


class K:
    """a+b sqrt(73)."""

    def __init__(self, a, b=0):
        self.a, self.b = (a.a, a.b) if isinstance(a, K) else (F(a), F(b))

    def __add__(self, z):
        z = K(z)
        return K(self.a+z.a, self.b+z.b)

    __radd__ = __add__

    def __neg__(self):
        return K(-self.a, -self.b)

    def __sub__(self, z):
        return self + (-z)

    def __rsub__(self, z):
        return -self + z

    def __mul__(self, z):
        if isinstance(z, Poly):
            return NotImplemented
        z = K(z)
        return K(self.a*z.a+73*self.b*z.b, self.a*z.b+self.b*z.a)

    __rmul__ = __mul__

    def __truediv__(self, z):
        z = K(z)
        return self*K(z.a, -z.b)*F(1, z.a*z.a-73*z.b*z.b)

    def __rtruediv__(self, z):
        return K(z)/self

    def __eq__(self, z):
        z = K(z)
        return self.a == z.a and self.b == z.b

    def sign(self):
        a, b = self.a, self.b
        if not b or a*b >= 0:
            return (a+b > 0)-(a+b < 0)
        return 1 if (a > 0) == (a*a > 73*b*b) else -1

    def bounds(self, lo, hi):
        assert (self-F(lo)).sign() == (F(hi)-self).sign() == 1
        return [lo, hi]


class Poly(dict):
    """Two variables. Direct products over K, without interpolation."""

    def __add__(self, z):
        out = Poly(self)
        for term, v in z.items():
            out[term] = out.get(term, K(0))+v
        return out

    def __sub__(self, z):
        return self + z*(-1)

    def __mul__(self, z):
        if not isinstance(z, Poly):
            return Poly({ij: v*z for ij, v in self.items()})
        out = Poly()
        for (i, j), a in self.items():
            for (r, s), b in z.items():
                ij = i+r, j+s
                out[ij] = out.get(ij, K(0))+a*b
        return out

    __rmul__ = __mul__


def plane(q):
    # Homogeneous positive coordinates, dehomogenized at both complements.
    one = Poly({(0, 0): K(1)})
    a, b = (Poly({ij: K(1)}) for ij in [(1, 0), (0, 1)])
    r, s = one+a, one+b
    da, db = r*(3-q)+a*(q-1), s*(3-q)+b*(q-1)
    u, v = a*(3*r-a), b*(3*s-b)
    l = r*s*da*db
    y, z = u*s*db, v*r*da
    w = 3*l-(a*s+r*b)*da*db+(q-1)*u*v
    # Rank one with asymmetric factors. Same determinant, including seams.
    mat = [[(l-d) - (w-d*q if i == j else Poly())
            for j in range(3)] for i, d in enumerate([Poly(), y, z])]
    neg = Poly()
    for perm in permutations(range(3)):
        inversions = sum(a > b for i, a in enumerate(perm) for b in perm[i+1:])
        part = one
        for i, j in enumerate(perm):
            part = part*mat[i][j]
        neg = neg+part*((-1)**inversions)
    coeff = {(i-1, j-1): c for (i, j), c in neg.items() if c != 0}
    assert all(0 <= i <= 5 and 0 <= j <= 5 and c.sign() == 1
               for (i, j), c in coeff.items())
    missing = sorted(set(product(range(6), repeat=2))-set(coeff))
    assert missing == [(0, 0), (4, 5), (5, 4), (5, 5)]
    return len(coeff), missing


def contacts(q, g):
    p = q/3-1
    b, d = q*p/3, -q*p/9
    r = q*p*p/27-q*d/9
    s = -q*b/9+(q/9-2*q*q/27)*p
    assert 2*d == g
    assert 4*(3*r+s) == 4*q*q*(3-q)/81
    a = 24*r+q*g
    c = 4*(1-2*q/3)+q*g
    h, k = 1/g-g, 1/g+1
    assert k-h == q and h.sign() == (k*k-h*h).sign() == 1
    low = 4*(h-2/(2-q)+g)
    high = 4*((h+k)/2-2/(2-q)+g)
    assert high-low == 2*q
    # Remove coupling through the common direction at the seam.
    assert (g-2/(2-q)).sign() == -1
    assert (a-q*g).sign() > 0 and a-q*g != a
    return dict(origin_x=a.bounds(".32706", ".32707"),
                origin_yz=(4*(3*r+s)).bounds(".12197", ".12198"),
                seam_x=c.bounds("1.09496", "1.09497"),
                one_axis=low.bounds("15.81478", "15.81479"),
                equal=high.bounds("18.13079", "18.13080"))


def split(q, u):
    # Use the change of effective q, cancelling only after taking the difference.
    j = -F(7, 48)-u/12
    o = 12*u/16-7*u*u/24
    p = 10*u/16-7*u*u/24
    dq = (2*j-o+p-q*(j+p))/(1+u)
    val = -4*(4*q+21)*dq/27
    assert val == K(F(263457, 1728), -F(30563, 1728))
    # Suppress only the 12 and 10 temporal motion terms.
    omitted = (2*j-q*(j-7*u*u/24))/(1+u)
    assert omitted.sign() > 0 and dq.sign() < 0
    return val.bounds("1.34641986", "1.34641987")


def lifts():
    cases = ties = 0
    for n in (6, 8, 10):
        for delta in range(-24, 25):  # doubled displacement
            m = delta % (2*n)
            shortest = min(m, 2*n-m)
            reps = [u for u in set([shortest, -shortest]) if (u-delta) % (2*n) == 0]
            assert len(reps) == 1+(m == n)
            assert all((u-delta) % 2 == 0 for u in reps)
            for k in range(n):
                for u in reps:
                    assert ((k+n)*u-k*delta-n*(delta % 2)) % (2*n) == 0
                cases += 1
                ties += (len(reps) == 2)
            if abs(delta) <= 2:
                assert reps == [delta]
    return cases, ties


if __name__ == "__main__":
    u = (K(0, 1)-2)/9
    q = 2/(1+u)
    assert 2*q*q+21*q == 27
    assert 27*u*u+12*u == 23
    q.bounds("1.158", "1.159")
    print(json.dumps(dict(contact=contacts(q, q-1), split=split(q, u),
                          homogeneous=plane(q), phase=lifts(),
                          scope="Finite controls. No explicit coupling threshold."),
                     indent=2, sort_keys=True))
