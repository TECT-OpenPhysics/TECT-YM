"""Exact scalar tests for the thermodynamic Wilson switch audit."""
from fractions import Fraction as F
from math import comb, factorial
import json


class Quad:
    """a + b sqrt(73)."""
    def __init__(self, a, b=0):
        self.a, self.b = F(a), F(b)

    def __add__(self, y):
        y = quad(y)
        return Quad(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return y + (-self)

    def __mul__(self, y):
        y = quad(y)
        return Quad(self.a*y.a+73*self.b*y.b, self.a*y.b+self.b*y.a)

    __rmul__ = __mul__

    def __truediv__(self, y):
        y = quad(y)
        d = y.a*y.a-73*y.b*y.b
        return self*Quad(y.a/d, -y.b/d)

    def __rtruediv__(self, y):
        return quad(y)/self

    def __eq__(self, y):
        y = quad(y)
        return self.a == y.a and self.b == y.b

    def positive(self):
        a, b = self.a, self.b
        if b == 0:
            return a > 0
        if b < 0:
            return a > 0 and a*a > 73*b*b
        return a >= 0 or 73*b*b > a*a


def quad(y):
    return y if isinstance(y, Quad) else Quad(y)


def bracket(y, root=False, digits=15):
    # Bisection with exact signs, including the final rounding interval.
    scale = 10**digits
    lo, hi = -10*scale, 10*scale
    if root:
        assert y.positive()
        lo = 0
    p = 2 if root else 1
    while hi-lo > 1:
        m = (lo+hi)//2
        if (y-F(m, scale)**p).positive():
            lo = m
        else:
            hi = m
    assert (y-F(lo, scale)**p).positive() and (F(hi, scale)**p-y).positive()
    return [str(F(i, scale)) for i in (lo, hi)]


def contacts(u, du, dx, opposite=12, perpendicular=10, freeze=False):
    # Directional derivative through each compressed eigenvalue recurrence.
    j = (-F(7, 48)-u/12)*dx
    o = du+(opposite*u/16-7*u*u/24)*dx
    a = du+(perpendicular*u/16-7*u*u/24)*dx
    l, w = 1+u, 2
    dl, dw = j+a, 2*j-o+a
    dd = du if freeze else du-F(7, 48)*dx

    def expand(i):
        p, h = i*(F(w, 3)-l), i*(dw/3-dl)
        b = p*(w-i*l-p)/(3*l)
        k = (h*(w-i*l-p)+p*(dw-i*dl-h)-3*b*dl)/(3*l)
        return b, k

    b, db = expand(1)
    c, dc = expand(2)
    origin = 4*(c-2*b)/l
    seam = 4*(w-2*l-2*l+3*l)/l
    ds = 4*(dw-2*dl-2*dl+3*dl)
    assert ds == 4*(j-o)
    return origin, seam, (4*(dc-2*db)-origin*dd)/l, (ds-seam*dd)/l


def derivative(u):
    return (8*(1+u)+16*(1-3*u)/27)/((1+u)*(1+u)*(1+u))


def test_contacts():
    v = Quad(0, 1)
    u = (v-2)/9
    assert (u-F('.72')).positive() and (F('.73')-u).positive()
    h, seam, a, b = contacts(u, 0, 1)
    assert h == seam and h.positive()
    assert a == (68675-8037*v)/432 and b == (11243-1585*v)/1728
    _, _, p, s = contacts(u, 1, 0)
    delta, slope = a-b, p-s
    assert slope == derivative(u)
    assert delta == (263457-30563*v)/1728
    shift = delta/slope
    assert shift == (28324-1259*v)/(3888*v)
    assert (shift-F('.5288254766417')).positive() and (F('.5288254766418')-shift).positive()
    assert contacts(u, -shift, 1)[2] == contacts(u, -shift, 1)[3]
    k2 = shift*shift/(4*u)
    assert (k2-F('.3100857858945')**2).positive()
    assert (F('.3100857858946')**2-k2).positive()
    assert (u-F('.85270834829823')**2).positive() and (F('.85270834829824')**2-u).positive()
    assert (shift*shift-k2).positive()  # confusing u and r fails
    jump2 = 4*u*slope*slope
    assert (jump2-F('4.342088316272')**2).positive()
    assert (F('4.342088316273')**2-jump2).positive()
    _, _, fa, fb = contacts(u, 0, 1, freeze=True)
    assert fa != a and fb != b and fa-fb == delta
    _, _, ma, mb = contacts(u, 0, 1, 0, 0)
    assert (mb-ma).positive()
    wrong_seam = 4*((1+u)-2*(1+u)-2*(1+u)+3*(1+u))/(1+u)
    assert wrong_seam == 0 and wrong_seam != h
    # Cross-check the previous scaling only after computing the two heights.
    for n in range(5):
        z = F(71+n, 100)
        l = 1+z
        A = -F(7, 48)-z/12+10*z/16-7*z*z/24
        o, m, da, db = contacts(z, 0, 1)
        assert contacts(z, 1, 0)[2]-contacts(z, 1, 0)[3] == derivative(z)
        assert 27*l*l*(o-m)/4 == 27*z*z+12*z-23
        assert 27*(l*l*(da-db)+l*(A-F(7, 48))*(o-m))/4 == (
            322+634*z+1530*z*z-756*z**3)/48
    return dict(rc=bracket(u, True), kappa=bracket(k2, True), u_shift=bracket(shift),
                origin_x=bracket(a), seam_x=bracket(b), excess_x=bracket(delta),
                excess_u=bracket(slope), limiting_jump=bracket(jump2, True),
                omitted_paths_x=bracket(ma-mb), frozen_difference_unchanged=True)


def tail(f):
    # Spatial order 2i-2. Grow the counts recursively.
    total = F(0)
    a, b = 1, 0
    for i in range(2, 6):
        a = 1+12*(i-1)*a
        assert a == sum(12**j*factorial(j)*comb(i-1, j) for j in range(i))
        if i == 3:
            b = 6
        elif i > 3:
            b *= 13*(i+3)
        n = 2*i-2
        count = a*(8*i)**n+(b+10*(i == 5))*(8*n)**n
        total += 2*i*4**(8-n)*f**n*F('.76')**(i-2)*count
    return 512*F('.32')*F(4, 3)*total+1024*F(28, 223)*(2**17*f)**10/2**124


def budgets():
    x = F(1, 2**124)
    f = F(6, 5)**3
    assert (F(6, 5)**2-1)**2 > 4*F(6, 5)**2/30
    assert (2**17*f)**2*x < F(1, 4)
    assert tail(1) < 2**74 and tail(f) < 2**81
    assert 1-F('.983')**2 > F(1, 30)
    assert 3*(2*F('.017')+F('.017')**2)+F(2, 30) < F('.2')
    assert F('1.5')/(F('1.5')-F('.201')) < F(6, 5)
    assert 2**81*x*x < F('.001')
    assert 4*(F('1.99')-F('1.77')) > F('.8')
    assert 4*(2*F('1.69')-F('2.01')) > F('.8')
    assert F('1.70')-F(1, 64) > F('1.65') and F('1.76')+F(1, 64) < F('1.8')
    assert 8*F('2.1')*(3*F('1.8')+F('2.1'))/(27*F('1.65')**2) < 32
    assert 4*(F('2.1')+F('1.8'))/F('1.65') < 32
    assert F('1.70')-x-2**12*x*x > F('1.6')
    other = 32*2**12+2*32*64**2
    error = (F(6, 5)*30**2*2**81+4*2**74)/F('1.6')+2*other
    assert error < 2**91 and 100*2**91 < 2**98
    assert 27*F('1.8')/4*(F(6, 5)*30**2*2**81+4*2**74)+50 < 2**98
    assert 100*2**98 < 2**105
    assert 12+54*F('.71')-125*x-2**105*x*x > 50
    assert 12+54*F('.75')+125*x+2**105*x*x < 53
    assert (634+3060+2268)/F(48) < 125
    lo, hi = F('.71'), F('.75')
    for u, sign in ((lo, -1), (hi, 1)):
        a, b = contacts(u, 0, 1)[:2]
        assert (a-b)*sign > F('.03') > 4096*x+2**91*x*x
    dev = 409600*x+2**98*x*x
    assert 2 < (8*(1+lo)+16*(1-3*hi)/27)/(1+hi)**3-dev
    assert (8*(1+hi)+16*(1-3*lo)/27)/(1+lo)**3+dev < 3
    assert 8+F(48, 27)+3*15 < 100
    assert (50+409600+2**91)/2+1 < F(3, 2)*2**90
    assert 2**90*x < F('0.000004')
    assert F('.3100857858945')-2**90*x > F('.31008')
    assert F('.3100857858946')+2**90*x < F('.31009')
    assert (1+2**90*x)*x < 2*x and 4*(200*x+dev)+12*x < F('0.000001')
    return dict(contact_cap="2^-62", global_cap="existential",
                operator_powers=[74, 81], direct_error_power=91,
                derivative_error_power=98, ratio_error_power=90,
                direct_slope=[2, 3], scaled_slope=[50, 53], jump=["4.3", "4.4"])


def neighborhoods():
    lo, hi = F('1.14'), F('1.17')
    assert lo < 2/F('1.75') and 2/F('1.71') < hi
    # -b = 2q(3-q)/27 from the single-angle quadratic.
    lower = 2*lo*(3-hi)/27
    assert lower*(12-5*hi)/3 > F('.29') and 2*lo*lower/3 > F('.11')
    assert 4*(1-2*hi/3)+lo*(lo-1) > 1
    C, L = F(29, 5), F(28, 5)
    assert 1-C*(hi-1) >= F(7, 500) and C-(hi-1) > L
    assert 2/(2-hi) < F('2.45')
    assert 4*(L-F('2.45')) > 12
    return dict(seam_vector_constant=str(C), seam_gain=str(L),
                origin_slopes_lower=["0.29", "0.11", "0.11"])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    print(json.dumps(dict(**test_contacts(), **budgets(), **neighborhoods()),
                     indent=2, sort_keys=True))
