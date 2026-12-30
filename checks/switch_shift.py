"""First splitting along the exact switch. Pure rational checks."""
from fractions import Fraction as F
from itertools import combinations, permutations
from math import factorial, comb, prod
import json

if not __debug__:
    raise RuntimeError("Use ordinary Python with assertions")


def weights():
    # Keep the coefficient of v=k^2 in the symmetric cut formulas.
    # An outer singlet contributes 1/6, a middle singlet contributes 1/4.
    def cube(last):
        total = F(0)
        for word in permutations(sorted(set(range(6))-{0, last})):
            for n in range(1, 4):
                prefix = (0,)+word[:n]
                pairs = sum(i//2 != j//2 for i, j in combinations(prefix, 2))
                edges = 4*len(prefix)-2*pairs
                assert edges in (6, 8)
                if edges == 6:
                    total += F(1, 4) if n == 2 else F(1, 6)
        return total

    singlet = F(1, 4)
    # First and last pair slots of the four three-trace middles.
    def third(mask):
        present = {i for i in (1, 2, 4) if mask == 8 or mask & i}
        slope = -len(present)*singlet/2
        for left in (1, 2):
            for right in (1, 4):
                slope += ((left in present)+(right in present))*singlet/4
                if mask == 7:
                    slope += singlet**2/4
        return slope

    t = [third(i) for i in range(9)]
    chain = t[6]-t[2]-t[4]+t[0]
    corner = t[7]-t[3]-t[5]+t[1]
    repeat = 2*(F(1, 3)*F(3, 4)*F(3, 2)/2-2*singlet/3)
    neighbor = 16*(repeat+18*(t[3]-t[1])+2*(t[8]-t[1])
                   -24*(t[2]-t[0])-2*chain-singlet/2)
    assert (chain, corner, repeat) == (0, F(1, 16), F(1, 24))
    o, a = cube(1), cube(2)
    assert (o, a, neighbor) == (12, 8, -F(4, 3))
    return neighbor, o, a+32*(corner-chain), 16*chain


class Field:
    """x + y sqrt(73)."""
    def __init__(self, x=0, y=0):
        self.x, self.y = F(x), F(y)

    def __add__(self, other):
        b = lift(other)
        return Field(self.x+b.x, self.y+b.y)

    __radd__ = __add__

    def __neg__(self):
        return Field(-self.x, -self.y)

    def __sub__(self, b):
        return self+-lift(b)

    def __rsub__(self, b):
        return -self+b

    def __mul__(self, other):
        b = lift(other)
        return Field(self.x*b.x+73*self.y*b.y, self.x*b.y+self.y*b.x)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = lift(other)
        norm = b.x*b.x-73*b.y*b.y
        return self*Field(b.x/norm, -b.y/norm)

    def __rtruediv__(self, b):
        return lift(b)/self

    def __eq__(self, b):
        a = self-b
        return a.x == a.y == 0

    def pair(self):
        return [str(self.x), str(self.y)]

    def inside(self, lo, hi):
        v = F(854400374531753, 10**14)
        w = v+F(1, 10**14)
        assert v*v < 73 < w*w
        return all(F(lo) < self.x+self.y*s < F(hi) for s in (v, w))


def lift(x):
    return x if isinstance(x, Field) else Field(x)


def split():
    b, o, p, m = weights()
    assert (p, m) == (10, 0)
    u = (Field(0, 1)-2)/9
    L, q = 1+u, 2/(1+u)
    assert u.inside(".726", ".728") and q.inside("1.15", "1.16")
    assert 27*u*u+12*u-23 == 0 and 2*q*q+21*q-27 == 0
    # Series of I2/I1 and I3/I1 after factoring leading powers.
    k2 = 2*(F(1, 12)-F(1, 8))
    clock = k2+F(1, 16)+F(3, 24)-F(4, 16)
    assert clock == -F(7, 48)
    m2, m4 = F(1, 4), F(2, 16)
    variance = 4*12*(m4/factorial(4)-m2**2/8)
    cube = (2*3+4)*(m4/(6*m2)-m2/2)
    assert (variance, cube, cube-variance) == (-F(1, 8), -F(5, 12), -F(7, 24))
    a = clock+b*u/16
    common = (cube-variance)*u*u
    B, C = o*u/16+common, p*u/16+common

    def coefficient(j, opp, adj):
        slope = (2*j-opp+adj-q*(j+adj))/L
        return (4-8*(3-2*q)/27)*slope

    D = coefficient(a, B, C)
    seam = 4*(a-B-(q-1)*clock)/L
    origin = F(8, 27)*((3-2*q)*(2*a-B+C)+q*q*(a+C)
                        -q*(3-q)*clock)/L
    assert D == seam-origin
    assert D == Field(-F(29273, 192), F(30563, 1728))
    assert D.inside("-1.3465", "-1.3464")
    assert seam.inside("-1.3306", "-1.3305")
    assert origin.inside(".0158", ".0159")
    missed = coefficient(a, common, common)
    assert missed.inside(".01", ".011")
    assert coefficient(a, B+variance*u*u, C+variance*u*u) != D
    return dict(field="constant and sqrt(73) coefficients", seam=seam.pair(),
                origin=origin.pair(), difference=D.pair(), omitted_motion=missed.pair(),
                cuts=list(map(str, (b, o, p, m))), cube_log=str(cube-variance))


def remainder():
    # Normalize by s^2 t^2/256. Bound discarded logs in units of t^4.
    tmax = F(1, 2**61)
    smax = F(1, 2**62)
    f = F(13, 10)**3
    assert (F(17, 16) <= (F(13, 10)-F(1, 4))**2)
    assert sum(F(26, 100)**i/i for i in range(1, 5))+F(26, 100)**5/(5*(1-F(26, 100))) < F(31, 100)
    def count(j):
        r = j//2+1
        return (sum(12**(h-1)*factorial(h-1)*comb(r-1, h-1)
                    for h in range(1, r+1))
                +(r+3)*prod(13*(6+i) for i in range(r-3))+10*(j == 8))
    assert [count(j) for j in (4, 6, 8)] == [319, 11815, 597707]
    # 49^(j+1) alone also suffices for j=2.
    cost = {}
    for j in (2, 4, 6, 8):
        history = count(j) if j >= 4 else 49**3
        cost[j] = 2*256*F(31, 100)*(j+2)*history*(8*j*f)**j*4**(8-j)*2
    assert 2**17*f*smax < F(1, 2) and 4*tmax < F(1, 2)
    cost[10] = 2*256*F(28, 223)*(2**17*f)**10*2*smax**2
    assert sum(cost.values()) < 2**89
    # Bessel denominator. On |t|=1/4, |I_j/(t/2)^j*j! -1| <= 1/63.
    k = F(1, 16)*F(64, 62)
    j = F(1, 384)*F(64, 62)
    assert 16*(k*k+3*k*k*j+4*k**4)/(1-k*k)*16 < 4
    assert 4*4**4*2 < 2**12
    # The two exact rational model responses on |x|=1/64.
    low, high = 1-F(2, 64), 2+F(2, 64)
    M = (2+F(4, 64))/low
    assert M < 3
    assert 4*high*(M+1)/low < 64 and F(8, 27)*high*M*(3+M)/low < 64
    assert 2*64*64**2 < 2**20
    # Hermitian seam sign test and simple projection on the mixed disk.
    assert F(8, 100)+2**89*tmax**4 < F(1, 10)
    assert (1+F(1, 31))**2 >= F(17, 16)
    assert 3*(2*F(1, 31)+F(1, 31)**2)+F(2, 16) < F(1, 3)
    assert 2**89*tmax**4 < F(1, 1000)
    assert 2*16**2*2**89+64*2**12+2**20 < 2**100
    assert 2**101*tmax**2 < F(1, 1000)
    return dict(log_tail_exponent=89, each_error_exponent=100,
                gap_error_exponent=101, spatial_max="2^-62",
                time_upper="2^-61", count=[count(i) for i in (4, 6, 8)])


if __name__ == "__main__":
    print(json.dumps(dict(**split(), **remainder()), sort_keys=True, indent=2))
