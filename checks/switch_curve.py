"""Exact algebra, sign and error controls for the thermodynamic switch."""
from fractions import Fraction as F
from math import factorial, comb, isqrt
import json


def sqrt_box(z, digits=22):
    m = 10**digits
    lo = F(isqrt(z.numerator*m*m//z.denominator), m)
    hi = lo+F(1, m)
    assert lo*lo <= z < hi*hi
    return lo, hi


def inside(pair, low, high):
    assert F(low) < pair[0] <= pair[1] < F(high)
    return [low, high]


def root_test():
    vl, vh = sqrt_box(F(73))
    ul, uh = (vl-2)/9, (vh-2)/9
    rl, rh = sqrt_box(ul)[0], sqrt_box(uh)[1]
    bl, bh = (28324-1259*vh)/648, (28324-1259*vl)/648
    dl, dh = bl/(6*vh), bh/(6*vl)
    kl, kh = dl/(2*rh), dh/(2*rl)
    # Independent consistency with the earlier unscaled height difference.
    gap = 4*bl/(27*(1+uh)**2), 4*bh/(27*(1+ul)**2)
    earlier = (263457-30563*vh)/1728, (263457-30563*vl)/1728
    assert max(gap[0], earlier[0]) <= min(gap[1], earlier[1])
    assert F('.71') < ul < uh < F('.75')
    assert F('.84') < rl < rh < F('.87')
    assert 0 < dl < dh < 1 and dl > kh
    assert ul-dh*F(1, 2**124) > F('.71')
    assert F('.31008')+F(1, 2**23) < kl < kh < F('.31009')-F(1, 2**23)
    return dict(r0=inside((rl, rh), '.85270834829823', '.85270834829824'),
                squared_shift=inside((dl, dh), '.5288254766417', '.5288254766418'),
                ratio_shift=inside((kl, kh), '.3100857858945', '.3100857858946'),
                old_gap=inside(gap, '1.34641986', '1.34641987'))


def numerator(u, x):
    a = 1+(-F(7, 48)-u/12)*x
    b = u+(12*u/16-7*u*u/24)*x
    c = u+(10*u/16-7*u*u/24)*x
    l, w = a+c, 2*a-b+c
    return 2*w*(3*l-w)-27*l*(w-l)


def base(u):
    return 27*u*u+12*u-23


def linear(u):
    return (322+634*u+1530*u*u-756*u**3)/48


def polynomial():
    # At most degree four in u and two in x.
    for i in range(5):
        u = F(i, 4)
        a, b = (-7+26*u-14*u*u)/48, -7*(1+u)/24
        for j in range(3):
            x = F(j, 8)
            assert numerator(u, x) == (base(u)+linear(u)*x +
                                        (27*a*a-21*a*b-2*b*b)*x*x)
    # Recover the radical by reduction using u^2=(23-12u)/27.
    coeff = [F(n, 48) for n in (322, 634, 1530, -756)]
    for deg in (3, 2):
        coeff[deg-2] += coeff[deg]*23/27
        coeff[deg-1] -= coeff[deg]*12/27
    assert coeff[0]-2*coeff[1]/9 == F(28324, 648)
    assert coeff[1]/9 == -F(1259, 648)


def tail(freq):
    cost = 1024*F(28, 223)*(2**17*freq)**10*F(1, 2**124)
    for i in range(2, 6):
        j = 2*i-2
        a = sum(12**k*factorial(k)*comb(i-1, k) for k in range(i))
        b = 0 if i == 2 else (i+3)*13**(i-3)*factorial(i+2)//120+10*(i == 5)
        cost += (512*F(32, 100)*F(4, 3)*(j+2)*4**(8-j)*freq**j *
                 (a*(8*i)**j+b*(8*j)**j))
    return cost


def budgets():
    lo, hi = F('.71'), F('.75')
    x = F(1, 2**124)
    assert tail(F(1)) < 2**76 and tail(F(6, 5)**3) < 2**82
    assert (2**17*F(6, 5)**3)**2*x < F(1, 4)
    assert (7+26+14)/F(48) < 1 and F(14, 24) < 1
    assert 1+lo-F(1, 100)-x > F('1.69')
    assert 1+hi+F(1, 100)+x < F('1.77')
    assert 2-x > F('1.99') and 2+x < F('2.01')
    assert 4*(F('1.99')-F('1.77')) > F(4, 5)
    assert 4*(2*F('1.69')-F('2.01')) > F(4, 5)
    assert 3*(F(2, 60)+F(1, 60)**2)+F(2, 32) < F(1, 5)
    assert 2**82*x*x < F(1, 1000)
    assert 27*F('1.77')/4*(2*32**2*2**82+4*2**76)+50 < 2**98
    # Cauchy in u on a radius 1/100 around the entire real interval.
    assert 100*2**98 < 2**105
    assert (322+634+1530+756)/F(48) < 70
    assert (634+3060+2268)/F(48) < 125
    assert base(lo) < -F(4, 5) and base(hi) > 1
    assert 70*x+2**98*x*x < F(1, 10)
    assert 12+54*lo-125*x-2**105*x*x > 50
    assert 12+54*hi+125*x+2**105*x*x < 53
    assert 27+125+2**98 < 32*2**94
    assert (2**94+1)/F('1.6') < 2**94
    assert 2**94*x < F(1, 2**23)
    # Check the limiting slopes uniformly on the whole ratio window.
    low, high = 2/(1+hi), 2/(1+lo)
    assert F('1.14') < low and high < F('1.17')
    assert 4*low*low*(3-high)/81 > F('.11')
    assert 4*(1-2*high/3)+low*(low-1) > 1
    assert 4*(1/(high-1)-2/(2-high)) > 13
    pmin = 1-high/3
    assert 24*low*pmin*(3-2*high)/81+2*low**2*pmin/9 > F('.29')
    return dict(u_window=[str(lo), str(hi)], contact_derivative=[50, 53],
                contact_error_power=98, root_error_power=94,
                contact_time_cap="2^-62", global_time_cap="existential")


if __name__ == "__main__":
    polynomial()
    print(json.dumps(dict(root_test(), **budgets()), indent=2, sort_keys=True))
