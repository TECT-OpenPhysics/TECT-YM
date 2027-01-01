"""Finite spatial torus mixed response. Exact arithmetic, no sampled Wilson ensemble."""
from fractions import Fraction as F
from math import comb, factorial, isqrt
import json

if not __debug__:
    raise SystemExit("Use Python with assertions enabled")


def alpha(j, m):
    return 2*(-1)**(j-1)*F(comb(2*m, m-j), comb(2*m, m))


def weight_test(m):
    w = [alpha(j, m) for j in range(1, m+1)]
    assert sum(w) == 1 and sum(map(abs, w)) <= 2*m
    # A separate interpolation formula
    for j, a in enumerate(w, 1):
        x = F(1)
        for k in range(1, m+1):
            if j != k:
                x *= F(k*k, k*k-j*j)
        assert x == a
    powers = w.copy()
    for _ in range(1, m):
        powers = [j*j*a for j, a in enumerate(powers, 1)]
        assert sum(powers) == 0
    return len(w)


def pencil_test():
    # Synthetic Gram pencil. The third band line is hidden from the first
    # two probes. A positive low tail changes the quotient at finite n.
    for b in [F(1), F(1, 2**256)]:
        R = [b, b, b*F(129,128)]
        z = b*F(1, 512)
        def diag(i, n):
            return R[i]**n / 4 + z**n / 8
        for n in [1, 2, 14]:
            q = [diag(i,n+1)/diag(i,n) for i in range(3)]
            assert q[0] == q[1] < q[2] <= R[2]
            assert R[2]/max(q)-1 <= F(1,2)*(z/R[2])**n
            # In the mixed basis row i acts by a probe sum.
            p = (2, -1, 1)
            v = (p[0]+2*p[1], p[1]+p[2], p[2])
            assert v == (0, 0, 1)
            for w in [v, (1,1,1), (1,0,0), (1,1,0)]:
                c = lambda j: sum(x*x*diag(i,j) for i,x in enumerate(w))
                assert c(n+1)/c(n) <= max(q)
                assert (c(n+1)/c(n) == max(q)) == (w == v)
    # SU(2) free square law from the series of I_2/I_1 at t=1/8.
    # Square half-trace orthogonality removes the translation count.
    def series(j):
        s = F(1,16)**j / factorial(j+1)
        acc = s
        for k in range(1, 33):
            s /= 256*k*(j+1+k)
            acc += s
        return acc, acc+s/255
    a, c = series(0), series(1)
    bl, bh = (c[0]/a[1])**4, (c[1]/a[0])**4
    assert 0 < bl < bh < F(1,32)**4 and bh-bl < F(1,10**100)
    for n in (0, 1, 14):
        assert (bh**(n+1)/4)/(bh**n/4) == bh
    # Sign reversal at a boundary and unitary coordinate changes cannot
    # change a full pencil extremum. A single nonconjugated phase can vanish.
    assert sum((1,-1,1,-1)) == 0
    assert sum([1]*4) == 4


def coefficients():
    # Recover the restriction coefficients directly from the quadratic.
    for q in [F(i, 32) for i in range(32,65)]:
        b, c = [], []
        for i in (1,2):
            p = ((q-i)*3-(3-i)*q)/3
            second = ((q-i)*p-p*p)/3
            third = ((q-i)*second-2*p*second)/3
            b.append(second)
            c.append(third)
        assert c[1]-2*c[0] == q/3*(b[1]-2*b[0])
        assert 4*(b[1]-2*b[0]) == 8*q*(3-q)/27
    # Linearized value from the marked incidence terms.
    for u in [F(i,100) for i in (71,72,73,74,75)]:
        j = -F(7,48)-u/12
        l, w = 1+u, F(2)
        dl = j+F(10,16)*u-F(7,24)*u*u
        dw = 2*j-F(2,16)*u
        assert 27*l*l-21*l*w-2*w*w == 27*u*u+12*u-23
        assert 54*l*dl-21*(2*dl+l*dw)-8*dw == (322+634*u+1530*u*u-756*u**3)/48
    # Monotone bounds on u_c, sqrt(u_c), the time and mesh shifts.
    den = 10**22
    v = isqrt(73*den**2)
    u, U = [(F(i,den)-2)/9 for i in (v,v+1)]
    f = lambda y: 27*y*y+12*y-23
    assert f(u)<0<f(U)
    r = F(isqrt(int(u*den**2)),den)
    R = F(isqrt(int(U*den**2))+1,den)
    assert r*r <= u < U < R*R
    def time(a,b):
        return (322+634*a+1530*a*a-756*b**3)/48/(54*b+12)
    lo, hi = time(u,U)/(2*R), time(U,u)/(2*r)
    assert F('.3100857858945') < lo < hi < F('.3100857858946')
    # Machin's formula with two consecutive alternating partial sums.
    def at(x, n):
        return sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(n))
    pi = 16*at(F(1,5),20)-4*at(F(1,239),21)
    Pi = 16*at(F(1,5),21)-4*at(F(1,239),20)
    def mesh(a,b,z,pi):
        return 4*pi*pi*4*(1-b)*(2-2/(1+a))/(12*2*z*(4+F(32,27)/(1+a)**2))
    ml, mh = mesh(u,U,R,pi), mesh(U,u,r,Pi)
    assert F('.40319513') < ml < mh < F('.40319514')
    assert ml > hi and mh/4 < lo
    return [int(10**13*lo),int(10**13*hi)+1], [int(10**8*ml),int(10**8*mh)+1]


def budget():
    k = 62
    m = 3*k+16
    n = 64*m
    t = F(1, 2**k)
    assert 216*F(64,5)*F(4,3)**4 == F(131072,15)
    assert (F(131072,15)+F(1,16))*128/127 < 2**14
    assert F(1,4)-2**55*t*t > F(6,25)
    assert 3*8/F(3)/F(1,2)*25/6 < 128
    assert 2*F(28,223)*2/(1-2**17*t)<1
    assert (2**17*t)**16 <= (2**14*t)**14
    assert 2**17*t < 1
    assert 2*2**81*t*t < F(1,1000)
    assert F(1,64)*F(8,7)**2 < F(1,30)
    assert 16*4*32*16**2 <= 2**20
    assert F(22,7)/32 < F(1,8)
    assert 2*m*2**20*F(1,4)**m*F(4,3) <= t**4/2
    assert 4*(32*m*F(n,6)**4+1)*512*132 <= 2**13*m*n**4
    assert 2**(13+14*14)*m*n**4*t**6 < F(1,2)
    assert ((m+3)/F(m))**5 < 4
    assert F(1,100) > t**4
    assert (2**90+1)*t**2 < F(1,10**9)
    # Stencil evaluated on a mixed quartic, unrelated one-axis parts cancel.
    for h in [F(1,32), F(1,64)]:
        f = lambda y,z: 7+2*y*y-4*z*z+y*y*z*z
        delta = f(h,h)-f(h,0)-f(0,h)+f(0,0)
        assert 16*delta/h**4 == 4*4 and 4*delta/h**4 != 4*4
    assert [alpha(i,2) for i in [1,2]] == [F(4,3),-F(1,3)]
    return dict(k=k, radii=weight_test(m), even_side=n, times=[14,15])


def main():
    pencil_test()
    a,b = coefficients()
    assert weight_test(2) == 2
    print(json.dumps(dict(time_shift_e13=a, single_radius_bias_e8=b,
                          sufficient_example=budget(), scope="Analytic input checks, exact stencils and spectral controls. No interacting ensemble sampled."),indent=2,sort_keys=True))


if __name__ == "__main__":
    main()
