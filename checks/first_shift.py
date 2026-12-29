"""Exact interval checks for the first correction to the normalized saving."""
from fractions import Fraction as F
from itertools import product
import json


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = F(lo)
        self.hi = F(lo if hi is None else hi)
        assert self.lo <= self.hi

    def __add__(self, v):
        if isinstance(v, Interval):
            return Interval(self.lo+v.lo, self.hi+v.hi)
        return Interval(self.lo+v, self.hi+v)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, v):
        return self+(-v)

    def __rsub__(self, v):
        return -self+v

    def __mul__(self, v):
        if isinstance(v, Interval):
            t = (self.lo*v.lo, self.lo*v.hi, self.hi*v.lo, self.hi*v.hi)
        else:
            t = (self.lo*v, self.hi*v)
        return Interval(min(t), max(t))

    __rmul__ = __mul__

    def __truediv__(self, v):
        if isinstance(v, Interval):
            assert v.lo > 0
            return self*Interval(1/v.hi, 1/v.lo)
        return self*F(1, v)

    def __pow__(self, n):
        assert n >= 0
        return self if n == 1 else Interval(1) if not n else self*(self**(n-1))


def clock(v, j, h, a):
    # a is the normalized adjoint multiplier j^4/v^2, h is I4/I2.
    def H(z):
        return (1+z)/(2*(1-z))
    s, l, k, D = H(v), H(v*j), H(v*v), H(a)
    L = s-l
    M = (s+3*l)/4
    u = M-k
    e = (s*s+3*l*l)/4-k*k
    W = ((s/4+l/12)*D + (s/4+l/12)**2*3)*H(j**3)
    W += (D*l+l*l)*2*H(j**3*h)/3
    W0 = (D*k+k*k)*H(j**4)
    two = 2*(W-W0-2*u/3)

    # Subtract the background depending only on the end incidence.
    def tri(mask):
        S = [i for i in range(3) if (1 << i) & mask]
        n = len(S)
        ans = 0
        for bits in product((0, 1), repeat=n):
            count = sum(bits)
            mass = F((6, 3, 0, 1)[count], 16) if n == 3 else F(3**(n-count), 4**n)
            t = [k, k, k]
            for i, b in zip(S, bits):
                t[i] = s if b else l
            x, y, z = [a0-F(1, 2) for a0 in t]
            mid = H(v**(4-n)*j**(n-count))-F(1, 2)
            ans += mass*((x+y)*(x+z)/2+mid*(1+x+y)*(1+x+z))
        return ans

    x = l-F(1, 2)
    star = (4*x*x+2*x*L+7*L*L/16)/2
    star += (2*l*l+2*l*L+7*L*L/16)*(H(v**3)-F(1, 2))
    star += 2*l*l*(H(v**3*h)-F(1, 2))
    T = [tri(i) for i in range(8)]
    chain = T[6]-2*T[2]+T[0]
    corner = T[7]-2*T[3]+T[1]
    b = two + 22*(T[3]-T[1])-24*(T[2]-T[0])+2*(star-2*T[3]+T[1]-chain)
    b -= (D*D-F(1, 4))*u+D*e+24*e*u
    m = 16*(chain-u*e)
    Po = (1+v)**4*(1+8*v+v*v)/(1-v*v)**3
    Pa = (1+8*v+26*v**2+36*v**3+26*v**4+8*v**5+v**6)/(1-v*v)**3
    P = Pa+32*(corner-chain)
    return 16*b+Po/2+3*P/2+120*m-1, 16*b, m, Po, P, T[1]-T[0]+u/2-(k*k-F(1, 4))*u-k*e


def uncentered(v, j, h, a):
    # a is the normalized adjoint multiplier j^4/v^2, h is I4/I2.
    def H(z):
        return (1+z)/(2*(1-z))
    s, l, k, D = H(v), H(v*j), H(v*v), H(a)
    L = s-l
    M = (s+3*l)/4
    u = M-k
    e = (s*s+3*l*l)/4-k*k
    W = ((s/4+l/12)*D + (s/4+l/12)**2*3)*H(j**3)
    W += (D*l+l*l)*2*H(j**3*h)/3
    W0 = (D*k+k*k)*H(j**4)
    two = 2*(W-W0-2*u/3)

    def tri(mask):
        S = [i for i in range(3) if (1 << i) & mask]
        n = len(S)
        ans = 0
        for bits in product((0, 1), repeat=n):
            count = sum(bits)
            mass = F((6, 3, 0, 1)[count], 16) if n == 3 else F(3**(n-count), 4**n)
            t = [k, k, k]
            for i, b in zip(S, bits):
                t[i] = s if b else l
            ans += mass*(H(v**(4-n)*j**(n-count))*(t[0]+t[1])*(t[0]+t[2])
                         +(k-sum(t))/2)
        return ans

    star = (2*l*l+2*l*L+7*L*L/16)*H(v**3)+2*l*l*H(v**3*h)+(k-3*M)/2
    T = [tri(i) for i in range(8)]
    chain = T[6]-2*T[2]+T[0]
    corner = T[7]-2*T[3]+T[1]
    b = two + 22*(T[3]-T[1])-24*(T[2]-T[0])+2*(star-2*T[3]+T[1]-chain)
    b -= (D*D-F(1, 4))*u+D*e+24*e*u
    m = 16*(chain-u*e)
    Po = (1+v)**4*(1+8*v+v*v)/(1-v*v)**3
    Pa = (1+8*v+26*v**2+36*v**3+26*v**4+8*v**5+v**6)/(1-v*v)**3
    P = Pa+32*(corner-chain)
    return 16*b+Po/2+3*P/2+120*m-1, 16*b, m, Po, P, T[1]-T[0]-(k*k-F(1, 4))*u-k*e



def boxes(n, m):
    vals = []
    for i, l in product(range(n), range(m)):
        v = Interval(F(i, 9*n), F(i+1, 9*n))
        r = Interval(F(l, m), F(l+1, m))
        t = clock(v, r*v, Interval(0, 1), v*v*r**4)
        vals.append(t)
    return [(min(row[i].lo for row in vals), max(row[i].hi for row in vals))
            for i in range(5)]

def haar():
    # Fix the common quaternion to (1,0,0,0) by rotation in all
    # invariant inner products. Integrate three independent staples.
    from math import prod
    a, b, c = (4*i for i in range(3))

    def moment(monomial):
        num = den = 1
        for base in (a, b, c):
            exps = [monomial.count(base+i) for i in range(4)]
            if any(e % 2 for e in exps):
                return F(0)
            num *= prod(r for e in exps for r in range(1, e, 2))
            den *= prod(range(4, 4+sum(exps), 2))
        return F(num, den)

    def dotpoly(x, y, z):
        return [(2, (x+i, y+i, z)) for i in range(4)]

    def inner(left, right):
        return sum(x*y*moment(u+w) for x, u in left for y, w in right)

    U = [dotpoly(a, b, c), dotpoly(a, c, b), dotpoly(b, c, a)]
    T = [(8, (a, b, c))]
    assert inner(T, T) == 1
    for i in range(3):
        assert inner(U[i], T) == F(1, 4)
        for l in range(3):
            assert inner(U[i], U[l]) == (F(1, 4) if i == l else F(1, 16))
    assert inner(U[0]+U[1], U[0]+U[2]) == F(7, 16)
    T1 = [(F(2, 3)*r, m) for p in U for r, m in p]
    assert inner(T1, T1) == inner(T1, T) == F(1, 2)
    V = [(8, (a, a, b)), (-2, (b,))]
    W = dotpoly(a, b, a)+[(-F(1, 2), (b,))]
    assert inner(V, V) == 1 and inner(W, W) == F(3, 16)
    assert inner(V, W) == F(1, 4) and F(4, 3)**2*inner(W, W) == F(1, 3)
    assert inner([(16, (a, a, a, b))], [(1, (a+i, b+i)) for i in range(4)]) == F(1, 2)


def check():
    assert __debug__
    haar()
    # Check the incidence correction and the two common neighbors
    # of each kind directly, including both period parities.
    counts = []
    for N in (6, 7, 8):
        def step(p, i):
            return tuple((x+(i == l)) % N for l, x in enumerate(p))

        faces = {}
        for p in product(range(N), repeat=3):
            for i, j in ((0, 1), (1, 2), (2, 0)):
                faces[p, i, j] = {(p, i), (p, j), (step(p, i), j), (step(p, j), i)}
        f = next(iter(faces))
        adj = {g for g in faces if g != f and faces[g] & faces[f]}
        assert len(adj) == 12
        for g in adj:
            same = sum(bool(faces[f] & faces[g] & faces[l]) for l in adj-{g})
            total = sum(bool(faces[g] & faces[l]) for l in adj-{g})
            assert same == 2 and total-same == 2*(g[1:] != f[1:])
        counts.append(len(adj))
    sample = 0
    for v, r, h in product((F(0), F(1, 81), F(1, 9)), repeat=3):
        args = v, v*9*r, h*9, v*v*(9*r)**4
        vals = clock(*args)
        assert vals == uncentered(*args) and vals[-1] == 0
        if not v:
            assert vals == (1, 0, 0, 1, 1, 0)
        sample += 1
    p = F(16, 27)
    assert 2*12*p+2*F(16, 3)**2 == 120*p
    assert 4*F(2, 27) == p/2 and 4*F(6, 27) == 3*p/2
    bounds = boxes(64, 8)
    def inside(i, a, b, closed=False):
        lo, hi = bounds[i]
        assert (F(a) <= lo if closed else F(a) < lo) and hi < F(b)
    inside(0, '0.98', 6)
    inside(1, '-0.44', '0.44')
    inside(2, '-0.01', '0.01')
    inside(3, 1, '3.01', True)
    inside(4, '-2.7', '2.7')
    assert F('.44')*13+F('3.01')*3+F('2.7')*9+F('.01')*169 < 4*11
    assert F('0.03')+F(11, 64) < F('0.33')
    q = 18000*F('1.1')**9/2**62
    C = F('.9')*64*18000**6*F('1.1')**54/2**124/(1-q)
    eta = F('2.35e-20')
    assert F(600, 256)*F('1e-10')**2 < eta
    assert q < F('1e-13') and C < F('1.59e-8')
    budget = 18*128**2*C+8*128**2*64**2*eta
    assert 18*128**2*C < F('.005') and 8*128**2*64**2 < 540000000
    assert p*F('.98')-budget > F('.57')*(1+eta)
    assert p*6+budget < F('3.6')
    assert p/256 == F(1, 432)

    def outward(pair):
        a, b = pair
        return [a*1000000//1, -((-b)*1000000//1)]
    return dict(haar_moments=True, neighbor_counts=counts, exact_comparisons=sample,
                boxes=64*8, scale=1000000,
                enclosures=dict(zip(('F', '16b', 'm', 'Po', 'P'), map(outward, bounds))),
                tail_over_eta_less_than='0.005 + 540000000 eta',
                shift_over_eta_between=['0.57', '3.6'],
                scope='Rational checks only. Analytic Wilson inputs are separate.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    print(json.dumps(check(), sort_keys=True, indent=2))
