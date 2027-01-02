"""Time and signed three-loop checks on Kelvin cells. Python 3.11+."""
import sys
import json
from fractions import Fraction as Q
from pathlib import Path
from itertools import product
from math import prod, factorial as fac
sys.path.insert(0, str(Path(__file__).resolve().parent))
import boundary_data as b
from loop_onset import (check, P, H, U, V, SITES, I, dot, diff, add, adj,
                        sub, mm, scale, outer, norm2, frame, polar, edges)

def cross(a, c):
    return tuple(a[i-2]*c[i-1]-a[i-1]*c[i-2] for i in range(3))

def det(v):
    return dot(v[0], cross(v[1], v[2]))

def poly_mul(p, q):
    out = {}
    for a, v in p.items():
        for c, w in q.items():
            t = b.plus(a,c)
            out[t] = out.get(t,0) + v*w
    return {a:v for a,v in out.items() if v}

def derivative(p, i):
    return {tuple(k-(j==i) for j,k in enumerate(a)):a[i]*v
            for a,v in p.items() if a[i]}

def lap(p):
    q = {}
    for i in range(3):
        for a,v in derivative(derivative(p,i),i).items():
            q[a] = q.get(a,0)+v
    return q

def moment(p, n):
    def df(i):
        return 0 if i%2 else prod(range(1,i,2))
    check(all(sum(k)==2*n for k in p), "homogeneity")
    g = sum(v*prod(df(t) for t in k) for k,v in p.items())
    for _ in range(n):
        p = lap(p)
    check(p.get(b.U0,0) == (2**n)*fac(n)*g, "Gaussian contraction")
    return (2**n)*fac(n)*g

def local_site(x):
    # First nonzero spatial Taylor polynomial, without the center cutoff.
    p = {b.U0:1}
    co = (1,0,-1,0)
    for n,odd in b.sines+[(n,False) for n in b.faces[3:]]+[((0,2,0),True),(b.axes[2],False)]:
        h = (dot(n,x)-int(odd))%4
        r = {b.U0:co[h]} if co[h] else {a:co[(h+1)%4]*k for a,k in zip(b.axes,n)}
        p = poly_mul(p,r)
    if min(map(sum,p))>7:
        return 0
    return -sum(moment(derivative(p,i),3) for i in (1,2))

def time_jets():
    b.path_checks()
    p = b.waves(b.sines+[(n,False) for n in b.faces[3:]]+[((0,2,0),True),(b.axes[2],False)])
    check(all(sum(n)%2==0 and p.get((-n[0],n[1],n[2]))==-v for n,v in p.items()),"parity")
    # Four sines, five cosines. Integer arithmetic throughout.
    def imag(x,w,power):
        return Q(-sum(int(v)*dot(b.plus(n,w),b.plus(n,w))**power*
                      (0,1,0,-1)[dot(n,x)%4] for n,v in p.items()),2**9)
    data = {}
    for x in SITES:
        k = local_site(x)
        check(k==288*((x==U)-(x==V)), "local seventh differential")
        for w,s in [(b.w,1),((0,-1,-1),-1),(b.U0,0)]:
            check(all(imag(x,w,m)==0 for m in range(4)), "lower powers")
            check(imag(x,w,4)==8*s*k, "shifted eighth power")
        data[x] = [int(imag(x,b.w,4)),0]
    t = b.pair(b.functional({x:[b.l.local(x,v,3,b.w) for v in b.l.basis] for x in SITES}))
    q = b.pair(b.functional(data))
    check(t==[2,-4] and q==[-1152*y for y in t], "two-loop derivative")
    # Independent Pauli-free comparison of the full Frobenius contraction.
    def dc(y):
        m = b.functional(y)
        return b.l.bracket(scale(.5j,b.J),scale(.5,add(m,adj(m))))
    c1 = dc({x:[-b.l.local(x,v,3,b.w) for v in b.l.basis] for x in SITES})
    c2 = dc(data)
    coef = sum((z.conjugate()*w).real for r,s in zip(c1,c2) for z,w in zip(r,s))/4
    check(coef==144*dot(t,t), "cubic normalization")
    # Generic normal factors in local coordinates at U.
    h = {b.U0:1}
    for n in b.faces[1:]:
        h = poly_mul(h,dict(zip(b.axes,n)))
    moments = {}
    a = {b.U0:1}
    for m in range(1,7):
        a = poly_mul(a,h)
        if m in (2,6):
            val = moment(a,3*m)
            check(val>0, "nonzero even contraction")
            moments[str(m//2)] = val
    return dict(seventh=[local_site(x) for x in H],second_pair=list(map(int,q)),
                cubic_isotropic=int(coef),positive_moments=moments)

def axis(m):
    # Traceless skew projection in i times the three Pauli matrices.
    s = sub(m,adj(m))
    return (s[0][1].imag/2,s[0][1].real/2,(s[0][0]-s[1][1]).imag/4)

def vector(m):
    return axis(scale((m[0][0]+m[1][1]).conjugate()/2,m))

def tangent(a,c):
    return axis(sub(outer(a,[z.conjugate() for z in c]),
                    outer(c,[z.conjugate() for z in a])))

def axes(x):
    return [tangent(x[i-2],x[i-1]) for i in range(3)]

def time_curve():
    # Full polar products on representative chart curves. Mixed central difference
    # in velocity and acceleration directions, avoiding subtraction of equal F.
    count = 0
    for e,h in product((.015,.008),(.00015,.00025)):
        for reflected in (False,True):
            def comm(t,u):
                f = {}
                for x in SITES:
                    a = (x==U)-(x==V)
                    y = [-float(b.l.local(x,k,3,b.w)) for k in b.l.basis]
                    z = [e*(float(b.values[x][j])+(j==1)+1j*(t*y[j]+u*a*(j==0)))
                         for j in range(2)]
                    f[x] = frame(z)
                def word(w):
                    return around(f,w if not reflected else w[:1]+w[:0:-1])
                return b.l.bracket(word(P),word(H))
            d1 = sub(comm(h,0),comm(-h,0))
            d2 = sub(comm(0,h),comm(0,-h))
            dotp = sum((a.conjugate()*c).real for a,c in zip(sum(d1,[]),sum(d2,[])))
            val = 2304*dotp/(16*h*h*e**8)
            check(abs(val/2880-1)<.006,"mixed polar coefficient")
            count += 1
    return count

def product_check():
    samples = [[x+1j*y,z+1j*w] for x,y,z,w in product((-1,0,1),repeat=4)]
    vs = [[1,0],[1j,0],[0,1]]
    check(det(axes(vs))==1,"calibration")
    count = 0
    for a,c in product(samples,repeat=2):
        x = [a,c,samples[(count*37+8)%len(samples)]]
        real = [[z.real for z in u]+[z.imag for z in u] for u in x]
        g = mm(real,adj(real))
        minors = [det([v[:i]+v[i+1:] for v in real]) for i in range(4)]
        check(det(axes(x))==det(g)==sum(t*t for t in minors), "three-axis identity")
        count += 1
    # A second complex normal can change the sign. Search without fixing a winner.
    basis = [[1,0],[1j,0],[0,1],[0,1j]]
    bad = next(w for w in product(basis,repeat=3) if det(add(axes(vs),scale(4,axes(w))))<0)
    return count,det(add(axes(vs),scale(4,axes(bad))))

def paths():
    return [P,H,tuple((i,j,-k) for i,j,k in H)]

def areas(words):
    return [tuple(sum(t)//2 for t in zip(*(cross(a,c) for a,c in edges(w))))
            for w in words]

def private_edges(words):
    sets = [{frozenset((a,c)) for a,c in edges(w)} for w in words]
    return [len(s-sets[i-2]-sets[i-1]) for i,s in enumerate(sets)]

def around(f, w):
    m = I
    for a,c in edges(w):
        m = mm(m,polar(mm(adj(f[a]),f[c])))
    return m

def sign_test():
    words = paths()
    cube = []
    for i in range(3):
        a,c = b.axes[i-2],b.axes[i-1]
        cube.append((b.U0,a,b.plus(a,c),c))
    check(areas(words)==[(2,0,0),(-3,-3,-3),(3,3,-3)],"oriented areas")
    check(det(areas(words))==36 and det(areas(cube))==1,"area determinant")
    check(private_edges(words)==[2,4,4] and private_edges(cube)==[2,2,2],"private edges")
    checks = 0
    for shape in (words,cube):
        anchor = shape[0][0]
        pts = sorted(set(sum(shape,())))
        for step in (1/32,1/64):
            for flips in product((1,-1),repeat=3):
                rotated = [w if s>0 else w[:1]+w[:0:-1] for s,w in zip(flips,shape)]
                f = {}
                for i,p in enumerate(pts):
                    x,y,z = diff(p,anchor)
                    S = frame([step*(x+1j*y),step*z])
                    u = [[0,1j],[1,0]] if i%2 else I
                    f[p] = mm(S,u)
                    Z = adj(f[p])
                    check(norm2(sub(mm(Z,adj(Z)),I))<1e-26,"frame constraint")
                y = []
                for w in rotated:
                    loop = around(f,w)
                    a = vector(loop)
                    check(dot(diff(a,vector(scale(1j,loop))),diff(a,vector(scale(1j,loop))))<1e-26,"phase")
                    y.append(a)
                observed = det(y)/det(areas(rotated))/step**6
                check(abs(observed-1)<.055, "polar orientation and area")
                checks += 1
    # Same corner, independent vertices without a smoothness budget.
    rough = []
    for s in (1,-1):
        f = {x:frame([0,0]) for x in set(sum(words,()))}
        e = .25
        for x,v in [(P[1],[e,0]),(P[2],[s*1j*e,0]),(H[3],[e,0]),(H[4],[0,e]),
                    (words[2][3],[1j*e,0]),(words[2][4],[0,e])]:
            f[x] = frame(v)
        rough.append(det([vector(around(f,w)) for w in words]))
    check(rough[0]>0>rough[1], "both signs on fixed data")
    # A lepton probe u^(-3) W descends under the diagonal order-six center.
    check(all((-1)**k*(-1)**(-k)==1 for k in range(6)),"quotient")
    # Radial integral for Haar on the unit three-sphere, in units of 1/pi.
    radial = 4*(Q(1,2)-Q(1,4))
    check(radial==1 and radial**3*Q(1,4)*Q(1,2)*Q(1,2)==Q(1,16), "Haar")
    return dict(private_kelvin=private_edges(words),private_cube=private_edges(cube),
                areas=areas(words),polar_checks=checks,rough_signs=[1,-1],
                haar_negative_pi_squared="1/16")

def finite():
    def estimate(t,r):
        e = 180*t**4+12*t*r
        return 3*e*(6*t*t+e)**2
    t = Q(1,20)
    hi = estimate(t,t*t)
    lo = Q(4,11)**6/(16*Q(22,7)**2)
    check(hi<Q(1,100000)<lo,"matched finite budget")
    # Taylor and product remainders for the polar factor, q <= 1/100.
    q = Q(1,100)
    h = 4+4*q
    check(3**2*100**2 < (8*42)**2*(1-h*q)**5,"inverse square root")
    edge = Q(5,4)+2+h+(1+2*q)*Q(42,100)*h*h
    ring = 6*15+15*(1+15*q)**2*(1+q+15*q*q)**4
    check(edge<15 and ring<112 and 6+ring*q<8 and ring+8**2<180,"norm bounds")
    return dict(upper=str(hi),lower=str(lo))

def run():
    count,bad = product_check()
    return dict(finite=finite(),time=time_jets(),mixed_polar=time_curve(),geometry=sign_test(),tangent_checks=count,extra_normal=int(bad))

if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
