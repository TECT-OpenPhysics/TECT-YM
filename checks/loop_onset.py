"""Two based loops. Exact Fourier and tangent checks plus sampled full polar maps.

Python 3.11+ standard library. Angles advance by pi/2 per graph unit.
"""
from fractions import Fraction as Q
from itertools import product
from math import cos, sin, sqrt, prod, factorial
import json


def check(ok, name):
    if not ok:
        raise AssertionError(name)


# Distinct lifted sample points even when some initial labels agree.
A, B, U, D, C, V = H = ((-2,-1,0), (-2,0,-1), (-1,0,-2),
                        (0,-1,-2), (0,-2,-1), (-1,-2,0))
P = (A,B,(-2,1,0),(-2,0,1))
SITES = list(dict.fromkeys(P+H))
HB, HC, HD = [(0,2,1),(2,0,3)], [(0,2,3),(2,0,1)], [(0,3,2),(2,1,0)]
basis = [HB, HC+HD]
frequencies = list(product(range(-2,3), repeat=3))
I = [[1,0],[0,1]]
J = [[0,1],[-1,0]]


def edges(w):
    return zip(w,w[1:]+w[:1])


def dot(u,v):
    return sum(a*b for a,b in zip(u,v,strict=True))


def diff(u,v):
    return [a-b for a,b in zip(u,v,strict=True)]


def adj(a):
    return [[v.conjugate() for v in r] for r in zip(*a)]


def mm(a,b):
    return [[dot(r,c) for c in zip(*b)] for r in a]


def outer(x,y):
    return [[u*v for v in y] for u in x]


def add(*ms):
    return [[sum(col) for col in zip(*rows)] for rows in zip(*ms)]


def scale(s,a):
    return [[s*v for v in r] for r in a]


def sub(a,b):
    return add(a,scale(-1,b))


def bracket(a,b):
    return sub(mm(a,b),mm(b,a))


def norm2(a):
    return sum(abs(v)**2 for r in a for v in r)


def phase(k,x):
    return [1,0,-1,0][dot(k,x)%4]


def kernel(k):
    return prod(Q(1,8) if abs(j)==2 else Q(1,4) for j in k)


def multiplier(s,t,order,w=(1,1,1)):
    # Real even operator, cos table only.
    def value(k):
        n=dot(k,k)
        return [1,n,n*n,4*dot(w,k)**2][order]
    return sum(value(k)*kernel(k)*sum(phase(k,diff(s,b)) for b in t)
               for k in frequencies)


def local(s,t,order,w=(1,1,1)):
    # Differentiate k(theta)=(1+2 cos(theta)+cos(2 theta))/4 at quarter angles.
    def derivative(j,d):
        co = [1,0,-1,0]
        return Q(int(d==0)+2*co[(j+d)%4]+2**d*co[(2*j+d)%4],4)
    def term(v,indices):
        return prod(derivative(s[j]-v[j],indices.count(j)) for j in range(3))
    def at(v):
        if order==0:
            return term(v,[])
        if order==1:
            return -sum(term(v,[j,j]) for j in range(3))
        if order==2:
            return sum(term(v,[j,j,l,l]) for j,l in product(range(3),repeat=2))
        return -4*sum(w[j]*w[l]*term(v,[j,l]) for j,l in product(range(3),repeat=2))
    return sum(at(v) for v in t)


def moments(t):
    def power(k):
        return kernel(k)**2*sum(phase(k,diff(b,c)) for b,c in product(t,repeat=2))
    return [sum(dot(k,k)**m*power(k) for k in frequencies) for m in range(3)]


def geometry():
    check(len(SITES)==8 and set(P)&set(H)=={A,B}, "shared edge")
    check(all(dot(diff(x,y),diff(x,y))==2 for w in [P,H] for x,y in edges(w)), "steps")
    data = []
    for m in range(4):
        z = {x:[multiplier(x,t,m) for t in basis] for x in SITES}
        check(all(z[x]==[local(x,t,m) for t in basis] for x in SITES),"operator")
        data.append(z)
    x=data[0]
    check([x[a] for a in H]==[[0,0],[1,0],[0,0],[0,1],[0,1],[0,0]],"hexagon")
    check([x[a] for a in P]==[[0,0],[1,0],[0,1],[0,1]],"square")
    def area(w):
        return scale(Q(1,2),add(*(sub(outer(x[a],x[b]),outer(x[b],x[a])) for a,b in edges(w))))
    check(area(P)==scale(Q(1,2),J) and norm2(area(H))==0,"area")
    mats=[]
    for z in data:
        mat=add(*(outer(z[a],diff(x[b],x[H[i-1]])) for i,(a,b) in enumerate(edges(H))))
        check(mat==[list(c) for c in zip(diff(z[A],z[U]),diff(diff(z[U],z[V]),diff(z[C],z[D])))],
              "based words")
        mats.append(mat)
    check(mats==[scale(v,J) for v in [0,-Q(1,2),-5,0]],"sample differences")
    return data,mats


def tangent(data):
    x,n,n2,drift=data
    count=0
    for a,b,c in product(range(-2,3),repeat=3):
        M=[[a,b],[b,c]]
        T=sub(M,scale(Q(a+c,2),I))
        def velocity(j):
            v=diff(x[j],mm([n[j]],M)[0])
            return [q+7*r+3*s+11 for q,r,s in zip(v,n2[j],drift[j])]
        Q1=add(*(sub(outer(velocity(j),x[k]),outer(x[j],velocity(k))) for j,k in edges(H)))
        W=scale(Q(1,2),add(Q1,adj(Q1)))
        lead=scale(Q(1,2),bracket(J,W))
        check(lead==scale(Q(1,2),T),"symmetric part")
        check(norm2(lead)/8==Q((a-c)**2+4*b*b,64),"gap")
        count+=1
    return count


def frame(z):
    # Independent normalized graph columns, including the bottom row.
    v=[w.conjugate() for w in z]
    a=sqrt(1+dot(z,v).real)
    top=sub(I,scale(1/(a*(1+a)),outer(z,v)))
    return top+[[-w/a for w in v]]


def polar(m):
    (a,b),(c,d)=m
    det=a*d-b*c
    check(abs(det)>0.4,"singular chart")
    return scale(1/sqrt(norm2(m)+2*abs(det)),
                 add(m,scale(det/abs(det),adj([[d,-b],[-c,a]]))))


def curves(e,t,phi,change=False,reverse=False):
    x,n=data_for_curves()
    u=[cos(phi),sin(phi)]
    S={}
    for j,key in enumerate(SITES):
        y=dot(n[key],u)
        z=[e*(v-1j*t*y*w) for v,w in zip(x[key],u)]
        s=frame(z)
        if change:
            r=0.7*j+2*t
            g=complex(cos(r),sin(r))
            s=mm(s,[[g*cos(r),-g*sin(r)],[sin(r),cos(r)]])
        check(norm2(sub(mm(adj(s),s),I))<1e-26,"unitary frame")
        S[key]=s
    def around(w):
        q=I
        if reverse:
            w=w[:1]+w[:0:-1]
        for j,k in edges(w):
            q=mm(q,polar(mm(adj(S[j]),S[k])))
        return q
    return bracket(around(P),around(H))


def data_for_curves():
    return [{x:[float(local(x,t,m)) for t in basis] for x in SITES} for m in range(2)]


def numerical():
    count=0
    for phi in (0,0.31,0.72,1.51):
        for e in (0.1,0.05,0.025):
            t=0.001
            z=curves(e,t,phi)
            check(norm2(curves(e,0,phi))<1e-27,"commuting start")
            for flag in [(True,False),(False,True),(True,True)]:
                check(abs(norm2(curves(e,t,phi,*flag))/norm2(z)-1)<1e-5,"invariance")
            val=norm2(sub(z,curves(e,-t,phi)))/(32*t*t*e**8)
            check(abs(val*64-1)<5*e*e+0.0001,"time coefficient")
            count+=1
    return count


def paired_faces():
    def residue(v,r):
        return tuple((j+r)%4 for j in v)
    f,g = [{residue(v,r) for v in P} for r in (0,2)]
    check(len(f)==len(g)==4 and not (f & g),"translated square")
    for vertices in (HB,HD,HC):
        check({residue(v,2) for v in vertices}==set(vertices),"half shift")
    # Fourth moment by a rotation through 45 degrees and the unit norm.
    cross=Q(1,4*(3+3))
    fourth=3*cross
    check(fourth==Q(1,8) and fourth-Q(1,4)**2==Q(1,16),"Haar variance")
    for n in range(31):
        S=n+2
        for j in range(n+1):
            a=Q(1,2)+j
            b=S-a
            check(a*b/(S*S*(S+1))>=Q(1,4*S*S),"conditional beta variance")
        if n:
            # rho=2 for this coefficient test
            def weight(k):
                return Q(1,factorial(k)*factorial(k+1))
            check(n*(n+1)*weight(n)==weight(n-1),"tilt recurrence")
    return dict(square_sites=len(f|g),haar_variance=str(fourth-Q(1,4)**2))


def broken_shift():
    # Sum of the three axial first harmonics, plus a contrasting single axis.
    cosines=[[1,0,-1,0] for j in range(3)]
    X=[[cosines[j][v[j]%4] for j in range(3)] for v in H]
    check(all(sum(row)==0 for row in X),"axial sum")
    A0,B0,U0,D0,C0,V0=X
    check(diff(A0,U0)==[-1,-1,2] and diff(diff(U0,V0),diff(C0,D0))==[0,3,-3],
          "individual axes")
    def det(x,y,z):
        return sum(x[j]*(y[j-2]*z[j-1]-y[j-1]*z[j-2]) for j in range(3))
    for v in SITES:
        images=[tuple(4*k+t for k in q) for q in product(range(-2,3),repeat=3)
                for t in (0,2)]
        near=sorted((dot(diff(v,z),diff(v,z)),z) for z in images)
        check([r for r,z in near[:5]]==[5,5,5,5,13],"Voronoi gap")
        check(abs(det(*(diff(z,near[0][1]) for r,z in near[1:4])))==32,"simple vertex")
    return len(SITES)


def signed_words(data):
    # Sample B for signed directional second derivatives by two routes.
    observed={}
    labels=data[0]
    for w in product((1,-1),repeat=3):
        z={x:[local(x,t,3,w) for t in basis] for x in SITES}
        check(all(z[x]==[multiplier(x,t,3,w) for t in basis] for x in SITES),
              "signed derivatives")
        for t in basis:
            check({((-x)%4,y,u) for x,y,u in t}==set(t),"first mirror")
        T=add(*(outer(z[a],diff(labels[b],labels[H[i-1]])) for i,(a,b) in enumerate(edges(H))))
        check(all(c.denominator==1 for row in T for c in row),"integer entries")
        sig=''.join('+' if j>0 else '-' for j in w)
        observed[sig]=[[int(c) for c in row] for row in T]
        # Independent route. Half sum of the two shifted biharmonic symbols.
        def even(n):
            r=dot(w,w)
            a=diff(n,w)
            b=[u+v for u,v in zip(n,w)]
            return Q(dot(a,a)**2+dot(b,b)**2,2)-r**2
        def velocity(x,t):
            return -sum(even(n)*kernel(n)*sum(phase(n,diff(x,b)) for b in t)
                        for n in frequencies)
        y={x:[velocity(x,t) for t in basis] for x in H}
        W=add(*(sub(outer(y[a],labels[b]),outer(labels[a],y[b])) for a,b in edges(H)))
        W=scale(Q(1,2),add(W,adj(W)))
        check(W==scale(-Q(1,2),add(T,adj(T))),"shifted symbol cancellation")
        val=norm2(bracket(scale(Q(1,2),J),W))/8
        check(val==Q((T[0][0]-T[1][1])**2+(T[0][1]+T[1][0])**2,16),"component norm")
        if w[1]==w[2]:
            check(val==(0 if w[0]==w[1] else 5),"reflected example")
    for key,mat in [('+++',[[0,0],[0,0]]),('-++',[[4,-8],[0,0]]),
                    ('+-+',[[-4,4],[8,-8]]),('++-',[[0,-4],[0,8]])]:
        check(observed[key]==observed[key.translate(str.maketrans('+-','-+'))]==mat,
              "signed words")
    return {k:v for k,v in observed.items() if k.count('-')<2}


def run():
    data,mats=geometry()
    checks=tangent(data)
    values=[moments(t) for t in basis]
    check(values==[[Q(171,8192),Q(147,2048),Q(177,512)],
                   [Q(87,2048),Q(71,512),Q(87,128)]],"cardinal moments")
    return dict(signed=signed_words(data),lifted_vertices=broken_shift(),pair=paired_faces(),operators=[[str(x[0][1]),str(x[1][0])] for x in mats],
                moments=[list(map(str,v)) for v in values],
                exact_tangents=checks, coefficient_per_squared_gap=str(Q(1,64)),
                full_polar_samples=numerical())


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
