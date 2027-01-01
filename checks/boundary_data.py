"""Boundary data for two Kelvin loops. Python 3.11+ and companion loop_onset.py.

Integer Laurent numerators in Gaussian pairs on a dyadic grid. Floating
evaluations of a Dirichlet sum and of full polar products are cross-checks.
"""
from itertools import product
from fractions import Fraction as Q
from math import cos, sin, pi, prod
from functools import lru_cache
from pathlib import Path
import sys
import json
sys.path.insert(0, str(Path(__file__).resolve().parent))
import loop_onset as l
from loop_onset import (check, I, J, dot, mm, adj, add, sub, scale, norm2,
                        outer, diff, SITES, H, P, edges, frame, polar)

U0=(0,0,0)
w=(0,1,1)
axes=[(1,0,0),(0,1,0),(0,0,1)]
faces=axes+[(1,i,j) for i,j in product((-1,1),repeat=2)]
phases=[1,1j,-1,-1j]


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))


def mul(p,r):
    z={}
    for k,v in p.items():
        for n,c in r.items():
            t=plus(k,n)
            z[t]=z.get(t,0)+v*c
    return {k:v for k,v in z.items() if v}


def wave(n,odd=False):
    # twice cosine, or twice i times sine
    if not any(n):
        return {U0:2}
    return {n:1,tuple(-i for i in n):(-1 if odd else 1)}


def waves(entries):
    a={U0:1}
    for x,odd in entries:
        a=mul(a,wave(x,odd))
    return a


def card(t):
    # 8^3 times each cardinal polynomial
    out={}
    for k in l.frequencies:
        c=int(l.kernel(k)*512)*sum(phases[-dot(k,j)%4] for j in t)
        if c:
            out[k]=c
    return out


X=[card(t) for t in l.basis]
values={x:[l.local(x,t,0) for t in l.basis] for x in SITES}


def functional(y):
    # Extend linearly over complex values, with no conjugation.
    return add(*(outer(y[j],diff(values[k],values[H[i-1]]))
                 for i,(j,k) in enumerate(edges(H))))


def pair(m):
    return [m[0][0]-m[1][1],m[0][1]+m[1][0]]


def at(p,x,f=lambda k:1):
    return sum(v*f(k)*phases[dot(k,x)%4] for k,v in p.items())


def jet(p,x,indices):
    return at(p,x,lambda k:prod(1j*k[j] for j in indices))


def path_checks():
    seen={}
    for s in product((-1,1),repeat=3):
        for z in SITES:
            check(at(X[0],z)==512*values[z][0] and at(X[1],z)==512*values[z][1],"labels")
        for j,k in edges(H):
            check(phases[dot(s,l.diff(k,j))%4]==phases[(dot(s,k)-dot(s,j))%4],"seam")
        obs=tuple(dot(s,l.diff(k,j))%4 for a in (P,H) for j,k in edges(a))
        seen.setdefault(obs,set()).add(s)
    check(len(seen)==4 and all(len(b)==2 and all(tuple(-i for i in s) in b for s in b)
                               for b in seen.values()),"signed fibers")
    check(len({tuple(2*x%4 for x in t) for t in seen})==1,"scalar alone")
    # Kelvin directions from one unwrapped cell. All other cells are translates.
    from itertools import permutations
    verts={v for p in permutations((0,1,2)) for v in
           (tuple(a*b for a,b in zip(p,h)) for h in product((-1,1),repeat=3))}
    ed=[(a,b) for a,b in product(verts,repeat=2) if a<b and dot(diff(a,b),diff(a,b))==2]
    check(len(verts)==24 and len(ed)==36,"one cell")
    check(all(any(i==j and i%2==0 for i,j in zip(a,b)) for a,b in ed),"plane on every edge")
    check(all(sum(dot(t,x)%2==(i>=3) for i,t in enumerate(faces))==6 for x in verts),"six planes")
    ops=[lambda n:dot(n,n),lambda n:dot(n,n)**2,lambda n:4*dot(n,w)**2]
    mats=[]
    for i,op in enumerate(ops):
        z={x:[at(t,x,op).real/512 for t in X] for x in SITES}
        check(all(z[x]==[l.local(x,t,i+1,w) for t in l.basis] for x in SITES),"symbol")
        mats.append(functional(z))
    check(mats==[scale(-.5,J),scale(-5,J),[[2,-4],[0,0]]],"base table")
    return len(seen)


sines=[(n,True) for n in axes]
g=waves(sines+[(axes[2],False)])  # -16 i g
W=waves(2*sines+[(axes[0],True),(axes[2],False)])  # -256 i W
G=waves(sines+[(axes[2],False)]+[(t,False) for t in faces[3:]])  # -256 i G


def local_controls():
    # Compare hand-factorized jets with a full Laurent calculation.
    base={x:[v[0],v[1]+1] for x,v in values.items()}
    def lap2(k):
        return dot(k,k)**2
    z={}
    for x in SITES:
        for m in range(4):
            for ind in product(range(3),repeat=m):
                check(jet(W,x,ind)==0,"third jets")
        c=8*((x==l.U)-(x==l.V))
        check(1j*at(W,x,lap2)/256==c,"biharmonic")
        z[x]=[c*base[x][1],-c*base[x][0]]
        check(all(jet(t,x,[j])==0 for t in X for j in range(3)),"flat cardinal slope")
    check(pair(functional(z))==[-8,16],"hidden jets")
    t0=dict(X[1])
    t0[U0]=t0.get(U0,0)+512
    rotated=[mul(W,t0),mul(W,X[0])]
    check(all([1j*at(t,x,lap2)*(-1)**i/(256*512) for i,t in enumerate(rotated)]==z[x]
              for x in SITES),"product")
    # Carrier-shifted fourth power. Difference of the product derivative
    # and the term parallel to the sampled ray. Drop the scalar shift.
    def D(k):
        n=plus(k,w)
        return dot(n,n)**2
    out=[]
    for slope in [0,1]:
        # X + sin(2y) e1
        t1=dict(X[0])
        for k,v in wave((0,2,0),True).items():
            t1[k]=t1.get(k,0)-256j*v*slope
        p=[mul(g,r) for r in (t1,X[1])]
        y={}
        for x in SITES:
            y[x]=[(at(t,x,D)/512-at(g,x,D)*values[x][i]).real/16 for i,t in enumerate(p)]
            from_hessian=16*slope*(jet(g,x,[1,2])*1j/16).real
            check(y[x]==[from_hessian,0],"phase derivative")
        out.append(pair(functional(y)))
    check(out==[[0,0],[16,-32]],"phase slope test")
    return [int(r) for r in pair(functional(z))],[[int(y) for y in x] for x in out]


@lru_cache(None)
def triple():
    return [G]+[mul(G,t) for t in X]


def signed_table(k,frequency=None):
    # Evaluated integer numerators in units 2^-20. Shifts with L=0
    # are deliberately counted eight times as in the cosine expansion.
    L=k-4+k%2 if frequency is None else frequency
    def retained(poly,weight):
        out={x:0 for x in H}
        for n,b in poly.items():
            for a in product((-L,L),repeat=3):
                m=plus(a,n)
                if all(abs(i+j)<=k for i,j in zip(m,w)):
                    for x in H:
                        out[x]+=weight*1j*b*phases[dot(m,x)%4]
        return out
    a,b,c=[retained(p,d) for p,d in zip(triple(),[512,1,1])]
    t=pair(functional({x:[b[x]-a[x]*values[x][0],c[x]-a[x]*values[x][1]] for x in H}))
    check(all(z.real.is_integer() and z.imag.is_integer() for z in t),"integer numerators")
    return [[int(z.real),int(z.imag)] for z in t]


def face_checks():
    # Independent oracles for the low cases and the periodic tail.
    expected={4:[[64,384],[-128,512]],5:[[-72,-48],[-16,-64]],
              6:[[-8,-48],[16,-64]],7:[[72,48],[16,64]],
              8:[[8,48],[-16,64]],9:[[-72,-48],[-16,-64]]}
    for p in triple():
        check(all(max(abs(i) for i in plus(k,w))<=9 for k in p),"support")
    for k in [4,5,6,7,8,9,10,11,12,13,22,39,101]:
        a=signed_table(k)
        check(a==expected[k if k<6 else 6+(k-6)%4],"retained symbol")
        if k>=5:
            check(signed_table(k,0)==[[0,0],[0,0]],"fixed polynomial control")
    return {k:signed_table(k) for k in expected}


def gridsum(k,L,n):
    # Direct values at equally spaced sites, Dirichlet kernel without FFT.
    # n > largest product frequency + cutoff in each coordinate.
    check(n>L+9+k and n%4==0,"grid resolution")
    grid=[2*pi*j/n for j in range(n)]
    weight={}
    for axis in range(3):
        for v in range(4):
            def kernel(t):
                u=v*pi/2-t
                return complex(cos(-w[axis]*u),sin(-w[axis]*u))*(1+2*sum(cos(j*u) for j in range(1,k+1)))/n
            weight[axis,v]=[kernel(t) for t in grid]
    out={x:[0j]*3 for x in H}
    def cardinal(u):
        return (1+2*cos(u)+cos(2*u))/4
    interp={(j,b):cardinal(t-b*pi/2) for j,t in enumerate(grid) for b in range(4)}
    for ix in product(range(n),repeat=3):
        x,y,z=[grid[i] for i in ix]
        a=sin(x)*sin(y)*sin(z)*cos(z)*prod(cos(x+j*y+m*z) for j,m in product((-1,1),repeat=2))
        a*=prod(cos(L*u) for u in (x,y,z))
        b=[1]+[sum(prod(interp[j,v] for j,v in zip(ix,site)) for site in t) for t in l.basis]
        for v in H:
            factor=a*prod(weight[j,d%4][i] for j,(d,i) in enumerate(zip(v,ix)))
            for m in range(3):
                out[v][m]+=factor*b[m]
    u=pair(functional({x:diff(out[x][1:],[out[x][0]*j for j in values[x]])for x in H}))
    test=signed_table(k,L)
    check(all(abs(z*2**20-complex(*r))<2e-7 for z,r in zip(u,test)),"real-space projection")


def full_polar():
    # Test the actual product, also with the common shifted initial labels.
    count=0
    for a in (Q(-1,4),Q(0),Q(1,4)):
        for common in (0,1):
            for rev in (False,True):
                e=.02
                def comm(t):
                    s={}
                    for x in SITES:
                        h=8*((x==l.U)-(x==l.V))
                        u,v=map(float,values[x])
                        y=[-float(l.local(x,b,3,w)) for b in l.basis]
                        y[0]-=float(a*h)
                        s[x]=frame([e*(u+1j*t*y[0]),e*(v+common+1j*t*y[1])])
                    def word(path):
                        r=I
                        for j,k in edges(path):
                            r=mm(r,polar(mm(adj(s[j]),s[k])))
                        return adj(r) if rev else r
                    return l.bracket(word(P),word(H))
                t=1e-5
                val=norm2(sub(comm(t),comm(-t)))/(32*t*t*e**8)
                expected=20*(1-4*a)**2/16
                check(abs(val-expected)<.007*(expected+1),"polar comparison")
                count+=1
    return count


def rank(rows):
    a=[list(map(Q,row)) for row in rows]
    r=0
    for j in range(len(a[0])):
        chosen=next((i for i in range(r,len(a)) if a[i][j]),None)
        if chosen is None:
            continue
        a[r],a[chosen]=a[chosen],a[r]
        p=a[r][j]
        for i in range(r+1,len(a)):
            if a[i][j]:
                c=a[i][j]/p
                a[i]=[v-c*u for u,v in zip(a[r],a[i])]
        r+=1
    return r


def vertex_ranks():
    from itertools import combinations
    from math import factorial
    a=H[0]
    # All four outgoing edges, with the two periodic images lifted.
    def site(x):
        return sorted(t%4 for t in x) in ([0,1,2],[0,2,3])
    d=[v for v in product((-1,0,1),repeat=3) if dot(v,v)==2 and site(plus(a,v))]
    check(len(d)==4 and all(rank(c)==3 for c in combinations(d,3)),"general position")
    def row(v,h,u):
        if any(i<j for i,j in zip(h,u)):
            return 0
        return prod(factorial(i)//factorial(i-j)*x**(i-j) for x,i,j in zip(v,h,u))
    ans=[]
    for order in range(3):
        blocks=[]
        for degree in range(5):
            powers=[h for h in product(range(degree+1),repeat=3) if sum(h)==degree]
            indices=[u for u in product(range(order+1),repeat=3) if sum(u)<=order]
            blocks.append(rank([[row(v,h,u) for h in powers] for v in d for u in indices]))
        ans.append(blocks)
    check(ans==[[1,3,4,4,4],[1,3,6,10,12],[1,3,6,10,15]],"trace ranks")
    return ans


def run():
    for k in (4,5,6,9):
        gridsum(k,k-4+k%2,28)
    a=path_checks()
    hidden,phase_table=local_controls()
    return dict(trace_ranks=vertex_ranks(),endpoint_classes=a,edge_shift=hidden,phase=phase_table,
                projected_numerators=face_checks(),grid_checks=4,polar_checks=full_polar())


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
