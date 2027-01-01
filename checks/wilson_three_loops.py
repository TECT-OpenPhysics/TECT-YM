"""Finite checks for three simple Wilson loops. Python 3.12, standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, comb
from pathlib import Path
import json
import sys

if not __debug__:
    raise SystemExit("Enable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parent))
from kelvin_cells import (build, edge, boundary, mul, inverse, holonomy, ONE,
                          norm2, dot, cross, transform)


def determinant(x,y,z):
    return 1-x*x-y*y-z*z+2*x*y*z


def scores(x,y,z):
    r = [4*t*t-1 for t in (x,y,z)]
    return sum(r), sum(v*(v-11) for v in r)*F(1,3)


def align(loop,a,b):
    i = loop.index(a)
    q = loop[i:]+loop[:i]
    if q[1]!=b:
        q = q[:1]+q[:0:-1]
    assert q[:2]==(a,b)
    return q


def geometry(kind,n):
    mesh = build(kind,n)
    incidence = defaultdict(list)
    for f in mesh.faces:
        for e in boundary(f):
            incidence[edge(*e)].append(f)
    seeds = [(1,0,0,0),(0,1,0,0),(0,0,1,0),(0,0,0,1),(1,1,1,1),
             (-1,1,1,1),(1,-1,1,1),(1,1,1,-1)]
    q = [tuple(F(x,1 if norm2(t)==1 else 2) for x in t) for t in seeds]
    field = {e:q[(i*i+3*i+i//7)%len(q)] for i,e in enumerate(mesh.edges)}
    gauge = {p:q[(3*i+i//5)%len(q)] for i,p in enumerate(mesh.sites)}
    changed = transform(mesh,field,gauge)
    seams = set.union(*(mesh.seam(j) for j in range(3)))
    counts = Counter()
    seam = strict = 0
    for (a,b),faces in incidence.items():
        for f,g in combinations(faces,2):
            assert set(f)&set(g)=={a,b}
            u,v = align(f,a,b),align(g,a,b)
            # u = a->b->...->a, v = a->b->...->a. Cancel the common edge.
            outer = u[1:]+u[:1]+v[:1:-1]
            assert len(set(outer))==len(outer)==len(u)+len(v)-2
            edges = lambda ring:{edge(*pair) for pair in boundary(ring)}
            assert edges(outer)==edges(u)^edges(v)
            counts[len(outer)] += 1
            seam += bool(seams & (edges(u)|edges(v)))
            A,D = holonomy(field,u),inverse(holonomy(field,v))
            z = holonomy(field,outer)[0]
            assert z==mul(A,D)[0]
            x,y = A[0],D[0]
            delta = determinant(x,y,z)
            assert delta==norm2(cross(A[1:],D[1:]))
            assert 2*delta==1-mul(mul(mul(A,D),inverse(A)),inverse(D))[0]
            assert 0<=delta<=1
            assert (x,y,z)==tuple(holonomy(changed,r)[0] for r in (u,v,outer))
            strict += delta>0
    expected = {8:48*n**3,10:24*n**3} if kind=='kelvin' else {6:18*n**3}
    assert counts==expected and seam>0 and strict>0
    return dict(kind=kind,n=n,perimeters=dict(counts),seam_pairs=seam,positive_examples=strict)


def trace_controls():
    # Exact phase laws of arbitrary alignment on a dense rational parametrization.
    phases = [(F(1-i*i,1+i*i),F(2*i,1+i*i)) for i in range(-13,14)]+[(-1,0)]
    ratios = []
    for (a,b),(c,d) in product(phases,repeat=2):
        z = a*c-b*d
        assert determinant(a,c,z)==0
        h,s = scores(a,c,z)
        assert h>=0 and s<=0
        if h:
            ratios.append(11+3*s/h)
    assert max(ratios)==11
    # All three second moments can match independent Haar loops exactly.
    h,s = scores(F(1,2),F(1,2),F(-1,2))
    assert (h,s)==(0,0) and determinant(F(1,2),F(1,2),F(-1,2))==0
    # Reversing one sign in this triple breaks the phase identity.
    assert determinant(F(1,2),F(1,2),F(1,2))>0
    return len(phases)**2


def rising(a,j):
    z=F(1)
    for k in range(j):
        z*=a+k
    return z


def moment(n):
    return rising(F(1,2),n)/rising(F(2),n)


def haar_controls():
    # Compare invariant radial and direct polynomial integrations for all
    # determinant moments through degree 6. z = xy - sqrt(UV)*t, t uniform.
    values = []
    for n in range(7):
        radial = (rising(F(3,2),n)/rising(F(2),n))**2*rising(F(1),n)/rising(F(3,2),n)
        conditional = rising(F(3,2),n)/rising(F(2),n)/(n+1)
        assert radial==conditional
        # Form the polynomial in x,y,z by multiplication before substitution.
        terms = {(0,0,0):1}
        for _ in range(n):
            nxt = Counter()
            for (i,j,k),v in terms.items():
                for (a,b,c),w in [((0,0,0),1),((2,0,0),-1),((0,2,0),-1),
                                  ((0,0,2),-1),((1,1,1),2)]:
                    nxt[i+a,j+b,k+c]+=v*w
            terms = nxt
        total = F(0)
        for (i,j,k),v in terms.items():
            if (i+k)%2 or (j+k)%2:
                continue
            for t in range(0,k+1,2):
                def piece(l):
                    a=(l+k-t)//2
                    return rising(F(1,2),a)*rising(F(3,2),t//2)/rising(F(2),a+t//2)
                total+=v*comb(k,t)*piece(i)*piece(j)/(t+1)
        assert total==radial
        values.append(str(total))
    assert values[1]=='3/8' and 16*moment(2)-52*moment(1)+12==1
    return values


def projection_controls():
    # Rank 2 and 3 projected squares. Recover the even expansion by
    # splitting the tilt between the projection and its complement.
    count = 0
    for rank in [2,3]:
        a,b=F(rank,2),F(4-rank,2)
        for n,p in product(range(11),[F(0),F(1,5),F(9,10),F(1)]):
            total=F(0)
            for j in range(n+1):
                k=n-j
                coeff=(comb(2*n,2*j)*p**j*(1-p)**k*rising(F(1,2),j)
                       *rising(F(1,2),k)/rising(F(2),n))
                assert coeff==moment(n)*comb(n,j)*p**j*(1-p)**k
                total+=coeff
                # Moving powers into the projection raises positive moments
                # and lowers inverse moments when finite.
                for h in range(1,5):
                    assert rising(a+j,h)/rising(2+n,h)>=rising(a,h)/rising(2+n,h)
                if rank==3:
                    assert (1+n)/(a+j-1)<=2*(1+n)
                count+=1
            assert total==moment(n)
    return count


def budget_controls():
    from wilson_moments import certificate
    margins={}
    for b in [F(0),F(1,2),F(4,5),F(1),F(2),F(8)]:
        # U_(2j) has mean at most (2j+1)*R_j in absolute value.
        upper = lambda j:1-2*j*certificate(b,j)
        gap = 1-upper(2)-10*upper(1)
        margins[str(b)]=[str(gap),str(6/(4+b)**2),str((1+b/2)*(2+b))]
    assert F(margins['4/5'][0])==F(373,1875)
    assert F(margins['1'][0])<0 and margins['0']==['1','3/8','2']
    return margins


def run():
    return dict(phase_pairs=trace_controls(),haar_moments=haar_controls(),
                projection_terms=projection_controls(),margins=budget_controls(),
                geometry=[geometry(k,n) for k,n in
                          [('cube',3),('cube',4),('kelvin',2),('kelvin',3),('kelvin',4)]])


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
