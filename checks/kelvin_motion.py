"""First motion of the Kelvin Wilson band. Python 3.11+, standard library."""
import json
import sys
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from collections import Counter, defaultdict
sys.path.insert(0,str(Path(__file__).resolve().parent))
import kelvin_cells as k


def geometry(n):
    mesh = k.build("kelvin",n)
    around = defaultdict(set)
    squares = []
    for f in mesh.faces:
        if len(f)==4:
            squares.append(f)
        for i,j in k.boundary(f):
            around[k.edge(i,j)].add(f)
    near = defaultdict(Counter)
    for s in around.values():
        k.require(sorted(map(len,s))==[4,6,6],"incidence")
        for f in s:
            near[f].update(s-{f})
    k.require(all(max(c.values())==1 for c in near.values()),"one common edge")
    # Center coordinates, keeping both orientations of periodic axial pairs.
    def center(f):
        return tuple((f[0][i]+sum(mesh.displacement(f[0],v)[i] for v in f)//len(f))
                     %mesh.period for i in range(3))
    lookup = {center(f):f for f in mesh.faces}
    k.require(len(lookup)==len(mesh.faces),"geometric center collisions")
    got = Counter()
    origins = set()
    for t in product(range(n),repeat=3):
        for s in product((-1,1),repeat=3):
            h = tuple(4*j+a for j,a in zip(t,s))
            key = lambda x: tuple(i%mesh.period for i in x)
            face = lookup[key(h)]
            row = []
            for sub in (0,1):
                for i in range(3):
                    p = tuple(4*t[j]+2*s[j]*int((i==j)!=bool(sub)) for j in range(3))
                    row.append(lookup[key(p)])
                    origins.add(tuple(a%4 for a in p))
            k.require(len(face)==6 and set(row)=={x for x in near[face] if len(x)==4},
                      "six-square rule")
            for a,b in product(row,repeat=2):
                if a!=b:
                    got[a,b] += 1
    k.require(len(origins)==6 and len(squares)==6*n**3,"multiplicity")
    paths = defaultdict(list)
    for (a,b),count in got.items():
        v = mesh.displacement(center(a),center(b))
        k.require(all(abs(q)<=2 for q in v),"unwrapped step")
        paths[a].extend([v]*count)
    for a in squares:
        vs = paths[a]
        k.require(len(vs)==40 and all(sum(q)==0 for q in zip(*vs)),"degree and drift")
        second = [[sum(F(v[i]*v[j],16) for v in vs) for i in range(3)] for j in range(3)]
        k.require(second==[[6*int(i==j) for i in range(3)] for j in range(3)],"tensor")
        k.require(Counter(k.norm2(v) for v in vs)=={4:16,8:16,12:8},"shells")
    # Connected marked graph including periodic images.
    visited = {squares[0]}
    while True:
        nxt = visited | {b for a,b in got if a in visited}
        if nxt==visited:
            break
        visited = nxt
    k.require(len(visited)==len(squares),"disconnected graph")
    return [n,len(squares),len(got),sum(got.values())]


def column_weights():
    half = F(1,2)
    # Haar in one active link projects two normalized fundamental factors
    # onto a single fused trace. Recompute by signed quaternion permutations.
    basis = [tuple(int(i==j) for i in range(4)) for j in range(4)]
    second = lambda a,b: F(sum(4*k.mul(a,q)[0]*k.mul(k.inverse(q),b)[0] for q in basis),4)
    for a,b in product(basis,repeat=2):
        k.require(second(a,b)==half*2*k.mul(a,b)[0],"singlet projection")
    dist = {9:half**2,17:1-half**2}
    self_energy = F(1,12)-F(1,20)+F(1,12)
    shared = sum(p/(12-(j+15)) for j,p in dist.items())
    shift = 8*(shared+F(1,18))
    k.require((self_energy,shared,shift)==(F(7,60),-F(7,120),-F(1,45)),"vacuum")
    # One square, independent Rayleigh recursion in the trace basis.
    def eigen(base):
        mu = lambda j:4*j*(j+2)
        cols = [{base:F(1)}]
        es = [F(mu(base))]
        for step in range(1,5):
            hop = lambda j:cols[-1].get(j+1,F(0)) + (cols[-1].get(j-1,F(0)) if j else 0)
            es.append(-hop(base))
            cols.append({j:(hop(j)+sum(es[u]*cols[step-u].get(j,0)
                                        for u in range(1,step)))/(mu(j)-mu(base))
                         for j in range(base+step+1) if j!=base})
        return es
    gap = [x-y for x,y in zip(eigen(1),eigen(0))]
    k.require(gap==[12,0,self_energy,0,F(-1259,1728000)],"pure square")
    # Marked-square derivative multiplied by exp(3t).
    c = F(1,12)
    w = Counter({0:-c})
    for e,p in dist.items():
        w[e-3]+=p*(c-F(1,e-3))
        w[0]+=p*F(1,e-3)
    k.require(w=={0:F(1,84),6:-F(1,48),14:F(1,112)} and sum(w.values())==0,"mark")
    integral = sum(u*v/(6+i+j) for i,u in w.items() for j,v in w.items())
    def paths(q,r):
        q,r = F(q),F(r)
        v = -(c-1/q)*(c-1/r)/6-(c+1/q)*(c+1/r)/(q+r-6)+c*c*(1/q+1/r)
        k.require(v==-(q+r)*(q-18)*(r-18)/(864*q*r*(q+r-6)),"factor")
        return v
    for i in (12,18,20):
        k.require(paths(18,i)==paths(i,18)==0,"missing contact")
    total = sum(u*v*paths(3+i,3+j) for i,u in dist.items() for j,v in dist.items())
    k.require(total==-integral==-F(29,5728320),"quartic paths")
    k.require(self_energy>0>shift and 4*self_energy+21*shift==0,"cancellation ray")
    return dict(square=str(self_energy),hexagon=str(shift),pure4=str(gap[-1]),
                kernel={str(i):str(x) for i,x in w.items()},hopping=str(total),
                hessian=str(6*integral))


def analytic():
    eta = F(1,30)
    R = F(2,15)
    k.require(F(128,1000)+F(2,9)*R**2<R and F(4,9)*R<1,"log radius")
    k.require(2*R/9<=eta,"generator")
    # Shifted resolvent on the radius-three circle.
    K = max(F(12,3),F(18,18-15))
    d = K*eta/(1-K*eta)
    k.require(K==6 and d==F(1,4),"projection")
    k.require(3*(1+d)/(1-d)==5,"bounded matrix")
    # Uniform complex bidisk at 100(3|x|+10|y|)<1.
    k.require(100*(F(3,800)+F(10,2000))<1,"two-variable radius")
    return str(d)


def run():
    return dict(geometry=[geometry(n) for n in (2,3,4)],**column_weights(),
                projection=analytic())


if __name__ == '__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
