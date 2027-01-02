"""Standalone exact checks for the six Kelvin square labels. Python 3.11+."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import prod, cos, pi
import json


def need(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def moments():
    # Solve the degree-two interpolation problem on the marked sector.
    levels = [3,9,17]
    w = [1/prod(F(i-j) for j in levels if i!=j) for i in levels]
    need([sum(v*i**r for i,v in zip(levels,w)) for r in range(3)]==[0,0,1],
         "first three moments")
    k = sum(u*v/(i+j) for i,u in zip(levels,w) for j,v in zip(levels,w))
    need(k==F(sum(levels))/(2*prod(levels)*prod(i+j for i,j in combinations(levels,2))),
         "Cauchy kernel")
    need(k==F(29,5728320) and k>0,"contact coefficient")
    # If the shared singlet weight or the vacuum term is lost the shift changes.
    shared = sum(-w/(j+3) for j,w in [(9,F(1,4)),(17,F(3,4))])
    need(8*(shared+F(1,18))==-F(1,45),"hexagons")
    need(F(2,12)-F(1,20)==F(7,60) and F(1,12)+F(1,12-24)==0,"squares")
    return k, list(map(str,w))


labels = tuple(k for k in product(range(2),repeat=3) if 0<sum(k)<3)


def incidence(n):
    # Construct the dual triangles on a torus of side 2n. Axial bonds are
    # distinguished by midpoints even if their endpoints are the same pair.
    add = lambda u,v:tuple((a+b)%(2*n) for a,b in zip(u,v))
    corners = list(product(range(0,2*n,2),repeat=3))
    graph,contacts = defaultdict(Counter),Counter()
    rows = []
    for u in corners:
        for s in product((-1,1),repeat=3):
            v = add(u,s)
            incident = []
            opposite = []
            for a,b in ((u,v),(v,u)):
                for j in range(3):
                    d = tuple((1 if a==u else -1)*s[i]*int(j==i) for i in range(3))
                    mid = add(a,d)
                    other = add(mid,d)
                    need(all((i-j)%(2*n) in (1,2*n-1) for i,j in zip(other,b)),
                         "diagonal neighbor")
                    incident.append(mid)
                    opposite.append((other,b) if a==u else (b,other))
            need(len(set(incident))==len(set(opposite))==6,"six neighbors")
            contacts.update(incident)
            rows.append(set(incident))
            for a,b in product(incident,repeat=2):
                if a!=b:
                    graph[a][b]+=1
    need(len(contacts)==6*n**3 and set(contacts.values())=={8},"contacts")
    for u in graph:
        lab = tuple(t%2 for t in u)
        steps = Counter()
        for v,m in graph[u].items():
            step = tuple((b-a+n)%(2*n)-n for a,b in zip(u,v))
            steps[step]+=m
        target = Counter()
        for lab2 in labels:
            if lab!=lab2:
                changes = [(-1,1) if a!=b else (0,) for a,b in zip(lab,lab2)]
                for delta in product(*changes):
                    target[delta]=8//prod(map(len,changes))
        need(steps==target,"primitive displacement multiplicities")
        need(sum(steps.values())==40,"row degree")
    # Distinct hexagons do not induce identical marked sectors.
    need(len({frozenset(row) for row in rows})==8*n**3,"repeated mark")
    return [n,len(graph),len(rows)]


def seam():
    results=[]
    for j in range(4):
        sizes = sorted(Counter(t[:j] for t in labels).values())
        results.append(sizes)
    need(results==[[6],[3,3],[1,1,2,2],[1,1,1,1,1,1]],"seam blocks")
    # Equivalent cells across each seam have diagonal signs on the six labels.
    for u,v in product(labels,repeat=2):
        for i in range(3):
            need((-1)**(u[i]+v[i])==(-1)**abs(u[i]-v[i]),"basis twist")
    return results


def control(k):
    X,Y=128,1024
    R=F(3,10)
    need(F(16,X)+F(128,Y)+F(2,9)*R**2<R and 4*R/9<1,"log disk")
    delta=6*2*R/9
    diff=delta/(1-delta)
    C=3*(1+diff)/(1-diff)
    need(delta==F(2,5) and diff==F(2,3) and C==15,"Riesz bound")
    z=F(1,10**11)
    # Majorant of derivative series with a cubic weight. Ratio after j=2.
    need(F(4,3)*F(8,7)**3 < 3,"tail")
    err=C*X**2*Y**2*3*7**3*z**2/(8*k*(1-3*z))
    need(0<err<F(1,1000),"symbol")
    need(100*z*(F(3,X)+F(10,Y))<1,"physical domain")
    return str(err)


def row(t):
    i,j,k=t
    return (1+i)*(j+k)+i*j*k


def slacks():
    # Identity of cubic polynomials by four distinct interpolating points.
    cases=0
    for r in (F(0),F(1,4),F(1,2),F(1)):
        for flags in product(range(2),repeat=3):
            m=sum(flags)
            values=[r if t else F(1) for t in flags]
            slack=5+F(m,3)*(row([r]*3)-5)-row(values)
            ref=[0,(r+4)/3,(2*(r+1) if flags[0] else 2*r+5)/3,0][m]
            need(slack==ref*(1-r)**2,"multiaffine vertex")
            if 0<m<3 and r<=F(1,2):
                need(slack>=F(1,12),"mixed corner margin")
            cases+=1
    eps=F(1,1000)
    need(F(1,12)-6*eps>F(1,14) and F(2,3)>6*eps,"robust margins")
    need((F(22,7)**2)/8 < F(5,4),"half angle")
    return cases


def finite_ratios():
    # Check the actual sampled endpoints without replacing an odd seam by pi.
    probes=0
    for n in range(2,20):
        h=n//2
        q=2*pi*h/n
        r=cos(q/2)
        opt=(5-row([r]*3))/(3*q*q)
        for t in product(range(h+1),repeat=3):
            if not any(t):
                continue
            c=[cos(pi*j/n) for j in t]
            vals=[row(c[i:]+c[:i]) for i in range(3)]
            d2=sum((2*pi*j/n)**2 for j in t)
            if min(t)==h:
                need(abs((5-max(vals))/d2-opt)<1.e-12,"endpoint")
            else:
                need((5-max(vals))/d2>opt,"strict ratio")
            probes+=1
    return probes


def run():
    k,w=moments()
    return dict(marked=w,hopping=str(-k),tori=[incidence(n) for n in (2,3,4,5)],
                blocks=seam(),derivative_majorant=control(k),vertices=slacks(),
                grid_points=finite_ratios())


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
