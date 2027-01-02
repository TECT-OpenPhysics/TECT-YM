"""Small algebra and adversarial tests for the fixed-scale path comparison."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import prod
import json


def need(test, name):
    if not test:
        raise ArithmeticError(name)


def mul(a,b):
    r=Counter()
    for x,u in a.items():
        for y,v in b.items():
            r[tuple(i+j for i,j in zip(x,y))]+=u*v
    return {k:v for k,v in r.items() if v}


def waves():
    zero=(0,0,0)
    shifts={v:F(1,4) for v in product((-1,0,1),repeat=3) if v.count(0)==1}
    need(len(shifts)==12 and mul(shifts,shifts)[zero]==F(3,4),"waves")
    at=lambda s:sum(w*prod(u for i,u in zip(k,s) if i) for k,w in shifts.items())
    need(sorted(at(s) for s in product((-1,1),repeat=3))==[-1]*6+[3]*2,"peaks")
    # The quarter-period drop at a fixed positive contrast.
    e=F(1,100)
    drop=((1+3*e)**2-(1+e)**2)/(1+F(3,4)*e**2)
    need(drop>4*e and (1+3*0)**2-(1+0)**2==0,"contrast")
    for n in (1,2,3,5,17,100):
        v=(0,n,n)
        modes={tuple(n*i+j for i,j in zip(k,v)):w for k,w in shifts.items()}
        modes[v]=1
        need(max(abs(i) for k in modes for i in k)==2*n,"replication")
        need(max(abs(i) for k in mul(modes,modes) for i in k)==4*n,
             "projection counterexample")
        # Distinct jets for pairs, with the worst mixed-Hessian rank loss.
        m=(4*n+1)**3
        need(2*m-48-2>=3,"rank")
        need(tuple(F(u,n) for u in v)==(0,1,1),"physical frequency")
    return str(drop)


def projection():
    # Positive frequencies in the analytic polynomial give zero sixth mean.
    def power(p,j):
        q={(0,):1}
        for _ in range(j):
            q=mul(p,q)
        return q
    u={(1,):F(1,2),(-1,):F(1,2),(2,):1,(-2,):1}
    iv={k:(v if k[0]>0 else -v) for k,v in u.items()}
    plus={k:u[k]+iv[k] for k in u}
    need(power(plus,6).get((0,),0)==0,"zero mode")
    terms=[mul(power(u,6-i),power(iv,i)).get((0,),0) for i in (0,2,4,6)]
    need(sum(t*w for t,w in zip(terms,[1,15,15,1]))==0,"even terms")
    need(5**6>1+15*5**2+15*5**4,"sixth bound")
    for n in (1,2,5,9):
        for j in range(-4*n,4*n+1):
            need(int(j>=-n)-int(j>=n+1)==int(abs(j)<=n),"sharp projector")
    need(1-F(5,6)==F(1,6) and F(1,6)+F(1,6)+F(1,6)<F(5,6),
         "time and cubic powers")
    return list(map(str,terms))


def lap(p):
    # S^3 radial Laplacian on powers of the real quaternion coordinate.
    r=Counter()
    for j,a in p.items():
        if j>=2:
            r[j-2]+=a*j*(j-1)
        r[j]-=a*j*(j+2)
    return {j:a for j,a in r.items() if a}


def times(a,b):
    return {k[0]:v for k,v in mul({(i,):x for i,x in a.items()},
                                 {(i,):x for i,x in b.items()}).items()}


def bracket():
    f={0:1,2:-1}
    a,b=lap(times(f,f)),times(f,lap(f))
    # Four edges and the 1/2 in the generator, in units tau=1.
    r={j:2*(a.get(j,0)-2*b.get(j,0)) for j in set(a)|set(b)}
    need(r=={0:0,2:16,4:-16},"quadratic variation")
    # Integrate powers by the stationary recursion for the radial operator.
    h={0:F(1)}
    for j in (2,4,6,8):
        h[j]=F(j-1,j+2)*h[j-2]
        need(sum(h[i]*a for i,a in lap({j:1}).items())==0,"Haar")
    mean=sum(h[j]*u for j,u in r.items())
    need(mean==2,"free mean")
    # Finite variation has vanishing squared increments, including the
    # non-Lipschitz trajectory t^(1/3) with derivative in L^(6/5).
    for j in range(1,26):
        n=2**j
        need(F(1,n**2)*n==F(1,n) and F(1,n)<1,"time mesh")
    need(F(2,3)*F(6,5)<1,"singular speed")
    return dict(radial=r,free_mean=str(mean))


def run():
    return dict(relative_drop=waves(),hilbert_terms=projection(),wilson=bracket())


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
