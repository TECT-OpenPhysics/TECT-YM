"""Finite controls for exact native-grid readings. Standard library only."""
from fractions import Fraction as F
from itertools import product
from collections import Counter
import json


def need(c,label):
    if not c:
        raise ArithmeticError(label)


def modes(n,k):
    m=4*n
    grid=Counter(i%m for i in range(-k*n,k*n+1))
    need(len(grid)==m and min(grid.values())>=1,"full value rank")
    need(max(grid.values())<=1+k//2,"bounded alias count")
    hidden=[]
    for j in range(4):
        a=(2*n,j,0)
        b=(-2*n,j,0)
        need(max(map(abs,a+b))<=k*n,"hidden bandwidth")
        need(all((x-y)%m==0 for x,y in zip(a,b)),"hidden samples")
        hidden.extend([a,b])
    need(len(set(hidden))==8,"independent")
    for u in product((-k*n,k*n),repeat=3):
        for v in hidden:
            need(max(abs(x+y) for x,y in zip(u,v))<=2*k*n,"doubled box")
    need(max(grid.values())*m>=2*k*n+1,"count")
    return [n,k,min(grid.values())**3,max(grid.values())**3]


def slice_checks():
    # The mixed minor is 4 complex by 4 complex, rank 8 over the reals.
    d=16
    rank=d//2-2
    need(rank==6 and rank//2>=2,"sign")
    need(d-2-2==12 and (d-1)-(d-3)==2,"small radius")
    need(F(3*d,2)-F(3*12,2)==6,"Gaussian cost")
    need(6+12+3*F(9,2)==F(63,2),"polynomial power")
    # Shift recurrence test including roots on the unit circle.
    for L in (1,4,19):
        for r in (F(-2),F(-1),F(0),F(1,3),F(1),F(7)):
            a=[F((j+1)%5-2) for j in range(L)]
            g=[u-r*v for u,v in zip([0]+a,a+[0])]
            need(L*L*sum(v*v for v in g)>=max(1,r*r)*sum(u*u for u in a),
                 "multiplication")
    return str(F(63,2))


def patch():
    a=[(2,1,0),(2,0,1),(2,-1,0),(2,0,-1)]
    need(len(set(a))==4 and all(sum((u-v)**2 for u,v in zip(a[i-1],a[i]))==2
                                   for i in range(4)),"native square")
    diff={tuple(i-j for i,j in zip(u,v)) for u,v in product(a,repeat=2)}
    need(len(diff)==9,"packing count")
    for n in (2,3,4):
        m=4*n
        occupied=set()
        count=0
        for j in product(range(m),repeat=3):
            z={tuple((x+y)%m for x,y in zip(j,v)) for v in a}
            if occupied.isdisjoint(z):
                occupied.update(z)
                count+=1
        need(count*len(diff)>=m**3,"maximal packing")
    need(len({j%4 for j in range(-1,2)})<4,"lost value rank")
    return len(diff)


def radial():
    # q=cos theta Haar class law (2/pi) sin^2 theta d theta.
    # A degree j costs 4*j*(j+2)/(2 tau). At tau=1 the radial
    # transition times Haar is bounded by C h^(-1/2) sin(theta').
    # Size derivative loses a cosine, controlled separately.
    a=F(3,4)
    b=F(1,8)
    need(a-b-F(1,2)==F(1,8),"radial strip")
    # With field bound 1/delta and overlap >=delta the normalized
    # overlap is >=delta^3. Polar factor costs delta^-3 by Sylvester.
    need(1-a-4*F(1,32)==F(1,8),"increment rate")
    need(6*F(1,2)==3 and 2*(1-F(1,2))==1,"Gaussian small ball")
    for j in range(1,37):
        need((j+1)**2-1==j*(j+2),"radial exponent")
    return dict(threshold="3/4",power="1/8",cut="1/32")


def run():
    return dict(aliases=[modes(n,k) for n,k in product((2,3,5),(2,3,4,9))],
                slice_power=slice_checks(),difference_count=patch(),rates=radial())


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
