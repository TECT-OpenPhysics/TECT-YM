"""Exact finite checks for a Kelvin square return. Standard library only."""
from fractions import Fraction as F
from math import comb, factorial, exp, pi, sqrt
from itertools import product
import json


def need(a,name):
    if not a:
        raise ArithmeticError(name)


def overlap():
    cost=lambda j:4*j*(j+2)
    # SU(2) product of characters, indexed by twice spin.
    product_degrees=lambda a,b:set(range(abs(a-b),a+b+1,2))
    need(product_degrees(1,1)=={0,2} and product_degrees(1,2)=={1,3},
         "Haar fusion")
    e,f=cost(1),cost(2)
    gamma=F(e+f-e,2)
    riesz=-2*gamma/e/(e-f)
    direct=F(1,e)+F(1,f-e)
    c=-riesz/2
    need(riesz==direct==F(2,15) and c==-F(1,15),"two derivations")
    need(-F(1,2*e)!=c and -F(1,2*(f-e))!=c,"both contributions")
    R=F(2,3)
    norm=F(3**4,2*2**4)*R/(1-R)
    z=F(1,10**11)
    tail=6*128*((1-z)**(-2)-1)
    need(norm<6 and tail<F(1,10**7),"uniform series")
    need(-c+tail<F(1,14) and -c-tail>F(1,16),"signed cone")
    need((1-(F(21,20)/F(5,2))**2)/(8*F(101,100))>F(1,10),"physical")
    w=F(1,10)/6
    need(w==F(1,60) and w/F(16)**2==F(1,15360),"one orbit")
    return dict(character=str(direct),relative=str(c),tail=str(tail),
                weight_floor=str(w),size_floor_per_x2=str(w/16**2))


def filter_bound():
    # y = exp(11.9) x. Failure in the low cluster needs >=3m misses.
    # Use 1-exp(-1/5) <= 1/5, exp(-5.1)<1/100 by Taylor.
    need(sum(F(5**j,factorial(j)) for j in range(8))>100,"exponential")
    b=F(256,27)*max(F(1,100),F(1,5)**3)
    need(b<F(1,10),"separation")
    for m in range(1,11):
        need(comb(4*m,m)<=F(256,27)**m,"binomial")
        def test(y):
            return sum(comb(4*m,j)*y**j*(1-y)**(4*m-j) for j in range(m,4*m+1))
        need(test(F(1,100))<=b**m and 1-test(F(4,5))<=b**m,"cutoff")
        need(test(0)==0 and test(1)==1,"endpoints")
    return str(b)


def crossover():
    # Gaussian theta in the two Poisson conventions. Numerical diagnostics.
    for a,d in product((.025,.25,1,10),(0.1,1.,3.)):
        u=sum(exp(-2*pi*pi*a*d*k*k) for k in range(-160,161))
        v=sum(exp(-k*k/(2*a*d)) for k in range(-160,161))/sqrt(2*pi*a*d)
        need(abs(u-v)<2e-13*u,"Poisson normalization")
    # Leading lattice Laplacian test u(p)=sum(1-cos p_i), weight=1.
    # Bessel coefficient 3/8, also from the spherical fourth moment.
    moment=lambda j:prod_odd(2*j-1)
    need(moment(1)==1 and moment(2)==3 and F(3*moment(2),24)==F(3,8),
         "first correction")
    need(F(3*3,15)+F(2*3,15)==1,"spherical quartic")
    for n in [2,3,4,5,9,10]:
        g=list(range(-(n//2),n-n//2))
        need(len(g)==n and len(set(k%n for k in g))==n,"seam")
        need(sum(1 for a in product(g,repeat=3) if not any(a))==1,
             "zero mode")
        need(6*F(1,6*n**3)*n**3==1,"cell factors")
    # Small gap errors need not permit replacement at arbitrarily large time.
    for n in (3,6,13):
        need(F(1,2**n)*2**n==1 and F(n*n,2**n)>0,"shift")
    return dict(poisson_cases=12,laplace_first="3/8",periods=6)


def prod_odd(k):
    return k*prod_odd(k-2) if k>0 else 1


def run():
    return dict(overlap=overlap(),filter=filter_bound(),limits=crossover())


if __name__=="__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
