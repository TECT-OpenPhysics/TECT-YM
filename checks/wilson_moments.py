"""One-face tests. Exact rational checks, no Markov samples or external files."""
from fractions import Fraction as F
from math import comb, factorial
from itertools import product
import json

if not __debug__:
    raise SystemExit("Assertions must be enabled")


def certificate(B, m):
    """Lower bound on E_P S_m - E_W S_m for nonnegative cosine moments P."""
    if type(m) is not int or m<1 or not isinstance(B,(int,F)) or B<0:
        raise ValueError('need a nonnegative rational budget and a positive integer order')
    B = F(B)
    product_bound = F(1)
    for j in range(1,m+1):
        product_bound *= B/(B+4*j)
    series_bound = (B/2)**(2*m)/factorial(2*m+1)
    return (1-(2*m+1)*min(product_bound,series_bound))/(2*m)


def choose(B):
    return next(j for j in range(1,int(B)+2) if certificate(B,j)>0)


def scalar_moment(k):
    return F(0) if k%2 else F(comb(k,k//2),4**(k//2)*(1+k//2))


def joint(i,j):
    # E[x^i y^j] for two orthogonal coordinates of a Haar unit quaternion.
    if i%2 or j%2:
        return F(0)
    a,b=i//2,j//2
    return F(factorial(2*a)*factorial(2*b),
             4**(a+b)*factorial(a)*factorial(b)*factorial(a+b+1))


def character_coefficient(n,k,c,s):
    # Coefficient of r^k/k! in E[U_n(c x+s y) exp(r x)].
    value=F(0)
    for j in range(n//2+1):
        deg=n-2*j
        value+=(-1)**j*comb(n-j,j)*2**deg*sum(
            comb(deg,a)*c**a*s**(deg-a)*joint(k+a,deg-a) for a in range(deg+1))
    return value


def un(n,x):
    p,q=0,1
    for _ in range(n):
        p,q=q,2*x*q-p
    return q


def tn(n,x):
    p,q=1,x
    for _ in range(n):
        p,q=q,2*x*q-p
    return p


def series_test():
    count=0
    for c,s in [(1,0),(0,1),(F(-3,5),F(4,5)),(F(5,13),F(-12,13))]:
        assert c*c+s*s==1
        for n in range(11):
            assert abs(un(n,c))<=n+1
            if n%2==0:
                assert un(n,c)==1+2*sum(tn(2*j,c) for j in range(1,n//2+1))
            for k in range(18):
                h=k-n
                expected=F(0) if h<0 or h%2 else F(factorial(k),2**k*factorial(h//2)*factorial(h//2+n+1))*un(n,c)
                assert character_coefficient(n,k,c,s)==expected
                count+=1
    return count


def tilted(B,terms=90):
    # Intervals for unnormalized 0th, first and second moments.
    assert 0<=B<=16 and terms>=40
    tail=B**(terms+1)/factorial(terms+1)/(1-B/(terms+2))
    return [sum(B**k*scalar_moment(k+i)/factorial(k) for k in range(terms+1))
            for i in range(3)],tail


def variance_test():
    count=0
    for b in range(65):
        x=F(b,4)
        (z,m,y),tail=tilted(x)
        assert tail<F(1,10**28)
        longitudinal=y/(z+tail)-((m+tail)/z)**2
        transverse=(1-(y+tail)/z)/3
        floor=3/((3+2*x)*(4+x))
        assert min(longitudinal,transverse)>=floor
        # Exact bound on E T_2 at a rational aligned tilt.
        if x==8:
            assert 2*y/(z+tail)-1>0
        for order in range(1,7):
            # Evaluate the independent positive Bessel series with a geometric tail.
            n=2*order+1
            vs=[(x/2)**(n-1+2*j)/factorial(j)/factorial(n+j) for j in range(52)]
            bound=sum(vs)+vs[-1]*F(64,52*52-64)
            r=F(1)
            for j in range(1,order+1):
                r*=x/(x+4*j)
            assert bound/z<=r
            count+=1
    return count


def phase_test():
    # Exact root sums in Z_K. A joint weight with interacting phases and
    # a third term, using (1+cos)^2 factors of nonnegative Fourier type.
    checks=0
    for K,values in [(2,[1,-1]),(3,[1,F(-1,2),F(-1,2)]),
                     (4,[1,0,-1,0]),(6,[1,F(1,2),F(-1,2),-1,F(-1,2),F(1,2)])]:
        def cs(j):
            return F(values[j%K])
        def weight(i,j):
            return (1+cs(i))**2*(1+cs(i-j))**2*(1+cs(j))**2
        z=sum(weight(i,j) for i,j in product(range(K),repeat=2))
        # Fourier coefficients of (1+cos)^2, with aliases retained.
        poly={k-2:F(c,4) for k,c in enumerate([1,4,6,4,1])}
        for power in range(1,15):
            direct=sum(weight(i,j)*cs(power*(i+j)) for i,j in product(range(K),repeat=2))
            via_sum=K*K*sum(poly[a]*poly[b]*poly[c] for a,b,c in product(poly,repeat=3)
                            if (a+b+power)%K==(c-b+power)%K==0)
            assert direct==via_sum and 0<=direct<=z
            checks+=1
    # A twisted single phase has the opposite sign. Positivity of a
    # probability alone is insufficient. Haar reweighting also escapes.
    assert sum((1-cs(2*i))*cs(2*i) for i in range(6))<0
    assert 2*scalar_moment(2)-1==F(-1,2)
    assert tn(2,0)==-1 and tn(2,1)==1
    return checks


def run():
    tests=dict(haar_coefficients=series_test(),tilt_bounds=variance_test(),
               phase_character_tests=phase_test())
    examples=[]
    for B in [0,1,2,3,4,8,16,32,64,256,1024]:
        k=choose(B)
        gap=certificate(B,k)
        assert gap>0 and k<=B+1
        assert all(certificate(B,j)<=0 for j in range(1,k))
        assert certificate(B,B+1)>0
        lips=F(2*(k+1)*(2*k+1),3)
        examples.append(dict(B=B,order=k,max_winding=2*k,
                             gap_floor_millionths=int(gap*10**6),
                             wasserstein_floor_billionths=int(gap/lips*10**9)))
    assert certificate(0,1)==F(1,2)
    assert certificate(2,1)==F(1,4)
    assert certificate(3,1)<=0 and certificate(3,2)>0
    assert F(3,(3+2*2)*(4+2))==F(1,14)
    return dict(**tests,examples=examples)


if __name__=='__main__':
    print(json.dumps(run(),indent=2,sort_keys=True))
