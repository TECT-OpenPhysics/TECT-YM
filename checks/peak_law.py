"""Reproduce finite tests for peak incidence and Wilson column smoothing."""
import sys
import json
from pathlib import Path
from fractions import Fraction as Q
from itertools import product
import math
import cmath
sys.path.insert(0, str(Path(__file__).resolve().parent))
import face_time as f
from face_time import check, diff, dot, edges, cross, det, frame, vector, around


def rank(a):
    a = [list(map(Q, row)) for row in a]
    i = 0
    for col in range(len(a[0])):
        p = next((j for j in range(i, len(a)) if a[j][col]), None)
        if p is not None:
            a[i], a[p] = a[p], a[i]
            pivot = a[i][col]
            a[i] = [x/pivot for x in a[i]]
            for j in range(i+1, len(a)):
                a[j] = [x-a[j][col]*y for x,y in zip(a[j],a[i])]
            i += 1
    return i


def jets():
    # Direct real Fourier interpolation on quarter turns.
    def r(k, sites):
        co = (1,0,-1,0)
        ws = list(product(range(-k,k+1),repeat=3))
        rows = []
        for p in sites:
            rows.append([co[dot(p,w)%4] for w in ws])
            for j in range(3):
                rows.append([w[j]*co[(dot(p,w)+1)%4] for w in ws])
        # Sine columns. Same values at a different phase.
        for j,p in enumerate(sites):
            rows[4*j].extend(co[(dot(p,w)-1)%4] for w in ws)
            for i in range(3):
                rows[4*j+i+1].extend(w[i]*co[dot(p,w)%4] for w in ws)
        return rank(rows)

    o = (0,0,0)
    pair = (o,(2,2,2))
    line = (o,(1,0,0))
    three = line + ((2,0,0),)
    got = [r(k,x) for k,x in [(1,pair),(1,line),(2,line),(2,three),(3,three)]]
    check(got == [8,7,8,11,12], "rank stress")
    for k,m in [(1,2),(2,2),(3,3)]:
        check(2*(2*k+1)**3-24*m-2 >= 3, "rank reserve")
    # Twelve signed (110) vectors. Check extrema against all mixed corners.
    waves = [v for v in product(range(-1,2),repeat=3) if dot(v,v)==2]
    check(len(waves)==12, "bcc")
    for t in product((-1,1),repeat=3):
        val = sum(math.prod(t[i] for i,j in enumerate(v) if j) for v in waves)
        check(val == 4*sum(t[i-1]*t[i] for i in range(3)), "wave factor")
        check((val==12)==(len(set(t))==1), "peaks")
    return got


def near_node():
    words = f.paths()
    o = words[0][0]
    check(f.private_edges(words)==[2,4,4],"private edges")
    rows = f.areas(words)
    check(det(rows)==36,"area determinant")
    def image(p):
        u = diff(p,o)
        return tuple(Q(x)/(sum(u)-Q(5,2)) for x in u)
    ratios = []
    for w,d in zip(words,rows):
        v = [sum(t)/2 for t in zip(*(cross(image(x),image(y)) for x,y in edges(w)))]
        b = dot(v,d)/dot(d,d)
        check(all(t==b*j for t,j in zip(v,d)), "row orientation")
        ratios.append(b)
    check(ratios==[Q(12,5),Q(4,25),-Q(52,135)],"projective reversal")
    lead = det(rows)*math.prod(ratios)
    check(lead<0, "negative determinant")
    def observed(offset,h):
        def z(p):
            i,j,k = diff(p,o)
            return [h*x/(i+j+k-offset) for x in (i+1j*j,k)]
        t = {x:frame(z(x)) for w in words for x in w}
        return det([vector(around(t,w)) for w in words])/h**6
    for h in (.01,.006,.003):
        check(abs(observed(2.5,h)/float(lead)-1)<.001, "polar reversal")
        check(observed(-2,h)>0, "opposite control")
    return dict(ratios=list(map(str,ratios)),leading=str(lead),polar_tests=6)


def alias_test():
    # Aliased modes add coherently. Compare the exact grid transform and
    # a regrouped finite sum at a translated origin, for two differences.
    count = 0
    for n in (3,4,7,8,13,16):
        h = math.pi/(2*n)
        u,v = (0,1,-1),(4,0,0)
        modes = [(1,1,0),(n+1,1,0),(1,-2*n+1,0),(-n,n,0),
                 (-1,2,1),(-n//2,n//2,2),(5*n,3*n,-4*n)]
        for order in (1,2):
            coeff = {}
            for i,k in enumerate(modes):
                a = (1+1j*i)/(1+dot(k,k))
                t = a*cmath.exp(.017j*sum(k))*(cmath.exp(1j*h*dot(k,u))-1)
                if order==2:
                    t *= cmath.exp(1j*h*dot(k,v))-1
                coeff[k] = t
            bins = {}
            for k,a in coeff.items():
                key = tuple(x%n for x in k)
                bins[key] = bins.get(key,0)+a
            grid = sum(abs(sum(a*cmath.exp(4j*h*dot(p,k)) for k,a in coeff.items()))**2
                       for p in product(range(n),repeat=3))/n**3
            check(abs(grid-sum(abs(x)**2 for x in bins.values()))<1.e-11,"aliases")
            check(len(bins)<len(modes),"stress includes collisions")
            count += 1
    # An order-three variation is attainable with bounded H^2 data.
    # z = (sin y + i sin z (1 + sin(k x)/k), 0) would have too large
    # a norm. Use an additive high frequency with amplitude k^-2.
    def amplitude(n,i):
        h = math.pi/(2*n)
        k = n//4
        def z(p):
            x,y,t = (h*q for q in diff(p,f.P[0]))
            return [math.sin(y)+1j*(math.sin(t)+math.cos(k*(x+t+4*i*h))/k**2),0]
        w = around({p:frame(z(p)) for p in f.P},f.P)
        phase = sum(cmath.phase(1+z(u)[0]*z(v)[0].conjugate()) for u,v in edges(f.P))
        val = abs(w[0][0]-w[1][1])/2
        check(abs(val-abs(math.sin(phase/2)))<1.e-15, "scalar polar check")
        return val
    vals = []
    for n in (128,256,512,1024):
        x,y = (amplitude(n,i) for i in (0,1))
        vals.append(abs(y-x)/(math.pi/(2*n))**3)
    check(min(vals)>1 and max(vals)<10 and abs(vals[-1]-vals[-2])<.01,"cubic scale")
    target = 128*math.sin(math.pi/8)/math.pi**2
    check(abs(vals[-1]-target)<.0001 and all(abs(t-target/2)>2 for t in vals),
          "two opposite vertices")
    return dict(aliases=count,cubic_probes=len(vals),scalar_polar=2*len(vals),
                cubic_limit="128*sin(pi/8)/pi^2")


def column():
    for L in range(1,65):
        a = [1-Q(abs(i),L) for i in range(-L,L+1)]
        check(sum((x-y)**2 for x,y in zip(a,a[1:]))==Q(2,L),"Dirichlet sum")
        check(sum(x*x for x in a)==Q(2*L*L+1,3*L),"central row once")
    # Actual S^3 rotations, arbitrary pinned fields, both signs.
    n = 0
    for L in (1,2,4,11):
        vec = lambda i:[math.cos(.3*i)/math.sqrt(2),math.sin(.3*i)/math.sqrt(2),
                        math.sin(.67*i)/math.sqrt(2),math.cos(.67*i)/math.sqrt(2)]
        q = [vec(i) for i in range(-L,L+1)]
        for b,t in ((0,0),(0,16),(.125,8),(11,3)):
            def log_density(angle):
                out = []
                for j,(w,x,y,z) in enumerate(q):
                    r = angle*(1-abs(j-L)/L)
                    c,s = math.cos(r),math.sin(r)
                    out.append([w*c-x*s,x*c+w*s,y*c-z*s,z*c+y*s])
                check(out[0]==q[0] and out[-1]==q[-1],"endpoint")
                return (sum(b*dot(vec(j+3),out[j]) for j in range(1,2*L))
                        +sum(t*dot(x,y) for x,y in zip(out,out[1:])))
            for r in (.012,.54,1.,3.):
                J = 2*t/L + b*(2*L*L+1)/(3*L)
                check(2*log_density(0)-log_density(r)-log_density(-r)<=J*r*r+1.e-12,
                      "opposite rotations")
                n += 1
    # Counterexample to using three-dimensional ball volume for a thin shell.
    r = Q(1,4)
    def volume(u):
        return r*r*u+u**3/3+r*u*u
    check(volume(Q(1,1000)) > 10000*Q(1,1000)**3, "annulus")
    return dict(tents=64,rotation_tests=n)


def run():
    return dict(jets=jets(),node=near_node(),sampling=alias_test(),wilson=column())


if __name__ == "__main__":
    print(json.dumps(run(),sort_keys=True,indent=2))
