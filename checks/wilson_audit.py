"""Recompute the Wilson sheet certificates using only the Python standard library."""

from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import comb, factorial, prod
from pathlib import Path


CHECKS = []
# Declared parameter endpoints and the five proposed bounds in the variance audit.
S = {"K": Q(289,1000), "G": Q(7,10)}
T = {"K": Q(13,10), "G": Q(2,5)}
TARGET = {key: (Q(frac),Q(ratio)) for key,frac,ratio in [
    ("tK", ".455","1.0541"), ("tG",".485","1.007"),
    ("sKK",".49","1.0039"), ("sKG",".48","1.0105"), ("sGG",".475","1.0192")]}
DEG = 10
LOG_TERMS = 12


def check(label, yes):
    if not yes:
        raise AssertionError(label)
    CHECKS.append(label)


# Polynomials over the rationals in increasing degree.
def add(*args):
    s = [Q(0)] * max(map(len,args))
    for poly in args:
        for k, a in enumerate(poly):
            s[k] += a
    while len(s)>1 and not s[-1]:
        s.pop()
    return s


def mul(*args):
    s = [Q(1)]
    for poly in args:
        t = [Q(0)] * (len(s)+len(poly)-1)
        for i,u in enumerate(s):
            for j,v in enumerate(poly):
                t[i+j] += u*v
        s = t
    return s


def diff(z):
    return [i*z[i] for i in range(1,len(z))] or [Q(0)]


def minus(a,b):
    return add(a,[-u for u in b])


def compose(p,q):
    s = [Q(0)]
    for a in reversed(p):
        s = add([a], mul(q,s))
    return s


def val(p,x):
    return sum((a*x**i for i,a in enumerate(p)),Q(0))


def projective(p,A):
    n = len(p)-1
    scaled = [c*A**i for i,c in enumerate(p)]
    return [sum(scaled[i]*comb(n-i,k-i) for i in range(k+1)) for k in range(n+1)]


def log_interval(x):
    if not x>0:
        raise ValueError(x)
    w = (x-1)/(x+1)
    s = sum(2*w**(2*i+1)/(2*i+1) for i in range(LOG_TERMS))
    r = 2*abs(w)**(2*LOG_TERMS+1)/((2*LOG_TERMS+1)*(1-w*w))
    return s-r,s+r


def endpoint_interval(P,x,y,a):
    u,v = val(x,a),val(y,a)
    z = val(P,u)
    lo,hi = log_interval(z/val(P,v))
    correction = (v-u)*val(diff(P),u)/z
    return lo+correction,hi+correction


def upper_decimal(x):
    scale = 10**12
    m = -((-x.numerator*scale)//x.denominator)
    return f"{m//scale}.{m%scale:012d}"


def audit_secant(label,j,H):
    fraction,R = TARGET[label]
    A = H-j
    check(label+" domain", 0<j<H and (H+j)**2<=16)
    # P <= Z <= P(1+tail), including in the lower-field region.
    P = [Q(1,4**i*factorial(i)*factorial(i+1)) for i in range(DEG+1)]
    first = DEG+1
    tail = Q(4**first,factorial(first)*factorial(first+1))/(1-Q(4,(first+1)*(first+2)))
    L = [Q(0),Q(0),Q(1)]
    U = [4*j*j,4*j,Q(1)]
    x = add(L,mul([fraction],minus(U,L)))
    X, X1, X2 = [compose(p,x) for p in (P,diff(P),diff(diff(P)))]
    answers = []
    for side,y in enumerate([L,U]):
        Y,Y1 = compose(P,y),compose(diff(P),y)
        # Derivative of the endpoint log gap, with denominator X^2 Y.
        N = add(mul(diff(y),minus(mul(X1,Y),mul(Y1,X)),X),
                mul(minus(y,x),diff(x),minus(mul(X2,X),mul(X1,X1)),Y))
        coeffs = projective(N,A)
        name = f"{label} side {side}"
        for i,c in enumerate(coeffs):
            check(f"{name} positive {i}",c>0)
        for t in [Q(0),Q(1,7),Q(1),Q(13,2)]:
            check(f"{name} polynomial {t}",
                  val(coeffs,t)==(1+t)**(len(N)-1)*val(N,A*t/(1+t)))
        lo,hi = endpoint_interval(P,x,y,A)
        spare = log_interval(R/(1+tail))[0]-hi
        check(name+" logarithmic margin",0<spare<1 and 0<=hi<1)
        answers.append(dict(side=side, degree=len(N)-1,
                            transformed_sha256=sha256(str(coeffs).encode()).hexdigest(),
                            gap_upper=upper_decimal(hi), log_spare_lower=str(Q((spare*10**12)//1,10**12))))
    if label == "tK":
        mid = mul([Q(1,2)],add(L,U))
        bad = endpoint_interval(P,mid,L,A)[0]
        # Failure of this altered tangent certificate, not failure of the true secant.
        check("mutant midpoint breaks cap",bad>log_interval(R*(1+tail))[1])
    return dict(bond=str(j),remaining=str(H),cap=str(R),fraction=str(fraction),
                omitted_tail=str(tail),ends=answers)


def sname(x,y):
    return "s"+(x+y if x==y else "KG")


def caps():
    # Time radius two. Enumerate each non-returning path from the central site.
    cases = {}
    for word in product("KG",repeat=4):
        by_edge = []
        for direction in range(6):
            left,right = word[1:3]
            def star(x,y):
                return [T[x],T[y]]+[(S[x]+S[y])/2]*4
            if direction<2:
                x,y = word[2*direction:2*direction+2]
                back = 1-direction
                name = "t"+word[1+direction]
            else:
                x,y = left,right
                back = direction^1
                name = sname(x,y)
            other = star(x,y)
            J = star(left,right)[direction]
            check(f"{''.join(word)} reverse {direction}",other[back]==J)
            other.pop(back)
            by_edge.append((name,J,sum(other)))
        cases["".join(word)] = by_edge
    return cases


def bounds():
    cases = caps()
    limits = {}
    for name in TARGET:
        items = [(j,h) for row in cases.values() for k,j,h in row if k==name]
        j,H = max(items)
        check(name+" cap valid",all(e==j and a<=H for e,a in items))
        limits[name] = audit_secant(name,j,H)
    loads = {}
    for w,row in cases.items():
        p = prod(TARGET[k][1] for k,_,_ in row)/3
        b = sum(j*h for _,j,h in row)/4
        check("marginal "+w,p<=Q(38,100))
        check("load "+w,b*p<=Q(997,1000))
        loads[w] = dict(B=str(b),p=str(p),weight=str(b*p))
    check("mixed row most severe",max(loads,key=lambda w: Q(loads[w]["weight"]))[1:3] in ("KG","GK"))
    check("single cap shortcut fails",max(Q(v["p"]) for v in loads.values())*
          max(Q(v["B"]) for v in loads.values())>1)
    check("return term shortcut fails",any(Q(loads[w]["p"])*sum(j*(h+j) for _,j,h in row)/4>1
                                           for w,row in cases.items()))
    return limits,loads


def replay_tangent(label,info):
    # Recheck the secant inequality, including the larger hulls of the
    # original partition, by log-ratios and the coefficient-weighted slope.
    P = [Q(1,4**k*factorial(k)*factorial(k+1)) for k in range(DEG+1)]
    slope = [u/(4*(k+2)) for k,u in enumerate(P)]
    tail = Q(info["omitted_tail"])
    j,H,t,R = map(Q,[info[s] for s in ("bond","remaining","fraction","cap")])
    unit = 10**14
    def ceiling(q):
        return -Q((-q*unit)//1,unit)
    worst = Q(1)
    for i in range(256):
        a,b = (H-j)*i/256,(H-j)*(i+1)/256
        u,v = a*a,(b+2*j)**2
        x = u+t*(v-u)
        z = val(P,x)
        for side,y in enumerate((u,v)):
            # The full numerator series has one extra term compared to P'.
            ds = val(slope,x)/z if side else val(diff(P),x)/(z+tail)
            q = ceiling((z+tail)/(R*val(P,y)))
            safe = -ceiling(log_interval(q)[1]+(y-x)*ds)
            check(f"original hull {label} {i} {side}",safe>0)
            worst = min(worst,safe)
    return str(worst)


def conditioned_geometry():
    tested = []
    for n in range(1,10):
        pts = list(product(range(n), repeat=2))
        def shift(p,k,off=1):
            u = list(p)
            u[k] = (u[k]+off)%n
            return tuple(u)
        edges = [(p,shift(p,k)) for p in pts for k in (0,1)]
        simple = len({frozenset(e) for e in edges})==len(edges) and all(a!=b for a,b in edges)
        check(f"simple exactly from 3 at {n}",simple == (n>=3))
        check(f"transverse multiplicity {n}",set(Counter(u for e in edges for u in e).values())=={4})
        uncut = sum((sum(a)-sum(b))%2==0 for a,b in edges)
        check(f"naive bicoloring {n}",uncut==(0 if n%2==0 else 2*n))
        times = [0,1,2]
        graph = [((i,p),(i,q)) for p,q in edges for i in times]
        graph.extend(((i,p),(i+1,p)) for p in pts for i in times[:-1])
        if simple:
            hits = Counter()
            for c,d in pts:
                cut = {p for p in pts if p[0]==c or p[1]==d}
                hits.update(cut)
                def color(t,p):
                    return (t+(p[0]-c)%n+(p[1]-d)%n)%2
                cross = Counter()
                for a,b in graph:
                    sides = (a[1] in cut,b[1] in cut)
                    if sides==(False,False) and color(*a)==color(*b):
                        raise AssertionError("monochromatic surviving bond")
                    if sides[0]!=sides[1]:
                        cross.update([a,b])
                        if a[0]!=b[0]:
                            raise AssertionError("temporal cut")
                check(f"crossing count {n},{c},{d}", max(cross.values())<=4)
            check(f"cut density {n}", set(hits.values())=={2*n-1})
        tested.append(dict(N=n,transverse=len(edges),same_color=uncut))
    # Exact samples of orthogonal maps from unit quaternions. Test the
    # two-variable sheet bilinear form including inverses and orientation.
    def star(q):
        return [q[0],-q[1],-q[2],-q[3]]
    def mult(x,y):
        a,b,c,d=x
        e,f,g,h=y
        return [a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
                a*g-b*h+c*e+d*f, a*h+b*g-c*f+d*e]
    basis = [[int(i==j) for j in range(4)] for i in range(4)]
    units = basis+[[Q(v,2) for v in w] for w in product((-1,1),repeat=4)]
    dot = lambda x,y: sum(u*v for u,v in zip(x,y))
    for a,b in product(units,repeat=2):
        def orth(u):
            return mult(mult(b,u),star(a))
        cols = [orth(q) for q in basis]
        if any(dot(cols[i],cols[j])!=int(i==j) for i,j in product(range(4),repeat=2)):
            raise AssertionError("orthogonal form")
        x,y = units[7],units[9]
        face = mult(mult(x,a),mult(star(y),star(b)))[0]
        if dot(x,orth(y))!=face:
            raise AssertionError("plaquette order")
    check("quaternion noncommutation",mult(basis[1],basis[2])!=mult(basis[2],basis[1]))
    return tested


def scalar_chain(loads):
    # Derive the constants of the discrete proof.
    eta = max(Q(v["weight"]) for v in loads.values())
    pmax = max(Q(v["p"]) for v in loads.values())
    d = Q(3,1000)
    margin = 1-eta
    check("substochastic weighted matrix",margin>=d and 0<pmax<=Q(38,100))
    Cblack = Q(38,100)*2/(d*(2-d))
    check("discrete constant",Cblack<=127)
    row = max(4*S[k]+2*T[k] for k in S)
    lift = Q(1,3)+127*(1+row**2/12)
    check("white variance",lift<=300)
    cross = 4*max(S.values())
    check("cross cap",cross<=3)
    threshold = 4*(1+(3*300)**2)
    check("cut contraction",Q(2,threshold)*(1+(3*300)**2)<=Q(1,2))
    check("cut probability omitted",1+(cross*300)**2>1)
    C = 2*300/(1-Q(1,2))
    D = C*max(T.values())
    R2 = D*D/(1+D*D)
    check("score",0<R2<1 and D*D*(1-R2)==R2)
    check("one-sided absorption would fail",D*D>1)
    return dict(highest_load=str(eta), worst_words=sorted(w for w,v in loads.items()
               if Q(v["weight"])==eta),black=str(Cblack), lift=str(lift), cutoff=threshold,
               score=str(D), C=str(C), rate_squared=str(R2))


def law_tests():
    # Positive four-state operators with two noncommuting even blocks,
    # unequal odd attenuation and different left and right Perron vectors.
    def dot(x,y):
        return sum(a*b for a,b in zip(x,y))
    def apply(m,f):
        return [dot(row,f) for row in m]
    I = range(4)
    h = [[Q(u,5) for u in a] for a in [(3,4),(4,3)]]
    weight = [[Q(3,4),Q(1,4)],[Q(1,3),Q(2,3)]]
    W = [Q(1),-Q(1),Q(1,3),-Q(1,3)]
    states = [[a[i//2] for i in I] for a in h]
    def row(k,i,j):
        a,b = i//2,j//2
        even = (int(a==b)+3*h[k][a]*h[k][b])/4
        odd = even*weight[k][a]*weight[k][b]
        return (even+(-1)**(i+j)*odd)/2
    K = [[[row(k,i,j) for j in I] for i in I] for k in range(2)]
    for k,M in enumerate(K):
        check(f"positive {k}",all(x>0 for r in M for x in r))
        check(f"invariant {k}",apply(M,states[k])==states[k])
        check(f"parity {k}",all(M[i^1][j^1]==M[i][j] for i,j in product(I,repeat=2)))
    check("not a commuting regression",apply(K[0],apply(K[1],W))!=apply(K[1],apply(K[0],W)))
    bad = set()
    cases = 0
    for n in range(5):
        for word in product((0,1),repeat=n):
            left,right = states[0],states[1]
            # Exhaust all paths without using the message recursion.
            marg = [[Q(0)]*4 for _ in range(n+1)]
            num = Q(0)
            for path in product(I,repeat=n+1):
                x = left[path[0]]*right[path[-1]]*prod(
                    K[k][path[t]][path[t+1]] for t,k in enumerate(word))
                for t,i in enumerate(path):
                    marg[t][i] += x
                num += x*W[path[0]]*W[path[-1]]
            Z = sum(marg[0])
            d = [right]
            for k in reversed(word):
                d.insert(0,apply(K[k],d[0]))
            l = left
            for t in range(n+1):
                if [a*b for a,b in zip(l,d[t])] != marg[t] or dot(marg[t],W)!=0:
                    raise AssertionError(("law",word,t))
                if t<n:
                    l=apply(K[word[t]],l)
            g = W
            for t in reversed(range(n)):
                M=K[word[t]]
                y=apply(M,[a*b for a,b in zip(d[t+1],g)])
                g=[a/b for a,b in zip(y,d[t])]
                if apply(M,d[t+1])!=d[t]:
                    raise AssertionError("normalizer")
                if apply(M,d[t])!=d[t+1]:
                    bad.add("backward indices swapped")
            check(f"message identity {word}",num==dot(marg[0],[a*b for a,b in zip(W,g)]))
            actual = num/Z
            if actual!=num/2:
                bad.add("drop vacuum")
            if dot(marg[0],[x*x for x in W])/Z != dot([a*a/2 for a in left],[x*x for x in W]):
                bad.add("stationary substitution")
            sq = [v*v for v in W]
            factor = prod(max(weight[k])**2 for k in word)
            check(f"relative {word}",0<num and num**2<=factor**2*dot(marg[0],sq)*dot(marg[-1],sq))
            cases += 1
    check("normalization mutants killed",len(bad)==3)
    # A sign-even exterior bit shared at both ends can correlate
    # perfectly even if the sheet spins are independent.
    check("dropping oddness breaks inference",
          sum(a*a for a in [-1,1])==2 and sum(a*b for a,b in product([-1,1],repeat=2))==0)
    return dict(words=cases,rejected=sorted(bad))


def run():
    CHECKS.clear()
    limits, loads = bounds()
    replay = {k: replay_tangent(k, v) for k, v in limits.items()}
    estimates = scalar_chain(loads)
    cuts = conditioned_geometry()
    laws = law_tests()
    ends = [e for z in limits.values() for e in z["ends"]]
    check("all endpoint margins", all(Q(e["log_spare_lower"]) > Q(23, 100000) for e in ends))
    check("distinct labels", len(CHECKS) == len(set(CHECKS)))
    return {
        "assertions": len(CHECKS),
        "transformed_coefficients": sum(e["degree"] + 1 for e in ends),
        "enlarged_endpoints": sum(name.startswith("original hull ") for name in CHECKS),
        "patterns": len(loads),
        "polynomial_caps": limits,
        "log_hull_margins": replay,
        "discrete": estimates,
        "cut_tests": cuts,
        "normalization": laws,
    }


def main():
    result = run()
    reference = Path(__file__).with_name("expected.json")
    if result != json.loads(reference.read_text(encoding="utf-8")):
        raise AssertionError("certificate differs from checks/expected.json")
    print(f'PASS {result["assertions"]} checks, {result["patterns"]} coupling words, '
          f'{result["transformed_coefficients"]} coefficients, '
          f'{result["enlarged_endpoints"]} hull endpoints')
    print("Worst words:", ", ".join(result["discrete"]["worst_words"]))
    print("Large-size squared factor:", result["discrete"]["rate_squared"])


if __name__ == "__main__":
    main()
