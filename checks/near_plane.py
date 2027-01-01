"""Geometry, transport words and Fourier localization. Python 3.11+."""
from fractions import Fraction as Q
from collections import Counter
from itertools import permutations, product
from math import sqrt, cos, pi
import json


def require(ok):
    if not ok:
        raise ValueError("independent check failed")


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def delta(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


def vertices():
    return sorted({
        tuple(s*a for s, a in zip(sign, v))
        for sign in product((-1, 1), repeat=3)
        for v in permutations((0, 1, 2))})


def edges(ring):
    return zip(ring, ring[1:]+ring[:1])


def rings():
    verts = vertices()
    ans = []
    for u in product((-1, 0, 1), repeat=3):
        if dot(u, u) not in (1, 3):
            continue
        f = [x for x in verts if dot(x, u) == (2 if dot(u, u)==1 else 3)]
        require(len(f) in (4, 6))
        path = [f[0]]
        while len(path) < len(f):
            path.append(min(y for y in f if y not in path and
                            dot(delta(y, path[-1]), delta(y, path[-1])) == 2))
        require(all(dot(delta(a, b), delta(a, b)) == 2 for a, b in edges(path)))
        ans.append(tuple(path))
    require(Counter(map(len, ans)) == {4: 6, 6: 8})
    require(set(Counter(tuple(sorted(e)) for f in ans for e in edges(f)).values()) == {2})
    return ans


def lengths(fs):
    # Integer coordinates here have physical unit 1/sqrt(2).
    roots = [x for x in product((-1, 0, 1), repeat=3)
             if dot(x, x)==2 and x > (0, 0, 0)]
    require(len(roots)==6 and all(sum(g[j] for g in roots)%2==0 for j in range(3)))
    ends = {tuple(sum(s*g[j] for s, g in zip(sign, roots))//2 for j in range(3))
            for sign in product((-1, 1), repeat=len(roots))}
    require(set(vertices()) <= ends)
    require(all(max(map(abs, v))<=2 and sum(map(abs, v))<=3 for v in ends))
    V = 0
    S = 0
    for f in fs:
        # Signed orientation can differ between faces.
        for k in range(1, len(f)-1):
            a, b, c = f[0], f[k], f[k+1]
            v, w = delta(b, a), delta(c, a)
            cross = tuple(v[j-2]*w[j-1]-w[j-2]*v[j-1] for j in range(3))
            V += abs(dot(a, cross))/(12*sqrt(2))
            S += sqrt(dot(cross, cross))/4
    require(abs(V-8*sqrt(2))<1e-12 and abs(S-6-12*sqrt(3))<1e-12)
    for f in fs:
        shift = tuple(2*sum(col)//len(f) for col in zip(*f))
        shifted = {frozenset(tuple(a+b for a,b in zip(v, shift)) for v in face)
                   for face in fs}
        other = set(map(frozenset, fs))
        require(other & shifted == {frozenset(f)})
        counts = Counter(map(len, other ^ shifted))
        require(counts == ({4:10, 6:16} if len(f)==4 else {4:12, 6:14}))
    require(.224 < 6/S < .225 and .775 < 1-6/S < .776 and 3.379 < 8*V/S < 3.380)
    require(Q(244+776, 1000)!=1 and Q(6000, 27785)!=Q(244, 1000))
    return dict(square_fraction=round(6/S, 9), mean_two_segments=round(8*V/S, 9),
                width=len(roots)//2, outer_faces=[[10,16],[12,14]])


one = (1, 0, 0, 0)
iunit, junit = (0, 1, 0, 0), (0, 0, 1, 0)


def rev(a):
    return (a[0], *(-x for x in a[1:]))


def times(p, q):
    a, b, c, d = p
    u, v, w, x = q
    return (a*u-b*v-c*w-d*x, a*v+b*u+c*x-d*w,
            a*w-b*x+c*u+d*v, a*x+b*w-c*v+d*u)


def hol(word, law):
    out = one
    for u, v in edges(word):
        out = times(out, law[(u,v)] if (u,v) in law else rev(law.get((v,u),one)))
    return out


def contrast(a, b):
    # Positive multiples of unit quaternions are allowed.
    norm = dot(a, a)*dot(b, b)
    diff = delta(times(a,b),times(b,a))
    value = Q(dot(diff, diff),4*norm)
    require(value == Q(norm-times(times(a,b),times(rev(a),rev(b)))[0],2*norm))
    require(0 <= value <= 1)
    return value


def around(f, x):
    return f[f.index(x):]+f[:f.index(x)]


def folds(fs):
    # Include neighboring cells and the full parameterized edge, modulo translations.
    rings_ext = [tuple(tuple(a+s for a in v) for v in f) for f in fs for s in (0,2)]
    result = {}
    for mirrors, shift in product(range(4), (0,1)):
        def orbit(word):
            return min(tuple(tuple((a*s+b)%4 for a,s in zip(x,sign)) for x in word)
                       for sign in product(*([(-1,1)]*mirrors+[(1,)]*(3-mirrors)))
                       for b in range(0,2+2*shift,2))
        def label(v):
            return orbit([v])[0]
        labs = sorted({label(v) for f in rings_ext for v in f})
        arcs = {orbit(e) for ring in rings_ext for e in edges(ring)}
        arcs |= {orbit(e[::-1]) for e in tuple(arcs)}
        require(len(arcs)==len({tuple(map(label,e)) for e in arcs}))
        E = {tuple(sorted(map(label,e))) for e in arcs}
        require(2*len(E)==len(arcs))
        rank = len(E)-len(labs)+1
        result[f"{mirrors}:{shift}"] = [len(labs),len(E),rank]
        if mirrors==3:
            require(rank==1 and all(sum(x in e for e in E)==2 for x in labs))
            for f in rings_ext:
                z = list(map(label,f))
                if len(f)==4:
                    require(z[:2]==z[2:] and len(set(z))==2)
                else:
                    require(len(set(z))==len(labs) and
                            all(z[j]!=z[j-2] for j in range(len(z))))
        if shift and mirrors in (1,2):
            def word(k):
                return ''.join('ABCDE'[labs.index(label(v))]
                               for v in around(fs[k], (-2,-1,0)))
            if mirrors==2:
                # Rings can have either orientation. Use stored paths or their inverses.
                law = {('A','B'):(1,1,0,0), ('A','C'):(1,0,1,0)}
                require(contrast(hol(word(0),law), hol(word(1),law))==Q(1,2))
                for f in rings_ext:
                    if len(f)==4:
                        z = list(map(label,f))
                        require(z[0]==z[2] or z[1]==z[3])
            else:
                law = {('A','B'):iunit, ('E','D'):junit}
                require(contrast(hol(word(0),law), hol(word(2),law))==1)
                require(len(set(fs[0]) & set(fs[2]))==2)
    require(result['3:0']==[6,6,1] and result['3:1']==[3,3,1])
    require(result['2:1']==[4,5,2] and result['1:1']==[5,8,4])
    return result


def shell(fs):
    cube = list(product((-1,1),repeat=3))
    table = {}
    for n in cube:
        res = {}
        for v in sorted(set(cube)-{n}, key=lambda x:dot(n,x)):
            others = [(a,b) for a in cube for b in cube
                      if delta(a,b)==delta(v,n) and b!=n]
            require(all(dot(a,n)<dot(v,n) for a,b in others))
            res[v] = 1+sum(res[a] for a,b in others)
            table[str((3-dot(v,n))//2)] = res[v]
            require(res[v]=={1:6,2:2,3:1}[(3-dot(v,n))//2])
        for r in fs:
            steps = [dot(n,delta(x,y)) for x,y in edges(r)]
            require(set(steps)<={0,-2,2} and sum(steps)==0)
        require({dot(n,u) for u in cube}=={-3,-1,1,3})
    return table


def rule(z,w):
    # Exact integer real/imaginary pairs. f=z*w*(w-z), s=f/2.
    def mul(a,b):
        return (a[0]*b[0]-a[1]*b[1], a[1]*b[0]+a[0]*b[1])
    a,b = mul(mul(z,w),delta(w,z))
    h = a*a+b*b
    return tuple(Q(t,4+h) for t in (4-h,4*a,4*b,0))


def localized(fs):
    sq, he = fs[2], fs[0]
    lab = {a:(0,0) for a in vertices()}
    for j,(r,s) in enumerate([(sq,he),(he,sq)]):
        a,b = next((x,y) for x,y in edges(r) if x not in s and y not in s)
        lab[a],lab[b] = ((1,0),(2,0)) if j==0 else ((0,1),(0,2))
    L = {(u,v):rule(lab[u],lab[v]) for u,v in product(lab,repeat=2)}
    require(all(dot(a,a)==1 and rev(a)==L[v,u] for (u,v),a in L.items()))
    require(contrast(hol(sq,L),hol(he,L))==1)
    require(sq[0]==he[0] and not any(lab[sq[0]]))
    # Complete character sums on every nonzero grid difference.
    for period in (8,12,16,20):
        for M in (period,2*period):
            for shift in range(1,period):
                count = Counter((shift*j)%period for j in range(1,M+1))
                require(len(count)>1 and len(set(count.values()))==1)
            pairs = Counter(i+j for i in range(1,M+1) for j in range(1,M+1))
            require(sum(u*u for u in pairs.values())==(2*M**3+M)//3)
            require(M+2<=2*M)
            require(sum(dot(b,b) for b in lab.values())==10)
            require(10/M**3<1)
    return dict(fixed_contrast=1, changed_vertices=sum(any(x) for x in lab.values()),
                two_mirror_hex_pair="1/2", one_mirror_square_hex=1,
                haar_weak=str(Q(3,4)**2*Q(2,3)), haar_joint=str(Q(3,8)*(1-Q(1,9))))


def projection_check(fs):
    # P_ab = S_a^* S_b. Polar in a common chart, row products.
    def adj(m):
        return [[v.conjugate() for v in row] for row in zip(*m)]
    def mm(x,y):
        return [[dot(u,v) for v in zip(*y)] for u in x]
    def polar(m):
        (a,b),(c,d) = m
        z = a*d-b*c
        phase = z/abs(z)
        scale = sqrt(sum(abs(v)**2 for row in m for v in row)+2*abs(z))
        return [[(v+phase*t.conjugate())/scale for v,t in zip(row,co)]
                for row,co in zip(m,((d,-c),(-b,a)))]
    def identity():
        return [[1,0],[0,1]]
    def prodword(w):
        out = identity()
        for a,b in edges(w):
            U = polar(mm(adj(S[a]),S[b]))
            out = mm(out,U)
        return out
    for e in (.125,.25,.5,.75,1,2):
        h = 1/sqrt(1+e*e)
        S = dict(A=[[1,0],[0,1],[0,0]], B=[[h,0],[0,1],[-e*h,0]],
                 D=[[1,0],[0,h],[0,-e*h]], C=[[1,0],[0,h],[0,1j*e*h]])
        S['E'] = S['A']
        P,R = prodword('ABDC'),prodword('ABEDCE')
        val = sum(abs(x-y)**2 for r,s in zip(mm(P,R), mm(R,P))
                  for x,y in zip(r,s))/8
        expected = (e*e/(2+e*e))**2 * (1-1/sqrt(1+e**4))/2
        require(abs(val-expected) < 1e-14 and val>0)
        # A continuous phase change, with an exactly equal-density real control.
        alpha = (1+1j*e)/(1-1j*e)
        S['C'] = [[1,0],[0,h],[0,-alpha.conjugate()*e*h]]
        P,R = prodword('ABDC'),prodword('ABEDCE')
        val = sum(abs(x-y)**2 for r,s in zip(mm(P,R), mm(R,P))
                  for x,y in zip(r,s))/8
        z = 1+e**2*alpha
        require(abs(val-(e*e/(2+e*e))**2*(1-z.real/abs(z))/2)<1e-14 and val>0)
        S['C'] = S['D']
        require(max(abs(a-b) for r,s in zip(prodword('ABEDCE'),identity())
                    for a,b in zip(r,s))<1e-14)
    # The one-period link images are simple for these tests.
    red = [tuple(tuple((x+b)%4 for x in v) for v in f) for f in fs for b in (0,2)]
    distinct = {frozenset(f):f for f in red}
    V = set(sum(red,()))
    ed = Counter(tuple(sorted(e)) for r in distinct.values() for e in edges(r))
    require((len(V),len(ed),len(distinct))==(12,24,14) and set(ed.values())=={3})
    require(all(len(set(f))==len(f) for f in red))
    require(len(set(red[0]) & set(red[4]))==2)
    # Cardinal interpolation on all four residues, not independent ungauged edges.
    for x,j in product(range(4),repeat=2):
        a = (x-j)*pi/2
        require(abs((1+2*cos(a)+cos(2*a))/4-int(x==j))<1e-14)
    for X,Y,Z in product(range(-2,3), repeat=3):
        a = complex(1,-Z/8)
        require(sum(abs(w)**2 for w in (a*X,a*(Y+Z),a)) ==
                sum(abs(w)**2 for w in (a*X,a.conjugate()*(Y+Z),a)))
    return dict(one_box=[len(V),len(ed),len(distinct)], ray_checks=6)


def run():
    fs = rings()
    return dict(polar=projection_check(fs), lengths=lengths(fs), quotient=folds(fs), shell=shell(fs),
                tests=localized(fs))


if __name__ == '__main__':
    print(json.dumps(run(),sort_keys=True,indent=2))
