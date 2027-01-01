"""Exact spatial cell complexes and SU(2) probes, Python 3.11+ standard library.

Coordinates use one conventional cubic period of length four. Kelvin centers
are the union of two translates. Time and the measure are separate inputs.
"""
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import permutations, product


def require(ok, explanation):
    if not ok:
        raise ValueError(explanation)


def plus(x, y):
    return tuple(a+b for a,b in zip(x,y,strict=True))


def diff(x, y):
    return tuple(a-b for a,b in zip(x,y,strict=True))


def dot(x, y):
    return sum(a*b for a,b in zip(x,y,strict=True))


def norm2(x):
    return dot(x,x)


def canonical(loop):
    """One representative under cyclic shift and reversing an oriented ring."""
    return min(s[i:]+s[:i] for s in (loop,loop[::-1]) for i in range(len(s)))


def boundary(loop):
    return tuple(zip(loop, loop[1:]+loop[:1]))


def edge(a,b):
    return (a,b) if a < b else (b,a)


def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))


def templates(kind):
    if kind == 'kelvin':
        vertices = set(permutations((0,1,2)))
        vertices = {tuple(a*b for a,b in zip(v,sign)) for v in vertices
                    for sign in product((-1,1),repeat=3)}
        step2 = 2
    elif kind == 'cube':
        vertices = set(product((-2,2),repeat=3))
        step2 = 16
    else:
        raise ValueError('choose kelvin or cube')
    for normal in product((-1,0,1),repeat=3):
        k = norm2(normal)
        if k != 1 and not (kind=='kelvin' and k==3):
            continue
        plane = sorted(v for v in vertices if dot(v,normal)==(2 if k==1 else 3))
        ring = [plane[0]]
        while len(ring)<len(plane):
            candidates = [v for v in plane if v not in ring and norm2(diff(v,ring[-1]))==step2]
            require(len(candidates)==(2 if len(ring)==1 else 1), 'face is not a polygon')
            ring.append(candidates[0])
        require(norm2(diff(ring[0],ring[-1]))==step2,'open polygon')
        if dot(cross(diff(ring[1],ring[0]),diff(ring[2],ring[1])),normal)<0:
            ring.reverse()
        yield tuple(ring)


@dataclass
class Mesh:
    kind: str
    period: int
    cells: dict
    faces: tuple
    edges: tuple
    sites: tuple

    def displacement(self, a, b):
        return tuple((x+self.period//2)%self.period-self.period//2 for x in diff(b,a))

    def seam(self, axis):
        require(axis in (0,1,2), 'axis')
        return {e for e in self.edges if self.displacement(*e)[axis] != e[1][axis]-e[0][axis]}

    def validate(self):
        n = self.period//4
        require(self.period==4*n and n>=(3 if self.kind=='cube' else 2) and self.kind in ('cube','kelvin'),'grid')
        kelvin = self.kind=='kelvin'
        c = n**3*(2 if kelvin else 1)
        require(len(self.cells)==c,'cell count')
        incidence = defaultdict(list)
        for rings in self.cells.values():
            require(Counter(map(len,rings))==({4:6,6:8} if kelvin else {4:6}),'face inventory')
            directed = Counter(e for f in rings for e in boundary(f))
            require(all(v==1 and directed[b,a]==1 for (a,b),v in directed.items()),'oriented shell')
            for f in rings:
                k = canonical(f)
                require(len(set(f))==len(f),'repeated vertex')
                incidence[k].append(k[1]==f[(f.index(k[0])+1)%len(k)])
        require(all(len(v)==2 and sum(v)==1 for v in incidence.values()),'gluing or orientation')
        require(tuple(sorted(incidence))==self.faces,'lost face')
        touches = Counter()
        for f in self.faces:
            offset = (0,0,0)
            for a,b in boundary(f):
                delta = self.displacement(a,b)
                offset = plus(offset,delta)
                require(norm2(delta)==(2 if kelvin else 16),'link length')
                touches[edge(a,b)]+=1
            require(offset==(0,0,0),'face winding')
        require(tuple(sorted(touches))==self.edges,'lost link')
        require(set(touches.values())=={3 if kelvin else 4},'edge incidence')
        degree = Counter(v for e in self.edges for v in e)
        require(tuple(sorted(degree))==self.sites and set(degree.values())=={4 if kelvin else 6},'site degree')
        require(len(self.sites)-len(self.edges)+len(self.faces)-c==0,'Euler characteristic')
        return self


def build(kind, n):
    """Spatial torus with n conventional cells per axis, n >= 2 for Kelvin and >= 3 for cubes."""
    require(type(n) is int and n>=(3 if kind=='cube' else 2), 'avoid periodic aliases')
    p = 4*n
    forms = list(templates(kind))
    cells = {}
    for v in product(range(0,p,4),repeat=3):
        for t in ((0,2) if kind=='kelvin' else (0,)):
            center = plus(v,(t,)*3)
            cells[center] = tuple(tuple(tuple(x%p for x in plus(center,y)) for y in ring)
                                  for ring in forms)
    faces = tuple(sorted({canonical(f) for rings in cells.values() for f in rings}))
    edges = tuple(sorted({edge(a,b) for f in faces for a,b in boundary(f)}))
    sites = tuple(sorted({v for e in edges for v in e}))
    return Mesh(kind,p,cells,faces,edges,sites).validate()


ONE = (1,0,0,0)
MINUS = (-1,0,0,0)


def inverse(q):
    return (q[0],-q[1],-q[2],-q[3])


def mul(a,b):
    u,v = a[1:],b[1:]
    w = cross(u,v)
    return (a[0]*b[0]-dot(u,v),)+tuple(a[0]*v[i]+b[0]*u[i]+w[i] for i in range(3))


def validate_field(keys, field):
    require(set(keys)==set(field),'field domain must be supplied completely')
    require(all(len(q)==4 and all(isinstance(x,(F,int)) for x in q) and norm2(q)==1
                for q in field.values()),'exact unit quaternions required')


def transform(mesh, links, gauge):
    validate_field(mesh.edges,links)
    validate_field(mesh.sites,gauge)
    return {(a,b):mul(mul(gauge[a],q),inverse(gauge[b])) for (a,b),q in links.items()}


def holonomy(links, ring):
    """Based product. The final edge returning to the start is implicit."""
    result = ONE
    for a,b in boundary(ring):
        q = links[edge(a,b)]
        result = mul(result,q if a<b else inverse(q))
    return result


def spatial_action(mesh, links, weights):
    """Dimensionless spatial part only. Each unoriented polygon counted once."""
    validate_field(mesh.edges,links)
    require(set(weights)==set(map(len,mesh.faces)), 'supply each face coefficient explicitly')
    require(all(isinstance(t,(F,int)) and t>=0 for t in weights.values()), 'invalid face weight')
    return sum(weights[len(ring)]*(1-holonomy(links,ring)[0]) for ring in mesh.faces)


def temporal_action(mesh, old, new, vertical, weight):
    """Vertical links point from old to new. There is one strip per spatial edge."""
    validate_field(mesh.edges,old)
    validate_field(mesh.edges,new)
    validate_field(mesh.sites,vertical)
    require(isinstance(weight,(F,int)) and weight>=0,'invalid temporal weight')
    return weight*sum(1-mul(mul(old[a,b],vertical[b]),
                            inverse(mul(vertical[a],new[a,b])))[0] for a,b in mesh.edges)


def rank(columns):
    pivots = {}
    for x in columns:
        while x:
            k = x.bit_length()
            if k not in pivots:
                pivots[k] = x
                break
            x ^= pivots[k]
    return len(pivots)


def torus(m):
    v,e,f,c = map(len,(m.sites,m.edges,m.faces,m.cells))
    et = {a:1<<i for i,a in enumerate(m.edges)}
    ft = {a:1<<i for i,a in enumerate(m.faces)}
    stars = dict.fromkeys(m.sites,0)
    for (a,b),bit in et.items():
        stars[a] |= bit
        stars[b] |= bit
    polys = [sum(et[edge(*ab)] for ab in boundary(r)) for r in m.faces]
    shells = [sum(ft[canonical(r)] for r in rings) for rings in m.cells.values()]
    a,b,d = rank(stars.values()),rank(polys),rank(shells)
    betti = (v-a,e-a-b,f-b-d,c-d)
    require(betti==(1,3,3,1),'homology')
    cuts = [sum(et[x] for x in m.seam(i)) for i in range(3)]
    require(all((p&t).bit_count()%2==0 for p in polys for t in cuts),'nonflat seam')
    require(rank([*stars.values(),*cuts])==a+3,'seams collapse')
    return betti


def voronoi(m):
    """Independent integer nearest-center construction in the covering space."""
    from itertools import combinations
    p = m.period
    groups = {2:defaultdict(set),3:defaultdict(set)}
    for v in product(range(p),repeat=3):
        candidates = []
        for shift in [0,2]:
            grid = [
                range(t-(t-shift)%4,t-(t-shift)%4+5,4) for t in v]
            candidates.extend((norm2(diff(q,v)),q) for q in product(*grid))
        r = min(candidates)[0]
        near = sorted(q for dist,q in candidates if dist==r)
        if len(near)<4:
            continue
        require(len(near)==4 and r==5,'Voronoi site')
        for k in groups:
            for centers in combinations(near,k):
                offset = tuple(p*(a//p) for a in centers[0])
                groups[k][tuple(diff(q,offset) for q in centers)].add(v)
    for k,objects in [(2,m.faces),(3,m.edges)]:
        require(Counter(map(frozenset,objects))==Counter(map(frozenset,groups[k].values())),
                'independent incidence')


def rejected(fn):
    try:
        fn()
    except ValueError:
        return
    raise AssertionError('accepted invalid input')


def exercise(m):
    from dataclasses import replace
    i,j = (0,1,0,0),(0,0,1,0)
    pool = [ONE,i,j,mul(i,j),MINUS,(F(1,2),)*4]
    def field(keys,offset):
        return {k:pool[(r+offset)%len(pool)] for r,k in enumerate(keys)}
    weights = {k:F(k+1,7) for k in set(map(len,m.faces))}
    a,b = field(m.edges,0),field(m.edges,1)
    g,h,t = (field(m.sites,u) for u in [1,3,4])
    aa,bb = transform(m,a,g),transform(m,b,h)
    tt = {v:mul(mul(g[v],t[v]),inverse(h[v])) for v in m.sites}
    require(spatial_action(m,a,weights)==spatial_action(m,aa,weights),'spatial action')
    for f in m.faces:
        u = holonomy(a,f)
        require(holonomy(a,(f[0],)+f[:0:-1])==inverse(u),'orientation')
        require(holonomy(aa,f)==mul(mul(g[f[0]],u),inverse(g[f[0]])),'covariance')
    cost = temporal_action(m,a,b,t,1)
    require(cost==temporal_action(m,aa,bb,tt,1),'time covariance')
    require(cost!=temporal_action(m,aa,bb,t,1),'stale vertical control')
    empty = dict.fromkeys(m.edges,ONE)
    unit = dict.fromkeys(m.sites,ONE)
    pure = transform(m,empty,g)
    require(all(holonomy(pure,f)==ONE for f in m.faces),'frame telescope')
    counts = {e:Counter() for e in m.edges}
    for f in m.faces:
        for e in boundary(f):
            counts[edge(*e)][len(f)] += 1
    target = {4:1,6:2} if m.kind=='kelvin' else {4:4}
    require(all(cnt==target for cnt in counts.values()),'edge types')
    flip = empty.copy()
    flip[m.edges[0]] = MINUS
    require(all(mul(mul(MINUS,q),MINUS)==q for q in pool),'adjoint')
    cost = spatial_action(m,flip,weights)
    require(cost==2*sum(weights[k]*n for k,n in target.items()),'single link')
    require(temporal_action(m,empty,flip,unit,1)==2,'single time strip')
    for axis in range(3):
        seam = empty.copy()
        seam.update(dict.fromkeys(m.seam(axis),MINUS))
        require(spatial_action(m,seam,weights)==0,'flat seam action')
    ring = m.faces[0]
    comm = empty.copy()
    for (x,y),q in zip(boundary(ring),[i,j,inverse(i),inverse(j)]):
        comm[edge(x,y)]=q if x<y else inverse(q)
    require(holonomy(comm,ring)==MINUS,'noncommuting probe')
    rejected(lambda: spatial_action(m,a,{}))
    rejected(lambda: temporal_action(m,a,b,{},1))
    rejected(lambda: spatial_action(m,{},weights))
    rejected(lambda: replace(m,faces=m.faces[1:]).validate())
    shells = dict(m.cells)
    k = next(iter(shells))
    shells[k] = (shells[k][0][::-1],)+shells[k][1:]
    rejected(lambda: replace(m,cells=shells).validate())
    # Also pin the unweighted costs, which differ between the cellulations.
    require(spatial_action(m,flip,dict.fromkeys(weights,1))==(6 if m.kind=='kelvin' else 8),
            'unweighted cost')
    return str(cost)



def moments():
    """Polynomial orders through 11. Haar on S^3 and a signed-axis design."""
    from math import comb, factorial
    # Scalar Haar moments via integration by parts in sqrt(1-x^2) dx.
    mu = [F(1),F(0)]
    for k in range(2,16):
        mu.append(mu[k-2]*F(k-1,k+2))
    for j in range(8):
        require(mu[2*j]==F(comb(2*j,j),4**j*(j+1)), 'Haar moment')
    z = [mu[k]/factorial(k) for k in range(12)]
    b = [mu[k+1]/factorial(k) for k in range(12)]
    coef = []
    for k in range(12):
        coef.append(b[k]-sum(z[j]*coef[k-j] for j in range(1,k+1)))
    require(coef[:6]==[0,F(1,4),0,F(-1,96),0,F(1,1536)], 'mean multiplier')
    axes = [tuple(sign*int(i==j) for j in range(4))
            for sign in (-1,1) for i in range(4)]
    for i in range(4):
        for j in range(4):
            require(F(sum(q[i]*q[j] for q in axes),8)==F(i==j,4),'quadrature')
    square = sum((q[0]-p[0])**2 for q in axes for p in axes)
    comm = sum(mul(mul(q,p),inverse(mul(p,q)))[0] for q in axes for p in axes)
    require(F(square,64)==F(1,2) and F(comm,64)==F(1,4),'two Haar variables')
    # Independent quadrature after arbitrary rational shifts.
    v = (F(3,5),F(4,5),0,0)
    shifted = [mul(q,v) for q in axes]
    require(sum((mul(q,v)[0]-p[0])**2 for q in shifted for p in axes)==square,'left shift')
    require(sum(mul(mul(q,p),inverse(mul(p,q)))[0] for q in shifted for p in axes)==comm,
            'mixed shifts')
    return dict(odd_mean_coefficients=list(map(str,coef[1::2])),
                independent_increment=str(F(square,64)),commutator=str(F(comm,64)))


def run():
    rejected(lambda: build('cube',2))
    rejected(lambda: build('kelvin',1))
    results = []
    for kind,n in [('cube',3),('cube',4),('kelvin',2),('kelvin',3),('kelvin',4)]:
        m = build(kind,n)
        if kind=='kelvin':
            voronoi(m)
        size = [len(m.sites),len(m.edges),sum(len(f)==4 for f in m.faces),
                sum(len(f)==6 for f in m.faces),len(m.cells)]
        expected = [12,24,6,8,2] if kind=='kelvin' else [1,3,3,0,1]
        require(size==[i*n**3 for i in expected],'counts')
        results.append(dict(mesh=kind,n=n,V_E_F4_F6_C=size,betti_mod2=torus(m),
                            flip_cost_weights_length_plus_one_over_seven=exercise(m)))
    return dict(grids=results,haar=moments())


if __name__=='__main__':
    import json
    print(json.dumps(run(),sort_keys=True,indent=2))
