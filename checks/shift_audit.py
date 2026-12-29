"""Exact symmetric mass-pencil checks. Run with ordinary Python 3."""
from fractions import Fraction as Q
from collections import Counter
from itertools import product, permutations, combinations
from functools import lru_cache
from math import factorial, comb
import json


class Sum(dict):
    """Sparse polynomials in cut symbols. () is the unit monomial."""
    def __add__(self, other):
        if not isinstance(other, Sum):
            other = Sum({(): Q(other)})
        t = Sum(self)
        for k, v in other.items():
            t[k] = t.get(k, 0)+v
            if not t[k]:
                del t[k]
        return t

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, v):
        return self+(-v)

    def __rsub__(self, v):
        return -self+v

    def __mul__(self, v):
        if not isinstance(v, Sum):
            v = Sum({(): Q(v)})
        p = Sum()
        for i, x in self.items():
            for j, y in v.items():
                k = tuple(sorted(i+j))
                p[k] = p.get(k, 0)+x*y
        return Sum({k: v for k, v in p.items() if v})

    __rmul__ = __mul__


# A triple denotes v^i rho^j h^k, with rho=j_Bessel/v.
V, K, L, D = (1, 0, 0), (2, 0, 0), (2, 1, 0), (2, 4, 0)
VAC = (-2, 0, 0)


def H(x):
    if x == VAC:
        return -H(K)
    return Sum({(x,): Q(1)})


def factors():
    for bits in product((0, 1), repeat=3):
        ends = [0]+[i+1 for i, b in enumerate(bits) if b]+[4]
        w = Q(1)
        for l, r in zip(ends, ends[1:]):
            w *= Q((-1)**(r-l+1), factorial(r-l))
        yield bits, w


@lru_cache(None)
def mass(a, b, c):
    # None at the central cut denotes a removed square.
    t = Sum()
    for mask, weight in factors():
        row = Sum({(): weight})
        for slot, pick in zip((a, b, c), mask):
            if pick:
                row *= Sum() if slot is None else H(slot)+Q(1, 2)
        t += row
    if b is None:
        t += H(a)*H(c)*Q(1, 2)  # log conversion, in the square channel
    test = -(H(a)+H(c))*Q(1, 12)
    if b is not None:
        test += H(a)*H(b)*H(c)
    assert t == test
    return t


def catalan(n):
    return Q(comb(2*n, n), n+1)


# Haar of normalized relative trace x. Character projections are
# evaluated by an integral with two independent common links.
def moment(n):
    return Q(0) if n % 2 else catalan(n//2)/2**n


def harmonics():
    assert 4*moment(2) == 1
    triple = 4*moment(4)
    repeat = 4*(4*moment(4)-moment(2))/3
    # E (a.b)^2 and E (a.b)(b.c)(a.c) by isotropy
    sing = moment(2)
    cross = sing**2
    norm = sing-sing**2
    overlap = (catalan(2)-catalan(1))/4
    assert overlap**2 == norm*repeat
    assert (triple, repeat, cross, overlap/repeat) == (Q(1, 2), Q(1, 3), Q(1, 16), Q(3, 4))
    return triple, repeat, sing, cross, overlap/repeat


triple, repeat, sing, cross, mixing = harmonics()


def pair(shared):
    return {V: sing, L: 1-sing} if shared else {K: Q(1)}


def both(shared):
    # Four words fffg up to order. Reverse and relabel for fggg.
    total = Sum()
    for word in sorted(set(permutations('fffg'))):
        left, right = word[0] == 'f', word[-1] == 'g'
        if word[:2] == ('f', 'f'):
            a = {VAC: 1, D: 1}
            c = {VAC: 1} if right else pair(shared)
            modes = [(None, 1, a, c)]
        else:
            assert not right
            modes = [(None, 1, {VAC: 1} if left else pair(shared), pair(shared))]
            if shared:
                for b, w, ratio in [((3, 3, 0), repeat, mixing), ((3, 3, 1), 1-repeat, 0)]:
                    vec = {V: ratio, L: 1-ratio}
                    modes.append((b, w, {D: 1} if left else vec, vec))
            else:
                modes.append(((4, 4, 0), 1, {D: 1} if left else {K: 1}, {K: 1}))
        weight = 0
        for b, w, a, c in modes:
            for l, r in product(a, c):
                weight += w*a[l]*c[r]
                total += mass(l, b, r)*(w*a[l]*c[r])
        assert weight == 2
    return 2*total


def edge(a, b):
    return {('f', 'g'): 1, ('f', 'l'): 2, ('g', 'l'): 4}[tuple(sorted((a, b)))]


def third(mask):
    star = mask == 8
    shared = [i for i in (1, 2, 4) if star or mask & i]
    total = Sum()
    for word in sorted(set(permutations('fgll'))):
        front, back = 'f'+''.join(word[:2]), 'g'+''.join(reversed(word[2:]))
        modes = []
        if len(set(front)) == 1 or len(set(back)) == 1:
            raise AssertionError('bad word')
        if len(set(front)) == 2:
            def square(half):
                a, b = half[:2]
                return {VAC: 1} if a == b else pair(edge(a, b) in shared)
            left, right = square(front), square(back)
            for a, c in product(left, right):
                modes.append((a, None, c, left[a]*right[c]))
        else:
            assert len(set(back)) == 3
            left, right = edge(*front[:2]), edge(*back[:2])
            if star:
                joint = sing if left == right else cross
                modes.extend([(V, (3, 0, 0), V, joint),
                              (V, (3, 0, 0), L, sing-joint),
                              (L, (3, 0, 0), V, sing-joint),
                              (L, (3, 0, 0), L, triple-2*sing+joint),
                              (L, (3, 0, 1), L, 1-triple)])
            else:
                for bits in product((0, 1), repeat=len(shared)):
                    def tag(i):
                        return K if i not in shared else V if bits[shared.index(i)] else L
                    # Inclusion-exclusion from intersections of singlets.
                    m, n = sum(bits), len(bits)
                    w = sum((-1)**i*comb(n-m, i)*sing**min(2, m+i) for i in range(n-m+1))
                    modes.append((tag(left), (4-m, n-m, 0), tag(right), w))
        assert sum(x[3] for x in modes) == 1
        for a, b, c, w in modes:
            if w:
                total += mass(a, b, c)*w
    return total


def cube(last):
    value = Sum()
    for seq in permutations(sorted(set(range(6))-{0, last})):
        faces = [0]
        cuts = []
        for x in seq[:3]:
            faces.append(x)
            boundary = 4*len(faces)-2*sum(i//2 != j//2 for i, j in combinations(faces, 2))
            assert boundary in (6, 8)
            cuts.append(((boundary-4)//2, 0, 0))
        value += mass(*cuts)
    return value


def assembly():
    # Rayleigh coefficients in the basis of incidence matrices
    m = sum(H(x)*w for x, w in pair(True).items())
    u = m-H(K)
    e = sum(H(x)*H(x)*w for x, w in pair(True).items())-H(K)*H(K)
    t = [third(i) for i in range(9)]
    assert t[2] == t[4] and t[3] == t[5]
    # Check the extensive identity as a polynomial after a product reduction.
    def disconnected(z):
        middle = tuple(x+y for x, y in zip(z, K))
        a, b = H(z), H(K)
        raw = H(middle)*(a+b)*(a+b)-(a+b)*Q(1, 2)
        reduced = (a*b+Q(1, 4))*(a+b)-(a+b)*Q(1, 2)
        return raw, reduced
    raw, reduced = [sum(disconnected(x)[i]*w for x, w in pair(True).items())
                    - disconnected(K)[i] for i in (0, 1)]
    assert t[1]-t[0] == raw
    assert reduced == (H(K)*H(K)-Q(1, 4))*u+H(K)*e
    assert reduced and 2*(H(K)*H(K)-Q(1, 4))*u
    chain = t[6]+t[0]-t[2]-t[4]
    corner = t[7]+t[1]-t[3]-t[5]
    b = both(True)-both(False)
    b += 18*(t[3]-t[1])+2*(t[8]-t[1])-24*(t[2]-t[0])-2*chain
    b -= (H(D)*H(D)-Q(1, 4)+12*e)*u+(H(D)+12*u)*e
    return 16*b, cube(1), cube(2)+32*(corner-chain), 16*(chain-u*e)

def coeffs(poly, n, drop=0):
    # Taylor jet in v with monomials (i,j,k) for v, rho, h.
    # Absolute exact remainder from positive series of each H product.
    result = {}
    tail = Q()
    def reciprocal(c):
        return 1/(1-c)-Q(1, 2)
    for key, w in poly.items():
        row = {(0, 0, 0): Q(1)}
        whole = Q(1)
        for a, b, c in key:
            whole *= reciprocal(Q(1, 9)**a)
            tmp = {}
            for (i, j, k), value in row.items():
                for l in range((n-i)//a+1):
                    ix = i+l*a, j+l*b, k+l*c
                    tmp[ix] = tmp.get(ix, 0)+(value if l else value/2)
            row = tmp
        rest = whole-sum(x/9**i for (i, j, k), x in row.items())
        assert rest >= 0
        tail += abs(w)*rest*9**drop
        for ix, x in row.items():
            result[ix] = result.get(ix, 0)+w*x
    assert all(i >= drop or not w for (i, j, k), w in result.items())
    return {(i-drop, j, k): w/9**(i-drop) for (i, j, k), w in result.items() if w}, tail


def bernstein(poly, degree, drop=0):
    row, err = coeffs(poly, degree, drop)
    dims = [max(key[i] for key in row) for i in range(3)]
    for axis, n in enumerate(dims):
        nxt = {}
        for key, w in row.items():
            l = key[axis]
            for j in range(l, n+1):
                k = key[:axis]+(j,)+key[axis+1:]
                nxt[k] = nxt.get(k, 0)+w*Q(comb(j, l), comb(n, l))
        row = nxt
    values = [row.get(key, Q(0)) for key in product(*(range(n+1) for n in dims))]
    return min(values)-err, max(values)+err, err


def target():
    b, o, p, m = assembly()
    return [b, o, p, m, b+o*Q(1, 2)+p*Q(3, 2)+120*m-1]


def sample(poly, v, r, h):
    total = Q()
    for key, w in poly.items():
        for i, j, k in key:
            z = v**i*r**j*h**k
            w *= (1+z)/(2*(1-z))
        total += w
    return total

def slopes():
    # Work modulo Y^2 = Z^2 = tau^2 = 0. Each tuple has 8 coordinates.
    def lift(c):
        return c if type(c) is tuple else (Q(c),)+(Q(0),)*7

    def add(*t):
        return tuple(map(sum, zip(*map(lift, t))))

    def times(*t):
        value = lift(1)
        for arg in t:
            w = [Q(0)]*8
            for i, a in enumerate(value):
                for j, b in enumerate(lift(arg)):
                    if not i & j:
                        w[i | j] += a*b
            value = tuple(w)
        return value

    y, z, tau = (tuple(Q(i == k) for i in range(8)) for k in (1, 2, 4))
    d = [lift(1), add(1, times(-1, y)), add(1, times(-1, z))]
    c = [times(Q(1, 2), add(1, x)) for x in d]
    ids = range(3)
    J, O, P, square = ([[0]*3 for i in ids] for _ in range(4))
    for i, j in product(ids, repeat=2):
        if i == j:
            J[i][j] = times(4, add(*[d[k] for k in ids if k != i], -1))
            O[i][j] = add(times(4, d[i]), -2)
        else:
            J[i][j] = P[i][j] = times(4, c[i], c[j])
    for i, j in product(ids, repeat=2):
        square[i][j] = add(*[times(J[i][k], J[k][j]) for k in ids])

    def solve(matrix):
        def det(x):
            a = [[add(x if i == j else 0, times(-1, J[i][j]),
                      times(-1, tau, matrix[i][j])) for j in ids] for i in ids]
            return add(*(times((-1)**sum(p[i] > p[j] for i, j in combinations(ids, 2)),
                               *[a[i][p[i]] for i in ids]) for p in permutations(ids)))
        v = list(lift(12))
        # At the origin the other eigenvalues are 0,0.
        for k in range(1, 8):
            v[k] -= det(tuple(v))[k]/144
        assert det(tuple(v)) == lift(0)
        return v
    p = Q(16, 27)
    rows = [solve(a) for a in (J, O, P, square)]
    assert all(r[3] == p for r in rows)
    assert [r[7]/p for r in rows] == [1, Q(1, 2), Q(3, 2), 120]
    # A fixed unit vector would predict zero for O.
    assert add(*(O[i][i] for i in ids))[3] == 0 != rows[1][7]
    return [str(r[7]) for r in rows]


def incidence():
    populations = []
    for n in (6, 7, 9):
        def edge_set(x, i, j):
            def nxt(k):
                return tuple((v+(m == k)) % n for m, v in enumerate(x))
            return {(x, i), (x, j), (nxt(i), j), (nxt(j), i)}
        faces = [edge_set(x, i, j) for x in product(range(n), repeat=3)
                 for i, j in combinations(range(3), 2)]
        f = faces[0]
        count = Counter()
        near = [g for g in faces if f != g and f & g]
        assert len(near) == 12
        for g in faces[1:]:
            same = sum(bool(f & g & l) for l in near if l != g)
            joint = sum(bool(g & l) for l in near if l != g)
            if f & g:
                assert same == 2 and joint in (2, 4)
                assert (joint == 2) == ({i for _, i in f} == {i for _, i in g})
            else:
                assert not same
            count[bool(f & g), joint-same, same] += 1
        assert count[1, 0, 2] == 4 and count[1, 2, 2] == 8
        assert [count[0, k, 0] for k in range(1, 5)] == [28, 4, 16, 2]
        assert sum((k+s)*w for (_, k, s), w in count.items())+len(near) == len(near)**2
        populations.append(len(faces)-1)
    return populations


def check():
    terms = target()
    slopes_found = slopes()
    bounds = {}
    for name, poly, drop, lo, hi in zip(
            ['B/v', 'Po', 'P', 'm', 'F', '(F-1)/v'],
            terms+[terms[-1]-1], [1, 0, 0, 0, 0, 1],
            ['-1.34', '.999', '.999', '-.000001', '.999', '19.66'],
            ['-.62', '3.01', '2.68', '.0051', '4.99', '35.84']):
        a, b, err = bernstein(poly, 10, drop)
        assert Q(lo) < a <= b < Q(hi)
        bounds[name] = [a*10**6//1, -((-b)*10**6//1), -((-err)*10**6//1)]
    assert coeffs(terms[-1], 1)[0] == {(0, 0, 0): 1, (1, 0, 0): Q(59, 27)}
    assert sample(terms[-1], Q(0), Q(1), Q(1)) == 1
    assert Q('1.34')/9 < Q('.15')
    assert Q('.15')*13+Q('3.01')*3+Q('2.68')*9+Q('.0051')*169 < 40
    assert Q('.02')+Q(10, 96) < Q('.13')
    assert Q('1.0027')**2 > 1+Q(1, 192) and Q('.0722')**2 > Q(1, 192)
    assert Q('1.0027')+Q('.0722') < Q('1.075')
    q = Q('1.075')**9*18000/2**62
    c = Q('.9')*64*18000**6*Q('1.075')**54/2**124/(1-q)
    assert q < Q('1e-13') and c < Q('4.58e-9')
    eta = Q('2.35e-20')
    assert Q(600, 256)*Q('1e-20') < eta
    assert Q('1.5')/Q('1.47') < Q('1.04') and Q('1.74')**2 > 3
    assert Q('.02')+eta*(10+Q('1.74')*c) < Q('.03')
    assert 4*192**2*Q('1.04')*Q('1.74')*c < Q('.0013')
    assert 4*192**2*Q('.26')*96**2 < 400000000
    budget = Q('.0013')+400000000*eta
    p = Q(16, 27)
    assert p-budget > Q('.591')*(1+eta)
    assert p*(1+Q('35.84')/9)+budget < Q('2.96')
    assert p/256 == Q(1, 432)
    return dict(cut_masks=len(list(factors())), cut_triples=mass.cache_info().currsize,
                mixed_derivatives=slopes_found, tested_endpoints=incidence(),
                channel_weights=[str(triple), str(repeat), str(mixing)],
                bounds_millionths_low_high_tail=bounds,
                shift_over_eta=['0.591', '2.96'],
                scope='Exact algebra and interval consequences of stated analytic inputs.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use Python with assertions enabled')
    print(json.dumps(check(), indent=2, sort_keys=True))
