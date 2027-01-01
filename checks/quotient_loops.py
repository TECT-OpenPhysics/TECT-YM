"""Exact checks for point-group multiplicities, charge choices and Wilson tests."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import prod
import json

if not __debug__:
    raise RuntimeError("Run without -O")


def rank(a):
    a = [list(map(Q, row)) for row in a]
    h = 0
    for j in range(len(a[0])):
        k = next((r for r in range(h, len(a)) if a[r][j]), None)
        if k is None:
            continue
        a[h], a[k] = a[k], a[h]
        for r in range(h+1, len(a)):
            f = a[r][j]/a[h][j]
            a[r] = [v-f*w for v, w in zip(a[r], a[h])]
        h += 1
    return h


def neg(x):
    return tuple(-a for a in x)


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def rep(x):
    return min(tuple((a+b) % 4 for a in x) for b in (0, 2))


def edge(x, y):
    a, b = (rep(x), sub(y, x)), (rep(y), sub(x, y))
    assert a != b
    return (a, 1) if a < b else (b, -1)


def orbital(maps):
    # Direct signed orbit count on matrix units. A negative stabilizer
    # forces the coefficient of that orbit to vanish.
    n = len(maps[0])
    todo = set(product(range(n), repeat=2))
    count = 0
    while todo:
        i, j = min(todo)
        orbit = {(p[i][0], p[j][0], p[i][1]*p[j][1]) for p in maps}
        count += (i, j, -1) not in orbit
        todo -= {(a, b) for a, b, _ in orbit}
    return count


def cells():
    signs = list(product((-1, 1), repeat=3))
    v = sorted({tuple(a*b for a, b in zip(p, t))
                for p in permutations((0, 1, 2)) for t in signs})
    e = [(x, y) for x, y in combinations(v, 2) if dot(sub(x, y), sub(x, y)) == 2]
    f = [x for x in product((-1, 0, 1), repeat=3) if dot(x, x) in (1, 3)]
    assert (len(v), len(e), len(f)) == (24, 36, 14)
    V, E, F = sorted(set(map(rep, v))), sorted({edge(*p)[0] for p in e}), [x for x in f if x > neg(x)]
    assert (len(V), len(E), len(F)) == (6, 12, 7)
    assert all(sum(rep(x) == a for x in v) == 4 for a in V)
    assert all(sum(edge(*p)[0] == a for p in e) == 3 for a in E)
    b1 = [[int(rep(sub(x, neg(d))) == a)-int(x == a) for x, d in E] for a in V]
    b2 = [[0]*len(F) for _ in E]
    for j, n in enumerate(F):
        h = 2 if dot(n, n) == 1 else 3
        for x, y in e:
            if dot(n, x) == dot(n, y) == h:
                cross = tuple(x[k]*y[l]-x[l]*y[k] for k, l in ((1, 2), (2, 0), (0, 1)))
                s = dot(cross, n)
                assert s
                a, sign = edge(x, y)
                b2[E.index(a)][j] += sign*(1 if s > 0 else -1)
    assert all(dot(r, c) == 0 for r in b1 for c in zip(*b2))
    assert (rank(b1), rank(b2)) == (5, 4)
    tables = {k: [] for k in ('vertices', 'faces', 'oriented_edges',
                               'glued_vertices', 'glued_edges', 'glued_faces',
                               'glued_scalar_faces')}
    chars, proper = [], []
    for p in permutations(range(3)):
        parity = (-1)**sum(p[i] > p[j] for i, j in combinations(range(3), 2))
        for t in signs:
            def g(x):
                return tuple(t[i]*x[p[i]] for i in range(3))
            d = parity*prod(t)
            tr = d*sum(t[i] for i in range(3) if p[i] == i)
            c = [1, parity, sum(p[i] == i for i in range(3))-1, tr, parity*tr]
            chars.append(c+[d*a for a in c])
            if d == 1:
                proper.append(len(chars)-1)
            for key, xs in [('vertices', v), ('faces', f), ('glued_vertices', V)]:
                tables[key].append([(xs.index(rep(g(x)) if xs is V else g(x)), 1) for x in xs])
            tables['oriented_edges'].append([(e.index(tuple(sorted((g(x), g(y))))),
                                                1 if g(x) < g(y) else -1) for x, y in e])
            em = []
            for x, dx in E:
                a, s = edge(g(x), g(sub(x, neg(dx))))
                em.append((E.index(a), s))
            tables['glued_edges'].append(em)
            fm = [(F.index(max(g(x), neg(g(x)))), d*(1 if g(x) in F else -1)) for x in F]
            tables['glued_faces'].append(fm)
            tables['glued_scalar_faces'].append([(i, 1) for i, s in fm])
            vm = tables['glued_vertices'][-1]
            for b, left, right in [(b1, vm, em), (b2, em, fm)]:
                assert all(b[i][j] == u*w*b[r][s] for i, (r, u) in enumerate(left)
                           for j, (s, w) in enumerate(right))
    out = {}
    for name, group, size in [('full', range(48), 10), ('proper', proper, 5)]:
        rows = [[chars[k][j] for k in group] for j in range(size)]
        assert all(dot(x, y) == len(group)*int(i == j)
                   for i, x in enumerate(rows) for j, y in enumerate(rows))
        out[name] = {}
        for key, ops in tables.items():
            maps = [ops[k] for k in group]
            assert all(sorted(i for i, _ in m) == list(range(len(m))) for m in maps)
            chi = [sum(s for i, (j, s) in enumerate(m) if i == j) for m in maps]
            mult = [dot(x, chi)//len(group) for x in rows]
            assert min(mult) >= 0 and all(dot(mult, chars[k][:size]) == y for k, y in zip(group, chi))
            assert dot(mult, mult) == orbital(maps)
            out[name][key] = mult
    a = out['full']
    assert a['vertices'] == [1, 1, 2, 1, 1, 0, 0, 0, 2, 2]
    assert a['faces'] == [2, 0, 1, 0, 1, 0, 1, 0, 2, 0]
    assert a['oriented_edges'] == [0, 2, 2, 3, 1, 1, 0, 1, 2, 3]
    assert a['glued_vertices'] == [1, 0, 1, 0, 0, 0, 0, 0, 0, 1]
    assert a['glued_edges'] == [0, 1, 1, 1, 0, 0, 0, 0, 1, 1]
    assert a['glued_faces'] == [0, 1, 0, 2, 0, 0, 0, 0, 0, 0]
    assert a['glued_scalar_faces'] == [2, 0, 1, 0, 1, 0, 0, 0, 0, 0]
    for key, m in a.items():
        assert out['proper'][key] == [x+y for x, y in zip(m, m[5:])]
    return dict(out, ranks=[rank(b1), rank(b2)])


def matter():
    # One row per exterior monomial, with independent traceless Cartan tests.
    slots = [(i, j) for i in range(4) for j in range(3) if (i+j) % 2 == 0]
    order = [(1, 1), (2, 0), (2, 2), (3, 1), (0, 2), (0, 0)]
    assert sorted(order) == slots
    rows = []
    for size in (0, 2, 4):
        for I in combinations(range(5), size):
            i = sum(j < 3 for j in I)
            rows.append((order.index((i, size-i)), I))
    q = [-2*i+3*j for i, j in order]
    assert q == [1, -4, 2, -3, 6, 0] and len(rows) == 16
    assert [sum(k == j for k, _ in rows) for j in range(6)] == [6, 3, 3, 2, 1, 1]
    assert sum(len(set(I) & {3, 4}) == 1 for k, I in rows)//2 == 4

    def traces(charges, h):
        values = []
        for k, I in rows:
            c = sum(h[i] for i in I if i < 3)
            w = int(3 in I)-int(4 in I)
            z = charges[k]
            values.append((c**3, w**3, c*c*z, w*w*z, z**3, z))
        return list(map(sum, zip(*values)))

    def kernel(charges):
        return [(a, b, c) for a, b, c in product(range(3), range(2), range(6))
                if all((2*a*i+3*b*j+c*z) % 6 == 0 for (i, j), z in zip(order, charges))]

    for charges in (q, [1, 8, -10, -3, -6, 12]):
        assert set(kernel(charges)) == {(i % 3, i % 2, i) for i in range(6)}
        for a, b in product(range(-3, 4), repeat=2):
            assert traces(charges, (a, b, -a-b)) == [0]*6
    assert traces(q[:-1]+[6], (1, 1, -2)) == [0, 0, 0, 0, 216, 6]
    for u, e in product(range(-16, 17), repeat=2):
        test = [1, u, -2-u, -3, e, 6-e]
        assert traces(test, (1, 1, -2))[4] == 18*((e-3)**2-(u+1)**2)
    return dict(q=q, alternative=[1, 8, -10, -3, -6, 12], kernel=sorted(kernel(q)),
                traces=traces(q, (1, 1, -2)), doublets=4)


def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e-b*f-c*g-d*h, a*f+b*e+c*h-d*g,
            a*g+c*e+d*f-b*h, a*h+d*e+b*g-c*f)


def times(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c


def loops():
    def unit(a, b):
        return (Q(a, 5), Q(b, 5))

    def scale(a, u):
        return tuple(a*x for x in u)

    def star(x):
        return (x[0], -x[1])

    def inv(x):
        return (x[0],)+neg(x[1:])

    def test(x, y, z):
        return (1-dot(x, x)-dot(y, y)-dot(z, z)
                + 2*times(times(x, y), star(z))[0])

    axes = [tuple(Q(i == j) for i in range(4)) for j in range(4)]
    quats = axes+[tuple(Q(t, 2) for t in a) for a in product((-1, 1), repeat=4)]
    phases = [unit(3, 4), unit(0, -5), unit(-4, 3)]
    count = 0
    total = 0
    for a, b in product(quats, repeat=2):
        z = mul(a, b)[0]
        f = dot(a[1:], a[1:])*dot(b[1:], b[1:])-dot(a[1:], b[1:])**2
        assert 2*f == 1-mul(mul(a, b), mul(inv(a), inv(b)))[0]
        if a in axes and b in axes:
            total += f
        for u, v in product(phases, repeat=2):
            x, y = scale(a[0], u), scale(b[0], v)
            w = scale(z, times(u, v))
            assert test(x, y, w) == f
            assert test(x, star(y), scale(mul(a, inv(b))[0], times(u, star(v)))) == f
            assert test(x, y, w) == test(neg(x), y, neg(w))
            count += 1
    assert total/len(axes)**2 == Q(3, 8)
    assert test((1, 0), (1, 0), (0, 1)) < 0
    # Clock/shift in SU(3), and a commuting control with the same first traces.
    # Pair (D,S) vs (D,D), D=diag(1,w,w^2), S a cyclic shift.
    def mm(a, b):
        return tuple((b[j][0], (z+b[j][1]) % 3) for j, z in a)

    def adj(a):
        return tuple((i, -z % 3) for j, i, z in sorted((j, i, z) for i, (j, z) in enumerate(a)))

    def trace(a):
        weights = ((1, 0), (0, 1), (-1, -1))
        diag = [weights[z] for i, (j, z) in enumerate(a) if i == j]
        return tuple(sum(t[k] for t in diag) for k in range(2))

    d = tuple((i, i) for i in range(3))
    s = tuple(((i+1) % 3, 0) for i in range(3))
    colors = []
    for a, b in [(d, s), (d, d)]:
        assert trace(a) == trace(b) == trace(mm(a, b)) == (0, 0)
        x, y = trace(mm(mm(a, b), mm(adj(a), adj(b))))
        colors.append(1-Q(2*x-y, 6))
    assert colors == [Q(3, 2), 0]
    return dict(pairs=count, weak_haar=str(total/len(axes)**2),
                color_contrast=list(map(str, colors)))


if __name__ == '__main__':
    print(json.dumps(dict(cell=cells(), matter=matter(), loops=loops()), indent=2, sort_keys=True))
