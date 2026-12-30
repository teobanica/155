"""Exact checks for the five independent signs in the order 9 example."""

from collections import deque
from fractions import Fraction
from itertools import combinations, product
from math import prod

# An element (s,u,e) represents (-1)^s R^u S^e. Here R=ST.
I, S, T = (0,0,0), (0,0,1), (0,-1,1)
grid = list(product(range(3), repeat=2))
chords = list(product((1,2), repeat=2))
axes = {v: j for j,v in enumerate(chords)}


def mul(a,b):
    s,u,e = a
    t,v,f = b
    return (s^t, u+(-1)**e*v, e^f)


def inv(a):
    s,u,e = a
    return (s, -(-1)**e*u, e)


def sign_table(bits):
    a,b,c,d,z = bits
    return ((I,I,I), (I,(a,0,a^b),(z,0,0)), (I,(z,0,0),(c,-(c^d),c^d)))


def generators(table,h,l,delta):
    def label(r,i):
        j = (h+i)%3
        t = (l+r)%3
        return mul(table[j][t], inv(table[(j-delta)%3][t]))
    return [mul(mul(label(0,0), inv(label(r,0))), mul(label(r,i), inv(label(0,i)))) for i,r in chords]


def powers(g):
    squares = [mul(x,x) for x in g]
    commutators = [mul(mul(x,y), mul(inv(x),inv(y))) for x,y in combinations(g,2)]
    assert all(s == e == u%2 == 0 for s,u,e in squares+commutators)
    return [u//2 for s,u,e in squares+commutators]


def transpose(a):
    return list(zip(*a))


def dot(a,b):
    return [[sum(x*y for x,y in zip(row,col)) for col in transpose(b)] for row in a]


def eliminate(a,b):
    """Solve a x=b by rational row reduction, also returning det(a)."""
    n = len(a)
    w = [list(map(Fraction,list(row)+list(rhs))) for row,rhs in zip(a,b)]
    det = Fraction(1)
    for i in range(n):
        p = next(j for j in range(i,n) if w[j][i])
        if i != p:
            w[i], w[p] = w[p], w[i]
            det = -det
        t = w[i][i]
        det *= t
        w[i] = [x/t for x in w[i]]
        for j in range(n):
            if j != i:
                v = w[j][i]
                w[j] = [x-v*y for x,y in zip(w[j],w[i])]
    return det,[row[n:] for row in w]


def determinant(a):
    return eliminate(a,[[] for _ in a])[0]


def check_grid():
    base = sign_table((0,1,0,1,0))
    data = [generators(base,h,l,1) for h,l in grid]
    cert = [powers(g) for g in data]
    scalar = []
    for bits in product(range(2),repeat=5):
        a,b,c,d,z = bits
        table = sign_table(bits)
        for h,l in grid:
            g = generators(table,h,l,1)
            assert generators(table,h,l,2) == generators(table,(h+1)%3,l,1)
            if a==b and c==d:
                scalar.append([s for s,u,e in g])
            assert powers(g) == (cert[3*h+l] if a!=b and c!=d else [0]*10)
    patterns = {tuple(sum(e*f for e,f in zip(row,x))%2 for row in scalar) for x in product(range(2),repeat=4)}
    assert len(patterns) == 16
    print("32 sign tables, 9 shifts, delta 2 repeats delta 1, scalar parity classes",len(patterns))
    print("h l  e     u              four squares then six commutators")
    for (h,l),g,row in zip(grid,data,cert):
        print(h,l,"",''.join(str(e) for s,u,e in g),"",str([u for s,u,e in g]).ljust(15),row)
    det = determinant([row[:9] for row in cert])
    assert det == 1
    print("determinant of first 9 columns",det)
    return data


def check_walsh(data):
    # At the Walsh angle R has order 4. Count the simultaneous loop values.
    moves = list(transpose(data))
    start = ((0,0,0),)*9
    seen = {start}
    queue = deque([start])
    while queue:
        x = queue.popleft()
        for g in moves:
            y = tuple((s,u%4,e) for s,u,e in map(mul,x,g))
            if y not in seen:
                queue.append(y)
                seen.add(y)
    assert len(seen)==16*2**9
    print("Walsh loop group",len(seen),"Hopf image dimension",9*len(seen))


def check_quadratic_form(data):
    chars = [tuple(e for s,u,e in g) for g in data]
    assert len(set(chars))==3
    determinants = []
    for char in sorted(set(chars)):
        rows = [g for g,v in zip(data,chars) if v==char]
        assert len(rows)==3
        m,a = [],[]
        for i,r in grid:
            j = axes.get((i,r))
            row = [0]*6
            row[r] = 1
            row[3+i] = -1 if j is None else -(-1)**char[j]
            m.append(row)
            a.append([0 if j is None else g[j][1] for g in rows])
        mt = transpose(m)
        _,solution = eliminate(dot(mt,m),dot(mt,a))
        residual = [[(u-v)/36 for u,v in zip(x,y)] for x,y in zip(a,dot(m,solution))]
        h = dot(transpose(a),residual)
        assert h==[[Fraction(1+2*int(i==j),360) for j in range(3)] for i in range(3)]
        determinants.append(determinant(h))
        print("character",''.join(map(str,char)),"360 times quadratic block",[[int(360*t) for t in r] for r in h])
    assert prod(determinants)==Fraction(1,2332800**3)
    print("determinant of full quadratic form",prod(determinants))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions.")
    data = check_grid()
    check_walsh(data)
    check_quadratic_form(data)
