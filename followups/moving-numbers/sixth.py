"""Exact sixth-order signals via separated polynomials on four time slots.

Variables 0..5 stand for a/N through h/N. A term holds a polynomial in s,
four polynomials in local y, and a sorted list of variable indices.
"""
from functools import lru_cache
from fractions import Fraction as Q
from math import lcm
from collections import defaultdict
from triples import launch, nodes, weights
from moments import phi, at


def trim(p):
    i = len(p)
    while i and not p[i-1]:
        i -= 1
    return tuple(p[:i])


@lru_cache(None)
def times(a,b):
    if not a or not b:
        return ()
    d = lcm(*(Q(x).denominator for x in a))
    e = lcm(*(Q(x).denominator for x in b))
    u = [int(x*d) for x in a]
    v = [int(x*e) for x in b]
    out = [0]*(len(u)+len(v)-1)
    for i,x in enumerate(u):
        if x:
            for j,y in enumerate(v):
                out[i+j] += x*y
    return tuple(Q(x,d*e) for x in out)


@lru_cache(None)
def I(a):
    return (Q(0),)+tuple(Q(v,i+1) for i,v in enumerate(a)) if a else ()


@lru_cache(None)
def Y(b):
    result = []
    carry = Q(0)
    for p in b:
        v = trim((carry,)+I(p)[1:])
        result.append(v)
        carry = sum(v,Q(0))
    return tuple(result)


@lru_cache(None)
def derivative(p):
    return tuple(i*v for i,v in enumerate(p) if i)


def simplify(*streams):
    partial = {}
    for stream in streams:
        for a,b,k in stream:
            if not a or not any(b):
                continue
            idx = a,k
            if idx not in partial:
                partial[idx] = b
                continue
            def plus(u,v):
                w = list(u) if len(u)>=len(v) else list(v)
                for i,p in enumerate(v if len(u)>=len(v) else u):
                    w[i] += p
                return trim(w)
            partial[idx] = tuple(plus(p,q) for p,q in zip(partial[idx],b))
    return [(a,b,k) for (a,k),b in partial.items() if any(b)]


def mult(x,y):
    return simplify((times(a,c),tuple(times(p,q) for p,q in zip(b,d)),tuple(sorted(i+j)))
                    for a,b,i in x for c,d,j in y)


def scale(s,x):
    return [(a,tuple(tuple(s*v for v in p) for p in b),k) for a,b,k in x]


def S(x):
    return [(I(a),b,k) for a,b,k in x]


def T(x):
    return [(a,Y(b),k) for a,b,k in x]


def P(x):
    return S(T(x))


def D(x):
    return simplify(S(x),scale(-1,T(x)))


def B(x):
    return simplify(scale(2,x),S([(a,tuple(map(derivative,b)),k) for a,b,k in x]),
                    T([(derivative(a),b,k) for a,b,k in x]))


def inputs(offset):
    ans = []
    for i in range(3):
        y = [()]*4
        word = [0,0,0]
        word[i] = 1
        y[offset] = trim(launch(word,1,offset-1))
        ans.append(((Q(1),),tuple(y),(i+3*(offset//2),)))
    return ans


def expand():
    f = [(tuple(map(Q,phi)),((Q(1),),)*4,())]
    g,h = inputs(0),inputs(2)
    A0 = mult(g,f)
    U0,Q0 = P(A0),D(A0)
    V0 = P(mult(h,Q0))
    q1 = scale(-1,B(mult(U0,g)))
    v1 = P(mult(U0,f))
    A1 = simplify(mult(g,q1),mult(f,v1))
    load = mult(V0,h)
    U1 = simplify(P(A1),scale(-1,D(load)))
    Q1 = simplify(D(A1),scale(-1,B(load)))
    V1 = P(mult(h,Q1))
    w2 = P(mult(V0,Q0))
    q2 = scale(-1,B(simplify(mult(U1,g),mult(U0,v1))))
    v2 = P(simplify(mult(U1,f),mult(U0,q1)))
    A2 = simplify(mult(g,q2),mult(v1,q1),mult(v2,f))
    Q2 = simplify(D(A2),scale(-1,B(mult(V1,h))))
    return mult(h,Q0), mult(h,Q1), simplify(mult(h,Q2),mult(w2,Q0))


@lru_cache(None)
def sample(p,rev):
    return tuple(at(p,1-s if rev else s) for s in nodes)


def signal(terms):
    y = defaultdict(lambda:[Q(0)]*5)
    for a,b,k in simplify(S(terms),T(terms)):
        for i,(v,w) in enumerate(zip(sample(a,False),sample(b[-1],True))):
            y[k][i] -= v*w
    return {k:v for k,v in y.items() if any(v)}


def projections(y):
    return {k:[sum(a*b for a,b in zip(row,v)) for row in weights] for k,v in y.items()}


def bound(z):
    # Final row errors are sums of these terms at their respective powers.
    return [sum(abs(c[i]) for c in z.values()) for i in range(5)]


if __name__ == "__main__":
    for j,terms in enumerate(expand(),1):
        y = signal(terms)
        assert all(len(key)<=2*j and len(key)%2==0 for key in y)
        z = projections(y)
        print("power, terms, monomials",2*j,len(terms),len(y))
        print("absolute sums after inversion",*(f"{float(v):.7g}" for v in bound(z)))
        if j==3:
            print("last row at sixth order, limiting coefficient",
                  float(sum(abs(196*512*v[3]+392*1536*v[4]) for v in z.values())*Q(225,4*4096)))
