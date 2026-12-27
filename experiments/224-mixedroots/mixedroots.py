"""224. Polynomial minor certificates in the cyclic basis for the two signals."""
import csv
from itertools import combinations
from math import gcd
from pathlib import Path


HERE = Path(__file__).resolve().parent
CASES = ((13,3080,14),(11,280,10),(7,40,1))
J = (-2,-1,3)


def save(name,names,data):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        writer = csv.writer(f,lineterminator="\n")
        writer.writerow(names.split())
        writer.writerows(data)


def pack(f):
    return ".".join(str(v) for v in f) or "0"


def polynomial_functions(p):
    # Low coefficient first. Zero is the empty tuple.
    def trim(v):
        while v and not v[-1]:
            v.pop()
        return tuple(v)

    def combine(*summands):
        v = [0]*max((len(r) for _,r in summands),default=0)
        for k,r in summands:
            for j,x in enumerate(r):
                v[j] += k*x
        return trim([x%p for x in v])

    def mul(a,b):
        v = [0]*(len(a)+len(b))
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    v[i+j] += x*y
        return trim([x%p for x in v])

    def quotient(a,b):
        inv = pow(b[-1],-1,p)
        v = list(a)
        q = [0]*(len(a)-len(b)+1)
        while len(v)>=len(b):
            shift = len(v)-len(b)
            c = q[shift] = inv*v[-1]%p
            for i,x in enumerate(b):
                v[i+shift] = (v[i+shift]-c*x)%p
            while v and not v[-1]:
                v.pop()
        return tuple(q),tuple(v)

    def common(a,b):
        while b:
            a,b = b,quotient(a,b)[1]
        return combine((pow(a[-1],-1,p),a))

    def divide(a,b):
        q,r = quotient(a,b)
        assert not r
        return q

    def det(rows):
        if len(rows)==1:
            return rows[0][0]
        pieces = []
        for i,r in enumerate(rows):
            minor = [s[:-1] for j,s in enumerate(rows) if j!=i]
            pieces.append(((-1)**(len(rows)-1+i),mul(r[-1],det(minor))))
        return combine(*pieces)

    return combine,mul,common,divide,det


def cycle(n,p):
    return (p-1,)+(0,)*(n-1)+(1,)


def matrix(p):
    add,mul,_,_,_ = polynomial_functions(p)
    I = range(p)
    def cyclic(a,b):
        return [sum(a[t]*b[j-t] for t in I)%p for j in I]
    def unit():
        return [1]+[0]*(p-1)

    # (A+A*)^p=6 modulo z^p−1.
    v = [int(i in {t%p for t in J}) for i in I]
    av = [v[i]+v[-i] for i in I]
    k = [(v[i]-v[-i])*pow(6,-1,p)%p for i in I]
    for _ in range(p-1):
        k = cyclic(k,av)
    assert cyclic(k,av)==[(v[i]-v[-i])%p for i in I]
    l = [i*a%p for i,a in enumerate(k)]
    d0 = [(b-a)%p for a,b in zip(cyclic(k,k),unit())]

    # D carries a factor t^5 W throughout. Each vector entry is a
    # polynomial in t. The shift t^5 clears all Laurent denominators.
    D = [[() for _ in I] for _ in I]
    for a in J:
        for b in J:
            term = (0,)*(5+a-b)+(1,)
            for u,v,s in [(a,-b,1),(-b,a,-1)]:
                for t in I:
                    i,j = (u+t)%p,(v-t)%p
                    D[i][j] = add((1,D[i][j]),(s*int(t==0)-k[t],term))

    x = [add(*[(1,row[j]) for j in I]) for row in D]
    y = [add(*[(-j,row[j]) for j in I]) for row in D]
    W = add(*[(i,x[i]) for i in I])
    assert W==tuple(t%p for t in (1,2,0,0,-3,0,-3,0,0,2,1))

    def act(a,u,i):
        return add(*[(a[t],u[i-t]) for t in I])
    P = [add((1,act(k,y,i)),(-1,act(l,x,i))) for i in I]
    Q = [act(k,x,i) for i in I]

    def grid(expr):
        return [[expr(i,j) for j in I] for i in I]

    def double(a,b):
        return grid(lambda i,j: mul(W,add(*[(a[r]*b[s],D[i-r][j-s])
                                                for r in I for s in I])))

    # d(z)d(w) D, columns ordered constant, a, b, c, a².
    right = [double(d0,d0),double(l,d0),None,None,double(l,l)]
    # Since D is skew, its second a term is the negative transpose
    # of the first, before multiplying the sum by −1.
    tmp = right[1]
    right[1] = grid(lambda i,j: add((-1,tmp[i][j]),(1,tmp[j][i])))

    alt = [[(1,x,y),(1,P,Q)],[(1,P,y)],[(1,Q,y),(-1,x,P)],[(1,Q,x)],[]]
    sym = [[(1,y,Q),(-1,x,P)],[(1,y,y),(-1,P,P)],[(1,x,y),(-1,P,Q)],
           [(1,x,x),(-1,Q,Q)],[]]

    def terms(pairs,i,j,s):
        return add(*[(r,mul(u[i],v[j])) for r,u,v in pairs],
                   *[(s*r,mul(u[j],v[i])) for r,u,v in pairs if u is not v or s==-1])

    rows = {(i,j):[] for i in I for j in I}
    for a,b,c in zip(alt,sym,right):
        E = grid(lambda i,j: terms(b,i,j,1))
        for (i,j),row in rows.items():
            obs = c[i][j] if c is not None else ()
            val = add((1,terms(a,i,j,-1)),(-1,obs),
                      *[(-k[t],E[i-t][(j+t)%p]) for t in I])
            assert len(val)<=21
            row.append(val)

    assert all(not add((1,r),(1,s)) for (i,j),row in rows.items()
               for r,s in zip(row,rows[j,i]))
    return W,rows,D


def ranks(p,rows,G):
    _,_,common,divide,det = polynomial_functions(p)
    indices = list(combinations(range(p),2))
    while len(G)>1:
        live = G
        chosen = []
        for width in range(1,5):
            for ij in indices:
                if ij in chosen:
                    continue
                minor = det([rows[pair][1:width+1] for pair in chosen+[ij]])
                keep = divide(live,common(live,minor))
                if len(keep)>1:
                    chosen.append(ij)
                    live = keep
                    break
            else:
                yield p,len(G)-1,"","",len(G)-1,pack(G)
                return
        H = common(G,minor)
        assert len(H)<len(G) and len(minor)<=81
        yield p,len(G)-1,".".join(str(i*p+j) for i,j in chosen),pack(minor),len(H)-1,""
        G = H


def supported(p,v,r):
    n = len(v)
    return all(sum(w*v[(i-j)%n] for j,w in enumerate(r))%p==0 for i in range(n))


def roots(p,h,length,r):
    _,_,common,_,_ = polynomial_functions(p)
    hits = sum(supported(p,[(b>>i)&1 for i in range(length)],r)
               for b in range(1<<length))
    orders = {}
    for d in range(1,h+1):
        if h%d==0:
            covered = len(common(cycle(d,p),r))-1
            orders[d] = covered-sum(v for e,v in orders.items() if d%e==0)
            yield p,h,d,orders[d],pack(r),length,hits

def controls(p,length,r,W,rows,D):
    _,mul,_,divide,_ = polynomial_functions(p)
    for t in range(1,p):
        def at(v):
            return sum(x*pow(t,i,p) for i,x in enumerate(v))%p
        w = at(W)*pow(t,-5,p)%p
        # Compare directly with signed triples on integer representatives.
        tab = [[0]*p for _ in range(p)]
        for a in J:
            for b in J:
                for c in J:
                    for s in (1,-1):
                        i,j = s*(b-a),s*(a-c)
                        tab[i%p][j%p] += s*pow(t,i+j,p)
        for i,j in rows:
            signed = sum(at(D[(i-u)%p][(j+u)%p]) for k in J for u in [k,-k])
            assert (signed-2*pow(t,5,p)*tab[i][j])%p==0
        if w==0:
            yield p,"frequency",t,w,"","",""
            continue
        f,g,df,dg = (sum((a if diff else 1)*pow(t,a,p) for a in points)
                     for diff in [False,True] for points in (J,tuple(-v for v in J)))
        assert (df*g-dg*f)%p==w
        a,b,c = [z*pow(w,-1,p)%p for z in (2*f*g,df*g+dg*f,2*df*dg)]
        assert (b*b-a*c)%p==1
        basis = {}
        for row in rows.values():
            assert sum(at(v)*k for v,k in zip(row,(1,a,b,c,a*a)))%p==0
            v = [at(poly) for poly in row[1:]]

            for i,k in enumerate(v):
                if not k:
                    continue
                if i not in basis:
                    basis[i] = [(x*pow(k,-1,p))%p for x in v]
                    break
                v = [(x-k*y)%p for x,y in zip(v,basis[i])]
        yield p,"frequency",t,w,len(basis),pack([a,b,c]),""

    if len(r)>2:
        raw = divide(cycle(length,p),r)
        pattern = raw+(0,)*(length-len(raw))
        assert len(set(pattern))>1
        yield p,"weighted","","","",pack(pattern),int(supported(p,pattern,r))
    alt = (0,1)*(length//gcd(length,2))
    for name,s in (("base",r),("extra",mul(r,(1,1)))):
        yield p,name,"","","",pack(alt),int(supported(p,alt,s))


def main():
    rank_data,root_data,test_data = [],[],[]
    for p,h,length in CASES:
        W,rows,D = matrix(p)
        _,_,common,divide,_ = polynomial_functions(p)
        r = common(cycle(h,p),W)
        rank_data.extend(ranks(p,rows,divide(cycle(h,p),r)))
        root_data.extend(roots(p,h,length,r))
        test_data.extend(controls(p,length,r,W,rows,D))
    save("ranks","p before rows determinant after residual",rank_data)
    save("roots","p H order count R length passed",root_data)
    save("controls","p test frequency W rank data supported",test_data)


if __name__=="__main__":
    main()
