"""Continuous-time walks on a ring. Exact linear systems for mean waits or discounted contacts."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product


def solve(rows,rhs):
    # Nonsingular diagonally dominant killed-walk systems, sparse forward elimination.
    out=list(map(F,rhs))
    a=[{k:F(v) for k,v in row.items() if v} for row in rows]
    for k,r in enumerate(a):
        for j in range(k+1,len(a)):
            row=a[j]
            v=row.pop(k,0)
            if not v:
                continue
            scale=v/r[k]
            out[j]-=out[k]*scale
            for t,z in r.items():
                if t>k:
                    row[t]=row.get(t,0)-z*scale
    for k in reversed(range(len(a))):
        out[k]=(out[k]-sum(v*out[j] for j,v in a[k].items() if j>k))/a[k][k]
    return tuple(out)


def killed(size,hops,hazard,q):
    # q=0 asks for mean. Otherwise ask for Pr(contact before Exp(q)).
    matrix=[]
    rhs=[]
    for j in range(size):
        h=hazard(j)
        row={j:h+q}
        for k,r in hops(j):
            row[j]+=r
            row[k]=row.get(k,0)-r
        matrix.append(row)
        rhs.append(h if q else 1)
    return solve(matrix,rhs)


@lru_cache(None)
def pair(n,a,k,same,q=0):
    def hops(j):
        yield (j+1)%n,a
        yield (j+(-1 if same else 1))%n,a
    values=killed(n,hops,lambda j:k*int(j==0),q)
    return sum(values)/n


@lru_cache(None)
def after(n,a,k,sign=1,q=0):
    # Light positions relative to the surviving heavy.
    def moves(j):
        u,v=divmod(j,n)
        for d in (-1,1):
            yield ((u+d)%n)*n+v,F(a,2)
            yield u*n+(v+d)%n,F(a,2)
        yield ((u-sign)%n)*n+(v-sign)%n,a
    def hazard(j):
        u,v=divmod(j,n)
        return k*((u==0)+(v==0)+(u==v))
    return killed(n*n,moves,hazard,q)[0]


def closed(n,a,k,same):
    delay=F(n*n-1,12*a) if same else F(n-1,4*a)
    return F(n,k)+delay


if __name__=="__main__":
    for n in range(2,9):
        delay=after(n,1,1)
        assert delay==after(n,1,1,-1)
        same,opposite=[pair(n,1,1,b)+delay for b in (True,False)]
        assert same-opposite==F((n-1)*(n-2),12)
        print("sites, first visible means, gap",n,round(float(same),6),
              round(float(opposite),6),same-opposite)
    for n,a,k,same in product(range(2,25),(1,2,5),(1,3,11),(True,False)):
        assert pair(n,a,k,same)==closed(n,a,k,same)
    print("mean identities",23*18)
