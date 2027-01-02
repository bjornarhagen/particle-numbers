"""Separate signs by fixed additional pools. Exact arithmetic only."""
from itertools import product, combinations


def rows(n):
    return [tuple(j**k for j in range(1,n+1)) for k in range(n-1)]


def measure(x):
    return tuple(map(abs,x))+tuple(abs(sum(z*y for z,y in zip(x,r))) for r in rows(len(x)))


def determinant(m):
    # Fraction-free elimination, singular submatrices return zero.
    if not m:
        return 1
    a=[list(row) for row in m]
    denom=sgn=1
    for i in range(len(a)-1):
        j=next((t for t in range(i,len(a)) if a[t][i]),None)
        if j is None:
            return 0
        if j!=i:
            a[j],a[i]=a[i],a[j]
            sgn*=-1
        for r in range(i+1,len(a)):
            for c in range(i+1,len(a)):
                val=a[i][i]*a[r][c]-a[r][i]*a[i][c]
                assert val%denom==0
                a[r][c]=val//denom
        denom=a[i][i]
    return sgn*a[-1][-1]


if __name__=="__main__":
    checked=0
    for n in range(1,9):
        all_rows=rows(n)+[tuple(int(i==j) for i in range(n)) for j in range(n)]
        for m in combinations(all_rows,n):
            assert determinant(m)
            checked+=1
    print("independent square selections",checked)
    for n in range(1,7):
        seen={}
        for x in product(range(-2,3),repeat=n):
            orbit=min(x,tuple(-t for t in x))
            assert seen.setdefault(measure(x),orbit)==orbit
        print("inputs, cases modulo global exchange",n,len(seen))
