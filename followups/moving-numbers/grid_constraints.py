"""Compare the predicted cutoff to exact consistency of local linear systems."""
from fractions import Fraction as Q
from itertools import product
from grid_range import cut


def rank(rows):
    i=0
    a=[r[:] for r in rows]
    for j in range(len(a[0])):
        k=next((k for k in range(i,len(a)) if a[k][j]),None)
        if k is None: continue
        a[i],a[k]=a[k],a[i]
        v=a[i][j]
        for k in range(i+1,len(a)):
            if a[k][j]:
                s=a[k][j]/v
                a[k]=[x-s*y for x,y in zip(a[k],a[i])]
        i+=1
    return i


def feasible(p,k,centered):
    r=Q(k-1,2)
    x=-sum(j*m for j,m in enumerate(p))
    rows=[]
    for j in range(k):
        a=[Q(0)]*j+p+[Q(0)]*(k-1-j)
        b=[m*(x+i-r) for i,m in enumerate(a)]
        rows.extend([a+[Q(-centered),Q(0)],b+[Q(0),Q(1)]])
    return rank(rows)==rank([r[:-1] for r in rows])


if __name__=="__main__":
    n=0
    for deg in range(1,6):
        for v in product((0,1,2),repeat=deg-1):
            for last in (1,2):
                p=[1,*v,last]
                p=[Q(i,sum(p)) for i in p]
                r,t=cut(p)
                for k in range(1,deg+3):
                    for c in (False,True):
                        want=k-1<2*r or (k-1==2*r and c and bool(t))
                        assert feasible(p,k,c)==want,(p,k,c)
                        n+=1
    print("exact systems checked",n)
