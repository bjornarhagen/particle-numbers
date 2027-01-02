"""Strict balance and explicit ambiguity witnesses for square signal matrices."""
from itertools import combinations
from one_view_search import stock_rows, dot
from three_readings import det

W=(1,1,2,2)


def coefficients(M):
    d=det(M)
    return tuple((1 if d>0 else -1)*det(M[:i]+(W,)+M[i+1:]) for i in range(4))


def obstruction(M,a):
    low=next(i for i in range(4) if a[i]<=0)
    high=next(i for i in range(4) if a[i]>0)
    v=[0]*4
    v[low]=a[high]
    v[high]=-a[low]
    cols=tuple(zip(*M))
    z=[det(cols[:j]+(tuple(v),)+cols[j+1:])*(1 if det(M)>0 else -1)
       for j in range(4)]
    return tuple(max(0,-x) for x in z),tuple(max(0,x) for x in z)


if __name__=="__main__":
    tally=[0,0,0]
    for M in combinations(stock_rows((2,0,1,0)),4):
        d=abs(det(M))
        if not d:
            tally[0]+=1
            continue
        a=coefficients(M)
        assert tuple(dot(a,c) for c in zip(*M))==tuple(d*w for w in W)
        if min(a)>0:
            tally[1]+=1
        else:
            x,y=obstruction(M,a)
            assert x!=y and dot(W,x)==dot(W,y)
            assert all(dot(r,x)<=dot(r,y) for r in M)
            tally[2]+=1
    print("singular, balanced, explicit obstructions",tally)
