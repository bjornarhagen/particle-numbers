"""Read positions on even ticks only. Two reference edges cancel the two baselines."""
from itertools import product
from random import Random


def check(a,b,d,capacity):
    r=[-2*d-4-i+2*k for i,k in enumerate([j for j in reversed(range(d+1)) for _ in range(a[j])])]
    l=[2*d+4+i+2*k for i,k in enumerate([j for j in range(d+1) for _ in range(b[j])])]
    end=4*d+2*capacity+7
    w=end+2*d+4
    displacement=lambda j,t:sum(j>i-t for i in l)-sum(j<=i+t for i in r)
    x=[displacement(i,0) for i in range(-w,w+1)]
    v=[z-displacement(i-w,-1) for i,z in enumerate(x)]
    sums=[[0]*(2*d+4) for _ in range(2)]
    for t in range(end+1):
        # Keep two independent records only to check both choices in one run.
        for j in range(-2,2*d+2):
            sums[t%2][j+2]+=x[w+j]
        for i in range(2*w):
            f=(x[i+1]>x[i])-(x[i+1]<x[i])
            v[i]+=f
            v[i+1]-=f
        x=[i+j for i,j in zip(x,v)]
    expected=[0]*(2*d+1)
    for i,u in enumerate(a):
        for j,z in enumerate(b):
            expected[i+j]+=u*z
    for row in sums:
        gaps=[j-i for i,j in zip(row,row[1:])]
        result=[u-gaps[k%2] for k,u in enumerate(gaps[2:])]
        assert result==expected
        assert gaps[0]+gaps[1]==sum(a)+sum(b)


if __name__=="__main__":
    words=list(product(range(3),repeat=2))
    for a,b in product(words,repeat=2):check(a,b,1,4)
    rng=Random(10609)
    for _ in range(64):
        a,b=([rng.randrange(3) for _ in range(5)] for _ in range(2))
        check(a,b,4,10)
    print("uniform half-rate with two references",len(words)**2+64,"passed both time choices")
