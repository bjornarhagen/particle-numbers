"""Least basis-table change for a second arithmetic reading."""
from fractions import Fraction as Q
from itertools import product
from near_readers import multiply, evaluate


def retaining(a,b,delta):
    m=len(a)
    out=[0]*m
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            u=i+j
            if u<m:
                out[u]+=x*y
            else:
                out[u-m+1]+=delta*x*y
    return tuple(out)


def basis(m):
    return [tuple(int(i==j) for i in range(m)) for j in range(m)]


if __name__=="__main__":
    t=Q(1,4)
    for m in (2,3,4,5,8,12):
        protected=unrestricted=0
        for a,b in product(basis(m),repeat=2):
            u=multiply(a,b)
            v=retaining(a,b,t**(m-1))
            w=multiply(a,b,t**m)
            assert v[0]==u[0]
            assert evaluate(v,t)==evaluate(w,t)==evaluate(a,t)*evaluate(b,t)
            protected=max(protected,sum(abs(x-y) for x,y in zip(u,v)))
            unrestricted=max(unrestricted,sum(abs(x-y) for x,y in zip(u,w)))
        assert protected==t**(m-1) and unrestricted==t**m
        print("m, fixed zero channel, free zero channel",m,protected,unrestricted)
