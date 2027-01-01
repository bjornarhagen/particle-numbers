"""Lower bounds for real interval error, with rational interpolation weights."""
from fractions import Fraction as Q
from math import factorial, prod


def bound(gain,rate,n):
    x=gain+1
    nodes=[Q(2*i,n-1)-1 for i in range(n)]
    product=prod(x-u for u in nodes)
    remainder=gain*rate**n*product/factorial(n)
    weights=[prod((x-z)/(y-z) for z in nodes if z!=y) for y in nodes]
    assert sum(weights)==1 and sum(w*y for w,y in zip(weights,nodes))==x
    return (1-remainder)/sum(map(abs,weights))


if __name__=="__main__":
    for gain,rate in ((1,1),(2,1),(1,2),(2,2),(4,2)):
        error,n=max((bound(gain,rate,k),k) for k in range(2,39))
        assert error>0
        print("gain",gain,"rate",rate,"nodes",n,"error at least %.6g"%float(error))
