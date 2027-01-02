"""Check all smaller deterministic count thresholds by repeated convolution."""
from fractions import Fraction as F
from ring_counts import TABLE


def advance(p,u):
    return [(1-p)*x+p*y for x,y in zip(u+[0],[0]+u)]


for k,t,u,v in TABLE+((1,22,".054",".457"),):
    n,j={(1,2):(38,3),(4,2):(13,2),(16,1):(8,1),(1,22):(22,5)}[k,t]
    a=b=[F(1)]
    for i in range(1,n+1):
        a,b=advance(F(u),a),advance(F(v),b)
        ok=[z for z in range(i+2) if max(sum(a[z:]),sum(b[:z]))<F(1,100)]
        if i<n:
            assert not ok
        else:
            assert j in ok
    print("verified first deterministic threshold",n,j)
