"""Keep both starting coordinates and compare exact backward equations."""
from fractions import Fraction as F
from itertools import product
from ring_walk import pair, after, killed

checks=0
for n,a,k,q in product(range(2,6),(1,3),(1,4),(0,1,5)):
    for b,c in product((-1,1),repeat=2):
        def full(j):
            x,y=divmod(j,n)
            yield ((x+b)%n)*n+y,a
            yield x*n+(y+c)%n,a
        v=killed(n*n,full,lambda j:k*int(j//n==j%n),q)
        assert sum(v)/(n*n)==pair(n,a,k,b==c,q)
        if not q:
            assert sum(v[::n+1])==F(n*n,k)
        checks+=1
    delay=after(n,a,k,1,q)
    assert delay==after(n,a,k,-1,q)
    if q:
        assert 0<delay<1
        assert (pair(n,a,k,False,q)>pair(n,a,k,True,q))==(n>2)
print("full two-particle systems",checks)
