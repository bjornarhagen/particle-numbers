"""Add a separate heading refresh clock by restoring deferred draws."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import product
from ring_headings import transitions
from ring_packet import signals,diff


def contrast(rho,u,v):
    @lru_cache(None)
    def calc(s,k):
        if k==1:
            rate=4*sum(p==q and min(x,y)<2 for i,(x,p,d) in enumerate(s)
                       for y,q,e in s[:i])
            return (-rate,rate)
        out=[0]*(k+1)
        rows=list(transitions(s,3))
        for i,(x,p,d) in enumerate(s):
            if d:
                rows.append((tuple(sorted(s[:i]+s[i+1:]+((x,p,0),))),4*rho,0))
        diag=0
        for t,r,z in rows:
            diag+=r
            for j,m in enumerate(calc(t,k-1)):
                out[j+z]+=r*m
        for j,m in enumerate(calc(s,k-1)):
            out[j]-=diag*m
        return tuple(out)

    def measure(w,k):
        values=[calc(tuple(sorted(zip(map("IABC".index,w),(0,i,j),(0,0,0)))),k)
                for i,j in product(range(3),repeat=2)]
        return tuple(F(sum(z),9*4**k) for z in zip(*values))
    result=[diff(measure(u,k),measure(v,k)) for k in (5,6)]
    calc.cache_clear()
    return result


for a,b in (("IBC","IBB"),("IAA","III")):
    f,g=contrast(0,a,b)
    assert any(f)
    for rate in (1,3):
        u,v=contrast(rate,a,b)
        assert u==f and diff(v,g)==tuple(-2*rate*x for x in f)+(0,)
        print(a,b,"refresh rate",rate,"sixth change",*signals(diff(v,g)))
