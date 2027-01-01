"""Exact matching clouds at the equality boundary for asymmetric profiles."""
from collections import defaultdict
from fractions import Fraction as Q


def cloud(stock,b,center):
    out=defaultdict(Q)
    for x,p in stock:
        for w,q in stock:
            u=x+w-center
            v=(w if b==0 else center-w)+b*u
            out[(u,v)]+=p*q
    return dict(out)


if __name__=="__main__":
    for k in range(2,15):
        stock=[(Q(j*j),Q(2*j+1,k*k)) for j in range(k)]
        m=sum(x*p for x,p in stock)
        stock=[(x-m,p) for x,p in stock]
        c=(stock[0][0]+stock[-1][0])/2
        assert sum(p for x,p in stock)==1
        assert cloud(stock,0,c)==cloud(stock,1,c)
        assert c!=0
    print("asymmetric exact pairs",13)
    stock=[(Q(-1),Q(1,4)),(Q(0),Q(1,2)),(Q(1),Q(1,4))]
    assert cloud(stock,0,0)==cloud(stock,1,0)
    print("centered exact pair at half width",len(cloud(stock,1,0)))
