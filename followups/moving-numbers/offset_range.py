"""Exact label reader for the three-position profile, allowing overlapping supports."""
from fractions import Fraction as Q
from one_stock import stock


def knots(r):
    assert Q(1,2)<=r<Q(3,4)
    values=[Q(n,7) for n in (-8,-4,-16,20,24,12)]
    return [(z+Q(j,2),f) for j,f in enumerate(values)
            for z in (-r-Q(1,2),r-Q(3,2))]


def label(u,points):
    if u<=points[0][0]: return points[0][1]
    for (x,y),(a,b) in zip(points,points[1:]):
        if u<=a:
            return y+(b-y)*(u-x)/(a-x)
    return points[-1][1]


if __name__=="__main__":
    count=0
    for r in (Q(1,2),Q(9,16),Q(2,3),Q(7,10),Q(749,1000)):
        p=knots(r)
        # The constraints are piecewise affine. Test every breakpoint.
        ts={x-u for x,y in p for m,u in stock() if -r<=x-u<=r}|{-r,r}
        for t in ts:
            assert sum(m*label(t+x,p) for m,x in stock())==0
            assert sum(m*x*label(t+x,p) for m,x in stock())==1
            count+=1
        slopes=[abs((b-y)/(a-x)) for (x,y),(a,b) in zip(p,p[1:]) if x!=a]
        assert max(slopes)==Q(36,7)/(Q(3,2)-2*r)
        print("radius, peak slope",r,max(slopes))
    print("breakpoint tests",count)
