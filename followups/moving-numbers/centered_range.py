"""Two fixed averages on a stock with unknown correlated shifts and centered Y."""
from fractions import Fraction as Q
from one_stock import stock
from offset_range import label


def weights(r):
    assert 0<=r<1
    r=max(Q(3,4),r)
    pts=set()
    for t in (-r,r-Q(3,2)):
        g=[t+1-r+Q(j,2) for j in range(3)]
        g.append(-2*g[0]-g[1])
        x=(-10*g[0]+3*g[1]-g[2])/7
        y=-3*x-4*g[0]
        f=[x,y,-3*y-4*g[1]]
        for j in range(4):
            f.append(-2*f[j]-f[j+1])
            assert f[j+3]-f[j]==4*g[j]
        pts.update((t+Q(j-1,2),a-1) for j,a in enumerate(f))
    return sorted(pts)


def read(r,b,shifts):
    p=weights(r)
    v=u=Q(0)
    for m,x in stock():
        for n,t,y in shifts:
            factor=m*n*label(t+x,p)
            u+=factor*(t+x)
            v+=factor*(y+b*(t+x))
    return v,u


if __name__=="__main__":
    for r in (Q(3,4),Q(4,5),Q(9,10),Q(99,100),Q(999,1000)):
        p=weights(r)
        ts={x-u for x,y in p for m,u in stock() if -r<=x-u<=r}|{-r,r}
        vals=[]
        for t in ts:
            assert sum(m*label(t+x,p) for m,x in stock())==-1
            vals.append(sum(m*(t+x)*label(t+x,p) for m,x in stock()))
        assert min(vals)==1-r
        for b in (-7,0,Q(2,3)):
            v,u=read(r,b,[(Q(1,3),-r,1),(Q(2,3),r,-Q(1,2))])
            assert v==b*u
        print("radius, minimum denominator, peak weight",r,min(vals),max(abs(y) for x,y in p))
