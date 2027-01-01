"""Test relative timing using the independent uncentered moment map."""
from fractions import Fraction as Q
from itertools import product
from moments import info
from triples import launch, target


def decoded(g,h,s,t):
    m,x,u=g[0],g[1]+s*g[0],g[2]+2*s*g[1]+s*s*g[0]
    n,y,v=h[0],h[1]+t*h[0],h[2]+2*t*h[1]+t*t*h[0]
    k=Q(15,2)**2
    X,Y,Z=k*m*n,k*(m*y-n*x),k*((m*v+u*n)/2-x*y)
    return X,14*(Y-2*X),196*Z-392*Y+385*X


if __name__ == "__main__":
    W=list(product((-1,0,1),repeat=3))
    g={w:info(launch(w,1,-1),0) for w in W}
    h={w:info(launch(w,1,1),2) for w in W}
    for s,t in ((Q(1,8),Q(1,8)),(0,Q(1,60)),(0,-Q(1,60)),(0,Q(1,55))):
        worst=0
        for l,r in product(W,repeat=2):
            a,b,c=target(l,r)
            x,y,z=decoded(g[l],h[r],s,t)
            k=14*(t-s)
            assert (x,y,z)==(a,b+k*a,c+k*b+k*k*a/2)
            assert 2*x*z-y*y==2*a*c-b*b
            worst=max(worst,abs(z-c))
        assert worst==2*abs(k)+k*k/2
        print("cases, displacement, largest third discrepancy",len(W)**2,t-s,worst)
