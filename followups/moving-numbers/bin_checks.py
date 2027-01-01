"""Direct comparison with convolution on non-binomial stocks and a lost signal."""
from cmath import exp
from math import floor,pi
from bin_reader import measure


if __name__=="__main__":
    ntests=0
    for p in ([.125,.625,.25],[.5,.25,0,.25],[.5,0,0,.5]):
        x0=-sum(j*m for j,m in enumerate(p))
        n=len(p)-1
        h=.5
        r=n*h/2-.0625
        for b in (-2.,-.75,0.,1.125):
            a=[0j]*(2*n)
            y=[0j]*(2*n)
            for s,v in ((-r,2),(.125,-1),(r,-1)):
                q=exp(.1j*(v+b*(x0*h+s)))/3
                for j,m in enumerate(p):
                    u=x0*h+j*h+s
                    x=floor((u-x0*h+r)/h)
                    a[x]+=m*exp(.1j*(v+b*u))/3
                    y[j+floor((s+r)/h)]+=q*m*exp(.1j*b*j*h)
            assert max(abs(w-z) for w,z in zip(a,y))<1e-12
            ntests+=1
    print("weighted profiles",ntests)
    for b in (-1,1):
        a=measure(2,.25,pi/2,b,[(.5,0.,-1),(.5,0.,1)])
        assert max(map(abs,a))<1e-15
    print("lost frequency control",2)
