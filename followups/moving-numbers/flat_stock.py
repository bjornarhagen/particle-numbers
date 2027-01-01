"""A C-infinity stock and reading with a compact overlap. Both edges are smooth."""
import numpy as np


def bump(x):
    y=np.zeros_like(x)
    ok=abs(x)<1
    y[ok]=np.exp(-1/(1-x[ok]**2))
    return y


def setup(n,r):
    x,w=np.polynomial.legendre.leggauss(n)
    # X is the convolution of a uniform [-.8,.8] and a smooth bump on [-.2,.2].
    q=w*bump(x)
    q/=q.sum()
    d=.6-r
    z=(w@(x*x*bump(x)))*d**2/1.6
    return x,w,q,d,z


def act(t,y,b,n,r):
    x,w,q,d,z=setup(n,r)
    # Independent averages over shift due to the bump and the broad uniform.
    # Restrict quadrature to the actual intersection with the reading window.
    lo=np.maximum(-d,t+.2*x-.8)
    hi=np.minimum(d,t+.2*x+.8)
    width=np.maximum(0.,hi-lo)
    u=lo[:,None]+width[:,None]*(1+x[None,:])/2
    f=(u/d)*bump(u/d)/z
    return (q*width)@((f*(y+b*u))@w)/3.2


if __name__=="__main__":
    for r in (.1,.3,.55):
        z=[act(s,4,-3,96,r) for s in (-r,0,r/2,r)]
        assert max(abs(v+3) for v in z)<1e-9
        _,_,_,d,c=setup(96,r)
        print("shift, overlap, calibration",r,round(d,5),round(1/c,6))
    for s in (.3,.4,.6,.8):
        print("actual shift, output when b is zero",s,round(act(s,1,0,128,.3),7))
