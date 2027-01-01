"""Tangents lost by normalized linear measurements along equal-angle paths."""
import numpy as np


def check(k,d):
    n=len(k)-1
    k=k/np.linalg.norm(k)
    if k[0]<0:
        k=-k
    sign=np.where(k<0,-1.,1.)
    sign[-1]*=-1
    sign[0]=1
    def front(t):
        z=sign*np.sin(t)**np.arange(n+1)
        z[:-1]*=np.cos(t)
        return z
    if np.linalg.norm(k[:-1])==0:
        return "terminal"
    if k@front(d)<0:
        lo,hi=0.,d
        for _ in range(60):
            t=(lo+hi)/2
            if k@front(t)>0:
                lo=t
            else:
                hi=t
        assert abs(k@front(t))<1e-12 and k[-1]!=0
        return "tangent"
    t=.99999*d
    z=front(t)
    w=np.eye(n+1)[-1]-z[-1]*k/(k@z)
    observed=w-(k@w)*k
    assert abs(z@w)<1e-9 and w[-1]>=1 and np.linalg.norm(observed)<=1+1e-9
    # Verify the derivative by differentiating the sphere coordinates directly.
    jac=np.zeros((n+1,n))
    for i in range(n):
        jac[i,i]=-z[i]*np.tan(t)
        jac[i+1:,i]=z[i+1:]/np.tan(t)
    velocity=np.linalg.lstsq(jac,w,rcond=None)[0]
    dp=sign[-1]*(t/d)**n*velocity.sum()/t
    gain=(t/d)**(n-1)/(d*np.cos(t)*np.sin(t)**(n-1))
    assert np.isclose(dp,gain*w[-1],rtol=1e-9,atol=1e-9)
    return "ordinary"


if __name__=="__main__":
    from collections import Counter
    rng=np.random.default_rng(199)
    counts=Counter()
    for n in (1,2,4,8):
        for d in (.5,1.1,1.45):
            for k in list(np.eye(n+1))+list(rng.normal(size=(96,n+1))):
                counts[check(k,d)]+=1
    print("sensor tests",sum(counts.values()),dict(counts))
