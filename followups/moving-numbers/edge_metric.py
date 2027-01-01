"""Check the folded angular identity and the lower bound from local sensitivity."""
import numpy as np


def folded(x,d):
    a=d*np.abs(x)
    s=np.cumprod(np.sin(a))
    return np.r_[s[:-1]*np.cos(a[1:]),s[-1]]


if __name__=="__main__":
    rng=np.random.default_rng(189)
    count=0
    for d in (.125,.5,1.3):
        for length in (1,2,4,8):
            for _ in range(160):
                x,y=rng.random((2,length))
                left=np.sum((folded(x,d)-folded(y,d))**2)
                weights=np.cumprod(np.sin(d*x)*np.sin(d*y))
                right=(np.sin(d*x[0])-np.sin(d*y[0]))**2
                right+=np.sum(4*weights[:-1]*np.sin(d*(x[1:]-y[1:])/2)**2)
                assert abs(left-right)<1e-14
                count+=1
    print("independent folded metric examples",count)
    d=.125
    for n in (2,4,8):
        s=np.sin(d)
        # Tangent vectors of the trailing map at the all-ones corner are orthogonal.
        lengths=d*np.r_[np.cos(d),s**np.arange(1,n)]
        local=np.linalg.norm(1/lengths)
        assert abs(local*s**n-np.tan(d)/d)<1e-14
        direction=1/lengths**2
        direction/=direction.max()
        one=np.ones(n)
        nearby=one-1e-5*direction
        ratio=(1-np.prod(nearby))/np.linalg.norm(folded(one,d)-folded(nearby,d))
        assert abs(ratio/local-1)<1e-4
        for _ in range(50):
            v=folded(rng.random(n),d)
            w=folded(rng.random(n),d)
            mixed=(v+w)/2
            assert np.linalg.norm(mixed)<=s
            assert all(np.linalg.norm(mixed[i+1:])<=np.tan(d)*mixed[i] for i in range(n-1))
        print("limiting local gain / sign bound",n,"%.7g"%(local*s**n))
