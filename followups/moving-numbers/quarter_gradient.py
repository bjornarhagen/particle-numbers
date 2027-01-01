"""Direct gradient and chord checks using positive spherical coordinates."""
import numpy as np


def state(x):
    d=np.pi/2
    prefix=np.cumprod(np.sin(d*x),axis=1)
    r=np.column_stack((np.ones(len(x)),prefix))
    z=r[:,:-1]*np.cos(d*x)
    return np.column_stack((z,r[:,-1])),r[:,:-1]


if __name__=="__main__":
    rng=np.random.default_rng(195)
    for n in (3,4,5,8,12,20,32):
        a=rng.uniform(.01,1.,(2000,n))
        a[1000:]=1-(1-a[1000:])*.001
        b=rng.uniform(.01,1.,a.shape)
        u,r=state(a)
        v,_=state(b)
        p=np.prod(a,axis=1)
        d=np.pi/2
        c=np.sqrt(n)/d
        grad2=((p[:,None]/(d*a*r))**2).sum(axis=1)
        assert np.all(grad2<=c*c-(n-1)*(1-p*p)/(2*d*d)+1e-13)
        pairs=abs(p-np.prod(b,axis=1))/np.linalg.norm(u-v,axis=1)
        assert max(pairs)<=c
        print(n,"max sampled gradient / sharp gain %.8g"%(np.sqrt(max(grad2))/c))
