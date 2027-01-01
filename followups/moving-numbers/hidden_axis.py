"""Build pairs near a tangent direction lost by each proposed linear sensor."""
import numpy as np
from full_front import read


def test(k):
    k=k/np.linalg.norm(k)
    if k[0]<0:
        k=-k
    w=np.zeros_like(k)
    if k[-1]==0:
        w[-1]=1
    else:
        w[0],w[1]=k[1],-k[0]
        if not np.any(w):
            w[0]=1
        if w[0]<0:
            w=-w
        w/=np.linalg.norm(w)
    assert abs(w@k)<1e-12 and w[0]>=0
    sensor=np.eye(len(k))-np.outer(k,k)
    ratios=[]
    for h in (1e-3,1e-4,1e-5):
        z=w*np.cos(h)+k*np.sin(h)
        error=np.linalg.norm(sensor@(z-w))
        assert abs(error-(1-np.cos(h)))<1e-14
        ratios.append(abs(read(z)-read(w))/error)
    assert ratios[-1]>80*ratios[0]>0
    return ratios


if __name__=="__main__":
    rng=np.random.default_rng(191)
    count=0
    for n in range(2,9):
        for k in list(np.eye(n+1))+list(rng.normal(size=(32,n+1))):
            test(k)
            count+=1
    print("hidden directions",count)
    print("missing first coordinate, ratios",["%.4g"%x for x in test(np.array([1.,0.,0.]))])
