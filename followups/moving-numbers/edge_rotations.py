"""Look for continuous symmetries by independent differential rank tests."""
from itertools import combinations
import numpy as np


def probe(angles):
    # Build a tangent frame by differentiating hyperspherical coordinates.
    m=len(angles)
    p=np.zeros(m+1)
    p[0]=1
    t=np.zeros((m+1,m))
    for i,a in enumerate(angles):
        c,s=np.cos(a),np.sin(a)
        p[i:i+2]=p[i]*np.array([c,s])
        t[i+1]=s*t[i]
        t[i]*=c
        t[i:i+2,i]=[-p[i+1],p[i]]
    assert abs(t.T@p).max()<1e-12
    # Gradient of log product, then its response to each plane rotation.
    g=t@((1/angles)/(t*t).sum(axis=0))
    assert np.max(abs(t.T@g-1/angles))<1e-9
    return [g[i]*p[j]-g[j]*p[i] for i,j in combinations(range(m+1),2)]


if __name__=="__main__":
    rng=np.random.default_rng(180188)
    for m in range(1,8):
        count=m*(m+1)//2
        rows=np.array([probe(rng.uniform(.015,.12,m)) for _ in range(5*count)])
        rows/=np.linalg.norm(rows,axis=0)
        s=np.linalg.svd(rows,compute_uv=False)
        assert s[-1]>1e-8
        print("angles",m,"rotation columns",count,"smallest scaled singular value %.4g"%s[-1])
