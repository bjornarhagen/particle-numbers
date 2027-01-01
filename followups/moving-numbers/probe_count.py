"""Sharp cutoff from a tridiagonal form and equal circular spacing."""
import math
import numpy as np
from tilted_probes import number


if __name__=="__main__":
    rng=np.random.default_rng(252)
    count=0
    for R in (0,.49,.5,.61,.75,.8,.9,.99):
        k=number(R)-1
        c=math.cos(math.pi*R)
        gap=c+math.cos(math.pi/(k+1))
        assert gap>0 and (k-1)/k<=R+1e-14 and R<k/(k+1)
        a=np.diag(np.ones(k-1),1)/2
        assert abs(np.linalg.eigvalsh(a+a.T)[0]+math.cos(math.pi/(k+1)))<1e-13
        floor=gap/((1+abs(c))*k)
        j=np.arange(1,k+1)
        for rep in range(80):
            s=rng.uniform(-R,R,20)
            p=rng.exponential(size=len(s))
            p/=p.sum()
            z=np.exp(1j*math.pi*j[:,None]*s)@p
            assert abs(z).max()>=floor
            count+=1
        s=(2*np.arange(k)-(k-1))/k
        z=np.exp(1j*math.pi*j[:,None]*s).mean(axis=1)
        assert np.all(abs(z[:-1])<1e-12) and abs(abs(z[-1])-1)<1e-12
    print("detection tests",count,"sharp cutoffs",8)
