"""Sample the same laws by discrete convolution on a uniform spatial mesh."""
import numpy as np
from flat_stock import bump


if __name__=="__main__":
    for k in (500,1000,2000):
        x=np.arange(-k,k+1)/k
        a=np.arange(-4*k//5,4*k//5+1)/k
        b=np.arange(-k//5,k//5+1)/k
        p=np.ones(len(a))
        p[[0,-1]]=.5
        density=np.convolve(p,bump(5*b))
        density/=density.sum()
        tail=abs(x)<.6
        assert np.ptp(density[tail])<1e-14
        for s in (.04,.28,.3):
            u=x+s
            f=u*bump(u/.3)
            c=((x*x*bump(x/.3)).sum()/k)/1.6
            assert abs(density@(f*(7-5*u))/c+5)<1e-9
        print("convolution points",len(x))
