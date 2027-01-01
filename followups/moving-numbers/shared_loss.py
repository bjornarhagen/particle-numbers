"""Matched loss versus independent loss, with the same one-block marginal."""
import numpy as np


if __name__=="__main__":
    rng=np.random.default_rng(281)
    n=50000
    z=np.ones(n,dtype=np.int64)
    a=z.copy()
    b=2*z.copy()
    for k in range(1,13):
        z=rng.binomial(4*z,.5)
        factor=rng.binomial(4,.5,size=n)
        a*=factor
        b*=factor
        assert (b==2*a).all()
        if k in (1,4,12):
            var=float(np.var(z/2**k))
            assert abs(var-.5*(1-2**(-k)))<.022
            assert abs(np.mean(a>0)-(15/16)**k)<.012
            print("generation, independent variance, common survival",k,round(var,4),round(float(np.mean(a>0)),4))
