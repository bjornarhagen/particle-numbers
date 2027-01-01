"""Independent Gaussian integration and an exact ambiguity if the drift cap goes."""
import numpy as np
from gaussian_stock import population


if __name__=="__main__":
    x,w=np.polynomial.hermite.hermgauss(80)
    s=np.array([-.4,.4])
    y=np.sign(s)
    p=np.array([.5,.5])
    checked=0
    for b in (0.,3.,-.7):
        for k in (.5,1.,2.,4.):
            u=x[:,None]*np.sqrt(2)+s
            v=y+b*u
            est=[w@(z*np.sin(k*u))@p/np.sqrt(np.pi) for z in (u,v)]
            assert np.allclose(est,population(s,y,p,b,k),atol=1e-13,rtol=0)
            checked+=1
    print("independent integrals",checked)
    for sign in (-1,1):
        # X,S iid standard normal. b=sign, Y=-2 sign S.
        a=np.array([[1,1],[sign,-sign]])
        assert np.array_equal(a@a.T,2*np.eye(2))
    print("identical unbounded laws for opposite slopes")
