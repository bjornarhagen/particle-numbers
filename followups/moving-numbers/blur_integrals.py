"""Independent double quadrature of readings before and after the shear."""
import numpy as np
from blur_stock import sine_gain


if __name__=="__main__":
    x,w=np.polynomial.legendre.leggauss(64)
    y,v=np.polynomial.hermite.hermgauss(64)
    weight=w[:,None]*v/(2*np.sqrt(np.pi))
    count=0
    for width in (.1,.5,1.):
        for s in (-.2,.2,.49):
            u=x[:,None]+s+np.sqrt(2)*width*y
            kernel=weight*np.sin(np.pi*u)
            d=(u*kernel).sum()
            assert abs(d-sine_gain(width,s))<2e-14
            for raw in (u,x[:,None]+s):
                n=((2.1-3*raw)*kernel).sum()
                assert abs(n+3*d)<3e-14
                count+=1
    print("phase relations",count)
