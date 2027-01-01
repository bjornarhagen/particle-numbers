"""First-order recoil of the local oscillator at a nonzero probe position."""
import numpy as np


def variation(D,b,omega=.1):
    # x and z are successive points in the detector, z < x.
    t,w=np.polynomial.legendre.leggauss(42)
    k=lambda x:30*(x-.5)**2*(1.5-x)**2
    c=lambda x:np.sqrt(1-(omega*x/D)**2)
    x=1+t/2
    z=.5+(x[:,None]-.5)*(1+t)/2
    sep=(x[:,None]*c(z)-z*c(x)[:,None])/D
    inner=(x-.5)/2*((k(z)*sep)@w)
    return (1+b*b)*float((w/2)@(k(x)*inner)),float(w@(k(x)*c(x)))


if __name__=="__main__":
    for D in (.2,.25,.375):
        for b in (0,1,7):
            gain,return_speed=variation(D,b)
            assert 0<return_speed<=2 and gain>0
            print("D, b, derivative and return velocity derivative",D,b,round(gain,6),round(return_speed,6))
