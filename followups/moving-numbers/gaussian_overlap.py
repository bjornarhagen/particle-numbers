"""Two exact covariance calculations and the intersection of the two truncations."""
from fractions import Fraction as Q
import math
import numpy as np
from gaussian_cost import certificate


if __name__=="__main__":
    for i in range(1,101):
        c=Q(7,5)
        d=c*Q(i,101)
        z=d/(c-d)
        assert d+(d-c)*z==0 and 1+z==c/(c-d) and d*d+(d-c)**2*z==c*d
    print("exact covariances",100)
    # Independence before the cuts gives overlap from |v|+d|u| <= M.
    gx,gw=np.polynomial.legendre.leggauss(96)
    for R,M,N in ((1.,1.,100),(.5,2.,500),(2.,.8,2000)):
        d,q,o=certificate(R,M,N)
        c=M/R
        su=math.sqrt(c/(c-d))
        sv=math.sqrt(c*d)
        u=(gx+1)*M/(2*d)
        density=np.exp(-.5*(u/su)**2)/(math.sqrt(2*math.pi)*su)
        p=np.array([math.erf((M-d*x)/(math.sqrt(2)*sv)) for x in u])
        common=M/d*float(gw@(density*p))
        assert 1-2*q-1e-12<=common<=1-q+1e-12
        joint=(common/(1-q))**N
        assert o-2e-9<=joint<=1+2e-9
        print("lower, integrated",N,round(o,7),round(joint,7))
