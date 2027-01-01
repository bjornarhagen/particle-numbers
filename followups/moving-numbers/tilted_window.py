"""A direct tilted reading from edge conditions and two central moments."""
import math
import numpy as np
from tilted_probes import parameters


def integrate(f,a,b):
    t,w=np.polynomial.legendre.leggauss(16)
    x=a+(t+1)*(b-a)/2
    return float(w@f(x))*(b-a)/2


def reader(theta,R):
    m,Z=parameters(theta)
    d=1-R
    A=theta*Z/2
    left=lambda y:A*np.exp(theta*(y+1))
    right=lambda y:A*np.exp(theta*(y-1))
    def edge(j):
        return (integrate(lambda y:y**j*left(y),-1,-d)
                +integrate(lambda y:y**j*right(y),d,1))
    c=-edge(0)/(2*d)
    h=3*(Z-edge(1))/(2*d**3)
    def weight(u):
        y=u+m
        g=np.where(y<-d,left(y),np.where(y>d,right(y),c+h*y))
        return g*np.exp(-theta*y)
    return weight,c,h


if __name__=="__main__":
    for theta in (.25,.8,1.5):
        m,Z=parameters(theta)
        for R in (.25,.7,.95):
            f,c,h=reader(theta,R)
            worst=0.
            for s in np.linspace(-R,R,13):
                points=[s-1,R-1,1-R,s+1]
                for j in (0,1):
                    value=sum(integrate(lambda y:(y-m)**j*f(y-m)*np.exp(theta*(y-s))/Z,l,r)
                              for l,r in zip(points,points[1:]))
                    worst=max(worst,abs(value-j))
            assert worst<2e-11
            print("tilt, radius, central slope, residual",theta,R,round(h,4),"%.2g"%worst)
