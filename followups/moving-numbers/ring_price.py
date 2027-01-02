"""Check the oracle likelihood ratio and the predicted fourth-power scale."""
from math import sqrt, fsum
from fractions import Fraction as F


def ratio(j,k,m):
    return 1+F(j*(j-1-k),2*m*(m+1-j))+F(k*(k-1-j),2*m*(m+1-k))


def masses(m,p):
    z=[(1-p)**m]
    for j in range(m):
        z.append(z[-1]*(m-j)*p/((j+1)*(1-p)))
    return z+[0,0]


def distance(m):
    w=4*m+1
    x,y,z=[masses(t,1/w) for t in (m,m+1,m-1)]
    return fsum((sqrt(a*b)-sqrt((y[j]*z[k]+y[k]*z[j])/2))**2
                for j,a in enumerate(x[:-1]) for k,b in enumerate(x[:-1]))/2


if __name__=="__main__":
    for m in range(2,14):
        x,y,z=[masses(t,F(1,4*m+1)) for t in (m,m+1,m-1)]
        for j in range(m+1):
            for k in range(m+1):
                assert (y[j]*z[k]+y[k]*z[j])/(2*x[j]*x[k])==ratio(j,k,m)
    for m in (4,8,16,32,64,128):
        h=distance(m)
        print("m, squared Hellinger, W^4 times value",m,"%.9g"%h,round((4*m+1)**4*h,6))
