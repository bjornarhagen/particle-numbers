"""Correlate independent exposure clocks with a common random heavy orientation."""
from fractions import Fraction as F
from itertools import product
from coarse_reader import before
from third_reading import signature


def responses(x,read):
    i,a,b,c=x
    return read((i,a,b+1,c)),read((i,a,b,c+1))


def covariance(x,y,read):
    a,b=responses(x,read)
    c,d=responses(y,read)
    return F(a*c+b*d,2)-F((a+b)*(c+d),4)


def recover_product(x,y):
    def g(x):
        return x[0]+3*(x[2]+x[3]+1)-2
    return 4*covariance(x,y,lambda z:signature(z)[1])/(g(x)*g(y))


if __name__=="__main__":
    box=list(product(range(3),repeat=4))
    for x,y in product(box,repeat=2):
        assert recover_product(x,y)==(x[2]-x[3])*(y[2]-y[3])
    print("recovered signed products",len(box)**2)
    x,y=(2,0,1,0),(2,0,0,1)
    for q in (1,2,10,100):
        f=lambda z:before(z,q)
        print("clock, like and opposite covariances",q,float(covariance(x,x,f)),float(covariance(x,y,f)))
