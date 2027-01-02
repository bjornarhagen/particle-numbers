"""Binomial decision thresholds from guaranteed endpoint probabilities."""
from fractions import Fraction as F
from ring_unit import binom_errors,unit
from ring_serial import estimates

TABLE=((1,2,".00734",".2081"),(4,2,".00880",".4370"),(16,1,".000128",".43894"))


def first(x,y):
    for n in range(1,80):
        for j in range(1,n+1):
            r,s=binom_errors(x,y,n,j)
            if max(r,s)<F(1,100):
                return n,j,float(r),float(s)
    raise ValueError("no decision within search")


if __name__=="__main__":
    for k,t,u,v in TABLE:
        _,site,x,y=list(estimates(128,k,(t,)))[1]
        assert site==0 and x<F(u)<F(v)<y
        print("rate, time and test",k,128*t,*first(F(u),F(v)))
    x,y=unit(4096,2)
    assert x<F(".054") and y>F(".457")
    print("two-light rate-one result",*first(F(".054"),F(".457")))
