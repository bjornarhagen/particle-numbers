"""Certify the chosen grid results and apply frozen designs on a separate ring."""
from fractions import Fraction as F
from ring_one_time import launches, A, E
from ring_blind_deadline import certificate, costs


def interval(row):
    x,y = row
    return y[0]-x[1],y[1]-x[0]


if __name__=="__main__":
    for n in (5,6):
        for rate,pos,last,times in (
            (1,(0,0,1,2),E,(0,F(3,2))),
            (8,(0,0,1,2),E,(F(3,2),6)),
            (8,(0,0,2,n-2),A,(F(3,2),6))):
            a,b = certificate(n,[launches(n,pos,last)],times,160 if rate==1 else 540,rate)
            x,y = interval(a[0]),interval(b[0])
            assert max(x[1]-x[0],y[1]-y[0])<F(1,10**20)
            print(n,rate,pos,last,"%.10f %.10f"%(float(x[0]),float(y[0])),*costs(x,y))
