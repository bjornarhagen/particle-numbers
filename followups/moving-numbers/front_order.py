"""Reordering costs the integrated absolute weight of reversed encounters."""
from itertools import product
from math import sin, cos, dist, sqrt, acos, atan2, pi


def run(events):
    z=[1.,0.,0.]
    reversed_area=0.
    earlier_b=0.
    for i,x in events:
        if i:
            earlier_b+=abs(x)
        else:
            reversed_area+=abs(x)*earlier_b
        c,s=cos(x),sin(x)
        z[i],z[i+1]=c*z[i]-s*z[i+1],s*z[i]+c*z[i+1]
    return z,reversed_area


if __name__=="__main__":
    worst=0.
    for order in product(((0,.2),(0,-.3),(1,.4),(1,-.5)),repeat=6):
        z,q=run(order)
        expected,_=run(sorted(order,key=lambda p:p[0]))
        assert dist(z,expected)<=q+2e-14
        if q:
            worst=max(worst,dist(z,expected)/q)
    print("signed words",4**6,"largest ratio %.8g"%worst)
    for angle in (pi/4,.1,.01,.001):
        r=sqrt(2)*angle
        z=[(1+cos(r))/2,sin(r)/sqrt(2),(1-cos(r))/2]
        a=acos(z[0])
        b=atan2(z[2],z[1])
        assert 0<a<angle and 0<b<angle
        assert dist(z,run([(0,a),(1,b)])[0])<1e-12
        print("angle %.7g true %.9g apparent %.9g"%(angle,(2*angle/pi)**2,4*a*b/pi**2))
