"""Numerical variations and exact bounds on the recoil coefficient."""
from math import pi, sqrt
from fractions import Fraction as Q
from local_divider import drive
from probe_recoil import variation


if __name__=="__main__":
    cdf={3:10,4:-15,5:6}
    area=sum(Q(v,i+1) for i,v in cdf.items())-sum(Q(v*w,i+j+1) for i,v in cdf.items() for j,w in cdf.items())
    print("geometric coefficient",area)
    d=.25
    b=7.
    launch=(0.,0.,d,d*b,0.)
    target,return_speed=variation(d,b)
    assert float(area)*(1+b*b)/d<target<float(area)*(1+b*b)/sqrt(d*d-.15**2)
    results=[]
    for e in (.001,.0005,.00025,.000125):
        turn=[drive(launch,5*pi,3800,q) for q in (e,-e)]
        end=[drive(y,15*pi,11400,q) for y,q in zip(turn,(e,-e))]
        err=sum(y[-1] for y in turn)/2-b
        results.append(err)
        g=(turn[0][-1]-turn[1][-1])/(2*e)
        j=(end[0][3]-end[1][3])/(2*e)
        print("offset, derivative, paired error, velocity derivative",e,round(g,6),round(err,9),round(j,6))
    assert abs(g-target)<.0005 and abs(j-return_speed)<.0001
    assert all(3.94<h/i<4.06 for h,i in zip(results,results[1:]))
