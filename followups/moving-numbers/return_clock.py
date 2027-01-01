"""Late observation of a periodic machine with a slightly detuned oscillator."""
from math import pi, sin, asin


def interval(k,rate,h=20):
    target=2*pi*k+pi/2
    # Dimensionless time theta=t/H. Port velocity is -2 in the final track orientation.
    def sep(theta):
        return h*(sin(rate*theta)-1+2*(theta-target))
    def root(level):
        lo,hi=target-1,target+2
        assert sep(lo)<level<sep(hi)
        for _ in range(64):
            m=(lo+hi)/2
            if sep(m)>level:
                hi=m
            else:
                lo=m
        return (lo+hi)/2
    return tuple(rate*root(t)-2*pi*k for t in (-.5,0,.5))


if __name__=="__main__":
    for k in (10,100,1000,10000,1000000):
        rate=2*pi*k/(2*pi*k+pi/2+.5)
        lo,mid,hi=interval(k,rate)
        assert abs(mid)<1e-7
        assert -.04<lo<hi<.04
        assert 20*max(abs(sin(lo)),abs(sin(hi)))<7.75
        print(k,"rate shortfall %.8g phase error at copy center %.3g"%(1-rate,mid))
    for k in range(40):
        lo,_,hi=interval(k,1.)
        assert asin(10.25/20)<lo<hi<pi-asin(10.25/20)
    print("matched copy checks",40)
