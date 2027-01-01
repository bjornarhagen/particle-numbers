"""A biased, purely passive mixer has average linear response with a random offset."""
from math import cos,sin,sqrt,pi


def output(a,b,y,phase):
    t=pi/4-y/(a-b)
    return (a-b)*cos(2*t)/2+sqrt(a*b)*cos(phase)*sin(2*t)


if __name__=="__main__":
    a,b=2,1
    n=256
    grid=[2*pi*j/n for j in range(n)]
    h=.00001
    zero=[output(a,b,0,t) for t in grid]
    assert abs(sum(zero)/n)<1e-12
    assert abs(sum(x*x for x in zero)/n-a*b/2)<1e-12
    for t in grid:
        assert abs((output(a,b,h,t)-output(a,b,-h,t))/(2*h)-1)<1e-8
    print("biased mixer, slope, variance",1,a*b/2)
    # A mixer starting at zero angle has zero mean slope.
    assert abs(sum(2*sqrt(a*b)*cos(t) for t in grid)/n)<1e-12
    print("unbiased mean slope",0)
