"""Direct reading of the second factor on positive calibrated blanks."""
from math import sin,cos,pi,fsum
from cmath import exp
from itertools import product


def kernel(u,k):
    return 2*sin(k*u/2)**2/u if u else 0.


def direct(blank,a,b,k):
    return fsum(m*kernel(a+x,k)*(v+b*(a+x)) for m,x,v in blank)


def pulse(d):
    return [(1/4,x,y) for x,y in product((-d,d),(-.125,.125))]


if __name__=="__main__":
    n=0
    for d in (.125,.5,1.,1.5):
        k=pi/(2*d)
        source=pulse(d)
        for a,b in product([q/8 for q in range(-40,41)],[-7,-2.5,0,1,3.5]):
            assert abs(direct(source,a,b,k)-b)<2e-12
            n+=1
    print("two equal lobes including exact u=0",n)
    # Convolve with a shifted independent finite distribution.
    w=[(.2,-.4),(.8,.1)]
    z=[(m*p,x+t,y) for m,x,y in pulse(.5) for p,t in w]
    assert abs(sum(m*exp(1j*pi*x) for m,x,y in z))<1e-13
    for a,b in product(range(-9,10),repeat=2):
        assert abs(direct(z,a,b,pi)-b)<1e-12
    print("asymmetric smoothing",19**2)
    # Independent comparison with deterministic dense quadrature of a uniform blank.
    grid=[(1/2000,(j+.5)/1000-1,0.) for j in range(2000)]
    assert abs(direct(grid,2.91,7,pi)-7)<1e-12
    print("uniform width two",round(direct(grid,2.91,7,pi),9))
