"""First encounter of equal-heading walkers. Floating values illustrate exact formulas."""
from math import sin, tan, pi, exp, fsum


def mode(n,k):
    x = k*pi/(2*n)
    return 2/(n*tan(x)),4*sin(x)**2


def heat(n,j,t,odd):
    return fsum(a*sin(k*pi*j/n)*exp(-l*t)
                for k in range(1 if odd else 2,n,2) for a,l in [mode(n,k)])


def continuum(x,u,odd,cut=120):
    return fsum(4*sin(k*pi*x)*exp(-(k*pi)**2*u)/(k*pi)
                for k in range(1 if odd else 2,cut,2))


if __name__ == "__main__":
    for n in range(3,21):
        for j in range(1,n):
            assert abs(heat(n,j,0,True)-1) < 1e-12
            assert abs(heat(n,j,0,False)-(1-2*j/n)) < 1e-12
    for n in (3,6,30,300,3000):
        print(n, "pair, triple",heat(n,n//3,n*n/15,True),3*heat(n,n//3,n*n/15,False))
    print("limits",continuum(1/3,1/15,True),3*continuum(1/3,1/15,False))
