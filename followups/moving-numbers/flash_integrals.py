"""Integrate two densities directly, using rational arithmetic."""
from fractions import Fraction as Q
from math import comb, factorial
from flash_limit import error


def cdf(m,d,x):
    coefficient=factorial(m+d)//(factorial(d)*factorial(m-1))
    return coefficient*sum((-1)**i*comb(m-1,i)*x**(d+i+1)/(d+i+1)
                           for i in range(m))


if __name__=="__main__":
    checks=0
    for d in range(10):
        for m in range(1,31):
            x=Q(d+1,m+d+1)
            assert cdf(m,d,Q(1))==cdf(m,d+1,Q(1))==1
            risk=(1-cdf(m,d,x)+cdf(m,d+1,x))/2
            assert abs(float(risk)-error(m,d))<1e-14
            checks+=1
    print("integrated risks",checks)
