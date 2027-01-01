"""Squared likelihood separation for two signs, using conditional Gaussian mixtures."""
from math import exp,sqrt,factorial
from itertools import product
from collections import defaultdict


def groups():
    states=defaultdict(list)
    for x,y,z in product((-.5,.5),repeat=3):
        states[x+y+z].append(x+y-2*z)
    return states


if __name__=="__main__":
    states=groups()
    assert all(sum(g)==0 for g in states.values())
    for k in range(7):
        n=64**k
        a=.25/(2**k)
        # Terms are positive. This sum truncates the series for illustration.
        total=0.
        for g in states.values():
            terms=sum(a**(2*j)*(sum(v**j for v in g)/len(g))**2/factorial(j)
                      for j in range(3,30,2))
            total+=len(g)/8*4*terms
        upper=4*(4*a*a)**3*exp(6*a*a)/6
        assert total<=upper and sqrt(n*upper)<.13
        print(n,"relative amplitude",a,"scaled contrast %.7f TV ceiling %.5f"%
              (n*total,sqrt(n*upper)))
