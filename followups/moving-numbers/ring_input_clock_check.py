"""Compute the clock mixture by summation, independently of the closed form."""
from fractions import Fraction as F
from math import factorial,cos,cosh,sqrt,exp
from ring_positive_eight import table8
from ring_input_clock import response, delta
from ring_affinity import exp_bracket


if __name__=="__main__":
    a = response(table8(0))[0]
    lo,hi = exp_bracket(2,60)
    for c,fn in ((1,cos),(-1,cosh)):
        acc = sum(F(2**k,factorial(k))*delta(k,c) for k in range(60))
        exact = 2*a*acc/lo
        closed = 2*float(a)*exp(-2)*(fn(2/sqrt(498500))-1)
        assert abs(float(exact)-closed)<1e-12 and 2*abs(a)*(hi-lo)<F(1,10**40)
        print(c,"Poisson coefficient gap %.10f"%float(exact))
    assert exp_bracket(1100,1800)[0]>10**477
