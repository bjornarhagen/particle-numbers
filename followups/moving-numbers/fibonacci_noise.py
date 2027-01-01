"""Compare exact sampling and numerical lower bounds for a normalized A detector."""
from math import sqrt, log, log1p, ceil
from fractions import Fraction as Q


def required(t):
    # a=floor(t/2) versus a+1. Use 1-rho^2 directly to avoid cancellation.
    loss=1/t**2 if t%2 else 2/t**2/(1+sqrt(1-4/t**2))
    return ceil(log(0.36)/log1p(-loss))


def exact_interval(t):
    # rho^2=(1+sqrt(1-4/t^2))/2 for even t. Enclose with decimal integers.
    from math import isqrt
    M=10**16
    if t%2:
        return (1-Q(1,t*t),)*2
    k=isqrt(M*M*(t*t-4))//t
    return tuple(Q(M+i,2*M) for i in (k,k+1))


if __name__=="__main__":
    for t in (8,13,89,144,1365):
        s=required(t)
        if t<=144:
            l,h=exact_interval(t)
            assert l**(s-1)>Q(9,25)>=h**s
        print("T, lower estimate, sufficient",t,s,10*t*t)
