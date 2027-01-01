"""Two adjacent surplus hypotheses with m observed inter-event times."""
from math import comb, exp, factorial
from length_overlap import totals


def error(m,d):
    if not m:
        return 0.5
    k=d+1
    # choose(m+k-1,k) x**k, with x=k/(m+k), without overflow in the example range
    return (1-comb(m+d,k)*(k/(m+k))**k*exp_tail(m,k))/2


def exp_tail(m,k):
    from math import log1p
    return exp(m*log1p(-k/(m+k)))


def limit(d):
    k=d+1
    return (1-k**k*exp(-k)/factorial(k))/2


if __name__=="__main__":
    for n in (1,2,3,4,8,12):
        m=totals(n)[1]-1
        print("n, flashes, optimal error",n,m,format(error(m,1),".9f"))
    for d in (0,1,2,4,8,16):
        values=[error(2**i,d) for i in range(24)]
        assert all(x>y for x,y in zip(values,values[1:]))
        assert 0<values[-1]-limit(d)<1e-6
        print("d, limiting error",d,format(limit(d),".9f"))
