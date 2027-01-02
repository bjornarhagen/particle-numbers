"""Check the third-order calculation and a hidden rate drift directly from every cell."""
from itertools import product
from one_view import weight
from third_reading import signature
from outcome_clock import signal, contacts


def intensity(x):
    return sum(r for y,r in contacts(x) if weight(y)==weight(x))


if __name__=="__main__":
    count=0
    for x in product(range(6),repeat=4):
        i,a,b,c=x
        h=b+c
        assert signal(x)==signature(x)
        r=intensity(x)
        drift=sum(k*(intensity(y)-r) for y,k in contacts(x) if weight(y)==weight(x))
        assert 2*drift==-2*r-(9*h-14)*b*c
        count+=1
    print("literal third-order and drift checks",count)
