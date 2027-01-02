"""An enhanced observer for the minimal launch in the delayed family."""
from fractions import Fraction as F
from itertools import product
from math import factorial
from ring_late_moments import weights
from ring_affinity import necessary


def words(r,s,p=F(1)):
    # s=1 same Y, s=-1 opposite Y, s=0 baseline.
    v,h,eps = weights(r)
    for signs in product((1,-1),repeat=r-1):
        x = [a+s*eps*b for a,b in zip(v,h)]
        for z in signs:
            total = sum(x)
            x = [a*(total+z*p*c)/2 for a,c in zip(v,x)]
        yield sum(x)


if __name__=="__main__":
    for r in range(2,8):
        first = list(words(r,0))
        assert sum(first)==1
        bounds = []
        for s in (-1,1):
            last = list(words(r,s))
            assert sum(last)==1
            v,h,eps = weights(r)
            k = r-1
            for j,(x,y) in enumerate(zip(first,last)):
                assert y-x==s*eps*factorial(k)*(-v[0]/2)**k*(-1)**j.bit_count()
            bounds.append(necessary(first,last))
        print(r,*bounds,"universal",min(bounds))
