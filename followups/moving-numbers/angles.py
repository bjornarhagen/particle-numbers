"""Enumerate all permitted changes of the angle at each step on small grids."""
from itertools import product


def closest(angles,period):
    prefix=[0]
    for x in angles:
        prefix.append((prefix[-1]+x)%period)
    prefix.sort()
    return min(j-i for i,j in zip(prefix,prefix[1:]+[prefix[0]+period]))


for n in range(1,6):
    period=2*(n+1)
    best=max(closest(angles,period) for angles in product(range(period),repeat=n))
    assert best==2
    print("zero steps and optimal grid spacing",n,best,"of",period)
