"""Use one fixed finite clock with a common unlabelled reference."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
from ring_thin import measure, inverse


def encode(x):
    i,a,b,c=x
    return measure((2*i,2*a,2*b+1,2*c))


def decode(z):
    L,H,a,bc=inverse(*z)
    # The reference is defined to be B. Its population is the odd root.
    assert L%2==a%2==0 and H%2==1
    gap=isqrt(int(H*H-4*bc))
    assert gap*gap==H*H-4*bc
    b,c=(H+gap)//2,(H-gap)//2
    if c%2:
        b,c=c,b
    return tuple(map(int,((L-a)/2,a/2,(b-1)/2,c/2)))


if __name__=="__main__":
    seen=set()
    for x in product(range(5),repeat=4):
        z=encode(x)
        assert z not in seen and decode(z)==x
        seen.add(z)
    print("fixed clock and shared stock, oriented recoveries",len(seen))
    for x in ((0,0,1,0),(0,0,0,1),(1,0,0,0),(0,1,0,0)):
        print(x,*[round(float(t),10) for t in encode(x)])
