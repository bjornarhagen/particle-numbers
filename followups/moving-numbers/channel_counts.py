"""Direct two-phase formula with and without clock deduplication."""
from fractions import Fraction as F
from itertools import product
from outcome_clock import jet, contacts
from unforced_weight import survival


if __name__=="__main__":
    count=0
    for x in product(range(4),repeat=4):
        i,a,b,c=x
        l,h=i+a,b+c
        d=l*(l-1)//2+h*(l+a)
        r=h*(h-1)//2+b*c
        assert jet(x,1)==-d
        assert jet(x,2)==d*d-(i+3*h-2)*r
        for j in range(1,4):
            assert jet(x,j,0)==survival(x,j,1,1)
        count+=1
    print("equal-rate controls and formula checks",count)
