"""An exact lumpability check for the equal-rate control using all microscopic transitions."""
from collections import defaultdict
from itertools import product
from unforced_weight import transitions, coarse


if __name__=="__main__":
    classes={}
    n=0
    for x in product(range(7),repeat=4):
        z=defaultdict(int)
        l,h=coarse(x)
        for y,r in transitions(x,1,1):
            z[coarse(y)]+=r
        assert z[(l-1,h)]==l*(l+2*h-1)//2
        assert z[(l+2,h-1)]==h*(h-1)//2
        assert len(z)==2 and classes.setdefault((l,h),z)==z
        n+=1
    print("equal-rate microscopic and coarse states",n,len(classes))
