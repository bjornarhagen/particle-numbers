"""Forward signed mass propagation to check powers of the backward generator."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from mean_weight import derivative
from unforced_weight import transitions
from one_view import weight


if __name__=="__main__":
    count=0
    for x in product(range(3),repeat=4):
        dist={x:F(1)}
        for k in range(5):
            assert sum(weight(y)*v for y,v in dist.items())==derivative(x,k)
            assert sum(dist.values())==int(k==0)
            count+=1
            if k==4:
                break
            new=defaultdict(F)
            for y,v in dist.items():
                for z,r in transitions(y):
                    new[z]+=v*r
                    new[y]-=v*r
            dist=new
    print("forward checks",count)
