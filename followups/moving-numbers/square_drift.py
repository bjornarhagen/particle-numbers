"""Independent check of the missing contrast after one heavy meeting."""
from itertools import product
from fractions import Fraction as F
from unforced_weight import transitions, coarse
from second_drop import observation


def gap(x):
    h=coarse(x)[1]
    return h-(x[2]-x[3])**2


if __name__=="__main__":
    trials=0
    for n in range(2,41):
        b,c=n*(n+1)//2,n*(n-1)//2
        h=b+c
        for s,m in ((1,2),(2,1),(F(1,3),F(3,4))):
            x=(0,0,b,c)
            assert not gap(x)
            drift=sum(r*gap(y) for y,r in transitions(x,s,m))
            assert drift==(s-m)*h*(h-1)/2
            trials+=1
    for h in (0,1):
        for l in range(10):
            assert len({observation((l-a,a,h,0)) for a in range(l+1)})==1
    print("exceptional drift tests and small-heavy families",trials,20)
