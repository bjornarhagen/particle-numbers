"""Independent translations of the coefficient basis before and after one gate."""
from fractions import Fraction as Q
from math import comb
from random import Random
from split_readers import retaining
from frame_shift import shifted


def translate(a,s):
    return tuple(sum(a[j]*comb(j,i)*s**(j-i) for j in range(i,len(a))) for i in range(len(a)))


if __name__=="__main__":
    rng=Random(275)
    count=0
    for m in (2,3,6,12):
        for s in (Q(-1,7),Q(0),Q(1,4)):
            for rep in range(18):
                a,b=[tuple(rng.randint(-1,1) for _ in range(m)) for _ in range(2)]
                result=retaining(translate(a,s),translate(b,s),1)
                assert translate(result,-s)==shifted(a,b,s)
                count+=1
    print("independent basis checks",count)
    for k in (10,100,1000,10000):
        s=Q(1,k)
        t=s*(1+s)/(1+2*s)
        assert s/2<t<s and t*t<s*s
        print("relative shift, false reading, squared error",s,round(float(t),8),"%.7g"%float(t*t))
