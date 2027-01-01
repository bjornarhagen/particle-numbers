"""Verify moment-to-power conversion by signed polynomial identities."""
from fractions import Fraction as Q
from math import factorial
from view_rate import weights


if __name__=="__main__":
    checks=0
    for m in (3,5,7,11,15):
        for c in (Q(0),Q(-1),Q(1,10),Q(1)):
            v=weights(m,c)
            for d in [Q(i,4) for i in range(4,13)]:
                p=[Q(0)]*(m+1)
                for j in range((m+1)//2):
                    k=2*j
                    p[k]=d**k/(64**j*factorial(k)**2)
                    if j:
                        p[k+1]=-d**(k-1)/(64**j*factorial(k+1)*factorial(k-1))
                expected=sum((c*(d-2))**j/factorial(j) for j in range(m))
                assert sum(a*b for a,b in zip(v,p))==expected
                checks+=1
    print("checked translated Taylor identities",checks)
