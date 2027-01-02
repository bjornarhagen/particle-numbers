"""Coalescence bound and exact finite uniformization prefixes."""
from fractions import Fraction as F
from math import isqrt


def invsqrt(t,scale=10**18):
    # Upper endpoint for 1/sqrt(t).
    t=F(t)
    assert t>0
    return F(1+isqrt((scale*scale*t.denominator)//t.numerator),scale)


def unmerged(t,j=0):
    assert t>=8 and j>=0
    return min(F(1),F(3,5)*(j+2)*invsqrt(t))


def compare(n,m):
    # Three equally likely proposals per step: gap +1, gap -1, reaction at 0.
    # The immediate absorber one also has a null proposal away from zero.
    line=[0]+[1]*(m+5)
    ring=[1]*n
    for step in range(m):
        line=[0]+[line[j-1]+line[j]+line[j+1] for j in range(1,len(line)-1)]+[3*line[-1]]
        ring=[ring[(j-1)%n]+ring[(j+1)%n]+(j!=0)*ring[j] for j in range(n)]
        assert all(ring[j]<=line[2+min(j,n-j)] for j in range(n))
        assert line[1]+line[2]>=line[3]
    return F(ring[0],3**m),F(line[2],3**m)


if __name__=="__main__":
    for n in (3,5,16,64,256):
        p,u=compare(n,500)
        print("sites, actual survival and shifted comparator at 500 proposals",n,float(p),float(u))
    for t in (8,512,12500000,125000000000):
        print(t,"same-site tail upper",float(unmerged(t)))
