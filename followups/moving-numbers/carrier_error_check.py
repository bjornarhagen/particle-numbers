"""Piecewise cubic carrier generation and independent exact area checks."""
from fractions import Fraction as Q


def carrier(s,a,b):
    v=10*min(s,1-s)
    blend=lambda x:x*x*(3-2*x)
    if v<=1:
        return -b*blend(v)
    if v<=3:
        return -b
    if v<=4:
        return -b+(a+b)*blend(v-3)
    return a


def center(a,b):
    # Simpson integration is exact on each cubic.
    return sum(carrier(Q(2*i+j,20),a,b)*w for i in range(5)
               for j,w in enumerate((1,4,1)))/60


if __name__=="__main__":
    for n in (1,2,8,101):
        for a in (Q(1),1-Q(15,1000*n*n)):
            for sign in (-1,0,1):
                b=a/2+Q(sign,15*n)
                assert abs(center(a,b))==Q(abs(sign),50*n)
                assert all(carrier(Q(i,100),a,b)==a for i in range(40,61))
        z=1-Q(7,10*n*n)
        assert center(z,z/2)==0 and (1-z)*n*n==Q(7,10)
    print("24 carrier limits and four exact crossings with the wrong height")
