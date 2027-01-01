"""Necessary absolute gains of the normalized mixed velocity reader."""
from fractions import Fraction as Q
from math import factorial


def required_even(j,c,lam):
    # Units for the weight exp(c d). Centering the input adds exp(-2 c).
    return factorial(2*j)*Q(c)**(2*j)/lam**j


def required_odd(j,c,lam):
    return -factorial(2*j+1)*Q(c)**(2*j-1)/lam**j


if __name__=="__main__":
    lam=Q(1,64)
    for c in (0,Q(1,100),Q(1,8),1,-1):
        print("exponential parameter",c)
        for j in (1,2,4,8,16,32):
            a,b=required_even(j,c,lam),required_odd(j,c,lam)
            assert a*lam**j/factorial(2*j)==c**(2*j)
            assert -b*lam**j/factorial(2*j+1)==c**(2*j-1)
            print(2*j,"even and preceding odd requirements",f"{float(a):.6g}",f"{float(b):.6g}")
        if c:
            j=max(1,int(1/abs(c)))
            assert required_even(j+1,c,lam)>2*required_even(j,c,lam)
