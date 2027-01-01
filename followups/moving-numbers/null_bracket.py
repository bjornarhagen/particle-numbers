"""Rational opposite signs at the two ends of a continuum interval."""
from fractions import Fraction as Q
from sender_gap import envelope
from moments import phi, area, mul


if __name__=="__main__":
    r=Q(1,10)
    lam=Q(1,64)
    alpha=Q(1,20000)
    M=area(phi)/4
    assert M==Q(2,15)
    u=[-Q(1,2),1]
    assert area(phi,u,u)/area(phi)==Q(1,28)
    # Keep the even shapes through k=2 inclusive. All odd shapes average to zero.
    x=9*lam*r*r
    higher=x*x/24**2/(1-x)/M**2
    c,_=envelope(k=1)
    assert c<Q(29,100)
    nonlinear=Q(29,100)*alpha**2/(16*lam*M**2)
    assert higher+nonlinear<Q(4,10**7)
    print("omitted even moments and nonlinear allowance",float(higher),float(nonlinear))
    for b in (-Q(5,10**6),-Q(3,10**6)):
        D2=M*M*((2+Q(1,28))*b+Q(1,7))
        p=b+lam*r*r*D2/(6*M*M)
        assert b+nonlinear<0
        assert abs(p)>higher+nonlinear
        assert (p>0)==(b==-Q(3,10**6))
        print("b, retained average and margin",float(b),float(p),float(abs(p)-higher-nonlinear))
    print("minimum absolute area product",float(alpha**2*M*M*Q(3,10**6)))
