"""Independent inequalities for near-edge approximation in the mixed profile."""
from fractions import Fraction as Q


if __name__=="__main__":
    lam=Q(1,64)
    for k in range(1,17):
        s=Q(1,2**k)
        f=16*s*s*(1-s)**2
        F=16*(s**3/3-s**4/2+s**5/5)
        eta=s**8
        x=9*lam*F*F
        assert 0<=x<Q(1,2) and F/(3*f)<=Q(2,9)
        bias=(1+F/(3*f))*x/(1-x)
        assert bias<=10*s**6
        assert eta/(lam*f)<=16*s**6
        print("edge exponent, combined bound",k,float(bias+eta/(lam*f)))
