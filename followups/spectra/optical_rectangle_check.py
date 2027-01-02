"""Eliminate the direct line explicitly using interval endpoints."""
from fractions import Fraction as F
from optical_rectangle import square


if __name__=="__main__":
    y = square(F(1,64))
    for eta,each,both in [(F(1,500),False,False),(F(1,400),True,False),
                          (F(1,217),True,True)]:
        branches = [y[8,k]+y[k,2] for k in (3,4)]
        low,high = max(branches)/(1+eta),min(branches)/(1-eta)
        d = y[8,2]
        assert (low<=high)==both
        assert (low-d/(1-eta)<=high-d/(1+eta))==each
    print("identical direct line compared with two unconstrained adjustments")
