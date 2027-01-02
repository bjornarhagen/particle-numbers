"""Compute the literal two-heavy laws and a shared-clock covariance separately."""
from fractions import Fraction as F
from itertools import product
from change_stock import mass
from clock_mimic import law, mix


if __name__=="__main__":
    for r,q in product((1,2),range(1,16)):
        x=(0,0,1,1) if r==1 else (0,0,2,0)
        assert mass(x,q)[2:]==law(r,q)
    pol=((F(1,2),1),(F(1,2),3))
    p=1-mix(1,pol)[2]
    joint=sum(w*(1-law(1,q)[2])**2 for w,q in pol)
    assert joint>p*p
    print("30 literal controls, common-clock covariance",joint-p*p)
