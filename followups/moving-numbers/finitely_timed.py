"""Exact binomial risks for a clock-order-only comparison of two heavy pairs."""
from fractions import Fraction as F
from math import comb


def win(s,m):
    return F(1,2)+F(3*(m-s)*(s+m+3),2*(s+m)*(s+3)*(m+3))


def between(n,p,lo,hi):
    a,b=p.numerator,p.denominator
    return F(sum(comb(n,j)*a**j*(b-a)**(n-j) for j in range(lo,hi+1)),b**n)


if __name__=="__main__":
    for s,m in ((1,1),(2,1),(1,2)):
        p=win(s,m)
        central=between(261,p,110,151)
        risk=1-central if s==m else central
        assert risk<F(1,100)
        print("rates, win probability, error",s,m,p,round(float(risk),10))
    for s in (1,2):
        p=F(3*s,4*(s+1))
        lower=between(340,p,0,148)
        error=(1-lower if s==1 else lower)
        assert error<F(1,100)
        print("one vessel rate, shorter first wait, error",s,p,round(float(error),10))
