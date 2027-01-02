"""Two independent exponential stage races, and the size of an unmatched-speed bias."""
from fractions import Fraction as F
from finitely_timed import win, between


def ahead(left,right):
    if not left:
        return F(1)
    if not right:
        return F(0)
    p=F(left[0],left[0]+right[0])
    return p*ahead(left[1:],right)+(1-p)*ahead(left,right[1:])


if __name__=="__main__":
    for s in range(1,15):
        for m in range(1,15):
            assert ahead((m,3),(s,3))==win(s,m)
    print("stage races",14**2)
    p=ahead((2,6),(1,3))
    print("double-speed test arm, same pair",p,float(1-between(261,p,110,151)))
    assert (p+ahead((1,3),(2,6)))/2==F(1,2)
    for s,m in ((2,1),(1,2)):
        q=(ahead((2*m,6),(s,3))+ahead((m,3),(2*s,6)))/2
        print("fair assignment, unequal rates",s,m,q,float(between(261,q,110,151)))
