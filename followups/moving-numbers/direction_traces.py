"""Every intermediate pair of states of the two chambers for small words."""
from itertools import product
from two_directions import chamber, decide
from blind_comparison import words, diff
from contact_reduction import contact


def trace(z):
    out=[]
    while z is not None:
        _,a,b,c=z
        out.append(a-b-c)
        z=contact(z,3,3)
    return out


if __name__=="__main__":
    tested=0
    for t,n in ((2,2),(3,1)):
        bank=words(t,n)
        for (s,x),(r,y) in product(bank.items(),repeat=2):
            L=trace(chamber(x,y))
            R=trace(chamber(y,x))
            d=t**len(s)+diff(x)-t**len(r)-diff(y)
            expected=(d>0)-(d<0)
            for a,b in product(L,R):
                assert decide(a,b) in (None,expected)
                tested+=1
            assert decide(L[-1],R[-1])==expected
    print("intermediate pairs",tested)
