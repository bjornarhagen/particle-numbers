"""How a return floor controls approximate uniqueness."""
from fractions import Fraction as F
from ring_affinity import exp_bracket
from ring_hidden_family import family
from ring_positive import table


def floor(T):
    return min(max(u[0] for u in row) for row in T)


def guaranteed(T,e):
    assert 0<=e<F(1,4)
    if floor(T)*(1-2*e)>e*(1+2*e):
        return e/(1-2*e)


def rare(p,n):
    lower = p+p*p/2
    upper = p+p*p/(2*(1-p))
    assert exp_bracket((n-1)*upper)[1]<100<exp_bracket(n*lower)[0]


if __name__=="__main__":
    e = F(1,100)
    for t in (family(0),table(3,F(1,24),F(1,12))):
        print("return floor, certified max discrepancy",floor(t),guaranteed(t,e))
        assert guaranteed(t,e)==F(1,98)
    rare(F(1,10**6),4605168)
    print("one in a million, 99 percent chance after 4605168 trials")
