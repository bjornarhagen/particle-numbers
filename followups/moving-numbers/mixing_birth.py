"""Exact probabilities of a visible drop before an independent rate-q stop."""
from fractions import Fraction as F


def hidden(p,v,q):
    return 2*p*(q+v)/(q*q+(v+2)*q+2*v*p)


def after(v,q,local):
    a=F(1,4)/(q+v+6)+F(3,4)/(q+v+2)
    g=(1-(q+v)*a)/(1-v*a)
    return (6+v*g)/(q+v+6) if local else g


def visible(p,v,q,local):
    return hidden(p,v,q)*after(v,q,local)


if __name__=="__main__":
    p=F(5,8)
    for v in (1,10,1000,10**7):
        for q in (1,10**4):
            print("refresh, stop, q² times drop probability (local, dispersed)",
                  v,q,*(round(float(q*q*visible(p,v,q,x)),6) for x in (True,False)))
    p0=F(3,8)
    for v in (1,4,100):
        for q in (1,5,20):
            a,b=[visible(p,v,q,x)/visible(p0,v,q,x) for x in (True,False)]
            assert a==b and a>1
    print("same ratio at both birth placements")
