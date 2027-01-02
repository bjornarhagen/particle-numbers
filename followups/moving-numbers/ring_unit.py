"""Unit hop and contact rates throughout. No simulation of large rings."""
from fractions import Fraction as F
from math import comb
from ring_affinity import exp_bracket
from ring_merge import unmerged


def expo(x):
    lo,hi=exp_bracket(abs(x),30)
    return hi if x>=0 else 1/lo


def check_exponents():
    # Upper bounds on the Chernoff exponents per site.
    for f,b,t,d,r,c in ((F(3,2),F(1,2),F(1,8),F(1,4),F(2,5),40),
                        (1,1,22,F(1,2),F(1,88),353),
                        (F(3,2),F(1,2),13,12,F(-1,26),53),
                        (2,0,F(13,2),12,F(-1,13),26)):
        assert t*(f*(expo(r)-1)+b*(expo(-r)-1))-d*r < -F(1,c)


def tail(n,c):
    # e^(-n/c), overestimated via a positive prefix, even for very large n.
    y=F(n,c)
    u=s=F(1)
    for j in range(1,101):
        u*=y/j
        s+=u
    return 1/s


def unit(n,m,merge=None):
    assert n>=4096 and n%4==0 and m>=1
    check_exponents()
    if merge is None:
        merge=(m-1)*unmerged(F(n,8))
    d=merge+4*m*tail(n,40)
    u=2*tail(n,353)
    v=F(2,3)**12+tail(n,53)
    w=F(2,3)**12+tail(n,26)
    x=d+u
    y=max(0,1-x-v)*(1-w)*(1-unmerged(2*n))/2
    return min(1,x),y


def binom_errors(x,y,tries,threshold):
    return (sum(comb(tries,j)*x**j*(1-x)**(tries-j) for j in range(threshold,tries+1)),
            sum(comb(tries,j)*y**j*(1-y)**(tries-j) for j in range(threshold)))


if __name__=="__main__":
    for n in (4096,65536,10**6,10**8):
        x,y=unit(n,2)
        print(n,"even upper, odd lower",float(x),float(y))
    x,y=unit(4096,2)
    assert x<F(54,1000) and y>F(457,1000)
    risk=binom_errors(F(54,1000),F(457,1000),22,5)
    assert max(risk)<F(7,1000)
    print("two lights, 22 trials, threshold 5",*[float(r) for r in risk])
    x,y=unit(10**8,2)
    assert (6*x+(1-y)**6)/2<F(1,100)
    print("one input plus a common toggle, six trials",float((6*x+(1-y)**6)/2))
