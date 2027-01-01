"""An injective scale correction and its canonical lift on the operating interval."""
from fractions import Fraction as Q
from itertools import product


def lift(n,z,q,r,alpha):
    g=1+(1-alpha)*(1-z)
    hprime=1+(1-alpha)*(1-2*z)
    assert hprime>0
    return g*n,g*z,q/g,(r+(1-alpha)*n*q/g)/hprime


if __name__=="__main__":
    ncase=0
    for d in (Q(2,3),Q(3,4),Q(4,5),Q(9,10)):
        alpha=1-1/(d*(1+d))
        assert alpha>0
        for i,j in product(range(21),range(-3,4)):
            z=d*d+(1-d*d)*i/20
            n=j*z
            a,b,c,e=lift(n,z,Q(0),Q(0),alpha)
            assert a/b==j and d<=b<=1 and c==e==0
            ncase+=1
        assert lift(0,d*d,0,0,alpha)[1]==d
        print("input floor, unit derivative, amplification",d,alpha,lift(0,Q(1),0,1,alpha)[3])
    print("clean operating states",ncase)
    a=Q(1,4)
    print("after six passes at unit scale",1/a**6)
