"""Sensitivity to one additional orientation in a closed well-mixed vessel."""
from math import comb, expm1, log
from contact_reduction import cost, end
from blind_comparison import I, mul, linear, gated


def required(s,target=0.99):
    return expm1(-log(target)/cost(s)[0])


def success(s,p):
    return p**cost(s)[0]


def false_match(s,p):
    _,a,b,c=s
    x=2*b+c-1
    y=a-b
    if y<=0 or x<1:
        return 0
    return comb(x+y-1,y)*p**x*(1-p)**y


if __name__=="__main__":
    z=I
    for n in range(1,13):
        z=mul(z,(2,0,1,0))
        if n in (1,2,3,4,8,12):
            for reader in (linear,gated):
                s=reader(z,z)
                print("n, protocol, AB opportunities, max ratio",n,reader.__name__,
                      cost(s)[0],format(required(s),".8g"))
    for x in (1,10,100,1000):
        # A surplus one, x=2b+c-1
        state=(0,2,1,x-1)
        print("x, best false positive",x,format(false_match(state,x/(x+1)),".9f"))
