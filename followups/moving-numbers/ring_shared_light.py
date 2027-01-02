"""Three copies of I or A. One shared starting direction."""
from fractions import Fraction as F
from ring_trigger import K,premature,down


def shared():
    b=F(2,K*K)
    d=F(3,K)+b
    u=premature(225,128,F(59,50))
    w=down(2,0,223,256,F(3,5))
    x=d+u
    y=(1-d)*(1-w-F(2,K)-b)/2
    return x,y


if __name__=="__main__":
    x,y=shared()
    print("weight one, I upper and A lower",float(x),float(y))
    assert x<F(1,100000) and y>F(4999,10000)
    assert (1-x)**7>F(99,100) and (1-y)**7<F(1,100)
    assert F(99,100)*F(1,2)**6>F(1,100)
    print("seven launches, I and A error bounds",float(1-(1-x)**7),float((1-y)**7))
