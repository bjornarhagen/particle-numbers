"""Transfer the ordinary and second readings locally, through the same warm line."""
from fractions import Fraction as Q
from one_stock import stock
from string_return import contact, initial


def tuned(u):
    assert (2*u)%1==0
    return 0 if u%1==0 else 2/u


def transmit(a,b,d=0):
    line=initial()
    out=[]
    for mode in ("value","hidden"):
        value=Q(0)
        for m,x in stock():
            for y in (-1,1):
                u=x+a*(1+d*y)
                v=y+b*u
                source=m*v/2*(tuned(u) if mode=="hidden" else 1)
                (recoil,step),work,line,peak=contact(source,0,line)
                assert recoil==0 and work==[0,0] and line==initial()
                value+=step
        out.append(value)
    # Connect the hidden answer as driver to a target (2,0) at the opposite port.
    # A separate local port-selection operation is assumed.
    (change,drive),work,line,peak=contact(out[1],-2,line)
    assert work==[0,0] and line==initial() and change==-2
    return (*out,2*drive)


if __name__=="__main__":
    for pair in [(0,7),(7,0),(2,-3),(Q(1,2),2),(-1,-3)]:
        a,b=pair
        result=transmit(a,b)
        print(*pair,"gives",*result)
        assert result==(a*b,b,2*b)
    wrong=transmit(1,0,Q(1,2))
    assert wrong==(0,-Q(2,5),-Q(4,5))
    print("wrong first speed",*wrong)
