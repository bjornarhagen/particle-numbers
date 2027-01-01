"""One-point isolation at a simple zero of accumulated strain."""
from fractions import Fraction as Q
from moments import at, lin, mul, phi, prim
from sender_gap import envelope


v=[-1,2]
f=mul(phi,lin([1,-7],[[1],mul(v,v)]))
F=prim(f)
mid=Q(1,2)


if __name__=="__main__":
    assert F==mul([32],[0,0,0,1],[1,-1],[1,-1],[1,-1],v)
    assert at(F,mid)==0 and at(f,mid)==1
    for x in (0,Q(3,7),1):
        assert abs((1-x)**2*(1-7*x))<=1
    c,_=envelope(k=1)
    assert c<Q(29,100)
    gain=64*20**2*Q(15,2)**2
    bias=Q(29,100)*gain/(2*20)**4
    assert gain==1440000 and bias==Q(261,1600)
    total=bias+gain*Q(2,10**7)
    assert total<Q(1,2)
    print("carrier",f)
    print("gain, bias, combined",gain,float(bias),float(total))
