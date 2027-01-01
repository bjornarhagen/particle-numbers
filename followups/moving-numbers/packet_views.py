"""Read the two operands and their product on the same received packet."""
from fractions import Fraction as Q
from itertools import product
from packet_shear import blank, first, express, receive


def multiply(left,right):
    return receive(receive(blank(),left,"horizontal"),right,"shear")


def views(packet):
    a=first(packet,1)
    p=first(packet)
    var=sum(m*(u-a)**2 for m,u,v in packet)
    cov=sum(m*(u-a)*(v-p) for m,u,v in packet)
    return a,cov/var,p


if __name__=="__main__":
    vals=[Q(i,3) for i in range(-9,10)]
    for a,b in product(vals,repeat=2):
        z=multiply(express(a,-2),express(b,1))
        assert views(z)==(a,b,a*b)
    print("ordered inputs recovered including zero",len(vals)**2)
    x,y,z=[express(n,1) for n in (2,3,4)]
    p=multiply(multiply(x,y),z)
    q=multiply(x,multiply(y,z))
    print("two bracketings",views(p),views(q))
    assert views(p)==(6,4,24) and views(q)==(2,12,24)
    assert p!=q and receive(blank(),p,"vertical")==receive(blank(),q,"vertical")
