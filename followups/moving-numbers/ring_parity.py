"""What can go wrong if we shrink the preparation?"""
from fractions import Fraction as F
from itertools import product
from ring_packet import packet, fifth
from ring_prepare import summary, invert


def raw(x,n):
    return fifth(packet(*x),n)


for n in (5,6,10):
    # A fixed B after doubling makes |2h+1| identify the signed h.
    for H in range(10):
        gaps=[abs(2*(2*b-H)+1) for b in range(H+1)]
        assert len(set(gaps))==H+1
    for x,y in [((1,0,1,0),(0,1,1,0)),((6*n,0,2,0),(6*n,0,1,1))]:
        assert raw(x,n)==raw(y,n)
        assert summary(x,n)!=summary(y,n)
    for b,c in product(range(5),repeat=2):
        assert F((2*b+1)*2*c+2*b*(2*c+1),2)==4*b*c+b+c
print("parity, cancellations and fixed orientation checked")
from blind_comparison import BINARY


def oriented(x):
    i,a,b,c=x
    H=b+c
    gap=abs((2*b+1)-2*c)
    # Recover the sign from parity alone.
    signed=gap if gap%4==(2*H+1)%4 else -gap
    h=(signed-1)//2
    return i,a,(H+h)//2,(H-h)//2


def multiply(x,y):
    return tuple(sum(u*v*BINARY[j][k][r] for j,u in enumerate(x)
                     for k,v in enumerate(y)) for r in range(4))


def swap(x):
    return x[0],x[1],x[3],x[2]


box=list(product(range(3),repeat=4))
for x,y in product(box,repeat=2):
    assert oriented(x)==x
    assert multiply(oriented(x),oriented(y))==multiply(x,y)
    assert multiply(swap(x),swap(y))==swap(multiply(x,y))
print("ordered products checked",len(box)**2)
