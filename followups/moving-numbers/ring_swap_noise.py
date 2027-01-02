"""A common random offset, independent uniform offsets, and a masking correlation."""
from fractions import Fraction as F
from itertools import product
from ring_place import placed
from ring_stop import law


def raw(q,noise):
    # Errors attach to the near slot, the far slot, and the heavy, in that order.
    d,e,h=noise
    def outcome(a,swap):
        x,y=(1+d-h)%5,(2+e-h)%5
        return placed(y,x,a,q,True) if swap else placed(x,y,a,q,True)
    assert outcome(0,False)==outcome(0,True)
    return outcome(1,True)[2]-outcome(1,False)[2]


for q in (F(1,5),F(1,2),F(1)):
    same=raw(q,(0,0,0))
    assert all(raw(q,(j,j,j))==same for j in range(5))
    assert sum(raw(q,s) for s in product(range(5),repeat=3))==0
    assert raw(q,(1,-1,0))==-same
    print("coin-independent transposition masks the signal",q,float(same))
