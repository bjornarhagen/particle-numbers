"""Construct square locations explicitly, and check an exact four-slot race."""
from itertools import product
from fractions import Fraction as F
from collector_time import cascade


def geometry(k):
    side=2**k
    layer=[(x,y,0) for x,y in product(range(side),repeat=2)]
    length=0
    for j in range(2*k):
        # Keep lengths in half-pitch units to make every midpoint exact.
        if j==0:
            layer=[(2*x,2*y,0) for x,y,_ in layer]
        layer.sort(key=lambda t:(t[1-j%2],t[j%2]))
        nxt=[]
        for a,b in zip(layer[::2],layer[1::2]):
            assert a[2]==b[2] and a[1-j%2]==b[1-j%2]
            delta=b[j%2]-a[j%2]
            length+=delta
            nxt.append(((a[0]+b[0])//2,(a[1]+b[1])//2,a[2]+delta//2))
        layer=nxt
    assert len(layer)==1 and layer[0][2]==2*(side-1)
    assert length==3*(side**2-side)


if __name__=="__main__":
    for k in range(1,8):
        geometry(k)
    for tapered in (True,False):
        v=2 if tapered else 4
        assert cascade(2,tapered)[0]==F(4,6)+4+v
    print("explicit square embeddings through 16,384 leaves and both four-slot races")
