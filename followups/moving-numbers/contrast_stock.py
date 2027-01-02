"""Adversarial counts for one or two copies. Shared orientation by additional pools."""
from itertools import product
from well_mixed_view import sample
from reference_cost import measure


def obstruction(k,p):
    h=2*p+4
    if k==2:
        h+=p%2
    total=h*h-2*p if k==1 else 2*h*h-p
    assert total>=h and (total-h)%2==0
    x=(1,0,(total+h)//2,(total-h)//2)
    _,_,b,c=sample(x,k,p)
    assert b+c==(b-c)**2


if __name__=="__main__":
    for p in range(1,501):
        for k in (1,2):
            obstruction(k,p)
    print("one- and two-copy obstructions",1000)
    seen={}
    for x in product(range(-3,4),repeat=4):
        assert seen.setdefault(measure(x),min(x,tuple(-a for a in x)))==min(x,tuple(-a for a in x))
    print("four-packet relative sign classes",len(seen))
