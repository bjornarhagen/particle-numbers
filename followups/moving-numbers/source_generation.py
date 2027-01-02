"""Potential for identities produced and taken out of the system."""
from itertools import product
from blind_comparison import BINARY, mul
from one_view import weight

def phi(x):
    i,a,b,c=x
    return 2*i+a+3*(b+c)


def prep(L,R):
    return tuple(mul(mul(L,x),R) for x in BINARY[0])


if __name__=="__main__":
    E=BINARY[0]
    changes=[[phi(BINARY[i][j])-phi(x)-phi(y) for j,y in enumerate(E)] for i,x in enumerate(E)]
    print("potential changes",changes)
    assert max(map(max,changes))<=0
    for L,R in product(E,repeat=2):
        if weight(L)*weight(R)==1:
            p=prep(L,R)
            assert set(p[:2])==set(E[:2])
            print("weight-one preparation on lights",p[:2])
    print("one copy all-A bound with no fuel",[m//2 for m in range(1,11)])
