"""No positive packet expression can reverse an existing prefix inclusion."""
from itertools import product
from weight_cost import SIX
from whole_word import packet
from completion_order import below


if __name__=="__main__":
    count=0
    for x in product(range(5),repeat=4):
        y=packet(SIX,x,x)
        assert below(x,y)
        for a in SIX[0]:
            left=packet(SIX,a,x)
            right=packet(SIX,a,y)
            assert below(left,right)
            assert below(packet(SIX,x,left),packet(SIX,y,right))
            count+=1
    print("monotonicity and nested tests",count)
