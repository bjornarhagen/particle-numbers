"""Independent polynomial reduction and exact associativity after feedback."""
from itertools import product
from fractions import Fraction as Q
from split_readers import retaining, basis


def reduced(a,b,delta):
    m=len(a)
    c=[0]*(2*m-1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            c[i+j]+=u*v
    for j in range(2*m-2,m-1,-1):
        c[j-m+1]+=delta*c.pop()
    return tuple(c)


if __name__=="__main__":
    count=0
    for m in (2,3,4,5,8):
        for delta in (Q(1,3),Q(-2,7)):
            op=lambda x,y:retaining(x,y,delta)
            for a,b,c in product(basis(m),repeat=3):
                assert reduced(a,b,delta)==op(a,b)
                assert op(op(a,b),c)==op(a,op(b,c))
                count+=1
    print("basis triples",count)
