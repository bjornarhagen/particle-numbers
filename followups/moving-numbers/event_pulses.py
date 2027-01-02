"""Report even local events with no weight change. Two chambers now suffice."""
from itertools import product
from one_view import weight
from blind_comparison import A, C, plus, mul
from contact_reduction import contact


def counters(p):
    x=plus(plus(p,p),C)
    initial=(x,0,0)
    states={initial}
    todo=[initial]
    while todo:
        y,s,l=todo.pop()
        assert s<=p[2] and l<=2*p[0]+p[2] and weight(y)==weight(x)-l
        moves=0
        for i,j in ((2,2),(0,3)):
            z=contact(y,i,j)
            if z is not None:
                node=z,s+(i==2),l+(i==0)
                if node not in states:
                    states.add(node)
                    todo.append(node)
                moves+=1
        if moves==0:
            assert (s,l)==(p[2],2*p[0]+p[2])
    return {(s,l) for y,s,l in states}


if __name__=="__main__":
    checked=0
    for x in product(range(4),repeat=4):
        for (s,l),(r,m) in product(counters(x),counters(mul(A,x))):
            h=3*(s+r)+l+m
            assert h<=2*weight(x)
            if h==2*weight(x):
                assert x==((l-s)//2,(m-r)//2,s,r)
            checked+=1
    print("pair snapshots",checked)
