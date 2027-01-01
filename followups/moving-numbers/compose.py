"""Composition through recorded indices. A new launch between operations."""
from itertools import product
from positions import both


def operation(a,b,d,c):
    plus,times=both(a,b,d,c)
    return plus,times


def value(a,z):
    return sum(v*z**k for k,v in enumerate(a))


def main():
    words=[[0],[2,1],[1,1],[1,0,1]]
    for i,(a,b,c) in enumerate(product(words,repeat=3)):
        p,ac=operation(a,c,2,3)
        q,bc=operation(b,c,2,3)
        ab,t=operation(a,b,2,3)
        _,lhs=operation(ab,c,2,6)
        rhs,_=operation(ac,bc,4,9)
        assert lhs==rhs
        for z in (-2,-1,1,2):
            assert value(lhs,z)==(value(a,z)+value(b,z))*value(c,z)
    print("relaunched distributive checks",i+1,"triples, four readings each")
    u=[2,1]
    w=u
    for k in range(2,5):
        _,w=operation(w,u,len(w)-1,sum(w))
        while w[-1]==0:
            w.pop()
        assert value(w,-2)==0 and len(w)-1==k
        print("zero degree",len(w)-1,"units",sum(w),"reading +1",value(w,1))


if __name__=="__main__":
    main()
