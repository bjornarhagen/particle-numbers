"""A conventional four-counter benchmark and an exact optimal shell size."""
from one_view import drops
from one_view_damage import neighbours
from math import comb


def fresh(x):
    i,a,b,c=x
    return i,a,2*b,2*c


def shell(W):
    n=sum(1 for _ in neighbours(W))
    T=0
    while comb(T+3,3)<n:
        T+=1
    return n,T


if __name__=="__main__":
    for W in (1,2,3,4,8,16,32,64,128):
        n,T=shell(W)
        assert T<=W
        print("W, states, minimum four-channel budget, direct, table",W,n,T,W,3*W)
        assert all(sum(fresh(x))==W and sum(drops(x))==3*W for x in neighbours(W))
