"""Literal table, adversarial missing particles and both orientations of reservoir contacts."""
from itertools import product
from blind_comparison import BINARY
from two_copies import recover


def complete(left,right):
    # At each kind of slot, only its valid opposite port can match.
    return tuple(min(left[j],right[(1,0,2,3)[j]]) for j in range(4))


if __name__=="__main__":
    for h,g in product((2,3),repeat=2):
        for y in (BINARY[1][h],BINARY[h][1]):
            assert sum(y[2:])==sum(y)==1
            p=y.index(1)
            for z in (BINARY[p][g],BINARY[g][p]):
                assert z[:2]==(1,1) and sum(z[2:])==1
    assert BINARY[0][1]==BINARY[1][0]==(0,1,0,0)
    for j in (2,3):
        assert BINARY[j][j][0]==1 and BINARY[j][j][1]==1 and sum(BINARY[j][j][2:])==1
    cnt=0
    for x in product(range(6),repeat=4):
        if sum(x)>5:
            continue
        y=(x[1],x[0],x[2],x[3])
        for missing in product(*(range(j+1) for j in x+y)):
            l=tuple(n-j for n,j in zip(x,missing[:4]))
            r=tuple(n-j for n,j in zip(y,missing[4:]))
            assert (sum(complete(l,r))==sum(x))==(sum(missing)==0)
            cnt+=1
    # A missing from the second port of I fools the simpler free-I collector.
    assert recover((0,0,0,0))==(0,)*4 and complete((1,0,0,0),(0,)*4)==(0,)*4
    print("partial deliveries",cnt)
