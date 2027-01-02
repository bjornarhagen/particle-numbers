"""One positive reading for all words across a common family of preparations."""
from blind_comparison import words, mul, C
from one_view import weight, drops
from identity_sweep import read


def exposure(x):
    l,r,*_=drops(x)
    y=mul(C,x)
    return l,r,2*y[0]+y[2]


def recover(W,values):
    if sum(values)<2*W:
        return None
    assert sum(values)==2*W
    l,r,k=values
    if W==1:
        assert (l,r,k)==(2,0,0)
        return None,""
    v=W-k
    for n in range(1,W.bit_length()):
        lo,hi=4,W
        while lo<=hi:
            d=(lo+hi)//2
            if d**n<W:
                lo=d+1
            elif d**n>W:
                hi=d-1
            else:
                if (d-3)**n==v:
                    t=d-2
                    h=l-r-2*t**n
                    return t,read(h,n,t)
                break
    raise ValueError("outside word family")


if __name__=="__main__":
    cases=0
    for t in range(2,13):
        for s,x in words(t,8).items():
            W=weight(x)
            assert recover(W,exposure(x))==(t if s else None,s)
            cases+=1
    print("round trips including empty word",cases)
    for s,x in words(2,2).items():
        if len(s)==2:
            print(s,weight(x),exposure(x))
