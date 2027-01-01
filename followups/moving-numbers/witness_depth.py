"""Exact prefix of bounded positive programs with only the generator as input."""
from fractions import Fraction as Q


def evaluate(code):
    return sum(4**(11-j) for j in range(1,12) if (code>>(4*j))&1)


def prefix():
    # Base 16 stores coefficients. Even an untruncated product has no digit above 11.
    mask=(1<<48)-1
    forbidden=mask^sum(1<<(4*j) for j in range(1,12))
    states={16:1}
    denominator=4
    for depth in range(1,6):
        new={a:x*denominator for a,x in states.items()}
        items=list(states.items())
        for i,(a,x) in enumerate(items):
            for b,y in items[:i+1]:
                if not (a+b)&forbidden:
                    new[a+b]=max(new.get(a+b,0),(x+y)*denominator)
                p=(a*b)&mask
                if not p&forbidden:
                    new[p]=max(new.get(p,0),x*y)
        states=new
        denominator*=denominator
        if depth==5:
            gap=max(Q(x,denominator)-Q(evaluate(a),4**11) for a,x in states.items())
        print("depth and states",depth,len(states))
    return gap*4**12


if __name__=="__main__":
    gap=prefix()
    assert gap==Q(15061,4096)<4
    print("gap in units of 4^-12",gap)
    c=Q(1,4**12)
    for j in range(5,27):
        bound=2**(j-3)
        assert (Q(2,3)+bound*c)*bound+Q(31,6)<2*bound
    assert c*2**(25-3)==Q(1,4) and c*2**(27-3)==1
    print("strict propagation through depth 27")
