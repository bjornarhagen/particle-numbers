"""Compare a gate that requires both inputs, with distinct absence behavior."""
from itertools import product
from blind_comparison import ZERO, words, diff, linear, gated


if __name__=="__main__":
    cases=0
    for t in range(2,9):
        q=t-1
        pool=words(t,5)
        assert gated(ZERO,ZERO)==ZERO
        for x in pool.values():
            assert gated(x,ZERO)==gated(ZERO,x)==ZERO
            assert diff(linear(x,ZERO))>0>diff(linear(ZERO,x))
        for (s,x),(r,y) in product(pool.items(),repeat=2):
            n,m=len(s),len(r)
            d=(t**n+diff(x))*q**m-(t**m+diff(y))*q**n
            W=(t+2)**(n+m)
            assert gated(x,y)==(3*W,3*W,3*W+d,3*W-d)
            assert (s==r)==(d==0)
            cases+=1
    print("two-input gate comparisons",cases)
