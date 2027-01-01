"""Pairwise common-suffix witnesses. The lower bound uses no receiver transitions."""
from itertools import combinations
from compare_memory import minimum


def witnesses(T,K):
    for m in range(2*T):
        lo=max(0,m-T)
        hi=min(m,T,lo+K-1)
        if hi-lo+1<K and m>T:
            lo-=1
        for a in range(lo,hi+1):
            yield a,m-a


def can_end(x,T):
    a,b=x
    if max(x)<=T:
        return T-a,T-b
    assert b==T+1
    return 2*T-a-b,0


def distinguish(x,y,T,K):
    if sum(x)==sum(y) and max(y)>T:
        x,y=y,x
    i,j=can_end(y,T)
    def verdict(u):
        a,b=u[0]+i,u[1]+j
        assert max(a,b)<=T+K-1 and a+b<=2*T
        if a+b<2*T:
            return 0
        return 1 if a==b else 2
    return verdict(x)!=verdict(y)


if __name__=="__main__":
    tested=0
    for T in range(1,14):
        for K in range(2,T+2):
            w=list(witnesses(T,K))
            assert len(w)+2==minimum(T,K)
            for x,y in combinations(w,2):
                assert distinguish(x,y,T,K)
                tested+=1
    print("distinguished pairs of waiting histories",tested)
