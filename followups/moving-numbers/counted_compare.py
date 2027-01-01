"""Unordered comparison from the A/B portion of two fixed-length words."""
from length_overlap import totals


def state(T,K,a,b):
    if a+b<2*T:
        return ("waiting",a+b,a%K)
    assert a+b==2*T
    return "equal" if (a-T)%K==0 else "different"


if __name__=="__main__":
    for n in (1,2,3,4,6,8,12):
        T=totals(n)[1]
        K=2**n
        for d in range(1-K,K):
            assert state(T,K,T+d,T-d)==("equal" if d==0 else "different")
        print("n, total labels, possible excesses, residue bits",n,2*T,2*K-1,n)
    print("one flip in equality",state(17,8,18,16))
    print("one flip in adjacent case",state(17,8,17,17))
