"""One mixed preparation after individual stock-free readings."""
from itertools import combinations_with_replacement,product


def coefficients(r):
    assert r>=3
    return [1<<j for j in range(r-1)]+[2**(r-1)-1]


def measure(d):
    k=coefficients(len(d))
    assert sum(k)==2**len(d)-2
    weights=[i*j for i,j in zip(k,d)]
    seen=set()
    for signs in product((-1,1),repeat=len(d)-1):
        y=abs(sum(w*s for w,s in zip(weights,(1,)+signs)))
        assert y not in seen
        seen.add(y)
    return len(seen)


if __name__=="__main__":
    for r in range(3,9):
        total=0
        for d in combinations_with_replacement(range(1,7),r):
            assert measure(d)==2**(r-1)
            total+=1
        print("inputs, magnitude lists checked, copies",r,total,sum(coefficients(r)))
