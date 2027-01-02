"""Check table symmetries, equality test and a failed parity control on literal words."""
from itertools import product
from blind_comparison import BINARY
from single_observer import swap


def coarse(x):
    return x[0],x[1],x[2]+x[3]


def compare(p,word,track=True):
    bins=[0,0]
    for j,k in enumerate(word):
        bins[(p!=k)^(track and j%2==1)]+=1
        out=BINARY[p][k]
        p=2 if out[2] else 3
    return tuple(bins)


if __name__=="__main__":
    lookup={}
    for i,j in product(range(4),repeat=2):
        g=(0,1,3,2)
        assert swap(BINARY[i][j])==BINARY[g[i]][g[j]]
        key=min(2,i),min(2,j)
        assert lookup.setdefault(key,coarse(BINARY[i][j]))==coarse(BINARY[i][j])
    trials=errors=0
    for n in range(1,11):
        for w in product((2,3),repeat=n):
            for p in sorted(set(w)):
                t=w.count(p)
                assert compare(p,w)==(t,n-t)
                errors+=sorted(compare(p,w,False))!=sorted((t,n-t))
                trials+=1
    print("words with pivot, wrong unordered results if parity ignored",trials,errors)
    assert compare(2,(2,2),False)==(1,1)
