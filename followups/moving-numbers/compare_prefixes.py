"""Audit actual words, interleavings, late and lost inputs and undetected flips."""
from counted_compare import state
from length_overlap import original, totals
from itertools import product


if __name__=="__main__":
    checked=prefixes=0
    for n in (1,2,3):
        K=2**n
        T=totals(n)[1]
        for i,j in product(range(K),repeat=2):
            x,y=original(n,i),original(n,j)
            a,b=x[1]+y[2],x[2]+y[1]
            assert state(T,K,a,b)==("equal" if i==j else "different")
            checked+=1
            for l,r in product(range(a+1),range(b+1)):
                if (l,r)!=(a,b):
                    assert state(T,K,l,r)[0]=="waiting"
                    prefixes+=1
    for a in range(7,12):
        assert state(17,8,a,17-a)[0]=="waiting"
    print("word pairs and proper prefixes by counts",checked,prefixes)
