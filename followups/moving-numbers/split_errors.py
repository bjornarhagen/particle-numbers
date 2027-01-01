"""Verify a direct one-count decoder and deliberately perturb final counts."""
from itertools import product
from weight_cost import SIX
from whole_word import packet, decode
from readout_cost import data


if __name__=="__main__":
    I,A,B,C=SIX[0]
    N,T=data(12)
    splits=set()
    for word in product("AB",repeat=12):
        x=I
        for s in word:
            x=packet(SIX,x,A if s=="A" else B)
        h=2*x[1]-T
        assert h==x[1]-x[2] and decode(h,12)=="".join(word)
        assert (h-1)%2==0
        splits.add(x[1])
    assert splits==set(range((T-4095)//2,(T+4095)//2+1))
    print("possible A counts",min(splits),max(splits))
    print("single substitution aliases",sum(a+1 in splits for a in splits))
