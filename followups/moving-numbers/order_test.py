"""Find a relation between two words by reversing the order of their packets."""
from itertools import product
from weight_cost import SIX
from whole_word import packet
from three_readings import BINARY
from composite_inputs import LETTERS


def writes(T,pair,n):
    E=T[0]
    out={"":E[0]}
    for k in range(n):
        out.update({s+t:packet(T,x,y) for s,x in out.items() if len(s)==k for t,y in zip("LR",pair)})
    del out[""]
    return out


if __name__=="__main__":
    for T,pair in ((SIX,SIX[0][1:3]),(BINARY,LETTERS)):
        words=writes(T,pair,6)
        count=equal=0
        for (s,x),(t,y) in product(words.items(),repeat=2):
            xy,yx=packet(T,x,y),packet(T,y,x)
            same=xy==yx
            assert same==(s+t==t+s)
            if len(s)==len(t):
                assert same==(s==t)
                equal+=same
            count+=same
        print("pairs, commute, equal lengths among commuting",len(words)**2,count,equal)
