"""A defective order rule invisible to every scalar product test."""
from itertools import product
from weight_cost import SIX, WEIGHTS
from whole_word import packet
from three_readings import coords


if __name__=="__main__":
    T=[list(row) for row in SIX]
    T[1][2]=T[2][1]
    assert T[1][2]==T[2][1] and SIX[1][2]!=SIX[2][1]
    for x,y in product(SIX[0],repeat=2):
        assert coords(WEIGHTS,packet(SIX,x,y))[:3]==coords(WEIGHTS,packet(T,x,y))[:3]
    broken=sum(packet(T,packet(T,x,y),z)!=packet(T,x,packet(T,y,z)) for x,y,z in product(SIX[0],repeat=3))
    assert broken
    print("all scalar tests pass. AB merges with BA. Failed triples",broken)
