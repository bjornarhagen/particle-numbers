"""Check the five-particle calibration on repeated and mixed input stacks."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from ring_count_decoder import observer
from ring_count_blind import calibrate, experiment
from ring_five_needed import tables
from ring_unique_count import fractional


if __name__=="__main__":
    for T in (fractional(F(1,4)),tables(8)):
        p = F(3,5)
        measure,counts = experiment(T,p)
        B,fifth = calibrate(len(T),measure,p)
        C,known,_ = observer(T)
        assert B==C
        for a in range(min(4,len(T))):
            for i,j,k in combinations_with_replacement(range(3),3):
                assert fifth(a,i,j,[k])==known(a,i,j,[k])
        print("all pairs and",counts[5],"triple stack checks")
    for t in (1,8):
        read,_ = experiment(tables(t),F(1))
        u = (read(0,[1,1,1])-984)/9
        assert u*192**3==t
        print("known-family value cubed",u)
