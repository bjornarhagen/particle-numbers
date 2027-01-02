"""Check the leading term on every label and erase memory with an odd clock."""
from fractions import Fraction as F
from ring_positive_eight import table8
from ring_four_signatures import shortest, point
from ring_one_time import path_counts
from ring_input_clock import source
from ring_input_deadline import instrument, reading, calibrate


if __name__=="__main__":
    for rate in (1,8):
        parts = []
        for mode in range(3):
            g = instrument(5,rate,mode)
            seq = [a[0] for a in path_counts(g,4)]
            assert not any(seq[:4])
            parts.append([F(seq[4],8*2**4*rate**2)])
        T = table8(0)
        brute = shortest(T,F(1))
        for i in range(8):
            assert reading(T,point(8,i),parts)==(brute([7],[i],[7]),)
        brute.clear()
        cal = calibrate(5,rate,(1,),240)[0]
        assert reading(T,point(8,3),cal)==reading(T,point(8,4),cal)
        odd = []
        for c in (F(-1),F(1)):
            v = [(a+b)/2 for a,b in zip(source(T,1,c),source(T,3,c))]
            odd.append(reading(T,v,cal))
        assert odd[0]==odd[1]
    print("16 shortest checks, direct sign and odd-clock controls")
