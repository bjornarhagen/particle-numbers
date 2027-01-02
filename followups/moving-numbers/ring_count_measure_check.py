"""Check the four-particle calibration against enumerated shortest events."""
from fractions import Fraction as F
from ring_unique_count import fractional
from ring_count_measure import row, dot
from ring_four_signatures import shortest


if __name__=="__main__":
    p = F(3,5)
    for b in (F(1,2),F(1,50),F(1,5000)):
        T = fractional(b*b)
        v = [b/(1+b),1/(1+b),0]
        read = shortest(T,p)
        for a in (0,1):
            q = [p*t for t in row(T,a)]
            for i in range(3):
                L = sum(4*v[j]*read([a],[i,j],[a]) for j in range(3))
                value = ((L-76)/4-q[i]*dot(q,v))/dot(q,v)
                assert value==(1,b,0)[i]
        print("b, denominator using E",b,p*v[0]/2)
        read.clear()
