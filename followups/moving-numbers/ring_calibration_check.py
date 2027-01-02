"""Obtain the observables solely from literal state transitions."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from ring_packet import counts,engine
from ring_calibrate import calibrate

cases=0
for n,v,k,bias in ((2,1,1,0),(3,3,2,1),(5,2,3,F(1,2)),(6,1,1,1)):
    read=engine(n,v,k,bias)
    for size in (2,3,4):
        for word in combinations_with_replacement("IABC",size):
            word="".join(word)
            i,a,b,c=counts(word)
            rows=[read(word,r) for r in (1,2,3)]
            m=[sum(j*x for j,x in enumerate(row)) for row in rows]
            j2,j3=[sum(row[2:]) for row in rows[1:]]
            answer=calibrate(i+a+2*(b+c),*m,j2,j3)
            assert answer==(i+a,b+c,n,v,k),(word,answer)
            cases+=1
    read.clear()
print("independent spatial recoveries",cases)
