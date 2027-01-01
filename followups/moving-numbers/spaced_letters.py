"""Construct spaced packets from letter positions before writing the original."""
from itertools import product
from spaced_writer import allocate
from order_capacity import start
from length_overlap import totals
from weight_cost import SIX, WEIGHTS
from whole_word import packet
from three_readings import coords


if __name__=="__main__":
    I,A,B,C=SIX[0]
    tests=0
    for m,L,g in ((5,6,3),(5,7,2),(6,8,5)):
        for n in range(m,L+1):
            i,T,c=totals(n)
            for bits in product((0,1),repeat=n):
                x=I
                a=g*start(n,L)
                for j,bit in enumerate(bits):
                    x=packet(SIX,x,(A,B)[bit])
                    if bit==j%2:
                        a+=g*2**(n-j-1)
                y=allocate(x,n,L,g)
                assert y==(i,a,T-a,c)
                assert coords(WEIGHTS,x)[:3]==coords(WEIGHTS,y)[:3]
                tests+=1
    print("letter constructions",tests)
