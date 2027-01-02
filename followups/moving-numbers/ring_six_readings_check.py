"""Count actual shortest histories at two tables and two positive retentions."""
from fractions import Fraction as F
from ring_four_signatures import shortest
from ring_positive_eight import table8
from ring_six_readings import rows


if __name__=="__main__":
    count = 0
    for p in (F(1),F(2,3)):
        for w in (0,F(1,1000)):
            T = table8(w)
            A,read = rows(T,p),shortest(T,p)
            for i in range(8):
                for r,z in enumerate((0,1,5,6),1):
                    assert A[r][i]==4*read([i],[z],[0])
                    count += 1
                for r,x in enumerate((1,3),5):
                    assert A[r][i]==4*read([7],[i,x],[7])
                    count += 1
                read.clear()
            assert 4*(read([0],[3,3],[0])-read([0],[4,3],[0]))==-4*p*F(100999,100000*498500)
            read.clear()
    print("direct history checks",count,"and unit contrast checked")
