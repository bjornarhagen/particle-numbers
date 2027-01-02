"""Five sites. One unknown light at x, a known I at y, heavy reference at zero."""
from fractions import Fraction as F
from itertools import product
from ring_stop import two,required,law


def placed(x,y,a,q=F(1,5),fair=False):
    def read(r):
        row=two(5,q,a,r)
        return (row[x*5+y]+row[(-x%5)*5+(-y%5)])/2 if fair else row[x*5+y]
    p,h=read(1),read(2)
    return 1-p,p-h,h


def compare(x,y,q,fair):
    p,r=[placed(x,y,a,q,fair) for a in (0,1)]
    assert p[0]==r[0]
    return required(p,r) if p!=r else None,p[2]-r[2]


if __name__=="__main__":
    for q in (F(1,5),F(1,2)):
        for fair in (False,True):
            rows=[]
            for x,y in product(range(5),repeat=2):
                cost,gap=compare(x,y,q,fair)
                if cost:
                    rows.append((cost,x,y,float(gap)))
            print("q, fair reflection, detectable, three lowest bounds",q,fair,len(rows),sorted(rows)[:3])
            for x,y in ((0,0),(0,1),(0,4)):
                v,w=compare(x,y,q,fair)
                print("positions, lower bound, gap",x,y,v,float(w))
