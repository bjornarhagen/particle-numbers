"""Exact linear span of position histories on a finite input square."""
from itertools import product
from math import gcd


def reduce_column(cols,col):
    row=list(col)
    for pivot,v in cols.items():
        if row[pivot]:
            x,y=v[pivot],row[pivot]
            row=[x*a-y*b for a,b in zip(row,v)]
            g=gcd(*row)
            if g>1:
                row=[u//g for u in row]
    return row


def sat(k,sites):
    rows=list(product(range(k+1),repeat=2))
    def position(i,t,a,b):
        if i>0:
            return -position(1-i,t,b,a)
        return min(b,max(0,t+i-a))-min(a,max(0,t+1-i))
    cols={}
    for i in sites:
        for t in range(-abs(i)-2,2*k+abs(i)+3):
            v=reduce_column(cols,[position(i,t,a,b) for a,b in rows])
            if any(v):
                cols[next(j for j,q in enumerate(v) if q)]=v
    return tuple(not any(reduce_column(cols,col)) for col in
                 ([a+b for a,b in rows],[a*b for a,b in rows]))


if __name__=="__main__":
    for k in range(1,10):
        passes=[]
        for i,j in product(range(4),repeat=2):
            p,q=2*i+1,2*j+1
            possible=k<=p+q-gcd(p,q)
            assert sat(k,(-i,1+j))==(possible,possible)
            if possible: passes.append(i+j+1)
        assert sat(k,(-1,0,1))==(True,True)
        if k>=2: assert not sat(k,(-2,-1))[1]
        if k<=7: assert min(passes)==(k+2)//2
        print(k,"of 16 pairs",len(passes),"possible, three adjacent sites work")
