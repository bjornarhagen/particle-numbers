"""Coefficient matching by exact linear algebra on the nine normalized input pairs."""
from fractions import Fraction as Q
from itertools import product


def kernel(op):
    rows=[]
    for a,b in product((-1,0,1),repeat=2):
        t=op(a,b)
        z=list(map(Q,[1,a,b,a*b]))
        rows.append(z+[-t*v for v in z])
    col=[]
    for j in range(8):
        i=len(col)
        k=next((k for k in range(i,len(rows)) if rows[k][j]),None)
        if k is None: continue
        col.append(j)
        rows[i],rows[k]=rows[k],rows[i]
        rows[i]=[v/rows[i][j] for v in rows[i]]
        for m in range(len(rows)):
            if m!=i:
                rows[m]=[v-rows[m][j]*w for v,w in zip(rows[m],rows[i])]
    assert len(col)==7
    x=[0]*8
    x[4]=1
    assert 4 not in col
    for i,j in enumerate(col):
        x[j]=-rows[i][4]
    return list(map(int,x))


if __name__=="__main__":
    for op,v in [(lambda a,b:a+b,[0,1,1,0]),(lambda a,b:a*b,[0,0,0,1])]:
        x=kernel(op)
        assert x==v+[1,0,0,0]
        print("coefficients",x)
    d=Q(1,2)
    for i in range(6):
        d*=d
    assert d==Q(1,2**64)
    print("unit amplitude after six squares",d)
