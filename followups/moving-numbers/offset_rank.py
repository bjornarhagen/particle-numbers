"""Independently solve three equally spaced rows and test the overlap obstruction."""
from fractions import Fraction as Q


if __name__=="__main__":
    # Rows use the six bins of the three translated profiles.
    rows=[]
    for j in range(3):
        for weights,rhs in ([(2,1,0,1),0],[(-1,0,0,1),4]):
            rows.append(list(map(Q,[0]*j+list(weights)+[0]*(2-j)+[rhs])))
    for i in range(6):
        k=next(j for j in range(i,6) if rows[j][i])
        rows[k],rows[i]=rows[i],rows[k]
        rows[i]=[x/rows[i][i] for x in rows[i]]
        for j in range(6):
            if j!=i:
                rows[j]=[x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    y=[r[-1] for r in rows]
    assert y==[Q(j,7) for j in (-8,-4,-16,20,24,12)]
    print("forced six values times seven",[int(7*a) for a in y])
    # At R=3/4 the first two translates of this solution share a bin.
    assert y[0]!=y[1]
    print("collision",y[0],y[1])
