"""Express both kinds of observation as linear combinations of the other by elimination."""
from fractions import Fraction as F
from ring_fixed_view import read
from ring_positive import table
from ring_eight_readings import readings


def reconstruct(rows,targets):
    pairs = [[list(map(F,v)),[F(i==j) for j in range(len(rows))]]
             for i,v in enumerate(rows)]
    pivots = []
    for k in range(10):
        pivot = next((r for r in pairs if r[0][k]),None)
        if pivot is None:
            continue
        pairs.remove(pivot)
        h = pivot[0][k]
        u,v = [[x/h for x in side] for side in pivot]
        for a,b in pairs:
            factor = a[k]
            a[:] = [x-factor*y for x,y in zip(a,u)]
            b[:] = [x-factor*y for x,y in zip(b,v)]
        pivots.append((k,u,v))
    for y in targets:
        residual = list(y)
        coeff = [0]*len(rows)
        for k,u,v in pivots:
            x = residual[k]
            residual = [i-x*j for i,j in zip(residual,u)]
            coeff = [i+x*j for i,j in zip(coeff,v)]
        assert not any(residual)
        assert all(sum(x*z for x,z in zip(coeff,col))==q for col,q in zip(zip(*rows),y))
    return len(pivots)


if __name__=="__main__":
    r = readings(table(3,F(1,24),0))
    test = [r[i] for i in (0,1,2,8,9,22,23,25,26)]
    values = list(zip(*(read(i) for i in range(10))))
    assert reconstruct(test,values)==reconstruct(values,test)==9
    print("arithmetic reconstructed from total and eight tests in both directions")
