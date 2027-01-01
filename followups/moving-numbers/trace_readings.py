"""Read the two hidden diagonal values from integer commutators and recover the third by trace."""
from itertools import product
from three_readings import BINARY, SIMPLE


def extract(T):
    def sub(x,y):
        return tuple(a-b for a,b in zip(x,y))
    def mul(x,y):
        return tuple(sum(x[i]*y[j]*T[i][j][k] for i,j in product(range(4),repeat=2)) for k in range(4))
    d=next(sub(T[i][j],T[j][i]) for i,j in product(range(4),repeat=2) if T[i][j]!=T[j][i])
    j=next(i for i,x in enumerate(d) if x)
    assert mul(d,d)==(0,0,0,0)
    def ratio(y):
        z=y[j]//d[j]
        assert y==tuple(z*a for a in d)
        return z
    u=tuple(ratio(mul(x,d)) for x in T[0])
    v=tuple(ratio(mul(d,x)) for x in T[0])
    w=tuple(sum(T[i][k][k] for k in range(4))-2*u[i]-v[i] for i in range(4))
    return w,u,v


if __name__=="__main__":
    assert extract(BINARY)==SIMPLE[:3]
    print("recovered diagonals",extract(BINARY))
