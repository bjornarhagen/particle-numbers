"""Direct integral triple checks, species relabelings and long ordered words."""
from itertools import product, permutations
import numpy as np
from order_obstruction import search


def mul(T,x,y):
    return tuple(sum(x[i]*y[j]*T[i][j][k] for i,j in product(range(4),repeat=2)) for k in range(4))


if __name__=="__main__":
    E=tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
    I,A,B,C=E
    U=(1,1,1,1)
    b,c=(1,1,1,0),(1,1,0,1)
    T=(E,(A,I,C,B),(B,B,c,c),(C,C,b,b))
    for x,y,z in product(E,repeat=3):
        assert mul(T,mul(T,x,y),z)==mul(T,x,mul(T,y,z))
    for x,w in zip(E,(1,1,2,2)):
        assert mul(T,U,x)==mul(T,x,U)==(w,)*4
    orbit=set()
    X=np.array(T)
    for perm in permutations(range(1,4)):
        indices=[0,*perm]
        Y=X[np.ix_(indices,indices,indices)]
        for t in (Y,Y.transpose(1,0,2)):
            orbit.add(tuple(t.flat))
    assert len(orbit)==6
    assert orbit=={tuple(t.flat) for t in search()[1]}
    for first in (B,C):
        s={first}
        for n in range(1,129):
            a=(2**(n-1)+(-1)**n)//3
            assert s=={tuple(a+(-1)**(n-1)*k for k in first)}
            s={mul(T,x,y) for x in s for y in (B,C)}
    print("all 64 triples, 6 ordered laws, exact first letter through length 128")
