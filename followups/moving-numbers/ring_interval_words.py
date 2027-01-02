"""Window derivatives for fair starts, common hop rate alpha and pair rate kappa."""
from fractions import Fraction as F
from itertools import product
from math import comb, prod
from ring_four_signatures import donor, point


def op(T,p,block,x):
    # B or C, without the common factor 1/2.
    n = range(len(T))
    def add(a,i):
        return [sum(a[j]*T[j][i][z] for j in n) for z in n]
    a = block[0]
    y = add(x,a)
    r = [donor(T,p,i,a) for i in n]
    if len(block)==2:
        b = block[1]
        y = add(y,b)
        r = [(sum(t*donor(T,p,i,z) for z,t in enumerate(T[a][b]))
              +2*r[i]*donor(T,p,i,b))/3 for i in n]
    return [u+d*v for u,d,v in zip(y,r,x)]


def start(T,inputs):
    x = point(len(T),0)
    for a in inputs:
        x = [sum(c*T[i][a][j] for i,c in enumerate(x)) for j in range(len(T))]
    return list(map(F,x))


def predict(T,p,inputs,blocks,d,extra=0,alpha=1,kappa=1):
    k = len(blocks)
    assert d>2*k and extra in (0,1)
    x = start(T,inputs)
    m,r = F(1),F(1,2)
    for block in blocks:
        v = [u/2 for u in x]
        m = sum(v)
        x = op(T,p,block,v)
        r = sum(x)/2
    out = m/2+2**(d-1)*r
    if extra:
        assert len(blocks[-1])==1
        a = blocks[-1][0]
        reverse = sum(c*donor(T,p,a,i) for i,c in enumerate(v))
        displaced = r-reverse/2
        out = -(2*alpha*(d+1)+kappa)*out+alpha*(m/2+2**d*displaced)
    mergers = len(inputs)+sum(map(len,blocks))
    h = prod(comb(i,2) for i in range(2,len(inputs)+1))
    scale = h*3**sum(len(t)==2 for t in blocks)*kappa**mergers*alpha**(2*k+d)
    return scale*out


def fixture():
    e,a,b = (point(3,i) for i in range(3))
    v = (0,F(1,3),F(2,3))
    return ((e,a,b),(a,v,v),(b,v,v))


if __name__=="__main__":
    t,p = fixture(),F(2,3)
    for i,j,k in product(range(3),repeat=3):
        assert start(t,[i,j,k])==start(t,[k,j,i])
    for u,w in [((1,),[(2,)]),((1,2),[(1,2),(1,)])]:
        d = 2*len(w)+1
        print("start, stacks, last two derivative orders",u,w,
              *(predict(t,p,u,w,d,e) for e in (0,1)))
