"""Direct change of basis, including all products in the hidden subspace."""
from fractions import Fraction as F
from itertools import product
from ring_split_parameters import build, parameters

E,X,U,Y,V = ((1,0,0,0,0),(0,1,1,0,0),(0,1,-1,0,0),(0,0,0,1,1),(0,0,0,1,-1))
X,U,Y,V = (tuple(F(k,2) for k in v) for v in (X,U,Y,V))


def combination(*pairs):
    return tuple(sum(c*z[j] for c,z in pairs) for j in range(5))


if __name__ == "__main__":
    for a,c,v in ((F(1,6),F(1,2),F(1,10)),(F(1,10),F(1,3),F(-1,7))):
        t = build(a,c,v)
        r,b,d,m,h,k = parameters(a,c)
        def mul(x,y):
            return combination(*[(x[i]*y[j],t[i][j]) for i,j in product(range(5),repeat=2)])
        assert mul(X,X)==combination((a,E),(1-a,Y))
        assert mul(X,Y)==combination((b,E),(c,X),(d,Y))
        assert mul(Y,Y)==combination((m,E),(h,X),(k,Y))
        for z in (U,V):
            assert mul(X,z)==mul(U,z)==(0,)*5
            assert mul(Y,z)==combination((-r,z))
        assert mul(V,V)==combination((v,U))
    print("all products in mean and difference coordinates confirmed")
