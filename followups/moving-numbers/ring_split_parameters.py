"""Two free macroscopic parameters and a hidden split. Rational arithmetic throughout."""
from fractions import Fraction as F
from itertools import product
from ring_hidden_family import family, associative, observable, CLASSES
from ring_four_signatures import point


def parameters(a,c):
    assert 0<a<1 and 0<c<1
    r = a/(1-a)
    b = a*(1-c)
    d = (1-a)*(1-c)
    m = r*c+a*(1-c)**2
    h = (r+c)*(1-c)
    k = c+(1-a)*(1-c)**2-r
    assert m+h+k==1
    return r,b,d,m,h,k


def build(a,c,v):
    a,c,v = map(F,(a,c,v))
    r,b,d,m,h,k = parameters(a,c)
    assert c>=r and k>=2*r and abs(v)<=h
    def row(x,y):
        if x>y:
            return row(y,x)
        if not x:
            return point(5,y)
        i,j = (1 if x%2 else -1),(1 if y%2 else -1)
        if y<=2:
            return a,0,0,(1-a)/2,(1-a)/2
        if x<=2:
            return b,(c-r*i)/2,(c+r*i)/2,d/2,d/2
        return m,(h+v*i*j)/2,(h-v*i*j)/2,(k-r*(i+j))/2,(k+r*(i+j))/2
    return tuple(tuple(row(x,y) for y in range(5)) for x in range(5))


if __name__ == "__main__":
    for s in (-F(7,2),0,1,F(7,2)):
        assert build(F(1,6),F(1,2),F(s,10))==family(s)
    total = 0
    for a,c in product((F(1,6),F(1,10),F(1,12)),(F(1,3),F(1,2),F(2,3))):
        r,b,d,m,h,k = parameters(a,c)
        ref = observable(build(a,c,0),CLASSES)
        for v in (-h,0,h/3,h):
            t = build(a,c,v)
            assert associative(t) and observable(t,CLASSES)==ref
            assert all(all(any(col) for col in zip(*row)) for row in t)
            assert all(sum(row)==1 and min(row)>=0 for matrix in t for row in matrix)
            total += 1
    print("valid mixing tables",total)
