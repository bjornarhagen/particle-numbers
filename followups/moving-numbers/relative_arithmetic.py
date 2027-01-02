"""Is separately measuring the two inputs sufficient to predict their product?"""
from itertools import product
from blind_comparison import BINARY, mul, plus
from single_observer import swap


def readings(x):
    i,a,b,c=x
    return i+a+2*(b+c),i-a,i+a-b-c,b-c


def orbit(x):
    return min(x,swap(x))


def test(x,y):
    w,u,v,h=readings(x)
    t,s,r,k=readings(y)
    p=mul(x,y)
    assert readings(p)==(w*t,u*s,v*r,u*k+h*r)
    assert swap(p)==mul(swap(x),swap(y))
    assert swap(plus(x,y))==plus(swap(x),swap(y))
    options={orbit(mul(i,j)) for i in (x,swap(x)) for j in (y,swap(y))}
    assert (len(options)==1)==(u*r*h*k==0)
    return len(options)>1


if __name__=="__main__":
    population=list(product(range(3),repeat=4))
    print("pairs, ambiguous products",len(population)**2,sum(test(x,y) for x in population for y in population))
    x=(2,0,1,0)
    for y in (x,swap(x)):
        print("sum, product, readings",plus(x,y),mul(x,y),readings(mul(x,y)))
