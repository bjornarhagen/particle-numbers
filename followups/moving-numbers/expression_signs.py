"""Independently enumerate signs of a three-input expression with repeated variables."""
from itertools import product
from blind_comparison import I, A, B, C, mul, plus
from single_observer import swap
from relative_arithmetic import readings, orbit


def expr(x,y,z):
    return mul(plus(x,y),plus(mul(x,z),y))


if __name__=="__main__":
    tests=0
    for x,y,z in product([I,A,B,C,plus(I,B),plus(A,C),plus(B,B),plus(B,C)],repeat=3):
        _,u,v,h=readings(x)
        _,t,r,k=readings(y)
        _,p,q,l=readings(z)
        coeff=((u+t)*q+v*q+r,(u+t)+v*q+r,(u+t)*u)
        active=sum(a*b!=0 for a,b in zip(coeff,(h,k,l)))
        options=set()
        for a,b,c in product(*[(j,swap(j)) for j in (x,y,z)]):
            result=expr(a,b,c)
            assert readings(result)[3]==sum(g*readings(j)[3] for g,j in zip(coeff,(a,b,c)))
            assert expr(swap(a),swap(b),swap(c))==swap(result)
            options.add(orbit(result))
            tests+=1
        assert (len(options)==1)==(active<=1)
    print("signed expression checks",tests)
