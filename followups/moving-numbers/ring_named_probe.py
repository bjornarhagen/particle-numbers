"""Sharp fixed launch count in the directed-output protocol."""
from fractions import Fraction as F
from math import factorial
from ring_independent_clock import errors


def bit_error():
    n = 24000
    t,r = 60*n,F(1,240)
    exponent = r*n/2-t*r*r/(1-r*r/12)
    assert exponent>F("24.99")
    # exp(-x) is at most the reciprocal of a partial sum of exp(x).
    def upper(x):
        return 1/sum(F(x**i,factorial(i)) for i in range(81))
    g = 2*upper(exponent)
    fail = upper(F(60*n,72))+F(2,3)**50
    assert g<F(3,10**11) and fail<F(157,10**11)
    return g+2*fail


def risks(a,b,n,j,q):
    # Decide high on counts greater than j and with probability q at j.
    x,y = errors(a,b,n,j)
    u,v = errors(a,b,n,j+1)
    return u+q*(x-u),v-q*(v-y)


def minimax(a,b,n,j):
    x,y = errors(a,b,n,j)
    u,v = errors(a,b,n,j+1)
    q = (v-u)/(x-u+v-y)
    assert 0<=q<=1
    l,h = risks(a,b,n,j,q)
    assert l==h
    return q,l


if __name__=="__main__":
    a,b,e = F(5,80),F(7,80),F(1,10**8)
    g = bit_error()
    assert g<e
    print("motion error bound",float(g))
    q,l = minimax(a,b,2385,177)
    print("2385 best ideal tie and risk",float(q),float(l))
    assert l>F(1,100)
    x,y = risks(a+e,b-e,2386,177,F(226,1000))
    print("2386 certified risks",float(x),float(y))
    assert max(x,y)<F(1,100)
    assert max(errors(a+e,b-e,2389,178))<F(1,100)
