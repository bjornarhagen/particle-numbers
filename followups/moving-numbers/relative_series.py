"""Compare the mixed term to direct iteration of linearized characteristic equations."""
from fractions import Fraction as Q
from math import factorial
from moments import area, at, mul, phi, prim, psi
from sixth import D, P, mult, signal, trim
from triples import nodes


def divided(g,start,n):
    a=[Q(1)]
    for k in range(n+1):
        yield area(g,a)/factorial(k)
        a=mul(a,[start,1])


def moments(g,h,d):
    a,b=list(divided(g,0,d)),list(divided(h,2,d))
    return [sum((-1)**i*a[i]*b[k-i] for i in range(k+1)) for k in range(d+1)]


def shape(s,k):
    F=at(prim(phi),s)
    if k%2==0:
        return at(phi,s)*F**k/factorial(k)
    return -F**(k+2)/factorial(k+2)


def terms(g,h,d):
    z=moments(g,h,2*d)
    for j in range(d+1):
        yield [sum(shape(s,k)*z[k] for k in range(max(0,2*j-1),2*j+1))
               for s in nodes]


def iteration(g,h,d):
    f=[(tuple(map(Q,phi)),((Q(1),),)*4,())]
    v=[((Q(1),),(trim(g),(),(),()),())]
    H=[((Q(1),),((),(),trim(h),()),())]
    for j in range(d+1):
        seed=mult(f,v)
        yield signal(mult(H,D(seed))).get((),[Q(0)]*len(nodes))
        v=P(mult(f,P(seed)))


if __name__ == "__main__":
    for g,h in [(phi,phi),(psi,phi),(phi,psi),(psi,psi),(mul(phi,[1,3,1]),psi)]:
        assert list(terms(g,h,6))==list(iteration(g,h,6))
    print("five families, seven orders and five positions through coupling power 14")
