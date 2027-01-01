"""Exact Bernstein certificate for the extremal vertical-linear reader."""
from fractions import Fraction as Q
from math import comb

pieces=[(-Q(1,2),-Q(1,8),[2,Q(15,8),Q(39,35),Q(1,4)]),
        (-Q(1,8),Q(0),[Q(1,4),-Q(4,105),-Q(1,24),0])]
lo,hi=-Q(64,35),Q(256,105)


def bern(coeff,t):
    n=len(coeff)-1
    return sum(c*comb(n,j)*t**j*(1-t)**(n-j) for j,c in enumerate(coeff))


def p(t):
    j=2*t//1+1
    x=t-Q(j,2)
    for a,b,v in pieces:
        if a<=x<=b:
            y=bern(v,(x-a)/(b-a))
            return y if j%2==0 else 2-y
    raise AssertionError


def gain(t):
    return p(t)/t if t else Q(1)


def G(t):
    return (2*gain(t-Q(1,2))+gain(t)+gain(t+1))/4


def coefficients(f):
    # Degree <=4. Recover Bernstein coefficients from values at five distinct nodes.
    nodes=[Q(i,4) for i in range(5)]
    z=[f(i) for i in nodes]
    from_matrix=[]
    for i,t in enumerate(nodes):
        row=[comb(4,j)*t**j*(1-t)**(4-j) for j in range(5)]
        from_matrix.append(row+[z[i]])
    for i in range(5):
        r=from_matrix[i]
        row=[c/r[i] for c in r]
        for j,b in enumerate(from_matrix):
            if j!=i: from_matrix[j]=[x-b[i]*y for x,y in zip(b,row)]
        from_matrix[i]=row
    return [r[-1] for r in from_matrix]


if __name__=="__main__":
    assert G(-Q(1,8))==lo and G(Q(7,8))==hi
    n=0
    for j in range(-5,7):
        for a,b,v in pieces:
            def pos(w): return a+(b-a)*w+Q(j,2)
            def den(t): return 8*t*(t+1)*(t-Q(1,2))
            for c,sign in ((lo,1),(hi,-1)):
                def residual(w):
                    t=pos(w)
                    return 8*t*(t+1)-(4*t+1)*p(t)-c*den(t)
                assert all(q*sign*den(pos(Q(1,2)))>=0 for q in coefficients(residual))
                n+=5
    print("coefficient signs, range, half-width",n,lo,hi,(hi-lo)/2)
