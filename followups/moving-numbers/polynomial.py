"""Read the product of two polynomials from a path of reciprocal links."""
from itertools import product
from random import Random

from bounded import edge_kick

UNIT=8080


def encode(a,side,distance):
    """No access to the other source. Start with the nearest pulse."""
    assert all(isinstance(c,int) and c>=0 for c in a)
    ranks=[k for k,c in enumerate(a) for _ in range(c)]
    if side<0:
        ranks.reverse()
    return [side*(distance+i)+2*k for i,k in enumerate(ranks)]


def prepare(w,r,l,t):
    x=[0]*(2*w+1)
    for j in r:
        assert -w<=j+t<0
        x[w+j+t]=-UNIT
    for i in range(w-1,0,-1):
        x[i-1]+=x[i]
    for j in l:
        assert 0<j-t<w
        x[w+j-t+1]=UNIT
    for i in range(w+1,2*w):
        x[i+1]+=x[i]
    return x


def observe(a,b,degree,capacity,offset=0,shift=0):
    assert max(len(a),len(b))<=degree+1 and max(sum(a),sum(b))<=capacity
    d=2*degree+4
    r=[i+shift for i in encode(a,-1,d)]
    l=[i+offset for i in encode(b,1,d)]
    end=d+2*degree+2*capacity+3
    width=end+2*degree+4
    p,x=[prepare(width,r,l,t) for t in (-1,0)]
    work=[0]*(2*degree+1)
    excess=work.copy()
    for t in range(end+1):
        y=[2*u-v for u,v in zip(x,p)]
        for i in range(2*width):
            gap=x[i+1]-x[i]
            f=edge_kick(gap,24,20)
            y[i]+=f
            y[i+1]-=f
            if width<=i<=width+2*degree:
                work[i-width]+=f
                excess[i-width]+=gap-f
        p,x=x,y
    assert all(v%UNIT==0 for v in work)
    assert all(v%(2*UNIT)==0 for v in excess)
    return [v//UNIT for v in work],[v//(2*UNIT) for v in excess]


def conventional(a,b,degree):
    result=[0]*(2*degree+1)
    for i,u in enumerate(a):
        for j,v in enumerate(b):
            result[i+j]+=u*v
    return result


def main():
    cases=[([2,1],[1,2]),([0,0,3],[1,1,1]),([2,0,0,1],[0,2,0,1])]
    for a,b in cases:
        d=max(len(a),len(b))-1
        work,value=observe(a,b,d,4)
        assert value==conventional(a,b,d)
        assert work==[sum(a)+sum(b)]*len(value)
        print(a,b,"activity",work,"coefficients",value)
    for shift in (0,1,2):
        print("shift",shift,observe([2,1],[1,2],2,4,shift))
    words=list(product(range(3),repeat=2))
    for a,b in product(words,repeat=2):
        w,v=observe(a,b,1,4)
        assert v==conventional(a,b,1) and w==[sum(a)+sum(b)]*3
    print("exhaustive degree one",len(words)**2)
    rng=Random(10011)
    for _ in range(48):
        a,b=([rng.randrange(4) for _ in range(5)] for _ in range(2))
        w,v=observe(a,b,4,15)
        assert v==conventional(a,b,4)
        assert sum(v)==sum(a)*sum(b) and w==[sum(a)+sum(b)]*9
    print("random degree four",48)


if __name__=="__main__":
    main()
