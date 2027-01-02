"""Two probes, calibrated rates, no direction assigned to a label."""
from fractions import Fraction as F
from ring_memory import formula


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))


def observe(x):
    i,a,b,c=x
    l,h=i+a,b+c
    w=l+2*h
    s,j=formula(*plus(x,(1,0,1,0)))
    u,v=formula(*plus(x,(0,1,0,1)))
    # Rates divided out: initial weight, -n S1/kappa and two fifth contrasts / D.
    return w+3,F((l+1)*(w+2),2),u-s,v-j


def whole(v):
    assert int(v)==v and v>=0
    return int(v)


def recover(w,r,s,j):
    l=whole(2*r/(w-1)-1)
    h=whole(F(w-3-l,2))
    n=l+h
    if not n:
        assert s==j==0
        return 0,0,0,0
    c=whole((h+2*s/n)/2)
    a=whole((4*j-(h+1)*(l-4*h))/(2*n))
    assert a<=l and c<=h
    return l-a,a,h-c,c


if __name__=="__main__":
    count=0
    for n in range(29):
        for l in range(n+1):
            for a in range(l+1):
                for c in range(n-l+1):
                    x=l-a,a,n-l-c,c
                    assert recover(*observe(x))==x
                    count+=1
    print("exact inversions",count)
    for x in ((0,0,0,0),(1,0,0,0),(0,1,0,0),(2,3,5,7)):
        print(x,*observe(x))
