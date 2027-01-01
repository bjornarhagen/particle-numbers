"""An exact dynamic reader for arbitrary I,A,B,C packets using only positive weight."""
from itertools import product
from blind_comparison import I, A, B, mul, plus


def weight(x):
    i,a,b,c=x
    return i+a+2*(b+c)


def stocks(x):
    ax=mul(A,x)
    return x,ax,mul(x,B),mul(ax,B)


def prepare(x):
    return tuple(plus(plus(p,p),I) for p in stocks(x))


def drops(x):
    i,a,b,c=x
    return 2*i+b,2*a+c,i+2*b+3*c,a+3*b+2*c


def launch(W):
    return 2*W+1,2*W+1,4*W+1,4*W+1


def decode(W,loss):
    if len(loss)!=4 or min(loss)<0 or sum(loss)>3*W:
        raise ValueError("invalid losses")
    if sum(loss)<3*W:
        return None
    l,r,s,t=loss
    total=(2*W-l-r)//3
    u=(l-r+s-t)//3
    h=(l-r-2*(s-t))//3
    i=(W-2*total+u)//2
    b=(total+h)//2
    x=i,i-u,b,total-b
    if min(x)<0 or weight(x)!=W or drops(x)!=tuple(loss):
        raise ValueError("inconsistent final readings")
    return x


def observe(W,now):
    if len(now)!=4:
        raise ValueError("expected four readings")
    return decode(W,tuple(y-z for y,z in zip(launch(W),now)))


if __name__=="__main__":
    cases=0
    for x in product(range(9),repeat=4):
        W=weight(x)
        cells=prepare(x)
        assert tuple(map(weight,cells))==launch(W)
        L=tuple(i-1+b//2 for i,a,b,c in cells)
        assert L==drops(x) and sum(L)==3*W
        assert observe(W,tuple(p-q for p,q in zip(launch(W),L)))==x
        cases+=1
    for x in (I,A,B,(0,0,0,1),(1,2,3,4),(10**30,17,0,10**44)):
        assert decode(weight(x),drops(x))==x
        print("input, weight, drops",x,weight(x),drops(x))
    print("small inputs",cases)
