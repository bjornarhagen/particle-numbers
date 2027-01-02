"""A constant slot budget instead of a supplied arithmetic weight."""
from itertools import product
from one_view import drops, decode


def mini(x):
    i,a,b,c=x
    return a,b+c,2*i+b,2*i+c


def slot_total(d,light):
    a,b,c,e=d
    return 4*a+3*b+c+e if light else 4*a+4*b+c+e


def recover(d,light):
    p,q,r,s=d
    if light:
        i=(r+s-q)//4
        return i,p,r-2*i,s-2*i
    W=sum(d)//3
    return decode(W,d)


def counters(x,light):
    return mini(x) if light else drops(x)


if __name__=="__main__":
    cases=0
    for light in (False,True):
        k=4 if light else 9
        for x in product(range(7),repeat=4):
            d=counters(x,light)
            M=24
            assert slot_total(d,light)+k*(M-sum(x))==k*M
            assert recover(d,light)==x
            cases+=1
        for x in ((0,0,0,0),(1,0,0,0),(0,0,1,0),(1,2,3,4)):
            print("light, input, drops, slot credits",light,x,counters(x,light),
                  slot_total(counters(x,light),light))
    print("checks",cases)
