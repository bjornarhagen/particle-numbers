"""Prepare signed word comparisons without knowing lengths or the common t."""
from itertools import product
from whole_word import packet
from three_readings import BINARY, SIMPLE, coords
from identity_sweep import pair

I,A,B,C=BINARY[0]
P=(2,0,1,0)
Q=(0,1,0,2)
U=(2,2,3,0)
V=(1,1,0,3)
ZERO=(0,)*4


def mul(x,y):
    return packet(BINARY,x,y)


def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))


def diff(x):
    return x[2]-x[1]


def words(t,n):
    result={"":I}
    layer=result.copy()
    for _ in range(n):
        layer={s+c:mul(x,y) for s,x in layer.items() for c,y in zip("LR",pair(t))}
        result.update(layer)
    return result


def linear(x,y):
    return plus(mul(x,P),mul(y,Q))


def lean(x,y):
    return plus(mul(x,A),mul(y,B))


def gated(x,y):
    return plus(mul(mul(x,U),y),mul(mul(y,V),x))


if __name__=="__main__":
    count=0
    for t in range(2,11):
        q=t-1
        bank=words(t,10)
        for s,x in bank.items():
            n=len(s)
            z=sum(t**i*q**(n-1-i) for i,c in enumerate(s) if c=="L")
            assert diff(x)==z
            assert diff(mul(x,P))==t**n+z==-diff(mul(x,Q))
            assert -diff(mul(x,A))==t**n-z==diff(mul(x,B))
        fs={diff(mul(x,P)) for x in bank.values()}
        gs={diff(mul(x,B)) for x in bank.values()}
        assert len(fs)==len(bank) and (len(gs)==len(bank))==(t>2)
        print("t, words, distinct codes using three or one",t,len(bank),len(fs),len(gs))
        small=[x for s,x in bank.items() if len(s)<=5]
        for x,y in product(small,repeat=2):
            state=linear(x,y)
            assert (diff(state)==0)==(x==y)
            assert all(state)
            if t>2:
                v=lean(x,y)
                assert (diff(v)==0)==(x==y)
                assert v[3] or min(v[1:3])
            count+=1
    print("ordered pairs",count)
    assert diff(lean(I,pair(2)[0]))==0
    assert diff(linear(pair(2)[0],pair(3)[1]))==0
