"""The same local measurement for two operations and a delivery check."""
from itertools import product
from random import Random
from polynomial import observe


def marked(a,d):
    if a is None:
        return []
    assert len(a)<=d+1
    return list(a)+[0]*(2*d+1-len(a))+[1]


def bands(a,b,d,capacity,shift=0):
    marker=2*d+1
    _,w=observe(marked(a,d),marked(b,d),marker,capacity+1,offset=shift)
    return w[marker:marker+d+1], w[:marker], w[2*marker]


def evaluate(a,z):
    q=0
    for c in reversed(a):
        q=q*z+c
    return q


def digits(k):
    # Base -2. Given an ordinary integer, prepare the binary input.
    u=[]
    while k:
        u.append(k%2)
        k=(k-u[-1])//(-2)
    return u or [0]


def readings(result,z):
    add,mul,receipt=result
    if receipt!=1:
        return None
    return evaluate(add,z),evaluate(mul,z)


def main():
    for a,b in [([0],[1,1,1]),([2,1],[1,1,1]),([2],[1,1,1]),([0,1,1],[1,1,1]),([0],[1,1]),(None,[1,1])]:
        out=bands(a,b,2,3)
        print(a,b,"bands",out,"at -2",readings(out,-2),"at +1",readings(out,1))
    words=list(product(range(3),repeat=3))
    classes={}
    for a,b in product(words,repeat=2):
        v=bands(a,b,2,6)
        assert v[2]==1
        for z in (-2,-1,1,2):
            x,y=evaluate(a,z),evaluate(b,z)
            got=readings(v,z)
            assert got==(x+y,x*y)
            key=(z,x,y)
            assert got==classes.setdefault(key,got)
    print("pairs",len(words)**2,"distinct (base, x, y)",len(classes))
    for a,b in [(None,None),(None,[0]),([0],None),(None,[1,2,0])]:
        assert readings(bands(a,b,2,6),-2) is None
    assert readings(bands([0],[0],2,6),-2)==(0,0)
    print("two zeros distinct from missing packets")
    rng=Random(10119)
    pairs=[(-23,14),(-1,-1),(0,-4),(16,-9),(103,-79)]
    pairs.extend((rng.randint(-80,80),rng.randint(-80,80)) for _ in range(16))
    for x,y in pairs:
        a,b=digits(x),digits(y)
        out=bands(a,b,9,10)
        assert readings(out,-2)==(x+y,x*y)
    print("signed examples",len(pairs),"including",pairs[0],readings(bands(digits(-23),digits(14),9,10),-2))
    for shift in (-1,1,2):
        print("shift",shift,"bands",bands([2],[1,1,1],2,3,shift))


if __name__=="__main__":
    main()
