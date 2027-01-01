"""Smallest common positive letter weight with full order recovery under all constraints."""
from itertools import product
from three_readings import check, coords, det
from whole_word import packet, decode


def six_table():
    E=tuple(tuple(int(i==j) for i in range(4)) for j in range(4))
    I,A,B,C=E
    return (E,(A,(3,2,1,1),(3,3,0,1),(0,0,5,4)),
            (B,(3,0,3,1),(3,1,2,1),(0,5,0,4)),
            (C,(0,3,2,4),(0,2,3,4),(15,10,10,6)))


SIX=six_table()
WEIGHTS=((1,6,6,15),(1,-1,-1,1),(1,2,2,-5),(0,1,-1,0))


def candidates(W):
    # Necessary quotient conditions. X denotes A and B, Y denotes C.
    for p,q in product(range(-W+1,W),repeat=2):
        if p*q==0 or abs(p)==abs(q):
            continue
        for n in range(abs(p)+abs(q),W):
            d=W+p+q-n
            if d<0:
                continue
            for m in range(W*(W-n)):
                ra=d*m+W*p*q
                rb=d*n-W*(p+q)-p*q-m
                if min(ra,rb)<0:
                    continue
                yield (p,q,n,m,d),max(abs(z*z-n*z-m) for z in (p,q))<=rb


if __name__=="__main__":
    check(SIX,WEIGHTS)
    print("determinant",det(WEIGHTS))
    for w in range(1,7):
        tests=list(candidates(w))
        print("W, necessary tuples, after last test",w,len(tests),sum(ok for _,ok in tests))
        assert (w>=6)==any(ok for _,ok in tests)
    I,A,B,C=SIX[0]
    words={"":I}
    for n in range(1,13):
        words={s+y:packet(SIX,x,z) for s,x in words.items() for y,z in zip("AB",(A,B))}
        for s,x in words.items():
            w,u,v,h=coords(WEIGHTS,x)
            assert (w,u,v)==(6**n,(-1)**n,2**n)
            assert 21*sum(x)==3*w+7*v+11*u
            assert decode(h,n)==s
    print("12-letter states, particles, value",len(words),sum(x),w)
