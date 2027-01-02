"""Certify both sides of the first overlap using exact interval arithmetic."""
from fractions import Fraction as F
from ring_mixture import feature, chord, imitate
from ring_cubic import cut, value,curve


def positive(c,depth=0):
    if min(c)>0:
        return 1
    assert c[0]>0 and c[-1]>0 and depth<36
    return sum(positive(part,depth+1) for part in cut(c,F(1,2)))


def lower(q,r):
    k=chord(q,r)
    x,y=(cut(feature(t,q,k),r)[0] for t in (0,1))
    assert max(y)==y[0]==y[-1]
    return k,positive(tuple(z-y[0] for z in x))


def witness(q,r):
    k=chord(q,r)
    f=feature(0,q,k)
    df=tuple(b-a for a,b in zip(f,f[1:]))
    lo,hi=F(0),r
    assert value(df,lo)<0<value(df,hi)
    for _ in range(30):
        mid=(lo+hi)/2
        if value(df,mid)>0:
            hi=mid
        else:
            lo=mid
    # Exact equality of probability vectors is the certificate.
    e=(lo+hi)/2
    return e,imitate(q,r,e)


LIMITS=((F(1),481064287517),(F(1,2),605274858615))

if __name__=="__main__":
    for q,t in LIMITS:
        lo,hi=F(t,10**12),F(t+1,10**12)
        k,count=lower(q,lo)
        e,w=witness(q,hi)
        print(q,"nonoverlap through",lo,"pieces",count,"overlap by",hi)
        print("I error",round(float(e),10),"A weights",*[float(x) for x in w])
        assert min(w)>0
