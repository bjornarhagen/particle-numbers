"""Use identity increments to estimate the rate scale and independent extra factors."""
from fractions import Fraction as F
from itertools import product
from outcome_clock import jet
from one_view import weight


def read(x,time,s,t):
    return (weight(x),-jet(x,1,s,time,t),jet(x,2,s,time,t))


def decode(first,second,third,extra):
    w=first[0]
    assert (second[0],third[0])==(w+1,w+2)
    scale=third[1]-2*second[1]+first[1]
    def normalize(rec):
        d=rec[1]/scale
        return d,d*d-rec[2]/scale**2
    d,q=normalize(first)
    e,q1=normalize(second)
    n=e-d
    h,l=w-n,2*n-w
    r=q1-q
    g=q/r
    p=(d-l*(l-1)/2)/h-l
    s=(g-w+1+p)/(h-1)
    offset=int(g+4+2*s==0)
    _,q2=normalize(extra(offset))
    r2=q2/(g+4+2*s+offset)
    t=(r2-r-2*h-1)/(h+1)
    a=p/s if s else None
    # r belongs to the first, balanced preparation.
    bc=(r-h*(h-1)/2)/t-(h-1) if t else None
    return scale,s,t,l,h-2,a,bc,offset


def run(x,k,s,t):
    i,a,b,c=x
    def get(j,p=1):
        return read((i+j,a,b+p,c+p),k,s,t)
    return decode(get(0),get(1),get(2),lambda j:get(j,2))


if __name__=="__main__":
    cases=offsets=0
    for s,t in product((F(-1,2),0,1,4),repeat=2):
        for x in product(range(3),repeat=4):
            i,a,b,c=x
            k=F(3,7)
            *v,j=run(x,k,s,t)
            assert tuple(v)==(k,s,t,i+a,b+c,a if s else None,b*c if t else None)
            cases+=1
            offsets+=j
    print("rate and packet reconstructions, shifted fourth choices",cases,offsets)
    x=(0,13,0,0)
    print("cancelled control",run(x,F(1),2,1))
