"""Exact damped oscillations under a changing bath, law and detector."""
from fractions import Fraction as Q
from mixing_reader import act, example
from blind_tables import basis


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def damping(T,b,w):
    rows=[]
    for v,m in zip(basis(3),w):
        row=[Q(c*t,m*dot(w,b)) for c,t in zip(act(T,b,v),w)]
        assert min(row)>=0 and sum(row)==1
        rows.append(row)
    return max(sum(abs(x-y) for x,y in zip(u,v))/2 for u in rows for v in rows)


if __name__=="__main__":
    I,A,B=basis(3)
    w=(1,1,2)
    x,r=B,I
    damp=Q(1)
    for k in range(1,13):
        T=example((1,1,1) if k%2 else (2,2,0))
        b=(1,k%3+2,2)
        c=(2,1,k%4+1)
        x,r=act(T,b,x),act(T,b,r)
        damp*=damping(T,b,w)
        observed=Q(dot(x,c),dot(r,c))
        ratios=[Q(a,t) for a,t in zip(c,w)]
        bound=2*damp*(max(ratios)/min(ratios)-1)
        err=abs(observed-2)
        assert err<=bound
        if k in (1,2,4,8,12):
            print("step, error, certificate",k,float(err),float(bound))
