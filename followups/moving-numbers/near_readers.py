"""Exact multiplicative drift of evaluation on a truncated coefficient packet."""
from fractions import Fraction as Q


def evaluate(a,t):
    v=Q(0)
    for c in a[::-1]:
        v=t*v+c
    return v


def multiply(a,b,feedback=0):
    m=len(a)
    assert len(b)==m
    out=[0]*m
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[(i+j)%m]+=x*y*(1 if i+j<m else feedback)
    return tuple(out)


def defect(a,b,t,feedback=0):
    return evaluate(a,t)*evaluate(b,t)-evaluate(multiply(a,b,feedback),t)


if __name__=="__main__":
    for m in (2,3,4,6,8,12):
        t=Q(1,4)
        e=(0,1)+(0,)*(m-2)
        top=(0,)*(m-1)+(1,)
        error=abs(defect(e,top,t))
        assert error==t**m
        full=(1,)*m
        worst=defect(full,full,t)
        assert worst==sum((m-i-1)*t**(m+i) for i in range(m-1))
        print("order, hidden reading, basis error, all-input upper",m,t,error,round(float(worst),10))
