"""A relative origin shift defeats joint local tests. All polynomial steps are exact."""
from math import comb
from fractions import Fraction as Q
from near_readers import evaluate, defect
from split_readers import basis


def shifted(a,b,s):
    # Reduce modulo (e-s)^m - (e-s), in descending order.
    m=len(a)
    p=[comb(m,j)*(-s)**(m-j) for j in range(m+1)]
    p[0]+=s
    p[1]-=1
    r=[0]*(2*m-1)
    for j,x in enumerate(a):
        for k,y in enumerate(b):
            r[j+k]+=x*y
    while len(r)>m:
        v=r.pop()
        for i in range(m):
            r[len(r)-m+i]-=v*p[i]
    return tuple(r)


if __name__=="__main__":
    for s in (Q(1,10),Q(-1,10),Q(1,1000)):
        t=s*(s+1)/(2*s+1)
        e=(0,1)
        b=shifted(e,e,s)
        assert b==(-s*(1+s),1+2*s)
        assert evaluate(b,t)==0
        assert abs(defect(e,e,t))==t*t
        print("shift, candidate, common defect",s,t,t*t)
    for m,s in ((3,Q(1,100)),(6,Q(1,100)),(12,Q(1,4))):
        E=basis(m)
        changes=0
        for a in E:
            for b in E:
                z=shifted(a,b,s)
                assert evaluate(z,s)==evaluate(a,s)*evaluate(b,s)
                changes+=int(z[0]!=a[0]*b[0])
        upper=sum((m-j-1)*s**(m+j) for j in range(m-1))
        print("m, s, changed constant entries, A defect bound",m,s,changes,"%.8g"%float(upper))
