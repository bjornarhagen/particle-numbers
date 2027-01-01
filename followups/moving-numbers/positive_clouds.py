"""Independent distribution calculations for a skew centered seed."""
from fractions import Fraction as Q
from math import log1p, exp
from matching_pairs import terms


def moment(j,D,p):
    # j tilted steps among D. Seed -1, 0, 1/2, 1 with mean zero.
    prob={-2:Q(2,7),0:Q(2,7),1:Q(2,7),2:Q(1,7)}
    dist={(0,0):Q(1)}
    for i in range(D):
        nxt={}
        for (u,v),w in dist.items():
            for x,h in prob.items():
                key=u+x,v+x*int(i<j)
                nxt[key]=nxt.get(key,0)+h*w
        dist=nxt
    out={}
    for (u,v),w in dist.items():
        out[u]=out.get(u,0)+w*v**p
    return out


if __name__=="__main__":
    for n,k in ((2,2),(3,2),(3,3),(4,3)):
        w,c=terms(n,k)
        D=n+k-1
        for p in range(2*k):
            rows={j:moment(j,D,p) for j in w}
            gap=max(abs(sum(v*rows[j][u] for j,v in w.items())) for u in rows[0])
            assert (gap!=0)==(p==2*k-1)
        a=sum(abs(w[j]/c) for j in w if j>=n)
        b=log1p(.4/float(a))/(k-1)
        assert float(a)*(exp((k-1)*b)-1)<.5
        print("n, k, first difference, safe slope",n,k,2*k-1,round(b,7))
