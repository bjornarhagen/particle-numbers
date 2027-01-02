"""All particles choose a fair persistent heading. Only matched survivors may keep it."""
from functools import lru_cache
from fractions import Fraction as F
from itertools import product,combinations_with_replacement
from blind_comparison import BINARY
from ring_packet import diff,signals,counts,baseline


@lru_cache(None)
def reaction(x,u,y,v,retain):
    # Delayed sampling: direction zero means the particle has never hopped.
    result={}
    for a,b in ((x,y),(y,x)):
        kinds=tuple(j for j,m in enumerate(BINARY[a][b]) for _ in range(m))
        fresh=tuple((w,0) for w in kinds)
        inherited=[(j,d) for j,d in ((x,u),(y,v)) if j in kinds]
        if not inherited:
            inherited=[(-1,0)]
        for j,d in inherited:
            kept=tuple((w,d if w==j else 0) for w in kinds)
            for t,p in ((kept,retain),(fresh,1-retain)):
                if p:
                    result[t]=result.get(t,0)+(2//len(inherited))*p
    assert sum(result.values())==4
    return tuple(result.items())


def transitions(s,n,retain=1):
    for i,(x,p,d) in enumerate(s):
        for b in ((-1,1) if d==0 else (d,)):
            moved=s[:i]+s[i+1:]+((x,(p+b)%n,b),)
            yield tuple(sorted(moved)),2 if d==0 else 4,0
        for h,(y,q,e) in enumerate(s[:i]):
            if p!=q:
                continue
            rest=s[:h]+s[h+1:i]+s[i+1:]
            for z,rate in reaction(x,d,y,e,retain):
                out=rest+tuple((t,p,u) for t,u in z)
                yield tuple(sorted(out)),rate,int(min(x,y)<2)


def spatial(n,retain=1):
    @lru_cache(None)
    def row(s,r):
        if r==0:
            return (1,)
        if r==1:
            loss=4*sum(p==q and min(x,y)<2 for i,(x,p,d) in enumerate(s)
                       for y,q,e in s[:i])
            return (-loss,loss)
        out=[0]*(r+1)
        diag=0
        for t,v,z in transitions(s,n,retain):
            diag+=v
            for j,m in enumerate(row(t,r-1)):
                out[j+z]+=v*m
        for j,m in enumerate(row(s,r-1)):
            out[j]-=diag*m
        return tuple(out)

    def read(w,r):
        kinds=["IABC".index(t) for t in w]
        out=[0]*(r+1)
        for pos in product(range(n),repeat=len(w)-1):
            s=tuple(sorted((x,p,0) for x,p in zip(kinds,(0,)+pos)))
            for j,m in enumerate(row(s,r)):
                out[j]+=m
        return tuple(F(x,4**r*n**(len(w)-1)) for x in out)
    read.clear=row.cache_clear
    return read


if __name__=="__main__":
    for keep in (0,1):
        read=spatial(5,keep)
        for w in ("BC","IBC","ABC","IAA","AAA","IAB","AAB","ABB","BBC"):
            a,b=signals(diff(read(w,5),read(baseline(w),5)))
            if not keep:
                assert not (a or b)
            print("retain, packet, scaled survival and mean-minus-survival",keep,w,25*a,25*b)
        read.clear()
