"""Separate enumeration of contact, hop, matched contact, retained hop, loss."""
from fractions import Fraction as F
from itertools import combinations,combinations_with_replacement,product
from blind_comparison import BINARY
from ring_packet import counts,baseline,diff
from ring_memory import formula


def births(x,y):
    return [z for z,m in enumerate(BINARY[x][y]) for _ in range(m)]


def history(w,n):
    # Divide out the hop and contact rate powers. Coordinates are integers.
    kinds=["IABC".index(t) for t in w]
    answer=[F(0),F(0)]
    for j,k in combinations(range(len(w)),2):
        r,s=kinds[j],kinds[k]
        initial=[([r,s],0,-2),(births(r,s),int(min(r,s)<2),1),
                 (births(s,r),int(min(r,s)<2),1)]
        others=[t for h,t in enumerate(kinds) if h not in (j,k)]
        for first,lost,sign in initial:
            for places in product(range(n),repeat=len(others)):
                state=[(t,0) for t in first]+list(zip(others,places))
                for i,(x,p) in enumerate(state):
                    for d in (-1,1):
                        q=(p+d)%n
                        for h,(y,b) in enumerate(state):
                            if i==h or b!=q:
                                continue
                            other=[t for g,t in enumerate(state) if g not in (i,h)]
                            for out in (births(x,y),births(y,x)):
                                if x not in out:
                                    continue
                                # The moving particle is the one retained with probability
                                # 1/(1+[x=y]). Extra newborns at q are not at q±1.
                                group=int(lost or min(x,y)<2)
                                for z,u in other:
                                    if min(x,z)<2:
                                        change=int((q+d)%n==u)-int((q-d)%n==u)
                                        answer[group]-=F(sign*change,16*(1+(x==y)))
    return tuple(v/n**(len(w)-1) for v in answer)


checks=0
for n in (3,5):
    for s in combinations_with_replacement("IABC",3):
        w="".join(s)
        test=diff(history(w,n),history(baseline(w),n))
        assert tuple(t*n*n for t in test)==formula(*counts(w)),(w,n,test,formula(*counts(w)))
        checks+=1
for w in ("AABC","IABC","ABBC","IIAA"):
    assert tuple(t*9 for t in diff(history(w,3),history(baseline(w),3)))==formula(*counts(w))
    checks+=1
print("reduced history checks",checks)
