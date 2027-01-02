"""Expand killed motion and actual joins. No forced order, direction or stack partition."""
from fractions import Fraction as F
from itertools import combinations
from collections import defaultdict
from ring_interval_words import fixture, predict


def direct(T,p,inputs,blocks,d,extra=0,alpha=1,kappa=1):
    stacks = [inputs]+blocks
    initial = [(2*j,i,0) for j,row in enumerate(stacks) for i in row]
    initial.append((2*len(blocks)+d,0,0))
    orders = [0]*(len(inputs)-1)
    for block in blocks:
        orders += [2]+[0]*(len(block)-1)
    orders.append(d+extra)
    weights = {tuple(sorted(initial)):F(1)}
    remaining = sum(orders)
    for k in orders:
        for hop in [True]*k+[False]:
            remaining -= hop
            out = defaultdict(F)
            for s,w in weights.items():
                def add(t,w):
                    if not w:
                        return
                    v = tuple(sorted(t))
                    if v[-1][0]-v[0][0]<=remaining:
                        out[v] += w
                pairs = [(i,j) for i,j in combinations(range(len(s)),2) if s[i][0]==s[j][0]]
                if hop:
                    add(s,-(alpha*len(s)+kappa*len(pairs))*w)
                    for i,(x,a,h) in enumerate(s):
                        signs = (h,) if h else (-1,1)
                        for u in signs:
                            add(s[:i]+s[i+1:]+((x+u,a,u),),alpha*w/len(signs))
                else:
                    for i,j in pairs:
                        x,a,h = s[i]
                        _,b,g = s[j]
                        r = s[:i]+s[i+1:j]+s[j+1:]
                        for z,q in enumerate(T[a][b]):
                            if not q:
                                continue
                            signs = [u for i0,u in ((a,h),(b,g)) if i0==z]
                            take = p if signs else 0
                            add(r+((x,z,0),),kappa*w*q*(1-take))
                            for u in signs:
                                add(r+((x,z,u),),kappa*w*q*take/len(signs))
            weights = out
    return sum(weights.values())


if __name__=="__main__":
    t,p = fixture(),F(2,3)
    cases = [
        ((1,),[(2,)]), ((1,2),[(0,)]), ((1,),[(1,2)]),
        ((1,2),[(1,2),(1,)]), ((1,0,2),[(1,),(2,)]),
        ((0,),[(1,),(2,0)]), ((1,),[(1,2),(2,0)]),
    ]
    checks = 0
    for u,w in cases:
        for a,b in ((1,1),(2,3)):
            d = 2*len(w)+1
            for gap,e in [(d,0),(d+1,0)]+([(d,1)] if len(w[-1])==1 else []):
                v = direct(t,p,u,w,gap,e,a,b)
                target = predict(t,p,u,w,gap,e,a,b)
                assert v==target,(u,w,gap,e,v,target)
                checks += 1
    for u,w in [((1,2,1),[(1,2),(1,)]),((1,),[(1,2),(2,0),(1,)])]:
        d = 2*len(w)+1
        for e in (0,1):
            for keep in (F(0),F(1)):
                assert direct(t,keep,u,w,d,e)==predict(t,keep,u,w,d,e)
                checks += 1
    print(checks,"joint density derivatives matched by direct expansion")
