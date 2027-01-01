"""Travel-time intersections on an outgoing ray without solving the field equations."""
from fractions import Fraction as Q


def hit(x,c,f,g):
    value=Q(0)
    for a,b,u in f:
        for d,e,v in g:
            lo=max(Q(0),(d-x)/(c+1))
            hi=min(Q(1),(e-x)/(c+1))
            if c==1:
                if not a<=x<b:
                    continue
            else:
                s,t=sorted(((a-x)/(c-1),(b-x)/(c-1)))
                lo,hi=max(lo,s),min(hi,t)
            value+=2*u*v*max(0,hi-lo)
    return value


f=[(-1,Q(-1,2),1),(Q(-1,2),0,-1)]
g=[(0,Q(1,2),1),(Q(1,2),1,3)]
for c in [Q(1,2),Q(1),Q(3,2)]:
    v=[hit(Q(j,8),c,f,g) for j in range(-7,0)]
    if c==1:
        assert v==[2]*3+[-2]*4
    else:
        assert v!=[2]*3+[-2]*4
    print("receiver speed and seven samples",str(c),[str(x) for x in v])
for j in range(-32,0):
    assert hit(Q(j,32),Q(1),f,g)==hit(Q(j,32),Q(1),f,[(0,1,2)])
print("same total, same matched profile samples",32)
