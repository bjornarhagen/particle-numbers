"""Independent evaluation of the margins and moments on the error grid."""
from fractions import Fraction as F
from ring_jitter import jitter
from ring_scores import cases,check
from ring_cubic import responses

tests=0
for rate,cap,settings in cases:
    q,cap=F(rate),F(cap)
    for j,setting in enumerate(settings):
        c,t=map(F,setting.split())
        lo,hi=(F(0),cap) if len(settings)==1 else [(F(0),F(3,8)),(F(3,8),cap)][j]
        d,v=check([responses(a,q) for a in (0,1)],c,t,cap,lo,hi)
        for a in (0,1):
            for k in range(21):
                e=lo+(hi-lo)*k/20 if a else cap*k/20
                p=jitter(a,q,e)
                for m,target in ((1,d),(2,v)):
                    val=sum(r*((-1)**a*(x-t))**m for x,r in zip((c,0,1),p))
                    assert val>=target if m==1 else val<=target
                tests+=1
print("literal moment pairs",tests)
