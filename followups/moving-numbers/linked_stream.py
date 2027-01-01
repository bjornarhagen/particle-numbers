"""Inspect all possible downstream crossing centers and the output-mask fault."""
from math import pi,cos,sin
from itertools import product
from packet_shear import first, blank, express
from driver_recoil import interact


def order(mask=True):
    events=[]
    for role,c in enumerate((.88,.94,1.)):
        f=lambda t:cos(t)-.5*t-c
        cuts=(-5.,-5*pi/6,-pi/6,2.)
        # First minimum actually occurs at -5pi/6.
        for lo,hi in zip(cuts,cuts[1:]):
            if f(lo)*f(hi)>=0:
                continue
            for _ in range(55):
                t=(lo+hi)/2
                if f(t)*f(lo)>0:
                    lo=t
                else:
                    hi=t
            if role<2 and cos(t)<.025: continue
            if role==2 and mask and cos(t)<.8: continue
            s=(1 if -sin(t)>.5 else -1)*(1 if role<2 else -1)
            events.append((t,role,s))
    return sorted(events)


def station(a,b,events):
    state=[a,b,blank(),blank()]
    old=state[:3]
    for t,r,s in events:
        i,j,mode=[(0,2,"horizontal"),(1,2,"shear"),(2,3,"vertical")][r]
        state[i],state[j]=interact(state[i],state[j],mode,s)
    assert state[:3]==old
    return state[3]


if __name__=="__main__":
    for mask in (True,False):
        events=order(mask)
        print(mask,[(round(t,4),k,s) for t,k,s in events])
        n=0
        for a,b,c in product(range(-2,3),repeat=3):
            link=station(express(a,1),express(b,-1),order())
            out=station(link,express(c,2),events)
            assert first(out)==(a*b*c if mask else 0)
            n+=1
        print("chained tests",n)
