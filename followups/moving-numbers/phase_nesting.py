"""Check the flow by a numerical derivative, then split the reading in two."""
from math import pi,sin,cos
from random import Random
from pair_contact import action, probe


if __name__=="__main__":
    rng=Random(236)
    for _ in range(500):
        u=rng.uniform(-4,4)
        v=rng.uniform(-6,6)
        x=rng.uniform(-.3,.3)
        h=1e-6
        a,b,c=action(u,v,x,"N")
        p,q,_=action(u,v,x+h,"N")
        r,s,_=action(u,v,x-h,"N")
        assert abs((p-r)/(2*h)+sin(pi*a))<1e-7
        assert abs((q-s)/(2*h)-b*pi*cos(pi*a))<1e-7
        assert abs(c-b*sin(pi*a))<1e-12
    u,v,d=action(.5,2.,.5,"D")
    tmp,out=probe([(1,u,v)],"N")
    _,x,y=tmp[0]
    u,v,e=action(x,y,-.5,"D")
    n=sum(m*t for m,x,t in out)
    assert abs(n-2.5)<1e-12 and abs(d-e)<1e-12
    assert abs(v-2)+abs(u-.5)<1e-12
    print("derivatives",500,"nested reading",round(n,7),"true",2,"restored",round(v,7))
