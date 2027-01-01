"""Check masks, finite supports and neighboring cycles by interval enclosure."""
from math import pi,cos


if __name__=="__main__":
    # Each interval is represented by its midpoint. Both separations have derivative <= 3.
    n=32768
    radius=pi/n
    hits={}
    raw=[]
    for j in range(n):
        t=-pi+(2*j+1)*radius
        pos=cos(t)
        for cycle in range(-3,4):
            for offset,speed,name in ((.45,.21,"a"),(.75,.21,"b"),(1,2,"out")):
                q=t-2*pi*cycle
                if abs(pos-offset-speed*q)>.0375+3*radius:
                    continue
                if name!="out":
                    if pos+radius+.0125<=.025:
                        raw.append((cycle,name))
                        continue
                    assert pos-radius-.0125>=.075
                assert cycle==0
                key=name+("-" if name!="out" and t<0 else "+")
                hits.setdefault(key,[]).append(t)
    assert list(hits)==["a-","b-","out+","b+","a+"]
    prior=-pi
    for name,pts in hits.items():
        left=min(pts)-radius
        right=max(pts)+radius
        assert left>prior
        prior=right
        print(name,"band enclosed %.6f %.6f"%(left,right))
    assert set(raw)=={(1,"a"),(1,"b")}
    print("unwanted contacts on neighboring cycle",sorted(set(raw)))
