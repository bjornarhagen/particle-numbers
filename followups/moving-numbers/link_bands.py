"""Independent band enclosure and straight-line identity."""
from math import pi,cos


if __name__=="__main__":
    n=65536
    step=8/n
    hits={}
    for j in range(n):
        t=-5+(j+.5)*step
        x=cos(t)
        for role,c in enumerate((.88,.94,1.)):
            if abs(x-.5*t-c)>1.5/160+.75*step: continue
            lo=x-step/2-.5/160
            hi=x+step/2+.5/160
            off,on=(.025,.075) if role<2 else (.8,.9)
            if hi<=off: continue
            assert lo>=on
            hits.setdefault((role,t<-pi/6),[]).append(t)
    assert list(hits)==[(0,True),(1,True),(2,False),(1,False),(0,False)]
    prior=-5.
    for key,v in hits.items():
        assert v[0]-step>prior
        prior=v[-1]
        print(key,round(min(v)-step,5),round(max(v)+step,5))
    x=0.
    for j in range(10):
        length=160 if j else 40
        y=x+length+4*pi*40-.88*160
        for t in (-10,0,37,125):
            assert abs(x+length+2*t-y-160*(.88+.5*(t/40-2*pi)))<1e-10
        x=y
    print("linked centers",10)
