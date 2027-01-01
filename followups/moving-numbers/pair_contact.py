"""Two reciprocal phase readings, including individual receiver lobes and recoil."""
from math import pi,atan2,sin,cos,cosh,sinh
from itertools import product
from driver_recoil import interact
from packet_shear import first


def action(u,v,q,mode):
    a=pi*u
    if mode=="D":
        return u,v+q*(sin(a)+a*cos(a)),u*sin(a)
    assert mode=="N"
    c=cosh(pi*q)
    s=sinh(pi*q)
    # Rotate to the new angle on the same interval between adjacent zeros.
    x=c*cos(a)+s
    y=sin(a)
    delta=atan2(y*cos(a)-x*sin(a),x*cos(a)+y*sin(a))
    return u+delta/pi,v*(c+s*cos(a)),v*sin(a)


def probe(src,mode):
    src=list(src)
    out=[]
    for m,x in ((.25,.25),(.5,-.25),(.25,.25)):
        y=0.
        for i,(n,u,v) in enumerate(src):
            u,v,g=action(u,v,m*x,mode)
            src[i]=n,u,v
            y+=n*g
        out.append((m,x,y))
    return src,out


def diff(n,d,t):
    # Shift an initially horizontal comparator up by N and shear by -D.
    comp=[(1.,t,0.)]
    a,comp=interact(n,comp,"vertical",1)
    b,comp=interact(d,comp,"shear",-1)
    value=first(comp)
    b,comp=interact(b,comp,"shear",1)
    a,comp=interact(a,comp,"vertical",-1)
    return value,first(comp)


if __name__=="__main__":
    nrun=0
    for b,s,t in product((-7.,-1.5,0.,2.25,7.),(-.33,-.18,0.,.25,.4),(-3.,0.,2.25)):
        # Two-point X=+/-1/2 is a simple exact reference at k=pi.
        src=[(.25,x+r,y+b*(x+r)) for x in (-.5,.5) for r,y in ((s,2.),(-s,-2.))]
        tmp,n=probe(src,"N")
        final,d=probe(tmp,"D")
        assert max(abs(v-z) for l,r in zip(src,final) for v,z in zip(l,r))<1e-11
        signal,res=diff(n,d,t)
        assert abs(signal-.5*cos(pi*s)*(b-t))<1e-11 and abs(res)<1e-11
        nrun+=1
    print("compared and uncomputed",nrun)
