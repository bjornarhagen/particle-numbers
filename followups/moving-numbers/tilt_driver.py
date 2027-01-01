"""Integrate the nonlinear reading of the second input, then use it as a shear."""
from math import sin,cos,pi
from itertools import product
from packet_shear import first
from driver_recoil import interact
from shear_readers import kernel, pulse


def derivative(u,k):
    x=k*u
    if abs(x)<.001:
        return k*k*(.5-x*x/8+x**4/144-x**6/5760)
    return (k*sin(x)-kernel(u,k))/u


def run(u,v,y,m,r,k,n):
    # r is the signed horizontal mass moment of one output lobe.
    def rhs(z):
        a,b,_=z
        return -r*kernel(a,k),r*b*derivative(a,k),m*b*kernel(a,k)

    def step(z,d,c):
        return tuple(a+b*c/n for a,b in zip(z,d))

    z=u,v,y
    for _ in range(n):
        a=rhs(z)
        b=rhs(step(z,a,.5))
        c=rhs(step(z,b,.5))
        d=rhs(step(z,c,1))
        z=step(z,[(p+2*q+2*r+s)/6 for p,q,r,s in zip(a,b,c,d)],1)
    return z


def emit(a,b,n,k=pi):
    work=[(m,a+t,v+b*(a+t)) for m,t,v in pulse(.5)]
    start=list(work)
    receiver=[(.25,.4,.1),(.25,-.2,-.1),(.5,-.1,0.)]
    for j,(w,x,y) in enumerate(receiver):
        for i,(m,u,v) in enumerate(work):
            u,v,y=run(u,v,y,m,w*x,k,n)
            work[i]=m,u,v
        receiver[j]=w,x,y
    err=max(abs(t-s) for z0,z1 in zip(start,work) for t,s in zip(z0,z1))
    return first(start),receiver,err


if __name__=="__main__":
    for n in (4,8,16,32,64):
        errors=[]
        for a,b in ((0,7),(.5,7),(-.5,-2),(2,3),(-1.125,0),(1.75,-4)):
            p,r,err=emit(a,b,n)
            _,target=interact(r,[(1.,2.,0.)],"shear",1)
            errors.append(max(abs(p-a*b),abs(first(r)-b),err,abs(first(target)-2*b)))
        print(n,"worst error %.6g"%max(errors))
    assert max(errors)<1e-8
    p,r,err=emit(0,7,64)
    _,target=interact(r,[(1.,2.,0.)],"shear",1)
    print("product, carried b, later result",p,round(first(r),7),round(first(target),7))
