"""Coupled strings, split into transport, rotations, and displacement updates."""
import numpy as np


def phi(z):
    y=np.clip(z,0,1)
    return 16*y*y*(1-y)**2


def solve(n,e,amps,skew=0,timing=None,pad=2):
    L=len(amps)-1
    assert L>=1 and 0<e and max(map(abs,amps))<=1
    x=np.arange(-(L+pad)*n,(3*L+pad)*n+1)/n
    dx=1/n
    starts=np.array(timing if timing is not None else [2*i for i in range(L)])
    y=x[None,:]-starts[:,None]
    f=amps[0]*phi(-x)*(1+skew*(2*x+1))/(1+abs(skew))
    v=np.array(amps[1:])[:,None]*phi(y)
    a=(np.roll(v,-1,axis=1)-np.roll(v,1,axis=1))*(n/2)
    b=-a.copy()
    p=np.zeros((L+1,len(x)))
    p[0]=f
    q=p.copy()
    u=np.zeros_like(v)
    def energy():
        return dx*sum(np.sum(field*field) for field in (p,q,a,b))/2
    initial=energy()
    # q[i-1], p[i], a[i-1] rotate at frozen u and v.
    def rotate(h):
        rho=np.hypot(v,u)
        angle=e*h*rho
        d=np.ones_like(rho)
        safe=rho>0
        d[safe]=np.sin(angle[safe])/rho[safe]
        d[~safe]=e*h
        c=-2*(np.sin(angle/2)/np.where(safe,rho,1))**2
        z=v*p[1:]-u*a
        r=d*q[:-1]-c*z
        q[:-1]+=c*rho**2*q[:-1]+d*z
        p[1:]-=v*r
        a[:]+=u*r
    def transport(y,z):
        right=np.roll(y+z,1,axis=1)
        left=np.roll(y-z,-1,axis=1)
        return (right+left)*0.5,(right-left)*0.5
    for i in range(n*L):
        rotate(dx/2)
        u-=dx/2*p[1:]
        v+=dx/2*a
        p,q=transport(p,q)
        a,b=transport(a,b)
        u-=dx/2*p[1:]
        v+=dx/2*a
        rotate(dx/2)
    change=abs(energy()-initial)
    assert change<1e-9
    take=(x>=L-1)&(x<=L)
    expect=f[(x>=-1)&(x<=0)]*np.prod(amps[1:])*(8/15)**L
    velocity=p[-1,take]*(-4/e)**L
    right=(p[-1,take]+q[-1,take])*0.5*(-4/e)**L
    return (float(np.max(np.abs(velocity-expect))),
            float(np.max(np.abs(right-expect))),
            float(dx*sum(velocity)*(15/8)**(L+1)),float(change))


def main():
    for L in (1,2,3):
        for n in (32,64,128):
            res=solve(n,1/16,[1]*(L+1))
            print("stages, mesh, max errors, normalized integral, energy drift",
                  L,n,*(f"{x:.7f}" for x in res))
            if n==128:
                assert res[0]<0.01 and abs(res[2]-1)<0.01
    for e in (1/2,1/4,1/8,1/16):
        print("coupling",e,"signed",*(f"{x:.7f}" for x in solve(128,e,[1,-1,1])))
    print("gates reversed",*(f"{x:.7f}" for x in solve(128,1/16,[1,1,1],timing=[2,0])))
    for skew in (1,-1):
        print("altered profile",skew,*(f"{x:.7f}" for x in solve(128,1/16,[1,1,1],skew)))


if __name__=="__main__":
    main()
