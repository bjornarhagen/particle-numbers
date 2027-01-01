"""Iterate the full equations in the frame of the known free rotations."""
import numpy as np
from full_front import read
from front_strip import margin


def integral(f,step,axis):
    x=np.swapaxes(f,axis,0)
    y=np.zeros_like(x)
    y[1:]=np.cumsum((x[:-1]+x[1:])*(step/2),axis=0)
    return np.swapaxes(y,axis,0)


def solve(values,w,smooth,n=48,m=8,skew=0.):
    L=len(values)
    d=15*np.pi/16
    z=np.arange(2*L*n+1)/n
    s=np.linspace(0,w,m+1)
    a=np.asarray(values)[None,:]
    b=skew*(abs(a)<1)
    t=np.clip(z[:,None]-2*np.arange(L),0,1)
    shape=16*t**2*(1-t)**2
    g=shape*(a+b*(2*t-1))
    gp=32*t*(1-t)*(1-2*t)*(a+b*(2*t-1))+2*b*shape
    angles=d*(a*(16*t**3/3-8*t**4+16*t**5/5)-b*(16/3)*t**3*(1-t)**3)
    cos=np.cos(angles)
    sin=np.sin(angles)

    def turn(x,inverse=False):
        y=x.copy()
        for i in (reversed(range(L)) if inverse else range(L)):
            c=cos[:,i]
            q=-sin[:,i] if inverse else sin[:,i]
            left,right=y[...,i],y[...,i+1]
            y[...,i],y[...,i+1]=c*left+q*right,-q*left+c*right
        return y

    def I(x):
        return integral(x,w/m,0)

    def J(x):
        return integral(x,1/n,1)

    f=64*s**2*(1-2*s)**2 if smooth else np.ones_like(s)
    H=f[-1]
    start=np.zeros((m+1,len(z),L+1))
    start[:,:,0]=(f/H)[:,None]
    free=turn(start)
    R=free.copy()
    S=np.zeros_like(R)
    U=np.zeros_like(R)
    for iteration in range(16):
        Q=R+S
        D=d*H**2*U[:,:,1:]*Q[:,:,:-1]
        residual=I(J(D))
        v=g+residual
        vt=gp+I(D)+J(D)
        C=U[:,:,1:]*vt
        F=np.zeros_like(R)
        F[:,:,1:]=-residual*R[:,:,:-1]-v*S[:,:,:-1]
        F[:,:,:-1]+=residual*R[:,:,1:]-v*S[:,:,1:]-C
        R1=turn(start+d*J(turn(F,True)))
        B=np.zeros_like(R)
        B[:,:,1:]=v*Q[:,:,:-1]
        B[:,:,:-1]+=v*(R-S)[:,:,1:]-C
        S1=d*I(B)
        B=-R
        B[:,:,:-1]-=2*d*U[:,:,1:]*v
        U1=I(B)
        delta=max(abs(R1-R).max(),abs(S1-S).max(),abs(U1-U).max())
        R,S,U=R1,S1,U1
        if delta<1e-14:
            break
    assert delta<1e-12
    P=R-S
    # At time L use z=2L-s. Interpolate only in the last free gap.
    assert n*w<=1 and m%2==0
    trace=P[:,-1]+(s*n)[:,None]*(P[:,-2]-P[:,-1])
    err=np.linalg.norm(trace-free[:,-1],axis=1).max()
    assert err<400*L*w
    band=trace[m//2:]
    avg=(band[:-1]+band[1:]).mean(axis=0)/2
    avg[0]=max(avg[0],0.)
    avg/=np.linalg.norm(avg)
    value=read(avg*(-1.)**np.arange(L+1))
    return value,err,np.max(abs(residual)),iteration+1


if __name__=="__main__":
    for smooth in (False,True):
        worst=0.
        for word in [(1,-1),(-.5,.5),(0,-.5),(1,-.5,-1),(.5,1,-.5,-1)]:
            L=len(word)
            w=float(margin(L,2,smooth)[0])
            for skew in (0,.125):
                for scale in (24,48):
                    result,err,change,it=solve(word,w,smooth,scale,scale//3,skew)
                    bias=abs((result-np.prod(word))*2**L)
                    assert bias<.25 and (change>0 or (word[0]==0 and skew==0))
                    worst=max(worst,bias)
        print("smooth",smooth,"max integer error %.7g"%worst)
    for n in (24,48,96,192):
        value,err,change,count=solve((.5,-.5),.0005,False,n,n//3,.125)
        print(n,"value %.10f deviation %.7g sender change %.7g iterations %d"%(value,err,change,count))
