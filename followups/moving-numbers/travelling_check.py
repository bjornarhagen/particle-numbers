"""Independent two-stage transport solver. Both waves change during each step."""
import numpy as np


def run(n,e,sign):
    h=1/n
    x=np.arange(-20*n,22*n)/n
    def der(y):
        return (np.roll(y,-1)-np.roll(y,1))*(n/2)
    def bump(y):
        a=np.clip(y,0,1)
        return 16*a*a*(1-a)**2
    f=bump(-x)
    g=sign*bump(x)
    b=bump(x-2)
    empty=np.zeros_like(x)
    state=np.array([f,f,g,der(g),-der(g),empty,empty,empty,
                    b,der(b),-der(b),empty,empty,empty])
    def rhs(st):
        q,p,v,a,c,w,r,j,z,d,m,y,l,i=st
        return np.array([
            -der(p)-e*(a*w-v*j),-der(q),a,-der(c)+e*w*q,-der(a),
            -j,-der(j)-e*(d*y-z*i),-der(r)-e*v*q,
            d,-der(m)+e*y*r,-der(d),-i,-der(i),-der(l)-e*z*r])
    def E(st):
        return 0.5*h*np.sum(st[[0,1,3,4,6,7,9,10,12,13]]**2)
    start=E(state)
    dt=h/2
    for _ in range(4*n):
        a=rhs(state)
        b1=rhs(state+a*dt/2)
        c=rhs(state+b1*dt/2)
        d=rhs(state+c*dt)
        state+=dt*(a+2*b1+2*c+d)/6
    mask=(x>=1)&(x<=2)
    scaled=state[-1,mask]*(4/e)**2
    target=sign*bump(2-x[mask])*(8/15)**2
    assert abs(E(state)-start)<0.005
    err=np.max(np.abs(scaled-target))
    val=h*np.sum(scaled)*(15/8)**3
    return float(err),float(val),float(abs(E(state)-start))


for sign in (1,-1):
    for n in (32,64,128):
        err,v,drift=run(n,1/16,sign)
        print("RK4 sign, mesh, max error, normalized integral, energy error",sign,n,
              f"{err:.7f}",f"{v:.7f}",f"{drift:.8f}")
        if n==128:
            assert err<0.005 and abs(v-sign)<0.005
