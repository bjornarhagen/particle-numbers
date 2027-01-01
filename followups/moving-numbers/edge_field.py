"""Symmetric drift and source split for the full reciprocal string on a padded line."""
import numpy as np
from edge_pair import front, decode


def solve(n,skew,delay=0):
    dt=1/n
    x=(np.arange(-4*n,6*n)+.5)*dt
    u,p,q=np.zeros((3,3,len(x)))
    v,d,w=np.zeros((3,2,len(x)))  # displacements, time and space derivatives
    eps=.5
    s=-x-delay
    p[0]=(s>0)*(s<.25)*1.-(s>.25)*(s<.5)
    q[0]=p[0]
    u[0]=np.minimum(0,np.maximum(-s,s-.5))
    for i,amplitude in enumerate((15/32,-5/8)):
        t=np.clip(x-2*i,0,1)
        shape=16*t*t*(1-t)**2
        h=amplitude+skew*(2*t-1)
        v[i]=shape*h
        d[i]=w[i]=32*t*(1-t)*(1-2*t)*h+2*skew*shape

    def energy():
        return sum(np.sum(a*a) for a in (p,q,d,w))/(2*n)

    def source():
        # The two triples (q_i,p_{i+1},d_i) evolve independently for fixed u,v.
        r=np.hypot(v,u[1:])
        theta=r*eps*dt/2
        a=(eps*dt/2)*np.sinc(theta/np.pi)
        b=(eps*dt/2)**2/2*np.sinc(theta/(2*np.pi))**2
        speed=v*p[1:]-u[1:]*d
        impulse=a*q[:-1]+b*speed
        q[:-1]+=a*speed-b*r*r*q[:-1]
        p[1:]-=v*impulse
        d[:]+=u[1:]*impulse

    def drift(f,g):
        # f_t=g_x and g_t=f_x
        pos=np.roll(f-g,1,axis=1)
        neg=np.roll(f+g,-1,axis=1)
        f[:]=(pos+neg)/2
        g[:]=(neg-pos)/2

    initial=energy()
    for _ in range(2*n):
        source()
        u-=dt/2*p
        v+=dt/2*d
        q*=-1
        drift(p,q)
        q*=-1
        drift(d,w)
        u-=dt/2*p
        v+=dt/2*d
        source()
    assert abs(initial-energy())<1e-12
    assert all(np.max(abs(a[:,[0,-1]]))==0 for a in (p,q,d,w))
    near=np.searchsorted(x,2-delay)-1
    target=front(.25,-1/3)
    assert np.max(abs(p[:,near+1]))<1e-14
    if delay:
        assert p[2,np.searchsorted(x,2)-1]==0
    t=np.clip(x+2,0,1)
    free=16*t*t*(1-t)**2*(15/32+skew*(2*t-1))
    return max(abs(p[:,near]-target)),decode(*p[1:,near]),np.max(abs(v[0]-free))


if __name__=="__main__":
    for skew in (0,.25):
        for n in (32,64,128,256):
            err,value,diff=solve(n,skew)
            print("skew %g, n %d, error %.6g, product %.9g, field change %.6g"%(skew,n,err,value,diff))
        assert err<1e-5 and abs(value+1/12)<1e-5 and diff>1e-5
    print("delayed by 1/8, actual trace estimate",solve(64,.25,.125)[1])
