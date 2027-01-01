"""Resolve the internal density itself by unitary periodic shifts on odd grids."""
import numpy as np


def grid(n):
    assert n%2==1
    return 16.0*(np.arange(n)-n//2)/n


def bump(x,width):
    s=np.maximum(0,1-(x/width)**2)
    return np.exp(1-1/np.maximum(s,1e-6))


def cloud(n,width,tilt):
    x=grid(n)
    u,v=x[:,None],x[None,:]
    f=bump(u,width)*bump(v-tilt*u,width)
    return f/f.sum()


def step(rho,axis,offset):
    n=len(rho)
    omega=np.fft.fftfreq(n,d=16/n)*2*np.pi
    phase=omega[:,None]*offset if axis==0 else omega[None,:]*offset
    z=np.fft.ifft(np.fft.fft(rho,axis=axis)*np.exp(-1j*phase),axis=axis)
    assert abs(z.imag).max()<1e-12
    out=z.real
    assert abs(out.sum()-rho.sum())<1e-12
    assert abs((out*out).sum()-(rho*rho).sum())<1e-12
    return out


def observe(rho):
    return float((grid(len(rho))[None,:]*rho).sum())


def cross(rho,first,second):
    u=grid(len(rho))[:,None]
    for a in first:
        rho=step(rho,0,a)
    for b in second:
        rho=step(rho,1,b*u)
    return rho


if __name__=="__main__":
    for n in (17,33,65,129,257,513):
        errors=[]
        for width,tilt in ((1,0),(1.3,-.25),(.8,.5)):
            initial=cloud(n,width,tilt)
            for a,b in ((1.75,1.5),(-1.25,2),(0,1.4),(2,-1.5)):
                final=cross(initial,[a],[b])
                errors.append(abs(observe(final)-a*b))
                split=cross(initial,[a/2+1,a/2-1],[-.25,b+.25])
                assert np.max(abs(split-final))<1e-12
        print(n,"worst product error %.5g"%max(errors))
    assert max(errors)<1e-5
    wrapped=cross(cloud(513,.5,0),[3],[3.5])
    print("wrapped control %.6f expected 10.5"%observe(wrapped))
    assert abs(observe(wrapped)+5.5)<.001
