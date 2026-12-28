"""Local addition of bisectors. Steady solver, and polynomial ODE for the gate."""
import numpy as np
from model import unit, edge, power, chain, ring, TAU


R=(-np.sqrt(3)+1j)/2


def mixed(x,y,d):
    # The conjugate is applied at output. Both ports use the same fixed order.
    a=unit(1+edge(unit(x,d)),d)
    b=unit(1+edge(unit(y,d)),d)
    return a+b


def output(p,n,ref=R):
    result=np.ones((*np.shape(p),n),complex)
    result[...,1]=ref*np.conj(p)
    result[...,2]=np.conj(ref)
    return result


def gate(x,y,d=0.,ref=R):
    return output(chain(unit(mixed(x,y,d),d)),x.shape[-1],ref)


def add(x,y,d=0.):
    f=unit(mixed(x,y,d),d)
    return ring(chain(unit(1+f,d)),8)


def subtract(x,y,d=0.):
    return add(x,y.conj(),d)


class Mixer:
    """Feed-forward polynomial dynamics in continuous time, arbitrary fixed rates.
    Every 'r' variable starts nonnegative. Array shapes only describe wiring.
    """
    def __init__(self,batch,n,rng,d):
        self.d2=d*d
        q=(batch,2,n)
        t=(batch,n)
        def arrow(shape):
            return rng.uniform(-.5,.5,shape)+1j*rng.uniform(-.5,.5,shape)
        def gain(shape):
            return rng.uniform(.1,1.3,shape)
        self.r,self.u=gain(q),arrow(q)
        self.h,self.b=gain(q),arrow(q)
        self.g,self.c=gain(t),arrow(t)
        self.p=arrow(t)
        self.state=(self.r,self.u,self.h,self.b,self.g,self.c,self.p)
        self.k=[rng.uniform(.75,1.25,x.shape) for x in self.state]

    def output(self):
        return output(self.p[:,-1],self.p.shape[-1])

    def flow(self,z):
        v=1+edge(self.u)
        w=self.b[:,0]+self.b[:,1]
        prev=np.concatenate((np.ones_like(self.p[:,:1]),self.p[:,:-1]),axis=-1)
        return (power(z)+self.d2-self.r*self.r, z-self.r*self.u,
                power(v)+self.d2-self.h*self.h, v-self.h*self.b,
                power(w)+self.d2-self.g*self.g, w-self.g*self.c,
                self.c*prev-self.p)

    def step(self,z,dt):
        for x,k,dx in zip(self.state,self.k,self.flow(z)):
            x+=dt*k*dx
