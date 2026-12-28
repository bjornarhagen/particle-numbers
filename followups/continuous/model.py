"""Continuous winding gates. The functions at the top solve the stationary equations.
Only the test harness measures winding. All angles in the constants are in turns.
"""
import numpy as np

TAU=2*np.pi


def power(z):
    return z.real*z.real+z.imag*z.imag


def unit(z,d):
    """Equilibrium of the two polynomial cells, for a nonzero drive or d>0."""
    return z/np.sqrt(power(z)+d*d)


def edge(z):
    return z.conj()*np.roll(z,-1,axis=-1)


def factors(z,levels=1,d=0.):
    b=edge(unit(z,d))
    for _ in range(levels):
        b=unit(1+b,d)
    return b


def chain(b):
    """Equilibrium of a directed chain with left boundary 1."""
    return np.multiply.accumulate(b,axis=-1)[...,-1]


def code(z,levels=1,d=0.):
    return chain(factors(z,levels,d))


def triangle(s,n):
    # A fixed three-site contact and n-3 constant sites.
    o=np.ones((*np.shape(s),n),dtype=complex)
    o[...,1]=s+1j
    o[...,2]=s-1j
    return o


def nand(x,y,d=0.,bias=1.):
    return triangle(-bias-(code(x,d=d)+code(y,d=d)).real,x.shape[-1])


def phase_gate(x,y,d=0.,offset=7/16):
    """Three-site unit-direction variant. No real projection of the mixed phase."""
    q=np.exp(1j*TAU*offset)*(code(x,3,d)*code(y,3,d)).conj()
    return np.stack([q*0+1,q,q*q],axis=-1)


def ring(q,n):
    """Equilibrium of a neighboring chain of transfers and partial products."""
    j=np.broadcast_to(q[...,None],(*np.shape(q),n-1))
    return np.concatenate([np.ones((*q.shape,1),complex),np.cumprod(j,axis=-1)],axis=-1)


def plus(x,y,d=0.):
    return ring(code(x,3,d)*code(y,3,d),8)


def minus(x,y,d=0.):
    return ring(code(x,3,d)*code(y,3,d).conj(),8)


class Continuous:
    """Two parallel input paths for the biased three-site gate.
    Input shape (batch,2,n). State (r,u,h,b,p,s). No clipping or reset.
    The returned derivatives depend only on current drives and neighbors.
    The numerical time step, rate selection and source schedule are external.
    """
    def __init__(self,shape,rng,d=0.,blocked=False):
        self.d2=d*d
        self.r=rng.uniform(.1,1.2,shape)
        self.h=rng.uniform(.1,1.2,shape)
        self.u=rng.uniform(-.7,.7,shape)+1j*rng.uniform(-.7,.7,shape)
        self.b=rng.uniform(-.7,.7,shape)+1j*rng.uniform(-.7,.7,shape)
        self.p=rng.uniform(-.3,.3,shape)+1j*rng.uniform(-.3,.3,shape)
        self.s=rng.uniform(-2,2,shape[0])
        self.state=(self.r,self.u,self.h,self.b,self.p,self.s)
        self.k=[rng.uniform(.75,1.25,x.shape) for x in self.state]
        if blocked:  # experimental disconnected input, never a data-dependent rule
            self.k[4][:,0,1]=0.
            self.p[:,0,1]=0.

    def output(self):
        return triangle(self.s,self.p.shape[-1])

    def flow(self,z):
        v=1+edge(self.u)
        prev=np.concatenate((np.ones_like(self.p[...,:1]),self.p[...,:-1]),axis=-1)
        return (power(z)+self.d2-self.r*self.r,
                z-self.r*self.u,
                power(v)+self.d2-self.h*self.h,
                v-self.h*self.b,
                self.b*prev-self.p,
                -1-self.p[...,0,-1].real-self.p[...,1,-1].real-self.s)

    def step(self,z,dt):
        for x,k,dx in zip(self.state,self.k,self.flow(z)):
            x+=dt*k*dx
