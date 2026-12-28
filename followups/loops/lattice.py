"""Local lattice model and replay. Writes only JSON to standard output."""
import json
import math
import numpy as np
from collections import Counter

REV='Particle Numbers through 677'
B=32
M=16384
K=524288
D=1/B**2
TAU=math.tau
TOL=1e-11


def grid(n):
    return (np.arange(n)[:,None]+np.sqrt(2)/10)/n,(np.arange(n)[None,:]+np.sqrt(3)/10)/n


def prepared(n):
    x,y=grid(n)
    u=6*x+9*y
    return [('fold',u-.5+.25*np.sin(TAU*u),6,9),
            ('same-mask',3*(u-.5)-.25*np.sin(TAU*u),18,27),
            ('affine',u-.5,6,9)]


def currents(data,kind='cuts'):
    # Only two oriented outgoing edges at each site.
    n=len(data)
    turns=data%1.
    raw=np.stack([np.roll(turns,-1,axis=j)-turns for j in (0,1)])
    if np.min(abs(abs(raw)-.5)) <= TOL:
        raise ValueError('antipodal')
    cuts=-np.rint(raw)
    if kind=='cuts':
        return n*cuts
    if kind=='phase':
        return n*(raw+cuts)
    if kind=='unsigned':
        return n*abs(cuts)
    raise ValueError(kind)


def contact(g,r,offset=D):
    # Local mixing of two real memories and two signed currents.
    # First dimension of g and r indexes x,y. Units are turns.
    x,y=TAU*r
    h=2-np.cos(x)-np.cos(y)
    j=(g[0]*np.sin(x)+g[1]*np.sin(y))/B
    return offset-h+1j*j


def winding(z):
    w=np.roll(z,-1)
    e=w-z
    s=np.clip(-(z.conj()*e).real/np.maximum(abs(e)**2,1e-300),0.,1.)
    gap=float(np.min(abs(z+s*e)))
    if gap<1e-12:
        return None,gap
    turns=np.angle(z.conj()*w).sum()/TAU
    assert abs(turns-round(turns))<1e-7
    return round(turns),gap


def literal(g,first=K,length=M):
    # Causal nearest-neighbor update in physical space. The extra one-cell
    # border is the periodic halo. No Fourier transform or degree argument.
    n=g.shape[1]
    old=np.zeros((4,n+2,n+2))
    old[:2,1:-1,1:-1]=g
    new=np.empty_like(old)
    samples=np.empty((4,length))
    for step in range(first+length):
        if step>=first:
            samples[:,step-first]=old[:,1,1]
        old[:,0]=old[:,-2]
        old[:,-1]=old[:,1]
        old[:,:,0]=old[:,:,-2]
        old[:,:,-1]=old[:,:,1]
        o=new[:,1:-1,1:-1]
        o[:]=old[:,:-2,1:-1]+old[:,2:,1:-1]
        o+=old[:,1:-1,2:]
        o+=old[:,1:-1,:-2]
        o+=4*old[:,1:-1,1:-1]
        o*=.125
        o[2:]+=o[:2]/M
        old,new=new,old
    return contact(samples[:2],samples[2:]),samples


def eigen(n):
    c=np.cos(TAU*np.arange(n)/n)
    return .5+.25*(c[:,None]+c[None,:])


def probe(g,first=K,length=M):
    # Accelerated solution of the same linear recurrence. Retain modes by
    # a fixed grid/time bound, independently of the input. At the contact
    # (0,0), all inverse Fourier basis functions equal 1.
    n=g.shape[1]
    eig=eigen(n)
    keep=eig**first>=1e-24
    weights=np.fft.fft2(g,axes=(-2,-1)).real[:,keep]/n**2
    ts=np.arange(first,first+length)
    value=np.zeros((2,length))
    for j,q in enumerate(eig[keep]):
        value+=weights[:,j,None]*(q**ts)
    return value,value*(ts/M)


def local_pair():
    records=[]
    for name,p,a,b in prepared(96)[:2]:
        g=currents(p)
        wave,s=literal(g)
        predicted=contact(*probe(g))
        records.append(dict(name=name,n=len(p),sites=M,first=K,
                            result=winding(wave),last_state=s[:,-1].tolist(),
                            max_delta=float(abs(wave-predicted).max())))
    return records
