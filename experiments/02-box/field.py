"""Simulation and independent reconstruction of zero lines for the free box."""
from pathlib import Path
import os,ctypes as C,subprocess
import numpy as np
from functools import lru_cache
from collections import defaultdict
HERE=Path(__file__).resolve().parent
L=32.
BETA=0.10
def build():
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-ffp-contract=off","-fPIC","-shared",str(HERE/'box.cpp'),"-o",str(HERE/'box.so')],check=True)
@lru_cache(None)
def solver():
    lib=C.CDLL(str(HERE/'box.so'))
    I,D,P=C.c_int,C.c_double,C.c_void_p
    lib.step3.argtypes=[I,D,D,D,I,P,P,D]
    lib.step3.restype=None
    lib.trace3.argtypes=[I,P,I,P,P]
    lib.trace3.restype=I
    return lib
def kick(seed,n):
    # One scalar, no phase angles. This is a reproducible continuous random
    # field. Matching the coefficients on both grids keeps the kick fixed.
    rng=np.random.Generator(np.random.PCG64(seed))
    k=np.arange(17)*np.pi/L
    r=np.exp(-.5*(1.15*k)**2)
    c=rng.normal(size=(17,17,17))*r[:,None,None]*r[None,:,None]*r[None,None,:]
    c[0,0,0]=0
    c/=np.sqrt(np.sum(c*c))
    m=np.cos(np.outer((np.arange(n)+.5)*L/n,k))
    m[:,1:]*=np.sqrt(2.)
    return np.einsum('ia,jb,kc,abc->ijk',m,m,m,c,optimize=True)
class Box:
    def __init__(self,seed,n=64,strength=1.2,bias=0.):
        self.bias=bias
        self.h=L/n;self.dt=self.h*.4;self.n=n
        self.u=np.zeros((2,n,n,n))
        self.u[0]=1.
        # Starting from the stationary ordered state, advance one step with
        # the prescribed velocity along component two. Initial acceleration
        # comes only from damping.
        self.prev=self.u.copy()
        self.u[1]=self.dt*(1-.5*BETA*self.dt)*strength*kick(seed,n)
        self.index=1
    def at(self,t):
        if t==0 and self.index==1:return self.prev
        target=int(round(t/self.dt));steps=target-self.index
        assert steps>=0 and abs(t-target*self.dt)<1.e-7
        if steps:
            solver().step3(self.n,self.h,self.dt,BETA,steps,self.u.ctypes.data,self.prev.ctypes.data,self.bias)
            if steps%2:self.u,self.prev=self.prev,self.u
            self.index=target
        return self.u
def components(field,mirror=False):
    n=field.shape[-1]
    if mirror:field=np.ascontiguousarray(field[:,::-1])
    assert field.flags.c_contiguous and field.dtype==np.float64
    cap=24000
    while True:
        faces=np.empty((cap,3),dtype=np.int32);xyz=np.empty((cap,3))
        size=solver().trace3(n,field.ctypes.data,cap,faces.ctypes.data,xyz.ctypes.data)
        if size==-1:cap*=2;continue
        if size<0:raise ValueError('Degenerate tetrahedron')
        break
    if size==0:return []
    if mirror:xyz[:size,0]=n-xyz[:size,0]
    ids=faces[:size].view('V12').ravel().tolist()
    link={};points={};ends=set()
    for j,key in enumerate(ids):
        if key in points:
            if key not in ends:raise ValueError("More than two segments through one face")
            ends.remove(key)
        else:
            points[key]=j;ends.add(key)
        link.setdefault(key,[]).append(ids[j^1])
    out=[];seen=set()
    for key in [k for k in link if k in ends]+list(link):
        if key in seen:continue
        at=key; chain=[]
        while at not in seen:
            seen.add(at);chain.append(points[at])
            nxt=[j for j in link[at] if j not in seen]
            if not nxt:break
            at=nxt[0]
        closed=key not in ends
        if closed:
            assert key in link[at]
            chain.append(chain[0])
        else:
            assert at in ends
        path=xyz[chain]*(L/n)
        span=float(np.ptp(path,axis=0).max())
        gap=float(min(path.min(),L-path.max()))
        if not closed:assert gap<=L/(2*n)+1e-7
        length=float(np.linalg.norm(np.diff(path,axis=0),axis=-1).sum())
        out.append(dict(path=path,closed=closed,span=span,gap=gap,length=length,interior=bool(closed and gap>=1 and span>=2)))
    return out
if __name__=='__main__':build()
