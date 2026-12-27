"""Reproduce the ring study with Python 3, NumPy and a local C compiler."""
from pathlib import Path
import ctypes as ct
import os,sys,subprocess,tempfile,csv
import numpy as np
HERE=Path(__file__).resolve().parent
L=64
SEED=20261220
GAMMA=.10
def compile_solver():
    with tempfile.TemporaryDirectory() as temp:
        lib=Path(temp)/'wave.so'
        cmd=[os.environ.get('CC','cc'),'-std=c99','-O3','-shared','-fPIC',str(HERE/'field.c'),'-o',str(lib)]
        if sys.platform.startswith('linux'): cmd+=['-fopenmp']
        try:subprocess.run(cmd,check=True)
        except subprocess.CalledProcessError:
            if '-fopenmp' not in cmd:raise
            subprocess.run(cmd[:-1],check=True)
        f=ct.CDLL(str(lib)).evolve
        I,D,V=ct.c_int,ct.c_double,ct.c_void_p
        f.argtypes=[I,I,I,D,D,D,D,I,I,V,V,V,I,V]
        f.restype=None
        return f
solve=compile_solver()
def simulate(start,velocity,seam,times,penalty=0.0):
    p,n,d=start.shape
    ds=L/n
    dt=ds/2
    steps=np.rint(np.array(times)/dt).astype(np.int32)
    assert np.all(np.diff(steps)>0) and np.allclose(steps*dt,times)
    start=np.ascontiguousarray(start,dtype=np.float64)
    velocity=np.ascontiguousarray(velocity,dtype=np.float64)
    assert start.shape==velocity.shape
    frames=np.empty((p,len(steps),n,d))
    solve(p,n,d,ds,dt,GAMMA,penalty,int(steps[-1]),seam,start.ctypes.data,velocity.ctypes.data,steps.ctypes.data,len(steps),frames.ctypes.data)
    assert np.isfinite(frames).all()
    return frames
def random_start(count,n):
    # One random Cartesian velocity pair per unit length. Smooth interpolation
    # makes the same disturbance available at any numerical resolution.
    nodes=np.random.Generator(np.random.PCG64(SEED)).normal(0,.05,(count,L+1,2))
    nodes[:,[0,-1]]=0
    x=(np.arange(n)+.5)*L/n
    k=x.astype(int)
    f=x-k
    w=(3-2*f)*f**2
    v=nodes[:,k]*(1-w[:,None])+nodes[:,k+1]*w[:,None]
    return np.zeros_like(v),v
def stats(u,seam):
    n=u.shape[-2]
    a,b=u[...,:-1,:],u[...,1:,:]
    if seam:
        a=u
        b=np.roll(u,-1,axis=-2)
        b[...,-1,:]*=seam
    # No rounding, no phase unwrapping. Use the signed cross product in
    # the original plane, with total field strength in the denominator.
    norm2=(u*u).sum(axis=-1)
    cross=a[...,0]*b[...,1]-a[...,1]*b[...,0]
    meter=n*cross.mean(axis=-1)/(2*np.pi*norm2.mean(axis=-1))
    rough=np.sqrt(np.mean(np.sum((b-a)**2,axis=-1),axis=-1))*n/L
    return meter,rough,np.sqrt(norm2.min(axis=-1))
def batch(count,n,seam,end=400):
    x,v=random_start(count,n)
    t=simulate(x,v,seam,[1,8,end-80,end])
    D,R,m=stats(t,seam)
    print(count,n,seam,'meter',np.unique(np.round(D[:,-1],4),return_counts=True),'change',np.max(np.abs(D[:,-1]-D[:,-2])),'min A',m[:,-1].min(),'max roughness',R[:,-1].max(),flush=True)
    return t[:,-1].copy(),np.c_[D,R[:,-1],m[:,-1]]
if __name__=='__main__':
    for s in (1,0,-1):
        u,a=batch(1000,256,s)
        np.savez('base'+str(s)+'.npz',u=u,a=a)
