"""Bounded receiver. No calls to an integer gcd, no access to reference answers."""
import math
import numpy as np

M=65
TAU=math.tau


def cuts(square,axis_offsets=(0,0)):
    """Only sample two fixed coordinate loops. Inputs in turns."""
    u=np.stack((square[:,0],square[0,:]),axis=0)
    u=(u+np.asarray(axis_offsets)[:,None])%1.
    step=np.roll(u,-1,axis=-1)-u
    if np.min(abs(abs(step)-.5))<1.e-11:
        raise ValueError('half-turn tie')
    return -np.rint(step).astype(int)


def norm(z):
    return z/np.maximum(abs(z),1.e-90)


def detector(carriers,level=.5,variant='both'):
    """All but last two dimensions are batch dimensions. No site-index input.
    Read two complex arrows at this site and the two behind them.
    The threshold is level/M in turns squared.
    """
    n=carriers.shape[-1]
    phase=np.angle(carriers)/TAU
    rate=np.angle(carriers*np.roll(carriers,1,axis=-1).conj())/TAU
    cross=rate[...,0,:]*phase[...,1,:]-rate[...,1,:]*phase[...,0,:]
    major=abs(rate[...,0,:])>=abs(rate[...,1,:])
    fast=np.where(major,carriers[...,0,:],carriers[...,1,:])
    direction=np.where(major,rate[...,0,:],rate[...,1,:])
    keep=np.abs(cross)*n<level
    if variant=='unsigned':
        direction=abs(direction)
    if variant=='all':
        keep=True
    if variant=='distance':
        keep=np.max(abs(phase),axis=-2)<level
    if variant=='slow':
        fast=np.where(major,carriers[...,1,:],carriers[...,0,:])
        direction=np.where(major,rate[...,1,:],rate[...,0,:])
    arrow=norm(np.where(direction<0,fast.conj(),fast))
    return np.where(keep,arrow,-1.+0j)


def stationary(c,m=M,twist_gain=1.,anchor=(0.,0.),copy_shift=0.):
    """Direct feed-forward solve of the fixed point, using phasor products."""
    rotors=np.exp(1j*(TAU*twist_gain/m)*c)
    transfer=np.multiply.reduce(rotors,axis=-1,keepdims=True)
    links=np.broadcast_to(transfer,(*transfer.shape[:-1],m-1))
    links=links*np.exp(1j*TAU*copy_shift)
    origin=np.ones_like(transfer)*np.exp(1j*TAU*np.asarray(anchor)[:,None])
    return np.cumprod(np.concatenate((origin,links),axis=-1),axis=-1)


def winding(z):
    """Ordinary winding of one output polygon. No test labels here."""
    v=np.roll(z,-1,axis=-1)
    edge=v-z
    along=np.clip(-(z.conj()*edge).real/np.maximum(abs(edge)**2,1e-280),0,1)
    gap=np.min(abs(z+along*edge),axis=-1)
    w=np.angle(v*z.conj()).sum(axis=-1)/TAU
    return np.rint(w).astype(int),gap


def read(z):
    w,r=winding(z)
    return [None if r<1e-10 else int(w),float(r)]


def relaxation(c,times,dt=.25,seed=982,mode='random',low=1.,high=2.):
    """Simulate one-way leaky cells. Explicit Euler, preserving the unit disk.
    c has shape batch, 2 tracks, N sites. Holds samples constant.
    All right-hand sides use the old state. No input-dependent waits.
    """
    rng=np.random.default_rng(seed)
    batch,_,n=c.shape
    def start(shape):
        if mode in ('blank','blocked'):
            return np.zeros(shape,complex)
        return np.exp(1j*TAU*rng.random(shape))
    def weights(v):
        return dt*rng.uniform(low,high,v.shape)
    assert 0<dt*high<=1
    p=start((batch,2,n))
    j=start((batch,2,M-1))
    x=start((batch,2,M))
    x[:,:,0]=1.
    z=start((batch,M))
    kp,kj,kx,kz=map(weights,(p,j,x,z))
    if mode=='blocked':
        kp[:,0,n//2]=0
    rot=np.exp(1j*(TAU/M)*c)
    # Site zero of each carrier is a fixed identity, not an updated cell.
    saves={round(t/dt):t for t in times}
    for k in range(1,max(saves)+1):
        z+=kz*(detector(x)-z)
        x[:,:,1:]+=kx[:,:,1:]*(x[:,:,:-1]*j-x[:,:,1:])
        j[:,:,1:]+=kj[:,:,1:]*(j[:,:,:-1]-j[:,:,1:])
        j[:,:,0]+=kj[:,:,0]*(p[:,:,-1]-j[:,:,0])
        p[:,:,1:]+=kp[:,:,1:]*(p[:,:,:-1]*rot[:,:,1:]-p[:,:,1:])
        p[:,:,0]+=kp[:,:,0]*(rot[:,:,0]-p[:,:,0])
        if k in saves:
            yield saves[k],z.copy(),x.copy()


def digital(c,mode='forward',seed=85,initial=None,rounds=None):
    """Seven-bit local codes. Fair overwrite rounds are for measurement only.
    0..64 are the 65 roots. Code 65 means -1 on the output only.
    """
    rng=np.random.default_rng(seed)
    n=c.shape[-1]
    if initial is None:
        p,j,x,z=[rng.integers(0,M,s) for s in ((2,n),(2,M-1),(2,M),(M,))]
    else:
        p,j,x,z=[v.copy() for v in initial]
    x[:,0]=0
    def centered(w):
        return (w+32)%65-32
    groups=[(0,k) for k in range(n)]+[(1,k) for k in range(64)]
    groups+=[(2,k) for k in range(1,65)]+[(3,k) for k in range(65)]
    if mode=='reverse':
        groups.reverse()
    for _ in range(rounds if rounds is not None else n+66):
        if mode=='random':
            rng.shuffle(groups)
        for kind,k in groups:
            if kind==0:
                for t in (0,1):
                    p[t,k]=((p[t,k-1] if k else 0)+c[t,k])%65
            elif kind==1:
                for t in (0,1):
                    j[t,k]=j[t,k-1] if k else p[t,-1]
            elif kind==2:
                for t in (0,1):
                    x[t,k]=(x[t,k-1]+j[t,k-1])%65
            else:
                u,v=centered(x[0,k]),centered(x[1,k])
                a=centered(x[0,k]-x[0,k-1])
                b=centered(x[1,k]-x[1,k-1])
                # Integer form of the continuous local determinant test.
                h,w=(a,u) if abs(a)>=abs(b) else (b,v)
                z[k]=((w if h>=0 else -w)%65 if 2*abs(a*v-b*u)<65 else 65)
    return np.where(z==65,-1.+0j,np.exp(1j*TAU*z/65)),(p,j,x,z)


def tree(c):
    """Additional wiring tradeoff, not a nearest-neighbor track.
    256 inputs per channel including identity padding. Digital levels so
    precision stays fixed. Slice copies implement the binary fanout tree.
    """
    assert c.shape[-1]<=256
    nodes=np.zeros((*c.shape[:-1],256),dtype=np.int16)
    nodes[...,:c.shape[-1]]=c
    for _ in range(8):
        nodes=(nodes[...,::2]+nodes[...,1::2])%M
    for _ in range(6):
        nodes=np.repeat(nodes,2,axis=-1)
    for gap in (1,2,4,8,16,32):
        shifted=np.zeros_like(nodes)
        shifted[...,gap:]=nodes[...,:-gap]
        nodes=(nodes+shifted)%M
    return np.exp(1j*TAU*np.concatenate((np.zeros_like(nodes[...,:1]),nodes),axis=-1)/M)
