"""Deterministic test harness. Only this harness sees input labels and scores."""
import json
import math
from itertools import product
import numpy as np
from model import (TAU, power, unit, edge, factors, chain, code, triangle, nand,
                   phase_gate, plus, minus, Continuous)

REV='Particle Numbers through 677'
SEED=97151


def score(z,goal):
    """Independent geometric clearance, winding and promise checks."""
    q=np.roll(z,-1,axis=-1)
    v=q-z
    u=np.clip(-(z.conj()*v).real/np.maximum(abs(v)**2,1.e-200),0,1)
    radius=abs(z+v*u).min(axis=-1)
    angles=np.angle(q*z.conj())/TAU
    inc=abs(angles).max(axis=-1)
    w=np.rint(angles.sum(axis=-1)).astype(int)
    ok=(radius>1.e-9)&(w==goal)
    return dict(n=int(w.size),hits=int(ok.sum()),valid=int((ok&(inc<=.4900000001)).sum()),
                undefined=int((radius<=1.e-9).sum()),gap=float(radius.min()),step=float(inc.max()))


def winding(z):
    return np.rint((np.angle(edge(z))/TAU).sum(axis=-1)).astype(int)


def waves(labels,n,rng,near=.49):
    """Construct a family of steps summing to the label. No rejection sampling."""
    labels=np.asarray(labels)
    m=len(labels)
    base=labels[:,None]/n
    dev=rng.uniform(-1.,1.,(m,n))
    dev-=dev.mean(axis=-1,keepdims=True)
    scale=np.minimum((near-base)/dev.max(axis=-1,keepdims=True),
                     (near+base)/(-dev.min(axis=-1,keepdims=True)))
    extent=rng.uniform(.1,1.,(m,1))
    extent[::3]=1.
    delta=base+extent*scale*dev
    phase=rng.uniform(-.5,.5,(m,1))+np.cumsum(delta,axis=-1)
    z=rng.uniform(.5,2.,(m,n))*np.exp(1j*TAU*phase)
    assert np.array_equal(winding(z),labels)
    return z


def alt(bits,n):
    """Holdout with a long run of almost reversing steps and nonuniform amplitude."""
    bits=np.asarray(bits)
    if n==3:
        delta=np.stack([bits*0+.49,bits*.98-.49,bits*.02],axis=-1)
        # For winding 1 use .49,.49,.02 and for 0 use .49,-.49,0.
    else:
        delta=np.tile([.49,-.49],(len(bits),n//2))
        delta[:,-4:]=bits[:,None]/4
    k=np.arange(n)
    return (.5+1.5*(k%2))*np.exp(1j*TAU*(.1234+delta.cumsum(axis=-1)))


def perturb(z,rng,eta):
    return z+eta*np.exp(1j*TAU*rng.random(z.shape))


def controls(n):
    bits=np.array(list(product((0,1),repeat=2)))
    x,y=[alt(v,n) for v in bits.T]
    goal=1-bits[:,0]*bits[:,1]
    def codes(a,b):
        return triangle(-1-(a+b).real,n)
    def table(z):
        s=score(z,goal)
        s['winding']=winding(z).tolist()
        return s
    def raw(z):
        return chain((1+edge(unit(z,0)))/2)
    def no_input(z):
        return chain(unit(1+edge(z),0))
    def no_coupling(z):
        return chain(edge(unit(z,0)))
    def no_restore(z):
        return chain(1+edge(unit(z,0)))
    info=dict(normal=table(nand(x,y)),attenuated=table(codes(raw(x),raw(y))),
              no_edge_gain=table(codes(no_restore(x),no_restore(y))),
              no_vertex_gain=table(codes(no_input(x),no_input(y))),
              no_bisector=table(codes(no_coupling(x),no_coupling(y))),
              unbiased=table(nand(x,y,bias=0)),brightness=table(nand(abs(x),abs(y))),
              flip=table(nand(x.conj(),y)),rescale=table(nand(.001j*x,-35*y)),
              floors={str(d):table(nand(x,y,d=d)) for d in (0.,.001,.003,.01,.03,.1)})
    info['bias']={str(b):table(nand(x,y,bias=b)) for b in (-.1,.01,.1,1,1.99,2,2.1)}
    if n==3:
        info['reference']={str(b):table(phase_gate(x,y,offset=b)) for b in
                           (.35,.375,.38,.4375,.49,.5,.51)}
        # A linear alternative on the *same* samples.
        info['linear']=table(-1-x-y)
        info['linear_rotated']=table(-1+1j*x-y)
    return info


def circuit(n,rng,count):
    bits=np.tile(list(product([0,1],repeat=3)),(count,1))
    a,b,c=bits.T
    x,y,z=[waves(v,n,rng) for v in (a,b,c)]
    ab=1-a*b
    out={}
    designs={'exact':lambda u,v:nand(u,v),'floor':lambda u,v:nand(u,v,.001)}
    if n==3:
        designs.update(phase=phase_gate,phase_floor=lambda u,v:phase_gate(u,v,.001))
    for name,g in designs.items():
        # Use only actual complex outputs in the next stage.
        q=g(x,y)
        wire=perturb(q,rng,.05)
        t=g(wire,z)
        left=perturb(g(x,wire),rng,.05)
        right=perturb(g(y,wire),rng,.05)
        result=g(left,right)
        seq=[]
        current=wire
        target=ab.copy()
        for k in range(32):
            target=1-target
            current=perturb(g(current,current),rng,.05)
            term=score(current,target)
            seq.append(term['valid'])
        out[name]=dict(single=score(q,ab),noisy=score(wire,ab),
                       two=score(t,1-ab*c),xor=score(result,a^b),depth32=min(seq))
    # Same inputs to ordinary unwrap plus sum and comparison.
    first=(winding(x)+winding(y)<1.5).astype(int)
    out['software_hits']=int((first==ab).sum())
    out['parity_error']=float(abs(code(x)-(-1.)**a).max())
    return out


def fault_trials():
    rng=np.random.default_rng(4056)
    a,b=np.tile(list(product((0,1),repeat=2)),(128,1)).T
    n=256
    x,y=[waves(v,n,rng) for v in (a,b)]
    def noisy(z,err):
        f=factors(z,1,.001)
        errors=perturb(np.zeros_like(f),rng,err)
        p=np.ones(len(f),complex)
        for v,e in zip(f.T,errors.T):
            p=p*v+e
        return p
    trials={}
    for e in (.0001,.001,.01,.05,.15):
        s=-1-(noisy(x,e)+noisy(y,e)).real
        trials[str(e)]=score(perturb(triangle(s,n),rng,.05),1-a*b)
    # A coherent additive -e error in the product's own rotating frame,
    # both inputs at 1. The terminal product is -(1-Ne) on either wire.
    u=alt([1],n)
    f=factors(u)
    prefix=np.cumprod(f,axis=-1)
    for e in (.0001,.0019,.002,.004):
        p=1.
        for v,omega in zip(f.T,prefix.T):
            p=p*v-e*omega
        s=-1-2*p.real
        trials['aligned'+str(e)]=[float(s[0]),score(triangle(s,n),0)]
    return trials


def arithmetic():
    rng=np.random.default_rng(35261)
    a,b=np.tile(list(product(range(-3,4),repeat=2)),(40,1)).T
    x,y=[waves(v,8,rng) for v in (a,b)]
    out={}
    for name,g,total in [('add',plus,a+b),('subtract',minus,a-b)]:
        good=abs(total)<=3
        boundary=abs(total)==4
        outside=abs(total)>4
        q=g(x,y)
        w=perturb(q[good],rng,.05)
        back=minus(w,y[good]) if name=='add' else plus(w,y[good])
        out[name]=dict(resolved=score(q[good],total[good]),
                       regularized=score(g(x[good],y[good],.001),total[good]),
                       pointwise=score((x*y if name=='add' else x*y.conj())[good],total[good]),
                       undo=score(back,a[good]),edge=score(q[boundary],total[boundary]),
                       wrapped=score(q[outside],total[outside]))
    # Same edge concentration on the two inputs. Pointwise .4+.4 reads as -.2.
    z=np.exp(1j*TAU*np.cumsum([.4]+[.6/7]*7))[None,:]
    out['one_plus_one']=[int(winding(v)[0]) for v in (z,z*z,plus(z,z))]
    out['collision']=[int(winding(nand(np.exp(1j*TAU*k*np.arange(8)/8),
                                      np.exp(1j*TAU*np.arange(8)/8)))) for k in (0,1,2,3)]
    return out


def dynamic(dt,d,block=False):
    """Two driven triangular gates. Each trial changes the input eight times."""
    rng=np.random.default_rng(379)
    m=12
    n=3
    labels=np.array([[int(b) for b in word] for word in
                     ('000','001','011','010','110','111','101','100','000')])
    inputs=[]
    for triple in labels:
        z=np.stack([waves(np.full(m,v),n,rng) for v in triple],axis=1)
        z[0]=np.stack([alt([v],3)[0] for v in triple])
        inputs.append(z)
    first=Continuous((m,2,n),rng,d,blocked=block)
    last=Continuous((m,2,n),rng,d)
    times=(4,8,16,32,64,128,256,512)
    marks={round(t/dt):t for t in times}
    results={str(t):[0,0,0,0.] for t in times}
    closest=10.
    maxstate=0.
    last_ss=[]
    for j,((a,b,c),target) in enumerate(zip(labels,inputs)):
        old=inputs[j-1] if j else target
        expected=nand(nand(target[:,0],target[:,1],d),target[:,2],d)
        desired=1-(1-a*b)*c
        for k in range(1,round(512/dt)+1):
            tau=(k-1)*dt
            if tau<4:
                f=.5-.5*math.cos(math.pi*tau/4)
                z=(1-f)*old+f*target
            else:
                z=target
            # Both right sides use the old first-stage state.
            mid=first.output()
            last.step(np.stack((mid,z[:,2]),axis=1),dt)
            first.step(z[:,:2],dt)
            if k in marks:
                t=marks[k]
                v=last.output()
                s=results[str(t)]
                s[0]+=score(first.output(),1-a*b)['valid']
                s[1]+=score(v,desired)['hits']
                s[2]+=score(v,desired)['valid']
                s[3]=max(s[3],float(abs(v-expected).max()))
                maxstate=max(maxstate,*(float(abs(v).max()) for g in (first,last) for v in g.state))
                assert all((g.r>=0).all() and (g.h>=0).all() for g in (first,last))
            if j and k*dt<=32:
                closest=min(closest,float(abs(last.s).min()))
        last_ss.append(float(last.s[0]))
    return dict(n=m*len(labels),times=results,near_zero=closest,sampled_peak=maxstate,end_s=last_ss)


def mixed_precision():
    # First-stage winding can be correct but out of range for a noisy next stage.
    x,y=alt([0,1],3)
    a=nand(x,y,bias=.01)
    clean=nand(a,y)
    change=a.copy()
    change[1:]+=.02
    return dict(first=score(a,1),clean=score(clean,0),after=score(nand(change,y),0),
                changed=score(change,1))


def run():
    rng=np.random.default_rng(SEED)
    return dict(revision=REV,seed=SEED,
                box={str(n):circuit(n,rng,r) for n,r in [(3,256),(256,32)]},
                controls={str(n):controls(n) for n in (3,256)},noise=fault_trials(),
                transfer=mixed_precision(),arithmetic=arithmetic(),
                trajectories={name:dynamic(dt,d,block) for name,dt,d,block in
                      [('ideal',.1,0.,False),('refined',.05,0.,False),
                       ('floor',.1,.001,False),('blocked',.1,.001,True)]})


if __name__=='__main__':
    print(json.dumps(run(),indent=1,allow_nan=False))
