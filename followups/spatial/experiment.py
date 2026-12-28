"""Print the deterministic trial evidence as JSON. Nothing written to disk."""
import itertools
import math
import json
import numpy as np
from cases import base, held, separate, extra, all_inputs, grid
from receiver import tree, cuts, stationary, detector, relaxation, digital, read, winding, TAU, M

REV='Particle Numbers through 677'


def score(z,goal):
    w,g=winding(z)
    good=(w==goal)&(g>1.e-10)
    bad=np.flatnonzero(~good)
    return dict(total=int(len(g)),hits=int(good.sum()),undefined=int((g<=1.e-10).sum()),
                gap=float(g.min()),first_miss=int(bad[0]) if len(bad) else None)


def group(inputs,noise=0.):
    rows=[]
    for name,p,a,b in inputs:
        if noise:
            p=p+np.random.default_rng(12721).uniform(-noise,noise,p.shape)
        try:
            c=cuts(p)
            z=detector(stationary(c))
            w,r=read(z)
            # Shift each of the two direction references by a constant.
            alt=detector(stationary(cuts(p,(.137,-.221))))
            diff=float(np.max(abs(z-alt)))
        except ValueError:
            w,r,diff=None,None,None
        rows.append([name,a,b,math.gcd(a,b),w,r,diff])
    return dict(total=len(rows),hits=sum(r[3]==r[4] for r in rows),
                undefined=sum(r[4] is None for r in rows),rows=rows)



def further(c,goal):
    # Follow-up after the first gain trials. Both directions, no tuning.
    gains=(.98,.99,.999,.9997,.99975,.99976,1.01,1.0156,1.0157,1.016)
    grids={}
    for m in (65,97,129):
        grids[str(m)]={str(f):score(detector(stationary(c,m,twist_gain=f)),goal) for f in gains}
    # Feed the actual sampled output into one track, a fixed six-turn wave
    # into the other. The partner is supplied independently.
    z=detector(stationary(c))
    paths=np.stack([np.angle(z)/TAU,np.broadcast_to(6*np.arange(M)/M,z.shape)],axis=1)%1.
    raw=np.roll(paths,-1,axis=-1)-paths
    step=raw-np.rint(raw)
    coupled=detector(stationary(-np.rint(raw)))
    return dict(gain_grids=grids,tree=score(detector(tree(c)),goal),
                relay=score(coupled,np.gcd(goal,6)),max_relay_step=float(abs(step).max()))


def box():
    # These are distorted inputs supplied through both real scan paths.
    labels=list(itertools.product(range(-32,33),repeat=2))
    x,y=grid(96)
    rho=.063*np.sin(TAU*(x+2*y)+.14)+.09*np.cos(TAU*(2*x-y))
    c=np.stack([cuts(a*x+b*y+rho) for a,b in labels])
    goal=np.array([math.gcd(a,b) for a,b in labels])
    v=stationary(c)
    z=detector(v)
    def summary(w):
        r=score(w,goal)
        if r['first_miss'] is not None:
            i=r['first_miss']
            r['example']=[*labels[i],int(goal[i]),*read(w[i])]
        return r
    sizes={str(m):summary(detector(stationary(c,m))) for m in (61,63,64,65,67,81,97,129)}
    # Deliberately avoid exact equality at the threshold in these float tests.
    threshold={str(t):summary(detector(v,t)) for t in (0.,.01,.25,.5,.75,.99,1.01,1.5,2.01)}
    ablate={vtype:summary(detector(v,variant=vtype)) for vtype in ('unsigned','all','slow')}
    radial={str(t):summary(detector(v,t,variant='distance')) for t in (.25,.48,.49,.495,.5)}
    offsets={}
    for name,pair in [('one_shift',(.25,0.)),('both_shift',(.25,.25)),
                      ('small',(.001,-.001)),('larger',(.01,-.01))]:
        offsets[name]=summary(detector(stationary(c,anchor=pair)))
    # The same change of starting coordinate for both carriers.
    a,b=np.array(labels).T
    offsets['common_origin']=summary(detector(v*np.exp(1j*TAU*.17321*np.stack([a,b],-1)[...,None])))
    gain={}
    for eps in (1.e-5,.0001,.00025,.0005,.001,.005,.01):
        gain[str(eps)]=summary(detector(stationary(c,twist_gain=1+eps)))
    # A fixed bias per carrier link in turns, same at every site, opposite by track.
    shifts={}
    for eps in (.00001,.0001,.0002,.001,.003,.01):
        shifts[str(eps)]=summary(detector(stationary(c,copy_shift=np.array([[eps],[-eps]]))))
    precision={}
    for bits in (5,6,7,8,9,10,11,12):
        levels=2**bits
        q=np.exp(1j*TAU*np.rint(np.angle(v)/TAU*levels)/levels)
        p=np.exp(1j*TAU*np.rint(np.angle(z)/TAU*levels)/levels)
        precision[str(bits)]=dict(carrier=summary(detector(q)),output=summary(p))
    rng=np.random.default_rng(9652)
    jitter=rng.uniform(-1.,1.,size=v.shape)
    defects={}
    for value in (.00025,.001,.002,.003,.004,.006,.01):
        defects[str(value)]=summary(detector(v*np.exp(1j*TAU*jitter*value)))
    # Deterministically push adjacent sites apart on the output ring.
    adv={}
    for value in (.003,.0038,.0039,.005):
        alt=(-1.)**np.arange(M)
        adv[str(value)]=summary(z*np.exp(-1j*TAU*value*alt))
    return dict(further=further(c,goal),sizes=sizes,threshold=threshold,removals=ablate,radial=radial,reference=offsets,
                gain=gain,per_link=shifts,quantization=precision,phase_noise=defects,output_noise=adv)


def transient():
    inputs=base(256)+held(256)+extra(256)
    c=np.stack([cuts(p) for name,p,a,b in inputs])
    eq=stationary(c)
    target=detector(eq)
    goals=np.array([math.gcd(a,b) for name,p,a,b in inputs])
    records={}
    for name,kw in [('uniform',dict(low=1,high=1)),('mixed',{}),('blank',dict(mode='blank')),
                    ('slow',dict(low=.2,high=.3)),('blocked',dict(mode='blocked')),
                    ('coarse',dict(dt=.5)),('finer',dict(dt=.125))]:
        logs={}
        times=[64,128,192,256,320,384,416,424]
        if name=='slow':
            times+=[1500,2120]
        for t,z,x in relaxation(c,times,**kw):
            logs[str(t)]=dict(**score(z,goals),arrow_error=float(abs(x-eq).max()),
                              output_error=float(abs(z-target).max()),
                              pair=[read(z[i]) for i in (0,1)])
        records[name]=logs
    return records


def discrete():
    inputs=base(192)+held(192)+extra(192)
    out=[]
    state=None
    for i,(name,p,a,b) in enumerate(inputs):
        c=cuts(p)
        z=detector(stationary(c))
        # Complete reverse sweeps realize worst dependency order. The random
        # sweeps begin with the previous input's final state, no reset.
        rev,_=digital(c,'reverse',913+i)
        random,state=digital(c,'random',415+i,initial=state)
        direct,_=digital(c,'forward',921+i,rounds=1)
        out.append([name,a,b,math.gcd(a,b),*[read(q)[0] for q in (rev,random,direct)],
                    max(float(np.max(abs(q-z))) for q in (rev,random,direct))])
    return out


def attacks():
    tests=[]
    x,y=grid(192)
    for a,b in [(31,32),(32,-31),(32,32),(33,33),(33,0),(64,64),(65,0),(50,-25),(47,31)]:
        p=a*x+b*y+.12
        c=cuts(p)
        z=detector(stationary(c))
        tests.append([a,b,math.gcd(a,b),*read(z)])
    # An extra whole turn inside a single gap leaves every sampled arrow fixed.
    j=np.arange(96)[:,None]
    x,y=grid(96)
    basep=x+2*y+.17
    jump=np.where(j<22,0.,1.)
    # Endpoints of a smooth increasing step between sample columns 21 and 22.
    collapsed=[read(detector(stationary(cuts(p)))) for p in (basep,basep+jump)]
    # Regular inputs with one half-turn edge, next to the strict limit.
    near=[]
    for h in (.499,.5,.501):
        v=np.full(96,(1-h)/95)
        v[0]=h
        p=(np.cumsum(v)-v)[:,None]+2*y+.13
        try:
            w=read(detector(stationary(cuts(p))))[0]
        except ValueError:
            w=None
        near.append([h,w])
    return dict(outside=tests,hidden=collapsed,limit=near)


def run():
    tests={f'grid-{n}':group(base(n)+held(n)) for n in (24,48,96,192,256)}
    tests.update({f'noise-{r}':group(base(192)+held(192),r) for r in (.002,.04,.12,.25)})
    tests['separable']=group(separate(192))
    tests['fresh']=group(extra(192))
    return dict(revision=REV,grids=tests,exhaustive=box(),transient=transient(),async_cases=discrete(),
                adversarial=attacks())


if __name__=='__main__':
    print(json.dumps(run(),indent=1,allow_nan=False))
