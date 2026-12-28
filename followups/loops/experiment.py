"""Print deterministic test evidence. All references and traces are outside the mechanism."""
import json
import math
import itertools
from collections import Counter

import numpy as np

from lattice import REV, B, M, K, D, TAU, TOL, grid, prepared, currents, contact, winding, eigen, probe

# External comparison only, reused unchanged from the independent loop review.
def observe(data, flip=False):
    """Inputs are just a periodic array in turns and the chosen triangulation."""
    n,m=data.shape
    assert n==m
    p=data%1.
    if np.min(np.minimum(p,1-p)) <= TOL:
        return {'status':'vertex'}
    A,B,C,D=(0,0),(1,0),(1,1),(0,1)
    triangles=[(A,B,D),(B,C,D)] if flip else [(A,B,C),(A,C,D)]
    values={a:np.roll(p,(-a[0],-a[1]),axis=(0,1)) for a in (A,B,C,D)}
    nxt={}
    period=2*n
    for t in triangles:
        cuts=[]
        mids=[]
        for a,b in zip(t,t[1:]+t[:1]):
            raw=values[a]-values[b]
            if np.min(np.abs(abs(raw)-.5))<=TOL:
                return {'status':'antipodes'}
            cuts.append(np.rint(raw).astype(np.int8))
            mids.append((a[0]+b[0],a[1]+b[1]))
        if np.any(cuts[0]+cuts[1]+cuts[2]):
            return {'status':'inconsistent lift'}
        # With CCW faces the directed contour enters at a positive cut.
        # Replace each shared edge crossing by that edge's midpoint.
        # This homotopy retains the loop's signed seam translation.
        for s in range(3):
            for e in range(3):
                if s==e:
                    continue
                i,j=np.nonzero((cuts[s]==1)&(cuts[e]==-1))
                u,v=mids[s]
                w,z=mids[e]
                start=((2*i+u)%period)*period+(2*j+v)%period
                stop=((2*i+w)%period)*period+(2*j+z)%period
                for r,h in zip(start.tolist(),stop.tolist()):
                    assert r not in nxt
                    nxt[r]=(h,w-u,z-v)
    count=len(nxt)
    loops=Counter()
    while nxt:
        p0=cur=next(iter(nxt))
        x=y=0
        while True:
            cur,dx,dy=nxt.pop(cur)
            x+=dx
            y+=dy
            if cur==p0:
                break
        assert x%period==0 and y%period==0
        loops[x//period,y//period]+=1
    # No winding, slope or gcd is fed to this count.
    fwd=sum(k for v,k in loops.items() if v>(0,0))
    back=sum(k for v,k in loops.items() if v<(0,0))
    return dict(status='ok',segments=count,loops=[[x,y,k] for (x,y),k in sorted(loops.items())],
                total=sum(loops.values()),wrapping=fwd+back,forward=fwd,backward=back,
                signed=abs(fwd-back))



def base(n):
    x,y=grid(n)
    t=2*x+3*y
    return prepared(n)+[
        ('separate',-2*x+3*y+.137+.55*np.sin(3*TAU*x)+.61*np.cos(2*TAU*y),-2,3),
        ('one-extra-pair',3*t-np.sin(TAU*t),6,9),
        ('one-zero-fold',3*x-.5+.25*np.sin(3*TAU*x)+.01*np.cos(TAU*y),3,0),
        ('two-zero-pair',.13*np.sin(TAU*(2*x-3*y)),0,0),
        ('constant',.13+0*x+0*y,0,0),
        ('singular-touch',.25*(1-np.cos(TAU*x))+0*y,0,0),
        ('negative',-8*x-12*y+.137,-8,-12),
        ('pure-vertical',0*x-13*y+.2,0,-13),
        ('boundary',31*x+32*y+.07,31,32)]


def held(n):
    x,y=grid(n)
    X=x+.081*np.sin(TAU*(y+.12))
    Y=y+.073*np.cos(2*TAU*X)
    out=[]
    for a,b in [(-17,29),(30,-18),(-32,-32),(32,0),(0,-31),(0,0),(-14,21),(23,23)]:
        w=a*X+b*Y+.23
        out.extend([('sheared',w,a,b),
                    ('mixed',a*x+b*y+.8*np.sin(TAU*(3*x-2*y))+
                     .26*np.cos(TAU*(9*x+5*y))+.04*np.sin(TAU*(21*x-7*y)),a,b),
                    ('folded',a*x+b*y+.23-.25*np.sin(TAU*(a*x+b*y+.23)),a,b)])
    return out


def separate(n):
    x,y=grid(n)
    ripples=[0,.05*np.sin(TAU*x)+.035*np.cos(TAU*y),
             .35*np.sin(2*TAU*x)+.31*np.cos(3*TAU*y),
             .55*np.sin(3*TAU*x+.12)+.15*np.cos(5*TAU*x)+
             .61*np.cos(2*TAU*y+.07)-.14*np.sin(4*TAU*y)]
    return [(f'separate-{j}',a*x+b*y+.137+r,a,b)
            for a,b in itertools.product([-3,-2,-1,1,2,3],repeat=2) for j,r in enumerate(ripples)]


def compare(case,noise=0.,trace=True):
    name,p,a,b=case
    if noise:
        p=p+np.random.default_rng(12721).uniform(-noise,noise,p.shape)
    samples=p%1.
    result=dict(name=name,n=len(samples),noise=noise,labels=[a,b],reference=math.gcd(a,b))
    if trace:
        result['external']=observe(samples)
        result['flip']=observe(samples,True).get('signed')
    for kind in ('cuts','phase'):
        try:
            g=currents(samples,kind)
        except ValueError:
            result[kind]=[None,0.]
            continue
        z=contact(*probe(g))
        result[kind]=winding(z)
        if kind=='cuts':
            result['reuse']=winding(z*np.exp(-2j*TAU*np.arange(M)/M))[0]
    return result


def summary(rows):
    out={k:sum(r[k][0]==r['reference'] for r in rows) for k in ('cuts','phase')}
    out.update(total=len(rows),reuse=sum(r.get('reuse')==r['reference']-2 for r in rows),
               min_gap=min(r['cuts'][1] for r in rows),
               unresolved=sum(r['cuts'][0] is None for r in rows))
    if 'external' in rows[0]:
        out.update(external=sum(r['external'].get('signed')==r['reference'] for r in rows),
                   ext_reject=sum(r['external']['status']!='ok' for r in rows),
                   raw=sum(r['external'].get('wrapping')==r['reference'] for r in rows),
                   flipped=sum(r['flip']==r['reference'] for r in rows))
    return out


def smooth(p,ticks):
    # A genuinely evolving circle field for the full-step version.
    # In lattice.py heat acts on signed edges. Here it acts on their
    # potential, via conservative local updates on the complex phase lift.
    n=len(p)
    g=currents(p,'phase')
    phi=p%1.
    rows=[]
    for t in range(max(ticks)+1):
        if t in ticks:
            q=observe(phi)
            rows.append([t,q.get('loops'),q.get('signed'),float(np.max(abs(g)))])
        if t==max(ticks):
            break
        phi=phi+(g[0]-np.roll(g[0],1,axis=0)+g[1]-np.roll(g[1],1,axis=1))/(8*n)
        g=.5*g+.125*(np.roll(g,1,1)+np.roll(g,-1,1)+np.roll(g,1,2)+np.roll(g,-1,2))
    return rows


def variants(case):
    name,p,a,b=case
    g=currents(p)
    q,r=probe(g)
    noise=np.exp(1j*np.random.default_rng(931).uniform(0,TAU,M))
    src=contact(q,r)
    last=np.arange(K,K+M)
    n=len(p)
    no_mix=g[:,0,0,None]+np.zeros((2,M))
    # Reusing raw contact outputs without reading the degree.
    copied=np.angle(src[::M//256])/TAU
    nx,ny=grid(256)
    reinput=copied[:,None]+6*ny
    recirculate=contact(*probe(currents(reinput)))
    bad=probe(currents(p,'unsigned'))
    q2=q.copy()
    q2[1]=0
    drift=np.array([[1.],[-1.]])
    waves={'nominal':src,'unsigned':contact(*bad),
           'without_mixing':contact(no_mix,no_mix*last/M),
           'without_y':contact(q2,np.array([r[0],0*r[0]])),
           'no_quadrature':src.real+0j,'inverted_quadrature':src.conj(),
           'large_offset':contact(q,r,offset=.1),'zero_offset':contact(q,r,offset=0.),
           'drift_small':contact(q+1e-7*drift,r+1e-7*drift*last/M),
           'drift_large':contact(q+1e-4*drift,r+1e-4*drift*last/M),
           'later_drift':contact(q+1e-4*drift,r+1e-4*drift*(last+128*M)/M),
           'sensor_small':src+noise*D/8,'sensor_large':src+noise*2*D,
           'later_lap':contact(*probe(g,K+M+937)),
           'short_clock':contact(*probe(g,4096)),
           'coarse_output':src[::M//256],
           'relaunch_with_six':recirculate}
    return dict(name=name,labels=[a,b],reference=math.gcd(a,b),
                new_target=math.gcd(math.gcd(a,b),6),
                controls={k:winding(z) for k,z in waves.items()})


def contact_only():
    # Separate algebraic unit test of the ideal contact, NOT an end-to-end
    # run. Here alone the test fixture specifies ideal currents directly.
    s=np.arange(M)/M
    worst=2.
    hits=total=0
    examples=[]
    for a in range(-B,B+1):
        for b in range(-B,B+1):
            q=np.array([a,b])[:,None]
            z=contact(q,q*s)
            w,gap=winding(z)
            worst=min(worst,gap)
            total+=1
            hits+=int(w==math.gcd(a,b))
            if w!=math.gcd(a,b):
                examples.append([a,b,w])
    extra=[]
    for a,b in [(41,42),(70,71),(72,73),(90,91),(128,129),(181,182),(400,401)]:
        q=np.array([a,b])[:,None]
        extra.append([a,b,*winding(contact(q,q*s))])
    return dict(total=total,hits=hits,worst=worst,fail=examples,outside=extra)


def relax_for_relay(z,ticks):
    # A further experiment. Each phase advances by 1/4 of the difference
    # of neighboring edge increments. Evaluate the summed convolution,
    # without reading a total winding or constructing a carrier.
    u=np.angle(z)/TAU
    if ticks:
        v=np.angle(np.roll(z,-1)*z.conj())/TAU
        lam=.5+.5*np.cos(TAU*np.arange(len(u))/len(u))
        kernel=np.ones(len(u))*ticks
        kernel[1:]=(1-lam[1:]**ticks)/(1-lam[1:])
        div=(v-np.roll(v,1))*.25
        # Exact telescoping kills the zero mode of this divergence.
        kernel[0]=0
        u+=np.fft.ifft(kernel*np.fft.fft(div)).real
    return u


def relay(case):
    name,p,a,b=case
    src=contact(*probe(currents(p)))
    x,y=grid(256)
    rows=[]
    for m in (0,16,256,4096,65536,2*M*M):
        u=relax_for_relay(src,m)
        sample=u[::M//256]
        z=np.exp(1j*TAU*sample)
        new=contact(*probe(currents(sample[:,None]+6*y)))
        rows.append([m,winding(z)[0],winding(new)[0]])
    return [name,a,b,math.gcd(a,b),math.gcd(math.gcd(a,b),6),rows]


def run():
    groups={}
    for n in (24,48,96,192,256):
        groups['test-'+str(n)]=[compare(c) for c in base(n)+held(n)]
    groups['separate']=[compare(c) for c in separate(192)]
    for delta in (.002,.04,.12,.25):
        groups['noise-'+str(delta)]=[compare(c,delta,False) for c in base(192)+held(192)]
    ticks=[0,8,16,24,*range(25,33),40,64,96,160,320,512]
    waves={name:smooth(p,ticks) for name,p,a,b in base(192)[:7]}
    controls=[variants(c) for c in base(192)+held(192)]
    relay_checks=[relay(c) for c in base(192)+held(192)]
    oversize=[]
    for a,b in ((101,102),(128,129),(211,211),(400,401),(8192,0)):
        qs=np.array([a,b])[:,None]
        oversize.append([a,b,*[winding(contact(qs,qs*(np.arange(m)/m)))[0] for m in (M,8*M)]])
    return dict(revision=REV,clock=dict(B=B,M=M,K=K,D=D),
                summary={name:summary(r) for name,r in groups.items()},trials=groups,
                phase_flow=waves,controls=controls,relay=relay_checks,
                ideal=contact_only(),refined=oversize)


if __name__=='__main__':
    print(json.dumps(run(),indent=1,allow_nan=False))
