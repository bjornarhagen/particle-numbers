"""Exploratory falsification, continuous composition and independent crossing checks."""
import json
import math
from itertools import product
import numpy as np
from trials import alt,score,waves,winding,perturb
from model import chain,unit,TAU
from fused import R,mixed,output,gate,add,subtract,Mixer


def ray(z):
    """Count signed intersections with a tilted positive ray. No angles or rounds."""
    z=z*(.796-.427j)
    v=np.roll(z,-1,axis=-1)
    cross=z.real*v.imag-z.imag*v.real
    return (((z.imag<=0)&(v.imag>0)&(cross>0)).sum(axis=-1)
           -((z.imag>0)&(v.imag<=0)&(cross<0)).sum(axis=-1))


def grid():
    # Labels from integer closure only, independent of phase routines.
    triples=np.array([(a,b,c) for a,b,c in product(range(-11,12),repeat=3)
                      if a+b+c in (0,24)])
    bits=triples.sum(axis=1)//24
    z=np.exp(1j*TAU*triples.cumsum(axis=-1)/24)
    count=0
    worst=0.
    for first in range(0,len(z),40):
        x=z[first:first+40,None,:]
        y=z[None,:,:]
        a=bits[first:first+40,None]
        b=bits[None,:]
        q=gate(x,y)
        expected=1-a*b
        assert np.array_equal(ray(q),expected)
        assert np.array_equal(winding(q),expected)
        err=abs(q[...,1]-R*(-1j)**(a+b)).max()
        worst=max(worst,float(err))
        count+=expected.size
    return dict(triples=len(bits),one=int(bits.sum()),pairs=count,worst=worst)


def audit_bounds(n,d,eps=.0001,eta=.05):
    # Triangle inequality estimates, no fitting to simulations.
    m=2*math.cos(.49*math.pi)
    v=2*d*d
    def next_error(u):
        e=2*u
        assert e<m
        return 2*e/m+d*d/(2*(m-e)**2)
    b=next_error(v)
    c=next_error(b)
    loss=n*(c+eps)+eta
    theta=math.asin(loss)/math.pi
    return dict(vertices=v,bisectors=b,mix=c,error=loss,
                lower_radius=math.sin(math.pi/12)-loss,max_step=5/12+theta)


def transfer(n,count,d,rng):
    a,b,c=np.tile(list(product([0,1],repeat=3)),(count,1)).T
    x,y,z=[waves(k,n,rng) for k in (a,b,c)]
    ab=1-a*b
    # Changes of input amplitudes, global phases and relative contact locations.
    first=gate(x,y,d)
    error=float(abs(first[...,1]-R*(-1j)**(a+b)).max())
    expected=gate(1j*x,np.roll(-y,1,axis=-1))
    assert np.array_equal(ray(expected),ab)
    # Disturb every multiplication and every connecting sample.
    def hardware(u,v):
        f=unit(mixed(u,v,d),d)
        p=np.ones(len(f),complex)
        for step in f.T:
            p=perturb(p*step,rng,.0001)
        return perturb(output(p,n),rng,.05)
    link=hardware(x,y)
    second=hardware(link,z)
    both=hardware(hardware(link,x),hardware(link,y))
    todo=[(link,ab),(second,1-ab*c),(both,a^b)]
    marks=[]
    q=link
    w=ab.copy()
    for _ in range(32):
        q=hardware(q,q)
        w=1-w
        marks.append(score(q,w)['valid'])
    for q,w in todo:
        assert np.array_equal(ray(q),w)
    return dict(n=len(a),changed_origin=int((ray(expected)==ab).sum()),max_error=error,
                wire=score(*todo[0]),two=score(*todo[1]),xor=score(*todo[2]),min32=min(marks))


def controls():
    a,b=np.array(list(product([0,1],repeat=2))).T
    x=alt(a,3)
    y=alt(b,3)
    goal=1-a*b
    def table(v):
        report=score(v,goal)
        # Undefined entries excluded from the interpretation of the raw list.
        report['raw']=ray(v).tolist()
        return report
    ref={str(t):table(gate(x,y,ref=np.exp(1j*TAU*t))) for t in
         (1/3,.375,.38,.4,5/12,.45,.49,.5,.51)}
    x=alt([0],3)
    y=x.conj()
    weak=output(chain(mixed(x,y,0)/2),3)
    damaged=weak.copy()
    damaged[:,1]+=.002
    strong=gate(x,y)
    strong[:,1]+=.002
    wrong=alt([1],3)
    u=wrong.copy()
    u[0,1]*=np.exp(1j*TAU*.011)
    assert int(winding(u)[0])==0
    return dict(references=ref,weak=score(weak,1),weak_size=float(abs(weak[0,1])),
                damaged=score(damaged,1),restored=score(strong,1),
                crossed_input=score(gate(u,wrong),0))


def numbers():
    rng=np.random.default_rng(7773239)
    a,b=np.tile(list(product(range(-3,4),repeat=2)),(48,1)).T
    x,y=[waves(k,8,rng) for k in (a,b)]
    out={}
    for name,method,reverse,ans in [('plus',add,subtract,a+b),('minus',subtract,add,a-b)]:
        good=abs(ans)<=3
        boundary=abs(ans)==4
        overflow=abs(ans)>4
        v=method(x,y)
        assert np.array_equal(ray(v[good]),ans[good])
        noisy=perturb(method(x[good],y[good],.0001),rng,.05)
        recovered=reverse(noisy,y[good],.0001)
        assert np.array_equal(ray(recovered),a[good])
        out[name]=dict(correct=score(v[good],ans[good]),
                       noisy=score(noisy,ans[good]),reverse=score(recovered,a[good]),
                       antipodal=score(v[boundary],ans[boundary]),
                       overflow=score(v[overflow],ans[overflow]))
    return out


def trajectory(dt,d):
    rng=np.random.default_rng(606741)
    m=14
    values=['000','001','011','010','110','111','101','100','000']
    triples=[[int(i) for i in s] for s in values]
    stack=[]
    for bits in triples:
        x=np.stack([waves(np.full(m,u),3,rng) for u in bits],axis=1)
        x[0]=np.stack([alt([u],3)[0] for u in bits])
        x[1]=x[0]
        x[1,1]=np.flip(x[1,1]).conj()
        x[2]=x[0]
        if not bits[0]:
            x[2,0]=x[2,0].conj()
        assert np.all(winding(x)==bits)
        stack.append(x)
    gate1=Mixer(m,3,rng,d)
    gate2=Mixer(m,3,rng,d)
    times=(4,8,16,32,64,128,256,512)
    saved={round(t/dt):t for t in times}
    stats={str(t):[0,0,0,0.] for t in times}
    for i,((a,b,c),target) in enumerate(zip(triples,stack)):
        old=stack[i-1] if i else target
        desired=1-(1-a*b)*c
        final=gate(gate(target[:,0],target[:,1],d),target[:,2],d)
        for k in range(1,round(512/dt)+1):
            tau=(k-1)*dt
            if tau<4:
                f=.5-.5*math.cos(math.pi*tau/4)
                current=(1-f)*old+f*target
            else:
                current=target
            z=np.stack((gate1.output(),current[:,2]),axis=1)
            gate2.step(z,dt)
            gate1.step(current[:,:2],dt)
            if k in saved:
                row=stats[str(saved[k])]
                out=gate2.output()
                w=score(out,desired)
                row[0]+=score(gate1.output(),1-a*b)['valid']
                row[1]+=w['hits']
                row[2]+=w['valid']
                row[3]=max(row[3],float(abs(out-final).max()))
                for obj in (gate1,gate2):
                    assert all((h>=0).all() for h in (obj.r,obj.h,obj.g))
    return dict(n=m*len(stack),times=stats)


def run():
    rng=np.random.default_rng(98551)
    return dict(grid=grid(),bounds3=audit_bounds(3,.001),bounds256=audit_bounds(256,.0001),
                short=transfer(3,256,.001,rng),long=transfer(256,32,.0001,rng),
                challenges=controls(),arithmetic=numbers(),
                ideal=trajectory(.1,0.),finite=trajectory(.1,.001),refined=trajectory(.05,.001))


if __name__=='__main__':
    print(json.dumps(run(),indent=1,allow_nan=False))
