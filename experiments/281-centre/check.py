"""281 verifier. --replay also solves both fields from the radial samples."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction as Q
from math import isfinite
from pathlib import Path
import sys

import numpy as np

BASE=Path(__file__).resolve().parent
MIN=Q(1,10**10)
GAP=Q(1,10**11)


def configurations():
    # stencil, samples per unit x and time, radial sampling, speed, extents
    out={f"s{s}_{r}":(s,r,2*r,96,.97,2,12,9)
         for r in [16,32,64] for s in [5,9]}
    out.update(fast_32=(9,32,256,96,.97,1,6,6.125),
               fast_64=(9,64,256,96,.97,1,6,6.125),
               radial=(9,32,64,192,.97,2,12,9),
               v90=(9,32,64,96,.90,2,12,9),
               v75=(9,32,64,96,.75,2,12,9))
    return out


def initial(p,n,k,v,dr,g):
    # y first. Factor out the real radial product and take the time
    # derivative of gamma² (x²−(6−vt)²)−y²+2 i gamma x y directly.
    gam=1/np.sqrt(1-v*v)
    y=np.arange(0,p+1,dtype=float)[:,None]/k
    f=np.zeros((p+2,n+2),dtype=complex)
    vel=np.zeros_like(f)
    def lookup(X,s):
        r=np.sqrt(X*X+y*y)
        index=dr*r-.5
        j=np.floor(index).astype(int)
        assert j.max()+2<g.size
        z=index-j
        val=np.zeros_like(r)
        grad=np.zeros_like(r)
        for a in [-1,0,1,2]:
            idx=j+a
            b,c,d=(t for t in [-1,0,1,2] if t!=a)
            coeff=g[np.where(idx<0,-1-idx,idx)]/((a-b)*(a-c)*(a-d))
            val+=coeff*(z-b)*(z-c)*(z-d)
            grad+=coeff*((z-b)*(z-c)+(z-b)*(z-d)+(z-c)*(z-d))
        return val,grad*dr*s*gam*v*X/np.where(r!=0,r,1)
    for start in range(0,n+1,64):
        end=min(n+1,start+64)
        x=np.arange(start,end,dtype=float)[None,:]/k
        a,at=lookup(gam*(x+6),-1)
        b,bt=lookup(gam*(x-6),1)
        z=(gam**2*(x*x-36)-y*y)+2j*gam*x*y
        f[1:,1+start:1+end]=(a*b)*z
        vel[1:,1+start:1+end]=(at*b+a*bt)*z+12*gam**2*v*a*b
    return f,vel

def slab(a,b):
    def bottom(x,y):
        # Two-frame minimum along horizontal edges, then vertical.
        lo=np.minimum(x[:,:-1],y[:,1:])
        np.minimum(lo,x[:,1:],out=lo)
        np.minimum(lo,y[:,:-1],out=lo)
        return np.minimum(lo[1:],lo[:-1])
    sep=np.maximum(bottom(a.real,b.real),bottom(-a.real,-b.real))
    u,v=a.imag[1:,1:],b.imag[1:,1:]
    interior=np.maximum(bottom(u,v),bottom(-u,-v))
    np.maximum(sep[1:,1:],interior,out=sep[1:,1:])
    sep[0,0]=max(sep[0,0],min(u[0,0],v[0,0]))
    for z,g,h in [(sep[0,1:],u[0],v[0]),(sep[1:,0],u[:,0],v[:,0])]:
        lower=np.minimum(g,h)
        np.maximum(z,np.minimum(lower[1:],lower[:-1]),out=z)
    return float(sep.min()),int((sep<=1.e-10).sum())


def evolution(config,g):
    style,k,m,dr,v,W,H,T=config
    nsteps=round(m*T)
    p,n=k*H,k*W
    now,old=initial(p+nsteps,n+nsteps,k,v,dr,g)
    data=[]
    margins={}
    for j in range(nsteps+1):
        now[1,:]=now[1,:].real
        now[:,1]=now[:,1].real
        now[0,:]=now[2,:].conj()
        now[:,0]=now[:,2].conj()
        region=now[1:p+2,1:n+2]
        if j>=4*m:
            data.append((region[0].real.copy(),region[:,0].real.copy(),region[1,1]))
        if v==.97 and j>23*m//4:
            margins[j]=slab(region,old[1:p+2,1:n+2])
        if j==nsteps:
            break
        out=old[:now.shape[0]-1,:now.shape[1]-1]
        # Divergence form with independent stencil arithmetic.
        center=now[1:-1,1:-1]
        acc=(now[1:-1,2:]-center)+(now[1:-1,:-2]-center)
        acc+=now[2:,1:-1]-center
        acc+=now[:-2,1:-1]-center
        if style==9:
            acc*=4
            for x in [now[2:,2:],now[:-2,2:],now[2:,:-2],now[:-2,:-2]]:
                acc+=x-center
            acc/=6
        acc*=k*k
        acc+=(1-center.real**2-center.imag**2)*center
        dest=out[1:,1:]
        if j==0:
            dest[:]=center+dest/m+acc*(.5/m**2)
        else:
            dest[:]=center+(center-dest)+acc/m**2
        old,now=now,out
    return [np.asarray(v) for v in zip(*data)],margins

def records(name):
    with (BASE/(name+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def close(x,y,tol=2e-8):
    assert isfinite(x) and isfinite(y) and abs(x-y)<tol,(x,y,tol)


def sign(x):
    return int(x>0)-int(x<0)


def crossing(a,b,n,m):
    a=Q.from_float(float(a))
    b=Q.from_float(float(b))
    assert a*b<0
    return (n-a/(b-a))/m


def axes(tag,config,rows,fields):
    s,k,m,dr,speed,W,H,T=config
    results=[]
    for ax,dim in enumerate([k*W,k*H]):
        times=[]
        for j in range(dim+1):
            listed=rows.pop((tag,"xy"[ax],j))
            init,end,minimum=(float(listed[0][x]) for x in ("start","end","minabs"))
            assert 0<=minimum<=min(abs(init),abs(end))
            if fields is not None:
                vals=fields[ax][:,j]
                for a,b in [(init,vals[0]),(end,vals[-1]),(minimum,np.min(np.abs(vals)))]:
                    close(a,b)
                assert sign(init)==sign(vals[0]) and sign(end)==sign(vals[-1])
                assert (minimum<=1e-10)==(np.min(np.abs(vals))<=1e-10)
                blocks=np.nonzero(np.signbit(vals[:-1])!=np.signbit(vals[1:]))[0]+4*m
                assert list(blocks)==[int(r["lower"]) for r in listed if r["lower"]]
            roots=[]
            measured=[]
            for r in listed:
                assert [float(r[x]) for x in ("start","end","minabs")]==[init,end,minimum]
                if r["event"]=="0":
                    assert len(listed)==1 and all(not r[x] for x in ("lower","L","R","time"))
                    continue
                n=int(r["lower"])
                a,b=float(r["L"]),float(r["R"])
                assert 4*m<=n<round(T*m)
                assert int(r["event"])==1+len(roots)
                assert sign(a)==sign(init)*(-1)**len(roots)
                assert min(abs(a),abs(b))>=minimum
                t=crossing(a,b,n,m)
                assert not roots or t>roots[-1]
                close(float(t),float(r["time"]),1.e-13)
                roots.append(t)
                if fields is not None:
                    a2,b2=vals[n-4*m:n-4*m+2]
                    close(a,a2)
                    close(b,b2)
                    v=crossing(a2,b2,n,m)
                    close(float(t),float(v))
                    measured.append(v)
            assert sign(init)*(-1)**len(roots)==sign(end)
            if fields is None:
                times.append((init,end,minimum,roots))
            else:
                times.append((vals[0],vals[-1],min(abs(vals)),measured))
        results.append(times)
    return results

def turn(x,y,a,b):
    path=[(x,0),(a,b),(y,0),(a,-b)]*2
    val=0
    for (p,q),(r,s) in zip(path,path[1:]+path[:1]):
        if q<=0<s and p*s>q*r:
            val+=1
        elif s<=0<q and p*s<q*r:
            val-=1
    return val


def events(tag,config,data,rows,fields,check):
    _,k,m,*_=config
    assert data[0][0]==data[1][0]
    times=data[0][0][-1]
    assert len(rows)==len(times)
    result=[]
    for ix,(t,row) in enumerate(zip(times,rows)):
        n=int(t*m)
        assert int(row["lower"])==n and int(row["event"])==ix+1
        raw=[float(row[key+str(u)]) for u in range(2) for key in "cxyri"]
        if fields is not None:
            x,y,d=fields
            recent=[v for i in (n-4*m,n+1-4*m) for v in (x[i,0],x[i,1],y[i,1],d[i].real,d[i].imag)]
            for a,b in zip(raw,recent):
                close(a,b)
            raw=recent
        assert crossing(raw[0],raw[5],n,m)==t
        t0=t*m-n
        coeff=[Q.from_float(float(raw[i]))*(1-t0)+Q.from_float(float(raw[i+5]))*t0
               for i in range(5)]
        assert coeff[0]==0
        x,y,a,b=coeff[1:]
        A,B,D=k*k*x,k*k*y,k*k*b
        C=m*(Q.from_float(float(raw[5]))-Q.from_float(float(raw[0])))
        for v,key in zip([t,C,A,B,D],["time","C","A","B","D"]):
            close(float(v),float(row[key]),2.e-8 if key=="time" else 2.e-5)
        degree=sign(D)*(sign(A)-sign(B))
        assert int(row["degree"])==degree
        wind=turn(x,y,a,b)
        assert wind==int(row["loop"])
        check(f"{tag}_loop{ix+1}",wind==degree and turn(x,y,a,-b)==-wind)
        offsets=[]
        for ax,key in enumerate(["dx","dy"]):
            ts=data[ax][1][-1]
            if len(ts)<=ix:
                assert not row[key]
                offsets.append(0)
            else:
                dt=k*k*(ts[ix]-t)
                close(float(dt),float(row[key]),2.e-5)
                offsets.append(dt)
        check(f"{tag}_offset{ix+1}",offsets[0]*A*C<0 and offsets[1]*B*C<0)
        result.append((t,C,A,B,D,degree))
    return result

def inspect(tag,cfg,trace,event,slabs,test):
    s,k,m,dr,speed,width,height,T=cfg
    if speed!=.97:
        test(tag+"_event",len(event)==0 if speed==.75 else
             len(event)==1 and event[0][-1]==2)
        return
    total=2 if T>7 else 1
    test(tag+"_center_count",len(event)==total)
    brackets=[
        ((5.94,2.8,3,.001,.4),(6.04,4,6,.06,1.2)),
        ((8.2,-.9,.1,.01,.02),(8.45,-.35,.4,.1,.15))]
    for j,(lo,hi) in enumerate(brackets[:total]):
        test(tag+"_center"+str(j+1),j<len(event) and event[j][-1]==0 and
             all(a<v<b for a,v,b in zip(lo,event[j],hi)))
    test(tag+"_sample",all(t[2]>1.e-10 for row in trace for t in row))
    inf=Q(100)
    axes=[]
    for label,row in zip("xy",trace):
        test(tag+"_"+label+"_negative",all(t[0]<0 for t in row))
        test(tag+"_"+label+"_limit",all(len(t[-1])<=2 for t in row))
        a,b=zip(*[(ts+[inf,inf])[:2] for _,_,_,ts in row])
        ok=all(min(v,y)==inf or max(u,x)+GAP<min(v,y)
               for u,v,x,y in zip(a,b,a[1:],b[1:]))
        test(tag+"_"+label+"_overlap",ok)
        test(tag+"_"+label+"_second",all(x+GAP<y or x==y==inf for x,y in zip(b,b[1:])))
        boundary=row[-1]
        test(tag+"_"+label+"_edge",
             sign(boundary[1])==(1 if label=="x" else -1) and
             all(t<Q(23,4) for t in boundary[-1]))
        axes.append(a)
    x,y=axes
    test(tag+"_x_first",x[0]<inf and all(x[i-1]>x[i]+GAP for i in range(1,len(x))))
    j=y.index(min(y))
    valid=0<j<len(y)-1
    for i,(l,r) in enumerate(zip(y,y[1:])):
        valid&=l>r+GAP if i<j else r>l+GAP or r==l==inf
    test(tag+"_y_first",valid)
    fold,center=y[j],y[0]
    test(tag+"_lead",k<j<5*k/2 and .003<center-fold<.015)
    caught=(fold*m//1+1)<center*m
    if T<9:
        test(tag+"_sampled",caught)
    test(tag+"_exclude",all(count==0 for low,count in slabs.values()))
    if T==9:
        def positions(row):
            return [(j+abs(u)/(abs(u)+abs(v)))/k for j,((_,u,_,_),(_,v,_,_))
                    in enumerate(zip(row,row[1:])) if (u>0)!=(v>0)]
        a,b=map(positions,trace)
        test(tag+"_six9",len(a)==1 and len(b)==2 and
             1.41<a[0]<1.57 and 3<b[0]<3.24 and 11.37<b[1]<11.57)
    return ((center,fold,event[1][0] if len(event)>1 else inf,center-fold),caught,
            event[0][1:5] if event else None,tuple(t[3] for t in event))

def aggregate(z,test):
    hidden=[not z[f"s{s}_{r}"][1] for r in [16,32,64] for s in [5,9] if s!=9 or r!=16]
    test("one_miss",any(hidden))
    test("all_miss",all(hidden))
    for s in [9,5]:
        clocks=zip(*(z[f"s{s}_{r}"][0] for r in [16,32,64]))
        for j,(a,b,c) in enumerate(clocks):
            label=("first","fold","second","lead")[j]
            delta=abs(c-b)
            test(f"s{s}_{label}_refine",max(a,b,c)<20 and delta<abs(b-a) and
                 delta<(.008 if j!=3 else .0015))
    fine=[z[k] for k in ["s5_64","s9_64","fast_64"]]
    test("common",all(a[0][0]>b[0][1] for a in fine for b in fine))
    for j,char in enumerate("CABD"):
        v=[u[2][j] for u in fine if u[2] is not None]
        test("spread_"+char,len(v)==3 and 5*(max(v)-min(v))<min(map(abs,v)))
    u,v=z["radial"],z["s9_32"]
    test("radial_clocks",all(max(x,y)<20 and abs(x-y)<.0002 for x,y in zip(u[0][:3],v[0][:3])))
    test("radial_curvature",len(u[3])==len(v[3])==2 and
         all(abs(x-y)<.001 for x,y in zip(u[3],v[3])))
    test("synthetic",[turn(1,b,1+b,d) for b,d in [(-1,2),(-1,-2),(1,2)]]==[2,-2,0])


def tables():
    cases=configurations()
    axis=defaultdict(list)
    for r in records("axes"):
        assert r["case"] in cases and r["axis"] in ["x","y"]
        axis[r["case"],r["axis"],int(r["j"])].append(r)
    events=defaultdict(list)
    for r in records("events"):
        assert r["case"] in cases
        events[r["case"]].append(r)
    slabs=defaultdict(dict)
    for r in records("boxes"):
        tag,j=r["case"],int(r["upper"])
        assert tag in cases and j not in slabs[tag]
        m,n=float(r["margin"]),int(r["count"])
        assert isfinite(m) and n>=0 and (n>0)==(m<=1.e-10)
        slabs[tag][j]=m,n
    controls=records("controls")
    checks={r["name"]:int(r["passed"]) for r in controls}
    assert len(controls)==len(checks)
    return dict(axis),events,slabs,checks

def audit(replay,details):
    shape,events_by_case,boxes,checks=tables()
    verdict=checks.copy()
    summaries={}
    if replay:
        if not (BASE/"recheck.py").exists():
            sys.path.insert(0,str(BASE.parent/"59-recheck"))
        import recheck
        profiles={}
    def test(n,p):
        assert verdict.pop(n)==int(p),(n,p)
    for name,cfg in configurations().items():
        stencil,k,m,dr,speed,w,h,T=cfg
        margins=boxes[name]
        assert set(margins)==(set(range(23*m//4+1,round(T*m)+1)) if speed==.97 else set())
        state=None
        if replay:
            if dr not in profiles:
                recheck.DR=1/dr
                profiles[dr]=recheck.radial()
            state,computed=evolution(cfg,profiles[dr])
            assert computed.keys()==margins.keys()
            for j,(u,v) in computed.items():
                close(u,margins[j][0])
                assert v==margins[j][1],(name,j,v,margins[j])
            margins=computed
        traces=axes(name,cfg,shape,state)
        centers=events(name,cfg,traces,events_by_case[name],state,test)
        summaries[name]=inspect(name,cfg,traces,centers,margins,test)
        if details:
            print("281 replay" if replay else "281 tables",name,len(centers),
                  "events",len(margins),"slabs",flush=True)
    assert not shape
    aggregate(summaries,test)
    assert not verdict,verdict
    print("281 verified",len(checks),"misses",[k for k,v in checks.items() if not v])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli=argparse.ArgumentParser()
    cli.add_argument("--details",action="store_true")
    cli.add_argument("--replay",action="store_true")
    args=cli.parse_args()
    audit(False,args.details)
    if args.replay:
        audit(True,args.details)
