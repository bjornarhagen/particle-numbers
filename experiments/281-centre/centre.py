"""281. Aligned quadrant, two stencils, exact times of the linear axial interpolation."""
import csv
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent
if not (HERE/"recheck.py").is_file():
    sys.path.insert(0,str(HERE.parent/"59-recheck"))
import recheck


def specs():
    for stencil in (5,9):
        for k in (16,32,64):
            yield f"s{stencil}_{k}",stencil,k,2*k,96,.97,2,12,9
    for k in (32,64):
        yield f"fast_{k}",9,k,256,96,.97,1,6,6.125
    yield "radial",9,32,64,192,.97,2,12,9
    for speed in (90,75):
        yield f"v{speed}",9,32,64,96,speed/100,2,12,9


def factor(x,y,v,g,scale):
    gm=(1-v*v)**(-.5)
    x=x*gm
    r=np.hypot(x,y)
    u=r*scale-.5
    j=np.floor(u).astype(int)
    assert j.max()+2<len(g)
    t=u-j
    a,b,c,d=[g[np.maximum(j+i,-1-j-i)] for i in (-1,0,1,2)]
    s=(d-3*c+3*b-a)/6
    p=(a-2*b+c)/2
    m=(c-a)/2-s
    val=b+t*(m+t*(p+t*s))
    slope=scale*(m+t*(2*p+3*t*s))
    z=x+1j*y
    return val*z,-gm*v*(val+z*slope*x/np.where(r==0,1,r))


def launch(nx,ny,k,v,g,scale):
    field=np.empty((nx+2,ny+2),dtype=np.complex128)
    velocity=np.empty_like(field)
    y=(np.arange(-1,ny+1,dtype=float)/k)[None,:]
    for l in range(0,nx+2,96):
        r=min(l+96,nx+2)
        x=(np.arange(l-1,r-1,dtype=float)/k)[:,None]
        a,da=factor(x+6,y,v,g,scale)
        b,db=factor(x-6,y,-v,g,scale)
        field[l:r]=a*b
        velocity[l:r]=a*db+b*da
    reflect(field)
    reflect(velocity)
    return field,velocity


def reflect(u):
    u[1,:].imag=0
    u[:,1].imag=0
    u[0,:]=u[2,:].conj()
    u[:,0]=u[:,2].conj()

def acceleration(u,stencil,k):
    z=u[1:-1,1:-1]
    val=(u[:-2,1:-1]+u[2:,1:-1])+(u[1:-1,:-2]+u[1:-1,2:])
    if stencil==9:
        val*=4
        val+=(u[:-2,:-2]+u[2:,2:])+(u[:-2,2:]+u[2:,:-2])
        val-=20*z
        val*=k*k/6
    else:
        val-=4*z
        val*=k*k
    val+=(1-np.abs(z)**2)*z
    return val


def corners(z):
    a=np.minimum(z[1:],z[:-1])
    return np.minimum(a[:,1:],a[:,:-1])


def margins(u,v):
    # In mixed-real cells require I definite in the open quadrant.
    # Demand positive I if the cell touches either axis.
    real=np.maximum(corners(np.minimum(u.real,v.real)),
                    corners(-np.maximum(u.real,v.real)))
    p,q=np.minimum(u.imag,v.imag),-np.maximum(u.imag,v.imag)
    for a in (p,q):
        a[0,:]=np.inf
        a[:,0]=np.inf
    a,b=corners(p),corners(q)
    b[:,0]=-np.inf
    b[0,:]=-np.inf
    allcells=np.maximum(real,np.maximum(a,b))
    low=float(allcells.min())
    assert np.isfinite(low)
    return low,int(np.count_nonzero(allcells<=1.e-10))


def run(spec,g,slabs):
    tag,s,k,m,dr,speed,w,h,T=spec
    steps=round(T*m)
    nx,ny=w*k,h*k
    dt=1/m
    curr,prev=launch(nx+steps,ny+steps,k,speed,g,dr)
    # In the interior form the previous layer, then reuse the same update.
    prev[1:-1,1:-1]=(curr[1:-1,1:-1]-dt*prev[1:-1,1:-1]+
                       .5*dt*dt*acceleration(curr,s,k))
    xt=[]
    yt=[]
    diag=[]
    for n in range(steps+1):
        rect=curr[1:nx+2,1:ny+2]
        if n>=4*m:
            xt.append(rect[:,0].real.copy())
            yt.append(rect[0,:].real.copy())
            diag.append(rect[1,1])
        if n>5.75*m and speed==.97:
            slabs.append((tag,n,*margins(rect,prev[1:nx+2,1:ny+2])))
        if n==steps:
            break
        M,J=curr.shape
        update=prev[:M-1,:J-1]
        interior=update[1:,1:]
        interior[:]=2*curr[1:-1,1:-1]-interior+(dt*dt)*acceleration(curr,s,k)
        reflect(update)
        prev,curr=curr,update
    return np.array(xt),np.array(yt),np.array(diag)

def when(n,f,m):
    a,b=map(lambda x:Fraction.from_float(float(x)),f[n:n+2])
    return (4*m+n+a/(a-b))/m


def axes(a,axis,tag,m,out):
    assert np.all(np.isfinite(a))
    times=[]
    for j,f in enumerate(a.T):
        roots=np.flatnonzero(f[:-1]*f[1:]<0).tolist()
        base=(tag,axis,j,float(f[0]),float(f[-1]),float(abs(f).min()))
        if not roots:
            out.append((*base,0,"","","",""))
        hits=[]
        for i,n in enumerate(roots,1):
            t=when(n,f,m)
            out.append((*base,i,n+4*m,float(f[n]),float(f[n+1]),float(t)))
            hits.append(t)
        times.append(hits)
    return times


def loop(x,y,d,z):
    a=np.array([x,d+1j*z,y,d-1j*z,x])
    if not x or not y or not z:
        return None
    return round(np.angle(a[1:]/a[:-1]).sum()/np.pi)


def centers(tag,m,k,x,y,diag,tx,ty,out,record):
    crossing=np.flatnonzero(x[:-1,0]*x[1:,0]<0).tolist()
    data=[]
    for i,n in enumerate(crossing):
        t=when(n,x[:,0],m)
        assert t==tx[0][i]==ty[0][i]
        ratio=float(t*m-(4*m+n))
        def row(j):
            return x[j,0],x[j,1],y[j,1],diag[j].real,diag[j].imag
        l,r=np.array(row(n)),np.array(row(n+1))
        _,a,b,d,z=l+ratio*(r-l)
        A,B,D=k*k*a,k*k*b,k*k*z
        C=m*(r[0]-l[0])
        degree=int(np.sign(D)*(np.sign(A)-np.sign(B)))
        turn=loop(a,b,d,z)
        record(f"{tag}_loop{i+1}", turn==degree and turn is not None and
               loop(a,b,d,-z)==-turn)
        def shift(times):
            if len(times[1])<=i:
                return None
            return float((times[1][i]-t)*k*k)
        dx,dy=map(shift,(tx,ty))
        record(f"{tag}_offset{i+1}",dx is not None and dy is not None and
               dx*A*C<0 and dy*B*C<0)
        out.append((tag,i+1,4*m+n,*l,*r,float(t),C,A,B,D,degree,turn,dx,dy))
        data.append((float(t),C,A,B,D,degree))
    return data


def nth(times,i):
    return [a[i] if len(a)>i else None for a in times]


def increasing(values):
    return all(b is None or (a is not None and b-a>Fraction(1,10**11))
               for a,b in zip(values,values[1:]))


def last(a,k):
    f=a[-1]
    return [(j+f[j]/(f[j]-f[j+1]))/k
            for j in np.flatnonzero(f[1:]*f[:-1]<0)]

def evaluate(spec,x,y,tx,ty,evt,slabs,record):
    tag,s,k,m,dr,speed,w,h,T=spec
    if speed!=.97:
        record(tag+"_event", (not evt) if speed==.75 else
               (len(evt)==1 and evt[0][-1]==2))
        return
    record(tag+"_center_count",len(evt)==(2 if T==9 else 1))
    ranges=[[(5.94,6.04),(2.8,4),(3,6),(.001,.06),(.4,1.2)],
            [(8.2,8.45),(-.9,-.35),(.1,.4),(.01,.1),(.02,.15)]]
    for i,r in enumerate(ranges[:2 if T==9 else 1]):
        record(tag+f"_center{i+1}",len(evt)>i and evt[i][-1]==0 and
               all(a<v<b for v,(a,b) in zip(evt[i],r)))
    record(tag+"_sample",min(abs(x).min(),abs(y).min())>1.e-10)
    for axis,a,times in [("x",x,tx),("y",y,ty)]:
        first=nth(times,0)
        second=nth(times,1)
        record(tag+"_"+axis+"_negative",a[0].max()<0)
        record(tag+"_"+axis+"_limit",all(len(v)<=2 for v in times))
        ok=True
        for j in range(len(times)-1):
            alpha=first[j:j+2]
            beta=[u for u in second[j:j+2] if u is not None]
            if beta and (None in alpha or min(beta)-max(alpha)<=Fraction(1,10**11)):
                ok=False
        record(tag+"_"+axis+"_overlap",ok)
        record(tag+"_"+axis+"_second",increasing(second))
        end=a[7*m//4:,-1]
        record(tag+"_"+axis+"_edge",(end.min()>0 if axis=="x" else end.max()<0))
    record(tag+"_x_first",all(len(t)>0 for t in tx) and increasing(nth(tx,0)[::-1]))
    first=nth(ty,0)
    J=min(range(len(ty)),key=lambda j:first[j] if first[j] is not None else 100)
    record(tag+"_y_first",0<J<len(ty)-1 and increasing(first[:J+1][::-1]) and
           increasing(first[J:]))
    tf=ty[J][0] if ty[J] else Fraction(100)
    tc=ty[0][0] if ty[0] else Fraction(100)
    record(tag+"_lead",1<J/k<2.5 and .003<float(tc-tf)<.015)
    caught=any(tf<Fraction(n,m)<tc for n in range(4*m,round(T*m)+1))
    if T<9:
        record(tag+"_sampled",caught)
    record(tag+"_exclude",all(r[3]==0 for r in slabs if r[0]==tag))
    if T==9:
        xx,yy=last(x,k),last(y,k)
        record(tag+"_six9",len(xx)==1 and len(yy)==2 and abs(xx[0]-1.49)<.08
               and abs(yy[0]-3.12)<.12 and abs(yy[1]-11.47)<.10)
    return {"first":float(tc),"fold":float(tf),"second":evt[1][0] if len(evt)>1 else 100,
            "lead":float(tc-tf),"sampled":caught,"events":evt}

def compare(results,record):
    main=[results[f"s{s}_{k}"] for s in (5,9) for k in (16,32,64)
          if not (s==9 and k==16)]
    missing=sum(not r["sampled"] for r in main)
    record("one_miss",missing>0)
    record("all_miss",missing==len(main))
    for s in (5,9):
        for key in ("first","fold","second","lead"):
            a,b,c=[results[f"s{s}_{k}"][key] for k in (16,32,64)]
            record(f"s{s}_{key}_refine",max(a,b,c)<20 and abs(c-b)<min(
                abs(b-a),.0015 if key=="lead" else .008))

    fine=[results[name] for name in ("s5_64","s9_64","fast_64")]
    record("common",max(v["fold"] for v in fine)<min(v["first"] for v in fine))
    for j in range(1,5):
        vals=[e["events"][0][j] for e in fine if e["events"]]
        record("spread_"+"CABD"[j-1],len(vals)==3 and
               max(vals)-min(vals)<.2*min(map(abs,vals)))
    u,v=results["radial"],results["s9_32"]
    record("radial_clocks",all(max(u[k],v[k])<20 and abs(u[k]-v[k])<.0002
                                for k in ("first","second","fold")))
    record("radial_curvature",len(u["events"])==len(v["events"])==2 and
           all(abs(a[3]-b[3])<.001 for a,b in zip(u["events"],v["events"])))
    record("synthetic",loop(1,-1,0,2)==2 and loop(1,-1,0,-2)==-2 and loop(1,1,2,2)==0)


def save(file,header,rows):
    with (HERE/file).open("w",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def main():
    axisrows=[]
    evtrows=[]
    slabs=[]
    controls=[]
    data={}
    radial={}
    def record(name,test):
        controls.append((name,int(test)))
    for spec in specs():
        tag,s,k,m,dr,*_=spec
        if dr not in radial:
            recheck.DR=1/dr
            radial[dr]=recheck.radial()
        x,y,diag=run(spec,radial[dr],slabs)
        tx=axes(x,"x",tag,m,axisrows)
        ty=axes(y,"y",tag,m,axisrows)
        evt=centers(tag,m,k,x,y,diag,tx,ty,evtrows,record)
        data[tag]=evaluate(spec,x,y,tx,ty,evt,slabs,record)
        print("281",tag,evt,flush=True)
    compare(data,record)
    save("axes.csv","case axis j start end minabs event lower L R time",axisrows)
    save("events.csv","case event lower c0 x0 y0 r0 i0 c1 x1 y1 r1 i1 time C A B D degree loop dx dy",evtrows)
    save("boxes.csv","case upper margin count",slabs)
    save("controls.csv","name passed",controls)
    print("281 misses",[name for name,v in controls if not v])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
