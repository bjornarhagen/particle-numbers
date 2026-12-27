"""Independent comparison with 287 in integer step coordinates."""
from pathlib import Path
from fractions import Fraction as F
import argparse
import csv

BASE=Path(__file__).resolve().parent
SOURCE=BASE if (BASE/"samples.csv").exists() else BASE.parent/"287-passage"


def table(file,where=SOURCE):
    with (where/(file+".csv")).open(newline="") as f:
        return list(csv.DictReader(f))


def sign(v):
    return int(v>0)-int(v<0)


def check(details):
    rows=table("clocks",BASE)
    outcomes=table("controls",BASE)
    decisions={r["test"]:int(r["pass"]) for r in outcomes}
    results={(r["grid"],int(r["ticks"])):r for r in rows}
    assert len(decisions)==len(outcomes) and len(rows)==len(results)
    def need(key,ok):
        assert decisions.pop(key)==int(ok),(key,ok)
    data={(r["grid"],r["probe"],r["j"]):r for r in table("samples")}
    events={(r["grid"],r["probe"]):r for r in table("events")}
    fit={r["grid"]:int(r["ticks"]) for r in table("fits")}
    grids=dict(n16=(16,32),n32=(32,64),n64=(64,128),f32=(32,64),
               f64=(64,128),clock=(32,128),profile=(32,64))
    fractions={}
    for g,(k,m) in grids.items():
        def load(step):
            tag=f"d{step}"
            event=events.get((g,tag))
            if g not in fit or event is None or float(event["A"])<=0 or float(event["D"])<=0:
                return None
            velocity=fit[g]+step
            if any(int(events[g,i]["ticks"])==velocity for i in
                   ("low","mid","high","left","right","anchor")):
                return None
            assert velocity==int(event["ticks"])
            samples=[]
            for j in ["0","1"]:
                r=data[g,tag,j]
                assert int(r["ticks"])==velocity
                if r["crossings"]!="1" or float(r["minabs"])<=1e-10:
                    return None
                samples.append((int(r["lower"]),list(map(lambda c:F(float(r[c])),"abcd"))))
            n,x=samples[0]
            i,y=samples[1]
            T=n-x[1]/(x[2]-x[1])
            assert x[1]<0<x[2] and y[1]<0<y[2]
            assert float(T/m)==float(event["T"])
            def value(t):
                s=int(t)
                def interp(a,y):
                    if t==s:
                        return y[s+1-a]
                    return y[s+1-a]*(s+1-t)+y[s+2-a]*(t-s)
                return (interp(i,y)-interp(n,x))*k**2
            u,v=max(n,i)-1,min(n,i)+2
            if not u<=T<=v:
                return None
            assert float(value(T))==float(event["B"])
            return T,u,v,value

        for p in (8000,2000):
            key=f"{g}_{p}_"
            lo,hi=load(-p),load(p)
            ok=(lo is not None and hi is not None and
                max(lo[1],hi[1])<=hi[0]<lo[0]<=min(lo[2],hi[2]))
            need(key+"range",ok)
            if not ok:
                fractions[g,p]=None
                continue
            row=results.pop((g,p))
            def match(tag,val):
                assert (row[tag]=="" if val is None else F(row[tag])==val),(g,p,tag,val)
            t0,t1=hi[0],lo[0]
            dt=(t1-t0)/m
            match("TL",t1/m)
            match("TH",t0/m)
            grid=[t0]+[F(j) for j in range(int(t0)+1,int(t1)+1) if j<t1]+[t1]
            L,H=lo[-1],hi[-1]
            a,b,c,d=L(t1),L(t0),H(t1),H(t0)
            z=d-a
            fixed=(c-a+d-b)/2
            timing=z-fixed
            assert timing==((b-a)+(d-c))/2
            for tag,val in zip("LL LH HL HH delta shape timing".split(),[a,b,c,d,z,fixed,timing]):
                match(tag,val)
            v=F(p,5_000_000)
            need(key+"speed",3<dt/v<6 and F(7,10)<z/v<2)
            need(key+"swap",5*min(b,d,-a,-c)>max(0,z))
            need(key+"positive",fixed>0)
            need(key+"timing",abs(fixed)<z*F(3,10))
            need(key+"endpoints",abs(c-a)<2*z/5 and abs(d-b)<2*z/5)

            slopes=[]
            zeros=[]
            for fn in (L,H):
                zset=set()
                for s,t in zip(grid,grid[1:]):
                    rise=(fn(t)-fn(s))/(t-s)
                    slopes.append(m*rise)
                    if rise:
                        root=t-fn(t)/rise
                        if s<=root<=t:
                            zset.add(root)
                zeros.append(next(iter(zset)) if len(zset)==1 else None)
            match("slope_min",min(slopes))
            match("slope_max",max(slopes))
            need(key+"slopes",min(slopes)>-F(1,2) and max(slopes)<-F(3,25))
            moves=resolved=False
            vals=[None]*4
            if None not in zeros:
                yl,yh=zeros
                mid=(yl+yh)/2
                u,w=L(mid),H(mid)
                shift=abs(yl-yh)/(t1-t0)
                moves=shift<F(3,10)
                resolved=(shift>F(3,1000) and sign(u)*sign(w)==-1 and
                          min(abs(u),abs(w))>z/1000)
                vals=[yl/m,yh/m,u,w]
            for tag,val in zip(["YL","YH","bL","bH"],vals):
                match(tag,val)
            need(key+"movement",moves)
            need(key+"resolve",resolved)
            fractions[g,p]=fixed/z if z else None
            if details:
                print(g,p,"fraction",float(fixed/z) if z else None)
        x,y=fractions[g,2000],fractions[g,8000]
        need(g+"_spans",x is not None and y is not None and abs(x-y)<F(2,25))
    for p in [2000,8000]:
        for label,group in [("fine",["n64","f64"]),("all",grids)]:
            signs={sign(fractions[g,p] or 0) for g in group}
            need(str(p)+"_"+label,signs=={1} or signs=={-1})
    for label,fn in [("pure",lambda s,t:-t),
                     ("opposed",lambda s,t:s-F(t,10))]:
        timing=sum((fn(i,-1)-fn(i,1) for i in [-1,1]),F(0))/2
        frozen=fn(1,-1)*fn(1,1)<0 and fn(-1,-1)*fn(-1,1)<0
        need(label, (timing==2 and frozen) if label=="pure" else
             (timing==F(1,5) and not frozen and fn(1,-1)-fn(-1,1)==F(11,5)))
    assert not decisions and not results
    print("290 checked",len(rows),len(outcomes),"misses",
          [r["test"] for r in outcomes if r["pass"]=="0"])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    arg=argparse.ArgumentParser()
    arg.add_argument("--details",action="store_true")
    check(arg.parse_args().details)
