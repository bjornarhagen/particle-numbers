"""287. Reconstruct the controls from saved samples or independent evolution."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction as F
from math import isfinite
from pathlib import Path
import sys

import numpy as np

BASE=Path(__file__).resolve().parent
SCALE=10_000_000
GRIDS={p+str(k):(s,k,2*k,96) for p,s,L in [("n",9,[16,32,64]),("f",5,[32,64])]
       for k in L}
GRIDS.update(clock=(9,32,128,96),profile=(9,32,64,192))


def source_files():
    for path in (BASE,BASE.parent/"59-recheck",BASE.parent/"281-centre"):
        sys.path.insert(0,str(path))
    import recheck
    if (BASE/"history.py").is_file():
        import history
    else:
        from importlib.util import spec_from_file_location,module_from_spec
        spec=spec_from_file_location("history",BASE.parent/"281-centre"/"check.py")
        history=module_from_spec(spec)
        spec.loader.exec_module(history)
    return recheck,history


def close(a,b,eps=2e-8):
    assert isfinite(float(a)) and isfinite(float(b)) and abs(float(a)-float(b))<eps,(a,b,eps)


def values(label):
    with (BASE/(label+".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def indexed(label,*keys):
    rows=values(label)
    def key(r):
        return tuple(r[n] for n in keys) if len(keys)>1 else r[keys[0]]
    data={key(r):r for r in rows}
    assert len(data)==len(rows)
    return data


def sign(n):
    return int(n>0)-int(n<0)


def polynomial(a,b,c,d):
    # Endpoint derivatives and the remaining derivative control ordinate.
    left=(-2*a-3*b+6*c-d)/6
    right=(a-6*b+3*c+2*d)/6
    center=3*(c-b)-left-right
    start,end=0.,1.
    for _ in range(52):
        t=(start+end)/2
        u=1-t
        value=3*b*(1+t)*u*(2-t)+3*c*(1+t)*t*(2-t)-a*t*u*(2-t)-d*t*u*(1+t)
        if value>0:
            end=t
        else:
            start=t
    return (start+end)/2,min(left,right,center)>0


def fit(z,k):
    # Divided differences at the three squared radii.
    u,v,w=[(z[0]-z[j])*k*k/(j*j) for j in [k//8,k//4,3*k//8]]
    first=(v-u)*64/3
    second=((w-v)*64/5-first)*8
    return u-first/64+second/1024,5*second/64-first


class Verify:
    def __init__(self,replay,details):
        self.replay=replay
        self.details=details
        self.events=indexed("events","grid","probe")
        self.fits=indexed("fits","grid")
        self.checks=indexed("controls","test")
        self.misses=[]
        self.samples=defaultdict(list)
        for row in values("samples"):
            self.samples[row["grid"],row["probe"]].append(row)
        if replay:
            self.radial,self.history=source_files()
            self.profiles={}

    def test(self,name,result):
        assert int(self.checks.pop(name)["pass"])==int(result),(name,result)
        if not result:
            self.misses.append(name)

    def compute(self,key,tick):
        s,k,m,dr=GRIDS[key]
        if dr not in self.profiles:
            self.radial.DR=1/dr
            self.profiles[dr]=self.radial.radial()
        config=(s,k,m,dr,tick/SCALE,1,2,51/8)
        field,_=self.history.evolution(config,self.profiles[dr])
        return field

    def read(self,name,label,tick):
        _,k,m,_=GRIDS[name]
        if self.replay:
            changes=self.compute(name,tick)
        rows=self.samples.pop((name,label))
        prefix=name+"_"+label+"_"
        assert len(rows)==2*k+1
        linear=[]
        alt=[]
        margin_ok=bern=True
        for j,r in enumerate(rows):
            assert int(r["ticks"])==tick and int(r["j"])==j
            lo,end,low=map(float,(r["init"],r["end"],r["minabs"]))
            assert 0<=low<=min(abs(lo),abs(end))
            nr=int(r["crossings"])
            usable=nr==1 and lo<0<end and bool(r["lower"])
            if self.replay:
                wave=changes[1][:,j]
                low2=np.min(np.abs(wave))
                for u,v in zip([wave[0],wave[-1],low2],[lo,end,low]):
                    close(u,v)
                assert (low>1e-10)==(low2>1e-10)
                assert sign(wave[0])==sign(lo) and sign(wave[-1])==sign(end)
                hits=np.where(np.signbit(wave[1:])!=np.signbit(wave[:-1]))[0]
                assert len(hits)==nr
                assert usable==(nr==1 and lo<0<end and 1<=hits[0]<=len(wave)-3)
            margin_ok &= low>1e-10
            if not usable:
                continue
            n=int(r["lower"])
            assert 4*m<n<51*m//8-1
            q=[float(r[ch]) for ch in "abcd"]
            if self.replay:
                i=n-4*m
                assert hits[0]==i
                raw=list(map(float,wave[i-1:i+3]))
                for a,b in zip(raw,q):
                    close(a,b)
                q=raw
            a,b,c,d=q
            assert a<0 and b<0 and c>0 and d>0
            if not self.replay:
                assert min(map(abs,q))>=low
            frac=F(b)/(F(b)-F(c))
            root=(n+frac)/m
            p,ok=polynomial(a,b,c,d)
            bern &= ok
            other=(n+p)/m
            linear.append(root)
            alt.append(other)
            close(root,r["t"],2e-8 if self.replay else 1e-13)
            close(other,r["tc"],2e-8 if self.replay else 1e-13)
            if not j:
                pts=[float(r[h+u]) for h in "xyi" for u in "01"]
                if self.replay:
                    X,Y,I=changes
                    raw=[float(t[l]) for t in [X[:,1],Y[:,1],I.imag] for l in (i,i+1)]
                    for old,new in zip(pts,raw):
                        close(old,new)
                    pts=raw
                C=(F(c)-F(b))*m
                A,B,D=[k*k*(F(pts[h])*F(c)-F(pts[h+1])*F(b))/(F(c)-F(b))
                       for h in [0,2,4]]
            else:
                assert not any(r[h+u] for h in "xyi" for u in "01")
        good=len(linear)==len(rows)
        self.test(prefix+"brackets",good)
        self.test(prefix+"margins",margin_ok)
        if not good:
            return None
        self.test(prefix+"bernstein",bern)
        self.test(prefix+"event",C>2 and D>.3 and A>1 and 5.93<linear[0]<6.11)
        near=linear[0]-linear[1]
        nc=alt[0]-alt[1]
        self.test(prefix+"identity",B!=0 and sign(B)==sign(near))
        degree=sign(D)*(sign(A)-sign(B))
        c,d=fit(linear,k)
        c3,d3=fit(alt,k)
        peak=linear.index(min(linear))
        ordered=[linear[:peak+1][::-1],linear[peak:]]
        gap=min(b-a for seq in ordered for a,b in zip(seq,seq[1:]))
        lead=linear[0]-linear[peak]
        row=self.events.pop((name,label))
        assert int(row["ticks"])==tick and int(row["degree"])==degree
        assert int(row["knot"])==peak
        for key,t in zip("T first firstc lead gap radius".split(),
                         [linear[0],near,nc,lead,gap,peak/k]):
            close(t,row[key],2e-8 if self.replay else 1e-13)
        for key,t in zip("A B C D c d cc dc".split(),[A,B,C,D,c,d,c3,d3]):
            close(t,row[key],2e-5 if self.replay else 2e-10)
        return (c,c3,d,d3,peak,degree,near,nc,gap,lead)

    def check_grid(self,name):
        k=GRIDS[name][1]
        points=[9570000,9610000,9650000]
        first=[self.read(name,p,v) for p,v in zip(["low","mid","high"],points)]
        if None in first:
            return None
        for j,key in enumerate(["c","cc"]):
            x,y,z=[r[j] for r in first]
            self.test(name+"_start_"+key,min(y-x,z-y,-x,z)>0)
        x,y,z=[r[0] for r in first]
        if len({x,y,z})<3:
            return None
        d1=40000/(y-x)
        d2=(40000/(z-y)-d1)/(z-x)
        estimate=(9570000-d1*x+d2*x*y)/SCALE
        if not F(956,1000)<estimate<F(966,1000):
            return None
        v0=int(self.samples[name,"left"][0]["ticks"])+3000
        if not self.replay:
            assert -F(1,2)<=SCALE*estimate-v0<F(1,2)
        l=self.read(name,"left",v0-3000)
        h=self.read(name,"right",v0+3000)
        if l is None or h is None:
            return None
        slopes=[]
        roots=[]
        for j,key in enumerate(["c","cc"]):
            u,v=l[j],h[j]
            self.test(name+"_bracket_"+key,u<0<v)
            if u==v:
                return None
            slope=(v-u)*SCALE/6000
            slopes.append(slope)
            roots.append(F(v0,SCALE)-(v+u)/(2*slope))
            self.test(name+"_slope_"+key,.3<slope<.6)
        self.test(name+"_clock_gap",abs(roots[0]-roots[1])<.0002)
        if min(roots)<=.956 or max(roots)>=.966:
            return None
        anchor=int(self.samples[name,"anchor"][0]["ticks"])
        if not self.replay:
            assert -F(1,2)<=SCALE*roots[0]-anchor<F(1,2)
        center=self.read(name,"anchor",anchor)
        if center is None:
            return None
        self.test(name+"_intercept",abs(center[0])<3e-6)
        d=center[2]
        self.test(name+"_quartic",min(center[2:4])>.0005 and max(center[2:4])<.0013)
        hold=[-8000,-2000,2000,4000,8000,16000]
        self.test(name+"_unique",all(anchor+t not in points+[anchor,v0-3000,v0+3000]
                                      for t in hold))
        measured={}
        for t in hold:
            label=f"d{t}"
            hit=self.read(name,label,anchor+t)
            if hit is None:
                return None
            pref=f"{name}_{label}_"
            c,_,_,_,j,deg,near,nc,gap,lead=hit
            measured[t]=lead
            self.test(pref+"graph",gap*10**11>1)
            self.test(pref+"sign", (j,deg)==(0,2) if t<0 else
                      deg==0 and 0<j<2*k)
            self.test(pref+"clock",sign(near)==sign(nc) and near!=0)
            if t>0:
                rise=slopes[0]*F(t,SCALE)
                tol=F(1,10 if k==64 else 5)
                sq=F(j*j,k*k)
                valid=d>0 and rise>0
                self.test(pref+"radius",valid and
                          (1-tol)**2*rise<sq*2*d<(1+tol)**2*rise)
                self.test(pref+"lead",valid and
                          (1-tol)*rise**2<lead*4*d<(1+tol)*rise**2)
                if k==64:
                    self.test(pref+"rival",17*c*sq<40*lead<23*c*sq)
        short=measured[2000]
        long=measured[16000]
        if k==64:
            self.test(name+"_growth",50*short<long<80*short)
        fitrow=self.fits.pop(name)
        assert int(fitrow["coarse_ticks"])==v0 and int(fitrow["ticks"])==anchor
        for key,v in zip("v0 vlin vcubic kappa kappac df".split(),[estimate,*roots,*slopes,d]):
            close(v,fitrow[key],2e-5 if self.replay else 2e-10)
        if short:
            if self.replay:
                close(long,F(float(fitrow["ratio"]))*short)
            else:
                close(long/short,fitrow["ratio"],1e-11)
        else:
            assert fitrow["ratio"]==""
        return anchor,first[1][5]

    def run(self):
        n=len(self.checks)
        res={}
        for key in GRIDS:
            res[key]=self.check_grid(key)
            self.test(key+"_ready",res[key] is not None)
            if self.details:
                print("287 replay" if self.replay else "287 saved",key,res[key],flush=True)
        if None not in res.values():
            ticks={g:r[0] for g,r in res.items()}
            u=ticks["n32"]-ticks["n16"]
            v=ticks["n64"]-ticks["n32"]
            self.test("speed_order",min(u,v)>0)
            self.test("speed_contract",abs(v)<min(14000,.6*abs(u)))
            self.test("degree_change",res["n64"][1]!=res["n16"][1])
            for scale in ["32","64"]:
                t=ticks["n"+scale]
                self.test("f"+scale+"_shift",t<ticks["f"+scale]<t+4000)
            for tag,span in [("profile",400),("clock",5000)]:
                self.test(tag+"_shift",abs(ticks["n32"]-ticks[tag])<span)
        assert not self.samples and not self.events and not self.fits and not self.checks
        print("287 verified",n,"misses",self.misses)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    arg=argparse.ArgumentParser()
    arg.add_argument("--details",action="store_true")
    arg.add_argument("--replay",action="store_true")
    args=arg.parse_args()
    Verify(False,args.details).run()
    if args.replay:
        Verify(True,args.details).run()
