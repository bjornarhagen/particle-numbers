"""287. Axial lead estimates under a change in launch speed."""
from fractions import Fraction as Q
from pathlib import Path
import csv
import math
import sys

import numpy as np

BASE=Path(__file__).resolve().parent
if not (BASE/"centre.py").exists():
    sys.path.insert(0,str(BASE.parent/"281-centre"))
import centre


RUNS=dict(n16=(9,16,32,96),n32=(9,32,64,96),n64=(9,64,128,96),
          f32=(5,32,64,96),f64=(5,64,128,96),
          clock=(9,32,128,96),profile=(9,32,64,192))
TICKS=10**7
HELD=(-8000,-2000,2000,4000,8000,16000)
HEADERS={
    "samples":"grid probe ticks j init end minabs crossings lower a b c d x0 x1 y0 y1 i0 i1 t tc",
    "events":"grid probe ticks T C A B D degree c d cc dc first firstc knot radius lead gap",
    "fits":"grid coarse_ticks v0 vlin vcubic ticks kappa kappac df ratio",
    "controls":"test pass"}
OUT={table:[] for table in HEADERS}
RADIAL={}


def flag(test,ok):
    OUT["controls"].append((test,int(ok)))


def sgn(x):
    return int(x>0)-int(x<0)


def clock(vals):
    a,b,c,d=map(float,vals)
    z=(d-3*c+3*b-a)/6
    y=(a-2*b+c)/2
    x=(c-a)/2-z
    good=min(x,x+y,x+2*y+3*z)>0
    lo,hi=0.,1.
    for _ in range(55):
        t=(lo+hi)*.5
        if b+t*(x+t*(y+t*z))<0:
            lo=t
        else:
            hi=t
    return (lo+hi)*.5,good


def shape(times,k):
    a,b,c=[(times[0]-times[r*k//8])*64/(r*r) for r in (1,2,3)]
    return ((15*a-6*b+c)/10,64*(13*a-16*b+3*c)/24)


def trial(name,probe,tick):
    style,k,m,dr=RUNS[name]
    if dr not in RADIAL:
        centre.recheck.DR=1/dr
        RADIAL[dr]=centre.recheck.radial()
    x,y,z=centre.run((name,style,k,m,dr,tick/TICKS,1,2,6.375),RADIAL[dr],[])
    prefix=name+"_"+probe+"_"
    times=[]
    cubics=[]
    valid=True
    monotone=True
    margins=True
    for j,r in enumerate(y.T):
        roots=np.flatnonzero(r[1:]*r[:-1]<0)
        margin=float(np.min(abs(r)))
        base=(name,probe,tick,j,r[0],r[-1],margin,len(roots))
        margins &= margin>1e-10
        if len(roots)!=1 or r[0]>=0 or r[-1]<=0 or not 0<roots[0]<len(r)-2:
            OUT["samples"].append((*base,*([""]*13)))
            valid=False
            continue
        n=int(roots[0])
        vals=r[n-1:n+3]
        u=Q(float(r[n]))/(Q(float(r[n]))-Q(float(r[n+1])))
        t=(4*m+n+u)/m
        h,ok=clock(vals)
        monotone &= ok
        tc=(4*m+n+h)/m
        more=[""]*6
        if j==0:
            more=[x[n,1],x[n+1,1],y[n,1],y[n+1,1],z[n].imag,z[n+1].imag]
            def scale(p,q):
                return k*k*((1-u)*Q(float(p))+u*Q(float(q)))
            A,B,D=[scale(*more[i:i+2]) for i in [0,2,4]]
            C=m*(Q(float(r[n+1]))-Q(float(r[n])))
        times.append(t)
        cubics.append(tc)
        OUT["samples"].append((*base,n+4*m,*vals,*more,float(t),tc))
    flag(prefix+"brackets",valid)
    flag(prefix+"margins",margins)
    if not valid:
        return None
    flag(prefix+"bernstein",monotone)
    deg=sgn(D)*(sgn(A)-sgn(B))
    first=times[0]-times[1]
    firstc=cubics[0]-cubics[1]
    flag(prefix+"event",5.93<times[0]<6.11 and C>2 and A>1 and D>.3)
    flag(prefix+"identity",first*B>0)
    c,d=shape(times,k)
    cc,dc=shape(cubics,k)
    j=min(range(len(times)),key=times.__getitem__)
    gap=min((v-u if i>=j else u-v) for i,(u,v) in enumerate(zip(times,times[1:])))
    lead=times[0]-times[j]
    OUT["events"].append((name,probe,tick,float(times[0]),float(C),float(A),float(B),
                           float(D),deg,float(c),float(d),cc,dc,float(first),firstc,
                           j,j/k,float(lead),float(gap)))
    return dict(c=c,d=d,cc=cc,dc=dc,first=first,firstc=firstc,j=j,lead=lead,
                gap=gap,deg=deg)

def roundtick(v):
    return math.floor(v*TICKS+Q(1,2))


def calibrate(name):
    k=RUNS[name][1]
    initial=[9570000,9610000,9650000]
    coarse=[trial(name,p,tick) for p,tick in zip(["low","mid","high"],initial)]
    if None in coarse:
        return None
    for key in ("c","cc"):
        a,b,c=[u[key] for u in coarse]
        flag(name+"_start_"+key,a<b<c and a<0<c)
    a,b,c=[u["c"] for u in coarse]
    if len({a,b,c})!=3:
        return None
    v0=(957*b*c/((a-b)*(a-c))+961*a*c/((b-a)*(b-c))+965*a*b/((c-a)*(c-b)))/1000
    if not Q(956,1000)<v0<Q(966,1000):
        return None
    mid=roundtick(v0)
    l,r=mid-3000,mid+3000
    left,right=trial(name,"left",l),trial(name,"right",r)
    if left is None or right is None:
        return None
    roots={}
    slopes={}
    for key in ("c","cc"):
        a,b=left[key],right[key]
        flag(name+"_bracket_"+key,a<0<b)
        if a==b:
            return None
        slopes[key]=(b-a)*TICKS/(r-l)
        roots[key]=(l*b-r*a)/((b-a)*TICKS)
        flag(name+"_slope_"+key,.3<slopes[key]<.6)
    v,vc=roots.values()
    flag(name+"_clock_gap",abs(v-vc)<.0002)
    if not (.956<v<.966 and .956<vc<.966):
        return None
    tick=roundtick(v)
    anchor=trial(name,"anchor",tick)
    if anchor is None:
        return None
    flag(name+"_intercept",abs(anchor["c"])<3e-6)
    d=anchor["d"]
    flag(name+"_quartic",.0005<d<.0013 and .0005<anchor["dc"]<.0013)
    flag(name+"_unique",not set(tick+q for q in HELD).intersection(initial+[l,r,tick]))
    slope=slopes["c"]
    values={}
    for offset in HELD:
        label="d"+str(offset)
        hit=trial(name,label,tick+offset)
        if hit is None:
            return None
        prefix=name+"_"+label+"_"
        j=hit["j"]
        lead=hit["lead"]
        values[offset]=lead
        flag(prefix+"graph",hit["gap"]>Q(1,10**11))
        flag(prefix+"sign", (0<j<2*k and hit["deg"]==0) if offset>0 else
             (j==0 and hit["deg"]==2))
        flag(prefix+"clock",hit["first"]*hit["firstc"]>0)
        if offset>0:
            cpred=slope*offset/TICKS
            eps=.1 if k==64 else .2
            flag(prefix+"radius",d>0 and cpred>0 and
                 abs(j/k/math.sqrt(cpred/(2*d))-1)<eps)
            flag(prefix+"lead",d>0 and cpred>0 and
                 abs(4*d*lead/cpred**2-1)<eps)
            if k==64:
                norm=hit["c"]*j**2/k**2
                flag(prefix+"rival",norm>0 and abs(lead/norm-Q(1,2))<.075)
    ratio=float(values[16000]/values[2000]) if values[2000] else None
    if k==64:
        flag(name+"_growth",ratio is not None and 50<ratio<80)
    OUT["fits"].append((name,mid,float(v0),float(v),vc,tick,float(slope),
                        slopes["cc"],float(d),ratio))
    return tick,coarse[1]["deg"]


def main():
    info={}
    for name in RUNS:
        info[name]=calibrate(name)
        flag(name+"_ready",info[name] is not None)
        print("287",name,info[name],flush=True)
    if all(info.values()):
        a,b,c=[info[x][0] for x in ("n16","n32","n64")]
        flag("speed_order",a<b<c)
        flag("speed_contract",abs(c-b)<14000 and 5*abs(c-b)<3*abs(b-a))
        flag("degree_change",info["n16"][1]!=info["n64"][1])
        for key,t in [("f32",b),("f64",c)]:
            flag(key+"_shift",0<info[key][0]-t<4000)
        flag("clock_shift",abs(info["clock"][0]-b)<5000)
        flag("profile_shift",abs(info["profile"][0]-b)<400)
    for key,rows in OUT.items():
        with (BASE/(key+".csv")).open("w",newline="") as f:
            w=csv.writer(f,lineterminator="\n")
            w.writerow(HEADERS[key].split())
            w.writerows(rows)
    print("287 failed tests",[name for name,ok in OUT["controls"] if not ok])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
