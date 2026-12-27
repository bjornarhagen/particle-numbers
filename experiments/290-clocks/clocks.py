"""290. Timing and profile contributions on 287's linear interpolation."""
import csv
from fractions import Fraction as Q
from pathlib import Path

HERE=Path(__file__).resolve().parent
SRC=HERE if (HERE/"fits.csv").is_file() else HERE.parent/"287-passage"
OUT=[]
CHECKS=[]


def read(name):
    with (SRC/(name+".csv")).open(newline="") as f:
        yield from csv.DictReader(f)


def test(key,p):
    CHECKS.append((key,int(p)))


def split(hl,ll,hh,lh):
    # First letter labels the profile, second the time.
    timing=((hh-hl)+(lh-ll))/2
    shape=((hl-ll)+(hh-lh))/2
    assert timing+shape==hh-ll
    return timing,shape


def at(data,t):
    if t in data:
        return data[t]
    i=max(q for q in data if q<t)
    j=min(q for q in data if q>t)
    return data[i]+(t-i)*(data[j]-data[i])/(j-i)


def side(name,p,tick,samples,events):
    k=32 if name in ("profile","clock") else int(name[1:])
    m=128 if name=="clock" else 2*k
    probe="d"+str(p)
    event=events.get((name,probe))
    if event is None or min(float(event["A"]),float(event["D"]))<=0:
        return None
    assert int(event["ticks"])==tick+p
    if any(int(row["ticks"])==tick+p for (g,label),row in events.items()
           if g==name and not label.startswith("d")):
        return None
    values=[]
    for j in (0,1):
        row=samples[name,probe,j]
        assert int(row["ticks"])==tick+p
        if int(row["crossings"])!=1 or float(row["minabs"])<=1.e-10:
            return None
        n=int(row["lower"])
        a,b,c,d=[Q(float(row[h])) for h in "abcd"]
        assert a<0 and b<0<c and d>0
        values.append({Q(n+i,m):v for i,v in enumerate([a,b,c,d],-1)})
        if j==0:
            T=(n+b/(b-c))/m
            assert float(T)==float(event["T"])
    u,v=values
    contrast={q:k*k*(v[q]-u[q]) for q in u.keys()&v.keys()}
    if not contrast or not min(contrast)<=T<=max(contrast):
        return None
    assert float(at(contrast,T))==float(event["B"])
    return T,contrast


def compare(name,p,lo,hi):
    pref=f"{name}_{p}_"
    ok=lo and hi and lo[0]>hi[0] and min(lo[1])<=hi[0] and max(hi[1])>=lo[0]
    test(pref+"range",bool(ok))
    if not ok:
        return None
    l,L=lo
    h,H=hi
    span=l-h
    dv=Q(p,5000000)
    hh,hl=at(H,h),at(H,l)
    lh,ll=at(L,h),at(L,l)
    change=hh-ll
    timing,shape=split(hl,ll,hh,lh)
    test(pref+"speed",3*dv<span<6*dv and 7*dv<10*change<20*dv)
    test(pref+"swap",min(hh,lh,-ll,-hl)>max(0,change/5))
    test(pref+"timing",10*abs(shape)<3*change)
    test(pref+"endpoints",5*max(abs(hl-ll),abs(hh-lh))<2*change)
    test(pref+"positive",shape>0)
    slopes=[]
    roots=[]
    for profile in [L,H]:
        knots=sorted({h,l}|{q for q in profile if h<q<l})
        zeros=set()
        for a,b in zip(knots,knots[1:]):
            x,y=at(profile,a),at(profile,b)
            slopes.append((y-x)/(b-a))
            if x*y<=0 and x!=y:
                zeros.add(a+(b-a)*x/(x-y))
        roots.append(zeros.pop() if len(zeros)==1 else None)
    test(pref+"slopes",all(-Q(1,2)<v<-Q(3,25) for v in slopes))
    moved=detect=False
    extra=[None]*4
    if None not in roots:
        yl,yh=roots
        u=(yl+yh)/2
        left,right=at(L,u),at(H,u)
        moved=10*abs(yl-yh)<3*span
        detect=(1000*abs(yl-yh)>3*span and left*right<0 and
                1000*min(abs(left),abs(right))>change)
        extra=[yl,yh,left,right]
    test(pref+"movement",moved)
    test(pref+"resolve",detect)
    OUT.append([name,p,l,h,ll,lh,hl,hh,change,timing,shape,min(slopes),max(slopes),*extra])
    return shape/change if change else None

def save(name,header,rows):
    with (HERE/(name+".csv")).open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(header.split())
        w.writerows(rows)


def main():
    samples={(r["grid"],r["probe"],int(r["j"])):r for r in read("samples")
             if int(r["j"])<2}
    events={(r["grid"],r["probe"]):r for r in read("events")}
    fits={r["grid"]:int(r["ticks"]) for r in read("fits")}
    ratios={2000:{},8000:{}}
    for g in ("n16","n32","n64","f32","f64","clock","profile"):
        for p in ratios:
            l,h=(side(g,t,fits[g],samples,events) if g in fits else None for t in [-p,p])
            ratios[p][g]=compare(g,p,l,h)
        a,b=[v[g] for v in ratios.values()]
        test(g+"_spans",a is not None and b is not None and 25*abs(a-b)<2)
    for p,row in ratios.items():
        test(str(p)+"_fine",None not in [row["n64"],row["f64"]] and
             row["n64"]*row["f64"]>0)
        test(str(p)+"_all",None not in row.values() and
             (max(row.values())<0 or min(row.values())>0))
    test("pure",split(Q(-1),Q(-1),Q(1),Q(1))==(2,0))
    test("opposed",split(Q(9,10),Q(-11,10),Q(11,10),Q(-9,10))==(Q(1,5),2))
    save("clocks","grid ticks TL TH LL LH HL HH delta timing shape slope_min slope_max "
         "YL YH bL bH",OUT)
    save("controls","test pass",CHECKS)
    print("290 comparisons",len(OUT),"misses",[k for k,v in CHECKS if not v])


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
