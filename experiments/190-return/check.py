"""Audit clocks and spatial predictions. Add --replay for independent fields and cells."""
from collections import defaultdict
import csv
from fractions import Fraction
import math
from pathlib import Path
from statistics import mean
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
FIRST = 1688
N = 3456
LEVELS = (.002,.005,.01)
M = Fraction(423503255033,2**39)
MODELS = ("travel","flat","separation","stencil","uncorrected","from32","from122")


def rows(name):
    path = HERE/(name+".csv")
    if not path.is_file() and name.endswith("182"):
        path = HERE.parent/"182-saddle"/(name[:-3]+".csv")
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def real(s):
    return float(s) if s!="" else None


def close(x,y,tol=1e-8):
    if x is None or y is None:
        return x is y
    return abs(x-y)<=tol


def old_history(record):
    curve = []
    changes = dict(token.split("=") for token in record["changes"].split())
    value = int(record["W1688"])
    for tick in range(FIRST,6001):
        value = int(changes.get(str(tick),value))
        curve.append(value)
    assert curve[-1]==int(record["W6000"])
    return np.asarray(curve)


def compare(left,right):
    off = np.flatnonzero(left!=right)
    count = np.count_nonzero((left[1:]==right[1:])&(left[:-1]!=right[:-1]))
    final = next(i+1 for i in range(len(left)-1,-1,-1) if left[i]==right[i])
    return off[0]+FIRST,count,final+FIRST


def distance(x,y):
    return abs((x-y+108)%216-108)


def event_list(text):
    result = {}
    for item in text.split():
        a,b = map(int,item.split("="))
        assert 0<=a<N and b in (-1,1) and a not in result
        result[a] = b
    return result


def clocks(rows0,p,b,last,c,off):
    values = {(s["label"],float(s["threshold"])):s for s in rows0}
    targets = {"source":b,"old":185}
    targets.update({str(j):8*j+4 for j in range(27)})
    assert len(rows0)==len(values)==3*len(targets)
    for threshold in LEVELS:
        anchor = real(values["source",threshold]["measured"])
        archive = real(c["depart"+str(round(threshold*1000))])
        old = real(values["old",threshold]["measured"])
        assert close(archive,old,.1)
        if threshold==.005:
            assert close(anchor,real(off["arrival_b"])) and close(old,real(off["arrival_185"]))
        for label,x in targets.items():
            r = values[label,threshold]
            assert int(r["power"])==p and float(r["x"])==x
            d = distance(x,b)
            assert float(r["distance"])==d
            assert int(r["direction"])==(-1 if (b-x)%216<108 and x!=b else 1)
            for key in ("measured","derivative"):
                assert not r[key] or 0<float(r[key])<=150
            eligible = label.isdigit() and 16<=d<=72 and anchor is not None and anchor+d<=151
            assert eligible==bool(int(r["eligible"]))
            preds = [None]*len(MODELS)
            if anchor is not None:
                lag = max(0,d-6)
                preds = (anchor+lag,anchor,last/40+lag,anchor+.4*lag,anchor+d,
                         anchor+max(0,distance(x,32)-6),anchor+max(0,distance(x,122)-6))
            assert all(close(real(r[k]),v) for k,v in zip(MODELS,preds,strict=True))
    return values


def summary(r):
    n = sum(bool(z["measured"]) for z in r)
    m = sum(bool(z["derivative"]) for z in r)
    errors = [abs(float(z["measured"])-float(z["derivative"])) for z in r
              if z["measured"] and z["derivative"]]
    return n,m,len(errors),sum(x<=1 for x in errors),mean(errors) if errors else None,max(errors,default=None)


def travel(r):
    good = [z for z in r if z["measured"]]
    print("travel",len(r),len(good),{k:mean(abs(float(z[k])-float(z["measured"])) for z in good)
                                      for k in MODELS if good and all(z[k] for z in good)})


def score_temporal(data):
    for level in LEVELS:
        tested = [z for z in data if 6<=int(z["power"])<=9 and float(z["threshold"])==level]
        for label in ("source","old"):
            subset = [z for z in tested if z["label"]==label]
            print("threshold",level,label,summary(subset))
            if label=="old":
                travel(subset)
        scores = [z for z in tested if z["label"].isdigit()]
        print("slots measured/forecast/joint/within 1, mean and max",summary(scores))
        ok = [r for r in scores if int(r["eligible"])]
        print("eligible by power",[sum(int(r["power"])==j for r in ok) for j in range(6,10)])
        travel(ok)
        for sign in (-1,1):
            travel([r for r in ok if int(r["direction"])==sign])


def roots(v,w):
    # Eliminate bond position and solve for the interpolation time.
    mask = np.ones(N,bool)
    for a,b in ((v.real,w.real),(v.imag,w.imag)):
        lo,hi = np.minimum(a,b),np.maximum(a,b)
        mask &= (np.minimum(lo,np.roll(lo,-1))<=1e-11)&(np.maximum(hi,np.roll(hi,-1))>=-1e-11)
    active = {}
    def cross(a,b):
        return a.real*b.imag-b.real*a.imag
    for j in np.flatnonzero(mask):
        k = (j+1)%N
        a,b = v[j],v[k]
        x,y = w[j]-a,w[k]-b
        A,B,C = cross(x,y),cross(a,y)+cross(x,b),cross(a,b)
        assert max(abs(A),abs(B),abs(C))>1e-14
        for r in np.roots([A,B,C]):
            if abs(r.imag)>1e-8 or r.real < -1e-8 or r.real>1+1e-8:
                continue
            t = r.real
            l,h = a+t*x,b+t*y
            if (l.conjugate()*h).real>0:
                continue
            assert abs(l)>1e-12 and abs(h)>1e-12 and 0<t<1
            assert abs(cross(l,h))<1e-10 and abs(2*A*t+B)>1e-12
            assert j not in active
            active[j] = 1 if 2*A*t+B>0 else -1
    return active


def simulate(q,watch):
    central = q==M
    ix = np.arange(N)
    s = np.minimum(ix%128+.5,127.5-ix%128)/64
    pulse = 10*s**3-15*s**4+6*s**5
    standard = pulse*np.isin(ix//128,[0,1,9,16,17,19])
    unit = 11/(5*standard.std())
    gain = unit*(standard-standard.mean())
    gain[128:256] += unit*float(q-1)*pulse[128:256]
    a,b = np.ones(N),np.zeros(N)
    c,d = a.copy(),-gain*(4003/160000)
    if central:
        r,t = np.zeros(N),np.zeros(N)
        prior_r,prior_t = r.copy(),t.copy()
        prior_t[128:256] = -unit*(4003/160000)*pulse[128:256]
        tangent = np.empty((601,N),complex)
    seen = {}
    w = []
    data = np.empty((601,N),complex)

    def update(now,last,force):
        lap = (np.roll(now,-1)+np.roll(now,1)-2*now)*256
        return now+((3997/4000)*(now-last)+(lap+force)/1600)*(4000/4003)

    for n in range(6001):
        if n%10==0:
            data[n//10] = a+1j*b
            if central:
                tangent[n//10] = r+1j*t
        if n in watch:
            seen[n] = r+1j*t if central else roots(c+1j*d,a+1j*b)
        if not central and n>=FIRST:
            z = np.roll(b,-1)
            y = a*z-b*np.roll(a,-1)
            count = np.count_nonzero((b<=0)&(z>0)&(y>0))
            count -= np.count_nonzero((b>0)&(z<=0)&(y<0))
            w.append(count)
        if n==6000:
            break
        f = 1-(a*a+b*b)
        if central:
            grad = 2*(a*r+b*t)
            prior_r,r = r,update(r,prior_r,f*r-grad*a)
            prior_t,t = t,update(t,prior_t,f*t-grad*b)
        c,a = a,update(a,c,a*f)
        d,b = b,update(b,d,b*f)
    return data,(tangent if central else np.array(w)),seen


def diagnostics(field,tangent,sign):
    j = np.argmin(abs(field[32:-32]))+32
    if not 32<j<160:
        return [None]*6
    a,b,c = abs(field[j-1:j+2])**2
    first,second = (c-a)/2,(a+c)/2-b
    if second<=0 or not 0<b-first*first/(4*second)<2/3:
        return [None]*6
    k = sign*math.sqrt((b-first*first/(4*second))/2)
    x = j-first/(2*second)
    y = np.interp(x,np.arange(193),field)
    z = (np.arange(193)-x)/16
    phase = 1j*sign*y/abs(y)*(np.cos(k*z)+1j*np.sin(k*z))
    root = math.sqrt(1-3*k*k)
    value = np.linalg.eigvalsh([[-1.5*root**2,math.sqrt(6)*k*root],
                               [math.sqrt(6)*k*root,root**2/2-4*k*k]])[-1]
    side = np.tanh(root*z/math.sqrt(2))
    dip = phase*(root*side-1j*math.sqrt(2)*k)
    c = 3*math.sqrt(2)*k*root/(1.5*root**2+value)
    mode = phase*(c*side+1j)/np.cosh(root*z/math.sqrt(2))
    def cos(v):
        return abs((tangent*v.conj()).real.sum())/np.linalg.norm(v)/np.linalg.norm(tangent)
    error = np.linalg.norm(dip-field)/np.linalg.norm(field)
    return (x-96)/16,k,abs(abs(k)-.044213128933962),error,cos(mode),cos(1j*dip)


def near(site):
    return (site-96+np.arange(193))%N


def ratio(z,site):
    return np.linalg.norm(z[near(site)])**2/np.linalg.norm(z)**2


def shapes(source,details,original):
    data = rows("shapes")
    assert len(data)==128
    scores = defaultdict(list)
    pairs = {}
    for i,r in enumerate(data):
        t,s = 185+i//2,2*(i%2)-1
        assert float(r["time"])==t/4 and int(r["sign"])==s
        entries = [real(v) for v in list(r.values())[2:]]
        if original is not None:
            ids = near(source)
            u,z = original
            expected = diagnostics(u[t,ids],z[t,ids],s)
            assert all(close(a,b,.005) for a,b in zip(entries,expected,strict=True)),(t,s,entries,expected)
        if entries[0] is None:
            assert all(v is None for v in entries)
            continue
        d,k,g,e,c,p = entries
        assert abs(d)<4 and 0<k*s<math.sqrt(1/3) and close(g,abs(abs(k)-.044213128933962))
        assert e>=0 and 0<=c<=1.0000001 and 0<=p<=1.0000001
        row = [g,e,c,p]
        scores[s].append(row)
        if t not in pairs or pairs[t][1]>e:
            pairs[t] = row
    scores[0] = list(pairs.values())
    if details:
        for s,values in scores.items():
            if values:
                print("shape sign",s,"count",len(values),"mean",np.mean(values,axis=0),
                      "min",np.min(values,axis=0),"max",np.max(values,axis=0))


def reach(data,level):
    high = data>=level
    if high.any():
        j = np.argmax(high)
        assert j>=1
        return (j-(data[j]-level)/(data[j]-data[j-1]))/4


def departures(values,p,gap,derivative):
    for (label,level),row in values.items():
        ids = near(int(16*float(row["x"])))
        for key,data,factor in (("measured",gap,.5),("derivative",derivative,10**(-p))):
            mag = factor*np.linalg.norm(data[:,ids],axis=1)/math.sqrt(193)
            time = reach(mag,level)
            assert close(real(row[key]),time,.1),(p,label,level,key,row[key],time)


def slip_test(slips,p,b,times,motions,computed,details):
    assert len(slips)==4
    labels = {(r["stage"],r["side"]):r for r in slips}
    for stage,t in zip(("first","final"),times,strict=True):
        for sign in ("minus","plus"):
            r = labels[stage,sign]
            assert int(r["power"])==p and int(r["tick"])==t
            w = motions[sign]
            hits = event_list(r["events"])
            assert int(r["change"])==w[t-FIRST]-w[t-FIRST-1]
            assert bool(int(r["valid"]))==(not r["unresolved"] and sum(hits.values())==int(r["change"]))
            if computed:
                assert not r["unresolved"] and hits==computed[sign][t] and int(r["valid"])
            if details:
                for j,d in hits.items():
                    x = (j+.5)/16
                    print("slip",p,stage,t,sign,j,d,x,[distance(x,y) for y in (b,32,122,185)])


def main(replay,details):
    offsets,clocks0 = rows("offsets"),rows("clocks")
    controls,sweep = rows("controls182"),rows("sweep182")
    slips = rows("slips")
    assert len(slips)==24 and len(clocks0)==6*87 and len(sweep)==78
    source = int(offsets[0]["source_site"])
    assert 0<=source<N and Fraction(sweep[65]["q"])==M
    if replay:
        ticks = [round(float(r["separated"])*40) for r in controls]
        field,z,extras = simulate(M,ticks)
        assert np.argmax(abs(z[200]))==source
        assert close(ratio(z[200],source),float(offsets[0]["fraction50"]),.005)
        shapes(source,details,(field,z))
        del field
    else:
        shapes(source,details,None)
    for p,c,r in zip(range(5,11),controls,offsets,strict=True):
        assert int(c["power"])==int(r["power"])==p
        assert int(r["source_site"])==source and r["fraction50"]==offsets[0]["fraction50"]
        assert 0<float(r["fraction50"])<=1 and 0<float(r["fraction_final"])<=1
        j = p-5
        motions,computed,gap = {},{},None
        first,last = int(c["first"]),round(40*float(c["separated"]))
        for i,side in enumerate(("minus","plus")):
            q = M+Fraction(2*i-1,10**p)
            data = sweep[66+2*j+i]
            assert data["role"]==side and Fraction(data["q"])==q
            motions[side] = old_history(data)
            assert int(r["mismatch_"+side])==0
            if replay:
                part,seq,computed[side] = simulate(q,[first,last])
                assert np.array_equal(seq,motions[side]),(p,side,seq[-1])
                if gap is None:
                    gap = part
                else:
                    gap -= part
                del part
        info = compare(motions["minus"],motions["plus"])
        assert (first,int(c["returns"]),last)==info==tuple(int(r[k]) for k in ("first","returns","last"))
        b = source/16
        values = clocks(clocks0[87*j:87*(j+1)],p,b,last,c,r)
        slip_test(slips[4*j:4*(j+1)],p,b,(first,last),motions,computed,details)
        if replay:
            assert close(ratio(extras[last],source),float(r["fraction_final"]),.005)
            departures(values,p,gap,z)
        if details:
            print("offset",p,"source",b,"fractions",r["fraction50"],r["fraction_final"],
                  "time",r["arrival_b"],"last",last/40,"old",r["arrival_185"])
    if details:
        score_temporal(clocks0)
    print("190 checked 6 pairs and 522 clock rows","from launch" if replay else "from tables")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main("--replay" in sys.argv,"--details" in sys.argv)
