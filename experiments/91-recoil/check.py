"""Rebuild static forces, interventions, pressure balances, projections and count errors."""
from collections import defaultdict
import csv
from itertools import product
from math import asin,ceil,pi
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
if not (HERE/"profiles.py").exists():
    sys.path.append(str(HERE.parent/"16-profiles"))
import profiles


GRIDS = ((.5,48),(1/3,48),(.5,72),(1/3,72),(.25,48))
ANGLES = (-1,1)
SEPARATIONS = (40,48,56)
RATES = (.976,.978,.980)
META = "id h dt radius width separation wl wr angle cancel beats end el er amplitude delta initial_l initial_r kick_l kick_r launch_l launch_r limit minimum low high"
HISTORY = "id time ql qr pl pr sinkl sinkr transfer work defect flux stress wall_l wall_r damp_l damp_r chain_l chain_r half mid lpeak lcenter rpeak rcenter left right"
BEATS = "id j nominal dl dr limit crossings tick time count l0 l1 b0 b1 single_limit single_crossings single_tick single_time single_count single_l0 single_l1 single_b0 single_b1"


def catalog():
    expected = {}
    for h,radius in GRIDS:
        full = h!=.25 and radius==48
        for distance in (SEPARATIONS if radius==48 else (48,)):
            for wr in (RATES if full else (.978,)):
                n = 2 if h==.25 else (16 if distance==48 and wr==.978 else 8)
                span = 24*ceil((2*pi/(.984-wr))/24)
                keys = h,radius,distance
                expected[(*keys,0.,wr,0,0)] = (0,n*span)
                for angle,adjust in product(ANGLES,(0,1)):
                    expected[(*keys,.984,wr,angle,adjust)] = (n,n*span)
                if wr==.978 and full:
                    for angle in (0,2,.5,-.5):
                        expected[(*keys,.984,wr,angle,0)] = (n,n*span)
                    if distance==48:
                        for a in (0,1):
                            expected[(*keys,wr,.984,-1,a)] = (8,8*span)
            expected[(*keys,.984,0.,0,0)] = (0,2112 if h==.25 else (16896 if distance==48 else 12672))
    return expected


def read(name,fields):
    with (HERE/(name+".csv")).open() as f:
        source = csv.DictReader(f)
        assert source.fieldnames==fields.split()
        for row in source:
            yield {k:float(v) if v else None for k,v in row.items()}


def histories():
    with (HERE/"history.csv").open() as f:
        header = f.readline().rstrip().split(",")
        assert header==HISTORY.split()
        table = np.loadtxt(f,delimiter=",")
    assert np.isfinite(table).all()
    cuts = np.flatnonzero(np.diff(table[:,0]))+1
    result = {}
    for i,block in enumerate(np.split(table,cuts)):
        assert (block[:,0]==i).all()
        result[i] = dict(zip(header,block.T,strict=True))
    return result


def stationary():
    data = {}
    for w in (*RATES,.984):
        r,u,v,_ = profiles.at_frequency(w,h=.0625,width=128)
        x,y = u[1:-1],v[1:-1]
        pot = ((1-x*x)**2-9*(1-x*x)*y*y+16*y**4)/4+y*y/2
        grad = (np.diff(r*(u-1))**2+np.diff(r*v)**2).sum()/(2*r[1])
        energy = 4*pi*(grad+r[1]*np.sum(r[1:-1]**2*(pot+w*w*y*y*.5)))
        data[w] = (r,u,v,energy)
    return data


def force(key,data):
    """Cross term by polarization, taking half the difference at phase 0 and π."""
    h,radius,d,wl,wr = key
    rho = np.arange(h/2,radius,h)
    rates = np.array([wl,wr])
    parts = []
    for w,center in ((wl,-d/2),(wr,d/2)):
        x,_,v,_ = data[w]
        r = np.hypot(np.array([rho,rho+h,rho-h,rho,rho]),
                     np.array([0,0,0,h,-h])[:,None]-center)
        a,b,c,e,f = np.interp(r,x,v)
        parts.append([a,(b-c)/(2*h),(e-f)/(2*h)])
    def stress(coeff):
        field,dr,dz = np.einsum("i,ijk->jk",coeff,parts)
        rotating = np.einsum("i,ij->j",coeff*rates,np.array(parts)[:,0])
        return pi*h*(rho@(field**2+dr**2-dz**2-rotating**2))
    return (stress([1,1])-stress([1,-1]))/2


def moment(key,angle,data):
    """Check P and both correction coefficients from complex profiles."""
    h,radius,d,wl,wr = key
    width = 80 if radius==48 else 104
    rho = np.arange(round(radius/h))[:,None]*h+h/2
    z = np.arange(round(2*width/h))*h-width+h/2
    vol = 2*pi*h*h*rho
    f = np.zeros((len(rho),z.size),complex)
    u = np.ones(f.shape)
    velocity = f.copy()
    for w,center,phase in ((wl,-d/2,1),(wr,d/2,np.exp(.5j*pi*angle))):
        r,x,y,_ = data[w]
        a = np.hypot(rho,z-center)
        v = phase*np.interp(a,r,y)
        f += v
        velocity += 1j*np.sin(2*asin(.2*h*w))/(.4*h)*v
        u += np.interp(a,r,x)-1
    def derivative(field):
        a = np.gradient(field,h,axis=1)
        a[:,[0,-1]] *= .5
        return a
    df = derivative(f)
    strength = abs(df)**2+derivative(u)**2
    density = -vol*(velocity.conj()*df).real
    p = np.array([np.sum(density[:,z*side>0]) for side in (-1,1)])
    base = np.array([np.sum(strength*vol*np.maximum(0,1-(rho**2+(z-center)**2)/144)**2)
                     for center in (-d/2,d/2)])
    return p,p/base


def inputs(rows):
    expected = catalog()
    assert len(expected)==len(rows)==154
    lookup,forces = {},{}
    data = stationary()
    for i,r in enumerate(rows):
        h = min((.5,1/3,.25),key=lambda g:abs(g-r["h"]))
        assert abs(r["h"]-h)+abs(r["dt"]-.4*h)<1e-12
        r["h"] = h
        assert r["id"]==i and r["width"]==(104 if r["radius"]==72 else 80)
        key = tuple(r[k] for k in ("h","radius","separation","wl","wr","angle","cancel"))
        assert expected.pop(key)==(r["beats"],r["end"])
        lookup[key] = i
        wl,wr = r["wl"],r["wr"]
        for side,w in zip(("el","er"),(wl,wr)):
            assert abs(r[side]-(data[w][-1] if w else 0))<1e-9
        assert abs(r["delta"]-5*(asin(.2*h*wl)-asin(.2*h*wr))/h)<1e-12
        if not r["beats"]:
            assert r["amplitude"]==0
            continue
        if key[:5] not in forces:
            forces[key[:5]] = force(key[:5],data)
        assert abs(r["amplitude"]-forces[key[:5]])<1e-12
        p,kick = moment(key[:5],r["angle"],data)
        cancel = r["cancel"]
        for kind,want in (("initial",p),("kick",kick*cancel),("launch",p*(1-cancel))):
            actual = np.array([r[kind+s] for s in ("_l","_r")])
            assert max(abs(actual-want))<1e-10
    assert not expected
    return lookup


def ledgers(rows,table,lookup):
    assert len(table)==len(rows)
    errors = []
    changes = []
    for key,i in lookup.items():
        r,y = rows[i],table[i]
        assert np.array_equal(y["time"],np.arange(0,r["end"]+1,24))
        for kind in "sinkl sinkr transfer work defect flux stress wall_l wall_r damp_l damp_r chain_l chain_r".split():
            assert y[kind][0]==0
        assert np.diff(y["work"]).min()>=-1e-10
        flux = y["transfer"]
        left = y["pl"]-y["damp_l"]-y["chain_l"]
        right = y["pr"]-y["damp_r"]-y["chain_r"]
        values = np.array([y["ql"]+y["sinkl"]+flux,y["qr"]+y["sinkr"]-flux,
                           y["half"]+y["work"]-y["defect"],left+y["wall_l"]-y["stress"],
                           right+y["stress"]-y["wall_r"]])
        errors.append(np.max(abs(values-values[:,:1]),axis=1))
        within = y["time"]<=r["limit"]+1e-9
        for label,sign in (("l",-1),("r",1)):
            if not r["w"+label]:
                continue
            assert min(y[label+"peak"][within])>.04 and min(sign*y[label+"center"][within])>=10
            if r["beats"]:
                assert (y["mid"][within]<.01*y[label+"peak"][within]).all()
        if r["limit"]==r["end"]:
            assert r["minimum"]>.05 and 0<r["low"]<=r["high"]<.9*pi
        if r["cancel"]:
            raw = table[lookup[*key[:-1],0]]
            for q in ("ql","qr"):
                changes.append(abs(y[q][0]/raw[q][0]-1))
    maximum = np.max(errors,axis=0)
    assert maximum.max()<1e-7
    assert max(changes)<.002
    return maximum,max(changes)


def crossing(b,y,limit,prefix,orientation):
    ref = lambda name:b[prefix+name]
    assert ref("limit")==limit
    if not ref("crossings"):
        assert all(ref(k) is None for k in ("tick","time","count","l0","l1","b0","b1"))
        if limit is not None:
            sel = y["time"]<=limit
            assert max(orientation*(y["left"][sel]-y["right"][sel]))<=b["j"]+1e-9
        return
    x = (ref("time")/1.2-ref("tick"))
    assert 0<=x<=1 and ref("time")<=limit
    assert ref("b0")<b["j"]<=ref("b1")
    assert abs((1-x)*ref("b0")+x*ref("b1")-b["j"])<1e-8
    assert abs((1-x)*ref("l0")+x*ref("l1")-ref("count"))<1e-8
    for p in (0,1):
        t = int(ref("tick"))+p
        # Match the bracket to the actual measured phases when it lands
        # on a 24-unit reading. Otherwise bound it by the adjacent readings.
        right = ref(f"l{p}")-orientation*ref(f"b{p}")
        for k,w in (("left",ref(f"l{p}")),("right",right)):
            lo,hi = t//20,(t+19)//20
            assert y[k][lo]-1e-8<=w
            if 24*hi<=limit:
                assert w<=y[k][hi]+1e-8


def cycles(rows,table,lookup):
    by_run = defaultdict(list)
    for b in read("cycles",BEATS):
        by_run[int(b["id"])].append(b)
    assert set(by_run)=={i for i,r in enumerate(rows) if r["beats"]}
    for key,i in lookup.items():
        if i not in by_run:
            continue
        r,y = rows[i],table[i]
        assert [b["j"] for b in by_run[i]]==list(range(1,int(r["beats"])+1))
        singles = None
        cutoff = None
        if r["wl"]==.984:
            u = lookup[*key[:3],.984,0,0,0]
            v = lookup[*key[:3],0,r["wr"],0,0]
            singles = {"time":y["time"],"left":table[u]["left"][:len(y["time"])],
                       "right":table[v]["right"][:len(y["time"])]}
            cutoff = min(rows[u]["limit"],rows[v]["limit"],r["end"])
        for b in by_run[i]:
            t = b["nominal"]
            assert abs(t*r["delta"]/(2*pi)-np.sign(r["delta"])*b["j"])<1e-9
            for side in ("l","r"):
                z = y[side+"center"]
                if t<=r["limit"]:
                    assert abs(np.interp(t,y["time"],z)-z[0]-b["d"+side])<1e-8
                else:
                    assert b["d"+side] is None
            crossing(b,y,r["limit"],"",np.sign(r["delta"]))
            crossing(b,singles,cutoff,"single_",1)
    return by_run


def shifts(records):
    return np.array([[q["dl"],q["dr"]] for q in records],dtype=float)


def odd_case(pos,neg,rows,table,beats):
    """Pair the positive and negative offsets, then test one common nominal time."""
    r = rows[pos]
    assert r["angle"]>0 and r["angle"]==-rows[neg]["angle"]
    times = np.array([b["nominal"] for b in beats[pos]])
    masses = np.array([r["el"],r["er"]])
    p = np.array([r["launch_l"],r["launch_r"]])
    angle = pi*r["angle"]/2
    coefficient = r["amplitude"]*np.sin(angle)/r["delta"]
    force_only = times[:,None]*np.array([coefficient,-coefficient])/masses
    launch_only = times[:,None]*p/masses
    forecast = force_only+launch_only
    plus,minus = shifts(beats[pos]),shifts(beats[neg])
    odd,even = (plus-minus)/2,(plus+minus)/2
    errors = np.array([odd[0]-v[0] for v in (forecast,force_only,launch_only)])
    ok = ((np.sign(odd)==np.sign(forecast))&
          (abs(odd-forecast)<np.maximum(.001,.25*abs(forecast)))).all(axis=1)
    last = min(r["limit"],rows[neg]["limit"])
    pressure_error = np.nan
    corrections = np.full((3,2),np.nan)
    if last>=times[0]:
        y,z = table[pos],table[neg]
        sel = y["time"]<=times[0]
        observed = .5*(y["stress"][sel]-z["stress"][sel])
        predicted = coefficient*(1-np.cos(r["delta"]*y["time"][sel]))
        pressure_error = np.linalg.norm(observed-predicted)/np.linalg.norm(predicted)
        for k,kind in enumerate(("wall","damp","chain")):
            for i,side in enumerate(("_l","_r")):
                q = kind+side
                term = .5*(y[q][sel]-z[q][sel])
                corrections[k,i] = np.linalg.norm(term)/np.linalg.norm(predicted)
    return dict(forecast=forecast,odd=odd,even=even,errors=errors,pass_each=ok,
                pressure=pressure_error,corrections=corrections,plus=plus,minus=minus)


def timing(records):
    count = np.array([b["count"] for b in records],dtype=float)
    base = np.array([b["single_count"] for b in records],dtype=float)
    j = np.arange(2,len(count)+1)
    first = count[1:]-j*count[0]
    corrected = count[1:]-base[1:]-j*(count[0]-base[0])
    return np.stack((first,corrected),axis=1)


def compare(rows,table,lookup,beats):
    pairs,counts = {},{}
    for key,i in lookup.items():
        h,radius,d,left,right,a,c = key
        if left!=.984 or not right:
            continue
        if a in (1,.5):
            negative = lookup[h,radius,d,left,right,-a,c]
            pairs[h,radius,d,right,a,c] = odd_case(i,negative,rows,table,beats)
        if abs(a)==1:
            counts[h,radius,d,right,a,c] = timing(beats[i])
    assert len(pairs)==52 and len(counts)==92
    return pairs,counts


def reflection(rows,table,lookup,beats):
    result = []
    for h,c in product((.5,1/3),(0,1)):
        i,j = (lookup[h,48,48,wl,wr,angle,c] for wl,wr,angle in ((.984,.978,1),(.978,.984,-1)))
        t = beats[i][0]["nominal"]
        if min(rows[i]["limit"],rows[j]["limit"])<t:
            result.append(np.nan)
            continue
        a,b = table[i],table[j]
        keep = a["time"]<=t
        differences = list(abs(shifts(beats[i])[0]+shifts(beats[j])[0,::-1]))
        for x,y in (("lcenter","rcenter"),("rcenter","lcenter")):
            z = a[x][keep]+b[y][:keep.sum()]
            differences.append(max(abs(z-z[0])))
        result.append(max(differences))
    return np.array(result)


def convergence(pairs):
    result = {}
    for key,data in pairs.items():
        h,radius,d,rate,a,c = key
        if h==1/3 and radius==48:
            continue
        base = pairs[1/3,48,d,rate,a,c]["odd"][0]
        difference = data["odd"][0]-base
        result[key] = difference,(abs(difference)<np.maximum(.001,.25*abs(base))).all()
        if radius==72 and h==.5:
            base = pairs[h,48,d,rate,a,c]["odd"][0]
            difference = data["odd"][0]-base
            result[(*key,"same h")] = difference,(abs(difference)<np.maximum(.001,.25*abs(base))).all()
    return result


def show(pairs,counts):
    print("h, radius, separation, right rate, angle, cancellation. Predicted and measured odd, "
          "even, positive and negative shifts, RMS impulse error, first displacement failure")
    for key,p in pairs.items():
        failed = np.flatnonzero(~p["pass_each"])
        print(*key,*(p[k][0].round(6) for k in ("forecast","odd","even","plus","minus")),
              round(p["pressure"],5),failed[0]+1 if len(failed) else "none")
    print("h, radius, separation, right rate, angle, cancellation. "
          "Max count errors to the planned horizon, repeated and corrected")
    for key,diff in counts.items():
        print(*key,np.max(abs(diff),axis=0).round(5))


def check(verbose=False):
    rows = list(read("launches",META))
    table = histories()
    lookup = inputs(rows)
    largest,charge = ledgers(rows,table,lookup)
    beats = cycles(rows,table,lookup)
    pairs,counts = compare(rows,table,lookup,beats)
    mirrors = reflection(rows,table,lookup,beats)
    changes = convergence(pairs)
    primary = [v for (h,radius,d,wr,a,c),v in pairs.items()
               if h!=.25 and radius==48 and d==48 and wr!=.978]
    assert len(primary)==8
    hits = sum(bool(v["pass_each"][0] and v["pressure"]<.25) for v in primary)
    if verbose:
        print("Maximal balance errors",largest,"max initial charge change",charge)
        print("Largest primary odd wall, damping and chain terms / predicted impulse by half",
              np.nanmax([v["corrections"] for v in primary],axis=0))
        print("Reflection",mirrors)
        print("Refinement or box changes",changes)
        show(pairs,counts)
    print(f"91   Checked {len(rows)} launches and {len(pairs)} opposite-angle contrasts. "
          f"{hits}/8 first-beat displacement and stress tests passed at separation 48.")
    return rows,table,lookup,beats,pairs,counts


if __name__=="__main__":
    check("--details" in sys.argv)
