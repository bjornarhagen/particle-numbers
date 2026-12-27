"""Independent checks of the ladder geometry, selected gains and nonlinear trials."""
import csv
from itertools import product
from math import comb, sqrt
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
K = {5:(1,2),13:(2,3),45:(3,6),65:(-4,7),117:(6,9),137:(4,11)}
AMPS = (.05,.2,.3)
RATIOS = (1e-6,.01,.05)
GRIDS = ("main","time","fine")
TIMES = (96,192,384)


def geometry():
    vectors = {}
    broad = {}
    links = {}
    for n,(a,b) in K.items():
        vectors[n] = {(x,y) for x,y in product(range(-18,19),repeat=2)
                      if a*y-b*x>0 and x*x+y*y<=2.25*n}
        broad[n] = set()
        for x,y in vectors[n]:
            ladder = {(x+j*a,y+j*b) for j in range(-3,4)} & vectors[n]
            broad[n].add(min(ladder,key=lambda p:(abs(p[0]**2+p[1]**2-n),p)))
            old = {}
            for src in ({45:[5],65:[5,13],117:[13]}.get(n,[])):
                # Recover the original vector by matching both physical components.
                c,d = K[src]
                u = (c*(a*x+b*y)-d*(a*y-b*x))/n
                v = (d*(a*x+b*y)+c*(a*y-b*x))/n
                if u.is_integer() and v.is_integer():
                    assert (u,v) in vectors[src]
                    old[src] = int(u),int(v)
            links[n,x,y] = old
    assert [len(v) for v in vectors.values()]==[17,47,158,231,410,485]
    assert [len(v) for v in broad.values()]==[7,19,65,96,170,202]
    return vectors,broad,links


def load_scan(vectors,broad,links):
    by_key = {}
    with (HERE/"perturbations.csv").open() as f:
        for row in csv.DictReader(f):
            A,grid = float(row["A"]),row["grid"]
            n,x,y = (int(row[k]) for k in ("N","qx","qy"))
            a,b = K[n]
            key = A,grid,n,(x,y)
            assert key not in by_key and A in AMPS and grid in GRIDS and (x,y) in vectors[n]
            assert float(row["alpha"])==(a*x+b*y)/n and float(row["beta"])==(a*y-b*x)/n
            assert int(row["broad"])==int((x,y) in broad[n])
            for src in (5,13):
                assert int(row["from"+str(src)])==int(src in links[n,x,y])
            gains = np.array([float(row[k]) for k in ("g96","g192","g384","peak")])
            assert (gains>0).all() and np.isfinite(gains).all() and gains[-1]>=max(1,*gains)
            by_key[key] = gains
    assert len(by_key)==12132
    for (A,grid,n,q),g in by_key.items():
        for m,p in links[n,*q].items():
            assert np.max(abs(g/by_key[A,grid,m,p]-1))<1e-9
        other = by_key[A,"main",n,q]
        assert max(abs(g[:3]-other[:3])/np.maximum(1,np.maximum(g[:3],other[:3])))<.00223
    return by_key


def selected(vectors,links,scan):
    choices = {A:set() for A in AMPS}
    for A in (.2,.3):
        def descending(case):
            n,q = case
            return -scan[A,"main",n,q][2],n,q

        for n,vecs in vectors.items():
            possible = [(n,q) for q in vecs if not links[n,*q]]
            top = min(possible,key=descending)
            if A==.2 or n not in (5,13):
                choices[A].add(top)
            if n==65:
                if A==.2:
                    choices[.05].add(top)
                candidates = set(possible)-{top}
                size = lambda p:p[1][0]**2+p[1][1]**2
                choices[A].add(min(candidates,key=lambda p:(abs(size(p)-size(top)),
                                                              -descending(p)[0],p)))
        if A==.2:
            for (n,x,y),originals in links.items():
                if any((m,p) in choices[A] for m,p in originals.items()):
                    choices[A].add((n,(x,y)))
        else:
            choices[A].add(min(((n,p) for n in K for p in vectors[n]),key=descending))
    return choices


def replay(scan,choices):
    # Reconstruct selected probe ladders by direct evaluation at sample
    # angles. This check uses neither the driver's convolution nor its indexing.
    cases = [(A,n,q) for A in AMPS for n,q in sorted(choices[A])]
    modes = np.arange(-5,6)
    angles = 2*np.pi*np.arange(32)/32
    basis = np.exp(1j*np.outer(modes,angles))
    mask = np.empty((len(cases)+3,len(modes)),bool)
    w2 = np.zeros(mask.shape)
    w2[:3] = 2+modes**2
    mask[:3] = w2[:3]<=18
    owner = []
    for i,(A,n,(x,y)) in enumerate(cases,start=3):
        a,b = K[n]
        owner.append(AMPS.index(A))
        points = (x+a*modes)**2+(y+b*modes)**2
        mask[i] = points<=16*n
        w2[i] = 2+points/n
    w = np.sqrt(w2)
    h = np.zeros_like(w)
    p = np.zeros_like(w)
    p[:3,4] = p[:3,6] = np.array(AMPS)/np.sqrt(2)
    p[3:,5] = 1
    # Join adjacent linear half-steps. Sample only at complete unit times.
    u = 1/(2-np.cbrt(2))
    intervals = np.tile(np.array([u,1-2*u,u])/16,16)
    half = np.r_[0,intervals,0]
    steps = (half[1:]+half[:-1])/2
    transforms = [(np.cos(w*t),np.sin(w*t)/w,-w*np.sin(w*t)) for t in steps]
    records = [np.ones(len(cases))]
    for _ in range(384):
        for interval,(c,s,d) in zip(intervals,transforms):
            h,p = c*h+s*p,c*p+d*h
            values = h@basis
            base = values[:3].real
            values[3:] *= (6*base+3*base**2)[owner]
            values[:3] = base**2*(3+base)
            p -= interval*mask*(values@basis.conj().T).real/32
        c,s,d = transforms[-1]
        h,p = c*h+s*p,c*p+d*h
        records.append((p[3:]**2+w2[3:]*h[3:]**2).sum(axis=1))
    actual = np.array(records)
    gains = np.sqrt([*(actual[t-48:t+1].mean(axis=0) for t in TIMES),actual.max(axis=0)])
    expected = np.array([scan[A,"main",n,q] for A,n,q in cases])
    np.testing.assert_allclose(gains.T,expected,rtol=2e-8,atol=1e-10)


def jobs(choices,scan):
    result = set()
    for A in AMPS:
        mixed = {.05:[65,137],.2:list(K),.3:[65]}[A]
        for grid in ("main","fine"):
            for n in set(mixed)|{n for n,q in choices[A]}:
                result.add((A,grid,n,"zero",(0,0),0.))
            for n,ratio in product(mixed,RATIOS):
                result.add((A,grid,n,"broad",(0,0),ratio))
        best = min(choices[A],key=lambda c:(-scan[A,"main",*c][2],c))
        for (n,q),ratio,grid in product(choices[A],RATIOS,GRIDS):
            if grid!="time" or (n,q)==best:
                result.add((A,grid,n,"single",q,ratio))
    return result


def trials(choices,scan,broad):
    expected = jobs(choices,scan)
    signals = np.loadtxt(HERE/"traces.csv",delimiter=",",skiprows=1)
    assert signals.shape==(385*len(expected),8) and np.isfinite(signals).all()
    signals = signals.reshape(-1,385,8)
    assert (signals[:,:,0]==np.arange(len(expected))[:,None]).all()
    assert (signals[:,:,1]==np.arange(385)).all()
    assert (signals[:,:,2:7]>=0).all() and (signals[:,:,5]<=signals[:,:,3]+1e-15).all()
    by_key = {}
    with (HERE/"trials.csv").open() as f:
        for i,row in enumerate(csv.DictReader(f)):
            n = int(row["N"])
            A,grid,kind = float(row["A"]),row["grid"],row["kind"]
            ratio = float(row["ratio"])
            q = int(row["qx"]),int(row["qy"])
            key = A,grid,n,kind,q,ratio
            expected.remove(key)
            assert int(row["id"])==i and int(row["radius"])==(6 if grid=="fine" else 4)
            assert int(row["side"])>4*sqrt(n)*int(row["radius"])
            assert float(row["dt"])==(1/16 if grid=="main" else 1/32)
            members = {"zero":[],"broad":broad[n],"single":[q]}[kind]
            assert int(row["count"])==len(members)
            e,measured,predicted,extra,noise,minimum = signals[i,:,2:].T
            eps = A*ratio
            scale = eps or A
            start = .5*(A*A+eps*eps)
            assert abs(e[0]/start-1)<1e-12 and minimum[0]==1
            assert abs(float(row["drift"])-max(abs(e/start-1)))<1e-13
            # Energy bounds total mean squared field motion even if u=1+h
            # changes sign. This bound also applies to the transverse subset.
            assert (measured<=2*e+2*(1+np.sqrt(1+2*np.sqrt(e)))**2).all()
            assert max(abs(measured[0]-eps**2),abs(predicted[0]-eps**2))<scale**2*1e-12
            assert noise[0]==extra[0]==0
            if members:
                reference = np.sqrt(np.mean([scan[A,grid,n,p][:3]**2 for p in members],axis=0))
            else:
                reference = np.zeros(3)
            err = []
            for j,t in enumerate(TIMES):
                observed = sqrt(np.mean(measured[t-48:t+1]))/scale
                forecast = sqrt(np.mean(predicted[t-48:t+1]))/scale
                assert abs(observed-float(row[f"g{t}"]))<1e-11*max(1,observed)
                assert abs(forecast-float(row[f"pred{t}"]))<1e-11*max(1,forecast)
                assert abs(forecast-reference[j])<1e-11*max(1,forecast)
                delta = float(row[f"error2_{t}"])
                dot = float(row[f"dot{t}"])
                tol = max(measured[t],predicted[t],scale**2)*1e-11
                assert abs(dot)<=sqrt(predicted[t]*measured[t])+tol
                assert delta>=max(0,extra[t]-tol)
                assert abs(measured[t]+predicted[t]-2*dot-delta)<tol
                err.append(sqrt(delta)/max(scale,sqrt(predicted[t])))
            by_key[key] = row,signals[i],np.array(err)
    assert not expected
    return by_key


def decisions(scan,choices,results,links):
    def gains(key):
        return np.array([float(results[key][0][f"g{t}"]) for t in TIMES])

    def gain(n,q,grid):
        return gains((.2,grid,n,"single",q,1e-6))[-1]

    passed = set()
    for n in [45,65,117]:
        old = [(x,y) for (m,x,y),src in links.items() if m==n and src]
        new = [(x,y) for (m,x,y),src in links.items() if m==n and not src]
        score = lambda q:scan[.2,"main",n,q][2]
        best = min(new,key=lambda p:(-score(p),p))
        top = max(map(score,old))
        assert (n,best) in choices[.2]
        better = sum(score(q)>top*(1+1e-9) for q in new)
        count = len(old)+len(new)
        chance = 1-comb(count-better,len(old))/comb(count,len(old))
        assert abs(chance-{45:.2042,65:.2641,117:.1146}[n])<.00006
        leads = [p for m,p in choices[.2] if m==n and p in old]
        assert max(map(score,leads))==top
        success = True
        for grid in ["main","fine"]:
            prior = max(scan[.2,grid,n,p][2] for p in old)
            success &= scan[.2,grid,n,best][2]>max(4,2*prior)
            success &= gain(n,best,grid)>max(4,2*max(gain(n,p,grid) for p in leads))
        if success:
            passed.add(n)
    assert passed=={65}

    failures = set()
    changes = set()
    tiny_errors = []
    negative = {}
    for key,(row,z,error) in results.items():
        A,grid,n,kind,q,ratio = key
        assert float(row["drift"])<2.33e-6 and np.sqrt(max(z[:,6]))<1e-11*A
        if min(z[:,-1])<0:
            negative[key] = np.flatnonzero(z[:,-1]<0)
        if kind=="single" and A==.2:
            for m,p in links[n,*q].items():
                original = gains((A,grid,m,kind,p,ratio))
                assert np.all(abs(gains(key)-original)<1e-5*np.maximum(1,original))
        if ratio==1e-6:
            for t,delta in zip(TIMES,error,strict=True):
                if max(z[:t+1,4])<(.01*A)**2:
                    tiny_errors.append(delta)
        if ratio==.05 and grid=="main":
            diffs = []
            for g in ["main","fine"]:
                trial = results[A,g,n,kind,q,ratio][0]
                diffs.append(abs(float(trial["g384"])/float(trial["pred384"])-1))
            if min(diffs)>.2:
                failures.add((A,n,kind,q))
        if grid!="main":
            a,b = gains(key),gains((A,"main",n,kind,q,ratio))
            if np.any(abs(a-b)>.00386*np.maximum(1,np.maximum(a,b))):
                changes.add(key)
    assert len(tiny_errors)==156 and max(tiny_errors)<.00110
    assert len(failures)==7 and not changes
    assert len(negative)==4
    for ratio,count in [(.01,1),(.05,32)]:
        times = [negative[.3,g,65,"broad",(0,0),ratio] for g in ("main","fine")]
        assert len(times[0])==count and np.array_equal(*times)
    for grid in ("main","fine"):
        assert 16.65<gain(65,(2,-8),grid)<16.67
        assert .904<gain(65,(-2,-8),grid)<.906
        for ratio in (.01,.05):
            def side_motion(n,q):
                data = results[.3,grid,n,"single",q,ratio][1]
                return np.sqrt(data[:,3])/.3
            motion = side_motion(45,(-5,-5))
            np.testing.assert_allclose(motion,side_motion(117,(-9,-7)),atol=1e-9)
            if ratio==.01:
                assert motion[212]>.86 and motion[373]<.022
            else:
                assert motion[142]>.87 and motion[290]<.054 and motion[-1]>.34
    print(f"87   Verified 12,132 probe predictions and {len(results)} full runs."
          f" Larger-box criterion at 65. {len(changes)} resolution flags.")


def check():
    vectors,broad,links = geometry()
    scan = load_scan(vectors,broad,links)
    choices = selected(vectors,links,scan)
    replay(scan,choices)
    results = trials(choices,scan,broad)
    decisions(scan,choices,results,links)


if __name__=="__main__":
    check()
