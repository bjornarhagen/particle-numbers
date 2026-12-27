"""Check the energy barrier, transverse modes, crossing patches and spherical areas."""
from collections import Counter,defaultdict
import csv
from itertools import product
from math import cos,exp,log1p,pi,sin,sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
K = pi/80
GAMMA = 1/32
VIEWS = ("0","p","m")
LEVELS = (0,.25,.5,.9,.95,1,1.1,"hard")
END = dict(zip(LEVELS,(3072,4096,4096,12288,32768,4096,4096,2048)))
AXES = np.array([[cos(a),0,-sin(a)] for a in (0,pi/3,-pi/3)])
POLES = np.cross(AXES,[0.,1.,0.])
CORNERS = [a+b for a in "abcd" for b in "xyz"]
META = ("id n pulse eps h dt shift scale mu duration k2 q2 speed predicted hit different first "
        "stop0 stopp stopm mismatch start half work defect error charge margin late tick i").split()+CORNERS
HIST = "id tick mean sine maxz norm half sweep w0 wp wm edge0 edgep edgem cap0 capp capm".split()
EVENT = "id tick i view ambiguous abc acd abd bcd pole".split()+CORNERS
PROFILE = "id tick stride i X Y Z".split()


def control():
    """Independently integrate the exact spatially uniform tilt example."""
    u = complex(.9878865354729939,.15517793989857323)
    v = complex(.9878865354729938,.15517793989857326)
    for a,b,radius in ((u,v,1.),(u,u,1.),(0,u,0.),(-u,u,0.),
                       (u,2*u,1.),(1+2j,-1+2j,2.)):
        assert abs(chord(np.array([a,b]))-radius)<1e-14
    a0 = sqrt(1-K*K)
    mu = .5*K*K
    speed = .01*K
    e = .5*(speed**2+K*K*a0*a0)+.25*(1-a0*a0)**2
    lo,hi = 1-2*sqrt(e),1+2*sqrt(e)
    goal = 1/sqrt(3)
    disc = sqrt(GAMMA**2+4*(K*K-mu)*lo/(hi*(1+goal*goal)))
    bound = 2*log1p(goal*hi*disc/(a0*speed))/(disc-GAMMA)

    def derivative(f):
        a,z,u,v = f
        force = 1-a*a-z*z
        return np.array([u,v,(force-K*K)*a-GAMMA*u,(force-mu)*z-GAMMA*v])

    def solve(d):
        state = np.array([a0,0.,0.,speed])
        for i in range(int(bound/d)):
            p = derivative(state)
            q = derivative(state+.5*d*p)
            r = derivative(state+.5*d*q)
            s = derivative(state+d*r)
            prev = state
            state = state+d*(p+2*q+2*r+s)/6
            a,z = state[:2]
            assert a>0 and lo<a*a+z*z<hi
            if z>goal*a:
                n = 5
                theta = 2*pi*n*np.arange(1600)/1600
                points = np.stack([a*np.cos(theta),a*np.sin(theta),np.full_like(theta,z)],axis=1)
                assert contour(points,0)[0]==n and contour(points,1)[0]==0
                x = (goal-prev[1]/prev[0])/(z/a-prev[1]/prev[0])
                return (i+x)*d
        raise AssertionError("did not reach analytic bound")
    times = [solve(d) for d in (.2,.1,.05)]
    assert max(times)<bound and np.ptp(times)<.001
    return times[-1],bound


def read(name,labels):
    with (HERE/(name+".csv")).open() as f:
        data = csv.DictReader(f)
        assert data.fieldnames==labels
        for r in data:
            yield {k:(v if k=="pulse" or v=="hard" else float(v) if v else None)
                   for k,v in r.items()}


def expected():
    main = range(3,7)
    all_cases = set()
    for n in range(2,8):
        for h,pulse,m in product((1.,.5),("even","odd"),LEVELS):
            extra = m in (.5,.95)
            if n not in main and not extra:
                continue
            all_cases.add((n,pulse,.01,h,.4*h,.5,m))
            if not extra or n not in main:
                continue
            for amp in (.001,.1,-.01):
                if amp>0 or n>=5:
                    all_cases.add((n,pulse,amp,h,.4*h,.5,m))
            all_cases.add((n,"mixed",.01,h,.4*h,.5,m))
            all_cases.add((n,pulse,.01,.25,.1,.5,m))
            all_cases.add((n,pulse,.01,.5,.2,.125,m))
            if n>=5:
                all_cases.add((n,pulse,.01,.5,.1,.5,m))
    return all_cases


def launch(r):
    n,h,dt = r["n"],r["h"],r["dt"]
    x = h*(np.arange(round(160*n/h))+r["shift"])-80*n
    kh = 2*sin(K*h/2)/h
    v = x/40
    even = np.where(abs(v)<1,1-v*v,0.)**4
    odd = sqrt(19)*v*even
    mixed = (odd+.01*even)/sqrt(1.0001)
    speed = r["eps"]*K*{"even":even,"odd":odd,"mixed":mixed}[r["pulse"]]
    ring = sqrt(1-kh**2)*np.exp(1j*K*x)
    diff = np.roll(ring,-1)-ring
    assert abs(r["k2"]-kh**2)<1e-14
    assert abs(r["mu"]-(1. if r["scale"]=="hard" else K*K*r["scale"]))<1e-14
    assert r["duration"]==END[r["scale"]]
    # Three-point quadrature is exact on each polynomial segment.
    energy = .5*np.sum(abs(diff)**2)/h
    for t,w in ((.5,8/18),(.5-sqrt(.15),5/18),(.5+sqrt(.15),5/18)):
        f = ring+t*diff
        u = (1-t)*speed+t*np.roll(speed,-1)
        energy += h*w*np.sum(.5*u**2+.25*(1-abs(f)**2)**2)
    limit = .75 if n<=6 else .87
    maximum = .1 if n<=6 else .01
    assert abs(speed).max()<=maximum*K
    upper = 160*n*(.5*(maximum**2+1)*K**2+.25*(1-(1-K*K)*cos(K*h/2)**2)**2)
    assert energy<upper<limit
    floor = .12 if n<=6 else .04
    assert 160*n*(1-.95**2)**2/4>limit
    assert sqrt(2)*(.95-.95**3/3-floor+floor**3/3)>limit
    if r["pulse"]=="mixed":
        assert r["q2"] is None and r["speed"] is None and r["predicted"]==-1
        return energy
    mode = np.mean(speed)
    q = 0.
    if r["pulse"]=="odd":
        mode = 2*np.sum(speed*np.sin(K*x/n))/len(speed)
        q = 2*sin(K*h/(2*n))/h
    assert abs(r["speed"]-mode)<1e-12 and abs(r["q2"]-q*q)<1e-12
    # Solve for the two characteristic roots instead of marching the mode.
    roots = np.roots([1+.5*GAMMA*dt,-2-(kh*kh-r["mu"]-q*q)*dt**2,1-.5*GAMMA*dt])
    j = np.arange(1,round(r["duration"]/dt)+1)
    x,y = roots
    # The centered initial derivative gives z(1)=dt*(1-γdt/2)*speed.
    amplitude = dt*(1-.5*GAMMA*dt)*mode*(x**j-y**j)/(x-y)
    hits = np.flatnonzero(abs(amplitude)>=.01)
    assert r["predicted"]==(hits[0]+1 if hits.size else -1)
    return energy


def winding(z):
    return int(round(np.angle(np.roll(z,-1)*z.conjugate()).sum()/(2*pi)))


def chord(z):
    u = np.roll(z,-1)-z
    with np.errstate(invalid="ignore",divide="ignore"):
        t = np.where(abs(u)>0,-(z.conj()*u).real/abs(u)**2,0.)
    return min(abs(z+np.clip(t,0,1)*u))


def contour(field,j):
    z = field@AXES[j]+1j*field[:,1]
    return winding(z),chord(z)


def patch(r):
    return np.array([r[k] for k in CORNERS]).reshape(4,3)


def margin(field):
    return min(field@field[0])/np.linalg.norm(field[0])


def check_patch(e):
    """Read each triangular winding by phase differences and solve for its zero."""
    j = int(e["view"])
    shape = patch(e)
    z = shape@AXES[j]+1j*shape[:,1]
    high = np.inf
    for letters in ("abc","acd","abd","bcd"):
        ix = ["abcd".index(a) for a in letters]
        tri = z[ix]
        high = min(high,chord(tri))
        if e["ambiguous"]:
            continue
        signs = winding(tri)
        assert signs==e[letters]
        if signs:
            weights = np.linalg.solve(np.vstack([tri.real,tri.imag,np.ones(3)]),[0,0,1])
            assert min(weights)>-1e-10
            f = weights@shape[ix]
            assert e["pole"]*(f@POLES[j])>=margin(shape)-1e-10
    assert (high<=1e-8)==bool(e["ambiguous"])


def tables():
    rows = list(read("trials",META))
    index = {tuple(r[k] for k in "n pulse eps h dt shift scale".split()):i for i,r in enumerate(rows)}
    assert len(index)==len(rows)==280 and set(index)==expected()
    energy = []
    for i,r in enumerate(rows):
        assert i==r["id"]
        energy.append(launch(r))
        assert max(r["error"],r["charge"])<1e-6
        assert abs(r["half"]+r["work"]-r["defect"]-r["start"])<=r["error"]+1e-12
        assert abs(margin(patch(r))-r["margin"])<1e-12
        assert r["margin"]>(.12 if r["n"]<=6 else .04)+1e-8
        assert 1<=r["tick"]<=r["duration"]/r["dt"] and 0<=r["i"]<160*r["n"]/r["h"]
        assert r["mismatch"]==0
    history = defaultdict(list)
    for b in read("history",HIST):
        history[int(b["id"])].append(b)
    events = defaultdict(list)
    for e in read("events",EVENT):
        i = int(e["id"])
        r = rows[i]
        assert 0<=i<len(rows) and 1<=e["tick"]<=r["duration"]/r["dt"]
        assert 0<=e["i"]<160*r["n"]/r["h"] and e["view"] in (0,1,2)
        assert margin(patch(e))>=r["margin"]-1e-10
        check_patch(e)
        events[i,int(e["view"])].append(e)
    assert set(history)==set(range(len(rows)))
    return rows,index,history,events,np.array(energy)


def verify_view(r,j,samples,events):
    """Compare the cap in this view to area measured on the full sphere."""
    end = round(r["duration"]/r["dt"])
    suffix = VIEWS[j]
    stop = r["stop"+suffix]
    assert stop==min((e["tick"] for e in events if e["ambiguous"]),default=-1)
    total = Counter()
    ticks = Counter()
    b = 0
    largest = 0.
    for y in samples:
        w,cap = y["w"+suffix],y["cap"+suffix]
        if 0<=stop<=y["tick"]:
            assert w is None and cap is None
            continue
        while b<len(events) and events[b]["tick"]<=y["tick"]:
            e = events[b]
            assert not e["ambiguous"]
            for cut,q in enumerate((e["abc"]+e["acd"],e["abd"]+e["bcd"])):
                total[cut,e["pole"]]+=q
                ticks[e["tick"],cut]+=q
            b+=1
        for diag in (0,1):
            assert total[diag,1]+total[diag,-1]==w-r["n"]
            predicted = cap-samples[0]["cap"+suffix]-2*total[diag,-1]
            largest = max(largest,abs(predicted-y["sweep"]))
    assert largest<1e-6
    assert all(ticks[t,0]==ticks[t,1] for t,k in ticks)
    first = min((t for (t,k),q in ticks.items() if q and (stop<0 or t<stop)),default=-1)
    if j==0:
        assert first==r["first"]
        if r["scale"]=="hard":
            assert not events and r["late"]>.12
        if r["pulse"]=="odd" and r["shift"]==.5:
            assert all(q%2==0 for q in ticks.values())
            assert total[0,1]==total[0,-1] and total[1,1]==total[1,-1]
            assert max(abs(q["sweep"]) for q in samples)<1e-6
    return largest


def verify_history(rows,index,history,events):
    maximum = 0.
    for i,r in enumerate(rows):
        samples = history[i]
        ticks = np.array([b["tick"] for b in samples])
        stride = round(64/r["dt"])
        end = round(r["duration"]/r["dt"])
        expected = set(range(0,end+1,stride))
        for k in ("different","hit","first","stop0","stopp","stopm"):
            if r[k]!=-1:
                expected.add(r[k])
        assert np.array_equal(ticks,sorted(expected))
        assert all(s["norm"]>=r["margin"]-1e-10 for s in samples)
        assert samples[0]["half"]==r["start"] and samples[-1]["half"]==r["half"]
        assert samples[0]["sweep"]==0
        coeff = "sine" if r["pulse"]=="odd" else "mean"
        assert r["hit"]==next((s["tick"] for s in samples if abs(s[coeff])>=.01),-1)
        for j in range(3):
            err = verify_view(r,j,samples,events[i,j])
            maximum = max(maximum,err)
        def different(y):
            return len({y["w"+j] for j in VIEWS if y["edge"+j]>.1 and y["w"+j] is not None})>1
        assert r["different"]==next((s["tick"] for s in samples if different(s)),-1)
        assert min(s["edge0"] for s in samples if 4*s["tick"]>=3*end)>=r["late"]-1e-10
    for (n,p,eps,h,dt,shift,scale),i in index.items():
        if eps>=0:
            continue
        k = index[n,p,-eps,h,dt,shift,scale]
        assert len(history[i])==len(history[k])
        for a,b in zip(history[i],history[k],strict=True):
            assert a["tick"]==b["tick"] and abs(a["sweep"]+b["sweep"])<1e-8
            for j,m in zip("0pm","0mp"):
                assert a["w"+j]==b["w"+m]
                assert abs(a["edge"+j]-b["edge"+m])<1e-8
    return maximum


def verify_frames(rows,index,history,events):
    """Recompute whole-ring readings and match stored vertices near xy crossings."""
    chosen = {index[n,p,.01,.5,.2,.5,.5] for n in range(3,7) for p in ("even","odd")}
    frames = defaultdict(list)
    for r in read("profiles",PROFILE):
        i,t = int(r["id"]),int(r["tick"])
        frames[i,t].append([r[k] for k in ("stride","i","X","Y","Z")])
    assert {i for i,t in frames}==chosen
    witness = 0
    for i in sorted(chosen):
        r = rows[i]
        size = int(160*r["n"]/r["h"])
        end = round(r["duration"]/r["dt"])
        full = {0,end,*[int(r[k]) for k in ("first","different","hit") if r[k]>=0]}
        dense = set()
        if r["first"]>=0:
            first = int(r["first"])
            full.add(first-1)
            if r["n"]==5:
                dense = set(range(max(0,first-4),min(end,first+4)+1))
        full |= dense
        expected = set(full)
        if r["n"]==5:
            expected |= set(range(0,round(2048/r["dt"])+1,round(16/r["dt"])))
        assert {t for a,t in frames if a==i}==expected
        known = {int(b["tick"]):b for b in history[i]}
        for t in sorted(expected):
            step = 1 if t in full else 16
            data = np.array(frames[i,t])
            assert (data[:,0]==step).all() and np.array_equal(data[:,1],np.arange(0,size,step))
            field = data[:,2:]
            assert min(np.linalg.norm(field,axis=1))>=r["margin"]-1e-10
            if t==0:
                angle = K*(r["h"]*(data[:,1]+r["shift"])-80*r["n"])
                xy = field[:,0]+1j*field[:,1]
                assert np.max(abs(xy-sqrt(1-r["k2"])*np.exp(1j*angle)))<1e-12
                assert not field[:,2].any()
            if step!=1:
                continue
            for j,v in enumerate(VIEWS):
                if 0<=r["stop"+v]<=t:
                    continue
                w,floor = contour(field,j)
                change = sum(e["abc"]+e["acd"] for e in events[i,j] if e["tick"]<=t)
                assert w==r["n"]+change
                if t in known:
                    assert w==known[t]["w"+v] and abs(floor-known[t]["edge"+v])<1e-10
                if j==0 and t==r["first"]:
                    last = np.array(frames[i,t-1])[:,2:]
                    for e in events[i,0]:
                        if e["tick"]==t:
                            a = int(e["i"])
                            b = (a+1)%size
                            want = [last[a],field[a],field[b],last[b]]
                            assert np.max(abs(np.array(want)-patch(e)))<1e-12
                            witness += 1
        if dense:
            # The actual stored vectors must satisfy the update throughout
            # this short interval. Check all three components at each site.
            for t in sorted(dense)[1:-1]:
                past,now,future = [np.array(frames[i,x])[:,2:] for x in (t-1,t,t+1)]
                h,d = r["h"],r["dt"]
                lap = (np.roll(now,-1,axis=0)-2*now+np.roll(now,1,axis=0))/h**2
                force = (1-(now*now).sum(axis=1,keepdims=True))*now
                force[:,2] -= r["mu"]*now[:,2]
                inferred = (future+past-2*now)/d**2+GAMMA*(future-past)/(2*d)
                assert np.max(abs(inferred-lap-force))<1e-10
    return witness


def assess(rows,history,events):
    result = {}
    for i,r in enumerate(rows):
        final = history[i][-1]
        crossing = r["hit"]
        pred = r["predicted"]
        linear = (crossing<0 if pred<0 else crossing>=0 and abs(crossing/pred-1)<=.05)
        angle_ok = r["stop0"]<0
        late = [e for e in events[i,0] if 4*e["tick"]*r["dt"]>=3*r["duration"]]
        recovered = angle_ok and r["late"]>.5 and not late
        loss = recovered and abs(final["w0"])<r["n"]
        result[i] = dict(linear=linear,loss=loss,recovered=recovered,w=final["w0"],
                         different=r["different"]>=0,
                         distinct=len({final["w"+v] for v in VIEWS if final["w"+v] is not None})>1,
                         sweep=final["sweep"],correction=(None if not angle_ok else
                         final["w0"]-final["cap0"]-history[i][0]["w0"]+history[i][0]["cap0"]))
    return result


def check(verbose=False):
    uniform = control()
    rows,index,history,events,energy = tables()
    largest = verify_history(rows,index,history,events)
    witness = verify_frames(rows,index,history,events)
    verdict = assess(rows,history,events)
    groups = []
    for n,p in product(range(3,7),("even","odd")):
        cases = [index[n,p,.01,h,.4*h,.5,.5] for h in (1.,.5,.25)]
        values = [verdict[i] for i in cases]
        same = len({v["w"] for v in values})==1
        groups.append((same and all(v["loss"] for v in values),
                       all(v["different"] for v in values)))
    if verbose:
        print("Uniform crossing time and analytic bound",uniform)
        print("Maximal interpolated energy",max(energy),"max area identity residual",largest)
        print("First xy event patches checked directly against profiles",witness)
        print("n, pulse, scale, h, dt, shift, strength, predicted/actual onset, w0,"
              " recovery, loss, different, distinct at end, sweep, endpoint correction")
        for i,r in enumerate(rows):
            v = verdict[i]
            print(*(r[k] for k in ("n","pulse","scale","h","dt","shift","eps","predicted","hit")),
                  *(v[k] for k in ("w","recovered","loss","different","distinct","sweep","correction")))
    passed,different = np.sum(groups,axis=0)
    print(f"93   Checked 280 launches. {passed}/8 primary xy losses and "
          f"{different}/8 distinct-view tests passed on all three grids.")
    return rows,index,history,events,verdict


if __name__=="__main__":
    check("--details" in sys.argv)
