"""Check two-group spacings, event transfer, local rules and exact launches."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
from itertools import product
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
GRID = 2**36
CASES = {"029":(0,2,9), "12":(0,2,6,12,14,18), "13":(0,2,6,13,15,19),
         "14":(0,2,6,14,16,20), "15":(0,2,6,15,17,21)}


def helper(name):
    path = HERE.parent/name/"check.py"
    alias = "check"+name[:3]
    if not path.exists():
        path = HERE/(alias+".py")
    spec = importlib.util.spec_from_file_location(alias,path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


wave = helper("119-launch")
shape = helper("125-limits")
wave.MASKS = {name:sum(1<<x for x in taps) for name,taps in CASES.items()}
wave.HERE = HERE


def initial(mask,bits):
    # Scale the pulse by 128^5 and its first two moments by 9*128.
    half = [k**3*(10*128**2-15*k*128+6*k*k) for k in range(1,128,2)]
    pulse = half+half[::-1]
    n = 9*128
    total = 2*sum(pulse)
    variance = n*2*sum(x*x for x in pulse)-total*total
    scale = F(11*4003,5*40*4000)*(1<<bits)
    @lru_cache(None)
    def sample(x):
        q = (total-n*x)*scale
        square = q*q/variance
        base = isqrt(square.numerator*square.denominator)//square.denominator
        threshold = F(2*base+1,2)**2
        return base+int(square>=threshold) if q>=0 else -base-int(square>threshold)
    speed = [sample(x if mask&(1<<j) else 0) for j in range(wave.N//128) for x in pulse]
    return ([1<<bits]*wave.N,speed),([1<<bits]*wave.N,[0]*wave.N)


wave.profile = initial


def geometry():
    def deck(marks,k):
        return Counter(tuple(int((j+i)%30 in marks) for i in range(k)) for j in range(30))
    masks = [set(CASES[str(g)]) for g in range(12,16)]
    for g,x in enumerate(masks,12):
        assert x=={shift+j for shift in (0,g) for j in (0,2,6)}
        assert sum(n*w[0]*(w[2]-w[4])*w[6] for w,n in deck(x,7).items())==2
        assert min((g-7)*128+1,(23-g)*128+1)==2*((g-7)*64+1)-1
    a,b,c,d = masks
    assert deck(a,7)!=deck(b,7)==deck(c,7)==deck(d,7)
    assert deck(b,8)!=deck(c,8)==deck(d,8)
    for x in (b,c):
        assert all({(j+i)%30 for j in x}!=x for i in range(1,30))
    def pairs(x):
        return Counter((i-j)%30 for i,j in product(x,repeat=2))
    assert pairs(b)[7]!=pairs(c)[7]
    for k in (7,8,9):
        diff = deck(b,k)
        diff.subtract(deck(c,k))
        assert all(diff[word[::-1]]==v for word,v in diff.items())
    for g,x in enumerate(masks,12):
        for s in (-1,1):
            y = {s*j%30 for j in x}
            H = deck(y,10)
            def contrast(k):
                return sum(v*w[0]*w[k]*(w[2]-w[k-2]) for w,v in H.items())
            prediction = s*(1+(g>=14))
            assert (contrast(6),contrast(8),contrast(9))==(2*s,-s*(g==12),-s*(g==13))
            assert sum(contrast(k) for k in (6,8,9))==prediction
            P = pairs(y)
            assert (P[6],P[7])==(2+(g==12),int(g==13))
            assert (contrast(6)//2)*(4-P[6]-P[7])==prediction
    for gap in (12,13):
        assert {gap+2-j for j in (0,2,gap-4)}=={6,gap,gap+2}


def launches(replay,details):
    def grouped(name):
        items = defaultdict(list)
        for row in wave.data(name):
            items[row["case"]].append(row)
        assert items.keys()<=CASES.keys()
        return items
    trials,controls,steps,layers,patches = (
        grouped(tag) for tag in ("trials","controls","envelope","states","patches"))
    curves,events = {},{}
    assert controls.keys()==CASES.keys()
    for case in CASES:
        wave.L = 216 if case=="029" else 240
        wave.N = wave.L*16
        wave.coeff.cache_clear()
        if not trials[case]:
            assert not (layers[case] or steps[case] or patches[case])
            assert [int(z["bits"]) for z in controls[case]]==[128,1536,2048,2560]
            for row in controls[case]:
                assert int(row["safe_bits"])<80
                if replay or row["bits"]=="128":
                    wave.replay(case,row)
            continue
        r, = trials[case]
        end,bits,safe = [int(r[k]) for k in ("ticks","bits","safe_bits")]
        assert end==len(steps[case])==6000 and safe>=80
        caps = [int(x["cap"]) for x in steps[case]]
        assert max(caps)==int(r["peak_cap"])
        assert all(0<=int(x["next_chord_units"])<2**32 for x in steps[case])
        assert wave.budget(bits,caps,steps[case])==(end,safe)
        failures = controls[case][:-1]
        assert [int(x["bits"]) for x in controls[case]]==[128,1536,2048,2560][:1+len(failures)]
        assert failures
        for row in failures:
            assert int(row["safe_bits"])<80 and not row["mirrored_ok"] and not row["mirrored_winding"]
            if replay or row["bits"]=="128":
                wave.replay(case,row)
        success = controls[case][-1]
        assert (bits,end,safe)==tuple(int(success[k]) for k in ("bits","tick","safe_bits"))
        wave.start(case,bits,success)
        states = {row["side"]:list(zip(map(int,row["real"].split()),map(int,row["imag"].split()),
                                        strict=True)) for row in layers[case]}
        assert len(layers[case])==2 and all(len(v)==wave.N for v in states.values())
        wave.terminal({k:v for k,v in r.items() if not k.startswith("limit_")},states,success)
        test = {k[6:]:v for k,v in r.items() if k.startswith("limit_")}
        params = ("136",case,wave.L,wave.H,wave.D,int(r["winding"]),
                  F(r["energy"])+F(r["error"]),int(r["certified"]))
        shape_ok = shape.check_case(test,params)[1]
        by_tick,history = wave.count_events(patches[case],r,False)
        for cell in patches[case]:
            p,n = int(cell["positive"]),int(cell["negative"])
            if p+n:
                t,j = int(cell["tick"]),int(cell["site"])
                events[case,t,j] = (p,n,by_tick[t][j])
        if replay:
            wave.replay(case,success,steps[case],by_tick,states)
        curves[case] = history
        if details:
            print(case,"last",r["last_tick"],"turns",history[-1],"converges",shape_ok,
                  "changes",[(i,z-y) for i,(y,z) in enumerate(zip(history,history[1:]),1) if z!=y])
    return curves,events


def axis(a,b,c,d,lo,hi):
    assert 0<=lo<hi<=GRID
    if (lo,hi)==(0,GRID):
        return
    def determinant_sign(k):
        def side(u,v):
            return [(z-2*GRID,z+2*GRID) for z in
                    (x*(GRID-k)+y*k for x,y in zip(u,v))]
        x,y = side(a,b)
        r,s = side(c,d)
        positive = [u*v for u,v in product(x,s)]
        negative = [u*v for u,v in product(y,r)]
        return int(min(positive)>max(negative))-int(max(positive)<min(negative))
    assert determinant_sign(0)==determinant_sign(lo)!=0
    assert determinant_sign(GRID)==determinant_sign(hi)==-determinant_sign(0)


def sources(curves,events):
    def read(name):
        p = HERE.parent/"124-triples"/(name+".csv")
        if not p.is_file():
            p = HERE/(name+"124.csv")
        with p.open() as stream:
            for row in csv.DictReader(stream):
                if row["case"] in ("026","028"):
                    yield row
    old = {r["case"]:r for r in read("trials")}
    caps = {name:int(r['peak_cap']) for name,r in old.items()}
    caps.update({r['case']:int(r['peak_cap']) for r in wave.data('trials')})
    assert old.keys()=={"026","028"}
    rows = defaultdict(list)
    for r in read("patches"):
        rows[r["case"]].append(r)
    wave.N = 3456
    for case,r in old.items():
        assert int(r["certified"])==1
        cells,curves[case] = wave.count_events(rows[case],r,False)
        for row in rows[case]:
            p,n = int(row["positive"]),int(row["negative"])
            if p+n:
                t,j = int(row["tick"]),int(row["site"])
                events[case,t,j] = p,n,cells[t][j]
    assert all(w==int(1373<=t<1387 or t>=1428) for t,w in enumerate(curves["028"]))
    return caps


def compare(curves,details):
    turns = ("026","028","029","12","13","14","15")
    changes = {0,6000,1593}
    for a in curves.values():
        changes.update(t for t in range(1,6001) if a[t]!=a[t-1])
    entries = iter(wave.data("changes"))
    tests = defaultdict(list)
    for i in range(6001):
        base = curves["026"][i]*2
        pred = base-curves["028"][i],base-int(i>=1593),base,base
        observed = base-curves["029"][i]
        if i in changes:
            r = next(entries)
            assert tuple(int(r[k]) for k in ("tick W026 W028 W029 W12 W13 W14 W15 base "
                       "pred12 pred13 observed13 pred14 pred15").split())==(
                        i,*(curves[key][i] for key in turns),base,*pred[:2],observed,*pred[2:])
        for g,w in enumerate(pred,12):
            actual = curves[str(g)][i]
            for test,value in (("base",base),("prediction",w),("isolated",observed if g==13 else w)):
                tests[g,test].append(actual!=value)
        tests[0,"029"].append(curves["029"][i]!=int(i>=1593))
    assert next(entries,None) is None
    if details:
        for name,flags in tests.items():
            misses = [i for i,v in enumerate(flags) if v]
            print(name,"misses, first and last",len(misses),misses[:1],misses[-1:])


def bounds(event,r,label):
    p,n,v = event
    a,b,c,d = [int(r[label+"_"+k]) for k in ("t0","t1","x0","x1")]
    if p+n==1:
        A,B,C,D = list(zip(v[::2],v[1::2]))
        axis(A,B,D,C,a,b)
        axis(A,D,B,C,c,d)
    else:
        assert (a,b,c,d)==(0,GRID,0,GRID)
    return a,b,c,d


def distance(source,g,site,offset,sign):
    # Scan out from the patch on both sides in source coordinates.
    marks = set(map(int,source))
    other = set(CASES[str(g)])
    def different(index):
        a = (index//128)%27 in marks
        b = (offset+sign*(index//128))%30 in other
        return a!=b
    for d in range(270*128):
        if different(site-d) or different(site+1+d):
            return d
    raise AssertionError("periodic sources identical")


def weighted_test():
    h,d = wave.H,wave.D
    chi = F(3+F(1,3),2)
    eta = (3-F(1,3))/(2*h)
    lam = 1+2*(chi-1)/h**2
    p = lam*(1-d*d*lam/4)
    assert (chi,eta,lam,p)==(F(5,3),F(64,3),F(1027,3),F(18663671,57600))
    assert p>0 and 1-d*d*lam/2-d*d*chi/h**2>=0 and 4*lam>48
    w = eta**2*lam/(lam-12)
    assert 362*p>=lam**2 and 362*chi*(1-d*d*lam/2)>=w
    assert w*h*h>=362*d*d*chi**2 and 362*d*d<F(12,25)**2
    assert (1+F(12,25))/(1-F(12,25))==F(37,13)
    side = [F(i,128) for i in range(1,128,2)]
    pulse = [t**3*(10-15*t+6*t*t) for t in side]
    V = sum(t*t for t in pulse)/288-(sum(pulse)/288)**2
    gain2 = F(11,5)**2/V
    assert gain2<F("8.1")**2
    assert (1+d*wave.G/2)**2*gain2*F(9,8)/p<F(1,4)


def verify_contacts(curves,events,caps,details):
    expected = set()
    for (name,i,j) in events:
        if len(name)!=3 or curves[name][i]==curves[name][i-1]:
            continue
        if name=="026":
            for g in range(12,16):
                expected.add((name,i,j,g,0,1))
                expected.add((name,i,j,g,g,1))
        else:
            g = 12 if name=="028" else 13
            expected.add((name,i,j,g,g+2,-1))
    score = Counter()
    targets,required_ticks = set(),set()
    for r in wave.data("contacts"):
        name = r["source"]
        i,j,g,q,s = (int(r[k]) for k in ("tick","bond","gap","offset","sign"))
        expected.remove((name,i,j,g,q,s))
        x = j if j<19*128 else j-3456
        def mapped(k):
            slot,tap = divmod(k,128)
            return (q+s*slot)%30*128+(tap if s==1 else 127-tap)
        site = mapped(x if s==1 else x+1)
        assert int(r["target"])==site
        h = distance(name,g,x,q,s)
        assert h==int(r["reach"])
        origin = events[name,i,j]
        dest = events.get((str(g),i,site),(0,0,None))
        shifted = events.get((str(g),i,(site+128)%3840),(0,0,None))
        a,b,c,d = bounds(origin,r,"source")
        if s<0:
            c,d = GRID-d,GRID-c
        x,y,u,v = bounds(dest,r,"target")
        guess = origin[:2][::s]
        for key,t in (("predicted",guess),("actual",dest),("shifted",shifted)):
            assert tuple(int(r[key+"_"+k]) for k in ("pos","neg"))==t[:2]
        fields = [r[k] for k in ("time_min","time_max","space_min","space_max")]
        match = guess==dest[:2]
        if sum(guess)==sum(dest[:2])==1:
            limits = [max(0,x-b,a-y),max(abs(x-b),abs(a-y)),
                      max(0,u-d,c-v),max(abs(u-d),abs(c-v))]
            assert list(map(int,fields))==limits
            if h>=i:
                assert limits[0]==limits[2]==0
            score["close"] += int(match and max(limits)<2**16)
        else:
            assert not any(fields)
        weighted = max(caps[name],caps[str(g)])<=2**20 and F(37,13)**i<=F(9**h,2**160)
        assert int(r["weighted"])==int(weighted)
        if h>=i or weighted:
            assert match
            if sum(guess)==1:
                assert limits[0]==limits[2]==0
        score["weighted"] += int(weighted)
        score["weighted_only"] += int(weighted and h<i)
        score["targets"] += 1
        score["matched"] += int(match)
        score["forced"] += int(h>=i)
        score["shifted"] += int(guess==shifted[:2])
        if match:
            targets.add((str(g),i,site))
        required_ticks.add((str(g),i))
    assert not expected
    extra = {k for k in events if k[:2] in required_ticks}-targets
    score["extras"] = len(extra)
    if details:
        print("contact scores",dict(score))


def verify(replay,details):
    csv.field_size_limit(1_000_000)
    shape.check_pi()
    geometry()
    curves,events = launches(replay,details)
    if curves.keys()!=CASES.keys():
        assert not list(wave.data("changes")) and not list(wave.data("contacts"))
        print("Incomplete trajectories, verified",list(curves))
        return
    caps = sources(curves,events)
    weighted_test()
    compare(curves,details)
    verify_contacts(curves,events,caps,details)
    print("136 verified five trajectories, compression and transfer tests",
          "with independent replay" if replay else "conditional on recorded trajectories")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
