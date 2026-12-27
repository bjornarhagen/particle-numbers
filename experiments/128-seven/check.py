"""Independent checks of padding, event transfer, histogram limits and exact launch."""
from collections import Counter
import csv
from decimal import Decimal, Inexact, localcontext
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
from itertools import product
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
TAPS = {"026":(0,2,6),"017":(0,1,7),"037":(0,3,7)}
KEYS = {"026":(967,496,-1,1413,1),"017":(1204,533,1,1452,1),"037":(1157,470,-1,1384,0)}
SHIFT = 49*128
GRID = 2**36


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
wave.N,wave.L = 106*128,106*8
wave.MASKS = {name:sum(1<<(49+x) for x in taps) for name,taps in TAPS.items()}
wave.HERE = HERE
wave.coeff.cache_clear()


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
    speed = [sample(x if mask&(1<<j) else 0) for j in range(106) for x in pulse]
    return ([1<<bits]*wave.N,speed),([1<<bits]*wave.N,[0]*wave.N)


wave.profile = initial


def blank(states):
    with localcontext() as ctx:
        ctx.prec = 400
        ctx.traps[Inexact] = True
        def layer(which):
            v = states[which]
            assert len(set(v[:256]+v[-256:]))==1
            return [tuple(Decimal(z)/wave.Z for z in p) for p in v[:128]]
        base,distance,w,(A,K,G) = wave.proof.measure(
            layer("current"),layer("old"),Decimal(".0625"),Decimal(".025"))
    assert w==G==0 and distance>F(1,wave.Z)
    e = F(1,wave.Z)
    r = e*(2*A+e)
    extra = 8*(2*e*(K+e)/wave.D**2+2*e*e/wave.H**2+(2*(1+A*A)*r+r*r)/4)
    return base+extra,states["old"][0],states["current"][0]


def radial_floor(points):
    # Rebuild the rational squared distance to every segment before assembly.
    minimum = None
    for i,(x,y) in enumerate(points):
        u,v = points[i-1]
        dx,dy = x-u,y-v
        length = dx*dx+dy*dy
        projection = -(u*dx+v*dy)
        if 0<projection<length:
            value = F((x*v-y*u)**2,length)
        else:
            value = min(u*u+v*v,x*x+y*y)
        if minimum is None or value<minimum:
            minimum = value
    return wave.proof.down(F(minimum,wave.Z**2))-F(1,wave.Z)


def launches(replay,details):
    trials,controls,steps,layers,patches = (
        wave.grouped(tag) for tag in ("trials","controls","envelope","states","patches"))
    boxes,events = {},{}
    for case in TAPS:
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
        wave.terminal(r,states,success)
        assert radial_floor(states["current"])==F(r["lower"])
        by_tick,history = wave.count_events(patches[case],r,False)
        for cell in patches[case]:
            p,n = int(cell["positive"]),int(cell["negative"])
            if p+n:
                t,j = int(cell["tick"]),int(cell["site"])
                events[case,t,j] = (p,n,by_tick[t][j])
        if replay:
            wave.replay(case,success,steps[case],by_tick,states)
        boxes[case] = (history[-1],F(r["energy"])+F(r["error"]),F(r["lower"]),blank(states))
        if details:
            print(case,"last",r["last_tick"],"turns",history[-1],"prediction",KEYS[case][3:],
                  "changes",[(i,z-y) for i,(y,z) in enumerate(zip(history,history[1:]),1) if z!=y])
    return boxes,events


def geometry(boxes):
    # One fixed 321-slot witness ring with spacings 106,107,108.
    def mask(parts):
        return frozenset(start+(x if sign>0 else 7-x)
                         for start,(key,sign) in zip((0,106,213),parts,strict=True) for x in TAPS[key])
    def words(s,k):
        return Counter(tuple(int((j+i)%321 in s) for i in range(k)) for j in range(321))
    def lags(s):
        return Counter((j-i)%321 for i,j in product(s,repeat=2))
    def contribution(hist):
        result = []
        for a,b,c in TAPS.values():
            result.append(sum(number*w[a]*(w[b]-w[c-b])*w[c] for w,number in hist.items()))
        return result
    for parts in product(tuple(product(TAPS,(-1,1))),repeat=3):
        s = mask(parts)
        vals = [sum(sign for key,sign in parts if key==t) for t in TAPS]
        assert len(s)==9 and contribution(words(s,8))==vals
    for label,marks in TAPS.items():
        a,b = [mask([(label,sign)]*3) for sign in (-1,1)]
        assert lags(a)==lags(b)
        assert all({(offset+sign*i)%321 for i in a}!=b for offset in range(321) for sign in (-1,1))
        assert words(a,marks[2])==words(b,marks[2])
        assert words(a,marks[2]+1)!=words(b,marks[2]+1)
    plus,minus = [mask([("026",1),("017",s),("037",s)]) for s in (1,-1)]
    assert words(plus,7)==words(minus,7) and words(plus,8)!=words(minus,8)
    def turns(pattern):
        return sum(a*boxes[key][0] for a,key in zip(contribution(words(pattern,8)),TAPS))
    return turns(plus),turns(minus)


def assemblies(boxes,details):
    report = {}
    assert len({b[3] for b in boxes.values()})==1
    slot = boxes["026"][3][0]
    table = iter(wave.data("classes"))
    for label,keys in (("seven",["026"]),("eight",TAPS)):
        lower = min(boxes[k][2] for k in keys)
        parts = [boxes[k][0]*s for k in keys for s in (-1,1)]
        reachable = sorted({abs(a+b+c) for a in parts for b in parts for c in parts})
        ok = shapes = count = 0
        for n,m in product(range(318,541),reachable):
            r = next(table)
            count += 1
            assert (r["family"],int(r["n"]),int(r["turns"]))==(label,n,m)
            H = max(3*boxes[k][1]+(n-318)*slot for k in keys)
            proof = wave.proof.audit(r,8*n,wave.H,wave.D,wave.G,m,H,lower)
            certified = int(lower>0 and any(proof))
            assert int(r["certified"])==certified
            ok += certified
            test = {k[6:]:v for k,v in r.items() if k.startswith("limit_")}
            params = label,f"{n}/{m}",8*n,wave.H,wave.D,m,H,certified
            shapes += int(shape.check_case(test,params)[1])
        width = max((1+TAPS[k][-1] for k in keys if boxes[k][0]),default=0)
        report[label] = (count,ok,shapes,width if count==ok else None)
    assert next(table,None) is None
    if details:
        print("classes, protected, twist, sharp width",report)
    return report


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


def matches(events,details):
    prior = HERE.parent/"127-sites"/"events.csv"
    if not prior.is_file():
        prior = HERE/"events127.csv"
    earlier = {}
    with prior.open() as stream:
        for row in csv.DictReader(stream):
            case = row["case"]
            if row["study"]=="124" and case in TAPS:
                j,t = int(row["site"]),int(row["tick"])
                site = SHIFT+(j if j<2240 else j-3456)
                assert (case,t,site) not in earlier
                earlier[case,t,site] = row
    assert {a[0] for a in earlier}==set(TAPS)
    seen = set()
    score = Counter()
    for r in wave.data("contacts"):
        case,t,j = r["case"],int(r["tick"]),int(r["target"])
        key = case,t,j
        assert key not in seen and (key in events or key in earlier)
        seen.add(key)
        p,n,corners = events.get(key,(0,0,None))
        assert (p,n)==(int(r["actual_pos"]),int(r["actual_neg"]))
        rect = tuple(int(r[k]) for k in ("time_lo","time_hi","space_lo","space_hi"))
        if p+n==1:
            a,b,c,d = tuple(zip(corners[::2],corners[1::2]))
            axis(a,b,d,c,*rect[:2])
            axis(a,d,b,c,*rect[2:])
        else:
            assert rect==(0,GRID,0,GRID)
        delta = [r[k] for k in ("time_min","time_max","space_min","space_max")]
        v,w = int(r["predicted_pos"]),int(r["predicted_neg"])
        if key not in earlier:
            assert not any((v,w,*delta,r["reach"],r["source"],r["shifted_pos"],r["shifted_neg"]))
            score["extra"] += 1
            continue
        source = earlier[key]
        assert (v,w)==(int(source["positive"]),int(source["negative"]))
        assert r["source"]==source["site"]
        reach = min(abs(z-mark) for z in (j,j+1) for mark in (
            SHIFT+(max(TAPS[case])+1-27)*128-1,SHIFT+27*128))
        assert reach==int(r["reach"])
        shifted = events.get((case,t,(j+128)%wave.N),(0,0))[:2]
        assert shifted==(int(r["shifted_pos"]),int(r["shifted_neg"]))
        exact = reach>=t
        score["source_cells"] += 1
        score["stencil"] += int(exact)
        score["matched"] += int((v,w)==(p,n))
        score["shifted"] += int((v,w)==shifted)
        if exact:
            assert (v,w)==(p,n)
        if v+w==p+n==1:
            bounds = []
            for k,(x,y) in zip(("time","space"),(rect[:2],rect[2:])):
                u,s = int(source[k+"_lo"]),int(source[k+"_hi"])
                bounds.extend((max(0,max(x,u)-min(s,y)),max(abs(u-y),abs(x-s))))
            assert list(map(int,delta))==bounds
            if exact:
                assert bounds[0]==bounds[2]==0
            score["singles"] += 1
            score["close"] += int(max(bounds)<2**16)
        else:
            assert not any(delta)
    assert seen==set(events)|set(earlier)
    for label,(i,j,s,_,_) in KEYS.items():
        score["critical"] += int(events.get((label,i,j+SHIFT),(0,0))[:2]==(int(s>0),int(s<0)))
    if details:
        print("contact scores",dict(score))
    return score


def verify(replay=False,details=False):
    csv.field_size_limit(1_000_000)
    shape.check_pi()
    boxes,events = launches(replay,details)
    mixed = geometry(boxes)
    report = assemblies(boxes,details)
    score = matches(events,details)
    if details:
        print("mixed seven-word tie",mixed)
    return boxes,report,score


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    full = "--replay" in sys.argv
    verify(full,"--details" in sys.argv)
    print("128  Verified three padded launches, geometry and assembly tests",
          "with integer replay" if full else "conditional on the supplied trajectory ceilings")
