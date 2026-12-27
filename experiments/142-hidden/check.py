"""Audit cubic ties, oriented scattering and wave histories. Pass --replay for launch."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent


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
wave.HERE = HERE


def nums(items):
    return tuple(map(int,items.split()))


def history(tag,study):
    path = HERE.parent/study/(tag+".csv")
    if not path.exists():
        path = HERE/(tag+study[:3]+".csv")
    with path.open() as stream:
        return list(csv.DictReader(stream))


def orbit(m,n,sign):
    return {tuple(sorted((a+sign*i)%n for i in m)) for a in range(n)}


def least(marked):
    return min(sum(1<<j for j in m) for m in orbit(marked,27,1))


def inputs():
    old = {r["abc"]:r for r in history("pairs","140-blind") if r["n"]=="27"}
    assert len(old)==6
    for a,b in combinations(range(1,5),2):
        c = 9-b
        x = (0,c,c+a,c+9,c+9+a,18+a)
        y = (0,a,9,c+9,c+9+a,18+a)
        row = old.pop(f"{a}-{b}-{c}")
        assert sorted((least(x),least(y)))==[int(row["x"]),int(row["y"])]
        assert int(row["roots_all"])==1
        yield f"{a}{b}{c}",27,x,y
    assert not old
    original = history("masks","96-triples")[0]
    assert original["pair"]=="0" and original["n"]=="24"
    yield "known",24,nums(original["a"]),nums(original["b"])
    for name in ("new","mirror"):
        def expand(occupied):
            # In the asymmetric test 3j+2 copies the mark six slots earlier.
            return tuple(i for i in range(36)
                         if (i//3-6*(name=="new" and i%3==2))%12 in occupied)
        yield name,36,expand({0,1,3,4,5,8}),expand({0,3,4,5,7,8})


def differences(n,x,y):
    def lag(m):
        return [sum((i+k)%n in m for i in m) for k in range(n)]
    def contrasts(offsets):
        def tally(mask):
            return sum(all((i+j)%n in mask for j in offsets) for i in mask)
        return tally(x)-tally(y)
    counts = lag(x)
    assert lag(y)==counts
    triples = {(u,w):contrasts((u,w)) for u,w in combinations(range(1,n),2)}
    fourth = sum(contrasts(t)!=0 for t in combinations(range(1,n),3))
    return counts,triples,fourth


def cancellation(label,n,triples):
    if n!=27:
        assert not any(triples.values())
        return ""
    a,b,c = map(int,label)
    d = b+c-a
    first = []
    for w in range(1,27):
        coeff = [0]+[triples[w-j,w] for j in range(1,w)]
        if sum(v*(1<<(w-j)) for j,v in enumerate(coeff)):
            first.append(w+1)
        for j in range(w-1,d-1,-1):
            v = coeff[j]
            coeff[j-d] -= v
            coeff[j-d+b-a] += v
            coeff[j-d+b] += v
            coeff[j] = 0
        assert not any(coeff)
    assert first[0]==a+b+c+1
    return str(first[0])


def chord_error(n,x,y):
    def counts(mask):
        def multiplicity(i,j):
            z = int(i in mask and j in mask)
            if n%2==0:
                u,v = (j+n//2)%n,(i+n//2)%n
                if (i,j)!=(u,v):
                    z += int(u in mask and v in mask)
            return z
        return [multiplicity(i,j) for i in range(n) for j in range(n)
                if i!=j and (n%2 or (i,j)<=((j+n//2)%n,(i+n//2)%n))]
    fixed = counts(x)
    def distance(m):
        norm = sum(abs(a-b) for a,b in zip(fixed,counts(m),strict=True))
        assert norm%2==0
        return norm//2
    return min(distance(set(m)) for s in (1,-1) for m in orbit(y,n,s))


def common(n,x,y):
    def histogram(marked,k):
        return Counter(tuple((i+j)%n in marked for j in range(k)) for i in range(n))
    for w in range(n,0,-1):
        if histogram(x,w)==histogram(y,w):
            return w
    raise AssertionError("Unequal mark counts")


def coverage(n,x,y):
    if n!=27:
        return ""
    a,b = [orbit(mask,n,1)|orbit(mask,n,-1) for mask in (x,y)]
    result = []
    for r in history("pairs","103-neighborhoods"):
        if r["n"]!="27":
            continue
        u,v = nums(r["X"]),nums(r["Y"])
        if (u in a and v in b) or (u in b and v in a):
            result.append(r["pair"])
    assert len(result)<=1
    return result[0] if result else ""


def geometry(details):
    rows = list(wave.data("pairs"))
    info = {}
    rings = {}
    for label,n,x,y in inputs():
        assert len(x)==len(y)==len(set(x))==len(set(y))
        r, = [r for r in rows if r["pair"]==label]
        assert int(r["slots"])==n and nums(r["X"])==x and nums(r["Y"])==y
        assert coverage(n,x,y)==r["seen103"]
        u,v = set(x),set(y)
        counts,triples,fourth = differences(n,u,v)
        assert nums(r["lag_counts"])==tuple(counts)
        assert int(r["triples_different"])==sum(z!=0 for z in triples.values())
        assert int(r["fourths_different"])==fourth
        if n!=27:
            assert all((i+n//2)%n not in m for m in (u,v) for i in m)
            assert fourth>0
        first = cancellation(label,n,triples)
        assert r["first_half"]==first
        width = common(n,u,v)
        assert int(r["common_width"])==width
        z = chord_error(n,u,v)
        assert int(r["oriented_min"])==z
        assert (x in orbit(y,n,1))==bool(int(r["rotated"]))
        assert (x in orbit(y,n,-1))==bool(int(r["rotated_reflected"]))
        if details:
            print(label,"shared width",width,"oriented",z,"4th-order differences",fourth,
                  "prior",r["seen103"])
        if label=="mirror":
            assert x in orbit(y,n,-1) and z==0
            continue
        assert x not in orbit(y,n,1)|orbit(y,n,-1) and z>0
        info[label] = n,width
        rings[label+"X"] = n,x
        rings[label+"Y"] = n,y
    assert len(rows)==9 and len(rings)==16
    return info,rings


@lru_cache(None)
def factors(n):
    shift = 3 if n==24 else 4
    u = [min(8*j+shift,1024-8*j-shift) for j in range(128)]
    pulse = [t**3*(10*512**2-15*t*512+6*t*t) for t in u]
    count = 6 if n==27 else n//2
    total = count*sum(pulse)
    variance = 128*n*count*sum(v*v for v in pulse)-total*total
    strength = F(11 if n==27 else 8,5)
    return pulse,total,variance,strength


def initial(mask,bits):
    pulse,total,var,a = factors(wave.N//128)
    n = wave.N
    den = 160_000**2*var
    @lru_cache(None)
    def start(v):
        # d(1+gamma d/2) = 4003/160000
        q = (n*v-total)*a.numerator*4003*(1<<bits)
        divisor = den*a.denominator**2
        base = isqrt(q*q//divisor)
        gap = 4*q*q-divisor*(2*base+1)**2
        return base+int(gap>=0) if q<0 else -base-int(gap>0)
    older = [start(pulse[j%128] if (mask>>(j//128))&1 else 0) for j in range(n)]
    return ([1<<bits]*n,older),([1<<bits]*n,[0]*n)


def grouped(tag,rings):
    rows = defaultdict(list)
    for r in wave.data(tag):
        rows[r["case"]].append(r)
    assert rows.keys()<=rings.keys()
    return rows


def launches(rings,replay,details):
    wave.profile = initial
    wave.MASKS = {case:sum(1<<j for j in taps) for case,(n,taps) in rings.items()}
    trials,controls,steps,layers,patches = (grouped(tag,rings) for tag in
                                          ("trials","controls","envelope","states","patches"))
    curves,events = {},{}
    assert controls.keys()==rings.keys()
    for case,(n,taps) in rings.items():
        wave.L,wave.N = n*8,n*128
        wave.coeff.cache_clear()
        used = controls[case]
        assert [int(z["bits"]) for z in used]==[128,1536,2048,2560][:len(used)]
        assert len(used)>=2
        for row in (used[:-1] if trials[case] else used):
            assert int(row["safe_bits"])<80 and not row["mirrored_ok"] and not row["mirrored_winding"]
            if replay or row["bits"]=="128":
                wave.replay(case,row)
        if not trials[case]:
            assert len(used)==4 and not (layers[case] or steps[case] or patches[case])
            continue
        r, = trials[case]
        end,bits,safe = [int(r[k]) for k in ("ticks","bits","safe_bits")]
        assert end==len(steps[case])==wave.END==6000 and safe>=80
        caps = [int(x["cap"]) for x in steps[case]]
        assert max(caps)==int(r["peak_cap"])
        assert all(0<=int(x["next_chord_units"])<2**32 for x in steps[case])
        assert wave.budget(bits,caps,steps[case])==(end,safe)
        good = used[-1]
        assert (bits,end,safe)==tuple(int(good[k]) for k in ("bits","tick","safe_bits"))
        wave.start(case,bits,good)
        states = {row["side"]:list(zip(map(int,row["real"].split()),map(int,row["imag"].split()),
                                        strict=True)) for row in layers[case]}
        assert len(layers[case])==2 and all(len(v)==wave.N for v in states.values())
        wave.terminal({k:v for k,v in r.items() if not k.startswith("limit_")},states,good)
        test = {k[6:]:v for k,v in r.items() if k.startswith("limit_")}
        params = ("142",case,wave.L,wave.H,wave.D,int(r["winding"]),
                  F(r["energy"])+F(r["error"]),int(r["certified"]))
        shape_ok = shape.check_case(test,params)[1]
        by_tick,history = wave.count_events(patches[case],r,False)
        if replay:
            wave.replay(case,good,steps[case],by_tick,states)
        events[case] = Counter()
        for row in patches[case]:
            for key in ("positive","negative"):
                events[case][int(row["tick"]),key] += int(row[key])
        curves[case] = history
        if details:
            print(case,"last",r["last_tick"],"turns",history[-1],"converges",shape_ok)
    return curves,events,{name:int(row[0]["peak_cap"]) for name,row in trials.items() if row}


def prefix(n,width,cap):
    # Check the matched neighborhoods even on the slot boundary.
    for j in range(128):
        start = (j+1-64*width+64)//128
        margin = min(j-128*start+1,128*(start+width)-j-1)
        assert margin>=64*(width-1)
    m = 64*(width-1)
    _,_,var,a = factors(n)
    variance = F(var,(n*128*512**5)**2)
    assert wave.H==F(1,16) and wave.D==F(1,40) and wave.G==F(3,50)
    cost = (1+wave.D*wave.G/2)**2*a*a*F(4,3)/variance
    if cap>16*65536 or cost>=129*(1-129*wave.D**2/4):
        return m,0
    chi,eta = F(5,4),12
    lam = 1+2*(chi-1)/wave.H**2
    p = lam*(1-wave.D**2*lam/4)
    assert lam==129 and 0<cost<p and 1-wave.D**2*lam/2-wave.D**2*chi/wave.H**2>=0
    w = eta**2*lam/(lam-12)
    assert 133*p>=lam**2 and 133*chi*(1-wave.D**2*lam/2)>=w
    assert w*wave.H**2>=133*wave.D**2*chi**2
    assert 133*wave.D**2<F(289,1000)**2
    # The first positive tick that fails the squared weighted-tail test.
    t,x,y = 0,1<<84,1<<(2*m)
    while x<y and t<=6000:
        x *= 1289
        y *= 711
        t += 1
    return max(m,t-1),1


def verify(replay,details):
    csv.field_size_limit(1_000_000)
    shape.check_pi()
    info,rings = geometry(details)
    curves,events,caps = launches(rings,replay,details)
    rows = list(wave.data("comparisons"))
    checked = 0
    for label,(n,width) in info.items():
        a,b = label+"X",label+"Y"
        if a not in curves or b not in curves:
            continue
        r, = [r for r in rows if r["pair"]==label]
        limit,budget = prefix(n,width,max(caps[a],caps[b]))
        assert int(r["through"])==limit and int(r["budget"])==budget
        first = [i for i in range(1,6001) if any(events[a][i,s]!=events[b][i,s]
                                                 for s in ("positive","negative"))]
        u,v = curves[a],curves[b]
        signed = [t for t in range(1,6001) if u[t]!=v[t]]
        absolute = [t for t in range(1,6001) if abs(u[t])!=abs(v[t])]
        assert all(not x or x[0]>limit for x in (first,signed,absolute))
        for key,column,seq in (("counts","count_ticks",first),("winding","winding_ticks",signed),
                               ("absolute","absolute_ticks",absolute)):
            assert r["first_"+key]==(str(seq[0]) if seq else "") and int(r[column])==len(seq)
        assert int(r["permanent"])==1
        assert int(r["final_X"])==u[-1] and int(r["final_Y"])==v[-1]
        if details:
            print(label,"common through",limit,"differences",first[:1],signed[:1],absolute[:1],
                  "final",u[-1],v[-1],"absolute split",abs(u[-1])!=abs(v[-1]))
        checked += 1
    assert len(rows)==checked
    print("142 checked 9 scattering comparisons and",checked,"of 8 launch pairs",
          "with replay" if replay else "conditional on recorded trajectories")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
