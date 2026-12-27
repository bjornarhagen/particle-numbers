"""Check the eleven-slot predictions. Pass --replay for verified trajectories."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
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


def samples():
    u = [min(2*j+1,255-2*j) for j in range(128)]
    return [v**3*(10*128**2-15*128*v+6*v*v) for v in u]


def initial(mask,bits):
    # Evaluate the nine-slot reference with two marked and seven empty slots.
    pulse = samples()
    n = 9*128
    total = 2*sum(pulse)
    variance = n*2*sum(x*x for x in pulse)-total*total
    scale = F(11*4003,5*40*4000)*(1<<bits)
    @lru_cache(None)
    def rounded(x):
        q = (total-n*x)*scale
        square = q*q/variance
        base = isqrt(square.numerator//square.denominator)
        midpoint = F(2*base+1,2)**2
        return base+int(square>=midpoint) if q>=0 else -base-int(square>midpoint)
    speed = [rounded(pulse[j%128] if (mask>>(j//128))&1 else 0) for j in range(wave.N)]
    return ([1<<bits]*wave.N,speed),([1<<bits]*wave.N,[0]*wave.N)


wave.profile = initial


def table(tag,source=None):
    if source:
        path = HERE.parent/source/(tag+".csv")
        if not path.exists():
            path = HERE/(tag+source[:3]+".csv")
        with path.open() as stream:
            yield from csv.DictReader(stream)
    else:
        yield from wave.data(tag)


def grouped(tag,source=None):
    rows = defaultdict(list)
    for r in table(tag,source):
        rows[r["case"]].append(r)
    if source is None:
        assert rows.keys()<=wave.MASKS.keys()
    return rows


def signed(patches):
    return {(int(r["tick"]),int(r["site"])):(int(r["positive"]),int(r["negative"]))
            for r in patches if int(r["positive"])+int(r["negative"])}


def trajectories(study,rings,replay,details):
    wave.MASKS = {name:sum(1<<j for j in taps) for name,(_,taps) in rings.items()}
    trials,controls,steps,layers,patches = (grouped(tag) for tag in
                                          ("trials","controls","envelope","states","patches"))
    curves,events = {},{}
    assert controls.keys()==wave.MASKS.keys()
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
        params = (study,case,wave.L,wave.H,wave.D,int(r["winding"]),
                  F(r["energy"])+F(r["error"]),int(r["certified"]))
        shape_ok = shape.check_case(test,params)[1]
        by_tick,history = wave.count_events(patches[case],r,False)
        if replay:
            wave.replay(case,good,steps[case],by_tick,states)
        events[case] = signed(patches[case])
        curves[case] = history
        if details:
            print(case,"last",r["last_tick"],"turns",history[-1],"converges",shape_ok)
    return curves,events


def transfer_bound():
    h,d = wave.H,wave.D
    assert (h,d,wave.G)==(F(1,16),F(1,40),F(3,50))
    chi = F(5,4)
    eta = F(3,2)/(2*h)
    lam = 1+2*(chi-1)/h**2
    p = lam*(1-d*d*lam/4)
    assert (lam,eta)==(129,12)
    assert p>0 and 1-d*d*lam/2-d*d*chi/h**2>=0 and 4*lam>48
    w = eta**2*lam/(lam-12)
    assert 133*p>=lam**2 and 133*chi*(1-d*d*lam/2)>=w
    assert w*h*h>=133*d*d*chi**2
    rho = F(289,1000)
    assert 133*d*d<rho*rho and (1+rho)/(1-rho)==F(1289,711)
    side = [F(v,128**5) for v in samples()]
    V = sum(t*t for t in side)/576-(sum(side)/576)**2
    gain2 = F(11,5)**2/V
    assert gain2<F("8.1")**2
    assert (1+d*wave.G/2)**2*F("8.1")**2*F(4,3)<p


def allowed(distance,tick,cap):
    return cap<=16*65536 and F(1289,711)**tick<F(2)**(2*distance-84)


def archived(source,n,case):
    rows = [r for r in table("patches",source) if r["case"]==case]
    trial, = [r for r in table("trials",source) if r["case"]==case]
    wave.N = n*128
    assert int(trial["ticks"])==6000 and int(trial["safe_bits"])>=80
    _,curve = wave.count_events(rows,trial,False)
    return curve,signed(rows),int(trial["peak_cap"])


def distance(j):
    def mismatch(x):
        slot = x//128
        a = slot%11 in (0,2,6)
        b = (13-slot)%27 in (0,2,7)
        return a!=b
    return next(m for m in range(27*128) if mismatch(j-m) or mismatch(j+1+m))


def predicted_contacts(events,cap,details):
    forecast = {1218:(525,1),1225:(550,1),1231:(517,-1),1235:(534,-1),
                1252:(736,-1),1254:(506,1),1416:(498,-1),1426:(469,1)}
    actual = events["027"]
    found = Counter()
    rows = list(table("contacts"))
    assert len(rows)==len(forecast)
    for q in rows:
        t = int(q["tick"])
        k,sign = forecast.pop(t)
        i = 128*14-2-k
        expected = int(sign>0),int(sign<0)
        assert events["g11"][t,i]==expected[::-1]
        assert sum(t==a for a,b in events["g11"])==1
        got = actual.get((t,k),(0,0))
        shifted = actual.get((t,k+128),(0,0))
        extra = sum(p+n for (a,b),(p,n) in actual.items() if a==t and b!=k)
        m = distance(i)
        assert m==min(i-383,2175-i)
        ok = allowed(m,t,cap)
        cols = "source positive negative target actual_pos actual_neg shifted_pos shifted_neg extra distance guaranteed"
        assert tuple(int(q[s]) for s in cols.split())==(i,*expected[::-1],k,*got,*shifted,extra,m,int(ok))
        if ok:
            assert got==expected
        found["guaranteed"] += int(ok)
        found["match"] += int(got==expected)
        found["shifted"] += int(shifted==expected)
        found["extra"] += extra
    if details:
        print("contacts",dict(found))


def curves_test(curves,details):
    rows = iter(table("changes"))
    misses = Counter()
    prev = None
    for t in range(6001):
        g,a,b,c = (curves[key][t] for key in ("g11","026","027","049"))
        h = (g,a,b,c)
        if t in (0,6000) or h!=prev:
            row = next(rows)
            cols = "tick W11 W026 W027 W049 baseline primary both opposite"
            assert tuple(int(row[s]) for s in cols.split())==(t,*h,a,a-b,a-b+c,a+b)
            prev = h
        for key,u in zip(("baseline","primary","both","opposite"),(a,a-b,a-b+c,a+b),strict=True):
            misses[key] += int(g!=u)
    assert next(rows,None) is None
    if details:
        print("misses",dict(misses))
        for label in ("027","049"):
            w = curves[label]
            print(label,"signed changes",[(i,w[i]-w[i-1]) for i in range(1,6001) if w[i]!=w[i-1]])


def verify(replay,details):
    csv.field_size_limit(1_000_000)
    shape.check_pi()
    transfer_bound()
    rings = {"027":(27,(0,2,7)),"049":(27,(0,4,9))}
    curves,events = trajectories("146",rings,replay,details)
    if len(curves)!=len(rings):
        assert all(not list(table(t)) for t in ("contacts","changes"))
        print("Incomplete trajectories",list(curves))
        return
    curves["026"],events["026"],_ = archived("124-triples",27,"026")
    curves["g11"],events["g11"],source_peak = archived("139-contact",11,"g11")
    peak, = [int(r["peak_cap"]) for r in table("trials") if r["case"]=="027"]
    predicted_contacts(events,max(peak,source_peak),details)
    curves_test(curves,details)
    print("146 checked two isolated triples and eight event predictions",
          "with replay" if replay else "conditional on recorded trajectories")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
