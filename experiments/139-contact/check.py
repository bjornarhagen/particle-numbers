"""Check the sector proof. Pass --replay for all six new reference trajectories."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
RINGS = {f"g{g}": (g,(0,2,6)) for g in range(11,15)}
RINGS["A"] = (39,(0,2,6,12,14,18,26,28,32))
RINGS["B"] = (39,(0,2,6,12,14,18,25,27,31))
THROUGH = 2100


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
wave.MASKS = {name:sum(1<<j for j in taps) for name,(_,taps) in RINGS.items()}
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
        assert rows.keys()<=RINGS.keys()
    return rows


def signed(patches):
    return {(int(r["tick"]),int(r["site"])):(int(r["positive"]),int(r["negative"]))
            for r in patches if int(r["positive"])+int(r["negative"])}


def new_results(replay,details):
    trials,controls,steps,layers,patches = (grouped(tag) for tag in
                                          ("trials","controls","envelope","states","patches"))
    curves,events = {},{}
    assert controls.keys()==RINGS.keys()
    for case,(n,taps) in RINGS.items():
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
        params = ("139",case,wave.L,wave.H,wave.D,int(r["winding"]),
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


def earlier():
    records = {}
    for source,n in (("124-triples",27),("136-approach",30)):
        trials,patches = grouped("trials",source),grouped("patches",source)
        wave.N = n*128
        for case in (["026"] if n==27 else ["12","13","14","15"]):
            r, = trials[case]
            assert int(r["ticks"])==6000 and int(r["safe_bits"])>=80
            _,history = wave.count_events(patches[case],r,False)
            if n==27:
                base = history
            else:
                records[int(case)] = signed(patches[case])
    return records,base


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
    left = 448-((-11+6+1)*128-1)
    right = 11*128-448
    m = min(left,right)
    assert m==960
    assert F(4,2**(2*m))*F(1289,711)**THROUGH<F(1,2**112)
    assert (4-F(1,2**56))**2>15
    assert 1+F(1,2**40)+F(1,2**16)<2
    caps = [int(r["peak_cap"]) for r in table("trials","136-approach") if r["case"]!="029"]
    caps += [int(r["peak_cap"]) for r in table("trials") if r["case"]=="g11"]
    assert len(caps)==5
    return max(caps)<=15*65536


def sectors(earlier_cells,g11):
    # Read each reference around the full ring starting at its first split.
    parts = defaultdict(dict)
    rows = set()
    for length,cells in [(11,g11),*earlier_cells.items()]:
        total = 11 if length==11 else 30
        for (tick,site),(p,n) in cells.items():
            offset = site-448
            if offset<0:
                offset += 128*total
            start = 0 if offset<128*length else length
            g = length if not start else total-length
            delta = offset-128*start
            if g==15 and start:
                continue
            assert 0<=delta<128*g and (tick,delta) not in parts[g]
            parts[g][tick,delta] = p,n
            label = "g11" if length==11 else str(length)
            rows.add((g,label,start,tick,site,delta,p,n))
    assert parts.keys()==set(range(11,19))
    for r in table("sectors"):
        rows.remove((int(r["gap"]),r["reference"],*(int(r[k]) for k in
                    ("start","tick","site","offset","positive","negative"))))
    assert not rows
    return parts


def history(cells):
    increments = Counter()
    for (t,j),(p,n) in cells.items():
        increments[t] += p-n
    curve = [0]
    for i in range(1,6001):
        curve.append(curve[-1]+increments[i])
    return curve


def prediction(g,base):
    if g==11:
        return [""]*6000+[1]
    impulses = {12:{1373:-1,1387:1,1428:-1,1858:-1,1878:1,1987:1,2081:-1},
                13:{1593:-1}}
    return [u+sum(v for j,v in impulses.get(g,{}).items() if j<=t) for t,u in enumerate(base)]


def expand(cells,end,n,shift=0):
    return Counter({(t,(j+shift)%n,s):v for (t,j),pair in cells.items() if t<=end
                    for s,v in enumerate(pair) if v})


def assess(parts,base,curves,events,proof,details):
    changes = grouped("changes")
    checks = grouped("checks")
    assert changes.keys()==RINGS.keys() and checks.keys()==RINGS.keys()-{"g11"}
    errors = {}
    for g,cells in sorted(parts.items()):
        target = prediction(g,base)
        scores = history(cells)
        errors[g] = [i for i,(a,b) in enumerate(zip(target,scores,strict=True)) if a!="" and a!=b]
        if details:
            print("sector",g,"signed cells",len(cells),"through 2100",scores[THROUGH],
                  "end",scores[-1],"misses",len(errors[g]),"first",errors[g][:1])
    for name,(n,marks) in RINGS.items():
        starts = marks[::3]
        assert marks==tuple(j+i for j in starts for i in (0,2,6))
        predicted = [0]*6001
        expected = {}
        for start,stop in zip(starts,(*starts[1:],n),strict=True):
            g = stop-start
            target = prediction(g,base)
            predicted = [x+y if y!="" else "" for x,y in zip(predicted,target,strict=True)]
            for (i,delta),val in parts[g].items():
                key = (i,(448+128*start+delta)%(128*n))
                assert key not in expected
                expected[key] = val
        assembled = history(expected)
        recorded = iter(changes[name])
        last = None
        misses = []
        for i,values in enumerate(zip(predicted,assembled,curves[name],strict=True)):
            if i in (THROUGH,6000) or values!=last:
                r = next(recorded)
                assert [r[k] for k in ("tick","forecast","assembled","actual")]==list(map(str,(i,*values)))
                last = values
            if values[0]!="" and values[0]!=values[2]:
                misses.append(i)
        assert next(recorded,None) is None
        if details:
            print("forecast",name,"misses",len(misses),"first",misses[:1],"last",misses[-1:])
        if name=="g11":
            continue
        assert len(checks[name])==2
        for row,end in zip(checks[name],(THROUGH,6000),strict=True):
            x = expand(expected,end,128*n)
            y = expand(events[name],end,128*n)
            z = expand(expected,end,128*n,128)
            if proof and end==THROUGH:
                assert x==y
            a = sum(i<=end for i in misses)
            b = sum(assembled[i]!=curves[name][i] for i in range(end+1))
            found = sum(min(v,y[k]) for k,v in x.items())
            shifted = sum(min(v,y[k]) for k,v in z.items())
            keys = "through forecast_misses assembled_misses predicted observed matched missing extra shifted"
            assert tuple(int(row[k]) for k in keys.split())==(
                    end,a,b,x.total(),y.total(),found,x.total()-found,y.total()-found,shifted)
        if name in ("A","B"):
            bond = 1409+128*(26 if name=="A" else 12)
            if details:
                print("tick 1593",name,bond,events[name].get((1593,bond)))
    if details:
        print("two longer rings, different readings",sum(a!=b for a,b in zip(curves["A"],curves["B"])))
        print("sector errors through 2100",{g:sum(i<=THROUGH for i in errors[g]) for g in errors})


def widths(parts,details):
    """Post-plan check of the sizes of local observations on this family."""
    sectors = {g:history(cells) for g,cells in parts.items()}
    # At most two groups contribute to a count starting on a marked slot.
    # The second following group cannot start before 22, while 6+9=15.
    features = {}
    for g in range(11,19):
        start = (0,2,6)
        marks = {*start, *(g+j for j in start)}
        pairs = [sum(j+b in marks for j in start) for b in (5,6,7)]
        triples = [sum(((j+2 in marks)-(j+b-2 in marks))*(j+b in marks) for j in start)
                   for b in range(6,10)]
        assert pairs==[int(g==11),1+(g==12),int(g in (11,13))]
        assert triples==[1,-int(g==11),-int(g==12),-int(g==13)]
        features[g] = pairs,triples
    # Lower bounds from two rings. Their reversals give the opposite
    # contrasts in winding and the same contrasts in words through width 9.
    def deck(g,k):
        marked = {a+b for a in (0,g) for b in (0,2,6)}
        return Counter(tuple((j+i)%30 in marked for i in range(k)) for j in range(30))
    assert deck(13,7)==deck(14,7) and deck(13,8)!=deck(14,8)
    for k in (8,9):
        diff = deck(13,k)
        diff.subtract(deck(14,k))
        assert all(v==diff[w[::-1]] for w,v in diff.items())
    failed,sharp = [],[]
    for t in range(THROUGH+1):
        y = {g:s[t] for g,s in sectors.items()}
        if len({y[g] for g in range(14,19)})>1:
            failed.append(t)
            continue
        u = y[14]
        for g,((p,q,r),(a,b,c,d)) in features.items():
            assert y[g]==u+p*(y[11]-u)+(q-1)*(y[12]-u)+(r-p)*(y[13]-u)
            assert y[g]==a*u+b*(u-y[11])+c*(u-y[12])+d*(u-y[13])
        if y[13]+y[17]!=y[14]+y[16]:
            sharp.append(t)
    if details:
        print("retrospective widths, failures",len(failed),"sharp ticks",len(sharp),
              "first",sharp[:1],"last",sharp[-1:])
    return not failed and THROUGH in sharp


def verify(replay,details):
    csv.field_size_limit(1_000_000)
    shape.check_pi()
    curves,events = new_results(replay,details)
    if curves.keys()!=RINGS.keys():
        assert all(not list(table(tag)) for tag in ("sectors","changes","checks"))
        print("Incomplete trajectories, checked",list(curves))
        return
    records,base = earlier()
    proof = transfer_bound()
    parts = sectors(records,events["g11"])
    assess(parts,base,curves,events,proof,details)
    sharp = widths(parts,details)
    print("139 checked six launches, eight sectors and event transfers",
          "with replay" if replay else "conditional on recorded trajectories","bound",proof,
          "widths",proof and sharp)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
