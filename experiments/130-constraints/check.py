"""Audit the signs, short-sum rank bounds, deletion forecasts and step records."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import product
from math import comb, isclose, sqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
GRID = dict(base=(64,10),fine=(128,20),finer=(256,40),time=(128,40))
GAMMA = (.05,.04,.03,.02,.066)
TOGGLE = ((1,21,19),(6,15,23),(6,17,23),(6,18,23),(6,19,23),(6,20,23),
          (11,21,19),(12,21,19),(13,21,23),(14,16,1),(19,25,17),(20,21,19))
U = {729:1,744:-1,743:-1,737:-1}
V = {734:1,724:1,714:1,689:1,732:-1,726:-1,712:-1,690:-1}
TAPS = {"D013":11,"D025":37,"D026":69,"D0137":139,"D028":261,"D027":133,"D0168":323}


def rows(name):
    path = HERE/(name+".csv")
    if name=="masks111" and not path.is_file():
        path = HERE.parent/"111-subsets"/"masks.csv"
    with path.open() as stream:
        yield from csv.DictReader(stream)


def code(points):
    return sum(1<<j for j in points)


def read_mask(r):
    pos = tuple(map(int,r["marks"].split()))
    x = code(pos)
    assert 0<=x<1<<27 and x.bit_count()==len(pos)==int(r["size"])
    return x


@lru_cache(None)
def starts(x):
    return tuple(((x+(x<<27))>>j)%(1<<27) for j in range(27))


def reverse(x):
    return int(bin(x)[2:][::-1],2)


def rank(rows):
    pivots = {}
    for row in rows:
        v = dict(row)
        while v:
            p = max(v)
            if p not in pivots:
                inv = pow(v[p],-1,101)
                pivots[p] = {i:k*inv%101 for i,k in v.items()}
                break
            mult = v[p]
            for i,x in pivots[p].items():
                q = (v.get(i,0)-mult*x)%101
                if q:
                    v[i] = q
                else:
                    v.pop(i,None)
    return len(pivots)


def geometry(original):
    def signed(x,k):
        m = Counter(t%(1<<k) for t in starts(x))
        m.subtract(t%(1<<k) for t in starts(reverse(x)))
        return {i:v for i,v in m.items() if v}
    full = {i:x for i,x in original.items() if x.bit_count()==6}
    assert len(full)==59
    assert rank(signed(x,13) for x in full.values())==54
    assert rank(signed(x,16) for x in full.values())==56
    assert len({min(starts(x)) for x in full.values()})==59
    for rel in (U,V):
        total = Counter()
        for j,q in rel.items():
            total.update({k:v*q for k,v in signed(full[j],15).items()})
        assert not any(total.values())
    # Count the distinct translated embeddings using bit intersections.
    weights = defaultdict(dict)
    used = set()
    for i,x in sorted(original.items()):
        if x.bit_count()<3:
            continue
        a,b = set(starts(x)),set(starts(reverse(x)))
        key = min(a|b)
        if key in used or a==b:
            continue
        used.add(key)
        for name,rel in (("U",U),("V",V)):
            val = sum(q*(sum(z&m==z for z in a)-sum(z&m==z for z in b))
                      for j,q in rel.items() for m in [full[j]])
            if val:
                weights[name,x.bit_count()][i] = val
    assert not weights["U",3]
    observed = {}
    spans = {}
    for row in rows("terms"):
        name,size,i = row["relation"],int(row["size"]),int(row["mask"])
        key = name,size,i
        assert key not in observed
        spans[i] = min(starts(original[i])).bit_length()
        assert int(row["span"])==spans[i]
        observed[key] = int(row["weight"])
    assert observed=={(name,j,i):v for (name,j),vals in weights.items() for i,v in vals.items()}
    for name,wanted in (("U",(None,16,16,18)),("V",(16,18,18,18))):
        assert tuple(min((spans[i] for i in weights[name,j]),default=None)
                     for j in range(3,7))==wanted
    assert weights["U",6]==U and weights["V",6]==V
    triple = {min(starts(original[i])):v for i,v in weights["V",3].items()}
    assert triple=={min(starts(code((0,7,15)))):2,min(starts(code((0,7,16)))):-1}
    smaller = {i for name,j,i in observed if j<6}
    assert Counter(original[i].bit_count() for i in smaller)=={3:2,4:26,5:37}
    return full,smaller,weights


def layout():
    original = {int(r["mask"]):read_mask(r) for r in rows("masks111")}
    full,smaller,weights = geometry(original)
    used = {min((*starts(x),*starts(reverse(x)))) for x in full.values()}
    masks = {}
    for r in rows("masks"):
        i,x = int(r["mask"]),read_mask(r)
        assert i not in masks and x&1 and min(starts(x)).bit_length()==int(r["span"])
        masks[i] = x
        def offsets(s):
            return [k for k,u in enumerate(starts(x)) if u&s==s]
        measured = tuple(int(r[key]) for key in TAPS)
        assert measured==tuple(len(offsets(v))-len(offsets(reverse(v))) for v in TAPS.values())
        if i in original:
            assert x==original[i] and r["role"]==("full" if i in full else "deletion")
            assert r["pair"]==r["side"]==""
        else:
            j,side = divmod(i-747,2)
            assert (r["role"],int(r["pair"]),r["side"])==("toggle",j,"XY"[side])
            a,b,z = TOGGLE[j]
            assert x==code((0,2,7,a,b,z if side==0 else 8))
            assert measured==(0,0,0,0,0,1,-side)
            assert offsets(133)==[0] and not offsets(reverse(133))
            assert not offsets(323) and offsets(reverse(323))==([0] if side else [])
            key = min((*starts(x),*starts(reverse(x))))
            assert key not in used
            used.add(key)
    order = sorted(smaller)+sorted(full)+list(range(747,771))
    assert list(masks)==order
    return masks,weights


def events(text,stop):
    values = list(map(int,text.split()))
    result = {}
    prev = 0
    for t,p,n in zip(values[::3],values[1::3],values[2::3],strict=True):
        assert prev<t<=stop and min(p,n)>=0
        result[t] = p,n
        prev = t
    return result


@lru_cache(None)
def pulse(cells):
    f = [1-abs((2*j+1)/cells-1) for j in range(cells)]
    v = [10*x**3-15*x**4+6*x**5 for x in f]
    mu = sum(v)*2/(9*cells)
    sigma = sqrt(sum(x*x for x in v)*2/(9*cells)-mu**2)
    return mu,2.2/sigma,sum((x-mu)**2 for x in v)/cells


def measure(r,f,x,s,g):
    cells,hz = GRID[g]
    h,d = 8/cells,1/hz
    assert (float(r["strength"]),float(r["gamma"]),float(r["h"]),float(r["dt"]))==(2.2,GAMMA[s],h,d)
    mu,A,power = pulse(cells)
    y = x.bit_count()/27
    initial = 108*A*A*(y*power+(1-y)*mu**2)
    charge = 216*A*abs(y*mu*9/2-mu)*(1+d*GAMMA[s]/2)
    for key,target in (("mean",mu),("gain",A),("energy0",initial),("charge0",charge),
                       ("half0",initial*(1+d*GAMMA[s]/2)**2)):
        assert isclose(float(r[key]),target,rel_tol=1e-10,abs_tol=1e-9)
    assert abs(float(r["half"])+float(r["work"])-float(r["defect"])-float(r["half0"]))<=(
        float(r["error"])+1e-9)
    if x.bit_count()==6:
        assert float(r["power"])<1e-11
    ac,bd = (events(f[key],hz*320) for key in ("ac","bd_changes"))
    assert bd.keys()<=ac.keys()
    net = {t:p-n for t,(p,n) in ac.items() if p!=n}
    mismatch = int(r["mismatch"])
    if not mismatch:
        assert all(p-n==net.get(t,0) for t,(p,n) in bd.items())
        assert sum(v for t,v in net.items() if t<=120*hz)==int(r["turns120"])
        assert sum(net.values())==int(r["turns"])
    last = int(r["last_tick"])
    assert len(ac)<=int(r["count"]) and last==max(ac,default=0)
    ok = (not mismatch and not int(r["bad"]) and int(r["turns"])==int(r["angle"])
          and float(r["error"])<1e-6 and abs(float(r["max_charge"])-float(r["charge0"]))<1e-6)
    assert int(r["resolved"])==ok
    stable = ok and last<=120*hz and float(r["late_edge"])>=.7
    return net,stable


def get_runs(masks):
    def schedule():
        for s,g in product(range(5),GRID):
            for i in masks:
                if (i>=747)==(s==4):
                    yield s,g,i
    logs = defaultdict(dict)
    stable = defaultdict(list)
    unresolved = []
    largest = 0
    for j,(key,trial,log) in enumerate(zip(schedule(),rows("trials"),rows("changes"),strict=True)):
        assert j==int(trial["id"])==int(log["id"])
        s,g,i = key
        assert (int(trial["setting"]),trial["mesh"],int(trial["mask"]))==key
        v,ok = measure(trial,log,masks[i],s,g)
        logs[s,g][i] = v
        stable[s,i].append(sum(v.values()) if ok else None)
        if not int(trial["resolved"]):
            unresolved.append(j)
        largest = max(largest,float(trial["error"]))
    assert j+1==2080
    full = {m:i for i,m in masks.items() if 688<=i<747}
    sym = []
    for x,i in full.items():
        for z in starts(reverse(x)):
            if z in full and i<=full[z]:
                sym.append((i,full[z]))
                break
    assert sorted(sym)==[(729,733),(731,731),(743,746)]
    for s,g in product(range(4),GRID):
        v = logs[s,g]
        for i,k in sym:
            assert v[i]=={t:-a for t,a in v[k].items()}
    print("130 unresolved",unresolved,"maximum energy error",largest)
    return logs,{p for p,end in stable.items() if len(end)==4 and None not in end and len(set(end))==1}


def inspect(records,weights,s,g,label,traces):
    # Accumulate winding first, then invert the triangular counting identity.
    ticks = defaultdict(Counter)
    for j in range(3,7):
        for i,q in weights[label,j].items():
            for t,v in traces[i].items():
                ticks[t][j] += q*v
    cells,hz = GRID[g]
    prev = (0,)*8
    total = [0]*4
    first = [None]*4
    actual = predicted = triple = None
    early = 0
    for t in sorted({0,120*hz,320*hz,*ticks}):
        for j,v in ticks[t].items():
            total[j-3] += v
        orders = []
        for j,x in enumerate(total,3):
            v = x-sum(comb(6-a,j-a)*b for a,b in enumerate(orders,3))
            orders.append(v)
            if v and first[j-3] is None:
                first[j-3] = t
                assert t>=(8*cells+1 if j==6 or (label=="V" and j>=4) else 7*cells+1)
        assert total[-1]==sum(orders)
        if label=="U":
            assert not orders[0]
        guess = sum(orders[:3])
        if actual is None and total[-1]:
            actual = t,total[-1],tuple(orders)
        if predicted is None and guess:
            predicted = t,guess
        if triple is None and orders[0]:
            triple = t,orders[0]
        if t==120*hz:
            early = guess
        current = (*total,*orders)
        if t in (0,320*hz) or current!=prev:
            r = next(records)
            assert (int(r["setting"]),r["mesh"],r["relation"],int(r["tick"]))==(s,g,label,t)
            assert tuple(int(r[k+str(j)]) for k in "DR" for j in range(3,7))==(
                tuple(a-b for a,b in zip(current,prev)))
        prev = current
    return actual,predicted,triple,first,orders,early


def verify(details=False):
    masks,weights = layout()
    logs,stable = get_runs(masks)
    records = rows("responses")
    results = Counter()
    for s,g,name in product(range(4),GRID,("U","V")):
        actual,pred,triple,first,orders,early = inspect(records,weights,s,g,name,logs[s,g])
        agreed = all((s,i) in stable for i in weights[name,6])
        if details:
            print("contrast",GAMMA[s],g,name,"first",actual,"forecast",pred,"triple",triple,
                  "orders start",first,"orders end",orders,"early",early,"stable",agreed)
        if actual:
            results["break"] += 1
            results["forecast"] += int(actual[:2]==pred)
        else:
            results["quiet"] += 1
            results["false_alarm"] += int(pred is not None)
        results["nonzero_final"] += int(bool(sum(orders)))
        results["stable_nonzero_final"] += int(bool(sum(orders)) and agreed)
        results["early_error"] += int(early!=sum(orders))
        results["late_error"] += int(bool(orders[-1]))
    assert next(records,None) is None
    toggles = Counter()
    for j in range(12):
        x,y = 747+2*j,748+2*j
        answers = [(sum(logs[4,g][x].values()),sum(logs[4,g][y].values())) for g in GRID]
        ok = (4,x) in stable and (4,y) in stable
        toggles["stable"] += int(ok)
        a,b = answers[0]
        toggles["hit"] += int(ok and (a,b)==(1,0))
        toggles["gap"] += int(ok and a-b==1)
        toggles["old_hit"] += int(ok and (a,b)==(0,0))
        toggles["old_gap"] += int(ok and a==b)
        if details:
            print("toggle",j,answers,"stable",ok)
    print("130  Verified 2,080 trajectories and 32 signed tests.",dict(results),dict(toggles))


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation.")
    verify("--details" in sys.argv)
