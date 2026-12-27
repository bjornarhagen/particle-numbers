"""Verify sign-pattern comparisons and energy bounds. Add --replay for the four launches."""
from collections import Counter
import csv
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
from itertools import product
from math import isqrt, lcm
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
source = HERE.parent/"146-rebound"/"check.py"
if not source.is_file():
    source = HERE/"check146.py"
spec = importlib.util.spec_from_file_location("check146",source)
lib = importlib.util.module_from_spec(spec)
spec.loader.exec_module(lib)
lib.HERE = lib.wave.HERE = HERE
table = lib.table
h,d,gamma,Z = lib.wave.H,lib.wave.D,lib.wave.G,lib.wave.Z
e = F(1,Z)


def comparison(g):
    lib.transfer_bound()
    assert g in (13,14)
    a = 447-(128*(-2*g+6)+127)
    b = 128*3*g-(448+128*g)
    assert min(a,b)>=2880 and F(1289,711)**3000*F(2,2**2880)<F(1,2**300)
    assert F(63,16)**2>15 and F(63,16)+F(1,2**300)<4
    assert 2*(e/2+F(1,2**80)+F(1,2**300))**2<e**2
    assert e+F(1,2**80)+F(1,2**300)<2*e


def negate(word):
    return word[::-1].translate(str.maketrans("+-","-+"))


def sequence(word):
    n = len(word)
    return ["".join(word[(i+j)%n] for j in (-1,0,1,2)) for i in range(n)]


def cases(g):
    return {f"g{g}":("+","139-contact"),f"r{g}":("+-","148-mixed"),
            f"p{g}":("+++-",None),f"b{g}":("++--",None)}


def layouts():
    rings = {}
    for g in (13,14):
        for name,(signs,source) in cases(g).items():
            if not source:
                rings[name] = (4*g,tuple(a for a in range(4*g)
                       if a%g in (0,6,2 if signs[a//g]=="+" else 4)))
    return rings


def norm(a):
    return a[0]**2+a[1]**2


def diff(a,b):
    return a[0]-b[0],a[1]-b[1]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def energy(lo,width,states):
    # Direct bond sums with half weights at the two boundary bonds.
    def read(key):
        u = states[key]
        return (u+u)[lo:lo+width+2]
    u,v = read("current"),read("old")
    assert len(u)==len(v)==width+2
    kinetic = sum(norm(diff(x,y)) for x,y in zip(u[1:-1],v[1:-1],strict=True))
    potential = sum((Z*Z-norm(x))*(Z*Z-norm(y)) for x,y in zip(u[1:-1],v[1:-1],strict=True))
    products = 0
    low = spatial = None
    for i in range(width+1):
        x,y = u[i],u[i+1]
        a,b = diff(y,x),diff(v[i+1],v[i])
        products += (1 if i in (0,width) else 2)*dot(a,b)
        spatial = max(spatial or 0,norm(a),norm(b))
        radius = min(norm(x),norm(y))
        t = -dot(x,a)
        if 0<t<norm(a):
            radius = norm(x)-F(t*t,norm(a))
        low = radius if low is None else min(low,radius)
    center = h*kinetic/(2*d*d*Z*Z)+F(products,4*Z*Z)/h+h*potential/(4*Z**4)
    caps = max(map(norm,u+v)),max(norm(diff(a,b)) for a,b in zip(u,v,strict=True)),spatial
    units = tuple(lib.wave.ceil_root(F(q)) for q in caps)
    A,D,X = [v*e for v in units]
    delta = (A+e)**2-A*A
    error = h*width*((D*2*e+2*e*e)/d**2 + (X*2*e+2*e*e)/h**2
                      +delta*(2+2*A*A+delta)/4)
    return (*units,isqrt(low//1),center,error)


def extract(events,n,lo,width):
    field = {}
    for (t,j),pair in events.items():
        for a in (j,j+n):
            if lo<=a<=lo+width:
                field[t,a-lo] = pair
    return field


def references(g,events):
    parts,source_pair = {},{}
    caps = []
    for name,(signs,source) in cases(g).items():
        n = g*len(signs)
        if source:
            _,evt,_ = lib.archived(source,n,name)
        else:
            evt = events[name]
        record, = [r for r in table("trials",source) if r["case"]==name]
        caps.append(int(record["peak_cap"]))
        layers = [q for q in table("states",source) if q["case"]==name]
        states = {q["side"]:list(zip(map(int,q["real"].split()),map(int,q["imag"].split()),
                                      strict=True)) for q in layers}
        assert len(layers)==2 and all(len(a)==n*128 for a in states.values())
        total = 0
        for k,text in enumerate(sequence(signs)):
            lo = 447+k*g*128
            value = energy(lo,g*128,states)
            total += value[-2]
            field = extract(evt,n*128,lo,g*128)
            image = {(t,128*(g+7)-2-(j+447)-447):v[::-1] for (t,j),v in field.items()}
            for i,(word,sub) in enumerate(((text,field),(negate(text),image))):
                entry = (name,k*g,i,sub,value)
                previous = parts.setdefault(word,entry)
                assert previous[3:]==entry[3:]
                if source:
                    source_pair[word[1:3]] = sub
        assert total==F(record["energy"])
    assert len(parts)==16 and len(source_pair)==4 and len(caps)==4
    return parts,source_pair,max(caps)<=15*65536


def examine(g,events,base,details):
    comparison(g)
    parts,pairs,ok = references(g,events)
    rows = [r for r in table("sectors") if int(r["g"])==g]
    assert len(rows)==16 and set(q["word"] for q in rows)==parts.keys()
    bound = F(1,2)
    costs = {}
    for r in rows:
        word = r["word"]
        name,start,image,field,values = parts[word]
        assert (r["case"],int(r["start"]),int(r["reflected"]))==(name,start,image)
        assert [F(r[k]) for k in "A_units D_units X_units low_units center error".split()]==list(values)
        costs[word] = values[-2]+values[-1]
        bound = min(bound,(values[-3]-1)*e)
        model = pairs[word[1:3]]
        p,n = (sum(v[i] for v in field.values()) for i in (0,1))
        def matches(shift):
            hits = 0
            for (t,j),(x,y) in model.items():
                if shift:
                    if j==128*g:
                        continue
                    j = (j+128)%(128*g)
                a,b = field.get((t,j),(0,0))
                hits += min(x,a)+min(y,b)
            return hits
        common = matches(False)
        miss = sum(map(sum,model.values()))-common
        changes = Counter()
        for (t,j),(a,b) in field.items():
            changes[t] += (a-b)*(1+(0<j<128*g))
        actual = bad = 0
        target = {"++":2,"--":-2,"+-":0,"-+":0}[word[1:3]]
        for t,x in enumerate(base):
            actual += changes[t]
            bad += actual!=target*(x-(g==13 and t>=1593))
        ok &= actual==target*(g==14)
        cols = "positive negative missing extra shifted_hits wrong_ticks final2"
        assert [int(r[k]) for k in cols.split()]==[p,n,miss,p+n-common,matches(True),bad,actual]
    assert all(costs[w]==costs[negate(w)] for w in costs)
    if details:
        print(g,"sector scores",{k:sum(int(q[k]) for q in rows) for k in
              ("positive","negative","missing","extra","shifted_hits","wrong_ticks")})
        for word in ("++--","+-+-"):
            pieces = [parts[key][-1] for key in sequence(word)]
            val = sum(v[-2] for v in pieces)
            err = sum(v[-1] for v in pieces)
            print(g,word,float(val-err),float(val+err))
    return costs,bound,ok


def maxima(costs):
    # Cross-check without the driver's forward walk. Enumerate short words,
    # then recursively fill in a fixed prefix with both closing ends charged.
    best = {}
    for k in range(1,7):
        for letters in product("-+",repeat=k):
            m = letters.count("+")
            value = sum(costs[w] for w in sequence("".join(letters)))
            if (k,m) not in best or best[k,m]<value:
                best[k,m] = value
    scale = lcm(*(v.denominator for v in costs.values()))
    charges = {w:int(v*scale) for w,v in costs.items()}
    for first in product("-+",repeat=3):
        prefix = "".join(first)
        @lru_cache(None)
        def extension(last,length,plus):
            if length==0:
                assert plus==0
                return sum(charges[(last+prefix)[j:j+4]] for j in range(3))
            options = []
            if plus>0:
                options.append(charges[last+"+"]+extension(last[1:]+"+",length-1,plus-1))
            if plus<length:
                options.append(charges[last+"-"]+extension(last[1:]+"-",length-1,plus))
            return max(options)
        for k in range(7,33):
            for p in range(k-2):
                m = p+prefix.count("+")
                value = F(extension(prefix,k-3,p),scale)
                if (k,m) not in best or best[k,m]<value:
                    best[k,m] = value
        extension.cache_clear()
    return best


def verify(replay,details):
    csv.field_size_limit(1_000_000)
    lib.shape.check_pi()
    _,events = lib.trajectories("154",layouts(),replay,details)
    if len(events)<4:
        assert not list(table("sectors")) and not list(table("bounds"))
        print("154 incomplete")
        return
    base = lib.archived("124-triples",27,"026")[0]
    rows = list(table("bounds"))
    assert all(int(r["g"]) in (13,14) for r in rows+list(table("sectors")))
    for g in (13,14):
        costs,radius,ok = examine(g,events,base,details)
        found = [q for q in rows if int(q["g"])==g]
        if not ok:
            assert not found
            print(g,"transfers or predicted endpoints unavailable")
            continue
        peak = maxima(costs)
        assert len(found)==len(peak)==560
        failures = []
        counts = Counter()
        for (k,m),q in zip(sorted(peak),found,strict=True):
            w = q["word"]
            assert int(q["k"])==k==len(w) and int(q["m"])==m==w.count("+")
            target = (2*m-k)*(g==14)
            assert int(q["winding"])==target
            assert (2*negate(w).count("+")-k)*(g==14)==-target
            H = peak[k,m]
            assert H==peak[k,k-m]==sum(costs[t] for t in sequence(w))==F(q["H"])
            assert radius==F(q["lower"])
            numeric = {**q,**{c:F(q[c]) for c in ("H","lower","S1")}}
            proof = lib.wave.proof.audit(numeric,8*g*k,h,d,gamma,target,H,radius)
            counts[proof] += 1
            if not any(proof):
                failures.append((k,m))
        if details:
            print(g,"direct, midpoint",dict(counts),"first misses",failures[:8])
    print("154 checked sign windows and worst orders",
          "with replays" if replay else "conditional on recorded trajectories")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
