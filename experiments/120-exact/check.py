"""Check the local winding theorem. Use --replay for every high-precision site update."""
from collections import Counter, defaultdict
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
S = 2**40
G = F(3,50)
FULL = (0,6,13,16)
MOTIFS = {"B":FULL}
for k,j in zip("TZVU",(0,1,2,3)):
    MOTIFS[k] = FULL[:j]+FULL[j+1:]
for k,taps in list(MOTIFS.items()):
    MOTIFS[k.lower()] = tuple(16-x for x in taps[::-1])


def helper(study):
    name = "check"+study[:3]
    source = HERE.parent/study/"check.py"
    if not source.is_file():
        source = HERE/(name+".py")
    spec = importlib.util.spec_from_file_location(name,source)
    lib = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(lib)
    return lib


audit = helper("115-protect")
cells = helper("119-launch")


def data(name,earlier=False):
    path = HERE/(name+".csv")
    if earlier:
        path = HERE.parent/"117-assemble"/(name+".csv")
        if not path.is_file():
            path = HERE/(name+"117.csv")
    with path.open() as f:
        yield from csv.DictReader(f)


def selection():
    trials = {(int(r["g"]),r["side"],int(r["block"])):r for r in data("trials",True)
              if r["kind"]=="compress"}
    for g in (27,28,29,30,31,32,34,36,40,48):
        grid = (0,1,2) if g in (27,31) else (0,1)
        ok = True
        misses = []
        for side,w in (("X",3),("Y",-3)):
            turns = set()
            for b in grid:
                r = trials[g,side,b]
                ok &= int(r["resolved"])==1 and int(r["last_tick"])<=2400*2**b and F(r["late_edge"])>=F(".7")
                turns.add(int(r["turns"]))
            ok &= len(turns)==1
            if w not in turns:
                misses.append(side)
        if ok and misses:
            return g,misses[0]
    return 27,"X"


def ring(labels,gaps):
    return tuple(sum(gaps[:i])+j for i,key in enumerate(labels) for j in MOTIFS[key])


def histogram(n,x,k):
    bits = sum(2**i for i in x)
    assert bits.bit_count()==len(x) and bits.bit_length()<=n
    return Counter(((bits*(2**n+1))>>i)%2**k for i in range(n))


def distinguish(n,x,y,k,paired):
    assert histogram(n,x,k-1)==histogram(n,y,k-1) and histogram(n,x,k)!=histogram(n,y,k)
    if paired:
        def lag(p):
            return Counter((a-b)%n for a in p for b in p)
        assert lag(x)==lag(y)
        for a in y:
            for s in (1,-1):
                assert {(x[0]+s*(b-a))%n for b in y}!=set(x)


def geometry(g,side):
    gaps = 433,447,464
    for motif,k in {"B":11,"T":11,"U":14,"V":17,"Z":17}.items():
        distinguish(1344,ring(motif*3,gaps),ring(motif.lower()*3,gaps),k,True)
    distinguish(1344,ring("Btu",gaps),ring("bTU",gaps),17,False)
    six = 209,209,209,210,209,211
    distinguish(1257,ring("Bt"*3,six),ring("Tb"*3,six),14,True)
    labels = ("B" if side=="X" else "b")*3
    compressed = ring(labels,(g,g+1,1343-2*g))
    assert histogram(1344,compressed,11)==histogram(1344,ring(labels,gaps),11)
    return compressed


def local_rule(values):
    # All counts here are computed by testing actual translated taps.
    def occurrences(points,taps):
        return sum(all(base+i-taps[0] in points for i in taps) for base in points)
    coeffs = {k:values[k] for k in "TUVZ"}
    coeffs["B"] = values["B"]-sum(coeffs.values())
    for label,points in MOTIFS.items():
        got = sum(v*(occurrences(points,MOTIFS[k])-occurrences(points,MOTIFS[k.lower()]))
                  for k,v in coeffs.items())
        assert got==(1 if label.isupper() else -1)*values[label.upper()]
    minimum = max((max(MOTIFS[k])-min(MOTIFS[k])+1 for k,v in coeffs.items() if v),default=0)
    if minimum==17 and not (values["V"] or values["Z"]):
        assert values["B"]-values["T"]-values["U"]!=0
    return minimum,coeffs


def prec(q,bits,i):
    return bits if bits==128 else bits-max(i,0)//(q//2)


def up(x,y):
    return (x+y-1)//y


def root(x):
    v = isqrt(x.numerator*x.denominator)//x.denominator
    return v+int(v*v!=x)


@lru_cache(None)
def coefficients(q,n,lam):
    h,d = F(1,q),F(2,5*q)
    a = F(21,25)-lam*d*d/4
    k = 4*a+lam*d*d
    step = root(S*S*(1+2*d*d/(4*a)))
    growth = root(S*S*d*d*k/(4*a*a*lam))
    position = root(S*S*k/(2*h*a*lam))
    residual = root(n*(1+G*d/2)**2/(a*d*d))
    return step,growth,position,residual


def propagation(q,n,control,caps,log):
    d = F(2,5*q)
    bits = int(control["bits"])
    bound = root(4*n/(8*d*d))
    room = bits
    stop = "success"
    for i in range(375*q+1):
        p = prec(q,bits,i)
        assert p>80
        lam = 6-2*min(2,i//(50*q))
        if i in (50*q,100*q):
            bound = up(bound*coefficients(q,n,lam+2)[0],S)
        _,growth,position,forcing = coefficients(q,n,lam)
        v = bound*position
        k = p+40-v.bit_length()+int(v&(v-1)==0)
        assert (v<<k)<=2**(p+40)<(v<<(k+1))
        room = min(room,k)
        if k<80 or i==375*q:
            if k<80:
                stop = "precision"
            break
        ceiling = caps[i]
        if ceiling>=256*65536:
            stop = "amplitude"
            break
        assert ceiling>0
        factor = max((1+lam)*65536,3*ceiling-(1+lam)*65536)
        bound = up(bound*(S*65536+growth*factor),S*65536*2**(p-prec(q,bits,i+1)))+forcing
        if log is not None:
            z = log[i]
            assert z["case"]==control["case"] and int(z["bits"])==bits and int(z["tick"])==i
            assert int(z["energy_bits"])==bound.bit_length() and int(z["safe_bits"])==k
    assert (i,room,stop)==(int(control["tick"]),int(control["safe_bits"]),control["stop"])


def initial(q,n,marks,bits):
    m = 4*q
    poly = [j**3*(10*m*m-15*j*m+6*j*j) for j in range(1,m,2)]
    poly += poly[::-1]
    cells = 40*m
    total = 3*sum(poly)
    var = 3*cells*sum(x*x for x in poly)-total*total
    d = F(2,5*q)
    factor = d*(1+G*d/2)*F(6,5)*(1<<bits)
    @lru_cache(None)
    def sample(v):
        num = (total-cells*v)*factor.numerator
        top,bottom = 4*num**2,var*factor.denominator**2
        root = isqrt(top//bottom)
        p = (root+1)//2
        return p if num>=0 else -p+int(root%2==1 and root*root*bottom==top)
    old = [sample(t if i-96 in marks else 0) for i in range(n) for t in poly]
    first = [1<<bits]*(n*m)
    return (first,old),(first,[0]*(n*m))


def advance(b,u,p0,p,p2,q):
    # Separate full numerator. Check every vertex of the uncompressed block.
    old,imag = b
    x,y = u
    m = 4000 if q==8 else 8000
    neighbor = m*4//25
    const = 2*m-2*neighbor
    nonlinear = m*4//(25*q*q)
    prior = (m-6)//(1<<(p0-p))
    top = 1<<(2*p)
    shift = 3*p-p2
    bias = 1<<(shift-1)
    X,Y = [],[]
    peak = 0
    for j in range(len(x)):
        right = j+1 if j+1<len(x) else 0
        a,c = x[j],y[j]
        mag = a*a+c*c
        if mag>peak:
            peak = mag
        force = nonlinear*(top-mag)
        re = const*a+neighbor*(x[j-1]+x[right])-prior*old[j]
        im = const*c+neighbor*(y[j-1]+y[right])-prior*imag[j]
        X.append(((((re<<(2*p))+force*a)//(m+6))+bias)>>shift)
        Y.append(((((im<<(2*p))+force*c)//(m+6))+bias)>>shift)
    return (X,Y),up(peak*65536,top)+1


def replay(q,n,marks,control,log=None,patches=None,states=None):
    bits = int(control["bits"])
    b,u = initial(q,n,marks,bits)
    cells.N = len(u[0])
    last = ([S]*cells.N,[0]*cells.N)
    caps = []
    steps = int(control["tick"])+int(control["stop"]=="amplitude")
    for i in range(steps):
        p0,p,p2 = (prec(q,bits,k) for k in (i-1,i,i+1))
        nxt,cap = advance(b,u,p0,p,p2,q)
        caps.append(cap)
        if not i:
            m = 500*q
            diff = max(abs((m+6)*v+(m-6)*r) for v,r in zip(nxt[1],b[1]))
            assert diff==int(control["first_defect"])>0
        if log is not None:
            assert cap==int(log[i]["cap"])
            small = tuple([v>>(p2-40) for v in line] for line in nxt)
            lower = cells.check_candidates(last,small,patches.pop(i+1,{}))
            assert lower==int(log[i]["next_chord_units"])
            last = small
        b,u = u,nxt
        if bits>128 and (i+1)%1000==0:
            print("120 replay",control["case"],bits,i+1,flush=True)
    propagation(q,n,control,caps,log)
    if log is not None:
        assert not patches
        for pair,name,scale in ((b,"old",p),(u,"current",p2)):
            cols = [[(1+((2*S*v)>>scale))//2 for v in col] for col in pair]
            assert list(zip(*cols))==states[name]


def events(rows,trial,q,n):
    by_tick = defaultdict(dict)
    counts = [0,0,0]
    last = 0
    for row in rows:
        tick,site = int(row["tick"]),int(row["site"])
        assert 0<tick<=375*q and 0<=site<4*q*n and site not in by_tick[tick]
        assert int(row["bits"])==int(trial["bits"])
        flat = tuple(int(row[label+axis]) for label in "abcd" for axis in "xy")
        by_tick[tick][site] = flat
        points = list(zip(flat[::2],flat[1::2]))
        assert all(min(c)<=2 and max(c)>=-2 for c in zip(*points))
        signs = cells.inspect(points,2,0)
        assert signs==tuple(int(row[k]) for k in ("positive","negative","unresolved","depth"))
        for j,value in enumerate(signs[:3]):
            counts[j] += value
        if signs[0] or signs[1]:
            last = max(tick,last)
    assert len(rows)==int(trial["candidates"]) and last==int(trial["last_tick"])
    assert counts==[int(trial[k]) for k in ("positive","negative","unresolved")]
    if counts[2]==0:
        assert counts[0]-counts[1]==int(trial["winding"])
    return by_tick


def box(q,n,states):
    assert set(states)=={"old","current"} and all(len(x)==4*q*n for x in states.values())
    h,d = Decimal(1)/q,Decimal(2)/(5*q)
    with localcontext() as ctx:
        ctx.prec = 450
        ctx.traps[Inexact] = True
        def values(label):
            x = states[label]
            assert len(set(x[:8*q]+x[-8*q:]))==1
            return [(Decimal(i)/S,Decimal(j)/S) for i,j in x]
        u,b = values("current"),values("old")
        full = audit.measure(u,b,h,d)
        slot = audit.measure(u[:q*4],b[:q*4],h,d)
    def allowance(total,scale):
        A,T,X = total[-1]
        e = F(1,S)
        return scale*(((T+2*e)**2-T*T)/(2*F(d)**2)+((X+2*e)**2-X*X)/(2*F(h)**2)
                     +((1+(A+e)**2)**2-(1+A*A)**2)/4)
    return (full[2],full[1]-F(1,S),full[0],allowance(full,4*n),slot[0],allowance(slot,4),
            (states["old"][0],states["current"][0]))


def certificate(row,q,n,m,upper,lower,table=False):
    if table:
        assert (int(row["n"]),int(row["turns"]))==(n,m)
    else:
        row = {key:F(row[key]) for key in ("certified",*(
            "H lower J a D E0 S0 R0 S1 S M lambda eta xi drag r R2 barrier loss direct_energy "
            "mid_energy induction direct midpoint").split())}
    decisions = audit.audit(row,4*n,F(1,q),F(2,5*q),G,m,upper,lower)
    assert int(row["certified"])==int(lower>0 and any(decisions))
    return bool(int(row["certified"]))


def classes(boxes,short):
    rows = iter(data("classes"))
    result = Counter()
    sizes = Counter()
    values = {name:z[0] for name,z in boxes.items()}
    for family,names,q in (("base",("B",),8),("fine",("fine",),16),("mixed",tuple("BTVZU"),8)):
        if not set(names)<=set(boxes):
            continue
        parts = [boxes[k] for k in names]
        assert len({z[-3:] for z in parts})==1
        upper = max(z[2]+z[3] for z in parts)
        lower = min(z[1] for z in parts)
        slot = parts[0][4]+parts[0][5]
        turns = set()
        for a,b,c in product([f for v in names for f in (values[v],-values[v])],repeat=3):
            turns.add(abs(a+b+c))
        for n in range(3*209,3*464+1):
            for m in sorted(turns):
                row = next(rows)
                assert row["family"]==family
                sizes[family] += 1
                result[family] += certificate(row,q,n,m,3*upper+(n-627)*slot,lower,True)
    if {"B","T"}<=set(boxes):
        b,t = boxes["B"],boxes["T"]
        assert b[-3:]==t[-3:]
        total = 3*(sum(b[2:6])+sum(t[2:4]))
        r = next(rows)
        assert r["family"]=="compound"
        result["compound"] = certificate(r,8,1257,3*(b[0]-t[0]),total,min(b[1],t[1]),True)
        sizes["compound"] = 1
    if "close" in boxes:
        z = boxes["close"]
        total = sum(z[2:4])+(1344-short)*sum(z[4:6])
        r = next(rows)
        assert r["family"]=="close"
        result["close"] = certificate(r,8,1344,z[0],total,z[1],True)
        sizes["close"] = 1
    assert next(rows,None) is None
    return {k:(result[k],v) for k,v in sizes.items()}


def grouped(name):
    result = defaultdict(list)
    for r in data(name):
        result[r["case"]].append(r)
    return result


def verify(full=False,details=False):
    csv.field_size_limit(2_000_000)
    gap,side = selection()
    short = 210+2*gap
    compressed = geometry(gap,side)
    controls,trials,profiles,fields,patches = map(grouped,("controls","trials","envelope","states","patches"))
    expected = dict({key:MOTIFS[key] for key in "BTUVZ"},fine=FULL,close=compressed)
    assert set(controls)==set(expected)
    boxes = {}
    for name,marks in expected.items():
        n = short if name=="close" else 209
        q = 16 if name=="fine" else 8
        attempts = controls[name]
        assert [int(r["bits"]) for r in attempts]==[128,1152,1664,2176][:len(attempts)]
        assert int(attempts[0]["safe_bits"])<80
        for r in attempts:
            if r["stop"]!="success":
                assert r["stop"] in ("precision","amplitude")
                if full or r["bits"]=="128":
                    replay(q,n,marks,r)
        control = attempts[-1]
        if control["stop"]!="success":
            assert len(attempts)==4 or control["stop"]=="amplitude"
            continue
        assert all(r["stop"]=="precision" for r in attempts[:-1])
        trial, = trials[name]
        assert tuple(map(int,trial["marks"].split()))==marks
        assert (int(trial["n"]),int(trial["q"]),int(trial["ticks"]))==(n,q,q*375)
        assert (int(trial["gap"]),trial["side"])==((gap,side) if name=="close" else (0,"-"))
        assert trial["bits"]==control["bits"] and trial["safe_bits"]==control["safe_bits"]
        assert int(trial["safe_bits"])>=80 and int(control["tick"])==q*375
        log = profiles[name]
        caps = [int(r["cap"]) for r in log]
        assert len(log)==375*q and max(caps)==int(trial["peak_cap"])
        assert all(0<=int(r["next_chord_units"])<2**32 for r in log)
        propagation(q,n,control,caps,log)
        states = {r["side"]:list(zip(*[map(int,r[k].split()) for k in ("real","imag")],strict=True))
                  for r in fields[name]}
        assert len(fields[name])==2
        z = box(q,n,states)
        boxes[name] = z
        assert z[0]==int(trial["winding"])
        assert z[2:6]==tuple(F(trial[k]) for k in ("energy","error","slot_energy","slot_error"))
        certificate(trial,q,n,z[0],z[2]+z[3],z[1])
        witnesses = events(patches[name],trial,q,n)
        if full:
            replay(q,n,marks,control,log,witnesses,states)
        if details:
            print(name,"winding",z[0],"energy",float(z[2]),"certified",trial["certified"],
                  "last active tick",trial["last_tick"],"unresolved",trial["unresolved"])
    assert set(trials)==set(profiles)==set(fields)==set(boxes) and set(patches)<=set(boxes)
    status = classes(boxes,short)
    rule = local_rule({k:v[0] for k,v in boxes.items()}) if set("BTUVZ")<=set(boxes) else None
    if details:
        print("Certificates",status,"candidate mixed rule",rule,"compressed selection",gap,side)
    print("120  Verified",len(boxes),"local boxes and",sum(n for _,n in status.values()),
          "assembly checks","by full replay" if full else "conditional on the recorded trajectories")
    return boxes,status,rule


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    verify("--replay" in sys.argv,"--details" in sys.argv)
