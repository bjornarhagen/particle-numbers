"""Check the mesh comparison. Pass --replay to recompute every rounded launch."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal, Inexact, localcontext
from fractions import Fraction as Q
from functools import lru_cache
import importlib.util
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
G = Q(".061")
S = 1<<40
K = 1<<36
GRIDS = {"C":(8,20),"C2":(8,40),"F":(16,40),"F2":(16,80),"G":(32,80)}
TAPS = {"A":(0,2,6,8,17,24),"B":(0,2,5,12,20,23),"P":(0,7,10)}
CASES = ("A-C A-C2 A-F A-F2 A-G B-C B-F P-C P-C2 P-F A-C-sampled A-F-sampled").split()


def helper(name):
    path = HERE.parent/name/"check.py"
    alias = "check"+name[:3]
    if not path.exists():
        path = HERE/(alias+".py")
    spec = importlib.util.spec_from_file_location(alias,path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


cells = helper("119-launch")
shape = helper("125-limits")


def records(label):
    groups = defaultdict(list)
    with (HERE/(label+".csv")).open() as stream:
        for row in csv.DictReader(stream):
            groups[row["case"]].append(row)
    assert set(groups).issubset(CASES)
    return groups


def geometry():
    def signature(t):
        return min(tuple(sorted((x-y)%27 for x in t)) for y in t)
    sources = TAPS["A"],tuple(-j for j in TAPS["B"]),(0,2,6,8,15,18),(0,2,9,12,20,23)
    sets = [{signature(triple) for triple in combinations(m,3)} for m in sources]
    assert set.intersection(*sets)=={signature(TAPS["P"])}
    assert {(17+j)%27 for j in TAPS["P"]}<=set(TAPS["A"])
    assert {(12-j)%27 for j in TAPS["P"]}<=set(TAPS["B"])


def grid(name):
    return GRIDS[name.split("-")[1]]


def initial(name,bits):
    q,r = grid(name)
    m = 8*q
    half = [Q(i,m) for i in range(1,m,2)]
    coefficients = {3:10,4:-15,5:6}
    pulse = [sum(a*t**u for u,a in coefficients.items()) for t in half+half[::-1]]
    p = Q(2,9)
    moment = p*sum(pulse)/m
    assert moment==Q(1,9)
    var = p*sum((v-moment)**2 for v in pulse)/m+(1-p)*moment**2
    if not name.endswith("sampled"):
        mu = p*sum(Q(a,u+1) for u,a in coefficients.items())
        var = p*sum(Q(a*b,u+v+1) for u,a in coefficients.items() for v,b in coefficients.items())-mu**2
        assert mu==moment and var==Q(466,6237)
    @lru_cache(None)
    def value(t):
        y = (moment-t)*Q("2.235")*(1+G/(2*r))*(1<<bits)/r
        z = y*y/var
        n = isqrt(z.numerator*z.denominator)//z.denominator
        half = Q(2*n+1,2)
        return n+int(z>=half*half) if y>=0 else -n-int(z>half*half)
    speeds = [value(t if j in TAPS[name[0]] else Q(0)) for j in range(27) for t in pulse]
    unit = [1<<bits]*len(speeds)
    return (unit,speeds),(unit,[0]*len(speeds)),moment,var


def advance(q,r,b,u,p0,p,p2):
    # Use an odd previous-layer coefficient and delay division until all
    # terms have a common denominator, including the full cubic term.
    D = 2000*r
    c = 2000//r
    neighbor = c*q*q
    center = 2*(D-neighbor)
    old = D-61
    square = 1<<(2*p)
    drop = 3*p-p2
    before = 3*p-p0
    unit = 1<<(drop-1)
    x,y = u
    X,Y = [],[]
    peak = 0
    for i in range(len(x)):
        j = (i+1)%len(x)
        a,d = x[i],y[i]
        norm = a*a+d*d
        if norm>peak:
            peak = norm
        force = c*(square-norm)
        real = ((center*a+neighbor*(x[i-1]+x[j]))<<(2*p))+force*a-((old*b[0][i])<<before)
        imag = ((center*d+neighbor*(y[i-1]+y[j]))<<(2*p))+force*d-((old*b[1][i])<<before)
        X.append((real//(D+61)+unit)>>drop)
        Y.append((imag//(D+61)+unit)>>drop)
    return (X,Y),1+cells.up(65536*peak,square)


def power(bits,r,i):
    return bits if bits==128 else bits-max(i,0)//(r//4)*2-int(8*(max(i,0)%(r//4))>=r)


@lru_cache(None)
def factors(q,r,lam):
    a4 = Q(4*r*r-4*q*q-lam,r*r)
    U2 = Q(1,lam)+1/(a4*r*r)
    growth = cells.ceil_root(4*S*S*U2/(r*r*a4))
    position = cells.ceil_root(2*S*S*q*U2)
    forcing = cells.ceil_root(216*(r+G/2)**2/a4)
    change = cells.ceil_root(S*S*(1+Q(2,r*r)/a4))
    return growth,position,forcing,change


def budget(control,caps,trace):
    q,r = grid(control["case"])
    bits = int(control["bits"])
    floor = bits
    bound = cells.ceil_root(Q(27*r*r))
    reason = "success"
    for i in range(120*r+1):
        lam = (6,4,2)[min(2,i//(20*r))]
        if i==20*r or i==40*r:
            bound = cells.up(bound*factors(q,r,lam+2)[3],S)
        grow,position,forcing,_ = factors(q,r,lam)
        p = power(bits,r,i)
        v = bound*position
        room = p+40-v.bit_length()+int(v&(v-1)==0)
        assert 0<=room and v<<room<=1<<(p+40)<v<<(room+1)
        floor = min(floor,room)
        if room<80:
            reason = "precision"
            break
        if i==120*r:
            break
        cap = caps[i]
        if cap>=256*65536:
            reason = "amplitude"
            break
        assert cap>0
        strength = max((lam+1)*65536,3*cap-(lam+1)*65536)
        factor = S*65536+grow*strength
        bound = cells.up(bound*factor,S*65536*2**(p-power(bits,r,i+1)))+forcing
        if trace is not None:
            z = trace[i]
            assert (i,bits,room,bound.bit_length())==tuple(
                int(z[k]) for k in ("tick","bits","safe_bits","energy_bits"))
    assert (i,floor,reason)==(int(control["tick"]),int(control["safe_bits"]),control["stop"])


def start(control):
    name = control["case"]
    _,r = grid(name)
    b,u,mu,var = initial(name,int(control["bits"]))
    D = 4000*r
    residual = max(abs((D-122)*y+(D+122)*((D//2+61-(D-122)*y)//(D+122))) for y in b[1])
    assert residual==int(control["first_defect"])>0
    return b,u,mu,var


def replay(control,trace=None,patches=None,layers=None):
    name = control["case"]
    q,r = grid(name)
    b,u,_,_ = start(control)
    bits = int(control["bits"])
    cells.N = 216*q
    previous = ([S]*cells.N,[0]*cells.N)
    caps = []
    steps = int(control["tick"])+int(control["stop"]=="amplitude")
    for i in range(steps):
        p0,p,p2 = (power(bits,r,i0) for i0 in (i-1,i,i+1))
        nxt,cap = advance(q,r,b,u,p0,p,p2)
        caps.append(cap)
        if trace is not None:
            assert cap==int(trace[i]["cap"])
            coarse = tuple([x>>(p2-40) for x in channel] for channel in nxt)
            edge = cells.check_candidates(previous,coarse,patches.pop(i+1,{}))
            assert edge==int(trace[i]["next_chord_units"])
            previous = coarse
        b,u = u,nxt
        if bits>128 and (i+1)%1000==0:
            print("133 replay",name,bits,i+1,flush=True)
    budget(control,caps,trace)
    if trace is not None:
        assert not patches
        for data,precision,side in ((b,p,"old"),(u,p2,"current")):
            z = [[((x*2*S>>precision)+1)//2 for x in channel] for channel in data]
            assert list(zip(*z))==layers[side]


def terminal(row,layers):
    label = row["case"]
    q,r = grid(label)
    h,d = Q(1,q),Q(1,r)
    with localcontext() as ctx:
        ctx.prec = 400
        ctx.traps[Inexact] = True
        def layer(name):
            return [(Decimal(x)/S,Decimal(y)/S) for x,y in layers[name]]
        result = cells.proof.measure(layer("current"),layer("old"),Decimal(1)/q,Decimal(1)/r)
    base,chord,w,(A,K0,G0) = result
    e = Q(1,S)
    delta = e*(2*A+e)
    err = 216*(2*e*((K0+e)*r**2+(G0+e)*q**2)+delta*(2*(1+A*A)+delta)/4)
    assert (w,base,err,chord-e)==(int(row["winding"]),Q(row["energy"]),Q(row["error"]),Q(row["lower"]))
    # 115's audit reads numeric columns. Keep the exact fractions in these fields.
    decision = cells.proof.audit({k:Q(v) for k,v in row.items() if k in (
        "H lower J a D E0 S0 R0 S1 S M lambda eta xi drag r R2 barrier loss direct_energy "
        "mid_energy induction direct midpoint").split()},216,h,d,G,w,base+err,chord-e)
    certified = int(chord>e and any(decision))
    assert certified==int(row["certified"])
    tail = {k[6:]:v for k,v in row.items() if k.startswith("limit_")}
    return shape.check_case(tail,("133",label,216,h,d,w,base+err,certified))[1]


def events(trial,patches):
    q,r = grid(trial["case"])
    found = defaultdict(dict)
    late = {}
    sums = [0,0,0]
    last = early = 0
    for row in patches:
        i,j = int(row["tick"]),int(row["site"])
        assert row["bits"]==trial["bits"] and 0<i<=120*r and 0<=j<216*q and j not in found[i]
        points = tuple((int(row[k+"x"]),int(row[k+"y"])) for k in "abcd")
        assert all(min(v)<=2 and max(v)>=-2 for v in zip(*points))
        found[i][j] = tuple(z for point in points for z in point)
        a,b,u,depth = cells.inspect(points,2,0)
        assert (a,b,u,depth)==tuple(int(row[k]) for k in ("positive","negative","unresolved","depth"))
        for k,v in enumerate((a,b,u)):
            sums[k] += v
        if a+b:
            last = max(last,i)
            if i<=42*r:
                early += a-b
            else:
                late[i,j] = (a,b,points)
    assert (len(patches),*sums,last,early)==tuple(int(trial[k]) for k in (
        "candidates positive negative unresolved last_tick turns42").split())
    if not sums[2]:
        assert sums[0]-sums[1]==int(trial["winding"])
    return found,late


def axis(bounds,a,b,c,d):
    lo,hi = bounds
    assert 0<=lo<hi<=K
    if (lo,hi)==(0,K):
        return
    def sign(t):
        def axis_limits(x,y):
            return [(v-2*K,v+2*K) for v in (i*(K-t)+j*t for i,j in zip(x,y))]
        x,y = axis_limits(a,b)
        u,v = axis_limits(c,d)
        lower = [i*j for i in x for j in v]
        upper = [i*j for i in y for j in u]
        return int(min(lower)>max(upper))-int(max(lower)<min(upper))
    assert sign(0)==sign(lo)!=0 and sign(K)==sign(hi)==-sign(lo)


def contact(late,rows):
    exact = {}
    for r in rows:
        ij = int(r["tick"]),int(r["site"])
        assert ij not in exact
        p,n,(a,b,c,d) = late[ij]
        assert (p,n)==(int(r["positive"]),int(r["negative"]))
        box = tuple(int(r[k]) for k in ("time_lo","time_hi","space_lo","space_hi"))
        if p+n==1:
            axis(box[:2],a,b,d,c)
            axis(box[2:],a,d,b,c)
        else:
            assert box==(0,K,0,K)
        exact[ij] = p,n,*box
    assert exact.keys()==late.keys()
    return exact


def score(result,details):
    totals = Counter()
    for label,(record,ev,shape_ok) in result.items():
        q,r = grid(label)
        coarse = q==8
        sign = -1 if label.startswith("B") else 1
        turns = int(record["winding"])
        actual = []
        for (i,j),(p,n,*_) in sorted(ev.items()):
            actual.extend([(i,sign)]*p+[(i,-sign)]*n)
        resolved = not int(record["unresolved"])
        grid_id = label.split("-")[1]
        if grid_id in ("C","F"):
            desired = [(889,-1),(928,1)] if coarse else [(1772,-1)]
            match = actual==desired
        else:
            match = [v for _,v in actual]==([-1,1] if coarse else [-1])
        certified = int(record["certified"])
        totals["protected"] += certified
        totals["shape"] += shape_ok
        totals["sequence"] += int(resolved and match)
        if label[0]!="P":
            totals["endpoint"] += int(certified and turns==(0 if coarse else -sign))
        if details:
            print(label,"at 42",record["turns42"],"final",turns,"protected",certified,
                  "twist",shape_ok,"late",[(i,j,z[0]-z[1]) for (i,j),z in sorted(ev.items())])
    for dest in ("A-C","B-C","A-C2","A-F","B-F"):
        src = "P-"+dest.split("-")[1]
        if src not in result or dest not in result:
            continue
        q,r = grid(dest)
        a,b = result[src][1],result[dest][1]
        hits = close = shifted = 0
        for (t,j),(p,n,x,y,v,w) in a.items():
            if dest[0]=="B":
                k = (13*8*q-2-j)%(216*q)
                p,n,v,w = n,p,K-w,K-v
            else:
                k = (j+17*8*q)%(216*q)
            shifted += int(b.get((t,(k+8*q)%(216*q)),())[:2]==(p,n))
            if b.get((t,k),())[:2]==(p,n):
                hits += 1
                _,_,x0,y0,v0,w0 = b[t,k]
                close += int(p+n==1 and max(y0-x,y-x0,w0-v,w-v0)<2**16)
        totals["targets"] += len(a)
        totals["signs"] += hits
        totals["subcell"] += close
        totals["shifted"] += shifted
        totals["extras"] += len(b)-hits
        if details:
            print(dest,"from",src,"targets",len(a),"matched",hits,"close",close,"extras",len(b)-hits)
    return totals


def verify(replay_all=False,details=False):
    csv.field_size_limit(1_000_000)
    shape.check_pi()
    geometry()
    tests,records0,traces,layers,patches,contacts = (records(x) for x in
        ("controls","trials","envelope","states","patches","contacts"))
    assert list(tests)==CASES
    results = {}
    for name in CASES:
        attempts = tests[name]
        assert [int(t["bits"]) for t in attempts]==[128,1280,1664,2176][:len(attempts)]
        finished = attempts[-1]["stop"]=="success" and len(attempts)>1
        for failure in attempts[:-1] if finished else attempts:
            assert failure["stop"] in ("precision","amplitude")
            if replay_all or failure["bits"]=="128":
                replay(failure)
        if not finished:
            assert len(attempts)==4 or attempts[-1]["stop"]=="amplitude"
            assert all(not data[name] for data in (records0,traces,layers,patches,contacts))
            continue
        r0, = records0[name]
        success = attempts[-1]
        q,r = grid(name)
        assert (int(r0["q"]),int(r0["rate"]))==(q,r)
        assert (r0["mask"],r0["grid"])==tuple(name.split("-")[:2])
        assert tuple(map(int,r0["marks"].split()))==TAPS[name[0]]
        assert r0["normalization"]==("sampled" if name.endswith("sampled") else "integral")
        assert (Q(r0["mean"]),Q(r0["variance"]))==start(success)[2:]
        assert (r0["bits"],r0["ticks"],r0["safe_bits"])==(
            success["bits"],success["tick"],success["safe_bits"])
        assert int(r0["ticks"])==120*r==len(traces[name]) and int(r0["safe_bits"])>=80
        caps = [int(t["cap"]) for t in traces[name]]
        assert max(caps)==int(r0["peak_cap"])
        assert all(0<=int(t["next_chord_units"])<2**32 for t in traces[name])
        budget(success,caps,traces[name])
        states = {v["side"]:list(zip(map(int,v["real"].split()),map(int,v["imag"].split()),strict=True))
                  for v in layers[name]}
        assert len(layers[name])==2 and set(states)=={"old","current"}
        assert all(len(v)==216*q for v in states.values())
        shaped = terminal(r0,states)
        by_tick,late = events(r0,patches[name])
        results[name] = r0,contact(late,contacts[name]),shaped
        if replay_all:
            replay(success,traces[name],by_tick,states)
    return results,score(results,details)


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to verify.")
    records0,counts = verify("--replay" in sys.argv,"--details" in sys.argv)
    print("133 verified",len(records0),"terminal enclosures",dict(counts),
          "with replay" if "--replay" in sys.argv else "conditional on recorded trajectories")
