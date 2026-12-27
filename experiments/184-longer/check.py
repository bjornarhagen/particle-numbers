"""Audit the long-gap extension from the four-sign energy checker in 154."""
from collections import Counter
import csv
from fractions import Fraction as F
from functools import lru_cache
import importlib.util
from math import log2
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
file = HERE.parent/"154-patterns"/"check.py"
if not file.is_file():
    file = HERE/"check154.py"
spec = importlib.util.spec_from_file_location("check154", file)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
lib = base.lib
lib.HERE = lib.wave.HERE = HERE
table = lib.table
NEGATE = base.negate


@lru_cache(None)
def min_distance(t):
    # Only use a logarithm to propose a value, then check both integer inequalities.
    guess = int(42+t*log2(1289/711)/2)+1
    a = 1289**t
    b = 711**t
    assert (b << (2*guess-86))<=a<(b << (2*guess-84))
    return guess


def cutoff(g):
    width = g*128
    d = width//2-320
    # Check each distance bound from actual site indices on this sector.
    values = []
    for u in range(width+1):
        j = u+447
        if u>width//2:
            j -= width
        near = min(j+width-895,width-j-1)
        reflected = min(u+447-639,width+256-448-u)
        assert near==width-448-min(u,width-u) and reflected==min(u,width-u)-192
        values.append(max(near,reflected))
    assert min(values)==d
    tick = int((2*d-84)/log2(1289/711))
    assert min_distance(tick)<=d<min_distance(tick+1)
    assert 256*g-448>=2880
    return tick


def isolate(events, width, signs):
    field = {}
    for half,sign in zip((0,width),signs,strict=True):
        for (t,j),pair in events.items():
            if sign=="-":
                j = (894-j)%3456
                pair = pair[::-1]
            offset = (j-447)%3456
            if offset>1728:
                offset -= 3456
            assert abs(offset)<width//2
            if 0<=offset+half<=width:
                assert (t,offset+half) not in field
                field[t,offset+half] = pair
    return field


def audit_contact(one, field, sign, reference, end):
    g = int(one["g"])
    width = g*128
    assert int(one["clock"])==end
    expected = isolate(reference, width, sign)
    minus = Counter()
    def entries(cells):
        return Counter({(t,k,i):count for (t,k),pair in cells.items() for i,count in enumerate(pair) if count})
    target, here = entries(expected), entries(field)
    minus = here-target
    cut = sum(n for (t,k,i),n in target.items() if k==0 or k==width)
    dx = []
    for (t,k),pair in expected.items():
        margin = max(k,width-k)-448-min_distance(t)
        dx.extend([margin]*sum(pair))
        if margin>=0:
            assert field[t,k]==pair
    dy = []
    clash = 0
    for (t,k,i),n in minus.items():
        m = min(k,width-k)-192-min_distance(t)
        dy.extend([m]*n)
        assert max(k,width-k)-448<min_distance(t)
        clash += n*int((t,width-k) in expected)
        if m>=0:
            assert field[t,k]==field[t,width-k][::-1]
    flip = Counter({(t,width-k,1-i):v for (t,k,i),v in minus.items()})
    computed = [len(dx),cut,(target-here).total(),sum(x<0 for x in dx),min(dx),len(dy),
                (minus-flip).total(),sum(y<0 for y in dy),clash,min(dy,default="")]
    assert list(map(str,computed))==list(one.values())[3:]


def cases(g):
    return {"g"+str(g):("+","139-contact" if g<15 else None),
            "r"+str(g):("+-","148-mixed"),
            "p"+str(g):("+++-","154-patterns" if g<15 else None),
            "b"+str(g):("++--","154-patterns" if g<15 else None)}


def states(source,case):
    answer = {}
    for row in table("states",source):
        if row["case"]==case:
            answer[row["side"]] = list(zip(map(int,row["real"].split()),map(int,row["imag"].split()),strict=True))
    return answer


def single(g,observed,layers,record):
    projection = {(i,(j-448)%(128*g)):v for (i,j),v in observed.items() if i<=2100}
    archived = {(int(r["tick"]),int(r["offset"])):(int(r["positive"]),int(r["negative"]))
                for r in table("sectors","139-contact") if int(r["gap"])==g and int(r["tick"])<=2100}
    assert projection==archived
    if g==15:
        e,ev,_ = lib.archived("136-approach",30,"15")
        row, = [r for r in table("trials","136-approach") if r["case"]=="15"]
        assert e[-1]==2*int(record["winding"]) and F(row["energy"])==2*F(record["energy"])
        for n in (0,1):
            part = {(t,j%1920):value for (t,j),value in ev.items() if j//1920==n}
            assert part==observed
            for side,values in states("136-approach","15").items():
                assert values[n*1920:n*1920+1920]==layers[side]


def sources(g,events):
    width = 128*g
    pieces,pairs = {},{}
    for case,(cycle,source) in cases(g).items():
        if source:
            _,field,_ = lib.archived(source,g*len(cycle),case)
        else:
            field = events[case]
        row, = [r for r in table("trials",source) if r["case"]==case]
        assert int(row["peak_cap"])<=15*65536 and int(row["safe_bits"])>=80
        layers = states(source,case)
        if case==f"g{g}" and g>=15:
            single(g,field,layers,row)
        total = F(0)
        for k,word in enumerate(base.sequence(cycle)):
            start = 447+k*width
            data = base.energy(start,width,layers)
            total += data[-2]
            cells = base.extract(field,len(cycle)*width,start,width)
            mirror = {(t,width-j):v[::-1] for (t,j),v in cells.items()}
            for rev,(text,detections) in enumerate(((word,cells),(NEGATE(word),mirror))):
                value = case,k*g,rev,detections,data
                assert pieces.setdefault(text,value)[3:]==value[3:]
                if len(cycle)<=2:
                    pairs[text[1:3]] = detections
        assert total==F(row["energy"])
    assert len(pieces)==16 and len(pairs)==4
    return pieces,pairs


def sector(g,record,events,model,template):
    case,start,flipped,cells,data = events
    assert (case,start,flipped)==(record["case"],int(record["start"]),int(record["reflected"]))
    assert list(data)==[F(record[k]) for k in "A_units D_units X_units low_units center error".split()]
    width = g*128
    counts = Counter()
    order = []
    for i in (0,1):
        actual = Counter({k:v[i] for k,v in cells.items()})
        expected = Counter({k:v[i] for k,v in model.items()})
        moved = Counter({(t,(k+128)%width):v for (t,k),v in expected.items() if k<width})
        order.append(actual.total())
        counts["missing"] += (expected-actual).total()
        counts["extra"] += (actual-expected).total()
        counts["shifted_hits"] += (actual&moved).total()
    net = Counter()
    for (t,k),(p,n) in cells.items():
        net[t] += (p-n)*(1+(0<k<width))
    sign = {"++":2,"--":-2,"+-":0,"-+":0}[record["word"][1:3]]
    running = 0
    for i,w in enumerate(template):
        running += net[i]
        counts["wrong_ticks"] += int(running!=sign*(w-(g==13 and i>=1593)))
    labels = "positive negative missing extra shifted_hits wrong_ticks final2".split()
    expected = [*order, *(counts[col] for col in labels[2:-1]), running]
    assert expected==[int(record[k]) for k in labels]
    return running==sign*(g!=13)


def protected(g,rows,pieces,ready,details):
    if not ready:
        assert not rows
        return
    costs = {word:r[-1][-2]+r[-1][-1] for word,r in pieces.items()}
    guard = min(F(1,2),min((r[-1][-3]-1)*base.e for r in pieces.values()))
    assert all(costs[w]==costs[NEGATE(w)] for w in costs)
    best = base.maxima(costs)
    assert len(rows)==len(best)==560
    status = Counter()
    for r,(k,m) in zip(rows,sorted(best),strict=True):
        w = r["word"]
        target = 2*m-k
        assert int(r["winding"])==target
        assert int(r["k"])==k==len(w) and int(r["m"])==m==w.count("+")
        value = sum(costs[t] for t in base.sequence(w))
        assert best[k,m]==best[k,k-m]==F(r["H"])==value
        assert F(r["lower"])==guard
        exact = {**r,**{col:F(r[col]) for col in ("H","lower","S1")}}
        test = lib.wave.proof.audit(exact,8*k*g,base.h,base.d,base.gamma,target,value,guard)
        status[test] += 1
    if details:
        print(g,"direct, midpoint",dict(status))


def verify(replay,details):
    csv.field_size_limit(1000000)
    lib.shape.check_pi()
    base.comparison(13)
    base.comparison(14)
    rings = {name:(g*len(cycle),tuple(i for i in range(g*len(cycle))
              if i%g in (0,6,2 if cycle[i//g]=="+" else 4)))
             for g in range(15,19) for name,(cycle,source) in cases(g).items() if not source}
    curve,cells = lib.trajectories("184",rings,replay,details)
    tests = list(table("bounds"))
    contacts = list(table("contacts"))
    records = list(table("sectors"))
    if len(curve)!=len(rings):
        assert not tests and not contacts and not records
        print("184 incomplete")
        return
    assert len(records)==64 and len(contacts)==96 and all(15<=int(t["g"])<=18 for t in tests)
    history,isolated,cap = lib.archived("124-triples",27,"026")
    assert cap<=16*65536
    records += list(table("sectors","154-patterns"))
    for g in range(13,19):
        end = cutoff(g)
        data,models = sources(g,cells)
        status = []
        parts = [q for q in records if int(q["g"])==g]
        candidate = [q for q in contacts if int(q["g"])==g]
        assert len(parts)==len(candidate)==len(data)
        for word,record,one in zip(sorted(data),parts,candidate,strict=True):
            assert record["word"]==one["word"]==word
            field = data[word][3]
            status.append(sector(g,record,data[word],models[word[1:3]],history))
            audit_contact(one,field,word[1:3],isolated,end)
        if details:
            for group in (parts,candidate):
                keys = ("missing extra shifted_hits wrong_ticks" if group is parts else
                        "isolated_missing isolated_unsafe extra unpaired unsafe contaminated")
                print(g,end,{k:sum(int(v[k]) for v in group) for k in keys.split()})
        if g>=15:
            protected(g,[r for r in tests if int(r["g"])==g],data,all(status),details)
    print("184 gap geometry, cells and protection checked",
          "from launch with archived inputs" if replay else "from saved summaries")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    verify("--replay" in sys.argv,"--details" in sys.argv)
