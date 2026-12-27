"""Cross-check subset identities, exact launch records and all predicted signs."""
from collections import Counter, defaultdict
import csv
from fractions import Fraction as Q
from functools import lru_cache
import importlib.util
from itertools import combinations_with_replacement
from math import isqrt
from pathlib import Path
import sys


HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
if not (ROOT/"119-launch").is_dir():
    ROOT = next(p/"experiments" for p in HERE.parents if (p/"experiments"/"119-launch").is_dir())
SOURCE = HERE/"check119.py"
if not SOURCE.is_file():
    SOURCE = ROOT/"119-launch"/"check.py"
spec = importlib.util.spec_from_file_location("check119", SOURCE)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
TAPS = ("014","015","017","026","028","037","038")
PAIRS = {
    "119AB": ((0,1,6,10,12,19),(0,6,7,12,16,25)),
    "119CD": ((0,2,5,12,20,23),(0,2,5,9,12,21)),
    "121AB": ((0,1,3,9,12,22),(0,1,3,13,19,22)),
    "121CD": ((0,2,4,9,12,18),(0,2,4,9,18,21)),
}


def rows(label, study=""):
    base = ROOT/study if study else HERE
    path = base/(label+".csv")
    if study == "111-subsets" and not path.is_file():
        path = HERE/(label+"111.csv")
    with path.open() as f:
        yield from csv.DictReader(f)


def launch_profile(mask, bits):
    """Keep the six-pulse normalization even when only three are present."""
    pulse = []
    for j in range(128):
        t = 1-abs(Q(2*j+1,128)-1)
        pulse.append(t**3*(10-15*t+6*t**2))
    mean = sum(pulse)/576
    variance = (sum((x-mean)**2 for x in pulse)+448*mean**2)/576
    scale = 1 << bits
    @lru_cache(None)
    def initial(v):
        scaled = Q(1,40)*Q(4003,4000)*Q(11,5)*scale*(mean-v)
        sq = scaled*scaled/variance
        root = isqrt(sq.numerator*sq.denominator)//sq.denominator
        half = Q(2*root+1,2)
        if scaled < 0:
            return -root-int(sq > half*half)
        return root+int(sq >= half*half)
    old = [initial(x if mask & (1<<i) else Q(0)) for i in range(27) for x in pulse]
    assert mask.bit_count()==3
    return ([scale]*len(old),old),([scale]*len(old),[0]*len(old))


audit.MASKS = {k:sum(1<<int(j) for j in k) for k in TAPS}
audit.profile = launch_profile
audit.HERE = HERE


def ring_gaps(points):
    a, b, c = sorted(points)
    return b-a, c-b, 27+a-c


def rotate(t):
    return {t[i:]+t[:i] for i in range(len(t))}


def old_catalog():
    index = {}
    for row in rows("masks","111-subsets"):
        if int(row["size"])==3:
            index[int(row["mask"])] = ring_gaps(list(map(int,row["marks"].split())))
    assert len(index)==96
    previous = defaultdict(dict)
    for row in rows("trials","111-subsets"):
        j = int(row["mask"])
        if j not in index or int(row["setting"]) or row["mesh"]!="time":
            continue
        key = tuple(sorted(index[j]))
        forward = key in rotate(index[j])
        back = key[::-1] in rotate(index[j])
        w = int(row["turns"])
        assert forward or back
        assert forward != back or w==0
        previous[key][j] = w if forward else -w
    assert sum(map(len, previous.values()))==96
    assert len(previous)==53
    assert len([t for t in previous if t[0]>=3])==33
    assert all(not any(rec.values()) for g,rec in previous.items() if g[0]>=3)
    return previous


def terms():
    # Count translated products directly, without enumerating subsets of launches.
    def evaluate(pattern, positions):
        return sum(all((j+k)%27 in positions for k in pattern) for j in positions)
    coefficients = defaultdict(dict)
    for width in range(3,10):
        for inner in range(1,1<<(width-2)):
            pattern = [0]+[i+1 for i in range(width-2) if (inner>>i)&1]+[width-1]
            other = [width-1-i for i in pattern[::-1]]
            if pattern>=other:
                continue
            for label,(x,y) in PAIRS.items():
                c = (evaluate(pattern,x)-evaluate(pattern,y)
                     -evaluate(other,x)+evaluate(other,y))
                if c:
                    assert len(pattern)==3
                    coefficients[label]["".join(map(str,pattern))] = c
    common = {"028":1,"038":-1}
    assert coefficients == {
        "119AB":{"026":-1,"017":1,"028":-1},
        "119CD":{"026":-1,"037":1,"028":1},
        "121AB":common,"121CD":common}
    return coefficients


def catalog(winds, coefficients):
    previous = old_catalog()
    expected = {g for g in combinations_with_replacement(range(1,26),3) if sum(g)==27}
    assert len(expected)==61
    assert {g for g in expected-previous.keys() if len(set(g))==3}=={
        (3,5,19),(1,3,23),(1,4,22)}
    computed = {ring_gaps(map(int, name)):name for name in TAPS}
    for row in rows("catalog"):
        shape = tuple(map(int,row["gaps"].split()))
        expected.remove(shape)
        assert int(row["symmetric"]) == (len(set(shape))<3)
        assert dict(zip(map(int,row["earlier_masks"].split()),map(int,row["previous_turns"].split()),
                        strict=True)) == previous[shape]
        label = computed.get(shape, "-")
        assert row["trial"] == label
        if label!="-":
            assert int(row["certified"])==1 and int(row["winding"])==winds[label][-1]
        else:
            assert not row["certified"] and not row["winding"]
        for key,weights in coefficients.items():
            assert int(row["coeff"+key]) == weights.get(label,0)
    assert not expected
    assert set(previous[1,2,24].values())=={-2} and set(previous[1,5,21].values())=={0}


def reference(study):
    inputs = {}
    ticks = defaultdict(Counter)
    for r in rows("patches",study):
        assert not int(r["unresolved"])
        ticks[r["case"]][int(r["tick"])] += int(r["positive"])-int(r["negative"])
    for r in rows("trials",study):
        name = r["case"]
        assert int(r["certified"]) and int(r["ticks"])==audit.END
        w = [0]
        for i in range(1,audit.END+1):
            w.append(w[-1]+ticks[name][i])
        assert w[-1]==int(r["winding"])
        inputs[name] = w
    assert set(inputs)==set("ABCD")
    return inputs


def compare(winds, coefficients, detail):
    stored = {}
    for row in rows("contrasts"):
        tick = int(row["tick"])
        assert tick not in stored
        stored[tick] = row
    expected = {0,audit.END}
    for trace in winds.values():
        expected.update(t for t in range(1,audit.END+1) if trace[t]!=trace[t-1])
    assert stored.keys()==expected
    for t, row in stored.items():
        assert all(int(row["W"+k])==trace[t] for k,trace in winds.items())
    prior = {"119":reference("119-launch"), "121":reference("121-decks")}
    for pair,c in coefficients.items():
        traces = prior[pair[:3]]
        x, y = map(traces.get, pair[-2:])
        for k in (7,8,9):
            misses = []
            readings = []
            for t,(a,b) in enumerate(zip(x,y)):
                pred = sum(v*winds[g][t] for g,v in c.items() if max(map(int,g))<k)
                if t in stored:
                    assert int(stored[t][f"gap{pair}_k{k}"])==pred
                if pred!=a-b:
                    misses.append(t)
                if t in (1280,4800,6000):
                    readings.append((pred,a-b))
            if detail:
                print(pair,k,"misses, first and last",len(misses),misses[:1],misses[-1:],
                      "at 32, 120, 150 (pred, observed)",readings)
    expected_changes = {1384:-1,1390:1,1454:-1,1506:1,1542:-1}
    actual = {t:trace[t]-trace[t-1] for trace in [winds["038"]] for t in range(1,1591)
              if trace[t]!=trace[t-1]}
    if detail:
        print("038 signed changes",actual,"passes",actual==expected_changes)
        print("adjacent-pair ordering", -2<=winds["014"][-1]<=winds["015"][-1]<=0)


def verify(replay, detail):
    records, checks, envelopes, layers = [
        audit.grouped(name) for name in ("trials","controls","envelope","states")]
    patches = defaultdict(list)
    for r in rows("patches"):
        patches[r["case"]].append(r)
    assert set(patches)<=set(TAPS)
    curves = {}
    for label in TAPS:
        row, = records[label]
        attempts = checks[label]
        assert len(attempts)>=2
        assert [int(z["bits"]) for z in attempts]==[128,1536,2048,2560][:len(attempts)]
        for failure in attempts[:-1]:
            assert int(failure["safe_bits"])<80 and int(failure["tick"])<=audit.END
            assert not failure["mirrored_winding"] and not failure["mirrored_ok"]
            if replay or int(failure["bits"])==128:
                audit.replay(label,failure)
        control = attempts[-1]
        bits = int(row["bits"])
        assert int(control["bits"])==bits and int(control["tick"])==int(row["ticks"])==audit.END
        audit.start(label,bits,control)
        profile = envelopes[label]
        caps = [int(r["cap"]) for r in profile]
        assert len(caps)==audit.END and max(caps)==int(row["peak_cap"])
        assert all(0<=int(r["next_chord_units"])<2**32 for r in profile)
        assert int(control["safe_bits"])==int(row["safe_bits"])>=80
        assert audit.budget(bits,caps,profile)==(audit.END,int(row["safe_bits"]))
        states = {u["side"]:list(zip(map(int,u["real"].split()),map(int,u["imag"].split()),strict=True))
                  for u in layers[label]}
        assert len(layers[label])==2 and all(len(x)==audit.N for x in states.values())
        audit.terminal(row,states,control)
        by_tick,w = audit.count_events(patches[label],row,False)
        curves[label] = w
        if detail:
            print("124",label,"winding",w[-1],"last active",row["last_tick"])
        if replay:
            audit.replay(label,control,profile,by_tick,states)
    coeff = terms()
    catalog(curves, coeff)
    compare(curves, coeff, detail)
    print("124  Checked seven launches and their nine-slot contributions",
          "with independent replay" if replay else "conditional on trajectory summaries")


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable checks.")
    csv.field_size_limit(1_000_000)
    verify("--replay" in sys.argv,"--details" in sys.argv)
