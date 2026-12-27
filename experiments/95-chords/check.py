"""Verify independent distances, replay agreement and the effect of changing one test."""
from collections import Counter, defaultdict
import csv
from decimal import Decimal, localcontext
from itertools import combinations, product
from math import isclose, pi, sqrt
from pathlib import Path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
MAIN = ("base","fine","finer")
ALL = (*MAIN,"mirror","time")


def rows(name):
    path = HERE/(name+".csv")
    if name.endswith("89") and not path.exists():
        path = HERE.parent/"89-homometry"/(name[:-2]+".csv")
    with path.open() as stream:
        yield from csv.DictReader(stream)


def load(directory,name):
    with (directory/(name+".csv")).open() as stream:
        yield from csv.DictReader(stream)


def oracle(a,b):
    """Exact float conversion followed by high-precision line geometry."""
    with localcontext() as ctx:
        ctx.prec = 100
        x,y,u,v = map(Decimal.from_float,(a.real,a.imag,b.real,b.imag))
        bound = min(x*x+y*y,u*u+v*v)
        if x*u+y*v>=bound:
            return float(bound.sqrt())
        return float(abs(x*v-y*u)/((x-u)**2+(y-v)**2).sqrt())


def original(a,b):
    x,y,u,v = a.real,a.imag,b.real,b.imag
    ends = min(x*x+y*y,u*u+v*v)
    if x*u+y*v>=ends:
        return sqrt(ends)
    det = x*v-y*u
    return sqrt((det*det)/((x-u)*(x-u)+(y-v)*(y-v)))


def revised(a,b):
    d = b-a
    start = (a.conjugate()*d).real
    if start>=0:
        return abs(a)
    if (b.conjugate()*d).real<=0:
        return abs(b)
    return abs(a-(start/(d.real*d.real+d.imag*d.imag))*d)


def endpoints(row,prefix=""):
    return tuple(complex(float(row[prefix+k+"x"]),float(row[prefix+k+"y"])) for k in "ab")


def edges(details):
    counts = Counter()
    errors = defaultdict(list)
    decisions = Counter()
    for i,r in enumerate(rows("edges")):
        a,b = endpoints(r)
        assert i==int(r["id"])
        family = r["family"]
        counts[family] += 1
        if i%2:
            assert (b,a,family)==previous
        else:
            previous = a,b,family
        if family=="example":
            assert (float(r["old"])<.25 and oracle(a,b)>.99999999999999)
        scale = max(abs(a),abs(b))
        truth = oracle(a,b)
        assert original(a,b)==float(r["old"])
        assert abs(revised(a,b)-float(r["stable"]))<=1e-15*scale
        for label in ("old","stable"):
            value = float(r[label])
            error = abs(value-truth)
            assert scale or error==0
            error /= scale or 1
            errors[label].append(error)
            if label=="stable":
                assert error<=1e-14
            for threshold in (1e-8,.7):
                compare = (lambda v:v<=1e-8) if threshold==1e-8 else (lambda v:v<.7)
                near = abs(truth-threshold)<=1e-14*scale
                if near:
                    decisions[label,threshold,"near"] += 1
                if compare(value)!=compare(truth):
                    decisions[label,threshold,"tie" if near else "wrong"] += 1
                    assert label=="old" or near
    assert counts==dict(example=2,zero=4,equal=2,opposite=2052,threshold=36,neighbors=2048,random=2048)
    if details:
        print("Synthetic",counts,decisions)
        for label,values in errors.items():
            print(label,"maximum relative to scale",max(values),
                  "above 1e-14",sum(v>1e-14 for v in values))
    return errors,decisions


def historical(details):
    items = {}
    for chapter in ("72-slips","81-excursions","83-thresholds","86-cones","92-saddle"):
        directory = HERE.parent/chapter
        if not (directory/"events.csv").exists():
            if details:
                print("Event data unavailable",chapter)
            continue
        minimum = float("inf")
        count = changed = 0
        for r in load(directory,"events"):
            points = [complex(float(r[k+"r"]),float(r[k+"i"])) for k in "abcd"]
            true = min(oracle(a,b) for a,b in combinations(points,2))
            new = min(revised(a,b) for a,b in combinations(points,2))
            previous = min(original(a,b) for a,b in combinations(points,2))
            assert (true<=1e-8)==(new<=1e-8)
            recorded = new if chapter.startswith("92") else previous
            assert (recorded<=1e-8)==int(r["ambiguous"])
            count += 1
            changed += (new<=1e-8)!=(previous<=1e-8)
            minimum = min(minimum,true)
        late = [float(r["late_edge"]) for r in load(directory,"trials") if "late_edge" in r]
        items[chapter] = count,minimum,changed,len(late),min(late,default=None),sum(v<.7 for v in late)
        if details:
            print(chapter,"patches, closest, changed, late readings, minimum, low",items[chapter])
    return items


def witness(row,which):
    old = which=="old"
    tick = int(row[which+"_tick"])
    d = float(row["dt"])
    assert round(120/d)<=tick<=round(640/d)
    assert 0<=int(row[which+"_j"])<int(row["n"])*int(row["width"])/float(row["h"])
    a,b = endpoints(row,which+"_")
    truth = oracle(a,b)
    value = float(row[which+"_min"])
    assert original(a,b)>=float(row["old_min"])
    assert revised(a,b)>=float(row["new_min"])-1e-14
    if old:
        assert value==original(a,b)
    else:
        assert value==float(row["late_edge"])
        assert abs(value-truth)<=1e-14*max(abs(a),abs(b))
    return value,truth,tick*d,abs(a-b)


def readings(row):
    packed = [int(x) for x in row["changes"].split()]
    assert len(packed)%5==0
    last = early = total = 0
    d = float(row["dt"])
    for k in range(0,len(packed),5):
        t,p,m,q,r = packed[k:k+5]
        assert last<t<=round(640/d) and min(p,m,q,r)>=0
        last = t
        if not int(row["bad"]):
            assert p-m==q-r
        total += p-m
        if t<=round(320/d):
            early = total
    assert last==int(row["last_tick"])
    if not int(row["bad"]) and not int(row["mismatch"]):
        assert total==int(row["turns_end"]) and early==int(row["turns320"])
    angles = np.fromstring(row["phase"],sep=" ")*1e-8
    assert len(angles)==8*int(row["n"])
    phase = np.diff(angles,append=angles[0])
    local = (phase+pi)%(2*pi)-pi
    if float(row["margin"])>1e-8:
        assert np.max(abs(local))<=pi/2+2e-8
        assert round(sum(local)/(2*pi))==int(row["sparse"])==int(row["angle"])
    error = float(row["error"])
    assert abs(float(row["half"])+float(row["work"])-float(row["defect"])-float(row["half0"]))<=error+1e-10
    ok = (int(row["mismatch"])==int(row["bad"])==0 and int(row["angle"])==int(row["turns_end"])
          and error<1e-6 and float(row["max_charge"])-float(row["charge0"])<1e-6)
    assert ok==int(row["resolved"])


def replay_agreement(old,row,changes,phase):
    assert old["id"]==changes["id"]==phase["id"]==row["id"]
    exact = close = (changes["values"]==row["changes"] and phase["phase"]==row["phase"])
    measured = "mean gain curvature energy0 charge0 half0 half work defect error max_charge late_edge margin".split()
    for key in old:
        old_value = old[key]
        new_value = row["old_min"] if key=="late_edge" else row[key]
        if key in measured:
            x,y = float(old_value),float(new_value)
            exact &= x==y
            close &= isclose(x,y,rel_tol=1e-11,abs_tol=1e-10)
        else:
            exact &= old_value==new_value
            close &= old_value==new_value
    assert exact==int(row["exact"]) and close==int(row["match"])
    return exact,close


def replays(details):
    phases = iter(rows("snapshot89"))
    current = iter(rows("replays"))
    results = defaultdict(dict)
    stats = Counter()
    false = []
    for old,changes in zip(rows("trials89"),rows("changes89"),strict=True):
        if old["mark"]=="subset":
            continue
        row = next(current)
        exact,match = replay_agreement(old,row,changes,next(phases))
        stats["exact"] += exact
        stats["match"] += match
        readings(row)
        earlier = witness(row,"old")
        corrected = witness(row,"new")
        original_low = float(old["late_edge"])<.7
        corrected_low = corrected[0]<.7
        explanation = (original_low and match and earlier[0]<.7<=earlier[1] and
                       corrected[0]>=.7 and corrected[1]>=.7)
        stats["original low"] += original_low
        stats["replay low"] += earlier[0]<.7
        stats["corrected low"] += corrected_low
        stats["new low"] += corrected_low and not original_low
        stats["explained"] += explanation
        stats["old low only"] += int(row["old_low_only"])
        stats["new low only"] += int(row["new_low_only"])
        for side in ("old","new"):
            if int(row[side+"_low_only"])>0:
                assert float(row[side+"_min"])<.7
        if explanation:
            assert int(row["old_low_only"])>0
            false.append((int(row["id"]),earlier,corrected))
        group = results[int(old["group"])]
        key = old["mesh"],old["mark"]
        assert key not in group
        def stable(r):
            return (int(r["resolved"]) and float(r["late_edge"])>=.7 and
                    int(r["last_tick"])<=round(120/float(r["dt"])))
        permitted = match and (not original_low or explanation)
        group[key] = (int(old["turns320"]),int(row["turns320"]),
                      stable(old),stable(row) and permitted)
        if details and (not match or original_low or corrected_low):
            print("Review",row["id"],"match",match,"old",earlier,"corrected",corrected,"explained",explanation)
    assert next(phases,None) is None and next(current,None) is None
    assert set(results)==set(range(384))
    if details:
        print("Replay checks",stats)
    return results,stats,false


def classify(results,details):
    predictions = {(int(r["group"]),r["mesh"],r["mark"]):r for r in rows("forecasts89")}
    assert set(predictions)==set(product(range(384),MAIN,"AB"))
    summary = [Counter(),Counter()]
    transitions = Counter()
    for i,group in results.items():
        assert set(group)==set(product(ALL,"AB"))
        statuses = []
        for j,totals in enumerate(summary):
            readings = {mesh:tuple(group[mesh,m][j]*(-1 if mesh=="mirror" else 1) for m in "AB")
                        for mesh in ALL}
            stable = len(set(readings.values()))==1 and all(r[j+2] for r in group.values())
            a,b = readings["finer"]
            decisive = stable and a!=b
            statuses.append("different" if decisive else "same" if stable else "failed")
            totals[statuses[-1]] += 1
            if i==274 and details:
                print("Example 274",j,readings,statuses[-1])
            if not stable:
                continue
            valid = all(int(predictions[i,g,m]["resolved"]) for g,m in product(MAIN,"AB"))
            for model in ("pair","triple"):
                forecasts = [tuple(int(predictions[i,g,m][model]) for m in "AB") for g in MAIN]
                totals[model] += valid and all(v==(a,b) for v in forecasts)
                if model=="triple" and decisive:
                    totals["difference"] += valid and all(x-y==a-b for x,y in forecasts)
        transitions[tuple(statuses)] += 1
    assert summary[0]==dict(different=52,same=288,failed=44,pair=261,triple=288,difference=21)
    if details:
        print("Historical",summary[0],"revised",summary[1],"transitions",transitions)
    return summary,transitions


def review(details=False):
    edges(details)
    prior = historical(details)
    results,stats,false = replays(details)
    summary,transitions = classify(results,details)
    print("95   Verified 6,192 synthetic edges and 3,840 replays.",
          stats["explained"],"earlier low minima explained.")
    return prior,stats,false,summary,transitions


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    review("--details" in sys.argv)
