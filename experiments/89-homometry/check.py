"""Verify all pair shadows, signed changes, causal bounds and subset forecasts."""
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from itertools import combinations, product
from math import isclose, pi, sqrt
from pathlib import Path
import sys
from typing import NamedTuple

import numpy as np


HERE = Path(__file__).resolve().parent
SLOTS = {8:((0,1,2,5),(0,1,3,4)),12:((0,1,4,6),(0,1,3,7)),
         13:((0,1,3,9),(0,2,5,6))}
CURVES = {"cubic":(.25,[0,0,3,-2]),"septic":(.25,[0,0,0,0,35,-84,70,-20]),
          "sharp":(.125,[0,0,0,10,-15,6]),"even":(.5,[0,0,0,10,-15,6])}
GRID = {"base":(.125,.1),"fine":(.0625,.05),"finer":(.03125,.025),
        "time":(.0625,.025),"mirror":(.0625,.05)}
MAIN = ("base","fine","finer")
CASES = list(product(SLOTS,(8,16),CURVES,(.06,.16),(.4,.7,1.,1.3,1.6,1.9,2.2,2.6)))


def read(name):
    with (HERE/(name+".csv")).open() as stream:
        yield from csv.DictReader(stream)


def equal(a,b):
    assert isclose(float(a),b,abs_tol=1e-9,rel_tol=1e-11),(a,b)


def bits(points):
    return sum(1<<i for i in points)


@lru_cache(None)
def shifts(n,x):
    return tuple(((x<<j)|(x>>(n-j)))&((1<<n)-1) for j in range(n))


def counts(n,x):
    return tuple((x&v).bit_count() for v in shifts(n,x))


def geometry(details):
    for n in (*SLOTS,21):
        size = 5 if n==21 else 4
        patterns = defaultdict(Counter)
        for support in combinations(range(n),size):
            x = bits(support)
            reverse = bits(n-1-i for i in support)
            order = min(min(shifts(n,x)),min(shifts(n,reverse)))
            patterns[counts(n,x)][order] += 1
        perfect = sum(patterns[(size,)+(1,)*(n-1)].values())
        if n in (13,21):
            assert perfect>0
        if n==21:
            if details:
                print(n,"slots",perfect,"perfect masks")
            continue
        a,b = map(bits,SLOTS[n])
        assert counts(n,a)==counts(n,b)
        assert a not in shifts(n,b) and a not in shifts(n,bits(n-1-i for i in SLOTS[n][1]))
        assert ((a^((1<<n)-1)) in shifts(n,b))==(n==8)
        def triples(x):
            return tuple((x&y&z).bit_count() for y,z in product(shifts(n,x),repeat=2))
        different = sum(i!=j for i,j in zip(triples(a),triples(b)))
        assert different>0
        if n==13:
            seq = np.array([(a>>j)&1 for j in range(n)])
            assert np.max(abs(abs(np.fft.fft(seq)[1:])**2-3))<1e-12
            assert bits(2*j%n for j in SLOTS[n][0])==b
        if details:
            partners = sum(sum(q.values()) for q in patterns.values() if len(q)>1)
            print(n,"slots",partners,"nontrivial partners",perfect,"perfect masks",
                  different,"distinct triple readings")


@lru_cache(None)
def proportion(n,width,pulse,grid):
    alpha,poly = CURVES[pulse]
    cells = round(width/GRID[grid][0])
    z = (np.arange(cells)+3/8)/cells
    if grid=="mirror":
        z = 1-z
    t = np.minimum(z/alpha,(1-z)/(1-alpha))
    values = np.polynomial.polynomial.polyval(t,poly)
    mean = 4*values.sum()/(n*cells)
    sigma = sqrt(4*(values**2).sum()/(n*cells)-mean**2)
    # Direct quadrature of the squared second derivative in physical coordinates.
    nodes,weights = np.polynomial.legendre.leggauss(8)
    d2 = np.polynomial.polynomial.polyder(poly,2)
    square = np.polynomial.polynomial.polyval((nodes+1)/2,d2)**2
    curvature = sqrt(sum(square*weights)/2*(alpha**-3+(1-alpha)**-3))/width**2
    return values,mean,sigma,curvature


def verify_shadow(case,grid):
    n,width,pulse,_,amp = case
    values,mu,sigma,_ = proportion(n,width,pulse,grid)
    a,b = SLOTS[n]
    def samples(points):
        indicator = np.array([int(i in points) for i in range(n)])
        if grid=="mirror":
            indicator = indicator[::-1]
        field = np.kron(indicator,values)
        return (field-mu)*(amp/sigma)
    x,y = samples(a),samples(b)
    assert np.array_equal(np.sort(x),np.sort(y)) and not np.array_equal(x,y)
    sx,sy = abs(np.fft.fft(x))**2,abs(np.fft.fft(y))**2
    return float(np.max(abs(sx-sy))/sx.max())


def verify_start(r,case,grid,size):
    n,width,pulse,gamma,amp = case
    assert int(r["n"])==n and int(r["width"])==width and r["pulse"]==pulse
    assert float(r["gamma"])==gamma and float(r["strength"])==amp
    h,d = GRID[grid]
    assert float(r["h"])==h and float(r["dt"])==d
    p,mu,sigma,curvature = proportion(n,width,pulse,grid)
    gain = amp/sigma
    equal(r["mean"],mu)
    equal(r["gain"],gain)
    equal(r["curvature"],curvature)
    e = .5*gain**2*h*(size*np.sum((p-mu)**2)+(n-size)*len(p)*mu**2)
    charge = gain*h*abs(size*p.sum()-n*len(p)*mu)*(1+gamma*d/2)
    equal(r["energy0"],e)
    equal(r["half0"],e*(1+gamma*d/2)**2)
    equal(r["charge0"],charge)
    assert float(r["work"])>=0
    assert abs(float(r["half"])+float(r["work"])-float(r["defect"])-float(r["half0"]))<=float(r["error"])+1e-10
    if size==4:
        equal(e,n*width*amp**2/2)
        assert charge<1e-9


def sparse(r,saved):
    assert int(r["id"])==int(saved["id"])
    z = np.array([int(n) for n in saved["phase"].split()])*1e-8
    assert len(z)==8*int(r["n"]) and np.max(abs(z))<pi+1e-8
    # Count crossings of the phase branch cut from quantized vertex directions.
    jumps = np.diff(z,append=z[0])
    winding = int(np.sum(jumps<-pi)-np.sum(jumps>pi))
    if float(r["margin"])>1e-8:
        assert np.max(abs((jumps+pi)%(2*pi)-pi))<=pi/2+2e-8
        assert winding==int(r["sparse"])==int(r["angle"])
        return True
    return False


class Record(NamedTuple):
    resolved: bool
    stable: bool
    count: int
    changes: dict


def verify_changes(r,log,full):
    assert r["id"]==log["id"]
    d = float(r["dt"])
    raw = [int(v) for v in log["values"].split()]
    assert len(raw)%5==0
    ticks,last,balance,at320 = {},0,0,0
    for j in range(0,len(raw),5):
        k,p,m,q,l = raw[j:j+5]
        assert last<k<=round((640 if full else 320)/d)
        assert min(p,m,q,l)>=0 and (p+m+q+l or int(r["bad"]))
        if not int(r["bad"]):
            assert p-m==q-l
        last = k
        if p!=m:
            ticks[k] = p-m
        balance += p-m
        if k<=round(320/d):
            at320 = balance
    assert last==int(r["last_tick"])
    if not int(r["mismatch"]) and not int(r["bad"]):
        assert balance==int(r["turns_end"]) and at320==int(r["turns320"])
    ok = (int(r["mismatch"])==int(r["bad"])==0 and int(r["turns_end"])==int(r["angle"])
          and float(r["error"])<1e-6 and float(r["max_charge"])-float(r["charge0"])<1e-6)
    assert bool(int(r["resolved"]))==ok
    stable = ok and last<=round(120/d) and float(r["late_edge"])>=.7
    return Record(ok,stable,int(r["turns320"]),ticks)


def records():
    data = defaultdict(dict)
    saved = iter(read("snapshot"))
    compact = Counter()
    for index,(r,e) in enumerate(zip(read("trials"),read("changes"),strict=True)):
        assert int(r["id"])==index
        group,grid = int(r["group"]),r["mesh"]
        case = CASES[group]
        assert 0<=group<len(CASES) and grid in GRID
        n,x = case[0],int(r["mask"])
        assert 0<=x<2**n
        size = x.bit_count()
        full = size==4
        if full:
            assert x==bits(SLOTS[n][("A","B").index(r["mark"])])
            compact[sparse(r,next(saved))] += 1
        else:
            assert r["mark"]=="subset" and size<4 and grid in MAIN
            assert not r["sparse"] and not r["margin"]
        verify_start(r,case,grid,size)
        key = max(shifts(n,x))
        bucket = data[group,grid]
        assert key not in bucket
        bucket[key] = verify_changes(r,e,full)
    assert next(saved,None) is None
    assert sum(compact.values())==3840 and index+1==20736
    assert set(data)==set(product(range(len(CASES)),GRID))
    return data,compact


def bound(n,width,grid,support,order):
    # Search for the shortest window of successive slots containing order+1 marks.
    mask = set(support)
    length = next(k for k in range(order+1,n+1)
                  if any(sum((i+j)%n in mask for j in range(k))>=order+1 for i in range(n)))
    h,d = GRID[grid]
    safe = (length-2)*width
    tick = int(safe/(2*h))-1
    assert (2*tick+1)*h<safe<=(2*tick+3)*h and tick*d<=120
    return tick


def collect(events,scale=1):
    total = Counter()
    for series in events:
        for k,d in series.items():
            total[k] += scale*d
    return total


def sums_at(changes,tick):
    return sum(d for k,d in changes.items() if k<=tick)


def first_difference(a,b):
    return min((k for k in a.keys()|b.keys() if a.get(k,0)!=b.get(k,0)),default=None)


def forecasts(data):
    verified = {}
    for row in read("forecasts"):
        group,grid,mark = int(row["group"]),row["mesh"],row["mark"]
        key = group,grid,mark
        assert key not in verified and grid in MAIN
        n,width = CASES[group][:2]
        points = SLOTS[n][("A","B").index(mark)]
        lookup = data[group,grid]
        actual = lookup[max(shifts(n,bits(points)))]
        selected = [[lookup[max(shifts(n,bits(t)))] for t in combinations(points,i)] for i in range(4)]
        ok = all(r.resolved for rows in selected for r in rows)
        assert ok==bool(int(row["resolved"]))
        b = [sum(r.count for r in records) for records in selected]
        assert b==[int(row[f"b{i}"]) for i in range(4)]
        outputs = []
        for order,coefficients,name in ((2,(3,-2,1),"pair"),(3,(-1,1,-1,1),"triple")):
            tick = bound(n,width,grid,points,order)
            assert tick==int(row[f"k{order}"])
            changes = Counter()
            for i,c in enumerate(coefficients):
                changes.update(collect((r.changes for r in selected[i]),c))
            value = sum(c*y for c,y in zip(coefficients,b))
            assert value==int(row[name])
            first = first_difference(changes,actual.changes)
            if ok:
                assert value==sums_at(changes,round(320/GRID[grid][1]))
                assert sums_at(changes,tick)==int(row[f"early{order}"])
                if actual.resolved:
                    assert first is None or first>tick
            outputs.append((value,first,tick))
        verified[key] = (ok,*outputs)
    assert verified.keys()==set(product(range(len(CASES)),MAIN,("A","B")))
    return verified


def comparisons(data,predictions,details):
    stats = defaultdict(Counter)
    for group,case in enumerate(CASES):
        n,width,pulse,gamma,strength = case
        full = [max(shifts(n,bits(m))) for m in SLOTS[n]]
        values = {grid:tuple(data[group,grid][f] for f in full) for grid in GRID}
        answers = {grid:tuple(v.count for v in samples) for grid,samples in values.items()}
        correct = answers["finer"]
        stable = all(v.stable for samples in values.values() for v in samples)
        stable &= all(q==correct if grid!="mirror" else q==tuple(-w for w in correct)
                      for grid,q in answers.items())
        decisive = stable and correct[0]!=correct[1]
        ok = all(predictions[group,g,m][0] for g,m in product(MAIN,("A","B")))
        pair,triple = ({g:tuple(predictions[group,g,m][j][0] for m in ("A","B"))
                        for g in MAIN} for j in (1,2))
        assert all(p==q for p,q in pair.values())
        divergence = {}
        for grid in MAIN:
            steps = [predictions[group,grid,m][1][2] for m in ("A","B")]
            first = first_difference(*(r.changes for r in values[grid]))
            divergence[grid] = first*GRID[grid][1] if first is not None else None
            if ok and all(r.resolved for r in values[grid]):
                assert first is None or first>min(steps)
        residuals = {grid:tuple(a-b for a,b in zip(answers[grid],triple[grid])) for grid in MAIN}
        for label in ("all",n,("width",width),pulse,gamma,("length",n*width)):
            d = stats[label]
            d["cases"] += 1
            d["stable"] += stable
            d["different"] += decisive
            d["pair"] += stable and ok and all(q==correct for q in pair.values())
            d["triple"] += stable and ok and all(q==correct for q in triple.values())
            d["difference"] += decisive and ok and all(a-b==correct[0]-correct[1] for a,b in triple.values())
            d["residuals"] += sum(w!=0 for r in residuals.values() for w in r)
            d["transient"] += any(t is not None for t in divergence.values())
        if details:
            print(group,case,"answers",answers,"stable",stable,"different",decisive,
                  "pair",pair,"triple",triple,"fourth",residuals,"first",divergence)
    return stats


def review(details=False):
    geometry(details)
    power = max(verify_shadow(case,grid) for case,grid in product(CASES,GRID))
    assert power<1e-11
    data,compact = records()
    predictions = forecasts(data)
    stats = comparisons(data,predictions,details)
    if details:
        print("Largest relative power discrepancy",power,"compact checks",compact)
        for label,total in stats.items():
            print(label,total)
    print("89   Verified 20,736 launch records and both causal cutoffs.",
          stats["all"]["different"],"of 384 robustly different pairs.")
    return data,predictions,stats


if __name__=="__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable validation")
    review("--details" in sys.argv)
