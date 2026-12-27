"""Delete marks without rescaling the others. Run python run.py 111."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from functools import lru_cache
from itertools import combinations, islice
from math import pi, sqrt
import os
from pathlib import Path
from typing import NamedTuple

import numpy as np

import chords
import homometry as study
import slips


HERE = Path(__file__).resolve().parent
MESH = {k:study.MESHES[k] for k in ("base","fine","finer","time")}
MESH["extra"] = (1/64,.0125)
MASKS = "mask marks size span mirror group seed seen"
FORECASTS = "setting mesh mask span7 span8 span9 span10 span11 order3 order4 order5 resolved"
TRIALS = ("id setting strength gamma mask mesh h dt mean gain power energy0 charge0 "
          "half0 half work defect error max_charge late_edge turns120 turns angle "
          "sparse margin last_tick count bad mismatch resolved")


class Case(NamedTuple):
    setting: int
    strength: float
    gamma: float


class Mask(NamedTuple):
    index: int
    marks: tuple
    size: int
    span: int
    mirror: int
    group: int
    seed: int
    seen: int


def settings():
    cases = [(2.2,.06)]
    cases.extend((A/100,.06) for A in (219,221,217,223,212,228))
    cases.extend((2.2,g/1000) for g in (59,61,57,63,54,66))
    return [Case(i,*pair) for i,pair in enumerate(cases)]


def pack(values):
    return " ".join(map(str,values))


def canon(marks):
    return study.canonical(27,marks)


def mirror(marks):
    return canon(tuple(-x for x in marks))


def span(marks):
    if not marks:
        return 0
    return 28-max(b-a for a,b in zip(marks,marks[1:]+(27,)))


def words(marks):
    # Position zero has weight 1. Keep all unmarked slots, including those at the seam.
    bits = sum(1<<i for i in marks)
    bits |= bits<<27
    return tuple(sorted((bits>>i)&127 for i in range(27)))


def proper(marks):
    return [canon(t) for k in range(len(marks)) for t in combinations(marks,k)]


def prior():
    with (HERE/"pairs103.csv").open() as f:
        points = [canon(tuple(map(int,row[key].split()))) for row in csv.DictReader(f)
                  if row["n"]=="27" for key in ("X","Y")]
    return set(points)|{mirror(p) for p in points}


def geometry(seen):
    decks = defaultdict(list)
    groups = defaultdict(list)
    for subset in combinations(range(1,27),5):
        x = (0,)+subset
        if x==canon(x):
            decks[words(x)].append(x)
            if x<=mirror(x):
                groups[study.offsets(27,x)].append(x)
    comparisons = sorted(pair for g in groups.values() for pair in combinations(g,2))
    assert len(comparisons)==189
    contrast = Counter({s:(-1)**(3-s.bit_count()) for s in range(128) if s&81==s})
    seeds = []
    for a,b in comparisons:
        ma,mb = mirror(a),mirror(b)
        for x,y in ((a,b),(b,a),(ma,mb),(mb,ma)):
            diff = Counter(words(x))
            diff.subtract(words(y))
            if diff==contrast:
                seeds.extend((x,y))
                break
    assert len(seeds)==14 and seeds[4]==(0,1,6,10,12,19)
    group = {m:i for i,x in enumerate(seeds) for m in decks[words(x)]}
    unique = set(group)
    for x in group:
        unique.update(proper(x))
    ordered = sorted(unique,key=lambda t:(len(t),t))
    ids = {m:i for i,m in enumerate(ordered)}
    masks = [Mask(i,x,len(x),span(x),ids.get(mirror(x),-1),group.get(x,-1),
                  seeds.index(x) if x in seeds else -1,int(x in seen)) for x,i in ids.items()]
    assert Counter(m.size for m in masks)=={0:1,1:1,2:13,3:96,4:317,5:260,6:59}
    assert sum(m.seen for m in masks)==4
    dependencies = [tuple(ids[s] for s in proper(m.marks)) for m in masks]
    assert all(all(t<j for t in ts) for j,ts in enumerate(dependencies))
    return masks,dependencies


@lru_cache(None)
def profile(h):
    z = (np.arange(round(8/h))+.5)*h/8
    t = 2*np.minimum(z,1-z)
    v = t**3*(10+t*(-15+6*t))
    assert np.array_equal(v,v[::-1])
    mu = (2/9)*v.mean()
    return v,mu,sqrt((2/9)*np.mean(v*v)-mu**2)


def launch(case,mask,mesh):
    v,mu,sigma = profile(MESH[mesh][0])
    bits = np.zeros(27)
    bits[list(mask.marks)] = 1
    gain = case.strength/sigma
    return gain*(np.kron(bits,v)-mu),mu,gain


def compare_power(case,full,mesh):
    cache = {}
    errors = {}
    for m in full:
        s = launch(case,m,mesh)[0]
        assert abs(s.mean())<1e-12 and abs(np.mean(s*s)-case.strength**2)<1e-12
        power = abs(np.fft.rfft(s))**2
        key = study.offsets(27,m.marks)
        ref = cache.setdefault(key,power)
        value = max(abs(power-ref))/max(ref)
        assert value<1e-11
        errors[m.index] = value
    return errors


def simulate(kernel,job):
    index,case,mask,mesh,power = job
    h,d = MESH[mesh]
    speed,mu,gain = launch(case,mask,mesh)
    early,end = round(120/d),round(320/d)
    history = np.empty((end+1,4))
    patches = np.empty((slips.CAP,15))
    metrics = np.empty(8)
    u,v = np.empty(len(speed),complex),np.empty(len(speed),complex)
    arrays = speed,history,patches,metrics,u,v
    assert all(a.flags.c_contiguous for a in arrays)
    count = kernel(len(speed),h,d,case.gamma,end,early,1,slips.CAP,*(a.ctypes.data for a in arrays))
    if count<0 or history[-1,0]!=end:
        raise ArithmeticError(("Solver or recording failure",index,count))
    patches = patches[:count]
    _,mismatch,packed = study.changes(patches,history)
    events = np.array(packed.split(),dtype=int).reshape(-1,5)
    different = (events[:,1]!=events[:,3])|(events[:,2]!=events[:,4])
    logs = pack(events[:,:3].ravel()),pack(events[different][:,[0,3,4]].ravel())
    angle = round(np.angle(u.conj()*np.roll(u,-1)).sum()/(2*pi))
    few,margin,phases = study.sparse(27,u) if mask.size==6 else (None,None,None)
    initial = .5*h*np.sum(speed**2)
    charge = h*(1+.5*d*case.gamma)*abs(speed.sum())
    last = int(patches[:,0].max(initial=0))
    bad = int(patches[:,6].sum())
    resolved = (mismatch==bad==0 and angle==history[-1,3] and metrics[4]<1e-6
                and abs(metrics[5]-charge)<1e-6)
    row = (index,*case,mask.index,mesh,h,d,mu,gain,power,initial,charge,*metrics[:6],
           metrics[7],int(history[early,3]),int(history[-1,3]),angle,few,margin,
           last,count,bad,mismatch,int(resolved))
    return row,(index,*logs),(index,phases)


def forecast(case,mesh,masks,deps,values):
    # Distinct locations on the parent mask must contribute separately, even
    # when they reference the same translated experiment.
    K = []
    for mask in masks:
        ids = deps[mask.index]
        if mask.size<6:
            w,ok = values[mesh,mask.index]
            K.append(w-sum(K[i] for i in ids))
        else:
            spans = [sum(K[i] for i in ids if masks[i].span<=k) for k in range(7,12)]
            orders = [sum(K[i] for i in ids if masks[i].size<=q) for q in (3,4,5)]
            ok = all(values[mesh,i][1] for i in ids)
            yield case.setting,mesh,mask.index,*spans,*orders,int(ok)


def main():
    masks,deps = geometry(prior())
    full = [m for m in masks if m.size==6]
    kernel = chords.compile_ring().ring
    with ExitStack() as stack:
        def table(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(header.split())
            return writer,f
        geometry_out,_ = table("masks",MASKS)
        predictions,out = table("forecasts",FORECASTS)
        trials,ledger = table("trials",TRIALS)
        changes,_ = table("changes","id ac bd_changes")
        snapshots,_ = table("snapshot",study.SNAPSHOT)
        for m in masks:
            geometry_out.writerow((m.index,pack(m.marks),*m[2:]))
        workers = max(1,min(4,int(os.environ.get("WORKERS","2"))))
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        def run(job):
            return simulate(kernel,job)
        step = 0
        for complete in (False,True):
            for case in settings():
                values = {}
                for mesh in MESH:
                    errors = compare_power(case,full,mesh) if complete else {}
                    batch = [m for m in masks if (m.size==6)==complete
                             and (mesh!="extra" or m.size in (3,6))]
                    first = step
                    jobs = iter((first+i,case,m,mesh,errors.get(m.index)) for i,m in enumerate(batch))
                    while block:=list(islice(jobs,80)):
                        for row,log,snap in pool.map(run,block):
                            assert row[0]==step and len(row)==len(TRIALS.split())
                            trials.writerow(row)
                            changes.writerow(log)
                            if complete:
                                snapshots.writerow(snap)
                            else:
                                values[mesh,row[4]] = row[TRIALS.split().index("turns120")],row[-1]
                            step += 1
                    if not complete and mesh!="extra":
                        predictions.writerows(forecast(case,mesh,masks,deps,values))
                    print("Recorded",step,"of 40859 runs",flush=True)
                ledger.flush()
            if not complete:
                assert step==37024
                out.flush()
                print("Forecasts complete. Starting six-mark targets.",flush=True)
        assert step==40859


if __name__=="__main__":
    main()
