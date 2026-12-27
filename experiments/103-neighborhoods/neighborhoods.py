"""Forecast from a reference ring before launching any target. Run python run.py 103."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from functools import lru_cache
from itertools import combinations, islice, product
from math import pi, sqrt
import os
from pathlib import Path
from typing import NamedTuple

import numpy as np

import chords
import homometry as study
import slips


HERE = Path(__file__).resolve().parent
ORDER = 11
GRIDS = {**study.MESHES,"negative":study.MESHES["fine"]}
PAIRS = "pair n X Y counts m folded oriented delta"
LIBRARY = "setting slot word ticks"
FORECASTS = ("setting pair k time holdX holdY numX numY den X Y gap "
             "flatX flatY flatden uniformX uniformY uniformgap")
TRIALS = ("id setting width pulse gamma strength pair n mark mesh h dt "
          "mean gain power energy0 charge0 half0 half work defect error max_charge "
          "late_edge turns angle sparse margin last_tick count bad mismatch resolved")


class Case(NamedTuple):
    setting: int
    width: int
    pulse: str
    gamma: float
    strength: float


class Pair(NamedTuple):
    index: int
    n: int
    X: tuple
    Y: tuple


def settings():
    choices = product((16,8),("even","septic"),((.06,1.),(.06,1.6),(.06,2.2),(.16,1.6)))
    return [Case(i,d,p,*case) for i,(d,p,case) in enumerate(choices)]


def pack(numbers):
    return " ".join(map(str,numbers))


@lru_cache(None)
def words(n,marks,k):
    return Counter("".join(str(int((j+r)%n in marks)) for r in range(k)) for j in range(n))


def first(n,a,b,kind="all"):
    def transform(d):
        if kind=="all":
            return d
        transformed = Counter()
        for s,w in d.items():
            sign = 1 if kind=="folded" else int(s<s[::-1])-int(s>s[::-1])
            transformed[min(s,s[::-1])] += sign*w
        return transformed
    for k in range(1,n+1):
        if transform(words(n,a,k))!=transform(words(n,b,k)):
            return k
    return 0


def targets():
    groups = defaultdict(list)
    for other in combinations(range(1,27),5):
        x = (0,)+other
        if x==study.canonical(27,x) and x<=study.canonical(27,tuple(-j for j in x)):
            groups[study.offsets(27,x)].append(x)
    sparse = ((0,1,6,10,12,19), (0,1,6,10,19,21))
    bins = defaultdict(list)
    for group in groups.values():
        for a,b in combinations(group,2):
            bins[first(27,a,b)].append((a,b))
    assert sum(map(len,bins.values()))==189
    bins[7].remove(sparse)
    selected = []
    for m,bucket in sorted(bins.items()):
        if m==7:
            selected.append((sparse[0],(0,6,7,12,16,25)))
        bucket.sort()
        r = min(4-int(m==7),len(bucket))
        selected.extend(bucket[(2*j+1)*len(bucket)//(2*r)] for j in range(r))
    assert len(selected)==38
    return [Pair(i,27,x,y) for i,(x,y) in enumerate(selected)]+[
        Pair(38,36,(0,2,4,6,9,20,22,33),(0,2,4,7,13,16,18,20))]


def describe(pair):
    index,n,a,b = pair
    m = first(n,a,b)
    diff = words(n,a,m).copy()
    diff.subtract(words(n,b,m))
    delta = " ".join(f"{s}:{c}" for s,c in sorted(diff.items()) if c)
    counts = study.offsets(n,a)
    assert counts==study.offsets(n,b)
    return (index,n,pack(a),pack(b),pack(counts),m,first(n,a,b,"folded"),
            first(n,a,b,"oriented"),delta)


def reference():
    # Prefer the largest unused final bit. Remove the starting seed.
    seq = "0"*(ORDER-1)
    seen = set()
    while True:
        prefix = seq[-(ORDER-1):]
        for bit in "10":
            if prefix+bit not in seen:
                seen.add(prefix+bit)
                seq += bit
                break
        else:
            break
    seq = seq[ORDER-1:]
    marks = tuple(i for i,b in enumerate(seq) if b=="1")
    assert len(seq)==2**ORDER and len(words(len(seq),marks,ORDER))==len(seq)
    return marks


@lru_cache(None)
def profile(width,pulse,h):
    z = (np.arange(round(width/h))+.5)*h/width
    if pulse=="even":
        t = 2*np.minimum(z,1-z)
        v = t**3*(10+t*(-15+6*t))
        assert np.array_equal(v,v[::-1])
    else:
        t = np.minimum(4*z,(1-z)/.75)
        v = t**4*(35+t*(-84+t*(70-20*t)))
    mu = (2/9)*v.mean()
    return v,mu,sqrt((2/9)*np.mean(v*v)-mu**2)


def launch(case,n,marks,mesh):
    v,mu,sigma = profile(case.width,case.pulse,GRIDS[mesh][0])
    mask = np.zeros(n)
    mask[list(marks)] = 1
    gain = case.strength/sigma*(-1 if mesh=="negative" else 1)
    speed = gain*(np.kron(mask,v)-mu)
    if mesh=="mirror":
        speed = speed[::-1].copy()
    return speed,mu,gain


def discrepancy(case,pair,mesh):
    a,b = (launch(case,pair.n,pts,mesh)[0] for pts in pair[2:])
    assert np.array_equal(np.sort(a),np.sort(b))
    x,y = (abs(np.fft.rfft(s))**2 for s in (a,b))
    power = max(abs(x-y))/max(x)
    assert power<1e-11 and abs(np.mean(a*a)-case.strength**2)<1e-12
    return power


def simulate(kernel,job):
    index,case,pair,n,which,marks,mesh,power = job
    ref = pair==-1
    speed,mu,gain = launch(case,n,marks,mesh)
    h,d = GRIDS[mesh]
    end = round((4*case.width if ref else 320)/d)
    early = end if ref else round(120/d)
    cap = 262144 if ref else slips.CAP
    history = np.empty((end+1,4))
    patches = np.empty((cap,15))
    metrics = np.empty(8)
    u,v = np.empty(len(speed),complex),np.empty(len(speed),complex)
    arrays = speed,history,patches,metrics,u,v
    assert all(a.flags.c_contiguous for a in arrays)
    count = kernel(len(speed),h,d,case.gamma,end,early,1,cap,*(a.ctypes.data for a in arrays))
    if count<0 or history[-1,0]!=end:
        raise ArithmeticError(("Solver or recording failure",index,count))
    patches = patches[:count]
    _,mismatch,packed = study.changes(patches,history)
    angle = round(np.angle(u.conj()*np.roll(u,-1)).sum()/(2*pi))
    sparse,margin,phases = study.sparse(n,u)
    initial = .5*h*np.sum(speed**2)
    charge = h*(1+.5*d*case.gamma)*abs(speed.sum())
    last = int(patches[:,0].max(initial=0))
    bad = int(patches[:,6].sum())
    tol = 1e-4 if ref else 1e-6
    resolved = (mismatch==bad==0 and angle==history[-1,3] and metrics[4]<tol
                and abs(metrics[5]-charge)<tol)
    row = (index,*case,pair,n,which,mesh,h,d,mu,gain,power,initial,charge,*metrics[:6],
           metrics[7],int(history[-1,3]),angle,sparse,margin,last,count,bad,mismatch,int(resolved))
    return row,(index,packed),(index,phases),patches[:,:6].astype(int) if ref else None


def measure(case,marks,events,writer):
    # Give each boundary to both neighbors. Use units of half a slip.
    b = round(case.width/GRIDS["fine"][0])
    n = 2**ORDER
    logs = [[] for _ in range(n)]
    hist = np.zeros((n,ORDER),dtype=np.int64)
    for tick,bond,x,y,z,w in events:
        # ring.cpp reports the left vertex. The right vertex starts a slot at j = 0.
        slot,j = divmod((bond+1)%(n*b),b)
        logs[slot].extend([tick,j,x,y,z,w])
        # Keep both diagonals in the log even on an unresolved patch.
        # The forecasts use the first. Check eligibility from both later.
        start = (2*tick+b-1)//b
        hist[slot,start:] += (x+y)*(2 if j else 1)
        if j==0:
            hist[slot-1,start:] += x+y
    order = []
    for i in range(n):
        word = "".join(str(int((i+r)%n in marks)) for r in range(-5,6))
        order.append(int(word,2))
        writer.writerow((case.setting,i,word,pack(logs[i])))
    assert sorted(order)==list(range(n))
    return hist[np.argsort(order)]


def projections(g,a,b):
    # Integer averaging weights for P(bit=1)=a/b. g counts half-slips.
    # Collapse the unknown left and right axes of the binary tensor.
    def mean(start,k):
        tensor = g.reshape((2,)*ORDER)
        for _ in range(start):
            tensor = (b-a)*tensor[0]+a*tensor[1]
        for _ in range(ORDER-start-k):
            tensor = (b-a)*tensor[...,0]+a*tensor[...,1]
        return tensor.ravel()
    for k in range(1,ORDER+1):
        pos = sum(mean(s,k) for s in range(ORDER+1-k))
        neg = sum((mean(s,k-1) for s in range(1,ORDER+1-k)),np.zeros(2**(k-1),dtype=np.int64))
        yield b*pos-np.repeat(neg,2),2*b**(ORDER+1-k)


def nearest(num,den):
    return (1 if num>=0 else -1)*((2*abs(num)+den)//(2*den))


def forecast(case,pairs,table,writer):
    biased = projections(table[:,-1],2,9)
    uniform = projections(table[:,-1],1,2)
    for k,((values,d),(flat,f)) in enumerate(zip(biased,uniform,strict=True),1):
        for pair in pairs:
            keys = [words(pair.n,pts,k) for pts in pair[2:]]
            def total(weights):
                return tuple(sum(int(weights[int(s,2)])*v for s,v in histogram.items())
                             for histogram in keys)
            hold = [sum(int(table[int(s,2),k-1])*v for s,v in words(pair.n,pts,11).items())
                    for pts in pair[2:]]
            assert all(x%2==0 for x in hold)
            def estimate(weights,den):
                x,y = total(weights)
                return (x,y,den,nearest(x,den),nearest(y,den),nearest(x-y,den))
            writer.writerow((case.setting,pair.index,k,(k-1)*case.width*.4,
                             hold[0]//2,hold[1]//2,*estimate(values,d),*estimate(flat,f)))


def tasks(pairs):
    index = len(settings())
    for c,pair,mesh in product(settings(),pairs,GRIDS):
        power = discrepancy(c,pair,mesh)
        for which,points in zip("XY",pair[2:]):
            yield index,c,pair.index,pair.n,which,points,mesh,power
            index += 1
    assert index==16+7488


def main():
    pairs = targets()
    marks = reference()
    kernel = chords.compile_ring().ring
    with ExitStack() as stack:
        def table(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(header.split())
            return writer,f
        geometry,_ = table("pairs",PAIRS)
        library,lib_file = table("library",LIBRARY)
        predictions,forecast_file = table("forecasts",FORECASTS)
        trials,_ = table("trials",TRIALS)
        changes,_ = table("changes",study.CHANGES)
        snapshots,_ = table("snapshot",study.SNAPSHOT)
        for pair in pairs:
            geometry.writerow(describe(pair))
        workers = max(1,min(4,int(os.environ.get("WORKERS","2"))))
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        def run(job):
            return simulate(kernel,job)
        def save(result):
            row,log,snap,events = result
            assert len(row)==len(TRIALS.split())
            trials.writerow(row)
            changes.writerow(log)
            if events is None:
                snapshots.writerow(snap)
        refs = [(c.setting,c,-1,2**ORDER,"library",marks,"fine",None) for c in settings()]
        for c,result in zip(settings(),pool.map(run,refs),strict=True):
            save(result)
            data = measure(c,marks,result[-1],library)
            forecast(c,pairs,data,predictions)
            print("Library",c.setting+1,"of 16",flush=True)
        lib_file.flush()
        forecast_file.flush()
        print("Forecasts complete, starting target rings",flush=True)
        jobs = tasks(pairs)
        total = 0
        while block:=list(islice(jobs,156)):
            for result in pool.map(run,block):
                save(result)
                total += 1
            print("Recorded",total,"of 7488 targets",flush=True)
        assert total==7488


if __name__=="__main__":
    main()
