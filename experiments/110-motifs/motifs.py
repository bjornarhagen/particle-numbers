"""Predict paired winding from isolated group experiments. Run python run.py 110."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from functools import lru_cache
from itertools import product
from math import pi, sqrt
import os
from pathlib import Path
from typing import NamedTuple

import numpy as np

import chords
import homometry as study
import slips


HERE = Path(__file__).resolve().parent
GRIDS = {k:study.MESHES[k] for k in ("base","fine","finer","time")}
LABELS = (4,7,2,1,1,4,7,2)
MASKS = "mask n q spacing side labels marks singles adjacent"
FORECASTS = "setting anchor mask one two step1 step2 hold1 hold2 resolved"
TRIALS = ("id setting width pulse gamma strength mask n mesh h dt mean gain power "
          "energy0 charge0 half0 half work defect error max_charge late_edge turns "
          "angle sparse margin samples last_tick count bad mismatch resolved")


class Case(NamedTuple):
    setting: int
    width: int
    pulse: str
    gamma: float
    strength: float


class Pattern(NamedTuple):
    index: int
    n: int
    q: int
    spacing: int
    side: str
    labels: tuple
    marks: tuple
    singles: tuple
    adjacent: tuple


def settings():
    anchors = list(product((4,8),("even","septic"),(.8,1.2,1.6,2.)))
    return [Case(i+16*j,width,pulse,.064 if j==2 else .06,round(A+.02,2) if j==1 else A)
            for j in range(3) for i,(width,pulse,A) in enumerate(anchors)]


def pack(values):
    return " ".join(map(str,values))


def geometry():
    templates = []
    library = {()}
    for q,a,side in product((2,3,4),(20,13),"XY"):
        labels = LABELS if side=="X" else tuple(7-m for m in LABELS)
        starts = tuple(40*j+k for j in range(4) for k in (0,a))
        slots = [tuple(x+r for bit,r in zip((4,2,1),(0,q,6)) if label&bit)
                 for x,label in zip(starts,labels)]
        full = sum(slots,())
        assert len(full)==len(set(full))==12 and full[-1]<160
        singles = tuple(study.canonical(112,p) for p in slots)
        # Shift the first group by one target circumference for the final pair.
        extended = slots+[tuple(160+x for x in slots[0])]
        adjacent = tuple(study.canonical(112,extended[i]+extended[i+1]) for i in range(8))
        templates.append((q,a,side,labels,full,singles,adjacent))
        library.update(singles)
        library.update(adjacent)
    ordered = sorted(library,key=lambda x:(len(x),x))
    assert len(ordered)==63
    ref = [Pattern(i,112,0,0,"ref",(),x,(),()) for i,x in enumerate(ordered)]
    def indices(seq):
        return tuple(ordered.index(t) for t in seq)
    target = [Pattern(i+len(ref),160,q,a,side,labels,marks,indices(one),indices(two))
              for i,(q,a,side,labels,marks,one,two) in enumerate(templates)]
    assert len(target)==12
    for x,y in zip(target[::2],target[1::2]):
        assert study.offsets(160,x.marks)==study.offsets(160,y.marks)
    return ref,target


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
    p = 3/40
    mu = p*v.mean()
    return v,mu,sqrt(p*np.mean(v*v)-mu**2)


def launch(case,mask,mesh):
    v,mu,sigma = profile(case.width,case.pulse,GRIDS[mesh][0])
    bits = np.zeros(mask.n)
    bits[list(mask.marks)] = 1
    gain = case.strength/sigma
    return gain*(np.kron(bits,v)-mu),mu,gain


def discrepancy(case,x,y,mesh):
    a,b = (launch(case,m,mesh)[0] for m in (x,y))
    assert np.array_equal(np.sort(a),np.sort(b))
    assert abs(a.mean())<1e-12 and abs(np.mean(a*a)-case.strength**2)<1e-12
    left,right = (abs(np.fft.rfft(v))**2 for v in (a,b))
    value = max(abs(left-right))/max(left)
    assert value<1e-11
    return value


def sparse(n,u):
    for samples in (1,2,4,8):
        cells = u.reshape(n*samples,-1)
        z = cells[:,0]
        edges = z.conj()*np.roll(z,-1)
        margin = min(edges.real.min(),(z.conj()[:,None]*cells).real.min())
        if margin>1e-4:
            break
    phases = np.rint(1e8*np.angle(z)).astype(int)
    return round(np.angle(edges).sum()/(2*pi)),margin,samples,pack(phases)


def simulate(kernel,job):
    index,case,mask,mesh,power = job
    ref = mask.side=="ref"
    h,d = GRIDS[mesh]
    speed,mu,gain = launch(case,mask,mesh)
    early,end = round(120/d),round((120 if ref else 320)/d)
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
    turns,mismatch,packed = study.changes(patches,history)
    angle = round(np.angle(u.conj()*np.roll(u,-1)).sum()/(2*pi))
    few,margin,samples,snap = (None,None,0,None) if ref else sparse(mask.n,u)
    initial = .5*h*np.sum(speed**2)
    charge = h*(1+.5*d*case.gamma)*abs(speed.sum())
    last = int(patches[:,0].max(initial=0))
    bad = int(patches[:,6].sum())
    resolved = (mismatch==bad==0 and angle==history[-1,3] and metrics[4]<1e-6
                and abs(metrics[5]-charge)<1e-6)
    row = (index,*case,mask.index,mask.n,mesh,h,d,mu,gain,power,initial,charge,*metrics[:6],
           metrics[7],int(history[-1,3]),angle,few,margin,samples,last,count,bad,mismatch,int(resolved))
    return row,(index,packed),(index,snap),turns if ref else None


def forecast(case,mask,records):
    def total(ids):
        return sum(records[i][0] for i in ids)
    U = total(mask.singles)
    V = total(mask.adjacent)-U
    B = case.width*16
    t1,t2 = (mask.spacing-7)*B//2,33*B//2
    resolved = all(records[i][1] for i in mask.singles+mask.adjacent)
    return case.setting,case.setting%16,mask.index,U[-1],V[-1],t1,t2,U[t1],V[t2],int(resolved)


def main():
    reference,targets = geometry()
    cases = settings()
    kernel = chords.compile_ring().ring
    with ExitStack() as stack:
        def table(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(header.split())
            return writer,f
        masks,_ = table("masks",MASKS)
        predictions,out = table("forecasts",FORECASTS)
        trials,ledger = table("trials",TRIALS)
        changes,_ = table("changes",study.CHANGES)
        snapshots,_ = table("snapshot",study.SNAPSHOT)
        for mask in reference+targets:
            masks.writerow((*mask[:5],*(pack(x) for x in mask[5:])))
        workers = max(1,min(4,int(os.environ.get("WORKERS","2"))))
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        def run(job):
            return simulate(kernel,job)
        step = 0
        def save(result):
            nonlocal step
            row,log,snap,_ = result
            assert len(row)==len(TRIALS.split()) and row[0]==step
            trials.writerow(row)
            changes.writerow(log)
            if snap[1] is not None:
                snapshots.writerow(snap)
            step += 1
        def references(case):
            jobs = [(step+i,case,m,"fine",None) for i,m in enumerate(reference)]
            values = []
            for result in pool.map(run,jobs):
                save(result)
                values.append((result[-1],result[0][-1]))
            return values
        for anchor in cases[:16]:
            values = references(anchor)
            for case in cases[anchor.setting::16]:
                for mask in targets:
                    predictions.writerow(forecast(case,mask,values))
            print("Anchor",anchor.setting+1,"of 16",flush=True)
        assert step==1008
        out.flush()
        print("Forecasts complete. Starting targets.",flush=True)
        for case in cases:
            jobs = []
            for x,y in zip(targets[::2],targets[1::2]):
                for mesh in GRIDS:
                    power = discrepancy(case,x,y,mesh)
                    for m in (x,y):
                        jobs.append((step+len(jobs),case,m,mesh,power))
            for result in pool.map(run,jobs):
                save(result)
            print("Targets",case.setting+1,"of 48",flush=True)
        assert step==3312
        ledger.flush()
        print("All targets recorded. Starting diagnostic references.",flush=True)
        for case in cases[16:]:
            references(case)
            print("Replay",case.setting-15,"of 32",flush=True)
        assert step==5328


if __name__=="__main__":
    main()
