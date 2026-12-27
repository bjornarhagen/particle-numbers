"""All matched antipodal pairs on 24 and 26 slots. Run with python run.py 96."""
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
MESHES = {**study.MESHES,"reverse":study.MESHES["fine"],"opposite":study.MESHES["fine"]}
MASKS = "pair n a b counts triples fourth first word"
TRIALS = ("id group pair n width pulse gamma strength mesh h dt mark mask mean gain curvature power "
          "energy0 charge0 half0 half work defect error max_charge late_edge turns120 turns320 "
          "angle sparse margin last_tick bad mismatch max_turns resolved")


class Setting(NamedTuple):
    group: int
    pair: int
    n: int
    width: int
    pulse: str
    gamma: float
    strength: float


def representatives(q):
    n = 2*q
    groups = defaultdict(list)
    for choices in product((0,q),repeat=q):
        points = tuple(sorted(i+j for i,j in enumerate(choices)))
        rotation = study.canonical(n,points)
        mirror = study.canonical(n,tuple(-p for p in points))
        if points==min(rotation,mirror):
            groups[study.offsets(n,points)].append(points)
    return sorted(pair for group in groups.values() for pair in combinations(sorted(group),2))


def words(n,points,k):
    return Counter(tuple((i+d)%n in points for d in range(k)) for i in range(n))


def offset_count(n,points,lags):
    return sum(all((i+j)%n in points for j in lags) for i in points)


def differing(n,a,b,lags):
    return [t for t in lags if offset_count(n,a,t)!=offset_count(n,b,t)]


def pack(values):
    return " ".join(map(str,values))


def masks():
    answer = []
    for q in range(3,14):
        n = 2*q
        pairs = representatives(q)
        assert len(pairs)=={12:6,13:3}.get(q,0)
        for a,b in pairs:
            offsets = study.offsets(n,a)
            assert offsets==study.offsets(n,b)
            triples = differing(n,a,b,product(range(n),repeat=2))
            fourth = differing(n,a,b,combinations(range(1,n),3))
            assert not triples and fourth
            m = next(j for j in range(1,n+1) if words(n,a,j)!=words(n,b,j))
            answer.append((len(answer),n,a,b,offsets,len(triples),len(fourth),fourth[0],m))
    assert Counter(z[-1] for z in answer)=={4:6,6:3}
    return answer


@lru_cache(None)
def shape(n,width,pulse,mesh):
    base = "fine" if mesh in ("opposite","reverse") else mesh
    p,_,_,curvature = study.profile(n,width,pulse,base)
    if mesh=="opposite":
        return p,0.,sqrt(np.mean(p*p)),curvature
    mu = .5*np.mean(p)
    return p,mu,sqrt(.5*np.mean(p*p)-mu*mu),curvature


def launch(case,mesh,points):
    p,mu,sigma,curvature = shape(case.n,case.width,case.pulse,mesh)
    b = np.array([int(i in points) for i in range(case.n)])
    if mesh=="mirror":
        b = b[::-1]
    if mesh=="opposite":
        b = 2*b-1
    gain = case.strength/sigma*(-1 if mesh=="reverse" else 1)
    s = gain*(np.kron(b,p)-mu)
    if mesh=="opposite":
        assert np.array_equal(s[:len(s)//2],-s[len(s)//2:])
    return s,mu,gain,curvature


def jobs(patterns):
    cases = product(patterns,(8,16),("septic","even"),(.06,.16),study.STRENGTHS)
    index = 0
    for group,(pattern,*parameters) in enumerate(cases):
        pair,n,a,b = pattern[:4]
        case = Setting(group,pair,n,*parameters)
        for mesh in MESHES:
            u,v = (launch(case,mesh,points)[0] for points in (a,b))
            assert np.array_equal(np.sort(u),np.sort(v))
            x,y = abs(np.fft.rfft(u))**2,abs(np.fft.rfft(v))**2
            power = max(abs(x-y))/x.max()
            assert power<1e-11 and abs(np.mean(u**2)-case.strength**2)<1e-12
            for mark,points in zip("AB",(a,b)):
                yield index,case,mesh,mark,points,power
                index += 1
    assert index==8064


def simulate(kernel,job):
    index,case,mesh,mark,points,power = job
    speed,mu,gain,curvature = launch(case,mesh,points)
    n = len(speed)
    h,d = MESHES[mesh]
    gamma = case.gamma
    end,early = round(320/d),round(120/d)
    history = np.empty((end+1,4))
    patches = np.empty((slips.CAP,15))
    metrics = np.empty(8)
    u,v = np.empty(n,complex),np.empty(n,complex)
    arrays = speed,history,patches,metrics,u,v
    assert all(a.flags.c_contiguous for a in arrays)
    # Stride one keeps the direct winding at every step, including after 120.
    count = kernel(n,h,d,gamma,end,early,1,slips.CAP,*(a.ctypes.data for a in arrays))
    if count<0 or history[-1,0]!=end:
        raise ArithmeticError(("Solver or recording failure",job,count))
    patches = patches[:count]
    _,mismatch,packed = study.changes(patches,history)
    angle = round(np.angle(u.conj()*np.roll(u,-1)).sum()/(2*pi))
    sparse,margin,phases = study.sparse(case.n,u)
    initial = .5*h*np.sum(speed**2)
    charge = h*(1+.5*d*gamma)*abs(speed.sum())
    last = int(patches[:,0].max(initial=0))
    bad = int(patches[:,6].sum())
    resolved = (mismatch==bad==0 and angle==history[-1,3] and metrics[4]<1e-6
                and abs(metrics[5]-charge)<1e-6)
    row = (index,*case,mesh,h,d,mark,sum(1<<i for i in points),mu,gain,curvature,power,
           initial,charge,*metrics[:6],metrics[7],int(history[early,3]),int(history[-1,3]),
           angle,sparse,margin,last,bad,mismatch,int(abs(history[:,3]).max()),int(resolved))
    return row,(index,packed),(index,phases)


def main():
    patterns = masks()
    with ExitStack() as stack:
        def table(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(header.split())
            return writer
        geometry = table("masks",MASKS)
        for i,n,a,b,offsets,t,f,first,m in patterns:
            geometry.writerow((i,n,pack(a),pack(b),pack(offsets),t,f,pack(first),m))
        trials = table("trials",TRIALS)
        logs = table("changes",study.CHANGES)
        snapshots = table("snapshot",study.SNAPSHOT)
        workers = max(1,min(4,int(os.environ.get("WORKERS","2"))))
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        kernel = chords.compile_ring().ring
        stream = iter(jobs(patterns))
        total = 0
        while block:=list(islice(stream,112)):
            for row,changes,phases in pool.map(lambda job:simulate(kernel,job),block):
                assert len(row)==len(TRIALS.split()) and total==row[0]
                trials.writerow(row)
                logs.writerow(changes)
                snapshots.writerow(phases)
                total += 1
            print("Recorded",total,"of 8064 launches",flush=True)
        assert total==8064


if __name__=="__main__":
    main()
