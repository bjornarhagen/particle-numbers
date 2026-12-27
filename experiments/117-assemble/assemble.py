"""Assemble isolated winding predictions and test their reach. Run python run.py 117."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from fractions import Fraction as F
from itertools import combinations, product
from math import pi, sqrt
import os
from pathlib import Path
from typing import NamedTuple

import numpy as np

import protect


HERE = Path(__file__).resolve().parent
SETTINGS = ((1.2,.06),(1.22,.06),(1.2,.064),(1.22,.064))
DENSITY = 3/40
GAPS = (*range(17,33),34,36,40,48,56,64,80,96,120,160,216,300,416,417,432,433)
STANDARD = (433,447,464)
PHYSICS = ("n mean gain energy0 charge0 half0 half work defect error max_charge late_edge "
           "turns angle last_tick count bad mismatch resolved")
BLOCKS = ("block setting q strength gamma h d "+PHYSICS+
          " first027 uniform winding chord H slot_H H_error box_ok")
FAMILIES = "block extra n copies turns verified "+protect.PROOF
TRIALS = ("id block kind g side gap1 gap2 gap3 stop "+PHYSICS+
          " power guarantee hold forecast first_tick delta same_current same_previous")


class Job(NamedTuple):
    index: int
    block: int
    kind: str
    g: int
    side: str
    stop: int

    @property
    def q(self):
        return 8<<(self.block%3)

    @property
    def h(self):
        return 1/self.q

    @property
    def d(self):
        return .4/self.q

    @property
    def gamma(self):
        return SETTINGS[self.block//3][1]

    @property
    def strength(self):
        return SETTINGS[self.block//3][0]

    @property
    def gaps(self):
        if self.kind=="block":
            return (433,)
        if self.kind=="compress":
            return self.g,self.g+1,1343-2*self.g
        return STANDARD


class Block(NamedTuple):
    job: Job
    series: np.ndarray
    current: np.ndarray
    previous: np.ndarray
    row: tuple
    events: str
    states: list
    box: tuple


def jobs():
    templates = [Job(i,i,"block",0,"X",320) for i in range(12)]
    tests = []
    def pair(block,kind,g=0,stop=320):
        for side in "XY":
            tests.append(Job(len(tests),block,kind,g,side,stop))
    for i in range(12):
        if i<3 or i%3!=2:
            pair(i,"recover")
        if i<3 or i%3==1:
            pair(i,"continue",stop=960)
    for g in GAPS:
        for i in range(3 if g in (17,23,27,31) else 2):
            pair(i,"compress",g)
    for i in range(3):
        pair(i,"center")
    return templates,tests


def marks(gaps,side):
    motif = (0,6,13,16) if side=="X" else (0,3,10,16)
    return tuple(208+sum(gaps[:i])+r for i in range(len(gaps)) for r in motif)


def deck(n,sites,k):
    words = Counter()
    start = {}
    for j in sites:
        for i in range(k):
            a = (j-i)%n
            start[a] = start.get(a,0)|(1<<i)
    words.update(start.values())
    words[0] = n-len(start)
    return words


def families():
    counts = Counter()
    for a,b,c in combinations(range(32),3):
        gaps = 433+a,433+b,433+c
        n = sum(gaps)
        x,y = (marks(gaps,side) for side in "XY")
        def lags(s):
            return Counter((i-j)%n for i,j in product(s,repeat=2))
        def rotations(s):
            return {tuple(sorted((j-i)%n for j in s)) for i in s}
        assert lags(x)==lags(y)
        assert rotations(x).isdisjoint(rotations(y)|rotations([-i for i in y]))
        assert deck(n,x,10)==deck(n,y,10) and deck(n,x,11)!=deck(n,y,11)
        counts[a+b+c] += 1
    assert sum(counts.values())==4960 and len(counts)==88
    return counts


def launch(job):
    z = (np.arange(4*job.q)+.5)/(4*job.q)
    t = 2*np.minimum(z,1-z)
    pulse = t**3*(10+t*(-15+6*t))
    assert np.array_equal(pulse,pulse[::-1])
    mu = DENSITY*pulse.mean()
    gain = job.strength/sqrt(DENSITY*np.mean(pulse**2)-mu**2)
    if job.kind=="center":
        mu = 12/1344*pulse.mean()
    bits = np.zeros(sum(job.gaps))
    bits[list(marks(job.gaps,job.side))] = 1
    return gain*(np.kron(bits,pulse)-mu),mu,gain


def physical(kernel,job):
    speed,mu,gain = launch(job)
    series,patches,stats,u,b = protect.run(kernel,job,speed,job.stop)
    angle = round(np.angle(u.conj()*np.roll(u,-1)).sum()/(2*pi))
    initial = .5*job.h*np.sum(speed**2)
    charge = job.h*(1+.5*job.d*job.gamma)*abs(speed.sum())
    last = int(patches[:,0].max(initial=0))
    log,mismatch = protect.impulses(patches,series)
    bad = int(patches[:,6].sum())
    resolved = (angle==series[-1,3] and bad==mismatch==0 and stats[4]<1e-6
                and abs(stats[5]-charge)<1e-6)
    row = (sum(job.gaps),mu,gain,initial,charge,*stats[:6],stats[7],int(series[-1,3]),
           angle,last,len(patches),bad,mismatch,int(resolved))
    return row,log,series,u,b


def reference(kernel,job):
    row,events,series,u,b = physical(kernel,job)
    cell = 4*job.q
    uniform = all(np.all(x[:8*cell]==x[0]) and np.all(x[-8*cell:]==x[0]) for x in (u,b))
    first = next((t for t in range(0,321,5) if series[round(t/job.d),1]<.27),-1)
    current,old = protect.quantize(u),protect.quantize(b)
    assert all(max(abs(p*protect.SCALE-r),abs(q*protect.SCALE-s))<=.5
               for x,y in ((u,current),(b,old)) for (p,q),(r,s) in zip(zip(x.real,x.imag),y))
    h,d = F(1,job.q),F(2,5*job.q)
    winding,chord,H,error = protect.box(1732,h,d,old,current)
    _,_,slot,_ = protect.box(4,h,d,old[:cell],current[:cell])
    ok = uniform and winding==int(series[-1,3]) and chord>0 and row[-1]
    states = [(job.block,side,*(" ".join(map(str,col)) for col in zip(*values)))
              for side,values in (("previous",old),("current",current))]
    row = (job.block,job.block//3,job.q,job.strength,job.gamma,job.h,job.d,*row,first,int(uniform),
           winding,chord,H,slot,error,int(ok))
    return Block(job,series,u,b,row,events,states,(winding,chord,H,slot,error,ok))


def certify(ref,counts):
    job = ref.job
    h,d,gamma = F(1,job.q),F(2,5*job.q),F(str(job.gamma))
    winding,chord,H,slot,error,ok = ref.box
    for extra,copies in sorted(counts.items()):
        n = 1299+extra
        upper = 3*H+extra*slot+error*n/433
        decision = protect.proof(4*n,h,d,gamma,3*winding,upper,chord)
        covered = ok and winding==1 and any(decision[-2:])
        yield job.block,extra,n,copies,3*winding,int(covered),*decision


def assemble(x,gaps,side):
    if side=="Y":
        x = x[::-1]
    return np.concatenate([z for gap in gaps for z in (x,np.full((gap-433)*(len(x)//433),x[0]))])


def challenge(kernel,job,ref):
    row,events,series,u,b = physical(kernel,job)
    x,y = (launch(job._replace(side=s))[0] for s in "XY")
    assert np.array_equal(np.sort(x),np.sort(y))
    sx,sy = (abs(np.fft.rfft(z))**2 for z in (x,y))
    power = max(abs(sx-sy))/max(sx)
    if job.kind=="compress":
        for k in (7,11):
            if job.g>=16+k:
                assert deck(1344,marks(job.gaps,job.side),k)==deck(1344,marks(STANDARD,job.side),k)
    predicted = (3 if job.side=="X" else -3)*ref.series[:,3]
    residual = series[:len(predicted),3]-predicted
    guarantee = 0 if job.kind=="center" else min(len(predicted)-1,(min(job.gaps)-17)*2*job.q)
    first = int(np.nonzero(residual)[0][0]) if np.any(residual) else -1
    delta = int(residual[first]) if first>=0 else 0
    exact = [-1,-1]
    if job.kind=="recover":
        exact = [int(np.array_equal(x,assemble(y,job.gaps,job.side)))
                 for x,y in ((u,ref.current),(b,ref.previous))]
    data = (job.index,job.block,job.kind,job.g,job.side,*job.gaps,job.stop,*row,power,guarantee,
            int(series[guarantee,3]),int(predicted[-1]),first,delta,*exact)
    return data,events


def main():
    counts = families()
    templates,tests = jobs()
    kernel = protect.instrument()
    with ExitStack() as stack:
        def writer(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            table = csv.writer(f,lineterminator="\n")
            table.writerow(header.split())
            def emit(row):
                assert len(row)==len(header.split())
                table.writerow([float(x) if isinstance(x,F) else x for x in row])
            return emit
        block = writer("blocks",BLOCKS)
        family = writer("families",FAMILIES)
        state = writer("states","block side real imag")
        trial = writer("trials",TRIALS)
        change = writer("changes","kind id events")
        workers = max(1,min(4,int(os.environ.get("WORKERS","2"))))
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        refs = list(pool.map(lambda j:reference(kernel,j),templates))
        for ref in refs:
            block(ref.row)
            change(("block",ref.job.index,ref.events))
            for row in ref.states:
                state(row)
            for row in certify(ref,counts):
                family(row)
        print("Block predictions and assembled boxes recorded.",flush=True)
        for row,events in pool.map(lambda j:challenge(kernel,j,refs[j.block]),tests):
            trial(row)
            change(("trial",row[0],events))
            if (row[0]+1)%10==0 or row[0]+1==len(tests):
                print("Recorded",row[0]+1,"of",len(tests),flush=True)


if __name__=="__main__":
    main()
