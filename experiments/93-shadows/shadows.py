"""Project each evolving three-component ring onto three fixed planes. Run python run.py 93."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
import ctypes as C
from dataclasses import dataclass,replace
from itertools import product
from math import pi,sin,sqrt
import os
from pathlib import Path
import subprocess

import numpy as np


HERE = Path(__file__).resolve().parent
K = pi/80
GAMMA = 1/32
HORIZONS = {0:3072,.25:4096,.5:4096,.9:12288,.95:32768,1:4096,1.1:4096,"hard":2048}
CORNER = "ax ay az bx by bz cx cy cz dx dy dz"
TRIALS = ("id n pulse eps h dt shift scale mu duration k2 q2 speed predicted "
          "hit different first stop0 stopp stopm mismatch start half work defect "
          "error charge margin late tick i "+CORNER)
HISTORY = ("id tick mean sine maxz norm half sweep w0 wp wm "
           "edge0 edgep edgem cap0 capp capm")
EVENTS = "id tick i view ambiguous abc acd abd bcd pole "+CORNER
PROFILES = "id tick stride i X Y Z"


@dataclass(frozen=True)
class Launch:
    n: int
    pulse: str
    h: float
    scale: float | str
    eps: float = .01
    shift: float = .5
    ratio: float = .4

    @property
    def dt(self):
        return self.ratio*self.h

    @property
    def mu(self):
        return 1. if self.scale=="hard" else self.scale*K*K

    @property
    def duration(self):
        return HORIZONS[self.scale]

    @property
    def keep(self):
        if (self.h==.5 and self.ratio==.4 and self.shift==.5 and self.scale==.5
                and self.eps==.01 and 3<=self.n<=6 and self.pulse!="mixed"):
            return 2 if self.n==5 else 1
        return 0


def launches():
    for n,h in product((3,4,5,6), (1.,.5)):
        for pulse,scale in product(("even","odd"), HORIZONS):
            c = Launch(n,pulse,h,scale)
            yield c
            if scale not in (.5,.95):
                continue
            for amp in (.001,.1):
                yield replace(c,eps=amp)
            if n>=5:
                yield replace(c,eps=-.01)
            if h==.5:
                yield replace(c,shift=.125)
                yield replace(c,h=.25)
                if n>=5:
                    yield replace(c,ratio=.2)
        for scale in (.5,.95):
            yield Launch(n,"mixed",h,scale)
    for n,p,h,scale in product((2,7),("even","odd"),(1.,.5),(.5,.95)):
        yield Launch(n,p,h,scale)


def prepare(c):
    length = 160*c.n
    size = round(length/c.h)
    x = c.h*(np.arange(size)+c.shift-size/2)
    k2 = (2*sin(K*c.h/2)/c.h)**2
    r = sqrt(1-k2)
    initial = np.column_stack((r*np.cos(K*x),r*np.sin(K*x),np.zeros(size)))
    a = x/40
    even = np.maximum(0,1-a*a)**4
    odd = sqrt(19)*a*even
    shape = {"even":even,"odd":odd,"mixed":(odd+.01*even)/sqrt(1.0001)}
    speed = c.eps*K*shape[c.pulse]
    mode = np.sin(2*pi*x/length)
    if c.shift==.5:
        # Enforce the exact even or odd identities independent of the
        # platform trigonometric functions. Do not project during evolution.
        m = size//2
        initial[m:] = initial[m-1::-1]*[1.,-1.,1.]
        mode[m:] = -mode[m-1::-1]
        if c.pulse!="mixed":
            speed[m:] = speed[m-1::-1]*(-1 if c.pulse=="odd" else 1)
    return initial,speed,mode,k2


def predict(c,speed,mode,k2):
    """An independent linear oscillator on the solver's discrete grid."""
    if c.pulse=="mixed":
        return None,None,-1
    q2 = 0.
    v = speed.mean()
    if c.pulse=="odd":
        q2 = (2*sin(pi/len(speed))/c.h)**2
        v = 2*(speed@mode)/len(speed)
    d = c.dt
    a = GAMMA*d/2
    y,b = 0.,-d*(1+a)*float(v)
    coefficient = 2+d*d*(k2-c.mu-q2)
    for tick in range(1,round(c.duration/d)+1):
        y,b = (coefficient*y-(1-a)*b)/(1+a),y
        if abs(y)>=.01:
            return q2,v,tick
    return q2,v,-1


def solver():
    binary = HERE/"vector.so"
    subprocess.run([os.environ.get("CXX","c++"),"-std=c++17","-O3","-shared","-fPIC",
                    "-ffp-contract=off",str(HERE/"vector.cpp"),"-o",str(binary)],check=True)
    lib = C.CDLL(str(binary))
    if lib.test_chord()!=1:
        raise ArithmeticError("failed projected chord control")
    fn = lib.shadow
    fn.argtypes = [C.c_int]*6+[C.c_double]*4+[C.c_void_p]*7
    fn.restype = C.c_int
    return fn


def simulate(c,fn):
    initial,speed,mode,k2 = prepare(c)
    q2,v,predicted = predict(c,speed,mode,k2)
    n = len(speed)
    frames = np.empty((141 if c.keep==2 else 6 if c.keep else 0,1+3*n))
    history = np.empty((c.duration//64+9,16))
    stats = np.empty(31)
    events = np.empty((65536,21))
    args = initial,speed,mode,history,events,stats,frames
    assert all(r.dtype==np.float64 and r.flags.c_contiguous for r in args)
    count = fn(n,round(c.duration/c.dt),round(64/c.dt),int(c.pulse=="odd"),len(events),
               c.keep,c.h,c.dt,GAMMA,c.mu,*(r.ctypes.data for r in args))
    if count<0:
        raise ArithmeticError((c,count))
    end,snaps = map(int,stats[:2])
    assert 1<=end<=len(history) and 0<=snaps<=len(frames)
    assert all(np.isfinite(a).all() for a in (stats,history[:end],events[:count],frames[:snaps]))
    assert stats[13]<1e-6 and stats[14]<1e-6
    row = (c.n,c.pulse,c.eps,c.h,c.dt,c.shift,c.scale,c.mu,c.duration,k2,q2,v,predicted,*stats[2:])
    # Retain every site at launch, finish and selected events. For two
    # representative runs add a sparse time sequence for replay.
    pictures = []
    full = {0,round(c.duration/c.dt),*map(int,stats[2:5]),int(stats[4])-1}
    if c.keep==2 and stats[4]>=0:
        full.update(range(int(stats[4])-4,int(stats[4])+5))
    seen = set()
    for frame in frames[:snaps]:
        t = int(frame[0])
        if t not in seen:
            stride = 1 if t in full else 16
            pictures.append((t,stride,frame[1:].reshape(n,3)[::stride].copy()))
            seen.add(t)
    print("Measured",c,flush=True)
    return row,history[:end].copy(),events[:count].copy(),pictures


def writer(stack,name,labels):
    handle = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
    out = csv.writer(handle,lineterminator="\n")
    fields = labels.split()
    out.writerow(fields)

    def emit(*row):
        assert len(row)==len(fields)
        out.writerow([format(v,".15g") if isinstance(v,(float,np.floating)) else v for v in row])
    return emit


def main():
    fn = solver()
    catalog = list(launches())
    assert len(catalog)==len(set(catalog))==280
    with ExitStack() as stack:
        trials = writer(stack,"trials",TRIALS)
        traces = writer(stack,"history",HISTORY)
        slips = writer(stack,"events",EVENTS)
        profiles = writer(stack,"profiles",PROFILES)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=min(2,int(os.environ.get("WORKERS","2")))))
        for i,(trial,history,events,pictures) in enumerate(pool.map(lambda c:simulate(c,fn),catalog)):
            trials(i,*trial)
            for row in history:
                values = list(row)
                for j,stop in enumerate(trial[16:19]):
                    if 0<=stop<=row[0]:
                        values[7+j] = values[13+j] = None
                traces(i,*values)
            for row in events:
                slips(i,*row)
            for tick,stride,field in sorted(pictures):
                for j,u in enumerate(field):
                    profiles(i,tick,stride,j*stride,*u)


if __name__=="__main__":
    main()
