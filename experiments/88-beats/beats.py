"""Read the two centers and their neighboring fields at common times. Run python run.py 88."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from dataclasses import dataclass
from math import asin, pi
import os
from pathlib import Path

import numpy as np

import coupling
import profiles
import tails


HERE = Path(__file__).resolve().parent
LEFT = .984
TARGETS = (97,91,101,95,109,115,113,119)
EXTEND = (97,91,109,115)
TRIALS = ("id kind h dt end code target wl wr distance offset sign left_id right_id "
          "period turns limit minimum minstep maxstep")
HISTORY = ("id time ql qr sinkl sinkr transfer work defect flux energy half mid "
           "lpeak lcenter rpeak rcenter lre lim rre rim")
RETURNS = ("id sample k time left0 left1 right0 right1 beat transfer "
           "start_power power overlap distance")
BEATS = ("id sample j resolved crossings time left tick l0 l1 b0 b1 "
         "best nearest requested_miss requested_distance")


@dataclass(frozen=True)
class Case:
    kind: str
    h: float
    code: int
    distance: int = 24
    offset: int = 0
    sign: int = 1

    @property
    def dt(self):
        return self.h*.4

    @property
    def end(self):
        if self.h != .25 and (self.code in EXTEND or self.kind == "left"):
            return 6720
        return 960

    @property
    def wr(self):
        if self.code in TARGETS:
            return LEFT*(1-1/self.code)
        return {0:.974,-1:.975,None:0.}[self.code]

    @property
    def target(self):
        return round(LEFT/(LEFT-self.wr)) if self.wr else 0


def cases():
    for h in (.5,1/3,.25):
        codes = (97,91) if h == .25 else (*TARGETS,0,-1)
        yield Case("left", h, None)
        for code in codes:
            yield Case("right", h, code)
            for distance in (24,20):
                yield Case("pair", h, code, distance)
            if code in (97,91):
                for offset in ((1,) if h == .25 else (1,-1)):
                    yield Case("pair", h, code, offset=offset)
                yield Case("pair", h, code, sign=-1)


class Probe:
    """Precompute local cell indices and the two parts of the complex overlap."""
    def __init__(self, x, z, h, where, initial):
        i, j = np.nonzero(x*x+(z-where)**2 <= 144)
        self.cell = i,j
        self.base = round((where+80)/h)-1
        self.vol = 2*pi*h*h*x[i,0]
        self.template = self.vol*(initial[1,i,j]-1j*initial[2,i,j])

    def __call__(self, cur):
        j = self.base
        z = .5*(cur[1,0,j]+cur[1,0,j+1]+1j*(cur[2,0,j]+cur[2,0,j+1]))
        a = cur[1][self.cell]
        b = cur[2][self.cell]
        overlap = np.sum(self.template*(a+1j*b))
        power = np.sum(self.vol*(a*a+b*b))
        return z,overlap,power


def simulate(case, prepared, step):
    h,dt = case.h,case.dt
    wl = LEFT if case.kind != "right" else 0.
    wr = case.sign*case.wr
    inputs = case.kind,h,dt,48,80,case.distance,wl,wr,case.offset
    cur,old,damping,rho,z = tails.start(inputs,prepared,step)
    probes = [Probe(rho,z,h,side*case.distance,cur) if rate else None
              for side,rate in ((-1,wl),(1,wr))]
    vol = 2*pi*h*h*rho
    mid = z.size//2
    interior = [np.s_[:round(32/h),a:b] for a,b in ((round(24/h),mid),(mid,z.size-round(24/h)))]
    stride = 1 if h == .25 else round(1.2/dt)
    sample = dt*stride
    times = np.linspace(0,case.end,round(case.end/sample)+1)
    signal = np.zeros((len(times),2,3),complex)
    history = []
    ledger = np.zeros(6)
    transfer = np.empty_like(times)
    limit = case.end
    for j,t in enumerate(times):
        if j:
            cur,old = step(h,dt,stride,cur,old,damping,ledger)
        transfer[j] = ledger[2]
        for col,probe in enumerate(probes):
            if probe is not None:
                signal[j,col] = probe(cur)
        if j % round(24/sample):
            continue
        energy = np.zeros(2)
        step(h,dt,0,cur,old,damping,energy)
        density = (old[1]*cur[2]-old[2]*cur[1])*(vol/dt)
        power = cur[1]**2+cur[2]**2
        middle = power[:,mid-1:mid+1].max()
        shape = []
        for side,region in enumerate(interior):
            p = power[region]
            m = p.max()
            weight = p*p*vol[region[0]]
            center = np.sum(weight*z[:,region[1]])/weight.sum() if weight.any() else 0.
            shape.extend((m,center))
            if probes[side] and (m <= .04 or (2*side-1)*center < 10):
                limit = min(limit,t-sample)
        if wl and wr and middle >= .01*min(shape[::2]):
            limit = min(limit,t-sample)
        history.append((t,density[:,:mid].sum(),density[:,mid:].sum(),*ledger,*energy,
                        middle,*shape,*signal[j,:,0].copy().view(float)))
    readings = np.array(history)
    assert np.isfinite(signal).all() and np.isfinite(readings).all()
    print("Measured",case,flush=True)
    return signal,transfer,readings,limit


def phase(signal,sign,mask,sample,limit):
    center = signal[:,:,0]
    theta = np.unwrap(np.angle(center),axis=0)
    advance = (theta-theta[0])*np.array([1,sign])
    increments = np.diff(advance[:,mask],axis=0)
    amplitude = abs(center[:,mask])
    invalid = (amplitude <= .05).any(axis=1)
    invalid[1:] |= ((increments <= 0) | (increments >= .9*pi)).any(axis=1)
    if invalid.any():
        limit = min(limit,(np.argmax(invalid)-1)*sample)
    return advance.T/(2*pi), (limit,amplitude.min(),increments.min(),increments.max())


def lerp(a,i,x):
    return a[i]+(a[i+1]-a[i])*x


def synchronized(case,signal,transfer,sample,turns,limit):
    """At an integer left turn, interpolate everything at that same instant."""
    left,right = turns[:,:round(limit/sample)+1]
    times = np.arange(len(left))*sample
    k = np.arange(1,int(left[-1])+1)
    i = np.searchsorted(left,k)-1
    frac = (k-left[i])/(left[i+1]-left[i])
    t = (i+frac)*sample
    beat = k-lerp(right,i,frac)
    power = signal[:,:,2].real.sum(axis=1)
    norm = lerp(power,i,frac)
    overlap = np.zeros_like(t)
    for col,sign in enumerate((1,case.sign)):
        slow = signal[:len(times),col,1]*np.exp(-1j*sign*times)
        overlap += (lerp(slow,i,frac)*np.exp(1j*sign*t)).real
    distance = np.sqrt(np.maximum(0,(power[0]+norm-2*overlap)/power[0]))
    moved = lerp(transfer,i,frac)
    return zip(k,t,left[i],left[i+1],right[i],right[i+1],beat,moved,
               np.full_like(t,power[0]),norm,overlap,distance,strict=True)


def crossings(case,sample,turns,limit,at_turn):
    left,right = turns[:,:round(limit/sample)+1]
    beat = left-right
    k = np.arange(1,len(at_turn)+1)
    for j in range(1,9 if case.end > 960 else 2):
        goal = case.target*j
        hits = np.flatnonzero((beat[:-1] < j) & (beat[1:] >= j))
        miss = distance = nearest = best = None
        if goal <= len(at_turn):
            miss = at_turn[goal-1][6]-j
            distance = at_turn[goal-1][-1]
        if not len(hits):
            yield j,0,0,*(None,)*9,miss,distance
            continue
        i = hits[0]
        f = (j-beat[i])/(beat[i+1]-beat[i])
        t = (i+f)*sample
        turns_at_hit = lerp(left,i,f)
        nearest = round(turns_at_hit)
        if j == 1:
            choices = k[(k >= .75*goal) & (k <= 1.25*goal)]
            if len(choices) and choices[-1] == int(1.25*goal):
                best = min(choices, key=lambda a:abs(at_turn[a-1][6]-1))
        yield (j,1,len(hits),t,turns_at_hit,i,left[i],left[i+1],beat[i],beat[i+1],
               best,nearest,miss,distance)


def writer(stack,name,fields):
    f = stack.enter_context((HERE/(name+".csv")).open("w", newline=""))
    out = csv.writer(f,lineterminator="\n")
    schema = fields.split()
    out.writerow(schema)

    def emit(*values):
        assert len(values) == len(schema)
        out.writerow([f"{a:.14g}" if isinstance(a,(float,np.floating)) else a for a in values])
    return emit


def save(stack,catalog,results):
    trials = writer(stack,"trials",TRIALS)
    history = writer(stack,"history",HISTORY)
    records = writer(stack,"returns",RETURNS)
    beats = writer(stack,"beats",BEATS)
    combined = [Case("matched",c.h,c.code) for c in catalog if c.kind == "right"]
    for index,case in enumerate([*catalog,*combined]):
        a = b = None
        if case.kind == "matched":
            a = catalog.index(Case("left",case.h,None))
            b = catalog.index(Case("right",case.h,case.code))
            source = results[a]
            other = results[b]
            signal = source[0][:len(other[0])]+other[0]
            transfer = source[1][:len(other[1])]+other[1]
            cutoff = min(source[3],other[3])
        else:
            signal,transfer,data,cutoff = results[index]
            for row in data:
                history(index,*row)
        pair = case.kind in ("pair","matched")
        wl = LEFT if case.kind != "right" else 0.
        ol,orr = (2*asin(w*case.dt/2)/case.dt for w in (wl,case.wr))
        mask = [bool(wl),bool(case.wr)]
        for sample in ((1.2,.1) if case.h == .25 else (1.2,)):
            step = round(sample/.1) if case.h == .25 else 1
            values = signal[::step]
            turns,stats = phase(values,case.sign,mask,sample,cutoff)
            if sample == 1.2:
                trials(index,case.kind,case.h,case.dt,case.end,case.code,case.target,wl,case.wr,
                       case.distance,case.offset,case.sign,a,b,2*pi/(ol-orr) if pair else None,
                       ol/(ol-orr) if pair else None,*stats)
            if not pair:
                continue
            rows = list(synchronized(case,values,transfer[::step],sample,turns,stats[0]))
            for row in rows:
                records(index,sample,*row)
            for row in crossings(case,sample,turns,stats[0],rows):
                beats(index,sample,*row)


def main():
    step = coupling.compile_solver()
    coupling.control(step)
    catalog = list(cases())
    assert len(catalog) == 85
    frequencies = {LEFT} | {c.wr for c in catalog if c.wr}
    prepared = {}
    for w in sorted(frequencies):
        prepared[w] = profiles.at_frequency(w,h=.0625,width=128)
        prepared[-w] = prepared[w]
    with ThreadPoolExecutor(max_workers=min(2,int(os.environ.get("WORKERS","2")))) as pool:
        results = list(pool.map(lambda c:simulate(c,prepared,step),catalog))
    with ExitStack() as stack:
        save(stack,catalog,results)


if __name__ == "__main__":
    main()
