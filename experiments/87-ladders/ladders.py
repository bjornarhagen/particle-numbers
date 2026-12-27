"""Perturb a single carrier in larger periodic squares. Run python run.py 87."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from itertools import product
from math import isqrt, pi, sqrt
import os
from pathlib import Path

import numpy as np

import shells

HERE = Path(__file__).resolve().parent
CARRIERS = {5:(1,2),13:(2,3),45:(3,6),65:(-4,7),117:(6,9),137:(4,11)}
MAPS = [(5,45,3,0),(13,117,3,0),(5,65,2,3),(13,65,1,2)]
GRIDS = {"main":(4,1/16),"time":(4,1/32),"fine":(6,1/32)}
STRENGTHS = (.05,.2,.3)
RATIOS = (1e-6,.01,.05)
ENDS = (96,192,384)


def probes():
    for n,(a,b) in CARRIERS.items():
        r = isqrt(9*n//4)
        for x,y in product(range(-r,r+1),repeat=2):
            if 4*(x*x+y*y)<=9*n and a*y>b*x:
                yield n,x,y


PROBES = tuple(probes())
INDEX = {q:i for i,q in enumerate(PROBES)}


def transform(q,m,u,v):
    _,x,y = q
    return m,u*x-v*y,u*y+v*x


COPIES = {5:set(),13:set()}
for src,m,u,v in MAPS:
    COPIES[src].update(transform(q,m,u,v) for q in PROBES if q[0]==src)
INHERITED = COPIES[5] | COPIES[13]
assert INHERITED<=INDEX.keys()


def broadband(n):
    # Equality of the cross product and the dot product mod N means
    # the two probes differ by an integer multiple of the carrier.
    a,b = CARRIERS[n]
    choices = {}
    for q in PROBES:
        m,x,y = q
        if m==n:
            key = a*y-b*x,(a*x+b*y)%n
            value = abs(x*x+y*y-n),q
            choices[key] = min(choices.get(key,value),value)
    return sorted(q for _,q in choices.values())


BROAD = {n:broadband(n) for n in CARRIERS}


def windows(power):
    return np.array([np.sqrt(power[t-48:t+1].mean(axis=0)) for t in ENDS])


@dataclass
class Prediction:
    A: float
    grid: str
    power: np.ndarray
    gains: np.ndarray
    snapshots: dict

    def score(self,q):
        return self.gains[-1,INDEX[q]]

    def records(self):
        peak = np.sqrt(self.power.max(axis=0))
        for i,q in enumerate(PROBES):
            n,x,y = q
            a,b = CARRIERS[n]
            yield (self.A,self.grid,n,x,y,(a*x+b*y)/n,(a*y-b*x)/n,
                   int(q in COPIES[5]),int(q in COPIES[13]),int(q in BROAD[n]),
                   *self.gains[:,i],peak[i])


def scan(job):
    """First row evolves the carrier. Other rows evolve its first variation."""
    A,grid = job
    radius,dt = GRIDS[grid]
    # |j| <= radius+1.5 for any retained q+jk. Integer masking keeps
    # offsets exactly on the cutoff circle, including rotated copies.
    J = radius+1
    offsets = np.arange(-J,J+1)
    n,x,y = np.array([(1,0,0),*PROBES]).T
    a,b = np.array([(1,0),*(CARRIERS[m] for m in n[1:])]).T
    k2 = (x[:,None]+np.outer(a,offsets))**2+(y[:,None]+np.outer(b,offsets))**2
    ok = k2<=radius**2*n[:,None]
    w2 = 2+k2/n[:,None]
    w = np.sqrt(w2)
    h = np.zeros_like(w)
    p = np.zeros_like(w)
    p[0,J-1] = p[0,J+1] = A/sqrt(2)
    p[1:,J] = 1.
    shift = 2*J+offsets[None,:]-offsets[:,None]

    def linear(t):
        s = np.sin(w*t)
        return np.cos(w*t),s/w,-w*s

    outer = dt/(2-2**(1/3))
    inner = dt-2*outer
    edge = linear(outer/2)
    middle = linear((outer+inner)/2)
    stages = ((edge,outer),(middle,inner),(middle,outer))
    power = np.empty((ENDS[-1]+1,len(PROBES)))
    snapshots = {}
    for t in range(ENDS[-1]+1):
        if t:
            for _ in range(round(1/dt)):
                for (c,s,d),interval in stages:
                    h,p = c*h+s*p,c*p+d*h
                    base = h[0]
                    square = np.convolve(base,base)
                    cubic = np.convolve(base,square)
                    derivative = 3*square
                    derivative[J:-J] += 6*base
                    # Multiplication by 6b+3b² on each ladder, evaluated
                    # using direct convolution, independently of the 2D FFT.
                    kick = np.einsum("ij,jk->ik",h,derivative[shift])
                    kick[0] = 3*square[J:-J]+cubic[2*J:-2*J]
                    p -= interval*ok*kick
                c,s,d = edge
                h,p = c*h+s*p,c*p+d*h
        power[t] = (p[1:]**2+w2[1:]*h[1:]**2).sum(axis=1)
        if t in ENDS:
            snapshots[t] = (h[1:].copy(),p[1:].copy())
    assert np.isfinite(power).all()
    return Prediction(A,grid,power,windows(power),snapshots)


def strongest(prediction,choices):
    return min(choices,key=lambda q:(-prediction.score(q),q))


def selected(predictions):
    """Use only main-grid tangent gains for selecting nonlinear trials."""
    chosen = {A:set() for A in STRENGTHS}
    for A in [.2,.3]:
        prediction = predictions[A,"main"]
        best = {n:strongest(prediction,[q for q in PROBES if q[0]==n and q not in INHERITED])
                for n in CARRIERS}
        chosen[A].update(best[n] for n in (45,65,117,137))
        n,x,y = best[65]
        others = [q for q in PROBES if q[0]==65 and q!=best[65] and q not in INHERITED]
        control = min(others,key=lambda q:(abs(q[1]**2+q[2]**2-x*x-y*y),prediction.score(q),q))
        chosen[A].add(control)
        if A==.2:
            chosen[.05].add(best[65])
            for src,m,u,v in MAPS:
                chosen[A].add(best[src])
                chosen[A].add(transform(best[src],m,u,v))
        else:
            chosen[A].add(strongest(prediction,PROBES))
    return chosen


def jobs(predictions):
    chosen = selected(predictions)
    broad = {.05:[65,137],.2:list(CARRIERS),.3:[65]}
    for A in STRENGTHS:
        for grid in GRIDS:
            cases = sorted(chosen[A])
            if grid=="time":
                cases = [strongest(predictions[A,"main"],cases)]
            else:
                boxes = sorted({q[0] for q in cases} | set(broad[A]))
                for n in boxes:
                    yield A,grid,n,"zero",0,0,0.
                for n,ratio in product(broad[A],RATIOS):
                    yield A,grid,n,"broad",0,0,ratio
            for (n,x,y),ratio in product(cases,RATIOS):
                yield A,grid,n,"single",x,y,ratio


def simulate(job,predictions):
    index,(A,grid,n,kind,x,y,ratio) = job
    eps = A*ratio
    prediction = predictions[A,grid]
    radius,dt = GRIDS[grid]
    cut2 = radius**2*n
    side,i,j,inverse,step = shells.propagator(n,cut2,dt)
    a,b = CARRIERS[n]
    w2 = 2+(i*i+j*j)/n
    weights = np.where(j==0,1,2)
    cross = a*j-b*i
    dot = a*i+b*j
    transverse = cross!=0
    positions = {q:k for k,q in enumerate(zip(i,j))}
    h = np.zeros(len(i),complex)
    p = np.zeros_like(h)
    p[positions[a,b]] = A/sqrt(2)
    active = np.zeros(len(h),bool)
    if kind=="single":
        members = [(n,x,y)]
        phases = np.zeros(1)
        # Membership of Z k + Z q using the determinant of the two vectors.
        det = a*y-b*x
        forbidden = (cross%det!=0) | ((i*y-j*x)%det!=0)
    elif kind=="broad":
        members = BROAD[n]
        phases = np.random.default_rng(87).uniform(0,2*pi,len(members))
        forbidden = np.zeros(len(h),bool)
    else:
        members = []
        phases = []
        forbidden = transverse | (dot%n!=0)

    predicted = {t:(np.zeros_like(h),np.zeros_like(h)) for t in ENDS}
    # The real FFT retains both signs on its horizontal axis. Elsewhere a
    # negative vertical wavenumber is accounted for by the conjugate.
    for q,phase in zip(members,phases,strict=True):
        r = INDEX[q]
        scale = eps*np.exp(1j*phase)/sqrt(2*len(members))
        for ell in range(-radius-1,radius+2):
            u,v = q[1]+ell*a,q[2]+ell*b
            if u*u+v*v>cut2:
                continue
            for sign in (1,-1):
                if sign*v<0:
                    continue
                pos = positions[sign*u,sign*v]
                assert transverse[pos] and not active[pos]
                active[pos] = True
                value = scale if sign==1 else scale.conjugate()
                if ell==0:
                    p[pos] = value
                for t,(zh,zp) in prediction.snapshots.items():
                    hh,pp = predicted[t]
                    hh[pos] = value*zh[r,ell+radius+1]
                    pp[pos] = value*zp[r,ell+radius+1]
    other = transverse & ~active
    expected = np.zeros(ENDS[-1]+1)
    if members:
        expected = eps**2*prediction.power[:,[INDEX[q] for q in members]].mean(axis=1)
    start = (A*A+eps*eps)/2
    assert abs(.5*np.sum(weights*abs(p)**2)-start)<1e-13
    errors,dots,records = [],[],[]
    for t in range(ENDS[-1]+1):
        if t:
            for _ in range(round(1/dt)):
                h,p = step(h,p)
        z = inverse(h)
        power = weights*(abs(p)**2+w2*abs(h)**2)
        # Mean energy is 1/2 of the quadratic norm plus the cubic and quartic potential.
        energy = .5*np.sum(power)+np.mean(z*z*z*(1+z/4))
        signal = np.sum(power[transverse])
        records.append((index,t,energy,signal,expected[t],np.sum(power[other]),
                        np.sum(power[forbidden]),1+z.min()))
        if t in predicted:
            hh,pp = predicted[t]
            value = np.sum(weights*(abs(pp)**2+w2*abs(hh)**2))
            assert abs(value-expected[t])<1e-10*max(value,eps**2,1e-40)
            dots.append(np.sum(weights*(pp.conj()*p+w2*hh.conj()*h)).real)
            error = weights*(abs(p-pp)**2+w2*abs(h-hh)**2)
            errors.append(np.sum(error[transverse]))
    timeseries = np.asarray(records)
    assert np.isfinite(timeseries).all()
    scale = eps if eps else A
    row = (index,n,A,grid,kind,x,y,len(members),ratio,side,radius,dt,
           max(abs(timeseries[:,2]/start-1)),*windows(timeseries[:,3])/scale,
           *windows(expected)/scale,*dots,*errors)
    return row,records


def main():
    workers = int(os.environ.get("WORKERS","2"))
    results = {}
    with (HERE/"perturbations.csv").open("w",newline="") as f, \
         ThreadPoolExecutor(max_workers=workers) as pool:
        table = shells.writer(f,"A grid N qx qy alpha beta from5 from13 broad g96 g192 g384 peak")
        for pred in pool.map(scan,product(STRENGTHS,GRIDS)):
            results[pred.A,pred.grid] = pred
            table.writerows(pred.records())
            print(f"87  reduced scan {pred.A:g} {pred.grid}",flush=True)
    cases = list(jobs(results))
    with (HERE/"trials.csv").open("w",newline="") as a, \
         (HERE/"traces.csv").open("w",newline="") as b, \
         ThreadPoolExecutor(max_workers=workers) as pool:
        trials = shells.writer(a,"id N A grid kind qx qy count ratio side radius dt drift "
                               "g96 g192 g384 pred96 pred192 pred384 dot96 dot192 dot384 "
                               "error2_96 error2_192 error2_384")
        traces = shells.writer(b,"id t energy transverse2 predicted2 additional2 forbidden2 min_u")
        for trial,rows in pool.map(lambda j:simulate(j,results),enumerate(cases)):
            trials.writerow(trial)
            traces.writerows(rows)
            print(f"87  full square {trial[0]+1}/{len(cases)}",flush=True)


if __name__=="__main__":
    main()
