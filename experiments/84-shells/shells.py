"""Deterministic Fourier shells. Generate the four tables with python run.py 84."""
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import product
from math import isqrt, pi, sqrt
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PRIMES = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,
          73,79,83,89,97,101,103,107,109,113,127,131,137,139,149,151,157}
FULL = (5,9,13,17,25,29,37,41,45,53,61,65,73,85,89,97,101,109,113,
        117,125,137,145,149,153,157)
TIMES = np.arange(97)/4


def counts():
    integers = range(-12,13)
    ring = Counter(a*a for a in integers)
    square = Counter(a*a+b*b for a,b in product(integers,repeat=2))
    cube = Counter(a*a+b*b+c*c for a,b,c in product(integers,repeat=3))
    rect = Counter(a*a+2*b*b for a,b in product(integers,repeat=2))
    for n in range(1,161):
        yield n,int(n in PRIMES),ring[n],square[n],cube[n],rect[n]


def jobs():
    cases = [(n,n,"full") for n in FULL]
    cases += [(n,65,"full") for n in (5,13,17,45,117,137,153)]
    cases += [(n,n,"random") for n in (5,13,65,137)]
    cases += [(65,65,"copy5"),(65,65,"copy13")]
    refine = [(n,n,"full") for n in (5,13,45,65,137,153)] + cases[-4:]
    for grid,selection in (("main",cases),("time",refine),("fine",refine)):
        for case,A in product(selection,(.003,.20)):
            yield *case,A,grid


def launch(n,kind):
    # Positive representatives and their conjugates define a real field.
    src,u,v = {"copy5":(5,2,3),"copy13":(13,1,2)}.get(kind,(n,1,0))
    points = [(a,b) for a in range(13) for b in range(-12,13)
              if a*a+b*b==src and (a>0 or b>0)]
    rng = np.random.Generator(np.random.PCG64(84))
    f = {}
    for a,b in points:
        x,y = a*u-b*v,a*v+b*u
        assert x*x+y*y==n
        phase = rng.uniform(0,2*pi) if kind=="random" else 0.
        f[x,y] = np.exp(1j*phase)/sqrt(2*len(points))
        f[-x,-y] = f[x,y].conjugate()
    return f


def second_order(f,D,omega):
    # Direct sum of pairs. No use of the spatial FFT or numerical time step.
    source = defaultdict(complex)
    for (a,b),c in f.items():
        for (d,e),g in f.items():
            source[a+d,b+e] += c*g
    assert not source.keys() & f.keys()
    keys = sorted(source)
    F = np.array([source[q] for q in keys])
    nu2 = np.array([2+(a*a+b*b)/D for a,b in keys])
    free = np.cos(TIMES[:,None]*np.sqrt(nu2))
    twice = np.cos(TIMES[:,None]*(2*omega))
    H = -3*F/(2*omega**2)*((1-free)/nu2-(twice-free)/(nu2-4*omega**2))
    return keys,F,H


def mesh(cut2):
    # Choose a fast even transform size strictly above the cubic alias bound.
    side = min(2**i * 3**j * 5**k for i in range(1,10) for j in range(6)
               for k in range(4) if 2**i * 3**j * 5**k > 4*sqrt(cut2))
    x = np.arange(side)
    x = np.where(2*x>side,x-side,x)
    y = np.arange(side//2+1)
    ii,jj = np.nonzero(x[:,None]**2 + y**2 <= cut2)
    return side,x[ii],y[jj]


def propagator(D,cut2,dt):
    """Pack the retained half-disk. Use the whole square only for products."""
    side,x,y = mesh(cut2)
    w2 = 2+(x*x+y*y)/D
    w = np.sqrt(w2)
    work = np.zeros((side,side//2+1),dtype=complex)

    def inverse(h):
        work[x,y] = h
        return np.fft.irfft2(work,norm="forward")

    def linear(t):
        s = np.sin(w*t)
        return np.cos(w*t),s/w,-w*s

    # Symmetric triple composition of linear half-step / kick / linear half-step.
    a = dt/(2-2**(1/3))
    b = dt-2*a
    outer = linear(a/2)
    inner = linear((a+b)/2)
    stages = ((outer,a),(inner,b),(inner,a))

    def step(h,p):
        for (c,s,d),interval in stages:
            h,p = c*h+s*p,c*p+d*h
            z = inverse(h)
            force = np.fft.rfft2(z*z*(3+z),norm="forward")
            p -= interval*force[x,y]
        c,s,d = outer
        return c*h+s*p,c*p+d*h

    return side,x,y,inverse,step


def run(job):
    index,(n,D,kind,A,grid) = job
    dt = 1/16 if grid=="main" else 1/32
    cut2 = (36 if grid=="fine" else 16)*max(D,n)
    side,x,y,inverse,step = propagator(D,cut2,dt)
    f = launch(n,kind)
    omega = sqrt(2+n/D)
    keys,F,H = second_order(f,D,omega)
    coords = {(a,b):i for i,(a,b) in enumerate(zip(x,y))}
    weights = np.where(y==0,1,2)
    k2 = x*x+y*y
    p = np.array([A*f.get(q,0j) for q in coords])
    h = np.zeros_like(p)
    outside = (p==0) & (k2!=0)
    low = outside & (4*k2<=n)

    # Signed q can be outside the stored half-disk. Reconstruct by conjugation.
    ids = np.array([coords[a,b] if b>=0 else coords[-a,-b] for a,b in keys])
    conjugate = np.array([b<0 for a,b in keys])
    nonzero = np.array([q!=(0,0) for q in keys])
    small = np.array([0<4*(a*a+b*b)<=n for a,b in keys])
    other = outside.copy()
    other[ids] = False
    measured = np.empty_like(H)
    traces = []
    for t_index,t in enumerate(TIMES):
        if t_index:
            for _ in range(round(.25/dt)):
                h,p = step(h,p)
        z = inverse(h)
        energy = .5*np.sum(weights*(np.abs(p)**2+k2/D*np.abs(h)**2))
        energy += .25*np.mean((z*(2+z))**2)
        h2 = h/A**2
        values = h2[ids]
        measured[t_index] = np.where(conjugate,values.conj(),values)
        power = weights*np.abs(h2)**2
        off2 = np.sum(power[outside])
        low2 = np.sum(power[low])
        extra2 = np.sum(power[other])
        expected2 = np.sum(np.abs(H[t_index,nonzero])**2)
        err2 = extra2+np.sum(np.abs(measured[t_index,nonzero]-H[t_index,nonzero])**2)
        traces.append((index,t,energy,z[0,0]/A**2,h2[coords[0,0]].real,
                       off2,low2,extra2,expected2,err2))
    timeseries = np.asarray(traces)
    off,band,extra,pred,err = timeseries[:,5:].sum(axis=0)
    drift = np.max(np.abs(timeseries[:,2]/(.5*A*A)-1))
    expected_band = np.sum(np.abs(H[:,small])**2)
    trial = (index,n,D,kind,len(f),A,omega,grid,dt,side,cut2,drift,
             sqrt(off/len(TIMES)),sqrt(pred/len(TIMES)),sqrt(err/pred),
             band/off,expected_band/pred,extra/off)
    records = []
    for (a,b),q,h_actual,h_pred in zip(keys,F,measured.T,H.T,strict=True):
        records.append((index,a,b,q.real,q.imag,np.sum(np.abs(h_actual)**2),
                        np.sum(np.abs(h_actual-h_pred)**2),
                        *(v for j in [4,32,96] for v in (h_actual[j].real,h_actual[j].imag))))
    return trial,traces,records


def writer(file,header):
    w = csv.writer(file,lineterminator="\n")
    w.writerow(header.split())
    return w


def main():
    with (HERE/"lattice.csv").open("w",newline="") as f:
        writer(f,"shell prime ring square cube rectangle").writerows(counts())
    with (HERE/"trials.csv").open("w",newline="") as a, \
         (HERE/"traces.csv").open("w",newline="") as b, \
         (HERE/"channels.csv").open("w",newline="") as c, \
         ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))) as pool:
        trials = writer(a,"id shell D launch r A omega grid dt side cut2 drift "
                           "rms predicted error B expected_B extra")
        traces = writer(b,"id time energy origin mean off2 low2 extra2 predicted2 error2")
        channels = writer(c,"id a b F_re F_im observed2 error2 re1 im1 re8 im8 re24 im24")
        cases = list(jobs())
        for trial,signal,records in pool.map(run,enumerate(cases)):
            trials.writerow(trial)
            traces.writerows(signal)
            channels.writerows(records)
            print(f"84  {trial[0]+1}/{len(cases)}",flush=True)


if __name__=="__main__":
    main()
