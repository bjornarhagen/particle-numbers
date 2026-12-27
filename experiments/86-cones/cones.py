"""Refine the remote change of 83 and test finite stencil reach. Run python run.py 86."""
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from itertools import product
from math import sqrt
import os
from pathlib import Path
from typing import NamedTuple

import numpy as np

import slips
import thresholds


HERE = Path(__file__).resolve().parent
H = (1/256,1/128,1/64,1/32,1/16,1/8)
RATIOS = (.4,.8)
SHIFTS = (.375,.875)
SCAN = (3.85,3.90,3.95,4.,4.05)
GAMMA = .08
TRIALS = ("id stage iteration h ratio shift strength rise fall end energy0 charge0 half0 half "
          "work defect error max_charge late_min late_edge energy upper turns sparse margin "
          "ambiguous mismatch last_tick resolved near30 far80 outside_ac outside_bd "
          "remote120 remote240 remote_end translated")
SNAPSHOT = "id real imag margin upper"
CONES = ("id1 id2 window steps radius velocity_error dip_error dip_equal patches_equal "
         "corner_error samples1 samples2")


class Job(NamedTuple):
    stage: str
    h: float
    ratio: float
    shift: float
    strength: float
    iteration: int = 0
    rise: int = 0
    fall: int = 0


def launch(job):
    h = job.h
    x = (np.arange(round(256/h))+job.shift)*h-32
    ramp = thresholds.ramp
    sharp = .55*ramp("H",x,-7,4)+.45*ramp("H",x,7,4)
    broad = ramp("H",x,128,136)
    reference = ramp("Q",x,0,4)-ramp("Q",x,138,144)
    f = sharp-broad
    scale = reference.std()/f.std()
    speed = job.strength*(f-f.mean())*scale
    if job.shift==.375:
        original = thresholds.speed(("split",GAMMA,job.strength,0),h)
        assert np.array_equal(speed,original)
    if job.rise:
        speed += job.strength*scale*(ramp("H",x,-.7,6)-sharp)
    if job.fall:
        speed += job.strength*scale*(broad-ramp("H",x,128,48))
    return speed


def evolve(kernel,speed,job,stop):
    h,d = job.h,job.h*job.ratio
    end,early,stride = (round(t/d) for t in (stop,min(120,stop),4))
    history = np.empty((early+1+(end-early)//stride,4))
    patches = np.empty((slips.CAP,15))
    ledger = np.empty(8)
    u,v = np.empty(len(speed),complex),np.empty(len(speed),complex)
    arrays = speed,history,patches,ledger,u,v
    assert all(arr.flags.c_contiguous for arr in arrays)
    count = kernel(len(u),h,d,GAMMA,end,early,stride,slips.CAP,*(arr.ctypes.data for arr in arrays))
    if count<0 or history[-1,0]!=end:
        raise ArithmeticError(("kernel failed",count,job))
    return history,patches[:count].copy(),ledger,u,v


def snapshot(i,u,v,h):
    sparse,margin,row = thresholds.snapshot(i,u)
    # On an edge, |u(s)|² equals the linearly interpolated squared radii
    # minus s(1-s)|du|². Bound potential by its maximum on that interval.
    a = abs(u)**2
    b = np.roll(a,-1)
    delta = abs(u-np.roll(u,-1))**2
    low = np.maximum(0,np.minimum(a,b)-delta/4)
    potential = .25*np.maximum((1-low)**2,(1-np.maximum(a,b))**2)
    # Kinetic energy is convex in the velocity, so use the trapezoid rule as an upper bound.
    speed2 = abs(v)**2
    upper = delta/(2*h)+h*(potential+.25*(speed2+np.roll(speed2,-1)))
    arcs = upper.reshape(128,-1).sum(axis=1)
    energy = slips.energy(u,v,h)
    assert energy <= arcs.sum()+1e-10
    return (energy,arcs.sum(),sparse,margin),(*row," ".join(map(str,arcs)))


def regions(job,stop,patches):
    h,d = job.h,job.h*job.ratio
    t = patches[:,0]
    x = (patches[:,1]+job.shift)*h-32
    local = (x>=-12)&(x+h<=12)
    near = local&(t<=round(30/d))
    far = (x>=116)&(x+h<=140)&(t<=round(80/d))
    other = ~(near|far)
    net = patches[:,2]+patches[:,3]
    def remote(limit):
        return int(net[(~local)&(t<=round(limit/d))].sum()) if limit<=stop else None
    return (int(net[near].sum()),int(net[far].sum()),
            int(abs(patches[other,2:4]).sum()),int(abs(patches[other,4:6]).sum()),
            remote(120),remote(240),remote(stop)),near,far


def simulate(kernel,item):
    i,job = item
    h,d = job.h,job.h*job.ratio
    stop = 120 if job.stage in ("scan","bisect") else 640
    s = launch(job)
    log,patches,ledger,u,v = evolve(kernel,s,job,stop)
    stats,field = snapshot(i,u,v,h)
    energy,upper,sparse,margin = stats
    turns = int(log[-1,3])
    # Both shifts pick the same bond indices at the integer window boundaries.
    ambiguous,mismatch,last,_,events = thresholds.check_events(i,h,log,patches)
    observed,near,far = regions(job,stop,patches)
    charge0 = h*(1+.5*GAMMA*d)*abs(s.sum())
    resolved = (ambiguous==mismatch==0 and sparse==turns and margin>1e-8 and
                ledger[4]<1e-6 and abs(ledger[5]-charge0)<1e-6)
    shifted = evidence = None
    if job.stage=="control":
        # Translate only to access the existing solver's near-window magnitude detector.
        other = np.roll(s,len(s)//2)
        trace,rolled,_,_,_ = evolve(kernel,other,job,80)
        rolled[:,1] = (rolled[:,1]+len(s)//2)%len(s)
        rolled = rolled[np.lexsort((rolled[:,1],rolled[:,0]))]
        shifted = int(np.array_equal(rolled,patches[patches[:,0]<=round(80/d)]))
        evidence = {"near":(log[:round(30/d)+1,1].copy(),patches[near]),
                    "far":(trace[:,1].copy(),patches[far])}
    row = (i,job.stage,job.iteration,h,job.ratio,job.shift,job.strength,job.rise,job.fall,
           stop,.5*h*np.sum(s*s),charge0,*ledger,energy,upper,turns,sparse,margin,
           ambiguous,mismatch,last,int(resolved),*observed,shifted)
    return row,events,field,evidence


def compare(one,two,window):
    i,first,record1 = one
    j,second,record2 = two
    h = first.h
    steps = round((30 if window=="near" else 80)/(h*first.ratio))
    radius = 12+h*steps
    x = (np.arange(round(256/h))+first.shift)*h-32
    center = 0 if window=="near" else 128
    inside = abs((x-center+128)%256-128)<=radius
    dv = abs(launch(first)-launch(second))
    velocity_error = dv[inside].max()
    a,p = record1[window]
    b,q = record2[window]
    assert len(a)==len(b)==steps+1
    same = np.array_equal(p[:,:7],q[:,:7])
    error = abs(p[:,7:]-q[:,7:]).max(initial=0) if same else None
    stride = round(.25/(h*first.ratio))
    return (i,j,window,steps,radius,velocity_error,abs(a-b).max(),int(np.array_equal(a,b)),
            int(same),error,*(" ".join(map(str,s[::stride])) for s in (a,b)))


def study(batch,cones):
    # Run the most expensive meshes first within each group of independent launches.
    meshes = list(product(H,RATIOS))
    focus = batch([Job("focus",h,r,s,3.95) for h,r in meshes for s in SHIFTS])
    sweep = batch([Job("scan",h,r,.375,a) for h,r in meshes for a in SCAN if a!=3.95])
    brackets = {}
    for h,r in meshes:
        grid = h,r
        scan = [focus[Job("focus",h,r,.375,3.95)] if a==3.95 else sweep[Job("scan",h,r,.375,a)]
                for a in SCAN]
        signs = [v["remote120"]>0 for v in scan]
        if any(not v["resolved"] for v in scan) or signs[0] or not any(signs):
            print("No bracket",grid,flush=True)
            continue
        start = signs.index(True)
        brackets[grid] = SCAN[start-1],SCAN[start]
    for level in range(1,15):
        jobs = [Job("bisect",h,r,.375,(lo+hi)/2,level) for (h,r),(lo,hi) in brackets.items()]
        midpoints = batch(jobs)
        for job,data in midpoints.items():
            grid = job.h,job.ratio
            if not data["resolved"]:
                del brackets[grid]
            else:
                lo,hi = brackets[grid]
                brackets[grid] = (lo,job.strength) if data["remote120"]>0 else (job.strength,hi)
    batch([Job(label,h,r,s,a) for (h,r),ends in brackets.items()
           for s in SHIFTS for label,a in zip(("low","high"),ends)])
    controls = [Job("control",h,r,.375,a,0,n,f)
                for h,r,a,n,f in product((1/64,1/32,1/16),RATIOS,(3.85,3.95,4.05,4.55),(0,1),(0,1))]
    measurements = batch(controls)
    for job in controls:
        row = measurements[job]
        def pair(partner,window):
            second = measurements[partner]
            cones.writerow(compare((row["id"],job,row["data"]),
                                   (second["id"],partner,second["data"]),window))
        if not job.fall:
            pair(job._replace(fall=1),"near")
        if not job.rise:
            pair(job._replace(rise=1),"far")


def main():
    kernel = slips.compile_ring()
    with ExitStack() as stack:
        def table(name,header):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            writer = csv.writer(f,lineterminator="\n")
            writer.writerow(header.split())
            return writer
        trials = table("trials",TRIALS)
        patches = table("events",thresholds.EVENTS)
        fields = table("snapshot",SNAPSHOT)
        cones = table("cones",CONES)
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=int(os.environ.get("WORKERS","2"))))
        index = 0
        def batch(jobs):
            nonlocal index
            results = {}
            numbered = list(enumerate(jobs,start=index))
            for job,output in zip(jobs,pool.map(lambda item:simulate(kernel,item),numbered),strict=True):
                row,events,field,evidence = output
                assert row[0]==index
                trials.writerow(row)
                patches.writerows(events)
                fields.writerow(field)
                results[job] = dict(zip(TRIALS.split(),row,strict=True),data=evidence)
                index += 1
                if index%10==0:
                    print("Recorded",index,"of at most 384",job.stage,job.iteration,flush=True)
            return results
        study(batch,cones)
        print("Total trajectories",index,"plus 96 translated window replays",flush=True)


if __name__=="__main__":
    main()
