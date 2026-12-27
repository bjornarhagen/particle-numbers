"""Match every pair of launch readings, evolve subsets first, then test the full sets."""
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
from functools import lru_cache
from itertools import combinations, islice, product
from math import factorial, pi, sqrt
import os
from pathlib import Path
from typing import NamedTuple

import numpy as np

import slips


HERE = Path(__file__).resolve().parent
MASKS = {8:((0,1,2,5),(0,1,3,4)),
         12:((0,1,4,6),(0,1,3,7)),
         13:((0,1,3,9),(0,2,5,6))}
PULSES = {"cubic":(2,.25),"septic":(4,.25),"sharp":(3,.125),"even":(3,.5)}
MESHES = {"base":(1/8,.1),"fine":(1/16,.05),"finer":(1/32,.025),
          "time":(1/16,.025),"mirror":(1/16,.05)}
MAIN = ("base","fine","finer")
STRENGTHS = (.4,.7,1.,1.3,1.6,1.9,2.2,2.6)
TRIALS = ("id group n width pulse gamma strength mesh h dt mark mask mean gain curvature "
          "energy0 charge0 half0 half work defect error max_charge late_edge "
          "turns320 turns_end angle sparse margin last_tick bad mismatch resolved")
CHANGES = "id values"
FORECASTS = ("group mesh mark k2 k3 early2 early3 b0 b1 b2 b3 pair triple resolved")
SNAPSHOT = "id phase"


class Condition(NamedTuple):
    group: int
    n: int
    width: int
    pulse: str
    gamma: float
    strength: float


def settings():
    for i,params in enumerate(product(MASKS,(8,16),PULSES,(.06,.16),STRENGTHS)):
        yield Condition(i,*params)


def canonical(n,marks):
    """Reuse integer translations. A reflection can change the winding."""
    return min((tuple(sorted((i-j)%n for i in marks)) for j in marks),default=())


@lru_cache(None)
def proper(n):
    return sorted({canonical(n,t) for m in MASKS[n] for k in range(4) for t in combinations(m,k)},
                  key=lambda t:(len(t),t))


def offsets(n,marks):
    return tuple(sum((i+d)%n in marks for i in marks) for d in range(n))


def geometry():
    for n,(a,b) in MASKS.items():
        assert offsets(n,a)==offsets(n,b)
        assert canonical(n,a) not in (canonical(n,b),canonical(n,tuple(-x for x in b)))
        def triples(mask):
            return [sum((i+d)%n in mask and (i+e)%n in mask for i in mask)
                    for d,e in product(range(n),repeat=2)]
        different = sum(x!=y for x,y in zip(triples(a),triples(b)))
        assert different>0
        classes = defaultdict(list)
        for marks in combinations(range(n),4):
            order = min(canonical(n,marks),canonical(n,tuple(-x for x in marks)))
            classes[offsets(n,marks)].append(order)
        count = sum(len(v) for v in classes.values() if len(set(v))>1)
        print(n,"slots,",count,"masks with nontrivial partners,",different,"different triples",flush=True)
    assert {2*x%13 for x in MASKS[13][0]}==set(MASKS[13][1])
    for n,k in ((13,4),(21,5)):
        count = sum(offsets(n,m)[1:]==(1,)*(n-1) for m in combinations(range(n),k))
        assert count
        print(n,"slots,",k,"marks,",count,"perfect lists",flush=True)


@lru_cache(None)
def profile(n,width,kind,mesh):
    h,_ = MESHES[mesh]
    r,alpha = PULSES[kind]
    z = (np.arange(round(width/h))+.375)*h/width
    if mesh=="mirror":
        z = 1-z
    t = np.where(z<=alpha,z/alpha,(1-z)/(1-alpha))
    if r==2:
        p = t*t*(3-2*t)
    elif r==3:
        p = t**3*(10+t*(-15+6*t))
    else:
        p = t**4*(35+t*(-84+t*(70-20*t)))
    mu = 4*p.mean()/n
    sigma = sqrt(4*np.mean(p*p)/n-mu**2)
    # Integrate the square of the second derivative of a unit-height pulse.
    coefficient = factorial(2*r-1)/factorial(r-1)**2
    m = 2*r-4
    integral = (coefficient*(r-1))**2*factorial(m)**2/(factorial(2*m+1)*(2*m+3))
    curvature = sqrt(integral*(alpha**-3+(1-alpha)**-3))/width**2
    return p,mu,sigma,curvature


def launch(condition,mesh,marks):
    n = condition.n
    p,mu,sigma,curvature = profile(n,condition.width,condition.pulse,mesh)
    gain = condition.strength/sigma
    tiles = np.zeros((n,len(p)))
    for i in marks:
        tiles[n-1-i if mesh=="mirror" else i] = p
    return gain*(tiles.ravel()-mu),mu,gain,curvature


def same_shadow(condition,mesh):
    a,b = [launch(condition,mesh,marks)[0] for marks in MASKS[condition.n]]
    assert np.array_equal(np.sort(a),np.sort(b)) and not np.array_equal(a,b)
    x,y = abs(np.fft.rfft(a))**2,abs(np.fft.rfft(b))**2
    assert np.max(abs(x-y))<1e-11*x.max()


def cutoff(n,width,h,marks,order):
    def reach(group):
        gaps = np.diff([*group,group[0]+n])
        return (n-max(gaps)-1)*width
    length = min(reach(t) for t in combinations(marks,order+1))
    return int((round(length/h)-2)//2)


def forecast(condition,mesh,mark,points,answers):
    """Compute from smaller launches only, including repeated translates in each sum."""
    n = condition.n
    h,d = MESHES[mesh]
    k2,k3 = [cutoff(n,condition.width,h,points,k) for k in (2,3)]
    subsets = [[answers[canonical(n,t)] for t in combinations(points,j)] for j in range(4)]
    def total(j,tick):
        return sum(w[tick] for w,_ in subsets[j])
    def estimate(order,tick):
        b0,b1,b2 = (total(j,tick) for j in range(3))
        return b2-2*b1+3*b0 if order==2 else total(3,tick)-b2+b1-b0
    final = round(320/d)
    b = [total(j,final) for j in range(4)]
    valid = all(ok for group in subsets for _,ok in group)
    return (condition.group,mesh,mark,k2,k3,estimate(2,k2),estimate(3,k3),*b,
            estimate(2,final),estimate(3,final),int(valid))


def changes(patches,history):
    """Positive and negative counts per time step, for both diagonals."""
    ticks,inverse = np.unique(patches[:,0].astype(int),return_inverse=True)
    bins = []
    for pair in (patches[:,2:4],patches[:,4:6]):
        for sign in (1,-1):
            bins.append(np.bincount(inverse,weights=(pair==sign).sum(axis=1)).astype(int))
    counts = np.column_stack((ticks,*bins))
    turn = np.zeros(int(history[-1,0])+1,dtype=int)
    mismatch = 0
    for column in (3,1):
        turn.fill(0)
        turn[ticks] = counts[:,column]-counts[:,column+1]
        np.cumsum(turn,out=turn)
        error = abs(history[:,3]-turn[history[:,0].astype(int)]).max()
        mismatch = max(mismatch,int(error))
    return turn,mismatch," ".join(map(str,counts.ravel()))


def sparse(n,u):
    arcs = u.reshape(8*n,-1)
    z = arcs[:,0]
    edges = z.conj()*np.roll(z,-1)
    margin = min(edges.real.min(),(z.conj()[:,None]*arcs).real.min())
    phases = np.rint(1e8*np.angle(z)).astype(int)
    return round(np.angle(edges).sum()/(2*pi)),margin," ".join(map(str,phases))


def simulate(kernel,job):
    index,condition,mesh,mark,points = job
    speed,mean,gain,curvature = launch(condition,mesh,points)
    h,d = MESHES[mesh]
    gamma = condition.gamma
    full = len(points)==4
    end,early,stride = (round(t/d) for t in (640 if full else 320,120,4))
    history = np.empty((early+1+(end-early)//stride,4))
    patches = np.empty((slips.CAP,15))
    metrics = np.empty(8)
    u,v = np.empty(len(speed),complex),np.empty(len(speed),complex)
    arrays = speed,history,patches,metrics,u,v
    assert all(arr.flags.c_contiguous for arr in arrays)
    count = kernel(len(u),h,d,gamma,end,early,stride,slips.CAP,*(a.ctypes.data for a in arrays))
    if count<0 or history[-1,0]!=end:
        raise ArithmeticError(("solver or recording failure",job))
    patches = patches[:count]
    turn,mismatch,packed = changes(patches,history)
    angle = round(np.angle(u.conj()*np.roll(u,-1)).sum()/(2*pi))
    coarse = margin = phases = None
    if full:
        coarse,margin,phases = sparse(condition.n,u)
    energy = .5*h*np.sum(speed**2)
    charge = (1+.5*d*gamma)*h*abs(speed.sum())
    bad = int(patches[:,6].sum())
    last = int(patches[:,0].max(initial=0))
    resolved = (mismatch==bad==0 and angle==history[-1,3] and metrics[4]<1e-6
                and metrics[5]-charge<1e-6)
    mask = sum(1<<i for i in points)
    at320 = np.searchsorted(history[:,0],round(320/d))
    assert history[at320,0]==round(320/d)
    row = (index,*condition,mesh,h,d,mark,mask,mean,gain,curvature,energy,charge,
           *metrics[:6],metrics[7],int(history[at320,3]),
           int(history[-1,3]),angle,coarse,margin,last,bad,mismatch,int(resolved))
    return row,packed,phases,(turn,resolved)


def main():
    geometry()
    cases = list(settings())
    for case,mesh in product(cases,MESHES):
        same_shadow(case,mesh)
    kernel = slips.compile_ring()
    with ExitStack() as stack:
        def writer(name,columns):
            f = stack.enter_context((HERE/(name+".csv")).open("w",newline=""))
            w = csv.writer(f,lineterminator="\n")
            w.writerow(columns.split())
            return w,f
        trials,_ = writer("trials",TRIALS)
        events,_ = writer("changes",CHANGES)
        predictions,forecast_file = writer("forecasts",FORECASTS)
        snapshots,_ = writer("snapshot",SNAPSHOT)
        workers = max(1,min(2,int(os.environ.get("WORKERS","2"))))
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        index = 0
        def run(jobs):
            nonlocal index
            results = {}
            numbered = [(index+j,*item) for j,item in enumerate(jobs)]
            for job,result in zip(numbered,pool.map(lambda z:simulate(kernel,z),numbered),strict=True):
                row,packed,phases,evidence = result
                assert len(row)==len(TRIALS.split()) and row[0]==index
                trials.writerow(row)
                events.writerow((index,packed))
                if phases is not None:
                    snapshots.writerow((index,phases))
                else:
                    results[job[-1]] = evidence
                index += 1
            return results
        for j,(case,mesh) in enumerate(product(cases,MAIN),1):
            answers = run([(case,mesh,"subset",s) for s in proper(case.n)])
            for mark,points in zip("AB",MASKS[case.n]):
                predictions.writerow(forecast(case,mesh,mark,points,answers))
            if j%24==0:
                print("Forecasts",j,"of",len(cases)*len(MAIN),flush=True)
        forecast_file.flush()
        print("Completed all subset forecasts after",index,"launches",flush=True)
        full = ((case,mesh,mark,s) for case,mesh in product(cases,MESHES)
                for mark,s in zip("AB",MASKS[case.n]))
        while jobs:=list(islice(full,60)):
            run(jobs)
            print("Recorded",index,"launches",flush=True)


if __name__=="__main__":
    main()
