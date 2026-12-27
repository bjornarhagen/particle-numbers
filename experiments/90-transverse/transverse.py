"""Test transverse wave growth and return. Use python run.py 90."""
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import product
from math import pi, sqrt
import os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
AMPS = (.05,.10,.20,.30)
GRIDS = {"main":(4,1/16),"fine":(6,1/32),"time":(4,1/32)}
RATIOS = (1e-6,.001,.01,.05)
ENDS = (8,16,24)
SCAN = sorted([i/20 for i in range(5,39)]+[sqrt(1.1),sqrt(2.2),10/9])
PERIODS = 64*8
SCALE = .25


def endpoints(A):
    # Sample every 1/4 physical unit, group by intervals of 1/8 slow unit.
    # Round each endpoint independently, sending ties to the later sample.
    a = round(100*A)
    return (5000*np.arange(PERIODS+1)+a*a//2)//(a*a)


def composition(w2,dt):
    """Merge neighboring linear half-steps up to the next observation."""
    a = dt/(2-2**(1/3))
    kicks = [a,dt-2*a,a]*round(SCALE/dt)
    w = np.sqrt(w2)
    stages = []
    cache = {}
    previous = 0.
    for interval in kicks:
        t = (interval+previous)/2
        if t not in cache:
            s = np.sin(w*t)
            cache[t] = np.cos(w*t),s/w,-w*s
        stages.append((*cache[t],interval))
        previous = interval
    return stages,cache[a/2]


def approximate(c,kind,tau):
    """Envelope prediction for squared gain, including the initial quadrature."""
    d = 1/sqrt(12)
    k = d*c*c
    l = d*((2.2 if kind=="even" else -.2)-c*c)
    if abs(l)<1e-13:
        return np.ones_like(tau)
    speed = sqrt(abs(k*l))
    if l>0:
        co,si = np.cosh(speed*tau),np.sinh(speed*tau)/speed
    else:
        co,si = np.cos(speed*tau),np.sin(speed*tau)/speed
    return co**2+((l if kind=="even" else k)*si)**2


def reduced(job):
    """Direct 1D convolution for the stripe and the infinitesimal probes."""
    A,grid = job
    radius,dt = GRIDS[grid]
    end = endpoints(A)
    rows = list(product(SCAN,("even","odd")))
    k = np.arange(-radius,radius+1)
    indices = 2*radius+k[None,:]-k[:,None]
    beta = A*np.array([0.]+[c for c,_ in rows])
    w2 = 2+k*k+beta[:,None]**2
    retained = w2<=2+radius**2+1e-12
    h = np.zeros_like(w2)
    p = np.zeros_like(w2)
    p[0,radius-1] = p[0,radius+1] = A/sqrt(2)
    p[1:,radius-1] = 1/sqrt(2)
    p[1:,radius+1] = [1/sqrt(2) if kind=="even" else -1/sqrt(2) for _,kind in rows]
    stages,edge = composition(w2,dt)
    stripe = np.empty((end[-1]+1,2,len(k)))
    stripe[0] = h[0],p[0]
    horizon = end[8*max(ENDS)]
    response = np.empty((horizon+1,len(rows)))
    response[0] = 1
    for i in range(1,end[-1]+1):
        if i==horizon+1:
            # No tangent readouts after this point. Keep the unperturbed
            # evolution as a phase reference for every 2D experiment.
            h,p = h[:1],p[:1]
            stages,edge = composition(w2[:1],dt)
        for c,s,d,interval in stages:
            h,p = c*h+s*p,c*p+d*h
            q = h[0]
            q2 = np.convolve(q,q)
            q3 = np.convolve(q,q2)
            p[0] -= interval*(3*q2[radius:-radius]+q3[2*radius:-2*radius])
            if i<=horizon:
                derivative = 3*q2
                derivative[radius:-radius] += 6*q
                p[1:] -= interval*retained[1:]*(h[1:]@derivative[indices])
        c,s,d = edge
        h,p = c*h+s*p,c*p+d*h
        stripe[i] = h[0],p[0]
        if i<=horizon:
            response[i] = np.sum(p[1:]**2+w2[1:]*h[1:]**2,axis=1)
    assert np.isfinite(stripe).all() and np.isfinite(response).all()
    output = []
    for j,(c,kind) in enumerate(rows):
        gains,formula = [],[]
        for t in ENDS:
            start,stop = end[8*(t-1)]+1,end[8*t]+1
            tau = np.arange(start,stop)*SCALE*A*A
            gains.append(sqrt(response[start:stop,j].mean()))
            formula.append(sqrt(approximate(c,kind,tau).mean()))
        rate = np.log(gains[-1]/gains[-2])/8
        output.append((A,grid,c,A*c,kind,*gains,*formula,rate))
    return job,stripe,output


def jobs():
    for grid in ("main","fine"):
        for c,kind in ((1.,"even"),(1.,"odd"),(.5,"odd")):
            for ratio in (.001,.01):
                yield .05,grid,c,kind,ratio
        for A in AMPS[1:]:
            for c,kind,ratio in product((.5,1.,1.7),("even","odd"),RATIOS):
                yield A,grid,c,kind,ratio
            yield A,grid,1.,"zero",0.
            yield A,grid,1.,"mixed",.01
            yield A,grid,1.7,"wide",.01
        for ratio in (1e-6,.01,.05):
            yield .30,grid,10/9,"skew",ratio
    for A,c,kind in product((.10,.20),(.5,1.),("even","odd")):
        yield A,"time",c,kind,.01


def smooth(bound):
    return min(2**i*3**j*5**k for i in range(1,12) for j in range(8)
               for k in range(5) if 2**i*3**j*5**k>bound)


def rectangle(beta,radius,dt):
    # Rectangular transform, circular projection in physical wavevectors.
    # The grid is large enough to exclude cubic aliases in the retained modes.
    nx,ny = smooth(4*radius),smooth(4*radius/beta)
    u = np.arange(nx)
    u = np.where(2*u>nx,u-nx,u)
    v = np.arange(ny//2+1)
    k2 = u[:,None]**2+(beta*v)**2
    ii,jj = np.nonzero(k2<=radius**2+1e-12)
    x,y = u[ii],v[jj]
    w2 = 2+k2[ii,jj]
    work = np.zeros((nx,ny//2+1),complex)
    stages,edge = composition(w2,dt)

    def inverse(h):
        work[ii,jj] = h
        return np.fft.irfft2(work,norm="forward")

    def advance(h,p):
        for c,s,d,interval in stages:
            h,p = c*h+s*p,c*p+d*h
            z = inverse(h)
            kick = np.fft.rfft2(z*z*(3+z),norm="forward")
            p -= interval*kick[ii,jj]
        c,s,d = edge
        return c*h+s*p,c*p+d*h

    return nx,ny,x,y,w2,inverse,advance


def launch(A,kind,ratio,x,y):
    loc = {pair:i for i,pair in enumerate(zip(x,y))}
    p = np.zeros(len(x),complex)
    p[loc[1,0]] = p[loc[-1,0]] = A/sqrt(2)
    eps = A*ratio
    d = .01

    def probe(m,even,odd):
        # 2 sin x sin(my) = cos(x-my) - cos(x+my).
        p[loc[1,m]] += eps*(even-odd)/2
        p[loc[-1,m]] += eps*(even+odd)/2

    if kind=="even":
        probe(1,1,0)
    elif kind=="odd":
        probe(1,0,1)
    elif kind=="mixed":
        probe(1,d,sqrt(1-d*d))
    elif kind=="wide":
        probe(2,sqrt(1-d*d),0)
        probe(1,d,0)
    elif kind=="skew":
        p[loc[-1,1]] = eps/sqrt(2)
    else:
        assert kind=="zero" and ratio==0
    return loc,p


def readings(means,end):
    # Each row is a bin mean. A moving average over one slow unit
    # must weight the bins by their different numbers of samples.
    cumulative = np.cumsum(means*np.diff(end,prepend=0)[:,None],axis=0)
    return np.sqrt(np.maximum(0,(cumulative[8:]-cumulative[:-8])/
                               (end[8:]-end[:-8])[:,None]))


def transitions(data,phase):
    def first(mask,start=0):
        found = np.flatnonzero(mask[start:])
        return start+int(found[0]) if len(found) else None

    def time(j):
        return -1 if j is None else 1+j/8

    h1,h2,total,dist = data.T
    active = first(total>=.30)
    low = first(total<=.10,active+1) if active is not None else None
    rebound = first(total>=.30,low+1) if low is not None else None
    close = first(dist<=.10,active+1) if active is not None else None
    angle = ""
    if low is not None:
        z,ref = phase[low+8]
        if min(abs(z),abs(ref))>.25:
            angle = abs(np.angle(z*ref.conjugate()))
    return (time(first(h1>=.10)),time(first(h2>=.10)),time(active),
            time(low),time(rebound),time(close),angle)


def simulate(job,references):
    index,(A,grid,c,kind,ratio) = job
    radius,dt = GRIDS[grid]
    beta = 1/3 if kind=="skew" else A*c/(2 if kind=="wide" else 1)
    nx,ny,x,y,w2,inverse,advance = rectangle(beta,radius,dt)
    loc,p = launch(A,kind,ratio,x,y)
    h = np.zeros_like(p)
    weights = np.where(y>0,2.,1.)
    side = y>0
    fundamental = y==1
    second = y==2
    central = np.flatnonzero(y==0)
    offsets = radius+x[central]
    a = loc[1,0]
    stripe = references[A,grid]
    end = endpoints(A)
    measures = np.empty((len(end),4))
    phase = np.empty((len(end),2),complex)
    trace,matched = [],[]
    initial = .5*A*A*(1+ratio**2)
    mirror = np.array([loc[-i,j] for i,j in zip(x,y)])
    sign = np.where((y%2!=0)&(kind=="odd"),-1.,1.)
    forbidden = 0.
    drift = 0.
    for j,stop in enumerate(end):
        start = 0 if j==0 else end[j-1]+1
        sums = np.zeros(4)
        for t in range(start,stop+1):
            if t:
                h,p = advance(h,p)
            power = weights*(np.abs(p)**2+w2*np.abs(h)**2)
            transverse = np.sum(power[side])
            bh,bp = stripe[t]
            err = np.abs(p[central]-bp[offsets])**2
            err += w2[central]*np.abs(h[central]-bh[offsets])**2
            sums += (np.sum(power[fundamental]),np.sum(power[second]),transverse,
                     transverse+np.sum(err))
            if kind=="skew" and t%4==0 and t<=4*384:
                matched.append((index,t//4,transverse))
        means = sums/((stop-start+1)*A*A)
        measures[j] = means
        z = inverse(h)
        energy = .5*np.sum(power)+np.mean(z*z*z*(1+z/4))
        drift = max(drift,abs(energy/initial-1))
        if kind in ("even","odd"):
            diff = np.abs(p-sign*p[mirror])**2+w2*np.abs(h-sign*h[mirror])**2
            forbidden = max(forbidden,.5*sqrt(np.sum(weights*diff))/A)
        carrier = (p[a].real+1j*sqrt(3)*h[a].real)*sqrt(2)/A
        base = (bp[radius+1]+1j*sqrt(3)*bh[radius+1])*sqrt(2)/A
        phase[j] = carrier,base
        trace.append((index,j,stop*SCALE,energy,*means,carrier.real,carrier.imag,
                      base.real,base.imag))
    assert np.isfinite(np.asarray(trace)).all()
    avg = readings(measures,end)
    trial = (index,A,grid,c,beta,kind,ratio,nx,ny,radius,dt,drift,forbidden,
             *avg.max(axis=0),*(avg[8*t-8,0] for t in ENDS),*transitions(avg,phase))
    return trial,trace,matched


def writer(file,header):
    w = csv.writer(file,lineterminator="\n")
    w.writerow(header.split())
    return w


def main():
    workers = int(os.environ.get("WORKERS","2"))
    refs = {}
    tasks = [(A,g) for A,g in product(AMPS,GRIDS) if g!="time" or A in (.1,.2)]
    with (HERE/"bands.csv").open("w",newline="") as f, \
         ThreadPoolExecutor(max_workers=workers) as pool:
        bands = writer(f,"A grid c beta kind g8 g16 g24 model8 model16 model24 rate")
        for key,stripe,rows in pool.map(reduced,product(AMPS,GRIDS)):
            if key in tasks:
                refs[key] = stripe
            bands.writerows(rows)
            print("90  band scan",*key,flush=True)
    cases = list(jobs())
    assert len(cases)==len(set(cases))==188
    with (HERE/"trials.csv").open("w",newline="") as a, \
         (HERE/"traces.csv").open("w",newline="") as b, \
         (HERE/"matched.csv").open("w",newline="") as c, \
         ThreadPoolExecutor(max_workers=workers) as pool:
        trials = writer(a,"id A grid c beta kind eta nx ny radius dt drift forbidden "
                        "max1 max2 maxT maxR h1_8 h1_16 h1_24 first1 first2 active "
                        "low rebound close angle")
        traces = writer(b,"id bin t energy h1sq h2sq transverse2 distance2 re im ref_re ref_im")
        matches = writer(c,"id t transverse2")
        for row,trace,matched in pool.map(lambda job:simulate(job,refs),enumerate(cases)):
            trials.writerow(row)
            traces.writerows([item[:3]+tuple(format(v,".13g") for v in item[3:]) for item in trace])
            matches.writerows(matched)
            print(f"90  nonlinear runs {row[0]+1}/{len(cases)}",flush=True)


if __name__=="__main__":
    main()
